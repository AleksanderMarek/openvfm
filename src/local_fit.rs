//! Deformation gradient from polynomials fitted to the displacements around each
//! point, an alternative to smoothing and differences
//! ([`crate::displacement::deformation_gradient`]).
//!
//! The fit is by least squares with Gaussian weights, over a square window of
//! `2 ceil(3 sigma) + 1` points, and the derivatives of the polynomial at the point
//! are taken. Displacements which are polynomials up to the order of the fit get
//! exact derivatives everywhere, also where the window is cut by an edge or a notch.
//! A Gaussian average has no such property there: it pulls the displacement of an
//! edge point towards the inside, and so underestimates gradients.
//!
//! **Order.** In a complete window, orders 1 and 2 give the same derivatives, those
//! of a Gaussian average, and so do 3 and 4. Order 2 differs from 1 only near edges,
//! where it follows the curvature but has about twice the noise. Order 3 follows
//! more curvature everywhere and needs almost twice the width for the same noise.
//! `docs/perf-log.md` compares them; order 1 gives the best parameters.
//!
//! **Width.** Wide enough that noise is small against the yield strain, and no wider.
//! Noise of the gradient falls as `1 / sigma^2`, so one trial is enough: take the noise
//! `n` which [`fitted_fields`] reports for a width `sigma`, and use
//! `sigma sqrt(n / (0.065 Y0 / E))`, but at least 2 points.
//!
//! After the fit, [`crate::modes`] removes the noise which changes between steps.

use ndarray::{Array2, Axis, s};
use rayon::prelude::*;

use crate::displacement::{
    DeformationField, DisplacementError, Displacements, Trim, cell_areas, kept_ranges,
    measured_points,
};
use crate::models::{Coords, Gradient2D, GradientSeries};
use crate::modes::{Modes, ModesFound, keep_modes};

/// A polynomial in X and Y fitted around each point.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LocalFit {
    /// Highest total order of its terms, from 1 to 5.
    pub order: usize,
    /// Standard deviation of the weights, in grid points.
    pub sigma: f64,
    /// Factor on the weights of measured points which lack one of their eight
    /// neighbours. DIC is several times less accurate there, which orders above 1
    /// amplify; 0.1 suits them.
    pub edge_weight: f64,
}

impl LocalFit {
    /// A plane. Use this unless there is a reason not to.
    pub fn linear(sigma: f64) -> Self {
        Self {
            order: 1,
            sigma,
            edge_weight: 1.0,
        }
    }

    fn check(&self) -> Result<(), DisplacementError> {
        if !(1..=5).contains(&self.order) {
            return Err(DisplacementError::Options(
                "a local fit needs an order from 1 to 5",
            ));
        }
        if !(self.sigma > 0.0 && self.sigma.is_finite()) {
            return Err(DisplacementError::Options("a local fit needs sigma > 0"));
        }
        if !(self.edge_weight > 0.0 && self.edge_weight.is_finite()) {
            return Err(DisplacementError::Options(
                "a local fit needs an edge weight > 0",
            ));
        }
        Ok(())
    }

    /// Points on each side of the centre.
    fn reach(&self) -> usize {
        (3.0 * self.sigma).ceil() as usize
    }
}

#[derive(Clone, Debug)]
pub struct FitOptions {
    pub fit: LocalFit,
    pub modes: Modes,
    /// Applied after the fit, so that the discarded points still contribute.
    pub trim: Option<Trim>,
}

/// The grid of a set of displacements.
struct Grid<'a> {
    x: &'a Array2<f64>,
    y: &'a Array2<f64>,
    valid: Array2<bool>,
    /// Factor on the weight of each point, zero where there is none.
    trust: Array2<f64>,
    /// Typical signed distance to the next column in X, and to the next row in Y.
    pitch: [f64; 2],
    /// Whether every distance is the typical one, on a grid aligned with the axes.
    uniform: bool,
}

impl<'a> Grid<'a> {
    fn new(measured: &'a Displacements, edge_weight: f64) -> Result<Self, DisplacementError> {
        let valid = measured_points(measured)?;
        let (x, y) = (&measured.x, &measured.y);
        let gaps = |of: &Array2<f64>, axis: Axis| -> Vec<f64> {
            let n = of.len_of(axis);
            let (low, high) = (
                of.slice_axis(axis, (..n - 1).into()),
                of.slice_axis(axis, (1..).into()),
            );
            let gaps = high.iter().zip(low).map(|(b, a)| b - a);
            gaps.filter(|gap| gap.is_finite()).collect()
        };
        let mut pitch = [0.0; 2];
        let mut uniform = true;
        for (i, (own, other)) in [(x, y), (y, x)].into_iter().enumerate() {
            let mut along = gaps(own, Axis(1 - i));
            let middle = along.len() / 2;
            if along.is_empty() {
                return Err(DisplacementError::Shape("no two neighbouring points"));
            }
            pitch[i] = *along.select_nth_unstable_by(middle, f64::total_cmp).1;
            if pitch[i] == 0.0 {
                return Err(DisplacementError::Options("coordinates do not change"));
            }
            let small = 1e-9 * pitch[i].abs();
            uniform &= along.iter().all(|gap| (gap - pitch[i]).abs() <= small);
            let across = gaps(other, Axis(1 - i));
            uniform &= across.iter().all(|gap| gap.abs() <= small);
        }
        let trust = Array2::from_shape_fn(x.dim(), |(row, col)| {
            let near = |centre: usize| centre.saturating_sub(1)..centre + 2;
            if !valid[[row, col]] {
                0.0
            } else if row > 0
                && col > 0
                && near(row).all(|r| near(col).all(|c| valid.get((r, c)) == Some(&true)))
            {
                1.0
            } else {
                edge_weight
            }
        });
        Ok(Self {
            x,
            y,
            valid,
            trust,
            pitch,
            uniform,
        })
    }
}

/// Weights of the points in a window, for `d/dX` and `d/dY` at its centre.
struct Window {
    first: (usize, usize),
    cols: usize,
    weights: Vec<[f64; 2]>,
}

/// A term of the polynomial is left out if less than this part of it, over the
/// points in the window, differs from the terms of lower order before it.
const INDEPENDENT: f64 = 0.02;

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

impl Window {
    /// Fit by QR decomposition of the weighted terms. `None` where the points do not
    /// determine both derivatives.
    fn new(fit: &LocalFit, grid: &Grid, (row, col): (usize, usize)) -> Option<Self> {
        let shape = grid.x.dim();
        let range = |centre: usize, end: usize| {
            centre.saturating_sub(fit.reach())..(centre + fit.reach() + 1).min(end)
        };
        let (rows, cols) = (range(row, shape.0), range(col, shape.1));
        let scale = grid.pitch.map(|pitch| pitch * fit.sigma);
        // Place in the window, distance from the centre and root of the weight.
        let mut points = Vec::with_capacity(rows.len() * cols.len());
        for (at, (r, c)) in rows
            .clone()
            .flat_map(|r| cols.clone().map(move |c| (r, c)))
            .enumerate()
        {
            let trust = grid.trust[[r, c]];
            if trust > 0.0 {
                let dx = (grid.x[[r, c]] - grid.x[[row, col]]) / scale[0];
                let dy = (grid.y[[r, c]] - grid.y[[row, col]]) / scale[1];
                let root = trust.sqrt() * (-0.25 * (dx * dx + dy * dy)).exp();
                points.push((at, [dx, dy], root));
            }
        }

        // `r[k]` is column k of R, down to its diagonal.
        let (mut q, mut r) = (Vec::<Vec<f64>>::new(), Vec::<Vec<f64>>::new());
        let mut linear = [None; 2];
        for (order, py) in (0..=fit.order).flat_map(|order| (0..=order).map(move |p| (order, p))) {
            let powers = [(order - py) as i32, py as i32];
            let mut column: Vec<f64> = points
                .iter()
                .map(|(_, d, root)| root * d[0].powi(powers[0]) * d[1].powi(powers[1]))
                .collect();
            let before = dot(&column, &column).sqrt();
            let mut above = Vec::with_capacity(q.len() + 1);
            for q in &q {
                let along = dot(q, &column);
                column.iter_mut().zip(q).for_each(|(c, q)| *c -= along * q);
                above.push(along);
            }
            let after = dot(&column, &column).sqrt();
            if after <= INDEPENDENT * before {
                continue;
            }
            column.iter_mut().for_each(|c| *c /= after);
            above.push(after);
            if order == 1 {
                linear[py] = Some(q.len());
            }
            q.push(column);
            r.push(above);
        }

        let mut weights = vec![[0.0; 2]; rows.len() * cols.len()];
        for i in 0..2 {
            let term = linear[i]?;
            // Row `term` of the inverse of R.
            let mut inverse = vec![0.0; q.len()];
            inverse[term] = 1.0 / r[term][term];
            for k in term + 1..q.len() {
                inverse[k] = -dot(&r[k][term..k], &inverse[term..k]) / r[k][k];
            }
            for (n, &(at, _, root)) in points.iter().enumerate() {
                let sum: f64 = (term..q.len()).map(|k| inverse[k] * q[k][n]).sum();
                weights[at][i] = sum * root / scale[i];
            }
        }
        Some(Self {
            first: (rows.start, cols.start),
            cols: cols.len(),
            weights,
        })
    }
}

/// Weights along one axis whose products are those of a complete window on a
/// uniform grid, for orders 1 and 2: `average` along one axis and `slope` along the
/// other.
struct Separable {
    average: Vec<f64>,
    /// For `d/dX` and `d/dY`.
    slope: [Vec<f64>; 2],
}

impl Separable {
    fn new(fit: &LocalFit, pitch: [f64; 2]) -> Self {
        let reach = fit.reach() as isize;
        let offsets: Vec<f64> = (-reach..=reach).map(|k| k as f64).collect();
        let gauss: Vec<f64> = offsets
            .iter()
            .map(|k| (-0.5 * (k / fit.sigma).powi(2)).exp())
            .collect();
        let sum: f64 = gauss.iter().sum();
        let moment: f64 = gauss.iter().zip(&offsets).map(|(g, k)| g * k * k).sum();
        Self {
            average: gauss.iter().map(|g| g / sum).collect(),
            slope: pitch.map(|pitch| {
                let terms = gauss.iter().zip(&offsets);
                terms.map(|(g, k)| g * k / (moment * pitch)).collect()
            }),
        }
    }
}

/// `output += weight * values`, for two outputs.
#[inline(always)]
fn add_scaled_generic([a, b]: [&mut [f64]; 2], [wa, wb]: [f64; 2], values: [&[f64]; 2]) {
    let outputs = a.iter_mut().zip(b.iter_mut());
    for ((a, b), (va, vb)) in outputs.zip(values[0].iter().zip(values[1])) {
        *a += wa * va;
        *b += wb * vb;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn add_scaled_avx2(outputs: [&mut [f64]; 2], weights: [f64; 2], values: [&[f64]; 2]) {
    add_scaled_generic(outputs, weights, values);
}

fn add_scaled(outputs: [&mut [f64]; 2], weights: [f64; 2], values: [&[f64]; 2]) {
    #[cfg(target_arch = "x86_64")]
    if is_x86_feature_detected!("avx2") {
        // SAFETY: the processor has AVX2.
        return unsafe { add_scaled_avx2(outputs, weights, values) };
    }
    add_scaled_generic(outputs, weights, values);
}

/// Points whose whole window lies on measured points of full weight.
fn complete_windows(grid: &Grid, fit: &LocalFit) -> Array2<bool> {
    let (nrows, ncols) = grid.valid.dim();
    let reach = fit.reach();
    // Summed-area table of the points which are not of full weight.
    let mut table = Array2::<u32>::zeros((nrows + 1, ncols + 1));
    for ((r, c), &trust) in grid.trust.indexed_iter() {
        table[[r + 1, c + 1]] =
            u32::from(trust != 1.0) + table[[r, c + 1]] + table[[r + 1, c]] - table[[r, c]];
    }
    Array2::from_shape_fn((nrows, ncols), |(r, c)| {
        r >= reach && c >= reach && r + reach < nrows && c + reach < ncols && {
            let (top, left) = (r - reach, c - reach);
            let (bottom, right) = (r + reach + 1, c + reach + 1);
            table[[bottom, right]] + table[[top, left]]
                == table[[top, right]] + table[[bottom, left]]
        }
    })
}

/// Derivatives of `channels` values per grid point, at the points of `trim`, as
/// `[row][d/dX of every channel, then d/dY of every channel][column]`. NaN outside
/// the specimen.
fn derivatives(
    grid: &Grid,
    fit: &LocalFit,
    values: &[f64],
    channels: usize,
    trim: &Trim,
) -> Result<Vec<f64>, DisplacementError> {
    let ncols = grid.x.ncols();
    let separable = (grid.uniform && fit.order <= 2).then(|| Separable::new(fit, grid.pitch));
    let complete = complete_windows(grid, fit);
    let at = |row: usize, col: usize| &values[(row * ncols + col) * channels..][..channels];

    let width = 2 * channels;
    let row_length = trim.cols.len() * width;
    let mut out = vec![f64::NAN; trim.rows.len() * row_length];
    out.par_chunks_mut(row_length)
        .zip(trim.rows.clone())
        .try_for_each_init(Vec::new, |line, (transposed, row)| {
            line.clear();
            line.resize(row_length, f64::NAN);
            let shared = separable
                .as_ref()
                .filter(|_| trim.cols.clone().any(|col| complete[[row, col]]));
            let mut averaged = Vec::new();
            let mut sloped = Vec::new();
            if let Some(shared) = shared {
                averaged.resize(ncols * channels, 0.0);
                sloped.resize(ncols * channels, 0.0);
                for (k, weights) in shared.average.iter().zip(&shared.slope[1]).enumerate() {
                    let line = &values[(row + k - fit.reach()) * ncols * channels..];
                    let line = &line[..ncols * channels];
                    let weights = [*weights.0, *weights.1];
                    add_scaled([&mut averaged, &mut sloped], weights, [line, line]);
                }
            }
            for (out, col) in line.chunks_exact_mut(width).zip(trim.cols.clone()) {
                if !grid.valid[[row, col]] {
                    continue;
                }
                out.fill(0.0);
                let (dx, dy) = out.split_at_mut(channels);
                if let Some(shared) = shared.filter(|_| complete[[row, col]]) {
                    for (k, weights) in shared.slope[0].iter().zip(&shared.average).enumerate() {
                        let from = (col + k - fit.reach()) * channels;
                        let lines = [&averaged, &sloped].map(|l| &l[from..][..channels]);
                        add_scaled([dx, dy], [*weights.0, *weights.1], lines);
                    }
                    continue;
                }
                let window = Window::new(fit, grid, (row, col))
                    .ok_or(DisplacementError::Isolated { row, col })?;
                for (k, &weights) in window.weights.iter().enumerate() {
                    if weights != [0.0; 2] {
                        let values = at(
                            window.first.0 + k / window.cols,
                            window.first.1 + k % window.cols,
                        );
                        add_scaled([dx, dy], weights, [values, values]);
                    }
                }
            }
            for (channel, out) in transposed.chunks_exact_mut(trim.cols.len()).enumerate() {
                for (out, point) in out.iter_mut().zip(line.chunks_exact(width)) {
                    *out = point[channel];
                }
            }
            Ok(())
        })?;
    Ok(out)
}

/// `F = I + du/dX` from local fits at every load step, then reduced to its modes in
/// time. NaN where `X` or `Y` is NaN.
pub fn fitted_gradient(
    measured: &Displacements,
    options: &FitOptions,
) -> Result<(DeformationField, ModesFound), DisplacementError> {
    options.fit.check()?;
    let grid = Grid::new(measured, options.fit.edge_weight)?;
    let (rows, cols) = kept_ranges(options.trim.as_ref(), grid.x.dim())?;
    let shape = (rows.len(), cols.len());
    let kept = s![rows.clone(), cols.clone()];
    let ncols = grid.x.ncols();

    // Both components at every step, side by side for each point.
    let ntime = measured.steps.len();
    let channels = 2 * ntime;
    let mut values = vec![0.0; grid.x.len() * channels];
    values
        .par_chunks_mut(ncols * channels)
        .enumerate()
        .for_each(|(row, line)| {
            for (t, (ux, uy)) in measured.steps.iter().enumerate() {
                for col in (0..ncols).filter(|&col| grid.valid[[row, col]]) {
                    line[col * channels + t] = ux[[row, col]];
                    line[col * channels + ntime + t] = uy[[row, col]];
                }
            }
        });
    let trim = Trim { rows, cols };
    let found = derivatives(&grid, &options.fit, &values, channels, &trim)?;

    let time_steps = (0..ntime)
        .into_par_iter()
        .map(|t| {
            // d/dX of ux and uy, then d/dY.
            let component = |i: usize, identity: f64| {
                let rows = found.chunks_exact(2 * channels * shape.1);
                let values = rows
                    .flat_map(|row| &row[(i * ntime + t) * shape.1..][..shape.1])
                    .map(|d| identity + d)
                    .collect();
                Array2::from_shape_vec(shape, values)
                    .map_err(|_| DisplacementError::Shape("derivatives"))
            };
            Ok(Gradient2D {
                c11: component(0, 1.0)?,
                c21: component(1, 0.0)?,
                c12: component(2, 0.0)?,
                c22: component(3, 1.0)?,
            })
        })
        .collect::<Result<_, DisplacementError>>()?;
    let mut deformation = GradientSeries { time_steps, shape };
    let modes = keep_modes(&mut deformation, options.modes)?;
    let field = DeformationField {
        x: grid.x.slice(kept).to_owned(),
        y: grid.y.slice(kept).to_owned(),
        deformation,
    };
    Ok((field, modes))
}

/// As [`crate::displacement::specimen_fields`], with local fits instead of smoothing
/// and differences.
pub fn fitted_fields(
    measured: &Displacements,
    thickness: f64,
    options: &FitOptions,
) -> Result<(Coords, GradientSeries, ModesFound), DisplacementError> {
    let area = cell_areas(&measured.x, &measured.y, thickness, options.trim.as_ref())?;
    let (field, modes) = fitted_gradient(measured, options)?;
    let coords = Coords::from_arrays(field.x, field.y, area);
    Ok((coords, field.deformation, modes))
}
