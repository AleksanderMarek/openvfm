//! Deformation gradient from polynomials fitted to the displacements around each
//! point, an alternative to smoothing and differences
//! ([`crate::strain::displacement::deformation_gradient`]).
//!
//! The fit is by least squares with Gaussian weights, over a square window of
//! `2 ceil(3 sigma) + 1` points, and the derivatives of the polynomial at the point
//! are taken. Displacements which are polynomials up to the order of the fit get
//! exact derivatives everywhere, also where the window is cut by an edge or a notch.
//! A Gaussian average has no such property there: it pulls the displacement of an
//! edge point towards the inside, and so underestimates gradients.
//!
//! **Edges.** Where strain changes, the slope of a plane is that at the centre of the
//! points in the window. At an edge they lie on one side, so it is the strain of points
//! further inside. The error is proportional to the width there, and to its square in a
//! complete window. A quadratic has the square everywhere: near edges it extrapolates the
//! slope to the point. [`fitted_fields_at_edges`] fits quadratics and widens the window at
//! the outermost points, against the noise which extrapolation costs.
//!
//! Edges differ ([`EdgeKind`]): strain changes fast at notches and holes, hardly at straight
//! free sides, and at the loaded ends the material goes on beyond the measured region.
//! [`fitted_fields_by_edge`] uses the quadratics at notches and holes only. Rows at the
//! loaded ends, whose windows are cut too, can be removed after the fit
//! ([`crate::strain::displacement::without_ends`]).
//!
//! **Order.** In a complete window, orders 1 and 2 give the same derivatives, those
//! of a Gaussian average, and so do 3 and 4. Order 2 differs from 1 only near edges,
//! where it follows the curvature but has about twice the noise. Order 3 follows
//! more curvature everywhere and needs almost twice the width for the same noise.
//! `docs/agents/records/smoothing-and-local-fits.md` compares them, and
//! `docs/agents/records/free-edges.md` order 2.
//!
//! **Width.** Wide enough that noise is small against the yield strain, and no wider.
//! Noise of the gradient falls as `1 / sigma^2`, so one trial is enough: take the noise
//! `n` which [`fitted_fields`] reports for a width `sigma`, and use
//! `sigma sqrt(n / (0.065 Y0 / E))`, but at least 2 points.
//!
//! [`suggested_width`] is this rule.
//!
//! After the fit, [`crate::strain::modes`] removes the noise which changes between steps.
//!
//! **Dropped points** are those of [`crate::strain::displacement`]. A fit could give them a
//! gradient, but they have no size, and both methods then use the same points. A point
//! with neighbours along both axes always has enough of them for a plane.
//!
//! **Bending** is taken out of `F` by the functions which know the thickness, if the
//! displacement out of the plane was measured, see [`crate::strain::bending`].
//!
//! **Speed.** A plane on a grid with straight columns and rows needs sums of the
//! displacements over separable weights only, at edges too, see `src/strain/filter.rs`. Other
//! fits solve a least squares problem at every point near an edge.

use ndarray::{Array2, ArrayView1, Axis};
use rayon::prelude::*;

use crate::models::Gradient2D;
use crate::strain::bending::{Bending, without_bending};
use crate::strain::displacement::{
    DeformationField, DisplacementError, Displacements, Kept, SpecimenFields, Trim, cell_areas,
    check_shapes, kept_ranges, measured_points, weighted_step, with_coordinates,
};
use crate::strain::filter::{Grid as Field, PlaneFit};
use crate::strain::modes::{Modes, ModesFound, keep_modes};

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

/// What cuts the window of a point.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EdgeKind {
    /// Nothing.
    Inside,
    /// Only the first or last measured row. The specimen goes on there.
    LoadedEnd,
    /// Only the first or last measured column, perhaps together with a loaded end.
    StraightSide,
    /// A place without data within the measured rows and columns: a notch, a hole, or a
    /// point which DIC lost.
    Notch,
    /// A notch or hole, and a loaded end.
    NotchAtEnd,
}

impl EdgeKind {
    pub fn is_notch(self) -> bool {
        matches!(self, Self::Notch | Self::NotchAtEnd)
    }
}

/// The kind of edge in the window of `sigma` around every point, from the pattern of
/// measured points alone. `None` for places without data. The pull is along the columns.
///
/// The root of a wide notch looks straight in a window. So a side counts as straight only
/// where it is the outermost column of the grid. A ragged or tilted side is taken for a
/// notch.
pub fn edge_kinds(x: &Array2<f64>, y: &Array2<f64>, sigma: f64) -> Array2<Option<EdgeKind>> {
    let valid = with_coordinates(x, y);
    kinds(&valid, LocalFit::linear(sigma).reach())
}

fn kinds(valid: &Array2<bool>, reach: usize) -> Array2<Option<EdgeKind>> {
    let (nrows, ncols) = valid.dim();
    let measured = |axis: Axis| {
        let lines = || valid.axis_iter(axis).map(|line| line.iter().any(|&ok| ok));
        let first = lines().position(|any| any).unwrap_or(0);
        let last = lines().rposition(|any| any).map_or(0, |last| last + 1);
        first..last
    };
    let (rows, cols) = (measured(Axis(0)), measured(Axis(1)));
    // Summed-area table of the places without data.
    let mut table = Array2::<u32>::zeros((nrows + 1, ncols + 1));
    for ((r, c), &ok) in valid.indexed_iter() {
        table[[r + 1, c + 1]] =
            u32::from(!ok) + table[[r, c + 1]] + table[[r + 1, c]] - table[[r, c]];
    }
    Array2::from_shape_fn((nrows, ncols), |(r, c)| {
        if !valid[[r, c]] {
            return None;
        }
        let end = r < rows.start + reach || r + reach >= rows.end;
        let side = c < cols.start + reach || c + reach >= cols.end;
        let (top, bottom) = (
            r.saturating_sub(reach).max(rows.start),
            (r + reach + 1).min(rows.end),
        );
        let (left, right) = (
            c.saturating_sub(reach).max(cols.start),
            (c + reach + 1).min(cols.end),
        );
        let missing = table[[bottom, right]] + table[[top, left]]
            > table[[top, right]] + table[[bottom, left]];
        Some(match (missing, end, side) {
            (true, false, _) => EdgeKind::Notch,
            (true, true, _) => EdgeKind::NotchAtEnd,
            (false, _, true) => EdgeKind::StraightSide,
            (false, true, false) => EdgeKind::LoadedEnd,
            (false, false, false) => EdgeKind::Inside,
        })
    })
}

/// Factor on the width of [`fitted_fields_at_edges`] at points without a neighbour on one
/// side. From 1.1 to 1.5 it hardly matters on a specimen with wide notches; with tight
/// ones and strong noise, 1 doubles the error, see `docs/agents/records/free-edges.md`.
pub const EDGE_WIDENING: f64 = 1.5;

/// The part of the yield strain which noise of the gradient may reach.
const NOISE_LIMIT: f64 = 0.065;

/// The width by the rule in the module documentation, from the noise
/// ([`ModesFound::noise`]) found with the width `sigma`, in grid points.
///
/// Noise which is the same in all images is not seen, so the width is too small for it.
pub fn suggested_width(sigma: f64, noise: f64, yield_strain: f64) -> f64 {
    (sigma * (noise / (NOISE_LIMIT * yield_strain)).sqrt()).max(2.0)
}

#[derive(Clone, Debug)]
pub struct FitOptions {
    pub fit: LocalFit,
    pub modes: Modes,
    /// Applied after the fit, so that the discarded points still contribute.
    pub trim: Option<Trim>,
    /// Only for [`fitted_fields`].
    pub bending: Bending,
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
    /// X of every column and Y of every row, if they are straight lines. NaN for lines
    /// without points.
    lines: Option<[Vec<f64>; 2]>,
}

impl<'a> Grid<'a> {
    fn new(measured: &'a Displacements, edge_weight: f64) -> Result<Self, DisplacementError> {
        let (x, y) = (&measured.x, &measured.y);
        let valid = with_coordinates(x, y);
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
        let straight = |of: &Array2<f64>, axis: Axis, pitch: f64| -> Option<Vec<f64>> {
            let position = |line: ArrayView1<f64>| {
                let first = line.iter().copied().find(|v| v.is_finite());
                let first = first.unwrap_or(f64::NAN);
                let differs = |v: &f64| (v - first).abs() > 1e-9 * pitch.abs();
                (!line.iter().any(differs)).then_some(first)
            };
            of.axis_iter(axis).map(position).collect()
        };
        let lines = straight(x, Axis(1), pitch[0])
            .zip(straight(y, Axis(0), pitch[1]))
            .map(|(x, y)| [x, y]);
        let near = |centre: usize| centre.saturating_sub(1)..centre + 2;
        let surrounded = |row: usize, col: usize| {
            row > 0
                && col > 0
                && near(row).all(|r| near(col).all(|c| valid.get((r, c)) == Some(&true)))
        };
        let trust = Array2::from_shape_fn(x.dim(), |(row, col)| {
            if !valid[[row, col]] {
                0.0
            } else if edge_weight == 1.0 || surrounded(row, col) {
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
            lines,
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

/// Whether a point lacks a neighbour on some side along an axis.
fn is_outermost(valid: &Array2<bool>, (row, col): (usize, usize)) -> bool {
    let has = |row: Option<usize>, col: Option<usize>| {
        row.zip(col).and_then(|at| valid.get(at)) == Some(&true)
    };
    !(has(row.checked_sub(1), Some(col))
        && has(Some(row + 1), Some(col))
        && has(Some(row), col.checked_sub(1))
        && has(Some(row), Some(col + 1)))
}

/// Derivatives of `channels` values per grid point, at the points of `trim`, as
/// `[row][d/dX of every channel, then d/dY of every channel][column]`. NaN outside
/// the specimen, and where the points do not determine both derivatives. `outermost` is
/// the fit at points which lack a neighbour.
fn derivatives(
    grid: &Grid,
    fit: &LocalFit,
    outermost: &LocalFit,
    values: &[f64],
    channels: usize,
    trim: &Trim,
) -> Vec<f64> {
    let ncols = grid.x.ncols();
    let separable = (grid.uniform && fit.order <= 2).then(|| Separable::new(fit, grid.pitch));
    let complete = complete_windows(grid, fit);
    let at = |row: usize, col: usize| &values[(row * ncols + col) * channels..][..channels];

    let width = 2 * channels;
    let row_length = trim.cols.len() * width;
    let mut out = vec![f64::NAN; trim.rows.len() * row_length];
    out.par_chunks_mut(row_length)
        .zip(trim.rows.clone())
        .for_each_init(Vec::new, |line, (transposed, row)| {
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
                let point = (row, col);
                let fit = if is_outermost(&grid.valid, point) {
                    outermost
                } else {
                    fit
                };
                let Some(window) = Window::new(fit, grid, point) else {
                    out.fill(f64::NAN);
                    continue;
                };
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
        });
    out
}

/// `F` by planes on a grid with straight lines, and the points without a result.
fn plane_gradient(
    measured: &Displacements,
    grid: &Grid,
    lines: &[Vec<f64>; 2],
    fit: &LocalFit,
    trim: &Trim,
) -> Result<DeformationField, DisplacementError> {
    let (rows, cols) = (&trim.rows, &trim.cols);
    let shape = (rows.len(), cols.len());
    let [x, y] = lines;
    let plane = PlaneFit::new(
        [x, y],
        grid.pitch.map(|pitch| pitch.abs() * fit.sigma),
        fit.reach(),
        &grid.trust,
        INDEPENDENT,
    );
    let determined = |point| plane.is_determined(point);
    let kept = Kept::new(measured, &grid.valid, trim.clone(), determined)?;

    let fields = || [0; 2].map(|_| Field::zeros(grid.x.dim()));
    let time_steps = (0..measured.steps.len())
        .into_par_iter()
        .map_init(fields, |fields, step| {
            weighted_step(measured, &grid.valid, plane.trust(), step, fields)?;
            let mut f = [0; 4].map(|_| Vec::with_capacity(shape.0 * shape.1));
            plane.derivatives(fields, rows.clone(), |line| {
                for (values, line) in f.iter_mut().zip(line.iter().flatten()) {
                    values.extend_from_slice(&line[cols.clone()]);
                }
            });
            let [c11, c12, c21, c22] = f.map(|values| Array2::from_shape_vec(shape, values));
            let wrong = |_| DisplacementError::Shape("derivatives");
            Ok(Gradient2D {
                c11: c11.map_err(wrong)?,
                c12: c12.map_err(wrong)?,
                c21: c21.map_err(wrong)?,
                c22: c22.map_err(wrong)?,
            })
        })
        // The first load step with an error reports it.
        .collect::<Vec<_>>()
        .into_iter()
        .collect::<Result<_, _>>()?;
    Ok(kept.field(time_steps))
}

/// `F` by a fit of any order on any grid, and the points without a result.
fn polynomial_gradient(
    measured: &Displacements,
    grid: &Grid,
    fit: &LocalFit,
    outermost: &LocalFit,
    trim: &Trim,
) -> Result<DeformationField, DisplacementError> {
    measured_points(measured)?;
    let shape = (trim.rows.len(), trim.cols.len());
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
    let found = derivatives(grid, fit, outermost, &values, channels, trim);

    let row_length = 2 * channels * shape.1;
    let determined = |(row, col): (usize, usize)| {
        !found[(row - trim.rows.start) * row_length + col - trim.cols.start].is_nan()
    };
    let kept = Kept::new(measured, &grid.valid, trim.clone(), determined)?;
    let time_steps = (0..ntime)
        .into_par_iter()
        .map(|t| {
            // d/dX of ux and uy, then d/dY.
            let component = |i: usize, identity: f64| {
                let rows = found.chunks_exact(row_length);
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
    Ok(kept.field(time_steps))
}

/// `F = I + du/dX` from local fits at every load step, then reduced to its modes in
/// time. NaN where `X` or `Y` is NaN, and at points which are dropped.
pub fn fitted_gradient(
    measured: &Displacements,
    options: &FitOptions,
) -> Result<(DeformationField, ModesFound), DisplacementError> {
    let mut field = gradient(measured, &options.fit, 1.0, options.trim.clone())?;
    let modes = keep_modes(&mut field.deformation, options.modes)?;
    Ok((field, modes))
}

/// `F` by `fit`, with windows wider by the factor `widening` at the outermost points.
fn gradient(
    measured: &Displacements,
    fit: &LocalFit,
    widening: f64,
    trim: Option<Trim>,
) -> Result<DeformationField, DisplacementError> {
    let outermost = LocalFit {
        sigma: widening * fit.sigma,
        ..*fit
    };
    fit.check()?;
    check_shapes(measured)?;
    let grid = Grid::new(measured, fit.edge_weight)?;
    let (rows, cols) = kept_ranges(trim.as_ref(), grid.x.dim())?;
    let trim = Trim { rows, cols };
    match &grid.lines {
        Some(lines) if fit.order == 1 && widening == 1.0 => {
            plane_gradient(measured, &grid, lines, fit, &trim)
        }
        _ => polynomial_gradient(measured, &grid, fit, &outermost, &trim),
    }
}

/// `F` by planes on the whole grid.
pub(crate) fn plane_fit(
    measured: &Displacements,
    sigma: f64,
) -> Result<DeformationField, DisplacementError> {
    gradient(measured, &LocalFit::linear(sigma), 1.0, None)
}

/// Areas, and `F` without bending and reduced to its modes, in this order.
fn fields(
    measured: &Displacements,
    thickness: f64,
    options: &FitOptions,
    widening: f64,
) -> Result<(SpecimenFields, ModesFound), DisplacementError> {
    let trim = options.trim.as_ref();
    let area = cell_areas(&measured.x, &measured.y, thickness, trim)?;
    let fit = |trim| gradient(measured, &options.fit, widening, trim);
    let (mut field, bending) = without_bending(measured, thickness, options.bending, trim, fit)?;
    let modes = keep_modes(&mut field.deformation, options.modes)?;
    Ok((field.with_areas(area, bending), modes))
}

/// As [`crate::strain::displacement::specimen_fields`], with local fits instead of smoothing
/// and differences.
pub fn fitted_fields(
    measured: &Displacements,
    thickness: f64,
    options: &FitOptions,
) -> Result<(SpecimenFields, ModesFound), DisplacementError> {
    fields(measured, thickness, options, 1.0)
}

/// Quadratics of width `sigma`.
fn at_edges(sigma: f64) -> LocalFit {
    LocalFit {
        order: 2,
        ..LocalFit::linear(sigma)
    }
}

/// As [`fitted_fields`], with less bias near edges: quadratics of width `sigma`, in grid
/// points, and [`EDGE_WIDENING`] times that at points which lack a neighbour along an
/// axis. Where the window is complete, this is the plane fit of the same width.
pub fn fitted_fields_at_edges(
    measured: &Displacements,
    thickness: f64,
    sigma: f64,
    modes: Modes,
    trim: Option<Trim>,
    bending: Bending,
) -> Result<(SpecimenFields, ModesFound), DisplacementError> {
    let options = FitOptions {
        fit: at_edges(sigma),
        modes,
        trim,
        bending,
    };
    fields(measured, thickness, &options, EDGE_WIDENING)
}

/// The gradient of [`fitted_fields_at_edges`], for grids whose lines are not straight and
/// whose areas come from elsewhere. That of the measured face, with any bending.
pub fn fitted_gradient_at_edges(
    measured: &Displacements,
    sigma: f64,
    modes: Modes,
    trim: Option<Trim>,
) -> Result<(DeformationField, ModesFound), DisplacementError> {
    let mut field = gradient(measured, &at_edges(sigma), EDGE_WIDENING, trim)?;
    let modes = keep_modes(&mut field.deformation, modes)?;
    Ok((field, modes))
}

/// `F` by planes, and by the quadratics of [`fitted_fields_at_edges`] at notches and holes.
fn gradient_by_edge(
    measured: &Displacements,
    sigma: f64,
    trim: Option<Trim>,
) -> Result<DeformationField, DisplacementError> {
    let mut field = gradient(measured, &LocalFit::linear(sigma), 1.0, trim.clone())?;
    let quadratic = at_edges(sigma);
    let widened = at_edges(EDGE_WIDENING * sigma);
    let grid = Grid::new(measured, 1.0)?;
    let (rows, cols) = kept_ranges(trim.as_ref(), grid.x.dim())?;
    let kinds = kinds(&grid.valid, quadratic.reach());
    let at_notches: Vec<_> = (field.x.indexed_iter())
        // Points which are dropped stay so.
        .filter(|(_, x)| x.is_finite())
        .map(|(at, _)| (at, (at.0 + rows.start, at.1 + cols.start)))
        .filter(|&(_, point)| kinds[point].is_some_and(EdgeKind::is_notch))
        .collect();
    let windows: Vec<_> = at_notches
        .into_par_iter()
        .filter_map(|(at, point)| {
            let fit = if is_outermost(&grid.valid, point) {
                &widened
            } else {
                &quadratic
            };
            Some((at, Window::new(fit, &grid, point)?))
        })
        .collect();
    let steps = field.deformation.time_steps.par_iter_mut();
    steps.zip(&measured.steps).for_each(|(f, (ux, uy))| {
        for (at, window) in &windows {
            let mut d = [0.0; 4];
            for (k, &[wx, wy]) in window.weights.iter().enumerate() {
                // Places without data have no weight.
                if wx != 0.0 || wy != 0.0 {
                    let place = [
                        window.first.0 + k / window.cols,
                        window.first.1 + k % window.cols,
                    ];
                    let (ux, uy) = (ux[place], uy[place]);
                    d[0] += wx * ux;
                    d[1] += wy * ux;
                    d[2] += wx * uy;
                    d[3] += wy * uy;
                }
            }
            f.set_point(at.0, at.1, [1.0 + d[0], d[1], d[2], 1.0 + d[3]]);
        }
    });
    Ok(field)
}

/// As [`fitted_fields`] with planes of width `sigma`, except where a notch or a hole cuts
/// the window ([`EdgeKind`]): there it is [`fitted_fields_at_edges`]. Straight sides and
/// loaded ends keep the planes.
pub fn fitted_fields_by_edge(
    measured: &Displacements,
    thickness: f64,
    sigma: f64,
    modes: Modes,
    trim: Option<Trim>,
    bending: Bending,
) -> Result<(SpecimenFields, ModesFound), DisplacementError> {
    let area = cell_areas(&measured.x, &measured.y, thickness, trim.as_ref())?;
    let fit = |trim| gradient_by_edge(measured, sigma, trim);
    let (mut field, bending) = without_bending(measured, thickness, bending, trim.as_ref(), fit)?;
    let modes = keep_modes(&mut field.deformation, modes)?;
    Ok((field.with_areas(area, bending), modes))
}

/// The gradient of [`fitted_fields_by_edge`], like [`fitted_gradient_at_edges`].
pub fn fitted_gradient_by_edge(
    measured: &Displacements,
    sigma: f64,
    modes: Modes,
    trim: Option<Trim>,
) -> Result<(DeformationField, ModesFound), DisplacementError> {
    let mut field = gradient_by_edge(measured, sigma, trim)?;
    let modes = keep_modes(&mut field.deformation, modes)?;
    Ok((field, modes))
}
