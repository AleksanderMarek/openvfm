//! From measured displacements to the deformation gradient.
//!
//! DIC gives the displacement `u` of points on a grid with reference coordinates
//! `X`. At each load step `u` is smoothed, differentiated to `F = I + du/dX`,
//! and trimmed, in that order. The grid must be aligned with the axes: `X` varies
//! along columns and `Y` along rows, in either direction.
//!
//! **Smoothing** is a normalised Gaussian convolution: points outside the
//! specimen or the array have no weight, and the remaining weights are rescaled.
//! An affine displacement field keeps its gradient where the whole window lies
//! on measured points. Nearer to an edge the window is one-sided, which biases
//! the smoothed displacement and its gradient.
//!
//! **Derivatives** are central differences. Next to the outline or a notch they
//! are one-sided, second order where two neighbours exist on that side and first
//! order otherwise. Without smoothing, a displacement field which is linear in
//! `X` is therefore differentiated exactly at every point.

use std::fmt;
use std::ops::Range;
use std::path::Path;

use ndarray::{Array2, ArrayView1, ArrayViewMut1, Axis, s};
use rayon::prelude::*;

use crate::loaders::{LoadError, read_2d_array_from_csv};
use crate::models::{Gradient2D, GradientSeries};

/// Displacements on the DIC grid `[rows x columns]`. NaN outside the specimen.
#[derive(Clone)]
pub struct Displacements {
    /// Reference coordinates.
    pub x: Array2<f64>,
    pub y: Array2<f64>,
    /// `(ux, uy)` at each load step.
    pub steps: Vec<(Array2<f64>, Array2<f64>)>,
}

impl Displacements {
    /// Read `X.csv`, `Y.csv`, `Ux/<step>.csv` and `Uy/<step>.csv`, with steps
    /// numbered from 0.
    pub fn from_folder(folder: &Path) -> Result<Self, LoadError> {
        let x = read_2d_array_from_csv(&folder.join("X.csv"))?;
        let y = read_2d_array_from_csv(&folder.join("Y.csv"))?;
        let count = |name: &str| {
            let dir = folder.join(name);
            let entries = std::fs::read_dir(&dir).map_err(|e| LoadError::io(&dir, e))?;
            Ok::<_, LoadError>(
                entries
                    .flatten()
                    .filter(|e| e.path().extension().is_some_and(|x| x == "csv"))
                    .count(),
            )
        };
        let ntime = count("Ux")?;
        if ntime == 0 || count("Uy")? != ntime {
            return Err(LoadError::inconsistent(
                folder,
                "Ux and Uy need the same, non-zero number of steps",
            ));
        }
        let steps = (0..ntime)
            .into_par_iter()
            .map(|t| {
                let file = |name: &str| folder.join(name).join(format!("{t}.csv"));
                Ok((
                    read_2d_array_from_csv(&file("Ux"))?,
                    read_2d_array_from_csv(&file("Uy"))?,
                ))
            })
            .collect::<Result<Vec<_>, LoadError>>()?;
        let shapes_agree = y.dim() == x.dim()
            && steps
                .iter()
                .all(|(ux, uy)| ux.dim() == x.dim() && uy.dim() == x.dim());
        if !shapes_agree {
            return Err(LoadError::inconsistent(
                folder,
                "coordinate and displacement grids differ in shape",
            ));
        }
        Ok(Self { x, y, steps })
    }
}

/// Gaussian smoothing of each displacement component in space.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Smoothing {
    /// Standard deviation, in grid points.
    pub sigma: f64,
    /// Width of the square window, in grid points.
    ///
    /// An odd window is centred on the point. An even one cannot be: it reaches
    /// `window / 2` points towards higher indices and one less towards lower
    /// ones, as MATLAB's `conv2(..., 'same')` does, so each result belongs half
    /// a grid point further along both axes than where it is stored.
    pub window: usize,
}

impl Smoothing {
    /// Centred window of `2 ceil(3 sigma) + 1` points. Use this for new data.
    pub fn centred(sigma: f64) -> Self {
        Self {
            sigma,
            window: 2 * (3.0 * sigma).ceil() as usize + 1,
        }
    }

    /// The window of the MATLAB original, `floor(6 sigma)` points, which is even
    /// for whole `sigma`. For comparison with its results.
    pub fn matlab(sigma: f64) -> Self {
        Self {
            sigma,
            window: (6.0 * sigma).floor() as usize,
        }
    }

    /// One-dimensional weights, where `weights[k]` belongs to the point at
    /// offset `window / 2 - k`. The 2D window is their outer product.
    fn weights(self) -> Result<Vec<f64>, DisplacementError> {
        if !(self.sigma > 0.0 && self.sigma.is_finite()) || self.window == 0 {
            return Err(DisplacementError::Options(
                "smoothing needs sigma > 0 and a window of at least one point",
            ));
        }
        let middle = 0.5 * (self.window - 1) as f64;
        let weights: Vec<f64> = (0..self.window)
            .map(|k| (-0.5 * ((k as f64 - middle) / self.sigma).powi(2)).exp())
            .collect();
        let sum: f64 = weights.iter().sum();
        if sum > 0.0 {
            Ok(weights.into_iter().map(|w| w / sum).collect())
        } else {
            Err(DisplacementError::Options(
                "smoothing sigma is too small for its window",
            ))
        }
    }
}

/// The length which a difference of displacements is divided by.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Spacing {
    /// The difference of the coordinate along the same axis.
    #[default]
    PerAxis,
    /// As in the MATLAB original: one length for both axes at each point, the
    /// mean of the two local grid pitches.
    Mean,
}

/// Rows and columns to keep, as 0-based half-open ranges.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Trim {
    pub rows: Range<usize>,
    pub cols: Range<usize>,
}

/// The default is no smoothing and no trimming.
#[derive(Clone, Debug, Default)]
pub struct GradientOptions {
    pub smoothing: Option<Smoothing>,
    pub spacing: Spacing,
    /// Applied after differentiation, so that the discarded points still
    /// contribute to their neighbours.
    pub trim: Option<Trim>,
}

/// The deformation gradient and the reference coordinates of its points.
#[derive(Clone)]
pub struct DeformationField {
    pub x: Array2<f64>,
    pub y: Array2<f64>,
    pub deformation: GradientSeries,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum DisplacementError {
    Options(&'static str),
    /// Grids disagree, are too small, or there are no load steps.
    Shape(&'static str),
    /// The grid is not aligned with the axes, or coordinates do not change
    /// from one point to the next.
    Grid {
        row: usize,
        col: usize,
    },
    /// A point which has coordinates has no displacement at this step.
    Unmeasured {
        step: usize,
        row: usize,
        col: usize,
    },
    /// A point to keep has no measured neighbour along one of the axes.
    Isolated {
        row: usize,
        col: usize,
    },
}

impl fmt::Display for DisplacementError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Options(what) => write!(f, "{what}"),
            Self::Shape(what) => write!(f, "shape mismatch: {what}"),
            Self::Grid { row, col } => write!(
                f,
                "coordinates at row {row}, column {col} do not form a grid \
                 aligned with the axes"
            ),
            Self::Unmeasured { step, row, col } => write!(
                f,
                "no displacement at step {step}, row {row}, column {col}, \
                 which has coordinates"
            ),
            Self::Isolated { row, col } => write!(
                f,
                "row {row}, column {col} has no measured neighbour to \
                 differentiate with; trim it or remove the point"
            ),
        }
    }
}

impl std::error::Error for DisplacementError {}

/// Neighbours used by a difference along one axis, as offsets and weights:
/// `du/dX = sum w u / sum w X`.
type Stencil = [(isize, f64); 3];

/// The stencils of every point along columns (for `d/dX`) and rows (for
/// `d/dY`), with the length each divides by. They depend on the coordinates
/// only, so they are shared by all load steps.
struct Differences {
    along: [Array2<Option<(Stencil, f64)>>; 2],
}

/// `Axis(1)` runs along columns, `Axis(0)` along rows.
const AXES: [Axis; 2] = [Axis(1), Axis(0)];

impl Differences {
    /// `valid` marks the points with coordinates.
    fn new(
        x: &Array2<f64>,
        y: &Array2<f64>,
        valid: &Array2<bool>,
        spacing: Spacing,
    ) -> Result<Self, DisplacementError> {
        let neighbour = |(row, col): (usize, usize), axis: Axis, offset: isize| {
            let mut point = [row, col];
            point[axis.0] = point[axis.0].checked_add_signed(offset)?;
            let point = (point[0], point[1]);
            (valid.get(point) == Some(&true)).then_some(point)
        };
        let coordinates = [x, y];
        // Signed length of each stencil, along its own axis.
        let mut along = [0, 1].map(|_| Array2::from_elem(x.dim(), None));
        for ((row, col), &is_valid) in valid.indexed_iter() {
            if !is_valid {
                continue;
            }
            for (i, axis) in AXES.into_iter().enumerate() {
                let has = |k| neighbour((row, col), axis, k).is_some();
                let stencil: Stencil = match (has(-1), has(1)) {
                    (true, true) => [(1, 0.5), (-1, -0.5), (0, 0.0)],
                    (false, true) if has(2) => [(0, -1.5), (1, 2.0), (2, -0.5)],
                    (false, true) => [(0, -1.0), (1, 1.0), (0, 0.0)],
                    (true, false) if has(-2) => [(0, 1.5), (-1, -2.0), (-2, 0.5)],
                    (true, false) => [(0, 1.0), (-1, -1.0), (0, 0.0)],
                    (false, false) => continue,
                };
                let [own, other] = [coordinates[i], coordinates[1 - i]].map(|c| {
                    let terms = stencil.iter().filter(|(_, w)| *w != 0.0);
                    terms
                        .filter_map(|&(k, w)| Some(w * c[neighbour((row, col), axis, k)?]))
                        .sum::<f64>()
                });
                // The other coordinate must not change along this axis.
                if !(own.is_finite() && own != 0.0 && other.abs() <= 1e-3 * own.abs()) {
                    return Err(DisplacementError::Grid { row, col });
                }
                along[i][[row, col]] = Some((stencil, own));
            }
        }
        if spacing == Spacing::Mean {
            Self::use_mean_pitch(&mut along, coordinates, neighbour);
        }
        Ok(Self { along })
    }

    /// Replace each length by the MATLAB one, keeping its sign. The pitch is the
    /// central difference of the coordinate, or a first order one-sided one.
    fn use_mean_pitch(
        along: &mut [Array2<Option<(Stencil, f64)>>; 2],
        coordinates: [&Array2<f64>; 2],
        neighbour: impl Fn((usize, usize), Axis, isize) -> Option<(usize, usize)>,
    ) {
        let pitch = |point: (usize, usize), i: usize| {
            let c = coordinates[i];
            let at = |k| neighbour(point, AXES[i], k).map(|p| c[p]);
            match (at(-1), at(1)) {
                (Some(low), Some(high)) => Some(0.5 * (high - low)),
                (None, Some(high)) => Some(high - c[point]),
                (Some(low), None) => Some(c[point] - low),
                (None, None) => None,
            }
        };
        for point in ndarray::indices(coordinates[0].dim()) {
            let (px, py) = (pitch(point, 0), pitch(point, 1));
            let mean = match (px, py) {
                (Some(a), Some(b)) => 0.5 * (a.abs() + b.abs()),
                (Some(a), None) | (None, Some(a)) => a.abs(),
                (None, None) => continue,
            };
            for (lengths, pitch) in along.iter_mut().zip([px, py]) {
                if let (Some((_, length)), Some(pitch)) = (&mut lengths[point], pitch) {
                    *length = mean.copysign(pitch);
                }
            }
        }
    }

    /// `du/dX` (`i = 0`) or `du/dY` (`i = 1`). `None` without a neighbour.
    fn derivative(&self, u: &Array2<f64>, (row, col): (usize, usize), i: usize) -> Option<f64> {
        let (stencil, length) = self.along[i][[row, col]]?;
        let sum: f64 = stencil
            .iter()
            .filter(|(_, weight)| *weight != 0.0)
            .map(|&(k, weight)| {
                let mut point = [row, col];
                point[AXES[i].0] = point[AXES[i].0].wrapping_add_signed(k);
                weight * u[point]
            })
            .sum();
        Some(sum / length)
    }
}

/// Add the convolution of `input` with `weights` to `output`. Values outside the
/// array count as zero.
fn convolve_line(input: ArrayView1<f64>, weights: &[f64], mut output: ArrayViewMut1<f64>) {
    let half = weights.len() / 2;
    for (i, out) in output.iter_mut().enumerate() {
        *out = weights
            .iter()
            .enumerate()
            .filter_map(|(k, w)| Some(w * input.get((i + half).checked_sub(k)?)?))
            .sum();
    }
}

/// Convolve with the outer product of `weights` with itself, one axis at a time.
fn convolve(values: &Array2<f64>, weights: &[f64]) -> Array2<f64> {
    AXES.into_iter().fold(values.clone(), |input, axis| {
        let mut output = Array2::zeros(input.dim());
        for (line, out) in input.lanes(axis).into_iter().zip(output.lanes_mut(axis)) {
            convolve_line(line, weights, out);
        }
        output
    })
}

/// Normalised convolution over the `valid` points. NaN elsewhere.
fn smooth(u: &Array2<f64>, valid: &Array2<bool>, weights: &[f64]) -> Array2<f64> {
    let mut values = u.clone();
    values.zip_mut_with(valid, |v, &ok| *v = if ok { *v } else { 0.0 });
    let weight = convolve(&valid.mapv(|ok| f64::from(u8::from(ok))), weights);
    let mut smoothed = convolve(&values, weights) / &weight;
    smoothed.zip_mut_with(valid, |v, &ok| *v = if ok { *v } else { f64::NAN });
    smoothed
}

/// `F = I + du/dX` at every load step. NaN where `X` or `Y` is NaN.
pub fn deformation_gradient(
    measured: &Displacements,
    options: &GradientOptions,
) -> Result<DeformationField, DisplacementError> {
    let (x, y) = (&measured.x, &measured.y);
    let shape = x.dim();
    let steps = &measured.steps;
    if y.dim() != shape
        || steps
            .iter()
            .any(|(ux, uy)| ux.dim() != shape || uy.dim() != shape)
    {
        return Err(DisplacementError::Shape("coordinates and displacements"));
    }
    if steps.is_empty() {
        return Err(DisplacementError::Shape("no load steps"));
    }
    let Trim { rows, cols } = options.trim.clone().unwrap_or(Trim {
        rows: 0..shape.0,
        cols: 0..shape.1,
    });
    if rows.is_empty() || cols.is_empty() || rows.end > shape.0 || cols.end > shape.1 {
        return Err(DisplacementError::Options(
            "trim ranges must be non-empty and inside the grid",
        ));
    }
    let weights = options.smoothing.map(Smoothing::weights).transpose()?;

    let valid = ndarray::Zip::from(x)
        .and(y)
        .map_collect(|x, y| x.is_finite() && y.is_finite());
    for (step, (ux, uy)) in steps.iter().enumerate() {
        let missing = valid
            .indexed_iter()
            .find(|&(p, &ok)| ok && !(ux[p].is_finite() && uy[p].is_finite()));
        if let Some(((row, col), _)) = missing {
            return Err(DisplacementError::Unmeasured { step, row, col });
        }
    }
    let differences = Differences::new(x, y, &valid, options.spacing)?;
    let kept = s![rows.clone(), cols.clone()];
    let isolated = valid.slice(kept).indexed_iter().find_map(|((r, c), &ok)| {
        let (row, col) = (r + rows.start, c + cols.start);
        let lacks = |i: usize| differences.along[i][[row, col]].is_none();
        (ok && (lacks(0) || lacks(1))).then_some(DisplacementError::Isolated { row, col })
    });
    if let Some(error) = isolated {
        return Err(error);
    }

    let out_shape = (rows.len(), cols.len());
    let time_steps = steps
        .par_iter()
        .map(|(ux, uy)| {
            let [ux, uy] = [ux, uy].map(|u| match &weights {
                Some(weights) => smooth(u, &valid, weights),
                None => u.clone(),
            });
            let mut f = Gradient2D::uniform(out_shape.0, out_shape.1, [f64::NAN; 4]);
            for (r, c) in (0..out_shape.0).flat_map(|r| (0..out_shape.1).map(move |c| (r, c))) {
                let point = (r + rows.start, c + cols.start);
                if !valid[point] {
                    continue;
                }
                let d = |u, i| differences.derivative(u, point, i).unwrap_or(f64::NAN);
                let components = [1.0 + d(&ux, 0), d(&ux, 1), d(&uy, 0), 1.0 + d(&uy, 1)];
                f.set_point(r, c, components);
            }
            f
        })
        .collect();
    Ok(DeformationField {
        x: x.slice(kept).to_owned(),
        y: y.slice(kept).to_owned(),
        deformation: GradientSeries {
            time_steps,
            shape: out_shape,
        },
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn convolution_is_placed_as_matlab_same() {
        // conv([0 0 1 0 0], [a b], 'same') is [0 a b 0 0] shifted: MATLAB keeps
        // the full convolution from index len / 2.
        let impulse = ndarray::arr1(&[0.0, 0.0, 1.0, 0.0, 0.0]);
        let mut out = ndarray::Array1::zeros(5);
        convolve_line(impulse.view(), &[2.0, 3.0], out.view_mut());
        assert_eq!(out.to_vec(), [0.0, 2.0, 3.0, 0.0, 0.0]);
        convolve_line(impulse.view(), &[2.0, 3.0, 4.0], out.view_mut());
        assert_eq!(out.to_vec(), [0.0, 2.0, 3.0, 4.0, 0.0]);
    }
}
