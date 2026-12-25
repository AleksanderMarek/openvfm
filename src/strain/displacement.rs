//! From measured displacements to the deformation gradient and point areas.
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
//! the smoothed displacement and its gradient. This is where nearly all of the
//! error which smoothing causes in the identified parameters comes from, and
//! [`crate::strain::local_fit`] avoids it.
//!
//! **Derivatives** are central differences. Next to the outline or a notch they
//! are one-sided, second order where two neighbours exist on that side and first
//! order otherwise. Without smoothing, a displacement field which is linear in
//! `X` is therefore differentiated exactly at every point.
//!
//! **Areas** ([`cell_areas`]) are those of rectangular cells whose sides lie
//! halfway between neighbouring points, times the thickness. Where a neighbour
//! is missing, at the outline or a notch, the cell reaches as far on that side
//! as on the other. A point there therefore gets a full cell, though the
//! material it stands for may be more or less. Like `F`, areas are computed on
//! the whole grid and trimmed afterwards.
//!
//! **Dropped points.** A point without a measured neighbour on either side along one
//! of the axes, at the tip of a ragged outline, has no derivative and no size there.
//! It is left out of the result: coordinates, `F` and area are NaN, so neither the
//! virtual work nor the height of the region counts it. Its displacement is still a
//! good measurement and serves the smoothing and the differences of its neighbours.
//! Dropping it therefore changes no other point, and leaves none without neighbours.
//!
//! **Bending.** With the displacement out of the plane ([`Displacements::uz`]) the functions
//! which know the thickness, [`specimen_fields`] and those of [`crate::strain::local_fit`], take
//! bending and twist out of `F` unless told not to, see [`crate::strain::bending`]. Those which
//! return `F` alone give that of the measured face.

use std::fmt;
use std::ops::Range;
use std::path::Path;

use ndarray::{Array2, Axis, s};
use rayon::prelude::*;

use crate::io::loaders::{LoadError, read_2d_array_from_csv};
use crate::models::{Coords, Gradient2D, GradientSeries};
use crate::strain::bending::{Bending, BendingFound, without_bending};
use crate::strain::filter::{Grid, Window, differences, differences_in_row};

/// Displacements on the DIC grid `[rows x columns]`. NaN outside the specimen.
#[derive(Clone)]
pub struct Displacements {
    /// Reference coordinates.
    pub x: Array2<f64>,
    pub y: Array2<f64>,
    /// `(ux, uy)` at each load step.
    pub steps: Vec<(Array2<f64>, Array2<f64>)>,
    /// Out of the plane, **positive towards the cameras**, at each load step, if stereo DIC
    /// measured it. Relative to axes which tilt with the sheet.
    pub uz: Option<Vec<Array2<f64>>>,
}

impl Displacements {
    /// Read `X.csv`, `Y.csv`, `Ux/<step>.csv` and `Uy/<step>.csv`, with steps
    /// numbered from 0, and `Uz/<step>.csv` if there is such a folder.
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
        let uz = if folder.join("Uz").is_dir() {
            if count("Uz")? != ntime {
                return Err(LoadError::inconsistent(
                    folder,
                    "Uz and Ux differ in number of steps",
                ));
            }
            let read = |t| read_2d_array_from_csv(&folder.join("Uz").join(format!("{t}.csv")));
            let uz = (0..ntime)
                .into_par_iter()
                .map(read)
                .collect::<Result<Vec<_>, LoadError>>()?;
            if uz.iter().any(|w| w.dim() != x.dim()) {
                return Err(LoadError::inconsistent(
                    folder,
                    "coordinates and Uz differ in shape",
                ));
            }
            Some(uz)
        } else {
            None
        };
        Ok(Self { x, y, steps, uz })
    }

    /// Subtract the mean of `unloaded`: displacements of the same points in images
    /// taken before loading, measured from the same reference image. What they show is
    /// the noise of the reference, which is otherwise in every load step alike. The mean
    /// of `n` images leaves `1 / n` of its variance, so a single one gains nothing.
    /// `uz` is treated alike if both have it, and stays as it is otherwise.
    pub fn subtract_unloaded(&mut self, unloaded: &Displacements) -> Result<(), DisplacementError> {
        let valid = measured_points(self)?;
        if measured_points(unloaded)? != valid {
            return Err(DisplacementError::Shape(
                "loaded and unloaded images need the same points",
            ));
        }
        let mut mean = [0, 1].map(|_| Array2::zeros(valid.dim()));
        for (ux, uy) in &unloaded.steps {
            mean[0] += ux;
            mean[1] += uy;
        }
        let count = unloaded.steps.len() as f64;
        let [x, y] = mean.map(|sum| sum / count);
        self.steps.par_iter_mut().for_each(|(ux, uy)| {
            *ux -= &x;
            *uy -= &y;
        });
        if let (Some(uz), Some(unloaded)) = (&mut self.uz, &unloaded.uz) {
            let mut mean = Array2::zeros(valid.dim());
            unloaded.iter().for_each(|w| mean += w);
            mean /= count;
            uz.par_iter_mut().for_each(|w| *w -= &mean);
        }
        Ok(())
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

    /// A window of `floor(6 sigma)` points, as in the MATLAB original. It is even for whole
    /// `sigma`, so it cannot be centred. Only to reproduce results of that program.
    pub fn off_centre(sigma: f64) -> Self {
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

impl Trim {
    /// `R0:R1,C0:C1`, 0-based, without R1 and C1. `None` if `text` is not that, with
    /// R0 < R1 and C0 < C1.
    pub fn parse(text: &str) -> Option<Self> {
        let range = |part: &str| {
            let (start, end) = part.split_once(':')?;
            let (start, end) = (start.trim().parse().ok()?, end.trim().parse().ok()?);
            (start < end).then_some(start..end)
        };
        let (rows, cols) = text.split_once(',')?;
        Some(Self {
            rows: range(rows)?,
            cols: range(cols)?,
        })
    }
}

/// `trim`, or the whole grid, less `count` measured rows at each loaded end: the first and
/// the last ones. The specimen goes on beyond them, and any region between two cuts across
/// the whole sheet is in equilibrium with the force, so this loses no internal work, unlike
/// the removal of points at free edges. With a trim after the fit, the removed rows still
/// help their neighbours, and the polynomial of [`crate::strain::bending`] uses them.
pub fn without_ends(
    x: &Array2<f64>,
    trim: Option<&Trim>,
    count: usize,
) -> Result<Trim, DisplacementError> {
    let (rows, cols) = kept_ranges(trim, x.dim())?;
    let measured = |&row: &usize| x.slice(s![row, cols.clone()]).iter().any(|x| x.is_finite());
    let first = rows.clone().find(measured);
    let last = rows.clone().rfind(measured);
    let kept = first
        .zip(last)
        .map(|(a, b)| a.saturating_add(count)..(b + 1).saturating_sub(count));
    match kept.filter(|kept| kept.len() > 1) {
        Some(rows) => Ok(Trim { rows, cols }),
        None => Err(DisplacementError::Options(
            "removing rows at the loaded ends leaves fewer than two",
        )),
    }
}

/// The default is no smoothing and no trimming.
#[derive(Clone, Debug, Default)]
pub struct GradientOptions {
    pub smoothing: Option<Smoothing>,
    pub spacing: Spacing,
    /// Applied after differentiation, so that the discarded points still
    /// contribute to their neighbours.
    pub trim: Option<Trim>,
    /// Only for [`specimen_fields`].
    pub bending: Bending,
}

/// The deformation gradient and the reference coordinates of its points.
#[derive(Clone)]
pub struct DeformationField {
    pub x: Array2<f64>,
    pub y: Array2<f64>,
    pub deformation: GradientSeries,
    /// Measured points inside the trim which have no result, as rows and columns of
    /// the whole grid.
    pub dropped: Vec<(usize, usize)>,
}

/// What an identification needs from the displacements of a test, besides the force.
pub struct SpecimenFields {
    pub coords: Coords,
    pub deformation: GradientSeries,
    /// As in [`DeformationField`].
    pub dropped: Vec<(usize, usize)>,
    /// `None` if nothing was removed.
    pub bending: Option<BendingFound>,
}

impl SpecimenFields {
    /// Area times thickness of the dropped points, taking for each the mean of the
    /// points which are kept. Also returned as a part of the whole.
    pub fn dropped_area(&self) -> (f64, f64) {
        let areas = self.coords.area.iter().filter(|a| a.is_finite());
        let (sum, count) = areas.fold((0.0, 0), |(sum, n), a| (sum + a, n + 1));
        let dropped = self.dropped.len() as f64;
        (
            dropped * sum / f64::from(count),
            dropped / (dropped + f64::from(count)),
        )
    }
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
        }
    }
}

impl std::error::Error for DisplacementError {}

/// Neighbours used by a difference along one axis, as offsets and weights:
/// `du/dX = sum w u / sum w X`.
type Stencil = [(isize, f64); 3];

/// How to differentiate along both axes. This depends on the coordinates only, so it
/// is shared by all load steps.
struct Differences {
    /// One over the distance between both neighbours along each axis. NaN without
    /// both.
    central: [Grid; 2],
    /// The points with a neighbour on one side only, and the axis.
    one_sided: Vec<OneSided>,
}

struct OneSided {
    point: (usize, usize),
    axis: usize,
    stencil: Stencil,
    length: f64,
}

/// `Axis(1)` runs along columns, `Axis(0)` along rows.
const AXES: [Axis; 2] = [Axis(1), Axis(0)];

/// The points with coordinates.
pub(crate) fn with_coordinates(x: &Array2<f64>, y: &Array2<f64>) -> Array2<bool> {
    ndarray::Zip::from(x)
        .and(y)
        .map_collect(|x, y| x.is_finite() && y.is_finite())
}

/// The point `offset` steps along `axis`, if it has coordinates.
fn neighbour(
    valid: &Array2<bool>,
    (row, col): (usize, usize),
    axis: Axis,
    offset: isize,
) -> Option<(usize, usize)> {
    let mut point = [row, col];
    point[axis.0] = point[axis.0].checked_add_signed(offset)?;
    let point = (point[0], point[1]);
    (valid.get(point) == Some(&true)).then_some(point)
}

/// Signed distances from the previous point and to the next one in coordinate
/// `i`, along its own axis.
fn gaps(
    coordinate: &Array2<f64>,
    valid: &Array2<bool>,
    point: (usize, usize),
    i: usize,
) -> [Option<f64>; 2] {
    let at = |k| neighbour(valid, point, AXES[i], k).map(|p| coordinate[p]);
    [
        at(-1).map(|low| coordinate[point] - low),
        at(1).map(|high| high - coordinate[point]),
    ]
}

/// The local grid pitch: the mean of the gaps which exist.
fn pitch(gaps: [Option<f64>; 2]) -> Option<f64> {
    match gaps {
        [Some(a), Some(b)] => Some(0.5 * (a + b)),
        [a, b] => a.or(b),
    }
}

/// Ranges to keep of a grid of `shape`.
/// The rows and columns of a grid of `shape` which `trim` keeps; an error if it reaches
/// outside.
pub fn kept_ranges(
    trim: Option<&Trim>,
    shape: (usize, usize),
) -> Result<(Range<usize>, Range<usize>), DisplacementError> {
    let (rows, cols) = match trim {
        Some(trim) => (trim.rows.clone(), trim.cols.clone()),
        None => (0..shape.0, 0..shape.1),
    };
    if rows.is_empty() || cols.is_empty() || rows.end > shape.0 || cols.end > shape.1 {
        return Err(DisplacementError::Options(
            "trim ranges must be non-empty and inside the grid",
        ));
    }
    Ok((rows, cols))
}

/// Whether a point has a measured neighbour along each axis.
fn has_neighbours(valid: &Array2<bool>, point: (usize, usize)) -> bool {
    let has = |axis, k| neighbour(valid, point, axis, k).is_some();
    AXES.into_iter().all(|axis| has(axis, -1) || has(axis, 1))
}

/// The points of a trimmed grid which have a result.
pub(crate) struct Kept {
    trim: Trim,
    /// Coordinates, NaN at all other points.
    x: Array2<f64>,
    y: Array2<f64>,
    dropped: Vec<(usize, usize)>,
}

impl Kept {
    /// Drop measured points which have no neighbour along an axis, or no derivatives
    /// according to `has_derivatives`. Fails if none is left.
    pub fn new(
        measured: &Displacements,
        valid: &Array2<bool>,
        trim: Trim,
        has_derivatives: impl Fn((usize, usize)) -> bool,
    ) -> Result<Self, DisplacementError> {
        let ranges = s![trim.rows.clone(), trim.cols.clone()];
        let [mut x, mut y] = [&measured.x, &measured.y].map(|c| c.slice(ranges).to_owned());
        let mut dropped = Vec::new();
        let mut left = 0;
        for (at, &ok) in valid.slice(ranges).indexed_iter() {
            let point = (at.0 + trim.rows.start, at.1 + trim.cols.start);
            if ok && has_neighbours(valid, point) && has_derivatives(point) {
                left += 1;
                continue;
            }
            x[at] = f64::NAN;
            y[at] = f64::NAN;
            if ok {
                dropped.push(point);
            }
        }
        if left == 0 {
            return Err(DisplacementError::Shape(
                "no point has enough measured neighbours along both axes",
            ));
        }
        Ok(Self {
            trim,
            x,
            y,
            dropped,
        })
    }

    /// The result, without `F` at the dropped points.
    pub fn field(self, mut time_steps: Vec<Gradient2D>) -> DeformationField {
        let (rows, cols) = (self.trim.rows, self.trim.cols);
        for f in &mut time_steps {
            for &(row, col) in &self.dropped {
                f.set_point(row - rows.start, col - cols.start, [f64::NAN; 4]);
            }
        }
        DeformationField {
            x: self.x,
            y: self.y,
            deformation: GradientSeries {
                time_steps,
                shape: (rows.len(), cols.len()),
            },
            dropped: self.dropped,
        }
    }
}

impl Differences {
    /// `valid` marks the points with coordinates.
    fn new(
        x: &Array2<f64>,
        y: &Array2<f64>,
        valid: &Array2<bool>,
        spacing: Spacing,
    ) -> Result<Self, DisplacementError> {
        let coordinates = [x, y];
        let mut central = [0, 1].map(|_| Grid::zeros(x.dim()));
        let [along_x, along_y] = &mut central;
        let one_sided = along_x
            .rows_mut()
            .zip(along_y.rows_mut())
            .enumerate()
            .collect::<Vec<_>>()
            .into_par_iter()
            .map(|(row, (along_x, along_y))| {
                along_x.fill(f64::NAN);
                along_y.fill(f64::NAN);
                let mut one_sided = Vec::new();
                for col in (0..x.ncols()).filter(|&col| valid[[row, col]]) {
                    let point = (row, col);
                    for (axis, central) in [&mut *along_x, &mut *along_y].into_iter().enumerate() {
                        let Some((stencil, length)) = stencil(coordinates, valid, point, axis)?
                        else {
                            continue;
                        };
                        let length = match spacing {
                            Spacing::PerAxis => length,
                            Spacing::Mean => mean_pitch(coordinates, valid, point)
                                .map_or(length, |mean| mean.copysign(length)),
                        };
                        if stencil == CENTRAL {
                            central[col] = 0.5 / length;
                        } else {
                            one_sided.push(OneSided {
                                point,
                                axis,
                                stencil,
                                length,
                            });
                        }
                    }
                }
                Ok(one_sided)
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self {
            central,
            one_sided: one_sided.into_iter().flatten().collect(),
        })
    }

    /// `F` of the points in the given ranges, from both displacement components.
    fn gradient(&self, u: &[Grid; 2], rows: &Range<usize>, cols: &Range<usize>) -> Gradient2D {
        let shape = (rows.len(), cols.len());
        let grid_rows = u[0].values.len() / u[0].stride;
        let mut line = vec![f64::NAN; u[0].cols];
        let mut component = |i: usize, axis: usize| {
            let (u, scale) = (&u[i], &self.central[axis]);
            let identity = f64::from(u8::from(i == axis));
            let mut values = Vec::with_capacity(shape.0 * shape.1);
            for row in rows.clone() {
                if axis == 0 {
                    differences_in_row(u.row(row), scale.row(row), identity, &mut line);
                    // Without both neighbours in the grid.
                    line[0] = f64::NAN;
                    line[u.cols - 1] = f64::NAN;
                } else if row > 0 && row + 1 < grid_rows {
                    let (low, high) = (u.row(row - 1), u.row(row + 1));
                    differences(low, high, scale.row(row), identity, &mut line);
                } else {
                    line.fill(f64::NAN);
                }
                values.extend_from_slice(&line[cols.clone()]);
            }
            for special in self.one_sided.iter().filter(|s| s.axis == axis) {
                let (row, col) = special.point;
                if !(rows.contains(&row) && cols.contains(&col)) {
                    continue;
                }
                let mut sum = 0.0;
                for (k, weight) in special.stencil {
                    let mut point = [row, col];
                    point[AXES[axis].0] = point[AXES[axis].0].wrapping_add_signed(k);
                    sum += weight * u.row(point[0])[point[1]];
                }
                values[(row - rows.start) * shape.1 + col - cols.start] =
                    identity + sum / special.length;
            }
            Array2::from_shape_vec(shape, values)
                .unwrap_or_else(|_| Array2::from_elem(shape, f64::NAN))
        };
        Gradient2D {
            c11: component(0, 0),
            c12: component(0, 1),
            c21: component(1, 0),
            c22: component(1, 1),
        }
    }
}

const CENTRAL: Stencil = [(1, 0.5), (-1, -0.5), (0, 0.0)];

/// The stencil of a point along axis `i`, and its signed length. `None` without a
/// neighbour.
fn stencil(
    coordinates: [&Array2<f64>; 2],
    valid: &Array2<bool>,
    point: (usize, usize),
    i: usize,
) -> Result<Option<(Stencil, f64)>, DisplacementError> {
    let has = |k| neighbour(valid, point, AXES[i], k).is_some();
    let stencil: Stencil = match (has(-1), has(1)) {
        (true, true) => CENTRAL,
        (false, true) if has(2) => [(0, -1.5), (1, 2.0), (2, -0.5)],
        (false, true) => [(0, -1.0), (1, 1.0), (0, 0.0)],
        (true, false) if has(-2) => [(0, 1.5), (-1, -2.0), (-2, 0.5)],
        (true, false) => [(0, 1.0), (-1, -1.0), (0, 0.0)],
        (false, false) => return Ok(None),
    };
    let [own, other] = [coordinates[i], coordinates[1 - i]].map(|c| {
        let terms = stencil.iter().filter(|(_, w)| *w != 0.0);
        terms
            .filter_map(|&(k, w)| Some(w * c[neighbour(valid, point, AXES[i], k)?]))
            .sum::<f64>()
    });
    // The other coordinate must not change along this axis.
    if !(own.is_finite() && own != 0.0 && other.abs() <= 1e-3 * own.abs()) {
        let (row, col) = point;
        return Err(DisplacementError::Grid { row, col });
    }
    Ok(Some((stencil, own)))
}

/// The length of [`Spacing::Mean`].
fn mean_pitch(
    coordinates: [&Array2<f64>; 2],
    valid: &Array2<bool>,
    point: (usize, usize),
) -> Option<f64> {
    let along = |i: usize| pitch(gaps(coordinates[i], valid, point, i)).map(f64::abs);
    match (along(0), along(1)) {
        (Some(a), Some(b)) => Some(0.5 * (a + b)),
        (a, b) => a.or(b),
    }
}

/// The grids agree and there are load steps.
pub(crate) fn check_shapes(measured: &Displacements) -> Result<(), DisplacementError> {
    let Displacements { x, y, steps, uz } = measured;
    let shape = x.dim();
    let differs = |(ux, uy): &(Array2<f64>, Array2<f64>)| ux.dim() != shape || uy.dim() != shape;
    if y.dim() != shape || steps.iter().any(differs) {
        return Err(DisplacementError::Shape("coordinates and displacements"));
    }
    if steps.is_empty() {
        return Err(DisplacementError::Shape("no load steps"));
    }
    if let Some(uz) = uz
        && (uz.len() != steps.len() || uz.iter().any(|w| w.dim() != shape))
    {
        return Err(DisplacementError::Shape(
            "displacements in the plane and out of it",
        ));
    }
    Ok(())
}

/// The first point in `valid` without a displacement at `step`.
fn unmeasured(measured: &Displacements, valid: &Array2<bool>, step: usize) -> DisplacementError {
    let (ux, uy) = &measured.steps[step];
    let missing = valid
        .indexed_iter()
        .find(|&(p, &ok)| ok && !(ux[p].is_finite() && uy[p].is_finite()));
    let (row, col) = missing.map_or((0, 0), |(point, _)| point);
    DisplacementError::Unmeasured { step, row, col }
}

/// Both displacement components times `weight`, which is positive at the `valid`
/// points and zero elsewhere. Fails if one of the points has no displacement.
pub(crate) fn weighted_step(
    measured: &Displacements,
    valid: &Array2<bool>,
    weight: &Grid,
    step: usize,
    fields: &mut [Grid; 2],
) -> Result<(), DisplacementError> {
    let (ux, uy) = &measured.steps[step];
    let [x, y] = fields;
    if x.fill_weighted(ux, weight) & y.fill_weighted(uy, weight) {
        Ok(())
    } else {
        Err(unmeasured(measured, valid, step))
    }
}

/// The points with coordinates, once the grids agree and every such point has a
/// displacement at every step.
pub(crate) fn measured_points(measured: &Displacements) -> Result<Array2<bool>, DisplacementError> {
    check_shapes(measured)?;
    let valid = with_coordinates(&measured.x, &measured.y);
    let complete = |(ux, uy): &(Array2<f64>, Array2<f64>)| {
        let points = valid.iter().zip(ux).zip(uy);
        points.fold(true, |all, ((ok, ux), uy)| {
            all & (!ok | (ux.is_finite() & uy.is_finite()))
        })
    };
    match measured.steps.par_iter().position_first(|u| !complete(u)) {
        Some(step) => Err(unmeasured(measured, &valid, step)),
        None => Ok(valid),
    }
}

/// `F = I + du/dX` at every load step. NaN where `X` or `Y` is NaN, and at points
/// which are dropped.
pub fn deformation_gradient(
    measured: &Displacements,
    options: &GradientOptions,
) -> Result<DeformationField, DisplacementError> {
    check_shapes(measured)?;
    let (x, y) = (&measured.x, &measured.y);
    let shape = x.dim();
    let valid = with_coordinates(x, y);
    let (rows, cols) = kept_ranges(options.trim.as_ref(), shape)?;
    let weights = options.smoothing.map(Smoothing::weights).transpose()?;
    let differences = Differences::new(x, y, &valid, options.spacing)?;
    let trim = Trim {
        rows: rows.clone(),
        cols: cols.clone(),
    };
    let kept = Kept::new(measured, &valid, trim, |_| true)?;

    let mask = Grid::from_array(&valid.mapv(|ok| f64::from(u8::from(ok))));
    // The window, and one over the part of it which lies on measured points.
    let smoothing = weights.map(|weights| {
        let window = Window::new(&weights, shape);
        let mut scale = Grid::zeros(shape);
        window.apply(&mask, None, 0..shape.0, &mut scale);
        for (scale, mask) in scale.values.iter_mut().zip(mask.values.iter()) {
            *scale = if *mask > 0.0 { 1.0 / *scale } else { 0.0 };
        }
        (window, scale)
    });
    // Rows which the differences need.
    let needed = rows.start.saturating_sub(2)..(rows.end + 2).min(shape.0);
    let buffers = || [0; 2].map(|_| [0; 2].map(|_| Grid::zeros(shape)));
    let time_steps = (0..measured.steps.len())
        .into_par_iter()
        .map_init(buffers, |[fields, smoothed], step| {
            weighted_step(measured, &valid, &mask, step, fields)?;
            let u = match &smoothing {
                Some((window, scale)) => {
                    for (field, smoothed) in fields.iter().zip(&mut *smoothed) {
                        window.apply(field, Some(scale), needed.clone(), smoothed);
                    }
                    &*smoothed
                }
                None => &*fields,
            };
            Ok(differences.gradient(u, &rows, &cols))
        })
        // The first load step with an error reports it.
        .collect::<Vec<_>>()
        .into_iter()
        .collect::<Result<_, _>>()?;
    Ok(kept.field(time_steps))
}

/// The area each point stands for, times `thickness`, trimmed to `trim`. NaN
/// where `X` or `Y` is NaN, and at points which are dropped. See the module
/// documentation for the cells.
pub fn cell_areas(
    x: &Array2<f64>,
    y: &Array2<f64>,
    thickness: f64,
    trim: Option<&Trim>,
) -> Result<Array2<f64>, DisplacementError> {
    if y.dim() != x.dim() {
        return Err(DisplacementError::Shape("X and Y"));
    }
    if !(thickness > 0.0 && thickness.is_finite()) {
        return Err(DisplacementError::Options(
            "thickness must be positive and finite",
        ));
    }
    let (rows, cols) = kept_ranges(trim, x.dim())?;
    let valid = with_coordinates(x, y);
    let mut areas = Array2::from_elem((rows.len(), cols.len()), f64::NAN);
    for ((r, c), area) in areas.indexed_iter_mut() {
        let point = (r + rows.start, c + cols.start);
        if !(valid[point] && has_neighbours(&valid, point)) {
            continue;
        }
        let (row, col) = point;
        let side = |own, other, i| {
            let along = gaps(own, &valid, point, i);
            let across = gaps(other, &valid, point, i);
            // Cells need a grid aligned with the axes, whose coordinate does
            // not stand still or turn back.
            let aligned = along.into_iter().zip(across).all(|gaps| match gaps {
                (Some(a), Some(o)) => a != 0.0 && o.abs() <= 1e-3 * a.abs(),
                _ => true,
            });
            if !aligned || matches!(along, [Some(a), Some(b)] if a * b < 0.0) {
                return Err(DisplacementError::Grid { row, col });
            }
            Ok(pitch(along).map_or(f64::NAN, f64::abs))
        };
        *area = side(x, y, 0)? * side(y, x, 1)? * thickness;
    }
    Ok(areas)
}

/// An ellipse cut out of the sheet: a hole, or a notch if it crosses a side. Lengths in mm,
/// `angle` in degrees from x towards y.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cut {
    pub centre: [f64; 2],
    pub radii: [f64; 2],
    pub angle: f64,
}

/// A sheet with parallel sides along y, less cuts.
#[derive(Clone, Debug, PartialEq)]
pub struct Outline {
    /// x of the two sides, the smaller one first.
    pub sides: [f64; 2],
    pub cuts: Vec<Cut>,
}

impl Outline {
    pub fn contains(&self, x: f64, y: f64) -> bool {
        let outside = |cut: &Cut| {
            let (sin, cos) = cut.angle.to_radians().sin_cos();
            let (dx, dy) = (x - cut.centre[0], y - cut.centre[1]);
            let along = (cos * dx + sin * dy) / cut.radii[0];
            let across = (cos * dy - sin * dx) / cut.radii[1];
            along * along + across * across > 1.0
        };
        self.sides[0] < x && x < self.sides[1] && self.cuts.iter().all(outside)
    }
}

/// As [`cell_areas`] on the whole grid, with the true area of the cells which `outline`
/// cuts. Material in cells without a measured point is counted at the nearest measured
/// point, along the row if several are equally near, up to two points away.
///
/// The grid needs constant pitch. `outline` is in the coordinates of the grid, so an error
/// of its place or size goes straight into the areas: 0.1 mm of width in 23 mm are 0.4%.
pub fn cell_areas_within(
    x: &Array2<f64>,
    y: &Array2<f64>,
    thickness: f64,
    outline: &Outline,
) -> Result<Array2<f64>, DisplacementError> {
    /// Samples along a side of a cell.
    const SAMPLES: usize = 40;
    let whole = cell_areas(x, y, thickness, None)?;
    // Position of the first line and pitch, from the lines which have points.
    let lines = |of: &Array2<f64>, axis: Axis| {
        let known: Vec<(usize, f64)> = (of.axis_iter(axis).enumerate())
            .filter_map(|(i, line)| Some((i, *line.iter().find(|v| v.is_finite())?)))
            .collect();
        let (&(i, a), &(j, b)) = known.first().zip(known.last())?;
        let pitch = (b - a) / (j as f64 - i as f64);
        let straight = |&(k, v): &(usize, f64)| {
            (v - a - (k as f64 - i as f64) * pitch).abs() < 1e-3 * pitch.abs()
        };
        (i != j && known.iter().all(straight)).then_some((a - i as f64 * pitch, pitch))
    };
    let constant = DisplacementError::Options("true areas need a grid of constant pitch");
    let (x0, dx) = lines(x, Axis(1)).ok_or(constant.clone())?;
    let (y0, dy) = lines(y, Axis(0)).ok_or(constant)?;
    let cell = (dx * dy).abs() * thickness;
    let part = |row: usize, col: usize| {
        let place = |i: usize, k: usize| i as f64 + (k as f64 + 0.5) / SAMPLES as f64 - 0.5;
        let samples = (0..SAMPLES).flat_map(|i| (0..SAMPLES).map(move |j| (i, j)));
        let inside = samples
            .filter(|&(i, j)| outline.contains(x0 + dx * place(col, j), y0 + dy * place(row, i)));
        inside.count() as f64 / (SAMPLES * SAMPLES) as f64
    };
    let mut near: Vec<(isize, isize)> = (-2..=2)
        .flat_map(|i| (-2..=2).map(move |j| (i, j)))
        .collect();
    near.sort_by_key(|(i, j)| (i * i + j * j, i.abs()));
    let mut areas = whole.mapv(|a| if a.is_finite() { 0.0 } else { f64::NAN });
    for (row, col) in ndarray::indices(x.dim()) {
        let area = cell * part(row, col);
        if area == 0.0 {
            continue;
        }
        let owner = near.iter().find_map(|&(i, j)| {
            let at = (row.checked_add_signed(i)?, col.checked_add_signed(j)?);
            areas.get(at).is_some_and(|a| a.is_finite()).then_some(at)
        });
        if let Some(owner) = owner {
            areas[owner] += area;
        }
    }
    Ok(areas)
}

/// Coordinates, areas and the deformation gradient of a test, from which
/// [`crate::fast::Problem::large_deformation`] identifies it with the force.
/// `options.trim` applies to all three. Without bending, by `options.bending`.
pub fn specimen_fields(
    measured: &Displacements,
    thickness: f64,
    options: &GradientOptions,
) -> Result<SpecimenFields, DisplacementError> {
    let area = cell_areas(&measured.x, &measured.y, thickness, options.trim.as_ref())?;
    let trim = options.trim.as_ref();
    let gradient = |trim| {
        let options = GradientOptions {
            trim,
            ..options.clone()
        };
        deformation_gradient(measured, &options)
    };
    let (field, bending) = without_bending(measured, thickness, options.bending, trim, gradient)?;
    Ok(field.with_areas(area, bending))
}

impl DeformationField {
    pub(crate) fn with_areas(
        self,
        area: Array2<f64>,
        bending: Option<BendingFound>,
    ) -> SpecimenFields {
        SpecimenFields {
            coords: Coords::from_arrays(self.x, self.y, area),
            deformation: self.deformation,
            dropped: self.dropped,
            bending,
        }
    }
}
