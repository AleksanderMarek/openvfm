//! Bending and twist of the sheet, taken out of the measured deformation gradient.
//!
//! Stereo DIC sees one face of the sheet, half a thickness from its middle. Where the
//! sheet is curved, the strain of that face is not the mean over the thickness, which
//! plane stress and the force need. With the normals staying normal,
//!
//! `u_face = u_mid - (h / 2) grad w`, so `F_mid = F_face + (h / 2) w,ij`
//!
//! for all four in-plane components; the twist `w,12` goes to both `F12` and `F21`. `W` is
//! the displacement out of the plane, **positive towards the cameras**, which see the face
//! on that side.
//!
//! **Curvature** comes from one polynomial in X and Y fitted by least squares to `W` of
//! the whole specimen, in each image anew ([`Surfaces::fit`]). `W` of a bent sheet is smooth
//! and its second derivatives amplify noise, so a global polynomial of low order suits
//! better than local fits. A rigid motion is constant and linear in X and Y, and so has no
//! curvature. Use axes which tilt with the sheet all the same: `F` needs them.
//!
//! **Thinning is not bending.** The face also recedes where the sheet thins, by
//! `(t / 2) (1 - 1 / J)` with `J` the in-plane determinant of `F`, at constant volume. This
//! is added to `W` before the fit; without it a neck looks like curvature. The same holds
//! for errors of `J`, which smoothing makes near notches, whereas its noise hardly matters:
//! 4e-4 in `J` are 0.3 micrometres, less than the noise of `W`. So `J` comes from narrow
//! local planes ([`THINNING_SIGMA`]), however `F` is computed.
//!
//! **Thickness.** `t` is that before loading, and `h = t / J` the current one, at each
//! point. Derivatives are with respect to undeformed coordinates.
//!
//! **What is neglected**: `F^-T` between the slope in current and undeformed coordinates,
//! gradients of `h` times slopes, both of the order of strain times the correction;
//! elastic thinning is taken as volume preserving; and `J` is that of the face, with its
//! bending strain, which costs up to 3% of the correction in `tests/bending.rs`.

use ndarray::{Array2, s};
use rayon::prelude::*;

use crate::models::{Gradient2D, GradientSeries};
use crate::strain::displacement::{
    DeformationField, DisplacementError, Displacements, Trim, kept_ranges,
};
use crate::strain::local_fit::plane_fit;

/// What to do with bending strain, where the data have the displacement out of the plane.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Bending {
    /// Identify from the strain of the measured face.
    Keep,
    /// Take it out, with a polynomial of this total order, from 2 to 10.
    Remove { order: usize },
}

impl Bending {
    /// The user's choice, see "Bending" in `docs/agents/records/bending.md`.
    pub const DEFAULT_ORDER: usize = 3;
}

impl Default for Bending {
    fn default() -> Self {
        Self::Remove {
            order: Self::DEFAULT_ORDER,
        }
    }
}

/// What was removed.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BendingFound {
    pub order: usize,
    /// Largest absolute bending strain at the surface along X or Y, `(h / 2) w,11` or
    /// `(h / 2) w,22`, over the points of the result and all load steps.
    pub bending: f64,
    /// The same for the tensor shear strain of twist, `(h / 2) w,12`.
    pub twist: f64,
    /// RMS of the residual of the fit to `W`, over all points and steps, in mm.
    pub residual: f64,
}

/// Products of Legendre polynomials in X and Y, both scaled to run from -1 to 1.
#[derive(Clone)]
struct Basis {
    order: usize,
    centre: [f64; 2],
    scale: [f64; 2],
}

/// Values, first and second derivatives of the Legendre polynomials up to `order`.
fn legendre(order: usize, x: f64) -> [Vec<f64>; 3] {
    let [mut p, mut d, mut dd] = [0; 3].map(|_| vec![0.0; order + 1]);
    p[0] = 1.0;
    for n in 1..=order {
        let (a, b) = ((2 * n - 1) as f64 / n as f64, (n - 1) as f64 / n as f64);
        let [p2, d2, dd2] = if n > 1 {
            [p[n - 2], d[n - 2], dd[n - 2]]
        } else {
            [0.0; 3]
        };
        p[n] = a * x * p[n - 1] - b * p2;
        d[n] = a * (p[n - 1] + x * d[n - 1]) - b * d2;
        dd[n] = a * (2.0 * d[n - 1] + x * dd[n - 1]) - b * dd2;
    }
    [p, d, dd]
}

impl Basis {
    fn new(points: &[[f64; 2]], order: usize) -> Self {
        let range = |i: usize| {
            let values = points.iter().map(|p| p[i]);
            values.fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(v), b.max(v)))
        };
        let ranges = [range(0), range(1)];
        Self {
            order,
            centre: ranges.map(|(low, high)| 0.5 * (low + high)),
            scale: ranges.map(|(low, high)| 0.5 * (high - low)),
        }
    }

    /// Orders in X and Y of each term.
    fn terms(&self) -> Vec<(usize, usize)> {
        let order = self.order;
        (0..=order)
            .flat_map(|total| (0..=total).map(move |j| (total - j, j)))
            .collect()
    }

    /// One column for each term: `kind` 0 gives its values, 1 to 3 its second derivatives
    /// 11, 22 and 12.
    fn columns(&self, points: &[[f64; 2]], kinds: &[usize]) -> Vec<Vec<Vec<f64>>> {
        let terms = self.terms();
        let mut out = vec![vec![vec![0.0; points.len()]; terms.len()]; kinds.len()];
        let [sx, sy] = self.scale;
        for (n, point) in points.iter().enumerate() {
            let [x, y] =
                [0, 1].map(|i| legendre(self.order, (point[i] - self.centre[i]) / self.scale[i]));
            for (columns, kind) in out.iter_mut().zip(kinds) {
                for (column, &(i, j)) in columns.iter_mut().zip(&terms) {
                    column[n] = match kind {
                        0 => x[0][i] * y[0][j],
                        1 => x[2][i] * y[0][j] / (sx * sx),
                        2 => x[0][i] * y[2][j] / (sy * sy),
                        _ => x[1][i] * y[1][j] / (sx * sy),
                    };
                }
            }
        }
        out
    }
}

/// The least part of a term which must differ from the terms before it, over the points.
const INDEPENDENT: f64 = 1e-6;

fn dot(a: &[f64], b: &[f64]) -> f64 {
    // Sums in lanes, which the compiler can turn into vectors.
    let (mut lanes, mut rest) = ([0.0; 8], 0.0);
    let ((a8, a_rest), (b8, b_rest)) = (a.as_chunks::<8>(), b.as_chunks::<8>());
    for (a, b) in a_rest.iter().zip(b_rest) {
        rest += a * b;
    }
    for (a, b) in a8.iter().zip(b8) {
        for ((lane, a), b) in lanes.iter_mut().zip(a).zip(b) {
            *lane += a * b;
        }
    }
    rest + lanes.iter().sum::<f64>()
}

/// `y += a x`
fn add_scaled(y: &mut [f64], a: f64, x: &[f64]) {
    y.iter_mut().zip(x).for_each(|(y, x)| *y += a * x);
}

/// The middle of the sheet as one polynomial in X and Y for each load step.
#[derive(Clone)]
pub struct Surfaces {
    basis: Basis,
    /// `[step][term]`
    coefficients: Vec<Vec<f64>>,
    /// RMS of the residual at each step, in mm.
    pub residuals: Vec<f64>,
}

/// Standard deviation of the weights, in grid points, of the planes which give `J` for the
/// thinning. On flat sheets, exact displacements with the usual 2.65 leave a false bending
/// strain of 163e-6 at notches, with 1 it is 23e-6.
pub const THINNING_SIGMA: f64 = 1.0;

impl Surfaces {
    /// From displacements with `uz`, with the thinning by planes of [`THINNING_SIGMA`].
    pub fn measured(
        measured: &Displacements,
        thickness: f64,
        order: usize,
    ) -> Result<Self, DisplacementError> {
        let uz = (measured.uz.as_ref()).ok_or(DisplacementError::Options(
            "bending needs the displacement out of the plane",
        ))?;
        let field = plane_fit(measured, THINNING_SIGMA)?;
        Self::fit(&field, uz, thickness, order)
    }

    /// Fit `uz`, the displacement of the measured face towards the cameras at each step of
    /// `field`, at all points which have `F`. `field` gives the thinning.
    pub fn fit(
        field: &DeformationField,
        uz: &[Array2<f64>],
        thickness: f64,
        order: usize,
    ) -> Result<Self, DisplacementError> {
        if !(2..=10).contains(&order) {
            return Err(DisplacementError::Options(
                "bending needs a polynomial of order 2 to 10",
            ));
        }
        check_thickness(thickness)?;
        let steps = &field.deformation.time_steps;
        if uz.len() != steps.len() || uz.iter().any(|w| w.dim() != field.x.dim()) {
            return Err(DisplacementError::Shape(
                "displacements in the plane and out of it",
            ));
        }
        let (places, points) = points(&field.x, &field.y);
        let basis = Basis::new(&points, order);
        if points.len() < basis.terms().len() {
            return Err(DisplacementError::Options(
                "too few points for the polynomial of bending",
            ));
        }
        let dependent = DisplacementError::Options(
            "the points do not determine the polynomial of bending: use a lower order",
        );
        if basis.scale.contains(&0.0) {
            return Err(dependent);
        }

        // QR decomposition; `r[k]` is column k of R, down to its diagonal.
        let mut q = basis.columns(&points, &[0]).swap_remove(0);
        let mut r: Vec<Vec<f64>> = Vec::with_capacity(q.len());
        for k in 0..q.len() {
            let (before, rest) = q.split_at_mut(k);
            let column = &mut rest[0];
            let length = dot(column, column).sqrt();
            let mut above = Vec::with_capacity(k + 1);
            for q in before {
                let along = dot(q, column);
                add_scaled(column, -along, q);
                above.push(along);
            }
            let left = dot(column, column).sqrt();
            if left <= INDEPENDENT * length {
                return Err(dependent);
            }
            column.iter_mut().for_each(|c| *c /= left);
            above.push(left);
            r.push(above);
        }

        let fits = (0..steps.len())
            .into_par_iter()
            .map(|step| {
                let (f, uz) = (&steps[step], &uz[step]);
                let mut w = Vec::with_capacity(places.len());
                for &(row, col) in &places {
                    let face = uz[[row, col]];
                    if !face.is_finite() {
                        return Err(DisplacementError::Unmeasured { step, row, col });
                    }
                    let thinner = 1.0 - 1.0 / in_plane_determinant(f, (row, col));
                    w.push(face + 0.5 * thickness * thinner);
                }
                let mut c: Vec<f64> = Vec::with_capacity(q.len());
                for q in &q {
                    let along = dot(q, &w);
                    add_scaled(&mut w, -along, q);
                    c.push(along);
                }
                let residual = (dot(&w, &w) / w.len() as f64).sqrt();
                for k in (0..c.len()).rev() {
                    c[k] /= r[k][k];
                    let (above, own) = c.split_at_mut(k);
                    add_scaled(above, -own[0], &r[k][..k]);
                }
                Ok((c, residual))
            })
            .collect::<Vec<_>>()
            .into_iter()
            .collect::<Result<Vec<_>, _>>()?;
        let (coefficients, residuals) = fits.into_iter().unzip();
        Ok(Self {
            basis,
            coefficients,
            residuals,
        })
    }

    pub fn order(&self) -> usize {
        self.basis.order
    }

    /// Surfaces at other times, linear between the steps on both sides. `times` has the
    /// time of each step, rising; what lies outside them is an error.
    pub fn at_times(&self, times: &[f64], wanted: &[f64]) -> Result<Self, DisplacementError> {
        if times.len() != self.coefficients.len() || times.windows(2).any(|t| t[0] >= t[1]) {
            return Err(DisplacementError::Shape(
                "surfaces need one time each, in rising order",
            ));
        }
        let (mut coefficients, mut residuals) = (Vec::new(), Vec::new());
        for &time in wanted {
            let next = times.partition_point(|t| *t < time);
            if times.get(next) == Some(&time) {
                coefficients.push(self.coefficients[next].clone());
                residuals.push(self.residuals[next]);
                continue;
            }
            if next == 0 || next == times.len() {
                return Err(DisplacementError::Options(
                    "a load step lies outside the images with surfaces",
                ));
            }
            let part = (time - times[next - 1]) / (times[next] - times[next - 1]);
            let mix = |a: f64, b: f64| a + part * (b - a);
            let (a, b) = (&self.coefficients[next - 1], &self.coefficients[next]);
            coefficients.push(a.iter().zip(b).map(|(a, b)| mix(*a, *b)).collect());
            residuals.push(mix(self.residuals[next - 1], self.residuals[next]));
        }
        Ok(Self {
            basis: self.basis.clone(),
            coefficients,
            residuals,
        })
    }

    /// Second derivatives 11, 22 and 12 of W with respect to X and Y at one step, in 1/mm.
    pub fn curvature(&self, step: usize, x: f64, y: f64) -> [f64; 3] {
        let columns = self.basis.columns(&[[x, y]], &[1, 2, 3]);
        [0, 1, 2].map(|kind| {
            let terms = columns[kind].iter().zip(&self.coefficients[step]);
            terms.map(|(term, c)| term[0] * c).sum()
        })
    }

    /// Turn `F` of the measured face into that of the middle of the sheet, at points with
    /// undeformed coordinates `x`, `y`, which may be others than those of the fit. The
    /// largest strains are those in the rows and columns of `counted`.
    pub fn remove_from(
        &self,
        deformation: &mut GradientSeries,
        (x, y): (&Array2<f64>, &Array2<f64>),
        thickness: f64,
        counted: Option<&Trim>,
    ) -> Result<BendingFound, DisplacementError> {
        check_thickness(thickness)?;
        if deformation.ntime() != self.coefficients.len() {
            return Err(DisplacementError::Shape("one surface for each load step"));
        }
        let differs = |f: &Gradient2D| f.components().iter().any(|c| c.dim() != x.dim());
        if y.dim() != x.dim() || deformation.time_steps.iter().any(differs) {
            return Err(DisplacementError::Shape("coordinates and F"));
        }
        let (rows, cols) = kept_ranges(counted, x.dim())?;
        let (places, points) = points(x, y);
        let derivatives = self.basis.columns(&points, &[1, 2, 3]);
        let steps = deformation.time_steps.par_iter_mut();
        let largest = steps
            .zip(&self.coefficients)
            .map(|(f, coefficients)| {
                let curvature = [0, 1, 2].map(|kind| {
                    let mut sum = vec![0.0; points.len()];
                    let terms = self.basis.terms().into_iter().zip(coefficients);
                    for (column, ((i, j), c)) in derivatives[kind].iter().zip(terms) {
                        // The derivatives of the others are zero.
                        if [i >= 2, j >= 2, i >= 1 && j >= 1][kind] {
                            add_scaled(&mut sum, *c, column);
                        }
                    }
                    sum
                });
                let (mut bending, mut twist) = (0.0_f64, 0.0_f64);
                for (n, &at) in places.iter().enumerate() {
                    let half = 0.5 * thickness / in_plane_determinant(f, at);
                    let [e11, e22, e12] = [0, 1, 2].map(|kind| half * curvature[kind][n]);
                    f.c11[at] += e11;
                    f.c22[at] += e22;
                    f.c12[at] += e12;
                    f.c21[at] += e12;
                    if rows.contains(&at.0) && cols.contains(&at.1) {
                        bending = bending.max(e11.abs()).max(e22.abs());
                        twist = twist.max(e12.abs());
                    }
                }
                [bending, twist]
            })
            .reduce(|| [0.0; 2], |a, b| [a[0].max(b[0]), a[1].max(b[1])]);
        let squares: f64 = self.residuals.iter().map(|r| r * r).sum();
        Ok(BendingFound {
            order: self.order(),
            bending: largest[0],
            twist: largest[1],
            residual: (squares / self.residuals.len() as f64).sqrt(),
        })
    }
}

fn check_thickness(thickness: f64) -> Result<(), DisplacementError> {
    if thickness > 0.0 && thickness.is_finite() {
        Ok(())
    } else {
        Err(DisplacementError::Options(
            "thickness must be positive and finite",
        ))
    }
}

/// The points with coordinates: their places on the grid, and X and Y.
fn points(x: &Array2<f64>, y: &Array2<f64>) -> (Vec<(usize, usize)>, Vec<[f64; 2]>) {
    let all = x.indexed_iter().map(|(at, &x)| (at, [x, y[at]]));
    all.filter(|(_, [x, y])| x.is_finite() && y.is_finite())
        .unzip()
}

fn in_plane_determinant(f: &Gradient2D, at: (usize, usize)) -> f64 {
    f.c11[at] * f.c22[at] - f.c12[at] * f.c21[at]
}

/// `gradient` for the points in `trim`, without bending if `measured` has `uz` and
/// `bending` says so. Then the surface is fitted to the whole grid, like the derivatives.
pub(crate) fn without_bending(
    measured: &Displacements,
    thickness: f64,
    bending: Bending,
    trim: Option<&Trim>,
    gradient: impl Fn(Option<Trim>) -> Result<DeformationField, DisplacementError>,
) -> Result<(DeformationField, Option<BendingFound>), DisplacementError> {
    let (Bending::Remove { order }, Some(_)) = (bending, &measured.uz) else {
        return Ok((gradient(trim.cloned())?, None));
    };
    kept_ranges(trim, measured.x.dim())?;
    let mut field = gradient(None)?;
    let surfaces = Surfaces::measured(measured, thickness, order)?;
    let places = (&field.x, &field.y);
    let found = surfaces.remove_from(&mut field.deformation, places, thickness, trim)?;
    let field = match trim {
        Some(trim) => trimmed(field, trim)?,
        None => field,
    };
    Ok((field, Some(found)))
}

/// The points of a field on the whole grid which lie in `trim`.
fn trimmed(field: DeformationField, trim: &Trim) -> Result<DeformationField, DisplacementError> {
    let (rows, cols) = kept_ranges(Some(trim), field.x.dim())?;
    let cut = |grid: &Array2<f64>| grid.slice(s![rows.clone(), cols.clone()]).to_owned();
    let x = cut(&field.x);
    if !x.iter().any(|x| x.is_finite()) {
        return Err(DisplacementError::Shape(
            "no point has enough measured neighbours along both axes",
        ));
    }
    let steps = field.deformation.time_steps.par_iter().map(|f| Gradient2D {
        c11: cut(&f.c11),
        c12: cut(&f.c12),
        c21: cut(&f.c21),
        c22: cut(&f.c22),
    });
    Ok(DeformationField {
        y: cut(&field.y),
        x,
        deformation: GradientSeries {
            time_steps: steps.collect(),
            shape: (rows.len(), cols.len()),
        },
        dropped: (field.dropped.into_iter())
            .filter(|(row, col)| rows.contains(row) && cols.contains(col))
            .collect(),
    })
}
