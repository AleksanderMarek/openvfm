//! Large-deformation kinematics, point by point.
//!
//! `F = R U`: a stretch `U` followed by a rotation `R`. The material frame turns
//! with `R`, so the stress update sees strain increments of `ln U` and returns
//! stress `s` in that frame; the Cauchy stress is `R s R^T`. Internal virtual work
//! for a virtual displacement gradient `G` is first Piola-Kirchhoff work:
//!
//! ```text
//! P : G = J s : W,   W = sym(R^T G F^-1 R)
//! ```
//!
//! where `P = J R s R^T F^-T`, and `P_ij` belongs to `G_ij = du_i/dX_j`.
//! With `ln U` for the strain and `W` for the virtual strain, a large-deformation
//! problem has the form of a small-strain one, plus the factor `J`.
//!
//! These functions are the readable reference. Its fast counterpart is
//! `src/fast/prepare.rs`, organised for speed, which takes [`Polar`] from here for
//! stretches too large for its series. The program also uses [`spatial_log_strain`]
//! and, for the map viewer, [`log_strain`] and [`material_virtual_field`].

use std::fmt;

use nalgebra::Matrix2;

use crate::models::{GradientSeries, Stress, Tensor2D, TimeSeries, VirtualField, VirtualGradient};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum KinematicsError {
    /// det F is not positive somewhere.
    NonPositiveVolume,
    /// Grids or numbers of time steps disagree, or there are no time steps.
    Shape(&'static str),
}

impl fmt::Display for KinematicsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonPositiveVolume => write!(f, "deformation gradient with det F <= 0"),
            Self::Shape(what) => write!(f, "shape mismatch: {what}"),
        }
    }
}

impl std::error::Error for KinematicsError {}

/// Rotation and logarithmic stretch of a deformation gradient `F = R U`.
#[derive(Clone, Copy, Debug)]
pub struct Polar {
    /// `R = [[cos, -sin], [sin, cos]]`
    pub cos: f64,
    pub sin: f64,
    /// `ln U` as `(e11, e22, e12)`, with tensor shear.
    pub log_stretch: (f64, f64, f64),
}

impl Polar {
    /// Decompose `[f11, f12, f21, f22]`. `None` unless `det F > 0`.
    ///
    /// The principal stretches are `m ± d`, where `m` is the mean of `U11` and
    /// `U22`, and `d` the radius of its Mohr circle. The deviatoric part of `ln U`
    /// is that of `U` times `atanh(d / m) / d`, which is smooth at `d = 0`: equal
    /// stretches need no eigenvectors and no special case. `ln det F` is computed
    /// from `F - I`, so small strains keep full relative precision.
    pub fn new(f: [f64; 4]) -> Option<Self> {
        let [f11, f12, f21, f22] = f;
        let (h11, h22) = (f11 - 1.0, f22 - 1.0);
        let det_minus_1 = h11 + h22 + h11 * h22 - f12 * f21;
        // Written so that NaN is rejected as well.
        if !(det_minus_1 > -1.0 && det_minus_1.is_finite()) {
            return None;
        }
        let two_m = (f11 + f22).hypot(f21 - f12);
        let (cos, sin) = ((f11 + f22) / two_m, (f21 - f12) / two_m);
        // Deviatoric part of 2 U = 2 R^T F, over 2 m.
        let normal = (cos * (f11 - f22) + sin * (f21 + f12)) / two_m;
        let shear = (cos * (f21 + f12) - sin * (f11 - f22)) / two_m;
        let factor = atanh_ratio(normal.hypot(shear));
        let mean = 0.5 * det_minus_1.ln_1p();
        Some(Self {
            cos,
            sin,
            log_stretch: (
                mean + factor * normal,
                mean - factor * normal,
                factor * shear,
            ),
        })
    }

    pub fn rotation(&self) -> Matrix2<f64> {
        Matrix2::new(self.cos, -self.sin, self.sin, self.cos)
    }
}

/// `atanh(z) / z` for `0 <= z < 1`.
fn atanh_ratio(z: f64) -> f64 {
    if z < 1e-3 {
        let z2 = z * z;
        1.0 + z2 * (1.0 / 3.0 + z2 * (1.0 / 5.0 + z2 / 7.0))
    } else {
        z.atanh() / z
    }
}

/// Decompose one grid point. `Ok(None)` if it is not measured (NaN).
fn polar_at(f: [f64; 4]) -> Result<Option<Polar>, KinematicsError> {
    if f.iter().any(|v| v.is_nan()) {
        return Ok(None);
    }
    Polar::new(f)
        .map(Some)
        .ok_or(KinematicsError::NonPositiveVolume)
}

/// `ln U` at every point and step. NaN outside the specimen.
pub fn log_strain(deformation: &GradientSeries) -> Result<TimeSeries, KinematicsError> {
    let (ny, nx) = deformation.shape;
    let mut out = TimeSeries::new(ny, nx, deformation.ntime());
    for (f, e) in deformation.time_steps.iter().zip(&mut out.time_steps) {
        for (y, x) in grid_points(deformation.shape) {
            let (e11, e22, e12) = match polar_at(f.at_point(y, x))? {
                Some(polar) => polar.log_stretch,
                None => (f64::NAN, f64::NAN, f64::NAN),
            };
            e.set_point(y, x, e11, e22, e12);
        }
    }
    Ok(out)
}

/// `ln V = R ln U R^T`, the strain in the fixed frame, at every point and step. NaN
/// outside the specimen and where `det F` is not positive.
pub fn spatial_log_strain(deformation: &GradientSeries) -> TimeSeries {
    let (ny, nx) = deformation.shape;
    let mut out = TimeSeries::new(ny, nx, deformation.ntime());
    for (f, e) in deformation.time_steps.iter().zip(&mut out.time_steps) {
        for (y, x) in grid_points(deformation.shape) {
            let (e11, e22, e12) = match Polar::new(f.at_point(y, x)) {
                Some(Polar {
                    cos,
                    sin,
                    log_stretch: (u11, u22, u12),
                }) => {
                    let (c2, s2, cs) = (cos * cos, sin * sin, cos * sin);
                    (
                        c2 * u11 + s2 * u22 - 2.0 * cs * u12,
                        s2 * u11 + c2 * u22 + 2.0 * cs * u12,
                        cs * (u11 - u22) + (c2 - s2) * u12,
                    )
                }
                None => (f64::NAN, f64::NAN, f64::NAN),
            };
            e.set_point(y, x, e11, e22, e12);
        }
    }
    out
}

/// Virtual strain `W = sym(R^T G F^-1 R)`. Zero outside the specimen.
///
/// The result varies in time even when `G` does not.
pub fn material_virtual_field(
    deformation: &GradientSeries,
    field: &VirtualGradient,
) -> Result<VirtualField, KinematicsError> {
    let ntime = deformation.ntime();
    if field.gradient.shape != deformation.shape {
        return Err(KinematicsError::Shape("virtual gradient and F"));
    }
    if ![1, ntime].contains(&field.gradient.ntime()) || field.displacement.len() != ntime {
        return Err(KinematicsError::Shape("time steps of virtual field and F"));
    }
    let (ny, nx) = deformation.shape;
    let mut strain = TimeSeries::new(ny, nx, ntime);
    for (t, (f, w)) in deformation
        .time_steps
        .iter()
        .zip(&mut strain.time_steps)
        .enumerate()
    {
        for (y, x) in grid_points(deformation.shape) {
            let f = f.at_point(y, x);
            let Some(polar) = polar_at(f)? else { continue };
            let r = polar.rotation();
            let g = Matrix2::from_row_slice(&field.at_time(t).at_point(y, x));
            let f_inv = Matrix2::from_row_slice(&f)
                .try_inverse()
                .ok_or(KinematicsError::NonPositiveVolume)?;
            let m = r.transpose() * g * f_inv * r;
            let shear = 0.5 * (m[(0, 1)] + m[(1, 0)]);
            w.set_point(y, x, m[(0, 0)], m[(1, 1)], shear);
        }
    }
    Ok(VirtualField {
        strain,
        displacement: field.displacement.clone(),
    })
}

/// Multiply stress by `J = exp((1 - 2 nu) / E (s11 + s22))`, the elastic volume
/// change in plane stress. Plastic flow keeps the volume.
pub fn apply_elastic_volume_change(stress: &mut Stress, youngs_modulus: f64, poisson_ratio: f64) {
    let compliance = (1.0 - 2.0 * poisson_ratio) / youngs_modulus;
    for Tensor2D { c11, c22, c12 } in &mut stress.time_steps {
        ndarray::Zip::from(c11)
            .and(c22)
            .and(c12)
            .for_each(|s11, s22, s12| {
                let j = (compliance * (*s11 + *s22)).exp();
                *s11 *= j;
                *s22 *= j;
                *s12 *= j;
            });
    }
}

fn grid_points((ny, nx): (usize, usize)) -> impl Iterator<Item = (usize, usize)> {
    (0..ny).flat_map(move |y| (0..nx).map(move |x| (y, x)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::models::Gradient2D;

    fn rotation(angle: f64) -> Matrix2<f64> {
        Matrix2::new(angle.cos(), -angle.sin(), angle.sin(), angle.cos())
    }

    fn components(m: Matrix2<f64>) -> [f64; 4] {
        [m[(0, 0)], m[(0, 1)], m[(1, 0)], m[(1, 1)]]
    }

    fn assert_close(polar: Polar, expected: (f64, f64, f64), tolerance: f64) {
        let e = polar.log_stretch;
        for (a, b) in [(e.0, expected.0), (e.1, expected.1), (e.2, expected.2)] {
            assert!((a - b).abs() <= tolerance, "{e:?} != {expected:?}");
        }
    }

    #[test]
    fn stretch_with_known_axes_and_rotation() {
        for (l1, l2) in [(1.05_f64, 0.97_f64), (3.0, 0.2), (1.0, 1.0 + 1e-9)] {
            for axis in [0.0, 0.4, 1.3] {
                for angle in [0.0, 0.7, -2.5, std::f64::consts::PI] {
                    let q = rotation(axis);
                    let u = q * Matrix2::new(l1, 0.0, 0.0, l2) * q.transpose();
                    let polar = Polar::new(components(rotation(angle) * u)).unwrap();
                    let (a, b, c, s) = (l1.ln(), l2.ln(), axis.cos(), axis.sin());
                    let e = (
                        a * c * c + b * s * s,
                        a * s * s + b * c * c,
                        (a - b) * c * s,
                    );
                    assert_close(polar, e, 1e-14);
                    assert!((polar.rotation() - rotation(angle)).abs().max() < 1e-15);
                }
            }
        }
    }

    #[test]
    fn spatial_strain_is_that_of_the_left_stretch() {
        // F = V R with known principal axes of V.
        let (q, l1, l2) = (rotation(0.4), 1.05_f64, 0.97_f64);
        let v = q * Matrix2::new(l1, 0.0, 0.0, l2) * q.transpose();
        let expected = q * Matrix2::new(l1.ln(), 0.0, 0.0, l2.ln()) * q.transpose();
        let series = |f| GradientSeries {
            time_steps: vec![Gradient2D::uniform(1, 1, f)],
            shape: (1, 1),
        };
        let strain = spatial_log_strain(&series(components(v * rotation(0.7))));
        let (e11, e22, e12) = strain.time_steps[0].at_point(0, 0);
        assert!((e11 - expected[(0, 0)]).abs() < 1e-15);
        assert!((e22 - expected[(1, 1)]).abs() < 1e-15);
        assert!((e12 - expected[(0, 1)]).abs() < 1e-15);
        let strain = spatial_log_strain(&series([f64::NAN; 4]));
        assert!(strain.time_steps[0].is_nan_at(0, 0));
    }

    #[test]
    fn equal_stretches_have_no_shear() {
        let polar = Polar::new(components(rotation(0.3) * 1.2)).unwrap();
        assert_close(polar, (1.2_f64.ln(), 1.2_f64.ln(), 0.0), 1e-15);
        assert_eq!(
            Polar::new([1.0, 0.0, 0.0, 1.0]).unwrap().log_stretch,
            (0.0, 0.0, 0.0)
        );
    }

    #[test]
    fn simple_shear() {
        // Principal stretches of [[1, g], [0, 1]] are exp(±asinh(g / 2)), and the
        // rotation angle is -atan(g / 2).
        for g in [1e-6_f64, 1e-3, 0.1, 2.0] {
            let polar = Polar::new([1.0, g, 0.0, 1.0]).unwrap();
            let radius = (g / 2.0).asinh();
            let angle = (g / 2.0).atan();
            let (normal, shear) = (-radius * angle.sin(), radius * angle.cos());
            assert_close(polar, (normal, -normal, shear), 1e-15 + 1e-14 * radius);
            assert!((polar.sin + angle.sin()).abs() < 1e-15);
        }
    }

    #[test]
    fn near_identity_keeps_relative_precision() {
        // Powers of two are exact in F - I. Second order terms are below 1e-15
        // of the strain.
        let h = 2.0_f64.powi(-50);
        let e = Polar::new([1.0 + h, h, 3.0 * h, 1.0 - 2.0 * h])
            .unwrap()
            .log_stretch;
        assert!((e.0 / h - 1.0).abs() < 1e-13);
        assert!((e.1 / h + 2.0).abs() < 1e-13);
        assert!((e.2 / h - 2.0).abs() < 1e-13);
    }

    #[test]
    fn rejects_inverted_and_nan_gradients() {
        assert!(Polar::new([1.0, 0.0, 0.0, -1.0]).is_none());
        assert!(Polar::new([0.0; 4]).is_none());
        assert!(Polar::new([f64::NAN, 0.0, 0.0, 1.0]).is_none());
    }

    #[test]
    fn virtual_strain_of_known_cases() {
        let series = |m: Matrix2<f64>| GradientSeries {
            time_steps: vec![Gradient2D::uniform(1, 1, components(m))],
            shape: (1, 1),
        };
        let map = |f, g| {
            let field = VirtualGradient {
                gradient: series(g),
                displacement: vec![1.0],
            };
            let mapped = material_virtual_field(&series(f), &field).unwrap();
            mapped.strain.time_steps[0].at_point(0, 0)
        };
        let g = Matrix2::new(1.0, 2.0, 3.0, 4.0);
        assert_eq!(map(Matrix2::identity(), g), (1.0, 4.0, 2.5));
        // Pure stretch along the axes: W = sym(G U^-1).
        let (w11, w22, w12) = map(Matrix2::new(2.0, 0.0, 0.0, 0.5), g);
        assert!((w11 - 0.5).abs() < 1e-15 && (w22 - 8.0).abs() < 1e-14);
        assert!((w12 - 2.75).abs() < 1e-14);
        // G = F gives R^T R = I: uniform virtual expansion of the current shape.
        let f = rotation(0.8) * Matrix2::new(1.3, 0.1, 0.1, 0.9);
        let (w11, w22, w12) = map(f, f);
        assert!((w11 - 1.0).abs() < 1e-14 && (w22 - 1.0).abs() < 1e-14);
        assert!(w12.abs() < 1e-14);
    }
}
