//! Plane-stress plasticity with the Hill48 yield criterion, associated flow and
//! isotropic hardening. Readable reference for a faster version.
//!
//! # Yield criterion
//!
//! In material axes (1 = rolling, 2 = transverse, 3 = thickness):
//!
//! ```text
//! seq^2 = R11 s11^2 + R22 s22^2 - R33 s11 s22 + R12 s12^2 = Y(p)^2
//!
//! R11 = 1              = G + H       s11: tension along 1
//! R22 = (Y0/s22)^2     = F + H       s22: tension along 2
//! R33 = R11 + R22 - (Y0/s33)^2 = 2 H s33: compression through the thickness,
//!                                         equal to equibiaxial tension
//! R12 = (Y0/s12)^2     = 2 N         s12: shear in the 1-2 plane
//! ```
//!
//! `F, G, H, N` are Hill's coefficients. Despite its name, `R33` multiplies
//! `s11 s22`; the names are those of `reference/matlab/HillPlasticityC_nlgeom.m`.
//! The yield stress along the rolling direction, `s11` in MATLAB, is the initial
//! yield stress of the hardening law, `Y0 = Y(0)`. Von Mises: `s22 = s33 = Y0`,
//! `s12 = Y0 / sqrt(3)`.
//!
//! The ellipse is closed (the criterion is convex) only if
//! `|1/s11 - 1/s22| < 1/s33 < 1/s11 + 1/s22`.
//!
//! # Frames
//!
//! Stress and strain increments refer to the frame which turns with the material,
//! see [`crate::reference::kinematics`]. [`HillPlasticity::material_angle`] is the constant
//! angle from the horizontal specimen axis to the rolling direction,
//! counter-clockwise. The tensile axis of our specimens is vertical, so 0 loads
//! along the transverse and 90 degrees along the rolling direction.

use std::fmt;

use ndarray::Array2;

use super::hardening::{Hardening, LinearHardening, SwiftHardening};
use super::{ConstitutiveModel, IdentifiableModel, Memory, Tensor, Unloading};
use crate::models::{StrainInput, Stress, TimeSeries};

/// Accepted distance from the yield surface, relative to the yield stress.
pub const YIELD_TOLERANCE: f64 = 1e-10;

const MAX_ITERATIONS: usize = 200;

#[derive(Clone, Debug, PartialEq)]
pub enum HillError {
    /// Needs `E > 0` and `-1 < nu < 0.5`.
    Elasticity {
        youngs_modulus: f64,
        poisson_ratio: f64,
    },
    /// Needs a finite angle.
    Angle(f64),
    /// Needs `Y(0) > 0`, and stress which does not decrease with plastic strain.
    Hardening(Vec<f64>),
    /// Yield stresses must be positive and finite.
    YieldStress(YieldStresses),
    /// The yield surface is not closed.
    NotConvex {
        s11: f64,
        others: YieldStresses,
    },
    ParameterCount {
        expected: usize,
        actual: usize,
    },
}

impl fmt::Display for HillError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Elasticity {
                youngs_modulus,
                poisson_ratio,
            } => write!(
                f,
                "invalid elasticity E = {youngs_modulus}, nu = {poisson_ratio}"
            ),
            Self::Angle(angle) => write!(f, "invalid material angle {angle}"),
            Self::Hardening(p) => write!(f, "invalid hardening parameters {p:?}"),
            Self::YieldStress(y) => write!(f, "yield stresses must be positive: {y:?}"),
            Self::NotConvex { s11, others } => write!(
                f,
                "yield surface is not convex for s11 = {s11} and {others:?}: \
                 |1/s11 - 1/s22| < 1/s33 < 1/s11 + 1/s22 does not hold"
            ),
            Self::ParameterCount { expected, actual } => {
                write!(f, "expected {expected} parameters, got {actual}")
            }
        }
    }
}

impl std::error::Error for HillError {}

/// Initial yield stresses other than `s11`, which the hardening law gives.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct YieldStresses {
    pub s22: f64,
    pub s33: f64,
    pub s12: f64,
}

impl YieldStresses {
    pub fn isotropic(y0: f64) -> Self {
        Self {
            s22: y0,
            s33: y0,
            s12: y0 / 3.0_f64.sqrt(),
        }
    }
}

/// Coefficients of the yield criterion, see the module documentation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HillCoefficients {
    pub r11: f64,
    pub r22: f64,
    pub r33: f64,
    pub r12: f64,
}

impl HillCoefficients {
    /// `s11` is the initial yield stress `Y(0)` along the rolling direction.
    pub fn new(s11: f64, others: YieldStresses) -> Result<Self, HillError> {
        let YieldStresses { s22, s33, s12 } = others;
        let positive = |v: f64| v > 0.0 && v.is_finite();
        if ![s11, s22, s33, s12].into_iter().all(positive) {
            return Err(HillError::YieldStress(others));
        }
        let (r11, r22) = (1.0, (s11 / s22).powi(2));
        let r33 = r11 + r22 - (s11 / s33).powi(2);
        let r12 = (s11 / s12).powi(2);
        if r33 * r33 >= 4.0 * r11 * r22 {
            return Err(HillError::NotConvex { s11, others });
        }
        Ok(Self { r11, r22, r33, r12 })
    }

    pub fn equivalent_stress(&self, (s11, s22, s12): Tensor) -> f64 {
        (self.r11 * s11 * s11 + self.r22 * s22 * s22 - self.r33 * s11 * s22 + self.r12 * s12 * s12)
            .sqrt()
    }

    /// Gradient of `seq^2`, `P s` in MATLAB. It gives the direction of the plastic
    /// strain, with engineering shear.
    fn gradient(&self, (s11, s22, s12): Tensor) -> Tensor {
        (
            2.0 * self.r11 * s11 - self.r33 * s22,
            2.0 * self.r22 * s22 - self.r33 * s11,
            2.0 * self.r12 * s12,
        )
    }

    /// Yield stress in tension at `angle` degrees from the rolling direction, over `Y`.
    pub fn yield_stress_ratio(&self, angle: f64) -> f64 {
        1.0 / self.equivalent_stress(tension(angle))
    }

    /// Ratio of plastic strain rates across the width and the thickness in tension at
    /// `angle` degrees from the rolling direction (Lankford coefficient, r-value).
    pub fn lankford(&self, angle: f64) -> f64 {
        let (sin, cos) = angle.to_radians().sin_cos();
        let n = self.gradient(tension(angle));
        let width = sin * sin * n.0 + cos * cos * n.1 - sin * cos * n.2;
        -width / (n.0 + n.1)
    }

    /// Yield stress in balanced biaxial tension over `Y`, and the ratio of the plastic
    /// strain rates along 2 and 1.
    pub fn biaxial(&self) -> (f64, f64) {
        let stress = (1.0, 1.0, 0.0);
        let n = self.gradient(stress);
        (1.0 / self.equivalent_stress(stress), n.1 / n.0)
    }
}

/// Unit tension at `angle` degrees from the rolling direction, in material axes.
fn tension(angle: f64) -> Tensor {
    let (sin, cos) = angle.to_radians().sin_cos();
    (cos * cos, sin * sin, sin * cos)
}

pub struct HillPlasticity {
    youngs_modulus: f64,
    poisson_ratio: f64,
    /// Radians.
    material_angle: f64,
    hardening: Box<dyn Hardening>,
    yield_stresses: YieldStresses,
    coefficients: HillCoefficients,
    unloading: Unloading,
}

impl HillPlasticity {
    /// `material_angle` is in degrees.
    pub fn new(
        youngs_modulus: f64,
        poisson_ratio: f64,
        hardening: Box<dyn Hardening>,
        yield_stresses: YieldStresses,
        material_angle: f64,
    ) -> Result<Self, HillError> {
        if !(youngs_modulus > 0.0
            && youngs_modulus.is_finite()
            && poisson_ratio > -1.0
            && poisson_ratio < 0.5)
        {
            return Err(HillError::Elasticity {
                youngs_modulus,
                poisson_ratio,
            });
        }
        if !material_angle.is_finite() {
            return Err(HillError::Angle(material_angle));
        }
        let coefficients = coefficients(hardening.as_ref(), yield_stresses)?;
        Ok(Self {
            youngs_modulus,
            poisson_ratio,
            material_angle: material_angle.to_radians(),
            hardening,
            yield_stresses,
            coefficients,
            unloading: Unloading::default(),
        })
    }

    /// How to treat elastic steps of yielding points.
    pub fn with_unloading(mut self, unloading: Unloading) -> Self {
        self.unloading = unloading;
        self
    }

    /// `params` in MATLAB order without `E` and `nu`: `[s11, s22, s33, s12, H]`.
    pub fn from_matlab_linear(
        youngs_modulus: f64,
        poisson_ratio: f64,
        params: [f64; 5],
        material_angle: f64,
    ) -> Result<Self, HillError> {
        let [s11, s22, s33, s12, h] = params;
        let hardening = Box::new(LinearHardening {
            yield_stress_0: s11,
            hardening_modulus: h,
        });
        let others = YieldStresses { s22, s33, s12 };
        Self::new(
            youngs_modulus,
            poisson_ratio,
            hardening,
            others,
            material_angle,
        )
    }

    /// `params` in MATLAB order without `E` and `nu`:
    /// `[s11, s22, s33, s12, K, e0, n]`.
    ///
    /// MATLAB keeps `s11` apart from the initial yield stress `K e0^n`. That adds a
    /// parameter but no freedom: with `a = s11 / (K e0^n)`, the parameters
    /// `K a^(1 + n)`, `e0 / a` and `n` give the same stress and have `Y(0) = s11`.
    /// Only the scale of equivalent plastic strain changes: that of MATLAB is `a`
    /// times the one computed here.
    pub fn from_matlab_swift(
        youngs_modulus: f64,
        poisson_ratio: f64,
        params: [f64; 7],
        material_angle: f64,
    ) -> Result<Self, HillError> {
        let [s11, s22, s33, s12, k, epsilon_0, n] = params;
        let a = s11 / (k * epsilon_0.powf(n));
        let hardening = Box::new(SwiftHardening {
            k: k * a.powf(1.0 + n),
            epsilon_0: epsilon_0 / a,
            n,
        });
        let others = YieldStresses { s22, s33, s12 };
        Self::new(
            youngs_modulus,
            poisson_ratio,
            hardening,
            others,
            material_angle,
        )
    }

    pub fn coefficients(&self) -> HillCoefficients {
        self.coefficients
    }

    /// Yield stress of the hardening law, `Y(p)`.
    pub fn yield_stress(&self, peeq: f64) -> f64 {
        self.hardening.yield_stress(peeq).0
    }

    /// Degrees.
    pub fn material_angle(&self) -> f64 {
        self.material_angle.to_degrees()
    }

    /// `[hardening parameters..., s22, s33, s12]`. Linear hardening gives
    /// `[Y0, H, s22, s33, s12]`, Swift `[K, e0, n, s22, s33, s12]`.
    pub fn get_parameters(&self) -> Vec<f64> {
        let YieldStresses { s22, s33, s12 } = self.yield_stresses;
        let mut params = self.hardening.get_parameters();
        params.extend([s22, s33, s12]);
        params
    }

    /// Same order as [`Self::get_parameters`]. An error leaves the model unchanged.
    pub fn set_parameters(&mut self, params: &[f64]) -> Result<(), HillError> {
        let n_hardening = self.hardening.num_parameters();
        let count_error = || HillError::ParameterCount {
            expected: n_hardening + 3,
            actual: params.len(),
        };
        if params.len() != n_hardening + 3 {
            return Err(count_error());
        }
        let (hardening, others) = params.split_at(n_hardening);
        let hardening = self
            .hardening
            .set_parameters(hardening)
            .ok_or_else(count_error)?;
        let yield_stresses = YieldStresses {
            s22: others[0],
            s33: others[1],
            s12: others[2],
        };
        self.coefficients = coefficients(hardening.as_ref(), yield_stresses)?;
        self.hardening = hardening;
        self.yield_stresses = yield_stresses;
        Ok(())
    }

    /// Stress history and final equivalent plastic strain, both in specimen axes.
    ///
    /// A point stops at its first NaN increment: later stress stays zero, as in
    /// MATLAB and for points outside the specimen.
    pub fn calc_stress_from_increments(
        &self,
        strain_increments: &TimeSeries,
    ) -> (TimeSeries, Array2<f64>) {
        let (ny, nx) = strain_increments.shape;
        let mut stress_history = TimeSeries::new(ny, nx, strain_increments.ntime());
        let mut peeq_map = Array2::zeros((ny, nx));
        for (y, x) in strain_increments.iter_points() {
            // In material axes.
            let mut stress = (0.0, 0.0, 0.0);
            let mut peeq = 0.0;
            let mut memory = Memory::new(self.unloading);
            for (t, increments) in strain_increments.time_steps.iter().enumerate() {
                if increments.is_nan_at(y, x) {
                    break;
                }
                let increment = to_rotated_axes(increments.at_point(y, x), self.material_angle);
                let increment = memory.increment(increment, |de| self.yields(stress, peeq, de));
                (stress, peeq) = self.update(stress, peeq, increment);
                let reported = memory.report(stress);
                let (s11, s22, s12) = to_rotated_axes(reported, -self.material_angle);
                stress_history.at_time_mut(t).set_point(y, x, s11, s22, s12);
            }
            peeq_map[[y, x]] = peeq;
        }
        (stress_history, peeq_map)
    }

    /// One backward Euler step in material axes: elastic trial stress, then return
    /// to the yield surface if it lies outside. Gives the new stress and
    /// equivalent plastic strain.
    pub fn update(&self, stress: Tensor, peeq: f64, strain_increment: Tensor) -> (Tensor, f64) {
        let trial = self.trial_stress(stress, strain_increment);
        if self.yields(stress, peeq, strain_increment) {
            self.return_to_yield_surface(trial, peeq)
        } else {
            (trial, peeq)
        }
    }

    fn trial_stress(&self, stress: Tensor, (de11, de22, de12): Tensor) -> Tensor {
        let elastic = self.elastic_stress((de11, de22, 2.0 * de12));
        (
            stress.0 + elastic.0,
            stress.1 + elastic.1,
            stress.2 + elastic.2,
        )
    }

    /// Whether the trial stress of a step lies outside the yield surface.
    fn yields(&self, stress: Tensor, peeq: f64, strain_increment: Tensor) -> bool {
        let trial = self.trial_stress(stress, strain_increment);
        self.coefficients.equivalent_stress(trial) > self.yield_stress(peeq)
    }

    /// Plane-stress Hooke's law, `D e`, with engineering shear.
    fn elastic_stress(&self, (e11, e22, g12): Tensor) -> Tensor {
        let nu = self.poisson_ratio;
        let d = self.youngs_modulus / (1.0 - nu * nu);
        (
            d * (e11 + nu * e22),
            d * (nu * e11 + e22),
            d * 0.5 * (1.0 - nu) * g12,
        )
    }

    /// Solve for the plastic multiplier `l` in
    ///
    /// ```text
    /// s = (I + l D P)^-1 trial,    p = p_old + 2 l seq(s),    seq(s) = Y(p)
    /// ```
    ///
    /// where the plastic strain increment is `l P s`, and the increment of `p`
    /// follows from equal plastic work, `s . dep = Y dp`.
    ///
    /// `seq` falls and `p` grows with `l`, so without softening the root is unique.
    /// Newton iterations are kept between points known to lie on either side.
    fn return_to_yield_surface(&self, trial: Tensor, old_peeq: f64) -> (Tensor, f64) {
        let mut multiplier = 0.0;
        // The root is above `low` and below `high`.
        let (mut low, mut high) = (0.0, f64::INFINITY);
        for _ in 0..MAX_ITERATIONS {
            let stress = self.solve_return_matrix(multiplier, trial);
            let equivalent = self.coefficients.equivalent_stress(stress);
            let peeq = old_peeq + 2.0 * multiplier * equivalent;
            let (yield_stress, hardening_modulus) = self.hardening.yield_stress(peeq);
            let excess = equivalent - yield_stress;
            if excess.abs() <= YIELD_TOLERANCE * yield_stress {
                return (stress, peeq);
            }
            if excess > 0.0 {
                low = multiplier;
            } else {
                high = multiplier;
            }

            // Derivatives with respect to the multiplier.
            let gradient = self.coefficients.gradient(stress);
            let rate = self.solve_return_matrix(multiplier, self.elastic_stress(gradient));
            let equivalent_rate =
                -(gradient.0 * rate.0 + gradient.1 * rate.1 + gradient.2 * rate.2)
                    / (2.0 * equivalent);
            let peeq_rate = 2.0 * (equivalent + multiplier * equivalent_rate);
            let excess_rate = equivalent_rate - hardening_modulus * peeq_rate;

            multiplier -= excess / excess_rate;
            if !(multiplier > low && multiplier < high) {
                // Halve the interval in orders of magnitude: with Ludwik hardening
                // the root can be 1e-50 of the first guess.
                multiplier = if high.is_infinite() {
                    2.0 * low + 1.0 / self.youngs_modulus
                } else if low == 0.0 {
                    1e-3 * high
                } else {
                    (low * high).sqrt()
                };
            }
        }
        // The interval has shrunk to nothing, but hardening is so steep that the
        // yield stress still changes across it. The stress does not.
        let stress = self.solve_return_matrix(multiplier, trial);
        let equivalent = self.coefficients.equivalent_stress(stress);
        (stress, old_peeq + 2.0 * multiplier * equivalent)
    }

    /// `(I + l D P)^-1 b`. Shear does not couple with the normal components.
    fn solve_return_matrix(&self, multiplier: f64, b: Tensor) -> Tensor {
        // Columns of D P.
        let column_1 = self.elastic_stress(self.coefficients.gradient((1.0, 0.0, 0.0)));
        let column_2 = self.elastic_stress(self.coefficients.gradient((0.0, 1.0, 0.0)));
        let column_3 = self.elastic_stress(self.coefficients.gradient((0.0, 0.0, 1.0)));
        let a11 = 1.0 + multiplier * column_1.0;
        let a21 = multiplier * column_1.1;
        let a12 = multiplier * column_2.0;
        let a22 = 1.0 + multiplier * column_2.1;
        let a33 = 1.0 + multiplier * column_3.2;
        let determinant = a11 * a22 - a12 * a21;
        (
            (a22 * b.0 - a12 * b.1) / determinant,
            (a11 * b.1 - a21 * b.0) / determinant,
            b.2 / a33,
        )
    }
}

/// Check the hardening law, and take `s11` from it.
fn coefficients(
    hardening: &dyn Hardening,
    yield_stresses: YieldStresses,
) -> Result<HillCoefficients, HillError> {
    let params = hardening.get_parameters();
    let (y0, slope) = hardening.yield_stress(0.0);
    // Written so that NaN is rejected as well.
    if !(params.iter().all(|p| p.is_finite()) && y0 > 0.0 && y0.is_finite() && slope >= 0.0) {
        return Err(HillError::Hardening(params));
    }
    HillCoefficients::new(y0, yield_stresses)
}

/// Components in axes turned counter-clockwise by `angle` (radians).
fn to_rotated_axes((t11, t22, t12): Tensor, angle: f64) -> Tensor {
    let (s, c) = angle.sin_cos();
    (
        c * c * t11 + s * s * t22 + 2.0 * s * c * t12,
        s * s * t11 + c * c * t22 - 2.0 * s * c * t12,
        s * c * (t22 - t11) + (c * c - s * s) * t12,
    )
}

impl ConstitutiveModel for HillPlasticity {
    /// # Panics
    /// If `strain` holds total strain only, like `VMPlasticity`.
    fn calc_stress(&self, strain: &StrainInput) -> Stress {
        let increments = match strain {
            StrainInput::Strain(_) => {
                panic!("HillPlasticity requires strain increments, not total strain")
            }
            StrainInput::StrainIncr(s) => s,
            StrainInput::StrainWithIncrement(s) => &s.strain_increment,
        };
        self.calc_stress_from_increments(increments).0
    }

    fn num_parameters(&self) -> usize {
        2 + self.hardening.num_parameters() + 3
    }
}

impl IdentifiableModel for HillPlasticity {
    fn elasticity(&self) -> (f64, f64) {
        (self.youngs_modulus, self.poisson_ratio)
    }

    fn identified_parameters(&self) -> Vec<f64> {
        self.get_parameters()
    }

    fn set_identified_parameters(&mut self, params: &[f64]) -> Result<(), String> {
        self.set_parameters(params).map_err(|e| e.to_string())
    }
}
