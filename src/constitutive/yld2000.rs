//! Plane-stress plasticity with the Yld2000-2D yield criterion, associated flow and
//! isotropic hardening. Readable reference for a faster version.
//!
//! Written from the published equations: the criterion is that of F. Barlat et al., Plane
//! stress yield function for aluminum alloy sheets, part 1: theory, Int. J. Plasticity
//! 19(9), 1297-1319 (2003), in the notation of equations 28 to 31 of the 2019 paper in
//! `reference/papers` (8 to 11 of the 2020 one). J. W. Yoon et al., part II, Int. J.
//! Plasticity 20(3), 495-522 (2004) treat its integration; the return mapping below is a
//! different one.
//!
//! # Yield criterion
//!
//! In material axes (1 = rolling, 2 = transverse), with a fixed exponent `a`, 6 for
//! steel and 8 for aluminium:
//!
//! ```text
//! 2 seq^a = |X1' - X2'|^a + |2 X2'' + X1''|^a + |2 X1'' + X2''|^a = 2 Y(p)^a
//! ```
//!
//! `X1, X2` are the principal values of `X' = L' s` and `X'' = L'' s`. All parameters
//! `alpha_1..alpha_8` equal to 1 give an isotropic material, and with `a = 2` or 4 von
//! Mises. The criterion is a convex function of linear functions of stress, so it is
//! convex for any parameters.
//!
//! # Scale
//!
//! `seq` is proportional to the parameters taken together, so together with the hardening
//! law they are redundant by one. Parameters `c alpha` with the law `c Y(c p)` give the
//! same stress as `alpha` with `Y(p)`, and plastic strain `p / c`. For linear hardening
//! this is `(c Y0, c² H)`, for Ludwik `(c Y0, c^(1 + n) K, n)`. [`Yld2000::normalised`]
//! picks the scale at which `Y` is the flow curve along the rolling direction.
//!
//! # Return mapping
//!
//! Equivalent stress is homogeneous of degree one, so with associated flow the plastic
//! multiplier is the increment of equivalent plastic strain `x`, and backward Euler reads
//!
//! ```text
//! s = trial - x D n(s),    seq(s) = Y(p + x),    n = d seq / d s
//! ```
//!
//! With `x = l seq(s)` and a fixed `l`, the first equation is the minimum of the convex
//! function `(s - trial)' D^-1 (s - trial) / 2 + l seq(s)² / 2`. It has no kink at zero
//! stress, and damped Newton steps always find the minimum. Along these minima `seq` falls
//! and `x` grows with `l`, so the second equation has one root, which is kept between
//! bounds. Nothing here can fail for lack of a good start.

use std::fmt;

use ndarray::Array2;

use super::hardening::Hardening;
use crate::models::TimeSeries;

/// `[s11, s22, s12]`, and strain with engineering shear.
type Vector = [f64; 3];
type Matrix = [[f64; 3]; 3];

/// Accepted distance from the yield surface, relative to the yield stress.
const YIELD_TOLERANCE: f64 = 1e-11;
const MAX_ITERATIONS: usize = 200;

#[derive(Clone, Debug, PartialEq)]
pub enum Yld2000Error {
    /// Needs `E > 0` and `-1 < nu < 0.5`.
    Elasticity {
        youngs_modulus: f64,
        poisson_ratio: f64,
    },
    /// Needs a finite angle.
    Angle(f64),
    /// Needs `Y(0) > 0`, and stress which does not decrease with plastic strain.
    Hardening(Vec<f64>),
    /// All parameters must be positive and finite.
    Alphas([f64; 8]),
    /// Must be at least 2.
    Exponent(f64),
}

impl fmt::Display for Yld2000Error {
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
            Self::Alphas(a) => write!(f, "Yld2000-2D parameters must be positive: {a:?}"),
            Self::Exponent(a) => write!(f, "invalid Yld2000-2D exponent {a}"),
        }
    }
}

impl std::error::Error for Yld2000Error {}

/// The yield criterion.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Yld2000 {
    alphas: [f64; 8],
    exponent: f64,
    /// `L'` and `L''`.
    transforms: [Matrix; 2],
}

impl Yld2000 {
    pub fn new(alphas: [f64; 8], exponent: f64) -> Result<Self, Yld2000Error> {
        if !alphas.iter().all(|a| *a > 0.0 && a.is_finite()) {
            return Err(Yld2000Error::Alphas(alphas));
        }
        if !(exponent >= 2.0 && exponent.is_finite()) {
            return Err(Yld2000Error::Exponent(exponent));
        }
        let [a1, a2, a3, a4, a5, a6, a7, a8] = alphas;
        let first = [
            [2.0 * a1 / 3.0, -a1 / 3.0, 0.0],
            [-a2 / 3.0, 2.0 * a2 / 3.0, 0.0],
            [0.0, 0.0, a7],
        ];
        let ninth = |a: f64, b: f64, c: f64, d: f64| (a * a3 + b * a4 + c * a5 + d * a6) / 9.0;
        let second = [
            [
                ninth(-2.0, 2.0, 8.0, -2.0),
                ninth(1.0, -4.0, -4.0, 4.0),
                0.0,
            ],
            [
                ninth(4.0, -4.0, -4.0, 1.0),
                ninth(-2.0, 8.0, 2.0, -2.0),
                0.0,
            ],
            [0.0, 0.0, a8],
        ];
        Ok(Self {
            alphas,
            exponent,
            transforms: [first, second],
        })
    }

    pub fn alphas(&self) -> [f64; 8] {
        self.alphas
    }

    /// The same shape at the scale where `seq = s11` in tension along the rolling
    /// direction, equation 29 of the 2020 paper.
    pub fn normalised(&self) -> Self {
        let scale = 1.0 / self.equivalent_stress([1.0, 0.0, 0.0]);
        let alphas = self.alphas.map(|a| scale * a);
        // Positive parameters stay so.
        Self::new(alphas, self.exponent).unwrap_or(*self)
    }

    pub fn equivalent_stress(&self, stress: Vector) -> f64 {
        let first = Principal::new(multiply(&self.transforms[0], stress));
        let second = Principal::new(multiply(&self.transforms[1], stress));
        let a = self.exponent;
        let sum = (first.high - first.low).abs().powf(a)
            + (2.0 * second.low + second.high).abs().powf(a)
            + (2.0 * second.high + second.low).abs().powf(a);
        (0.5 * sum).powf(1.0 / a)
    }

    /// Equivalent stress, its gradient `n` and its second derivatives.
    ///
    /// `n` gives the direction of the plastic strain, with engineering shear. Stress must
    /// not be zero.
    pub fn derivatives(&self, stress: Vector) -> (f64, Vector, Matrix) {
        let a = self.exponent;
        let equivalent = self.equivalent_stress(stress);
        // With stress over `seq`, `f = seq^a` is 1 and all powers stay near it.
        let unit = stress.map(|s| s / equivalent);
        // f = 1/2 Σ |c1 high + c2 low|^a
        let terms: [(usize, &[[f64; 2]]); 2] =
            [(0, &[[1.0, -1.0]]), (1, &[[1.0, 2.0], [2.0, 1.0]])];
        let mut gradient = [0.0; 3];
        let mut hessian = [[0.0; 3]; 3];
        for (which, coefficients) in terms {
            let transform = &self.transforms[which];
            let principal = Principal::new(multiply(transform, unit));
            // In terms of the principal values.
            let mut slope = [0.0; 2];
            let mut curvature = [[0.0; 2]; 2];
            for c in coefficients {
                let v = c[0] * principal.high + c[1] * principal.low;
                let power = 0.5 * a * v.abs().powf(a - 2.0);
                for i in 0..2 {
                    slope[i] += c[i] * power * v;
                    for j in 0..2 {
                        curvature[i][j] += c[i] * c[j] * (a - 1.0) * power;
                    }
                }
            }
            // In terms of X = (X11, X22, X12).
            let rows = principal.gradients();
            let turning = principal.turning(slope[0] - slope[1], curvature);
            let mut of_x = [0.0; 3];
            let mut of_xx = [[0.0; 3]; 3];
            for i in 0..3 {
                of_x[i] = slope[0] * rows[0][i] + slope[1] * rows[1][i];
                for j in 0..3 {
                    of_xx[i][j] = turning * principal.normal[i] * principal.normal[j];
                    for (k, l) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
                        of_xx[i][j] += curvature[k][l] * rows[k][i] * rows[l][j];
                    }
                }
            }
            // In terms of stress.
            for i in 0..3 {
                for k in 0..3 {
                    gradient[i] += transform[k][i] * of_x[k];
                    for j in 0..3 {
                        for l in 0..3 {
                            hessian[i][j] += transform[k][i] * of_xx[k][l] * transform[l][j];
                        }
                    }
                }
            }
        }
        // seq = f^(1/a), at f = 1.
        let n = gradient.map(|g| g / a);
        for i in 0..3 {
            for j in 0..3 {
                hessian[i][j] = (hessian[i][j] / a - (a - 1.0) * n[i] * n[j]) / equivalent;
            }
        }
        (equivalent, n, hessian)
    }

    /// Yield stress in tension at `angle` degrees from the rolling direction, over `Y`.
    pub fn yield_stress_ratio(&self, angle: f64) -> f64 {
        1.0 / self.equivalent_stress(tension(angle))
    }

    /// Ratio of plastic strain rates across the width and the thickness in tension at
    /// `angle` degrees from the rolling direction (Lankford coefficient, r-value).
    pub fn lankford(&self, angle: f64) -> f64 {
        let (sin, cos) = angle.to_radians().sin_cos();
        let (_, n, _) = self.derivatives(tension(angle));
        let width = sin * sin * n[0] + cos * cos * n[1] - sin * cos * n[2];
        -width / (n[0] + n[1])
    }

    /// Yield stress in balanced biaxial tension over `Y`, and the ratio of the plastic
    /// strain rates along 2 and 1.
    pub fn biaxial(&self) -> (f64, f64) {
        let (equivalent, n, _) = self.derivatives([1.0, 1.0, 0.0]);
        (1.0 / equivalent, n[1] / n[0])
    }
}

/// Unit tension at `angle` degrees from the rolling direction, in material axes.
fn tension(angle: f64) -> Vector {
    let (sin, cos) = angle.to_radians().sin_cos();
    [cos * cos, sin * sin, sin * cos]
}

/// Principal values of a symmetric tensor `(X11, X22, X12)`.
struct Principal {
    high: f64,
    low: f64,
    /// `cos` and `sin` of twice the angle to the principal axes.
    cos: f64,
    sin: f64,
    /// Direction in which the axes turn. The second derivative of `high` is its square
    /// over the radius `(high - low) / 2`, and that of `low` the opposite.
    normal: Vector,
}

impl Principal {
    fn new([x11, x22, x12]: Vector) -> Self {
        let mean = 0.5 * (x11 + x22);
        let half = 0.5 * (x11 - x22);
        let radius = half.hypot(x12);
        // Any direction serves for equal principal values.
        let (cos, sin) = if radius > 0.0 {
            (half / radius, x12 / radius)
        } else {
            (1.0, 0.0)
        };
        Self {
            high: mean + radius,
            low: mean - radius,
            cos,
            sin,
            normal: [-0.5 * sin, 0.5 * sin, cos],
        }
    }

    /// Derivatives of the two principal values.
    fn gradients(&self) -> [Vector; 2] {
        let (c, s) = (0.5 * self.cos, self.sin);
        [[0.5 + c, 0.5 - c, s], [0.5 - c, 0.5 + c, -s]]
    }

    /// Stiffness against turning of the principal axes, `(f_high - f_low) / radius`, for
    /// `difference = f_high - f_low`. For equal values it has a limit, given by the second
    /// derivatives.
    fn turning(&self, difference: f64, curvature: [[f64; 2]; 2]) -> f64 {
        let radius = 0.5 * (self.high - self.low);
        if radius > 1e-7 * (self.high.abs() + self.low.abs()) {
            difference / radius
        } else {
            curvature[0][0] + curvature[1][1] - 2.0 * curvature[0][1]
        }
    }
}

/// Plane-stress Hooke's law in material axes.
#[derive(Clone, Copy, Debug)]
struct Elastic {
    e: f64,
    nu: f64,
}

impl Elastic {
    fn stress(&self, [e11, e22, g12]: Vector) -> Vector {
        let d = self.e / (1.0 - self.nu * self.nu);
        [
            d * (e11 + self.nu * e22),
            d * (self.nu * e11 + e22),
            d * 0.5 * (1.0 - self.nu) * g12,
        ]
    }

    /// `D^-1`
    fn compliance(&self) -> Matrix {
        let c = 1.0 / self.e;
        [
            [c, -self.nu * c, 0.0],
            [-self.nu * c, c, 0.0],
            [0.0, 0.0, 2.0 * (1.0 + self.nu) * c],
        ]
    }
}

/// Backward Euler return of a trial stress outside the yield surface, see the module
/// documentation. `law` gives yield stress and its slope at a plastic strain. Returns the
/// stress and the increment of plastic strain.
pub(crate) fn return_to_yield_surface(
    criterion: &Yld2000,
    (e, nu): (f64, f64),
    trial: Vector,
    old_peeq: f64,
    law: impl Fn(f64) -> (f64, f64),
) -> (Vector, f64) {
    let elastic = Elastic { e, nu };
    let (equivalent, n, _) = criterion.derivatives(trial);
    let (yield_stress, slope) = law(old_peeq);
    let mut stress = trial;
    let increment = (equivalent - yield_stress) / (dot(n, elastic.stress(n)) + slope);
    let mut ratio = (increment / equivalent).max(f64::MIN_POSITIVE);
    let mut increment = 0.0;
    // The root is above `low` and below `high`.
    let (mut low, mut high) = (0.0, f64::INFINITY);
    for _ in 0..MAX_ITERATIONS {
        let rate;
        (stress, rate) = closest_stress(criterion, &elastic, trial, stress, ratio);
        let (equivalent, n, _) = criterion.derivatives(stress);
        increment = ratio * equivalent;
        let (yield_stress, slope) = law(old_peeq + increment);
        let excess = equivalent - yield_stress;
        if excess.abs() <= YIELD_TOLERANCE * yield_stress {
            break;
        }
        if excess > 0.0 {
            low = ratio;
        } else {
            high = ratio;
        }
        // The interval can shrink to nothing where hardening is so steep that the yield
        // stress still changes across it. The stress does not.
        if low >= high * (1.0 - 1e-15) {
            break;
        }
        let equivalent_rate = dot(n, rate);
        ratio -= excess / (equivalent_rate - slope * (equivalent + ratio * equivalent_rate));
        if !(ratio > low && ratio < high) {
            // Halve the interval in orders of magnitude: with Ludwik hardening the root
            // can be 1e-50 of the first guess.
            ratio = if high.is_infinite() {
                2.0 * low + 1.0 / e
            } else if low == 0.0 {
                1e-3 * high
            } else {
                (low * high).sqrt()
            };
        }
    }
    (stress, increment)
}

/// Minimum of `(s - trial)' D^-1 (s - trial) / 2 + ratio seq(s)² / 2` from `start`, and its
/// derivative with respect to `ratio`.
fn closest_stress(
    criterion: &Yld2000,
    elastic: &Elastic,
    trial: Vector,
    start: Vector,
    ratio: f64,
) -> (Vector, Vector) {
    let compliance = elastic.compliance();
    let cost = |s: Vector| {
        let d = subtract(s, trial);
        let equivalent = criterion.equivalent_stress(s);
        0.5 * (dot(d, multiply(&compliance, d)) + ratio * equivalent * equivalent)
    };
    // Gradient of `seq² / 2`, and the second derivatives of the cost.
    let derivatives = |s: Vector| -> (Vector, Matrix) {
        let (equivalent, n, curvature) = criterion.derivatives(s);
        let mut matrix = compliance;
        for i in 0..3 {
            for j in 0..3 {
                matrix[i][j] += ratio * (n[i] * n[j] + equivalent * curvature[i][j]);
            }
        }
        (n.map(|v| equivalent * v), matrix)
    };
    let mut stress = start;
    for _ in 0..MAX_ITERATIONS {
        let (flow, matrix) = derivatives(stress);
        let elastic_strain = multiply(&compliance, subtract(stress, trial));
        let gradient: Vector = std::array::from_fn(|i| elastic_strain[i] + ratio * flow[i]);
        let step = solve(&matrix, gradient.map(|g| -g));
        let moved =
            |length: f64| -> Vector { std::array::from_fn(|i| stress[i] + length * step[i]) };
        let change = dot(step, step) / dot(stress, stress);
        // Close to the minimum the cost is flat to rounding, and full steps are safe.
        let mut length = 1.0;
        if change > 1e-12 {
            let (value, descent) = (cost(stress), dot(gradient, step));
            while length > 1e-12 && cost(moved(length)) > value + 1e-4 * length * descent {
                length *= 0.5;
            }
        }
        stress = moved(length);
        if change <= 1e-26 {
            break;
        }
    }
    let (flow, matrix) = derivatives(stress);
    (stress, solve(&matrix, flow.map(|v| -v)))
}

/// The material: elasticity, criterion, hardening and orientation.
pub struct Yld2000Plasticity {
    elastic: Elastic,
    /// Radians.
    material_angle: f64,
    hardening: Box<dyn Hardening>,
    criterion: Yld2000,
}

impl Yld2000Plasticity {
    /// `material_angle` is in degrees, from the horizontal specimen axis to the rolling
    /// direction, as for [`HillPlasticity`](super::hill_plasticity::HillPlasticity).
    pub fn new(
        youngs_modulus: f64,
        poisson_ratio: f64,
        hardening: Box<dyn Hardening>,
        criterion: Yld2000,
        material_angle: f64,
    ) -> Result<Self, Yld2000Error> {
        if !(youngs_modulus > 0.0
            && youngs_modulus.is_finite()
            && poisson_ratio > -1.0
            && poisson_ratio < 0.5)
        {
            return Err(Yld2000Error::Elasticity {
                youngs_modulus,
                poisson_ratio,
            });
        }
        if !material_angle.is_finite() {
            return Err(Yld2000Error::Angle(material_angle));
        }
        let params = hardening.get_parameters();
        let (y0, slope) = hardening.yield_stress(0.0);
        if !(params.iter().all(|p| p.is_finite()) && y0 > 0.0 && y0.is_finite() && slope >= 0.0) {
            return Err(Yld2000Error::Hardening(params));
        }
        Ok(Self {
            elastic: Elastic {
                e: youngs_modulus,
                nu: poisson_ratio,
            },
            material_angle: material_angle.to_radians(),
            hardening,
            criterion,
        })
    }

    pub fn criterion(&self) -> &Yld2000 {
        &self.criterion
    }

    /// Yield stress of the hardening law, `Y(p)`.
    pub fn yield_stress(&self, peeq: f64) -> f64 {
        self.hardening.yield_stress(peeq).0
    }

    /// One backward Euler step in material axes, for a strain increment with tensor
    /// shear. Gives the new stress and equivalent plastic strain.
    pub fn update(&self, stress: Vector, peeq: f64, [d11, d22, d12]: Vector) -> (Vector, f64) {
        let elastic = self.elastic.stress([d11, d22, 2.0 * d12]);
        let trial = std::array::from_fn(|i| stress[i] + elastic[i]);
        if self.criterion.equivalent_stress(trial) <= self.yield_stress(peeq) {
            return (trial, peeq);
        }
        let law = |p| self.hardening.yield_stress(p);
        let constants = (self.elastic.e, self.elastic.nu);
        let (stress, increment) =
            return_to_yield_surface(&self.criterion, constants, trial, peeq, law);
        (stress, peeq + increment)
    }

    /// Stress history and final equivalent plastic strain, both in specimen axes.
    ///
    /// A point stops at its first NaN increment: later stress stays zero.
    pub fn calc_stress_from_increments(
        &self,
        strain_increments: &TimeSeries,
    ) -> (TimeSeries, Array2<f64>) {
        let (ny, nx) = strain_increments.shape;
        let mut stress_history = TimeSeries::new(ny, nx, strain_increments.ntime());
        let mut peeq_map = Array2::zeros((ny, nx));
        for (y, x) in strain_increments.iter_points() {
            // In material axes.
            let mut stress = [0.0; 3];
            let mut peeq = 0.0;
            for (t, increments) in strain_increments.time_steps.iter().enumerate() {
                if increments.is_nan_at(y, x) {
                    break;
                }
                let (e11, e22, e12) = increments.at_point(y, x);
                let increment = to_rotated_axes([e11, e22, e12], self.material_angle);
                (stress, peeq) = self.update(stress, peeq, increment);
                let [s11, s22, s12] = to_rotated_axes(stress, -self.material_angle);
                stress_history.at_time_mut(t).set_point(y, x, s11, s22, s12);
            }
            peeq_map[[y, x]] = peeq;
        }
        (stress_history, peeq_map)
    }
}

/// Components in axes turned counter-clockwise by `angle` (radians), with tensor shear.
fn to_rotated_axes([t11, t22, t12]: Vector, angle: f64) -> Vector {
    let (s, c) = angle.sin_cos();
    [
        c * c * t11 + s * s * t22 + 2.0 * s * c * t12,
        s * s * t11 + c * c * t22 - 2.0 * s * c * t12,
        s * c * (t22 - t11) + (c * c - s * s) * t12,
    ]
}

fn dot(a: Vector, b: Vector) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn subtract(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] - b[i])
}

fn multiply(m: &Matrix, v: Vector) -> Vector {
    m.map(|row| dot(row, v))
}

/// Solution of a symmetric positive definite system, scaled to a unit diagonal.
fn solve(m: &Matrix, b: Vector) -> Vector {
    let scale: Vector = std::array::from_fn(|i| 1.0 / m[i][i].sqrt());
    let at = |i: usize, j: usize| m[i][j] * scale[i] * scale[j];
    let b: Vector = std::array::from_fn(|i| b[i] * scale[i]);
    let (m01, m02, m12) = (at(0, 1), at(0, 2), at(1, 2));
    let inverse = [
        [1.0 - m12 * m12, m02 * m12 - m01, m01 * m12 - m02],
        [m02 * m12 - m01, 1.0 - m02 * m02, m01 * m02 - m12],
        [m01 * m12 - m02, m01 * m02 - m12, 1.0 - m01 * m01],
    ];
    let determinant = inverse[0][0] + m01 * inverse[0][1] + m02 * inverse[0][2];
    let x = multiply(&inverse, b);
    std::array::from_fn(|i| x[i] * scale[i] / determinant)
}
