//! Material parameters which the fast path can identify.

use std::fmt::Debug;
use std::ops::IndexMut;

use super::hardening::{LinearVectors, LudwikVectors, MAX_LAW, SwiftVectors, VoceVectors};
use super::hill::{HillConstants, Law};
use super::kernel::{Constants, Material};
use super::mises::MisesConstants;
use super::simd::Simd;
use super::{Elasticity, FastError};
use crate::constitutive::hill_plasticity::{HillCoefficients, HillError, YieldStresses};

/// A parameter set, which also names the material model it belongs to:
///
/// - [`LinearHardeningParams`], [`SwiftParams`], [`LudwikParams`] or [`VoceParams`]: von
///   Mises with that hardening law;
/// - [`HillParams`] of one of these laws: Hill48 with that hardening law;
/// - [`Yld2000Params`](super::Yld2000Params) or [`Yld2000Rolling`](super::Yld2000Rolling)
///   of one of them: Yld2000-2D.
///
/// Implemented by this crate only.
pub trait Parameters: Copy + Debug + PartialEq + Send + Sync + 'static {
    /// `[f64; N]`
    type Values: Copy
        + Debug
        + PartialEq
        + Send
        + Sync
        + AsRef<[f64]>
        + AsMut<[f64]>
        + IndexMut<usize, Output = f64>
        + 'static;
    #[doc(hidden)]
    type Material: Material;

    const NAMES: &'static [&'static str];

    fn values(&self) -> Self::Values;
    fn from_values(values: Self::Values) -> Self;

    /// An error for parameters without physical meaning, or which the kernel cannot
    /// handle.
    #[doc(hidden)]
    fn material(&self, elasticity: Elasticity) -> Result<Self::Material, FastError>;

    /// Turn derivatives with respect to the parameters of the kernel into those with
    /// respect to these parameters.
    #[doc(hidden)]
    fn chain(&self, derivatives: &mut Self::Values);

    /// Number of derivatives which the kernel computes.
    #[doc(hidden)]
    const KERNEL_DERIVATIVES: usize = Self::NAMES.len();

    /// As [`chain`](Self::chain), for kernels with another number of derivatives.
    #[doc(hidden)]
    fn reduce(&self, kernel: &[f64]) -> Self::Values {
        let mut derivatives = self.values();
        derivatives.as_mut().copy_from_slice(kernel);
        self.chain(&mut derivatives);
        derivatives
    }

    /// Whether the parameter may be zero.
    #[doc(hidden)]
    fn may_vanish(index: usize) -> bool;

    /// Where a step of the optimiser from here leads instead of to `trial`, for laws whose
    /// parameters lie in curved valleys. The same to first order in the step.
    #[doc(hidden)]
    fn bent_step(&self, trial: Self, _bounds: Option<&Bounds<Self>>) -> Self {
        trial
    }

    /// The nearest admissible parameters, for a trial step out of positive ones. May
    /// fail to find any.
    #[doc(hidden)]
    fn repaired(self) -> Self {
        self
    }

    fn is_admissible(&self) -> bool {
        self.material(Elasticity::new(1.0, 0.0)).is_ok()
    }
}

/// Identified parameters: `Y = y0 + h * PEEQ`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LinearHardeningParams {
    pub y0: f64,
    pub h: f64,
}

/// `Y = k (epsilon_0 + PEEQ)^n`, with `0 < n <= 1`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SwiftParams {
    pub k: f64,
    pub epsilon_0: f64,
    pub n: f64,
}

/// `Y = y0 + k PEEQ^n`, with `0 < n <= 1`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LudwikParams {
    pub y0: f64,
    pub k: f64,
    pub n: f64,
}

/// `Y = y_inf - (y_inf - y0) exp(-c PEEQ)`, with `y_inf >= y0` and `c > 0`.
///
/// `y_inf = y0` is perfect plasticity, on which `c` has no effect. Softening
/// (`y_inf < y0`) and `c <= 0` are rejected: the return mapping needs a law which is
/// concave and does not decrease.
///
/// `c` has no unit. While `c PEEQ` stays small, the law is linear hardening with
/// `H = (y_inf - y0) c`, and the data determine only this product.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VoceParams {
    pub y0: f64,
    pub y_inf: f64,
    pub c: f64,
}

/// Hill48 yield criterion with a hardening law. The yield stress along the rolling
/// direction, `s11`, is the initial one of the law; for the others see
/// [`crate::constitutive::hill_plasticity`].
///
/// The values are those of the law, then `s22`, `s33` and `s12`, as for
/// [`HillPlasticity`](crate::constitutive::hill_plasticity::HillPlasticity).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HillParams<L> {
    pub hardening: L,
    pub yield_stresses: YieldStresses,
}

fn positive(values: &[f64]) -> bool {
    values.iter().all(|v| *v > 0.0 && v.is_finite())
}

impl Parameters for LinearHardeningParams {
    type Values = [f64; 2];
    type Material = Constants;

    const NAMES: &'static [&'static str] = &["Y0", "H"];

    fn values(&self) -> [f64; 2] {
        [self.y0, self.h]
    }

    fn from_values([y0, h]: [f64; 2]) -> Self {
        Self { y0, h }
    }

    fn material(&self, elasticity: Elasticity) -> Result<Constants, FastError> {
        self.check()?;
        let Elasticity {
            youngs_modulus: e,
            poisson_ratio: nu,
        } = elasticity;
        Ok(Constants::new(e, nu, self.y0, self.h))
    }

    fn chain(&self, _derivatives: &mut [f64; 2]) {}

    fn may_vanish(index: usize) -> bool {
        index == 1
    }
}

/// Von Mises with a hardening law in the general kernel. The parameters are those of the
/// law alone, so the kernel gives their derivatives directly.
macro_rules! von_mises {
    ($law:ident, [$($field:ident),+], $names:expr) => {
        impl Parameters for $law {
            type Values = [f64; 3];
            type Material = MisesConstants<Self>;

            const NAMES: &'static [&'static str] = &$names;

            fn values(&self) -> [f64; 3] {
                [$(self.$field),+]
            }

            fn from_values([$($field),+]: [f64; 3]) -> Self {
                Self { $($field),+ }
            }

            fn material(&self, elasticity: Elasticity) -> Result<MisesConstants<Self>, FastError> {
                self.check()?;
                Ok(MisesConstants::new(elasticity, *self))
            }

            fn chain(&self, _derivatives: &mut [f64; 3]) {}

            fn may_vanish(index: usize) -> bool {
                <Self as HardeningParameters>::may_vanish(index)
            }

            fn bent_step(&self, trial: Self, bounds: Option<&Bounds<Self>>) -> Self {
                HardeningParameters::bent_step(self, trial, bounds)
            }

            fn repaired(self) -> Self {
                HardeningParameters::repaired(self)
            }
        }
    };
}
von_mises!(SwiftParams, [k, epsilon_0, n], ["K", "e0", "n"]);
von_mises!(LudwikParams, [y0, k, n], ["Y0", "K", "n"]);
von_mises!(VoceParams, [y0, y_inf, c], ["Y0", "Yinf", "C"]);

/// A hardening law, on its own for von Mises or in [`HillParams`].
pub trait HardeningParameters: Law + Debug + PartialEq + 'static {
    /// Its parameters and three yield stresses.
    #[doc(hidden)]
    type HillValues: Copy
        + Debug
        + PartialEq
        + Send
        + Sync
        + AsRef<[f64]>
        + AsMut<[f64]>
        + IndexMut<usize, Output = f64>
        + 'static;
    #[doc(hidden)]
    const HILL_NAMES: &'static [&'static str];

    #[doc(hidden)]
    fn with_yield_stresses(&self, others: YieldStresses) -> Self::HillValues;
    #[doc(hidden)]
    fn split(values: &Self::HillValues) -> (Self, YieldStresses);
    #[doc(hidden)]
    fn check(&self) -> Result<(), FastError>;
    #[doc(hidden)]
    fn may_vanish(_index: usize) -> bool {
        false
    }
    #[doc(hidden)]
    fn bent_step(&self, trial: Self, _bounds: Option<&Bounds<Self>>) -> Self {
        trial
    }
    #[doc(hidden)]
    fn repaired(self) -> Self {
        self
    }
}

impl Law for LinearHardeningParams {
    const COUNT: usize = 2;
    type Vectors<S: Simd> = LinearVectors<S>;

    #[inline(always)]
    fn splat<S: Simd>(&self) -> LinearVectors<S> {
        LinearVectors::new(self.y0, self.h)
    }

    fn initial(&self) -> (f64, [f64; MAX_LAW]) {
        (self.y0, [1.0, 0.0, 0.0])
    }
}

impl HardeningParameters for LinearHardeningParams {
    type HillValues = [f64; 5];
    const HILL_NAMES: &'static [&'static str] = &["Y0", "H", "s22", "s33", "s12"];

    fn with_yield_stresses(&self, YieldStresses { s22, s33, s12 }: YieldStresses) -> [f64; 5] {
        [self.y0, self.h, s22, s33, s12]
    }

    fn split(&[y0, h, s22, s33, s12]: &[f64; 5]) -> (Self, YieldStresses) {
        (Self { y0, h }, YieldStresses { s22, s33, s12 })
    }

    fn check(&self) -> Result<(), FastError> {
        if positive(&[self.y0]) && self.h >= 0.0 && self.h.is_finite() {
            Ok(())
        } else {
            Err(FastError::InvalidParameters)
        }
    }

    fn may_vanish(index: usize) -> bool {
        index == 1
    }
}

impl Law for SwiftParams {
    const COUNT: usize = 3;
    type Vectors<S: Simd> = SwiftVectors<S>;

    #[inline(always)]
    fn splat<S: Simd>(&self) -> SwiftVectors<S> {
        SwiftVectors::new(self.k, self.epsilon_0, self.n)
    }

    fn initial(&self) -> (f64, [f64; MAX_LAW]) {
        let Self { k, epsilon_0, n } = *self;
        let y0 = k * epsilon_0.powf(n);
        (y0, [y0 / k, n * y0 / epsilon_0, y0 * epsilon_0.ln()])
    }
}

impl HardeningParameters for SwiftParams {
    type HillValues = [f64; 6];
    const HILL_NAMES: &'static [&'static str] = &["K", "e0", "n", "s22", "s33", "s12"];

    fn with_yield_stresses(&self, YieldStresses { s22, s33, s12 }: YieldStresses) -> [f64; 6] {
        [self.k, self.epsilon_0, self.n, s22, s33, s12]
    }

    fn split(&[k, epsilon_0, n, s22, s33, s12]: &[f64; 6]) -> (Self, YieldStresses) {
        (Self { k, epsilon_0, n }, YieldStresses { s22, s33, s12 })
    }

    fn check(&self) -> Result<(), FastError> {
        if positive(&[self.k, self.epsilon_0, self.n, self.initial().0]) && self.n <= 1.0 {
            Ok(())
        } else {
            Err(FastError::InvalidHardening(
                "Swift hardening needs K > 0, e0 > 0 and 0 < n <= 1",
            ))
        }
    }

    fn repaired(self) -> Self {
        Self {
            n: self.n.min(1.0),
            ..self
        }
    }
}

impl Law for LudwikParams {
    const COUNT: usize = 3;
    type Vectors<S: Simd> = LudwikVectors<S>;

    #[inline(always)]
    fn splat<S: Simd>(&self) -> LudwikVectors<S> {
        LudwikVectors::new(self.y0, self.k, self.n)
    }

    fn initial(&self) -> (f64, [f64; MAX_LAW]) {
        (self.y0, [1.0, 0.0, 0.0])
    }
}

impl HardeningParameters for LudwikParams {
    type HillValues = [f64; 6];
    const HILL_NAMES: &'static [&'static str] = &["Y0", "K", "n", "s22", "s33", "s12"];

    fn with_yield_stresses(&self, YieldStresses { s22, s33, s12 }: YieldStresses) -> [f64; 6] {
        [self.y0, self.k, self.n, s22, s33, s12]
    }

    fn split(&[y0, k, n, s22, s33, s12]: &[f64; 6]) -> (Self, YieldStresses) {
        (Self { y0, k, n }, YieldStresses { s22, s33, s12 })
    }

    fn check(&self) -> Result<(), FastError> {
        if positive(&[self.y0, self.k, self.n]) && self.n <= 1.0 {
            Ok(())
        } else {
            Err(FastError::InvalidHardening(
                "Ludwik hardening needs Y0 > 0, K > 0 and 0 < n <= 1",
            ))
        }
    }

    fn repaired(self) -> Self {
        Self {
            n: self.n.min(1.0),
            ..self
        }
    }
}

impl Law for VoceParams {
    const COUNT: usize = 3;
    type Vectors<S: Simd> = VoceVectors<S>;

    #[inline(always)]
    fn splat<S: Simd>(&self) -> VoceVectors<S> {
        VoceVectors::new(self.y0, self.y_inf, self.c)
    }

    fn initial(&self) -> (f64, [f64; MAX_LAW]) {
        (self.y0, [1.0, 0.0, 0.0])
    }
}

impl HardeningParameters for VoceParams {
    type HillValues = [f64; 6];
    const HILL_NAMES: &'static [&'static str] = &["Y0", "Yinf", "C", "s22", "s33", "s12"];

    fn with_yield_stresses(&self, YieldStresses { s22, s33, s12 }: YieldStresses) -> [f64; 6] {
        [self.y0, self.y_inf, self.c, s22, s33, s12]
    }

    fn split(&[y0, y_inf, c, s22, s33, s12]: &[f64; 6]) -> (Self, YieldStresses) {
        (Self { y0, y_inf, c }, YieldStresses { s22, s33, s12 })
    }

    fn check(&self) -> Result<(), FastError> {
        if positive(&[self.y0, self.y_inf, self.c]) && self.y_inf >= self.y0 {
            Ok(())
        } else {
            Err(FastError::InvalidHardening(
                "Voce hardening needs Y0 > 0, Yinf >= Y0 and C > 0",
            ))
        }
    }

    /// While `c p` is small, the data determine the initial slope `(y_inf - y0) c` well, and
    /// `y_inf` and `c` alone hardly: a valley along a hyperbola, in which straight steps
    /// creep. This one is straight in the initial slope and `c`, also where it meets a bound.
    fn bent_step(&self, trial: Self, bounds: Option<&Bounds<Self>>) -> Self {
        let clamp = |law: Self| bounds.map_or(law, |b| b.clamp(law));
        // As the optimiser limits a decrease to a tenth.
        let c = trial.c.min(10.0 * self.c);
        let Self { y0, c, .. } = clamp(Self { c, ..trial });
        if trial.y_inf == self.y_inf {
            // Held at a bound.
            return Self { y0, c, ..trial };
        }
        let before = self.y_inf - self.y0;
        let change = trial.y_inf - trial.y0 - before;
        let rise = before + change * self.c / c;
        let y_inf = y0 + rise;
        let limited = clamp(Self { y0, y_inf, c }).y_inf;
        if limited != y_inf && rise > 0.0 && limited > y0 {
            let c = c * rise / (limited - y0);
            return Self {
                y0,
                y_inf: limited,
                c,
            };
        }
        Self { y0, y_inf, c }
    }

    /// A step into softening goes to a little hardening. Not to none, where nothing
    /// depends on `c` and the optimiser would have to stop.
    fn repaired(self) -> Self {
        const LEAST_RISE: f64 = 0.01;
        if self.y_inf > self.y0 {
            return self;
        }
        Self {
            y_inf: (1.0 + LEAST_RISE) * self.y0,
            ..self
        }
    }
}

impl<L: HardeningParameters> HillParams<L> {
    fn coefficients(&self) -> Result<HillCoefficients, FastError> {
        self.hardening.check()?;
        HillCoefficients::new(self.hardening.initial().0, self.yield_stresses).map_err(|error| {
            match error {
                HillError::NotConvex { .. } => FastError::NotConvex,
                _ => FastError::InvalidYieldStress,
            }
        })
    }
}

impl<L: HardeningParameters> Parameters for HillParams<L> {
    type Values = L::HillValues;
    type Material = HillConstants<L>;

    const NAMES: &'static [&'static str] = L::HILL_NAMES;

    fn values(&self) -> L::HillValues {
        self.hardening.with_yield_stresses(self.yield_stresses)
    }

    fn from_values(values: L::HillValues) -> Self {
        let (hardening, yield_stresses) = L::split(&values);
        Self {
            hardening,
            yield_stresses,
        }
    }

    fn material(&self, elasticity: Elasticity) -> Result<HillConstants<L>, FastError> {
        let Elasticity {
            youngs_modulus: e,
            poisson_ratio: nu,
        } = elasticity;
        Ok(HillConstants::new(
            e,
            nu,
            self.hardening,
            self.coefficients()?,
        ))
    }

    fn chain(&self, derivatives: &mut L::HillValues) {
        // The parameters were checked when the derivatives were computed.
        if let Ok(r) = self.coefficients() {
            let YieldStresses { s22, s33, s12 } = self.yield_stresses;
            HillConstants::chain(&self.hardening, r, s22, s33, s12, derivatives.as_mut());
        }
    }

    fn may_vanish(index: usize) -> bool {
        L::may_vanish(index)
    }

    fn bent_step(&self, trial: Self, bounds: Option<&Bounds<Self>>) -> Self {
        let bounds = bounds.map(|b| b.map(|m| m.hardening));
        Self {
            hardening: self.hardening.bent_step(trial.hardening, bounds.as_ref()),
            ..trial
        }
    }

    /// Moves `s33` alone, to just inside the limit of convexity.
    fn repaired(self) -> Self {
        /// Distance from the limit, relative to the admissible interval of `1 / s33`.
        const MARGIN: f64 = 1e-3;
        let hardening = self.hardening.repaired();
        let mut yield_stresses = self.yield_stresses;
        let (a, b) = (1.0 / hardening.initial().0, 1.0 / yield_stresses.s22);
        let (low, high) = ((a - b).abs(), a + b);
        let margin = MARGIN * (high - low);
        let inverse = 1.0 / yield_stresses.s33;
        let inside = inverse.max(low + margin).min(high - margin);
        // Untouched otherwise: 1 / (1 / s33) need not be s33.
        if inside != inverse {
            yield_stresses.s33 = 1.0 / inside;
        }
        Self {
            hardening,
            yield_stresses,
        }
    }
}

/// Limits of the parameters in an identification.
#[derive(Clone, Copy, Debug)]
pub struct Bounds<M> {
    pub lower: M,
    pub upper: M,
}

impl<M> Bounds<M> {
    /// Limits of a part of the parameters.
    pub(super) fn map<N>(&self, part: impl Fn(&M) -> N) -> Bounds<N> {
        Bounds {
            lower: part(&self.lower),
            upper: part(&self.upper),
        }
    }
}

impl<M: Parameters> Bounds<M> {
    pub(super) fn is_valid(&self) -> bool {
        let (lower, upper) = (self.lower.values(), self.upper.values());
        lower
            .as_ref()
            .iter()
            .zip(upper.as_ref())
            .all(|(l, u)| l <= u)
    }

    pub(super) fn clamp(&self, params: M) -> M {
        let mut values = params.values();
        let limits = (self.lower.values(), self.upper.values());
        for (i, v) in values.as_mut().iter_mut().enumerate() {
            *v = v.max(limits.0[i]).min(limits.1[i]);
        }
        M::from_values(values)
    }

    /// Names of the parameters which lie on a bound.
    pub fn active(&self, params: &M) -> Vec<&'static str> {
        let values = params.values();
        let (lower, upper) = (self.lower.values(), self.upper.values());
        (0..M::NAMES.len())
            .filter(|&i| values[i] <= lower[i] || values[i] >= upper[i])
            .map(|i| M::NAMES[i])
            .collect()
    }
}
