//! Fast CPU path for plane-stress plasticity: von Mises, Hill48 and Yld2000-2D, each with
//! linear, Swift, Ludwik or Voce hardening.
//!
//! Same physics as [`VMPlasticity`](crate::constitutive::vm_plasticity::VMPlasticity)
//! and [`HillPlasticity`](crate::constitutive::hill_plasticity::HillPlasticity), which
//! stay the readable scalar references, but organised around the hardware:
//!
//! - `prepare`: small strain or large deformation, decided before the solver;
//! - [`layout`]: only valid points, in blocks which are contiguous in time;
//! - `kernel`, `mises`, `hill` and `yld2000`: one Newton solve shared by all lanes of a SIMD vector;
//! - blocks are spread over threads with rayon;
//! - virtual work, and its derivatives with respect to the parameters, are summed on
//!   the fly, so identification never stores a stress field;
//! - `sensitivity`: virtual fields which follow the stress sensitivity, updated
//!   during identification;
//! - `unloading`: what to do where noise unloads a yielding point, see [`Unloading`].
//!
//! The type of the parameters chooses the material model, see [`Parameters`]. Data do
//! not depend on it, except for the angle of the rolling direction.
//!
//! ```no_run
//! # fn main() -> Result<(), vfm_rust::fast::FastError> {
//! # let (f, fields, new_fields, area, force): (vfm_rust::GradientSeries,
//! #     Vec<vfm_rust::VirtualGradient>, Vec<vfm_rust::VirtualGradient>,
//! #     ndarray::Array2<f64>, vfm_rust::Force) = todo!();
//! use vfm_rust::fast::{Elasticity, LinearHardeningParams, LmOptions, Problem};
//!
//! // Or `Problem::small_strain`, with a strain history. The rest is the same.
//! let mut problem =
//!     Problem::large_deformation(Elasticity::new(205_000.0, 0.3), &f, &fields, &area, &force)?;
//! let start = LinearHardeningParams { y0: 210.0, h: 1600.0 };
//! let fit = problem.identify(start, &LmOptions::default())?;
//! println!("Y0 = {}, H = {}", fit.params.y0, fit.params.h);
//!
//! // Other virtual fields on the same data: only the weights are computed again.
//! problem.set_virtual_fields(&new_fields)?;
//! let fit = problem.identify(fit.params, &LmOptions::default())?;
//! # Ok(()) }
//! ```
//!
//! Anisotropy needs several tests with different material angles, and bounds:
//!
//! ```no_run
//! # fn main() -> Result<(), vfm_rust::fast::FastError> {
//! # let (at_0, at_45, at_90): (vfm_rust::fast::Problem, vfm_rust::fast::Problem,
//! #     vfm_rust::fast::Problem) = todo!();
//! use vfm_rust::fast::{Bounds, HillParams, LmOptions, SwiftParams, YieldStresses, identify_tests};
//!
//! let tests = [
//!     at_0,
//!     at_45.with_material_angle(45.0)?,
//!     at_90.with_material_angle(90.0)?,
//! ];
//! let params = |k, epsilon_0, n, s22, s33, s12| HillParams {
//!     hardening: SwiftParams { k, epsilon_0, n },
//!     yield_stresses: YieldStresses { s22, s33, s12 },
//! };
//! let bounds = Bounds {
//!     lower: params(100.0, 1e-4, 0.05, 80.0, 80.0, 40.0),
//!     upper: params(2000.0, 0.1, 0.8, 400.0, 400.0, 250.0),
//! };
//! let start = params(500.0, 0.01, 0.2, 200.0, 200.0, 115.0);
//! let fit = identify_tests(&tests, start, Some(&bounds), &LmOptions::default())?;
//! println!("{:?}, on a bound: {:?}", fit.params, bounds.active(&fit.params));
//! # Ok(()) }
//! ```

mod hardening;
mod hill;
mod identify;
mod kernel;
pub mod layout;
mod mises;
mod parameters;
mod prepare;
mod sensitivity;
pub(crate) mod simd;
mod unloading;
mod yld2000;

pub use crate::constitutive::Unloading;
pub use crate::constitutive::hill_plasticity::YieldStresses;
pub use identify::{Evaluation, Fit, LmOptions, Problem, identify_tests};
pub use layout::{PackedStrain, PackedVirtualFields, StressHistory};
pub use parameters::{
    Bounds, HardeningParameters, HillParams, LinearHardeningParams, LudwikParams, Parameters,
    SwiftParams, VoceParams,
};
pub use sensitivity::{
    SensitivityFields, SensitivityKind, SensitivityOptions, UpdateRule,
    identify_tests_with_sensitivity,
};
pub use simd::Backend;
pub use unloading::UnloadingCount;
pub use yld2000::{Yld2000Law, Yld2000Params, Yld2000Rolling};

use crate::vfs::MeshError;
use kernel::{PlasticStrainTask, StressTask, WorkTask};
use layout::{BLOCK, NC};
use rayon::prelude::*;
use unloading::{CountTask, with_treatment};

/// Blocks handed to a thread at a time.
const BLOCKS_PER_TASK: usize = 16;

/// Why the fast path rejected its input.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FastError {
    Shape(&'static str),
    NonFinite(&'static str),
    /// No valid points, time steps or virtual fields.
    Empty,
    /// The deformation gradient has det F <= 0 somewhere.
    NonPositiveVolume,
    /// Y0 must be positive and H non-negative.
    InvalidParameters,
    InvalidHardening(&'static str),
    /// The yield stresses of Hill48 must be positive and finite.
    InvalidYieldStress,
    /// The parameters of Yld2000-2D must be positive and finite.
    InvalidAlphas,
    /// The Hill48 yield surface is not closed.
    NotConvex,
    InvalidOption(&'static str),
    /// The return mapping failed at some point, or the strain was out of range.
    NotConverged,
    /// The virtual mesh could not be built.
    Mesh(MeshError),
}

impl std::fmt::Display for FastError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Shape(what) => write!(f, "shape mismatch: {what}"),
            Self::NonFinite(what) => write!(f, "NaN or infinity in {what}"),
            Self::Empty => write!(f, "no valid points, time steps or virtual fields"),
            Self::NonPositiveVolume => write!(f, "deformation gradient with det F <= 0"),
            Self::InvalidParameters => write!(f, "Y0 must be positive and H non-negative"),
            Self::InvalidHardening(what) | Self::InvalidOption(what) => f.write_str(what),
            Self::InvalidYieldStress => write!(f, "yield stresses must be positive"),
            Self::InvalidAlphas => write!(f, "Yld2000-2D parameters must be positive"),
            Self::NotConvex => write!(
                f,
                "the yield surface is not convex: \
                 |1/s11 - 1/s22| < 1/s33 < 1/s11 + 1/s22 does not hold"
            ),
            Self::NotConverged => write!(f, "the return mapping did not converge"),
            Self::Mesh(error) => write!(f, "{error}"),
        }
    }
}

impl std::error::Error for FastError {}

/// Fixed elastic constants.
#[derive(Clone, Copy, Debug)]
pub struct Elasticity {
    pub youngs_modulus: f64,
    pub poisson_ratio: f64,
}

impl Elasticity {
    pub fn new(youngs_modulus: f64, poisson_ratio: f64) -> Self {
        Self {
            youngs_modulus,
            poisson_ratio,
        }
    }
}

/// A material with a parameter set, and the instruction set to run it with.
///
/// Work runs on the current rayon thread pool; use `ThreadPool::install` to
/// choose a thread count.
#[derive(Clone, Copy, Debug)]
pub struct FastModel<M: Parameters> {
    params: M,
    material: M::Material,
    backend: Backend,
    volume_change: bool,
    unloading: Unloading,
}

/// Von Mises with linear hardening.
pub type FastVonMises = FastModel<LinearHardeningParams>;

/// Von Mises with Ludwik hardening, `Y = Y0 + K p^n`.
pub type FastLudwik = FastModel<LudwikParams>;

/// Hill48 with the hardening law `L`.
pub type FastHill<L> = FastModel<HillParams<L>>;

impl<M: Parameters> FastModel<M> {
    pub fn new(elasticity: Elasticity, params: M) -> Result<Self, FastError> {
        Ok(Self {
            params,
            material: params.material(elasticity)?,
            backend: Backend::detect(),
            volume_change: false,
            unloading: Unloading::default(),
        })
    }

    /// Force an instruction set. Falls back to portable code if unavailable.
    pub fn with_backend(mut self, backend: Backend) -> Self {
        self.backend = backend;
        self
    }

    /// Scale virtual work by `J = exp((1 - 2 nu) / E (s11 + s22))`, the elastic
    /// volume change, as large deformation requires. Stress is not affected.
    pub fn with_volume_change(mut self, enabled: bool) -> Self {
        self.volume_change = enabled;
        self
    }

    /// How to treat elastic steps of yielding points.
    pub fn with_unloading(mut self, unloading: Unloading) -> Self {
        self.unloading = unloading;
        self
    }

    /// Reconstruct the full stress history into a reusable buffer.
    pub fn stress_into(
        &self,
        strain: &PackedStrain,
        out: &mut StressHistory,
    ) -> Result<(), FastError> {
        if out.data.len() != strain.data.len() {
            return Err(FastError::Shape("stress buffer and strain differ"));
        }
        let task_len = BLOCKS_PER_TASK * strain.ntime * NC * BLOCK;
        strain
            .data
            .par_chunks(task_len)
            .zip(out.data.par_chunks_mut(task_len))
            .for_each(|(strain_part, out)| {
                with_treatment!(self.unloading, TREAT => simd::dispatch(
                    self.backend,
                    StressTask::<_, TREAT> {
                        material: self.material,
                        ntime: strain.ntime,
                        unloading: self.unloading,
                        turn: strain.turn(),
                        strain: strain_part,
                        out,
                    },
                ))
            });
        Ok(())
    }

    /// Equivalent plastic strain of the valid points after the last load step.
    pub fn plastic_strain(&self, strain: &PackedStrain) -> Vec<f64> {
        let mut out = vec![0.0; strain.nblocks() * BLOCK];
        strain
            .data
            .par_chunks(BLOCKS_PER_TASK * strain.ntime * NC * BLOCK)
            .zip(out.par_chunks_mut(BLOCKS_PER_TASK * BLOCK))
            .for_each(|(strain_part, out)| {
                with_treatment!(self.unloading, TREAT => simd::dispatch(
                    self.backend,
                    PlasticStrainTask::<_, TREAT> {
                        material: self.material,
                        ntime: strain.ntime,
                        unloading: self.unloading,
                        strain: strain_part,
                        out,
                    },
                ))
            });
        out.truncate(strain.len());
        out
    }

    /// How many point-steps flow, and how many are elastic although the point has
    /// yielded before.
    pub fn count_unloading(&self, strain: &PackedStrain) -> UnloadingCount {
        strain
            .data
            .par_chunks(BLOCKS_PER_TASK * strain.ntime * NC * BLOCK)
            .map(|strain_part| {
                let mut out = UnloadingCount::default();
                let task = CountTask {
                    material: self.material,
                    ntime: strain.ntime,
                    unloading: self.unloading,
                    strain: strain_part,
                    out: &mut out,
                };
                simd::dispatch(self.backend, task);
                out
            })
            .reduce(UnloadingCount::default, UnloadingCount::add)
    }

    /// Internal virtual work `[time * nfields + field]`, without storing stress.
    pub fn internal_work(
        &self,
        strain: &PackedStrain,
        fields: &PackedVirtualFields,
    ) -> Result<Vec<f64>, FastError> {
        let sums = if self.volume_change {
            self.accumulate::<false, true>(strain, fields)?
        } else {
            self.accumulate::<false, false>(strain, fields)?
        };
        Ok(sums.iter().step_by(Self::NSUM).copied().collect())
    }

    /// Internal virtual work and its derivatives with respect to each parameter, in
    /// one pass.
    pub fn internal_work_and_jacobian(
        &self,
        strain: &PackedStrain,
        fields: &PackedVirtualFields,
    ) -> Result<(Vec<f64>, Vec<M::Values>), FastError> {
        let sums = if self.volume_change {
            self.accumulate::<true, true>(strain, fields)?
        } else {
            self.accumulate::<true, false>(strain, fields)?
        };
        Ok(sums
            .chunks(Self::NSUM)
            .map(|s| (s[0], self.params.reduce(&s[1..])))
            .unzip())
    }

    /// Sums per time step and field: work, and its derivatives.
    const NSUM: usize = 1 + M::KERNEL_DERIVATIVES;

    fn accumulate<const JAC: bool, const VOL: bool>(
        &self,
        strain: &PackedStrain,
        fields: &PackedVirtualFields,
    ) -> Result<Vec<f64>, FastError> {
        with_treatment!(self.unloading, TREAT => self.accumulate_as::<JAC, VOL, TREAT>(strain, fields))
    }

    fn accumulate_as<const JAC: bool, const VOL: bool, const TREAT: bool>(
        &self,
        strain: &PackedStrain,
        fields: &PackedVirtualFields,
    ) -> Result<Vec<f64>, FastError> {
        if !fields.matches(strain) {
            return Err(FastError::Shape("virtual fields and strain differ"));
        }
        let (ntime, nfields, steps) = (strain.ntime, fields.nfields, fields.steps);
        let nsums = ntime * nfields * Self::NSUM;
        // Partial sums are added in task order, so the result does not depend on
        // the number of threads.
        let partial: Vec<Vec<f64>> = strain
            .data
            .par_chunks(BLOCKS_PER_TASK * ntime * NC * BLOCK)
            .zip(
                fields
                    .data
                    .par_chunks(BLOCKS_PER_TASK * steps * nfields * NC * BLOCK),
            )
            .map(|(strain_part, weights)| {
                let mut out = vec![0.0; nsums];
                simd::dispatch(
                    self.backend,
                    WorkTask::<_, JAC, VOL, TREAT> {
                        material: self.material,
                        ntime,
                        unloading: self.unloading,
                        nfields,
                        weight_steps: steps,
                        strain: strain_part,
                        weights,
                        out: &mut out,
                    },
                );
                out
            })
            .collect();
        let mut total = vec![0.0; nsums];
        for part in &partial {
            for (t, p) in total.iter_mut().zip(part) {
                *t += p;
            }
        }
        if total.iter().any(|v| v.is_nan()) {
            return Err(FastError::NotConverged);
        }
        Ok(total)
    }
}
