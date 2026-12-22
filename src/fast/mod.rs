//! Fast CPU path for plane-stress von Mises plasticity with linear hardening.
//!
//! Same physics as [`VMPlasticity`](crate::constitutive::vm_plasticity::VMPlasticity),
//! which stays the readable scalar reference, but organised around the hardware:
//!
//! - `prepare`: small strain or large deformation, decided before the solver;
//! - [`layout`]: only valid points, in blocks which are contiguous in time;
//! - [`kernel`](self): one Newton solve shared by all lanes of a SIMD vector;
//! - blocks are spread over threads with rayon;
//! - virtual work, and its derivatives with respect to (Y0, H), are summed on
//!   the fly, so identification never stores a stress field;
//! - `sensitivity`: virtual fields which follow the stress sensitivity, updated
//!   during identification.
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

mod identify;
mod kernel;
pub mod layout;
mod prepare;
mod sensitivity;
mod simd;

pub use identify::{Evaluation, Fit, LmOptions, Problem};
pub use layout::{PackedStrain, PackedVirtualFields, StressHistory};
pub use sensitivity::{SensitivityFields, SensitivityKind, SensitivityOptions, UpdateRule};
pub use simd::Backend;

use crate::vfs::MeshError;
use kernel::{Constants, NSUM, StressTask, WorkTask};
use layout::{BLOCK, NC};
use rayon::prelude::*;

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
    InvalidOption(&'static str),
    /// Not available for this kind of problem.
    Unsupported(&'static str),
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
            Self::InvalidOption(what) | Self::Unsupported(what) => f.write_str(what),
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

/// Identified parameters: `Y = y0 + h * PEEQ`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LinearHardeningParams {
    pub y0: f64,
    pub h: f64,
}

/// The model with a parameter set, and the instruction set to run it with.
///
/// Work runs on the current rayon thread pool; use `ThreadPool::install` to
/// choose a thread count.
#[derive(Clone, Copy, Debug)]
pub struct FastVonMises {
    constants: Constants,
    backend: Backend,
    volume_change: bool,
}

impl FastVonMises {
    pub fn new(elasticity: Elasticity, params: LinearHardeningParams) -> Result<Self, FastError> {
        let LinearHardeningParams { y0, h } = params;
        if !(y0 > 0.0 && y0.is_finite() && h >= 0.0 && h.is_finite()) {
            return Err(FastError::InvalidParameters);
        }
        let Elasticity {
            youngs_modulus: e,
            poisson_ratio: nu,
        } = elasticity;
        Ok(Self {
            constants: Constants::new(e, nu, y0, h),
            backend: Backend::detect(),
            volume_change: false,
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
                simd::dispatch(
                    self.backend,
                    StressTask {
                        constants: self.constants,
                        ntime: strain.ntime,
                        strain: strain_part,
                        out,
                    },
                )
            });
        Ok(())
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
        Ok(sums.chunks_exact(NSUM).map(|s| s[0]).collect())
    }

    /// Internal virtual work and its derivatives `[d/dY0, d/dH]`, in one pass.
    pub fn internal_work_and_jacobian(
        &self,
        strain: &PackedStrain,
        fields: &PackedVirtualFields,
    ) -> Result<(Vec<f64>, Vec<[f64; 2]>), FastError> {
        let sums = if self.volume_change {
            self.accumulate::<true, true>(strain, fields)?
        } else {
            self.accumulate::<true, false>(strain, fields)?
        };
        Ok(sums
            .chunks_exact(NSUM)
            .map(|s| (s[0], [s[1], s[2]]))
            .unzip())
    }

    fn accumulate<const JAC: bool, const VOL: bool>(
        &self,
        strain: &PackedStrain,
        fields: &PackedVirtualFields,
    ) -> Result<Vec<f64>, FastError> {
        if !fields.matches(strain) {
            return Err(FastError::Shape("virtual fields and strain differ"));
        }
        let (ntime, nfields, steps) = (strain.ntime, fields.nfields, fields.steps);
        let nsums = ntime * nfields * NSUM;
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
                    WorkTask::<JAC, VOL> {
                        constants: self.constants,
                        ntime,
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
        Ok(total)
    }
}
