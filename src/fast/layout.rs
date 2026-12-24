//! Memory layout: compacted, blocked structure-of-arrays.
//!
//! Points which are NaN in the measurement grid are dropped. The rest are cut
//! into blocks of [`BLOCK`] points. Within a block, data are ordered by time
//! step, then component, then point:
//!
//! ```text
//! block 0: | t0: s[BLOCK] d[BLOCK] t[BLOCK] | t1: s.. d.. t.. | ...
//! block 1: | ...
//! ```
//!
//! so the kernel reads one linear stream while it marches a block through time.

use rayon::prelude::*;

use super::{FastError, prepare};
use crate::models::{GradientSeries, TimeSeries};

/// Points per block. A multiple of 8, so that every backend can tile it.
pub const BLOCK: usize = 32;

/// Element type of the stored strain increments and virtual-field weights.
///
/// Arithmetic is always f64. Storing inputs as f32 halves memory traffic, and
/// costs a relative rounding error of 6e-8 per strain *increment*.
pub(crate) type Stored = f32;

/// Number of tensor components.
pub(crate) const NC: usize = 3;

/// Turn from specimen to material axes, counter-clockwise.
///
/// In the stored basis the trace stays, and the other two components of strain, of
/// weights and of the kernel's stress turn as a vector by twice the angle.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Turn {
    /// Of twice the angle.
    pub cos: f64,
    pub sin: f64,
}

impl Turn {
    pub(crate) const NONE: Self = Self { cos: 1.0, sin: 0.0 };

    /// `None` for no turn at all, which costs nothing.
    pub(crate) fn degrees(angle: f64) -> Option<Self> {
        let (sin, cos) = (2.0 * angle.to_radians()).sin_cos();
        (angle != 0.0).then_some(Self { cos, sin })
    }

    /// Turn packed values in place, `[...][component][point]`.
    pub(crate) fn apply(self, data: &mut [Stored]) {
        data.par_chunks_mut(NC * BLOCK).for_each(|step| {
            let (d, g) = step[BLOCK..].split_at_mut(BLOCK);
            for (d, g) in d.iter_mut().zip(g) {
                let (old_d, old_g) = (f64::from(*d), f64::from(*g));
                *d = (self.cos * old_d - self.sin * old_g) as Stored;
                *g = (self.sin * old_d + self.cos * old_g) as Stored;
            }
        });
    }
}

/// Strain increments of the valid points, in the packed layout.
///
/// The last block is padded with zero strain, which stays elastic.
///
/// Components are stored as `(e11 + e22, e22 - e11, 2 e12)`. In this basis
/// isotropic elasticity and the von Mises return mapping are both diagonal.
///
/// They refer to material axes, see [`with_material_angle`](Self::with_material_angle).
pub struct PackedStrain {
    pub(crate) data: Vec<Stored>,
    /// Row-major grid index of each valid point, in packed order.
    pub(crate) grid_index: Vec<usize>,
    pub(crate) shape: (usize, usize),
    pub(crate) ntime: usize,
    /// Degrees.
    pub(crate) material_angle: f64,
}

impl PackedStrain {
    /// Turn the strain to material axes, whose first one, the rolling direction, is
    /// `degrees` counter-clockwise from the horizontal specimen axis. The angle is 0
    /// at first; a new one replaces that before.
    ///
    /// Stress still comes out in specimen axes.
    pub fn with_material_angle(mut self, degrees: f64) -> Result<Self, FastError> {
        if !degrees.is_finite() {
            return Err(FastError::NonFinite("material angle"));
        }
        if let Some(turn) = Turn::degrees(degrees - self.material_angle) {
            turn.apply(&mut self.data);
        }
        self.material_angle = degrees;
        Ok(self)
    }

    /// Degrees.
    pub fn material_angle(&self) -> f64 {
        self.material_angle
    }

    pub(crate) fn turn(&self) -> Option<Turn> {
        Turn::degrees(self.material_angle)
    }

    /// Pack strain *increments* (see [`TimeSeries::compute_increments`]).
    ///
    /// A point is dropped if any component is NaN at any time step.
    pub fn from_increments(increments: &TimeSeries) -> Result<Self, FastError> {
        prepare::pack_increments(increments)
    }

    /// Pack the increments of a *total* strain history, starting from zero.
    pub fn from_strain(strain: &TimeSeries) -> Result<Self, FastError> {
        prepare::pack_strain(strain)
    }

    /// Pack the increments of `ln U`, where `F = R U` is the deformation gradient.
    pub fn from_deformation(deformation: &GradientSeries) -> Result<Self, FastError> {
        prepare::pack_deformation(deformation).map(|(strain, _)| strain)
    }

    /// Number of valid points.
    pub fn len(&self) -> usize {
        self.grid_index.len()
    }

    pub fn is_empty(&self) -> bool {
        self.grid_index.is_empty()
    }

    /// Row and column of every valid point, in the order of
    /// [`FastModel::plastic_strain`](super::FastModel::plastic_strain) and
    /// [`StressHistory::at`].
    pub fn points(&self) -> impl ExactSizeIterator<Item = (usize, usize)> + '_ {
        let nx = self.shape.1;
        self.grid_index.iter().map(move |&g| (g / nx, g % nx))
    }

    pub fn ntime(&self) -> usize {
        self.ntime
    }

    pub fn nblocks(&self) -> usize {
        self.grid_index.len().div_ceil(BLOCK)
    }
}

/// Virtual strain fields multiplied by point area, packed like the strain.
///
/// Built by [`Problem`](super::Problem), which can also overwrite them cheaply.
#[derive(Default)]
pub struct PackedVirtualFields {
    /// `[block][step][field][component][point]`
    pub(crate) data: Vec<Stored>,
    pub(crate) nfields: usize,
    /// 1 if no weight depends on time, otherwise the number of load steps.
    pub(crate) steps: usize,
    pub(crate) npoints: usize,
}

impl PackedVirtualFields {
    pub fn nfields(&self) -> usize {
        self.nfields
    }

    /// Whether the weights differ between load steps.
    pub fn varies_in_time(&self) -> bool {
        self.steps > 1
    }

    /// Work of a stress `[block][time][a, b, c][point]`, `[time * nfields + field]`.
    pub(crate) fn work_of(&self, stress: &[f64]) -> Vec<f64> {
        let step_len = NC * BLOCK;
        let ntime = stress.len() / step_len / self.npoints.div_ceil(BLOCK);
        let weights_len = self.nfields * step_len;
        let stride = if self.steps == 1 { 0 } else { weights_len };
        // Added in the order of the blocks, whatever the number of threads.
        let partial: Vec<Vec<f64>> = stress
            .par_chunks(ntime * step_len)
            .zip(self.data.par_chunks(self.steps * weights_len))
            .map(|(stress, weights)| {
                let mut out = Vec::with_capacity(ntime * self.nfields);
                for (t, stress) in stress.chunks_exact(step_len).enumerate() {
                    let weights = &weights[t * stride..][..weights_len];
                    out.extend(weights.chunks_exact(step_len).map(|w| -> f64 {
                        w.iter().zip(stress).map(|(w, s)| f64::from(*w) * s).sum()
                    }));
                }
                out
            })
            .collect();
        let mut total = vec![0.0; ntime * self.nfields];
        for part in &partial {
            for (t, p) in total.iter_mut().zip(part) {
                *t += p;
            }
        }
        total
    }

    pub(crate) fn matches(&self, strain: &PackedStrain) -> bool {
        self.npoints == strain.len() && [1, strain.ntime].contains(&self.steps)
    }
}

/// Stress history of the valid points, `[block][time][s11, s22, s12][point]`.
///
/// Allocate once with [`StressHistory::for_strain`] and reuse it between calls.
pub struct StressHistory {
    pub(crate) data: Vec<f64>,
    npoints: usize,
    ntime: usize,
}

impl StressHistory {
    pub fn for_strain(strain: &PackedStrain) -> Self {
        Self {
            data: vec![0.0; strain.data.len()],
            npoints: strain.len(),
            ntime: strain.ntime,
        }
    }

    /// `(s11, s22, s12)` of the `i`-th valid point at time step `t`.
    pub fn at(&self, i: usize, t: usize) -> (f64, f64, f64) {
        assert!(i < self.npoints && t < self.ntime);
        let at = ((i / BLOCK) * self.ntime + t) * NC * BLOCK + i % BLOCK;
        (
            self.data[at],
            self.data[at + BLOCK],
            self.data[at + 2 * BLOCK],
        )
    }

    /// Unpack to the grid layout used by the rest of the crate. Dropped points
    /// are zero, as in `VMPlasticity`.
    pub fn to_time_series(&self, strain: &PackedStrain) -> TimeSeries {
        let (ny, nx) = strain.shape;
        let mut out = TimeSeries::new(ny, nx, strain.ntime);
        for (t, step) in out.time_steps.iter_mut().enumerate() {
            for (i, &g) in strain.grid_index.iter().enumerate() {
                let (s11, s22, s12) = self.at(i, t);
                step.set_point(g / nx, g % nx, s11, s22, s12);
            }
        }
        out
    }
}
