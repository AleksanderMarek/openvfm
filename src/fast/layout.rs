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

/// Strain increments of the valid points, in the packed layout.
///
/// The last block is padded with zero strain, which stays elastic.
///
/// Components are stored as `(e11 + e22, e22 - e11, 2 e12)`. In this basis
/// isotropic elasticity and the von Mises return mapping are both diagonal.
pub struct PackedStrain {
    pub(crate) data: Vec<Stored>,
    /// Row-major grid index of each valid point, in packed order.
    pub(crate) grid_index: Vec<usize>,
    pub(crate) shape: (usize, usize),
    pub(crate) ntime: usize,
}

impl PackedStrain {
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
