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

use super::FastError;
use crate::models::{Tensor2D, TimeSeries};
use ndarray::Array2;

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
        let shape = increments.shape;
        let ntime = increments.ntime();
        let npoints = shape.0 * shape.1;

        let mut valid = vec![true; npoints];
        for step in &increments.time_steps {
            for comp in [&step.c11, &step.c22, &step.c12] {
                if comp.dim() != shape {
                    return Err(FastError::Shape("strain time steps differ in shape"));
                }
                for (ok, v) in valid.iter_mut().zip(comp.iter()) {
                    *ok &= v.is_finite();
                }
            }
        }
        let grid_index: Vec<usize> = (0..npoints).filter(|&i| valid[i]).collect();
        if grid_index.is_empty() || ntime == 0 {
            return Err(FastError::Empty);
        }

        // The last block is padded with zero strain, which stays elastic.
        let nblocks = grid_index.len().div_ceil(BLOCK);
        let mut data = vec![0.0; nblocks * ntime * NC * BLOCK];
        for (t, step) in increments.time_steps.iter().enumerate() {
            let [c11, c22, c12] = [&step.c11, &step.c22, &step.c12].map(|a| a.as_standard_layout());
            let [c11, c22, c12] =
                [&c11, &c22, &c12].map(|a| a.as_slice().expect("standard layout"));
            for (i, &g) in grid_index.iter().enumerate() {
                let at = ((i / BLOCK) * ntime + t) * NC * BLOCK + i % BLOCK;
                data[at] = (c11[g] + c22[g]) as Stored;
                data[at + BLOCK] = (c22[g] - c11[g]) as Stored;
                data[at + 2 * BLOCK] = (2.0 * c12[g]) as Stored;
            }
        }
        Ok(Self {
            data,
            grid_index,
            shape,
            ntime,
        })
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
/// The fields must not depend on time.
pub struct PackedVirtualFields {
    /// `[block][field][component][point]`
    pub(crate) data: Vec<Stored>,
    pub(crate) nfields: usize,
    npoints: usize,
}

impl PackedVirtualFields {
    pub fn new(
        fields: &[&Tensor2D],
        area: &Array2<f64>,
        strain: &PackedStrain,
    ) -> Result<Self, FastError> {
        if fields.is_empty() {
            return Err(FastError::Empty);
        }
        if area.dim() != strain.shape || fields.iter().any(|f| f.shape() != strain.shape) {
            return Err(FastError::Shape("virtual field, area and strain differ"));
        }
        let nfields = fields.len();
        let nx = strain.shape.1;
        let mut data = vec![0.0; strain.nblocks() * nfields * NC * BLOCK];
        for (i, &g) in strain.grid_index.iter().enumerate() {
            let (y, x) = (g / nx, g % nx);
            for (k, field) in fields.iter().enumerate() {
                let (v11, v22, v12) = field.at_point(y, x);
                let a = area[[y, x]];
                // s:v = s11 v11 + s22 v22 + 2 s12 v12, rewritten for the kernel's
                // stress variables (see kernel.rs).
                let w = [
                    a * (v11 + v22),
                    a * (v22 - v11) / super::kernel::SQRT_3,
                    a * 2.0 * v12 / super::kernel::SQRT_3,
                ];
                if w.iter().any(|v| !v.is_finite()) {
                    return Err(FastError::NonFinite("virtual field or area"));
                }
                let at = ((i / BLOCK) * nfields + k) * NC * BLOCK + i % BLOCK;
                for (c, v) in w.into_iter().enumerate() {
                    data[at + c * BLOCK] = v as Stored;
                }
            }
        }
        Ok(Self {
            data,
            nfields,
            npoints: strain.len(),
        })
    }

    pub fn nfields(&self) -> usize {
        self.nfields
    }

    pub(crate) fn matches(&self, strain: &PackedStrain) -> bool {
        self.npoints == strain.len()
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
