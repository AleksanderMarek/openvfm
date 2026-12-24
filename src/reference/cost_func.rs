//! VFM residuals and cost.
//!
//! The readable reference: it takes a stored stress field. Its fast counterpart is
//! [`Problem::evaluate`](crate::fast::Problem::evaluate), which sums the virtual work
//! while the stress is computed (`src/fast/mod.rs` and `src/fast/kernel.rs`).

use ndarray::Array2;

use crate::models::{Force, Stress, VirtualField};

/// Sum of absolute residuals.
pub fn compute_cost_function(
    stress: &Stress,
    virtual_fields: &[VirtualField],
    area: &Array2<f64>,
    force: &Force,
) -> f64 {
    compute_residuals(stress, virtual_fields, area, force)
        .iter()
        .map(|r| r.abs())
        .sum()
}

/// Internal minus external virtual work, per virtual field and time step
/// (all time steps of the first field, then the next).
pub fn compute_residuals(
    stress: &Stress,
    virtual_fields: &[VirtualField],
    area: &Array2<f64>,
    force: &Force,
) -> Vec<f64> {
    virtual_fields
        .iter()
        .flat_map(|vf| {
            internal_virtual_work(stress, vf, area)
                .into_iter()
                .zip(external_virtual_work(force, vf))
                .map(|(i, e)| i - e)
        })
        .collect()
}

fn internal_virtual_work(stress: &Stress, vf: &VirtualField, area: &Array2<f64>) -> Vec<f64> {
    stress
        .time_steps
        .iter()
        .zip(&vf.strain.time_steps)
        .map(|(s, v)| {
            let term1 = (&s.c11 * &v.c11 * area).sum();
            let term2 = (&s.c22 * &v.c22 * area).sum();
            let term3 = (&s.c12 * &v.c12 * area).sum() * 2.0;
            term1 + term2 + term3
        })
        .collect()
}

fn external_virtual_work<'a>(
    force: &'a Force,
    vf: &'a VirtualField,
) -> impl Iterator<Item = f64> + 'a {
    vf.displacement
        .iter()
        .zip(&force.values)
        .map(|(u, f)| u * f)
}
