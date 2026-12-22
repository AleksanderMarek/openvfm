use crate::models::{TimeSeries, VirtualField};

/// Create a uniform virtual field with constant c22 strain component.
///
/// This creates a virtual field where:
/// - The displacement is uniform (1.0 for each force component)
/// - The c22 strain component is constant across all points and time steps: `1.0 / height`
/// - Other strain components (c11, c12) remain zero
///
/// # Arguments
/// * `ny` - Number of rows in the grid
/// * `nx` - Number of columns in the grid
/// * `ntime` - Number of time steps
/// * `n_forces` - Number of force components (for displacement vector length)
/// * `height` - ROI height, which sets c22 = 1.0 / height
///
/// # Returns
/// A `VirtualField` with the specified properties
pub fn create_uniform_c22_virtual_field(
    ny: usize,
    nx: usize,
    ntime: usize,
    n_forces: usize,
    height: f64,
) -> VirtualField {
    let mut vf = VirtualField {
        strain: TimeSeries::new(ny, nx, ntime),
        displacement: vec![1.0; n_forces],
    };

    // Set c22 component to 1.0 / H for all time steps
    for time_step in 0..ntime {
        for v in vf.strain.time_steps[time_step].c22.iter_mut() {
            *v = 1.0 / height;
        }
    }

    vf
}
