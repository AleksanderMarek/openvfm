//! Data layout options for VFM computations.
//!
//! This module explores different ways to organize 2D grid data with time steps
//! and tensor components, discussing tradeoffs for computational efficiency.

use ndarray::Array2;

// Note: ndarray stands for "n-dimensional" (not numpy-based, but inspired by NumPy)
// We use Array2<f64> for 2D grids instead of Vec<Vec<f64>> because:
// - Contiguous memory layout (better cache locality)
// - Guaranteed rectangular shape (all rows same length)
// - Built-in slicing, broadcasting, and operations
// - More efficient for numerical computations

/// Option 1: 4D Array [Y x X x time x tensor_components]
///
/// Structure: Array4<f64> with shape (ny, nx, ntime, ncomponents)
///
/// Pros:
/// - Single contiguous array (good cache locality if accessed correctly)
/// - Natural for operations across all dimensions
/// - Easy to slice along any dimension
///
/// Cons:
/// - Less intuitive indexing: data[[y, x, t, c]]
/// - Harder to iterate over "all points at time t"
/// - Memory layout: row-major means [y,x,t,c] order matters for performance
///
/// Access pattern for point (y, x) at time t:
/// ```rust
/// // Pseudo-code (would use ndarray::Array4)
/// let strain_at_point = strain[[y, x, t, ..]];  // All components
/// ```
pub struct Layout4D {
    // Would be: Array4<f64> with shape (ny, nx, ntime, ncomponents)
    // For now, just conceptual
}

/// Option 2: Separate 3D arrays per component [Y x X x time]
///
/// Structure: Vec<Array3<f64>> where each Array3 has shape (ny, nx, ntime)
///
/// Pros:
/// - Natural separation of tensor components
/// - Easy to work with individual components
/// - Can optimize per-component operations
///
/// Cons:
/// - Multiple allocations (worse cache locality)
/// - Need to coordinate across components
/// - More complex iteration for "all components at point (y,x,t)"
///
/// Access pattern:
/// ```rust
/// // Pseudo-code
/// let strain_c11 = strain_components[0][[y, x, t]];
/// let strain_c22 = strain_components[1][[y, x, t]];
/// ```
pub struct Layout3DPerComponent {
    // Would be: Vec<Array3<f64>>, one per component
}

/// Option 3: Array of 2D grids per time step
///
/// Structure: Vec<Array2<f64>> where each Array2 is (ny, nx) for one time step
/// Then: Vec<Vec<Array2<f64>>> for all components
///
/// Or more cleanly: Vec<TimeStep> where TimeStep contains all components
///
/// Pros:
/// - Most intuitive: "all points at time t" is natural
/// - Easy to parallelize across time steps
/// - Natural for time-stepping algorithms
/// - Can easily skip NaN time steps
///
/// Cons:
/// - Multiple allocations (but can be mitigated)
/// - Need to iterate over time explicitly
/// - Slightly more complex indexing
///
/// This is probably the most "Rust-idiomatic" for your use case!
pub struct Layout2DPerTime {
    // Would be: Vec<TimeStep> where TimeStep = [component1, component2, ...]
}

// Tensor2D and TimeSeries are now in the models module.
// Import them for use in the cost function examples below.

/// Example: Cost function for time-stepping models (e.g., plasticity)
///
/// Pattern: Iterate over points, process all time steps for each point.
/// This is efficient for models where state at t+1 depends on state at t.
pub fn compute_cost_function_time_stepping(
    strain_series: &TimeSeries,
    virtual_fields: &TimeSeries,
    // Would take ConstitutiveModel here
) -> f64 {
    let mut cost = 0.0;

    // Iterate over all points (y, x)
    for (y, x) in strain_series.iter_points() {
        // Skip NaN points (boundary conditions)
        if strain_series.at_time(0).is_nan_at(y, x) {
            continue;
        }

        // Get time series for this point: all time steps
        // This is the key for time-stepping models!
        let strain_history = strain_series.point_time_series(y, x);
        let vf_history = virtual_fields.point_time_series(y, x);

        // For each time step, compute stress and accumulate cost
        for (_t, (strain, vf)) in strain_history.iter().zip(vf_history.iter()).enumerate() {
            // TODO: For plasticity, you'd process all time steps together:
            // let stress_history = model.calc_stress_history(&strain_history);
            // For now, placeholder:
            let stress = *strain; // Placeholder: would be stress[t]

            // Tensor contraction: stress : virtual_field
            // For 2D: c11*vf_c11 + c22*vf_c22 + 2*c12*vf_c12 (factor 2 for off-diagonal)
            let contribution = stress.0 * vf.0 + stress.1 * vf.1 + 2.0 * stress.2 * vf.2;
            cost += contribution;
        }
    }
    cost
}

/// Example: Cost function for time-independent models (e.g., linear elasticity)
///
/// Pattern: Iterate over time steps, then points.
/// This works when each time step is independent.
pub fn compute_cost_function_time_independent(
    strain_series: &TimeSeries,
    virtual_fields: &TimeSeries,
    // Would take ConstitutiveModel here
) -> f64 {
    let mut cost = 0.0;

    // Iterate over time steps
    for t in 0..strain_series.ntime() {
        let strain_ts = strain_series.at_time(t);
        let vf_ts = virtual_fields.at_time(t);

        // Iterate over points
        for (y, x) in strain_series.iter_points() {
            // Skip NaN points
            if strain_ts.is_nan_at(y, x) || vf_ts.is_nan_at(y, x) {
                continue;
            }

            // Get tensor at this point and time
            let strain = strain_ts.at_point(y, x);
            let vf = vf_ts.at_point(y, x);

            // TODO: Compute stress using constitutive model
            // let stress = model.calc_stress(&strain);
            let stress = strain; // Placeholder

            // Tensor contraction
            let contribution = stress.0 * vf.0 + stress.1 * vf.1 + 2.0 * stress.2 * vf.2;
            cost += contribution;
        }
    }
    cost
}

/// Pattern 3: Functional style with iterators (time-independent)
///
/// More "Rust-idiomatic" functional style, but less readable for complex VFM.
pub fn compute_cost_function_functional(
    strain_series: &TimeSeries,
    virtual_fields: &TimeSeries,
) -> f64 {
    strain_series
        .time_steps
        .iter()
        .zip(virtual_fields.time_steps.iter())
        .flat_map(|(strain_ts, vf_ts)| {
            strain_series.iter_points().filter_map(move |(y, x)| {
                // Skip NaN points
                if strain_ts.is_nan_at(y, x) || vf_ts.is_nan_at(y, x) {
                    return None;
                }

                let strain = strain_ts.at_point(y, x);
                let vf = vf_ts.at_point(y, x);

                // Tensor contraction
                Some(strain.0 * vf.0 + strain.1 * vf.1 + 2.0 * strain.2 * vf.2)
            })
        })
        .sum()
}

// Tests for Tensor2D and TimeSeries are now in the models module.
