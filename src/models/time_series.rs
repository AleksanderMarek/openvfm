//! TimeSeries: Collection of Tensor2D across time steps.

use super::Tensor2D;
use crate::loaders::read_2d_array_from_csv;
use ndarray::Array2;
use std::collections::HashMap;
use std::path::Path;

/// TimeSeries: Collection of Tensor2D, one per time step.
///
/// This structure supports two access patterns:
/// 1. Time-stepping models (plasticity): iterate over points, process all time steps for each point
/// 2. Time-independent models: iterate over time steps, then points
#[derive(Clone)]
pub struct TimeSeries {
    /// One Tensor2D per time step
    pub time_steps: Vec<Tensor2D>,
    /// Grid dimensions (ny, nx) - same for all time steps
    pub shape: (usize, usize),
}

impl TimeSeries {
    /// Create a new TimeSeries with shape (ny, nx) and ntime time steps.
    pub fn new(ny: usize, nx: usize, ntime: usize) -> Self {
        Self {
            time_steps: (0..ntime).map(|_| Tensor2D::new(ny, nx)).collect(),
            shape: (ny, nx),
        }
    }

    /// Get the time series for a single point (y, x) across all time steps.
    ///
    /// This is the key method for time-stepping models like plasticity,
    /// where you need all time steps for a point to compute state evolution.
    ///
    /// Returns: Vec of (c11, c22, c12) tuples, one per time step.
    pub fn point_time_series(&self, y: usize, x: usize) -> Vec<(f64, f64, f64)> {
        self.time_steps.iter().map(|ts| ts.at_point(y, x)).collect()
    }

    /// Get tensor at a specific time step.
    pub fn at_time(&self, t: usize) -> &Tensor2D {
        &self.time_steps[t]
    }

    /// Get mutable tensor at a specific time step.
    pub fn at_time_mut(&mut self, t: usize) -> &mut Tensor2D {
        &mut self.time_steps[t]
    }

    /// Number of time steps.
    pub fn ntime(&self) -> usize {
        self.time_steps.len()
    }

    /// Iterate over all points (y, x) in the grid.
    /// Returns: Iterator of (y, x) coordinates.
    pub fn iter_points(&self) -> impl Iterator<Item = (usize, usize)> {
        let (ny, nx) = self.shape;
        (0..ny).flat_map(move |y| (0..nx).map(move |x| (y, x)))
    }

    /// Compute strain increments from strain history.
    ///
    /// For time step 0, returns the first strain value (increment from zero initial state).
    /// For time step t > 0, returns strain[t] - strain[t-1].
    ///
    /// This should be computed once before optimization, not during each iteration.
    pub fn compute_increments(&self) -> Self {
        let ntime = self.ntime();
        if ntime == 0 {
            return Self {
                time_steps: vec![],
                shape: self.shape,
            };
        }

        let (ny, nx) = self.shape;
        let mut increments = Vec::with_capacity(ntime);

        // First time step: increment is the first strain value itself
        // (assuming initial state is zero, or this represents the increment from zero)
        increments.push(self.time_steps[0].clone());

        // Subsequent time steps: increment = current - previous
        // Use windows(2) to get consecutive pairs - more idiomatic Rust!
        increments.extend(self.time_steps.windows(2).map(|pair| {
            let prev = &pair[0];
            let curr = &pair[1];
            // Element-wise subtraction using ndarray
            Tensor2D::from_components(
                &curr.c11 - &prev.c11,
                &curr.c22 - &prev.c22,
                &curr.c12 - &prev.c12,
            )
        }));

        Self {
            time_steps: increments,
            shape: self.shape,
        }
    }

    pub fn from_folder(folder: &Path) -> Self {
        let mut data: HashMap<String, Vec<Array2<f64>>> = HashMap::new();
        for comp in ["c11", "c22", "c12"] {
            data.insert(comp.to_string(), Vec::new());

            // Collect and filter CSV files
            let mut csv_files: Vec<_> = folder
                .join(comp)
                .read_dir()
                .unwrap()
                .filter_map(|entry| {
                    let entry = entry.ok()?;
                    let path = entry.path();
                    if path.extension()?.to_str()? == "csv" {
                        Some(entry)
                    } else {
                        None
                    }
                })
                .collect();

            // Sort by filename (numerically)
            csv_files.sort_by(|a, b| {
                let a_name = a.file_name().to_string_lossy().to_string();
                let b_name = b.file_name().to_string_lossy().to_string();
                // Extract numeric part from filename (e.g., "0.csv" -> 0, "10.csv" -> 10)
                let a_num: u32 = a_name.trim_end_matches(".csv").parse().unwrap_or(0);
                let b_num: u32 = b_name.trim_end_matches(".csv").parse().unwrap_or(0);
                a_num.cmp(&b_num)
            });

            // Process sorted CSV files
            for file in csv_files {
                let array = read_2d_array_from_csv(&file.path());
                data.get_mut(comp).unwrap().push(array);
            }
        }

        // Determine number of time steps from the first component
        let ntime = data.get("c11").unwrap().len();
        let data_shape = data.get("c11").unwrap().first().unwrap().shape();
        let shape = (data_shape[0], data_shape[1]);

        // Build TimeSeries: one Tensor2D per time step
        let mut time_steps = Vec::with_capacity(ntime);
        let c11_data = data.get("c11").unwrap();
        let c22_data = data.get("c22").unwrap();
        let c12_data = data.get("c12").unwrap();
        for t in 0..ntime {
            let c11 = c11_data[t].clone();
            let c22 = c22_data[t].clone();
            let c12 = c12_data[t].clone();
            time_steps.push(Tensor2D::from_components(c11, c22, c12));
        }

        Self { time_steps, shape }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_time_series() {
        let series = TimeSeries::new(2, 3, 5); // 2x3 grid, 5 time steps
        assert_eq!(series.ntime(), 5);
        assert_eq!(series.shape, (2, 3));
        assert_eq!(series.time_steps[0].shape(), (2, 3));
    }

    #[test]
    fn test_point_time_series() {
        let mut series = TimeSeries::new(2, 2, 3); // 2x2 grid, 3 time steps

        // Set some values at point (0, 0) across time
        for t in 0..3 {
            series
                .at_time_mut(t)
                .set_point(0, 0, t as f64, (t * 2) as f64, (t * 3) as f64);
        }

        // Get time series for point (0, 0)
        let history = series.point_time_series(0, 0);
        assert_eq!(history.len(), 3);
        assert_eq!(history[0], (0.0, 0.0, 0.0));
        assert_eq!(history[1], (1.0, 2.0, 3.0));
        assert_eq!(history[2], (2.0, 4.0, 6.0));
    }
}
