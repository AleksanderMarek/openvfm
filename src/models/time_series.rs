//! TimeSeries: Collection of Tensor2D across time steps.

use super::Tensor2D;
use crate::io::loaders::{LoadError, read_2d_array_from_csv};
use ndarray::Array2;
use rayon::prelude::*;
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
    /// For time step t > 0, returns `strain[t] - strain[t-1]`.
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

    /// Read `<folder>/{c11,c22,c12}/<step>.csv`, with steps numbered from 0.
    ///
    /// Files are read and parsed in parallel on the current rayon thread pool.
    pub fn from_folder(folder: &Path) -> Result<Self, LoadError> {
        let (steps, shape) = read_component_steps(folder, ["c11", "c22", "c12"])?;
        let time_steps = steps
            .into_iter()
            .map(|[c11, c22, c12]| Tensor2D::from_components(c11, c22, c12))
            .collect();
        Ok(Self { time_steps, shape })
    }
}

/// The components of each time step, and the grid shape they share.
type ComponentSteps<const N: usize> = (Vec<[Array2<f64>; N]>, (usize, usize));

/// Read `<folder>/<component>/<step>.csv` in parallel, with steps numbered from 0.
pub(super) fn read_component_steps<const N: usize>(
    folder: &Path,
    components: [&str; N],
) -> Result<ComponentSteps<N>, LoadError> {
    let ntime = count_csv_files(&folder.join(components[0]))?;
    if ntime == 0 {
        return Err(LoadError::inconsistent(folder, "no time steps"));
    }
    for component in components {
        let dir = folder.join(component);
        if count_csv_files(&dir)? != ntime {
            return Err(LoadError::inconsistent(
                &dir,
                "components differ in number of steps",
            ));
        }
    }
    let steps = (0..ntime)
        .into_par_iter()
        .map(|t| {
            let mut grids = components.map(|_| Array2::zeros((0, 0)));
            for (grid, component) in grids.iter_mut().zip(components) {
                let file = folder.join(component).join(format!("{t}.csv"));
                *grid = read_2d_array_from_csv(&file)?;
            }
            Ok(grids)
        })
        .collect::<Result<Vec<_>, LoadError>>()?;
    let shape = steps[0][0].dim();
    if steps.iter().flatten().any(|grid| grid.dim() != shape) {
        return Err(LoadError::inconsistent(
            folder,
            "components or time steps differ in shape",
        ));
    }
    Ok((steps, shape))
}

fn count_csv_files(dir: &Path) -> Result<usize, LoadError> {
    let entries = std::fs::read_dir(dir).map_err(|e| LoadError::io(dir, e))?;
    Ok(entries
        .flatten()
        .filter(|e| e.path().extension().is_some_and(|x| x == "csv"))
        .count())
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
