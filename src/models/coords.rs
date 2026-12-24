//! Coords: 2D grid coordinates.

use std::path::Path;

use ndarray::Array2;

use crate::io::loaders::{LoadError, read_2d_array_from_csv};

/// Coords: 2D grid coordinates (X, Y).
///
/// Stores the spatial coordinates for each point in the 2D grid.
/// Shape matches the TimeSeries grid: (ny, nx).
///
/// In Python, this would be:
/// ```python
/// class Coords:
///     def __init__(self, ny, nx):
///         self.X = np.zeros((ny, nx))  # X coordinates
///         self.Y = np.zeros((ny, nx))  # Y coordinates
/// ```
pub struct Coords {
    /// X coordinates: 2D grid [Y x X]
    pub x: Array2<f64>,
    /// Y coordinates: 2D grid [Y x X]
    pub y: Array2<f64>,
    pub area: Array2<f64>,
}

impl Coords {
    /// Create a new Coords with shape (ny, nx), initialized to zeros.
    pub fn new(ny: usize, nx: usize) -> Self {
        Self {
            x: Array2::zeros((ny, nx)),
            y: Array2::zeros((ny, nx)),
            area: Array2::zeros((ny, nx)),
        }
    }

    /// Create from existing Array2 grids (useful when loading data).
    pub fn from_arrays(x: Array2<f64>, y: Array2<f64>, area: Array2<f64>) -> Self {
        assert_eq!(x.shape(), y.shape(), "X and Y must have same shape");
        Self { x, y, area }
    }

    /// Get coordinates at point (y, x) as a tuple.
    /// Returns: (x, y)
    pub fn at_point(&self, y: usize, x: usize) -> (f64, f64) {
        (self.x[[y, x]], self.y[[y, x]])
    }

    /// Set coordinates at point (y, x).
    pub fn set_point(&mut self, y: usize, x: usize, x_val: f64, y_val: f64) {
        self.x[[y, x]] = x_val;
        self.y[[y, x]] = y_val;
    }

    /// Get shape: (ny, nx)
    pub fn shape(&self) -> (usize, usize) {
        let shape = self.x.shape();
        (shape[0], shape[1])
    }

    pub fn from_files(x_file: &Path, y_file: &Path, area_file: &Path) -> Result<Self, LoadError> {
        let x = read_2d_array_from_csv(x_file)?;
        let same_shape = |file: &Path| match read_2d_array_from_csv(file)? {
            a if a.dim() == x.dim() => Ok(a),
            _ => Err(LoadError::inconsistent(file, "shape differs from X")),
        };
        let y = same_shape(y_file)?;
        let area = same_shape(area_file)?;
        Ok(Self::from_arrays(x, y, area))
    }

    /// Calculate the ROI (Region of Interest) height.
    ///
    /// The ROI height is calculated as: H = (max_y - min_y) + delta_y
    /// where:
    /// - max_y: maximum y coordinate (NaN values filtered out)
    /// - min_y: minimum y coordinate (NaN values filtered out)
    /// - delta_y: mean of differences between consecutive row means
    ///
    /// The delta_y term accounts for the average spacing between rows,
    /// providing a more accurate height measurement for grids with non-uniform spacing.
    ///
    /// # Returns
    /// The calculated ROI height, or 0.0 if no valid y coordinates are found.
    pub fn calc_roi_height(&self) -> f64 {
        // Find max and min y values (filtering out NaN)
        let max_y = match self
            .y
            .iter()
            .filter(|&&v| !v.is_nan())
            .max_by(|a, b| a.partial_cmp(b).unwrap())
        {
            Some(val) => *val,
            None => return 0.0, // No valid y coordinates
        };

        let min_y = match self
            .y
            .iter()
            .filter(|&&v| !v.is_nan())
            .min_by(|a, b| a.partial_cmp(b).unwrap())
        {
            Some(val) => *val,
            None => return 0.0, // No valid y coordinates
        };

        // Calculate delta_y: mean of differences between consecutive row means
        // 1. For each row, calculate mean y (filtering NaN)
        // 2. Calculate differences between consecutive row means
        // 3. Take mean of those differences
        let mut row_means = Vec::new();
        for row_idx in 0..self.y.nrows() {
            let row = self.y.row(row_idx);
            let row_sum: f64 = row.iter().filter(|&&v| !v.is_nan()).sum();
            let row_count = row.iter().filter(|&&v| !v.is_nan()).count();
            if row_count > 0 {
                row_means.push(row_sum / row_count as f64);
            }
        }

        // Calculate differences between consecutive row means
        let mut row_differences = Vec::new();
        for i in 1..row_means.len() {
            row_differences.push((row_means[i] - row_means[i - 1]).abs());
        }

        // Calculate mean of differences
        let delta_y = if !row_differences.is_empty() {
            row_differences.iter().sum::<f64>() / row_differences.len() as f64
        } else {
            0.0 // Fallback if no differences calculated
        };

        max_y - min_y + delta_y
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_coords() {
        let mut coords = Coords::new(3, 4);
        assert_eq!(coords.shape(), (3, 4));

        coords.set_point(1, 2, 10.0, 20.0);
        let (x, y) = coords.at_point(1, 2);
        assert_eq!((x, y), (10.0, 20.0));
    }
}
