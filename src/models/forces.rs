//! F: Force/load data.

use std::path::Path;

use crate::loaders::{LoadError, read_1d_array_from_csv};

/// F: Force or load data as a vector.
///
/// This represents force/load data with the same number of elements
/// as points in the TimeSeries grid (ny * nx).
///
/// In Python, this would be:
/// ```python
/// class F:
///     def __init__(self, npoints):
///         self.values = np.zeros(npoints)  # One value per grid point
/// ```
pub struct Force {
    /// Force values: one per grid point
    /// Length should match: ny * nx (total number of points in grid)
    pub values: Vec<f64>,
}

impl Force {
    /// Create a new F with npoints elements, initialized to zeros.
    pub fn new(npoints: usize) -> Self {
        Self {
            values: vec![0.0; npoints],
        }
    }

    /// Create from existing vector (useful when loading data).
    pub fn from_vec(values: Vec<f64>) -> Self {
        Self { values }
    }

    /// Get force at point index (flattened grid index).
    /// Index = y * nx + x for point (y, x) in a grid of shape (ny, nx).
    pub fn at_index(&self, index: usize) -> f64 {
        self.values[index]
    }

    /// Set force at point index.
    pub fn set_index(&mut self, index: usize, value: f64) {
        self.values[index] = value;
    }

    /// Get force at point (y, x) given grid width nx.
    pub fn at_point(&self, y: usize, x: usize, nx: usize) -> f64 {
        let index = y * nx + x;
        self.values[index]
    }

    /// Set force at point (y, x) given grid width nx.
    pub fn set_point(&mut self, y: usize, x: usize, nx: usize, value: f64) {
        let index = y * nx + x;
        self.values[index] = value;
    }

    /// Number of elements (should match ny * nx).
    pub fn len(&self) -> usize {
        self.values.len()
    }

    /// Check if empty.
    pub fn is_empty(&self) -> bool {
        self.values.is_empty()
    }

    pub fn from_csv(file: &Path) -> Result<Self, LoadError> {
        read_1d_array_from_csv(file).map(Self::from_vec)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_f() {
        let mut f = Force::new(12); // 3x4 grid = 12 points
        assert_eq!(f.len(), 12);

        f.set_point(1, 2, 4, 5.0); // Point (1, 2) in 3x4 grid
        assert_eq!(f.at_point(1, 2, 4), 5.0);
    }
}
