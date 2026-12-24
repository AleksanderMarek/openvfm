//! F: Force/load data.

use std::path::Path;

use crate::io::loaders::{LoadError, read_1d_array_from_csv};

/// F: total force on the specimen, one value per load step, positive in tension.
pub struct Force {
    /// Total force in N, one value per load step
    pub values: Vec<f64>,
}

impl Force {
    /// Create a new F with the given number of load steps, initialized to zeros.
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
