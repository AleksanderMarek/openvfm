//! Tensor2D: 2D tensor field representation.

use ndarray::Array2;

/// Tensor2D: A 2D tensor field with named components.
///
/// Each component (c11, c22, c12) is a 2D grid [Y x X] using `ndarray::Array2<f64>`.
/// This is more efficient than `Vec<Vec<f64>>` because:
/// - Contiguous memory layout (better cache locality)
/// - Guaranteed rectangular shape
/// - Built-in slicing and operations
///
/// In Python, this would be:
/// ```python
/// class Tensor2D:
///     def __init__(self, ny, nx):
///         self.c11 = np.zeros((ny, nx))
///         self.c22 = np.zeros((ny, nx))
///         self.c12 = np.zeros((ny, nx))
/// ```
#[derive(Clone)]
pub struct Tensor2D {
    /// Component c11: 2D grid [Y x X]
    pub c11: Array2<f64>,
    /// Component c22: 2D grid [Y x X]
    pub c22: Array2<f64>,
    /// Component c12: 2D grid [Y x X]
    pub c12: Array2<f64>,
}

impl Tensor2D {
    /// Create a new Tensor2D with shape (ny, nx), initialized to zeros.
    ///
    /// Note: Array2 uses row-major order, so shape is (rows, cols) = (ny, nx).
    pub fn new(ny: usize, nx: usize) -> Self {
        Self {
            c11: Array2::zeros((ny, nx)),
            c22: Array2::zeros((ny, nx)),
            c12: Array2::zeros((ny, nx)),
        }
    }

    /// Create from existing Array2 grids (useful when loading data).
    pub fn from_components(c11: Array2<f64>, c22: Array2<f64>, c12: Array2<f64>) -> Self {
        // Verify all have the same shape
        assert_eq!(c11.shape(), c22.shape(), "c11 and c22 must have same shape");
        assert_eq!(c11.shape(), c12.shape(), "c11 and c12 must have same shape");
        Self { c11, c22, c12 }
    }

    /// Get tensor components at point (y, x) as a tuple.
    /// Returns: (c11, c22, c12)
    ///
    /// Note: Array2 uses [row, col] indexing, so [y, x] is correct.
    pub fn at_point(&self, y: usize, x: usize) -> (f64, f64, f64) {
        (self.c11[[y, x]], self.c22[[y, x]], self.c12[[y, x]])
    }

    /// Set tensor components at point (y, x).
    pub fn set_point(&mut self, y: usize, x: usize, c11: f64, c22: f64, c12: f64) {
        self.c11[[y, x]] = c11;
        self.c22[[y, x]] = c22;
        self.c12[[y, x]] = c12;
    }

    /// Get shape: (ny, nx)
    pub fn shape(&self) -> (usize, usize) {
        let shape = self.c11.shape();
        (shape[0], shape[1])
    }

    /// Check if point (y, x) contains any NaN values.
    pub fn is_nan_at(&self, y: usize, x: usize) -> bool {
        self.c11[[y, x]].is_nan() || self.c22[[y, x]].is_nan() || self.c12[[y, x]].is_nan()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_tensor2d() {
        let mut tensor = Tensor2D::new(3, 4); // 3x4 grid
        assert_eq!(tensor.shape(), (3, 4));

        tensor.set_point(1, 2, 1.0, 2.0, 3.0);
        let (c11, c22, c12) = tensor.at_point(1, 2);
        assert_eq!((c11, c22, c12), (1.0, 2.0, 3.0));
    }

    #[test]
    fn test_nan_detection() {
        let mut tensor = Tensor2D::new(2, 2);
        assert!(!tensor.is_nan_at(0, 0));

        tensor.c11[[0, 0]] = f64::NAN;
        assert!(tensor.is_nan_at(0, 0));
    }
}
