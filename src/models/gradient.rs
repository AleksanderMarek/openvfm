//! Fields of non-symmetric 2x2 tensors: deformation and virtual displacement
//! gradients.

use std::path::Path;

use ndarray::Array2;

use super::time_series::read_component_steps;
use crate::io::loaders::LoadError;

/// A gradient `c_ij = d u_i / d X_j` on the grid `[Y x X]`, at one time step.
#[derive(Clone)]
pub struct Gradient2D {
    pub c11: Array2<f64>,
    pub c12: Array2<f64>,
    pub c21: Array2<f64>,
    pub c22: Array2<f64>,
}

impl Gradient2D {
    pub fn zeros(ny: usize, nx: usize) -> Self {
        Self::uniform(ny, nx, [0.0; 4])
    }

    /// The same `[c11, c12, c21, c22]` at every point.
    pub fn uniform(ny: usize, nx: usize, components: [f64; 4]) -> Self {
        let [c11, c12, c21, c22] = components.map(|c| Array2::from_elem((ny, nx), c));
        Self { c11, c12, c21, c22 }
    }

    /// `[c11, c12, c21, c22]` at point (y, x).
    pub fn at_point(&self, y: usize, x: usize) -> [f64; 4] {
        self.components().map(|c| c[[y, x]])
    }

    pub fn set_point(&mut self, y: usize, x: usize, components: [f64; 4]) {
        let [c11, c12, c21, c22] = components;
        self.c11[[y, x]] = c11;
        self.c12[[y, x]] = c12;
        self.c21[[y, x]] = c21;
        self.c22[[y, x]] = c22;
    }

    /// `[c11, c12, c21, c22]`
    pub fn components(&self) -> [&Array2<f64>; 4] {
        [&self.c11, &self.c12, &self.c21, &self.c22]
    }
}

/// One [`Gradient2D`] per time step.
#[derive(Clone)]
pub struct GradientSeries {
    pub time_steps: Vec<Gradient2D>,
    /// (ny, nx)
    pub shape: (usize, usize),
}

impl GradientSeries {
    pub fn ntime(&self) -> usize {
        self.time_steps.len()
    }

    /// Read `<folder>/{c11,c12,c21,c22}/<step>.csv`, with steps numbered from 0.
    pub fn from_folder(folder: &Path) -> Result<Self, LoadError> {
        let (steps, shape) = read_component_steps(folder, ["c11", "c12", "c21", "c22"])?;
        let time_steps = steps
            .into_iter()
            .map(|[c11, c12, c21, c22]| Gradient2D { c11, c12, c21, c22 })
            .collect();
        Ok(Self { time_steps, shape })
    }
}

/// A virtual displacement field, given by its gradient with respect to the
/// undeformed coordinates. The gradient need not be symmetric.
#[derive(Clone)]
pub struct VirtualGradient {
    /// One step per load step, or a single step for a field constant in time.
    pub gradient: GradientSeries,
    /// Virtual displacement of the loaded boundary, one value per load step.
    pub displacement: Vec<f64>,
}

impl VirtualGradient {
    /// Uniform tension: `G22 = 1 / height`, with unit virtual displacement.
    pub fn uniform_tension(shape: (usize, usize), ntime: usize, height: f64) -> Self {
        let step = Gradient2D::uniform(shape.0, shape.1, [0.0, 0.0, 0.0, 1.0 / height]);
        Self {
            gradient: GradientSeries {
                time_steps: vec![step],
                shape,
            },
            displacement: vec![1.0; ntime],
        }
    }

    /// Gradient at load step `t`. Panics if there is no such step.
    pub fn at_time(&self, t: usize) -> &Gradient2D {
        match self.gradient.time_steps.as_slice() {
            [constant] => constant,
            steps => &steps[t],
        }
    }
}
