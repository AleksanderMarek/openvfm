//! NumPy arrays to and from the grids of the solver.
//!
//! Every array is copied once on the way in and once on the way out: the solver has one
//! grid for each component and load step, Python one array for all.

use ndarray::{Array2, ArrayView, ArrayView1, ArrayView2, Dimension, Ix1, Ix2, Ix3, Ix4, Ix5};
use numpy::{
    AllowTypeChange, Element, IntoPyArray, PyArray, PyArrayLikeDyn, PyArrayMethods,
    PyUntypedArrayMethods,
};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use rayon::prelude::*;
use vfm::{Gradient2D, GradientSeries, Tensor2D, TimeSeries};

/// An argument as an array of floats, with its name for messages.
pub struct Input<'py> {
    name: &'static str,
    array: PyArrayLikeDyn<'py, f64, AllowTypeChange>,
}

impl<'py> Input<'py> {
    pub fn new(object: &Bound<'py, PyAny>, name: &'static str) -> PyResult<Self> {
        // NumPy would drop the mask without a word.
        if object.hasattr("mask")? {
            return Err(PyTypeError::new_err(format!(
                "{name} is a masked array; give a plain one with NaN outside the specimen, \
                 as from .filled(numpy.nan)"
            )));
        }
        let array = object.extract().map_err(|_| {
            PyTypeError::new_err(format!(
                "{name} must be an array of numbers, not {}",
                object
                    .get_type()
                    .name()
                    .map_or_else(|_| "this".to_string(), |n| n.to_string())
            ))
        })?;
        Ok(Self { name, array })
    }

    pub fn shape(&self) -> &[usize] {
        self.array.shape()
    }

    /// With the number of dimensions of `D`, called `layout` in the message.
    fn view<D: Dimension>(&self, layout: &str) -> PyResult<ArrayView<'_, f64, D>> {
        let view = self.array.as_array().into_dimensionality::<D>();
        view.map_err(|_| self.wrong(&format!("[{layout}]")))
    }

    fn wrong(&self, expected: &str) -> PyErr {
        PyValueError::new_err(format!(
            "{} must have the shape {expected}; it has {:?}",
            self.name,
            self.shape()
        ))
    }

    /// One value for each load step.
    pub fn steps(&self) -> PyResult<Vec<f64>> {
        Ok(self.view::<Ix1>("steps")?.to_vec())
    }

    /// Any number of values, for functions of single numbers.
    pub fn values(&self) -> PyResult<Vec<f64>> {
        Ok(self.view::<Ix1>("values")?.to_vec())
    }

    pub fn grid(&self) -> PyResult<Array2<f64>> {
        let view = self.view::<Ix2>("rows, columns")?;
        if view.is_empty() {
            return Err(self.wrong("[rows, columns], none of them zero"));
        }
        Ok(standard(view))
    }

    pub fn grid_of(&self, shape: (usize, usize)) -> PyResult<Array2<f64>> {
        let grid = self.grid()?;
        if grid.dim() != shape {
            return Err(self.wrong(&format!("[{}, {}], that of x", shape.0, shape.1)));
        }
        Ok(grid)
    }

    fn check(&self, grid: (usize, usize), of: (usize, usize), steps: usize) -> PyResult<()> {
        if grid != of || steps == 0 {
            return Err(self.wrong(&format!(
                "[steps, {}, {}, ...], with the rows and columns of x and at least one step",
                of.0, of.1
            )));
        }
        Ok(())
    }

    /// `[steps, rows, columns]`
    pub fn scalar_steps(&self, shape: (usize, usize)) -> PyResult<Vec<Array2<f64>>> {
        let view = self.view::<Ix3>("steps, rows, columns")?;
        let (steps, rows, cols) = view.dim();
        self.check((rows, cols), shape, steps)?;
        let steps = view.outer_iter().collect::<Vec<_>>();
        Ok(steps.into_par_iter().map(standard).collect())
    }

    /// `[steps, rows, columns, 3]`, components 11, 22, 12.
    pub fn tensors(&self, shape: (usize, usize)) -> PyResult<TimeSeries> {
        let view = self.view::<Ix4>("steps, rows, columns, 3")?;
        let (steps, rows, cols, components) = view.dim();
        if components != 3 {
            return Err(self.wrong("[steps, rows, columns, 3]"));
        }
        self.check((rows, cols), shape, steps)?;
        let steps = view.outer_iter().collect::<Vec<_>>();
        let time_steps = (steps.into_par_iter())
            .map(|step| {
                let [c11, c22, c12] = grids(shape, |at, k| step[[at.0, at.1, k]]);
                Tensor2D::from_components(c11, c22, c12)
            })
            .collect();
        Ok(TimeSeries { time_steps, shape })
    }

    /// `[steps, rows, columns, 2, 2]`, or `[rows, columns, 2, 2]` for a single step.
    pub fn gradients(&self, shape: (usize, usize)) -> PyResult<GradientSeries> {
        let expected = "steps, rows, columns, 2, 2";
        let view = if self.shape().len() == 4 {
            let one = self.view::<Ix4>(expected)?;
            one.insert_axis(ndarray::Axis(0))
        } else {
            self.view::<Ix5>(expected)?
        };
        let (steps, rows, cols, i, j) = view.dim();
        if (i, j) != (2, 2) {
            return Err(self.wrong("[steps, rows, columns, 2, 2]"));
        }
        self.check((rows, cols), shape, steps)?;
        let steps = view.outer_iter().collect::<Vec<_>>();
        let time_steps = (steps.into_par_iter())
            .map(|step| {
                let [c11, c12, c21, c22] = grids(shape, |at, k| step[[at.0, at.1, k / 2, k % 2]]);
                Gradient2D { c11, c12, c21, c22 }
            })
            .collect();
        Ok(GradientSeries { time_steps, shape })
    }
}

/// Row by row in memory, as the solver wants it, whatever the order of `view`.
fn standard(view: ArrayView2<f64>) -> Array2<f64> {
    if view.is_standard_layout() {
        view.to_owned()
    } else {
        Array2::from_shape_fn(view.dim(), |at| view[at])
    }
}

fn grids<const N: usize>(
    shape: (usize, usize),
    value: impl Fn((usize, usize), usize) -> f64,
) -> [Array2<f64>; N] {
    let mut out = std::array::from_fn(|_| Vec::with_capacity(shape.0 * shape.1));
    for row in 0..shape.0 {
        for col in 0..shape.1 {
            for (k, out) in out.iter_mut().enumerate() {
                out.push(value((row, col), k));
            }
        }
    }
    // Filled with rows x columns values just above.
    out.map(|values| Array2::from_shape_vec(shape, values).expect("as many values as points"))
}

/// Values for a new array of Python, `[step, row, column, component]` for `N` components.
pub fn interleaved<const N: usize>(shape: (usize, usize), steps: &[[&Array2<f64>; N]]) -> Vec<f64> {
    let size = shape.0 * shape.1 * N;
    let mut out = vec![0.0; steps.len() * size];
    let parts = out.par_chunks_mut(size.max(1)).zip(steps);
    parts.for_each(|(out, step)| {
        for (k, component) in step.iter().enumerate() {
            for (out, value) in out.iter_mut().skip(k).step_by(N).zip(component.iter()) {
                *out = *value;
            }
        }
    });
    out
}

/// `[step, row, column, i, j]`
pub fn gradient_values(series: &GradientSeries) -> Vec<f64> {
    let steps: Vec<_> = series.time_steps.iter().map(|g| g.components()).collect();
    interleaved(series.shape, &steps)
}

/// A new array of Python with these values, which are not copied.
pub fn array<'py, T: Element, D: Dimension>(
    py: Python<'py>,
    shape: impl ndarray::IntoDimension<Dim = D>,
    values: Vec<T>,
) -> PyResult<Bound<'py, PyArray<T, D>>> {
    let array = ndarray::Array::from_shape_vec(shape.into_dimension(), values);
    let array = array.map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(array.into_pyarray(py))
}

/// An array which Python cannot change, because the solver has its own copy.
pub fn read_only<'py, D: Dimension>(
    array: Bound<'py, PyArray<f64, D>>,
) -> Bound<'py, PyArray<f64, D>> {
    array.readwrite().make_nonwriteable();
    array
}

/// `view` of single numbers.
pub fn numbers<'py>(py: Python<'py>, view: ArrayView1<f64>) -> Bound<'py, PyArray<f64, Ix1>> {
    view.to_owned().into_pyarray(py)
}
