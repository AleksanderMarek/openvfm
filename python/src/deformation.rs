//! From measured displacements to the deformation gradient.

use numpy::{PyArray2, PyArray5};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use pyo3::types::{PySlice, PyTuple};
use vfm::Force;
use vfm::fast::Unloading;
use vfm::strain::bending::Bending;
use vfm::strain::displacement::{
    DisplacementError, Displacements, GradientOptions, Smoothing, Spacing, SpecimenFields, Trim,
    specimen_fields, without_ends,
};
use vfm::strain::local_fit::{
    FitOptions, LocalFit, fitted_fields, fitted_fields_at_edges, fitted_fields_by_edge,
    suggested_width,
};
use vfm::strain::modes::{Modes, ModesFound, keep_modes};

use crate::arrays::{self, Input};
use crate::choice::{Choice, Chosen, number_or};
use crate::problem::{Formulation, Problem, elasticity};
use crate::run::compute;

/// Default widths, in grid points, as on the command line.
const FIT_SIGMA: f64 = 2.65;
const GAUSSIAN_SIGMA: f64 = 2.0;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Method {
    Gaussian {
        smoothing: Option<Smoothing>,
        spacing: Spacing,
    },
    Linear(f64),
    Quadratic(f64),
    ByEdge(f64),
}

/// [`Method`] without its settings, as `method` of deformation() names it.
#[derive(Clone, Copy, PartialEq)]
pub enum MethodName {
    Linear,
    Quadratic,
    ByEdge,
    Gaussian,
}

impl Choice for MethodName {
    const CLASS: &str = "StrainMethod";
    const ARGUMENT: &str = "method";
    const MEMBERS: &[(&str, Self)] = &[
        ("LINEAR_FIT", Self::Linear),
        ("QUADRATIC_FIT_NEAR_EDGES", Self::Quadratic),
        ("QUADRATIC_FIT_AT_NOTCHES", Self::ByEdge),
        ("GAUSSIAN_AVERAGE", Self::Gaussian),
    ];
}

/// The window of the Gaussian.
#[derive(Clone, Copy, PartialEq)]
pub enum Window {
    Centred,
    Matlab,
}

impl Choice for Window {
    const CLASS: &str = "GaussianWindow";
    const ARGUMENT: &str = "window";
    const MEMBERS: &[(&str, Self)] = &[("CENTRED", Self::Centred), ("MATLAB", Self::Matlab)];
}

/// `smoothing` without a width.
#[derive(Clone, Copy, PartialEq)]
pub struct Unsmoothed;

impl Choice for Unsmoothed {
    const CLASS: &str = "Smoothing";
    const ARGUMENT: &str = "smoothing";
    const NUMBER: &str = "a width above 0 and at most 1000 grid points, ";
    const MEMBERS: &[(&str, Self)] = &[("NONE", Self)];
}

impl Choice for Modes {
    const CLASS: &str = "Modes";
    const ARGUMENT: &str = "modes";
    const NUMBER: &str = "a positive number of modes, ";
    const MEMBERS: &[(&str, Self)] = &[("ALL", Self::All), ("AUTOMATIC", Self::Automatic)];
}

/// The number is the order of the polynomial; the member keeps the bending in.
impl Choice for Bending {
    const CLASS: &str = "BendingCorrection";
    const ARGUMENT: &str = "bending_correction";
    const NUMBER: &str = "the order of the polynomial from 2 to 10, ";
    const MEMBERS: &[(&str, Self)] = &[("NONE", Self::Keep)];
}

/// The argument `bending_correction`, which refuses None, unlike an `Option`.
pub struct Correction(Bending);

impl<'py> FromPyObject<'_, 'py> for Correction {
    type Error = PyErr;

    fn extract(object: Borrowed<'_, 'py, PyAny>) -> PyResult<Self> {
        let order = |object: &Bound<'_, PyAny>| match object.extract::<usize>() {
            Ok(order) if (2..=10).contains(&order) => Some(Bending::Remove { order }),
            _ => None,
        };
        number_or(&object, order, |keep| keep).map(Self)
    }
}

/// The deformation gradient of a test and the areas of its points, from deformation().
///
/// Its arrays cannot be written to; take a .copy() to change one, and go on with
/// Problem.large_deformation().
#[pyclass(frozen, module = "vfm_rust")]
pub struct Deformation {
    fields: SpecimenFields,
    modes: Option<ModesFound>,
    method: Method,
    f: PyOnceLock<Py<PyArray5<f64>>>,
    grids: PyOnceLock<[Py<PyArray2<f64>>; 3]>,
}

fn parse_method(
    method: Option<MethodName>,
    smoothing: Option<&Bound<'_, PyAny>>,
    window: Option<Window>,
) -> PyResult<Method> {
    let error = |text: String| Err(PyValueError::new_err(text));
    // The outer None if it was not given, the inner one for Smoothing.NONE.
    let width = |s: &Bound<'_, PyAny>| match s.extract::<f64>() {
        Ok(s) if s > 0.0 && s <= 1000.0 => Some(Some(s)),
        _ => None,
    };
    let sigma = smoothing
        .map(|s| number_or(s, width, |_: Unsmoothed| None))
        .transpose()?;
    let only_gaussian = window.is_some() || sigma == Some(None);
    let method = method.unwrap_or(if only_gaussian {
        MethodName::Gaussian
    } else {
        MethodName::Linear
    });
    let of_width = match method {
        MethodName::Gaussian => {
            let sigma = sigma.unwrap_or(Some(GAUSSIAN_SIGMA));
            let matlab = window == Some(Window::Matlab);
            if matlab && sigma.is_none() {
                return error("the MATLAB window needs smoothing".to_string());
            }
            let (kind, spacing): (fn(f64) -> Smoothing, _) = if matlab {
                (Smoothing::matlab, Spacing::Mean)
            } else {
                (Smoothing::centred, Spacing::PerAxis)
            };
            return Ok(Method::Gaussian {
                smoothing: sigma.map(kind),
                spacing,
            });
        }
        MethodName::Linear => Method::Linear,
        MethodName::Quadratic => Method::Quadratic,
        MethodName::ByEdge => Method::ByEdge,
    };
    if window.is_some() {
        return error(format!("window is for {}", MethodName::Gaussian.written()));
    }
    match sigma.unwrap_or(Some(FIT_SIGMA)) {
        Some(sigma) => Ok(of_width(sigma)),
        None => error(format!("{} needs a width as smoothing", method.written())),
    }
}

fn parse_modes(modes: &Bound<'_, PyAny>) -> PyResult<Modes> {
    let count = |modes: &Bound<'_, PyAny>| match modes.extract::<usize>() {
        Ok(count) if count > 0 => Some(Modes::Count(count)),
        _ => None,
    };
    number_or(modes, count, |named| named)
}

/// Two slices, as numpy.s_ makes them.
fn parse_trim(trim: Option<&Bound<'_, PyTuple>>, shape: (usize, usize)) -> PyResult<Option<Trim>> {
    let Some(trim) = trim else {
        return Ok(None);
    };
    let wrong = || {
        PyValueError::new_err("trim must be two slices without steps, as numpy.s_[1:108, 1:206]")
    };
    let range = |k: usize, length: usize| {
        let slice = trim.get_item(k)?;
        let slice = slice.cast::<PySlice>().map_err(|_| wrong())?;
        let at = slice.indices(isize::try_from(length)?)?;
        if at.step != 1 || at.slicelength == 0 {
            return Err(wrong());
        }
        let start = usize::try_from(at.start)?;
        Ok(start..start + at.slicelength)
    };
    if trim.len() != 2 {
        return Err(wrong());
    }
    Ok(Some(Trim {
        rows: range(0, shape.0)?,
        cols: range(1, shape.1)?,
    }))
}

/// Displacements of one or more steps on the grid of `x` and `y`.
fn displacements(
    [x, y]: [&Bound<'_, PyAny>; 2],
    [ux, uy]: [&Bound<'_, PyAny>; 2],
    uz: Option<&Bound<'_, PyAny>>,
) -> PyResult<Displacements> {
    let x = Input::new(x, "x")?.grid()?;
    let shape = x.dim();
    let y = Input::new(y, "y")?.grid_of(shape)?;
    let ux = Input::new(ux, "ux")?.scalar_steps(shape)?;
    let uy = Input::new(uy, "uy")?.scalar_steps(shape)?;
    let uz = uz.map(|uz| Input::new(uz, "uz")?.scalar_steps(shape));
    let uz = uz.transpose()?;
    if uy.len() != ux.len() || uz.as_ref().is_some_and(|uz| uz.len() != ux.len()) {
        return Err(PyValueError::new_err(
            "ux, uy and uz must have the same number of load steps",
        ));
    }
    Ok(Displacements {
        x,
        y,
        steps: ux.into_iter().zip(uy).collect(),
        uz,
    })
}

/// The way of `fields` in `src/cli/read.rs`.
fn run(
    measured: &Displacements,
    thickness: f64,
    method: Method,
    modes: Option<Modes>,
    bending: Bending,
    trim: Option<Trim>,
) -> Result<(SpecimenFields, Option<ModesFound>), DisplacementError> {
    let all = modes.unwrap_or(Modes::All);
    let (fields, found) = match method {
        Method::Gaussian { smoothing, spacing } => {
            let options = GradientOptions {
                smoothing,
                spacing,
                trim,
                bending,
            };
            let mut fields = specimen_fields(measured, thickness, &options)?;
            let modes = modes.map(|modes| keep_modes(&mut fields.deformation, modes));
            return Ok((fields, modes.transpose()?));
        }
        Method::Linear(sigma) => {
            let options = FitOptions {
                fit: LocalFit::linear(sigma),
                modes: all,
                trim,
                bending,
            };
            fitted_fields(measured, thickness, &options)?
        }
        Method::Quadratic(sigma) => {
            fitted_fields_at_edges(measured, thickness, sigma, all, trim, bending)?
        }
        Method::ByEdge(sigma) => {
            fitted_fields_by_edge(measured, thickness, sigma, all, trim, bending)?
        }
    };
    Ok((fields, Some(found)))
}

/// Deformation gradient F and point areas from measured displacements.
///
/// x, y: reference coordinates in mm, [rows, columns], on a grid aligned with the axes: x
/// changes along a row, y along a column, up or down. NaN outside the specimen; a point
/// with coordinates needs a displacement at every step.
/// ux, uy: displacements in mm, [steps, rows, columns]. Step 0 is the first loaded state.
/// uz: out of the plane, in mm, positive towards the cameras, from stereo DIC.
/// thickness: before loading, in mm.
///
/// The options and their defaults are those of the command line:
///
/// method: a StrainMethod. LINEAR_FIT by default, or GAUSSIAN_AVERAGE if window is given
/// or smoothing is Smoothing.NONE.
/// smoothing: standard deviation of the Gaussian weights in grid points. Left out or None,
/// it is the default of the method: 2.65 for the fits, 2 for GAUSSIAN_AVERAGE.
/// Smoothing.NONE takes differences alone, for GAUSSIAN_AVERAGE only.
/// window: a GaussianWindow, for GAUSSIAN_AVERAGE; CENTRED by default.
/// modes: modes in time to keep: a number, Modes.ALL (default) or Modes.AUTOMATIC (at
/// least 20 steps). For GAUSSIAN_AVERAGE, noise and modes_kept are known only if it is
/// given.
/// bending_correction: with uz, the strain of bending is removed by a polynomial for uz of
/// this order, from 2 to 10, 3 by default. BendingCorrection.NONE keeps it in. Without uz
/// there is nothing to correct, and a number is ignored.
/// trim: rows and columns to keep after the derivatives, as numpy.s_[1:108, 1:206].
/// ends: rows to remove at each loaded end, of those which trim keeps.
/// unloaded: (ux, uy) or (ux, uy, uz) of images before loading, [images, rows, columns],
/// for the same points; their mean is subtracted.
///
/// Example, with noise of 0.5 micrometres:
///     ux + rng.normal(0, 0.0005, ux.shape)
#[pyfunction]
#[pyo3(signature = (x, y, ux, uy, *, thickness, uz=None, method=None, smoothing=None,
    window=None, modes=None,
    bending_correction=Correction(Bending::default()), trim=None, ends=0, unloaded=None))]
#[expect(clippy::too_many_arguments, reason = "keywords in Python")]
pub fn deformation(
    py: Python<'_>,
    x: &Bound<'_, PyAny>,
    y: &Bound<'_, PyAny>,
    ux: &Bound<'_, PyAny>,
    uy: &Bound<'_, PyAny>,
    thickness: f64,
    uz: Option<&Bound<'_, PyAny>>,
    method: Option<Chosen<MethodName>>,
    smoothing: Option<&Bound<'_, PyAny>>,
    window: Option<Chosen<Window>>,
    modes: Option<&Bound<'_, PyAny>>,
    bending_correction: Correction,
    trim: Option<&Bound<'_, PyTuple>>,
    ends: usize,
    unloaded: Option<&Bound<'_, PyTuple>>,
) -> PyResult<Deformation> {
    if !(thickness > 0.0 && thickness.is_finite()) {
        return Err(PyValueError::new_err(format!(
            "thickness must be positive, not {thickness}"
        )));
    }
    let method = parse_method(method.map(|m| m.0), smoothing, window.map(|w| w.0))?;
    let modes = modes.map(parse_modes).transpose()?;
    let Correction(bending) = bending_correction;
    let mut measured = displacements([x, y], [ux, uy], uz)?;
    let trim = parse_trim(trim, measured.x.dim())?;
    let before = match unloaded {
        None => None,
        Some(images) if (2..=3).contains(&images.len()) => {
            let (ux, uy) = (images.get_item(0)?, images.get_item(1)?);
            let uz = (images.len() == 3)
                .then(|| images.get_item(2))
                .transpose()?;
            Some(displacements([x, y], [&ux, &uy], uz.as_ref())?)
        }
        Some(_) => {
            return Err(PyTypeError::new_err(
                "unloaded must be (ux, uy) or (ux, uy, uz)",
            ));
        }
    };
    let (fields, modes) = compute(py, || -> Result<_, DisplacementError> {
        if let Some(before) = &before {
            measured.subtract_unloaded(before)?;
        }
        let trim = if ends > 0 {
            Some(without_ends(&measured.x, trim.as_ref(), ends)?)
        } else {
            trim
        };
        run(&measured, thickness, method, modes, bending, trim)
    })?;
    Ok(Deformation {
        fields,
        modes,
        method,
        f: PyOnceLock::new(),
        grids: PyOnceLock::new(),
    })
}

impl Deformation {
    fn grid<'py>(&self, py: Python<'py>, which: usize) -> PyResult<Bound<'py, PyArray2<f64>>> {
        let grids = self.grids.get_or_try_init(py, || {
            let coords = &self.fields.coords;
            let array = |grid: &ndarray::Array2<f64>| {
                let array = arrays::array(py, grid.dim(), grid.iter().copied().collect())?;
                Ok::<_, PyErr>(arrays::read_only(array).unbind())
            };
            Ok::<_, PyErr>([array(&coords.x)?, array(&coords.y)?, array(&coords.area)?])
        })?;
        Ok(grids[which].bind(py).clone())
    }
}

#[pymethods]
impl Deformation {
    /// F, [steps, rows, columns, 2, 2], with F[..., 0, 1] = dx/dY; NaN outside the specimen.
    #[getter]
    fn f<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyArray5<f64>>> {
        let array = self.f.get_or_try_init(py, || {
            let series = &self.fields.deformation;
            let values = compute(py, || {
                Ok::<_, DisplacementError>(arrays::gradient_values(series))
            })?;
            let (rows, cols) = series.shape;
            let array = arrays::array(py, (series.ntime(), rows, cols, 2, 2), values)?;
            Ok::<_, PyErr>(arrays::read_only(array).unbind())
        })?;
        Ok(array.bind(py).clone())
    }

    /// Reference x of the points in mm, [rows, columns], after trim and ends. NaN at points
    /// which are not used.
    #[getter]
    fn x<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyArray2<f64>>> {
        self.grid(py, 0)
    }

    /// Reference y of the points in mm, as x.
    #[getter]
    fn y<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyArray2<f64>>> {
        self.grid(py, 1)
    }

    /// Undeformed area of each point times the thickness, in mm³.
    #[getter]
    fn area<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyArray2<f64>>> {
        self.grid(py, 2)
    }

    /// RMS of the noise in the components of F which changes between load steps, before
    /// modes are removed. None with fewer than 20 steps, or for GAUSSIAN_AVERAGE without
    /// modes.
    /// Noise of the reference image, the same at every step, is not seen.
    #[getter]
    fn noise(&self) -> Option<f64> {
        self.modes.as_ref()?.noise
    }

    /// Number of modes in time which were kept. None for GAUSSIAN_AVERAGE without modes.
    #[getter]
    fn modes_kept(&self) -> Option<usize> {
        self.modes.as_ref().map(|modes| modes.kept)
    }

    /// Measured points without a result, as (row, column) of the whole grid: those without
    /// a neighbour along one of the axes.
    #[getter]
    fn dropped(&self) -> Vec<(usize, usize)> {
        self.fields.dropped.clone()
    }

    /// Largest bending strain at the surface which was removed, along x or y. None if
    /// nothing was removed.
    #[getter]
    fn bending(&self) -> Option<f64> {
        self.fields.bending.map(|found| found.bending)
    }

    /// The width for `smoothing` which suits this noise, in grid points, for
    /// StrainMethod.LINEAR_FIT and a yield strain (Y0 / E). None if the noise is not known.
    fn suggested_smoothing(&self, yield_strain: f64) -> PyResult<Option<f64>> {
        let Method::Linear(sigma) = self.method else {
            return Err(PyValueError::new_err(format!(
                "the rule for the width is for {}",
                MethodName::Linear.written()
            )));
        };
        if !(yield_strain > 0.0 && yield_strain.is_finite()) {
            return Err(PyValueError::new_err("yield_strain must be positive"));
        }
        let noise = self.noise();
        Ok(noise.map(|noise| suggested_width(sigma, noise, yield_strain)))
    }

    /// Prepare the identification, without a copy to Python and back.
    ///
    /// force: in N, one value for each load step, positive in tension.
    /// youngs_modulus: in MPa. poisson_ratio: between -1 and 0.5. Both are known, not
    /// identified.
    /// material_angle: in degrees, from x to the rolling direction, positive towards y. The
    /// pull is along y, so a specimen pulled at 30 degrees to the rolling direction has 60.
    /// formulation: a Formulation, LARGE_DEFORMATION by default.
    /// unloading: an Unloading, NONE by default, what to do where noise makes a yielding
    /// point elastic for a step.
    #[pyo3(signature = (force, *, youngs_modulus, poisson_ratio, material_angle=0.0,
        formulation=Chosen(Formulation::Large), unloading=Chosen(Unloading::Elastic)))]
    #[expect(clippy::too_many_arguments, reason = "keywords in Python")]
    fn problem(
        &self,
        py: Python<'_>,
        force: &Bound<'_, PyAny>,
        youngs_modulus: f64,
        poisson_ratio: f64,
        material_angle: f64,
        formulation: Chosen<Formulation>,
        unloading: Chosen<Unloading>,
    ) -> PyResult<Problem> {
        let force = Force::from_vec(Input::new(force, "force")?.steps()?);
        Problem::from_fields(
            py,
            &self.fields,
            formulation.0,
            &force,
            elasticity(youngs_modulus, poisson_ratio)?,
            material_angle,
            unloading.0,
        )
    }

    fn __repr__(&self) -> String {
        let (rows, cols) = self.fields.deformation.shape;
        let points = self.fields.coords.x.iter().filter(|x| x.is_finite());
        format!(
            "Deformation({} steps, {rows} x {cols} grid, {} points, {:?})",
            self.fields.deformation.ntime(),
            points.count(),
            self.method
        )
    }
}
