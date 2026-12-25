//! The identification.

use numpy::PyArray1;
use pyo3::exceptions::{PyRuntimeError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyString};
use vfm::fast::{
    Bounds, FastError, LmOptions, UpdateRule, identify_tests, identify_tests_with_sensitivity,
};

use crate::arrays;
use crate::choice::{Choice, Chosen};
use crate::material::{Material, Model, admissible, with_model};
use crate::problem::Problem;
use crate::run::compute;

/// The result of identify().
#[pyclass(frozen, module = "vfm_rust")]
#[derive(Clone)]
pub struct Fit {
    /// The material which was identified.
    #[pyo3(get)]
    material: Material,
    /// Sum of squared residuals: in N² with uniform or own fields in 1/mm, without a unit
    /// with sensitivity-based ones, which only compares for the same fields.
    #[pyo3(get)]
    ssr: f64,
    /// Whether the last step was small enough. If not, do not use the parameters.
    #[pyo3(get)]
    converged: bool,
    /// Evaluations of the model, each with its derivatives.
    #[pyo3(get)]
    evaluations: usize,
    /// Times the sensitivity-based fields were computed again after the start.
    #[pyo3(get)]
    field_updates: usize,
    /// Names of the parameters which ended on a bound.
    #[pyo3(get)]
    on_bounds: Vec<&'static str>,
    found: Vec<f64>,
}

#[pymethods]
impl Fit {
    /// The parameters by name, stresses in MPa.
    #[getter]
    fn parameters<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let out = PyDict::new(py);
        for (name, value) in self.material.parameter_names().iter().zip(&self.found) {
            out.set_item(name, value)?;
        }
        Ok(out)
    }

    /// The parameters in the order of material.names.
    #[getter]
    fn values<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        arrays::numbers(py, ndarray::ArrayView1::from(&self.found))
    }

    fn __repr__(&self) -> String {
        let names = self.material.parameter_names().iter();
        let parameters: Vec<_> = (names.zip(&self.found))
            .map(|(name, value)| format!("{name}={value:.6}"))
            .collect();
        let on_bounds = if self.on_bounds.is_empty() {
            String::new()
        } else {
            format!(", ON A BOUND: {}", self.on_bounds.join(", "))
        };
        format!(
            "Fit({}, ssr={:.6}, {}, {} evaluations, {} field updates{on_bounds})",
            parameters.join(", "),
            self.ssr,
            if self.converged {
                "converged"
            } else {
                "NOT CONVERGED"
            },
            self.evaluations,
            self.field_updates,
        )
    }
}

impl Choice for UpdateRule {
    const CLASS: &str = "UpdateRule";
    const MEMBERS: &[(&str, Self)] = &[
        ("SELECTIVE", Self::SELECTIVE),
        ("EVERY_STEP", Self::EveryIteration),
    ];
}

fn parse_update(update: &Bound<'_, PyAny>) -> PyResult<UpdateRule> {
    let member = update.is_instance(&UpdateRule::class(update.py())?)?;
    if member || update.is_instance_of::<PyString>() {
        return Ok(update.extract::<Chosen<UpdateRule>>()?.0);
    }
    match update.extract::<(f64, f64)>() {
        Ok((tolerance, tightening)) => Ok(UpdateRule::Selective {
            tolerance,
            tightening,
        }),
        Err(_) => Err(PyValueError::new_err(format!(
            "update must be an UpdateRule or a pair (tolerance, divisor), not {}",
            update.repr()?
        ))),
    }
}

/// What a fit needs besides the tests.
struct Setup {
    material: Material,
    start: Vec<f64>,
    bounds: Option<[Vec<f64>; 2]>,
    options: LmOptions,
    rule: UpdateRule,
}

impl Setup {
    fn bounds<M: Model>(&self) -> Option<Bounds<M>> {
        let [lower, upper] = self.bounds.as_ref()?;
        Some(Bounds {
            lower: M::read(lower),
            upper: M::read(upper),
        })
    }

    fn result<M: Model>(&self, fit: vfm::fast::Fit<M>, bounds: Option<&Bounds<M>>) -> Fit {
        Fit {
            material: self.material,
            ssr: fit.ssr,
            converged: fit.converged,
            evaluations: fit.evaluations,
            field_updates: fit.field_updates,
            on_bounds: bounds.map_or_else(Vec::new, |b| b.active(&fit.params)),
            found: fit.params.values().as_ref().to_vec(),
        }
    }

    fn with_given_fields<M: Model>(&self, tests: &[&Problem]) -> Result<Fit, FastError> {
        let (start, bounds) = (admissible::<M>(&self.start)?, self.bounds::<M>());
        let tests: Vec<_> = tests.iter().map(|test| test.prepared()).collect();
        let fit = identify_tests(&tests, start, bounds.as_ref(), &self.options)?;
        Ok(self.result(fit, bounds.as_ref()))
    }

    fn with_sensitivity<M: Model>(&self, tests: &mut [&mut Problem]) -> Result<Fit, FastError> {
        let (start, bounds) = (admissible::<M>(&self.start)?, self.bounds::<M>());
        let mut makers = Vec::new();
        for test in tests.iter_mut() {
            makers.push(test.take_maker::<M>(self.material)?);
        }
        let mut pairs: Vec<_> = (tests.iter_mut())
            .map(|test| test.prepared_mut())
            .zip(makers)
            .collect();
        let fit = identify_tests_with_sensitivity(
            &mut pairs,
            start,
            bounds.as_ref(),
            &self.options,
            self.rule,
        );
        let makers: Vec<_> = pairs.into_iter().map(|(_, maker)| maker).collect();
        for (test, maker) in tests.iter_mut().zip(makers) {
            test.put_back(self.material, maker, fit.is_ok());
        }
        Ok(self.result(fit?, bounds.as_ref()))
    }
}

/// Identify one set of parameters from one or several tests, by Levenberg-Marquardt with
/// exact derivatives.
///
/// problems: a Problem or a list of them; every residual counts equally. All have
/// sensitivity-based fields, or none.
/// material: the Material whose parameters are identified. It is the same for all problems.
/// start: starting point, as a dictionary by name or values in the order of
/// material.names. Try several, and compare their ssr.
/// lower, upper: bounds, in the same form. A dictionary may leave parameters out, and
/// inf is no bound. There are none by default, but the command line has some for every
/// law except linear: anisotropic materials need them.
/// update: when sensitivity-based fields are computed again: UpdateRule.SELECTIVE
/// (default), once a step is below 10%, a limit which each update divides by 3.1; (limit,
/// divisor) for other numbers, as (0.1, 3.1); or UpdateRule.EVERY_STEP.
/// max_evaluations: the most evaluations of the model, 100 by default. A fit which needs
/// more returns with converged False.
/// step_tolerance: the fit ends once the next step would change every parameter by less
/// than this part of its value, 1e-6 by default.
///
/// A problem with sensitivity-based fields keeps those of the last update.
#[pyfunction]
#[pyo3(signature = (problems, material, start, *, lower=None, upper=None, update=None,
    max_evaluations=100, step_tolerance=1e-6))]
#[expect(clippy::too_many_arguments, reason = "keywords in Python")]
pub fn identify(
    py: Python<'_>,
    problems: &Bound<'_, PyAny>,
    material: Material,
    start: &Bound<'_, PyAny>,
    lower: Option<&Bound<'_, PyAny>>,
    upper: Option<&Bound<'_, PyAny>>,
    update: Option<&Bound<'_, PyAny>>,
    max_evaluations: usize,
    step_tolerance: f64,
) -> PyResult<Fit> {
    let problems: Vec<Bound<Problem>> = match problems.cast::<Problem>() {
        Ok(one) => vec![one.clone()],
        Err(_) => problems.extract().map_err(|_| {
            PyTypeError::new_err("problems must be a Problem or a list of Problems")
        })?,
    };
    if !(step_tolerance > 0.0 && step_tolerance.is_finite()) {
        return Err(PyValueError::new_err("step_tolerance must be positive"));
    }
    let side = |bound: Option<&Bound<'_, PyAny>>, name, none: f64| {
        let Some(bound) = bound else {
            return Ok(vec![none; material.parameter_names().len()]);
        };
        let values = material.values(bound, name, Some(none))?;
        if values.iter().any(|v| v.is_nan()) {
            return Err(PyValueError::new_err(format!("{name} has a NaN")));
        }
        Ok(values)
    };
    let setup = Setup {
        material,
        start: material.values(start, "start", None)?,
        bounds: (lower.is_some() || upper.is_some())
            .then(|| {
                Ok::<_, PyErr>([
                    side(lower, "lower", f64::NEG_INFINITY)?,
                    side(upper, "upper", f64::INFINITY)?,
                ])
            })
            .transpose()?,
        options: LmOptions {
            max_evaluations,
            step_tolerance,
        },
        rule: update.map_or(Ok(UpdateRule::SELECTIVE), parse_update)?,
    };

    let in_use = || {
        PyRuntimeError::new_err(
            "a problem is in use by another thread, or twice in the list; a fit with \
             sensitivity-based fields changes them, so each needs a Problem of its own",
        )
    };
    let shared = (problems.iter())
        .map(|p| p.try_borrow().map_err(|_| in_use()))
        .collect::<PyResult<Vec<_>>>()?;
    let of_sensitivity = shared.iter().filter(|p| p.has_sensitivity_fields()).count();
    if of_sensitivity == 0 {
        let tests: Vec<&Problem> = shared.iter().map(|p| &**p).collect();
        return compute(
            py,
            || with_model!(material, M => setup.with_given_fields::<M>(&tests)),
        );
    }
    if of_sensitivity < shared.len() {
        return Err(PyValueError::new_err(
            "either all problems need sensitivity-based fields or none, as their residuals \
             have different units",
        ));
    }
    drop(shared);
    let mut own = (problems.iter())
        .map(|p| p.try_borrow_mut().map_err(|_| in_use()))
        .collect::<PyResult<Vec<_>>>()?;
    let mut tests: Vec<&mut Problem> = own.iter_mut().map(|p| &mut **p).collect();
    compute(
        py,
        || with_model!(material, M => setup.with_sensitivity::<M>(&mut tests)),
    )
}
