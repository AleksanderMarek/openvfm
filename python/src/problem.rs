//! A test prepared for identification, with its virtual fields.

use std::any::Any;

use numpy::{PyArray1, PyArray2, PyArray4, PyArray5};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyString;
use rayon::prelude::*;
use vfm::fast::{
    Elasticity, FastError, FastModel, Problem as Prepared, SensitivityFields, SensitivityKind,
    SensitivityOptions, StressHistory, Unloading,
};
use vfm::reference::kinematics::spatial_log_strain;
use vfm::strain::displacement::SpecimenFields;
use vfm::{Coords, Force, GradientSeries, TimeSeries, VirtualGradient};

use crate::arrays::{self, Input};
use crate::material::{Material, Model, admissible, with_model};
use crate::run::compute;

#[derive(Clone, Copy, PartialEq)]
pub enum Formulation {
    Small,
    Large,
}

impl Formulation {
    pub fn parse(text: &str) -> PyResult<Self> {
        match text {
            "small" => Ok(Self::Small),
            "large" => Ok(Self::Large),
            _ => Err(PyValueError::new_err(format!(
                "unknown formulation '{text}': use small or large"
            ))),
        }
    }
}

pub fn elasticity(youngs_modulus: f64, poisson_ratio: f64) -> PyResult<Elasticity> {
    if !(youngs_modulus > 0.0 && youngs_modulus.is_finite()) {
        return Err(PyValueError::new_err(format!(
            "youngs_modulus must be positive, not {youngs_modulus}"
        )));
    }
    if !(poisson_ratio > -1.0 && poisson_ratio < 0.5) {
        return Err(PyValueError::new_err(format!(
            "poisson_ratio must be between -1 and 0.5, not {poisson_ratio}"
        )));
    }
    Ok(Elasticity::new(youngs_modulus, poisson_ratio))
}

pub fn parse_unloading(text: &str) -> PyResult<Unloading> {
    match text {
        "none" => Ok(Unloading::Elastic),
        "hold" => Ok(Unloading::Hold),
        "extrapolate" => Ok(Unloading::Extrapolate),
        "hold-until-yield" => Ok(Unloading::HoldUntilYield),
        _ => Err(PyValueError::new_err(format!(
            "unknown treatment of unloading '{text}': use none, hold, extrapolate or \
             hold-until-yield"
        ))),
    }
}

/// The virtual fields now in the prepared problem.
enum Fields {
    /// The same whatever the parameters.
    Given,
    Sensitivity {
        options: SensitivityOptions,
        /// `SensitivityFields<M>` of `material`, whose mesh is worth keeping.
        maker: Option<(Material, Box<dyn Any + Send + Sync>)>,
        /// Whether the problem has the fields which `maker` made last.
        ready: bool,
    },
}

/// One mechanical test, prepared for identification, from Deformation.problem(),
/// Problem.large_deformation() or Problem.small_strain().
///
/// It has the uniform virtual field at first; set_fields() replaces it.
#[pyclass(module = "vfm_rust")]
pub struct Problem {
    prepared: Prepared,
    coords: Coords,
    elasticity: Elasticity,
    unloading: Unloading,
    fields: Fields,
}

fn uniform(coords: &Coords, steps: usize) -> VirtualGradient {
    VirtualGradient::uniform_tension(coords.shape(), steps, coords.calc_roi_height())
}

enum Kinematics<'a> {
    Small(&'a TimeSeries),
    Large(&'a GradientSeries),
}

/// The work of a constructor, without Python.
fn prepare(
    kinematics: Kinematics<'_>,
    coords: Coords,
    force: &Force,
    elasticity: Elasticity,
    angle: f64,
    unloading: Unloading,
) -> Result<Problem, FastError> {
    let fields = [uniform(&coords, force.len())];
    let area = &coords.area;
    let prepared = match kinematics {
        Kinematics::Small(e) => Prepared::small_strain(elasticity, e, &fields, area, force),
        Kinematics::Large(f) => Prepared::large_deformation(elasticity, f, &fields, area, force),
    }?;
    Ok(Problem {
        prepared: (prepared.with_material_angle(angle)?).with_unloading(unloading),
        coords,
        elasticity,
        unloading,
        fields: Fields::Given,
    })
}

fn copy(coords: &Coords) -> Coords {
    Coords::from_arrays(coords.x.clone(), coords.y.clone(), coords.area.clone())
}

/// Coordinates and areas from Python.
fn coords(x: &Bound<'_, PyAny>, y: &Bound<'_, PyAny>, area: &Bound<'_, PyAny>) -> PyResult<Coords> {
    let x = Input::new(x, "x")?.grid()?;
    let y = Input::new(y, "y")?.grid_of(x.dim())?;
    let area = Input::new(area, "area")?.grid_of(x.dim())?;
    Ok(Coords::from_arrays(x, y, area))
}

/// Residuals `[step * fields + field]`, and derivatives with the parameters last.
type Residuals = (Vec<f64>, Vec<f64>);

impl Problem {
    pub fn from_fields(
        py: Python<'_>,
        fields: &SpecimenFields,
        formulation: Formulation,
        force: &Force,
        elasticity: Elasticity,
        angle: f64,
        unloading: Unloading,
    ) -> PyResult<Self> {
        compute(py, || {
            let coords = copy(&fields.coords);
            let f = &fields.deformation;
            let strain = (formulation == Formulation::Small).then(|| spatial_log_strain(f));
            let kinematics = strain
                .as_ref()
                .map_or(Kinematics::Large(f), Kinematics::Small);
            prepare(kinematics, coords, force, elasticity, angle, unloading)
        })
    }

    pub fn has_sensitivity_fields(&self) -> bool {
        matches!(self.fields, Fields::Sensitivity { .. })
    }

    pub fn prepared(&self) -> &Prepared {
        &self.prepared
    }

    /// The problem and the maker of its fields, which [`put_back`](Self::put_back) must
    /// return. Until then the problem counts as one without fields.
    pub fn take_maker<M: Model>(
        &mut self,
        material: Material,
    ) -> Result<SensitivityFields<M>, FastError> {
        let Fields::Sensitivity {
            options,
            maker,
            ready,
        } = &mut self.fields
        else {
            return Err(FastError::InvalidOption(
                "the problem has no sensitivity-based fields",
            ));
        };
        *ready = false;
        let kept = maker.take().filter(|(of, _)| *of == material);
        match kept.and_then(|(_, maker)| maker.downcast().ok()) {
            Some(maker) => Ok(*maker),
            None => SensitivityFields::for_model(&self.prepared, &self.coords, *options),
        }
    }

    pub fn put_back<M: Model>(
        &mut self,
        material: Material,
        made: SensitivityFields<M>,
        done: bool,
    ) {
        if let Fields::Sensitivity { maker, ready, .. } = &mut self.fields {
            *maker = Some((material, Box::new(made)));
            *ready = done;
        }
    }

    pub fn prepared_mut(&mut self) -> &mut Prepared {
        &mut self.prepared
    }

    fn update<M: Model>(&mut self, material: Material, values: &[f64]) -> Result<(), FastError> {
        let params = admissible::<M>(values)?;
        let mut maker = self.take_maker::<M>(material)?;
        let updated = self.prepared.update_sensitivity_fields(&mut maker, params);
        self.put_back(material, maker, updated.is_ok());
        updated
    }

    /// An error if the fields do not belong to `material`, or were not computed yet.
    fn check_fields(&self, material: Material) -> PyResult<()> {
        match &self.fields {
            Fields::Given => Ok(()),
            Fields::Sensitivity {
                maker: Some((of, _)),
                ready: true,
                ..
            } if *of == material => Ok(()),
            Fields::Sensitivity { .. } => Err(PyValueError::new_err(format!(
                "sensitivity-based fields depend on the parameters, and there are none for {} \
                 yet: call update_fields() or identify() first",
                material.__repr__()
            ))),
        }
    }

    fn evaluate<M: Model>(&self, values: &[f64]) -> Result<Residuals, FastError> {
        let evaluation = self.prepared.evaluate(admissible::<M>(values)?)?;
        let jacobian = evaluation.jacobian.iter();
        let jacobian = jacobian.flat_map(|row| row.as_ref().iter().copied());
        Ok((evaluation.residuals.clone(), jacobian.collect()))
    }

    fn residuals_and_jacobian(
        &self,
        parameters: &Bound<'_, PyAny>,
        material: Material,
    ) -> PyResult<Residuals> {
        let values = material.values(parameters, "parameters", None)?;
        self.check_fields(material)?;
        compute(
            parameters.py(),
            || with_model!(material, M => self.evaluate::<M>(&values)),
        )
    }

    fn model<M: Model>(&self, values: &[f64]) -> Result<FastModel<M>, FastError> {
        let model = FastModel::new(self.elasticity, admissible::<M>(values)?)?;
        Ok(model.with_unloading(self.unloading))
    }

    /// `[step, row, column, 11 22 12]`, NaN outside the specimen.
    fn stress_values<M: Model>(&self, values: &[f64]) -> Result<Vec<f64>, FastError> {
        let strain = self.prepared.strain();
        let mut history = StressHistory::for_strain(strain);
        self.model::<M>(values)?.stress_into(strain, &mut history)?;
        let (rows, cols) = self.coords.shape();
        let mut out = vec![f64::NAN; strain.ntime() * rows * cols * 3];
        let steps = out.par_chunks_exact_mut(rows * cols * 3).enumerate();
        steps.for_each(|(t, step)| {
            for (i, (row, col)) in strain.points().enumerate() {
                let (s11, s22, s12) = history.at(i, t);
                step[(row * cols + col) * 3..][..3].copy_from_slice(&[s11, s22, s12]);
            }
        });
        Ok(out)
    }

    fn plastic_strain_values<M: Model>(&self, values: &[f64]) -> Result<Vec<f64>, FastError> {
        let strain = self.prepared.strain();
        let plastic = self.model::<M>(values)?.plastic_strain(strain);
        let (rows, cols) = self.coords.shape();
        let mut out = vec![f64::NAN; rows * cols];
        for ((row, col), p) in strain.points().zip(plastic) {
            out[row * cols + col] = p;
        }
        Ok(out)
    }

    /// The last fields, times their scales, as gradients.
    fn gradients_of<M: Model>(&self, maker: &(dyn Any + Send + Sync)) -> Vec<VirtualGradient> {
        let Some(maker) = maker.downcast_ref::<SensitivityFields<M>>() else {
            return Vec::new();
        };
        let fields = 0..M::NAMES.len();
        let scaled = fields.map(|i| {
            let scale = maker.scale(i);
            let mut field = maker.to_gradient(i, &self.coords);
            field.displacement.iter_mut().for_each(|u| *u *= scale);
            for step in &mut field.gradient.time_steps {
                for grid in [&mut step.c11, &mut step.c12, &mut step.c21, &mut step.c22] {
                    grid.mapv_inplace(|g| g * scale);
                }
            }
            field
        });
        scaled.collect()
    }

    /// One virtual field `(gradient, displacement)` from Python.
    fn own_field(&self, field: &Bound<'_, PyAny>) -> PyResult<VirtualGradient> {
        let Ok((gradient, displacement)) = field.extract::<(Bound<PyAny>, Bound<PyAny>)>() else {
            return Err(PyValueError::new_err(
                "each virtual field must be a pair (gradient, displacement)",
            ));
        };
        let steps = self.prepared.strain().ntime();
        let gradient = Input::new(&gradient, "gradient")?.gradients(self.coords.shape())?;
        if ![1, steps].contains(&gradient.ntime()) {
            return Err(PyValueError::new_err(format!(
                "gradient must have one step or {steps}, not {}",
                gradient.ntime()
            )));
        }
        let displacement = match displacement.extract::<f64>() {
            Ok(constant) => vec![constant; steps],
            Err(_) => Input::new(&displacement, "displacement")?.steps()?,
        };
        Ok(VirtualGradient {
            gradient,
            displacement,
        })
    }
}

type OwnField<'py> = (Bound<'py, PyArray5<f64>>, Bound<'py, PyArray1<f64>>);

#[pymethods]
impl Problem {
    /// Prepare a test from its deformation gradient.
    ///
    /// f: [steps, rows, columns, 2, 2], with f[..., 0, 1] = dx/dY. Step 0 is the first
    /// loaded state. A point counts only if it is finite at every step.
    /// x, y: reference coordinates in mm, [rows, columns]; area: undeformed area of each
    /// point times the thickness, in mm³.
    /// force: in N, one value for each load step, positive in tension.
    /// youngs_modulus in MPa, poisson_ratio.
    /// material_angle: in degrees, from x to the rolling direction, positive towards y. The
    /// pull is along y, so a specimen pulled at 30 degrees to the rolling direction has 60.
    /// unloading: "none" (default), "hold", "extrapolate" or "hold-until-yield", what to do
    /// where noise makes a yielding point elastic for a step.
    ///
    /// Stress is Cauchy stress in the material frame, which turns with R of F = R U.
    #[staticmethod]
    #[pyo3(signature = (f, x, y, area, force, *, youngs_modulus, poisson_ratio,
        material_angle=0.0, unloading="none"))]
    #[expect(clippy::too_many_arguments, reason = "keywords in Python")]
    fn large_deformation(
        py: Python<'_>,
        f: &Bound<'_, PyAny>,
        x: &Bound<'_, PyAny>,
        y: &Bound<'_, PyAny>,
        area: &Bound<'_, PyAny>,
        force: &Bound<'_, PyAny>,
        youngs_modulus: f64,
        poisson_ratio: f64,
        material_angle: f64,
        unloading: &str,
    ) -> PyResult<Self> {
        let elasticity = elasticity(youngs_modulus, poisson_ratio)?;
        let unloading = parse_unloading(unloading)?;
        let coords = coords(x, y, area)?;
        let input = Input::new(f, "f")?;
        if input.shape().len() == 4 {
            return Err(PyValueError::new_err(format!(
                "f must have the shape [steps, rows, columns, 2, 2]; it has {:?}",
                input.shape()
            )));
        }
        let f = input.gradients(coords.shape())?;
        let force = Force::from_vec(Input::new(force, "force")?.steps()?);
        compute(py, move || {
            let kinematics = Kinematics::Large(&f);
            prepare(
                kinematics,
                coords,
                &force,
                elasticity,
                material_angle,
                unloading,
            )
        })
    }

    /// Prepare a test from its strain, for small deformation.
    ///
    /// strain: total strain, [steps, rows, columns, 3], components 11, 22, 12 with tensor
    /// shear, half the engineering shear (Abaqus gives engineering shear). The others are
    /// those of large_deformation().
    #[staticmethod]
    #[pyo3(signature = (strain, x, y, area, force, *, youngs_modulus, poisson_ratio,
        material_angle=0.0, unloading="none"))]
    #[expect(clippy::too_many_arguments, reason = "keywords in Python")]
    fn small_strain(
        py: Python<'_>,
        strain: &Bound<'_, PyAny>,
        x: &Bound<'_, PyAny>,
        y: &Bound<'_, PyAny>,
        area: &Bound<'_, PyAny>,
        force: &Bound<'_, PyAny>,
        youngs_modulus: f64,
        poisson_ratio: f64,
        material_angle: f64,
        unloading: &str,
    ) -> PyResult<Self> {
        let elasticity = elasticity(youngs_modulus, poisson_ratio)?;
        let unloading = parse_unloading(unloading)?;
        let coords = coords(x, y, area)?;
        let strain = Input::new(strain, "strain")?.tensors(coords.shape())?;
        let force = Force::from_vec(Input::new(force, "force")?.steps()?);
        compute(py, move || {
            let kinematics = Kinematics::Small(&strain);
            prepare(
                kinematics,
                coords,
                &force,
                elasticity,
                material_angle,
                unloading,
            )
        })
    }

    /// Replace the virtual fields; the preparation of the strain is kept.
    ///
    /// fields: "uniform" tension; "total" or "incremental", sensitivity-based, one for each
    /// parameter, which identify() computes and updates; or a list of your own fields
    /// (gradient, displacement). A gradient is [rows, columns, 2, 2] or [steps, rows,
    /// columns, 2, 2] in 1/mm, with g[..., 0, 1] = du_x/dY; displacement is that of the
    /// loaded edge along the pull, a number or one for each step. The field must be zero
    /// at the fixed edge, and at the loaded one the same in y and zero in x.
    ///
    /// For sensitivity-based fields only:
    /// mesh: virtual elements along x and y, (10, 10) by default.
    /// dx: relative perturbation of each parameter, a tuning parameter, 0.15 by default.
    /// scale_fraction: part of the load steps, those with most internal work, whose mean
    /// scales the residuals, 0.3 by default.
    ///
    /// Residuals are in N with the uniform field, and have no unit with sensitivity-based
    /// ones.
    #[pyo3(signature = (fields, *, mesh=None, dx=None, scale_fraction=None))]
    fn set_fields(
        &mut self,
        py: Python<'_>,
        fields: &Bound<'_, PyAny>,
        mesh: Option<[usize; 2]>,
        dx: Option<f64>,
        scale_fraction: Option<f64>,
    ) -> PyResult<()> {
        let name = fields.cast::<PyString>().ok();
        let name = name.map(|name| name.extract::<String>()).transpose()?;
        let kind = match name.as_deref() {
            Some("total") => Some(SensitivityKind::Total),
            Some("incremental") => Some(SensitivityKind::Incremental),
            Some("uniform") | None => None,
            Some(other) => {
                return Err(PyValueError::new_err(format!(
                    "unknown virtual fields '{other}': use uniform, total, incremental or a list \
                     of pairs (gradient, displacement)"
                )));
            }
        };
        if let Some(kind) = kind {
            let default = SensitivityOptions::default();
            let options = SensitivityOptions {
                kind,
                elements: mesh.unwrap_or(default.elements),
                perturbation: dx.unwrap_or(default.perturbation),
                scaling_fraction: scale_fraction.unwrap_or(default.scaling_fraction),
            };
            self.fields = Fields::Sensitivity {
                options,
                maker: None,
                ready: false,
            };
            return Ok(());
        }
        if mesh.is_some() || dx.is_some() || scale_fraction.is_some() {
            return Err(PyValueError::new_err(
                "mesh, dx and scale_fraction are for \"total\" and \"incremental\" fields",
            ));
        }
        let own = if name.is_some() {
            vec![uniform(&self.coords, self.prepared.strain().ntime())]
        } else {
            let pairs = fields.try_iter().map_err(|_| {
                PyTypeError::new_err(
                    "fields must be a name or a list of pairs (gradient, displacement)",
                )
            })?;
            pairs
                .map(|field| self.own_field(&field?))
                .collect::<PyResult<_>>()?
        };
        let prepared = &mut self.prepared;
        compute(py, || {
            let set = prepared.set_virtual_fields(&own);
            if set.is_err() {
                // It may have none now, so go back to one which works.
                let steps = prepared.strain().ntime();
                prepared.set_virtual_fields(&[uniform(&self.coords, steps)])?;
            }
            set
        })
        .inspect_err(|_| self.fields = Fields::Given)?;
        self.fields = Fields::Given;
        Ok(())
    }

    /// Compute the sensitivity-based fields at these parameters. identify() does this by
    /// itself; call it to look at fields or residuals without a fit.
    fn update_fields(
        &mut self,
        py: Python<'_>,
        parameters: &Bound<'_, PyAny>,
        material: Material,
    ) -> PyResult<()> {
        let values = material.values(parameters, "parameters", None)?;
        compute(
            py,
            || with_model!(material, M => self.update::<M>(material, &values)),
        )
    }

    /// The last sensitivity-based fields, times the scale of their residuals, as a list of
    /// (gradient [steps, rows, columns, 2, 2], displacement [steps]), one for each
    /// parameter. set_fields() takes them, to hold them whatever the parameters.
    fn sensitivity_fields<'py>(&self, py: Python<'py>) -> PyResult<Vec<OwnField<'py>>> {
        let Fields::Sensitivity {
            maker: Some((material, maker)),
            ready: true,
            ..
        } = &self.fields
        else {
            return Err(PyValueError::new_err(
                "no sensitivity-based fields yet: call set_fields(), then update_fields() or \
                 identify()",
            ));
        };
        let (rows, cols) = self.coords.shape();
        let maker = &**maker;
        let fields = compute(py, || -> Result<_, FastError> {
            let fields = with_model!(material, M => self.gradients_of::<M>(maker));
            let values = |field: VirtualGradient| {
                (arrays::gradient_values(&field.gradient), field.displacement)
            };
            Ok(fields.into_iter().map(values).collect::<Vec<_>>())
        })?;
        (fields.into_iter())
            .map(|(gradient, displacement)| {
                let steps = displacement.len();
                Ok((
                    arrays::array(py, (steps, rows, cols, 2, 2), gradient)?,
                    arrays::array(py, steps, displacement)?,
                ))
            })
            .collect()
    }

    /// Internal minus external virtual work, positive if the model is too strong. One value
    /// for each load step and field: .reshape(steps, -1) has the fields as columns. For
    /// scipy.optimize.least_squares(problem.residuals, start, jac=problem.jacobian,
    /// args=(material,)).
    fn residuals<'py>(
        &self,
        parameters: &Bound<'py, PyAny>,
        material: Material,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let (residuals, _) = self.residuals_and_jacobian(parameters, material)?;
        arrays::array(parameters.py(), residuals.len(), residuals)
    }

    /// Exact derivatives of the residuals, [residuals, parameters], with the virtual fields
    /// held.
    fn jacobian<'py>(
        &self,
        parameters: &Bound<'py, PyAny>,
        material: Material,
    ) -> PyResult<Bound<'py, PyArray2<f64>>> {
        let (residuals, jacobian) = self.residuals_and_jacobian(parameters, material)?;
        let shape = (residuals.len(), material.parameter_names().len());
        arrays::array(parameters.py(), shape, jacobian)
    }

    /// Cauchy stress in MPa, [steps, rows, columns, 3], components 11, 22, 12; NaN outside
    /// the specimen. For large deformation in the frame which turns with the material: in
    /// fixed axes it is R s R^T.
    fn stress<'py>(
        &self,
        parameters: &Bound<'py, PyAny>,
        material: Material,
    ) -> PyResult<Bound<'py, PyArray4<f64>>> {
        let py = parameters.py();
        let values = material.values(parameters, "parameters", None)?;
        let stress = compute(
            py,
            || with_model!(material, M => self.stress_values::<M>(&values)),
        )?;
        let (rows, cols) = self.coords.shape();
        arrays::array(py, (self.prepared.strain().ntime(), rows, cols, 3), stress)
    }

    /// Equivalent plastic strain after the last load step, [rows, columns]; NaN outside the
    /// specimen.
    fn plastic_strain<'py>(
        &self,
        parameters: &Bound<'py, PyAny>,
        material: Material,
    ) -> PyResult<Bound<'py, PyArray2<f64>>> {
        let py = parameters.py();
        let values = material.values(parameters, "parameters", None)?;
        let plastic = compute(
            py,
            || with_model!(material, M => self.plastic_strain_values::<M>(&values)),
        )?;
        arrays::array(py, self.coords.shape(), plastic)
    }

    /// Number of load steps.
    #[getter]
    fn steps(&self) -> usize {
        self.prepared.strain().ntime()
    }

    /// Number of points which count.
    #[getter]
    fn points(&self) -> usize {
        self.prepared.strain().len()
    }

    /// Height of the region in mm, from outer edge to outer edge of its cells: one over the
    /// gradient of the uniform virtual field.
    #[getter]
    fn height(&self) -> f64 {
        self.coords.calc_roi_height()
    }

    fn __repr__(&self) -> String {
        let fields = match &self.fields {
            Fields::Given => format!("{} given", self.prepared.fields().nfields()),
            Fields::Sensitivity { options, .. } => match options.kind {
                SensitivityKind::Total => "total".to_string(),
                SensitivityKind::Incremental => "incremental".to_string(),
            },
        };
        format!(
            "Problem({} points x {} steps, {}, virtual fields: {fields})",
            self.points(),
            self.steps(),
            if self.prepared.is_large_deformation() {
                "large deformation"
            } else {
                "small strain"
            },
        )
    }
}
