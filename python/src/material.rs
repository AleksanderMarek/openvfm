//! Which of the materials of the solver, chosen at run time.

use numpy::PyArray1;
use pyo3::exceptions::{PyKeyError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;
use vfm::constitutive::hardening::{
    Hardening as Curve, LinearHardening, LudwikHardening, SwiftHardening, VoceHardening,
};
use vfm::constitutive::hill_plasticity::HillCoefficients;
use vfm::constitutive::yld2000::Yld2000;
use vfm::fast::{
    FastError, HardeningParameters, HillParams, LinearHardeningParams, LudwikParams, Parameters,
    SwiftParams, VoceParams, YieldStresses, Yld2000Law, Yld2000Params, Yld2000Rolling,
};

use crate::arrays::{self, Input};
use crate::run::compute;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Criterion {
    VonMises,
    Hill48,
    Yld2000,
    Yld2000Rolling,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Hardening {
    Linear,
    Ludwik,
    Swift,
    Voce,
}

/// A yield criterion with a hardening law, without values of its parameters.
///
/// criterion: "von-mises"; "hill48", with the yield stresses s22 (transverse direction),
/// s33 (thickness, or equibiaxial) and s12 (shear) in MPa after the parameters of the law;
/// "yld2000-rolling", Yld2000-2D with alphas a2 to a8, where the law is the flow curve
/// along the rolling direction; or "yld2000", with a1 to a8. The last has one parameter too
/// many for an identification, unless bounds hold one.
///
/// hardening, with Y in MPa and p the equivalent plastic strain:
/// "linear", Y = Y0 + H p; "ludwik", Y = Y0 + K p^n; "swift", Y = K (e0 + p)^n;
/// "voce", Y = Yinf - (Yinf - Y0) exp(-C p).
///
/// exponent: of Yld2000-2D, 6 (default) or 8.
///
/// Wherever parameters are wanted, give a dictionary with all `names`, or the values in
/// that order.
#[pyclass(frozen, eq, from_py_object, module = "vfm_rust")]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Material {
    pub criterion: Criterion,
    pub hardening: Hardening,
    exponent: u8,
}

/// `$body` with `$model` standing for the type of the parameters of `$material`.
macro_rules! with_model {
    ($material:expr, $model:ident => $body:expr) => {{
        use $crate::material::{Criterion, Hardening};
        use vfm::fast::{
            HillParams, LinearHardeningParams, LudwikParams, SwiftParams, VoceParams,
            Yld2000Params, Yld2000Rolling,
        };
        macro_rules! with_law {
            ($law:ident => $inner:expr) => {
                match $material.hardening {
                    Hardening::Linear => {
                        type $law = LinearHardeningParams;
                        $inner
                    }
                    Hardening::Ludwik => {
                        type $law = LudwikParams;
                        $inner
                    }
                    Hardening::Swift => {
                        type $law = SwiftParams;
                        $inner
                    }
                    Hardening::Voce => {
                        type $law = VoceParams;
                        $inner
                    }
                }
            };
        }
        match ($material.criterion, $material.exponent()) {
            (Criterion::VonMises, _) => with_law!(L => {
                type $model = L;
                $body
            }),
            (Criterion::Hill48, _) => with_law!(L => {
                type $model = HillParams<L>;
                $body
            }),
            (Criterion::Yld2000, 8) => with_law!(L => {
                type $model = Yld2000Params<L, 8>;
                $body
            }),
            (Criterion::Yld2000, _) => with_law!(L => {
                type $model = Yld2000Params<L, 6>;
                $body
            }),
            (Criterion::Yld2000Rolling, 8) => with_law!(L => {
                type $model = Yld2000Rolling<L, 8>;
                $body
            }),
            (Criterion::Yld2000Rolling, _) => with_law!(L => {
                type $model = Yld2000Rolling<L, 6>;
                $body
            }),
        }
    }};
}
pub(crate) use with_model;

/// The part of a material which decides about directions.
pub enum Surface {
    Isotropic,
    Hill(HillCoefficients),
    Yld(Yld2000),
}

impl Surface {
    fn yield_stress_ratio(&self, angle: f64) -> f64 {
        match self {
            Self::Isotropic => 1.0,
            Self::Hill(c) => c.yield_stress_ratio(angle),
            Self::Yld(c) => c.yield_stress_ratio(angle),
        }
    }

    fn lankford(&self, angle: f64) -> f64 {
        match self {
            Self::Isotropic => 1.0,
            Self::Hill(c) => c.lankford(angle),
            Self::Yld(c) => c.lankford(angle),
        }
    }
}

/// What this package needs from parameters besides [`Parameters`].
pub trait Model: Parameters {
    /// From as many values as there are names, which the callers have checked.
    fn read(values: &[f64]) -> Self;
    fn curve(&self) -> Box<dyn Curve>;
    fn surface(&self) -> Result<Surface, FastError>;
}

/// A hardening law, which alone is von Mises.
pub trait HardeningModel: Model + HardeningParameters + Yld2000Law {}

macro_rules! law {
    ($params:ident, [$($field:ident),+], $s:ident => $curve:expr) => {
        impl Model for $params {
            fn read(values: &[f64]) -> Self {
                let mut values = values.iter().copied();
                $(let $field = values.next().unwrap_or(f64::NAN);)+
                Self { $($field),+ }
            }

            fn curve(&self) -> Box<dyn Curve> {
                let $s = self;
                Box::new($curve)
            }

            fn surface(&self) -> Result<Surface, FastError> {
                Ok(Surface::Isotropic)
            }
        }

        impl HardeningModel for $params {}
    };
}

law!(LinearHardeningParams, [y0, h], s => LinearHardening {
    yield_stress_0: s.y0,
    hardening_modulus: s.h,
});
law!(LudwikParams, [y0, k, n], s => LudwikHardening {
    yield_stress_0: s.y0,
    hardening_modulus: s.k,
    n: s.n,
});
law!(SwiftParams, [k, epsilon_0, n], s => SwiftHardening {
    k: s.k,
    epsilon_0: s.epsilon_0,
    n: s.n,
});
law!(VoceParams, [y0, y_inf, c], s => VoceHardening {
    yield_stress_0: s.y0,
    yield_stress_inf: s.y_inf,
    c: s.c,
});

/// The law from the first of `values`, and the others.
fn split<L: HardeningModel>(values: &[f64]) -> (L, impl Fn(usize) -> f64) {
    let count = <L as Parameters>::NAMES.len();
    let others = move |i| values.get(count + i).copied().unwrap_or(f64::NAN);
    (<L as Model>::read(values), others)
}

impl<L: HardeningModel> Model for HillParams<L> {
    fn read(values: &[f64]) -> Self {
        let (hardening, other) = split(values);
        Self {
            hardening,
            yield_stresses: YieldStresses {
                s22: other(0),
                s33: other(1),
                s12: other(2),
            },
        }
    }

    fn curve(&self) -> Box<dyn Curve> {
        self.hardening.curve()
    }

    fn surface(&self) -> Result<Surface, FastError> {
        let s11 = self.hardening.curve().yield_stress(0.0).0;
        let coefficients = HillCoefficients::new(s11, self.yield_stresses);
        // The parameters are admissible, so this does not happen.
        let coefficients = coefficients.map_err(|_| FastError::InvalidYieldStress)?;
        Ok(Surface::Hill(coefficients))
    }
}

impl<L: HardeningModel, const A: usize> Model for Yld2000Params<L, A> {
    fn read(values: &[f64]) -> Self {
        let (hardening, other) = split(values);
        Self {
            hardening,
            alphas: std::array::from_fn(other),
        }
    }

    fn curve(&self) -> Box<dyn Curve> {
        self.hardening.curve()
    }

    fn surface(&self) -> Result<Surface, FastError> {
        self.criterion().map(Surface::Yld)
    }
}

impl<L: HardeningModel, const A: usize> Model for Yld2000Rolling<L, A> {
    fn read(values: &[f64]) -> Self {
        let (hardening, other) = split(values);
        Self {
            hardening,
            others: std::array::from_fn(other),
        }
    }

    fn curve(&self) -> Box<dyn Curve> {
        self.hardening.curve()
    }

    fn surface(&self) -> Result<Surface, FastError> {
        self.full().surface()
    }
}

/// The error of the solver for parameters without physical meaning.
pub fn admissible<M: Model>(values: &[f64]) -> Result<M, FastError> {
    let params = M::read(values);
    // Any elasticity: only the parameters matter.
    params.material(vfm::fast::Elasticity::new(1.0, 0.0))?;
    Ok(params)
}

impl Material {
    pub fn exponent(&self) -> u8 {
        self.exponent
    }

    pub fn parameter_names(&self) -> &'static [&'static str] {
        with_model!(self, M => <M as Parameters>::NAMES)
    }

    /// The values in `object`, in the order of the names. Those which a dictionary leaves
    /// out are `missing`, or an error without it.
    pub fn values(
        &self,
        object: &Bound<'_, PyAny>,
        what: &'static str,
        missing: Option<f64>,
    ) -> PyResult<Vec<f64>> {
        let names = self.parameter_names();
        let expected = || format!("{what} needs {}", names.join(", "));
        let Ok(given) = object.cast::<PyDict>() else {
            let values = Input::new(object, what)?.values()?;
            if values.len() != names.len() {
                return Err(PyValueError::new_err(format!(
                    "{}, not {} values",
                    expected(),
                    values.len()
                )));
            }
            return Ok(values);
        };
        for key in given.keys() {
            if !(key.extract::<String>()).is_ok_and(|key| names.contains(&key.as_str())) {
                let key = key.repr()?;
                return Err(PyKeyError::new_err(format!("{}, not {key}", expected())));
            }
        }
        (names.iter())
            .map(|name| match (given.get_item(name)?, missing) {
                (Some(value), _) => value.extract::<f64>(),
                (None, Some(missing)) => Ok(missing),
                (None, None) => Err(PyKeyError::new_err(format!(
                    "{}; {name} is missing",
                    expected()
                ))),
            })
            .collect()
    }

    /// `function` of the surface at every angle.
    fn against_angle<'py>(
        &self,
        parameters: &Bound<'py, PyAny>,
        angle: &Bound<'py, PyAny>,
        function: fn(&Surface, f64) -> f64,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let values = self.values(parameters, "parameters", None)?;
        let angles = Input::new(angle, "angle")?.values()?;
        let py = parameters.py();
        let out = compute(py, || -> Result<_, FastError> {
            let surface = with_model!(self, M => admissible::<M>(&values)?.surface()?);
            Ok(angles.iter().map(|a| function(&surface, *a)).collect())
        })?;
        arrays::array(py, out_len(&angles), out)
    }
}

fn out_len(values: &[f64]) -> usize {
    values.len()
}

#[pymethods]
impl Material {
    #[new]
    #[pyo3(signature = (criterion="von-mises", hardening="linear", *, exponent=None))]
    fn new(criterion: &str, hardening: &str, exponent: Option<u8>) -> PyResult<Self> {
        let criterion = match criterion {
            "von-mises" => Criterion::VonMises,
            "hill48" => Criterion::Hill48,
            "yld2000" => Criterion::Yld2000,
            "yld2000-rolling" => Criterion::Yld2000Rolling,
            other => {
                return Err(PyValueError::new_err(format!(
                    "unknown criterion '{other}': use von-mises, hill48, yld2000-rolling or yld2000"
                )));
            }
        };
        let hardening = match hardening {
            "linear" => Hardening::Linear,
            "ludwik" => Hardening::Ludwik,
            "swift" => Hardening::Swift,
            "voce" => Hardening::Voce,
            other => {
                return Err(PyValueError::new_err(format!(
                    "unknown hardening '{other}': use linear, ludwik, swift or voce"
                )));
            }
        };
        let yld = matches!(criterion, Criterion::Yld2000 | Criterion::Yld2000Rolling);
        match exponent {
            Some(_) if !yld => Err(PyValueError::new_err("only Yld2000-2D has an exponent")),
            Some(a) if a != 6 && a != 8 => Err(PyValueError::new_err(format!(
                "exponent must be 6 or 8, not {a}"
            ))),
            _ => Ok(Self {
                criterion,
                hardening,
                exponent: exponent.unwrap_or(6),
            }),
        }
    }

    /// Names of the parameters, in the order of arrays of them.
    #[getter]
    fn names(&self) -> Vec<&'static str> {
        self.parameter_names().to_vec()
    }

    #[getter]
    fn criterion(&self) -> &'static str {
        match self.criterion {
            Criterion::VonMises => "von-mises",
            Criterion::Hill48 => "hill48",
            Criterion::Yld2000 => "yld2000",
            Criterion::Yld2000Rolling => "yld2000-rolling",
        }
    }

    #[getter]
    fn hardening(&self) -> &'static str {
        match self.hardening {
            Hardening::Linear => "linear",
            Hardening::Ludwik => "ludwik",
            Hardening::Swift => "swift",
            Hardening::Voce => "voce",
        }
    }

    fn __hash__(&self) -> u64 {
        (self.criterion as u64) << 16 | (self.hardening as u64) << 8 | u64::from(self.exponent)
    }

    pub fn __repr__(&self) -> String {
        let exponent = match self.criterion {
            Criterion::Yld2000 | Criterion::Yld2000Rolling => {
                format!(", exponent={}", self.exponent)
            }
            _ => String::new(),
        };
        format!(
            "Material(\"{}\", \"{}\"{exponent})",
            self.criterion(),
            self.hardening()
        )
    }

    /// The flow curve: Y in MPa at equivalent plastic strains, a 1D array.
    fn flow_stress<'py>(
        &self,
        parameters: &Bound<'py, PyAny>,
        plastic_strain: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let values = self.values(parameters, "parameters", None)?;
        let strains = Input::new(plastic_strain, "plastic_strain")?.values()?;
        let py = parameters.py();
        let out = compute(py, || -> Result<_, FastError> {
            let curve = with_model!(self, M => admissible::<M>(&values)?.curve());
            Ok(strains.iter().map(|p| curve.yield_stress(*p).0).collect())
        })?;
        arrays::array(py, out_len(&strains), out)
    }

    /// Yield stress in tension over the flow curve, at angles in degrees from the rolling
    /// direction to the pull (not the material angle of a Problem), a 1D array.
    fn yield_stress_ratio<'py>(
        &self,
        parameters: &Bound<'py, PyAny>,
        angle: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        self.against_angle(parameters, angle, Surface::yield_stress_ratio)
    }

    /// r-value (Lankford coefficient) in tension, at angles in degrees from the rolling
    /// direction to the pull, a 1D array.
    fn lankford<'py>(
        &self,
        parameters: &Bound<'py, PyAny>,
        angle: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        self.against_angle(parameters, angle, Surface::lankford)
    }
}
