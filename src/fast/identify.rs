//! Identification of (Y0, H) by Levenberg-Marquardt with exact derivatives.

use super::{
    Elasticity, FastError, FastVonMises, LinearHardeningParams, PackedStrain, PackedVirtualFields,
};
use crate::models::{Force, TimeSeries, VirtualField};
use ndarray::Array2;

/// Packed data of one identification problem. Build once, evaluate many times.
pub struct Problem {
    elasticity: Elasticity,
    strain: PackedStrain,
    fields: PackedVirtualFields,
    /// External virtual work, `[time * nfields + field]`.
    external: Vec<f64>,
}

/// Residuals (internal - external work) and derivatives at one parameter set.
pub struct Evaluation {
    pub residuals: Vec<f64>,
    /// `[d/dY0, d/dH]` of each residual.
    pub jacobian: Vec<[f64; 2]>,
}

impl Evaluation {
    /// Sum of squared residuals.
    pub fn ssr(&self) -> f64 {
        self.residuals.iter().map(|r| r * r).sum()
    }
}

#[derive(Clone, Copy, Debug)]
pub struct LmOptions {
    pub max_evaluations: usize,
    /// Stop when the next step would change both parameters by less than this
    /// relative amount.
    pub step_tolerance: f64,
}

impl Default for LmOptions {
    fn default() -> Self {
        Self {
            max_evaluations: 100,
            step_tolerance: 1e-6,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Fit {
    pub params: LinearHardeningParams,
    pub ssr: f64,
    /// Model evaluations used (each includes the Jacobian).
    pub evaluations: usize,
    pub converged: bool,
}

impl Problem {
    /// `increments` are strain increments. Virtual strains must be constant in time.
    pub fn new(
        elasticity: Elasticity,
        increments: &TimeSeries,
        virtual_fields: &[VirtualField],
        area: &Array2<f64>,
        force: &Force,
    ) -> Result<Self, FastError> {
        let strain = PackedStrain::from_increments(increments)?;
        let ntime = strain.ntime();
        let mut tensors = Vec::with_capacity(virtual_fields.len());
        for vf in virtual_fields {
            if vf.strain.ntime() != ntime || vf.displacement.len() != ntime {
                return Err(FastError::Shape(
                    "virtual field and strain time steps differ",
                ));
            }
            let (first, rest) = vf.strain.time_steps.split_first().ok_or(FastError::Empty)?;
            if rest
                .iter()
                .any(|t| t.c11 != first.c11 || t.c22 != first.c22 || t.c12 != first.c12)
            {
                return Err(FastError::TimeVaryingVirtualField);
            }
            tensors.push(first);
        }
        let fields = PackedVirtualFields::new(&tensors, area, &strain)?;
        let mut problem = Self {
            elasticity,
            strain,
            fields,
            external: vec![0.0; ntime * virtual_fields.len()],
        };
        if force.len() != ntime {
            return Err(FastError::Shape("force and strain time steps differ"));
        }
        for (t, f) in force.values.iter().enumerate() {
            for (k, vf) in virtual_fields.iter().enumerate() {
                problem.external[t * virtual_fields.len() + k] = f * vf.displacement[t];
            }
        }
        if problem.external.iter().any(|v| !v.is_finite()) {
            return Err(FastError::NonFinite("force"));
        }
        Ok(problem)
    }

    pub fn strain(&self) -> &PackedStrain {
        &self.strain
    }

    pub fn fields(&self) -> &PackedVirtualFields {
        &self.fields
    }

    /// Replace the external virtual work, `[time * nfields + field]`.
    pub fn set_external_work(&mut self, external: Vec<f64>) -> Result<(), FastError> {
        if external.len() != self.external.len() {
            return Err(FastError::Shape("external work has the wrong length"));
        }
        self.external = external;
        Ok(())
    }

    pub fn evaluate(&self, params: LinearHardeningParams) -> Result<Evaluation, FastError> {
        let model = FastVonMises::new(self.elasticity, params)?;
        let (mut residuals, jacobian) =
            model.internal_work_and_jacobian(&self.strain, &self.fields)?;
        for (r, e) in residuals.iter_mut().zip(&self.external) {
            *r -= e;
        }
        Ok(Evaluation {
            residuals,
            jacobian,
        })
    }

    /// Minimise the sum of squared residuals from `start`.
    pub fn identify(
        &self,
        start: LinearHardeningParams,
        options: &LmOptions,
    ) -> Result<Fit, FastError> {
        let mut params = start;
        let mut current = self.evaluate(params)?;
        let mut ssr = current.ssr();
        let mut evaluations = 1;
        let mut damping = 1e-4;
        let mut converged = false;

        while evaluations < options.max_evaluations {
            let Some([dy, dh]) = damped_step(&current, damping) else {
                break; // The data do not depend on one of the parameters.
            };
            // A step which is tiny only because of heavy damping is not
            // convergence. A tiny undamped step is not worth evaluating.
            let tiny = |step: f64, value: f64| step.abs() <= options.step_tolerance * value.abs();
            if tiny(dy, params.y0) && tiny(dh, params.h) {
                converged = damping < 1e-2;
                break;
            }
            // Keep the trial point physical.
            let trial = LinearHardeningParams {
                y0: (params.y0 + dy).max(0.1 * params.y0),
                h: (params.h + dh).max(0.0),
            };
            let next = self.evaluate(trial)?;
            evaluations += 1;
            let next_ssr = next.ssr();
            if next_ssr < ssr {
                (params, current, ssr) = (trial, next, next_ssr);
                damping = (damping * 0.1).max(1e-12);
            } else {
                damping = (damping * 10.0).max(1e-8);
            }
        }
        Ok(Fit {
            params,
            ssr,
            evaluations,
            converged,
        })
    }
}

/// Solve `(J'J + damping diag(J'J)) step = -J'r`.
fn damped_step(eval: &Evaluation, damping: f64) -> Option<[f64; 2]> {
    let (mut a, mut b, mut c, mut gy, mut gh) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for (r, [jy, jh]) in eval.residuals.iter().zip(&eval.jacobian) {
        a += jy * jy;
        b += jy * jh;
        c += jh * jh;
        gy += jy * r;
        gh += jh * r;
    }
    a *= 1.0 + damping;
    c *= 1.0 + damping;
    let det = a * c - b * b;
    // Also false for NaN.
    (det > 1e-14 * a * c).then(|| [(b * gh - c * gy) / det, (b * gy - a * gh) / det])
}
