//! Identification of (Y0, H) by Levenberg-Marquardt with exact derivatives.

use super::layout::Stored;
use super::prepare::{self, FieldGrids, Mapping};
use super::{
    Elasticity, FastError, FastVonMises, LinearHardeningParams, PackedStrain, PackedVirtualFields,
};
use crate::models::{Force, GradientSeries, TimeSeries, VirtualField, VirtualGradient};
use ndarray::Array2;

/// Packed data of one identification problem. Build once, evaluate many times.
///
/// The constructor decides the formulation; evaluation and identification are the
/// same for all. Virtual fields can be replaced at any time with
/// [`set_virtual_fields`](Self::set_virtual_fields).
pub struct Problem {
    elasticity: Elasticity,
    strain: PackedStrain,
    /// Turns virtual displacement gradients into `fields`.
    mapping: Mapping,
    fields: PackedVirtualFields,
    /// External virtual work, `[time * nfields + field]`.
    external: Vec<f64>,
    /// One value per time step.
    force: Vec<f64>,
    /// Include the factor J in the internal work.
    volume_change: bool,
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
    /// Small strain, from strain *increments* and symmetric virtual strain fields.
    pub fn new(
        elasticity: Elasticity,
        increments: &TimeSeries,
        virtual_fields: &[VirtualField],
        area: &Array2<f64>,
        force: &Force,
    ) -> Result<Self, FastError> {
        let strain = PackedStrain::from_increments(increments)?;
        let mut problem = Self::without_fields(elasticity, strain, Vec::new(), area, force)?;
        let grids = virtual_fields
            .iter()
            .map(|vf| FieldGrids::from_strain(vf, &problem.strain))
            .collect::<Result<Vec<_>, _>>()?;
        let displacements = virtual_fields.iter().map(|vf| vf.displacement.as_slice());
        problem.replace_fields(&grids, displacements)?;
        Ok(problem)
    }

    /// Small strain, from the total strain history. `J = 1`.
    pub fn small_strain(
        elasticity: Elasticity,
        strain: &TimeSeries,
        virtual_fields: &[VirtualGradient],
        area: &Array2<f64>,
        force: &Force,
    ) -> Result<Self, FastError> {
        let strain = PackedStrain::from_strain(strain)?;
        let mut problem = Self::without_fields(elasticity, strain, Vec::new(), area, force)?;
        problem.set_virtual_fields(virtual_fields)?;
        Ok(problem)
    }

    /// Large deformation, from the deformation gradient, with elastic volume
    /// change. Area and virtual gradients refer to the undeformed specimen.
    ///
    /// Stress and strain are in the material frame, which turns with `R`.
    pub fn large_deformation(
        elasticity: Elasticity,
        deformation: &GradientSeries,
        virtual_fields: &[VirtualGradient],
        area: &Array2<f64>,
        force: &Force,
    ) -> Result<Self, FastError> {
        let (strain, stretch) = prepare::pack_deformation(deformation)?;
        let mut problem = Self::without_fields(elasticity, strain, stretch, area, force)?;
        problem.volume_change = true;
        problem.set_virtual_fields(virtual_fields)?;
        Ok(problem)
    }

    fn without_fields(
        elasticity: Elasticity,
        strain: PackedStrain,
        stretch: Vec<Stored>,
        area: &Array2<f64>,
        force: &Force,
    ) -> Result<Self, FastError> {
        if force.len() != strain.ntime() {
            return Err(FastError::Shape("force and strain time steps differ"));
        }
        Ok(Self {
            elasticity,
            mapping: Mapping::new(area, &strain, stretch)?,
            strain,
            fields: PackedVirtualFields::default(),
            force: force.values.clone(),
            external: Vec::new(),
            volume_change: false,
        })
    }

    /// Switch the factor `J`, the elastic volume change, on or off.
    pub fn with_volume_change(mut self, enabled: bool) -> Self {
        self.volume_change = enabled;
        self
    }

    /// Replace the virtual fields, and the external work with them.
    ///
    /// Only the weights are computed, into the memory of the previous ones; the
    /// strain preparation is kept. The number of fields may change. After a
    /// `NonFinite` error the problem has no virtual fields, and cannot be
    /// evaluated until this succeeds.
    pub fn set_virtual_fields(
        &mut self,
        virtual_fields: &[VirtualGradient],
    ) -> Result<(), FastError> {
        let grids = virtual_fields
            .iter()
            .map(|field| FieldGrids::from_gradient(field, &self.strain))
            .collect::<Result<Vec<_>, _>>()?;
        let displacements = virtual_fields.iter().map(|f| f.displacement.as_slice());
        self.replace_fields(&grids, displacements)
    }

    fn replace_fields<'a>(
        &mut self,
        grids: &[FieldGrids<'_>],
        displacements: impl Iterator<Item = &'a [f64]>,
    ) -> Result<(), FastError> {
        let nfields = grids.len();
        let mut external = vec![0.0; self.force.len() * nfields];
        for (k, displacement) in displacements.enumerate() {
            if displacement.len() != self.force.len() {
                return Err(FastError::Shape(
                    "virtual displacement and strain time steps differ",
                ));
            }
            for (t, (f, u)) in self.force.iter().zip(displacement).enumerate() {
                external[t * nfields + k] = f * u;
            }
        }
        if external.iter().any(|v| !v.is_finite()) {
            return Err(FastError::NonFinite("force or virtual displacement"));
        }
        self.mapping
            .pack_fields(grids, &self.strain, &mut self.fields)?;
        self.external = external;
        Ok(())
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
        let model =
            FastVonMises::new(self.elasticity, params)?.with_volume_change(self.volume_change);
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
