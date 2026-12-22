//! Levenberg-Marquardt identification of the hardening parameters.
//!
//! E and nu are held fixed. The solver works in normalised parameters
//! `p_i / |p_i,start|`; the Jacobian is a central difference in that space.
//!
//! Admissible parameters: all finite, the first one positive, the rest
//! non-negative (holds for every hardening law in [`crate::constitutive::hardening`]).

use std::cell::RefCell;
use std::fmt;
use std::time::{Duration, Instant};

use levenberg_marquardt::{LeastSquaresProblem, LevenbergMarquardt, TerminationReason};
use nalgebra::{DMatrix, DVector, Dyn, U1, VecStorage, Vector};

use crate::constitutive::ConstitutiveModel;
use crate::constitutive::vm_plasticity::VMPlasticity;
use crate::cost_func::compute_residuals;
use crate::kinematics::apply_elastic_volume_change;
use crate::models::{Coords, Force, StrainInput, VirtualField};

/// Finite-difference step in normalised parameters.
const FD_STEP: f64 = 1e-4;

/// Residual returned for inadmissible trial points, large enough for the step
/// to be rejected and finite so the solver keeps going.
const PENALTY_RESIDUAL: f64 = 1e12;

pub struct OptimizationResult {
    /// Identified parameters, in the order of `VMPlasticity::get_parameters`.
    pub parameters: Vec<f64>,
    /// Sum of squared residuals.
    pub cost: f64,
    /// Parameter points tried by the solver, excluding Jacobian perturbations.
    pub iterations: usize,
    /// Full stress reconstructions, including Jacobian perturbations.
    pub stress_evaluations: usize,
    /// Total time spent in stress reconstruction.
    pub stress_time: Duration,
    pub converged: bool,
    pub termination: TerminationReason,
}

#[derive(Debug, PartialEq)]
pub enum IdentificationError {
    /// The strain input holds total strain only.
    MissingStrainIncrements,
    /// Force, strain and virtual field time steps disagree, or there are none.
    DimensionMismatch,
    /// The starting parameters are not admissible.
    InadmissibleStart(Vec<f64>),
    /// The residuals at the starting point are not finite.
    NonFiniteResiduals,
}

impl fmt::Display for IdentificationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MissingStrainIncrements => write!(f, "strain increments are required"),
            Self::DimensionMismatch => {
                write!(f, "force, strain and virtual field time steps do not match")
            }
            Self::InadmissibleStart(p) => write!(f, "inadmissible starting parameters {p:?}"),
            Self::NonFiniteResiduals => write!(f, "non-finite residuals at the starting point"),
        }
    }
}

impl std::error::Error for IdentificationError {}

struct Evaluator<'a> {
    model: &'a mut VMPlasticity,
    cache: Vec<(Vec<f64>, DVector<f64>)>,
    stress_evaluations: usize,
    stress_time: Duration,
}

struct Problem<'a> {
    evaluator: RefCell<Evaluator<'a>>,
    strain: &'a StrainInput,
    virtual_fields: &'a [VirtualField],
    coords: &'a Coords,
    force: &'a Force,
    volume_change: bool,
    scales: Vec<f64>,
    /// Current parameters, normalised.
    current: DVector<f64>,
}

fn is_admissible(params: &[f64]) -> bool {
    params
        .iter()
        .enumerate()
        .all(|(i, &p)| p.is_finite() && (p > 0.0 || (i > 0 && p == 0.0)))
}

impl Problem<'_> {
    fn actual(&self, normalised: &DVector<f64>) -> Vec<f64> {
        normalised
            .iter()
            .zip(&self.scales)
            .map(|(n, s)| n * s)
            .collect()
    }

    fn n_residuals(&self) -> usize {
        self.virtual_fields.len() * self.force.len()
    }

    /// Residuals at a point, computed once per distinct parameter set.
    /// `None` if the point is inadmissible or gives non-finite residuals.
    fn evaluate(&self, normalised: &DVector<f64>) -> Option<DVector<f64>> {
        let params = self.actual(normalised);
        if !is_admissible(&params) {
            return None;
        }

        let evaluator = &mut *self.evaluator.borrow_mut();
        if let Some((_, r)) = evaluator.cache.iter().find(|(p, _)| *p == params) {
            return Some(r.clone());
        }

        evaluator.model.set_parameters(&params).ok()?;
        let start = Instant::now();
        let mut stress = evaluator.model.calc_stress(self.strain);
        evaluator.stress_time += start.elapsed();
        evaluator.stress_evaluations += 1;

        if self.volume_change {
            let (e, nu) = (
                evaluator.model.youngs_modulus,
                evaluator.model.poisson_ratio,
            );
            apply_elastic_volume_change(&mut stress, e, nu);
        }
        let residuals = DVector::from_vec(compute_residuals(
            &stress,
            self.virtual_fields,
            &self.coords.area,
            self.force,
        ));
        if !residuals.iter().all(|r| r.is_finite()) {
            return None;
        }
        evaluator.cache.push((params, residuals.clone()));
        Some(residuals)
    }
}

impl LeastSquaresProblem<f64, Dyn, Dyn> for Problem<'_> {
    type ResidualStorage = VecStorage<f64, Dyn, U1>;
    type JacobianStorage = VecStorage<f64, Dyn, Dyn>;
    type ParameterStorage = VecStorage<f64, Dyn, U1>;

    fn set_params(&mut self, x: &Vector<f64, Dyn, Self::ParameterStorage>) {
        self.current.copy_from(x);
    }

    fn params(&self) -> DVector<f64> {
        self.current.clone()
    }

    fn residuals(&self) -> Option<DVector<f64>> {
        Some(
            self.evaluate(&self.current)
                .unwrap_or_else(|| DVector::from_element(self.n_residuals(), PENALTY_RESIDUAL)),
        )
    }

    /// d(residual)/d(normalised parameter). Falls back to a one-sided
    /// difference when a perturbed point is inadmissible.
    fn jacobian(&self) -> Option<DMatrix<f64>> {
        let mut jacobian = DMatrix::zeros(self.n_residuals(), self.current.len());
        for j in 0..self.current.len() {
            let mut plus = self.current.clone();
            plus[j] += FD_STEP;
            let mut minus = self.current.clone();
            minus[j] -= FD_STEP;

            let column = match (self.evaluate(&plus), self.evaluate(&minus)) {
                (Some(p), Some(m)) => (p - m) / (2.0 * FD_STEP),
                (Some(p), None) => (p - self.evaluate(&self.current)?) / FD_STEP,
                (None, Some(m)) => (self.evaluate(&self.current)? - m) / FD_STEP,
                (None, None) => return None,
            };
            jacobian.set_column(j, &column);
        }
        Some(jacobian)
    }
}

pub struct LevenbergMarquardtOptimizer {
    /// Cap on the solver's trial points, rounded to a multiple of
    /// `n_params + 1`.
    pub max_iterations: usize,
    /// Used as `ftol`, `xtol` and `gtol`.
    pub tolerance: f64,
    /// Multiply stress by the elastic volume change J in the internal work, for
    /// large deformation (see [`crate::kinematics`]).
    pub volume_change: bool,
}

impl Default for LevenbergMarquardtOptimizer {
    fn default() -> Self {
        Self {
            max_iterations: 100,
            tolerance: 1e-8,
            volume_change: false,
        }
    }
}

impl LevenbergMarquardtOptimizer {
    /// Identify the hardening parameters, starting from those held by `model`.
    /// On success `model` is left holding the identified parameters.
    pub fn optimize(
        &self,
        model: &mut VMPlasticity,
        strain: &StrainInput,
        virtual_fields: &[VirtualField],
        coords: &Coords,
        force: &Force,
    ) -> Result<OptimizationResult, IdentificationError> {
        if matches!(strain, StrainInput::Strain(_)) {
            return Err(IdentificationError::MissingStrainIncrements);
        }
        let ntime = strain.ntime();
        if ntime == 0
            || force.len() != ntime
            || virtual_fields.is_empty()
            || virtual_fields
                .iter()
                .any(|vf| vf.strain.ntime() != ntime || vf.displacement.len() != ntime)
        {
            return Err(IdentificationError::DimensionMismatch);
        }

        let start = model.get_parameters();
        if !is_admissible(&start) {
            return Err(IdentificationError::InadmissibleStart(start));
        }
        let scales: Vec<f64> = start
            .iter()
            .map(|p| if p.abs() < 1e-10 { 1.0 } else { p.abs() })
            .collect();
        let current =
            DVector::from_iterator(start.len(), start.iter().zip(&scales).map(|(p, s)| p / s));
        let patience = (self.max_iterations / (start.len() + 1)).max(1);

        let problem = Problem {
            evaluator: RefCell::new(Evaluator {
                model,
                cache: Vec::new(),
                stress_evaluations: 0,
                stress_time: Duration::ZERO,
            }),
            strain,
            virtual_fields,
            coords,
            force,
            volume_change: self.volume_change,
            scales,
            current,
        };
        if problem.evaluate(&problem.current).is_none() {
            return Err(IdentificationError::NonFiniteResiduals);
        }

        let (problem, report) = LevenbergMarquardt::new()
            .with_ftol(self.tolerance)
            .with_xtol(self.tolerance)
            .with_gtol(self.tolerance)
            .with_patience(patience)
            .minimize(problem);

        // The solver only keeps admissible points: a penalised one never
        // lowers the cost.
        let parameters = problem.actual(&problem.current);
        let cost = problem
            .evaluate(&problem.current)
            .ok_or(IdentificationError::NonFiniteResiduals)?
            .norm_squared();
        let evaluator = problem.evaluator.into_inner();
        evaluator
            .model
            .set_parameters(&parameters)
            .map_err(|_| IdentificationError::InadmissibleStart(parameters.clone()))?;

        Ok(OptimizationResult {
            parameters,
            cost,
            iterations: report.number_of_evaluations,
            stress_evaluations: evaluator.stress_evaluations,
            stress_time: evaluator.stress_time,
            converged: report.termination.was_successful(),
            termination: report.termination,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::models::TimeSeries;

    #[test]
    fn inadmissible_trial_point_is_penalised_without_a_stress_evaluation() {
        let mut model = VMPlasticity::with_linear_hardening(200_000.0, 0.3, 200.0, 1000.0);
        let strain = StrainInput::StrainIncr(TimeSeries::new(1, 1, 1));
        let coords = Coords::new(1, 1);
        let force = Force::new(1);
        let virtual_fields = [VirtualField {
            strain: TimeSeries::new(1, 1, 1),
            displacement: vec![1.0],
        }];
        let mut problem = Problem {
            evaluator: RefCell::new(Evaluator {
                model: &mut model,
                cache: Vec::new(),
                stress_evaluations: 0,
                stress_time: Duration::ZERO,
            }),
            strain: &strain,
            virtual_fields: &virtual_fields,
            coords: &coords,
            force: &force,
            volume_change: false,
            scales: vec![200.0, 1000.0],
            current: DVector::from_vec(vec![1.0, 1.0]),
        };

        problem.set_params(&DVector::from_vec(vec![-1.0, 1.0]));
        assert_eq!(problem.residuals().unwrap()[0], PENALTY_RESIDUAL);
        assert_eq!(problem.evaluator.borrow().stress_evaluations, 0);

        problem.set_params(&DVector::from_vec(vec![1.0, 1.0]));
        problem.residuals();
        problem.residuals();
        assert_eq!(problem.evaluator.borrow().stress_evaluations, 1);
    }
}
