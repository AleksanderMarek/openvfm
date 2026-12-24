//! Identification of material parameters by Levenberg-Marquardt with exact derivatives.

use super::kernel::{MAX_PARAMS, SQRT_3};
use super::layout::{BLOCK, NC, Stored, Turn};
use super::prepare::{self, FieldGrids, FieldSource, Mapping};
use super::{
    Bounds, Elasticity, FastError, FastModel, LinearHardeningParams, PackedStrain,
    PackedVirtualFields, Parameters, Unloading, UnloadingCount,
};
use crate::models::{Force, GradientSeries, TimeSeries, VirtualField, VirtualGradient};
use ndarray::Array2;
use std::borrow::Borrow;

/// Packed data of one identification problem. Build once, evaluate many times.
///
/// The constructor decides the formulation; evaluation and identification are the
/// same for all. Virtual fields can be replaced at any time with
/// [`set_virtual_fields`](Self::set_virtual_fields).
pub struct Problem {
    pub(super) elasticity: Elasticity,
    pub(super) strain: PackedStrain,
    /// Turns virtual displacement gradients into `fields`.
    pub(super) mapping: Mapping,
    fields: PackedVirtualFields,
    /// External virtual work, `[time * nfields + field]`.
    external: Vec<f64>,
    /// One value per time step.
    pub(super) force: Vec<f64>,
    /// Include the factor J in the internal work.
    pub(super) volume_change: bool,
    large_deformation: bool,
    pub(super) unloading: Unloading,
    /// See [`Problem::set_balanced_stress`]. `[block][time][a, b, c][point]`, in the
    /// stress variables of the kernel and material axes.
    balanced_stress: Option<Vec<f64>>,
}

/// Residuals (internal - external work) and derivatives at one parameter set.
pub struct Evaluation<M: Parameters = LinearHardeningParams> {
    pub residuals: Vec<f64>,
    /// Derivatives of each residual, in the order of [`Parameters::NAMES`].
    pub jacobian: Vec<M::Values>,
}

impl<M: Parameters> Evaluation<M> {
    /// Sum of squared residuals.
    pub fn ssr(&self) -> f64 {
        self.residuals.iter().map(|r| r * r).sum()
    }
}

#[derive(Clone, Copy, Debug)]
pub struct LmOptions {
    pub max_evaluations: usize,
    /// Stop when the next step would change every parameter by less than this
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
pub struct Fit<M = LinearHardeningParams> {
    pub params: M,
    pub ssr: f64,
    /// Model evaluations used (each includes the Jacobian).
    pub evaluations: usize,
    /// Times the virtual fields were computed again after the start.
    pub field_updates: usize,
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
        let external = problem.external_work(displacements)?;
        problem.replace_fields(grids.as_slice(), external)?;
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
        problem.large_deformation = true;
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
            large_deformation: false,
            unloading: Unloading::default(),
            balanced_stress: None,
        })
    }

    /// Set the angle from the horizontal specimen axis to the rolling direction,
    /// counter-clockwise, in degrees. It is 0 at first; a new angle replaces it.
    ///
    /// Strain and weights are turned here, so anisotropy costs no rotation later.
    pub fn with_material_angle(mut self, degrees: f64) -> Result<Self, FastError> {
        let before = self.strain.material_angle();
        self.strain = self.strain.with_material_angle(degrees)?;
        if let Some(turn) = Turn::degrees(degrees - before) {
            turn.apply(&mut self.fields.data);
        }
        // Its axes would be wrong.
        self.balanced_stress = None;
        Ok(self)
    }

    /// For synthetic tests: add the internal work of a known stress history to the
    /// external work, for the present virtual fields and all later ones.
    ///
    /// By the principle of virtual work, the external work of a specimen in
    /// equilibrium equals the internal work of its true stress for *every* admissible
    /// virtual field. Stress reconstructed with another material on a measured strain
    /// field is not in equilibrium: force times displacement then only balances one
    /// field, and any other would see a model error. This replaces that force by the
    /// work which equilibrium would give. The force of the problem still
    /// counts, so set it to zero, or to its noise.
    ///
    /// `stress` is the Cauchy stress in specimen axes, on the measurement grid; for
    /// large deformation in the frame which turns with `R`, and with the factor J.
    pub fn set_balanced_stress(&mut self, stress: &TimeSeries) -> Result<(), FastError> {
        let strain = &self.strain;
        if stress.shape != strain.shape || stress.ntime() != strain.ntime {
            return Err(FastError::Shape("balanced stress and strain differ"));
        }
        let nx = strain.shape.1;
        let turn = strain.turn().unwrap_or(Turn::NONE);
        let mut packed = vec![0.0; strain.data.len()];
        let step_len = NC * BLOCK;
        for (n, &g) in strain.grid_index.iter().enumerate() {
            let (block, point) = (n / BLOCK, n % BLOCK);
            for (t, s) in stress.time_steps.iter().enumerate() {
                let (s11, s22, s12) = s.at_point(g / nx, g % nx);
                let (b, c) = (0.5 * SQRT_3 * (s22 - s11), SQRT_3 * s12);
                let values = [
                    0.5 * (s11 + s22),
                    turn.cos * b - turn.sin * c,
                    turn.sin * b + turn.cos * c,
                ];
                let at = (block * strain.ntime + t) * step_len + point;
                for (k, v) in values.into_iter().enumerate() {
                    if !v.is_finite() {
                        return Err(FastError::NonFinite("balanced stress"));
                    }
                    packed[at + k * BLOCK] = v;
                }
            }
        }
        if let Some(old) = self.balanced_stress.take() {
            for (e, w) in self.external.iter_mut().zip(self.fields.work_of(&old)) {
                *e -= w;
            }
        }
        for (e, w) in self.external.iter_mut().zip(self.fields.work_of(&packed)) {
            *e += w;
        }
        self.balanced_stress = Some(packed);
        Ok(())
    }

    /// Switch the factor `J`, the elastic volume change, on or off.
    pub fn with_volume_change(mut self, enabled: bool) -> Self {
        self.volume_change = enabled;
        self
    }

    /// How to treat elastic steps of yielding points, here and in the
    /// sensitivity-based fields computed from now on.
    pub fn with_unloading(mut self, unloading: Unloading) -> Self {
        self.unloading = unloading;
        self
    }

    /// How many point-steps flow at these parameters, and how many are elastic
    /// although the point has yielded before.
    pub fn count_unloading<M: Parameters>(&self, params: M) -> Result<UnloadingCount, FastError> {
        Ok(self.model(params)?.count_unloading(&self.strain))
    }

    pub(super) fn jumps(&self) -> bool {
        self.unloading != Unloading::Elastic
    }

    fn model<M: Parameters>(&self, params: M) -> Result<FastModel<M>, FastError> {
        Ok(FastModel::new(self.elasticity, params)?
            .with_volume_change(self.volume_change)
            .with_unloading(self.unloading))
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
        let external = self.external_work(displacements)?;
        self.replace_fields(grids.as_slice(), external)
    }

    /// Force times virtual displacement, `[time * nfields + field]`.
    fn external_work<'a>(
        &self,
        displacements: impl ExactSizeIterator<Item = &'a [f64]>,
    ) -> Result<Vec<f64>, FastError> {
        let nfields = displacements.len();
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
        Ok(external)
    }

    pub(super) fn replace_fields<F: FieldSource + ?Sized>(
        &mut self,
        fields: &F,
        external: Vec<f64>,
    ) -> Result<(), FastError> {
        if external.iter().any(|v| !v.is_finite()) {
            return Err(FastError::NonFinite("force or virtual displacement"));
        }
        self.mapping
            .pack_fields(fields, &self.strain, &mut self.fields)?;
        self.external = external;
        if let Some(stress) = &self.balanced_stress {
            for (e, w) in self.external.iter_mut().zip(self.fields.work_of(stress)) {
                *e += w;
            }
        }
        Ok(())
    }

    /// Whether the problem was built from a deformation gradient.
    pub fn is_large_deformation(&self) -> bool {
        self.large_deformation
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

    /// External virtual work of every load step and field, in the order and scale of
    /// the residuals.
    pub fn external(&self) -> &[f64] {
        &self.external
    }

    pub fn evaluate<M: Parameters>(&self, params: M) -> Result<Evaluation<M>, FastError> {
        let (mut residuals, jacobian) = self
            .model(params)?
            .internal_work_and_jacobian(&self.strain, &self.fields)?;
        for (r, e) in residuals.iter_mut().zip(&self.external) {
            *r -= e;
        }
        Ok(Evaluation {
            residuals,
            jacobian,
        })
    }

    /// Minimise the sum of squared residuals from `start`.
    pub fn identify<M: Parameters>(
        &self,
        start: M,
        options: &LmOptions,
    ) -> Result<Fit<M>, FastError> {
        identify_tests(std::slice::from_ref(self), start, None, options)
    }
}

/// Identify one set of parameters from several tests, for example with different
/// material angles. Every residual counts equally.
///
/// The tests can be borrowed: `&[Problem]` and `&[&Problem]` both do. Without bounds,
/// steps are only kept from leaving the admissible parameters.
pub fn identify_tests<M: Parameters>(
    tests: &[impl Borrow<Problem>],
    start: M,
    bounds: Option<&Bounds<M>>,
    options: &LmOptions,
) -> Result<Fit<M>, FastError> {
    let tests = tests.iter().map(Borrow::borrow).collect();
    levenberg_marquardt(&mut Fixed(tests), start, bounds, options)
}

/// Residuals of all tests, one after the other.
pub(super) fn evaluate_all<'a, M: Parameters>(
    tests: impl Iterator<Item = &'a Problem>,
    params: M,
) -> Result<Evaluation<M>, FastError> {
    let mut all: Option<Evaluation<M>> = None;
    for test in tests {
        let part = test.evaluate(params)?;
        match &mut all {
            None => all = Some(part),
            Some(all) => {
                all.residuals.extend(part.residuals);
                all.jacobian.extend(part.jacobian);
            }
        }
    }
    all.ok_or(FastError::Empty)
}

/// What [`levenberg_marquardt`] minimises.
pub(super) trait Objective<M: Parameters> {
    fn evaluate(&self, params: M) -> Result<Evaluation<M>, FastError>;

    /// Whether parameters which may be zero must stay positive all the same.
    fn needs_positive(&self) -> bool;

    /// Relative increase of the sum of squares which still counts as none.
    fn slack(&self) -> f64;

    /// Whether the residuals jump with the parameters. They do when a treatment of
    /// elastic unloading replaces something as soon as a point stops yielding.
    fn jumps(&self) -> bool;

    /// Called at accepted parameters before the next step. Returns true if the
    /// objective has changed. `step_below(tol)` tells whether that step is below a
    /// relative size; `step_tolerance` is the size which ends the iteration.
    fn update(
        &mut self,
        params: M,
        step_tolerance: f64,
        step_below: &dyn Fn(f64) -> bool,
    ) -> Result<bool, FastError>;
}

/// Virtual fields which do not depend on the parameters.
struct Fixed<'a>(Vec<&'a Problem>);

impl<M: Parameters> Objective<M> for Fixed<'_> {
    fn evaluate(&self, params: M) -> Result<Evaluation<M>, FastError> {
        evaluate_all(self.0.iter().copied(), params)
    }

    fn needs_positive(&self) -> bool {
        false
    }

    fn slack(&self) -> f64 {
        0.0
    }

    fn jumps(&self) -> bool {
        self.0.iter().any(|problem| problem.jumps())
    }

    fn update(
        &mut self,
        _params: M,
        _step_tolerance: f64,
        _step_below: &dyn Fn(f64) -> bool,
    ) -> Result<bool, FastError> {
        Ok(false)
    }
}

/// With `bounds`, parameters which lie on a bound and want to leave stay there while
/// the others move.
pub(super) fn levenberg_marquardt<M: Parameters>(
    objective: &mut impl Objective<M>,
    start: M,
    bounds: Option<&Bounds<M>>,
    options: &LmOptions,
) -> Result<Fit<M>, FastError> {
    let mut params = start;
    if let Some(bounds) = bounds {
        if !bounds.is_valid() {
            return Err(FastError::InvalidOption(
                "each lower bound must be below the upper one",
            ));
        }
        params = bounds.clamp(params);
    }
    let mut current = objective.evaluate(params)?;
    let mut ssr = current.ssr();
    let mut evaluations = 1;
    let mut field_updates = 0;
    let mut damping = 1e-4;
    let mut converged = false;
    // Whether the parameters have changed since the objective did.
    let mut moved = false;
    // Whether the last step was refused.
    let mut refused = false;

    while evaluations < options.max_evaluations {
        let Some(step) = bounded_step(&current, &params, bounds, damping) else {
            break; // The data do not depend on one of the parameters.
        };
        let values = params.values();
        let below = |step: &Vector, tolerance: f64| {
            (step.iter().zip(values.as_ref())).all(|(d, v)| d.abs() <= tolerance * v.abs())
        };
        let step_below = |tolerance: f64| below(&step, tolerance);
        if moved && objective.update(params, options.step_tolerance, &step_below)? {
            current = objective.evaluate(params)?;
            ssr = current.ssr();
            evaluations += 1;
            field_updates += 1;
            moved = false;
            continue;
        }
        // A step which is tiny only because of heavy damping is not
        // convergence. A tiny undamped step is not worth evaluating.
        if step_below(options.step_tolerance) {
            converged = damping < 1e-2
                || (objective.jumps()
                    && bounded_step(&current, &params, bounds, 0.0)
                        .is_some_and(|step| below(&step, JUMP_TOLERANCE)));
            break;
        }
        let positive = objective.needs_positive();
        let Some(trial) = trial_point(&params, step, bounds, positive) else {
            damping = (damping * 10.0).max(1e-8);
            // Every step leaves the admissible parameters.
            if damping > MAX_DAMPING {
                break;
            }
            continue;
        };
        let next = objective.evaluate(trial)?;
        evaluations += 1;
        let next_ssr = next.ssr();
        if next_ssr < ssr * (1.0 + objective.slack()) {
            (params, current, ssr) = (trial, next, next_ssr);
            // In a curved valley, less damping right after a refused step would only
            // have the next one refused as well.
            if !refused {
                damping = (damping * 0.1).max(1e-12);
            }
            refused = false;
            moved = true;
        } else {
            damping = (damping * 4.0).max(1e-8);
            refused = true;
        }
    }
    Ok(Fit {
        params,
        ssr,
        evaluations,
        field_updates,
        converged,
    })
}

const MAX_DAMPING: f64 = 1e20;

/// Where the sum of squares jumps, every step may be refused although the undamped one
/// is not tiny. Below this relative size that still counts as convergence.
const JUMP_TOLERANCE: f64 = 1e-3;

type Vector = [f64; MAX_PARAMS];

/// Parameters after a step, kept physical and inside the bounds. `None` if no part of
/// the step is admissible.
fn trial_point<M: Parameters>(
    params: &M,
    step: Vector,
    bounds: Option<&Bounds<M>>,
    needs_positive: bool,
) -> Option<M> {
    let mut length = 1.0;
    for _ in 0..30 {
        let mut values = params.values();
        for (i, v) in values.as_mut().iter_mut().enumerate() {
            let floor = if M::may_vanish(i) && !needs_positive {
                0.0
            } else {
                0.1 * *v
            };
            *v = (*v + length * step[i]).max(floor);
        }
        let mut trial = params.bent_step(M::from_values(values), bounds);
        if let Some(bounds) = bounds {
            trial = bounds.clamp(trial);
        }
        trial = trial.repaired();
        if let Some(bounds) = bounds {
            trial = bounds.clamp(trial);
        }
        if trial.is_admissible() {
            return Some(trial);
        }
        length *= 0.5;
    }
    None
}

/// Damped step in which no parameter on a bound leaves it.
fn bounded_step<M: Parameters>(
    eval: &Evaluation<M>,
    params: &M,
    bounds: Option<&Bounds<M>>,
    damping: f64,
) -> Option<Vector> {
    let n = M::NAMES.len();
    let normal = NormalEquations::new(eval);
    let mut free = [true; MAX_PARAMS];
    let Some(bounds) = bounds else {
        return normal.step(damping, &free, n);
    };
    let values = params.values();
    let (lower, upper) = (bounds.lower.values(), bounds.upper.values());
    let outward = |i: usize, change: f64| {
        (values[i] <= lower[i] && change < 0.0) || (values[i] >= upper[i] && change > 0.0)
    };
    loop {
        // Those whose own step would leave go one round at a time, as the steps of the
        // others change with them.
        let step = normal.step(damping, &free, n)?;
        let mut leaving = false;
        for i in 0..n {
            if free[i] && outward(i, step[i]) {
                free[i] = false;
                leaving = true;
            }
        }
        if !leaving {
            return Some(step);
        }
        if !free[..n].contains(&true) {
            return Some([0.0; MAX_PARAMS]);
        }
    }
}

/// `J'J` and `J'r`.
struct NormalEquations {
    matrix: [Vector; MAX_PARAMS],
    gradient: Vector,
}

impl NormalEquations {
    fn new<M: Parameters>(eval: &Evaluation<M>) -> Self {
        let mut out = Self {
            matrix: [[0.0; MAX_PARAMS]; MAX_PARAMS],
            gradient: [0.0; MAX_PARAMS],
        };
        for (r, row) in eval.residuals.iter().zip(&eval.jacobian) {
            let row = row.as_ref();
            for (i, a) in row.iter().enumerate() {
                out.gradient[i] += a * r;
                for (m, b) in out.matrix[i].iter_mut().zip(&row[..=i]) {
                    *m += a * b;
                }
            }
        }
        out
    }

    /// Solve `(J'J + damping diag(J'J)) step = -J'r` for the free parameters by
    /// Cholesky factorisation, scaled to a unit diagonal. `None` if it is singular.
    fn step(&self, damping: f64, free: &[bool; MAX_PARAMS], n: usize) -> Option<Vector> {
        let active: Vec<usize> = (0..n).filter(|&i| free[i]).collect();
        let scale = |i: usize| (self.matrix[i][i] * (1.0 + damping)).sqrt();
        let mut factor = [[0.0; MAX_PARAMS]; MAX_PARAMS];
        let mut y = [0.0; MAX_PARAMS];
        for (a, &i) in active.iter().enumerate() {
            for (b, &j) in active[..=a].iter().enumerate() {
                let entry = if a == b {
                    1.0
                } else {
                    self.matrix[i][j] / (scale(i) * scale(j))
                };
                let sum: f64 = (0..b).map(|k| factor[a][k] * factor[b][k]).sum();
                let rest = entry - sum;
                factor[a][b] = if a == b {
                    if rest.is_nan() || rest <= 1e-14 {
                        return None;
                    }
                    rest.sqrt()
                } else {
                    rest / factor[b][b]
                };
            }
            let sum: f64 = (0..a).map(|k| factor[a][k] * y[k]).sum();
            y[a] = (-self.gradient[i] / scale(i) - sum) / factor[a][a];
        }
        let mut step = [0.0; MAX_PARAMS];
        for (a, &i) in active.iter().enumerate().rev() {
            let sum: f64 = (a + 1..active.len()).map(|k| factor[k][a] * y[k]).sum();
            y[a] = (y[a] - sum) / factor[a][a];
            step[i] = y[a] / scale(i);
        }
        Some(step)
    }
}
