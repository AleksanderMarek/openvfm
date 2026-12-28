//! Sensitivity-based virtual fields.
//!
//! For each parameter `i`, the stress sensitivity `S = σ(p) - σ(p with p_i (1 - dX))`
//! shows where and when the data tell something about that parameter. Its total, or
//! its change over each load step (incremental), is projected on a [`VirtualMesh`]
//! at every load step. The result is an admissible virtual field which gives most
//! weight to those points.
//!
//! `dX` is a tuning parameter, not the step of a numerical derivative: it sets how
//! many points near the yield transition are active in the fields. Too small leaves
//! few points, and residuals sensitive to noise; too large blurs the information.
//! Do not replace the finite perturbation by exact derivatives.
//!
//! For large deformation the sensitivity is that of the first Piola-Kirchhoff stress
//! `P = J σ F^-T`, with `J` of each parameter set, and all four components are
//! projected. `P_ij` belongs to `G_ij = du_i/dX_j`, both with the force direction
//! first. (MATLAB computes the transpose `J F^-1 σ` and pairs its 12 component with
//! `du_1/dX_2`, which is not the virtual work; see `docs/agents/records/sensitivity-fields.md`.)
//!
//! # What is held constant
//! The residual of field `i` at step `t` is `alpha_i (IVW_i(t) - F(t) u_i(t))`. The
//! fields, `u` and the scale `alpha` are computed at one parameter set and then
//! held until the next update, so the residuals depend on the parameters through
//! the stress alone. The Jacobian of the optimiser is exact for this frozen
//! problem and omits the change of the fields, which is multiplied by the residual
//! and so vanishes for perfect data. An identification has converged when fields
//! computed at the current parameters ask for no further step. (MATLAB computes
//! `alpha` again at every evaluation of the cost function.)
//!
//! # Speed
//! Fields enter and leave through eight sums per element, load step and map (see
//! [`mesh`](crate::vfs::mesh)). One pass over the points gives three stress
//! histories and their sums; a second writes the weights in the packed layout.

use std::borrow::BorrowMut;
use std::marker::PhantomData;

use rayon::prelude::*;

use super::identify::{Evaluation, Objective, Problem, evaluate_all, levenberg_marquardt};
use super::kernel::{Material, StressTask, exp_small};
use super::layout::{BLOCK, NC, Stored, Turn};
use super::prepare::{Block, BlockMap, FieldSource, NG};
use super::simd::{self, Backend, Simd, SimdTask};
use super::unloading::with_treatment;
use super::{Bounds, FastError, Fit, LinearHardeningParams, LmOptions, Parameters, Unloading};
use crate::models::{Coords, Gradient2D, GradientSeries, VirtualGradient};
use crate::vfs::mesh::{ElementGradient, Location, Moments, Target, VirtualMesh};

/// Blocks handed to a thread at a time.
const BLOCKS_PER_TASK: usize = super::BLOCKS_PER_TASK;

/// Sums per symmetric map: s11, r s11, s22, s s22, s12, s s12, r s12.
const NM: usize = 7;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SensitivityKind {
    /// The sensitivity itself, which stays high once a point has yielded.
    Total,
    /// Its change over each load step, which peaks when a point yields.
    Incremental,
}

#[derive(Clone, Copy, Debug)]
pub struct SensitivityOptions {
    pub kind: SensitivityKind,
    /// Number of virtual elements along x and y.
    pub elements: [usize; 2],
    /// Relative decrease `dX` of each parameter, between 0 and 1. See the module
    /// documentation: this is a tuning parameter.
    pub perturbation: f64,
    /// Residuals of a field are divided by the mean of this fraction of its largest
    /// internal work values over the load steps. 0 takes the largest one only.
    pub scaling_fraction: f64,
}

impl Default for SensitivityOptions {
    /// The settings of the 2020 MATLAB reports, with total sensitivity.
    fn default() -> Self {
        Self {
            kind: SensitivityKind::Total,
            elements: [10, 10],
            perturbation: 0.15,
            scaling_fraction: 0.3,
        }
    }
}

/// When an identification computes its virtual fields again.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum UpdateRule {
    /// After every accepted step.
    EveryIteration,
    /// Once the next step would change every parameter by less than `tolerance`,
    /// relative to their values. Each update then divides `tolerance` by
    /// `tightening`.
    Selective { tolerance: f64, tightening: f64 },
}

impl UpdateRule {
    /// The tolerance of the MATLAB reports. They divide by 3.1, and apply both to the
    /// first-order optimality of the solver instead of the step. With 3.1 each fit
    /// settles between updates, and Yld2000-2D then swings for up to 100 of them.
    pub const SELECTIVE: Self = Self::Selective {
        tolerance: 0.1,
        tightening: 1.5,
    };

    fn is_valid(self) -> bool {
        match self {
            Self::EveryIteration => true,
            Self::Selective {
                tolerance,
                tightening,
            } => tolerance > 0.0 && tightening >= 1.0,
        }
    }
}

/// The points which one block has in one element. Values are zero elsewhere.
struct Part {
    element: usize,
    /// Position of the element in the list of its task.
    slot: usize,
    /// Range of the points in the block.
    start: usize,
    end: usize,
    one: [f64; BLOCK],
    s: [f64; BLOCK],
    r: [f64; BLOCK],
}

/// Points of a run of blocks which are processed together.
struct Task {
    /// Parts of each block, `parts[ends[b - 1]..ends[b]]`.
    parts: Vec<Part>,
    ends: Vec<usize>,
    /// Elements touched by the task.
    elements: Vec<usize>,
}

impl Task {
    fn new(points: &[usize], coords: &Coords, mesh: &VirtualMesh) -> Self {
        let nx = coords.shape().1;
        let mut task = Self {
            parts: Vec::new(),
            ends: Vec::new(),
            elements: Vec::new(),
        };
        for block in points.chunks(BLOCK) {
            let first = task.parts.len();
            for (i, &g) in block.iter().enumerate() {
                let (x, y) = coords.at_point(g / nx, g % nx);
                let Location { element, s, r } = mesh.locate(x, y);
                let known = task.parts[first..]
                    .iter()
                    .position(|p| p.element == element);
                let at = known.map_or(task.parts.len(), |k| first + k);
                if known.is_none() {
                    let slot = task.elements.iter().position(|&e| e == element);
                    let slot = slot.unwrap_or_else(|| {
                        task.elements.push(element);
                        task.elements.len() - 1
                    });
                    task.parts.push(Part {
                        element,
                        slot,
                        start: i,
                        end: i,
                        one: [0.0; BLOCK],
                        s: [0.0; BLOCK],
                        r: [0.0; BLOCK],
                    });
                }
                let part = &mut task.parts[at];
                part.end = i + 1;
                (part.one[i], part.s[i], part.r[i]) = (1.0, s, r);
            }
            task.ends.push(task.parts.len());
        }
        task
    }

    #[inline(always)]
    fn parts_of(&self, block: usize) -> &[Part] {
        let start = if block == 0 { 0 } else { self.ends[block - 1] };
        &self.parts[start..self.ends[block]]
    }
}

/// Sums over the points of each element which the projection and the scale need.
///
/// `out` is `[slot][time][map]`. The maps are the stress times area, then the total
/// sensitivity to each parameter: Cauchy stress for small strain, and first
/// Piola-Kirchhoff stress for large deformation.
///
/// `NSTRESS` is one more than the number of parameters: the stress at the current
/// ones, and with each of them perturbed. All treat elastic unloading in the same way.
struct MomentTask<'a, M, const NSTRESS: usize, const TREAT: bool> {
    materials: [M; NSTRESS],
    ntime: usize,
    unloading: Unloading,
    turn: Option<Turn>,
    task: &'a Task,
    strain: &'a [Stored],
    area: &'a [f64],
    /// As in [`Mapping`](super::prepare::Mapping): empty for small strain.
    stretch: &'a [Stored],
    /// `ln J` per unit of `s11 + s22`; used for large deformation only.
    volume_rate: f64,
    out: &'a mut [[Moments; NSTRESS]],
}

impl<M: Material, const NSTRESS: usize, const TREAT: bool> SimdTask
    for MomentTask<'_, M, NSTRESS, TREAT>
{
    #[inline(always)]
    unsafe fn run<S: Simd>(self) {
        let step_len = NC * BLOCK;
        let block_len = self.ntime * step_len;
        let mut stress = vec![0.0; NSTRESS * block_len];
        let large = !self.stretch.is_empty();
        let mut maps = [[[0.0; BLOCK]; NG]; NSTRESS];
        let blocks = self.strain.chunks_exact(block_len);
        for (b, (strain, area)) in blocks.zip(self.area.as_chunks::<BLOCK>().0).enumerate() {
            for (material, out) in self
                .materials
                .into_iter()
                .zip(stress.chunks_exact_mut(block_len))
            {
                let task = StressTask::<_, TREAT> {
                    material,
                    ntime: self.ntime,
                    unloading: self.unloading,
                    turn: self.turn,
                    strain,
                    out,
                };
                // SAFETY: as for this function.
                unsafe { task.run::<S>() };
            }
            for t in 0..self.ntime {
                if large {
                    let at = (b * self.ntime + t) * NG * BLOCK;
                    let stretch = &self.stretch[at..][..NG * BLOCK];
                    let stress = &stress[t * step_len..];
                    // SAFETY: as for this function.
                    unsafe {
                        piola_maps::<S, NSTRESS>(
                            stress,
                            block_len,
                            stretch,
                            area,
                            self.volume_rate,
                            &mut maps,
                        )
                    };
                    for part in self.task.parts_of(b) {
                        // SAFETY: as for this function.
                        let sums = unsafe { part.moments::<S, NSTRESS>(&maps) };
                        add(&mut self.out[part.slot * self.ntime + t], &sums);
                    }
                    continue;
                }
                for part in self.task.parts_of(b) {
                    let mut sums = [[S::splat(0.0); NM]; NSTRESS];
                    for g in part.start / S::LANES..part.end.div_ceil(S::LANES) {
                        let at = g * S::LANES;
                        // SAFETY: at + LANES <= BLOCK, `stress` holds NSTRESS
                        // histories of `block_len`, and the others BLOCK values.
                        unsafe {
                            let load = |p: &[f64]| S::load(p.as_ptr().add(at));
                            let (one, s, r) = (load(&part.one), load(&part.s), load(&part.r));
                            let area = load(area);
                            let stress_at = |k: usize| -> [S; NC] {
                                let p = stress.as_ptr().add(k * block_len + t * step_len + at);
                                [S::load(p), S::load(p.add(BLOCK)), S::load(p.add(2 * BLOCK))]
                            };
                            let reference = stress_at(0);
                            for (k, sums) in sums.iter_mut().enumerate() {
                                let [s11, s22, s12] = if k == 0 {
                                    reference.map(|v| v * area)
                                } else {
                                    let varied = stress_at(k);
                                    std::array::from_fn(|c| reference[c] - varied[c])
                                };
                                let terms = [
                                    (s11, one),
                                    (s11, r),
                                    (s22, one),
                                    (s22, s),
                                    (s12, one),
                                    (s12, s),
                                    (s12, r),
                                ];
                                for (sum, (a, b)) in sums.iter_mut().zip(terms) {
                                    *sum = a.mul_add(b, *sum);
                                }
                            }
                        }
                    }
                    let mut moments = [Moments::default(); NSTRESS];
                    for (moments, sums) in moments.iter_mut().zip(&sums) {
                        let mut totals = [0.0; NM];
                        for (total, sum) in totals.iter_mut().zip(sums) {
                            *total = sum.sum();
                        }
                        *moments = symmetric(totals);
                    }
                    add(&mut self.out[part.slot * self.ntime + t], &moments);
                }
            }
        }
    }
}

#[inline(always)]
fn add<const N: usize>(total: &mut [Moments; N], sums: &[Moments; N]) {
    for (a, b) in total.as_flattened_mut().iter_mut().zip(sums.as_flattened()) {
        a[0] += b[0];
        a[1] += b[1];
    }
}

// No closures below: given to `array::map` and the like, they are compiled without
// the instruction set enabled by `dispatch`, and an update takes 5 times as long.

/// First Piola-Kirchhoff stress times area, and its sensitivities, at the points of
/// one block. `stress` starts at the load step; the histories are `block_len` apart.
///
/// # Safety
/// As for [`SimdTask::run`].
#[inline(always)]
unsafe fn piola_maps<S: Simd, const N: usize>(
    stress: &[f64],
    block_len: usize,
    stretch: &[Stored],
    area: &[f64],
    volume_rate: f64,
    maps: &mut [Block<NG>; N],
) {
    let map = BlockMap::new(stretch, &[1.0; BLOCK]);
    let volume_rate = S::splat(volume_rate);
    let area = &area[..BLOCK];
    for at in (0..BLOCK).step_by(S::LANES) {
        let mut reference = [S::splat(0.0); NG];
        for (k, out) in maps.iter_mut().enumerate() {
            let stress = &stress[k * block_len..][..NC * BLOCK];
            // SAFETY: at + LANES <= BLOCK, and the slices were cut to the sizes used.
            unsafe {
                let p = stress.as_ptr().add(at);
                let s11 = S::load(p);
                let s22 = S::load(p.add(BLOCK));
                let s12 = S::load(p.add(2 * BLOCK));
                let volume = exp_small(volume_rate * (s11 + s22));
                let piola = map.first_piola([s11 * volume, s22 * volume, s12 * volume], at);
                let area = S::load(area.as_ptr().add(at));
                for c in 0..NG {
                    let value = if k == 0 {
                        piola[c] * area
                    } else {
                        reference[c] - piola[c]
                    };
                    value.store(out[c].as_mut_ptr().add(at));
                }
                if k == 0 {
                    reference = piola;
                }
            }
        }
    }
}

impl Part {
    /// Moments of some maps `[T11, T12, T21, T22]` over the points of the part.
    ///
    /// # Safety
    /// As for [`SimdTask::run`].
    #[inline(always)]
    unsafe fn moments<S: Simd, const N: usize>(&self, maps: &[Block<NG>; N]) -> [Moments; N] {
        let mut sums = [[[S::splat(0.0); 2]; NG]; N];
        for g in self.start / S::LANES..self.end.div_ceil(S::LANES) {
            let at = g * S::LANES;
            // SAFETY: at + LANES <= BLOCK, the size of every array.
            unsafe {
                let one = S::load(self.one.as_ptr().add(at));
                let s = S::load(self.s.as_ptr().add(at));
                let r = S::load(self.r.as_ptr().add(at));
                let locals = [r, s, r, s];
                for (sums, map) in sums.iter_mut().zip(maps) {
                    for c in 0..NG {
                        let v = S::load(map[c].as_ptr().add(at));
                        sums[c][0] = v.mul_add(one, sums[c][0]);
                        sums[c][1] = v.mul_add(locals[c], sums[c][1]);
                    }
                }
            }
        }
        let mut out = [Moments::default(); N];
        for (out, sums) in out.as_flattened_mut().iter_mut().zip(sums.as_flattened()) {
            *out = [sums[0].sum(), sums[1].sum()];
        }
        out
    }
}

/// `[T11, T12, T21, T22]` of a symmetric map, from the sums of [`MomentTask`].
fn symmetric(m: [f64; NM]) -> Moments {
    let [s11, s11_r, s22, s22_s, s12, s12_s, s12_r] = m;
    [[s11, s11_r], [s12, s12_s], [s12, s12_r], [s22, s22_s]]
}

/// Gradients of the virtual fields from their coefficients in each element.
struct MeshFields<'a> {
    tasks: &'a [Task],
    /// `[time][element][field]`
    gradients: &'a [ElementGradient],
    nelements: usize,
    nfields: usize,
}

impl FieldSource for MeshFields<'_> {
    fn count(&self) -> usize {
        self.nfields
    }

    fn is_constant(&self) -> bool {
        false
    }

    #[inline(always)]
    fn gradient(&self, field: usize, t: usize, block: usize, _points: &[usize]) -> Block<NG> {
        let mut out = [[0.0; BLOCK]; NG];
        let per_step = self.nelements * self.nfields;
        let gradients = &self.gradients[t * per_step..][..per_step];
        for part in self.tasks[block / BLOCKS_PER_TASK].parts_of(block % BLOCKS_PER_TASK) {
            let c = &gradients[part.element * self.nfields + field];
            // One component at a time, which the compiler vectorises.
            let locals = [&part.r, &part.s, &part.r, &part.s];
            for ((out, c), local) in out.iter_mut().zip(c).zip(locals) {
                for ((out, one), local) in out.iter_mut().zip(&part.one).zip(local) {
                    *out += c[0] * one + c[1] * local;
                }
            }
        }
        out
    }
}

/// Generator of sensitivity-based virtual fields for one [`Problem`], one field for
/// each parameter in the order of [`Parameters::NAMES`], and the last fields it made.
///
/// The mesh projection is factorised once, here.
pub struct SensitivityFields<M = LinearHardeningParams> {
    options: SensitivityOptions,
    mesh: VirtualMesh,
    tasks: Vec<Task>,
    npoints: usize,
    ntime: usize,
    large_deformation: bool,
    /// `[field][time][degree of freedom]`, not scaled.
    displacements: Vec<f64>,
    scales: Vec<f64>,
    parameters: PhantomData<M>,
}

impl SensitivityFields {
    /// Fields for von Mises with linear hardening, one each for Y0 and H.
    pub fn new(
        problem: &Problem,
        coords: &Coords,
        options: SensitivityOptions,
    ) -> Result<Self, FastError> {
        Self::for_model(problem, coords, options)
    }

    /// The last fields on the grid, before scaling, for inspection and plots.
    /// Points without coordinates are NaN.
    pub fn to_gradients(&self, coords: &Coords) -> [VirtualGradient; 2] {
        std::array::from_fn(|field| self.to_gradient(field, coords))
    }

    /// Factor on the residuals of each field.
    pub fn scales(&self) -> [f64; 2] {
        [self.scales[0], self.scales[1]]
    }
}

impl<M: Parameters> SensitivityFields<M> {
    const NP: usize = M::NAMES.len();

    /// Fields for any material: `SensitivityFields::<HillParams<_>>::for_model(...)`.
    pub fn for_model(
        problem: &Problem,
        coords: &Coords,
        options: SensitivityOptions,
    ) -> Result<Self, FastError> {
        let SensitivityOptions {
            perturbation,
            scaling_fraction,
            ..
        } = options;
        if !(perturbation > 0.0 && perturbation < 1.0) {
            return Err(FastError::InvalidOption(
                "perturbation must be between 0 and 1",
            ));
        }
        if !(0.0..=1.0).contains(&scaling_fraction) {
            return Err(FastError::InvalidOption(
                "scaling fraction must be from 0 to 1",
            ));
        }
        let strain = problem.strain();
        if coords.shape() != strain.shape || coords.y.dim() != strain.shape {
            return Err(FastError::Shape("coordinates and strain differ"));
        }
        let points = &strain.grid_index;
        let nx = strain.shape.1;
        let finite = |&g: &usize| {
            let (x, y) = coords.at_point(g / nx, g % nx);
            x.is_finite() && y.is_finite()
        };
        if !points.iter().all(finite) {
            return Err(FastError::NonFinite("coordinates"));
        }
        let target = if problem.is_large_deformation() {
            Target::Gradient
        } else {
            Target::Strain
        };
        let mesh =
            VirtualMesh::new(coords, points, options.elements, target).map_err(FastError::Mesh)?;
        let tasks = points
            .chunks(BLOCKS_PER_TASK * BLOCK)
            .map(|points| Task::new(points, coords, &mesh))
            .collect();
        Ok(Self {
            options,
            displacements: vec![0.0; Self::NP * strain.ntime * mesh.ndofs()],
            mesh,
            tasks,
            npoints: points.len(),
            ntime: strain.ntime,
            large_deformation: problem.is_large_deformation(),
            scales: vec![1.0; Self::NP],
            parameters: PhantomData,
        })
    }

    pub fn options(&self) -> &SensitivityOptions {
        &self.options
    }

    pub fn mesh(&self) -> &VirtualMesh {
        &self.mesh
    }

    /// Factor on the residuals of one field.
    pub fn scale(&self, field: usize) -> f64 {
        self.scales[field]
    }

    /// Virtual displacements of the mesh nodes (see [`VirtualMesh::node`]), before
    /// scaling. Each field belongs to the parameter with the same index.
    pub fn displacements(&self, field: usize, step: usize) -> &[f64] {
        assert!(field < Self::NP && step < self.ntime);
        let n = self.mesh.ndofs();
        &self.displacements[(field * self.ntime + step) * n..][..n]
    }

    /// One of the last fields on the grid, before scaling, for inspection and plots.
    /// Points without coordinates are NaN.
    pub fn to_gradient(&self, field: usize, coords: &Coords) -> VirtualGradient {
        let (ny, nx) = coords.shape();
        let mut displacement = Vec::with_capacity(self.ntime);
        let time_steps = (0..self.ntime)
            .map(|t| {
                let u = self.displacements(field, t);
                displacement.push(self.mesh.edge_displacement(u));
                let mut step = Gradient2D::uniform(ny, nx, [f64::NAN; 4]);
                for (i, j) in (0..ny).flat_map(|i| (0..nx).map(move |j| (i, j))) {
                    let (x, y) = coords.at_point(i, j);
                    if x.is_finite() && y.is_finite() {
                        let Location { element, s, r } = self.mesh.locate(x, y);
                        let c = self.mesh.gradient(u, element);
                        let local = [r, s, r, s];
                        step.set_point(i, j, std::array::from_fn(|k| c[k][0] + c[k][1] * local[k]));
                    }
                }
                step
            })
            .collect();
        VirtualGradient {
            gradient: GradientSeries {
                time_steps,
                shape: (ny, nx),
            },
            displacement,
        }
    }

    /// Stress and total sensitivity as moments, `[map][time][element]`.
    fn moments(&self, problem: &Problem, params: M) -> Result<Vec<Moments>, FastError> {
        match Self::NP {
            2 => self.moments_of::<3>(problem, params),
            3 => self.moments_of::<4>(problem, params),
            5 => self.moments_of::<6>(problem, params),
            6 => self.moments_of::<7>(problem, params),
            8 => self.moments_of::<9>(problem, params),
            9 => self.moments_of::<10>(problem, params),
            10 => self.moments_of::<11>(problem, params),
            11 => self.moments_of::<12>(problem, params),
            _ => unreachable!("no material has this number of parameters"),
        }
    }

    fn moments_of<const NSTRESS: usize>(
        &self,
        problem: &Problem,
        params: M,
    ) -> Result<Vec<Moments>, FastError> {
        let reference = params.material(problem.elasticity)?;
        let mut materials = [reference; NSTRESS];
        for (i, material) in materials[1..].iter_mut().enumerate() {
            *material =
                perturbed(params, i, self.options.perturbation)?.material(problem.elasticity)?;
        }
        // `ln J` per unit of `s11 + s22`, which is `2 a`.
        let volume_rate = if problem.volume_change {
            0.5 * reference.volume_rate()
        } else {
            0.0
        };
        let turn = problem.strain.turn();
        let (strain, area) = (&problem.strain.data, problem.mapping.area());
        let stretch = problem.mapping.stretch();
        let ntime = self.ntime;
        let stretch_len = BLOCKS_PER_TASK * ntime * NG * BLOCK;
        let backend = Backend::detect();
        // Partial sums are added in task order, whatever the number of threads.
        let partial: Vec<Vec<[Moments; NSTRESS]>> = self
            .tasks
            .par_iter()
            .zip(strain.par_chunks(BLOCKS_PER_TASK * ntime * NC * BLOCK))
            .zip(area.par_chunks(BLOCKS_PER_TASK * BLOCK))
            .enumerate()
            .map(|(i, ((task, strain), area))| {
                let mut out = vec![[Moments::default(); NSTRESS]; task.elements.len() * ntime];
                with_treatment!(problem.unloading, TREAT => simd::dispatch(
                    backend,
                    MomentTask::<_, NSTRESS, TREAT> {
                        materials,
                        ntime,
                        unloading: problem.unloading,
                        turn,
                        task,
                        strain,
                        area,
                        // None at all for small strain.
                        stretch: stretch.chunks(stretch_len).nth(i).unwrap_or(&[]),
                        volume_rate,
                        out: &mut out,
                    },
                ));
                out
            })
            .collect();
        let ne = self.mesh.nelements();
        let mut total = vec![Moments::default(); NSTRESS * ntime * ne];
        for (task, part) in self.tasks.iter().zip(&partial) {
            for (&element, part) in task.elements.iter().zip(part.chunks_exact(ntime)) {
                for (t, maps) in part.iter().enumerate() {
                    for (k, sums) in maps.iter().enumerate() {
                        let total = &mut total[(k * ntime + t) * ne + element];
                        for (a, b) in total.iter_mut().flatten().zip(sums.iter().flatten()) {
                            *a += b;
                        }
                    }
                }
            }
        }
        Ok(total)
    }
}

/// `params` with parameter `i` lower by the fraction `size`.
///
/// Hill48 parameters close to the limit of convexity can leave it that way. Then the
/// parameter goes up instead, or if that fails too by half as much, and so on. The sign
/// and size of the change drop out of the scaled residuals.
fn perturbed<M: Parameters>(params: M, i: usize, size: f64) -> Result<M, FastError> {
    let value = params.values()[i];
    if value == 0.0 {
        return Err(FastError::InvalidOption(
            "a parameter which is zero has no relative perturbation, so no sensitivity",
        ));
    }
    let with = |change: f64| {
        let mut values = params.values();
        values[i] = (1.0 + change) * value;
        M::from_values(values)
    };
    (0..10)
        .flat_map(|halvings| {
            let size = size * 0.5_f64.powi(halvings);
            [-size, size]
        })
        .map(with)
        .find(M::is_admissible)
        .ok_or(FastError::NotConvex)
}

/// Differences between consecutive load steps, in place; the first becomes zero.
fn to_increments(maps: &mut [Moments], nelements: usize) {
    let ntime = maps.len() / nelements;
    for t in (1..ntime).rev() {
        let (before, now) = maps.split_at_mut(t * nelements);
        let before = &before[(t - 1) * nelements..];
        for (now, before) in now[..nelements].iter_mut().zip(before) {
            for (a, b) in now.iter_mut().flatten().zip(before.iter().flatten()) {
                *a -= b;
            }
        }
    }
    maps[..nelements].fill(Moments::default());
}

/// `1 / mean` of the given fraction of the largest values, at least one; 1 if they
/// are all zero.
fn scale(work: &[f64], fraction: f64) -> f64 {
    let mut sizes: Vec<f64> = work.iter().map(|w| w.abs()).collect();
    sizes.sort_by(|a, b| b.total_cmp(a));
    let count = ((fraction * sizes.len() as f64).floor() as usize).max(1);
    let mean = sizes[..count].iter().sum::<f64>() / count as f64;
    if mean > 0.0 { 1.0 / mean } else { 1.0 }
}

impl Problem {
    /// Replace the virtual fields with sensitivity-based ones at `params`.
    ///
    /// Residuals are scaled, hence dimensionless, from here on, with the scale also
    /// taken at `params`.
    pub fn update_sensitivity_fields<M: Parameters>(
        &mut self,
        fields: &mut SensitivityFields<M>,
        params: M,
    ) -> Result<(), FastError> {
        let np = M::NAMES.len();
        let ntime = fields.ntime;
        if fields.npoints != self.strain.len()
            || ntime != self.strain.ntime
            || fields.large_deformation != self.is_large_deformation()
        {
            return Err(FastError::Shape(
                "sensitivity fields belong to another problem",
            ));
        }
        let mesh = &fields.mesh;
        let (ne, ndofs) = (mesh.nelements(), mesh.ndofs());
        let mut moments = fields.moments(self, params)?;
        let (stress, sensitivity) = moments.split_at_mut(ntime * ne);
        if fields.options.kind == SensitivityKind::Incremental {
            for maps in sensitivity.chunks_exact_mut(ntime * ne) {
                to_increments(maps, ne);
            }
        }
        let displacements = mesh.project(sensitivity);

        let mut gradients = vec![ElementGradient::default(); ntime * ne * np];
        let mut external = vec![0.0; ntime * np];
        let mut scales = vec![1.0; np];
        for (field, u) in displacements.chunks_exact(ntime * ndofs).enumerate() {
            let mut work = vec![0.0; ntime];
            for (t, u) in u.chunks_exact(ndofs).enumerate() {
                for e in 0..ne {
                    let gradient = mesh.gradient(u, e);
                    gradients[(t * ne + e) * np + field] = gradient;
                    for (g, m) in gradient
                        .iter()
                        .flatten()
                        .zip(stress[t * ne + e].iter().flatten())
                    {
                        work[t] += g * m;
                    }
                }
                external[t * np + field] = self.force[t] * mesh.edge_displacement(u);
            }
            scales[field] = scale(&work, fields.options.scaling_fraction);
        }
        for gradients in gradients.chunks_exact_mut(np) {
            for (gradient, scale) in gradients.iter_mut().zip(&scales) {
                for v in gradient.iter_mut().flatten() {
                    *v *= scale;
                }
            }
        }
        for step in external.chunks_exact_mut(np) {
            for (v, scale) in step.iter_mut().zip(&scales) {
                *v *= scale;
            }
        }
        let source = MeshFields {
            tasks: &fields.tasks,
            gradients: &gradients,
            nelements: ne,
            nfields: np,
        };
        self.replace_fields(&source, external)?;
        fields.displacements = displacements;
        fields.scales = scales;
        Ok(())
    }

    /// Identify the parameters with sensitivity-based virtual fields, computed at
    /// `start` and again as `rule` says. The fields of the last update stay in use
    /// afterwards.
    ///
    /// The sum of squared residuals refers to those fields, so it only compares with
    /// that of other fits with some care.
    pub fn identify_with_sensitivity<M: Parameters>(
        &mut self,
        fields: &mut SensitivityFields<M>,
        start: M,
        options: &LmOptions,
        rule: UpdateRule,
    ) -> Result<Fit<M>, FastError> {
        Updating::new(vec![(self, fields)], rule)?.identify(start, None, options)
    }
}

/// Identify one set of parameters from several tests, each with sensitivity-based
/// virtual fields of its own, see [`Problem::identify_with_sensitivity`]. The fields of
/// all tests are updated together. The problems can be borrowed, as `&mut Problem`.
pub fn identify_tests_with_sensitivity<M: Parameters>(
    tests: &mut [(impl BorrowMut<Problem>, SensitivityFields<M>)],
    start: M,
    bounds: Option<&Bounds<M>>,
    options: &LmOptions,
    rule: UpdateRule,
) -> Result<Fit<M>, FastError> {
    let tests = (tests.iter_mut()).map(|(problem, fields)| (problem.borrow_mut(), fields));
    Updating::new(tests.collect(), rule)?.identify(start, bounds, options)
}

/// The frozen problems, and how to update them.
struct Updating<'a, M> {
    tests: Vec<(&'a mut Problem, &'a mut SensitivityFields<M>)>,
    rule: UpdateRule,
}

impl<'a, M: Parameters> Updating<'a, M> {
    fn new(
        tests: Vec<(&'a mut Problem, &'a mut SensitivityFields<M>)>,
        rule: UpdateRule,
    ) -> Result<Self, FastError> {
        if !rule.is_valid() {
            return Err(FastError::InvalidOption(
                "selective updating needs a tolerance above 0 and tightening of at least 1",
            ));
        }
        Ok(Self { tests, rule })
    }

    fn update_fields(&mut self, params: M) -> Result<(), FastError> {
        self.tests
            .iter_mut()
            .try_for_each(|(problem, fields)| problem.update_sensitivity_fields(fields, params))
    }

    fn identify(
        mut self,
        start: M,
        bounds: Option<&Bounds<M>>,
        options: &LmOptions,
    ) -> Result<Fit<M>, FastError> {
        // Where the iteration begins.
        let start = bounds.map_or(start, |bounds| bounds.clamp(start));
        self.update_fields(start)?;
        levenberg_marquardt(&mut self, start, bounds, options)
    }
}

impl<M: Parameters> Objective<M> for Updating<'_, M> {
    fn evaluate(&self, params: M) -> Result<Evaluation<M>, FastError> {
        evaluate_all(self.tests.iter().map(|(problem, _)| &**problem), params)
    }

    /// Without hardening the perturbation of H, and so its field, would vanish.
    fn needs_positive(&self) -> bool {
        true
    }

    /// With noise, the fields go on asking for steps of about 1e-6 when the sum of
    /// squares is already flat to 1e-9: points which start or stop yielding give it
    /// small kinks. Refusing those steps would only build up damping.
    fn slack(&self) -> f64 {
        1e-8
    }

    fn jumps(&self) -> bool {
        self.tests.iter().any(|(problem, _)| problem.jumps())
    }

    fn update(
        &mut self,
        params: M,
        step_tolerance: f64,
        step_below: &dyn Fn(f64) -> bool,
    ) -> Result<bool, FastError> {
        if let UpdateRule::Selective {
            tolerance,
            tightening,
        } = &mut self.rule
        {
            // Never below the final tolerance, or the last update would be missed.
            if !step_below(tolerance.max(step_tolerance)) {
                return Ok(false);
            }
            *tolerance /= *tightening;
        }
        self.update_fields(params)?;
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scale_uses_the_largest_values() {
        let work = [1.0, -4.0, 2.0, 0.0, 3.0, 0.5, -6.0, 0.0, 0.0, 0.0];
        assert_eq!(scale(&work, 0.3), 3.0 / 13.0);
        assert_eq!(scale(&work, 0.0), 1.0 / 6.0);
        assert_eq!(scale(&[0.0; 4], 0.3), 1.0);
    }

    #[test]
    fn increments_start_from_zero() {
        let mut maps: Vec<Moments> = [1.0, 5.0, 4.0, 7.0, 10.0, 7.5]
            .map(|v| [[v; 2]; 4])
            .to_vec();
        to_increments(&mut maps, 2);
        assert_eq!(
            maps.iter().map(|m| m[2][1]).collect::<Vec<_>>(),
            [0.0, 0.0, 3.0, 2.0, 6.0, 0.5]
        );
    }
}
