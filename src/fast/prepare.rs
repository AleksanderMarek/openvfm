//! From measured grids to the packed layout, in parallel.
//!
//! This is where the formulation is chosen. Small strain and large deformation
//! both end as strain increments and virtual-field weights in the packed layout,
//! so the kernel does not know the difference (see [`crate::reference::kinematics`] for the
//! theory, and for a plain version of the same mapping).
//!
//! # Large deformation without rotations
//! A 2x2 matrix `M` is held as two vectors,
//!
//! ```text
//! P = (M11 + M22, M21 - M12),   Q = (M11 - M22, M21 + M12)
//! ```
//!
//! which act as complex numbers: `2 M z = P z + Q conj(z)`. For the deformation
//! gradient, `v = Q conj(P) / |P|²` holds the deviatoric stretch in the material
//! frame, and `|v|` is `tanh` of half the difference of the principal logarithmic
//! strains. Hence `ln U` and `W = sym(R^T G F^-1 R)` need a few products and two
//! divisions each, and no square root, angle or special case.

use ndarray::Array2;
use rayon::prelude::*;

use super::kernel::SQRT_3;
use super::layout::{BLOCK, NC, PackedStrain, PackedVirtualFields, Stored, Turn};
use super::simd::{self, Backend, Simd, SimdTask};
use super::{BLOCKS_PER_TASK, FastError};
use crate::models::{GradientSeries, TimeSeries, VirtualField, VirtualGradient};
use crate::reference::kinematics::Polar;

/// Number of components of a gradient.
pub(super) const NG: usize = 4;

const INV_SQRT_3: f64 = 1.0 / SQRT_3;

/// One value per point of a block, for each of `N` components.
pub(super) type Block<const N: usize> = [[f64; BLOCK]; N];

/// The component grids of each time step, as row-major slices.
type Grids<'a, const N: usize> = Vec<[&'a [f64]; N]>;

fn grids<'a, const N: usize>(
    steps: impl Iterator<Item = [&'a Array2<f64>; N]>,
    shape: (usize, usize),
) -> Result<Grids<'a, N>, FastError> {
    steps
        .map(|components| {
            let mut out: [&[f64]; N] = [&[]; N];
            for (out, grid) in out.iter_mut().zip(components) {
                if grid.dim() != shape {
                    return Err(FastError::Shape("grids differ in shape"));
                }
                *out = grid
                    .as_slice()
                    .ok_or(FastError::Shape("grids must be in row-major order"))?;
            }
            Ok(out)
        })
        .collect()
}

fn strain_grids(series: &TimeSeries) -> Result<Grids<'_, NC>, FastError> {
    let steps = series.time_steps.iter();
    grids(steps.map(|s| [&s.c11, &s.c22, &s.c12]), series.shape)
}

/// Grid index of the points which are finite in every component and step.
fn valid_points<const N: usize>(grids: &Grids<'_, N>, npoints: usize) -> Vec<usize> {
    const CHUNK: usize = 1024;
    let mut valid = vec![true; npoints];
    valid
        .par_chunks_mut(CHUNK)
        .enumerate()
        .for_each(|(i, valid)| {
            let start = i * CHUNK;
            for grid in grids.iter().flatten() {
                let values = &grid[start..start + valid.len()];
                for (ok, v) in valid.iter_mut().zip(values) {
                    *ok &= v.is_finite();
                }
            }
        });
    (0..npoints).filter(|&i| valid[i]).collect()
}

/// Values of up to `BLOCK` points; the rest are zero.
#[inline(always)]
fn gather<const N: usize>(grids: &[&[f64]; N], points: &[usize]) -> Block<N> {
    let mut out = [[0.0; BLOCK]; N];
    for (out, grid) in out.iter_mut().zip(grids) {
        for (v, &g) in out.iter_mut().zip(points) {
            *v = grid[g];
        }
    }
    out
}

/// Measured motion, as read by [`PackStrain`].
#[derive(Clone, Copy)]
enum Motion<'a> {
    Increments(&'a [[&'a [f64]; NC]]),
    Strain(&'a [[&'a [f64]; NC]]),
    Deformation(&'a [[&'a [f64]; NG]]),
}

/// Packs the strain increments of a run of whole blocks.
struct PackStrain<'a> {
    motion: Motion<'a>,
    points: &'a [usize],
    ntime: usize,
    out: &'a mut [Stored],
    /// `P` and `Q` of the deformation gradient, for large deformation only.
    stretch: &'a mut [Stored],
    failed: &'a mut bool,
}

impl SimdTask for PackStrain<'_> {
    #[inline(always)]
    unsafe fn run<S: Simd>(self) {
        // Plain loops: the compiler vectorises them for the instruction set
        // enabled by `dispatch`, so `S` is not needed.
        let nblocks = self.points.len().div_ceil(BLOCK);
        let mut previous = vec![[[0.0; BLOCK]; NC]; nblocks];
        for t in 0..self.ntime {
            for (b, points) in self.points.chunks(BLOCK).enumerate() {
                let at = b * self.ntime + t;
                let out = &mut self.out[at * NC * BLOCK..][..NC * BLOCK];
                let previous = &mut previous[b];
                match self.motion {
                    Motion::Increments(steps) => {
                        store(&combine(&gather(&steps[t], points)), out);
                    }
                    Motion::Strain(steps) => {
                        let now = gather(&steps[t], points);
                        store(&combine(&difference(&now, previous)), out);
                        *previous = now;
                    }
                    Motion::Deformation(steps) => {
                        let mut f = gather(&steps[t], points);
                        // Padding is undeformed.
                        f[0][points.len()..].fill(1.0);
                        f[3][points.len()..].fill(1.0);
                        let (now, stretch) = log_stretch(&f, self.failed);
                        store(&difference(&now, previous), out);
                        *previous = now;
                        store(&stretch, &mut self.stretch[at * NG * BLOCK..][..NG * BLOCK]);
                    }
                }
            }
        }
    }
}

#[inline(always)]
fn store<const N: usize>(block: &Block<N>, out: &mut [Stored]) {
    for (out, values) in out.as_chunks_mut::<BLOCK>().0.iter_mut().zip(block) {
        for (o, v) in out.iter_mut().zip(values) {
            *o = *v as Stored;
        }
    }
}

#[inline(always)]
fn difference(now: &Block<NC>, previous: &Block<NC>) -> Block<NC> {
    let mut out = *now;
    for (out, previous) in out.iter_mut().zip(previous) {
        for (o, p) in out.iter_mut().zip(previous) {
            *o -= p;
        }
    }
    out
}

/// `(e11, e22, e12)` to the stored basis `(e11 + e22, e22 - e11, 2 e12)`.
#[inline(always)]
fn combine(e: &Block<NC>) -> Block<NC> {
    let mut out = [[0.0; BLOCK]; NC];
    for i in 0..BLOCK {
        out[0][i] = e[0][i] + e[1][i];
        out[1][i] = e[1][i] - e[0][i];
        out[2][i] = 2.0 * e[2][i];
    }
    out
}

/// Largest `z²` for which [`atanh_ratio`] is accurate to rounding: principal
/// stretches 1.5 apart in ratio, or an area ratio of 1.5.
const SERIES_LIMIT: f64 = 0.04;

/// `1/21, 1/19, ..., 1/3, 1`
const ATANH_SERIES: [f64; 11] = {
    let mut series = [1.0; 11];
    let mut i = 0;
    while i < 11 {
        series[i] = 1.0 / (21 - 2 * i) as f64;
        i += 1;
    }
    series
};

/// `atanh(z) / z` from `z²`, below [`SERIES_LIMIT`].
#[inline(always)]
fn atanh_ratio(z2: f64) -> f64 {
    let mut sum = 0.0;
    for c in ATANH_SERIES {
        sum = sum * z2 + c;
    }
    sum
}

/// `ln U` in the stored basis, and `(P, Q)` of `F`.
#[inline(always)]
fn log_stretch(f: &Block<NG>, failed: &mut bool) -> (Block<NC>, Block<NG>) {
    let mut log = [[0.0; BLOCK]; NC];
    let mut stretch = [[0.0; BLOCK]; NG];
    let mut in_range = 0_usize;
    for i in 0..BLOCK {
        let (f11, f12, f21, f22) = (f[0][i], f[1][i], f[2][i], f[3][i]);
        let (p1, p2, q1, q2) = (f11 + f22, f21 - f12, f11 - f22, f21 + f12);
        let inv_p2 = 1.0 / (p1 * p1 + p2 * p2);
        let z2 = (q1 * q1 + q2 * q2) * inv_p2;
        // ln det F = 2 atanh(w), with det F - 1 free of cancellation.
        let (h11, h22) = (f11 - 1.0, f22 - 1.0);
        let x = h11 + h22 + h11 * h22 - f12 * f21;
        let w = x / (2.0 + x);
        let dev = 2.0 * atanh_ratio(z2) * inv_p2;
        log[0][i] = 2.0 * w * atanh_ratio(w * w);
        log[1][i] = -dev * (q1 * p1 + q2 * p2);
        log[2][i] = dev * (q2 * p1 - q1 * p2);
        stretch[0][i] = p1;
        stretch[1][i] = p2;
        stretch[2][i] = q1;
        stretch[3][i] = q2;
        in_range += usize::from((z2 <= SERIES_LIMIT) & (w * w <= SERIES_LIMIT));
    }
    // Also taken when det F <= 0, which gives |w| >= 1, and for NaN.
    if in_range < BLOCK {
        *failed |= !log_stretch_exact(f, &mut log);
    }
    (log, stretch)
}

/// `ln U` for stretches of any size. False if `det F <= 0` somewhere.
#[cold]
#[inline(never)]
fn log_stretch_exact(f: &Block<NG>, log: &mut Block<NC>) -> bool {
    (0..BLOCK).all(|i| {
        let polar = Polar::new([f[0][i], f[1][i], f[2][i], f[3][i]]);
        polar.is_some_and(|polar| {
            let (e11, e22, e12) = polar.log_stretch;
            log[0][i] = e11 + e22;
            log[1][i] = e22 - e11;
            log[2][i] = 2.0 * e12;
            true
        })
    })
}

/// What maps virtual displacement gradients to weights: fixed for a data set, so
/// virtual fields can be replaced without preparing the strain again.
pub(super) struct Mapping {
    /// `[point]`, zero for padding.
    area: Vec<f64>,
    /// `[block][time][P1, P2, Q1, Q2][point]` of the deformation gradient, or
    /// empty for small strain.
    stretch: Vec<Stored>,
}

/// Pack strain and the mapping of virtual fields.
fn pack<const N: usize>(
    grids: &Grids<'_, N>,
    shape: (usize, usize),
    motion: Motion<'_>,
) -> Result<(PackedStrain, Vec<Stored>), FastError> {
    let ntime = grids.len();
    let grid_index = valid_points(grids, shape.0 * shape.1);
    if grid_index.is_empty() || ntime == 0 {
        return Err(FastError::Empty);
    }
    let nblocks = grid_index.len().div_ceil(BLOCK);
    let mut data = vec![0.0; nblocks * ntime * NC * BLOCK];
    let large = matches!(motion, Motion::Deformation(_));
    let stretch_step = if large { NG * BLOCK } else { 0 };
    let mut stretch = vec![0.0; nblocks * ntime * stretch_step];

    let backend = Backend::detect();
    let run = |points, out, stretch| {
        let mut failed = false;
        let task = PackStrain {
            motion,
            points,
            ntime,
            out,
            stretch,
            failed: &mut failed,
        };
        simd::dispatch(backend, task);
        failed
    };
    let tasks = grid_index
        .par_chunks(BLOCKS_PER_TASK * BLOCK)
        .zip(data.par_chunks_mut(BLOCKS_PER_TASK * ntime * NC * BLOCK));
    let failed = if large {
        tasks
            .zip(stretch.par_chunks_mut(BLOCKS_PER_TASK * ntime * stretch_step))
            .map(|((points, out), stretch)| run(points, out, stretch))
            .reduce(|| false, |a, b| a | b)
    } else {
        tasks
            .map(|(points, out)| run(points, out, &mut []))
            .reduce(|| false, |a, b| a | b)
    };
    if failed {
        return Err(FastError::NonPositiveVolume);
    }
    let strain = PackedStrain {
        data,
        grid_index,
        shape,
        ntime,
        material_angle: 0.0,
    };
    Ok((strain, stretch))
}

pub(super) fn pack_increments(increments: &TimeSeries) -> Result<PackedStrain, FastError> {
    let grids = strain_grids(increments)?;
    pack(&grids, increments.shape, Motion::Increments(&grids)).map(|(strain, _)| strain)
}

pub(super) fn pack_strain(strain: &TimeSeries) -> Result<PackedStrain, FastError> {
    let grids = strain_grids(strain)?;
    pack(&grids, strain.shape, Motion::Strain(&grids)).map(|(strain, _)| strain)
}

/// Increments of `ln U`, and the packed deformation gradient for [`Mapping`].
pub(super) fn pack_deformation(
    deformation: &GradientSeries,
) -> Result<(PackedStrain, Vec<Stored>), FastError> {
    let steps = deformation.time_steps.iter();
    let grids = grids(steps.map(|f| f.components()), deformation.shape)?;
    pack(&grids, deformation.shape, Motion::Deformation(&grids))
}

/// A virtual field as the packer sees it: gradient grids for one step (constant
/// in time) or for every step.
pub(super) struct FieldGrids<'a>(Grids<'a, NG>);

impl<'a> FieldGrids<'a> {
    pub(super) fn from_gradient(
        field: &'a VirtualGradient,
        strain: &PackedStrain,
    ) -> Result<Self, FastError> {
        let steps = field.gradient.time_steps.iter();
        Self::new(grids(steps.map(|g| g.components()), strain.shape)?, strain)
    }

    /// The gradient is the virtual strain itself.
    pub(super) fn from_strain(
        field: &'a VirtualField,
        strain: &PackedStrain,
    ) -> Result<Self, FastError> {
        let steps = field.strain.time_steps.as_slice();
        if steps.len() != strain.ntime {
            return Err(FastError::Shape(
                "virtual field and strain time steps differ",
            ));
        }
        let constant = steps[1..]
            .par_iter()
            .all(|s| s.c11 == steps[0].c11 && s.c22 == steps[0].c22 && s.c12 == steps[0].c12);
        let steps = if constant { &steps[..1] } else { steps };
        let steps = steps.iter();
        let components = steps.map(|s| [&s.c11, &s.c12, &s.c12, &s.c22]);
        Self::new(grids(components, strain.shape)?, strain)
    }

    fn new(grids: Grids<'a, NG>, strain: &PackedStrain) -> Result<Self, FastError> {
        if ![1, strain.ntime].contains(&grids.len()) {
            return Err(FastError::Shape(
                "a virtual field needs one time step, or as many as the strain",
            ));
        }
        Ok(Self(grids))
    }

    #[inline(always)]
    fn at_time(&self, t: usize) -> &[&'a [f64]; NG] {
        if self.0.len() == 1 {
            &self.0[0]
        } else {
            &self.0[t]
        }
    }
}

/// Virtual fields which can give their gradient at the points of a block.
///
/// Weights for both formulations follow from the gradient, so any source works
/// with either.
pub(super) trait FieldSource: Sync {
    /// Number of fields.
    fn count(&self) -> usize;

    fn is_constant(&self) -> bool;

    /// Gradient of a field at step `t`, 0 if constant. `points` are the grid
    /// indices of the points of the block with number `block`.
    fn gradient(&self, field: usize, t: usize, block: usize, points: &[usize]) -> Block<NG>;
}

impl FieldSource for [FieldGrids<'_>] {
    fn count(&self) -> usize {
        self.len()
    }

    fn is_constant(&self) -> bool {
        self.iter().all(|f| f.0.len() == 1)
    }

    #[inline(always)]
    fn gradient(&self, field: usize, t: usize, _block: usize, points: &[usize]) -> Block<NG> {
        gather(self[field].at_time(t), points)
    }
}

impl Mapping {
    pub(super) fn new(
        area: &Array2<f64>,
        strain: &PackedStrain,
        stretch: Vec<Stored>,
    ) -> Result<Self, FastError> {
        if area.dim() != strain.shape {
            return Err(FastError::Shape("area and strain differ"));
        }
        let nx = strain.shape.1;
        let points = strain.grid_index.iter();
        let mut packed: Vec<f64> = points.map(|&g| area[[g / nx, g % nx]]).collect();
        if packed.iter().any(|a| !a.is_finite()) {
            return Err(FastError::NonFinite("area"));
        }
        packed.resize(strain.nblocks() * BLOCK, 0.0);
        Ok(Self {
            area: packed,
            stretch,
        })
    }

    /// Area of each point, zero for padding.
    pub(super) fn area(&self) -> &[f64] {
        &self.area
    }

    /// `[block][time][P1, P2, Q1, Q2][point]` of the deformation gradient; empty
    /// for small strain.
    pub(super) fn stretch(&self) -> &[Stored] {
        &self.stretch
    }

    /// Overwrite `out` with the weights of `fields`, reusing its memory.
    ///
    /// After an error `out` is empty, and does not match any strain.
    pub(super) fn pack_fields<F: FieldSource + ?Sized>(
        &self,
        fields: &F,
        strain: &PackedStrain,
        out: &mut PackedVirtualFields,
    ) -> Result<(), FastError> {
        let nfields = fields.count();
        if nfields == 0 {
            return Err(FastError::Empty);
        }
        let large = !self.stretch.is_empty();
        let constant = !large && fields.is_constant();
        let steps = if constant { 1 } else { strain.ntime };
        out.nfields = nfields;
        out.steps = steps;
        out.npoints = strain.len();
        out.data
            .resize(strain.nblocks() * steps * nfields * NC * BLOCK, 0.0);

        let backend = Backend::detect();
        let turn = strain.turn();
        let run = |task: usize, points, area, stretch, out| {
            let mut non_finite = false;
            let task = PackWeights {
                fields,
                turn,
                first_block: task * BLOCKS_PER_TASK,
                points,
                area,
                stretch,
                steps,
                out,
                non_finite: &mut non_finite,
            };
            simd::dispatch(backend, task);
            non_finite
        };
        let tasks = strain
            .grid_index
            .par_chunks(BLOCKS_PER_TASK * BLOCK)
            .zip(self.area.par_chunks(BLOCKS_PER_TASK * BLOCK))
            .zip(
                out.data
                    .par_chunks_mut(BLOCKS_PER_TASK * steps * nfields * NC * BLOCK),
            )
            .enumerate();
        let non_finite = if large {
            tasks
                .zip(
                    self.stretch
                        .par_chunks(BLOCKS_PER_TASK * steps * NG * BLOCK),
                )
                .map(|((i, ((points, area), out)), stretch)| run(i, points, area, stretch, out))
                .reduce(|| false, |a, b| a | b)
        } else {
            tasks
                .map(|(i, ((points, area), out))| run(i, points, area, &[], out))
                .reduce(|| false, |a, b| a | b)
        };
        if non_finite {
            *out = PackedVirtualFields::default();
            return Err(FastError::NonFinite("virtual field"));
        }
        Ok(())
    }
}

/// Packs the weights of a run of whole blocks.
struct PackWeights<'a, F: ?Sized> {
    fields: &'a F,
    /// To material axes.
    turn: Option<Turn>,
    first_block: usize,
    points: &'a [usize],
    area: &'a [f64],
    /// Empty for small strain.
    stretch: &'a [Stored],
    steps: usize,
    out: &'a mut [Stored],
    non_finite: &'a mut bool,
}

impl<F: FieldSource + ?Sized> SimdTask for PackWeights<'_, F> {
    #[inline(always)]
    unsafe fn run<S: Simd>(self) {
        // Two loops, because a turn that may happen slows down the one without.
        match self.turn {
            None => self.pack::<false>(Turn::NONE),
            Some(turn) => self.pack::<true>(turn),
        }
    }
}

impl<F: FieldSource + ?Sized> PackWeights<'_, F> {
    #[inline(always)]
    fn pack<const TURN: bool>(self, turn: Turn) {
        let nfields = self.fields.count();
        // Stays 0 for finite weights and becomes NaN otherwise. One sum per point,
        // so that the compiler can vectorise it.
        let mut probe = [0.0; BLOCK];
        for t in 0..self.steps {
            for (b, points) in self.points.chunks(BLOCK).enumerate() {
                let area: &[f64; BLOCK] = self.area[b * BLOCK..][..BLOCK]
                    .try_into()
                    .expect("BLOCK values");
                let at = b * self.steps + t;
                // A closure would be compiled without the instruction set of `S`.
                let map = if self.stretch.is_empty() {
                    None
                } else {
                    let stretch = &self.stretch[at * NG * BLOCK..][..NG * BLOCK];
                    Some(BlockMap::new(stretch, area))
                };
                let out = &mut self.out[at * nfields * NC * BLOCK..][..nfields * NC * BLOCK];
                for (field, out) in out
                    .as_chunks_mut::<{ NC * BLOCK }>()
                    .0
                    .iter_mut()
                    .enumerate()
                {
                    let g = self.fields.gradient(field, t, self.first_block + b, points);
                    let mut w = match &map {
                        Some(map) => map.weights(&g),
                        None => small_strain_weights(&g, area),
                    };
                    if TURN {
                        turn_weights(&mut w, turn);
                    }
                    for w in &w {
                        for (p, v) in probe.iter_mut().zip(w) {
                            *p += v * 0.0;
                        }
                    }
                    store(&w, out);
                }
            }
        }
        *self.non_finite = probe.iter().any(|p| p.is_nan());
    }
}

// Weights multiply the kernel's stress variables (see kernel.rs):
//     s : W = a (W11 + W22) + b (W22 - W11) / sqrt(3) + c 2 W12 / sqrt(3)

/// `W = sym(G)`, times area.
#[inline(always)]
fn small_strain_weights(g: &Block<NG>, area: &[f64; BLOCK]) -> Block<NC> {
    let mut w = [[0.0; BLOCK]; NC];
    for i in 0..BLOCK {
        let a = area[i];
        w[0][i] = a * (g[0][i] + g[3][i]);
        w[1][i] = a * (g[3][i] - g[0][i]) * INV_SQRT_3;
        w[2][i] = a * (g[1][i] + g[2][i]) * INV_SQRT_3;
    }
    w
}

#[inline(always)]
fn turn_weights(w: &mut Block<NC>, Turn { cos, sin }: Turn) {
    let [_, d, g] = w;
    for (d, g) in d.iter_mut().zip(g) {
        (*d, *g) = (cos * *d - sin * *g, sin * *d + cos * *g);
    }
}

/// The part of `W = sym(R^T G F^-1 R)`, and of its transpose
/// `P = R s R^T F^-T`, which depends on `F`, for one block.
pub(super) struct BlockMap {
    /// `P` and `Q` of `F`.
    f: Block<NG>,
    /// `v = Q conj(P) / |P|²`
    v: Block<2>,
    /// `2 area / (|P|² - |Q|²)`; the denominator is `4 det F`.
    scale: [f64; BLOCK],
}

impl BlockMap {
    #[inline(always)]
    pub(super) fn new(stretch: &[Stored], area: &[f64; BLOCK]) -> Self {
        let mut f = [[0.0; BLOCK]; NG];
        for (f, stored) in f.iter_mut().zip(stretch.as_chunks::<BLOCK>().0) {
            for (f, s) in f.iter_mut().zip(stored) {
                *f = f64::from(*s);
            }
        }
        let mut v = [[0.0; BLOCK]; 2];
        let mut scale = [0.0; BLOCK];
        for i in 0..BLOCK {
            let (p1, p2, q1, q2) = (f[0][i], f[1][i], f[2][i], f[3][i]);
            let p_sq = p1 * p1 + p2 * p2;
            let inv_p2 = 1.0 / p_sq;
            v[0][i] = (q1 * p1 + q2 * p2) * inv_p2;
            v[1][i] = (q2 * p1 - q1 * p2) * inv_p2;
            scale[i] = 2.0 * area[i] / (p_sq - (q1 * q1 + q2 * q2));
        }
        Self { f, v, scale }
    }

    #[inline(always)]
    fn weights(&self, g: &Block<NG>) -> Block<NC> {
        let mut w = [[0.0; BLOCK]; NC];
        for i in 0..BLOCK {
            let (p1, p2) = (self.f[0][i], self.f[1][i]);
            let (q1, q2) = (self.f[2][i], self.f[3][i]);
            let (v1, v2) = (self.v[0][i], self.v[1][i]);
            let (g11, g12, g21, g22) = (g[0][i], g[1][i], g[2][i], g[3][i]);
            let (gp1, gp2, gq1, gq2) = (g11 + g22, g21 - g12, g11 - g22, g21 + g12);
            // trace W ~ Re(Pg conj(P) - Qg conj(Q))
            let trace = gp1 * p1 + gp2 * p2 - gq1 * q1 - gq2 * q2;
            // (W11 - W22, 2 W12) ~ conj(P) (Qg - Pg v)
            let r1 = gq1 - (gp1 * v1 - gp2 * v2);
            let r2 = gq2 - (gp1 * v2 + gp2 * v1);
            let scale = self.scale[i];
            w[0][i] = scale * trace;
            w[1][i] = -scale * (p1 * r1 + p2 * r2) * INV_SQRT_3;
            w[2][i] = scale * (p1 * r2 - p2 * r1) * INV_SQRT_3;
        }
        w
    }

    /// First Piola-Kirchhoff stress `[P11, P12, P21, P22]` over `J`, times area, from
    /// `(s11, s22, s12)` in the material frame. `P : G = s : W` for every `G`.
    ///
    /// The Cauchy stress is `mean z + dev R² conj(z)`, with `dev = (s11 - s22) / 2 +
    /// i s12` and `R² = P² / |P|²` in the complex numbers of the module docs, and
    /// `F^-T` is `(P, -Q)` over `2 det F`.
    ///
    /// # Safety
    /// As for [`SimdTask::run`], with `at + S::LANES <= BLOCK`.
    #[inline(always)]
    pub(super) unsafe fn first_piola<S: Simd>(&self, s: [S; NC], at: usize) -> [S; NG] {
        // SAFETY: every array holds BLOCK values.
        let (p1, p2, q1, q2, v1, v2, scale) = unsafe {
            (
                S::load(self.f[0].as_ptr().add(at)),
                S::load(self.f[1].as_ptr().add(at)),
                S::load(self.f[2].as_ptr().add(at)),
                S::load(self.f[3].as_ptr().add(at)),
                S::load(self.v[0].as_ptr().add(at)),
                S::load(self.v[1].as_ptr().add(at)),
                S::load(self.scale.as_ptr().add(at)),
            )
        };
        let half = S::splat(0.5);
        let mean = (s[0] + s[1]) * half;
        let dev = (s[0] - s[1]) * half;
        // w = dev P
        let w1 = dev * p1 - s[2] * p2;
        let w2 = dev * p2 + s[2] * p1;
        // Result in the same form: mean P - w conj(v), and w - mean Q.
        let rp1 = scale * (mean * p1 - (w1 * v1 + w2 * v2));
        let rp2 = scale * (mean * p2 - (w2 * v1 - w1 * v2));
        let rq1 = scale * (w1 - mean * q1);
        let rq2 = scale * (w2 - mean * q2);
        [rp1 + rq1, rq2 - rp2, rp2 + rq2, rp1 - rq1]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn series_matches_atanh_up_to_the_limit() {
        for z2 in [1e-12, 1e-4, 0.01, SERIES_LIMIT] {
            let z = f64::sqrt(z2);
            assert!((atanh_ratio(z2) * z / z.atanh() - 1.0).abs() < 1e-15);
        }
    }

    #[test]
    fn first_piola_stress_agrees_with_matrices() {
        type M = nalgebra::Matrix2<f64>;
        // Values which are exact in f32, as F is stored.
        let f = M::new(1.25, -0.375, 0.5, 0.875);
        let s = M::new(120.0, -45.0, -45.0, 210.0);
        let g = M::new(0.3, -1.1, 0.7, 0.2);
        let r = Polar::new([f.m11, f.m12, f.m21, f.m22]).unwrap().rotation();
        let area = 0.02;
        let p = r * s * r.transpose() * f.try_inverse().unwrap().transpose() * area;
        let fill =
            |values: &[f64]| -> Vec<[f64; BLOCK]> { values.iter().map(|&v| [v; BLOCK]).collect() };
        let stretch = [f.m11 + f.m22, f.m21 - f.m12, f.m11 - f.m22, f.m21 + f.m12];
        let stretch: Vec<Stored> = fill(&stretch).concat().iter().map(|&v| v as _).collect();
        let map = BlockMap::new(&stretch, &[area; BLOCK]);
        // SAFETY: the portable type needs no CPU feature.
        let actual = unsafe {
            map.first_piola(
                [s.m11, s.m22, s.m12].map(<simd::Portable as Simd>::splat),
                0,
            )
        };
        let actual = actual.map(|v| v.sum() / 4.0);
        for (a, e) in actual.iter().zip([p.m11, p.m12, p.m21, p.m22]) {
            assert!((a - e).abs() < 1e-13, "{actual:?} {p}");
        }
        // The same work as the weights give.
        let w = map.weights(&fill(&[g.m11, g.m12, g.m21, g.m22]).try_into().unwrap());
        let variables = [
            0.5 * (s.m11 + s.m22),
            0.5 * SQRT_3 * (s.m22 - s.m11),
            SQRT_3 * s.m12,
        ];
        let work: f64 = w.iter().zip(variables).map(|(w, s)| w[0] * s).sum();
        assert!((work - p.dot(&g)).abs() < 1e-13);
    }

    #[test]
    fn block_and_scalar_log_stretch_agree() {
        // From near identity to stretches which leave the series' range.
        for size in [1e-9, 1e-3, 0.05, 0.6] {
            let mut f = [[0.0; BLOCK]; NG];
            for (c, f) in f.iter_mut().enumerate() {
                let (mean, amplitude) = [(1.0, size), (0.0, 0.5 * size)][usize::from(c % 3 > 0)];
                for (i, f) in f.iter_mut().enumerate() {
                    *f = mean + amplitude * ((1.1 + 0.6 * c as f64) * i as f64).sin();
                }
            }
            let mut failed = false;
            let (fast, _) = log_stretch(&f, &mut failed);
            let mut exact = [[0.0; BLOCK]; NC];
            assert!(log_stretch_exact(&f, &mut exact) && !failed);
            for (a, b) in fast.iter().flatten().zip(exact.iter().flatten()) {
                assert!((a - b).abs() < 1e-14 * size.max(1e-2), "{size}: {a} {b}");
            }
        }
    }
}
