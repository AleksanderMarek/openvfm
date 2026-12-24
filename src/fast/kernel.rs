//! Plane-stress von Mises return mapping, many points at a time, and the loops over
//! blocks and load steps which all materials share.
//!
//! # Formulation
//! Stress is held as
//!
//! ```text
//! a = (s11 + s22) / 2,   b = sqrt(3)/2 (s22 - s11),   c = sqrt(3) s12
//! ```
//!
//! so that the von Mises stress is the Euclidean norm, `q² = a² + b² + c²`, and
//! elasticity is diagonal. For an equivalent plastic strain increment `x` the
//! return mapping gives
//!
//! ```text
//! a = a_tr q / (q + k1 x),   (b, c) = (b_tr, c_tr) q / (q + k2 x)
//! k1 = E / (2 (1 - nu)),     k2 = 3 G,     q = Y0 + H (p + x)
//! ```
//!
//! and the consistency condition becomes one scalar equation in `x`:
//!
//! ```text
//! h(x) = a_tr² / A² + (b_tr² + c_tr²) / B² = 1,   A = q + k1 x,  B = q + k2 x
//! ```
//!
//! Newton is applied to `h^(-1/2) - 1 = 0`. That function is concave, increasing
//! and nearly linear in `x` (exactly linear if either term vanishes), so the
//! iteration converges monotonically from `x = 0`, without safeguards, in very
//! few steps. This is the same solution as the reference implementation's
//! equation in the plastic multiplier.

use std::fmt::Debug;

use super::layout::{BLOCK, NC, Stored, Turn};
use super::simd::{Simd, SimdTask};
use super::unloading::Memory;
use crate::constitutive::Unloading;

pub(crate) const SQRT_3: f64 = 1.732_050_807_568_877_2;

/// Number of identified parameters, (Y0, H).
const NP: usize = 2;

/// Most parameters of any material.
pub(crate) const MAX_PARAMS: usize = 11;

/// Stop when the last Newton step changed the stress by less than this fraction.
/// A step leaves at most 0.07 of its square (curvature of the function solved),
/// plus 1e-4 of itself (estimated reciprocals): about 1e-8 of the stress.
const STEP_TOL: f64 = 1e-4;
const MAX_ITER: usize = 30;

/// Most vectors per block over all backends (the narrowest has 4 lanes).
const MAX_VECS: usize = BLOCK / 4;

/// A material with its parameters, before they are broadcast to vectors.
pub trait Material: Copy + Debug + Send + Sync {
    type Vectors<S: Simd>: MaterialVectors<S>;

    fn splat<S: Simd>(&self) -> Self::Vectors<S>;
    /// `ln J` per unit of `a`: `2 (1 - 2 nu) / E`.
    fn volume_rate(&self) -> f64;
}

/// Return mapping of one vector of points.
///
/// A material may hold stress in variables of its own, which are linear in `(a, b, c)`.
pub trait MaterialVectors<S: Simd>: Copy {
    /// Number of parameters with derivatives.
    const NP: usize;
    type State: Copy;
    /// Derivatives of the state with respect to each parameter.
    type Derivatives: Copy;

    /// The undeformed state.
    fn start(&self) -> (Self::State, Self::Derivatives);
    /// Advance by one strain increment. With `JAC`, also advance the derivatives.
    fn step<const JAC: bool>(&self, st: &mut Self::State, d: &mut Self::Derivatives, de: [S; NC]);
    /// Whether [`step`](Self::step) would return to the yield surface.
    fn yields(&self, st: &Self::State, de: [S; NC]) -> S::Mask;
    /// `(a, b, c)`
    fn stress(&self, st: &Self::State) -> [S; NC];
    fn plastic_strain(&self, st: &Self::State) -> S;
    /// Turn weights of `(a, b, c)` into those of [`values`](Self::values).
    fn weights(&self, w: [S; NC]) -> [S; NC];
    /// Stress in the variables of the material.
    fn values(&self, st: &Self::State) -> [S; NC];
    /// Their derivative with respect to parameter `j`.
    fn derivative(&self, d: &Self::Derivatives, j: usize) -> [S; NC];
    /// `a` from the variables of the material.
    fn mean(&self, values: [S; NC]) -> S;
}

/// Material constants, in the form used by the kernel.
#[derive(Clone, Copy, Debug)]
pub struct Constants {
    /// Elastic stiffness of `a`, `b` and `c` per unit of the stored strains.
    stiff: [f64; NC],
    k1: f64,
    k2: f64,
    y0: f64,
    h: f64,
    /// `ln J` per unit of `a`: `2 (1 - 2 nu) / E`.
    volume_rate: f64,
}

impl Constants {
    pub(crate) fn new(e: f64, nu: f64, y0: f64, h: f64) -> Self {
        let g = e / (2.0 * (1.0 + nu));
        Self {
            stiff: [0.5 * e / (1.0 - nu), SQRT_3 * g, SQRT_3 * g],
            k1: 0.5 * e / (1.0 - nu),
            k2: 3.0 * g,
            y0,
            h,
            volume_rate: 2.0 * (1.0 - 2.0 * nu) / e,
        }
    }
}

impl Material for Constants {
    type Vectors<S: Simd> = Splat<S>;

    #[inline(always)]
    fn splat<S: Simd>(&self) -> Splat<S> {
        Splat::new(self)
    }

    fn volume_rate(&self) -> f64 {
        self.volume_rate
    }
}

/// Load `LANES` stored values.
#[inline(always)]
unsafe fn load<S: Simd>(p: *const Stored) -> S {
    unsafe { S::load_f32(p) }
}

/// Stress and hardening state of one vector of points, or its derivative with
/// respect to one parameter.
#[derive(Clone, Copy)]
pub struct State<S> {
    s: [S; NC],
    p: S,
}

impl<S: Simd> State<S> {
    #[inline(always)]
    fn zero() -> Self {
        Self {
            s: [S::splat(0.0); NC],
            p: S::splat(0.0),
        }
    }
}

/// `Constants` broadcast to vectors.
#[derive(Clone, Copy)]
pub struct Splat<S> {
    stiff: [S; NC],
    y0: S,
    h: S,
    /// dA/dx and dB/dx
    da: S,
    db: S,
    step_tol: S,
    zero: S,
    one: S,
}

impl<S: Simd> Splat<S> {
    #[inline(always)]
    fn new(c: &Constants) -> Self {
        Self {
            stiff: [
                S::splat(c.stiff[0]),
                S::splat(c.stiff[1]),
                S::splat(c.stiff[2]),
            ],
            y0: S::splat(c.y0),
            h: S::splat(c.h),
            da: S::splat(c.h + c.k1),
            db: S::splat(c.h + c.k2),
            step_tol: S::splat(STEP_TOL / c.k2),
            zero: S::splat(0.0),
            one: S::splat(1.0),
        }
    }
}

impl<S: Simd> MaterialVectors<S> for Splat<S> {
    const NP: usize = NP;
    type State = State<S>;
    type Derivatives = [State<S>; NP];

    #[inline(always)]
    fn start(&self) -> (State<S>, [State<S>; NP]) {
        (State::zero(), [State::zero(); NP])
    }

    #[inline(always)]
    fn yields(&self, st: &State<S>, de: [S; NC]) -> S::Mask {
        // The arithmetic of `step`, for the same answer.
        let a = self.stiff[0].mul_add(de[0], st.s[0]);
        let b = self.stiff[1].mul_add(de[1], st.s[1]);
        let c = self.stiff[2].mul_add(de[2], st.s[2]);
        let q2 = a * a + b.mul_add(b, c * c);
        let y = self.h.mul_add(st.p, self.y0);
        q2.gt(y * y)
    }

    #[inline(always)]
    fn stress(&self, st: &State<S>) -> [S; NC] {
        st.s
    }

    #[inline(always)]
    fn plastic_strain(&self, st: &State<S>) -> S {
        st.p
    }

    #[inline(always)]
    fn weights(&self, w: [S; NC]) -> [S; NC] {
        w
    }

    #[inline(always)]
    fn values(&self, st: &State<S>) -> [S; NC] {
        st.s
    }

    #[inline(always)]
    fn derivative(&self, d: &[State<S>; NP], j: usize) -> [S; NC] {
        d[j].s
    }

    #[inline(always)]
    fn mean(&self, values: [S; NC]) -> S {
        values[0]
    }

    #[inline(always)]
    fn step<const JAC: bool>(&self, st: &mut State<S>, d: &mut [State<S>; NP], de: [S; NC]) {
        // Elastic predictor.
        let a = self.stiff[0].mul_add(de[0], st.s[0]);
        let b = self.stiff[1].mul_add(de[1], st.s[1]);
        let c = self.stiff[2].mul_add(de[2], st.s[2]);
        let a2 = a * a;
        let r2 = b.mul_add(b, c * c);
        let q2 = a2 + r2;
        let y = self.h.mul_add(st.p, self.y0);
        let plastic = q2.gt(y * y);
        if !S::any(plastic) {
            // The trial state depends on the parameters exactly as the previous
            // state did, so the derivatives are unchanged too.
            st.s = [a, b, c];
            return;
        }

        // Newton step from x = 0, where A = B = y simplifies it. Elastic lanes
        // take part in the arithmetic, but are ignored by the convergence test
        // and discarded at the end.
        let slope = a2.mul_add(self.da, r2 * self.db);
        let mut x = q2 * (q2.sqrt_estimate() - y) * slope.recip_estimate();

        let tol = y * self.step_tol;
        for _ in 0..MAX_ITER {
            let aa = self.da.mul_add(x, y);
            let bb = self.db.mul_add(x, y);
            let ab = aa * bb;
            let a2b = a2 * bb;
            let r2a = r2 * aa;
            // h = n / (AB)²
            let n = a2b.mul_add(bb, r2a * aa);
            let half_dn = a2b.mul_add(self.db, r2a * self.da);
            let dab = self.da.mul_add(bb, self.db * aa);
            // Newton step: n (sqrt(n) - AB) / (n dab - AB half_dn). The
            // difference is written as (n - AB²) / (sqrt(n) + AB), so that the
            // estimates only scale the step and cannot shift the solution.
            let num = n * ab.neg_mul_add(ab, n);
            let den = (n.sqrt_estimate() + ab) * ab.neg_mul_add(half_dn, dab * n);
            let step = num * den.recip_estimate();
            x = x + step;
            if !S::any(S::and(plastic, step.abs().gt(tol))) {
                break;
            }
        }

        // Return to the yield surface: scale `a` by ra, and `b`, `c` by rb.
        let aa = self.da.mul_add(x, y);
        let bb = self.db.mul_add(x, y);
        let inv = (aa * bb).recip();
        let (ia, ib) = (bb * inv, aa * inv);
        let q = self.h.mul_add(x, y);
        let (ra, rb) = (q * ia, q * ib);
        let p = st.p + x;

        if JAC {
            // Differentiate h(x; Y0, H) = 1 at the solution. (na, nb, nc) is the
            // unit normal, `g` the gradient of h/2 with respect to the trial
            // stress, and `e` the change of q at fixed x.
            let (na, nb, nc) = (a * ia, b * ib, c * ib);
            let g = [na * ia, nb * ib, nc * ib];
            let ga = na * g[0];
            let gb = nb.mul_add(g[1], nc * g[2]);
            let inv_dh = ga.mul_add(self.da, gb * self.db).recip();
            let g_e = (ga + gb) * inv_dh;
            let g = g.map(|v| v * inv_dh);
            // d(new a) = ra d(trial a) + na (ea e + xa dx), likewise for b, c.
            let (ea, eb) = (self.one - ra, self.one - rb);
            let xa = ra.neg_mul_add(self.da, self.h);
            let xb = rb.neg_mul_add(self.db, self.h);
            let dy_dparam = [self.one, p];
            for (dj, dy) in d.iter_mut().zip(dy_dparam) {
                let [ta, tb, tc] = dj.s;
                let e = self.h.mul_add(dj.p, dy);
                let dx = g[0].mul_add(
                    ta,
                    g[1].mul_add(tb, g[2].mul_add(tc, g_e.neg_mul_add(e, self.zero))),
                );
                let ca = ea.mul_add(e, xa * dx);
                let cb = eb.mul_add(e, xb * dx);
                dj.s = [
                    S::select(plastic, ra.mul_add(ta, na * ca), ta),
                    S::select(plastic, rb.mul_add(tb, nb * cb), tb),
                    S::select(plastic, rb.mul_add(tc, nc * cb), tc),
                ];
                dj.p = S::select(plastic, dj.p + dx, dj.p);
            }
        }

        st.s = [
            S::select(plastic, ra * a, a),
            S::select(plastic, rb * b, b),
            S::select(plastic, rb * c, c),
        ];
        st.p = S::select(plastic, p, st.p);
    }
}

#[inline(always)]
pub(super) unsafe fn load3<S: Simd>(p: *const Stored) -> [S; NC] {
    unsafe { [load(p), load(p.add(BLOCK)), load(p.add(2 * BLOCK))] }
}

/// Writes the reported stress history of a run of whole blocks, in specimen axes.
/// `TREAT` says whether to look at `unloading`; without it, it must be `Elastic`.
pub(crate) struct StressTask<'a, M, const TREAT: bool> {
    pub material: M,
    pub ntime: usize,
    pub unloading: Unloading,
    /// Axes of `strain`, see [`PackedStrain`](super::PackedStrain).
    pub turn: Option<Turn>,
    pub strain: &'a [Stored],
    pub out: &'a mut [f64],
}

impl<M: Material, const TREAT: bool> SimdTask for StressTask<'_, M, TREAT> {
    #[inline(always)]
    unsafe fn run<S: Simd>(self) {
        // SAFETY: as for this function.
        unsafe {
            match self.turn {
                None => self.write::<S, false>(Turn::NONE),
                Some(turn) => self.write::<S, true>(turn),
            }
        }
    }
}

impl<M: Material, const TREAT: bool> StressTask<'_, M, TREAT> {
    /// # Safety
    /// As for [`SimdTask::run`].
    #[inline(always)]
    unsafe fn write<S: Simd, const TURN: bool>(self, turn: Turn) {
        let k = self.material.splat::<S>();
        let (cos, sin) = (S::splat(turn.cos), S::splat(turn.sin));
        let inv_sqrt_3 = S::splat(1.0 / SQRT_3);
        let step_len = NC * BLOCK;
        let block_len = self.ntime * step_len;
        let blocks = self.strain.chunks_exact(block_len);
        for (strain, out) in blocks.zip(self.out.chunks_exact_mut(block_len)) {
            let (start, mut unused) = k.start();
            let mut state = [start; MAX_VECS];
            let mut memory = [Memory::new(self.unloading); MAX_VECS];
            for (de, out) in strain
                .chunks_exact(step_len)
                .zip(out.chunks_exact_mut(step_len))
            {
                for (g, st) in state[..BLOCK / S::LANES].iter_mut().enumerate() {
                    let memory = &mut memory[g];
                    let at = g * S::LANES;
                    // SAFETY: at + LANES <= BLOCK, and both slices hold 3 BLOCK.
                    unsafe {
                        let de = load3(de.as_ptr().add(at));
                        let de = memory.increment::<TREAT, _>(&k, st, de);
                        k.step::<false>(st, &mut unused, de);
                        let [a, mut b, mut c] = memory.report::<TREAT>(k.stress(st));
                        if TURN {
                            (b, c) = (
                                b.mul_add(cos, c * sin),
                                c.mul_add(cos, sin.neg_mul_add(b, S::splat(0.0))),
                            );
                        }
                        let out = out.as_mut_ptr().add(at);
                        b.neg_mul_add(inv_sqrt_3, a).store(out);
                        b.mul_add(inv_sqrt_3, a).store(out.add(BLOCK));
                        (c * inv_sqrt_3).store(out.add(2 * BLOCK));
                    }
                }
            }
        }
    }
}

/// Writes the plastic strain after the last load step, for a run of whole blocks.
pub(crate) struct PlasticStrainTask<'a, M, const TREAT: bool> {
    pub material: M,
    pub ntime: usize,
    pub unloading: Unloading,
    pub strain: &'a [Stored],
    /// `[block][point]`
    pub out: &'a mut [f64],
}

impl<M: Material, const TREAT: bool> SimdTask for PlasticStrainTask<'_, M, TREAT> {
    #[inline(always)]
    unsafe fn run<S: Simd>(self) {
        let k = self.material.splat::<S>();
        let step_len = NC * BLOCK;
        let blocks = self.strain.chunks_exact(self.ntime * step_len);
        for (strain, out) in blocks.zip(self.out.as_chunks_mut::<BLOCK>().0) {
            for at in (0..BLOCK).step_by(S::LANES) {
                let (mut state, mut unused) = k.start();
                let mut memory = Memory::new(self.unloading);
                for de in strain.chunks_exact(step_len) {
                    // SAFETY: at + LANES <= BLOCK, and the slice holds 3 BLOCK.
                    let de = unsafe { load3(de.as_ptr().add(at)) };
                    let de = memory.increment::<TREAT, _>(&k, &state, de);
                    k.step::<false>(&mut state, &mut unused, de);
                }
                // SAFETY: at + LANES <= BLOCK, the length of `out`.
                unsafe { k.plastic_strain(&state).store(out.as_mut_ptr().add(at)) };
            }
        }
    }
}

/// Accumulates internal virtual work over a run of whole blocks.
///
/// `out` is `[time][field][work, derivatives...]`, with one derivative for each
/// parameter of the kernel. They are left at zero unless `JAC`. With `VOL`, stress is
/// multiplied by the elastic volume change. `TREAT` is as for [`StressTask`].
pub(crate) struct WorkTask<'a, M, const JAC: bool, const VOL: bool, const TREAT: bool> {
    pub material: M,
    pub ntime: usize,
    pub unloading: Unloading,
    pub nfields: usize,
    /// Time steps of `weights`: 1 if they are constant, otherwise `ntime`.
    pub weight_steps: usize,
    pub strain: &'a [Stored],
    pub weights: &'a [Stored],
    pub out: &'a mut [f64],
}

impl<M: Material, const JAC: bool, const VOL: bool, const TREAT: bool> SimdTask
    for WorkTask<'_, M, JAC, VOL, TREAT>
{
    #[inline(always)]
    unsafe fn run<S: Simd>(self) {
        let k = self.material.splat::<S>();
        let np = <M::Vectors<S> as MaterialVectors<S>>::NP;
        let nsum = 1 + np;
        let step_len = NC * BLOCK;
        let sums_len = self.nfields * nsum;
        let weights_len = self.nfields * step_len;
        // Constant weights are read again at every time step.
        let stride = if self.weight_steps == 1 {
            0
        } else {
            weights_len
        };
        let zero = S::splat(0.0);
        let volume_rate = S::splat(self.material.volume_rate());
        // Sums are kept as vectors until the end, hence one slot per lane.
        let mut acc = vec![zero; self.ntime * sums_len];
        let blocks = self.strain.chunks_exact(self.ntime * step_len);
        for (strain, weights) in
            blocks.zip(self.weights.chunks_exact(self.weight_steps * weights_len))
        {
            let (start, start_derivatives) = k.start();
            let mut state = [start; MAX_VECS];
            let mut deriv = [start_derivatives; MAX_VECS];
            let mut memory = [Memory::new(self.unloading); MAX_VECS];
            for (t, (de, acc)) in strain
                .chunks_exact(step_len)
                .zip(acc.chunks_exact_mut(sums_len))
                .enumerate()
            {
                let weights = &weights[t * stride..][..weights_len];
                let vecs = state.iter_mut().zip(&mut deriv).take(BLOCK / S::LANES);
                for (g, (st, d)) in vecs.enumerate() {
                    let memory = &mut memory[g];
                    let at = g * S::LANES;
                    // SAFETY: at + LANES <= BLOCK, and each slice holds 3 BLOCK.
                    let de = unsafe { load3(de.as_ptr().add(at)) };
                    let de = memory.increment::<TREAT, _>(&k, st, de);
                    k.step::<JAC>(st, d, de);
                    let stress = memory.report::<TREAT>(k.values(st));
                    // J, and the derivatives of ln J.
                    let mut volume = zero;
                    let mut dvolume = [zero; MAX_PARAMS];
                    if VOL {
                        volume = exp_small(volume_rate * k.mean(stress));
                        if JAC {
                            for (j, dv) in dvolume[..np].iter_mut().enumerate() {
                                *dv = volume_rate * k.mean(k.derivative(d, j));
                            }
                        }
                    }
                    for (w, acc) in weights
                        .chunks_exact(step_len)
                        .zip(acc.chunks_exact_mut(nsum))
                    {
                        let w: [S; NC] = k.weights(unsafe { load3(w.as_ptr().add(at)) });
                        if VOL {
                            let work = weighted(w, stress, zero);
                            acc[0] = volume.mul_add(work, acc[0]);
                            if JAC {
                                for j in 0..np {
                                    let dwork = weighted(w, k.derivative(d, j), dvolume[j] * work);
                                    acc[1 + j] = volume.mul_add(dwork, acc[1 + j]);
                                }
                            }
                            continue;
                        }
                        acc[0] = weighted(w, stress, acc[0]);
                        if JAC {
                            for j in 0..np {
                                acc[1 + j] = weighted(w, k.derivative(d, j), acc[1 + j]);
                            }
                        }
                    }
                }
            }
        }
        for (out, v) in self.out.iter_mut().zip(&acc) {
            let mut lanes = [0.0; 8];
            // SAFETY: no backend has more than 8 lanes.
            unsafe { v.store(lanes.as_mut_ptr()) };
            *out = lanes.iter().sum();
        }
    }
}

/// `acc + w . s`
#[inline(always)]
fn weighted<S: Simd>(w: [S; NC], s: [S; NC], acc: S) -> S {
    w[0].mul_add(s[0], w[1].mul_add(s[1], w[2].mul_add(s[2], acc)))
}

/// `exp(x)` by its Taylor series, for `|x|` well below 1: `x` is an elastic volume
/// strain. The error is below 2e-12 for `|x| < 0.03` and 2e-9 for `|x| < 0.1`.
#[inline(always)]
pub(super) fn exp_small<S: Simd>(x: S) -> S {
    let one = S::splat(1.0);
    let sum = x.mul_add(S::splat(1.0 / 120.0), S::splat(1.0 / 24.0));
    let sum = x.mul_add(sum, S::splat(1.0 / 6.0));
    let sum = x.mul_add(sum, S::splat(0.5));
    x.mul_add(x.mul_add(sum, one), one)
}
