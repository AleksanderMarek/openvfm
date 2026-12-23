//! Plane-stress von Mises return mapping with any hardening law of [`super::hardening`],
//! many points at a time.
//!
//! The formulation is that of the [kernel for linear hardening](super::kernel): stress is
//! `(a, b, c)` with `q² = a² + b² + c²`, and a plastic strain increment `x` scales `a` by
//! `q / (q + k1 x)` and both `b` and `c` by `q / (q + k2 x)`. The point on the hardening
//! law is found by the iteration of the [Hill48 kernel](super::hill), of which this is the
//! isotropic case with two terms instead of three, no change of variables and no
//! derivatives with respect to the shape of the yield surface.
//!
//! Linear hardening keeps its own kernel, which is faster: there the terms `q + k x` are
//! linear in `x`, so slopes and powers need not be carried along.

use super::Elasticity;
use super::hardening::{End, LawVectors, MAX_LAW, Path};
use super::hill::{Criterion, Law, solve};
use super::kernel::{Material, MaterialVectors, SQRT_3};
use super::layout::NC;
use super::simd::Simd;

/// Material constants, in the form used by the kernel.
#[derive(Clone, Copy, Debug)]
pub struct MisesConstants<L> {
    law: L,
    /// Elastic stiffness of `a`, and of `b` and `c`, per unit of the stored strains.
    stiff: [f64; 2],
    k1: f64,
    k2: f64,
    volume_rate: f64,
}

impl<L: Law> MisesConstants<L> {
    pub fn new(elasticity: Elasticity, law: L) -> Self {
        let Elasticity {
            youngs_modulus: e,
            poisson_ratio: nu,
        } = elasticity;
        let k1 = 0.5 * e / (1.0 - nu);
        let g = 0.5 * e / (1.0 + nu);
        Self {
            law,
            stiff: [k1, SQRT_3 * g],
            k1,
            k2: 3.0 * g,
            volume_rate: 2.0 * (1.0 - 2.0 * nu) / e,
        }
    }
}

impl<L: Law> Material for MisesConstants<L> {
    type Vectors<S: Simd> = MisesVectors<S, L>;

    #[inline(always)]
    fn splat<S: Simd>(&self) -> MisesVectors<S, L> {
        MisesVectors {
            law: self.law.splat(),
            y0: S::splat(self.law.initial().0),
            stiff: [S::splat(self.stiff[0]), S::splat(self.stiff[1])],
            k1: S::splat(self.k1),
            k2: S::splat(self.k2),
            fastest: S::splat(self.k1.max(self.k2)),
            // A little more, for the estimated root which it multiplies.
            inv_slowest: S::splat(1.001 / self.k1.min(self.k2)),
        }
    }

    fn volume_rate(&self) -> f64 {
        self.volume_rate
    }
}

/// [`MisesConstants`] broadcast to vectors.
#[derive(Clone, Copy)]
pub struct MisesVectors<S: Simd, L: Law> {
    law: L::Vectors<S>,
    y0: S,
    stiff: [S; 2],
    k1: S,
    k2: S,
    /// Larger of `k1` and `k2`, and inverse of the smaller one.
    fastest: S,
    inv_slowest: S,
}

/// Stress `(a, b, c)`, plastic strain and yield stress of one vector of points.
#[derive(Clone, Copy)]
pub struct MisesState<S> {
    s: [S; NC],
    p: S,
    q: S,
}

/// Derivative of stress and plastic strain with respect to one parameter.
#[derive(Clone, Copy)]
pub struct MisesDerivative<S> {
    s: [S; NC],
    p: S,
}

impl<S: Simd, L: Law> MisesVectors<S, L> {
    #[inline(always)]
    fn trial(&self, st: &MisesState<S>, de: [S; NC]) -> [S; NC] {
        [
            self.stiff[0].mul_add(de[0], st.s[0]),
            self.stiff[1].mul_add(de[1], st.s[1]),
            self.stiff[1].mul_add(de[2], st.s[2]),
        ]
    }
}

/// `a²`, and `b² + c²`.
#[inline(always)]
fn squares<S: Simd>([a, b, c]: [S; NC]) -> [S; 2] {
    [a * a, b.mul_add(b, c * c)]
}

impl<S: Simd, L: Law> Criterion<S> for MisesVectors<S, L> {
    type Squares = [S; 2];

    #[inline(always)]
    fn start_rate(&self, [a2, r2]: &[S; 2], Path { dx, dq, .. }: &Path<S>) -> S {
        a2.mul_add(self.k1.mul_add(*dx, *dq), *r2 * self.k2.mul_add(*dx, *dq))
    }

    #[inline(always)]
    fn newton(&self, &[a2, r2]: &[S; 2], path: &Path<S>) -> (S, S, S) {
        let Path { x, dx, q, dq } = *path;
        let (la, lb) = (self.k1.mul_add(x, q), self.k2.mul_add(x, q));
        let product = la * lb;
        let (ta, tb) = (a2 * lb * lb, r2 * la * la);
        // h = n / product², and `rate` is -h'/2 product³.
        let n = ta + tb;
        let rate = (ta * lb).mul_add(self.k1.mul_add(dx, dq), tb * la * self.k2.mul_add(dx, dq));
        // Newton step: n (sqrt(n) - product) / rate, written so that the estimates
        // only scale it.
        let excess = product.neg_mul_add(product, n);
        let den = (n.sqrt_estimate() + product) * rate;
        let step = n * excess * den.recip_estimate();
        (step, excess, self.fastest.mul_add(dx, dq))
    }

    #[inline(always)]
    fn inv_slowest(&self) -> S {
        self.inv_slowest
    }
}

impl<S: Simd, L: Law> MaterialVectors<S> for MisesVectors<S, L> {
    const NP: usize = L::COUNT;
    type State = MisesState<S>;
    type Derivatives = [MisesDerivative<S>; MAX_LAW];

    #[inline(always)]
    fn start(&self) -> (Self::State, Self::Derivatives) {
        let zero = S::splat(0.0);
        let state = MisesState {
            s: [zero; NC],
            p: zero,
            q: self.y0,
        };
        let derivative = MisesDerivative {
            s: [zero; NC],
            p: zero,
        };
        (state, [derivative; MAX_LAW])
    }

    #[inline(always)]
    fn step<const JAC: bool>(&self, st: &mut Self::State, d: &mut Self::Derivatives, de: [S; NC]) {
        let trial = self.trial(st, de);
        let [a2, r2] = squares(trial);
        let q2 = a2 + r2;
        let plastic = q2.gt(st.q * st.q);
        if !S::any(plastic) {
            // The trial state depends on the parameters exactly as the previous state
            // did, so the derivatives are unchanged too.
            st.s = trial;
            return;
        }
        let end: End<S> = solve(self, &self.law, [a2, r2], q2, (st.p, st.q), plastic);

        // Return to the yield surface: scale `a` by ra, and `b`, `c` by rb.
        let [a, b, c] = trial;
        let q = end.q;
        let (la, lb) = (self.k1.mul_add(end.x, q), self.k2.mul_add(end.x, q));
        let inv = (la * lb).recip();
        let (ia, ib) = (lb * inv, la * inv);
        let (ra, rb) = (q * ia, q * ib);

        if JAC {
            // With the unit normal n, differentiating h = 1 and s = r s_tr gives
            //   dx (Σ w r n² + ρ slope) = Σ r n ds_tr - ρ e,   ρ = Σ r n²,
            //   ds = r ds_tr + n ((1 - r) (e + slope dx) - w r dx)
            // where e is the change of q at constant x.
            let one = S::splat(1.0);
            let (na, nb, nc) = (a * ia, b * ib, c * ib);
            let g = [ra * na, rb * nb, rb * nc];
            let ga = g[0] * na;
            let gb = g[1].mul_add(nb, g[2] * nc);
            let rho = ga + gb;
            let hard = self.k1.mul_add(ga, self.k2 * gb);
            let inv_den = rho.mul_add(end.slope, hard).recip();
            let (ea, eb) = (one - ra, one - rb);
            let (wa, wb) = (self.k1 * ra, self.k2 * rb);
            let xa = ea.mul_add(end.slope, S::splat(0.0) - wa);
            let xb = eb.mul_add(end.slope, S::splat(0.0) - wb);
            let of_law = self.law.gradient(&end);
            for j in 0..L::COUNT {
                let MisesDerivative { s: [ta, tb, tc], p } = d[j];
                let e = end.slope.mul_add(p, of_law[j]);
                let sum = g[0].mul_add(ta, g[1].mul_add(tb, g[2] * tc));
                let dx = rho.neg_mul_add(e, sum) * inv_den;
                let ca = ea.mul_add(e, xa * dx);
                let cb = eb.mul_add(e, xb * dx);
                d[j].s = [
                    S::select(plastic, ra.mul_add(ta, na * ca), ta),
                    S::select(plastic, rb.mul_add(tb, nb * cb), tb),
                    S::select(plastic, rb.mul_add(tc, nc * cb), tc),
                ];
                d[j].p = S::select(plastic, p + dx, p);
            }
        }

        st.s = [
            S::select(plastic, ra * a, a),
            S::select(plastic, rb * b, b),
            S::select(plastic, rb * c, c),
        ];
        st.p = S::select(plastic, end.p, st.p);
        st.q = S::select(plastic, q, st.q);
    }

    #[inline(always)]
    fn yields(&self, st: &Self::State, de: [S; NC]) -> S::Mask {
        // The arithmetic of `step`, for the same answer.
        let [a2, r2] = squares(self.trial(st, de));
        (a2 + r2).gt(st.q * st.q)
    }

    #[inline(always)]
    fn stress(&self, st: &Self::State) -> [S; NC] {
        st.s
    }

    #[inline(always)]
    fn plastic_strain(&self, st: &Self::State) -> S {
        st.p
    }

    #[inline(always)]
    fn weights(&self, w: [S; NC]) -> [S; NC] {
        w
    }

    #[inline(always)]
    fn values(&self, st: &Self::State) -> [S; NC] {
        st.s
    }

    #[inline(always)]
    fn derivative(&self, d: &Self::Derivatives, j: usize) -> [S; NC] {
        d[j].s
    }

    #[inline(always)]
    fn mean(&self, values: [S; NC]) -> S {
        values[0]
    }
}
