//! Plane-stress Yld2000-2D return mapping with isotropic hardening, many points at a time.
//!
//! The scalar reference is [`crate::constitutive::yld2000`], which also gives the sources.
//!
//! # The criterion without principal values
//! With `u = 3/2 (X1'' + X2'')`, `v = (X1'' - X2'') / 2` and an even exponent `a`, the
//! criterion depends on principal values only through squares, which are quadratic in
//! stress:
//!
//! ```text
//! seq^a = F = A^(a/2) / 2 + G(U, V)
//! A = (X1' - X2')²,  U = u²,  V = v²,  G = ((u + v)^a + (u - v)^a) / 2
//! ```
//!
//! For a = 6, `G = U³ + 15 U² V + 15 U V² + V³`. So `F` is a polynomial: no roots, no
//! powers, and nothing special about equal principal values. With the stress variables
//! `(a, b, c)` of the [von Mises kernel](super::kernel),
//!
//! ```text
//! A = l1² + 4/3 α7² c²,   u = l2,   V = l3² + 1/3 α8² c²
//! ```
//!
//! where `l1, l2, l3` are linear in `(a, b)` with six coefficients, themselves linear in
//! `α1..α6`. The kernel works with, and differentiates with respect to, these six and
//! `α7, α8`; [`chain`] goes back to `α1..α8`.
//!
//! # Newton iteration
//! The state is `z = K^(-1/2) (a, b, c)`, with the elastic stiffness `K`. As `seq` is
//! homogeneous of degree one, the plastic multiplier is the increment `x` of equivalent
//! plastic strain, and backward Euler reads
//!
//! ```text
//! z - z_tr + x n = 0,   seq(z) = Y(p + x),   n = d seq / dz
//! ```
//!
//! Newton solves for `z` and the position on the hardening law together. The second
//! derivative of `seq` is `F'' / (a F) seq - (a - 1) n n' / seq`; its second part only
//! needs `n . dz`, which the second equation gives, so the 3 x 3 matrix that remains is
//! `I + x F'' seq / (a F)`: symmetric, positive definite, inverted by cofactors.
//!
//! Where the point flowed before in about the same direction, the iteration starts from
//! its last stress, and otherwise from the trial stress scaled to the yield surface. A
//! step takes two to four iterations. Lanes which have not converged after [`MAX_ITER`] go
//! to the scalar reference, which cannot fail. A point which is NaN all the same makes the
//! virtual work NaN, which is reported as [`FastError::NotConverged`].
//!
//! # Derivatives
//! By implicit differentiation of the two equations at the solution.

use super::hardening::{End, LawVectors, MAX_LAW, TINY};
use super::hill::Law;
use super::kernel::{Material, MaterialVectors, SQRT_3};
use super::layout::NC;
use super::parameters::{Bounds, HardeningParameters};
use super::simd::{Portable, Simd};
use super::{
    Elasticity, FastError, LinearHardeningParams, LudwikParams, Parameters, SwiftParams, VoceParams,
};
use crate::constitutive::yld2000::{Yld2000, return_to_yield_surface};

/// Iterations before the scalar reference takes over.
const MAX_ITER: usize = 10;

/// Stop when the last Newton step changed the stress by less than this fraction. What is
/// left is about ten times its square, or up to a fiftieth of it after a step with the
/// matrix of the one before.
const STEP_TOL: f64 = 1e-5;

/// After a step below this fraction, the next one uses the same matrix.
const SMALL_STEP: f64 = 2e-3;

/// Series of the law are used up to this distance from their base during the iteration.
const FAR: f64 = 0.1;

/// Derivatives with respect to the criterion.
const SHAPE: usize = 8;
const MAX_NP: usize = MAX_LAW + SHAPE;

/// Largest number of lanes.
const MAX_LANES: usize = 8;

/// Material constants, in the form used by the kernel.
#[derive(Clone, Copy, Debug)]
pub struct Yld2000Constants<L, const A: usize> {
    law: L,
    elasticity: Elasticity,
    alphas: [f64; 8],
    /// `K^(1/2)` for `(a, b, c)`.
    root_k: [f64; NC],
    /// `l1, l2, l3` per unit of `z1, z2`.
    forms: [[f64; 2]; 3],
    /// Parts of `A` and `V` per unit of `z3²`.
    shear: [f64; 2],
}

/// Coefficients of `l1, l2, l3` per unit of `a` and `b`.
fn forms([a1, a2, a3, a4, a5, a6, _, _]: [f64; 8]) -> [[f64; 2]; 3] {
    [
        [(a1 - a2) / 3.0, -(a1 + a2) / SQRT_3],
        [
            (a3 + 2.0 * a4 + 2.0 * a5 + a6) / 6.0,
            (-a3 + 2.0 * a4 - 2.0 * a5 + a6) / (2.0 * SQRT_3),
        ],
        [
            (-a3 - 2.0 * a4 + 2.0 * a5 + a6) / 6.0,
            (a3 - 2.0 * a4 - 2.0 * a5 + a6) / (2.0 * SQRT_3),
        ],
    ]
}

/// Derivatives with respect to `α1..α8`, from those of the kernel.
fn chain(d: &[f64]) -> [f64; 8] {
    // `forms` is linear, so its columns are its values for unit parameters.
    let mut out = [0.0; 8];
    for (j, out) in out.iter_mut().enumerate().take(6) {
        let mut unit = [0.0; 8];
        unit[j] = 1.0;
        let columns = forms(unit);
        *out = columns.iter().flatten().zip(d).map(|(c, d)| c * d).sum();
    }
    (out[6], out[7]) = (d[6], d[7]);
    out
}

impl<L: Law, const A: usize> Yld2000Constants<L, A> {
    fn new(elasticity: Elasticity, law: L, alphas: [f64; 8]) -> Self {
        const { assert!(A == 6 || A == 8, "the exponent must be 6 or 8") };
        let Elasticity {
            youngs_modulus: e,
            poisson_ratio: nu,
        } = elasticity;
        let k2 = 1.5 * e / (1.0 + nu);
        let root_k = [(0.5 * e / (1.0 - nu)).sqrt(), k2.sqrt(), k2.sqrt()];
        let mut forms = forms(alphas);
        for form in &mut forms {
            form[0] *= root_k[0];
            form[1] *= root_k[1];
        }
        Self {
            law,
            elasticity,
            alphas,
            root_k,
            forms,
            shear: [
                4.0 / 3.0 * k2 * alphas[6] * alphas[6],
                k2 / 3.0 * alphas[7] * alphas[7],
            ],
        }
    }

    /// The return mapping of the scalar reference for one point, in the variables of the
    /// kernel: `z`, then the increment of plastic strain. NaN if the trial is not finite.
    #[cold]
    #[inline(never)]
    fn solve_safely(&self, trial: [f64; NC], p: f64) -> ([f64; NC], f64) {
        let Ok(criterion) = Yld2000::new(self.alphas, A as f64) else {
            return ([f64::NAN; NC], f64::NAN);
        };
        if !trial.iter().all(|v| v.is_finite()) || !p.is_finite() {
            return ([f64::NAN; NC], f64::NAN);
        }
        let k = self.root_k;
        let [a, b, c] = [trial[0] * k[0], trial[1] * k[1], trial[2] * k[2]];
        let stress = [a - b / SQRT_3, a + b / SQRT_3, c / SQRT_3];
        let law = self.law.splat::<Portable>();
        let zero = Portable::splat(0.0);
        let curve = |total: f64| {
            let base = law.base(law.variable(Portable::splat(total)), zero);
            let path = law.path(&base, zero, zero);
            let (q, dq, dx) = (path.q.first(), path.dq.first(), path.dx.first());
            (q, dq / dx.max(TINY))
        };
        let constants = (
            self.elasticity.youngs_modulus,
            self.elasticity.poisson_ratio,
        );
        let ([s11, s22, s12], x) = return_to_yield_surface(&criterion, constants, stress, p, curve);
        let z = [
            0.5 * (s11 + s22) / k[0],
            0.5 * SQRT_3 * (s22 - s11) / k[1],
            SQRT_3 * s12 / k[2],
        ];
        (z, x)
    }
}

impl<L: Law, const A: usize> Material for Yld2000Constants<L, A> {
    type Vectors<S: Simd> = Yld2000Vectors<S, L, A>;

    #[inline(always)]
    fn splat<S: Simd>(&self) -> Yld2000Vectors<S, L, A> {
        let c = &self.forms;
        let (e, nu) = (
            self.elasticity.youngs_modulus,
            self.elasticity.poisson_ratio,
        );
        let g = 0.5 * e / (1.0 + nu);
        let elastic = [0.5 * e / (1.0 - nu), SQRT_3 * g, SQRT_3 * g];
        let mut products = [[S::splat(0.0); 4]; 3];
        for (i, (k, l)) in [(0, 0), (0, 1), (1, 1)].into_iter().enumerate() {
            products[i] = [
                S::splat(c[0][k] * c[0][l]),
                S::splat(c[1][k] * c[1][l]),
                S::splat(c[2][k] * c[2][l]),
                S::splat(c[1][k] * c[2][l] + c[1][l] * c[2][k]),
            ];
        }
        let [m7, m8] = self.shear;
        Yld2000Vectors {
            source: *self,
            law: self.law.splat(),
            y0: S::splat(self.law.initial().0),
            stiff: [
                S::splat(elastic[0] / self.root_k[0]),
                S::splat(elastic[1] / self.root_k[1]),
                S::splat(elastic[2] / self.root_k[2]),
            ],
            root_k: [
                S::splat(self.root_k[0]),
                S::splat(self.root_k[1]),
                S::splat(self.root_k[2]),
            ],
            forms: [
                [S::splat(c[0][0]), S::splat(c[0][1])],
                [S::splat(c[1][0]), S::splat(c[1][1])],
                [S::splat(c[2][0]), S::splat(c[2][1])],
            ],
            products,
            shear: [S::splat(m7), S::splat(m8)],
            shear_2: [S::splat(m7 * m7), S::splat(m8 * m8)],
            shear_rates: [
                S::splat(2.0 * m7 / self.alphas[6]),
                S::splat(2.0 * m8 / self.alphas[7]),
            ],
        }
    }

    fn volume_rate(&self) -> f64 {
        2.0 * (1.0 - 2.0 * self.elasticity.poisson_ratio) / self.elasticity.youngs_modulus
    }
}

/// [`Yld2000Constants`] broadcast to vectors.
#[derive(Clone, Copy)]
pub struct Yld2000Vectors<S: Simd, L: Law, const A: usize> {
    source: Yld2000Constants<L, A>,
    law: L::Vectors<S>,
    y0: S,
    /// `z` per unit of the stored strains.
    stiff: [S; NC],
    root_k: [S; NC],
    forms: [[S; 2]; 3],
    /// Products of the coefficients in `forms` for the 11, 12 and 22 components of `F''`.
    products: [[S; 4]; 3],
    shear: [S; 2],
    shear_2: [S; 2],
    /// Derivatives of `shear` with respect to `α7` and `α8`.
    shear_rates: [S; 2],
}

/// Stress `z`, plastic strain and yield stress of one vector of points.
#[derive(Clone, Copy)]
pub struct Yld2000State<S> {
    z: [S; NC],
    p: S,
    q: S,
    /// Direction of plastic flow in the last step, of any length; zero if elastic.
    flow: [S; NC],
}

/// Derivative of `z` and the plastic strain with respect to one parameter.
#[derive(Clone, Copy)]
pub struct Yld2000Derivative<S> {
    z: [S; NC],
    p: S,
}

/// `F` and its derivatives with respect to its arguments.
#[derive(Clone, Copy)]
struct Terms<S> {
    l: [S; 3],
    /// `z3²`
    t: S,
    f: S,
    /// Derivatives with respect to `A`, `U`, `V`.
    fa: S,
    gu: S,
    gv: S,
    faa: S,
    guu: S,
    guv: S,
    gvv: S,
}

/// First derivatives of `F` with respect to `l1, l2, l3` and `z3`.
#[derive(Clone, Copy)]
struct Slopes<S> {
    l: [S; 3],
    /// That of `z3`, over `z3`.
    shear: S,
}

/// Second derivatives of `F` with respect to `l1, l2, l3` and `z3`.
#[derive(Clone, Copy)]
struct Curvatures<S> {
    /// 11, 22, 33 and 23.
    ll: [S; 4],
    /// Of `z3` and each `l`.
    lz: [S; 3],
    zz: S,
}

/// `(I + τ F'')^-1`, times `determinant`: 11, 12, 22, 13, 23, 33.
#[derive(Clone, Copy)]
struct Cofactors<S> {
    k: [S; 6],
    determinant: S,
}

impl<S: Simd> Cofactors<S> {
    #[inline(always)]
    fn times(&self, v: &[S; NC]) -> [S; NC] {
        let [k11, k12, k22, k13, k23, k33] = self.k;
        [
            k11.mul_add(v[0], k12.mul_add(v[1], k13 * v[2])),
            k12.mul_add(v[0], k22.mul_add(v[1], k23 * v[2])),
            k13.mul_add(v[0], k23.mul_add(v[1], k33 * v[2])),
        ]
    }
}

#[inline(always)]
fn dot<S: Simd>(a: &[S; NC], b: &[S; NC]) -> S {
    a[0].mul_add(b[0], a[1].mul_add(b[1], a[2] * b[2]))
}

/// `y^A`
#[inline(always)]
fn power<S: Simd, const A: usize>(y: S) -> S {
    let y2 = y * y;
    let y4 = y2 * y2;
    if A == 6 { y4 * y2 } else { y4 * y4 }
}

impl<S: Simd, L: Law, const A: usize> Yld2000Vectors<S, L, A> {
    #[inline(always)]
    fn squares(&self, z: &[S; NC]) -> ([S; 3], S, S, S, S) {
        let c = &self.forms;
        let l = [
            c[0][0].mul_add(z[0], c[0][1] * z[1]),
            c[1][0].mul_add(z[0], c[1][1] * z[1]),
            c[2][0].mul_add(z[0], c[2][1] * z[1]),
        ];
        let t = z[2] * z[2];
        let a = l[0].mul_add(l[0], self.shear[0] * t);
        let u = l[1] * l[1];
        let v = l[2].mul_add(l[2], self.shear[1] * t);
        (l, t, a, u, v)
    }

    /// `F` alone.
    #[inline(always)]
    fn value(&self, z: &[S; NC]) -> S {
        let (_, _, a, u, v) = self.squares(z);
        let half = S::splat(0.5);
        let a2 = a * a;
        let sum = u + v;
        let uv = u * v;
        if A == 6 {
            // (U + V)³ + 12 U V (U + V)
            let g = sum * sum.mul_add(sum, S::splat(12.0) * uv);
            (half * a).mul_add(a2, g)
        } else {
            // (U + V)⁴ + 24 U V (U + V)² + 16 U² V²
            let s2 = sum * sum;
            let g = s2.mul_add(S::splat(24.0).mul_add(uv, s2), S::splat(16.0) * uv * uv);
            (half * a2).mul_add(a2, g)
        }
    }

    /// The derivatives of `G` follow from the second ones, as it is homogeneous.
    #[inline(always)]
    fn terms(&self, z: &[S; NC]) -> Terms<S> {
        let (l, t, a, u, v) = self.squares(z);
        let a2 = a * a;
        if A == 6 {
            let thirty = S::splat(30.0);
            let six = S::splat(6.0);
            let guu = six.mul_add(u, thirty * v);
            let guv = thirty * (u + v);
            let gvv = six.mul_add(v, thirty * u);
            let half = S::splat(0.5);
            let gu = half * u.mul_add(guu, v * guv);
            let gv = half * u.mul_add(guv, v * gvv);
            let g = S::splat(1.0 / 3.0) * u.mul_add(gu, v * gv);
            Terms {
                l,
                t,
                f: (half * a).mul_add(a2, g),
                fa: S::splat(1.5) * a2,
                gu,
                gv,
                faa: S::splat(3.0) * a,
                guu,
                guv,
                gvv,
            }
        } else {
            let (u2, uv, v2) = (u * u, u * v, v * v);
            let (c12, c84, c140) = (S::splat(12.0), S::splat(84.0), S::splat(140.0));
            let (c168, c280) = (S::splat(168.0), S::splat(280.0));
            let guu = c12.mul_add(u2, c168.mul_add(uv, c140 * v2));
            let guv = c84.mul_add(u2 + v2, c280 * uv);
            let gvv = c140.mul_add(u2, c168.mul_add(uv, c12 * v2));
            let third = S::splat(1.0 / 3.0);
            let gu = third * u.mul_add(guu, v * guv);
            let gv = third * u.mul_add(guv, v * gvv);
            let g = S::splat(0.25) * u.mul_add(gu, v * gv);
            Terms {
                l,
                t,
                f: (S::splat(0.5) * a2).mul_add(a2, g),
                fa: S::splat(2.0) * a * a2,
                gu,
                gv,
                faa: S::splat(6.0) * a2,
                guu,
                guv,
                gvv,
            }
        }
    }

    #[inline(always)]
    fn slopes(&self, f: &Terms<S>) -> Slopes<S> {
        let two = S::splat(2.0);
        let (fa, gu, gv) = (two * f.fa, two * f.gu, two * f.gv);
        Slopes {
            l: [fa * f.l[0], gu * f.l[1], gv * f.l[2]],
            shear: self.shear[0].mul_add(fa, self.shear[1] * gv),
        }
    }

    #[inline(always)]
    fn curvatures(&self, z: &[S; NC], f: &Terms<S>, first: &Slopes<S>) -> Curvatures<S> {
        let [l1, l2, l3] = f.l;
        let two = S::splat(2.0);
        let four = S::splat(4.0);
        let (l1_4, l2_4, l3_4) = (four * l1, four * l2, four * l3);
        let (a1, u2, uv2, v3) = (l1_4 * f.faa, l2_4 * f.guu, l2_4 * f.guv, l3_4 * f.gvv);
        let (m7z, m8z) = (self.shear[0] * z[2], self.shear[1] * z[2]);
        Curvatures {
            ll: [
                a1.mul_add(l1, two * f.fa),
                u2.mul_add(l2, two * f.gu),
                v3.mul_add(l3, two * f.gv),
                uv2 * l3,
            ],
            lz: [a1 * m7z, uv2 * m8z, v3 * m8z],
            zz: (four * f.t).mul_add(
                self.shear_2[0].mul_add(f.faa, self.shear_2[1] * f.gvv),
                first.shear,
            ),
        }
    }

    /// `F'`
    #[inline(always)]
    fn gradient(&self, z: &[S; NC], d: &Slopes<S>) -> [S; NC] {
        let c = &self.forms;
        [
            d.l[0].mul_add(c[0][0], d.l[1].mul_add(c[1][0], d.l[2] * c[2][0])),
            d.l[0].mul_add(c[0][1], d.l[1].mul_add(c[1][1], d.l[2] * c[2][1])),
            d.shear * z[2],
        ]
    }

    /// `I + tau F''`, inverted.
    #[inline(always)]
    fn invert(&self, d: &Curvatures<S>, tau: S) -> Cofactors<S> {
        let c = &self.forms;
        let one = S::splat(1.0);
        let [p11, p12, p22] = &self.products;
        let ll = &d.ll;
        let h11 = ll[0].mul_add(
            p11[0],
            ll[1].mul_add(p11[1], ll[2].mul_add(p11[2], ll[3] * p11[3])),
        );
        let h12 = ll[0].mul_add(
            p12[0],
            ll[1].mul_add(p12[1], ll[2].mul_add(p12[2], ll[3] * p12[3])),
        );
        let h22 = ll[0].mul_add(
            p22[0],
            ll[1].mul_add(p22[1], ll[2].mul_add(p22[2], ll[3] * p22[3])),
        );
        let h13 = d.lz[0].mul_add(c[0][0], d.lz[1].mul_add(c[1][0], d.lz[2] * c[2][0]));
        let h23 = d.lz[0].mul_add(c[0][1], d.lz[1].mul_add(c[1][1], d.lz[2] * c[2][1]));
        let m11 = tau.mul_add(h11, one);
        let m22 = tau.mul_add(h22, one);
        let m33 = tau.mul_add(d.zz, one);
        let (m12, m13, m23) = (tau * h12, tau * h13, tau * h23);
        let k11 = m23.neg_mul_add(m23, m22 * m33);
        let k12 = m12.neg_mul_add(m33, m13 * m23);
        let k13 = m13.neg_mul_add(m22, m12 * m23);
        let k22 = m13.neg_mul_add(m13, m11 * m33);
        let k23 = m11.neg_mul_add(m23, m12 * m13);
        let k33 = m12.neg_mul_add(m12, m11 * m22);
        Cofactors {
            k: [k11, k12, k22, k13, k23, k33],
            determinant: m11.mul_add(k11, m12.mul_add(k12, m13 * k13)),
        }
    }

    /// Stress and point on the law where a plastic step from `st` with the trial stress
    /// `trial` ends. `over` is `F / Y^a` at the trial stress.
    #[inline(always)]
    fn solve(
        &self,
        trial: &[S; NC],
        over: S,
        st: &Yld2000State<S>,
        plastic: S::Mask,
    ) -> ([S; NC], End<S>) {
        let zero = S::splat(0.0);
        let one = S::splat(1.0);
        let half = S::splat(0.5);
        let inv_a = S::splat(1.0 / A as f64);
        let a_1 = S::splat((A - 1) as f64);
        let pade = S::splat((A - 1) as f64 / (2 * A) as f64);
        let law_power = <L::Vectors<S> as LawVectors<S>>::POWER;
        let near = S::splat(<L::Vectors<S> as LawVectors<S>>::NEAR);
        let far = S::splat(FAR);
        let tolerance = S::splat(STEP_TOL * STEP_TOL);
        let small = S::splat(SMALL_STEP * SMALL_STEP);

        // Start from the last stress if flow goes on in about the same direction. The
        // sine of the angle between them is then below 0.87.
        let jump = [trial[0] - st.z[0], trial[1] - st.z[1], trial[2] - st.z[2]];
        let along = dot(&jump, &st.flow);
        let sizes = dot(&jump, &jump) * dot(&st.flow, &st.flow);
        let flowing = S::and(along.gt(zero), (along * along).gt(S::splat(0.25) * sizes));
        let mut z = st.z;
        if S::any(S::and(plastic, S::select(flowing, zero, one).gt(half))) {
            let scale = (zero - inv_a * over.ln()).exp();
            z = [
                S::select(flowing, z[0], scale * trial[0]),
                S::select(flowing, z[1], scale * trial[1]),
                S::select(flowing, z[2], scale * trial[2]),
            ];
        }

        let mut base = self.law.start(st.p, st.q);
        let start = base.v;
        let mut d = zero;
        // The base at the start is a cheap one, too coarse for the result.
        let mut exact = !law_power;
        let mut cofactors = Cofactors {
            k: [zero; 6],
            determinant: one,
        };
        let mut inverse = one;
        // Whether the matrix of the last iteration is still good enough.
        let mut keep = false;
        for iteration in 0..MAX_ITER {
            let terms = self.terms(&z);
            let first = self.slopes(&terms);
            let gradient = self.gradient(&z, &first);
            let mut path = self.law.path(&base, d, st.p);
            // Equivalent stress by a rational approximation, exact to second order in the
            // distance from the yield surface.
            let ya = power::<S, A>(path.q);
            let distance = (terms.f - ya) * ya.recip_estimate();
            let excess = path.q * inv_a * distance * pade.mul_add(distance, one).recip_estimate();
            let q = path.q + excess;
            let to_n = inv_a * q * terms.f.recip();
            let n = [to_n * gradient[0], to_n * gradient[1], to_n * gradient[2]];
            if iteration == 0 {
                // Plastic strain from the linear problem with this normal.
                let nn = dot(&n, &n);
                let pull = n[0].mul_add(
                    trial[0] - z[0],
                    n[1].mul_add(trial[1] - z[1], n[2] * (trial[2] - z[2])),
                );
                d = pull * nn.mul_add(path.dx, path.dq).recip_estimate();
                if law_power {
                    let mut long = (d * base.inverse).gt(far);
                    if <L::Vectors<S> as LawVectors<S>>::BRACKET {
                        // No slope to speak of at zero plastic strain.
                        long = S::or(long, zero.gt(start - S::splat(TINY)));
                    }
                    if S::any(S::and(plastic, long)) {
                        // The return without hardening is the longest.
                        let longest = self.position(pull.mul_add(nn.recip(), st.p), st.p);
                        base = self.law.base(S::select(long, longest, start + d), st.p);
                        d = zero;
                        exact = true;
                    }
                }
                path = self.law.path(&base, d, st.p);
            }
            // The start is on the yield surface before the step.
            let short = q - path.q;
            let x = path.x;
            if !keep {
                let second = self.curvatures(&z, &terms, &first);
                cofactors = self.invert(&second, x * to_n);
                inverse = cofactors.determinant.recip_estimate();
            }
            let gap = [
                x.mul_add(n[0], z[0] - trial[0]),
                x.mul_add(n[1], z[1] - trial[1]),
                x.mul_add(n[2], z[2] - trial[2]),
            ];
            let w = cofactors.times(&n);
            let nw = dot(&n, &w) * inverse;
            let beta = a_1 * x * q.recip_estimate();
            let mu = beta.neg_mul_add(path.dq, path.dx);
            let numerator =
                short.mul_add(beta.neg_mul_add(nw, one), zero - dot(&w, &gap) * inverse);
            let dv = numerator * nw.mul_add(mu, path.dq).recip_estimate();
            let flow = mu.mul_add(dv, beta * short);
            let pull = [
                n[0].mul_add(flow, gap[0]),
                n[1].mul_add(flow, gap[1]),
                n[2].mul_add(flow, gap[2]),
            ];
            let dz = cofactors.times(&pull);
            z = [
                inverse.neg_mul_add(dz[0], z[0]),
                inverse.neg_mul_add(dz[1], z[1]),
                inverse.neg_mul_add(dz[2], z[2]),
            ];
            // No step leads below the plastic strain before.
            let v = base.v + d;
            let full = v + dv;
            let forward = full.gt(start);
            let next = S::select(forward, full, half * (start + v));
            d = next - base.v;

            // Written so that NaN counts as not converged.
            let change = inverse * inverse * dot(&dz, &dz);
            let mut done = S::and(forward, (tolerance * dot(&z, &z)).gt(change));
            let distance = (d * base.inverse).abs();
            if law_power {
                done = S::and(done, near.gt(distance));
            }
            let left = S::and(plastic, S::select(done, zero, one).gt(half));
            if exact && !S::any(left) {
                return (z, self.law.end(&base, d, st.p));
            }
            if law_power {
                let (limit, needed) = if iteration == 0 {
                    (far, false)
                } else {
                    (near, !exact)
                };
                if needed || S::any(S::and(plastic, distance.gt(limit))) {
                    base = self.law.base(next, st.p);
                    d = zero;
                    exact = true;
                }
            }
            // One more step with the same matrix gains three digits or so.
            let large = S::and(plastic, change.gt(small * dot(&z, &z)));
            keep = !keep && !S::any(large);
            if iteration + 1 == MAX_ITER {
                self.rescue(trial, st, left, &mut z, &mut base, &mut d);
            }
        }
        (z, self.law.end(&base, d, st.p))
    }

    /// Where a law reaches the plastic strain `total` from `p`: Ludwik counts from zero
    /// plastic strain, the others from the state before the step.
    #[inline(always)]
    fn position(&self, total: S, p: S) -> S {
        if <L::Vectors<S> as LawVectors<S>>::BRACKET {
            self.law.variable(total)
        } else {
            total - p
        }
    }

    /// Solve the lanes in `left` one by one with the scalar reference.
    #[inline(always)]
    fn rescue(
        &self,
        trial: &[S; NC],
        st: &Yld2000State<S>,
        left: S::Mask,
        z: &mut [S; NC],
        base: &mut super::hardening::Base<S>,
        d: &mut S,
    ) {
        let mut lanes = [[0.0; MAX_LANES]; 5];
        let old = [
            trial[0],
            trial[1],
            trial[2],
            st.p,
            S::select(left, S::splat(1.0), S::splat(0.0)),
        ];
        for (lanes, v) in lanes.iter_mut().zip(old) {
            // SAFETY: no backend has more than MAX_LANES lanes.
            unsafe { v.store(lanes.as_mut_ptr()) };
        }
        let mut out = [[0.0; MAX_LANES]; 4];
        for i in 0..S::LANES {
            if lanes[4][i] > 0.0 {
                let trial = [lanes[0][i], lanes[1][i], lanes[2][i]];
                let (z, x) = self.source.solve_safely(trial, lanes[3][i]);
                (out[0][i], out[1][i], out[2][i]) = (z[0], z[1], z[2]);
                out[3][i] = lanes[3][i] + x;
            }
        }
        // SAFETY: as above.
        let found = unsafe {
            [
                S::load(out[0].as_ptr()),
                S::load(out[1].as_ptr()),
                S::load(out[2].as_ptr()),
                S::load(out[3].as_ptr()),
            ]
        };
        for (z, found) in z.iter_mut().zip(found) {
            *z = S::select(left, found, *z);
        }
        let v = S::select(left, self.position(found[3], st.p), base.v + *d);
        *base = self.law.base(v, st.p);
        *d = S::splat(0.0);
    }
}

impl<S: Simd, L: Law, const A: usize> MaterialVectors<S> for Yld2000Vectors<S, L, A> {
    const NP: usize = L::COUNT + SHAPE;
    type State = Yld2000State<S>;
    type Derivatives = [Yld2000Derivative<S>; MAX_NP];

    #[inline(always)]
    fn start(&self) -> (Self::State, Self::Derivatives) {
        let zero = S::splat(0.0);
        let state = Yld2000State {
            z: [zero; NC],
            p: zero,
            q: self.y0,
            flow: [zero; NC],
        };
        let derivative = Yld2000Derivative {
            z: [zero; NC],
            p: zero,
        };
        (state, [derivative; MAX_NP])
    }

    #[inline(always)]
    fn step<const JAC: bool>(&self, st: &mut Self::State, d: &mut Self::Derivatives, de: [S; NC]) {
        let zero = S::splat(0.0);
        // Elastic predictor.
        let trial = [
            self.stiff[0].mul_add(de[0], st.z[0]),
            self.stiff[1].mul_add(de[1], st.z[1]),
            self.stiff[2].mul_add(de[2], st.z[2]),
        ];
        let f = self.value(&trial);
        let ya = power::<S, A>(st.q);
        let plastic = f.gt(ya);
        if !S::any(plastic) {
            // The trial state depends on the parameters exactly as the state before.
            st.z = trial;
            st.flow = [zero; NC];
            return;
        }
        let (z, end) = self.solve(&trial, f * ya.recip_estimate(), st, plastic);

        if JAC {
            let one = S::splat(1.0);
            let two = S::splat(2.0);
            let terms = self.terms(&z);
            let slopes = self.slopes(&terms);
            let second = self.curvatures(&z, &terms, &slopes);
            let first = self.gradient(&z, &slopes);
            let to_n = S::splat(1.0 / A as f64) * end.q * terms.f.recip();
            let n = [to_n * first[0], to_n * first[1], to_n * first[2]];
            let xn = end.x * to_n;
            let cofactors = self.invert(&second, xn);
            let inverse = cofactors.determinant.recip();
            let w = cofactors.times(&n);
            let w = [inverse * w[0], inverse * w[1], inverse * w[2]];
            // With B = (I + x F'' q / (a F))^-1, w = B n, β = (a - 1) x / q and e the
            // change of Y at constant x:
            //   dz = B r + w (β e + (β slope - 1) dx),   r = dz_tr - x dn at constant z
            //   dx (slope + n.w (1 - β slope)) = w.r + (β n.w - 1) e + dq at constant z
            let nw = dot(&n, &w);
            let beta = S::splat((A - 1) as f64) * end.x * end.q.recip();
            let of_dx = beta.mul_add(end.slope, zero - one);
            let of_e = beta.mul_add(nw, zero - one);
            let inv_den = nw.neg_mul_add(of_dx, end.slope).recip();

            // dF' and dF for the eight coefficients of the criterion.
            let c = &self.forms;
            let mut of_shape = [([zero; NC], zero); SHAPE];
            let s = [self.root_k[0] * z[0], self.root_k[1] * z[1]];
            let [l11, l22, l33, l23] = second.ll;
            let mixed = [
                [l11 * c[0][0], l11 * c[0][1], second.lz[0]],
                [
                    l22.mul_add(c[1][0], l23 * c[2][0]),
                    l22.mul_add(c[1][1], l23 * c[2][1]),
                    second.lz[1],
                ],
                [
                    l23.mul_add(c[1][0], l33 * c[2][0]),
                    l23.mul_add(c[1][1], l33 * c[2][1]),
                    second.lz[2],
                ],
            ];
            for i in 0..3 {
                for k in 0..2 {
                    let mut change = [s[k] * mixed[i][0], s[k] * mixed[i][1], s[k] * mixed[i][2]];
                    change[k] = slopes.l[i].mul_add(self.root_k[k], change[k]);
                    of_shape[2 * i + k] = (change, slopes.l[i] * s[k]);
                }
            }
            let [m7, m8] = self.shear;
            let [r7, r8] = self.shear_rates;
            let t = terms.t;
            let t2 = two * t;
            let along = r7 * t2 * terms.l[0] * terms.faa;
            of_shape[6] = (
                [
                    along * c[0][0],
                    along * c[0][1],
                    r7 * two * z[2] * (m7 * t).mul_add(terms.faa, terms.fa),
                ],
                r7 * t * terms.fa,
            );
            let (along_u, along_v) = (
                r8 * t2 * terms.l[1] * terms.guv,
                r8 * t2 * terms.l[2] * terms.gvv,
            );
            of_shape[7] = (
                [
                    along_u.mul_add(c[1][0], along_v * c[2][0]),
                    along_u.mul_add(c[1][1], along_v * c[2][1]),
                    r8 * two * z[2] * (m8 * t).mul_add(terms.gvv, terms.gv),
                ],
                r8 * t * terms.gv,
            );

            let of_law = self.law.gradient(&end);
            for j in 0..Self::NP {
                let Yld2000Derivative { z: before, p } = d[j];
                let mut e = end.slope * p;
                let mut r = before;
                let mut sum = zero;
                if j < L::COUNT {
                    e = e + of_law[j];
                } else {
                    let (change, df) = &of_shape[j - L::COUNT];
                    for i in 0..NC {
                        r[i] = xn.neg_mul_add(change[i], r[i]);
                    }
                    sum = to_n * *df;
                }
                let dx = of_e.mul_add(e, dot(&w, &r) + sum) * inv_den;
                let br = cofactors.times(&r);
                let flow = beta.mul_add(e, of_dx * dx);
                for i in 0..NC {
                    let value = inverse.mul_add(br[i], w[i] * flow);
                    d[j].z[i] = S::select(plastic, value, before[i]);
                }
                d[j].p = S::select(plastic, p + dx, p);
            }
        }

        for i in 0..NC {
            st.flow[i] = S::select(plastic, trial[i] - z[i], zero);
            st.z[i] = S::select(plastic, z[i], trial[i]);
        }
        st.p = S::select(plastic, end.p, st.p);
        st.q = S::select(plastic, end.q, st.q);
    }

    #[inline(always)]
    fn yields(&self, st: &Self::State, de: [S; NC]) -> S::Mask {
        // The arithmetic of `step`, for the same answer.
        let trial = [
            self.stiff[0].mul_add(de[0], st.z[0]),
            self.stiff[1].mul_add(de[1], st.z[1]),
            self.stiff[2].mul_add(de[2], st.z[2]),
        ];
        self.value(&trial).gt(power::<S, A>(st.q))
    }

    #[inline(always)]
    fn stress(&self, st: &Self::State) -> [S; NC] {
        self.weights(st.z)
    }

    #[inline(always)]
    fn plastic_strain(&self, st: &Self::State) -> S {
        st.p
    }

    #[inline(always)]
    fn weights(&self, w: [S; NC]) -> [S; NC] {
        [
            self.root_k[0] * w[0],
            self.root_k[1] * w[1],
            self.root_k[2] * w[2],
        ]
    }

    #[inline(always)]
    fn values(&self, st: &Self::State) -> [S; NC] {
        st.z
    }

    #[inline(always)]
    fn derivative(&self, d: &Self::Derivatives, j: usize) -> [S; NC] {
        d[j].z
    }

    #[inline(always)]
    fn mean(&self, z: [S; NC]) -> S {
        self.root_k[0] * z[0]
    }
}

// ------------------------------------------------------------------ parameters

/// Yld2000-2D with exponent `A`, 6 or 8, and a hardening law.
///
/// All ten or eleven values are free, which is **one too many**: `c alphas` with the law
/// `c Y(c p)` is the same material. For an identification of the hardening law use
/// [`Yld2000Rolling`], or hold one value with equal [`Bounds`](super::Bounds). With the
/// law held by bounds, all eight `alphas` are determinate.
///
/// `(α3, α4, α5, α6)` and `(2 α5, α6 / 2, α3 / 2, 2 α4)` are also the same material.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Yld2000Params<L, const A: usize = 6> {
    pub hardening: L,
    pub alphas: [f64; 8],
}

/// Yld2000-2D where the hardening law is the flow curve along the rolling direction
/// (equation 29 of the 2020 paper), which removes the redundancy.
///
/// The identified values are those of the law and `α2..α8`; `α1` follows from the
/// condition. It has a solution as long as `|4 α5 - α6| / 3` stays below `2^(1/A)`, about
/// 1.12, and little more is needed: a plain material has 1 there.
///
/// (Ratios to `α1` have no such limit, but make a curved valley of the cost in which the
/// optimiser creeps, as `α1` is among the least determined.)
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Yld2000Rolling<L, const A: usize = 6> {
    pub hardening: L,
    /// `α2..α8`
    pub others: [f64; 7],
}

/// A hardening law for [`Yld2000Params`] and [`Yld2000Rolling`].
pub trait Yld2000Law: HardeningParameters {
    #[doc(hidden)]
    type AllValues: Values;
    #[doc(hidden)]
    type RollingValues: Values;
    #[doc(hidden)]
    const ALL_NAMES: &'static [&'static str];
    #[doc(hidden)]
    const ROLLING_NAMES: &'static [&'static str];
    #[doc(hidden)]
    fn write(&self, out: &mut [f64]);
    #[doc(hidden)]
    fn read(values: &[f64]) -> Self;
    #[doc(hidden)]
    fn scaled(&self, c: f64) -> Self;
}

/// `[f64; N]`
pub trait Values:
    Copy
    + std::fmt::Debug
    + PartialEq
    + Send
    + Sync
    + AsRef<[f64]>
    + AsMut<[f64]>
    + std::ops::IndexMut<usize, Output = f64>
    + 'static
{
    #[doc(hidden)]
    const ZERO: Self;
}

impl<const N: usize> Values for [f64; N] {
    const ZERO: Self = [0.0; N];
}

macro_rules! yld2000_law {
    ($law:ident, $count:literal, [$($field:ident $name:literal),+], |$s:ident, $c:ident| $scaled:expr) => {
        impl Yld2000Law for $law {
            type AllValues = [f64; $count + 8];
            type RollingValues = [f64; $count + 7];
            const ALL_NAMES: &'static [&'static str] =
                &[$($name),+, "a1", "a2", "a3", "a4", "a5", "a6", "a7", "a8"];
            const ROLLING_NAMES: &'static [&'static str] = &[
                $($name),+, "a2", "a3", "a4", "a5", "a6", "a7", "a8",
            ];

            fn write(&self, out: &mut [f64]) {
                out[..$count].copy_from_slice(&[$(self.$field),+]);
            }

            fn read(values: &[f64]) -> Self {
                let mut values = values.iter().copied();
                $(let $field = values.next().unwrap_or(f64::NAN);)+
                Self { $($field),+ }
            }

            fn scaled(&self, $c: f64) -> Self {
                let $s = self;
                $scaled
            }
        }
    };
}

yld2000_law!(LinearHardeningParams, 2, [y0 "Y0", h "H"], |s, c| Self {
    y0: c * s.y0,
    h: c * c * s.h,
});
yld2000_law!(SwiftParams, 3, [k "K", epsilon_0 "e0", n "n"], |s, c| Self {
    k: c.powf(1.0 + s.n) * s.k,
    epsilon_0: s.epsilon_0 / c,
    n: s.n,
});
yld2000_law!(LudwikParams, 3, [y0 "Y0", k "K", n "n"], |s, c| Self {
    y0: c * s.y0,
    k: c.powf(1.0 + s.n) * s.k,
    n: s.n,
});

yld2000_law!(VoceParams, 3, [y0 "Y0", y_inf "Yinf", c "C"], |s, factor| Self {
    y0: factor * s.y0,
    y_inf: factor * s.y_inf,
    c: factor * s.c,
});

impl<L: Yld2000Law, const A: usize> Yld2000Params<L, A> {
    /// The yield criterion, for yield stresses and r-values against angle.
    pub fn criterion(&self) -> Result<Yld2000, FastError> {
        Yld2000::new(self.alphas, A as f64).map_err(|_| FastError::InvalidAlphas)
    }

    /// The same material with all `alphas` multiplied by `c`.
    pub fn rescaled(&self, c: f64) -> Self {
        Self {
            hardening: self.hardening.scaled(c),
            alphas: self.alphas.map(|a| c * a),
        }
    }

    /// The same material at the scale of [`Yld2000Rolling`].
    pub fn rolling(&self) -> Yld2000Rolling<L, A> {
        let c = 1.0 / along_rolling::<A>(self.alphas).0;
        Yld2000Rolling {
            hardening: self.hardening.scaled(c),
            others: std::array::from_fn(|i| c * self.alphas[i + 1]),
        }
    }
}

/// Equivalent stress for unit tension along the rolling direction, and its derivatives.
fn along_rolling<const A: usize>(alphas: [f64; 8]) -> (f64, [f64; 8]) {
    let a = A as i32;
    let rows: [[(usize, f64); 2]; 3] = [
        [(0, 2.0 / 3.0), (1, 1.0 / 3.0)],
        [(2, 2.0 / 3.0), (3, -2.0 / 3.0)],
        [(4, 4.0 / 3.0), (5, -1.0 / 3.0)],
    ];
    let terms = rows.map(|row| row.iter().map(|&(i, c)| c * alphas[i]).sum::<f64>());
    let q = (0.5 * terms.iter().map(|t| t.powi(a)).sum::<f64>()).powf(1.0 / A as f64);
    let mut slopes = [0.0; 8];
    for (row, term) in rows.iter().zip(terms) {
        for &(i, c) in row {
            slopes[i] = 0.5 * c * (term / q).powi(a - 1);
        }
    }
    (q, slopes)
}

impl<L: Yld2000Law, const A: usize> Yld2000Rolling<L, A> {
    /// All eight parameters. `α1` is NaN or negative if the condition has no solution.
    pub fn full(&self) -> Yld2000Params<L, A> {
        let [a2, a3, a4, a5, a6, a7, a8] = self.others;
        let a1 = 1.5 * self.first_term(a5) - 0.5 * a2;
        Yld2000Params {
            hardening: self.hardening,
            alphas: [a1, a2, a3, a4, a5, a6, a7, a8],
        }
    }

    /// `(2 α1 + α2) / 3` for a value of `α5`.
    fn first_term(&self, a5: f64) -> f64 {
        let [_, a3, a4, _, a6, _, _] = self.others;
        let rest = (2.0 * (a3 - a4) / 3.0).powi(A as i32) + ((4.0 * a5 - a6) / 3.0).powi(A as i32);
        (2.0 - rest).powf(1.0 / A as f64)
    }
}

impl<L: Yld2000Law, const A: usize> Parameters for Yld2000Params<L, A> {
    type Values = L::AllValues;
    type Material = Yld2000Constants<L, A>;

    const NAMES: &'static [&'static str] = L::ALL_NAMES;

    fn values(&self) -> L::AllValues {
        let mut values = L::AllValues::ZERO;
        self.hardening.write(values.as_mut());
        values.as_mut()[L::COUNT..].copy_from_slice(&self.alphas);
        values
    }

    fn from_values(values: L::AllValues) -> Self {
        let (law, alphas) = values.as_ref().split_at(L::COUNT);
        Self {
            hardening: L::read(law),
            alphas: std::array::from_fn(|i| alphas[i]),
        }
    }

    fn material(&self, elasticity: Elasticity) -> Result<Yld2000Constants<L, A>, FastError> {
        self.hardening.check()?;
        self.criterion()?;
        Ok(Yld2000Constants::new(
            elasticity,
            self.hardening,
            self.alphas,
        ))
    }

    fn chain(&self, derivatives: &mut L::AllValues) {
        let shape = &mut derivatives.as_mut()[L::COUNT..];
        let alphas = chain(shape);
        shape.copy_from_slice(&alphas);
    }

    fn may_vanish(index: usize) -> bool {
        index < L::COUNT && <L as HardeningParameters>::may_vanish(index)
    }

    fn bent_step(&self, trial: Self, bounds: Option<&Bounds<Self>>) -> Self {
        let bounds = bounds.map(|b| b.map(|m| m.hardening));
        Self {
            hardening: self.hardening.bent_step(trial.hardening, bounds.as_ref()),
            ..trial
        }
    }

    fn repaired(self) -> Self {
        Self {
            hardening: self.hardening.repaired(),
            ..self
        }
    }
}

impl<L: Yld2000Law, const A: usize> Parameters for Yld2000Rolling<L, A> {
    type Values = L::RollingValues;
    type Material = Yld2000Constants<L, A>;

    const NAMES: &'static [&'static str] = L::ROLLING_NAMES;
    const KERNEL_DERIVATIVES: usize = L::ALL_NAMES.len();

    fn values(&self) -> L::RollingValues {
        let mut values = L::RollingValues::ZERO;
        self.hardening.write(values.as_mut());
        values.as_mut()[L::COUNT..].copy_from_slice(&self.others);
        values
    }

    fn from_values(values: L::RollingValues) -> Self {
        let (law, others) = values.as_ref().split_at(L::COUNT);
        Self {
            hardening: L::read(law),
            others: std::array::from_fn(|i| others[i]),
        }
    }

    fn material(&self, elasticity: Elasticity) -> Result<Yld2000Constants<L, A>, FastError> {
        self.full().material(elasticity)
    }

    fn chain(&self, _derivatives: &mut L::RollingValues) {}

    fn reduce(&self, kernel: &[f64]) -> L::RollingValues {
        let (law, shape) = kernel.split_at(L::COUNT);
        let of_alphas = chain(shape);
        // Along the condition q(alphas) = 1.
        let (_, slopes) = along_rolling::<A>(self.full().alphas);
        let mut out = L::RollingValues::ZERO;
        let (law_out, others_out) = out.as_mut().split_at_mut(L::COUNT);
        law_out.copy_from_slice(law);
        for (i, out) in others_out.iter_mut().enumerate() {
            *out = of_alphas[i + 1] - of_alphas[0] * slopes[i + 1] / slopes[0];
        }
        out
    }

    fn may_vanish(index: usize) -> bool {
        index < L::COUNT && <L as HardeningParameters>::may_vanish(index)
    }

    fn bent_step(&self, trial: Self, bounds: Option<&Bounds<Self>>) -> Self {
        let bounds = bounds.map(|b| b.map(|m| m.hardening));
        Self {
            hardening: self.hardening.bent_step(trial.hardening, bounds.as_ref()),
            ..trial
        }
    }

    /// If the condition has no solution with a positive `α1`, moves `α3` towards `α4` and
    /// lowers `α5`, then `α2`, until it has one.
    fn repaired(self) -> Self {
        let mut out = Self {
            hardening: self.hardening.repaired(),
            ..self
        };
        let [_, a3, a4, a5, a6, _, _] = self.others;
        let first_term = self.first_term(a5);
        if first_term.is_nan() || first_term < 0.5 {
            // The two powers together stay below 1.8 of the 2 there are.
            let largest = if A == 6 { 1.09 } else { 1.07 };
            out.others[1] = a4 + (a3 - a4).clamp(-1.05, 1.05);
            out.others[3] = a5.min((3.0 * largest + a6) / 4.0);
        }
        out.others[0] = out.others[0].min(2.9 * out.first_term(out.others[3]));
        out
    }
}
