//! Plane-stress Hill48 return mapping with isotropic hardening, many points at a time.
//!
//! The scalar reference is [`crate::constitutive::hill_plasticity`].
//!
//! # Formulation
//! With the stress variables `s = (a, b, c)` of the [von Mises kernel](super::kernel),
//! elasticity is `diag(k1, k2, k2)` and the equivalent stress is `q² = s' M s`. The
//! return mapping for an equivalent plastic strain increment `x` is
//! `(I + x / q K M) s = s_tr`. With the eigenvectors `V` and eigenvalues `w` of
//! `K^(1/2) M K^(1/2)`, the variables
//!
//! ```text
//! y = T s,   T = w^(1/2) V' K^(-1/2)
//! ```
//!
//! make both diagonal at once: `q² = y1² + y2² + y3²` and `y_i = y_tr,i q / (q + w_i x)`.
//! Shear does not couple. For isotropic parameters `T = I` and `w = (k1, k2, k2)`,
//! the von Mises kernel. The state is kept in `y`, so `T` only acts on strain
//! increments and virtual-field weights.
//!
//! # Newton iteration
//! The condition is `h = Σ y_tr,i² / L_i² = 1`, with `L_i = q + w_i x`. The function
//! `h^(-1/2)` of the `L_i` is a power mean, hence concave and increasing in them. With
//! a concave law, so is each `L_i` in `x`, and Newton on `h^(-1/2) = 1` rises
//! monotonically to the only root from `x = 0`. Ludwik walks in another variable, in
//! which `L_i` is convex, and keeps bounds.
//!
//! # Derivatives
//! `T` depends on the parameters. It is held at its value for the current ones: with
//! `y = T s` for fixed `T`, a change `dM` of the criterion becomes `N = T^-T dM T^-1`
//! in `y`, and implicit differentiation at the solution needs no derivative of the
//! eigenvectors. The kernel differentiates with respect to the parameters of the
//! hardening law at constant `M`, and to `R22`, `R33` and `R12`.
//! [`HillConstants::chain`] turns these into derivatives with respect to the yield
//! stresses, and adds the part of the law which acts through `s11 = Y(0)`.

use std::fmt::Debug;

use super::hardening::{End, LawVectors, MAX_LAW, Path};
use super::kernel::{Material, MaterialVectors, SQRT_3};
use super::layout::NC;
use super::simd::Simd;
use crate::constitutive::hill_plasticity::HillCoefficients;

const MAX_ITER: usize = 60;

/// Most derivatives: a hardening law, and `R22`, `R33`, `R12`.
const MAX_NP: usize = MAX_LAW + 3;

/// A hardening law with its parameters.
pub trait Law: Copy + Debug + Send + Sync {
    /// Number of parameters.
    const COUNT: usize;
    type Vectors<S: Simd>: LawVectors<S>;

    fn splat<S: Simd>(&self) -> Self::Vectors<S>;
    /// `Y(0)`, and its derivatives with respect to the parameters.
    fn initial(&self) -> (f64, [f64; MAX_LAW]);
}

/// Material constants, in the form used by the kernel.
#[derive(Clone, Copy, Debug)]
pub struct HillConstants<L> {
    law: L,
    /// Initial yield stress of the law.
    y0: f64,
    /// `y` per unit of the stored strains, and of shear.
    stiff: [[f64; 2]; 2],
    stiff_shear: f64,
    /// `T^-1`: `(a, b)` per unit of `(y1, y2)`, and `c` per unit of `y3`.
    inverse: [[f64; 2]; 2],
    inverse_shear: f64,
    /// `w`
    rates: [f64; NC],
    /// `R22` changes `q²` by `(s22_direction . y)²`.
    s22_direction: [f64; 2],
    /// `N` for `R33`: 11, 22 and 12.
    r33_form: [f64; 3],
    /// `N` for `R12`.
    r12_form: f64,
    volume_rate: f64,
}

impl<L: Law> HillConstants<L> {
    /// `r` must be convex, with `s11 = Y(0)`.
    pub fn new(e: f64, nu: f64, law: L, r: HillCoefficients) -> Self {
        let k1 = 0.5 * e / (1.0 - nu);
        let g = 0.5 * e / (1.0 + nu);
        let k2 = 3.0 * g;
        let m_aa = r.r11 + r.r22 - r.r33;
        let m_bb = (r.r11 + r.r22 + r.r33) / 3.0;
        let m_ab = (r.r22 - r.r11) / SQRT_3;
        let m_cc = r.r12 / 3.0;

        // Jacobi rotation to V = [[c, s], [-s, c]].
        let (a11, a22, a12) = (k1 * m_aa, k2 * m_bb, (k1 * k2).sqrt() * m_ab);
        let t = if a12 == 0.0 {
            0.0
        } else {
            let tau = (a22 - a11) / (2.0 * a12);
            tau.signum() / (tau.abs() + tau.hypot(1.0))
        };
        let c = 1.0 / t.hypot(1.0);
        let s = t * c;
        let v = [[c, s], [-s, c]];
        let rates = [a11 - t * a12, a22 + t * a12, k2 * m_cc];

        let root_k = [k1.sqrt(), k2.sqrt()];
        let root_w = [rates[0].sqrt(), rates[1].sqrt()];
        let elastic = [k1, SQRT_3 * g];
        let pairs = [[(0, 0), (0, 1)], [(1, 0), (1, 1)]];
        let stiff = pairs.map(|row| row.map(|(i, j)| root_w[i] * v[j][i] / root_k[j] * elastic[j]));
        let inverse = pairs.map(|row| row.map(|(j, i)| root_k[j] * v[j][i] / root_w[i]));
        let [[a1, a2], [b1, b2]] = inverse;
        Self {
            law,
            y0: law.initial().0,
            stiff,
            stiff_shear: m_cc.sqrt() * elastic[1],
            inverse,
            inverse_shear: 1.0 / m_cc.sqrt(),
            rates,
            s22_direction: [a1 + b1 / SQRT_3, a2 + b2 / SQRT_3],
            r33_form: [
                b1 * b1 / 3.0 - a1 * a1,
                b2 * b2 / 3.0 - a2 * a2,
                b1 * b2 / 3.0 - a1 * a2,
            ],
            r12_form: 1.0 / r.r12,
            volume_rate: 2.0 * (1.0 - 2.0 * nu) / e,
        }
    }

    /// Derivatives with respect to `[law..., s22, s33, s12]`, from those of the kernel.
    pub fn chain(law: &L, r: HillCoefficients, s22: f64, s33: f64, s12: f64, d: &mut [f64]) {
        let (y0, gradient) = law.initial();
        let r_thickness = (y0 / s33).powi(2);
        let (law_part, r_part) = d.split_at_mut(L::COUNT);
        let [d22, d33, d12] = [r_part[0], r_part[1], r_part[2]];
        // R33 = 1 + R22 - (Y0 / s33)²
        let of_y0 = 2.0 / y0 * (r.r22 * (d22 + d33) - r_thickness * d33 + r.r12 * d12);
        for (d, g) in law_part.iter_mut().zip(gradient) {
            *d += g * of_y0;
        }
        r_part[0] = -2.0 * r.r22 / s22 * (d22 + d33);
        r_part[1] = 2.0 * r_thickness / s33 * d33;
        r_part[2] = -2.0 * r.r12 / s12 * d12;
    }
}

impl<L: Law> Material for HillConstants<L> {
    type Vectors<S: Simd> = HillVectors<S, L>;

    #[inline(always)]
    fn splat<S: Simd>(&self) -> HillVectors<S, L> {
        HillVectors {
            law: self.law.splat(),
            y0: S::splat(self.y0),
            stiff: [
                [S::splat(self.stiff[0][0]), S::splat(self.stiff[0][1])],
                [S::splat(self.stiff[1][0]), S::splat(self.stiff[1][1])],
            ],
            stiff_shear: S::splat(self.stiff_shear),
            inverse: [
                [S::splat(self.inverse[0][0]), S::splat(self.inverse[0][1])],
                [S::splat(self.inverse[1][0]), S::splat(self.inverse[1][1])],
            ],
            inverse_shear: S::splat(self.inverse_shear),
            rates: [
                S::splat(self.rates[0]),
                S::splat(self.rates[1]),
                S::splat(self.rates[2]),
            ],
            fastest: S::splat(self.rates[0].max(self.rates[1]).max(self.rates[2])),
            // A little more, for the estimated root which it multiplies.
            inv_slowest: S::splat(1.001 / self.rates[0].min(self.rates[1]).min(self.rates[2])),
            s22_direction: [
                S::splat(self.s22_direction[0]),
                S::splat(self.s22_direction[1]),
            ],
            r33_form: [
                S::splat(self.r33_form[0]),
                S::splat(self.r33_form[1]),
                S::splat(self.r33_form[2]),
            ],
            r12_form: S::splat(self.r12_form),
        }
    }

    fn volume_rate(&self) -> f64 {
        self.volume_rate
    }
}

/// [`HillConstants`] broadcast to vectors.
#[derive(Clone, Copy)]
pub struct HillVectors<S: Simd, L: Law> {
    law: L::Vectors<S>,
    y0: S,
    stiff: [[S; 2]; 2],
    stiff_shear: S,
    inverse: [[S; 2]; 2],
    inverse_shear: S,
    rates: [S; NC],
    /// Largest of `rates`, and inverse of the smallest.
    fastest: S,
    inv_slowest: S,
    s22_direction: [S; 2],
    r33_form: [S; 3],
    r12_form: S,
}

/// Stress `y`, plastic strain and yield stress of one vector of points.
#[derive(Clone, Copy)]
pub struct HillState<S> {
    y: [S; NC],
    p: S,
    q: S,
}

/// Derivative of `y` and the plastic strain with respect to one parameter.
#[derive(Clone, Copy)]
pub struct HillDerivative<S> {
    y: [S; NC],
    p: S,
}

impl<S: Simd, L: Law> HillVectors<S, L> {
    /// Point on the law where a plastic step from `st` with trial stress squares `y2`
    /// (sum `q2`) ends.
    #[inline(always)]
    fn solve(&self, y2: [S; NC], q2: S, st: &HillState<S>, plastic: S::Mask) -> End<S> {
        let w = self.rates;
        let half = S::splat(0.5);
        let tolerance = S::splat(<L::Vectors<S> as LawVectors<S>>::STEP_TOL);
        let bracket = <L::Vectors<S> as LawVectors<S>>::BRACKET;

        // At the start all L are equal to the yield stress, which simplifies Newton.
        let (start, path) = self.law.begin(st.p, st.q);
        let rate = y2[0].mul_add(
            w[0].mul_add(path.dx, path.dq),
            y2[1].mul_add(
                w[1].mul_add(path.dx, path.dq),
                y2[2] * w[2].mul_add(path.dx, path.dq),
            ),
        );
        let excess = q2.sqrt_estimate() - st.q;
        let mut v = start + q2 * excess * rate.recip_estimate();
        let (mut low, mut high) = (start, v);
        if bracket {
            // The return would be longest with the slowest rate and no hardening.
            let longest = self
                .inv_slowest
                .mul_add(excess + S::splat(1e-3) * st.q, st.p);
            high = self.law.variable(longest);
            v = S::select(v.gt(high), high, v);
        }
        for _ in 0..MAX_ITER {
            let Path { x, dx, q, dq } = self.law.at(v, st.p);
            let (l1, l2, l3) = (w[0].mul_add(x, q), w[1].mul_add(x, q), w[2].mul_add(x, q));
            let (c1, c2, c3) = (l2 * l3, l1 * l3, l1 * l2);
            let product = c3 * l3;
            let (t1, t2, t3) = (y2[0] * c1 * c1, y2[1] * c2 * c2, y2[2] * c3 * c3);
            // h = n / product², and `rate` is -h'/2 product³.
            let n = t1 + t2 + t3;
            let rate = (t1 * c1).mul_add(
                w[0].mul_add(dx, dq),
                (t2 * c2).mul_add(w[1].mul_add(dx, dq), t3 * c3 * w[2].mul_add(dx, dq)),
            );
            // Newton step: n (sqrt(n) - product) / rate, written so that the
            // estimates only scale it.
            let excess = product.neg_mul_add(product, n);
            let den = (n.sqrt_estimate() + product) * rate;
            let step = n * excess * den.recip_estimate();
            let large = (step.abs() * self.fastest.mul_add(dx, dq)).gt(tolerance * q);
            let mut next = v + step;
            if bracket {
                let left = excess.gt(S::splat(0.0));
                low = S::select(left, v, low);
                high = S::select(left, high, v);
                let middle = half * (low + high);
                next = S::select(S::and(large, next.gt(high)), middle, next);
                next = S::select(S::and(large, low.gt(next)), middle, next);
            }
            v = next;
            if !S::any(S::and(plastic, large)) {
                break;
            }
        }
        self.law.end(v, st.p)
    }
}

impl<S: Simd, L: Law> MaterialVectors<S> for HillVectors<S, L> {
    const NP: usize = L::COUNT + 3;
    type State = HillState<S>;
    type Derivatives = [HillDerivative<S>; MAX_NP];

    #[inline(always)]
    fn start(&self) -> (Self::State, Self::Derivatives) {
        let zero = S::splat(0.0);
        let state = HillState {
            y: [zero; NC],
            p: zero,
            q: self.y0,
        };
        let derivative = HillDerivative {
            y: [zero; NC],
            p: zero,
        };
        (state, [derivative; MAX_NP])
    }

    #[inline(always)]
    fn step<const JAC: bool>(&self, st: &mut Self::State, d: &mut Self::Derivatives, de: [S; NC]) {
        // Elastic predictor.
        let [[k11, k12], [k21, k22]] = self.stiff;
        let y = [
            k11.mul_add(de[0], k12.mul_add(de[1], st.y[0])),
            k21.mul_add(de[0], k22.mul_add(de[1], st.y[1])),
            self.stiff_shear.mul_add(de[2], st.y[2]),
        ];
        let y2 = [y[0] * y[0], y[1] * y[1], y[2] * y[2]];
        let q2 = y2[0] + y2[1] + y2[2];
        let plastic = q2.gt(st.q * st.q);
        if !S::any(plastic) {
            // As the state before, the trial state depends on the parameters through
            // the elastic strain alone, so the derivatives stay the same too.
            st.y = y;
            return;
        }
        let end = self.solve(y2, q2, st, plastic);

        // Return to the yield surface: y = r y_tr.
        let w = self.rates;
        let (l1, l2, l3) = (
            w[0].mul_add(end.x, end.q),
            w[1].mul_add(end.x, end.q),
            w[2].mul_add(end.x, end.q),
        );
        let l12 = l1 * l2;
        let inv = (l12 * l3).recip();
        let inv3 = inv * l3;
        let (i1, i2, i3) = (l2 * inv3, l1 * inv3, l12 * inv);
        let q = end.q;
        let r = [q * i1, q * i2, q * i3];

        if JAC {
            // The unit normal, and sums of it. Derived in the module documentation:
            //   dx (Σ w r n² + ρ slope) = Σ r n dy_tr + q Σ (r - 1/2) n (N n) - ρ e
            // with ρ = Σ r n², and e the change of q at constant x.
            let zero = S::splat(0.0);
            let one = S::splat(1.0);
            let half = S::splat(0.5);
            let n = [y[0] * i1, y[1] * i2, y[2] * i3];
            let g = [r[0] * n[0], r[1] * n[1], r[2] * n[2]];
            let rho = g[0].mul_add(n[0], g[1].mul_add(n[1], g[2] * n[2]));
            let wg = [w[0] * g[0], w[1] * g[1], w[2] * g[2]];
            let hard = wg[0].mul_add(n[0], wg[1].mul_add(n[1], wg[2] * n[2]));
            let inv_den = rho.mul_add(end.slope, hard).recip();
            // dy = r dy_tr - (1 - r) q (N n) + n ((1 - r) e + ((1 - r) slope - w r) dx)
            let lost = [one - r[0], one - r[1], one - r[2]];
            let of_e = [n[0] * lost[0], n[1] * lost[1], n[2] * lost[2]];
            let of_x = [
                of_e[0].mul_add(end.slope, zero - wg[0]),
                of_e[1].mul_add(end.slope, zero - wg[1]),
                of_e[2].mul_add(end.slope, zero - wg[2]),
            ];
            // N n q, for the three coefficients of the criterion.
            let along = q * self.s22_direction[0].mul_add(n[0], self.s22_direction[1] * n[1]);
            let [f11, f22, f12] = self.r33_form;
            let of_r = [
                [
                    along * self.s22_direction[0],
                    along * self.s22_direction[1],
                    zero,
                ],
                [
                    q * f11.mul_add(n[0], f12 * n[1]),
                    q * f12.mul_add(n[0], f22 * n[1]),
                    zero,
                ],
                [zero, zero, q * self.r12_form * n[2]],
            ];
            let excess = [
                n[0] * (r[0] - half),
                n[1] * (r[1] - half),
                n[2] * (r[2] - half),
            ];
            let of_law = self.law.gradient(&end);
            for j in 0..Self::NP {
                let HillDerivative { y: t, p } = d[j];
                let mut e = end.slope * p;
                let mut sum = g[0].mul_add(t[0], g[1].mul_add(t[1], g[2] * t[2]));
                let mut new = [r[0] * t[0], r[1] * t[1], r[2] * t[2]];
                if j < L::COUNT {
                    e = e + of_law[j];
                } else {
                    let form = &of_r[j - L::COUNT];
                    // Shear and the normal components do not couple.
                    if j - L::COUNT < 2 {
                        sum = excess[0].mul_add(form[0], excess[1].mul_add(form[1], sum));
                        new[0] = lost[0].neg_mul_add(form[0], new[0]);
                        new[1] = lost[1].neg_mul_add(form[1], new[1]);
                    } else {
                        sum = excess[2].mul_add(form[2], sum);
                        new[2] = lost[2].neg_mul_add(form[2], new[2]);
                    }
                }
                let dx = rho.neg_mul_add(e, sum) * inv_den;
                for c in 0..NC {
                    let value = of_e[c].mul_add(e, of_x[c].mul_add(dx, new[c]));
                    d[j].y[c] = S::select(plastic, value, t[c]);
                }
                d[j].p = S::select(plastic, p + dx, p);
            }
        }

        st.y = [
            S::select(plastic, r[0] * y[0], y[0]),
            S::select(plastic, r[1] * y[1], y[1]),
            S::select(plastic, r[2] * y[2], y[2]),
        ];
        st.p = S::select(plastic, end.p, st.p);
        st.q = S::select(plastic, q, st.q);
    }

    #[inline(always)]
    fn stress(&self, st: &Self::State) -> [S; NC] {
        let [[a1, a2], [b1, b2]] = self.inverse;
        [
            a1.mul_add(st.y[0], a2 * st.y[1]),
            b1.mul_add(st.y[0], b2 * st.y[1]),
            self.inverse_shear * st.y[2],
        ]
    }

    #[inline(always)]
    fn plastic_strain(&self, st: &Self::State) -> S {
        st.p
    }

    #[inline(always)]
    fn weights(&self, w: [S; NC]) -> [S; NC] {
        let [[a1, a2], [b1, b2]] = self.inverse;
        [
            a1.mul_add(w[0], b1 * w[1]),
            a2.mul_add(w[0], b2 * w[1]),
            self.inverse_shear * w[2],
        ]
    }

    #[inline(always)]
    fn values(&self, st: &Self::State) -> [S; NC] {
        st.y
    }

    #[inline(always)]
    fn derivative(&self, d: &Self::Derivatives, j: usize) -> [S; NC] {
        d[j].y
    }

    #[inline(always)]
    fn mean(&self, y: [S; NC]) -> S {
        self.inverse[0][0].mul_add(y[0], self.inverse[0][1] * y[1])
    }
}
