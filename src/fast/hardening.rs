//! Hardening laws in the vector kernel.
//!
//! The return mapping finds the point on a law where the consistency condition holds.
//! A law chooses the variable `v` in which it walks there: the plastic strain
//! increment `x` itself, or for Ludwik `P^n`, in which the infinite slope of the law
//! at zero plastic strain disappears.
//!
//! All laws must be concave and increasing in plastic strain, on which the
//! convergence of the Newton iteration rests (see [`super::hill`]).

use super::simd::Simd;

/// Most parameters of a law.
pub const MAX_LAW: usize = 3;

/// Smallest plastic strain in the derivatives. With Ludwik hardening a point can
/// yield by 1e-50, or by nothing at all, where the slope is infinite.
const TINY: f64 = 1e-150;

/// A point on the law reached from plastic strain `p`, and its rates along `v`.
#[derive(Clone, Copy)]
pub struct Path<S> {
    /// Plastic strain increment.
    pub x: S,
    pub dx: S,
    /// Yield stress.
    pub q: S,
    pub dq: S,
}

/// The law at the end of a step.
#[derive(Clone, Copy)]
pub struct End<S> {
    /// Plastic strain increment, total and yield stress.
    pub x: S,
    pub p: S,
    pub q: S,
    /// Hardening modulus `dY/dp`.
    pub slope: S,
}

/// Vector form of a law. Lanes which stay elastic may give NaN.
pub trait LawVectors<S: Simd>: Copy {
    /// Newton stops once a step changes stress by less than this fraction.
    const STEP_TOL: f64;
    /// Whether the iteration needs bounds on `v`.
    const BRACKET: bool;

    /// Where the iteration starts: `v`, and the point there. `q = Y(p)`.
    fn begin(&self, p: S, q: S) -> (S, Path<S>);
    fn at(&self, v: S, p: S) -> Path<S>;
    /// `v` at total plastic strain `total`.
    fn variable(&self, total: S) -> S;
    fn end(&self, v: S, p: S) -> End<S>;
    /// Derivatives of `Y` with respect to the parameters at constant plastic strain.
    fn gradient(&self, end: &End<S>) -> [S; MAX_LAW];
}

/// `Y = y0 + h p`
#[derive(Clone, Copy)]
pub struct LinearVectors<S> {
    y0: S,
    h: S,
}

impl<S: Simd> LinearVectors<S> {
    #[inline(always)]
    pub fn new(y0: f64, h: f64) -> Self {
        Self {
            y0: S::splat(y0),
            h: S::splat(h),
        }
    }
}

impl<S: Simd> LawVectors<S> for LinearVectors<S> {
    const STEP_TOL: f64 = 1e-4;
    const BRACKET: bool = false;

    #[inline(always)]
    fn begin(&self, p: S, q: S) -> (S, Path<S>) {
        let _ = p;
        let zero = S::splat(0.0);
        let path = Path {
            x: zero,
            dx: S::splat(1.0),
            q,
            dq: self.h,
        };
        (zero, path)
    }

    #[inline(always)]
    fn at(&self, v: S, p: S) -> Path<S> {
        Path {
            x: v,
            dx: S::splat(1.0),
            q: self.h.mul_add(p + v, self.y0),
            dq: self.h,
        }
    }

    #[inline(always)]
    fn variable(&self, total: S) -> S {
        total
    }

    #[inline(always)]
    fn end(&self, v: S, p: S) -> End<S> {
        End {
            x: v,
            p: p + v,
            q: self.h.mul_add(p + v, self.y0),
            slope: self.h,
        }
    }

    #[inline(always)]
    fn gradient(&self, end: &End<S>) -> [S; MAX_LAW] {
        [S::splat(1.0), end.p, S::splat(0.0)]
    }
}

/// `Y = k (e0 + p)^n`
#[derive(Clone, Copy)]
pub struct SwiftVectors<S> {
    k: S,
    e0: S,
    n: S,
    inv_k: S,
}

impl<S: Simd> SwiftVectors<S> {
    #[inline(always)]
    pub fn new(k: f64, e0: f64, n: f64) -> Self {
        Self {
            k: S::splat(k),
            e0: S::splat(e0),
            n: S::splat(n),
            inv_k: S::splat(1.0 / k),
        }
    }
}

impl<S: Simd> LawVectors<S> for SwiftVectors<S> {
    const STEP_TOL: f64 = 1e-6;
    const BRACKET: bool = false;

    #[inline(always)]
    fn begin(&self, p: S, q: S) -> (S, Path<S>) {
        let zero = S::splat(0.0);
        let path = Path {
            x: zero,
            dx: S::splat(1.0),
            q,
            dq: self.n * q * (self.e0 + p).recip_estimate(),
        };
        (zero, path)
    }

    #[inline(always)]
    fn at(&self, v: S, p: S) -> Path<S> {
        let total = self.e0 + p + v;
        let q = self.k * (self.n * total.ln()).exp();
        Path {
            x: v,
            dx: S::splat(1.0),
            q,
            dq: self.n * q * total.recip_estimate(),
        }
    }

    #[inline(always)]
    fn variable(&self, total: S) -> S {
        total
    }

    #[inline(always)]
    fn end(&self, v: S, p: S) -> End<S> {
        let total = self.e0 + p + v;
        let q = self.k * (self.n * total.ln()).exp();
        End {
            x: v,
            p: p + v,
            q,
            slope: self.n * q * total.recip(),
        }
    }

    #[inline(always)]
    fn gradient(&self, end: &End<S>) -> [S; MAX_LAW] {
        [
            end.q * self.inv_k,
            end.slope,
            end.q * (self.e0 + end.p).ln(),
        ]
    }
}

/// `Y = y0 + k p^n`, walked in `v = P^n`, where `P` is the total plastic strain.
#[derive(Clone, Copy)]
pub struct LudwikVectors<S> {
    y0: S,
    k: S,
    n: S,
    inv_k: S,
    /// `1 / n` and `1 / n - 1`
    m: S,
    m_1: S,
}

impl<S: Simd> LudwikVectors<S> {
    #[inline(always)]
    pub fn new(y0: f64, k: f64, n: f64) -> Self {
        Self {
            y0: S::splat(y0),
            k: S::splat(k),
            n: S::splat(n),
            inv_k: S::splat(1.0 / k),
            m: S::splat(1.0 / n),
            m_1: S::splat(1.0 / n - 1.0),
        }
    }

    /// `P / v`
    #[inline(always)]
    fn ratio(&self, v: S) -> S {
        (self.m_1 * v.max(S::splat(TINY)).ln()).exp()
    }
}

impl<S: Simd> LawVectors<S> for LudwikVectors<S> {
    const STEP_TOL: f64 = 1e-6;
    const BRACKET: bool = true;

    #[inline(always)]
    fn begin(&self, p: S, q: S) -> (S, Path<S>) {
        let zero = S::splat(0.0);
        let v = (q - self.y0) * self.inv_k;
        let rate = self.m * p * v.max(S::splat(TINY)).recip_estimate();
        let path = Path {
            x: zero,
            dx: S::select(v.gt(zero), rate, zero),
            q,
            dq: self.k,
        };
        (v, path)
    }

    #[inline(always)]
    fn at(&self, v: S, p: S) -> Path<S> {
        let ratio = self.ratio(v);
        Path {
            x: v.mul_add(ratio, S::splat(0.0) - p),
            dx: self.m * ratio,
            q: self.k.mul_add(v, self.y0),
            dq: self.k,
        }
    }

    #[inline(always)]
    fn variable(&self, total: S) -> S {
        (self.n * total.max(S::splat(TINY)).ln()).exp()
    }

    #[inline(always)]
    fn end(&self, v: S, p: S) -> End<S> {
        let ratio = self.ratio(v);
        let total = v.mul_add(ratio, S::splat(0.0)).max(p);
        End {
            x: total - p,
            p: total,
            q: self.k.mul_add(v, self.y0),
            slope: self.k * self.n * v * total.max(S::splat(TINY)).recip(),
        }
    }

    #[inline(always)]
    fn gradient(&self, end: &End<S>) -> [S; MAX_LAW] {
        let v = (end.q - self.y0) * self.inv_k;
        [
            S::splat(1.0),
            v,
            self.k * v * end.p.max(S::splat(TINY)).ln(),
        ]
    }
}
