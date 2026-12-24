//! Hardening laws in the vector kernel.
//!
//! The return mapping finds the point on a law where the consistency condition holds.
//! A law chooses the variable `v` in which it walks there: the plastic strain
//! increment `x` itself, or for Ludwik `P^n`, in which the infinite slope of the law
//! at zero plastic strain disappears.
//!
//! All laws must be concave and nowhere decreasing in plastic strain, on which the
//! convergence of the Newton iteration rests (see [`super::hill`]).
//!
//! # Few powers
//! A power costs as much as a whole Newton step. Both power laws evaluate one at a
//! base point, and near it use the Taylor series
//! `w (1 + u)^r = w (1 + r u (1 + (r - 1)/2 u (1 + (r - 2)/3 u)))`. A prediction with
//! the state before the step as base, which costs no power, usually leaves one.
//!
//! The exponential of Voce is treated in the same way, with its own series.

use super::simd::Simd;

/// Most parameters of a law.
pub const MAX_LAW: usize = 3;

/// Smallest plastic strain in the derivatives. With Ludwik hardening a point can
/// yield by 1e-50, or by nothing at all, where the slope is infinite.
pub const TINY: f64 = 1e-150;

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
    /// For [`LawVectors::gradient`]: the logarithm of the base of the power, or the
    /// exponential of Voce.
    pub extra: S,
}

/// A power `w = b^r`, where `b` moves with `v`, or the exponential of Voce.
#[derive(Clone, Copy)]
pub struct Base<S> {
    pub v: S,
    w: S,
    /// `1 / b`, or the rate of the exponential: what `d` is multiplied with for the series.
    pub inverse: S,
    ln: S,
}

/// `r`, and factors of the series.
#[derive(Clone, Copy)]
struct Exponent<S> {
    r: S,
    r_1: S,
    half_r_1: S,
    half_r_2: S,
    third_r_2: S,
    one: S,
}

impl<S: Simd> Exponent<S> {
    #[inline(always)]
    fn new(r: f64) -> Self {
        Self {
            r: S::splat(r),
            r_1: S::splat(r - 1.0),
            half_r_1: S::splat((r - 1.0) / 2.0),
            half_r_2: S::splat((r - 2.0) / 2.0),
            third_r_2: S::splat((r - 2.0) / 3.0),
            one: S::splat(1.0),
        }
    }

    /// `w` and its derivative at a distance `d` from the base.
    #[inline(always)]
    fn series(&self, base: &Base<S>, d: S) -> (S, S) {
        let u = d * base.inverse;
        let value = self.third_r_2.mul_add(u, self.one);
        let value = (self.half_r_1 * u).mul_add(value, self.one);
        let slope = self.half_r_2.mul_add(u, self.one);
        let slope = (self.r_1 * u).mul_add(slope, self.one);
        let rate = self.r * base.w;
        (
            (rate * u).mul_add(value, base.w),
            rate * base.inverse * slope,
        )
    }

    /// Logarithm of the base at a distance `d`.
    #[inline(always)]
    fn ln(&self, base: &Base<S>, d: S) -> S {
        let u = d * base.inverse;
        let third = S::splat(1.0 / 3.0);
        let factor = u.neg_mul_add(third.neg_mul_add(u, S::splat(0.5)), self.one);
        u.mul_add(factor, base.ln)
    }
}

/// Vector form of a law. Lanes which stay elastic may give NaN.
///
/// Laws without a power leave [`Base`] at zero, and are exact at any distance.
pub trait LawVectors<S: Simd>: Copy {
    /// Whether the law has a power or an exponential, of which there is a series.
    const POWER: bool;
    /// Largest distance from the base, relative to it, at which the series is as good
    /// as the power itself.
    const NEAR: f64;
    /// Whether the iteration needs bounds on `v`.
    const BRACKET: bool;

    /// Base at the state before the step, where `q = Y(p)`. Cheap, and only good to
    /// 1e-4 in the slope.
    fn start(&self, p: S, q: S) -> Base<S>;
    fn base(&self, v: S, p: S) -> Base<S>;
    fn path(&self, base: &Base<S>, d: S, p: S) -> Path<S>;
    /// `v` at total plastic strain `total`.
    fn variable(&self, total: S) -> S;
    fn end(&self, base: &Base<S>, d: S, p: S) -> End<S>;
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
    const POWER: bool = false;
    const NEAR: f64 = f64::INFINITY;
    const BRACKET: bool = false;

    #[inline(always)]
    fn start(&self, p: S, _q: S) -> Base<S> {
        self.base(S::splat(0.0), p)
    }

    #[inline(always)]
    fn base(&self, v: S, _p: S) -> Base<S> {
        let zero = S::splat(0.0);
        Base {
            v,
            w: zero,
            inverse: zero,
            ln: zero,
        }
    }

    #[inline(always)]
    fn path(&self, base: &Base<S>, d: S, p: S) -> Path<S> {
        let x = base.v + d;
        Path {
            x,
            dx: S::splat(1.0),
            q: self.h.mul_add(p + x, self.y0),
            dq: self.h,
        }
    }

    #[inline(always)]
    fn variable(&self, total: S) -> S {
        total
    }

    #[inline(always)]
    fn end(&self, base: &Base<S>, d: S, p: S) -> End<S> {
        let Path { x, q, dq, .. } = self.path(base, d, p);
        End {
            x,
            p: p + x,
            q,
            slope: dq,
            extra: base.ln,
        }
    }

    #[inline(always)]
    fn gradient(&self, end: &End<S>) -> [S; MAX_LAW] {
        [S::splat(1.0), end.p, S::splat(0.0)]
    }
}

/// `Y = k (e0 + p)^n`. The power includes the factor `k`.
#[derive(Clone, Copy)]
pub struct SwiftVectors<S> {
    k: S,
    e0: S,
    inv_k: S,
    n: Exponent<S>,
}

impl<S: Simd> SwiftVectors<S> {
    #[inline(always)]
    pub fn new(k: f64, e0: f64, n: f64) -> Self {
        Self {
            k: S::splat(k),
            e0: S::splat(e0),
            inv_k: S::splat(1.0 / k),
            n: Exponent::new(n),
        }
    }
}

impl<S: Simd> LawVectors<S> for SwiftVectors<S> {
    const POWER: bool = true;
    // Leaves 1e-10 of the yield stress.
    const NEAR: f64 = 1e-3;
    const BRACKET: bool = false;

    #[inline(always)]
    fn start(&self, p: S, q: S) -> Base<S> {
        let zero = S::splat(0.0);
        Base {
            v: zero,
            w: q,
            inverse: (self.e0 + p).recip_estimate(),
            ln: zero,
        }
    }

    #[inline(always)]
    fn base(&self, v: S, p: S) -> Base<S> {
        let total = self.e0 + p + v;
        let ln = total.ln();
        Base {
            v,
            w: self.k * (self.n.r * ln).exp(),
            inverse: total.recip(),
            ln,
        }
    }

    #[inline(always)]
    fn path(&self, base: &Base<S>, d: S, _p: S) -> Path<S> {
        let (q, dq) = self.n.series(base, d);
        Path {
            x: base.v + d,
            dx: S::splat(1.0),
            q,
            dq,
        }
    }

    #[inline(always)]
    fn variable(&self, total: S) -> S {
        total
    }

    #[inline(always)]
    fn end(&self, base: &Base<S>, d: S, p: S) -> End<S> {
        let Path { x, q, dq, .. } = self.path(base, d, p);
        End {
            x,
            p: p + x,
            q,
            slope: dq,
            extra: self.n.ln(base, d),
        }
    }

    #[inline(always)]
    fn gradient(&self, end: &End<S>) -> [S; MAX_LAW] {
        [end.q * self.inv_k, end.slope, end.q * end.extra]
    }
}

/// `Y = y0 + k p^n`, walked in `v = P^n`, where `P` is the total plastic strain. The
/// power is `P = v^(1/n)`.
#[derive(Clone, Copy)]
pub struct LudwikVectors<S> {
    y0: S,
    k: S,
    n: S,
    inv_k: S,
    m: Exponent<S>,
    tiny: S,
}

impl<S: Simd> LudwikVectors<S> {
    #[inline(always)]
    pub fn new(y0: f64, k: f64, n: f64) -> Self {
        Self {
            y0: S::splat(y0),
            k: S::splat(k),
            n: S::splat(n),
            inv_k: S::splat(1.0 / k),
            m: Exponent::new(1.0 / n),
            tiny: S::splat(TINY),
        }
    }
}

impl<S: Simd> LawVectors<S> for LudwikVectors<S> {
    const POWER: bool = true;
    // The exponent goes up to 10 or so.
    const NEAR: f64 = 2e-4;
    const BRACKET: bool = true;

    #[inline(always)]
    fn start(&self, p: S, q: S) -> Base<S> {
        let zero = S::splat(0.0);
        let v = (q - self.y0) * self.inv_k;
        let ratio = v.max(self.tiny).recip_estimate();
        Base {
            v,
            w: p,
            inverse: S::select(v.gt(zero), ratio, zero),
            ln: zero,
        }
    }

    #[inline(always)]
    fn base(&self, v: S, _p: S) -> Base<S> {
        let b = v.max(self.tiny);
        let ln = b.ln();
        Base {
            v,
            w: (self.m.r * ln).exp(),
            inverse: b.recip(),
            ln,
        }
    }

    #[inline(always)]
    fn path(&self, base: &Base<S>, d: S, p: S) -> Path<S> {
        let (total, dx) = self.m.series(base, d);
        Path {
            x: total - p,
            dx,
            q: self.k.mul_add(base.v + d, self.y0),
            dq: self.k,
        }
    }

    #[inline(always)]
    fn variable(&self, total: S) -> S {
        (self.n * total.max(self.tiny).ln()).exp()
    }

    #[inline(always)]
    fn end(&self, base: &Base<S>, d: S, p: S) -> End<S> {
        let (total, dx) = self.m.series(base, d);
        let total = total.max(p);
        End {
            x: total - p,
            p: total,
            q: self.k.mul_add(base.v + d, self.y0),
            slope: self.k * dx.max(self.tiny).recip(),
            extra: self.m.ln(base, d),
        }
    }

    #[inline(always)]
    fn gradient(&self, end: &End<S>) -> [S; MAX_LAW] {
        let v = (end.q - self.y0) * self.inv_k;
        // ln P = ln v / n
        [S::splat(1.0), v, self.k * v * self.m.r * end.extra]
    }
}

/// `Y = yinf - (yinf - y0) exp(-c p)`. The base holds the exponential, without the factor
/// `yinf - y0`, which may be zero.
#[derive(Clone, Copy)]
pub struct VoceVectors<S> {
    y_inf: S,
    c: S,
    minus_c: S,
    /// `yinf - y0`, its inverse or zero, and the largest slope.
    rise: S,
    inv_rise: S,
    steepest: S,
}

impl<S: Simd> VoceVectors<S> {
    #[inline(always)]
    pub fn new(y0: f64, y_inf: f64, c: f64) -> Self {
        let rise = y_inf - y0;
        let inv_rise = if rise > 0.0 { 1.0 / rise } else { 0.0 };
        Self {
            y_inf: S::splat(y_inf),
            c: S::splat(c),
            minus_c: S::splat(-c),
            rise: S::splat(rise),
            inv_rise: S::splat(inv_rise),
            steepest: S::splat(rise * c),
        }
    }

    /// The exponential at a distance `d` from the base, and the one which belongs to the
    /// slope, a term shorter so that it is the derivative of the first.
    #[inline(always)]
    fn series(&self, base: &Base<S>, d: S) -> (S, S) {
        let one = S::splat(1.0);
        let u = self.minus_c * d;
        let cubic = S::splat(1.0 / 6.0).mul_add(u, S::splat(0.5));
        let cubic = cubic.mul_add(u, one).mul_add(u, one);
        let u2 = u * u;
        let quartic = (S::splat(1.0 / 24.0) * u2).mul_add(u2, cubic);
        (base.w * quartic, base.w * cubic)
    }
}

impl<S: Simd> LawVectors<S> for VoceVectors<S> {
    const POWER: bool = true;
    // Leaves 1e-12 of `yinf - y0`, and 4e-10 of the slope.
    const NEAR: f64 = 1e-2;
    const BRACKET: bool = false;

    #[inline(always)]
    fn start(&self, _p: S, q: S) -> Base<S> {
        let zero = S::splat(0.0);
        Base {
            v: zero,
            w: (self.y_inf - q) * self.inv_rise,
            inverse: self.c,
            ln: zero,
        }
    }

    #[inline(always)]
    fn base(&self, v: S, p: S) -> Base<S> {
        Base {
            v,
            w: (self.minus_c * (p + v)).exp(),
            inverse: self.c,
            ln: S::splat(0.0),
        }
    }

    #[inline(always)]
    fn path(&self, base: &Base<S>, d: S, _p: S) -> Path<S> {
        let (value, slope) = self.series(base, d);
        Path {
            x: base.v + d,
            dx: S::splat(1.0),
            q: self.rise.neg_mul_add(value, self.y_inf),
            dq: self.steepest * slope,
        }
    }

    #[inline(always)]
    fn variable(&self, total: S) -> S {
        total
    }

    #[inline(always)]
    fn end(&self, base: &Base<S>, d: S, p: S) -> End<S> {
        let (value, slope) = self.series(base, d);
        let x = base.v + d;
        End {
            x,
            p: p + x,
            q: self.rise.neg_mul_add(value, self.y_inf),
            slope: self.steepest * slope,
            extra: value,
        }
    }

    #[inline(always)]
    fn gradient(&self, end: &End<S>) -> [S; MAX_LAW] {
        let w = end.extra;
        [w, S::splat(1.0) - w, self.rise * end.p * w]
    }
}
