//! Minimal SIMD vocabulary used by the kernel.
//!
//! The kernel is written once, generically over [`Simd`], and instantiated for
//! AVX-512, AVX2+FMA and a portable array type. The CPU is queried at runtime by
//! [`Backend::detect`], so one binary runs on any machine.

use std::ops::{Add, Mul, Sub};
use std::sync::OnceLock;

/// A pack of `LANES` floating point numbers, one per material point.
///
/// # Safety
/// Values of the x86 types may only be created and used on a CPU which has the
/// matching instruction set. [`dispatch`] is the only place which picks a type,
/// and it checks this. Pointers passed to `load*`/`store*` must be valid for
/// `LANES` elements; `store_aligned` and `stream` also need 64-byte alignment.
pub unsafe trait Simd:
    Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self>
{
    const LANES: usize;
    type Mask: Copy;

    fn splat(v: f64) -> Self;
    unsafe fn load_f32(p: *const f32) -> Self;
    unsafe fn load(p: *const f64) -> Self;
    unsafe fn store(self, p: *mut f64);
    /// Sum over the lanes.
    fn sum(self) -> f64;
    /// `self * b + c`
    fn mul_add(self, b: Self, c: Self) -> Self;
    /// `c - self * b`
    fn neg_mul_add(self, b: Self, c: Self) -> Self;
    /// `1 / self`, to within a few units in the last place.
    fn recip(self) -> Self;
    /// `1 / self`, with a relative error below 1e-4.
    fn recip_estimate(self) -> Self;
    /// `sqrt(self)`, with a relative error below 1e-4. `self` must be positive.
    fn sqrt_estimate(self) -> Self;
    fn abs(self) -> Self;
    /// The larger value; `b` if `self` is NaN.
    fn max(self, b: Self) -> Self;
    /// Natural logarithm of a positive normal number, to within a few units in the
    /// last place. NaN or meaningless otherwise.
    fn ln(self) -> Self;
    /// `exp(self)`, to within a few units in the last place. The argument is
    /// clamped to [-700, 700].
    fn exp(self) -> Self;
    fn gt(self, b: Self) -> Self::Mask;
    fn and(a: Self::Mask, b: Self::Mask) -> Self::Mask;
    fn or(a: Self::Mask, b: Self::Mask) -> Self::Mask;
    /// `a` without `b`.
    fn and_not(a: Self::Mask, b: Self::Mask) -> Self::Mask;
    fn any(m: Self::Mask) -> bool;
    /// `if m { a } else { b }`, lane by lane.
    fn select(m: Self::Mask, a: Self, b: Self) -> Self;
}

macro_rules! binary_op {
    ($ty:ty, $trait:ident, $method:ident, |$a:ident, $b:ident| $body:expr) => {
        impl $trait for $ty {
            type Output = Self;
            #[inline(always)]
            fn $method(self, rhs: Self) -> Self {
                let ($a, $b) = (self, rhs);
                $body
            }
        }
    };
}

/// What the x86 types need for [`ln`] and [`exp`].
#[cfg(target_arch = "x86_64")]
trait Exponent: Simd {
    /// Mantissa in [1, 2) and exponent of a positive normal number.
    fn split(self) -> (Self, Self);
    /// `self * 2^k`, for whole `k` from -1022 to 1023.
    fn scale(self, k: Self) -> Self;
    fn round(self) -> Self;
}

/// `ln 2`, in two parts; the first has trailing zeros, so its multiples are exact.
#[cfg(target_arch = "x86_64")]
const LN_2: [f64; 2] = [6.931_471_803_691_238e-1, 1.908_214_929_270_587_7e-10];

/// As in FreeBSD's `e_log.c`: `ln(1 + f)` from the odd series in `f / (2 + f)`.
#[cfg(target_arch = "x86_64")]
#[inline(always)]
fn ln<S: Exponent>(x: S) -> S {
    const SERIES: [f64; 7] = [
        1.479_819_860_511_658_6e-1,
        1.531_383_769_920_937_3e-1,
        1.818_357_216_161_805e-1,
        2.222_219_843_214_978_4e-1,
        2.857_142_874_366_239e-1,
        3.999_999_999_940_942e-1,
        6.666_666_666_666_735e-1,
    ];
    let one = S::splat(1.0);
    let half = S::splat(0.5);
    let (m, k) = x.split();
    let high = m.gt(S::splat(std::f64::consts::SQRT_2));
    let m = S::select(high, m * half, m);
    let k = S::select(high, k + one, k);
    let f = m - one;
    let s = f * (f + S::splat(2.0)).recip();
    let z = s * s;
    let mut r = S::splat(SERIES[0]);
    for c in &SERIES[1..] {
        r = r.mul_add(z, S::splat(*c));
    }
    let r = r * z;
    let square = half * f * f;
    let small = s.mul_add(square + r, k * S::splat(LN_2[1]));
    k.mul_add(S::splat(LN_2[0]), f - (square - small))
}

/// As in FreeBSD's `e_exp.c`.
#[cfg(target_arch = "x86_64")]
#[inline(always)]
fn exp<S: Exponent>(x: S) -> S {
    const SERIES: [f64; 5] = [
        4.138_136_797_057_238_5e-8,
        -1.653_390_220_546_525_2e-6,
        6.613_756_321_437_934e-5,
        -2.777_777_777_701_559_3e-3,
        1.666_666_666_666_660_2e-1,
    ];
    let one = S::splat(1.0);
    let limit = S::splat(700.0);
    let x = x.max(S::splat(-700.0));
    let x = S::select(x.gt(limit), limit, x);
    let k = (x * S::splat(std::f64::consts::LOG2_E)).round();
    let high = k.neg_mul_add(S::splat(LN_2[0]), x);
    let low = k * S::splat(LN_2[1]);
    let r = high - low;
    let z = r * r;
    let mut c = S::splat(SERIES[0]);
    for p in &SERIES[1..] {
        c = c.mul_add(z, S::splat(*p));
    }
    let c = c.neg_mul_add(z, r);
    let quotient = r * c * (S::splat(2.0) - c).recip();
    (one + (high - (low - quotient))).scale(k)
}

// ---------------------------------------------------------------- portable

/// Plain arrays; the compiler vectorises them for whatever the target offers.
#[derive(Clone, Copy)]
pub(crate) struct Portable([f64; 4]);

impl Portable {
    pub(super) fn first(self) -> f64 {
        self.0[0]
    }

    #[inline(always)]
    fn zip(self, b: Self, f: impl Fn(f64, f64) -> f64) -> Self {
        Self(std::array::from_fn(|i| f(self.0[i], b.0[i])))
    }
}

binary_op!(Portable, Add, add, |a, b| a.zip(b, |x, y| x + y));
binary_op!(Portable, Sub, sub, |a, b| a.zip(b, |x, y| x - y));
binary_op!(Portable, Mul, mul, |a, b| a.zip(b, |x, y| x * y));

unsafe impl Simd for Portable {
    const LANES: usize = 4;
    type Mask = [bool; 4];

    #[inline(always)]
    fn splat(v: f64) -> Self {
        Self([v; 4])
    }
    #[inline(always)]
    unsafe fn load_f32(p: *const f32) -> Self {
        Self(std::array::from_fn(|i| unsafe { *p.add(i) } as f64))
    }
    #[inline(always)]
    unsafe fn load(p: *const f64) -> Self {
        Self(std::array::from_fn(|i| unsafe { *p.add(i) }))
    }
    #[inline(always)]
    fn sum(self) -> f64 {
        self.0.iter().sum()
    }
    #[inline(always)]
    unsafe fn store(self, p: *mut f64) {
        for (i, v) in self.0.into_iter().enumerate() {
            unsafe { *p.add(i) = v };
        }
    }
    #[inline(always)]
    fn mul_add(self, b: Self, c: Self) -> Self {
        // Not f64::mul_add: without hardware FMA that is a slow library call.
        self * b + c
    }
    #[inline(always)]
    fn neg_mul_add(self, b: Self, c: Self) -> Self {
        c - self * b
    }
    #[inline(always)]
    fn recip(self) -> Self {
        Self(self.0.map(f64::recip))
    }
    #[inline(always)]
    fn recip_estimate(self) -> Self {
        self.recip()
    }
    #[inline(always)]
    fn sqrt_estimate(self) -> Self {
        Self(self.0.map(f64::sqrt))
    }
    #[inline(always)]
    fn abs(self) -> Self {
        Self(self.0.map(f64::abs))
    }
    #[inline(always)]
    fn max(self, b: Self) -> Self {
        self.zip(b, |x, y| if x > y { x } else { y })
    }
    #[inline(always)]
    fn ln(self) -> Self {
        Self(self.0.map(f64::ln))
    }
    #[inline(always)]
    fn exp(self) -> Self {
        Self(self.0.map(|v| v.clamp(-700.0, 700.0).exp()))
    }
    #[inline(always)]
    fn gt(self, b: Self) -> Self::Mask {
        std::array::from_fn(|i| self.0[i] > b.0[i])
    }
    #[inline(always)]
    fn and(a: Self::Mask, b: Self::Mask) -> Self::Mask {
        std::array::from_fn(|i| a[i] & b[i])
    }
    #[inline(always)]
    fn or(a: Self::Mask, b: Self::Mask) -> Self::Mask {
        std::array::from_fn(|i| a[i] | b[i])
    }
    #[inline(always)]
    fn and_not(a: Self::Mask, b: Self::Mask) -> Self::Mask {
        std::array::from_fn(|i| a[i] & !b[i])
    }
    #[inline(always)]
    fn any(m: Self::Mask) -> bool {
        m[0] | m[1] | m[2] | m[3]
    }
    #[inline(always)]
    fn select(m: Self::Mask, a: Self, b: Self) -> Self {
        Self(std::array::from_fn(|i| if m[i] { a.0[i] } else { b.0[i] }))
    }
}

// ---------------------------------------------------------------- x86-64

#[cfg(target_arch = "x86_64")]
pub(crate) mod x86 {
    use super::*;
    use std::arch::x86_64::*;

    // SAFETY (whole module): these types are only instantiated by `dispatch`
    // after checking that the CPU supports the instructions.

    #[derive(Clone, Copy)]
    pub(crate) struct F64x8(__m512d);

    binary_op!(F64x8, Add, add, |a, b| Self(unsafe {
        _mm512_add_pd(a.0, b.0)
    }));
    binary_op!(F64x8, Sub, sub, |a, b| Self(unsafe {
        _mm512_sub_pd(a.0, b.0)
    }));
    binary_op!(F64x8, Mul, mul, |a, b| Self(unsafe {
        _mm512_mul_pd(a.0, b.0)
    }));

    unsafe impl Simd for F64x8 {
        const LANES: usize = 8;
        type Mask = __mmask8;

        #[inline(always)]
        fn splat(v: f64) -> Self {
            Self(unsafe { _mm512_set1_pd(v) })
        }
        #[inline(always)]
        unsafe fn load_f32(p: *const f32) -> Self {
            Self(unsafe { _mm512_cvtps_pd(_mm256_loadu_ps(p)) })
        }
        #[inline(always)]
        unsafe fn load(p: *const f64) -> Self {
            Self(unsafe { _mm512_loadu_pd(p) })
        }
        #[inline(always)]
        fn sum(self) -> f64 {
            unsafe { _mm512_reduce_add_pd(self.0) }
        }
        #[inline(always)]
        unsafe fn store(self, p: *mut f64) {
            unsafe { _mm512_storeu_pd(p, self.0) }
        }
        #[inline(always)]
        fn mul_add(self, b: Self, c: Self) -> Self {
            Self(unsafe { _mm512_fmadd_pd(self.0, b.0, c.0) })
        }
        #[inline(always)]
        fn neg_mul_add(self, b: Self, c: Self) -> Self {
            Self(unsafe { _mm512_fnmadd_pd(self.0, b.0, c.0) })
        }
        #[inline(always)]
        fn recip(self) -> Self {
            // Two Newton steps take the 14-bit estimate to full precision, and
            // unlike a division they do not block the only 512-bit FMA port.
            let one = Self::splat(1.0);
            let r = self.recip_estimate();
            let r = r.mul_add(self.neg_mul_add(r, one), r);
            r.mul_add(self.neg_mul_add(r, one), r)
        }
        #[inline(always)]
        fn recip_estimate(self) -> Self {
            Self(unsafe { _mm512_rcp14_pd(self.0) })
        }
        #[inline(always)]
        fn sqrt_estimate(self) -> Self {
            self * Self(unsafe { _mm512_rsqrt14_pd(self.0) })
        }
        #[inline(always)]
        fn abs(self) -> Self {
            Self(unsafe { _mm512_abs_pd(self.0) })
        }
        #[inline(always)]
        fn max(self, b: Self) -> Self {
            Self(unsafe { _mm512_max_pd(self.0, b.0) })
        }
        #[inline(always)]
        fn ln(self) -> Self {
            super::ln(self)
        }
        #[inline(always)]
        fn exp(self) -> Self {
            super::exp(self)
        }
        #[inline(always)]
        fn gt(self, b: Self) -> Self::Mask {
            unsafe { _mm512_cmp_pd_mask::<_CMP_GT_OQ>(self.0, b.0) }
        }
        #[inline(always)]
        fn and(a: Self::Mask, b: Self::Mask) -> Self::Mask {
            a & b
        }
        #[inline(always)]
        fn or(a: Self::Mask, b: Self::Mask) -> Self::Mask {
            a | b
        }
        #[inline(always)]
        fn and_not(a: Self::Mask, b: Self::Mask) -> Self::Mask {
            a & !b
        }
        #[inline(always)]
        fn any(m: Self::Mask) -> bool {
            m != 0
        }
        #[inline(always)]
        fn select(m: Self::Mask, a: Self, b: Self) -> Self {
            Self(unsafe { _mm512_mask_blend_pd(m, b.0, a.0) })
        }
    }

    impl Exponent for F64x8 {
        #[inline(always)]
        fn split(self) -> (Self, Self) {
            unsafe {
                (
                    Self(_mm512_getmant_pd::<_MM_MANT_NORM_1_2, _MM_MANT_SIGN_SRC>(
                        self.0,
                    )),
                    Self(_mm512_getexp_pd(self.0)),
                )
            }
        }
        #[inline(always)]
        fn scale(self, k: Self) -> Self {
            Self(unsafe { _mm512_scalef_pd(self.0, k.0) })
        }
        #[inline(always)]
        fn round(self) -> Self {
            Self(unsafe { _mm512_roundscale_pd::<_MM_FROUND_TO_NEAREST_INT>(self.0) })
        }
    }

    #[derive(Clone, Copy)]
    pub(crate) struct F64x4(__m256d);

    impl Exponent for F64x4 {
        #[inline(always)]
        fn split(self) -> (Self, Self) {
            // The exponent bits, as the last bits of a number just above 2^52.
            const TWO_52: f64 = 4_503_599_627_370_496.0;
            unsafe {
                let bits = _mm256_castpd_si256(self.0);
                let exponent = _mm256_castsi256_pd(_mm256_srli_epi64::<52>(bits));
                let exponent = _mm256_or_pd(exponent, _mm256_set1_pd(TWO_52));
                let fraction = _mm256_and_si256(bits, _mm256_set1_epi64x((1 << 52) - 1));
                let mantissa = _mm256_or_pd(_mm256_castsi256_pd(fraction), _mm256_set1_pd(1.0));
                (
                    Self(mantissa),
                    Self(_mm256_sub_pd(exponent, _mm256_set1_pd(TWO_52 + 1023.0))),
                )
            }
        }
        #[inline(always)]
        fn scale(self, k: Self) -> Self {
            unsafe {
                let biased = _mm256_add_pd(k.0, _mm256_set1_pd(4_503_599_627_370_496.0 + 1023.0));
                let power = _mm256_slli_epi64::<52>(_mm256_castpd_si256(biased));
                Self(_mm256_mul_pd(self.0, _mm256_castsi256_pd(power)))
            }
        }
        #[inline(always)]
        fn round(self) -> Self {
            const NEAREST: i32 = _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC;
            Self(unsafe { _mm256_round_pd::<NEAREST>(self.0) })
        }
    }

    binary_op!(F64x4, Add, add, |a, b| Self(unsafe {
        _mm256_add_pd(a.0, b.0)
    }));
    binary_op!(F64x4, Sub, sub, |a, b| Self(unsafe {
        _mm256_sub_pd(a.0, b.0)
    }));
    binary_op!(F64x4, Mul, mul, |a, b| Self(unsafe {
        _mm256_mul_pd(a.0, b.0)
    }));

    unsafe impl Simd for F64x4 {
        const LANES: usize = 4;
        type Mask = __m256d;

        #[inline(always)]
        fn splat(v: f64) -> Self {
            Self(unsafe { _mm256_set1_pd(v) })
        }
        #[inline(always)]
        unsafe fn load_f32(p: *const f32) -> Self {
            Self(unsafe { _mm256_cvtps_pd(_mm_loadu_ps(p)) })
        }
        #[inline(always)]
        unsafe fn load(p: *const f64) -> Self {
            Self(unsafe { _mm256_loadu_pd(p) })
        }
        #[inline(always)]
        fn sum(self) -> f64 {
            let mut lanes = [0.0; 4];
            unsafe { _mm256_storeu_pd(lanes.as_mut_ptr(), self.0) };
            lanes.iter().sum()
        }
        #[inline(always)]
        unsafe fn store(self, p: *mut f64) {
            unsafe { _mm256_storeu_pd(p, self.0) }
        }
        #[inline(always)]
        fn mul_add(self, b: Self, c: Self) -> Self {
            Self(unsafe { _mm256_fmadd_pd(self.0, b.0, c.0) })
        }
        #[inline(always)]
        fn neg_mul_add(self, b: Self, c: Self) -> Self {
            Self(unsafe { _mm256_fnmadd_pd(self.0, b.0, c.0) })
        }
        #[inline(always)]
        fn recip(self) -> Self {
            Self(unsafe { _mm256_div_pd(_mm256_set1_pd(1.0), self.0) })
        }
        #[inline(always)]
        fn recip_estimate(self) -> Self {
            // AVX2 has no double precision estimates.
            self.recip()
        }
        #[inline(always)]
        fn sqrt_estimate(self) -> Self {
            Self(unsafe { _mm256_sqrt_pd(self.0) })
        }
        #[inline(always)]
        fn abs(self) -> Self {
            Self(unsafe { _mm256_andnot_pd(_mm256_set1_pd(-0.0), self.0) })
        }
        #[inline(always)]
        fn max(self, b: Self) -> Self {
            Self(unsafe { _mm256_max_pd(self.0, b.0) })
        }
        #[inline(always)]
        fn ln(self) -> Self {
            super::ln(self)
        }
        #[inline(always)]
        fn exp(self) -> Self {
            super::exp(self)
        }
        #[inline(always)]
        fn gt(self, b: Self) -> Self::Mask {
            unsafe { _mm256_cmp_pd::<_CMP_GT_OQ>(self.0, b.0) }
        }
        #[inline(always)]
        fn and(a: Self::Mask, b: Self::Mask) -> Self::Mask {
            unsafe { _mm256_and_pd(a, b) }
        }
        #[inline(always)]
        fn or(a: Self::Mask, b: Self::Mask) -> Self::Mask {
            unsafe { _mm256_or_pd(a, b) }
        }
        #[inline(always)]
        fn and_not(a: Self::Mask, b: Self::Mask) -> Self::Mask {
            unsafe { _mm256_andnot_pd(b, a) }
        }
        #[inline(always)]
        fn any(m: Self::Mask) -> bool {
            unsafe { _mm256_movemask_pd(m) != 0 }
        }
        #[inline(always)]
        fn select(m: Self::Mask, a: Self, b: Self) -> Self {
            Self(unsafe { _mm256_blendv_pd(b.0, a.0, m) })
        }
    }
}

// ---------------------------------------------------------------- dispatch

/// Instruction set used by the kernel.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Backend {
    Avx512,
    Avx2,
    Portable,
}

impl Backend {
    /// Widest instruction set available on this CPU, or the one which the environment
    /// variable `VFM_BACKEND` names (`avx512`, `avx2` or `portable`), so that tests can
    /// run all code with each. It is read once.
    ///
    /// # Panics
    /// If `VFM_BACKEND` names something else, or a set which this CPU does not have.
    pub fn detect() -> Self {
        static FORCED: OnceLock<Option<Backend>> = OnceLock::new();
        let forced = FORCED.get_or_init(|| {
            let name = std::env::var_os("VFM_BACKEND").filter(|v| !v.is_empty())?;
            let backend = match name.to_str() {
                Some("avx512") => Self::Avx512,
                Some("avx2") => Self::Avx2,
                Some("portable") => Self::Portable,
                _ => panic!("VFM_BACKEND is {name:?}, not avx512, avx2 or portable"),
            };
            assert!(
                backend.is_available(),
                "VFM_BACKEND is {name:?}, which this processor cannot run"
            );
            Some(backend)
        });
        forced.unwrap_or_else(|| {
            [Self::Avx512, Self::Avx2]
                .into_iter()
                .find(|b| b.is_available())
                .unwrap_or(Self::Portable)
        })
    }

    pub fn is_available(self) -> bool {
        match self {
            #[cfg(target_arch = "x86_64")]
            Self::Avx512 => is_x86_feature_detected!("avx512f"),
            #[cfg(target_arch = "x86_64")]
            Self::Avx2 => is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma"),
            #[cfg(not(target_arch = "x86_64"))]
            Self::Avx512 | Self::Avx2 => false,
            Self::Portable => true,
        }
    }
}

/// Work which can be run with any vector type (a closure generic over its type).
pub(crate) trait SimdTask {
    /// Implementations must be `#[inline(always)]`, so that the body is compiled
    /// inside a function which has the CPU features enabled.
    ///
    /// # Safety
    /// The CPU must support the instructions behind `S`.
    unsafe fn run<S: Simd>(self);
}

pub(crate) fn dispatch<T: SimdTask>(backend: Backend, task: T) {
    #[cfg(target_arch = "x86_64")]
    {
        #[target_feature(enable = "avx512f")]
        unsafe fn avx512<T: SimdTask>(task: T) {
            unsafe { task.run::<x86::F64x8>() }
        }
        #[target_feature(enable = "avx2,fma")]
        unsafe fn avx2<T: SimdTask>(task: T) {
            unsafe { task.run::<x86::F64x4>() }
        }
        // SAFETY: the features are checked on this CPU just before use
        // (the standard library caches the answer).
        if backend == Backend::Avx512 && backend.is_available() {
            return unsafe { avx512(task) };
        }
        if backend == Backend::Avx2 && backend.is_available() {
            return unsafe { avx2(task) };
        }
    }
    let _ = backend;
    // SAFETY: the portable type needs no CPU feature.
    unsafe { task.run::<Portable>() }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `ln` and `exp` of whole vectors.
    struct Map<'a> {
        x: &'a [f64],
        ln: &'a mut [f64],
        exp: &'a mut [f64],
    }

    impl SimdTask for Map<'_> {
        #[inline(always)]
        unsafe fn run<S: Simd>(self) {
            for at in (0..self.x.len()).step_by(S::LANES) {
                // SAFETY: lengths are multiples of 8.
                unsafe {
                    let x = S::load(self.x.as_ptr().add(at));
                    x.ln().store(self.ln.as_mut_ptr().add(at));
                    x.ln().exp().store(self.exp.as_mut_ptr().add(at));
                }
            }
        }
    }

    /// Says which kernel the tests run with, past the capture of the test harness.
    #[test]
    fn the_kernel_is_reported() {
        use std::io::Write;
        let how = match std::env::var_os("VFM_BACKEND").filter(|v| !v.is_empty()) {
            Some(_) => "forced by VFM_BACKEND",
            None => "detected",
        };
        let mut text = format!("KERNEL {:?} ({how})\n", Backend::detect());
        for backend in [Backend::Avx512, Backend::Avx2, Backend::Portable] {
            if !backend.is_available() {
                text += &format!("SKIPPED kernel {backend:?}: this processor cannot run it\n");
            }
        }
        std::io::stderr().write_all(text.as_bytes()).unwrap();
    }

    #[test]
    fn ln_and_exp_are_accurate() {
        let mut x: Vec<f64> = (0..8000).map(|i| 1e-3 * i as f64 + 1e-9).collect();
        x.extend((-1200..1200).map(|i| (0.57 * i as f64).exp()));
        for backend in [Backend::Avx512, Backend::Avx2, Backend::Portable] {
            if !backend.is_available() {
                continue;
            }
            let (mut ln, mut exp) = (vec![0.0; x.len()], vec![0.0; x.len()]);
            let task = Map {
                x: &x,
                ln: &mut ln,
                exp: &mut exp,
            };
            dispatch(backend, task);
            for ((x, ln), exp) in x.iter().zip(ln).zip(exp) {
                let expected = x.ln();
                assert!((ln - expected).abs() <= 1e-15 * expected.abs(), "{x}: {ln}");
                let expected = ln.exp();
                assert!((exp / expected - 1.0).abs() < 1e-15, "{x}: {exp}");
            }
        }
    }
}
