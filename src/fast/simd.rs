//! Minimal SIMD vocabulary used by the kernel.
//!
//! The kernel is written once, generically over [`Simd`], and instantiated for
//! AVX-512, AVX2+FMA and a portable array type. The CPU is queried at runtime by
//! [`Backend::detect`], so one binary runs on any machine.

use std::ops::{Add, Mul, Sub};

/// A pack of `LANES` floating point numbers, one per material point.
///
/// # Safety
/// Values of the x86 types may only be created and used on a CPU which has the
/// matching instruction set. [`dispatch`] is the only place which picks a type,
/// and it checks this. Pointers passed to `load*`/`store*` must be valid for
/// `LANES` elements; `store_aligned` and `stream` also need 64-byte alignment.
pub(crate) unsafe trait Simd:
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
    fn gt(self, b: Self) -> Self::Mask;
    fn and(a: Self::Mask, b: Self::Mask) -> Self::Mask;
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

// ---------------------------------------------------------------- portable

/// Plain arrays; the compiler vectorises them for whatever the target offers.
#[derive(Clone, Copy)]
pub(crate) struct Portable([f64; 4]);

impl Portable {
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
    fn gt(self, b: Self) -> Self::Mask {
        std::array::from_fn(|i| self.0[i] > b.0[i])
    }
    #[inline(always)]
    fn and(a: Self::Mask, b: Self::Mask) -> Self::Mask {
        std::array::from_fn(|i| a[i] & b[i])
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
        fn gt(self, b: Self) -> Self::Mask {
            unsafe { _mm512_cmp_pd_mask::<_CMP_GT_OQ>(self.0, b.0) }
        }
        #[inline(always)]
        fn and(a: Self::Mask, b: Self::Mask) -> Self::Mask {
            a & b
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

    #[derive(Clone, Copy)]
    pub(crate) struct F64x4(__m256d);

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
        fn gt(self, b: Self) -> Self::Mask {
            unsafe { _mm256_cmp_pd::<_CMP_GT_OQ>(self.0, b.0) }
        }
        #[inline(always)]
        fn and(a: Self::Mask, b: Self::Mask) -> Self::Mask {
            unsafe { _mm256_and_pd(a, b) }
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
    /// Widest instruction set available on this CPU.
    pub fn detect() -> Self {
        [Self::Avx512, Self::Avx2]
            .into_iter()
            .find(|b| b.is_available())
            .unwrap_or(Self::Portable)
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
