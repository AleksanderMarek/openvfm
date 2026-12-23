//! Treatment of spurious elastic unloading, see [`Unloading`], around the step of any
//! material. Whether there is any is a const generic, `TREAT`, so [`Unloading::Elastic`]
//! costs nothing. Which one is looked up at every step; instances for each would double
//! the time to compile the crate again, for no speed.

use super::kernel::{Material, MaterialVectors, load3};
use super::layout::{BLOCK, NC, Stored};
use super::simd::{Simd, SimdTask};
use crate::constitutive::Unloading;

/// Run `$body` with the constant `$treat` for an [`Unloading`].
macro_rules! with_treatment {
    ($option:expr, $treat:ident => $body:expr) => {
        if $option == $crate::constitutive::Unloading::Elastic {
            const $treat: bool = false;
            $body
        } else {
            const $treat: bool = true;
            $body
        }
    };
}
pub(crate) use with_treatment;

/// What the treatment remembers of the previous load steps of one vector of points.
///
/// Derivatives with respect to the parameters need no treatment. An elastic step does
/// not change them, so those of a held stress are the present ones, and a replaced
/// strain increment does not depend on the parameters.
#[derive(Clone, Copy)]
pub(crate) struct Memory<S: Simd> {
    option: Unloading,
    /// Points whose next elastic step is taken for spurious.
    plastic: S::Mask,
    /// Points whose reported stress is held at this step.
    held: S::Mask,
    /// Last strain increment, as used.
    increment: [S; NC],
    /// Last reported stress.
    stress: [S; NC],
}

impl<S: Simd> Memory<S> {
    #[inline(always)]
    pub fn new(option: Unloading) -> Self {
        let zero = S::splat(0.0);
        let none = zero.gt(zero);
        Self {
            option,
            plastic: none,
            held: none,
            increment: [zero; NC],
            stress: [zero; NC],
        }
    }

    /// Before the step from `st`: the strain increment to use for the measured `de`.
    #[inline(always)]
    pub fn increment<const TREAT: bool, V: MaterialVectors<S>>(
        &mut self,
        k: &V,
        st: &V::State,
        mut de: [S; NC],
    ) -> [S; NC] {
        if !TREAT {
            return de;
        }
        let yields = k.yields(st, de);
        let spurious = S::and_not(self.plastic, yields);
        self.plastic = yields;
        match self.option {
            Unloading::Elastic => {}
            Unloading::Hold => self.held = spurious,
            Unloading::HoldUntilYield => {
                self.held = spurious;
                self.plastic = S::or(yields, spurious);
            }
            Unloading::Extrapolate => {
                if S::any(spurious) {
                    for (de, last) in de.iter_mut().zip(self.increment) {
                        *de = S::select(spurious, last, *de);
                    }
                    self.plastic = k.yields(st, de);
                }
                self.increment = de;
            }
        }
        de
    }

    /// After the step: the stress to report for the one reached, in any variables
    /// which are linear in stress, but always the same.
    #[inline(always)]
    pub fn report<const TREAT: bool>(&mut self, stress: [S; NC]) -> [S; NC] {
        if !TREAT {
            return stress;
        }
        for (last, now) in self.stress.iter_mut().zip(stress) {
            *last = S::select(self.held, *last, now);
        }
        self.stress
    }
}

/// How often points leave the yield surface, over all points and load steps.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct UnloadingCount {
    /// Point-steps with plastic flow.
    pub plastic: usize,
    /// Point-steps whose measured strain increment is elastic, right after a step with
    /// plastic flow.
    pub unloading: usize,
    /// Point-steps whose measured strain increment is elastic, at any time after the
    /// first plastic flow of the point. Includes `unloading`.
    pub elastic_after_yield: usize,
}

impl UnloadingCount {
    pub(super) fn add(self, other: Self) -> Self {
        Self {
            plastic: self.plastic + other.plastic,
            unloading: self.unloading + other.unloading,
            elastic_after_yield: self.elastic_after_yield + other.elastic_after_yield,
        }
    }
}

/// Counts for a run of whole blocks.
pub(crate) struct CountTask<'a, M> {
    pub material: M,
    pub ntime: usize,
    pub unloading: Unloading,
    pub strain: &'a [Stored],
    /// Points which only fill the last block have no strain, so they never yield.
    pub out: &'a mut UnloadingCount,
}

impl<M: Material> SimdTask for CountTask<'_, M> {
    #[inline(always)]
    unsafe fn run<S: Simd>(self) {
        let k = self.material.splat::<S>();
        let (zero, one) = (S::splat(0.0), S::splat(1.0));
        let none = zero.gt(zero);
        let step_len = NC * BLOCK;
        let mut totals = [zero; 3];
        for strain in self.strain.chunks_exact(self.ntime * step_len) {
            for at in (0..BLOCK).step_by(S::LANES) {
                let (mut state, mut unused) = k.start();
                let mut memory = Memory::new(self.unloading);
                let (mut previous, mut ever) = (none, none);
                for de in strain.chunks_exact(step_len) {
                    // SAFETY: at + LANES <= BLOCK, and the slice holds 3 BLOCK.
                    let measured = unsafe { load3(de.as_ptr().add(at)) };
                    let yields = k.yields(&state, measured);
                    let de = memory.increment::<true, _>(&k, &state, measured);
                    let flows = k.yields(&state, de);
                    k.step::<false>(&mut state, &mut unused, de);
                    let counted = [
                        flows,
                        S::and_not(previous, yields),
                        S::and_not(ever, yields),
                    ];
                    for (total, mask) in totals.iter_mut().zip(counted) {
                        *total = *total + S::select(mask, one, zero);
                    }
                    previous = flows;
                    ever = S::or(ever, flows);
                }
            }
        }
        *self.out = UnloadingCount {
            plastic: totals[0].sum() as usize,
            unloading: totals[1].sum() as usize,
            elastic_after_yield: totals[2].sum() as usize,
        };
    }
}
