//! The readable reference versions, which the fast ones in [`crate::fast`] are tested
//! against. The program runs [`cost_func`] and [`optimization`] only with `--scalar`;
//! parts of [`kinematics`] are used on the fast path too. `docs/architecture.md` has both
//! implementations side by side.

pub mod cost_func;
pub mod kinematics;
pub mod optimization;
