//! From measured displacements to the strain which the solver takes: derivatives, filters
//! in space and time, bending, and the check of the number of load steps.

pub mod bending;
pub mod displacement;
mod filter;
pub mod load_steps;
pub mod local_fit;
pub mod modes;
