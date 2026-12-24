//! VFM Rust: Virtual Fields Method solver library
//!
//! This library provides the core functionality for VFM computations.
//! The binary entry point is in `main.rs`.

// Shared modules available to all code
pub mod bending;
pub mod constitutive;
pub mod cost_func;
pub mod datasets;
pub mod displacement;
pub mod fast;
mod filter;
pub mod kinematics;
pub mod load_steps;
pub mod loaders;
pub mod local_fit;
pub mod models;
pub mod modes;
pub mod optimization;
pub mod report;
pub mod vfs;

// Re-export commonly used types
pub use models::vfm::{Strain, StrainIncr, StrainInput, StrainWithIncrement, Stress, VirtualField};
pub use models::{
    Coords, Force, Gradient2D, GradientSeries, Tensor2D, TimeSeries, VirtualGradient,
};
