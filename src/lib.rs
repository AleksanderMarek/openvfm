//! VFM Rust: Virtual Fields Method solver library
//!
//! This library provides the core functionality for VFM computations.
//! The binary entry point is in `main.rs`, the command line in `cli/`, which is part of
//! the binary, not of the library. `docs/architecture.md` is the map of the program.

// Shared modules available to all code
pub mod constitutive;
pub mod fast;
pub mod io;
pub mod models;
pub mod reference;
pub mod strain;
pub mod vfs;

// Re-export commonly used types
pub use models::vfm::{Strain, StrainIncr, StrainInput, StrainWithIncrement, Stress, VirtualField};
pub use models::{
    Coords, Force, Gradient2D, GradientSeries, Tensor2D, TimeSeries, VirtualGradient,
};
