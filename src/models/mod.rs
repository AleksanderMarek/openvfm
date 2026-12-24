//! Data models for VFM computations.
//!
//! This module contains the core data structures used throughout the VFM solver.
//! Similar to Python's `models.py` with Pydantic models, this module defines
//! the domain types that represent experimental data and computational results.
//!
//! Core models:
//! - `Tensor2D`: 2D tensor field with components (c11, c22, c12)
//! - `TimeSeries`: Collection of Tensor2D across time steps
//! - `GradientSeries`: non-symmetric tensor fields (deformation gradient, virtual gradients)
//! - `Coords`: 2D grid coordinates (X, Y)
//! - `F`: Force/load data (`Vec<f64>`)

pub mod coords;
pub mod forces;
pub mod gradient;
pub mod tensor;
pub mod time_series;
pub mod vfm;

// Re-export main types for convenience
pub use coords::Coords;
pub use forces::Force;
pub use gradient::{Gradient2D, GradientSeries, VirtualGradient};
pub use tensor::Tensor2D;
pub use time_series::TimeSeries;
pub use vfm::{Strain, StrainIncr, StrainInput, StrainWithIncrement, Stress, VirtualField};
