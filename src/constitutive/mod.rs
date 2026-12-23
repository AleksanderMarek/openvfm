// Module organization in Rust:
//
// Pattern 1: Single file (constitutive.rs)
//   - Good for: Small modules, closely related types
//   - Similar to: TypeScript keeping related code together
//
// Pattern 2: Submodule directory (constitutive/mod.rs + constitutive/*.rs)
//   - Good for: Larger modules, multiple implementations, clear separation
//   - Similar to: Python folder structure
//
// We're using Pattern 2 here because we'll have multiple constitutive models
// (LinearElastic, NonlinearElastic, Plastic, etc.), each in their own file.

use crate::models::{StrainInput, Stress};
use unloading::{Memory, Tensor};

// Re-export the trait so users can do: use constitutive::ConstitutiveModel;

// Declare submodules - each implementation gets its own file
pub mod hardening;
pub mod hill_plasticity;
mod unloading;
pub mod vm_plasticity;
pub mod yld2000;

pub use unloading::Unloading;

/// Trait defining the interface for constitutive models.
///
/// In Python, this would be an abstract base class or protocol.
/// In Rust, traits define behavior that types can implement.
///
/// The key difference: traits are separate from data. A struct holds the state
/// (constitutive parameters, hidden variables), and implements this trait to
/// define the behavior (calculating stress from strain).
pub trait ConstitutiveModel {
    /// Calculate stress from strain.
    ///
    /// This is the main interface method - it only takes strain as input,
    /// while the constitutive parameters are stored in the implementing struct.
    ///
    /// # Arguments
    /// * `strain` - The input strain (can be total strain, increments, or both)
    ///
    /// # Returns
    /// The calculated stress tensor
    fn calc_stress(&self, strain: &StrainInput) -> Stress;

    /// Optional: Get the number of constitutive parameters.
    ///
    /// This can be useful for optimization - knowing how many parameters
    /// need to be identified.
    fn num_parameters(&self) -> usize {
        0 // Default implementation
    }
}

/// A model whose parameters can be identified while `E` and `nu` stay fixed.
pub trait IdentifiableModel: ConstitutiveModel {
    /// `(E, nu)`
    fn elasticity(&self) -> (f64, f64);

    fn identified_parameters(&self) -> Vec<f64>;

    /// Same order as [`Self::identified_parameters`]. An error, for example for
    /// parameters without physical meaning, leaves the model unchanged.
    fn set_identified_parameters(&mut self, params: &[f64]) -> Result<(), String>;
}
