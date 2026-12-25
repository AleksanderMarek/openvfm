//! The Python package `vfm_rust`: thin classes over the solver, with NumPy arrays.
//!
//! - `material`: the choice of yield criterion and hardening law at run time;
//! - `deformation`: from displacements to the deformation gradient;
//! - `problem`: a prepared test and its virtual fields;
//! - `fit`: the identification;
//! - `choice`: the enums for choices between fixed names;
//! - `arrays`, `run`: conversion of arrays, threads and errors.
//!
//! `vfm_rust.pyi` has the type hints. Change both together.

mod arrays;
mod choice;
mod deformation;
mod fit;
mod material;
mod problem;
mod run;

use pyo3::prelude::*;

/// Virtual fields method: material parameters from full-field displacements and force.
///
/// Units are mm, N and MPa; strain has none. Arrays are [step, row, column]. 1 is x, along
/// a row; 2 is y, along a column and the direction of the pull. NaN is outside the
/// specimen. `docs/conventions.md` of the repository has the details.
///
/// deformation() -> Deformation.problem() -> identify(), or start from a deformation
/// gradient or strain with Problem.large_deformation() and Problem.small_strain().
///
/// A choice between fixed names is an enum, as HardeningLaw.LUDWIK; a string is a TypeError.
#[pymodule(name = "vfm_rust")]
mod module {
    use pyo3::prelude::*;

    #[pymodule_export]
    use crate::deformation::{Deformation, deformation};
    #[pymodule_export]
    use crate::fit::{Fit, identify};
    #[pymodule_export]
    use crate::material::Material;
    #[pymodule_export]
    use crate::problem::Problem;
    #[pymodule_export]
    use crate::run::{VfmError, backend, set_threads, threads};

    #[pymodule_init]
    fn init(module: &Bound<'_, PyModule>) -> PyResult<()> {
        crate::choice::add_enums(module)
    }
}
