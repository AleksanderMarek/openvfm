//! The Python package `vfm_rust`: thin classes over the solver, with NumPy arrays.
//!
//! - `material`: the choice of yield criterion and hardening law at run time;
//! - `deformation`: from displacements to the deformation gradient;
//! - `problem`: a prepared test and its virtual fields;
//! - `fit`: the identification;
//! - `choice`: what the members of the enums stand for;
//! - `arrays`, `run`: conversion of arrays, threads and errors.
//!
//! `package/vfm_rust` is the Python side: the enums and, in `__init__.pyi`, the type hints.
//! Change them together with this crate.

mod arrays;
mod choice;
mod deformation;
mod fit;
mod material;
mod problem;
mod run;

use pyo3::prelude::*;

/// The compiled part of the package, which `package/vfm_rust` exports.
#[pymodule(name = "_core")]
mod module {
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
}
