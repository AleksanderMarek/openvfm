//! Choices between fixed names, which in Python are members of the string enums of
//! `package/vfm_rust/_enums.py`, or their strings.
//!
//! The strings are written there only. A [`Choice`] says which value of Rust each member
//! stands for, by the name of the member.

use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyString;

/// A type of Rust whose values Python knows as the members of an enum.
pub trait Choice: Copy + PartialEq + 'static {
    /// The name of the enum.
    const CLASS: &str;
    /// The argument which takes it, for messages.
    const ARGUMENT: &str;
    /// The number which the argument takes besides, for messages: "a width, " or so.
    const NUMBER: &str = "";
    /// Each member of the enum by name, with its value.
    const MEMBERS: &[(&str, Self)];

    fn class(py: Python<'_>) -> PyResult<Bound<'_, PyAny>> {
        py.import("vfm_rust._enums")?.getattr(Self::CLASS)
    }

    fn name(self) -> &'static str {
        let member = Self::MEMBERS.iter().find(|(_, value)| *value == self);
        member.map_or("?", |(name, _)| name)
    }

    /// As Python code writes it: `Class.MEMBER`.
    fn written(self) -> String {
        format!("{}.{}", Self::CLASS, self.name())
    }

    fn member(self, py: Python<'_>) -> PyResult<Bound<'_, PyAny>> {
        Self::class(py)?.getattr(self.name())
    }

    /// What to say about an argument which is none of its choices.
    fn refusal(object: &Bound<'_, PyAny>) -> PyResult<String> {
        let values = Self::class(object.py())?.try_iter()?.map(|member| {
            let value = member?.getattr("value")?;
            Ok::<_, PyErr>(value.repr()?.to_string())
        });
        Ok(format!(
            "{} must be {}a member of vfm_rust.{} or one of its strings {}; not {}",
            Self::ARGUMENT,
            Self::NUMBER,
            Self::CLASS,
            values.collect::<PyResult<Vec<_>>>()?.join(", "),
            object.repr()?
        ))
    }
}

/// An argument which is a member of the enum of `T`, or the string of one.
pub struct Chosen<T>(pub T);

impl<'py, T: Choice> FromPyObject<'_, 'py> for Chosen<T> {
    type Error = PyErr;

    fn extract(object: Borrowed<'_, 'py, PyAny>) -> PyResult<Self> {
        // A member is a string too.
        if !object.is_instance_of::<PyString>() {
            return Err(PyTypeError::new_err(T::refusal(&object)?));
        }
        if let Ok(member) = T::class(object.py())?.call1((object,)) {
            let name: String = member.getattr("name")?.extract()?;
            if let Some((_, value)) = T::MEMBERS.iter().find(|(of, _)| *of == name) {
                return Ok(Self(*value));
            }
        }
        Err(PyValueError::new_err(T::refusal(&object)?))
    }
}

/// An argument which is a number, or a member of the enum of `T` (or its string) instead.
/// `number` returns None for a number out of range, `member` gives what a member means.
pub fn number_or<T: Choice, N>(
    object: &Bound<'_, PyAny>,
    number: impl FnOnce(&Bound<'_, PyAny>) -> Option<N>,
    member: impl FnOnce(T) -> N,
) -> PyResult<N> {
    if object.is_instance_of::<PyString>() {
        return Ok(member(object.extract::<Chosen<T>>()?.0));
    }
    match number(object) {
        Some(value) => Ok(value),
        None if object.extract::<f64>().is_ok() => Err(PyValueError::new_err(T::refusal(object)?)),
        None => Err(PyTypeError::new_err(T::refusal(object)?)),
    }
}
