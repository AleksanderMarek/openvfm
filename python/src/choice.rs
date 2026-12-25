//! Choices between fixed names, which in Python are members of enums.
//!
//! The classes are written once, in `vfm_rust.pyi`, where editors read them: the module
//! runs them from there when it is imported. A [`Choice`] says which value of Rust each
//! member stands for.

use std::ffi::CStr;

use pyo3::exceptions::{PyRuntimeError, PyTypeError};
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use pyo3::types::PyDict;

/// Run the enum classes of the stub, and give each member the string below it as its
/// docstring, which Python itself does not do.
const RUN_STUB: &CStr = cr#"
import ast, enum, inspect

enum_classes = {}
for node in ast.parse(stub).body:
    if isinstance(node, ast.ClassDef) and [ast.unparse(b) for b in node.bases] == ["Enum"]:
        space = {"__name__": "vfm_rust", "Enum": enum.Enum}
        exec(compile(ast.Module([node], []), "vfm_rust.pyi", "exec"), space)
        enum_classes[node.name] = made = space[node.name]
        for member, after in zip(node.body, node.body[1:]):
            if isinstance(member, ast.Assign):
                made[member.targets[0].id].__doc__ = inspect.cleandoc(after.value.value)
"#;

static ENUMS: PyOnceLock<Py<PyDict>> = PyOnceLock::new();

fn enums(py: Python<'_>) -> PyResult<&Bound<'_, PyDict>> {
    let classes = ENUMS.get_or_try_init(py, || {
        let space = PyDict::new(py);
        space.set_item("stub", include_str!("../vfm_rust.pyi"))?;
        py.run(RUN_STUB, Some(&space), None)?;
        let classes = space.get_item("enum_classes")?;
        let classes = classes.ok_or_else(|| PyRuntimeError::new_err("no enums in the stub"))?;
        Ok::<_, PyErr>(classes.cast_into::<PyDict>()?.unbind())
    })?;
    Ok(classes.bind(py))
}

pub fn add_enums(module: &Bound<'_, PyModule>) -> PyResult<()> {
    for (name, class) in enums(module.py())? {
        module.add(name.extract::<String>()?, class)?;
    }
    Ok(())
}

/// A type of Rust whose values Python knows as the members of an enum.
pub trait Choice: Copy + PartialEq + 'static {
    /// The name of the enum.
    const CLASS: &str;
    /// Each member of the enum by name, with its value.
    const MEMBERS: &[(&str, Self)];

    fn class(py: Python<'_>) -> PyResult<Bound<'_, PyAny>> {
        let class = enums(py)?.get_item(Self::CLASS)?;
        class.ok_or_else(|| PyRuntimeError::new_err(format!("no enum {}", Self::CLASS)))
    }

    /// As Python code writes it: `Class.MEMBER`.
    fn written(self) -> String {
        let name = Self::MEMBERS.iter().find(|(_, value)| *value == self);
        format!("{}.{}", Self::CLASS, name.map_or("?", |(name, _)| name))
    }

    fn member(self, py: Python<'_>) -> PyResult<Bound<'_, PyAny>> {
        let name = Self::MEMBERS.iter().find(|(_, value)| *value == self);
        Self::class(py)?.getattr(name.map_or("?", |(name, _)| name))
    }
}

/// An argument which must be a member of the enum of `T`.
pub struct Chosen<T>(pub T);

impl<'py, T: Choice> FromPyObject<'_, 'py> for Chosen<T> {
    type Error = PyErr;

    fn extract(object: Borrowed<'_, 'py, PyAny>) -> PyResult<Self> {
        if object.is_instance(&T::class(object.py())?)? {
            let name: String = object.getattr("name")?.extract()?;
            if let Some((_, value)) = T::MEMBERS.iter().find(|(of, _)| *of == name) {
                return Ok(Self(*value));
            }
        }
        let members = T::MEMBERS.iter().map(|(_, value)| value.written());
        Err(PyTypeError::new_err(format!(
            "expected a member of the enum vfm_rust.{}, one of {}; not {}",
            T::CLASS,
            members.collect::<Vec<_>>().join(", "),
            object.repr()?
        )))
    }
}
