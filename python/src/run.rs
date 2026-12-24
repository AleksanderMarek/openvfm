//! Running the solver from Python: threads, errors and panics.

use std::any::Any;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::{Arc, Mutex, PoisonError};

use pyo3::create_exception;
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use rayon::{ThreadPool, ThreadPoolBuilder};
use vfm::fast::{Backend, FastError};
use vfm::strain::displacement::DisplacementError;

create_exception!(
    vfm_rust,
    VfmError,
    PyValueError,
    "The solver could not use its input: data, parameters or options."
);

/// An error of the solver.
pub struct Failure(String);

impl From<FastError> for Failure {
    fn from(error: FastError) -> Self {
        Self(error.to_string())
    }
}

impl From<DisplacementError> for Failure {
    fn from(error: DisplacementError) -> Self {
        Self(error.to_string())
    }
}

/// The threads of this package. Not the global ones of rayon, which cannot change their
/// number and do not exist in a process made by `fork`, where every call would hang.
struct Threads {
    /// 0 for all logical cores.
    wanted: usize,
    pool: Option<(u32, Arc<ThreadPool>)>,
}

static THREADS: Mutex<Threads> = Mutex::new(Threads {
    wanted: 0,
    pool: None,
});

fn pool() -> PyResult<Arc<ThreadPool>> {
    let mut threads = THREADS.lock().unwrap_or_else(PoisonError::into_inner);
    let process = std::process::id();
    if let Some((owner, pool)) = &threads.pool
        && *owner == process
    {
        return Ok(pool.clone());
    }
    // The threads of a parent process are not here, so nothing may wait for them.
    std::mem::forget(threads.pool.take());
    let pool = ThreadPoolBuilder::new()
        .num_threads(threads.wanted)
        .build()
        .map_err(|e| PyRuntimeError::new_err(format!("no threads: {e}")))?;
    let pool = Arc::new(pool);
    threads.pool = Some((process, pool.clone()));
    Ok(pool)
}

fn internal_error(panic: &(dyn Any + Send)) -> PyErr {
    let message = (panic.downcast_ref::<String>().map(String::as_str))
        .or_else(|| panic.downcast_ref::<&str>().copied())
        .unwrap_or("no message");
    PyRuntimeError::new_err(format!("internal error in vfm_rust: {message}"))
}

/// Run `work` on the threads of this package, without the lock of Python. A panic, which
/// would be a `BaseException` in Python, becomes a `RuntimeError`.
pub fn compute<T: Send, E: Into<Failure> + Send>(
    py: Python<'_>,
    work: impl FnOnce() -> Result<T, E> + Send,
) -> PyResult<T> {
    let pool = pool()?;
    py.detach(|| catch_unwind(AssertUnwindSafe(|| pool.install(work))))
        .map_err(|panic| internal_error(&*panic))?
        .map_err(|error| VfmError::new_err(error.into().0))
}

/// Set the number of threads of all later calls in this process.
///
/// None, as at the start, takes all logical cores, or RAYON_NUM_THREADS if it is set.
/// Results do not depend on it. Use 1 if you run many processes at once.
#[pyfunction]
#[pyo3(signature = (count=None))]
pub fn set_threads(count: Option<usize>) -> PyResult<()> {
    if count == Some(0) {
        return Err(PyValueError::new_err("count must be at least 1, or None"));
    }
    let mut threads = THREADS.lock().unwrap_or_else(PoisonError::into_inner);
    threads.wanted = count.unwrap_or(0);
    if let Some((owner, pool)) = threads.pool.take()
        && owner != std::process::id()
    {
        std::mem::forget(pool);
    }
    Ok(())
}

/// The number of threads in use.
#[pyfunction]
pub fn threads() -> PyResult<usize> {
    Ok(pool()?.current_num_threads())
}

/// The instructions which the solver uses on this processor: "avx512", "avx2" or
/// "portable". The environment variable VFM_BACKEND forces one of them; it is read once.
#[pyfunction]
pub fn backend(py: Python<'_>) -> PyResult<&'static str> {
    compute(py, || {
        Ok::<_, FastError>(match Backend::detect() {
            Backend::Avx512 => "avx512",
            Backend::Avx2 => "avx2",
            Backend::Portable => "portable",
        })
    })
}
