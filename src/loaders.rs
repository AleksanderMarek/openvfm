//! CSV readers.

use std::fmt;
use std::io;
use std::path::{Path, PathBuf};

use ndarray::Array2;

/// Why a data file could not be loaded.
#[derive(Debug)]
pub enum LoadError {
    /// The directory of a configured dataset does not exist.
    MissingDataset {
        name: String,
        path: PathBuf,
    },
    Io {
        path: PathBuf,
        source: io::Error,
    },
    /// `line` is 1-based.
    Parse {
        path: PathBuf,
        line: usize,
    },
    /// Files which belong together disagree in shape or number, or a configuration of
    /// datasets is wrong.
    Inconsistent {
        path: PathBuf,
        reason: String,
    },
}

impl LoadError {
    pub(crate) fn io(path: &Path, source: io::Error) -> Self {
        Self::Io {
            path: path.to_path_buf(),
            source,
        }
    }

    pub(crate) fn inconsistent(path: &Path, reason: impl Into<String>) -> Self {
        Self::Inconsistent {
            path: path.to_path_buf(),
            reason: reason.into(),
        }
    }
}

impl fmt::Display for LoadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MissingDataset { name, path } => write!(
                f,
                "dataset '{name}' is not at {}. Data files are not in git; create it with\n  \
                 uv run scripts/export_data/export_data.py <input.mat> {}",
                path.display(),
                path.display()
            ),
            Self::Io { path, source } => write!(f, "{}: {source}", path.display()),
            Self::Parse { path, line } => {
                write!(f, "{}: line {line} is not numeric", path.display())
            }
            Self::Inconsistent { path, reason } => write!(f, "{}: {reason}", path.display()),
        }
    }
}

impl std::error::Error for LoadError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io { source, .. } => Some(source),
            _ => None,
        }
    }
}

fn read(file: &Path) -> Result<String, LoadError> {
    std::fs::read_to_string(file).map_err(|e| LoadError::io(file, e))
}

/// One grid row per line. Empty cells become NaN.
pub fn read_2d_array_from_csv(file: &Path) -> Result<Array2<f64>, LoadError> {
    let content = read(file)?;
    let mut values = Vec::new();
    let (mut nrows, mut ncols) = (0, 0);
    for line in content.lines() {
        nrows += 1;
        for cell in line.split(',') {
            let cell = cell.trim();
            values.push(if cell.is_empty() {
                f64::NAN
            } else {
                cell.parse().map_err(|_| LoadError::Parse {
                    path: file.to_path_buf(),
                    line: nrows,
                })?
            });
        }
        if nrows == 1 {
            ncols = values.len();
        }
        if values.len() != nrows * ncols {
            return Err(LoadError::inconsistent(file, "rows differ in length"));
        }
    }
    Array2::from_shape_vec((nrows, ncols), values)
        .map_err(|_| LoadError::inconsistent(file, "rows differ in length"))
}

/// One value per line.
pub fn read_1d_array_from_csv(file: &Path) -> Result<Vec<f64>, LoadError> {
    read(file)?
        .lines()
        .enumerate()
        .map(|(i, line)| {
            line.trim().parse().map_err(|_| LoadError::Parse {
                path: file.to_path_buf(),
                line: i + 1,
            })
        })
        .collect()
}
