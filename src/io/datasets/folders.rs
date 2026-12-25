//! Which folders hold a mechanical test.

use std::path::{Path, PathBuf};

use crate::io::loaders::LoadError;

/// The form of the data in a folder.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Layout {
    /// Strain or deformation gradient and areas, prepared earlier: `strain/` or `F/`.
    Prepared,
    /// Raw DIC displacements: `Ux/`, `Uy/`, `X.csv`.
    Displacements,
}

impl Layout {
    /// `None` for a folder without data. Files may still be missing: loading tells.
    ///
    /// `F/` beside `Ux/` or `Uy/` and without `strain/` counts as displacements, which
    /// are the measured data.
    pub fn of(folder: &Path) -> Option<Self> {
        let has = |name: &str| folder.join(name).exists();
        if folder.join("strain").is_dir() {
            Some(Self::Prepared)
        } else if has("Ux") || has("Uy") {
            Some(Self::Displacements)
        } else if folder.join("F").is_dir() {
            Some(Self::Prepared)
        } else {
            has("X.csv").then_some(Self::Displacements)
        }
    }
}

/// The mechanical tests in a folder.
#[derive(Clone, Debug)]
pub enum Found {
    /// The folder itself holds one.
    One(Layout),
    /// Its subfolders do, sorted by name.
    Several {
        tests: Vec<(PathBuf, Layout)>,
        /// Subfolders without data.
        skipped: Vec<PathBuf>,
    },
}

/// A folder with data is one mechanical test. In another folder, each subfolder with data
/// is one; it is an error if there is none. Folders further down are not looked at.
pub fn find_tests(folder: &Path) -> Result<Found, LoadError> {
    if let Some(layout) = Layout::of(folder) {
        return Ok(Found::One(layout));
    }
    let entries = std::fs::read_dir(folder).map_err(|e| LoadError::io(folder, e))?;
    let mut paths = (entries.map(|entry| entry.map(|e| e.path())))
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| LoadError::io(folder, e))?;
    paths.retain(|path| path.is_dir());
    paths.sort();
    let (mut tests, mut skipped) = (Vec::new(), Vec::new());
    for path in paths {
        match Layout::of(&path) {
            Some(layout) => tests.push((path, layout)),
            None => skipped.push(path),
        }
    }
    if tests.is_empty() {
        return Err(LoadError::inconsistent(
            folder,
            "no data in this folder or in the folders in it: looked for strain/ or F/ \
             (prepared data), and for X.csv, Ux/ and Uy/ (displacements)",
        ));
    }
    Ok(Found::Several { tests, skipped })
}
