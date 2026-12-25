//! Datasets: where they are and which material made them.
//!
//! Data files are not in git, so what is known about them is kept in `datasets.toml` at
//! the root of the repository, or in a `dataset.toml` beside the files. See [`Datasets`]
//! and [`Entry`]; the keys are described at the top of `datasets.toml`.

mod config;
mod folders;

use std::path::{Path, PathBuf};

pub use config::{Datasets, Entry, FOLDER_FILE};
pub use folders::{DataKind, Found, Layout, find_tests};

use crate::fast::{Elasticity, FastError, LinearHardeningParams, LudwikParams};
use crate::io::loaders::LoadError;
use crate::models::{Coords, Force, GradientSeries, TimeSeries, VirtualField, VirtualGradient};
use crate::reference::kinematics::spatial_log_strain;
use crate::strain::displacement::{Displacements, Trim};
use crate::vfs::create_uniform_c22_virtual_field;

/// The true parameters of a dataset with any hardening law.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Truth {
    Linear(LinearHardeningParams),
    Ludwik(LudwikParams),
}

impl From<LinearHardeningParams> for Truth {
    fn from(params: LinearHardeningParams) -> Self {
        Self::Linear(params)
    }
}

impl From<LudwikParams> for Truth {
    fn from(params: LudwikParams) -> Self {
        Self::Ludwik(params)
    }
}

/// Raw DIC displacements of a test with known material parameters, from which
/// strain, deformation gradient and point areas are still to be computed.
#[derive(Clone, Debug)]
pub struct DisplacementDataset<M = LinearHardeningParams> {
    pub name: String,
    pub description: String,
    pub dir: PathBuf,
    /// How to make the files.
    pub origin: String,
    /// In mm.
    pub thickness: f64,
    pub elasticity: Elasticity,
    /// Parameters used to generate the data.
    pub truth: M,
    /// Rows and columns of the grid to identify from, `None` for all.
    pub trim: Option<Trim>,
}

impl<M> DisplacementDataset<M> {
    pub fn path(&self) -> PathBuf {
        self.dir.clone()
    }

    pub fn load(&self) -> Result<DisplacementTest, LoadError> {
        if !self.dir.is_dir() {
            return Err(LoadError::inconsistent(&self.dir, self.origin.clone()));
        }
        DisplacementTest::from_folder(&self.dir)
    }
}

/// Measured input of a test: DIC displacements and force.
pub struct DisplacementTest {
    pub measured: Displacements,
    pub force: Force,
}

impl DisplacementTest {
    /// Read `X.csv`, `Y.csv`, `Ux/`, `Uy/` and `FGlob.csv`.
    pub fn from_folder(folder: &Path) -> Result<Self, LoadError> {
        let measured = Displacements::from_folder(folder)?;
        let force = Force::from_csv(&folder.join("FGlob.csv"))?;
        if force.len() != measured.steps.len() {
            return Err(LoadError::inconsistent(
                folder,
                "FGlob.csv and Ux differ in number of steps",
            ));
        }
        Ok(Self { measured, force })
    }
}

/// How strain and virtual work are defined. Chosen when data are prepared.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Formulation {
    /// The measured strain, and work over the undeformed specimen.
    SmallStrain,
    /// Hencky strain in the material frame, and first Piola-Kirchhoff work, both
    /// from the deformation gradient.
    LargeDeformation,
}

/// A dataset with known material parameters.
#[derive(Clone, Debug)]
pub struct Dataset<M = LinearHardeningParams> {
    pub name: String,
    pub description: String,
    pub dir: PathBuf,
    /// What to identify from: [`DataKind::Deformation`] or [`DataKind::Strain`].
    pub data: DataKind,
    pub elasticity: Elasticity,
    /// Parameters used to generate the data.
    pub truth: M,
}

impl Dataset {
    /// The dataset with linear hardening of this name in the repository's `datasets.toml`.
    pub fn find(name: &str) -> Result<Self, LoadError> {
        find(name, "linear", |truth| match truth {
            Truth::Linear(params) => Some(params),
            Truth::Ludwik(_) => None,
        })
    }
}

impl Dataset<LudwikParams> {
    /// As [`Dataset::find`], with Ludwik hardening.
    pub fn find_ludwik(name: &str) -> Result<Self, LoadError> {
        find(name, "Ludwik", |truth| match truth {
            Truth::Ludwik(params) => Some(params),
            Truth::Linear(_) => None,
        })
    }
}

fn find<M>(name: &str, law: &str, of_law: fn(Truth) -> Option<M>) -> Result<Dataset<M>, LoadError> {
    let all = Datasets::of_repository()?.prepared.into_iter();
    all.filter(|d| d.name == name)
        .find_map(|d| {
            Some(Dataset {
                truth: of_law(d.truth)?,
                name: d.name,
                description: d.description,
                dir: d.dir,
                data: d.data,
                elasticity: d.elasticity,
            })
        })
        .ok_or_else(|| {
            let reason = format!("no dataset '{name}' with strain and {law} hardening");
            LoadError::inconsistent(&Datasets::repository_file(), reason)
        })
}

impl<M> Dataset<M> {
    pub fn path(&self) -> PathBuf {
        self.dir.clone()
    }

    pub fn load(&self) -> Result<Measurements, LoadError> {
        let path = self.path();
        if !path.is_dir() {
            return Err(LoadError::MissingDataset {
                name: self.name.clone(),
                path,
            });
        }
        match self.data {
            DataKind::Deformation => Measurements::from_deformation(&path),
            _ => Measurements::from_strain(&path),
        }
    }

    /// Large deformation for a dataset with a deformation gradient.
    pub fn default_formulation(&self) -> Formulation {
        match self.data {
            DataKind::Strain => Formulation::SmallStrain,
            _ => Formulation::LargeDeformation,
        }
    }

    /// Deformation gradient, which must match the grid and force of `measurements`.
    pub fn load_deformation(
        &self,
        measurements: &Measurements,
    ) -> Result<GradientSeries, LoadError> {
        deformation_from_folder(&self.path(), &measurements.coords, &measurements.force)
    }

    /// FE stress, for datasets which have it.
    pub fn load_fe_stress(&self) -> Result<Option<TimeSeries>, LoadError> {
        let folder = self.path().join("stress");
        if !folder.is_dir() {
            return Ok(None);
        }
        TimeSeries::from_folder(&folder).map(Some)
    }
}

/// Coordinates, point areas and force of prepared data: `X.csv`, `Y.csv`, `area.csv` and
/// `FGlob.csv`. They give the grid shape and the number of load steps, against which
/// `strain/` and `F/` are checked.
pub fn coords_and_force(folder: &Path) -> Result<(Coords, Force), LoadError> {
    let coords = Coords::from_files(
        &folder.join("X.csv"),
        &folder.join("Y.csv"),
        &folder.join("area.csv"),
    )?;
    let force = Force::from_csv(&folder.join("FGlob.csv"))?;
    Ok((coords, force))
}

/// The series read from `folder` must have the grid of `coords` and the steps of `force`.
fn check_series(
    folder: &Path,
    shape: (usize, usize),
    ntime: usize,
    coords: &Coords,
    force: &Force,
) -> Result<(), LoadError> {
    let differ = |what: String| Err(LoadError::inconsistent(folder, what));
    if shape != coords.shape() {
        let ((ny, nx), (y, x)) = (shape, coords.shape());
        return differ(format!(
            "a grid of {ny} x {nx}, but {y} x {x} in X.csv and Y.csv"
        ));
    }
    if ntime != force.len() {
        let steps = force.len();
        return differ(format!("{ntime} load steps, but {steps} in FGlob.csv"));
    }
    Ok(())
}

/// The deformation gradient in `F/` of a folder, which must have the grid of `coords` and
/// the load steps of `force`.
pub fn deformation_from_folder(
    folder: &Path,
    coords: &Coords,
    force: &Force,
) -> Result<GradientSeries, LoadError> {
    let folder = folder.join("F");
    if !folder.is_dir() {
        return Err(LoadError::inconsistent(
            &folder,
            "no deformation gradient, which large deformation needs; \
                 export the .mat file again if it has one",
        ));
    }
    let deformation = GradientSeries::from_folder(&folder)?;
    check_series(
        &folder,
        deformation.shape,
        deformation.ntime(),
        coords,
        force,
    )?;
    Ok(deformation)
}

/// Input of a small-strain identification: total strain, geometry and force.
pub struct Measurements {
    pub strain: TimeSeries,
    pub coords: Coords,
    pub force: Force,
}

impl Measurements {
    /// From `strain/`, or from `F/` if there is no `strain/`.
    pub fn from_folder(folder: &Path) -> Result<Self, LoadError> {
        if !folder.join("strain").is_dir() && folder.join("F").is_dir() {
            Self::from_deformation(folder)
        } else {
            Self::from_strain(folder)
        }
    }

    /// The strain in `strain/`.
    pub fn from_strain(folder: &Path) -> Result<Self, LoadError> {
        let (coords, force) = coords_and_force(folder)?;
        let path = folder.join("strain");
        let strain = TimeSeries::from_folder(&path)?;
        check_series(&path, strain.shape, strain.ntime(), &coords, &force)?;
        Ok(Self {
            strain,
            coords,
            force,
        })
    }

    /// `ln V` from `F/`, as the way from displacements gives it.
    pub fn from_deformation(folder: &Path) -> Result<Self, LoadError> {
        let (coords, force) = coords_and_force(folder)?;
        let deformation = deformation_from_folder(folder, &coords, &force)?;
        Ok(Self {
            strain: spatial_log_strain(&deformation),
            coords,
            force,
        })
    }

    /// Uniform tension over the ROI height, with unit virtual displacement.
    pub fn uniform_field(&self) -> VirtualField {
        let (ny, nx) = self.strain.shape;
        create_uniform_c22_virtual_field(
            ny,
            nx,
            self.strain.ntime(),
            self.force.len(),
            self.coords.calc_roi_height(),
        )
    }

    /// The same field as a virtual displacement gradient, constant in time.
    pub fn uniform_gradient(&self) -> VirtualGradient {
        VirtualGradient::uniform_tension(
            self.strain.shape,
            self.strain.ntime(),
            self.coords.calc_roi_height(),
        )
    }
}

/// Error of one stress component over all points and steps, in MPa.
#[derive(Clone, Copy, Debug)]
pub struct StressError {
    pub rms: f64,
    pub max: f64,
}

/// Errors of `[s11, s22, s12]`. States where `expected` is NaN are skipped.
pub fn stress_errors(
    actual: &TimeSeries,
    expected: &TimeSeries,
) -> Result<[StressError; 3], FastError> {
    if actual.shape != expected.shape || actual.ntime() != expected.ntime() {
        return Err(FastError::Shape("stress fields to compare differ"));
    }
    let mut squares = [0.0_f64; 3];
    let mut max = [0.0_f64; 3];
    let mut count = 0_usize;
    for (a, e) in actual.time_steps.iter().zip(&expected.time_steps) {
        for (y, x) in expected.iter_points().filter(|&(y, x)| !e.is_nan_at(y, x)) {
            let (a, e) = (a.at_point(y, x), e.at_point(y, x));
            for (c, error) in [a.0 - e.0, a.1 - e.1, a.2 - e.2].into_iter().enumerate() {
                if !error.is_finite() {
                    return Err(FastError::NonFinite("stress"));
                }
                squares[c] += error * error;
                max[c] = max[c].max(error.abs());
            }
            count += 1;
        }
    }
    if count == 0 {
        return Err(FastError::Empty);
    }
    Ok(std::array::from_fn(|c| StressError {
        rms: (squares[c] / count as f64).sqrt(),
        max: max[c],
    }))
}
