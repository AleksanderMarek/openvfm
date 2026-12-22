//! The benchmark datasets: where they are and which material made them.
//!
//! Data files are not in git, so their configuration is kept here. To add a
//! dataset, export it with `scripts/export_data` and add an entry to [`DATASETS`].

use std::path::{Path, PathBuf};

use crate::fast::{Elasticity, FastError, LinearHardeningParams};
use crate::loaders::LoadError;
use crate::models::{Coords, Force, TimeSeries, VirtualField};
use crate::vfs::create_uniform_c22_virtual_field;

/// Material behind both datasets.
const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: 205_000.0,
    poisson_ratio: 0.3,
};
const TRUTH: LinearHardeningParams = LinearHardeningParams {
    y0: 210.0,
    h: 1600.0,
};

pub const DATASETS: [Dataset; 2] = [
    Dataset {
        name: "exact_linear",
        description: "exact FE strain, stress and force, small strain",
        dir: "data/exact_linear",
        elasticity: ELASTICITY,
        truth: TRUTH,
    },
    Dataset {
        name: "full_data",
        description: "synthetic image deformation, up to 5% strain",
        dir: "data/full_data",
        elasticity: ELASTICITY,
        truth: TRUTH,
    },
];

/// A dataset with known material parameters.
#[derive(Clone, Copy, Debug)]
pub struct Dataset {
    pub name: &'static str,
    pub description: &'static str,
    /// Relative to the repository root.
    pub dir: &'static str,
    pub elasticity: Elasticity,
    /// Parameters used to generate the data.
    pub truth: LinearHardeningParams,
}

impl Dataset {
    pub fn find(name: &str) -> Option<&'static Dataset> {
        DATASETS.iter().find(|d| d.name == name)
    }

    pub fn path(&self) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join(self.dir)
    }

    pub fn load(&self) -> Result<Measurements, LoadError> {
        let path = self.path();
        if !path.is_dir() {
            return Err(LoadError::MissingDataset {
                name: self.name,
                path,
            });
        }
        Measurements::from_folder(&path)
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

/// Input of an identification: total strain, geometry and force.
pub struct Measurements {
    pub strain: TimeSeries,
    pub coords: Coords,
    pub force: Force,
}

impl Measurements {
    pub fn from_folder(folder: &Path) -> Result<Self, LoadError> {
        let strain = TimeSeries::from_folder(&folder.join("strain"))?;
        let coords = Coords::from_files(
            &folder.join("X.csv"),
            &folder.join("Y.csv"),
            &folder.join("area.csv"),
        )?;
        if coords.shape() != strain.shape {
            return Err(LoadError::inconsistent(
                folder,
                "strain and coordinate grids differ in shape",
            ));
        }
        let force = Force::from_csv(&folder.join("FGlob.csv"))?;
        if force.len() != strain.ntime() {
            return Err(LoadError::inconsistent(
                folder,
                "force and strain differ in number of steps",
            ));
        }
        Ok(Self {
            strain,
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
