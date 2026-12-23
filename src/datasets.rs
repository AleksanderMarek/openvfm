//! The benchmark datasets: where they are and which material made them.
//!
//! Data files are not in git, so their configuration is kept here. To add a
//! dataset, export it with `scripts/export_data` and add an entry to [`DATASETS`],
//! or to [`DISPLACEMENT_DATASETS`] if it holds raw DIC displacements.

use std::path::{Path, PathBuf};

use crate::displacement::{Displacements, Trim};
use crate::fast::{Elasticity, FastError, LinearHardeningParams, LudwikParams};
use crate::loaders::LoadError;
use crate::models::{Coords, Force, GradientSeries, TimeSeries, VirtualField, VirtualGradient};
use crate::vfs::create_uniform_c22_virtual_field;

/// Material of the exact FE results from Abaqus, `exact_linear`.
const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: 205_000.0,
    poisson_ratio: 0.3,
};
/// Of the datasets from the synthetic images and their displacements: the Abaqus
/// input behind the images has E = 200500, although the 2020 reports used 205000.
const IMAGE_ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: 200_500.0,
    poisson_ratio: 0.3,
};
/// Of the datasets made with `scripts/fe`.
const CALCULIX_ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: 200_500.0,
    poisson_ratio: 0.3,
};
const TRUTH: LinearHardeningParams = LinearHardeningParams {
    y0: 210.0,
    h: 1600.0,
};

/// The default material of `scripts/fe` with Ludwik hardening, about DC04 steel.
const LUDWIK_ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: 200_000.0,
    poisson_ratio: 0.3,
};
const LUDWIK_TRUTH: LudwikParams = LudwikParams {
    y0: 174.0,
    k: 504.0,
    n: 0.51,
};

/// Datasets with linear hardening.
pub const DATASETS: [Dataset; 3] = [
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
        elasticity: IMAGE_ELASTICITY,
        truth: TRUTH,
    },
    Dataset {
        name: "fe_hole_notches_exact",
        description: "exact strain, F and stress from CalculiX, hole and two notches",
        dir: "data/fe_hole_notches_exact",
        elasticity: CALCULIX_ELASTICITY,
        truth: TRUTH,
    },
];

/// Datasets with Ludwik hardening.
pub const LUDWIK_DATASETS: [Dataset<LudwikParams>; 1] = [Dataset {
    name: "fe_ludwik_exact",
    description: "exact strain, F and stress from CalculiX, Ludwik hardening",
    dir: "data/fe_ludwik_exact",
    elasticity: LUDWIK_ELASTICITY,
    truth: LUDWIK_TRUTH,
}];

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
    pub name: &'static str,
    pub description: &'static str,
    /// Relative to the repository root.
    pub dir: &'static str,
    /// How to make the files.
    pub origin: &'static str,
    /// In mm.
    pub thickness: f64,
    pub elasticity: Elasticity,
    /// Parameters used to generate the data.
    pub truth: M,
    /// Rows and columns of the grid to identify from.
    pub trim: Trim,
}

/// The trim of `data/full_data`, which the displacements are compared with.
const TRIM: Trim = Trim {
    rows: 1..108,
    cols: 1..206,
};

/// Displacements with linear hardening.
pub const DISPLACEMENT_DATASETS: [DisplacementDataset; 4] = [
    DisplacementDataset {
        name: "full_data_displacement",
        description: "MatchID displacements behind full_data",
        dir: "data/full_data_displacement",
        origin: "not found; export vonMises_linear_imageDef.mat with scripts/export_data",
        thickness: 1.5,
        elasticity: IMAGE_ELASTICITY,
        truth: TRUTH,
        trim: TRIM,
    },
    DisplacementDataset {
        name: "image_clean",
        description: "pyvale displacements from the clean synthetic images",
        dir: "data/image_clean",
        origin: "not found; make it with scripts/dic/correlate.py",
        thickness: 1.5,
        elasticity: IMAGE_ELASTICITY,
        truth: TRUTH,
        trim: TRIM,
    },
    DisplacementDataset {
        name: "image_noise1pc",
        description: "pyvale displacements from the noisy synthetic images",
        dir: "data/image_noise1pc",
        origin: "not found; make it with scripts/dic/correlate.py",
        thickness: 1.5,
        elasticity: IMAGE_ELASTICITY,
        truth: TRUTH,
        trim: TRIM,
    },
    DisplacementDataset {
        name: "fe_hole_notches",
        description: "exact FE displacements from CalculiX, hole and two notches",
        dir: "data/fe_hole_notches",
        origin: "not found; make it with scripts/fe/specimen.py",
        thickness: 1.5,
        elasticity: CALCULIX_ELASTICITY,
        truth: TRUTH,
        // The whole grid.
        trim: Trim {
            rows: 0..136,
            cols: 0..148,
        },
    },
];

/// Displacements with Ludwik hardening.
pub const LUDWIK_DISPLACEMENT_DATASETS: [DisplacementDataset<LudwikParams>; 1] =
    [DisplacementDataset {
        name: "fe_ludwik",
        description: "exact FE displacements from CalculiX, Ludwik hardening",
        dir: "data/fe_ludwik",
        origin: "not found; make it with scripts/fe/specimen.py --hardening ludwik",
        thickness: 1.5,
        elasticity: LUDWIK_ELASTICITY,
        truth: LUDWIK_TRUTH,
        // The whole grid.
        trim: Trim {
            rows: 0..136,
            cols: 0..148,
        },
    }];

impl DisplacementDataset {
    /// Of [`DISPLACEMENT_DATASETS`].
    pub fn find(name: &str) -> Option<&'static DisplacementDataset> {
        DISPLACEMENT_DATASETS.iter().find(|d| d.name == name)
    }
}

impl DisplacementDataset<Truth> {
    /// With any hardening law.
    pub fn find_any(name: &str) -> Option<Self> {
        let linear = DisplacementDataset::find(name).map(DisplacementDataset::any_law);
        let ludwik = || LUDWIK_DISPLACEMENT_DATASETS.iter().find(|d| d.name == name);
        linear.or_else(|| ludwik().map(DisplacementDataset::any_law))
    }
}

impl<M> DisplacementDataset<M> {
    fn any_law(&self) -> DisplacementDataset<Truth>
    where
        M: Copy + Into<Truth>,
    {
        DisplacementDataset {
            name: self.name,
            description: self.description,
            dir: self.dir,
            origin: self.origin,
            thickness: self.thickness,
            elasticity: self.elasticity,
            truth: self.truth.into(),
            trim: self.trim.clone(),
        }
    }

    pub fn path(&self) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join(self.dir)
    }

    pub fn load(&self) -> Result<DisplacementTest, LoadError> {
        let path = self.path();
        if !path.is_dir() {
            return Err(LoadError::inconsistent(&path, self.origin));
        }
        DisplacementTest::from_folder(&path)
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
#[derive(Clone, Copy, Debug)]
pub struct Dataset<M = LinearHardeningParams> {
    pub name: &'static str,
    pub description: &'static str,
    /// Relative to the repository root.
    pub dir: &'static str,
    pub elasticity: Elasticity,
    /// Parameters used to generate the data.
    pub truth: M,
}

impl Dataset {
    /// Of [`DATASETS`].
    pub fn find(name: &str) -> Option<&'static Dataset> {
        DATASETS.iter().find(|d| d.name == name)
    }
}

impl Dataset<Truth> {
    /// With any hardening law.
    pub fn find_any(name: &str) -> Option<Self> {
        let linear = Dataset::find(name).map(Dataset::any_law);
        let ludwik = || LUDWIK_DATASETS.iter().find(|d| d.name == name);
        linear.or_else(|| ludwik().map(Dataset::any_law))
    }
}

impl<M> Dataset<M> {
    fn any_law(&self) -> Dataset<Truth>
    where
        M: Copy + Into<Truth>,
    {
        Dataset {
            name: self.name,
            description: self.description,
            dir: self.dir,
            elasticity: self.elasticity,
            truth: self.truth.into(),
        }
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

    fn deformation_path(&self) -> PathBuf {
        self.path().join("F")
    }

    /// Large deformation where the dataset has a deformation gradient.
    pub fn default_formulation(&self) -> Formulation {
        if self.deformation_path().is_dir() {
            Formulation::LargeDeformation
        } else {
            Formulation::SmallStrain
        }
    }

    /// Deformation gradient, which must match `measurements` in shape.
    pub fn load_deformation(
        &self,
        measurements: &Measurements,
    ) -> Result<GradientSeries, LoadError> {
        deformation_from_folder(&self.path(), measurements)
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

/// The deformation gradient in `F/` of a folder, which must match `measurements` in
/// shape.
pub fn deformation_from_folder(
    folder: &Path,
    measurements: &Measurements,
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
    if deformation.shape != measurements.strain.shape
        || deformation.ntime() != measurements.strain.ntime()
    {
        return Err(LoadError::inconsistent(
            &folder,
            "deformation gradient and strain differ in shape",
        ));
    }
    Ok(deformation)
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
