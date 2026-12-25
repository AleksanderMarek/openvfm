//! What to identify from: datasets of `datasets.toml`, folders with data and folders of
//! such folders, with the settings beside the data and those of the command line.

use std::path::{Component, Path, PathBuf};

use vfm_rust::fast::Elasticity;
use vfm_rust::io::datasets::{
    DataKind, Dataset, Datasets, DisplacementDataset, Entry, Found, Layout, Truth, find_tests,
};
use vfm_rust::io::loaders::LoadError;
use vfm_rust::strain::bending::Bending;
use vfm_rust::strain::displacement::{Smoothing, Spacing, Trim};
use vfm_rust::strain::modes::Modes;

/// Default widths of the two methods, in grid points.
const LINEAR_SIGMA: f64 = 2.65;

const GAUSSIAN_SIGMA: f64 = 2.0;

/// What the command line names: one mechanical test or several, fitted together.
pub(super) struct Selection {
    pub(super) tests: Vec<MechanicalTest>,
    /// `None` for a dataset or a folder with data.
    pub(super) group: Option<Group>,
}

/// The folder which holds the folders with data.
pub(super) struct Group {
    pub(super) folder: String,
    pub(super) description: Option<String>,
    /// Folders without data.
    pub(super) skipped: Vec<String>,
}

pub(super) struct MechanicalTest {
    /// Of the dataset; the path as given for a folder; the name of a folder in a group.
    pub(super) name: String,
    /// From x to the rolling direction, in degrees, if known.
    pub(super) angle: Option<f64>,
    pub(super) source: Source,
}

/// What to identify from, with everything needed to read it.
pub(super) enum Source {
    /// Strain or deformation gradient and areas, prepared earlier.
    Prepared(Dataset<Truth>),
    /// The same in a folder given on the command line.
    PreparedFolder(Box<Folder>),
    Displacements(Box<Raw>),
}

/// Prepared data in a folder given on the command line.
pub(super) struct Folder {
    pub(super) path: PathBuf,
    /// [`DataKind::Deformation`] or [`DataKind::Strain`] if asked for.
    pub(super) data: Option<DataKind>,
    /// That of the dataset or `dataset.toml`.
    pub(super) trim: Option<Trim>,
    description: Option<String>,
    elasticity: Elasticity,
    truth: Option<Truth>,
}

pub(super) struct Raw {
    description: Option<String>,
    /// `None` for a folder given on the command line.
    pub(super) dataset: Option<DisplacementDataset<Truth>>,
    pub(super) folder: PathBuf,
    elasticity: Elasticity,
    truth: Option<Truth>,
    pub(super) thickness: f64,
    pub(super) method: Method,
    /// `None` if not asked for.
    pub(super) modes: Option<Modes>,
    pub(super) trim: Option<Trim>,
    /// Rows removed at each loaded end of what `trim` keeps.
    pub(super) ends: usize,
    pub(super) unloaded: Option<PathBuf>,
    pub(super) bending: Bending,
}

/// From displacements to the deformation gradient.
#[derive(Clone, Copy)]
pub(super) enum Method {
    Gaussian {
        smoothing: Option<Smoothing>,
        spacing: Spacing,
    },
    Linear {
        sigma: f64,
    },
    Quadratic {
        sigma: f64,
    },
    ByEdge {
        sigma: f64,
    },
}

/// The choice of `--method`.
#[derive(Clone, Copy, PartialEq)]
pub(super) enum MethodName {
    Gaussian,
    Linear,
    Quadratic,
    ByEdge,
}

impl Source {
    /// If something describes it.
    pub(super) fn description(&self) -> Option<&str> {
        match self {
            Self::Prepared(dataset) => Some(&dataset.description),
            Self::PreparedFolder(folder) => folder.description.as_deref(),
            Self::Displacements(raw) => raw.description.as_deref(),
        }
    }

    pub(super) fn elasticity(&self) -> Elasticity {
        match self {
            Self::Prepared(d) => d.elasticity,
            Self::PreparedFolder(folder) => folder.elasticity,
            Self::Displacements(raw) => raw.elasticity,
        }
    }

    pub(super) fn truth(&self) -> Option<Truth> {
        match self {
            Self::Prepared(d) => Some(d.truth),
            Self::PreparedFolder(folder) => folder.truth,
            Self::Displacements(raw) => raw.truth,
        }
    }
}

/// What the command line says about the data, before it is put together.
#[derive(Default)]
pub(super) struct DataArgs {
    pub(super) name: Option<String>,
    /// `--from`.
    pub(super) from: Option<DataKind>,
    pub(super) youngs_modulus: Option<f64>,
    pub(super) poisson_ratio: Option<f64>,
    pub(super) thickness: Option<f64>,
    pub(super) material_angle: Option<f64>,
    /// The outer `None`, here and below, is for an option which was not given.
    pub(super) sigma: Option<Option<f64>>,
    pub(super) off_centre_window: Option<bool>,
    pub(super) method: Option<MethodName>,
    pub(super) modes: Option<Modes>,
    pub(super) unloaded: Option<PathBuf>,
    pub(super) bending: Option<Bending>,
    pub(super) trim: Option<Option<Trim>>,
    pub(super) ends: Option<usize>,
}

impl DataArgs {
    /// An error if an option was given which only displacements have.
    fn no_displacement_options(&self, name: &str) -> Result<(), String> {
        let displacement_options = [
            ("--thickness", self.thickness.is_some()),
            ("--smoothing", self.sigma.is_some()),
            ("--window", self.off_centre_window.is_some()),
            ("--method", self.method.is_some()),
            ("--modes", self.modes.is_some()),
            ("--unloaded", self.unloaded.is_some()),
            ("--bending", self.bending.is_some()),
            ("--trim", self.trim.is_some()),
            ("--ends", self.ends.is_some()),
        ];
        if let Some((option, _)) = displacement_options.iter().find(|(_, given)| *given) {
            return Err(format!("{option} is for displacements, not '{name}'"));
        }
        Ok(())
    }

    /// What the command line names. `angle_needed` is for a material with axes.
    pub(super) fn selection(self, angle_needed: bool) -> Result<Selection, String> {
        let known = datasets()?;
        let name = match self.name.as_deref() {
            Some(name) => name,
            None => {
                &known
                    .prepared
                    .first()
                    .ok_or("which dataset or folder?")?
                    .name
            }
        };
        let one = |test| Selection {
            tests: vec![test],
            group: None,
        };
        if let Some(mut dataset) = known.prepared.iter().find(|d| d.name == name).cloned() {
            let folder = dataset.path();
            dataset.data = self.from.unwrap_or(dataset.data);
            check_asked(Some(dataset.data), &folder)?;
            if dataset.data == DataKind::Displacements {
                if self.thickness.is_none() {
                    return Err(format!(
                        "'{name}' needs --thickness to be identified from displacements"
                    ));
                }
                let said = Entry {
                    description: Some(dataset.description),
                    youngs_modulus: Some(dataset.elasticity.youngs_modulus),
                    poisson_ratio: Some(dataset.elasticity.poisson_ratio),
                    truth: Some(dataset.truth),
                    ..Entry::default()
                };
                let layout = Layout::Displacements;
                return Ok(one(self.test(name, &folder, layout, said, angle_needed)?));
            }
            self.no_displacement_options(name)?;
            let elasticity = &mut dataset.elasticity;
            elasticity.youngs_modulus = self.youngs_modulus.unwrap_or(elasticity.youngs_modulus);
            elasticity.poisson_ratio = self.poisson_ratio.unwrap_or(elasticity.poisson_ratio);
            return Ok(one(MechanicalTest {
                name: name.to_string(),
                angle: self.angle(name, None, angle_needed)?,
                source: Source::Prepared(dataset),
            }));
        }
        if let Some(dataset) = known.displacements.iter().find(|d| d.name == name).cloned() {
            let said = Entry {
                description: Some(dataset.description.clone()),
                youngs_modulus: Some(dataset.elasticity.youngs_modulus),
                poisson_ratio: Some(dataset.elasticity.poisson_ratio),
                thickness: Some(dataset.thickness),
                material_angle: None,
                trim: dataset.trim.clone(),
                truth: Some(dataset.truth),
                data: Some(DataKind::Displacements),
            };
            let folder = dataset.path();
            if self.layout(Layout::Displacements, &said) == Layout::Prepared {
                self.no_displacement_options(name)?;
            }
            let mut test = self.test(name, &folder, Layout::Displacements, said, angle_needed)?;
            if let Source::Displacements(raw) = &mut test.source {
                raw.dataset = Some(dataset);
            }
            return Ok(one(test));
        }

        let path = Path::new(name);
        if !path.is_dir() {
            return Err(format!(
                "unknown dataset or folder '{name}'\n{}",
                dataset_list(&known)
            ));
        }
        let text = |e: LoadError| e.to_string();
        let (tests, skipped) = match find_tests(path).map_err(text)? {
            Found::One(layout) => {
                let own = Entry::of_folder(path, layout == Layout::Displacements).map_err(text)?;
                let mut said = own.unwrap_or_default();
                if let Some(above) = folder_above(path) {
                    // Another mechanical test speaks for itself alone.
                    let above = match Layout::of(&above) {
                        None => Entry::of_folder_above(&above).map_err(text)?,
                        Some(_) => None,
                    };
                    said = said.or_above(&above.unwrap_or_default());
                }
                if self.layout(layout, &said) == Layout::Prepared {
                    // After what is wrong with the settings.
                    self.elasticity(&said, "")?;
                    self.no_displacement_options(name)?;
                }
                return Ok(one(self.test(name, path, layout, said, angle_needed)?));
            }
            Found::Several { tests, skipped } => (tests, skipped),
        };
        if tests.len() > 1 {
            let of_one = [
                ("--material-angle", self.material_angle.is_some()),
                ("--unloaded", self.unloaded.is_some()),
            ];
            if let Some((option, _)) = of_one.iter().find(|(_, given)| *given) {
                return Err(format!(
                    "{option} is for one mechanical test, and '{name}' has {}",
                    tests.len()
                ));
            }
        }
        let above = Entry::of_folder_above(path).map_err(text)?;
        let above = above.unwrap_or_default();
        let tests = (tests.iter())
            .map(|(folder, layout)| {
                let own = Entry::of_folder(folder, *layout == Layout::Displacements);
                let said = own.map_err(text)?.unwrap_or_default().or_above(&above);
                Ok((folder, *layout, said))
            })
            .collect::<Result<Vec<_>, String>>()?;
        let prepared =
            |(_, layout, said): &(_, Layout, Entry)| self.layout(*layout, said) == Layout::Prepared;
        if tests.iter().all(prepared) {
            self.no_displacement_options(name)?;
        }
        let tests = (tests.into_iter())
            .map(|(folder, layout, said)| {
                self.test(&short_name(folder), folder, layout, said, angle_needed)
            })
            .collect::<Result<_, String>>()?;
        Ok(Selection {
            tests,
            group: Some(Group {
                folder: name.to_string(),
                description: above.description,
                skipped: skipped.iter().map(|folder| short_name(folder)).collect(),
            }),
        })
    }

    /// The form in which a folder of this layout is read.
    fn layout(&self, layout: Layout, said: &Entry) -> Layout {
        match self.from.or(said.data) {
            None => layout,
            Some(DataKind::Displacements) => Layout::Displacements,
            Some(_) => Layout::Prepared,
        }
    }

    /// In a folder, with what its `dataset.toml` and the one above say.
    fn test(
        &self,
        name: &str,
        folder: &Path,
        layout: Layout,
        said: Entry,
        angle_needed: bool,
    ) -> Result<MechanicalTest, String> {
        // The name is known if it was given.
        let which = if self.name.as_deref() == Some(name) {
            String::new()
        } else {
            format!("{name}: ")
        };
        let elasticity = self.elasticity(&said, &which)?;
        // --from wins over the key of the file.
        let asked = self.from.or(said.data);
        check_asked(asked, folder)?;
        let source = match self.layout(layout, &said) {
            Layout::Prepared => Source::PreparedFolder(Box::new(Folder {
                path: folder.to_path_buf(),
                data: asked,
                trim: said.trim,
                description: said.description,
                elasticity,
                truth: said.truth,
            })),
            Layout::Displacements => Source::Displacements(Box::new(Raw {
                description: said.description,
                dataset: None,
                folder: folder.to_path_buf(),
                elasticity,
                truth: said.truth,
                thickness: required(self.thickness, said.thickness, &which, "thickness")?,
                method: self.method()?,
                modes: self.modes,
                trim: self.trim.clone().unwrap_or(said.trim),
                ends: self.ends.unwrap_or(0),
                unloaded: self.unloaded.clone(),
                bending: self.bending.unwrap_or_default(),
            })),
        };
        Ok(MechanicalTest {
            name: name.to_string(),
            angle: self.angle(name, said.material_angle, angle_needed)?,
            source,
        })
    }

    fn elasticity(&self, said: &Entry, which: &str) -> Result<Elasticity, String> {
        let (e, nu) = (said.youngs_modulus, said.poisson_ratio);
        Ok(Elasticity {
            youngs_modulus: required(self.youngs_modulus, e, which, "youngs_modulus")?,
            poisson_ratio: required(self.poisson_ratio, nu, which, "poisson_ratio")?,
        })
    }

    fn angle(&self, name: &str, said: Option<f64>, needed: bool) -> Result<Option<f64>, String> {
        match self.material_angle.or(said) {
            None if needed => Err(format!(
                "Hill48 and Yld2000-2D need the angle from the horizontal axis x to the rolling \
                 direction, and '{name}' has none: write material_angle in its dataset.toml, or \
                 for one mechanical test give --material-angle. It is 90 minus the angle \
                 between the pull and the rolling direction"
            )),
            angle => Ok(angle),
        }
    }

    fn method(&self) -> Result<Method, String> {
        // Without --method, the options which only the Gaussian has choose it.
        let gaussian = self.off_centre_window.is_some() || self.sigma == Some(None);
        let name = self.method.unwrap_or(if gaussian {
            MethodName::Gaussian
        } else {
            MethodName::Linear
        });
        if name != MethodName::Gaussian {
            if self.off_centre_window.is_some() {
                return Err("--window is for --method gaussian".to_string());
            }
            let sigma = self.sigma.unwrap_or(Some(LINEAR_SIGMA));
            let sigma =
                sigma.ok_or("--method linear, quadratic or by-edge needs a --smoothing width")?;
            return Ok(match name {
                MethodName::Quadratic => Method::Quadratic { sigma },
                MethodName::ByEdge => Method::ByEdge { sigma },
                _ => Method::Linear { sigma },
            });
        }
        let sigma = self.sigma.unwrap_or(Some(GAUSSIAN_SIGMA));
        let off_centre = self.off_centre_window.unwrap_or(false);
        if off_centre && sigma.is_none() {
            return Err("--window needs smoothing".to_string());
        }
        Ok(Method::Gaussian {
            smoothing: sigma.map(if off_centre {
                Smoothing::off_centre
            } else {
                Smoothing::centred
            }),
            spacing: if off_centre {
                Spacing::Mean
            } else {
                Spacing::PerAxis
            },
        })
    }
}

/// What was asked for must be in the folder. A folder which is not there is reported
/// when it is read.
fn check_asked(asked: Option<DataKind>, folder: &Path) -> Result<(), String> {
    match asked {
        Some(data) if folder.is_dir() => data.check(folder).map_err(|e| e.to_string()),
        _ => Ok(()),
    }
}

fn required(given: Option<f64>, said: Option<f64>, which: &str, key: &str) -> Result<f64, String> {
    given.or(said).ok_or_else(|| {
        format!(
            "{which}a folder needs --{}, or {key} in a dataset.toml in it or in the folder above",
            key.replace('_', "-")
        )
    })
}

/// The folder which holds `folder`, as the path says: a link counts where it is, not where
/// it leads.
fn folder_above(folder: &Path) -> Option<PathBuf> {
    let full = match folder.components().next_back() {
        Some(Component::ParentDir) => folder.canonicalize(),
        _ => std::path::absolute(folder),
    };
    Some(full.ok()?.parent()?.to_path_buf())
}

fn short_name(folder: &Path) -> String {
    let name = folder.file_name().unwrap_or(folder.as_os_str());
    name.to_string_lossy().into_owned()
}

/// Those of `datasets.toml`; none if there is no such file, as folders need none.
pub(super) fn datasets() -> Result<Datasets, String> {
    if !Datasets::repository_file().exists() {
        return Ok(Datasets::default());
    }
    Datasets::of_repository().map_err(|e| e.to_string())
}

pub(super) fn dataset_list(known: &Datasets) -> String {
    let line = |name: &str, description: &str| format!("  {name:<22}  {description}\n");
    let prepared = known.prepared.iter();
    let prepared: String = prepared.map(|d| line(&d.name, &d.description)).collect();
    let raw = known.displacements.iter();
    let raw: String = raw.map(|d| line(&d.name, &d.description)).collect();
    let default = known.prepared.first().map_or("none", |d| &d.name);
    format!("Datasets (default {default}):\n{prepared}Raw displacements:\n{raw}")
}
