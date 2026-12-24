//! The configuration of datasets in TOML: `datasets.toml` with one entry per dataset, and
//! the same entry as `dataset.toml` inside a data folder. Every error names the file and
//! the key.

use std::path::{Path, PathBuf};

use toml::{Table, Value};

use super::{Dataset, DisplacementDataset, Truth};
use crate::fast::{Elasticity, LinearHardeningParams, LudwikParams, Parameters};
use crate::io::loaders::LoadError;
use crate::strain::displacement::Trim;

/// The name of the file which describes the data of its folder.
pub const FOLDER_FILE: &str = "dataset.toml";

const KEYS: [&str; 9] = [
    "description",
    "data",
    "dir",
    "youngs_modulus",
    "poisson_ratio",
    "truth",
    "thickness",
    "trim",
    "origin",
];
/// Only in a `dataset.toml`.
const ANGLE_KEY: &str = "material_angle";
/// Those which only raw displacements have.
const DISPLACEMENT_KEYS: [&str; 3] = ["thickness", "trim", "origin"];

/// The named datasets of one file, in its order.
#[derive(Clone, Debug, Default)]
pub struct Datasets {
    /// Strain or deformation gradient and areas, prepared earlier.
    pub prepared: Vec<Dataset<Truth>>,
    /// Raw DIC displacements.
    pub displacements: Vec<DisplacementDataset<Truth>>,
}

impl Datasets {
    /// `datasets.toml` at the root of this repository.
    pub fn repository_file() -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("datasets.toml")
    }

    /// Those of [`Datasets::repository_file`].
    pub fn of_repository() -> Result<Self, LoadError> {
        Self::from_file(&Self::repository_file())
    }

    /// Read `file`, whose folders are relative to the folder it is in.
    pub fn from_file(file: &Path) -> Result<Self, LoadError> {
        let root = file.parent().unwrap_or(Path::new(""));
        let mut datasets = Self::default();
        for (name, value) in read(file)? {
            let Value::Table(table) = value else {
                return Err(error(
                    file,
                    format!("'{name}' is not an entry: keys belong under [a dataset name]"),
                ));
            };
            let section = Section {
                file,
                name: Some(&name),
                table: &table,
            };
            section.only(&KEYS)?;
            let description = section.required("description", Section::text)?;
            let dir = root.join(section.required("dir", Section::text)?);
            let displacements = section.required("data", Section::data)?;
            let entry = section.entry(Some(displacements))?;
            let elasticity = Elasticity {
                youngs_modulus: (entry.youngs_modulus)
                    .ok_or_else(|| section.missing("youngs_modulus"))?,
                poisson_ratio: (entry.poisson_ratio)
                    .ok_or_else(|| section.missing("poisson_ratio"))?,
            };
            let truth = entry.truth.ok_or_else(|| section.missing("truth"))?;
            if displacements {
                let origin = section.text("origin")?;
                datasets.displacements.push(DisplacementDataset {
                    name: name.clone(),
                    description,
                    dir,
                    origin: origin.unwrap_or_else(|| "not found".to_string()),
                    thickness: (entry.thickness).ok_or_else(|| section.missing("thickness"))?,
                    elasticity,
                    truth,
                    trim: entry.trim,
                });
            } else {
                datasets.prepared.push(Dataset {
                    name: name.clone(),
                    description,
                    dir,
                    elasticity,
                    truth,
                });
            }
        }
        Ok(datasets)
    }
}

/// What a `dataset.toml` says about the data of its folder. Everything can be left out:
/// the folder above or the user may give it.
#[derive(Clone, Debug, Default)]
pub struct Entry {
    pub description: Option<String>,
    /// In MPa.
    pub youngs_modulus: Option<f64>,
    pub poisson_ratio: Option<f64>,
    /// In mm. Only displacements need it.
    pub thickness: Option<f64>,
    /// From x to the rolling direction, positive towards y, in degrees; see
    /// [`Problem::with_material_angle`](crate::fast::Problem::with_material_angle).
    pub material_angle: Option<f64>,
    /// `None` for the whole grid.
    pub trim: Option<Trim>,
    /// `None` if the parameters are not known.
    pub truth: Option<Truth>,
}

impl Entry {
    /// The `dataset.toml` of `folder`, if it has one. `displacements` says whether the
    /// folder holds raw displacements or prepared strain.
    pub fn of_folder(folder: &Path, displacements: bool) -> Result<Option<Self>, LoadError> {
        Self::read(folder, |section| {
            if section.data("data")?.is_some_and(|d| d != displacements) {
                let found = if displacements {
                    "displacements"
                } else {
                    "strain"
                };
                return Err(
                    section.wrong("data", &format!("differs from the folder, with {found}"))
                );
            }
            section.entry(Some(displacements))
        })
    }

    /// The `dataset.toml` of a folder which holds folders with data, if it has one: what
    /// it says is for all of them.
    pub fn of_folder_above(folder: &Path) -> Result<Option<Self>, LoadError> {
        Self::read(folder, |section| {
            for key in ["data", "trim"] {
                if section.table.contains_key(key) {
                    let what = "belongs to the dataset.toml of one mechanical test, not above it";
                    return Err(section.wrong(key, what));
                }
            }
            section.entry(None)
        })
    }

    fn read(
        folder: &Path,
        entry: impl Fn(&Section) -> Result<Self, LoadError>,
    ) -> Result<Option<Self>, LoadError> {
        let file = folder.join(FOLDER_FILE);
        if !file.exists() {
            return Ok(None);
        }
        let table = read(&file)?;
        let section = Section {
            file: &file,
            name: None,
            table: &table,
        };
        section.only(&[&KEYS[..], &[ANGLE_KEY]].concat())?;
        if let Some(key) = ["dir", "origin"].iter().find(|k| table.contains_key(**k)) {
            return Err(section.wrong(
                key,
                "belongs to datasets.toml: here the folder is the dataset",
            ));
        }
        entry(&section).map(Some)
    }

    /// With what is missing here taken from the folder above. A description and a trim
    /// are of one mechanical test and stay as they are.
    pub fn or_above(self, above: &Self) -> Self {
        Self {
            youngs_modulus: self.youngs_modulus.or(above.youngs_modulus),
            poisson_ratio: self.poisson_ratio.or(above.poisson_ratio),
            thickness: self.thickness.or(above.thickness),
            material_angle: self.material_angle.or(above.material_angle),
            truth: self.truth.or(above.truth),
            ..self
        }
    }
}

fn error(file: &Path, reason: String) -> LoadError {
    LoadError::inconsistent(file, reason)
}

fn read(file: &Path) -> Result<Table, LoadError> {
    let text = std::fs::read_to_string(file).map_err(|e| LoadError::io(file, e))?;
    text.parse()
        .map_err(|e: toml::de::Error| error(file, e.to_string()))
}

/// The keys of one entry.
struct Section<'a> {
    file: &'a Path,
    /// `None` for a `dataset.toml`.
    name: Option<&'a str>,
    table: &'a Table,
}

impl Section<'_> {
    fn fail(&self, what: String) -> LoadError {
        let entry = self.name.map_or(String::new(), |name| format!("[{name}] "));
        error(self.file, format!("{entry}{what}"))
    }

    fn missing(&self, key: &str) -> LoadError {
        self.fail(format!("missing key '{key}'"))
    }

    fn wrong(&self, key: &str, what: &str) -> LoadError {
        self.fail(format!("key '{key}' {what}"))
    }

    fn only(&self, known: &[&str]) -> Result<(), LoadError> {
        match self.table.keys().find(|k| !known.contains(&k.as_str())) {
            Some(key) => Err(self.fail(format!("unknown key '{key}'"))),
            None => Ok(()),
        }
    }

    fn required<T>(
        &self,
        key: &str,
        get: impl Fn(&Self, &str) -> Result<Option<T>, LoadError>,
    ) -> Result<T, LoadError> {
        get(self, key)?.ok_or_else(|| self.missing(key))
    }

    fn text(&self, key: &str) -> Result<Option<String>, LoadError> {
        match self.table.get(key) {
            None => Ok(None),
            Some(Value::String(text)) => Ok(Some(text.clone())),
            Some(_) => Err(self.wrong(key, "must be a string")),
        }
    }

    /// Finite, whole or not.
    fn number(&self, key: &str) -> Result<Option<f64>, LoadError> {
        let number = match self.table.get(key) {
            None => return Ok(None),
            Some(Value::Integer(v)) => *v as f64,
            Some(Value::Float(v)) => *v,
            Some(_) => return Err(self.wrong(key, "must be a number")),
        };
        if !number.is_finite() {
            return Err(self.wrong(key, "must be a finite number"));
        }
        Ok(Some(number))
    }

    /// `true` for displacements.
    fn data(&self, key: &str) -> Result<Option<bool>, LoadError> {
        match self.text(key)?.as_deref() {
            None => Ok(None),
            Some("strain") => Ok(Some(false)),
            Some("displacements") => Ok(Some(true)),
            Some(other) => {
                Err(self.wrong(key, &format!("is '{other}', not strain or displacements")))
            }
        }
    }

    /// `displacements` is `None` where it is not known, above the folders with data.
    fn entry(&self, displacements: Option<bool>) -> Result<Entry, LoadError> {
        if displacements == Some(false) {
            let given = DISPLACEMENT_KEYS
                .iter()
                .find(|k| self.table.contains_key(**k));
            if let Some(key) = given {
                return Err(self.wrong(key, "is for displacements, not prepared strain"));
            }
        }
        let checked = |key: &str, valid: fn(f64) -> bool, rule: &str| match self.number(key)? {
            Some(value) if !valid(value) => Err(self.wrong(key, rule)),
            value => Ok(value),
        };
        let trim = self.text("trim")?.map(|text| {
            Trim::parse(&text)
                .ok_or_else(|| self.wrong("trim", "must be R0:R1,C0:C1 with R0 < R1 and C0 < C1"))
        });
        Ok(Entry {
            description: self.text("description")?,
            youngs_modulus: checked("youngs_modulus", |e| e > 0.0, "must be positive")?,
            poisson_ratio: checked(
                "poisson_ratio",
                |nu| nu > -1.0 && nu < 0.5,
                "must be between -1 and 0.5",
            )?,
            thickness: checked("thickness", |t| t > 0.0, "must be positive")?,
            material_angle: checked(
                ANGLE_KEY,
                |angle| angle.abs() <= 180.0,
                "must be between -180 and 180 degrees",
            )?,
            trim: trim.transpose()?,
            truth: self.truth()?,
        })
    }

    fn truth(&self) -> Result<Option<Truth>, LoadError> {
        let table = match self.table.get("truth") {
            None => return Ok(None),
            Some(Value::Table(table)) => table,
            Some(_) => return Err(self.wrong("truth", "must be a table { hardening = .. }")),
        };
        // Errors of the keys inside name both.
        let name = self.name.map(|name| format!("{name}.truth"));
        let section = Section {
            file: self.file,
            name: Some(name.as_deref().unwrap_or("truth")),
            table,
        };
        match section.required("hardening", Section::text)?.as_str() {
            "linear" => section.params(
                ["y0", "h"],
                |[y0, h]| LinearHardeningParams { y0, h },
                "Y0 > 0 and H >= 0",
            ),
            "ludwik" => section.params(
                ["y0", "k", "n"],
                |[y0, k, n]| LudwikParams { y0, k, n },
                "Y0 > 0, K > 0 and 0 < n <= 1",
            ),
            other => {
                Err(section.wrong("hardening", &format!("is '{other}', not linear or ludwik")))
            }
        }
        .map(Some)
    }

    /// The parameters of a law, by their names in lower case. `rule` is what they satisfy.
    fn params<M: Parameters + Into<Truth>, const N: usize>(
        &self,
        keys: [&str; N],
        law: fn([f64; N]) -> M,
        rule: &str,
    ) -> Result<Truth, LoadError> {
        let mut known = vec!["hardening"];
        known.extend(keys);
        self.only(&known)?;
        let mut values = [0.0; N];
        for (value, key) in values.iter_mut().zip(keys) {
            *value = self.required(key, Self::number)?;
        }
        let params = law(values);
        if !params.is_admissible() {
            return Err(self.fail(format!("keys '{}' need {rule}", keys.join("', '"))));
        }
        Ok(params.into())
    }
}
