//! What the command line can say, and the parsing of it.

use std::path::{Path, PathBuf};

use vfm_rust::fast::{
    Elasticity, LinearHardeningParams, LudwikParams, SensitivityKind, SensitivityOptions,
    SwiftParams, Unloading, UpdateRule, VoceParams,
};
use vfm_rust::io::datasets::{Dataset, Datasets, DisplacementDataset, Entry, Formulation, Truth};
use vfm_rust::strain::bending::Bending;
use vfm_rust::strain::displacement::{Smoothing, Spacing, Trim};
use vfm_rust::strain::modes::Modes;

use super::laws::check_points;

pub(super) const USAGE: &str = "\
Identify Y0 and H of a von Mises material with linear hardening, or the parameters
of Ludwik, Swift or Voce hardening.

Usage: vfm_rust [DATASET | FOLDER] [OPTIONS]

DATASET is one of those listed below, from datasets.toml. FOLDER holds raw DIC displacements on a
grid aligned with the axes: X.csv and Y.csv (reference coordinates in mm), Ux/
and Uy/ (one <step>.csv per load step, from 0) and FGlob.csv (force in N).
Stereo DIC can add Uz/, the displacement towards the cameras.
Empty cells and NaN are outside the specimen. A FOLDER needs --thickness,
--youngs-modulus and --poisson-ratio, and has no errors against truth, unless it has a
dataset.toml with them, in the form of an entry of datasets.toml. Options win over it.
A FOLDER with strain/ instead of Ux/ and Uy/ holds prepared strain: X.csv, Y.csv,
area.csv (with the thickness in it), FGlob.csv, strain/{c11,c22,c12}/<step>.csv and,
for large deformation, F/{c11,c12,c21,c22}/<step>.csv.

  --hardening LAW linear, Y = Y0 + H p; ludwik, Y = Y0 + K p^n; swift,
                  Y = K (e0 + p)^n; or voce, Y = Yinf - (Yinf - Y0) exp(-C p), with
                  p the equivalent plastic strain. C has no unit. If the dataset was
                  made with another law, there are no errors against truth
                  [default: linear, whatever the dataset]
  --start Y0,H    starting point, stresses in MPa; repeat for several. Y0,K,n for
                  ludwik, K,e0,n for swift and Y0,Yinf,C for voce, with
                  Yinf >= Y0 [default: 210,1600  120,500  350,4000 for linear;
                  300,1000,0.6  100,200,0.2  210,1600,1 for ludwik;
                  500,0.01,0.2  1500,0.1,0.5  200,0.001,0.05 for swift;
                  200,400,10  300,350,50  100,1000,3 for voce]
  --lower Y0,H, --upper Y0,H
                  bounds, with the parameters in the same order; what ends on one is
                  marked [default: none for linear; 10,10,0.05 and 2000,10000,1 for
                  ludwik; 10,1e-6,0.01 and 10000,1,1 for swift; 10,10,0.01 and
                  2000,10000,1000 for voce]
  --formulation F small (strain) or large (deformation gradient)
                  [default: large for displacements and datasets with F,
                  else small]
  --fields F      virtual fields: uniform, or sensitivity-based from the total or
                  incremental stress sensitivity [default: uniform]
  --unloading U   where a point which yielded in the previous step is elastic in
                  this one, mostly by noise: none, take the measured strain as it
                  is; hold, report the stress of the previous step, once;
                  extrapolate, repeat the previous strain increment;
                  hold-until-yield, report the stress of the last plastic step
                  until the point yields again. All but none are wrong where the
                  specimen really unloads [default: none]
  --youngs-modulus E
                  in MPa [default: that of the dataset]
  --poisson-ratio NU
                  between -1 and 0.5 [default: that of the dataset]
  --threads N     worker threads [default: all logical cores]
  --repeats N     runs behind each min and median time [default: 20]
  --write DIR     write CSV files: fits.csv with every fit and, for the first which
                  converged, stress (material frame for large deformation), the
                  virtual work of every load step (work_*.csv), and what was
                  identified from, which makes DIR a FOLDER with prepared strain
  --scalar        also run the slow scalar reference
  --check-steps   tell whether the test has enough load steps: after the fits, leave
                  out every second step, once for each half, fit again and report how
                  far the flow curve moves. Two more fits; not valid for incremental
                  fields
  --help          show this text

Displacements only:
  --thickness T   of the specimen, in mm [default: that of the dataset]
  --method M      from displacements to F: linear, planes fitted around each point;
                  quadratic, the same inside, with less bias where strain changes
                  towards an edge and more noise there; by-edge, quadratic at notches
                  and holes and linear at straight sides and loaded ends; or gaussian,
                  smoothing and differences [default: linear; gaussian with --window
                  or --smoothing none]
  --smoothing S   standard deviation of the Gaussian weights of every method, in
                  grid points; none, gaussian only, for differences alone
                  [default: 2 for gaussian, 2.65 for the others]
  --window W      smoothing window of the gaussian method: centred, 2 ceil(3 S) + 1
                  points, or matlab, the even window of floor(6 S) points and the
                  grid spacing of the MATLAB original [default: centred]
  --modes N       modes in time to keep: auto, those which stand out from noise (at
                  least 20 load steps), a number, or all [default: all]
  --unloaded DIR  Ux/ and Uy/, X.csv and Y.csv of images taken before loading, with
                  the same points and reference image; their mean is subtracted
  --bending B     with Uz/, what to do with the strain of bending and twist, which
                  the measured face has and the middle of the sheet has not: remove,
                  by one polynomial of order 3 in X and Y fitted to W in each image;
                  remove:N, of order N, from 2 to 10; or keep. Without Uz/ it changes
                  nothing [default: remove]
  --trim R0:R1,C0:C1
                  rows and columns to identify from, 0-based, without R1 and C1;
                  derivatives use the whole grid. none keeps everything
                  [default: that of the dataset; none for a FOLDER]
  --ends N        rows to remove at each loaded end, the first and the last ones of
                  what --trim keeps, after the derivatives are taken [default: 0]
Points of a ragged outline without a neighbour along an axis are dropped.
With local fits or --modes, the noise of F which changes between load steps
is reported, and for linear the width which suits it.

Small strain from displacements is ln V, with work over the undeformed specimen.

Sensitivity-based virtual fields only:
  --mesh NX,NY    virtual elements along x and y [default: 10,10]
  --dx D          relative perturbation of each parameter; a tuning parameter,
                  between 0 and 1 [default: 0.15]
  --scale-fraction S
                  part of the load steps, those with most internal work, whose
                  mean scales the residuals [default: 0.3]
  --update U      every (iteration), selective, or selective:TOL,DIV: once a
                  step is below TOL, which each update divides by DIV
                  [default: selective:0.1,3.1]
";

/// Default widths of the two methods, in grid points.
const LINEAR_SIGMA: f64 = 2.65;

const GAUSSIAN_SIGMA: f64 = 2.0;

/// The choice of `--hardening`.
#[derive(Clone, Copy, Default)]
pub(super) enum LawName {
    #[default]
    Linear,
    Ludwik,
    Swift,
    Voce,
}

/// What to identify from, with everything needed to read it.
pub(super) enum Source {
    /// Strain or deformation gradient and areas, prepared earlier.
    Prepared(Dataset<Truth>),
    /// The same in a folder given on the command line.
    PreparedFolder(Box<Folder>),
    Displacements(Box<Raw>),
}

/// Prepared strain in a folder given on the command line.
pub(super) struct Folder {
    pub(super) path: String,
    pub(super) description: Option<String>,
    elasticity: Elasticity,
    truth: Option<Truth>,
}

pub(super) struct Raw {
    /// Of the dataset; the path as given for a folder.
    name: String,
    pub(super) description: Option<String>,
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
enum MethodName {
    Gaussian,
    Linear,
    Quadratic,
    ByEdge,
}

impl Source {
    pub(super) fn name(&self) -> &str {
        match self {
            Self::Prepared(d) => &d.name,
            Self::PreparedFolder(folder) => &folder.path,
            Self::Displacements(raw) => &raw.name,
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

pub(super) struct Options {
    pub(super) source: Source,
    /// `None` for the default of the source.
    pub(super) formulation: Option<Formulation>,
    /// `None` for the uniform virtual field.
    pub(super) kind: Option<SensitivityKind>,
    /// Settings of the sensitivity-based fields; `kind` there is not used.
    pub(super) sensitivity: SensitivityOptions,
    pub(super) update: UpdateRule,
    pub(super) unloading: Unloading,
    pub(super) law: LawName,
    /// As written, because what they mean depends on the law. None for its defaults.
    pub(super) starts: Vec<String>,
    pub(super) lower: Option<String>,
    pub(super) upper: Option<String>,
    /// 0 lets rayon choose.
    pub(super) threads: usize,
    pub(super) repeats: usize,
    pub(super) scalar: bool,
    pub(super) check_steps: bool,
    pub(super) write: Option<PathBuf>,
}

/// What the command line says about the data, before it is put together.
#[derive(Default)]
struct DataArgs {
    name: Option<String>,
    youngs_modulus: Option<f64>,
    poisson_ratio: Option<f64>,
    thickness: Option<f64>,
    /// The outer `None`, here and below, is for an option which was not given.
    sigma: Option<Option<f64>>,
    matlab_window: Option<bool>,
    method: Option<MethodName>,
    modes: Option<Modes>,
    unloaded: Option<PathBuf>,
    bending: Option<Bending>,
    trim: Option<Option<Trim>>,
    ends: Option<usize>,
}

impl DataArgs {
    /// An error if an option was given which only displacements have.
    fn no_displacement_options(&self, name: &str) -> Result<(), String> {
        let displacement_options = [
            ("--thickness", self.thickness.is_some()),
            ("--smoothing", self.sigma.is_some()),
            ("--window", self.matlab_window.is_some()),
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

    fn source(self) -> Result<Source, String> {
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
        let prepared = known.prepared.iter().find(|d| d.name == name);
        if let Some(mut dataset) = prepared.cloned() {
            self.no_displacement_options(name)?;
            let elasticity = &mut dataset.elasticity;
            elasticity.youngs_modulus = self.youngs_modulus.unwrap_or(elasticity.youngs_modulus);
            elasticity.poisson_ratio = self.poisson_ratio.unwrap_or(elasticity.poisson_ratio);
            return Ok(Source::Prepared(dataset));
        }

        let dataset = known.displacements.iter().find(|d| d.name == name).cloned();
        let path = Path::new(name);
        if dataset.is_none() && !path.is_dir() {
            return Err(format!(
                "unknown dataset or folder '{name}'\n{}",
                dataset_list(&known)
            ));
        }
        let prepared = dataset.is_none() && path.join("strain").is_dir();
        let file = match dataset {
            Some(_) => None,
            None => Entry::of_folder(path, !prepared).map_err(|e| e.to_string())?,
        };
        let required = |given: Option<f64>, configured: Option<f64>, option: &str| {
            given
                .or(configured)
                .ok_or(format!("a folder needs {option}"))
        };
        let configured = (dataset.as_ref().map(|d| d.elasticity))
            .or_else(|| file.as_ref().map(|f| f.elasticity));
        let elasticity = Elasticity {
            youngs_modulus: required(
                self.youngs_modulus,
                configured.map(|e| e.youngs_modulus),
                "--youngs-modulus",
            )?,
            poisson_ratio: required(
                self.poisson_ratio,
                configured.map(|e| e.poisson_ratio),
                "--poisson-ratio",
            )?,
        };
        if prepared {
            self.no_displacement_options(name)?;
            return Ok(Source::PreparedFolder(Box::new(Folder {
                path: name.to_string(),
                description: file.as_ref().and_then(|f| f.description.clone()),
                elasticity,
                truth: file.and_then(|f| f.truth),
            })));
        }
        let configured = (dataset.as_ref().map(|d| d.thickness))
            .or_else(|| file.as_ref().and_then(|f| f.thickness));
        let thickness = required(self.thickness, configured, "--thickness")?;
        let method = self.method()?;
        Ok(Source::Displacements(Box::new(Raw {
            name: name.to_string(),
            description: (dataset.as_ref().map(|d| d.description.clone()))
                .or_else(|| file.as_ref().and_then(|f| f.description.clone())),
            folder: (dataset.as_ref()).map_or_else(|| PathBuf::from(name), |d| d.path()),
            elasticity,
            truth: (dataset.as_ref().map(|d| d.truth))
                .or_else(|| file.as_ref().and_then(|f| f.truth)),
            thickness,
            method,
            modes: self.modes,
            trim: self.trim.unwrap_or_else(|| {
                (dataset.as_ref().and_then(|d| d.trim.clone()))
                    .or_else(|| file.and_then(|f| f.trim))
            }),
            ends: self.ends.unwrap_or(0),
            dataset,
            unloaded: self.unloaded,
            bending: self.bending.unwrap_or_default(),
        })))
    }

    fn method(&self) -> Result<Method, String> {
        // Without --method, the options which only the Gaussian has choose it.
        let gaussian = self.matlab_window.is_some() || self.sigma == Some(None);
        let name = self.method.unwrap_or(if gaussian {
            MethodName::Gaussian
        } else {
            MethodName::Linear
        });
        if name != MethodName::Gaussian {
            if self.matlab_window.is_some() {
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
        let matlab = self.matlab_window.unwrap_or(false);
        if matlab && sigma.is_none() {
            return Err("--window needs smoothing".to_string());
        }
        Ok(Method::Gaussian {
            smoothing: sigma.map(if matlab {
                Smoothing::matlab
            } else {
                Smoothing::centred
            }),
            spacing: if matlab {
                Spacing::Mean
            } else {
                Spacing::PerAxis
            },
        })
    }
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

/// `None` if help was requested.
pub(super) fn parse_args(
    mut args: impl Iterator<Item = String>,
) -> Result<Option<Options>, String> {
    let mut data = DataArgs::default();
    let mut formulation = None;
    let mut kind = None;
    let mut sensitivity = SensitivityOptions::default();
    let mut update = UpdateRule::SELECTIVE;
    let mut unloading = Unloading::default();
    // A setting of the sensitivity-based fields which was given.
    let mut sensitivity_setting = None;
    let mut law = LawName::default();
    let (mut starts, mut lower, mut upper) = (Vec::new(), None, None);
    let (mut threads, mut repeats, mut scalar) = (0, 20, false);
    let mut write = None;
    let mut check_steps = false;
    while let Some(arg) = args.next() {
        let mut value = || args.next().ok_or(format!("{arg} needs a value"));
        match arg.as_str() {
            "--help" | "-h" => return Ok(None),
            "--scalar" => scalar = true,
            "--check-steps" => check_steps = true,
            "--threads" => threads = parse_count(&value()?)?,
            "--repeats" => repeats = parse_count(&value()?)?,
            "--formulation" => formulation = Some(parse_formulation(&value()?)?),
            "--youngs-modulus" => data.youngs_modulus = Some(parse_modulus(&value()?)?),
            "--poisson-ratio" => data.poisson_ratio = Some(parse_poisson(&value()?)?),
            "--thickness" => data.thickness = Some(parse_thickness(&value()?)?),
            "--smoothing" => data.sigma = Some(parse_sigma(&value()?)?),
            "--window" => data.matlab_window = Some(parse_window(&value()?)?),
            "--method" => data.method = Some(parse_method(&value()?)?),
            "--modes" => data.modes = Some(parse_modes(&value()?)?),
            "--unloaded" => data.unloaded = Some(value()?.into()),
            "--bending" => data.bending = Some(parse_bending(&value()?)?),
            "--trim" => data.trim = Some(parse_trim(&value()?)?),
            "--ends" => data.ends = Some(parse_ends(&value()?)?),
            "--fields" => kind = parse_fields(&value()?)?,
            "--mesh" => sensitivity.elements = parse_mesh(&value()?)?,
            "--dx" => sensitivity.perturbation = parse_number(&value()?)?,
            "--scale-fraction" => sensitivity.scaling_fraction = parse_number(&value()?)?,
            "--update" => update = parse_update(&value()?)?,
            "--unloading" => unloading = parse_unloading(&value()?)?,
            "--hardening" => law = parse_law(&value()?)?,
            "--start" => starts.push(value()?),
            "--lower" => lower = Some(value()?),
            "--upper" => upper = Some(value()?),
            "--write" => write = Some(value()?.into()),
            name if name.starts_with('-') => return Err(format!("unknown option {name}")),
            name => {
                if let Some(first) = data.name.replace(name.to_string()) {
                    return Err(format!("one dataset or folder, not '{first}' and '{name}'"));
                }
            }
        }
        if ["--mesh", "--dx", "--scale-fraction", "--update"].contains(&arg.as_str()) {
            sensitivity_setting = Some(arg);
        }
    }
    if let (Some(setting), None) = (&sensitivity_setting, kind) {
        return Err(format!("{setting} needs --fields total or incremental"));
    }
    // The fit parses them again, for its own law.
    match law {
        LawName::Linear => check_points::<LinearHardeningParams>(&starts, &lower, &upper)?,
        LawName::Ludwik => check_points::<LudwikParams>(&starts, &lower, &upper)?,
        LawName::Swift => check_points::<SwiftParams>(&starts, &lower, &upper)?,
        LawName::Voce => check_points::<VoceParams>(&starts, &lower, &upper)?,
    }
    Ok(Some(Options {
        source: data.source()?,
        formulation,
        kind,
        sensitivity,
        update,
        unloading,
        law,
        starts,
        lower,
        upper,
        threads,
        repeats,
        scalar,
        check_steps,
        write,
    }))
}

fn parse_poisson(text: &str) -> Result<f64, String> {
    match parse_number(text)? {
        nu if nu > -1.0 && nu < 0.5 => Ok(nu),
        _ => Err(format!(
            "Poisson's ratio must be between -1 and 0.5, not {text}"
        )),
    }
}

fn parse_thickness(text: &str) -> Result<f64, String> {
    match parse_number(text)? {
        t if t > 0.0 => Ok(t),
        _ => Err(format!("thickness must be positive, not {text}")),
    }
}

fn parse_sigma(text: &str) -> Result<Option<f64>, String> {
    if text == "none" {
        return Ok(None);
    }
    match parse_number(text)? {
        // The bound keeps the window far inside what memory holds.
        sigma if sigma > 0.0 && sigma <= 1000.0 => Ok(Some(sigma)),
        _ => Err(format!(
            "smoothing must be none or a sigma above 0 and at most 1000, not {text}"
        )),
    }
}

/// `true` for the MATLAB window.
fn parse_window(text: &str) -> Result<bool, String> {
    match text {
        "centred" => Ok(false),
        "matlab" => Ok(true),
        _ => Err(format!("unknown window '{text}': use centred or matlab")),
    }
}

fn parse_method(text: &str) -> Result<MethodName, String> {
    match text {
        "gaussian" => Ok(MethodName::Gaussian),
        "linear" => Ok(MethodName::Linear),
        "quadratic" => Ok(MethodName::Quadratic),
        "by-edge" => Ok(MethodName::ByEdge),
        _ => Err(format!(
            "unknown method '{text}': use gaussian, linear or quadratic, or by-edge"
        )),
    }
}

fn parse_modes(text: &str) -> Result<Modes, String> {
    match text {
        "auto" => Ok(Modes::Automatic),
        "all" => Ok(Modes::All),
        count => parse_count(count)
            .map(Modes::Count)
            .map_err(|_| format!("modes must be auto, all or a positive number, not '{text}'")),
    }
}

fn parse_bending(text: &str) -> Result<Bending, String> {
    let order = match text {
        "keep" => return Ok(Bending::Keep),
        "remove" => return Ok(Bending::default()),
        _ => text.strip_prefix("remove:").and_then(|n| n.parse().ok()),
    };
    match order {
        Some(order) if (2..=10).contains(&order) => Ok(Bending::Remove { order }),
        _ => Err(format!(
            "unknown treatment of bending '{text}': use remove, remove:N with an order N \
             from 2 to 10, or keep"
        )),
    }
}

fn parse_trim(text: &str) -> Result<Option<Trim>, String> {
    if text == "none" {
        return Ok(None);
    }
    Trim::parse(text).map(Some).ok_or(format!(
        "'{text}' is not none or a trim R0:R1,C0:C1 with R0 < R1 and C0 < C1"
    ))
}

fn parse_formulation(text: &str) -> Result<Formulation, String> {
    match text {
        "small" => Ok(Formulation::SmallStrain),
        "large" => Ok(Formulation::LargeDeformation),
        _ => Err(format!("unknown formulation '{text}': use small or large")),
    }
}

fn parse_fields(text: &str) -> Result<Option<SensitivityKind>, String> {
    match text {
        "uniform" => Ok(None),
        "total" => Ok(Some(SensitivityKind::Total)),
        "incremental" => Ok(Some(SensitivityKind::Incremental)),
        _ => Err(format!(
            "unknown virtual fields '{text}': use uniform, total or incremental"
        )),
    }
}

fn parse_unloading(text: &str) -> Result<Unloading, String> {
    match text {
        "none" => Ok(Unloading::Elastic),
        "hold" => Ok(Unloading::Hold),
        "extrapolate" => Ok(Unloading::Extrapolate),
        "hold-until-yield" => Ok(Unloading::HoldUntilYield),
        _ => Err(format!(
            "unknown treatment of unloading '{text}': use none, hold, extrapolate or \
             hold-until-yield"
        )),
    }
}

fn parse_number(text: &str) -> Result<f64, String> {
    match text.trim().parse() {
        Ok(v) if f64::is_finite(v) => Ok(v),
        _ => Err(format!("'{text}' is not a number")),
    }
}

fn parse_modulus(text: &str) -> Result<f64, String> {
    match parse_number(text)? {
        e if e > 0.0 => Ok(e),
        _ => Err(format!("Young's modulus must be positive, not {text}")),
    }
}

fn parse_mesh(text: &str) -> Result<[usize; 2], String> {
    let (x, y) = text
        .split_once(',')
        .ok_or(format!("'{text}' is not a mesh size NX,NY"))?;
    Ok([parse_count(x.trim())?, parse_count(y.trim())?])
}

fn parse_update(text: &str) -> Result<UpdateRule, String> {
    match text {
        "every" => return Ok(UpdateRule::EveryIteration),
        "selective" => return Ok(UpdateRule::SELECTIVE),
        _ => {}
    }
    let (tolerance, tightening) = text
        .strip_prefix("selective:")
        .and_then(|numbers| numbers.split_once(','))
        .ok_or(format!(
            "unknown update rule '{text}': use every, selective or selective:TOL,DIV"
        ))?;
    Ok(UpdateRule::Selective {
        tolerance: parse_number(tolerance)?,
        tightening: parse_number(tightening)?,
    })
}

fn parse_count(text: &str) -> Result<usize, String> {
    match text.parse() {
        Ok(n) if n > 0 => Ok(n),
        _ => Err(format!("'{text}' is not a positive whole number")),
    }
}

fn parse_ends(text: &str) -> Result<usize, String> {
    let wrong = |_| format!("--ends needs a number of rows, 0 or more, not '{text}'");
    text.parse().map_err(wrong)
}

fn parse_law(text: &str) -> Result<LawName, String> {
    match text {
        "linear" => Ok(LawName::Linear),
        "ludwik" => Ok(LawName::Ludwik),
        "swift" => Ok(LawName::Swift),
        "voce" => Ok(LawName::Voce),
        _ => Err(format!(
            "unknown hardening law '{text}': use linear, ludwik, swift or voce"
        )),
    }
}
