use std::error::Error;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Instant;

use ndarray::Array2;

use vfm_rust::strain::bending::{Bending, BendingFound};
use vfm_rust::constitutive::hardening::{
    Hardening, LinearHardening, LudwikHardening, SwiftHardening, VoceHardening,
};
use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::io::datasets::{
    Dataset, Datasets, DisplacementDataset, DisplacementTest, Entry, Formulation, Measurements,
    Truth, deformation_from_folder, stress_errors,
};
use vfm_rust::strain::displacement::{
    DisplacementError, Displacements, GradientOptions, Smoothing, Spacing, SpecimenFields, Trim,
    specimen_fields, without_ends,
};
use vfm_rust::fast::{
    Bounds, Elasticity, FastError, FastModel, Fit, LinearHardeningParams, LmOptions, LudwikParams,
    PackedStrain, Parameters, Problem, SensitivityFields, SensitivityKind, SensitivityOptions,
    StressHistory, SwiftParams, Unloading, UnloadingCount, UpdateRule, VoceParams, identify_tests,
    identify_tests_with_sensitivity,
};
use vfm_rust::reference::kinematics;
use vfm_rust::strain::load_steps::{self, CURVES_FROM, FEWEST_STEPS, LARGEST_CHANGE};
use vfm_rust::io::loaders::LoadError;
use vfm_rust::strain::local_fit::{
    EDGE_WIDENING, FitOptions, LocalFit, fitted_fields, fitted_fields_at_edges,
    fitted_fields_by_edge, suggested_width,
};
use vfm_rust::models::Coords;
use vfm_rust::strain::modes::{MIN_STEPS, Modes, ModesFound, keep_modes};
use vfm_rust::reference::optimization::LevenbergMarquardtOptimizer;
use vfm_rust::vfs::create_uniform_c22_virtual_field;
use vfm_rust::{Force, GradientSeries, StrainInput, TimeSeries, VirtualGradient};

const USAGE: &str = "\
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

/// A hardening law on the command line.
trait Law: Parameters {
    const TITLE: &'static str;
    const STARTS: &'static [Self];
    const BOUNDS: Option<Bounds<Self>>;
    /// Width and decimals of each parameter in the table.
    const COLUMNS: &'static [(usize, usize)];
    /// What a starting point must satisfy.
    const RULE: &'static str;

    fn initial_yield_stress(&self) -> f64;
    /// For the scalar reference.
    fn scalar(&self) -> Box<dyn Hardening>;
    /// If the dataset was made with this law.
    fn from_truth(truth: Truth) -> Option<Self>;
}

impl Law for LinearHardeningParams {
    const TITLE: &'static str = "linear";
    const STARTS: &'static [Self] = &[
        Self {
            y0: 210.0,
            h: 1600.0,
        },
        Self {
            y0: 120.0,
            h: 500.0,
        },
        Self {
            y0: 350.0,
            h: 4000.0,
        },
    ];
    const BOUNDS: Option<Bounds<Self>> = None;
    const COLUMNS: &'static [(usize, usize)] = &[(10, 4), (11, 3)];
    const RULE: &'static str = "Y0 > 0 and H >= 0";

    fn initial_yield_stress(&self) -> f64 {
        self.y0
    }

    fn scalar(&self) -> Box<dyn Hardening> {
        Box::new(LinearHardening {
            yield_stress_0: self.y0,
            hardening_modulus: self.h,
        })
    }

    fn from_truth(truth: Truth) -> Option<Self> {
        match truth {
            Truth::Linear(params) => Some(params),
            Truth::Ludwik(_) => None,
        }
    }
}

const fn ludwik(y0: f64, k: f64, n: f64) -> LudwikParams {
    LudwikParams { y0, k, n }
}

impl Law for LudwikParams {
    const TITLE: &'static str = "Ludwik";
    const STARTS: &'static [Self] = &[
        ludwik(300.0, 1000.0, 0.6),
        ludwik(100.0, 200.0, 0.2),
        ludwik(210.0, 1600.0, 1.0),
    ];
    const BOUNDS: Option<Bounds<Self>> = Some(Bounds {
        lower: ludwik(10.0, 10.0, 0.05),
        upper: ludwik(2000.0, 10_000.0, 1.0),
    });
    const COLUMNS: &'static [(usize, usize)] = &[(10, 4), (11, 3), (9, 5)];
    const RULE: &'static str = "Y0 > 0, K > 0 and 0 < n <= 1";

    fn initial_yield_stress(&self) -> f64 {
        self.y0
    }

    fn scalar(&self) -> Box<dyn Hardening> {
        Box::new(LudwikHardening {
            yield_stress_0: self.y0,
            hardening_modulus: self.k,
            n: self.n,
        })
    }

    fn from_truth(truth: Truth) -> Option<Self> {
        match truth {
            Truth::Ludwik(params) => Some(params),
            Truth::Linear(_) => None,
        }
    }
}

const fn swift(k: f64, epsilon_0: f64, n: f64) -> SwiftParams {
    SwiftParams { k, epsilon_0, n }
}

impl Law for SwiftParams {
    const TITLE: &'static str = "Swift";
    const STARTS: &'static [Self] = &[
        swift(500.0, 0.01, 0.2),
        swift(1500.0, 0.1, 0.5),
        swift(200.0, 0.001, 0.05),
    ];
    const BOUNDS: Option<Bounds<Self>> = Some(Bounds {
        lower: swift(10.0, 1e-6, 0.01),
        upper: swift(10_000.0, 1.0, 1.0),
    });
    const COLUMNS: &'static [(usize, usize)] = &[(11, 3), (11, 7), (9, 5)];
    const RULE: &'static str = "K > 0, e0 > 0 and 0 < n <= 1";

    fn initial_yield_stress(&self) -> f64 {
        self.k * self.epsilon_0.powf(self.n)
    }

    fn scalar(&self) -> Box<dyn Hardening> {
        Box::new(SwiftHardening {
            k: self.k,
            epsilon_0: self.epsilon_0,
            n: self.n,
        })
    }

    fn from_truth(_: Truth) -> Option<Self> {
        None
    }
}

const fn voce(y0: f64, y_inf: f64, c: f64) -> VoceParams {
    VoceParams { y0, y_inf, c }
}

impl Law for VoceParams {
    const TITLE: &'static str = "Voce";
    const STARTS: &'static [Self] = &[
        voce(200.0, 400.0, 10.0),
        voce(300.0, 350.0, 50.0),
        voce(100.0, 1000.0, 3.0),
    ];
    const BOUNDS: Option<Bounds<Self>> = Some(Bounds {
        lower: voce(10.0, 10.0, 0.01),
        upper: voce(2000.0, 10_000.0, 1000.0),
    });
    const COLUMNS: &'static [(usize, usize)] = &[(10, 4), (11, 3), (10, 4)];
    const RULE: &'static str = "Y0 > 0, Yinf >= Y0 and C > 0";

    fn initial_yield_stress(&self) -> f64 {
        self.y0
    }

    fn scalar(&self) -> Box<dyn Hardening> {
        Box::new(VoceHardening {
            yield_stress_0: self.y0,
            yield_stress_inf: self.y_inf,
            c: self.c,
        })
    }

    fn from_truth(_: Truth) -> Option<Self> {
        None
    }
}

/// The choice of `--hardening`.
#[derive(Clone, Copy, Default)]
enum LawName {
    #[default]
    Linear,
    Ludwik,
    Swift,
    Voce,
}

/// What to identify from, with everything needed to read it.
enum Source {
    /// Strain or deformation gradient and areas, prepared earlier.
    Prepared(Dataset<Truth>),
    /// The same in a folder given on the command line.
    PreparedFolder(Box<Folder>),
    Displacements(Box<Raw>),
}

/// Prepared strain in a folder given on the command line.
struct Folder {
    path: String,
    description: Option<String>,
    elasticity: Elasticity,
    truth: Option<Truth>,
}

struct Raw {
    /// Of the dataset; the path as given for a folder.
    name: String,
    description: Option<String>,
    /// `None` for a folder given on the command line.
    dataset: Option<DisplacementDataset<Truth>>,
    folder: PathBuf,
    elasticity: Elasticity,
    truth: Option<Truth>,
    thickness: f64,
    method: Method,
    /// `None` if not asked for.
    modes: Option<Modes>,
    trim: Option<Trim>,
    /// Rows removed at each loaded end of what `trim` keeps.
    ends: usize,
    unloaded: Option<PathBuf>,
    bending: Bending,
}

/// From displacements to the deformation gradient.
#[derive(Clone, Copy)]
enum Method {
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
    fn name(&self) -> &str {
        match self {
            Self::Prepared(d) => &d.name,
            Self::PreparedFolder(folder) => &folder.path,
            Self::Displacements(raw) => &raw.name,
        }
    }

    fn elasticity(&self) -> Elasticity {
        match self {
            Self::Prepared(d) => d.elasticity,
            Self::PreparedFolder(folder) => folder.elasticity,
            Self::Displacements(raw) => raw.elasticity,
        }
    }

    fn truth(&self) -> Option<Truth> {
        match self {
            Self::Prepared(d) => Some(d.truth),
            Self::PreparedFolder(folder) => folder.truth,
            Self::Displacements(raw) => raw.truth,
        }
    }
}

struct Options {
    source: Source,
    /// `None` for the default of the source.
    formulation: Option<Formulation>,
    /// `None` for the uniform virtual field.
    kind: Option<SensitivityKind>,
    /// Settings of the sensitivity-based fields; `kind` there is not used.
    sensitivity: SensitivityOptions,
    update: UpdateRule,
    unloading: Unloading,
    law: LawName,
    /// As written, because what they mean depends on the law. None for its defaults.
    starts: Vec<String>,
    lower: Option<String>,
    upper: Option<String>,
    /// 0 lets rayon choose.
    threads: usize,
    repeats: usize,
    scalar: bool,
    check_steps: bool,
    write: Option<PathBuf>,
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
fn datasets() -> Result<Datasets, String> {
    if !Datasets::repository_file().exists() {
        return Ok(Datasets::default());
    }
    Datasets::of_repository().map_err(|e| e.to_string())
}

fn dataset_list(known: &Datasets) -> String {
    let line = |name: &str, description: &str| format!("  {name:<22}  {description}\n");
    let prepared = known.prepared.iter();
    let prepared: String = prepared.map(|d| line(&d.name, &d.description)).collect();
    let raw = known.displacements.iter();
    let raw: String = raw.map(|d| line(&d.name, &d.description)).collect();
    let default = known.prepared.first().map_or("none", |d| &d.name);
    format!("Datasets (default {default}):\n{prepared}Raw displacements:\n{raw}")
}

/// `None` if help was requested.
fn parse_args(mut args: impl Iterator<Item = String>) -> Result<Option<Options>, String> {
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

/// `what` names it in the message.
fn parse_point<M: Law>(text: &str, what: &str) -> Result<M, String> {
    let error = || {
        format!(
            "'{text}' is not {what} {} with {}",
            M::NAMES.join(","),
            M::RULE
        )
    };
    let parts: Option<Vec<f64>> = text.split(',').map(|v| v.trim().parse().ok()).collect();
    let parts = parts
        .filter(|p| p.len() == M::NAMES.len())
        .ok_or_else(error)?;
    // Any valid point has a place for every value.
    let mut values = M::STARTS[0].values();
    values.as_mut().copy_from_slice(&parts);
    let point = M::from_values(values);
    if point.is_admissible() {
        Ok(point)
    } else {
        Err(error())
    }
}

type Points<M> = (Vec<M>, Option<Bounds<M>>);

/// Starting points and bounds, the defaults of the law where none are given.
fn points<M: Law>(
    starts: &[String],
    lower: &Option<String>,
    upper: &Option<String>,
) -> Result<Points<M>, String> {
    let starts = match starts {
        [] => M::STARTS.to_vec(),
        given => (given.iter())
            .map(|text| parse_point(text, "a start point"))
            .collect::<Result<_, _>>()?,
    };
    let bounds = match (lower, upper, M::BOUNDS) {
        (None, None, default) => default,
        (lower, upper, default) => {
            let side = |text: &Option<String>, name: &str, default: Option<M>| match text {
                Some(text) => parse_point(text, &format!("a bound {name}")),
                None => default.ok_or(format!("{} hardening needs {name} too", M::TITLE)),
            };
            let bounds = Bounds {
                lower: side(lower, "--lower", default.map(|b| b.lower))?,
                upper: side(upper, "--upper", default.map(|b| b.upper))?,
            };
            let (low, high) = (bounds.lower.values(), bounds.upper.values());
            if (low.as_ref().iter().zip(high.as_ref())).any(|(l, u)| l > u) {
                return Err("--lower must not be above --upper".to_string());
            }
            Some(bounds)
        }
    };
    Ok((starts, bounds))
}

fn check_points<M: Law>(
    starts: &[String],
    lower: &Option<String>,
    upper: &Option<String>,
) -> Result<(), String> {
    points::<M>(starts, lower, upper).map(|_| ())
}

/// Minimum and median wall time in ms, and the last result.
struct Timed<R> {
    result: R,
    min: f64,
    median: f64,
}

fn time<R, E>(repeats: usize, mut run: impl FnMut() -> Result<R, E>) -> Result<Timed<R>, E> {
    let mut ms = Vec::with_capacity(repeats);
    loop {
        let start = Instant::now();
        let result = run()?;
        ms.push(start.elapsed().as_secs_f64() * 1e3);
        if ms.len() >= repeats {
            ms.sort_by(f64::total_cmp);
            let (min, median) = (ms[0], ms[ms.len() / 2]);
            return Ok(Timed {
                result,
                min,
                median,
            });
        }
    }
}

/// The strain measure of a formulation, over the whole test.
enum Kinematics {
    SmallStrain(TimeSeries),
    LargeDeformation(GradientSeries),
}

/// Input of the solver.
struct Input {
    coords: Coords,
    force: Force,
    kinematics: Kinematics,
}

impl Input {
    /// The load steps `steps` alone. `None` if one is not there.
    fn at_steps(&self, steps: &[usize]) -> Option<Self> {
        let kinematics = match &self.kinematics {
            Kinematics::SmallStrain(e) => Kinematics::SmallStrain(TimeSeries {
                time_steps: load_steps::select(&e.time_steps, steps)?,
                shape: e.shape,
            }),
            Kinematics::LargeDeformation(f) => Kinematics::LargeDeformation(GradientSeries {
                time_steps: load_steps::select(&f.time_steps, steps)?,
                shape: f.shape,
            }),
        };
        let Coords { x, y, area } = &self.coords;
        Some(Self {
            coords: Coords::from_arrays(x.clone(), y.clone(), area.clone()),
            force: Force::from_vec(load_steps::select(&self.force.values, steps)?),
            kinematics,
        })
    }

    fn shape(&self) -> ((usize, usize), usize) {
        match &self.kinematics {
            Kinematics::SmallStrain(e) => (e.shape, e.ntime()),
            Kinematics::LargeDeformation(f) => (f.shape, f.ntime()),
        }
    }

    /// Uniform tension over the ROI height, with unit virtual displacement.
    fn uniform_gradient(&self) -> VirtualGradient {
        let (shape, ntime) = self.shape();
        VirtualGradient::uniform_tension(shape, ntime, self.coords.calc_roi_height())
    }
}

fn load(folder: &Path, formulation: Formulation) -> Result<Input, LoadError> {
    let data = Measurements::from_folder(folder)?;
    let kinematics = match formulation {
        Formulation::SmallStrain => Kinematics::SmallStrain(data.strain),
        Formulation::LargeDeformation => {
            Kinematics::LargeDeformation(deformation_from_folder(folder, &data)?)
        }
    };
    Ok(Input {
        coords: data.coords,
        force: data.force,
        kinematics,
    })
}

/// What the way from displacements to the input showed.
struct FieldsFound {
    dropped: Vec<(usize, usize)>,
    /// Area times thickness of the dropped points, in mm³, and as a part of the whole.
    dropped_area: (f64, f64),
    modes: Option<ModesFound>,
    /// Whether the data have the displacement out of the plane.
    has_uz: bool,
    bending: Option<BendingFound>,
}

/// Deformation gradient, areas and, for small strain, the strain.
fn fields(
    raw: &Raw,
    test: &DisplacementTest,
    formulation: Formulation,
) -> Result<(Input, FieldsFound), DisplacementError> {
    let measured = &test.measured;
    let trim = if raw.ends > 0 {
        Some(without_ends(&measured.x, raw.trim.as_ref(), raw.ends)?)
    } else {
        raw.trim.clone()
    };
    let (specimen, modes): (SpecimenFields, _) = match raw.method {
        Method::Gaussian { smoothing, spacing } => {
            let options = GradientOptions {
                smoothing,
                spacing,
                trim,
                bending: raw.bending,
            };
            let mut specimen = specimen_fields(measured, raw.thickness, &options)?;
            let modes = raw
                .modes
                .map(|modes| keep_modes(&mut specimen.deformation, modes))
                .transpose()?;
            (specimen, modes)
        }
        Method::Linear { sigma } => {
            let options = FitOptions {
                fit: LocalFit::linear(sigma),
                modes: raw.modes.unwrap_or(Modes::All),
                trim,
                bending: raw.bending,
            };
            let (specimen, modes) = fitted_fields(measured, raw.thickness, &options)?;
            (specimen, Some(modes))
        }
        Method::Quadratic { sigma } => {
            let modes = raw.modes.unwrap_or(Modes::All);
            let (specimen, modes) =
                fitted_fields_at_edges(measured, raw.thickness, sigma, modes, trim, raw.bending)?;
            (specimen, Some(modes))
        }
        Method::ByEdge { sigma } => {
            let modes = raw.modes.unwrap_or(Modes::All);
            let (specimen, modes) =
                fitted_fields_by_edge(measured, raw.thickness, sigma, modes, trim, raw.bending)?;
            (specimen, Some(modes))
        }
    };
    let found = FieldsFound {
        dropped_area: specimen.dropped_area(),
        dropped: specimen.dropped,
        modes,
        has_uz: measured.uz.is_some(),
        bending: specimen.bending,
    };
    let kinematics = match formulation {
        Formulation::SmallStrain => {
            Kinematics::SmallStrain(kinematics::spatial_log_strain(&specimen.deformation))
        }
        Formulation::LargeDeformation => Kinematics::LargeDeformation(specimen.deformation),
    };
    let input = Input {
        coords: specimen.coords,
        force: Force::from_vec(test.force.values.clone()),
        kinematics,
    };
    Ok((input, found))
}

fn load_displacements(raw: &Raw) -> Result<DisplacementTest, Box<dyn Error>> {
    let mut test = match &raw.dataset {
        Some(dataset) => dataset.load(),
        None => DisplacementTest::from_folder(&raw.folder),
    }?;
    if let Some(folder) = &raw.unloaded {
        let unloaded = Displacements::from_folder(folder)?;
        let subtracted = test.measured.subtract_unloaded(&unloaded);
        subtracted.map_err(|e| format!("{}: {e}", folder.display()))?;
    }
    Ok(test)
}

/// The input of the solver, and the times to get it.
struct Loaded {
    input: Input,
    load: (f64, f64),
    /// Only for displacements.
    fields: Option<(FieldsFound, (f64, f64))>,
}

fn read(
    source: &Source,
    formulation: Formulation,
    repeats: usize,
) -> Result<Loaded, Box<dyn Error>> {
    match source {
        Source::Prepared(_) | Source::PreparedFolder(..) => {
            let folder = match source {
                Source::Prepared(dataset) => {
                    // For its message if the dataset is missing.
                    if !dataset.path().is_dir() {
                        dataset.load()?;
                    }
                    dataset.path()
                }
                _ => PathBuf::from(source.name()),
            };
            let loaded = time(repeats, || load(&folder, formulation))?;
            Ok(Loaded {
                input: loaded.result,
                load: (loaded.min, loaded.median),
                fields: None,
            })
        }
        Source::Displacements(raw) => {
            let test = time(repeats, || load_displacements(raw))?;
            let input = time(repeats, || fields(raw, &test.result, formulation))?;
            let (min, median) = (input.min, input.median);
            let (input, found) = input.result;
            Ok(Loaded {
                input,
                load: (test.min, test.median),
                fields: Some((found, (min, median))),
            })
        }
    }
}

fn prepare(elasticity: Elasticity, input: &Input) -> Result<Problem, FastError> {
    let fields = [input.uniform_gradient()];
    let (area, force) = (&input.coords.area, &input.force);
    match &input.kinematics {
        Kinematics::SmallStrain(e) => Problem::small_strain(elasticity, e, &fields, area, force),
        Kinematics::LargeDeformation(f) => {
            Problem::large_deformation(elasticity, f, &fields, area, force)
        }
    }
}

/// Width of the first column.
fn start_width<M: Law>() -> usize {
    if M::NAMES.len() > 2 { 22 } else { 18 }
}

fn print_header<M: Law>(truth: Option<M>) {
    let error = if truth.is_some() { "error" } else { "" };
    let width = if truth.is_some() { 9 } else { 0 };
    let first = start_width::<M>();
    print!("\n{:<first$}", format!("start ({})", M::NAMES.join(", ")));
    for (name, (column, _)) in M::NAMES.iter().zip(M::COLUMNS) {
        print!("{name:>column$}{error:>width$}");
    }
    println!(
        "{:>13}{:>7}{:>9}{:>11}{:>11}",
        "SSR", "evals", "updates", "min ms", "median ms"
    );
}

fn print_row<M: Law>(
    start: M,
    fit: &Fit<M>,
    truth: Option<M>,
    bounds: Option<&Bounds<M>>,
    (min, median): (f64, f64),
) {
    let start: Vec<String> = (start.values().as_ref().iter().map(f64::to_string)).collect();
    let first = start_width::<M>();
    print!("{:<first$}", start.join(", "));
    let (found, truth) = (fit.params.values(), truth.map(|t| t.values()));
    for (i, (column, decimals)) in M::COLUMNS.iter().enumerate() {
        print!("{:>column$.decimals$}", found[i]);
        if let Some(truth) = &truth {
            let error = format!("{:+.2}%", (found[i] / truth[i] - 1.0) * 100.0);
            print!("{error:>9}");
        }
    }
    let active = bounds.map_or_else(Vec::new, |b| b.active(&fit.params));
    println!(
        "{:>13.6}{:>7}{:>9}{:>11.3}{:>11.3}{}{}",
        fit.ssr,
        fit.evaluations,
        fit.field_updates,
        min,
        median,
        if fit.converged { "" } else { "  NOT CONVERGED" },
        if active.is_empty() {
            String::new()
        } else {
            format!("  ON A BOUND: {}", active.join(", "))
        }
    );
}

/// `Y0 = 210, H = 1600`
fn listed<M: Parameters>(params: M) -> String {
    let values = params.values();
    let pairs = M::NAMES.iter().zip(values.as_ref());
    let pairs: Vec<String> = pairs.map(|(name, v)| format!("{name} = {v}")).collect();
    pairs.join(", ")
}

fn print_truth<M: Law>(truth: Truth) {
    let (law, values) = match truth {
        Truth::Linear(params) => (LinearHardeningParams::TITLE, listed(params)),
        Truth::Ludwik(params) => (LudwikParams::TITLE, listed(params)),
    };
    println!("truth: {values} MPa");
    if M::from_truth(truth).is_none() {
        println!(
            "NOTE: the data were made with {law} hardening, and the fit is with {}: its \
             parameters have no true values here, so no errors are given",
            M::TITLE
        );
    }
}

/// At the true parameters, with the law which made the data.
fn stress_at(
    truth: Truth,
    elasticity: Elasticity,
    unloading: Unloading,
    strain: &PackedStrain,
) -> Result<TimeSeries, FastError> {
    fn stress<M: Parameters>(
        params: M,
        elasticity: Elasticity,
        unloading: Unloading,
        strain: &PackedStrain,
    ) -> Result<TimeSeries, FastError> {
        let mut history = StressHistory::for_strain(strain);
        FastModel::new(elasticity, params)?
            .with_unloading(unloading)
            .stress_into(strain, &mut history)?;
        Ok(history.to_time_series(strain))
    }
    match truth {
        Truth::Linear(params) => stress(params, elasticity, unloading, strain),
        Truth::Ludwik(params) => stress(params, elasticity, unloading, strain),
    }
}

fn print_source(raw: &Raw) {
    let smoothing = match raw.method {
        Method::Gaussian {
            smoothing: Some(s),
            spacing,
        } => format!(
            "{} window of {} points, sigma {}",
            if spacing == Spacing::Mean {
                "MATLAB"
            } else {
                "centred"
            },
            s.window,
            s.sigma
        ),
        Method::Gaussian {
            smoothing: None, ..
        } => "none".to_string(),
        Method::Linear { sigma } => format!("local linear fit, sigma {sigma}"),
        Method::Quadratic { sigma } => {
            let edge = EDGE_WIDENING * sigma;
            format!("local quadratic fit, sigma {sigma}, {edge:.2} at the outermost points")
        }
        Method::ByEdge { sigma } => {
            let edge = EDGE_WIDENING * sigma;
            format!(
                "local fit by kind of edge, sigma {sigma}: quadratic at notches and holes, \
                 {edge:.2} at their outermost points, linear elsewhere"
            )
        }
    };
    let trim = raw.trim.as_ref().map_or_else(
        || "none".to_string(),
        |t| format!("rows {:?}, columns {:?}", t.rows, t.cols),
    );
    println!(
        "thickness {} mm, smoothing: {smoothing}; trim: {trim}",
        raw.thickness
    );
    if raw.ends > 0 {
        println!("{} rows removed at each loaded end", raw.ends);
    }
    if let Some(folder) = &raw.unloaded {
        println!("mean of the images in {} subtracted", folder.display());
    }
}

fn print_dropped(found: &FieldsFound) {
    /// Positions to print.
    const MOST: usize = 20;
    let count = found.dropped.len();
    if count == 0 {
        return;
    }
    let positions: Vec<String> = found.dropped[..count.min(MOST)]
        .iter()
        .map(|(row, col)| format!("({row}, {col})"))
        .collect();
    let more = count.saturating_sub(MOST);
    let more = if more > 0 {
        format!(" and {more} more")
    } else {
        String::new()
    };
    println!(
        "dropped {count} point{} without a neighbour along an axis, {:.3} mm^3 or {:.3}% of the \
         specimen, at (row, column) {}{more}",
        if count == 1 { "" } else { "s" },
        found.dropped_area.0,
        100.0 * found.dropped_area.1,
        positions.join(", ")
    );
}

/// Nothing for data without the displacement out of the plane.
fn print_bending(found: &FieldsFound) {
    match &found.bending {
        Some(b) => println!(
            "bending removed, by a polynomial of order {} for W: at the surface up to {:.0}e-6, \
             twist up to {:.0}e-6; W leaves it by {:.4} mm RMS",
            b.order,
            1e6 * b.bending,
            1e6 * b.twist,
            b.residual
        ),
        None if found.has_uz => println!("bending kept: F is that of the measured face"),
        None => {}
    }
}

/// The noise in `F` and, for local fits, the width which suits it at the yield stress
/// `y0` which was found.
fn print_noise(raw: &Raw, modes: &ModesFound, y0: Option<f64>, elasticity: Elasticity) {
    println!(
        "\nmodes in time kept: {} of {}",
        modes.kept,
        modes.singular_values.len()
    );
    let Some(noise) = modes.noise else {
        println!("noise of F: not known from fewer than {MIN_STEPS} load steps");
        return;
    };
    println!(
        "noise of F which changes between steps, before that: {:.1}e-6 RMS",
        1e6 * noise
    );
    if let (Method::Linear { sigma }, Some(y0)) = (raw.method, y0) {
        let width = suggested_width(sigma, noise, y0 / elasticity.youngs_modulus);
        println!(
            "suggested --smoothing {width:.1} for Y0 = {y0:.1} (used: {sigma}); wider if the \
             reference image is noisy, which this does not see"
        );
    }
}

/// How many point-steps `--unloading` is about.
fn print_unloading(count: UnloadingCount) {
    let part = |n: usize| 100.0 * n as f64 / count.plastic.max(1) as f64;
    println!(
        "\nelastic right after a plastic step: {} point-steps, {:.2}% of the {} plastic ones \
         (elastic at any time after yield: {}, {:.2}%)",
        count.unloading,
        part(count.unloading),
        count.plastic,
        count.elastic_after_yield,
        part(count.elastic_after_yield),
    );
}

fn run(options: &Options) -> Result<(), Box<dyn Error>> {
    match options.law {
        LawName::Linear => run_law::<LinearHardeningParams>(options),
        LawName::Ludwik => run_law::<LudwikParams>(options),
        LawName::Swift => run_law::<SwiftParams>(options),
        LawName::Voce => run_law::<VoceParams>(options),
    }
}

fn run_law<M: Law>(options: &Options) -> Result<(), Box<dyn Error>> {
    let repeats = options.repeats;
    let source = &options.source;
    let elasticity = source.elasticity();
    let truth = source.truth().and_then(M::from_truth);
    let (starts, bounds) = points::<M>(&options.starts, &options.lower, &options.upper)?;

    let formulation = options.formulation.unwrap_or_else(|| match source {
        Source::Prepared(dataset) => dataset.default_formulation(),
        Source::PreparedFolder(folder) if !Path::new(&folder.path).join("F").is_dir() => {
            Formulation::SmallStrain
        }
        Source::PreparedFolder(..) => Formulation::LargeDeformation,
        Source::Displacements(_) => Formulation::LargeDeformation,
    });

    let loaded = read(source, formulation, repeats)?;
    let input = &loaded.input;
    let prepared = time(repeats, || prepare(elasticity, input))?;
    let problem = prepared.result.with_unloading(options.unloading);

    let description = match source {
        Source::Prepared(dataset) => Some(dataset.description.as_str()),
        Source::PreparedFolder(folder) => {
            Some(folder.description.as_deref().unwrap_or("prepared strain"))
        }
        Source::Displacements(raw) => raw.description.as_deref(),
    };
    println!(
        "{}: {}",
        source.name(),
        description.unwrap_or("raw displacements")
    );
    println!(
        "{} points x {} steps, ROI height {:.2} mm, E = {}, nu = {}",
        problem.strain().len(),
        problem.strain().ntime(),
        input.coords.calc_roi_height(),
        elasticity.youngs_modulus,
        elasticity.poisson_ratio,
    );
    if let Source::Displacements(raw) = source {
        print_source(raw);
    }
    if let Some((found, _)) = &loaded.fields {
        print_dropped(found);
        print_bending(found);
    }
    println!(
        "formulation: {}",
        match formulation {
            Formulation::SmallStrain => "small strain",
            Formulation::LargeDeformation => "large deformation",
        }
    );
    if let Some(truth) = source.truth() {
        print_truth::<M>(truth);
    }
    println!(
        "{} threads, {repeats} repeats",
        rayon::current_num_threads()
    );

    // Sensitivity-based fields change the problem they belong to.
    let mut mesh_time = None;
    let mut sensitivity = match options.kind {
        Some(kind) => {
            let settings = SensitivityOptions {
                kind,
                ..options.sensitivity
            };
            let mesh = time(repeats, || {
                SensitivityFields::<M>::for_model(&problem, &input.coords, settings)
            })?;
            mesh_time = Some((mesh.min, mesh.median));
            println!(
                "virtual fields: {kind:?} sensitivity, mesh {:?}, dX = {}, scaling fraction {}, \
                 update {:?}",
                settings.elements, settings.perturbation, settings.scaling_fraction, options.update,
            );
            println!("SSR is scaled, so it has no unit");
            let problem = prepare(elasticity, input)?.with_unloading(options.unloading);
            Some([(problem, mesh.result)])
        }
        None => {
            println!("virtual fields: uniform; SSR in N^2");
            None
        }
    };

    if options.unloading != Unloading::Elastic {
        println!("elastic steps after plastic ones: {:?}", options.unloading);
    }

    print_header(truth);
    let mut found = None;
    let limits = bounds.as_ref();
    let mut fits = Vec::new();
    for &start in &starts {
        let lm = LmOptions::default();
        let fit = match &mut sensitivity {
            Some(tests) => time(repeats, || {
                identify_tests_with_sensitivity(tests, start, limits, &lm, options.update)
            })?,
            None => {
                let tests = std::slice::from_ref(&problem);
                time(repeats, || identify_tests(tests, start, limits, &lm))?
            }
        };
        print_row(start, &fit.result, truth, limits, (fit.min, fit.median));
        if fit.result.converged {
            // With sensitivity-based fields, before the next start changes them.
            if let (None, Some(folder)) = (found, &options.write) {
                let used = sensitivity.as_ref().map(|[(problem, _)]| problem);
                let model = (elasticity, options.unloading);
                write_results(folder, fit.result.params, model, input, &problem, used)?;
            }
            found = found.or(Some(fit.result.params));
        }
        fits.push((start, fit.result));
    }
    if let Some(folder) = &options.write {
        write_fits(folder, &fits)?;
    }
    if let Some(params) = found {
        print_unloading(problem.count_unloading(params)?);
    }
    if let (Source::Displacements(raw), Some((fields, _))) = (source, &loaded.fields)
        && let Some(modes) = &fields.modes
    {
        let y0 = found.map(|p: M| p.initial_yield_stress());
        print_noise(raw, modes, y0, elasticity);
    }
    println!("\n{:<18}{:>11}{:>11}", "", "min ms", "median ms");
    println!(
        "{:<18}{:>11.3}{:>11.3}",
        "load", loaded.load.0, loaded.load.1
    );
    if let Some((_, (min, median))) = loaded.fields {
        println!("{:<18}{min:>11.3}{median:>11.3}", "F and areas");
    }
    println!(
        "{:<18}{:>11.3}{:>11.3}",
        "prepare", prepared.min, prepared.median
    );
    if let Some((min, median)) = mesh_time {
        println!("{:<18}{min:>11.3}{median:>11.3}", "virtual mesh");
    }

    // FE stress is in the global frame, so it compares with small strain only.
    if formulation == Formulation::SmallStrain
        && let Source::Prepared(dataset) = source
        && let Some(expected) = dataset.load_fe_stress()?
    {
        let found = stress_at(
            dataset.truth,
            elasticity,
            options.unloading,
            problem.strain(),
        )?;
        let errors = stress_errors(&found, &expected)?;
        println!("\nstress at the true parameters against FE, MPa");
        println!("{:<18}{:>11}{:>11}", "", "RMS", "max");
        for (name, e) in ["s11", "s22", "s12"].into_iter().zip(errors) {
            println!("{name:<18}{:>11.3}{:>11.3}", e.rms, e.max);
        }
    }

    if options.scalar {
        run_scalar(options, &starts, input)?;
    }
    if options.check_steps {
        let best = (fits.iter().map(|(_, fit)| fit))
            .filter(|fit| fit.converged)
            .min_by(|a, b| a.ssr.total_cmp(&b.ssr));
        match best {
            Some(fit) => check_steps(options, input, &problem, fit.params, limits)?,
            None => println!("\nload steps: no fit converged, so there is nothing to check"),
        }
    }
    Ok(())
}

/// `--check-steps`: fit each half of the load steps from `all`, the fit of all of them,
/// and report how far the flow curve moves. `problem` is that of all steps.
fn check_steps<M: Law>(
    options: &Options,
    input: &Input,
    problem: &Problem,
    all: M,
    limits: Option<&Bounds<M>>,
) -> Result<(), Box<dyn Error>> {
    let (elasticity, unloading) = (options.source.elasticity(), options.unloading);
    let steps = problem.strain().ntime();
    let fewest = load_steps::fewest_to_halve(M::NAMES.len());
    if steps < fewest {
        println!(
            "\nload steps: {steps} are too few to halve; --check-steps needs at least {fewest} \
             for {} hardening, and a test with fewer than {FEWEST_STEPS} has too few",
            M::TITLE
        );
        return Ok(());
    }
    let mut plastic = FastModel::new(elasticity, all)?
        .with_unloading(unloading)
        .plastic_strain(problem.strain());
    let top = load_steps::percentile(&mut plastic, 0.99);
    if top <= CURVES_FROM {
        println!(
            "\nload steps: the plastic strain reached, {top:.5}, is below {CURVES_FROM}, so \
             there is no flow curve to compare"
        );
        return Ok(());
    }

    println!(
        "\nload steps: every second one left out, once for each half; largest change of the \
         flow curve from that of all steps, plastic strain {CURVES_FROM} to {top:.4}"
    );
    print!("{:<8}{:>6}", "", "steps");
    for (name, (column, _)) in M::NAMES.iter().zip(M::COLUMNS) {
        print!("{name:>column$}");
    }
    println!("{:>11}", "change");
    let row = |name: &str, count: usize, params: M| {
        print!("{name:<8}{count:>6}");
        for (value, (column, decimals)) in params.values().as_ref().iter().zip(M::COLUMNS) {
            print!("{value:>column$.decimals$}");
        }
    };
    row("all", steps, all);
    println!();

    let curve = |params: M| {
        let law = params.scalar();
        move |p: f64| law.yield_stress(p).0
    };
    for (name, kept) in ["even", "odd"].into_iter().zip(load_steps::halves(steps)) {
        let half = input.at_steps(&kept).ok_or("a load step is missing")?;
        let fit = prepare(elasticity, &half)
            .map(|problem| problem.with_unloading(unloading))
            .and_then(|problem| {
                let lm = LmOptions::default();
                match options.kind {
                    Some(kind) => {
                        let settings = SensitivityOptions {
                            kind,
                            ..options.sensitivity
                        };
                        let mesh =
                            SensitivityFields::<M>::for_model(&problem, &half.coords, settings)?;
                        let mut tests = [(problem, mesh)];
                        identify_tests_with_sensitivity(
                            &mut tests,
                            all,
                            limits,
                            &lm,
                            options.update,
                        )
                    }
                    None => identify_tests(&[problem], all, limits, &lm),
                }
            });
        match fit {
            Ok(fit) => {
                row(name, kept.len(), fit.params);
                let change = load_steps::curve_change(curve(fit.params), curve(all), top);
                let active = limits.map_or_else(Vec::new, |b| b.active(&fit.params));
                println!(
                    "{change:>10.3}%{}{}",
                    if fit.converged { "" } else { "  NOT CONVERGED" },
                    if active.is_empty() {
                        String::new()
                    } else {
                        format!("  ON A BOUND: {}", active.join(", "))
                    }
                );
            }
            Err(error) => println!("{name:<8}{:>6}  no fit: {error}", kept.len()),
        }
    }
    if options.kind == Some(SensitivityKind::Incremental) {
        println!(
            "NOTE: not valid for incremental fields: a small change does not show that there \
             are enough steps (docs/lessons/load-steps.md)"
        );
    } else {
        println!(
            "guidance: with a change above {LARGEST_CHANGE}% in stress, or fewer than \
             {FEWEST_STEPS} steps, the result depends on the load steps; many noisy steps can \
             cause it too"
        );
    }
    Ok(())
}

/// `fits.csv`: every start and what it led to, in full precision.
fn write_fits<M: Law>(folder: &Path, fits: &[(M, Fit<M>)]) -> Result<(), Box<dyn Error>> {
    std::fs::create_dir_all(folder)?;
    let starts = M::NAMES.iter().map(|name| format!("start {name}"));
    let mut text = starts.collect::<Vec<_>>().join(",");
    text += &format!(",{},SSR,evaluations,converged\n", M::NAMES.join(","));
    for (start, fit) in fits {
        for point in [start, &fit.params] {
            for value in point.values().as_ref() {
                text += &format!("{value},");
            }
        }
        text += &format!("{},{},{}\n", fit.ssr, fit.evaluations, fit.converged);
    }
    std::fs::write(folder.join("fits.csv"), text)?;
    Ok(())
}

/// The input of the solver, as a folder of prepared strain, and stress and virtual work at `params`. `used` has the
/// sensitivity-based fields of the fit; `uniform` has the uniform field.
fn write_results<M: Law>(
    folder: &Path,
    params: M,
    (elasticity, unloading): (Elasticity, Unloading),
    input: &Input,
    uniform: &Problem,
    used: Option<&Problem>,
) -> Result<(), Box<dyn Error>> {
    let grid = |name: String, values: &Array2<f64>| -> Result<(), Box<dyn Error>> {
        let path = folder.join(name);
        if let Some(parent) = path.parent() {
            std::fs::create_dir_all(parent)?;
        }
        std::fs::write(path, to_csv(values))?;
        Ok(())
    };
    let coords = &input.coords;
    for (name, values) in [("X", &coords.x), ("Y", &coords.y), ("area", &coords.area)] {
        grid(format!("{name}.csv"), values)?;
    }
    let force: String = (input.force.values.iter())
        .map(|f| format!("{f}\n"))
        .collect();
    std::fs::write(folder.join("FGlob.csv"), force)?;
    match &input.kinematics {
        Kinematics::LargeDeformation(f) => {
            for (t, step) in f.time_steps.iter().enumerate() {
                for (name, values) in ["c11", "c12", "c21", "c22"].iter().zip(step.components()) {
                    grid(format!("F/{name}/{t}.csv"), values)?;
                }
            }
            write_tensors("strain", &kinematics::spatial_log_strain(f), grid)?;
        }
        Kinematics::SmallStrain(e) => write_tensors("strain", e, grid)?,
    }
    let mut history = StressHistory::for_strain(uniform.strain());
    FastModel::new(elasticity, params)?
        .with_unloading(unloading)
        .stress_into(uniform.strain(), &mut history)?;
    write_tensors("stress", &history.to_time_series(uniform.strain()), grid)?;

    let work = |name: &str, problem: &Problem| -> Result<(), Box<dyn Error>> {
        let evaluation = problem.evaluate(params)?;
        let fields = problem.external().len() / problem.strain().ntime();
        let derivatives = M::NAMES.iter().map(|name| format!("d residual / d {name}"));
        let derivatives: Vec<String> = derivatives.collect();
        let mut text = format!("step,field,internal,external,{}\n", derivatives.join(","));
        let external = problem.external().iter();
        let rows = external
            .zip(&evaluation.residuals)
            .zip(&evaluation.jacobian);
        for (i, ((external, residual), derivatives)) in rows.enumerate() {
            let (step, field) = (i / fields, i % fields);
            text += &format!("{step},{field},{},{external}", residual + external);
            for value in derivatives.as_ref() {
                text += &format!(",{value}");
            }
            text.push('\n');
        }
        std::fs::write(folder.join(name), text)?;
        Ok(())
    };
    work("work_uniform.csv", uniform)?;
    if let Some(problem) = used {
        work("work_sensitivity.csv", problem)?;
    }
    Ok(())
}

/// `<name>/{c11,c22,c12}/<step>.csv`, with tensor shear.
fn write_tensors(
    name: &str,
    series: &TimeSeries,
    grid: impl Fn(String, &Array2<f64>) -> Result<(), Box<dyn Error>>,
) -> Result<(), Box<dyn Error>> {
    for (t, step) in series.time_steps.iter().enumerate() {
        for (part, values) in [("c11", &step.c11), ("c22", &step.c22), ("c12", &step.c12)] {
            grid(format!("{name}/{part}/{t}.csv"), values)?;
        }
    }
    Ok(())
}

/// One line for each row, with empty cells for NaN.
fn to_csv(values: &Array2<f64>) -> String {
    let mut text = String::new();
    for row in values.rows() {
        let cell = |v: &f64| {
            if v.is_nan() {
                String::new()
            } else {
                v.to_string()
            }
        };
        text += &row.iter().map(cell).collect::<Vec<_>>().join(",");
        text.push('\n');
    }
    text
}

/// Single runs: each takes seconds.
fn run_scalar<M: Law>(
    options: &Options,
    starts: &[M],
    input: &Input,
) -> Result<(), Box<dyn Error>> {
    let elasticity = options.source.elasticity();
    let truth = options.source.truth().and_then(M::from_truth);
    let coords = &input.coords;
    // The reference sums over the whole grid, where its stress is zero outside the
    // specimen, so the area there, NaN from displacements, must be a number.
    let area = coords.area.mapv(|a| if a.is_finite() { a } else { 0.0 });
    let coords = &Coords::from_arrays(coords.x.clone(), coords.y.clone(), area);
    let (strain, field) = match &input.kinematics {
        Kinematics::LargeDeformation(f) => (
            kinematics::log_strain(f)?.compute_increments(),
            kinematics::material_virtual_field(f, &input.uniform_gradient())?,
        ),
        Kinematics::SmallStrain(e) => {
            let (ny, nx) = e.shape;
            let field = create_uniform_c22_virtual_field(
                ny,
                nx,
                e.ntime(),
                input.force.len(),
                coords.calc_roi_height(),
            );
            (e.compute_increments(), field)
        }
    };
    let strain = StrainInput::StrainIncr(strain);
    let fields = [field];
    let optimizer = LevenbergMarquardtOptimizer {
        volume_change: matches!(input.kinematics, Kinematics::LargeDeformation(_)),
        ..Default::default()
    };
    let unbounded = if M::BOUNDS.is_some() || options.lower.is_some() {
        ", without bounds"
    } else {
        ""
    };
    println!("\nscalar reference, 1 thread, single run{unbounded}");
    print_header(truth);
    for &start in starts {
        let mut model = VMPlasticity::new(
            elasticity.youngs_modulus,
            elasticity.poisson_ratio,
            start.scalar(),
        )
        .with_unloading(options.unloading);
        let fit = time(1, || {
            optimizer.optimize(&mut model, &strain, &fields, coords, &input.force)
        })?;
        let mut values = start.values();
        values.as_mut().copy_from_slice(&fit.result.parameters);
        let result = Fit {
            params: M::from_values(values),
            ssr: fit.result.cost,
            evaluations: fit.result.stress_evaluations,
            field_updates: 0,
            converged: fit.result.converged,
        };
        print_row(start, &result, truth, None, (fit.min, fit.median));
    }
    Ok(())
}

fn main() -> ExitCode {
    let options = match parse_args(std::env::args().skip(1)) {
        Ok(Some(options)) => options,
        Ok(None) => {
            return match datasets() {
                Ok(known) => {
                    print!("{USAGE}\n{}", dataset_list(&known));
                    ExitCode::SUCCESS
                }
                Err(message) => {
                    eprint!("{USAGE}\nerror: {message}\n");
                    ExitCode::from(2)
                }
            };
        }
        Err(message) => {
            eprintln!("error: {message}\n(see --help)");
            return ExitCode::from(2);
        }
    };
    let result = rayon::ThreadPoolBuilder::new()
        .num_threads(options.threads)
        .build()
        .map_err(Into::into)
        .and_then(|pool| {
            // Errors cross the pool boundary as text: Box<dyn Error> is not Send.
            pool.install(|| run(&options).map_err(|e| e.to_string()))
                .map_err(Into::<Box<dyn Error>>::into)
        });
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("error: {error}");
            ExitCode::FAILURE
        }
    }
}
