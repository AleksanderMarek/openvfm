//! What the command line can say, and the parsing of it.

use std::path::PathBuf;

use vfm_rust::fast::{SensitivityKind, SensitivityOptions, Unloading, UpdateRule};
use vfm_rust::io::datasets::{DataKind, Formulation};
use vfm_rust::strain::bending::Bending;
use vfm_rust::strain::displacement::Trim;
use vfm_rust::strain::modes::Modes;

use super::materials::{CriterionName, with_material};
use super::points::{Check, Written};
use super::sources::{DataArgs, MethodName, Selection};

pub(super) const USAGE: &str = "\
Identify Y0 and H of a von Mises material with linear hardening, or the parameters
of Ludwik, Swift or Voce hardening. With --yield, those of Hill48 or Yld2000-2D as
well, from one mechanical test or several together.

Usage: vfm_rust [DATASET | FOLDER] [OPTIONS]

DATASET is one of those listed below, from datasets.toml. FOLDER holds raw DIC displacements on a
grid aligned with the axes: X.csv and Y.csv (reference coordinates in mm), Ux/
and Uy/ (one <step>.csv per load step, from 0) and FGlob.csv (force in N).
Stereo DIC can add Uz/, the displacement towards the cameras.
Empty cells and NaN are outside the specimen. A FOLDER needs --thickness,
--youngs-modulus and --poisson-ratio, and has no errors against truth, unless it has a
dataset.toml with them, in the form of an entry of datasets.toml. Options win over it.
A FOLDER can hold prepared data instead of, or beside, the displacements: X.csv, Y.csv,
area.csv (with the thickness in it), FGlob.csv, and F/{c11,c12,c21,c22}/<step>.csv,
strain/{c11,c22,c12}/<step>.csv or both.

What to identify from is --from, or else the key data of dataset.toml:
  displacements   Ux/ and Uy/, from which F is calculated
  F               F/, for large deformation and, as ln V, for small strain
  strain          strain/, for small strain only
It is an error if the folder does not have it. Without either, the most raw data count:
the displacements if Ux/ or Uy/ is there; else large deformation reads F/, and small
strain reads strain/, or takes ln V from F/ if there is no strain/. With F or strain, a
trim in dataset.toml cuts these too, its thickness is not used, and the options for
displacements below are errors.

Several mechanical tests are fitted together if FOLDER has no data itself but holds
folders which have, whatever their names:

  sheet/dataset.toml      youngs_modulus = 200000, poisson_ratio = 0.3, thickness = 1.5
  sheet/pull_30/          data, and dataset.toml with material_angle = 60
  sheet/pull_60/          data, and dataset.toml with material_angle = 30

What the dataset.toml of a folder leaves out is taken from that of the folder above.
Options win over both, and are for all mechanical tests. Folders without data are
skipped and named.

  --yield Y       yield criterion: mises; hill48; or yld2000, Yld2000-2D, whose law is
                  the flow curve along the rolling direction. The last two need the
                  angle of the rolling direction, and fit from several starting points
                  [default: mises]
  --exponent A    of yld2000: 6 or 8 [default: 6]
  --material-angle DEG
                  from the horizontal axis x to the rolling direction, positive towards
                  y; 90 minus the angle between the pull, along y, and the rolling
                  direction. For one mechanical test; for several, write
                  material_angle in the dataset.toml of each
                  [default: that of dataset.toml; without any, an error]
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
                  In --start, --lower and --upper, hill48 has s22,s33,s12 after the
                  parameters of the law, and yld2000 a2,a3,a4,a5,a6,a7,a8 [defaults:
                  6 starts, those of the law with an isotropic and with another shape;
                  bounds of the law, for linear 10,0 and 2000,20000, then 10,10,5 and
                  2000,2000,1200 for hill48, 0.3 and 3 for yld2000]
  --from D        what to identify from: displacements, F or strain; see above. For
                  several mechanical tests, all of them [default: key data of
                  dataset.toml; without it, the most raw data]
  --formulation F small (strain) or large (deformation gradient)
                  [default: large for displacements and F, else small]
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
  --repeats N     runs behind each min and median time [default: 20; 1 with hill48,
                  yld2000 or several mechanical tests]
  --write DIR     write CSV files: fits.csv with every fit and, for the first which
                  converged, stress (material frame for large deformation), the
                  virtual work of every load step (work_*.csv), and what was
                  identified from, which makes DIR a FOLDER with prepared data,
                  without a dataset.toml. For hill48 and yld2000 it is the best fit
                  which converged. Several mechanical tests get a folder each
  --scalar        also run the slow scalar reference; one mechanical test, mises only
  --check-steps   tell whether there are enough load steps: after the fits, leave
                  out every second step, once for each half, fit again and report how
                  far the flow curve moves, for hill48 and yld2000 in tension at any
                  angle, and r. Two more fits; not valid for incremental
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
                  points; or off-centre, floor(6 S) points and one grid spacing for
                  both axes, only to reproduce results of the MATLAB original,
                  shifted by half a point if that number is even [default: centred]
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

/// The choice of `--hardening`.
#[derive(Clone, Copy, Default)]
pub(super) enum LawName {
    #[default]
    Linear,
    Ludwik,
    Swift,
    Voce,
}

pub(super) struct Options {
    pub(super) data: Selection,
    /// `None` for the default of the data.
    pub(super) formulation: Option<Formulation>,
    /// `None` for the uniform virtual field.
    pub(super) kind: Option<SensitivityKind>,
    /// Settings of the sensitivity-based fields; `kind` there is not used.
    pub(super) sensitivity: SensitivityOptions,
    pub(super) update: UpdateRule,
    pub(super) unloading: Unloading,
    pub(super) criterion: CriterionName,
    pub(super) law: LawName,
    pub(super) points: Written,
    /// 0 lets rayon choose.
    pub(super) threads: usize,
    /// `None` for the default, which depends on the fit.
    pub(super) repeats: Option<usize>,
    pub(super) scalar: bool,
    pub(super) check_steps: bool,
    pub(super) write: Option<PathBuf>,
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
    let (mut criterion, mut exponent) = (CriterionName::default(), None);
    let mut points = Written::default();
    let (mut threads, mut repeats, mut scalar) = (0, None, false);
    let mut write = None;
    let mut check_steps = false;
    while let Some(arg) = args.next() {
        let mut value = || args.next().ok_or(format!("{arg} needs a value"));
        match arg.as_str() {
            "--help" | "-h" => return Ok(None),
            "--scalar" => scalar = true,
            "--check-steps" => check_steps = true,
            "--threads" => threads = parse_count(&value()?)?,
            "--repeats" => repeats = Some(parse_count(&value()?)?),
            "--formulation" => formulation = Some(parse_formulation(&value()?)?),
            "--youngs-modulus" => data.youngs_modulus = Some(parse_modulus(&value()?)?),
            "--poisson-ratio" => data.poisson_ratio = Some(parse_poisson(&value()?)?),
            "--thickness" => data.thickness = Some(parse_thickness(&value()?)?),
            "--material-angle" => data.material_angle = Some(parse_angle(&value()?)?),
            "--smoothing" => data.sigma = Some(parse_sigma(&value()?)?),
            "--window" => data.off_centre_window = Some(parse_window(&value()?)?),
            "--from" => data.from = Some(parse_from(&value()?)?),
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
            "--yield" => criterion = parse_criterion(&value()?)?,
            "--exponent" => exponent = Some(parse_exponent(&value()?)?),
            "--start" => points.starts.push(value()?),
            "--lower" => points.lower = Some(value()?),
            "--upper" => points.upper = Some(value()?),
            "--write" => write = Some(value()?.into()),
            name if name.starts_with('-') => return Err(format!("unknown option {name}")),
            name => {
                if let Some(first) = data.name.replace(name.to_string()) {
                    return Err(format!(
                        "one dataset or folder, not '{first}' and '{name}'; to fit several \
                         mechanical tests together, give the folder which holds their folders"
                    ));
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
    if let Some(exponent) = exponent {
        if !matches!(criterion, CriterionName::Yld2000 { .. }) {
            return Err("--exponent is for --yield yld2000".to_string());
        }
        criterion = CriterionName::Yld2000 { exponent };
    }
    let anisotropic = criterion != CriterionName::VonMises;
    if data.material_angle.is_some() && !anisotropic {
        return Err(
            "--material-angle is for --yield hill48 or yld2000: von Mises has no axes".to_string(),
        );
    }
    if scalar && anisotropic {
        return Err("--scalar is for --yield mises only".to_string());
    }
    // The fit parses them again, for its own material.
    with_material(criterion, law, Check(&points))?;
    let data = data.selection(anisotropic)?;
    if scalar && data.tests.len() > 1 {
        return Err("--scalar is for one mechanical test".to_string());
    }
    Ok(Some(Options {
        data,
        formulation,
        kind,
        sensitivity,
        update,
        unloading,
        criterion,
        law,
        points,
        threads,
        repeats,
        scalar,
        check_steps,
        write,
    }))
}

fn parse_from(text: &str) -> Result<DataKind, String> {
    DataKind::parse(text)
        .ok_or_else(|| format!("--from must be displacements, F or strain, not {text}"))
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

/// `true` for the off-centre window.
fn parse_window(text: &str) -> Result<bool, String> {
    match text {
        "centred" => Ok(false),
        "off-centre" => Ok(true),
        _ => Err(format!(
            "unknown window '{text}': use centred or off-centre"
        )),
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

fn parse_criterion(text: &str) -> Result<CriterionName, String> {
    match text {
        "mises" => Ok(CriterionName::VonMises),
        "hill48" => Ok(CriterionName::Hill48),
        "yld2000" => Ok(CriterionName::Yld2000 { exponent: 6 }),
        _ => Err(format!(
            "unknown yield criterion '{text}': use mises, hill48 or yld2000"
        )),
    }
}

fn parse_exponent(text: &str) -> Result<usize, String> {
    match text {
        "6" => Ok(6),
        "8" => Ok(8),
        _ => Err(format!(
            "the exponent of Yld2000-2D is 6 or 8, not '{text}'"
        )),
    }
}

fn parse_angle(text: &str) -> Result<f64, String> {
    match parse_number(text)? {
        angle if angle.abs() <= 180.0 => Ok(angle),
        _ => Err(format!(
            "the material angle must be between -180 and 180 degrees, not {text}"
        )),
    }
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
