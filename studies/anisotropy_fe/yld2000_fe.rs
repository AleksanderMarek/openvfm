//! Hill48 fitted to FE tests of a material which follows Yld2000-2D, pulled at 0, 30, 45, 60
//! and 90 degrees to the rolling direction. Do the angles disagree as in the real DC04
//! tests? Question, definitions, limits and results are in the section "Hill48 fitted to a
//! Yld2000-2D material" of `studies/anisotropy_fe/log.md`; `scripts/fe/hill_dn.sh` makes the data.
//!
//! ```text
//! cargo run --release --example yld2000_fe -- check
//! cargo run --release --example yld2000_fe -- control [ROUTE] [ends=N] [GROUP...]
//! cargo run --release --example yld2000_fe -- fit [FIELDS] [ROUTE] [ends=N] [GROUP...]
//! cargo run --release --example yld2000_fe -- regions [yld2000] [FIELDS] [ROUTE] [ends=N] [GROUP...]
//! cargo run --release --example yld2000_fe -- compare [FIELDS] [ROUTE] [ends=N]
//! ```
//!
//! - `check` compares force and stress with FE at the true parameters: stress on the grid,
//!   and at the integration points if `scripts/fe/integration_points.py` has written them to
//!   `<pull>_points`. The grid value is no measure of the stress update, see
//!   `studies/specimens/log.md`.
//! - `control` fits Yld2000-2D, `fit` Hill48. FIELDS is `total` (default) or `fixed`: the
//!   sensitivity fields of an isotropic material, never updated. ROUTE is `exact` (F of the
//!   FE model, default) or `linear` (displacements through the default local fit) or `quadratic`
//!   (`--method quadratic` of the command line). GROUP
//!   is one pull or several, as `30+45+60`. A pull may name another folder beside that of
//!   the data: `45+hourglass:45`. `ends=N` removes N rows at each loaded end, after the
//!   local fit (default 0).
//! - `regions` gives the errors of stored fits (Hill48, or the control) inside and outside the stress states of each
//!   test, from exact strain: for a folder `NAME_noise...` without it, that in `NAME`. `compare` their pattern over the angles beside the real tests ([`REAL`]).
//!
//! `YLD2000_DN` is the folder of the data, `data/yld2000_dn` by default. Fits are stored in
//! `target/yld2000_fe`. Starts, bounds and settings are those of `studies/dc04/protocol.md`.

use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

use ndarray::{Array2, s};
use vfm_rust::constitutive::hill_plasticity::HillCoefficients;
use vfm_rust::constitutive::yld2000::Yld2000;
use vfm_rust::fast::{
    Bounds, Elasticity, FastError, FastModel, Fit, HillParams, LmOptions, LudwikParams, Parameters,
    Problem, SensitivityFields, SensitivityOptions, StressHistory, UpdateRule, YieldStresses,
    Yld2000Params, Yld2000Rolling, identify_tests, identify_tests_with_sensitivity,
};
use vfm_rust::io::datasets::DisplacementTest;
use vfm_rust::io::loaders::read_2d_array_from_csv;
use vfm_rust::reference::kinematics::Polar;
use vfm_rust::strain::bending::Bending;
use vfm_rust::strain::displacement::{Trim, without_ends};
use vfm_rust::strain::local_fit::{FitOptions, LocalFit, fitted_fields, fitted_fields_at_edges};
use vfm_rust::strain::modes::Modes;
use vfm_rust::{Coords, Force, GradientSeries, TimeSeries, VirtualGradient};

type Failure = Box<dyn std::error::Error>;
type Hill = HillParams<LudwikParams>;
type Yld = Yld2000Rolling<LudwikParams>;

const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: 200_000.0,
    poisson_ratio: 0.3,
};
const THICKNESS: f64 = 1.5;
const LAW: LudwikParams = LudwikParams {
    y0: 164.0,
    k: 459.0,
    n: 0.43,
};
/// From dogbone and bulge tests at a plastic work of 10 MPa, Table 4 of the 2020 paper.
const TRUTH: Yld2000Params<LudwikParams> = Yld2000Params {
    hardening: LAW,
    alphas: [1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010],
};
/// Y0, K, n, s22, s33, s12.
const LOWER: [f64; 6] = [80.0, 100.0, 0.1, 80.0, 80.0, 45.0];
const UPPER: [f64; 6] = [300.0, 1500.0, 0.9, 300.0, 300.0, 180.0];
const STARTS: usize = 8;
const PULLS: [&str; 5] = ["0", "30", "45", "60", "90"];
const GROUPS: [&str; 6] = ["0", "30", "45", "60", "90", "30+45+60"];
const AXES: [f64; 3] = [0.0, 45.0, 90.0];

/// Hill48 fits of the real tests at 30, 45 and 60 degrees: r at 0, 45 and 90 degrees, and
/// stress in tension at a plastic strain of 0.002. The first has bending removed (issue 42).
struct Real {
    name: &'static str,
    r: [[f64; 3]; 3],
    stress: Option<[[f64; 3]; 3]>,
}

const REAL: [Real; 3] = [
    Real {
        name: "bending removed, order 4: DN-30-1, DN-45-3, DN-60-1, prepared, total",
        r: [[1.67, 1.02, 1.00], [1.33, 1.08, 1.44], [0.92, 1.02, 1.65]],
        stress: Some([
            [202.0, 200.0, 179.0],
            [191.0, 207.0, 195.0],
            [187.0, 208.0, 215.0],
        ]),
    },
    Real {
        name: "perf-log, bending not removed: DN-30-1 and DN-45-3 total, DN-60-1 fixed",
        r: [[1.54, 1.08, 0.91], [1.35, 1.11, 1.33], [1.22, 0.98, 1.60]],
        stress: Some([
            [206.0, 196.0, 181.0],
            [194.0, 205.0, 194.0],
            [189.0, 214.0, 200.0],
        ]),
    },
    // Added after the fits: the fixed fields need a real pattern from the same fields.
    Real {
        name: "perf-log, bending not removed: all sound tests of an angle, raw, fixed",
        r: [[1.52, 1.35, 0.71], [1.45, 1.06, 1.49], [1.20, 1.02, 1.73]],
        stress: Some([
            [212.0, 173.0, 173.0],
            [183.0, 203.0, 184.0],
            [182.0, 208.0, 197.0],
        ]),
    },
];

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn data() -> PathBuf {
    std::env::var_os("YLD2000_DN").map_or_else(|| root().join("data/yld2000_dn"), PathBuf::from)
}

// ----------------------------------------------------------------------- materials

enum Criterion {
    Hill(HillCoefficients),
    Yld(Yld2000),
}

/// A hardening law and a yield criterion.
struct Material {
    law: LudwikParams,
    criterion: Criterion,
}

trait Describe: Parameters {
    fn describe(&self) -> Result<Material, Failure>;
}

impl Describe for Hill {
    fn describe(&self) -> Result<Material, Failure> {
        let criterion = HillCoefficients::new(self.hardening.y0, self.yield_stresses)?;
        Ok(Material {
            law: self.hardening,
            criterion: Criterion::Hill(criterion),
        })
    }
}

impl Describe for Yld {
    fn describe(&self) -> Result<Material, Failure> {
        self.full().describe()
    }
}

impl Describe for Yld2000Params<LudwikParams> {
    fn describe(&self) -> Result<Material, Failure> {
        Ok(Material {
            law: self.hardening,
            criterion: Criterion::Yld(self.criterion()?),
        })
    }
}

impl Material {
    /// Stress of a unit direction `(11, 22, 12)` in material axes, over `Y`.
    fn ratio(&self, s: [f64; 3]) -> f64 {
        1.0 / match &self.criterion {
            Criterion::Hill(c) => c.equivalent_stress((s[0], s[1], s[2])),
            Criterion::Yld(c) => c.equivalent_stress(s),
        }
    }

    /// Unit direction of the plastic strain rate, components 11, 22 and sqrt(2) x 12.
    fn flow(&self, s: [f64; 3]) -> [f64; 3] {
        let n = match &self.criterion {
            Criterion::Hill(c) => [
                2.0 * c.r11 * s[0] - c.r33 * s[1],
                2.0 * c.r22 * s[1] - c.r33 * s[0],
                2.0 * c.r12 * s[2],
            ],
            Criterion::Yld(c) => c.derivatives(s).1,
        };
        // With engineering shear so far.
        let n = [n[0], n[1], n[2] / 2.0_f64.sqrt()];
        let size = n.iter().map(|v| v * v).sum::<f64>().sqrt();
        n.map(|v| v / size)
    }

    fn lankford(&self, angle: f64) -> f64 {
        match &self.criterion {
            Criterion::Hill(c) => c.lankford(angle),
            Criterion::Yld(c) => c.lankford(angle),
        }
    }

    fn yield_stress(&self, p: f64) -> f64 {
        self.law.y0 + self.law.k * p.powf(self.law.n)
    }

    /// True stress along `s`, where the plastic strain which works with it is `strain`: the
    /// axial one in tension, minus that through the thickness in equibiaxial tension.
    fn curve(&self, s: [f64; 3], strain: f64) -> f64 {
        let ratio = self.ratio(s);
        ratio * self.yield_stress(strain * ratio)
    }

    fn tension(&self, angle: f64, strain: f64) -> f64 {
        let (sin, cos) = angle.to_radians().sin_cos();
        self.curve([cos * cos, sin * sin, sin * cos], strain)
    }

    fn biaxial(&self, strain: f64) -> f64 {
        self.curve([1.0, 1.0, 0.0], strain)
    }

    /// Plastic work per volume up to plastic strain `p`.
    fn work(&self, p: f64) -> f64 {
        let LudwikParams { y0, k, n } = self.law;
        y0 * p + k * p.powf(n + 1.0) / (n + 1.0)
    }

    /// `Y` after a plastic work per volume.
    fn yield_stress_after(&self, work: f64) -> f64 {
        // Convex and growing, so Newton from above cannot fail.
        let mut p = work / self.law.y0;
        for _ in 0..60 {
            p -= (self.work(p) - work) / self.yield_stress(p);
        }
        self.yield_stress(p)
    }
}

/// `Y` at 20 values of plastic work, evenly from that of p = 0.002 to that of p = 0.1 in the
/// truth.
fn levels(material: &Material, truth: &Material) -> [f64; 20] {
    let (low, high) = (truth.work(0.002), truth.work(0.1));
    std::array::from_fn(|i| material.yield_stress_after(low + (high - low) * i as f64 / 19.0))
}

/// Largest RMS difference in % of the flow curves in tension from 0.002 to 0.1, and of r,
/// over every 5 degrees; and the RMS difference in % in equibiaxial tension.
fn errors(found: &Material, truth: &Material) -> [f64; 3] {
    let rms = |curve: &dyn Fn(&Material, f64) -> f64| {
        let square: f64 = (0..50)
            .map(|i| 0.002 + 0.098 * f64::from(i) / 49.0)
            .map(|e| curve(found, e) / curve(truth, e) - 1.0)
            .map(|d| d * d)
            .sum();
        100.0 * (square / 50.0).sqrt()
    };
    let mut worst = [0.0_f64, 0.0, rms(&|m, e| m.biaxial(e))];
    for angle in (0..=90).step_by(5).map(f64::from) {
        worst[0] = worst[0].max(rms(&|m, e| m.tension(angle, e)));
        worst[1] = worst[1].max((found.lankford(angle) - truth.lankford(angle)).abs());
    }
    worst
}

// --------------------------------------------------------------------------- tests

#[derive(Clone, Copy, PartialEq)]
enum Route {
    Exact,
    Linear,
    Quadratic,
}

#[derive(Clone, Copy, PartialEq)]
enum Fields {
    Total,
    Fixed,
}

/// How the tests are prepared.
#[derive(Clone, Copy)]
struct Preparation {
    route: Route,
    /// Rows removed at each loaded end.
    ends: usize,
}

/// A pull of a group, with the folder of its data.
#[derive(Clone, Debug, PartialEq)]
struct Member {
    folder: PathBuf,
    pull: String,
}

impl Member {
    /// `45`, in `folder`, or `NAME:45`, in `NAME` beside it.
    fn parse(text: &str, folder: &Path) -> Option<Self> {
        let (folder, pull) = match text.split_once(':') {
            Some(("", _)) => return None,
            Some((name, pull)) => (folder.with_file_name(name), pull),
            None => (folder.to_path_buf(), text),
        };
        let pull = PULLS.contains(&pull).then(|| pull.to_string())?;
        Some(Self { folder, pull })
    }

    fn group(text: &str) -> Result<Vec<Self>, Failure> {
        (text.split('+'))
            .map(|member| Self::parse(member, &data()))
            .collect::<Option<_>>()
            .ok_or_else(|| format!("{text} is not a group of pulls").into())
    }

    fn exact_folder(folder: &Path, pull: &str) -> PathBuf {
        folder.join(format!("{pull}_exact"))
    }

    /// The same test with exact strain, which noise has no folder of its own for.
    fn exact(&self) -> Self {
        let mut found = self.clone();
        if !Self::exact_folder(&self.folder, &self.pull).exists()
            && let Some(name) = self.folder.file_name().and_then(|n| n.to_str())
            && let Some((shape, _)) = name.split_once("_noise")
        {
            found.folder.set_file_name(shape);
        }
        found
    }
}

fn cut(values: &mut Array2<f64>, trim: &Trim) {
    *values = values
        .slice(s![trim.rows.clone(), trim.cols.clone()])
        .to_owned();
}

struct Test {
    coords: Coords,
    force: Force,
    deformation: GradientSeries,
    /// Degrees from x to the rolling direction.
    angle: f64,
}

impl Test {
    /// `F` as in files, and the areas beside it.
    fn from_gradient(folder: &Path, angle: f64, ends: usize) -> Result<Self, Failure> {
        let file = |name: &str| folder.join(name);
        let mut coords = Coords::from_files(&file("X.csv"), &file("Y.csv"), &file("area.csv"))?;
        let mut deformation = GradientSeries::from_folder(&file("F"))?;
        if ends > 0 {
            let trim = without_ends(&coords.x, None, ends)?;
            for values in [&mut coords.x, &mut coords.y, &mut coords.area] {
                cut(values, &trim);
            }
            for f in &mut deformation.time_steps {
                for values in [&mut f.c11, &mut f.c12, &mut f.c21, &mut f.c22] {
                    cut(values, &trim);
                }
            }
            deformation.shape = coords.shape();
        }
        Ok(Self {
            coords,
            force: Force::from_csv(&file("FGlob.csv"))?,
            deformation,
            angle,
        })
    }

    fn load(member: &Member, preparation: Preparation) -> Result<Self, Failure> {
        let Member { folder, pull } = member;
        let Preparation { route, ends } = preparation;
        let angle = 90.0 - pull.parse::<f64>()?;
        if route == Route::Exact {
            return Self::from_gradient(&Member::exact_folder(folder, pull), angle, ends);
        }
        let DisplacementTest { measured, force } =
            DisplacementTest::from_folder(&folder.join(pull))?;
        let trim = (ends > 0)
            .then(|| without_ends(&measured.x, None, ends))
            .transpose()?;
        // The sheets are flat.
        let (bending, modes, sigma) = (Bending::Keep, Modes::All, 2.65);
        let (fields, _) = if route == Route::Quadratic {
            fitted_fields_at_edges(&measured, THICKNESS, sigma, modes, trim, bending)?
        } else {
            let options = FitOptions {
                bending,
                fit: LocalFit::linear(sigma),
                modes,
                trim,
            };
            fitted_fields(&measured, THICKNESS, &options)?
        };
        Ok(Self {
            coords: fields.coords,
            force,
            deformation: fields.deformation,
            angle,
        })
    }

    /// With the uniform virtual field.
    fn problem(&self) -> Result<Problem, FastError> {
        let height = self.coords.calc_roi_height();
        let shape = self.deformation.shape;
        let fields = [VirtualGradient::uniform_tension(
            shape,
            self.force.len(),
            height,
        )];
        let (f, area) = (&self.deformation, &self.coords.area);
        Problem::large_deformation(ELASTICITY, f, &fields, area, &self.force)?
            .with_material_angle(self.angle)
    }

    /// The fields which stay fixed, as in `studies/dc04/dc04.rs`: sensitivity fields of the
    /// isotropic material with its axes at 0 degrees, and those of `s22` and `s12` at 45
    /// and -45. Scaled as usual.
    fn symmetric_fields(&self) -> Result<Vec<VirtualGradient>, FastError> {
        let isotropic = Hill {
            hardening: LAW,
            yield_stresses: YieldStresses::isotropic(LAW.y0),
        };
        let mut out = Vec::new();
        for (angle, parameters) in [
            (0.0, &[0, 1, 2, 3, 4, 5][..]),
            (45.0, &[3, 5]),
            (-45.0, &[3]),
        ] {
            let mut problem = self.problem()?.with_material_angle(angle)?;
            let options = SensitivityOptions::default();
            let mut fields = SensitivityFields::for_model(&problem, &self.coords, options)?;
            problem.update_sensitivity_fields(&mut fields, isotropic)?;
            for &i in parameters {
                let scale = fields.scale(i);
                let mut field = fields.to_gradient(i, &self.coords);
                field.displacement.iter_mut().for_each(|u| *u *= scale);
                for step in &mut field.gradient.time_steps {
                    for grid in [&mut step.c11, &mut step.c12, &mut step.c21, &mut step.c22] {
                        grid.mapv_inplace(|g| g * scale);
                    }
                }
                out.push(field);
            }
        }
        Ok(out)
    }

    /// RMS of the residual of the uniform field over that of the force, in %.
    fn force_error<M: Parameters>(&self, params: M) -> Result<f64, FastError> {
        let square = |v: &[f64]| v.iter().map(|x| x * x).sum::<f64>();
        let residuals = self.problem()?.evaluate(params)?.residuals;
        Ok(100.0 * (square(&residuals) / square(&self.force.values)).sqrt())
    }
}

fn rms(values: &[f64]) -> f64 {
    (values.iter().map(|x| x * x).sum::<f64>() / values.len() as f64).sqrt()
}

/// Stress of the update at the truth less that of FE in `folder/stress`, by component, and
/// whether the point has yielded by then: `(step, row, column, difference, yielded)`.
type Difference = (usize, usize, usize, [f64; 3], bool);

fn stress_differences(test: &Test, folder: &Path) -> Result<Vec<Difference>, Failure> {
    let problem = test.problem()?;
    let mut history = StressHistory::for_strain(problem.strain());
    FastModel::new(ELASTICITY, TRUTH)?.stress_into(problem.strain(), &mut history)?;
    // In axes which turn with the specimen, like `ln U`; FE gives fixed axes.
    let ours = history.to_time_series(problem.strain());
    let fe = TimeSeries::from_folder(&folder.join("stress"))?;
    let truth = TRUTH.describe()?;
    let mut yielded = Array2::from_elem(test.deformation.shape, false);
    let mut out = Vec::new();
    for (t, f) in test.deformation.time_steps.iter().enumerate() {
        for ((i, j), _) in f.c11.indexed_iter().filter(|(_, v)| v.is_finite()) {
            let gradient = [&f.c11, &f.c12, &f.c21, &f.c22].map(|c| c[[i, j]]);
            let r = Polar::new(gradient).ok_or("F is singular")?.rotation();
            let (a, b, c) = ours.time_steps[t].at_point(i, j);
            yielded[[i, j]] |= 1.0 / truth.ratio(in_material_axes([a, b, c], test.angle)) > LAW.y0;
            let turned = r * nalgebra::Matrix2::new(a, c, c, b) * r.transpose();
            let (a, b, c) = fe.time_steps[t].at_point(i, j);
            let difference = [turned[(0, 0)] - a, turned[(1, 1)] - b, turned[(0, 1)] - c];
            out.push((t, i, j, difference, yielded[[i, j]]));
        }
    }
    Ok(out)
}

/// At integration points: RMS of the stress difference at all of them, that of the stress
/// through the thickness, RMS where the point has yielded and that stress is below
/// [`PLANE`], and the share of points and steps which that is.
fn check_points(member: &Member) -> Result<Option<[f64; 4]>, Failure> {
    let folder = member.folder.join(format!("{}_points", member.pull));
    if !folder.exists() {
        return Ok(None);
    }
    let test = Test::from_gradient(&folder, 90.0 - member.pull.parse::<f64>()?, 0)?;
    let through = (0..test.force.len())
        .map(|t| read_2d_array_from_csv(&folder.join(format!("through/{t}.csv"))))
        .collect::<Result<Vec<_>, _>>()?;
    let differences = stress_differences(&test, &folder)?;
    let (mut all, mut plane, mut s33) = (Vec::new(), Vec::new(), Vec::new());
    for (t, i, j, difference, yielded) in differences {
        let through = through[t][[i, j]];
        s33.push(through);
        all.extend(difference);
        if yielded && through.abs() < PLANE {
            plane.extend(difference);
        }
    }
    let share = 100.0 * plane.len() as f64 / all.len() as f64;
    Ok(Some([rms(&all), rms(&s33), rms(&plane), share]))
}

/// Stress through the thickness, MPa, below which an integration point is in plane stress.
/// CPS8R of CalculiX holds it at zero on average only.
const PLANE: f64 = 0.5;

fn check() -> Result<(), Failure> {
    println!(
        "| Pull | Points | Force, N | Residual RMS, N | over the force, % | Stress error on the grid, RMS, MPa | 99%, MPa | At integration points, RMS | Stress through the thickness, RMS | **Stress error where yielded and that is below {PLANE}** | Share of these, % |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|");
    let folder = data();
    for pull in PULLS.iter().filter(|p| folder.join(p).exists()) {
        let member = Member::parse(pull, &folder).ok_or("no pull")?;
        let preparation = Preparation {
            route: Route::Exact,
            ends: 0,
        };
        let test = Test::load(&member, preparation)?;
        let residuals = test.problem()?.evaluate(TRUTH)?.residuals;
        let differences = stress_differences(&test, &Member::exact_folder(&folder, pull))?;
        let points = differences.len() / test.force.len();
        let mut errors: Vec<_> = differences.iter().flat_map(|d| d.3).collect();
        let stress_rms = rms(&errors);
        errors.iter_mut().for_each(|e| *e = e.abs());
        errors.sort_by(f64::total_cmp);
        let force = *test.force.values.last().ok_or("no steps")?;
        let at_points = match check_points(&member)? {
            Some([all, s33, plane, share]) => {
                format!("{all:.2} | {s33:.2} | **{plane:.2}** | {share:.0}")
            }
            None => " | | | ".into(),
        };
        println!(
            "| {pull} | {points} x {} | {force:.0} | {:.2} | {:.3} | {stress_rms:.2} | {:.2} | {at_points} |",
            test.force.len(),
            rms(&residuals),
            100.0 * rms(&residuals) / force,
            errors[errors.len() * 99 / 100],
        );
    }
    Ok(())
}

// ------------------------------------------------------------------ identification

/// As in `dc04`.
struct Random(u64);

impl Random {
    fn uniform(&mut self) -> f64 {
        self.0 = (self.0.wrapping_mul(6_364_136_223_846_793_005))
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }

    /// Spread evenly in the logarithm over the bounds.
    fn hill(&mut self) -> Hill {
        loop {
            let params = Hill::from_values(std::array::from_fn(|i| {
                LOWER[i] * (UPPER[i] / LOWER[i]).powf(self.uniform())
            }));
            if params.is_admissible() {
                return params;
            }
        }
    }

    /// `alphas` between 0.5 and 1.5, the law within 50 and 200% of the truth.
    fn yld(&mut self) -> Yld {
        let mut within = |low: f64, high: f64| low + (high - low) * self.uniform();
        let alphas = std::array::from_fn(|_| within(0.5, 1.5));
        let hardening = LudwikParams {
            y0: LAW.y0 * within(0.5, 2.0),
            k: LAW.k * within(0.5, 2.0),
            n: LAW.n * within(0.5, 2.0),
        };
        Yld {
            hardening,
            ..Yld2000Params { hardening, alphas }.rolling()
        }
    }
}

/// All fits of a group, the best first: converged ones before the others, by SSR.
fn identify<M: Describe>(
    tests: &[Test],
    fields: Fields,
    bounds: &Bounds<M>,
    starts: &[M],
) -> Result<Vec<Fit<M>>, FastError> {
    let options = LmOptions {
        max_evaluations: 500,
        ..Default::default()
    };
    let (mut problems, mut with_fields) = (Vec::new(), Vec::new());
    for test in tests {
        let mut problem = test.problem()?;
        if fields == Fields::Fixed {
            problem.set_virtual_fields(&test.symmetric_fields()?)?;
            problems.push(problem);
        } else {
            let options = SensitivityOptions::default();
            let fields = SensitivityFields::for_model(&problem, &test.coords, options)?;
            with_fields.push((problem, fields));
        }
    }
    let mut fits = Vec::new();
    for &start in starts {
        fits.push(if fields == Fields::Fixed {
            identify_tests(&problems, start, Some(bounds), &options)?
        } else {
            let rule = UpdateRule::SELECTIVE;
            identify_tests_with_sensitivity(&mut with_fields, start, Some(bounds), &options, rule)?
        });
    }
    fits.sort_by(|a, b| {
        (!a.converged, a.ssr)
            .partial_cmp(&(!b.converged, b.ssr))
            .expect("finite")
    });
    Ok(fits)
}

fn numbers(values: &[f64], digits: usize) -> String {
    let text: Vec<_> = values.iter().map(|v| format!("{v:.digits$}")).collect();
    text.join(", ")
}

/// Of a material: stress at 0.002 and r at 0, 45 and 90 degrees, and equibiaxial stress.
fn describe(material: &Material) -> String {
    format!(
        "{} | {:.1} | {}",
        numbers(&AXES.map(|a| material.tension(a, 0.002)), 1),
        material.biaxial(0.002),
        numbers(&AXES.map(|a| material.lankford(a)), 3)
    )
}

fn stored(
    model: &str,
    fields: Fields,
    preparation: Preparation,
    group: &str,
) -> Result<PathBuf, Failure> {
    let set = data();
    let set = set.file_name().ok_or("no folder")?.to_string_lossy();
    let fields = if fields == Fields::Total {
        "total"
    } else {
        "fixed"
    };
    let mut route = String::from(match preparation.route {
        Route::Exact => "exact",
        Route::Linear => "linear",
        Route::Quadratic => "quadratic",
    });
    if preparation.ends > 0 {
        route += &format!("-ends{}", preparation.ends);
    }
    Ok(root().join(format!(
        "target/yld2000_fe/{set}-{route}-{model}-{fields}-{group}.csv"
    )))
}

fn read_fit(
    model: &str,
    fields: Fields,
    preparation: Preparation,
    group: &str,
) -> Result<Material, Failure> {
    let path = stored(model, fields, preparation, group)?;
    let text = fs::read_to_string(&path)
        .map_err(|e| format!("{}: {e}. Run `fit` first", path.display()))?;
    let values: Vec<f64> = (text.trim().split(','))
        .map(str::parse)
        .collect::<Result<_, _>>()?;
    if model == "yld2000" {
        let values = values.try_into().map_err(|_| "ten values expected")?;
        return Yld::from_values(values).describe();
    }
    let values = values.try_into().map_err(|_| "six values expected")?;
    Hill::from_values(values).describe()
}

/// Fits of every group with one model, printed and stored.
fn fit<M: Describe>(
    model: &str,
    fields: Fields,
    preparation: Preparation,
    groups: &[String],
    bounds: &Bounds<M>,
    starts: &[M],
) -> Result<(), Failure> {
    let truth = TRUTH.describe()?;
    println!(
        "| Pull | {} | Stress error, % | r error | Biaxial error, % | Stress at 0.002, 0/45/90, MPa | Biaxial at 0.002 | r, 0/45/90 | Force RMS, %, each test | SSR | Starts at the best, converged | Evaluations |",
        M::NAMES.join(", ")
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|---|");
    println!("| truth | | | | | {} | | | | |", describe(&truth));
    let mut notes = Vec::new();
    for group in groups {
        let tests = (Member::group(group)?.iter())
            .map(|member| Test::load(member, preparation))
            .collect::<Result<Vec<_>, _>>()?;
        let clock = Instant::now();
        let fits = identify(&tests, fields, bounds, starts)?;
        let seconds = clock.elapsed().as_secs_f64();
        let best = &fits[0];
        let material = best.params.describe()?;
        // The same material, not the same parameters: a set of alphas has an equal twin.
        let same = |fit: &Fit<M>| -> Result<bool, Failure> {
            let [stress, r, _] = errors(&fit.params.describe()?, &material);
            Ok(fit.converged && stress < 0.1 && r < 0.01)
        };
        let mut at_best = 0;
        for fit in &fits {
            if same(fit)? {
                at_best += 1;
                continue;
            }
            let other = fit.params.describe()?;
            let [stress, r, biaxial] = errors(&other, &truth);
            notes.push(format!(
                "- {group}: {}, SSR {:.3e}, converged {}, stress {stress:.2}%, r {r:.3}, biaxial {biaxial:.2}%, on bounds {:?}; {}",
                numbers(fit.params.values().as_ref(), 3),
                fit.ssr,
                fit.converged,
                bounds.active(&fit.params),
                describe(&other)
            ));
        }
        let [stress, r, biaxial] = errors(&material, &truth);
        let force =
            (tests.iter().map(|t| t.force_error(best.params))).collect::<Result<Vec<_>, _>>()?;
        let mut evaluations: Vec<_> = fits
            .iter()
            .map(|f| f.evaluations + f.field_updates)
            .collect();
        evaluations.sort_unstable();
        println!(
            "| {group} | {} | {stress:.2} | {r:.3} | {biaxial:.2} | {} | {} | {:.3e} | {at_best}, {} of {} | {} |",
            numbers(best.params.values().as_ref(), 3),
            describe(&material),
            numbers(&force, 2),
            best.ssr,
            fits.iter().filter(|f| f.converged).count(),
            fits.len(),
            evaluations[evaluations.len() / 2],
        );
        let active = bounds.active(&best.params);
        if !active.is_empty() || !best.converged {
            println!("  ^ converged {}, on bounds {active:?}", best.converged);
        }
        eprintln!("{group}: {seconds:.1} s for {} starts, one run", fits.len());
        let path = stored(model, fields, preparation, group)?;
        fs::create_dir_all(path.parent().ok_or("no folder")?)?;
        let values: Vec<_> = (best.params.values().as_ref().iter())
            .map(f64::to_string)
            .collect();
        fs::write(path, values.join(",") + "\n")?;
    }
    println!(
        "\nStarts which end elsewhere:{}",
        if notes.is_empty() { " none" } else { "" }
    );
    notes.iter().for_each(|n| println!("{n}"));
    Ok(())
}

// ------------------------------------------------------------------------- regions

/// Cells of 5 x 5 degrees over the hemisphere of stress directions, `[theta][phi]`.
const CELLS: usize = 18;
type Map = [[f64; CELLS]; CELLS];

/// Stress of size 1 with this theta and phi (radians): theta is 0 for equibiaxial tension,
/// 45 degrees for uniaxial tension and 90 for pure shear; phi runs from the rolling
/// direction to the major principal stress.
fn direction(theta: f64, phi: f64) -> [f64; 3] {
    let psi = std::f64::consts::FRAC_PI_4 - theta;
    let (minor, major) = psi.sin_cos();
    let (sin, cos) = phi.sin_cos();
    [
        major * cos * cos + minor * sin * sin,
        major * sin * sin + minor * cos * cos,
        (major - minor) * sin * cos,
    ]
}

/// Theta and phi in radians of a stress up to its sign and the sign of its shear.
fn angles([s11, s22, s12]: [f64; 3]) -> (f64, f64) {
    let (mut mean, mut half) = (0.5 * (s11 + s22), 0.5 * (s11 - s22));
    if mean < 0.0 {
        (mean, half) = (-mean, -half);
    }
    let radius = half.hypot(s12);
    (radius.atan2(mean), 0.5 * s12.abs().atan2(half))
}

fn centre(i: usize) -> f64 {
    (5.0 * i as f64 + 2.5).to_radians()
}

/// Of a cell on the hemisphere, whose azimuth is twice phi.
fn cell_area(theta: usize) -> f64 {
    let edge = |i: usize| (5.0 * i as f64).to_radians().cos();
    (edge(theta) - edge(theta + 1)) * 10.0_f64.to_radians()
}

/// Stress `(11, 22, 12)` in axes turned by `angle` degrees.
fn in_material_axes([a, b, c]: [f64; 3], angle: f64) -> [f64; 3] {
    let (sin, cos) = angle.to_radians().sin_cos();
    [
        cos * cos * a + sin * sin * b + 2.0 * sin * cos * c,
        sin * sin * a + cos * cos * b - 2.0 * sin * cos * c,
        sin * cos * (b - a) + (cos * cos - sin * sin) * c,
    ]
}

/// Plastic work of the true material by direction of stress in material axes, for exact
/// strain, normalised to 1.
fn work_by_direction(member: &Member, ends: usize) -> Result<Map, Failure> {
    let route = Route::Exact;
    let test = Test::load(&member.exact(), Preparation { route, ends })?;
    let problem = test.problem()?;
    let strain = problem.strain();
    let mut history = StressHistory::for_strain(strain);
    FastModel::new(ELASTICITY, TRUTH)?.stress_into(strain, &mut history)?;
    let truth = TRUTH.describe()?;
    let mut map = [[0.0; CELLS]; CELLS];
    for i in 0..strain.len() {
        let mut p = 0.0;
        for t in 0..strain.ntime() {
            let (a, b, c) = history.at(i, t);
            let s = in_material_axes([a, b, c], test.angle);
            // On the yield surface seq = Y(p) gives p back.
            let hardened = 1.0 / truth.ratio(s) - LAW.y0;
            let new = (hardened.max(0.0) / LAW.k).powf(1.0 / LAW.n);
            if new > p {
                let (theta, phi) = angles(s);
                let cell = |angle: f64| ((angle.to_degrees() / 5.0) as usize).min(CELLS - 1);
                map[cell(theta)][cell(phi)] += truth.work(new) - truth.work(p);
                p = new;
            }
        }
    }
    Ok(normalised(map))
}

fn normalised(mut map: Map) -> Map {
    let total: f64 = map.iter().flatten().sum();
    map.iter_mut().flatten().for_each(|v| *v /= total);
    map
}

type Region = [[bool; CELLS]; CELLS];

/// The densest cells which together hold this share of the plastic work.
fn densest(map: &Map, share: f64) -> Region {
    let mut cells: Vec<(usize, usize)> =
        (0..CELLS * CELLS).map(|i| (i / CELLS, i % CELLS)).collect();
    let density = |&(i, j): &(usize, usize)| map[i][j] / cell_area(i);
    cells.sort_by(|a, b| density(b).total_cmp(&density(a)));
    let (mut region, mut sum) = ([[false; CELLS]; CELLS], 0.0);
    for (i, j) in cells {
        if sum >= share {
            break;
        }
        region[i][j] = true;
        sum += map[i][j];
    }
    region
}

/// RMS over a region by area.
fn mean_over(region: &Region, value: impl Fn([f64; 3]) -> f64) -> f64 {
    let (mut sum, mut area) = (0.0, 0.0);
    for (i, row) in region.iter().enumerate() {
        for (j, _) in row.iter().enumerate().filter(|(_, inside)| **inside) {
            sum += cell_area(i) * value(direction(centre(i), centre(j))).powi(2);
            area += cell_area(i);
        }
    }
    (sum / area).sqrt()
}

fn combine(a: &Region, b: &Region, f: impl Fn(bool, bool) -> bool) -> Region {
    std::array::from_fn(|i| std::array::from_fn(|j| f(a[i][j], b[i][j])))
}

/// Share of the hemisphere in %.
fn size(region: &Region) -> f64 {
    let area = |i: usize| cell_area(i) * region[i].iter().filter(|c| **c).count() as f64;
    100.0 * (0..CELLS).map(area).sum::<f64>() / std::f64::consts::PI
}

fn regions(
    model: &str,
    fields: Fields,
    preparation: Preparation,
    groups: &[String],
) -> Result<(), Failure> {
    let truth = TRUTH.describe()?;
    let true_levels = levels(&truth, &truth);
    // Stress differences in % at equal plastic work, and of the direction of flow in degrees.
    let stress = |a: &Material, b: &Material, s: [f64; 3]| {
        let (ya, yb) = (levels(a, &truth), levels(b, &truth));
        let ratio = a.ratio(s) / b.ratio(s);
        let square: f64 = (ya.iter().zip(&yb))
            .map(|(a, b)| (ratio * a / b - 1.0).powi(2))
            .sum();
        100.0 * (square / true_levels.len() as f64).sqrt()
    };
    let flow = |a: &Material, b: &Material, s: [f64; 3]| {
        let dot: f64 = a.flow(s).iter().zip(b.flow(s)).map(|(a, b)| a * b).sum();
        dot.min(1.0).acos().to_degrees()
    };
    // Each test of a group counts the same.
    let mut seen = Vec::new();
    for group in groups {
        let members = Member::group(group)?;
        let mut together = [[0.0; CELLS]; CELLS];
        for member in &members {
            let map = work_by_direction(member, preparation.ends)?;
            for (sum, v) in together.iter_mut().flatten().zip(map.iter().flatten()) {
                *sum += v / members.len() as f64;
            }
        }
        seen.push((group.clone(), together));
    }

    println!(
        "Plastic work by direction of stress, % (theta from 0, equibiaxial, to 90, shear, down; phi from 0, rolling, to 90 across; `.` is none, `*` marks the inside)"
    );
    for (name, map) in seen
        .iter()
        .filter(|(n, _)| ["30", "45", "60"].contains(&n.as_str()))
    {
        println!("\npull {name}");
        let inside = densest(map, 0.9);
        for (i, row) in map.iter().enumerate() {
            let cells: Vec<_> = (row.iter().zip(&inside[i]))
                .map(|(v, inside)| match *v {
                    0.0 => "   .  ".into(),
                    v => format!("{:5.2}{}", 100.0 * v, if *inside { '*' } else { ' ' }),
                })
                .collect();
            println!("{:4.1} {}", centre(i).to_degrees(), cells.join(""));
        }
    }
    println!(
        "\n| Fit | Inside, % of the hemisphere | outside | theta, phi of 5 to 95% of the work | Stress error inside, % | outside | outside / inside | Flow direction inside, degrees | outside | outside / inside |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|");
    let mut fits = Vec::new();
    for (name, map) in seen {
        let inside = densest(&map, 0.9);
        let beyond = densest(&map, 0.99);
        let outside = combine(&beyond, &beyond, |a, _| !a);
        let quantiles = |along: &dyn Fn(usize) -> f64| {
            let edge = |share: f64| {
                let mut sum = 0.0;
                (0..CELLS)
                    .find(|&i| {
                        sum += along(i);
                        sum >= share
                    })
                    .map_or(90.0, |i| centre(i).to_degrees())
            };
            format!("{:.0} to {:.0}", edge(0.05), edge(0.95))
        };
        let theta = quantiles(&|i| map[i].iter().sum());
        let phi = quantiles(&|j| map.iter().map(|row| row[j]).sum());
        let material = read_fit(model, fields, preparation, &name)?;
        let [a, b] = [&inside, &outside].map(|r| mean_over(r, |s| stress(&material, &truth, s)));
        let [c, d] = [&inside, &outside].map(|r| mean_over(r, |s| flow(&material, &truth, s)));
        println!(
            "| {name} | {:.0} | {:.0} | {theta}, {phi} | {a:.2} | {b:.2} | {:.1} | {c:.1} | {d:.1} | {:.1} |",
            size(&inside),
            size(&outside),
            b / a,
            d / c
        );
        fits.push((name, material, inside, outside));
    }
    let single = |pull: &str| fits.iter().find(|fit| fit.0 == pull);
    let pairs: Vec<_> = [("30", "45"), ("45", "60"), ("30", "60")]
        .iter()
        .filter_map(|(a, b)| single(a).zip(single(b)))
        .collect();
    if pairs.is_empty() {
        return Ok(());
    }
    println!(
        "\n| Two fits | Inside both, % of the hemisphere | outside both | Stress difference inside both, % | outside both | ratio | Flow direction inside both, degrees | outside both | ratio |"
    );
    println!("|---|---|---|---|---|---|---|---|---|");
    for (a, b) in pairs {
        let inside = combine(&a.2, &b.2, |x, y| x && y);
        let outside = combine(&a.3, &b.3, |x, y| x && y);
        let [s, t] = [&inside, &outside].map(|r| mean_over(r, |d| stress(&a.1, &b.1, d)));
        let [u, v] = [&inside, &outside].map(|r| mean_over(r, |d| flow(&a.1, &b.1, d)));
        println!(
            "| {}, {} | {:.0} | {:.0} | {s:.2} | {t:.2} | {:.1} | {u:.1} | {v:.1} | {:.1} |",
            a.0,
            b.0,
            size(&inside),
            size(&outside),
            t / s,
            v / u
        );
    }
    Ok(())
}

// ------------------------------------------------------------------------- pattern

/// Differences from the mean over the three pulls.
fn pattern(values: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mean: [f64; 3] = std::array::from_fn(|j| values.iter().map(|v| v[j]).sum::<f64>() / 3.0);
    values.map(|row| std::array::from_fn(|j| row[j] - mean[j]))
}

/// Size of the model's pattern along the real one, and their cosine.
fn likeness(model: [[f64; 3]; 3], real: [[f64; 3]; 3]) -> [f64; 2] {
    let (a, b) = (pattern(model), pattern(real));
    let dot = |a: &[[f64; 3]; 3], b: &[[f64; 3]; 3]| -> f64 {
        (a.iter().flatten().zip(b.iter().flatten()))
            .map(|(x, y)| x * y)
            .sum()
    };
    let along = dot(&a, &b);
    [
        along / dot(&b, &b),
        along / (dot(&a, &a) * dot(&b, &b)).sqrt(),
    ]
}

fn compare(fields: Fields, preparation: Preparation) -> Result<(), Failure> {
    let mut r = [[0.0; 3]; 3];
    let mut stress = [[0.0; 3]; 3];
    for (i, pull) in ["30", "45", "60"].iter().enumerate() {
        let material = read_fit("hill", fields, preparation, pull)?;
        r[i] = AXES.map(|a| material.lankford(a));
        stress[i] = AXES.map(|a| material.tension(a, 0.002));
    }
    let line = |name: &str, v: [[f64; 3]; 3], digits| {
        println!(
            "| {name} | {} | {} | {} | {:+.digits$} | {:+.digits$} |",
            numbers(&v[0], digits),
            numbers(&v[1], digits),
            numbers(&v[2], digits),
            v[2][0] - v[0][0],
            v[2][2] - v[0][2]
        );
    };
    println!("| r at 0/45/90 | 30 | 45 | 60 | r0(60) - r0(30) | r90(60) - r90(30) |");
    println!("|---|---|---|---|---|---|");
    line("Hill48 on the Yld2000-2D material", r, 2);
    for real in &REAL {
        line(real.name, real.r, 2);
    }
    println!(
        "\n| Stress at 0.002, MPa, 0/45/90 | 30 | 45 | 60 | s0(60) - s0(30) | s90(60) - s90(30) |"
    );
    println!("|---|---|---|---|---|---|");
    line("Hill48 on the Yld2000-2D material", stress, 1);
    for real in &REAL {
        if let Some(values) = real.stress {
            line(real.name, values, 1);
        }
    }
    println!();
    for real in &REAL {
        let [size, cosine] = likeness(r, real.r);
        let sign = |i: usize| (r[2][i] - r[0][i]) * (real.r[2][i] - real.r[0][i]) > 0.0;
        let answer = if size < 0.25 || cosine < 0.3 {
            "against"
        } else if cosine >= 0.8 && (0.5..=2.0).contains(&size) && sign(0) && sign(2) {
            "for"
        } else {
            "mixed"
        };
        println!(
            "r, {}: size {size:.2}, cosine {cosine:.2}: {answer}",
            real.name
        );
        if let Some(values) = real.stress {
            let [size, cosine] = likeness(stress, values);
            println!("stress, same: size {size:.2}, cosine {cosine:.2}");
        }
    }
    Ok(())
}

fn main() -> Result<(), Failure> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (mut fields, mut groups) = (Fields::Total, Vec::new());
    let mut preparation = Preparation {
        route: Route::Exact,
        ends: 0,
    };
    let mut model = "hill";
    for arg in args.iter().skip(1) {
        match arg.as_str() {
            "total" => fields = Fields::Total,
            "fixed" => fields = Fields::Fixed,
            "yld2000" => model = "yld2000",
            "exact" => preparation.route = Route::Exact,
            "linear" => preparation.route = Route::Linear,
            "quadratic" => preparation.route = Route::Quadratic,
            ends if ends.starts_with("ends=") => preparation.ends = ends[5..].parse()?,
            group if Member::group(group).is_ok() => groups.push(group.into()),
            other => return Err(format!("unknown argument {other}").into()),
        }
    }
    if groups.is_empty() {
        groups = GROUPS.map(String::from).to_vec();
    }
    let mut random = Random(3);
    match args.first().map(String::as_str) {
        Some("check") => check(),
        Some("control") => {
            let all = |[y0, k, n]: [f64; 3], alpha| Yld {
                hardening: LudwikParams { y0, k, n },
                others: [alpha; 7],
            };
            let bounds = Bounds {
                lower: all([50.0, 100.0, 0.1], 0.3),
                upper: all([500.0, 1500.0, 1.0], 3.0),
            };
            let starts: Vec<_> = (0..STARTS).map(|_| random.yld()).collect();
            fit("yld2000", Fields::Total, preparation, &groups, &bounds, &starts)
        }
        Some("fit") => {
            let bounds = Bounds {
                lower: Hill::from_values(LOWER),
                upper: Hill::from_values(UPPER),
            };
            let starts: Vec<_> = (0..STARTS).map(|_| random.hill()).collect();
            fit("hill", fields, preparation, &groups, &bounds, &starts)
        }
        Some("regions") => regions(model, fields, preparation, &groups),
        Some("compare") => compare(fields, preparation),
        _ => Err(
            "use check, control, fit, regions or compare; see the top of studies/anisotropy_fe/yld2000_fe.rs"
                .into(),
        ),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn directions_and_angles_are_inverse_and_cells_cover_the_hemisphere() {
        for (theta, phi) in [(0.3, 0.2), (0.785, 1.2), (1.5, 0.7)] {
            let s = direction(theta, phi);
            let (a, b) = angles(s.map(|v| -3.0 * v));
            assert!((a - theta).abs() < 1e-12 && (b - phi).abs() < 1e-12);
            let (_, b) = angles([s[0], s[1], -s[2]]);
            assert!((b - phi).abs() < 1e-12);
        }
        // Tension along the rolling and the transverse direction.
        let uniaxial = std::f64::consts::FRAC_PI_4;
        assert!((angles([2.0, 0.0, 0.0]).0 - uniaxial).abs() < 1e-12);
        assert!(angles([2.0, 0.0, 0.0]).1.abs() < 1e-12);
        assert!((angles([0.0, 2.0, 0.0]).1 - 2.0 * uniaxial).abs() < 1e-12);
        assert!((size(&[[true; CELLS]; CELLS]) - 100.0).abs() < 1e-9);
    }

    #[test]
    fn plastic_work_and_flow_agree_with_the_definitions() {
        let truth = TRUTH.describe().unwrap();
        let work = truth.work(0.05);
        assert!((truth.yield_stress_after(work) - truth.yield_stress(0.05)).abs() < 1e-9);
        // r from the direction of flow in tension along the rolling direction.
        let flow = truth.flow([1.0, 0.0, 0.0]);
        let r = -flow[1] / (flow[0] + flow[1]);
        assert!((r - truth.lankford(0.0)).abs() < 1e-9);
        let hill = Hill {
            hardening: LAW,
            yield_stresses: YieldStresses::isotropic(LAW.y0),
        };
        let flow = hill.describe().unwrap().flow([0.0, 1.0, 0.0]);
        assert!((flow[0] / flow[1] + 0.5).abs() < 1e-12);
    }

    #[test]
    fn a_member_names_its_folder_and_finds_exact_strain() {
        let parse = |text| Member::parse(text, Path::new("shapes/deep"));
        let own = parse("45").unwrap();
        assert_eq!(
            (own.folder.as_path(), own.pull.as_str()),
            (Path::new("shapes/deep"), "45")
        );
        let other = parse("glass_noise2:60").unwrap();
        assert_eq!(other.folder, Path::new("shapes/glass_noise2"));
        assert_eq!(other.pull, "60");
        assert_eq!(other.exact().folder, Path::new("shapes/glass"));
        assert_eq!(own.exact(), own);
        for wrong in ["44", ":45", "glass:", "glass:44", ""] {
            assert_eq!(parse(wrong), None, "{wrong}");
        }
    }

    /// A folder of its own for each test.
    fn write_sheet(name: &str) -> PathBuf {
        let folder = std::env::temp_dir().join(format!("yld2000_fe_{name}_{}", std::process::id()));
        let (rows, cols, pitch) = (30, 12, 0.1);
        let grid = |value: &dyn Fn(f64, f64) -> f64| {
            let row = |i: usize| {
                let cells: Vec<_> = (0..cols)
                    .map(|j| value(pitch * j as f64, pitch * i as f64).to_string())
                    .collect();
                cells.join(",") + "\n"
            };
            (0..rows).map(row).collect::<String>()
        };
        let write = |path: &str, text: String| {
            let path = folder.join(path);
            fs::create_dir_all(path.parent().unwrap()).unwrap();
            fs::write(path, text).unwrap();
        };
        for part in ["45", "45_exact"] {
            write(&format!("{part}/X.csv"), grid(&|x, _| x));
            write(&format!("{part}/Y.csv"), grid(&|_, y| y));
            write(&format!("{part}/FGlob.csv"), "100\n200\n".into());
        }
        write("45_exact/area.csv", grid(&|_, _| THICKNESS * pitch * pitch));
        // Linear in x and y, so the local fit returns the same F.
        for (t, e) in [0.001, 0.002].into_iter().enumerate() {
            write(
                &format!("45/Ux/{t}.csv"),
                grid(&|x, y| -0.4 * e * x + 0.2 * e * y),
            );
            write(&format!("45/Uy/{t}.csv"), grid(&|_, y| e * y));
            for (name, v) in [
                ("c11", 1.0 - 0.4 * e),
                ("c12", 0.2 * e),
                ("c21", 0.0),
                ("c22", 1.0 + e),
            ] {
                write(&format!("45_exact/F/{name}/{t}.csv"), grid(&|_, _| v));
            }
        }
        folder
    }

    #[test]
    fn both_routes_remove_the_same_rows() {
        let folder = write_sheet("rows");
        let member = Member::parse("45", &folder).unwrap();
        let load = |route, ends| Test::load(&member, Preparation { route, ends }).unwrap();
        for route in [Route::Exact, Route::Linear, Route::Quadratic] {
            assert_eq!(load(route, 0).coords.shape(), (30, 12));
            let less = load(route, 8);
            assert_eq!(less.coords.shape(), (14, 12));
            assert_eq!(less.deformation.shape, (14, 12));
            assert!((less.coords.y[[0, 0]] - 0.8).abs() < 1e-12);
            assert!((less.coords.calc_roi_height() - 1.4).abs() < 1e-9);
            let f = &less.deformation.time_steps[1];
            assert_eq!(f.c22.dim(), (14, 12));
            assert!(f.c22.iter().all(|v| (v - 1.002).abs() < 1e-9));
            assert!(f.c12.iter().all(|v| (v - 0.0004).abs() < 1e-9));
            less.problem().unwrap();
        }
        fs::remove_dir_all(folder).unwrap();
    }

    #[test]
    fn stress_turns_into_material_axes() {
        // Tension along y, with the rolling direction along y and at 45 degrees to it.
        let s = in_material_axes([0.0, 2.0, 0.0], 90.0);
        assert!((s[0] - 2.0).abs() < 1e-12 && s[1].abs() < 1e-12 && s[2].abs() < 1e-12);
        let s = in_material_axes([0.0, 2.0, 0.0], 45.0);
        assert!(s.iter().all(|v| (v - 1.0).abs() < 1e-12));
    }

    #[test]
    fn a_pattern_is_like_itself() {
        let real = REAL[0].r;
        let [size, cosine] = likeness(real, real);
        assert!((size - 1.0).abs() < 1e-12 && (cosine - 1.0).abs() < 1e-12);
        let half = real.map(|row| row.map(|v| 0.5 * v + 1.0));
        assert!((likeness(half, real)[0] - 0.5).abs() < 1e-12);
    }
}
