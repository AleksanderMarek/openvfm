//! Hill48 with Ludwik hardening from FE tests of the deep-notched specimen with known
//! parameters, pulled at 0, 30, 45, 60 and 90 degrees to the rolling direction. Unlike in
//! `dc04 -- truth`, strain, stress and force are those of one material in equilibrium.
//! `scripts/fe/hill_dn.sh` makes the data; expectations and results are in the section
//! "Hill48 in equilibrium" of `studies/anisotropy_fe/log.md`.
//!
//! ```text
//! cargo run --release --example hill_fe -- check [PULL...]
//! cargo run --release --example hill_fe -- fit [FIELDS] [ROUTE] [GROUP...]
//! ```
//!
//! - `check` compares force and stress with FE at the true parameters.
//! - FIELDS is `total` (default) or `uniform`; ROUTE is `exact` (F of the FE model, the
//!   default), `linear` or `quadratic` (displacements through the local fits of
//!   `--method`). GROUP is one pull or several, as `30+45+60`.
//!
//! `HILL_DN` is the folder of the data, `data/hill_dn` by default. Starts, bounds and
//! settings are those of `studies/dc04/protocol.md`.

use std::path::PathBuf;
use std::time::Instant;

use vfm_rust::constitutive::hill_plasticity::HillCoefficients;
use vfm_rust::fast::{
    Bounds, Elasticity, FastModel, Fit, HillParams, LmOptions, LudwikParams, Parameters, Problem,
    SensitivityFields, SensitivityOptions, StressHistory, UpdateRule, identify_tests,
    identify_tests_with_sensitivity,
};
use vfm_rust::io::datasets::DisplacementTest;
use vfm_rust::reference::kinematics::Polar;
use vfm_rust::strain::bending::Bending;
use vfm_rust::strain::local_fit::{FitOptions, LocalFit, fitted_fields, fitted_fields_at_edges};
use vfm_rust::strain::modes::Modes;
use vfm_rust::{Coords, Force, GradientSeries, TimeSeries, VirtualGradient};

type Failure = Box<dyn std::error::Error>;
type Hill = HillParams<LudwikParams>;

const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: 200_000.0,
    poisson_ratio: 0.3,
};
const THICKNESS: f64 = 1.5;
/// Y0, K, n, s22, s33, s12: the published fit of DN-45-3.
const TRUTH: [f64; 6] = [174.3, 504.4, 0.51, 176.7, 190.5, 106.3];
const LOWER: [f64; 6] = [80.0, 100.0, 0.1, 80.0, 80.0, 45.0];
const UPPER: [f64; 6] = [300.0, 1500.0, 0.9, 300.0, 300.0, 180.0];
const STARTS: usize = 8;
const PULLS: [&str; 5] = ["0", "30", "45", "60", "90"];
const GROUPS: [&str; 9] = [
    "0",
    "30",
    "45",
    "60",
    "90",
    "30+60",
    "45+60",
    "30+45+60",
    "0+30+45+60+90",
];

fn data() -> PathBuf {
    let default = || PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("data/hill_dn");
    std::env::var_os("HILL_DN").map_or_else(default, PathBuf::from)
}

#[derive(Clone, Copy, PartialEq)]
enum Route {
    Exact,
    Linear,
    Quadratic,
}

struct Test {
    coords: Coords,
    force: Force,
    deformation: GradientSeries,
    /// Degrees from x to the rolling direction.
    angle: f64,
}

impl Test {
    fn load(pull: &str, route: Route) -> Result<Self, Failure> {
        let angle = 90.0 - pull.parse::<f64>()?;
        if route == Route::Exact {
            let folder = data().join(format!("{pull}_exact"));
            let file = |name: &str| folder.join(name);
            return Ok(Self {
                coords: Coords::from_files(&file("X.csv"), &file("Y.csv"), &file("area.csv"))?,
                force: Force::from_csv(&file("FGlob.csv"))?,
                deformation: GradientSeries::from_folder(&file("F"))?,
                angle,
            });
        }
        let DisplacementTest { measured, force } =
            DisplacementTest::from_folder(&data().join(pull))?;
        let (fields, _) = if route == Route::Linear {
            let options = FitOptions {
                fit: LocalFit::linear(2.65),
                modes: Modes::All,
                trim: None,
                // The sheets are flat.
                bending: Bending::Keep,
            };
            fitted_fields(&measured, THICKNESS, &options)?
        } else {
            fitted_fields_at_edges(&measured, THICKNESS, 2.65, Modes::All, None, Bending::Keep)?
        };
        Ok(Self {
            coords: fields.coords,
            force,
            deformation: fields.deformation,
            angle,
        })
    }

    /// With the uniform virtual field.
    fn problem(&self) -> Result<Problem, Failure> {
        let height = self.coords.calc_roi_height();
        let shape = self.deformation.shape;
        let fields = [VirtualGradient::uniform_tension(
            shape,
            self.force.len(),
            height,
        )];
        let (f, area) = (&self.deformation, &self.coords.area);
        let problem = Problem::large_deformation(ELASTICITY, f, &fields, area, &self.force)?;
        Ok(problem.with_material_angle(self.angle)?)
    }
}

/// Deterministic starts, spread evenly in the logarithm of the parameters, as in `dc04`.
struct Random(u64);

impl Random {
    fn uniform(&mut self) -> f64 {
        self.0 = (self.0.wrapping_mul(6_364_136_223_846_793_005))
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }

    fn start(&mut self) -> Hill {
        loop {
            let params = Hill::from_values(std::array::from_fn(|i| {
                LOWER[i] * (UPPER[i] / LOWER[i]).powf(self.uniform())
            }));
            if params.is_admissible() {
                return params;
            }
        }
    }
}

struct Material {
    law: LudwikParams,
    criterion: HillCoefficients,
}

impl Material {
    fn new(params: Hill) -> Result<Self, Failure> {
        let law = params.hardening;
        let criterion = HillCoefficients::new(law.y0, params.yield_stresses)?;
        Ok(Self { law, criterion })
    }

    /// True stress in tension at `angle` from the rolling direction, at an axial plastic
    /// strain.
    fn tension(&self, angle: f64, strain: f64) -> f64 {
        let ratio = self.criterion.yield_stress_ratio(angle);
        ratio * (self.law.y0 + self.law.k * (strain * ratio).powf(self.law.n))
    }
}

/// As in `dc04 -- truth`: the largest RMS difference in % of the flow curves in tension
/// from 0.002 to 0.1, and of the r-values, over every 5 degrees from 0 to 90.
fn largest_errors(found: Hill) -> Result<[f64; 2], Failure> {
    let (found, truth) = (
        Material::new(found)?,
        Material::new(Hill::from_values(TRUTH))?,
    );
    let mut worst = [0.0_f64; 2];
    for angle in (0..=90).step_by(5).map(f64::from) {
        let square: f64 = (0..50)
            .map(|i| 0.002 + 0.098 * f64::from(i) / 49.0)
            .map(|e| found.tension(angle, e) / truth.tension(angle, e) - 1.0)
            .map(|d| d * d)
            .sum();
        let r = found.criterion.lankford(angle) - truth.criterion.lankford(angle);
        worst = [
            worst[0].max(100.0 * (square / 50.0).sqrt()),
            worst[1].max(r.abs()),
        ];
    }
    Ok(worst)
}

/// Limits of stress in % and of r within which a fit is the truth, set before the first
/// identification.
fn limits(fields: &str, tests: usize, route: Route) -> [f64; 2] {
    match (route, fields, tests) {
        (Route::Exact, "total", 1) => [1.0, 0.05],
        (Route::Exact, "total", _) => [0.7, 0.03],
        (Route::Exact, _, _) => [2.0, 0.1],
        _ => [3.0, 0.2],
    }
}

fn check(pulls: &[String]) -> Result<(), Failure> {
    let truth = Hill::from_values(TRUTH);
    println!(
        "| Pull | Points | Force, N | Residual RMS, N | largest, N | mean, % of force | Stress error RMS, MPa | 99%, MPa |"
    );
    println!("|---|---|---|---|---|---|---|---|");
    for pull in pulls {
        let test = Test::load(pull, Route::Exact)?;
        let problem = test.problem()?;
        let residuals = problem.evaluate(truth)?.residuals;
        let mut history = StressHistory::for_strain(problem.strain());
        FastModel::new(ELASTICITY, truth)?.stress_into(problem.strain(), &mut history)?;
        // In axes which turn with the specimen, like `ln U`; FE gives fixed axes.
        let ours = history.to_time_series(problem.strain());
        let fe = TimeSeries::from_folder(&data().join(format!("{pull}_exact/stress")))?;
        let mut errors = Vec::new();
        for (t, f) in test.deformation.time_steps.iter().enumerate() {
            for ((i, j), _) in f.c11.indexed_iter().filter(|(_, v)| v.is_finite()) {
                let gradient = [&f.c11, &f.c12, &f.c21, &f.c22].map(|c| c[[i, j]]);
                let r = Polar::new(gradient).ok_or("F is singular")?.rotation();
                let (a, b, c) = ours.time_steps[t].at_point(i, j);
                let turned = r * nalgebra::Matrix2::new(a, c, c, b) * r.transpose();
                let (a, b, c) = fe.time_steps[t].at_point(i, j);
                errors.extend([turned[(0, 0)] - a, turned[(1, 1)] - b, turned[(0, 1)] - c]);
            }
        }
        let rms = |v: &[f64]| (v.iter().map(|x| x * x).sum::<f64>() / v.len() as f64).sqrt();
        let stress_rms = rms(&errors);
        errors.iter_mut().for_each(|e| *e = e.abs());
        errors.sort_by(f64::total_cmp);
        println!(
            "| {pull} | {} x {} | {:.0} | {:.2} | {:.2} | {:+.3} | {stress_rms:.2} | {:.2} |",
            problem.strain().len(),
            test.force.len(),
            test.force.values.last().ok_or("no steps")?,
            rms(&residuals),
            residuals.iter().fold(0.0_f64, |m, r| m.max(r.abs())),
            100.0 * residuals.iter().sum::<f64>() / test.force.values.iter().sum::<f64>(),
            errors[errors.len() * 99 / 100],
        );
    }
    Ok(())
}

fn numbers(values: &[f64]) -> String {
    let text: Vec<_> = (values.iter().enumerate())
        .map(|(i, v)| format!("{v:.*}", if i == 2 { 4 } else { 2 }))
        .collect();
    text.join(", ")
}

fn fit(fields: &str, route: Route, groups: &[String]) -> Result<(), Failure> {
    let bounds = Bounds {
        lower: Hill::from_values(LOWER),
        upper: Hill::from_values(UPPER),
    };
    let options = LmOptions {
        max_evaluations: 500,
        ..Default::default()
    };
    let truth = Hill::from_values(TRUTH);
    println!("truth: {}", numbers(&TRUTH));
    println!(
        "| Pull | Y0, K, n, s22, s33, s12 | Largest stress error, % | r error | Stress at 0.002, 0/45/90, MPa | r, 0/45/90 | SSR, at the truth | Starts at the best, true, converged | Evaluations, median | Within limits |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|");
    let mut notes = Vec::new();
    for group in groups {
        let tests = (group.split('+').map(|pull| Test::load(pull, route)))
            .collect::<Result<Vec<_>, _>>()?;
        let mut problems = tests
            .iter()
            .map(Test::problem)
            .collect::<Result<Vec<_>, _>>()?;
        let mut with_fields = Vec::new();
        if fields == "total" {
            for (problem, test) in problems.drain(..).zip(&tests) {
                let settings = SensitivityOptions::default();
                let fields = SensitivityFields::for_model(&problem, &test.coords, settings)?;
                with_fields.push((problem, fields));
            }
        }
        let clock = Instant::now();
        let mut random = Random(3);
        let mut fits: Vec<(Hill, Fit<Hill>)> = Vec::new();
        for _ in 0..STARTS {
            let start = random.start();
            let fit = if with_fields.is_empty() {
                identify_tests(&problems, start, Some(&bounds), &options)?
            } else {
                let rule = UpdateRule::SELECTIVE;
                identify_tests_with_sensitivity(
                    &mut with_fields,
                    start,
                    Some(&bounds),
                    &options,
                    rule,
                )?
            };
            fits.push((start, fit));
        }
        let seconds = clock.elapsed().as_secs_f64();
        fits.sort_by(|(_, a), (_, b)| {
            (!a.converged, a.ssr)
                .partial_cmp(&(!b.converged, b.ssr))
                .expect("finite")
        });
        // With fields computed at the truth, or the uniform one.
        let mut at_truth = 0.0;
        for problem in &problems {
            at_truth += problem.evaluate(truth)?.ssr();
        }
        for (problem, fields) in &mut with_fields {
            problem.update_sensitivity_fields(fields, truth)?;
            at_truth += problem.evaluate(truth)?.ssr();
        }
        let limit = limits(fields, tests.len(), route);
        let best = fits[0].1.params;
        let same = |p: &Hill| {
            let pairs = p.values().into_iter().zip(best.values());
            pairs.into_iter().all(|(a, b)| (a / b - 1.0).abs() < 0.01)
        };
        let (mut at_best, mut true_ones, mut converged) = (0, 0, 0);
        for (start, fit) in &fits {
            let errors = largest_errors(fit.params)?;
            let within = errors[0] <= limit[0] && errors[1] <= limit[1];
            converged += usize::from(fit.converged);
            at_best += usize::from(fit.converged && same(&fit.params));
            true_ones += usize::from(fit.converged && within);
            if !(fit.converged && within) {
                notes.push(format!(
                    "- {group}: from {} to {}, SSR {:.3e}, converged {}, stress {:.2}%, r {:.3}, on bounds {:?}",
                    numbers(&start.values()),
                    numbers(&fit.params.values()),
                    fit.ssr,
                    fit.converged,
                    errors[0],
                    errors[1],
                    bounds.active(&fit.params)
                ));
            }
        }
        let [stress, r] = largest_errors(best)?;
        let material = Material::new(best)?;
        let mut evaluations: Vec<_> = (fits.iter())
            .map(|(_, f)| f.evaluations + f.field_updates)
            .collect();
        evaluations.sort_unstable();
        println!(
            "| {group} | {} | {stress:.3} | {r:.4} | {} | {} | {:.3e}, {at_truth:.3e} | {at_best}, {true_ones}, {converged} of {STARTS} | {} | {} |",
            numbers(&best.values()),
            [0.0, 45.0, 90.0]
                .map(|a| format!("{:.2}", material.tension(a, 0.002)))
                .join(", "),
            [0.0, 45.0, 90.0]
                .map(|a| format!("{:.3}", material.criterion.lankford(a)))
                .join(", "),
            fits[0].1.ssr,
            evaluations[STARTS / 2],
            if fits[0].1.converged && stress <= limit[0] && r <= limit[1] {
                "yes"
            } else {
                "NO"
            },
        );
        eprintln!("{group}: {seconds:.1} s for {STARTS} starts, one run");
    }
    let known = Material::new(truth)?;
    println!(
        "truth: stress {}, r {}",
        [0.0, 45.0, 90.0]
            .map(|a| format!("{:.2}", known.tension(a, 0.002)))
            .join(", "),
        [0.0, 45.0, 90.0]
            .map(|a| format!("{:.3}", known.criterion.lankford(a)))
            .join(", ")
    );
    println!(
        "\nStarts which are not at the truth:{}",
        if notes.is_empty() { " none" } else { "" }
    );
    notes.iter().for_each(|n| println!("{n}"));
    Ok(())
}

fn main() -> Result<(), Failure> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.first().map(String::as_str) {
        Some("check") if args.len() > 1 => check(&args[1..]),
        Some("check") => check(&PULLS.map(String::from)),
        Some("fit") => {
            let (mut fields, mut route, mut groups) = ("total", Route::Exact, Vec::new());
            for arg in &args[1..] {
                match arg.as_str() {
                    "total" => fields = "total",
                    "uniform" => fields = "uniform",
                    "exact" => route = Route::Exact,
                    "linear" => route = Route::Linear,
                    "quadratic" => route = Route::Quadratic,
                    group if group.split('+').all(|p| PULLS.contains(&p)) => {
                        groups.push(group.to_string());
                    }
                    other => return Err(format!("unknown argument {other}").into()),
                }
            }
            if groups.is_empty() {
                groups = GROUPS.map(String::from).to_vec();
            }
            fit(fields, route, &groups)
        }
        _ => Err("use check or fit; see the top of studies/anisotropy_fe/hill_fe.rs".into()),
    }
}
