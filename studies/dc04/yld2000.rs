//! Yld2000-2D and Hill48 on the measured deep-notched DC04 tests and on simulated ones, with
//! the same processing. Settings, groups and measures are those of the last part of
//! `studies/dc04/protocol.md`; `scripts/dic/dc04_displacements.py` makes the data.
//!
//! ```text
//! cargo run --release --example dc04_yld2000 -- fit SET MODEL FIELDS [GROUP...]
//! cargo run --release --example dc04_yld2000 -- trace SET MODEL FIELDS GROUP
//! cargo run --release --example dc04_yld2000 -- cycle SET yld|yldlaw GROUP PART
//! cargo run --release --example dc04_yld2000 -- weigh SET GROUP PARAMETERS...
//! cargo run --release --example dc04_yld2000 -- describe SET FILE
//! ```
//!
//! - SET is `real` (our stereo DIC, `data/dc04_dic`), `keep` (the same, bending as measured),
//!   `matchid` (MatchID displacements on the same grid, `data/dc04_matchid`, no W), or `sim1`
//!   to `sim3` (simulated stereo DIC of a Yld2000-2D material, `data/yld2000_dn/dic1` to `3`),
//!   also with `:keep`.
//! - MODEL is `hill`, `yld` or `yldlaw` (Yld2000-2D whose law is held at the dogbone curve at
//!   0 degrees). FIELDS is `total`, `half` (total SBVFs whose updates
//!   go half of the way) or `frozen`.
//! - GROUP is one of [`GROUPS`] or test names joined by `+`; a name with `!` has the rolling
//!   direction on the other side. For simulated sets it is pulls: `30+45+60`.
//! - `fit` writes `target/dc04_yld2000/SET-MODEL-FIELDS-GROUP.csv`: one line for each start,
//!   the best first: converged, same as the best, SSR, evaluations, parameters.
//! - `trace` prints the singular values of the Jacobian at the best end.
//! - `cycle` runs the updates of total SBVFs one by one, moving by PART of the way, to see why a
//!   fit does not converge. `DC04_START` gives another start, ten parameters with commas.
//! - `weigh` evaluates several Yld2000-2D sets, ten parameters with commas each, with the same
//!   virtual fields.
//! - `describe` reads lines `name,model,parameters...` and prints for each material the law,
//!   stress ratio and r at every 5 degrees, equibiaxial ratio and strain ratio, and the force
//!   of every test in SET at every load step, as JSON lines for `studies/dc04/report.py`.
//!
//! `DC04_THREADS` sets the number of threads, 4 by default.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use openvfm::constitutive::hill_plasticity::HillCoefficients;
use openvfm::constitutive::yld2000::Yld2000;
use openvfm::fast::{
    Bounds, Elasticity, FastError, Fit, HillParams, LmOptions, LudwikParams, Parameters, Problem,
    SensitivityFields, SensitivityOptions, UpdateRule, YieldStresses, Yld2000Params,
    Yld2000Rolling, identify_tests, identify_tests_with_sensitivity,
};
use openvfm::io::datasets::DisplacementTest;
use openvfm::strain::bending::Bending;
use openvfm::strain::local_fit::{FitOptions, LocalFit, fitted_fields};
use openvfm::strain::modes::Modes;
use openvfm::{Coords, Force, GradientSeries, VirtualGradient};

type Failure = Box<dyn std::error::Error>;
type Hill = HillParams<LudwikParams>;
type Yld = Yld2000Rolling<LudwikParams>;

const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: 200_000.0,
    poisson_ratio: 0.3,
};
const THICKNESS: f64 = 1.5;
const STARTS: usize = 8;
/// Flow curve of the dogbone tests along the rolling direction, equation 25 of the paper.
const LAW: LudwikParams = LudwikParams {
    y0: 164.0,
    k: 459.0,
    n: 0.43,
};

/// The measured tests, and on which side the rolling direction leans (`studies/dc04/lean.py`):
/// the material angle is this times 90 less the pull. The three tests of 25 June 2018 are
/// mirrored. DN-45-1 is not known.
const TESTS: [(&str, f64); 10] = [
    ("DN-30-1", 1.0),
    ("DN-30-2", 1.0),
    ("DN-30-3", -1.0),
    ("DN-45-1", 1.0),
    ("DN-45-2", 1.0),
    ("DN-45-3", 1.0),
    ("DN-45-4", -1.0),
    ("DN-60-1", 1.0),
    ("DN-60-2", 1.0),
    ("DN-60-3", -1.0),
];

/// Named groups of measured tests.
const GROUPS: [(&str, &str); 10] = [
    (
        "all",
        "DN-30-1+DN-30-2+DN-45-1+DN-45-3+DN-45-4+DN-60-1+DN-60-2",
    ),
    ("set1", "DN-30-2+DN-45-3+DN-60-2"),
    ("set2", "DN-30-1+DN-45-1+DN-60-1"),
    ("good", "DN-30-1+DN-45-3+DN-45-4+DN-60-1"),
    ("30+45", "DN-30-1+DN-30-2+DN-45-1+DN-45-3+DN-45-4"),
    ("30+60", "DN-30-1+DN-30-2+DN-60-1+DN-60-2"),
    ("45+60", "DN-45-1+DN-45-3+DN-45-4+DN-60-1+DN-60-2"),
    ("30", "DN-30-1+DN-30-2"),
    ("45", "DN-45-1+DN-45-3+DN-45-4"),
    ("60", "DN-60-1+DN-60-2"),
];

fn root() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
}

// ------------------------------------------------------------------------------ data

struct Set {
    folder: PathBuf,
    bending: Bending,
    measured: bool,
}

impl Set {
    fn parse(text: &str) -> Result<Self, Failure> {
        let (name, keep) = match text.strip_suffix(":keep") {
            Some(name) => (name, true),
            None => (text, text == "keep" || text == "matchid"),
        };
        let folder = match name {
            "real" | "keep" => "data/dc04_dic".to_string(),
            "matchid" => "data/dc04_matchid".to_string(),
            sim if sim.starts_with("sim") => format!("data/yld2000_dn/dic{}", &sim[3..]),
            other => return Err(format!("unknown set {other}").into()),
        };
        Ok(Self {
            folder: root().join(folder),
            bending: if keep {
                Bending::Keep
            } else {
                Bending::default()
            },
            measured: !name.starts_with("sim"),
        })
    }

    /// Every test which has data, for predictions.
    fn names(&self) -> Vec<String> {
        let all: Vec<&str> = if self.measured {
            TESTS.iter().map(|(name, _)| *name).collect()
        } else {
            vec!["30", "45", "60"]
        };
        let there = |name: &&str| self.folder.join(name).join("Ux").exists();
        all.into_iter().filter(there).map(String::from).collect()
    }
}

struct Test {
    coords: Coords,
    force: Force,
    deformation: GradientSeries,
    /// Degrees from x to the rolling direction; y points down the image.
    angle: f64,
}

impl Test {
    fn load(set: &Set, name: &str) -> Result<Self, Failure> {
        let (name, mirrored) = match name.strip_suffix('!') {
            Some(name) => (name, true),
            None => (name, false),
        };
        let (pull, side): (f64, f64) = if set.measured {
            let known = TESTS.iter().find(|(test, _)| *test == name);
            let (_, side) = known.ok_or_else(|| format!("no test {name}"))?;
            (name[3..5].parse()?, *side)
        } else {
            (name.parse()?, 1.0)
        };
        let DisplacementTest { measured, force } =
            DisplacementTest::from_folder(&set.folder.join(name))?;
        let options = FitOptions {
            fit: LocalFit::linear(2.65),
            modes: Modes::All,
            trim: None,
            bending: set.bending,
        };
        let (fields, _) = fitted_fields(&measured, THICKNESS, &options)?;
        let side = if mirrored { -side } else { side };
        Ok(Self {
            coords: fields.coords,
            force,
            deformation: fields.deformation,
            angle: side * (90.0 - pull),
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

    /// The nine frozen fields of `studies/dc04/dc04.rs`: sensitivity fields of the isotropic
    /// material, scaled as usual, computed once.
    fn frozen_fields(&self) -> Result<Vec<VirtualGradient>, FastError> {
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
}

// ------------------------------------------------------------------------- materials

enum Criterion {
    Hill(HillCoefficients),
    Yld(Yld2000),
}

struct Material {
    law: LudwikParams,
    criterion: Criterion,
}

impl Material {
    fn ratio(&self, angle: f64) -> f64 {
        match &self.criterion {
            Criterion::Hill(c) => c.yield_stress_ratio(angle),
            Criterion::Yld(c) => c.yield_stress_ratio(angle),
        }
    }

    fn lankford(&self, angle: f64) -> f64 {
        match &self.criterion {
            Criterion::Hill(c) => c.lankford(angle),
            Criterion::Yld(c) => c.lankford(angle),
        }
    }

    fn biaxial(&self) -> (f64, f64) {
        match &self.criterion {
            Criterion::Hill(c) => c.biaxial(),
            Criterion::Yld(c) => c.biaxial(),
        }
    }

    /// Curves in tension agree within 0.1% and r within 0.01 at every 5 degrees.
    fn same_as(&self, other: &Self) -> bool {
        (0..=18).map(|i| 5.0 * f64::from(i)).all(|angle| {
            let curve = |m: &Self, e: f64| {
                let ratio = m.ratio(angle);
                ratio * (m.law.y0 + m.law.k * (e * ratio).powf(m.law.n))
            };
            [0.002, 0.03, 0.1]
                .iter()
                .all(|e| (curve(self, *e) / curve(other, *e) - 1.0).abs() < 1e-3)
                && (self.lankford(angle) - other.lankford(angle)).abs() < 0.01
        })
    }
}

trait Model: Parameters {
    fn describe(&self) -> Result<Material, Failure>;
}

impl Model for Hill {
    fn describe(&self) -> Result<Material, Failure> {
        let criterion = HillCoefficients::new(self.hardening.y0, self.yield_stresses)?;
        Ok(Material {
            law: self.hardening,
            criterion: Criterion::Hill(criterion),
        })
    }
}

impl Model for Yld2000Params<LudwikParams> {
    fn describe(&self) -> Result<Material, Failure> {
        Ok(Material {
            law: self.hardening,
            criterion: Criterion::Yld(self.criterion()?),
        })
    }
}

impl Model for Yld {
    fn describe(&self) -> Result<Material, Failure> {
        self.full().describe()
    }
}

/// As in `dc04` and `yld2000_fe`.
struct Random(u64);

impl Random {
    fn uniform(&mut self) -> f64 {
        self.0 = (self.0.wrapping_mul(6_364_136_223_846_793_005))
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }

    fn hill(&mut self, bounds: &Bounds<Hill>) -> Hill {
        let (lower, upper) = (bounds.lower.values(), bounds.upper.values());
        loop {
            let params = Hill::from_values(std::array::from_fn(|i| {
                lower[i] * (upper[i] / lower[i]).powf(self.uniform())
            }));
            if params.is_admissible() {
                return params;
            }
        }
    }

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

fn hill_bounds() -> Bounds<Hill> {
    Bounds {
        lower: Hill::from_values([80.0, 100.0, 0.1, 80.0, 80.0, 45.0]),
        upper: Hill::from_values([300.0, 1500.0, 0.9, 300.0, 300.0, 180.0]),
    }
}

fn yld_bounds(law_is_held: bool) -> Bounds<Yld> {
    let all = |hardening: LudwikParams, alpha| Yld {
        hardening,
        others: [alpha; 7],
    };
    let law = |y0, k, n| LudwikParams { y0, k, n };
    let (low, high) = if law_is_held {
        (LAW, LAW)
    } else {
        (law(50.0, 100.0, 0.1), law(500.0, 1500.0, 1.0))
    };
    // Another lower limit than that of the protocol, to see what lies beyond it.
    let lowest = std::env::var("DC04_LOWEST").map_or(0.3, |v| v.parse().unwrap_or(0.3));
    Bounds {
        lower: all(low, lowest),
        upper: all(high, 3.0),
    }
}

// ------------------------------------------------------------------------------ fits

/// Total SBVFs whose updates go half of the way: the fields are computed at `p`, the fit runs
/// to its minimum `q` with the fields held, and `p` moves to the middle. Where the usual
/// updates converge, they end at the same point, since there `q = p`; on the real tests they
/// end in a cycle of two points, one on each side of it.
fn identify_halfway<M: Model>(
    tests: &mut [(Problem, SensitivityFields<M>)],
    start: M,
    bounds: &Bounds<M>,
) -> Result<Fit<M>, FastError> {
    let options = LmOptions {
        max_evaluations: 200,
        ..Default::default()
    };
    let (mut at, mut evaluations) = (start, 0);
    let mut last = None;
    for round in 0..60 {
        for (problem, fields) in tests.iter_mut() {
            problem.update_sensitivity_fields(fields, at)?;
        }
        let problems: Vec<&Problem> = tests.iter().map(|(problem, _)| problem).collect();
        let mut fit = identify_tests(&problems, at, Some(bounds), &options)?;
        let mut next = at.values();
        let mut step = 0.0_f64;
        for (x, q) in next.as_mut().iter_mut().zip(fit.params.values().as_ref()) {
            step = step.max((q / *x - 1.0).abs());
            *x += 0.5 * (q - *x);
        }
        evaluations += fit.evaluations;
        fit.evaluations = evaluations;
        fit.field_updates = round;
        fit.converged = step < 1e-4;
        if fit.converged {
            return Ok(fit);
        }
        last = Some(fit);
        at = M::from_values(next);
    }
    Ok(last.expect("there are rounds"))
}

/// The fits of all starts, the best first: converged ones before the others, by SSR.
fn identify<M: Model>(
    tests: &[Test],
    kind: &str,
    bounds: &Bounds<M>,
    starts: &[M],
) -> Result<Vec<Fit<M>>, Failure> {
    let options = LmOptions {
        max_evaluations: 500,
        ..Default::default()
    };
    let frozen = kind == "frozen";
    let (mut problems, mut with_fields) = (Vec::new(), Vec::new());
    for test in tests {
        let mut problem = test.problem()?;
        if frozen {
            problem.set_virtual_fields(&test.frozen_fields()?)?;
            problems.push(problem);
        } else {
            let settings = SensitivityOptions::default();
            let fields = SensitivityFields::for_model(&problem, &test.coords, settings)?;
            with_fields.push((problem, fields));
        }
    }
    let mut fits = Vec::new();
    for &start in starts {
        let fit = if frozen {
            identify_tests(&problems, start, Some(bounds), &options)
        } else if kind == "half" {
            identify_halfway(&mut with_fields, start, bounds)
        } else {
            let rule = UpdateRule::SELECTIVE;
            identify_tests_with_sensitivity(&mut with_fields, start, Some(bounds), &options, rule)
        };
        match fit {
            Ok(fit) => fits.push(fit),
            Err(error) => eprintln!("a start failed: {error}"),
        }
    }
    fits.sort_by(|a, b| {
        (!a.converged, a.ssr)
            .partial_cmp(&(!b.converged, b.ssr))
            .expect("finite")
    });
    if fits.is_empty() {
        return Err("every start failed".into());
    }
    Ok(fits)
}

fn members(set: &Set, group: &str) -> Vec<String> {
    let named = GROUPS
        .iter()
        .find(|(name, _)| set.measured && *name == group);
    let text = named.map_or(group, |(_, members)| members);
    text.split('+').map(String::from).collect()
}

fn fit<M: Model>(
    (set_name, model, fields): (&str, &str, &str),
    groups: &[String],
    bounds: &Bounds<M>,
    starts: &[M],
) -> Result<(), Failure> {
    let set = Set::parse(set_name)?;
    let folder = root().join("target/dc04_yld2000");
    std::fs::create_dir_all(&folder)?;
    for group in groups {
        let tests = (members(&set, group).iter())
            .map(|name| Test::load(&set, name))
            .collect::<Result<Vec<_>, _>>()?;
        let clock = std::time::Instant::now();
        let fits = identify(&tests, fields, bounds, starts)?;
        let best = fits[0].params.describe()?;
        let mut text = String::from("converged,same,ssr,evaluations,parameters\n");
        let (mut converged, mut same) = (0, 0);
        for fit in &fits {
            let equal = fit.converged && fit.params.describe()?.same_as(&best);
            converged += usize::from(fit.converged);
            same += usize::from(equal);
            let values: Vec<_> = (fit.params.values().as_ref().iter())
                .map(f64::to_string)
                .collect();
            writeln!(
                text,
                "{},{},{},{},{}",
                u8::from(fit.converged),
                u8::from(equal),
                fit.ssr,
                fit.evaluations + fit.field_updates,
                values.join(",")
            )?;
        }
        let name = set_name.replace(':', "_");
        std::fs::write(
            folder.join(format!("{name}-{model}-{fields}-{group}.csv")),
            text,
        )?;
        let list = |f: &dyn Fn(f64) -> f64| [0.0, 45.0, 90.0].map(f);
        let stress = list(&|a| {
            let ratio = best.ratio(a);
            ratio * (best.law.y0 + best.law.k * (0.002_f64 * ratio).powf(best.law.n))
        });
        println!(
            "{set_name} {model} {fields} {group}: stress {stress:.1?}, r {:.2?}, biaxial {:.3?}, SSR {:.3e}, \
             {converged} of {STARTS} converged, {same} the same, on bounds {:?}, {:.0} s",
            list(&|a| best.lankford(a)),
            best.biaxial(),
            fits[0].ssr,
            bounds.active(&fits[0].params),
            clock.elapsed().as_secs_f64()
        );
    }
    Ok(())
}

/// The updates of total SBVFs one by one: the fields are computed at `p`, the fit runs to its
/// minimum `q` with the fields held, and the fields are computed again at `p + part (q - p)`.
/// If the minima wander although each inner fit converges, the updates are the cause.
fn cycle<M: Model>(
    set_name: &str,
    group: &str,
    part: f64,
    bounds: &Bounds<M>,
    start: M,
) -> Result<(), Failure> {
    let set = Set::parse(set_name)?;
    let options = LmOptions {
        max_evaluations: 200,
        ..Default::default()
    };
    let mut tests = Vec::new();
    for name in members(&set, group) {
        let test = Test::load(&set, &name)?;
        let problem = test.problem()?;
        let settings = SensitivityOptions::default();
        let fields = SensitivityFields::<M>::for_model(&problem, &test.coords, settings)?;
        tests.push((problem, fields));
    }
    let mut at = start;
    for round in 0..40 {
        for (problem, fields) in &mut tests {
            problem.update_sensitivity_fields(fields, at)?;
        }
        let (problems, fields): (Vec<_>, Vec<_>) = tests.into_iter().unzip();
        let fit = identify_tests(&problems, at, Some(bounds), &options)?;
        tests = problems.into_iter().zip(fields).collect();
        let m = fit.params.describe()?;
        let axes = [0.0, 45.0, 90.0];
        let (a, b) = (at.values(), fit.params.values());
        let step = (a.as_ref().iter().zip(b.as_ref()))
            .map(|(a, b)| (b - a).abs() / a.abs().max(0.1))
            .fold(0.0, f64::max);
        println!(
            "{round}: SSR {:.4e}, {} evaluations, converged {}, largest step {step:.1e}, stress {:.1?}, r {:.2?}, biaxial {:.3}, on bounds {:?}",
            fit.ssr,
            fit.evaluations,
            fit.converged,
            axes.map(|a| {
                let ratio = m.ratio(a);
                ratio * (m.law.y0 + m.law.k * (0.002 * ratio).powf(m.law.n))
            }),
            axes.map(|a| m.lankford(a)),
            m.biaxial().0,
            bounds.active(&fit.params)
        );
        if step < 1e-4 || round == 39 {
            let text: Vec<String> = b.as_ref().iter().map(f64::to_string).collect();
            println!("parameters: {}", text.join(","));
            break;
        }
        let mut next = a;
        for (x, b) in next.as_mut().iter_mut().zip(b.as_ref()) {
            *x += part * (b - *x);
        }
        at = M::from_values(next);
    }
    Ok(())
}

/// Several Yld2000-2D sets on the same tests with the same virtual fields: the SBVFs of each
/// set in turn, and the frozen ones. Sums of squares of two solutions which each have their own
/// fields cannot be compared.
fn weigh(set_name: &str, group: &str, sets: &[Yld]) -> Result<(), Failure> {
    let set = Set::parse(set_name)?;
    let mut sums = vec![vec![0.0; sets.len()]; sets.len() + 1];
    for name in members(&set, group) {
        let test = Test::load(&set, &name)?;
        let mut problem = test.problem()?;
        let settings = SensitivityOptions::default();
        let mut fields = SensitivityFields::for_model(&problem, &test.coords, settings)?;
        for (at, row) in sums.iter_mut().enumerate() {
            match sets.get(at) {
                Some(&p) => problem.update_sensitivity_fields(&mut fields, p)?,
                None => problem.set_virtual_fields(&test.frozen_fields()?)?,
            }
            for (sum, &p) in row.iter_mut().zip(sets) {
                let residuals = problem.evaluate(p)?.residuals;
                *sum += residuals.iter().map(|r| r * r).sum::<f64>();
            }
        }
    }
    for (at, row) in sums.iter().enumerate() {
        let fields = match at < sets.len() {
            true => format!("SBVFs of set {}", at + 1),
            false => "frozen SBVFs".to_owned(),
        };
        println!(
            "{set_name} {group}, {fields}: SSR of each set {}",
            row.iter()
                .map(|v| format!("{v:.4e}"))
                .collect::<Vec<_>>()
                .join(", ")
        );
    }
    Ok(())
}

/// Singular values of the scaled Jacobian at a stored end, and what the weakest direction
/// changes.
fn trace<M: Model>(
    (set_name, model, fields): (&str, &str, &str),
    group: &str,
    start: M,
) -> Result<(), Failure> {
    let set = Set::parse(set_name)?;
    let file = root().join(format!(
        "target/dc04_yld2000/{}-{model}-{fields}-{group}.csv",
        set_name.replace(':', "_")
    ));
    let text = std::fs::read_to_string(file)?;
    let line = text.lines().nth(1).ok_or("no fit")?;
    let values: Vec<f64> = (line.split(',').skip(4))
        .map(str::parse)
        .collect::<Result<_, _>>()?;
    let mut fixed = start.values();
    fixed.as_mut().copy_from_slice(&values);
    let params = M::from_values(fixed);
    let mut rows = Vec::new();
    for name in members(&set, group) {
        let test = Test::load(&set, &name)?;
        let mut problem = test.problem()?;
        if fields == "frozen" {
            problem.set_virtual_fields(&test.frozen_fields()?)?;
        } else {
            let settings = SensitivityOptions::default();
            let mut fields = SensitivityFields::for_model(&problem, &test.coords, settings)?;
            problem.update_sensitivity_fields(&mut fields, params)?;
        }
        for row in problem.evaluate(params)?.jacobian {
            // Relative changes of the parameters.
            rows.extend(row.as_ref().iter().zip(&values).map(|(d, v)| d * v));
        }
    }
    let columns = values.len();
    let matrix = nalgebra::DMatrix::from_row_slice(rows.len() / columns, columns, &rows);
    let svd = matrix.svd(false, true);
    println!(
        "{set_name} {model} {fields} {group}: singular values {:.3e}",
        svd.singular_values.transpose()
    );
    let v = svd.v_t.ok_or("no vectors")?;
    for weak in columns - 2..columns {
        let row: Vec<_> = (M::NAMES.iter().zip(v.row(weak).iter()))
            .map(|(name, x)| format!("{name} {x:+.2}"))
            .collect();
        println!("  direction {weak}: {}", row.join(", "));
    }
    Ok(())
}

// ------------------------------------------------------------------------- description

fn describe(set_name: &str, file: &Path) -> Result<(), Failure> {
    let set = Set::parse(set_name)?;
    let mut problems = Vec::new();
    for name in set.names() {
        let test = Test::load(&set, &name)?;
        problems.push((name, test.problem()?, test.force.values.clone()));
    }
    for line in std::fs::read_to_string(file)?.lines() {
        let mut parts = line.split(',');
        let (name, model) = (parts.next().unwrap_or(""), parts.next().unwrap_or(""));
        let values: Vec<f64> = parts.map(str::parse).collect::<Result<_, _>>()?;
        let wrong = |_| "wrong number of parameters";
        let mut out = String::new();
        let forces = |evaluate: &dyn Fn(&Problem) -> Result<Vec<f64>, FastError>| {
            let mut text = Vec::new();
            for (test, problem, force) in &problems {
                let residuals = evaluate(problem)?;
                let found: Vec<_> = (residuals.iter().zip(force))
                    .map(|(r, f)| format!("{:.2}", r + f))
                    .collect();
                text.push(format!("\"{test}\": [{}]", found.join(", ")));
            }
            Ok::<_, FastError>(text.join(", "))
        };
        let (material, found) = match model {
            "hill" => {
                let p = Hill::from_values(values.as_slice().try_into().map_err(wrong)?);
                (p.describe()?, forces(&|q| Ok(q.evaluate(p)?.residuals))?)
            }
            "yld" => {
                let p = Yld::from_values(values.as_slice().try_into().map_err(wrong)?);
                (p.describe()?, forces(&|q| Ok(q.evaluate(p)?.residuals))?)
            }
            "yldfull" => {
                let p = Yld2000Params::<LudwikParams>::from_values(
                    values.as_slice().try_into().map_err(wrong)?,
                );
                (p.describe()?, forces(&|q| Ok(q.evaluate(p)?.residuals))?)
            }
            other => return Err(format!("unknown model {other}").into()),
        };
        let angles = (0..=18).map(|i| 5.0 * f64::from(i));
        let list = |f: &dyn Fn(f64) -> f64| {
            let text: Vec<_> = angles.clone().map(|a| format!("{:.6}", f(a))).collect();
            text.join(", ")
        };
        let (biaxial, strain_ratio) = material.biaxial();
        let LudwikParams { y0, k, n } = material.law;
        write!(
            out,
            "{{\"name\": \"{name}\", \"model\": \"{model}\", \"law\": [{y0}, {k}, {n}], \"ratio\": [{}], \"r\": [{}], \
             \"biaxial\": {biaxial}, \"rb\": {strain_ratio}, \"force\": {{{found}}}}}",
            list(&|a| material.ratio(a)),
            list(&|a| material.lankford(a)),
        )?;
        println!("{out}");
    }
    Ok(())
}

fn main() -> Result<(), Failure> {
    let threads = std::env::var("DC04_THREADS").map_or(Ok(4), |t| t.parse())?;
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()?;
    let args: Vec<String> = std::env::args().skip(1).collect();
    let words: Vec<&str> = args.iter().map(String::as_str).collect();
    let mut random = Random(3);
    match words.as_slice() {
        [
            "fit",
            set,
            "hill",
            fields @ ("total" | "half" | "frozen"),
            ..,
        ] => {
            let bounds = hill_bounds();
            let starts: Vec<_> = (0..STARTS).map(|_| random.hill(&bounds)).collect();
            fit((set, "hill", fields), &args[4..], &bounds, &starts)
        }
        [
            "fit",
            set,
            model @ ("yld" | "yldlaw"),
            fields @ ("total" | "half" | "frozen"),
            ..,
        ] => {
            let held = *model == "yldlaw";
            let mut starts: Vec<_> = (0..STARTS).map(|_| random.yld()).collect();
            if held {
                starts.iter_mut().for_each(|s| s.hardening = LAW);
            }
            fit((set, model, fields), &args[4..], &yld_bounds(held), &starts)
        }
        ["trace", set, "hill", fields, group] => {
            trace((set, "hill", fields), group, hill_bounds().lower)
        }
        ["trace", set, model, fields, group] => {
            trace((set, model, fields), group, yld_bounds(false).lower)
        }
        ["cycle", set, model, group, part] => {
            let start = (0..STARTS).map(|_| random.yld()).nth(1).ok_or("no start")?;
            let mut start = Yld {
                hardening: LAW,
                ..start
            };
            // Another start: the ten parameters with commas between them.
            if let Ok(text) = std::env::var("DC04_START") {
                let values: Vec<f64> = text
                    .split(',')
                    .map(|v| v.trim().parse())
                    .collect::<Result<_, _>>()?;
                start = Yld::from_values(values.as_slice().try_into()?);
            }
            cycle(
                set,
                group,
                part.parse()?,
                &yld_bounds(*model == "yldlaw"),
                start,
            )
        }
        ["weigh", set, group, sets @ ..] if !sets.is_empty() => {
            let mut known = Vec::new();
            for text in sets {
                let values: Vec<f64> = text
                    .split(',')
                    .map(|v| v.trim().parse())
                    .collect::<Result<_, _>>()?;
                known.push(Yld::from_values(values.as_slice().try_into()?));
            }
            weigh(set, group, &known)
        }
        ["describe", set, file] => describe(set, Path::new(file)),
        _ => Err("see the head of studies/dc04/yld2000.rs".into()),
    }
}
