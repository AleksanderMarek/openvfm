//! Yld2000-2D and Hill48 on the measured deep-notched DC04 tests and on simulated ones, with
//! the same processing. Settings, groups and measures are those of the last part of
//! `studies/dc04/protocol.md`; `scripts/dic/dc04_displacements.py` makes the data.
//!
//! ```text
//! cargo run --release --example dc04_yld2000 -- fit SET MODEL FIELDS [GROUP...]
//! cargo run --release --example dc04_yld2000 -- trace SET MODEL FIELDS GROUP
//! cargo run --release --example dc04_yld2000 -- cycle SET yld|yldlaw GROUP PART
//! cargo run --release --example dc04_yld2000 -- weigh SET GROUP PARAMETERS...
//! cargo run --release --example dc04_yld2000 -- fields SET TEST PARAMETERS FILE
//! cargo run --release --example dc04_yld2000 -- describe SET FILE
//! cargo run --release --example dc04_yld2000 -- curve SET GROUP r45|biaxial OTHER VALUES...
//! ```
//!
//! - SET is `real` (our stereo DIC, `data/dc04_dic`), `keep` (the same, bending as measured),
//!   `matchid` (MatchID displacements on the same grid, `data/dc04_matchid`, no W), `paper` (the
//!   author's strain of 2018, `paper_inputs.py`), `dc04_like/VARIANT` (`like_paper.py`), or `sim1`
//!   to `sim3` (simulated stereo DIC of a Yld2000-2D material, `data/yld2000_dn/dic1` to `3`),
//!   also with `:keep`; or `dc04_hardening/FOLDER` (`hardening.py`).
//! - MODEL is `hill`, `yld` or `yldlaw` (Yld2000-2D whose law is held at the dogbone curve at
//!   0 degrees). FIELDS is `total`, `half` (total SBVFs whose updates
//!   go half of the way) or `frozen`.
//! - GROUP is one of [`GROUPS`] or test names joined by `+`; a name with `!` has the rolling
//!   direction on the other side. For simulated sets it is pulls: `30+45+60`; a folder may
//!   have more in its name, `45-perforated-cross`.
//! - A test folder with `first.csv` (`trim.py`) counts only from that load step on, `half` only.
//! - `DC04_SIGMA` changes the width of the strain fit, 2.65 points.
//! - `fit` writes `target/dc04_yld2000/SET-MODEL-FIELDS-GROUP.csv`: one line for each start,
//!   the best first: converged, same as the best, SSR, evaluations, parameters.
//! - `trace` prints the singular values of the Jacobian at the best end.
//! - `cycle` runs the updates of total SBVFs one by one, moving by PART of the way, to see why a
//!   fit does not converge. `DC04_START` gives another start, ten parameters with commas.
//! - `weigh` evaluates several Yld2000-2D sets, ten parameters with commas each, with the same
//!   virtual fields.
//! - `fields` writes the scaled SBVFs of one test for ten parameters, for `weights.py`.
//! - `describe` reads lines `name,model,parameters...` and prints for each material the law,
//!   stress ratio and r at every 5 degrees, equibiaxial ratio and strain ratio, and the force
//!   of every test in SET at every load step, as JSON lines for `studies/dc04/report.py`.
//! - `curve` writes the lowest cost for each of VALUES, with frozen SBVFs, for `curve.py`.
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
use openvfm::io::datasets::{DisplacementTest, coords_and_force, deformation_from_folder};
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
            "paper" => "data/dc04_paper".to_string(),
            sim if sim.starts_with("sim") => format!("data/yld2000_dn/dic{}", &sim[3..]),
            // Made by `hardening.py`: a surface which changes with plastic work.
            other if other.starts_with("dc04_hardening") => format!("data/{other}"),
            // Made by `like_paper.py`.
            other if other.starts_with("dc04_like") => format!("data/{other}"),
            other => return Err(format!("unknown set {other}").into()),
        };
        Ok(Self {
            folder: root().join(folder),
            bending: if keep {
                Bending::Keep
            } else {
                Bending::default()
            },
            measured: !["sim", "dc04_like_sim", "dc04_hardening"]
                .iter()
                .any(|simulated| name.starts_with(simulated)),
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
    /// First load step which counts in the cost, from `first.csv` of `trim.py`.
    first: Option<usize>,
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
            (name.split('-').next().unwrap_or(name).parse()?, 1.0)
        };
        let folder = set.folder.join(name);
        let first = match std::fs::read_to_string(folder.join("first.csv")) {
            Ok(text) => Some(text.trim().parse()?),
            Err(_) => None,
        };
        // Deformation gradients of 2018, in their own axes and with their angles, all positive.
        if folder.join("F").is_dir() {
            let (coords, force) = coords_and_force(&folder)?;
            return Ok(Self {
                deformation: deformation_from_folder(&folder, &coords, &force)?,
                coords,
                force,
                angle: if mirrored { pull - 90.0 } else { 90.0 - pull },
                first,
            });
        }
        let DisplacementTest { measured, force } = DisplacementTest::from_folder(&folder)?;
        let sigma = std::env::var("DC04_SIGMA").map_or(Ok(2.65), |text| text.parse())?;
        let options = FitOptions {
            fit: LocalFit::linear(sigma),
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
            first,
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

/// The bulge test as in the paper: stress over that along the rolling direction at 10 MPa of
/// plastic work (Table 4), and the measured strain ratio.
const BULGE: [f64; 2] = [1.130, 0.77];

/// Yld2000-2D which passes through the bulge test exactly: `alpha 3` and `alpha 6` follow from
/// [`BULGE`], `alpha 1` from the curve along the rolling direction. Of all pairs these two are
/// the best determined by it.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Bulged {
    hardening: LudwikParams,
    /// `alpha` 2, 4, 5, 7, 8
    free: [f64; 5],
}

/// Places of the free and of the solved ones in `Yld::others`.
const FREE: [usize; 5] = [0, 2, 3, 5, 6];
const SOLVED: [usize; 2] = [1, 4];

fn bulge_of(others: [f64; 7]) -> Option<[f64; 2]> {
    let hardening = LAW;
    let (stress, strain) = (Yld { hardening, others }.full().criterion().ok()?).biaxial();
    Some([stress, strain])
}

/// Derivatives of [`bulge_of`] with respect to the value at each of `places`.
fn bulge_slopes<const N: usize>(others: [f64; 7], places: [usize; N]) -> Option<[[f64; 2]; N]> {
    let mut out = [[0.0; 2]; N];
    for (slope, place) in out.iter_mut().zip(places) {
        let at = |h: f64| {
            let mut moved = others;
            moved[place] += h;
            bulge_of(moved)
        };
        let (low, high) = (at(-1e-5)?, at(1e-5)?);
        *slope = [0, 1].map(|i| (high[i] - low[i]) / 2e-5);
    }
    Some(out)
}

/// `x` with `x[0] a + x[1] b = c`.
fn solve_two([a, b]: [[f64; 2]; 2], c: [f64; 2]) -> [f64; 2] {
    let d = a[0] * b[1] - a[1] * b[0];
    [
        (c[0] * b[1] - c[1] * b[0]) / d,
        (a[0] * c[1] - a[1] * c[0]) / d,
    ]
}

impl Bulged {
    /// Newton steps from the set of the dogbone and bulge tests.
    fn solve(&self) -> Option<Yld> {
        let mut others = [0.0; 7];
        for (place, value) in FREE.into_iter().zip(self.free) {
            others[place] = value;
        }
        // Where alpha 4 is another one, alpha 3 starts at the same distance from it.
        others[SOLVED[0]] = others[2] - 0.125;
        others[SOLVED[1]] = 4.0 * others[3] - 2.812;
        for _ in 0..50 {
            let found = bulge_of(others)?;
            let miss = [0, 1].map(|i| BULGE[i] - found[i]);
            if miss.iter().all(|m| m.abs() < 1e-10) {
                let hardening = self.hardening;
                return Some(Yld { hardening, others });
            }
            let step = solve_two(bulge_slopes(others, SOLVED)?, miss);
            let largest = step[0].abs().max(step[1].abs());
            for (place, step) in SOLVED.into_iter().zip(step) {
                others[place] += step * (0.1 / largest).min(1.0);
            }
        }
        None
    }

    /// NaN where the bulge test cannot be reached, which the solver rejects.
    fn whole(&self) -> Yld {
        self.solve().unwrap_or(Yld {
            hardening: self.hardening,
            others: [f64::NAN; 7],
        })
    }
}

impl Parameters for Bulged {
    type Values = [f64; 8];
    type Material = <Yld as Parameters>::Material;

    const NAMES: &'static [&'static str] = &["Y0", "K", "n", "a2", "a4", "a5", "a7", "a8"];
    const KERNEL_DERIVATIVES: usize = <Yld as Parameters>::KERNEL_DERIVATIVES;

    fn values(&self) -> [f64; 8] {
        let LudwikParams { y0, k, n } = self.hardening;
        let [a2, a4, a5, a7, a8] = self.free;
        [y0, k, n, a2, a4, a5, a7, a8]
    }

    fn from_values([y0, k, n, free @ ..]: [f64; 8]) -> Self {
        let hardening = LudwikParams { y0, k, n };
        Self { hardening, free }
    }

    fn material(&self, elasticity: Elasticity) -> Result<Self::Material, FastError> {
        self.solve()
            .ok_or(FastError::InvalidAlphas)?
            .material(elasticity)
    }

    fn chain(&self, _derivatives: &mut [f64; 8]) {}

    /// Along the condition that the bulge test is met.
    fn reduce(&self, kernel: &[f64]) -> [f64; 8] {
        let whole = self.whole();
        let all = whole.reduce(kernel);
        let slopes = (bulge_slopes(whole.others, SOLVED)).zip(bulge_slopes(whole.others, FREE));
        let Some((solved, free)) = slopes else {
            return [f64::NAN; 8];
        };
        let mut out = [0.0; 8];
        out[..3].copy_from_slice(&all[..3]);
        for (i, (place, slope)) in FREE.into_iter().zip(free).enumerate() {
            let follows = solve_two(solved, slope.map(|s| -s));
            out[3 + i] =
                all[3 + place] + follows[0] * all[3 + SOLVED[0]] + follows[1] * all[3 + SOLVED[1]];
        }
        out
    }

    fn may_vanish(index: usize) -> bool {
        index < 3 && <Yld as Parameters>::may_vanish(index)
    }
}

impl Model for Bulged {
    fn describe(&self) -> Result<Material, Failure> {
        self.solve().ok_or("the bulge test is not met")?.describe()
    }
}

/// Derivatives of the residuals against differences, for a parameter set of the paper.
fn check_bulged(set_name: &str, group: &str) -> Result<(), Failure> {
    let set = Set::parse(set_name)?;
    let at = Bulged {
        hardening: LAW,
        free: [0.982, 0.902, 0.920, 0.977, 0.968],
    };
    println!(
        "paper: a3 0.752, a6 0.900; solved: {:.4?}",
        at.whole().others
    );
    let test = Test::load(&set, &members(&set, group)[0])?;
    let mut problem = test.problem()?;
    problem.set_virtual_fields(&test.frozen_fields()?)?;
    let exact = problem.evaluate(at)?.jacobian;
    for i in 0..8 {
        let moved = |h: f64| {
            let mut values = at.values();
            values[i] *= 1.0 + h;
            problem.evaluate(Bulged::from_values(values))
        };
        let (low, high) = (moved(-1e-5)?.residuals, moved(1e-5)?.residuals);
        let (mut off, mut size) = (0.0_f64, 0.0_f64);
        for ((l, h), row) in low.iter().zip(&high).zip(&exact) {
            let slope = (h - l) / (2e-5 * at.values()[i]);
            off += (slope - row[i]).powi(2);
            size += slope.powi(2);
        }
        println!(
            "{}: relative error {:.1e}",
            Bulged::NAMES[i],
            (off / size).sqrt()
        );
    }
    Ok(())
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

/// Take the load steps before `test.first` out of the cost: their virtual fields become zero.
/// The stress is still integrated from the first load step.
fn leave_out_early<M: Model>(
    problem: &mut Problem,
    fields: &SensitivityFields<M>,
    test: &Test,
) -> Result<(), FastError> {
    let Some(first) = test.first else {
        return Ok(());
    };
    let count = M::NAMES.len();
    let left: Vec<_> = (0..count)
        .map(|i| {
            let mut field = fields.to_gradient(i, &test.coords);
            let steps = field.gradient.time_steps.iter_mut();
            for (t, (step, u)) in steps.zip(&mut field.displacement).enumerate() {
                let scale = if t < first { 0.0 } else { fields.scale(i) };
                *u *= scale;
                for grid in [&mut step.c11, &mut step.c12, &mut step.c21, &mut step.c22] {
                    grid.mapv_inplace(|g| g * scale);
                }
            }
            field
        })
        .collect();
    problem.set_virtual_fields(&left)
}

/// Total SBVFs whose updates go half of the way: the fields are computed at `p`, the fit runs
/// to its minimum `q` with the fields held, and `p` moves to the middle. Where the usual
/// updates converge, they end at the same point, since there `q = p`; on the real tests they
/// end in a cycle of two points, one on each side of it.
fn identify_halfway<M: Model>(
    tests: &mut [(Problem, SensitivityFields<M>)],
    data: &[Test],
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
        for ((problem, fields), test) in tests.iter_mut().zip(data) {
            problem.update_sensitivity_fields(fields, at)?;
            leave_out_early(problem, fields, test)?;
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
    if kind != "half" && tests.iter().any(|test| test.first.is_some()) {
        return Err("only `half` can leave out early load steps".into());
    }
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
            identify_halfway(&mut with_fields, tests, start, bounds)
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
        let name = file_name(set_name);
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

/// Yld2000-2D in which one property is held, r at 45 degrees or the biaxial stress ratio, for
/// the curves of the cost. One of `Yld::others` follows from it. What is held is the same for
/// all fits which run at a time, so it is not a part of the parameters.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Held {
    hardening: LudwikParams,
    /// `Yld::others` without the one which follows.
    free: [f64; 6],
}

#[derive(Clone, Copy)]
struct Holding {
    biaxial: bool,
    value: f64,
    /// Which of `Yld::others` follows, and where its solution starts.
    place: usize,
    near: f64,
}

static HOLDING: std::sync::RwLock<Holding> = std::sync::RwLock::new(Holding {
    biaxial: false,
    value: 1.0,
    place: 0,
    near: 1.0,
});

impl Holding {
    fn now() -> Self {
        *HOLDING.read().expect("no fit panics")
    }

    fn set(self) {
        *HOLDING.write().expect("no fit panics") = self;
    }

    fn property(&self, others: [f64; 7]) -> Option<f64> {
        let hardening = LAW;
        let criterion = (Yld { hardening, others }).full().criterion().ok()?;
        Some(match self.biaxial {
            true => criterion.biaxial().0,
            false => criterion.lankford(45.0),
        })
    }

    fn slope(&self, others: [f64; 7], place: usize) -> Option<f64> {
        let at = |h: f64| {
            let mut moved = others;
            moved[place] += h;
            self.property(moved)
        };
        Some((at(1e-5)? - at(-1e-5)?) / 2e-5)
    }
}

impl Held {
    fn of(whole: Yld) -> Self {
        let place = Holding::now().place;
        let free = std::array::from_fn(|i| whole.others[i + usize::from(i >= place)]);
        let hardening = whole.hardening;
        Self { hardening, free }
    }

    fn solve(&self) -> Option<Yld> {
        let holding = Holding::now();
        let place = holding.place;
        let mut others = std::array::from_fn(|i| match i.cmp(&place) {
            std::cmp::Ordering::Less => self.free[i],
            std::cmp::Ordering::Equal => holding.near,
            std::cmp::Ordering::Greater => self.free[i - 1],
        });
        for _ in 0..60 {
            let miss = holding.value - holding.property(others)?;
            if miss.abs() < 1e-10 {
                let hardening = self.hardening;
                return Some(Yld { hardening, others });
            }
            others[place] += (miss / holding.slope(others, place)?).clamp(-0.1, 0.1);
        }
        None
    }

    fn whole(&self) -> Yld {
        self.solve().unwrap_or(Yld {
            hardening: self.hardening,
            others: [f64::NAN; 7],
        })
    }
}

impl Parameters for Held {
    type Values = [f64; 9];
    type Material = <Yld as Parameters>::Material;

    const NAMES: &'static [&'static str] = &["Y0", "K", "n", "f1", "f2", "f3", "f4", "f5", "f6"];
    const KERNEL_DERIVATIVES: usize = <Yld as Parameters>::KERNEL_DERIVATIVES;

    fn values(&self) -> [f64; 9] {
        let LudwikParams { y0, k, n } = self.hardening;
        let [a, b, c, d, e, f] = self.free;
        [y0, k, n, a, b, c, d, e, f]
    }

    fn from_values([y0, k, n, free @ ..]: [f64; 9]) -> Self {
        let hardening = LudwikParams { y0, k, n };
        Self { hardening, free }
    }

    fn material(&self, elasticity: Elasticity) -> Result<Self::Material, FastError> {
        self.solve()
            .ok_or(FastError::InvalidAlphas)?
            .material(elasticity)
    }

    fn chain(&self, _derivatives: &mut [f64; 9]) {}

    /// Along the condition that the property is held.
    fn reduce(&self, kernel: &[f64]) -> [f64; 9] {
        let (holding, whole) = (Holding::now(), self.whole());
        let all = whole.reduce(kernel);
        let slope = |place| holding.slope(whole.others, place).unwrap_or(f64::NAN);
        let follows = all[3 + holding.place] / slope(holding.place);
        std::array::from_fn(|i| {
            if i < 3 {
                return all[i];
            }
            let place = i - 3 + usize::from(i - 3 >= holding.place);
            all[3 + place] - follows * slope(place)
        })
    }

    fn may_vanish(index: usize) -> bool {
        index < 3 && <Yld as Parameters>::may_vanish(index)
    }
}

/// The lowest cost for each value of r at 45 degrees (`r45`) or of the biaxial stress ratio
/// (`biaxial`), all other parameters free. The SBVFs of the ten parameters, scales included, are
/// frozen at one material for a whole curve: first at the stored free fit, then at the fit with
/// the property held at `other`. Each value is reached from both sides, and the lower cost stays.
fn curve(
    set_name: &str,
    group: &str,
    property: &str,
    other: f64,
    grid: &[f64],
) -> Result<(), Failure> {
    let set = Set::parse(set_name)?;
    let folder = root().join("target/dc04_yld2000");
    let name = file_name(set_name);
    let text = std::fs::read_to_string(folder.join(format!("{name}-yld-half-{group}.csv")))?;
    let line = text.lines().nth(1).ok_or("no fit")?;
    let values: Vec<f64> = (line.split(',').skip(4))
        .map(str::parse)
        .collect::<Result<_, _>>()?;
    let free = Yld::from_values(values.as_slice().try_into()?);
    let mut holding = Holding {
        biaxial: property == "biaxial",
        ..Holding::now()
    };
    let strongest = (0..7).max_by(|&a, &b| {
        let size = |i| holding.slope(free.others, i).map_or(0.0, f64::abs);
        size(a).total_cmp(&size(b))
    });
    holding.place = strongest.ok_or("no parameter")?;
    let of = |m: Yld| holding.property(m.others).ok_or("no property");
    let hold = |value: f64, near: Yld| {
        Holding {
            value,
            near: near.others[holding.place],
            ..holding
        }
        .set();
        Held::of(near)
    };
    let mut tests = Vec::new();
    for name in members(&set, group) {
        let test = Test::load(&set, &name)?;
        let problem = test.problem()?;
        let settings = SensitivityOptions::default();
        let fields = SensitivityFields::<Yld>::for_model(&problem, &test.coords, settings)?;
        tests.push((problem, fields));
    }
    let limits = yld_bounds(false);
    let options = LmOptions {
        max_evaluations: 200,
        ..Default::default()
    };
    let fit_at = |tests: &[(Problem, SensitivityFields<Yld>)], value: f64, near: Yld| {
        let start = hold(value, near);
        let bounds = Bounds {
            lower: Held::of(limits.lower),
            upper: Held::of(limits.upper),
        };
        let problems: Vec<&Problem> = tests.iter().map(|(problem, _)| problem).collect();
        let fit = identify_tests(&problems, start, Some(&bounds), &options).ok()?;
        Some((fit.params.solve()?, fit.ssr, fit.converged))
    };
    let update = |tests: &mut [(Problem, SensitivityFields<Yld>)], at: Yld| {
        (tests.iter_mut())
            .try_for_each(|(problem, fields)| problem.update_sensitivity_fields(fields, at))
    };

    // The held fit at `other`, updates which go half of the way.
    let (mut at, mut near, mut step) = (free, of(free)?, f64::INFINITY);
    for round in 0..80 {
        // The property moves to `other` in small steps too.
        near += (other - near).clamp(-0.1, 0.1);
        update(&mut tests, at)?;
        let (end, ..) = fit_at(&tests, near, at).ok_or("no held fit")?;
        let mut next = at.values();
        step = 0.0;
        for (x, q) in next.iter_mut().zip(end.values()) {
            step = step.max((q / *x - 1.0).abs());
            *x += 0.5 * (q - *x);
        }
        at = Yld::from_values(next);
        if near == other && step < 1e-4 && round > 1 {
            break;
        }
    }
    println!(
        "{set_name} {group} {property}: free {:.3}, held {:.3} (last step {step:.0e})",
        of(free)?,
        of(at)?
    );

    let mut out = String::from("fields,value,ssr,converged,Y0,K,n,a2,a3,a4,a5,a6,a7,a8\n");
    for (label, frozen) in [("free", free), ("held", at)] {
        update(&mut tests, frozen)?;
        let problems: Vec<&Problem> = tests.iter().map(|(problem, _)| problem).collect();
        let lowest = identify_tests(&problems, frozen, Some(&limits), &options)?;
        let mut rows = vec![(
            of(lowest.params)?,
            Some((lowest.params, lowest.ssr, lowest.converged)),
        )];
        let middle = grid.partition_point(|&v| v < of(lowest.params).unwrap_or(0.0));
        let mut best: Vec<Option<(Yld, f64, bool)>> = vec![None; grid.len()];
        // Outwards from the lowest cost, then back from the ends.
        let up = middle..grid.len();
        let down = (0..middle).rev();
        let ways: [Vec<usize>; 2] = [
            up.clone().chain(up.rev()).collect(),
            down.clone().chain(down.rev()).collect(),
        ];
        for way in ways {
            let mut near = lowest.params;
            for i in way {
                if let Some(found) = fit_at(&tests, grid[i], near) {
                    near = found.0;
                    if best[i].is_none_or(|b| found.1 < b.1) {
                        best[i] = Some(found);
                    }
                }
            }
        }
        rows.extend(grid.iter().copied().zip(best));
        for (value, found) in rows {
            let Some((params, ssr, converged)) = found else {
                writeln!(out, "{label},{value},nan,0")?;
                continue;
            };
            let values: Vec<_> = params.values().iter().map(f64::to_string).collect();
            writeln!(
                out,
                "{label},{value},{ssr},{},{}",
                u8::from(converged),
                values.join(",")
            )?;
        }
        println!(
            "  fields of the {label} fit: lowest at {:.3}, SSR {:.4e}",
            of(lowest.params)?,
            lowest.ssr
        );
    }
    std::fs::write(
        folder.join(format!("curve-{name}-{property}-{group}.csv")),
        out,
    )?;
    Ok(())
}

/// The set in the name of a result file, with the sigma of the strain fit if it was chosen.
fn file_name(set_name: &str) -> String {
    let name = set_name.replace([':', '/'], "_");
    match std::env::var("DC04_SIGMA") {
        Ok(sigma) => format!("{name}-sigma{sigma}"),
        Err(_) => name,
    }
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
        file_name(set_name)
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

/// Scaled SBVFs of a set of parameters as 32-bit floats, [field][step][G11, G12, G21, G22][point],
/// for `weights.py`. Points without data are NaN.
fn write_fields(set: &str, name: &str, params: Yld, file: &str) -> Result<(), Failure> {
    let test = Test::load(&Set::parse(set)?, name)?;
    let mut problem = test.problem()?;
    let settings = SensitivityOptions::default();
    let mut fields = SensitivityFields::for_model(&problem, &test.coords, settings)?;
    problem.update_sensitivity_fields(&mut fields, params)?;
    let mut bytes = Vec::new();
    for field in 0..Yld::NAMES.len() {
        let scale = fields.scale(field);
        for step in &fields.to_gradient(field, &test.coords).gradient.time_steps {
            for part in [&step.c11, &step.c12, &step.c21, &step.c22] {
                bytes.extend(part.iter().flat_map(|g| ((g * scale) as f32).to_le_bytes()));
            }
        }
    }
    std::fs::write(file, bytes)?;
    println!("{:?} points", test.coords.shape());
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
        [
            "fit",
            set,
            model @ ("bulge" | "bulgelaw"),
            fields @ ("half" | "frozen"),
            ..,
        ] => {
            let held = *model == "bulgelaw";
            let mut starts: Vec<Bulged> = Vec::new();
            while starts.len() < STARTS {
                let Yld { hardening, others } = random.yld();
                let start = Bulged {
                    hardening: if held { LAW } else { hardening },
                    free: FREE.map(|place| others[place]),
                };
                if start.is_admissible() {
                    starts.push(start);
                }
            }
            let of = |m: Yld| Bulged {
                hardening: m.hardening,
                free: FREE.map(|place| m.others[place]),
            };
            let Bounds { lower, upper } = yld_bounds(held);
            let bounds = Bounds {
                lower: of(lower),
                upper: of(upper),
            };
            fit((set, model, fields), &args[4..], &bounds, &starts)
        }
        ["check-bulge", set, group] => check_bulged(set, group),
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
        ["fields", set, test, values, file] => {
            let values: Vec<f64> = (values.split(','))
                .map(|v| v.trim().parse())
                .collect::<Result<_, _>>()?;
            write_fields(
                set,
                test,
                Yld::from_values(values.as_slice().try_into()?),
                file,
            )
        }
        [
            "curve",
            set,
            group,
            property @ ("r45" | "biaxial"),
            other,
            grid @ ..,
        ] => {
            let grid: Vec<f64> = (grid.iter().map(|v| v.parse())).collect::<Result<_, _>>()?;
            curve(set, group, property, other.parse()?, &grid)
        }
        ["describe", set, file] => describe(set, Path::new(file)),
        _ => Err("see the head of studies/dc04/yld2000.rs".into()),
    }
}
