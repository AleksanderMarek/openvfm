//! How many load steps an identification needs, which ones matter, and what tells that a
//! test has too few. Load steps are left out of FE tests with many of them. Protocol,
//! results and the commands which make the data: "How many load steps are enough",
//! `docs/records/load-steps.md`.
//!
//! ```text
//! cargo run --release --example load_steps -- steps CASE [FIELDS...]
//! cargo run --release --example load_steps -- parts CASE [FIELDS...]
//! cargo run --release --example load_steps -- noise CASE [FIELDS...]
//! cargo run --release --example load_steps -- bias demo|hole [FIELDS...]
//! cargo run --release --example load_steps -- rule
//! cargo run --release --example load_steps -- thin FOLDER OUTPUT even|odd
//! ```
//!
//! - CASE is `demo`, `hill45`, `hill` (30, 45 and 60 degrees of pull together), `hole`,
//!   `yld2000` (30, 45 and 60 together), `double` or `hill-axes` (0, 45 and 90 together); for `noise`, `demo`, `demo-fine`, `hole-fine`,
//!   `hill45`, `hill` or `yld2000`. FIELDS are `uniform`, `total` and `incremental`, all
//!   three by default.
//! - `steps` fits tests with fewer steps and splits their error; `parts` leaves steps out
//!   near yield or after it; `noise` does the first with measured displacements.
//! - `bias` separates noise from smoothing: noisy displacements against exact ones, both
//!   through the local fit and with the same steps.
//! - `rule` sets the thresholds of the candidates and judges them, from the rows which
//!   `steps` and `noise` store in `target/load_steps`.
//!
//! - `thin` copies a test with every second load step: `even` counts back from the last,
//!   `odd` takes the others and the last. For programs which read whole folders.
//!
//! `LOAD_STEPS_DATA` is the folder with the data, `data` by default.

use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use vfm_rust::bending::Bending;
use vfm_rust::constitutive::hill_plasticity::HillCoefficients;
use vfm_rust::datasets::DisplacementTest;
use vfm_rust::fast::{
    Bounds, Elasticity, FastModel, Fit, HillParams, LmOptions, LudwikParams, Parameters, Problem,
    SensitivityFields, SensitivityKind, SensitivityOptions, StressHistory, UpdateRule,
    Yld2000Params, Yld2000Rolling, identify_tests, identify_tests_with_sensitivity,
};
use vfm_rust::kinematics::log_strain;
use vfm_rust::local_fit::{FitOptions, LocalFit, fitted_fields};
use vfm_rust::models::Gradient2D;
use vfm_rust::modes::Modes;
use vfm_rust::{Coords, Force, GradientSeries, TimeSeries, VirtualGradient};

type Failure = Box<dyn std::error::Error>;
type Hill = HillParams<LudwikParams>;
type Yld = Yld2000Rolling<LudwikParams>;
type Vector = [f64; 3];

const E: f64 = 200_000.0;
const NU: f64 = 0.3;
const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: E,
    poisson_ratio: NU,
};
const THICKNESS: f64 = 1.5;
/// Largest step error which counts as enough: stress in %, and r.
const LIMIT: [f64; 2] = [0.5, 0.05];
/// Threshold of a measure over its smallest value among the tests with too few steps.
const MARGIN: f64 = 0.8;
/// Plastic strain of half of the points where the parts of the history meet.
const PART: f64 = 0.002;
/// The second rule, see the record: fewest steps, and largest change of the result in % if
/// every second one is left out.
const RULE: [f64; 2] = [10.0, 0.35];

// ----------------------------------------------------------------------- materials

const fn ludwik(y0: f64, k: f64, n: f64) -> LudwikParams {
    LudwikParams { y0, k, n }
}

trait Law: Parameters {
    /// Starts and bounds are those of the command line, `studies/dc04/protocol.md`
    /// and `studies/anisotropy_fe/yld2000_fe.rs`.
    fn starts() -> Vec<Self>;
    fn bounds() -> Bounds<Self>;
    fn y0(&self) -> f64;
    /// Between two flow curves in %, and between r-values. `top` is the largest plastic
    /// strain compared, for von Mises.
    fn difference(&self, other: &Self, top: f64) -> Result<[f64; 2], Failure>;
}

impl Law for LudwikParams {
    fn starts() -> Vec<Self> {
        vec![
            ludwik(300.0, 1000.0, 0.6),
            ludwik(100.0, 200.0, 0.2),
            ludwik(210.0, 1600.0, 1.0),
        ]
    }

    fn bounds() -> Bounds<Self> {
        Bounds {
            lower: ludwik(10.0, 10.0, 0.05),
            upper: ludwik(2000.0, 10_000.0, 1.0),
        }
    }

    fn y0(&self) -> f64 {
        self.y0
    }

    fn difference(&self, other: &Self, top: f64) -> Result<[f64; 2], Failure> {
        let y = |m: &Self, p: f64| m.y0 + m.k * p.powf(m.n);
        let largest = (0..=200)
            .map(|i| 0.001 + (top - 0.001) * f64::from(i) / 200.0)
            .map(|p| (y(self, p) / y(other, p) - 1.0).abs())
            .fold(0.0, f64::max);
        Ok([100.0 * largest, 0.0])
    }
}

/// Of an anisotropic material: ratio of the yield stress at an angle to that along the
/// rolling direction, and r.
type ByAngle<'a> = &'a dyn Fn(f64) -> [f64; 2];

/// Largest RMS difference of the curves in tension from 0.002 to 0.1 in %, and of r, over
/// every 5 degrees.
fn tension_difference(a: (LudwikParams, ByAngle), b: (LudwikParams, ByAngle)) -> [f64; 2] {
    let curve = |law: LudwikParams, ratio: f64, strain: f64| {
        ratio * (law.y0 + law.k * (strain * ratio).powf(law.n))
    };
    let mut worst = [0.0_f64; 2];
    for angle in (0..=90).step_by(5).map(f64::from) {
        let ([ratio_a, r_a], [ratio_b, r_b]) = (a.1(angle), b.1(angle));
        let square: f64 = (0..50)
            .map(|i| 0.002 + 0.098 * f64::from(i) / 49.0)
            .map(|e| curve(a.0, ratio_a, e) / curve(b.0, ratio_b, e) - 1.0)
            .map(|d| d * d)
            .sum();
        worst[0] = worst[0].max(100.0 * (square / 50.0).sqrt());
        worst[1] = worst[1].max((r_a - r_b).abs());
    }
    worst
}

/// As in `studies/dc04/dc04.rs`.
struct Random(u64);

impl Random {
    fn uniform(&mut self) -> f64 {
        self.0 = (self.0.wrapping_mul(6_364_136_223_846_793_005))
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }
}

impl Law for Hill {
    fn starts() -> Vec<Self> {
        let Bounds { lower, upper } = Self::bounds();
        let (lower, upper) = (lower.values(), upper.values());
        let mut random = Random(3);
        let mut out = Vec::new();
        while out.len() < 8 {
            let start = Self::from_values(std::array::from_fn(|i| {
                lower[i] * (upper[i] / lower[i]).powf(random.uniform())
            }));
            if start.is_admissible() {
                out.push(start);
            }
        }
        out
    }

    fn bounds() -> Bounds<Self> {
        Bounds {
            lower: Self::from_values([80.0, 100.0, 0.1, 80.0, 80.0, 45.0]),
            upper: Self::from_values([300.0, 1500.0, 0.9, 300.0, 300.0, 180.0]),
        }
    }

    fn y0(&self) -> f64 {
        self.hardening.y0
    }

    fn difference(&self, other: &Self, _: f64) -> Result<[f64; 2], Failure> {
        let a = HillCoefficients::new(self.y0(), self.yield_stresses)?;
        let b = HillCoefficients::new(other.y0(), other.yield_stresses)?;
        Ok(tension_difference(
            (self.hardening, &|t| {
                [a.yield_stress_ratio(t), a.lankford(t)]
            }),
            (other.hardening, &|t| {
                [b.yield_stress_ratio(t), b.lankford(t)]
            }),
        ))
    }
}

/// Dogbone and bulge tests of DC04, as in `studies/anisotropy_fe/yld2000_fe.rs`.
const YLD2000: Yld2000Params<LudwikParams> = Yld2000Params {
    hardening: ludwik(164.0, 459.0, 0.43),
    alphas: [1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010],
};

impl Law for Yld {
    /// The first four of `yld2000_fe`.
    fn starts() -> Vec<Self> {
        let mut random = Random(3);
        let mut within = |low: f64, high: f64| low + (high - low) * random.uniform();
        let law = YLD2000.hardening;
        (0..4)
            .map(|_| {
                let alphas = std::array::from_fn(|_| within(0.5, 1.5));
                let hardening = ludwik(
                    law.y0 * within(0.5, 2.0),
                    law.k * within(0.5, 2.0),
                    law.n * within(0.5, 2.0),
                );
                Yld {
                    hardening,
                    ..Yld2000Params { hardening, alphas }.rolling()
                }
            })
            .collect()
    }

    fn bounds() -> Bounds<Self> {
        let all = |hardening, alpha| Yld {
            hardening,
            others: [alpha; 7],
        };
        Bounds {
            lower: all(ludwik(50.0, 100.0, 0.1), 0.3),
            upper: all(ludwik(500.0, 1500.0, 1.0), 3.0),
        }
    }

    fn y0(&self) -> f64 {
        self.hardening.y0
    }

    fn difference(&self, other: &Self, _: f64) -> Result<[f64; 2], Failure> {
        let (full_a, full_b) = (self.full(), other.full());
        let (a, b) = (full_a.criterion()?, full_b.criterion()?);
        Ok(tension_difference(
            (full_a.hardening, &|t| {
                [a.yield_stress_ratio(t), a.lankford(t)]
            }),
            (full_b.hardening, &|t| {
                [b.yield_stress_ratio(t), b.lankford(t)]
            }),
        ))
    }
}

// ---------------------------------------------------------------------- load steps

/// Of `all` steps, those at the pulls `((i - shift) / (n - shift))^power`, i from 1 to
/// `n`, of a history whose step j is at `(j / all)^1.5`. Indices from 0, always with the
/// last one; fewer than `n` if two fall on one step.
fn schedule(all: usize, n: usize, power: f64, shift: f64) -> Vec<usize> {
    let mut out: Vec<usize> = (1..=n)
        .map(|i| {
            let fraction = (i as f64 - shift) / (n as f64 - shift);
            let step = (all as f64 * fraction.powf(power / 1.5)).round() as usize;
            step.clamp(1, all) - 1
        })
        .collect();
    out.dedup();
    out
}

/// Every `k`-th step counted back from the last.
fn every(all: usize, k: usize) -> Vec<usize> {
    let mut out: Vec<usize> = (0..all).rev().step_by(k).collect();
    out.reverse();
    out
}

/// Both ways to leave out every second step but not the last.
fn halves(all: usize) -> [Vec<usize>; 2] {
    let mut other = every(all - 1, 2);
    other.push(all - 1);
    [every(all, 2), other]
}

/// `n` steps, evenly in the numbering, of `first..end`, with the last one of them.
fn thinned(first: usize, end: usize, n: usize) -> Vec<usize> {
    let mut out: Vec<usize> = (1..=n)
        .map(|i| first + ((end - first) * i).div_ceil(n) - 1)
        .collect();
    out.dedup();
    out
}

struct Test {
    coords: Coords,
    force: Force,
    deformation: GradientSeries,
    /// Degrees from x to the rolling direction.
    angle: f64,
}

impl Test {
    fn exact(folder: &str, angle: f64) -> Result<Self, Failure> {
        let folder = data().join(folder);
        let file = |name: &str| folder.join(name);
        Ok(Self {
            coords: Coords::from_files(&file("X.csv"), &file("Y.csv"), &file("area.csv"))?,
            force: Force::from_csv(&file("FGlob.csv"))?,
            deformation: GradientSeries::from_folder(&file("F"))?,
            angle,
        })
    }

    /// Displacements through the default local fit. The sheets are flat.
    fn measured(folder: &str, angle: f64) -> Result<Self, Failure> {
        let DisplacementTest { measured, force } =
            DisplacementTest::from_folder(&data().join(folder))?;
        let options = FitOptions {
            fit: LocalFit::linear(2.65),
            modes: Modes::All,
            trim: None,
            bending: Bending::Keep,
        };
        let (fields, _) = fitted_fields(&measured, THICKNESS, &options)?;
        Ok(Self {
            coords: fields.coords,
            force,
            deformation: fields.deformation,
            angle,
        })
    }

    fn len(&self) -> usize {
        self.force.len()
    }

    fn kept(&self, steps: &[usize]) -> Self {
        Self {
            coords: Coords::from_arrays(
                self.coords.x.clone(),
                self.coords.y.clone(),
                self.coords.area.clone(),
            ),
            force: Force::from_vec(steps.iter().map(|&t| self.force.values[t]).collect()),
            deformation: GradientSeries {
                time_steps: (steps.iter())
                    .map(|&t| self.deformation.time_steps[t].clone())
                    .collect(),
                shape: self.deformation.shape,
            },
            angle: self.angle,
        }
    }

    /// With the uniform virtual field.
    fn problem(&self) -> Result<Problem, Failure> {
        let height = self.coords.calc_roi_height();
        let shape = self.deformation.shape;
        let fields = [VirtualGradient::uniform_tension(shape, self.len(), height)];
        let (f, area) = (&self.deformation, &self.coords.area);
        let problem = Problem::large_deformation(ELASTICITY, f, &fields, area, &self.force)?;
        Ok(problem.with_material_angle(self.angle)?)
    }
}

fn all_kept(tests: &[Test], steps: &[usize]) -> Vec<Test> {
    tests.iter().map(|t| t.kept(steps)).collect()
}

// ------------------------------------------------------------------ identification

#[derive(Clone, Copy, PartialEq)]
enum Fields {
    Uniform,
    Total,
    Incremental,
}

impl Fields {
    const ALL: [Self; 3] = [Self::Uniform, Self::Total, Self::Incremental];

    fn name(self) -> &'static str {
        match self {
            Self::Uniform => "uniform",
            Self::Total => "total",
            Self::Incremental => "incremental",
        }
    }

    fn options(self) -> SensitivityOptions {
        SensitivityOptions {
            kind: match self {
                Self::Incremental => SensitivityKind::Incremental,
                _ => SensitivityKind::Total,
            },
            ..Default::default()
        }
    }
}

const LM: LmOptions = LmOptions {
    max_evaluations: 500,
    step_tolerance: 1e-6,
};

/// The best fit: converged before others, then by SSR.
fn identify<M: Law>(tests: &[Test], fields: Fields, starts: &[M]) -> Result<Fit<M>, Failure> {
    let bounds = M::bounds();
    let mut problems = (tests.iter().map(Test::problem)).collect::<Result<Vec<_>, _>>()?;
    let mut fits = Vec::new();
    if fields == Fields::Uniform {
        for &start in starts {
            // A start can lead where the stress update fails.
            fits.extend(identify_tests(&problems, start, Some(&bounds), &LM));
        }
    } else {
        let mut with_fields = Vec::new();
        for (problem, test) in problems.drain(..).zip(tests) {
            let generator = SensitivityFields::for_model(&problem, &test.coords, fields.options())?;
            with_fields.push((problem, generator));
        }
        for &start in starts {
            fits.extend(identify_tests_with_sensitivity(
                &mut with_fields,
                start,
                Some(&bounds),
                &LM,
                UpdateRule::SELECTIVE,
            ));
        }
    }
    fits.sort_by(|a, b| {
        (!a.converged, a.ssr)
            .partial_cmp(&(!b.converged, b.ssr))
            .expect("finite")
    });
    fits.into_iter()
        .next()
        .ok_or_else(|| "every start failed".into())
}

/// `field` at the steps `steps` of `all`, and nothing at the others.
fn spread(field: VirtualGradient, scale: f64, steps: &[usize], all: usize) -> VirtualGradient {
    let (ny, nx) = field.gradient.shape;
    let mut out = VirtualGradient {
        gradient: GradientSeries {
            time_steps: (0..all).map(|_| Gradient2D::zeros(ny, nx)).collect(),
            shape: field.gradient.shape,
        },
        displacement: vec![0.0; all],
    };
    for (i, &t) in steps.iter().enumerate() {
        let step = field.at_time(i);
        let scaled = step.components().map(|c| c * scale);
        let [c11, c12, c21, c22] = scaled;
        out.gradient.time_steps[t] = Gradient2D { c11, c12, c21, c22 };
        out.displacement[t] = scale * field.displacement[i];
    }
    out
}

/// The last fields of a test which keeps only `steps`, scaled, for the one with `all`.
fn spread_all<M: Parameters>(
    generator: &SensitivityFields<M>,
    coords: &Coords,
    steps: &[usize],
    all: usize,
) -> Vec<VirtualGradient> {
    (0..M::NAMES.len())
        .map(|i| {
            let field = generator.to_gradient(i, coords);
            spread(field, generator.scale(i), steps, all)
        })
        .collect()
}

/// The fit to the residuals of the test which keeps only `steps`, with its virtual fields
/// and scales, but with the stress integrated through all steps. From `start`, the fit of
/// that test. `None` if it does not settle.
fn identify_full_path<M: Law>(
    tests: &[Test],
    steps: &[usize],
    fields: Fields,
    start: M,
) -> Result<Option<M>, Failure> {
    let mut full = (tests.iter().map(Test::problem)).collect::<Result<Vec<_>, _>>()?;
    let coarse = all_kept(tests, steps);
    let mut generators = Vec::new();
    for test in &coarse {
        let problem = test.problem()?;
        let generator =
            SensitivityFields::<M>::for_model(&problem, &test.coords, fields.options())?;
        generators.push((problem, generator));
    }
    let mut params = start;
    for _ in 0..12 {
        for ((problem, test), (coarse, generator)) in
            full.iter_mut().zip(tests).zip(&mut generators)
        {
            let all = test.len();
            let list = if fields == Fields::Uniform {
                let shape = test.deformation.shape;
                let height = test.coords.calc_roi_height();
                let field = VirtualGradient::uniform_tension(shape, steps.len(), height);
                vec![spread(field, 1.0, steps, all)]
            } else {
                coarse.update_sensitivity_fields(generator, params)?;
                spread_all(generator, &test.coords, steps, all)
            };
            problem.set_virtual_fields(&list)?;
        }
        let Ok(fit) = identify_tests(&full, params, Some(&M::bounds()), &LM) else {
            return Ok(None);
        };
        let (old, new) = (params.values(), fit.params.values());
        let settled =
            (old.as_ref().iter().zip(new.as_ref())).all(|(a, b)| (a / b - 1.0).abs() < 1e-5);
        params = fit.params;
        if !fit.converged {
            return Ok(None);
        }
        if settled || fields == Fields::Uniform {
            return Ok(Some(params));
        }
    }
    Ok(None)
}

// ------------------------------------------------------------------------ measures

/// Von Mises equivalent of two in-plane strains (11, 22, 12) of constant volume:
/// `dot(a, a)` is the square of the size.
fn dot(a: Vector, b: Vector) -> f64 {
    4.0 / 3.0 * (a[0] * b[0] + a[1] * b[1] + 0.5 * (a[0] * b[1] + a[1] * b[0]) + a[2] * b[2])
}

fn size(a: Vector) -> f64 {
    dot(a, a).max(0.0).sqrt()
}

fn minus(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] - b[i])
}

/// Distance of `at` from the straight line through `from` and `to`.
fn off_line(from: Vector, at: Vector, to: Vector) -> f64 {
    let (v, u) = (minus(at, from), minus(to, from));
    let square = dot(u, u);
    if square <= 0.0 {
        return size(v);
    }
    let along = dot(v, u) / square;
    size(std::array::from_fn(|i| v[i] - along * u[i]))
}

fn percentile(values: &mut [f64], share: f64) -> f64 {
    if values.is_empty() {
        return 0.0;
    }
    values.sort_by(f64::total_cmp);
    values[((values.len() - 1) as f64 * share).round() as usize]
}

/// `[point][step]`, at the points which are measured at every step.
struct Histories {
    strain: Vec<Vec<Vector>>,
    stress: Vec<Vec<Vector>>,
    plastic: Vec<Vec<Vector>>,
}

fn stress_of<M: Law>(problem: &Problem, params: M) -> Result<TimeSeries, Failure> {
    let mut history = StressHistory::for_strain(problem.strain());
    FastModel::new(ELASTICITY, params)?.stress_into(problem.strain(), &mut history)?;
    Ok(history.to_time_series(problem.strain()))
}

fn series(of: &TimeSeries, valid: &[(usize, usize)]) -> Vec<Vec<Vector>> {
    let at = |&(y, x): &(usize, usize)| {
        (of.time_steps.iter())
            .map(|s| {
                let (a, b, c) = s.at_point(y, x);
                [a, b, c]
            })
            .collect()
    };
    valid.iter().map(at).collect()
}

impl Histories {
    fn new<M: Law>(test: &Test, params: M) -> Result<Self, Failure> {
        let strain = log_strain(&test.deformation)?;
        let valid: Vec<_> = (strain.iter_points())
            .filter(|&(y, x)| (strain.time_steps.iter()).all(|s| !s.is_nan_at(y, x)))
            .collect();
        let strain = series(&strain, &valid);
        let stress = series(&stress_of(&test.problem()?, params)?, &valid);
        let elastic = |[a, b, c]: Vector| [(a - NU * b) / E, (b - NU * a) / E, (1.0 + NU) * c / E];
        let plastic = (strain.iter().zip(&stress))
            .map(|(e, s)| {
                (e.iter().zip(s))
                    .map(|(&e, &s)| minus(e, elastic(s)))
                    .collect()
            })
            .collect();
        Ok(Self {
            strain,
            stress,
            plastic,
        })
    }

    fn steps(&self) -> usize {
        self.strain[0].len()
    }

    /// Largest over the steps of the 95th percentile over the points.
    fn largest(&self, value: impl Fn(usize, usize) -> f64, steps: std::ops::Range<usize>) -> f64 {
        steps
            .map(|t| {
                let mut all: Vec<f64> = (0..self.strain.len()).map(|i| value(i, t)).collect();
                percentile(&mut all, 0.95)
            })
            .fold(0.0, f64::max)
    }

    /// Accumulated size of the plastic strain increments, `[point]`, up to every step.
    fn accumulated(&self) -> Vec<Vec<f64>> {
        let of = |p: &Vec<Vector>| {
            let (mut sum, mut last) = (0.0, [0.0; 3]);
            p.iter()
                .map(|&p| {
                    sum += size(minus(p, last));
                    last = p;
                    sum
                })
                .collect()
        };
        self.plastic.iter().map(of).collect()
    }
}

fn increment(of: &[Vector], t: usize) -> Vector {
    if t == 0 {
        of[0]
    } else {
        minus(of[t], of[t - 1])
    }
}

const MEASURES: [(&str, &str); 8] = [
    ("N", "number of steps"),
    ("A", "strain increment, %"),
    ("B", "plastic increment / yield strain"),
    ("C", "increment at first yield / yield strain"),
    ("D", "turning / yield strain"),
    ("E", "stress, every 2nd step, %"),
    ("F", "force, every 2nd step, %"),
    ("G", "result, every 2nd step, %"),
];

/// RMS of the stress difference at the steps which `coarse` keeps, in MPa, and its 99th
/// percentile; RMS of the stress itself; largest difference in the force of the uniform
/// field in % of the largest one.
fn stress_change<M: Law>(test: &Test, steps: &[usize], params: M) -> Result<[f64; 4], Failure> {
    let (full, coarse) = (Histories::new(test, params)?, test.kept(steps));
    let part = Histories::new(&coarse, params)?;
    let mises = |[a, b, c]: Vector| (a * a + b * b - a * b + 3.0 * c * c).max(0.0).sqrt();
    let (mut errors, mut square) = (Vec::new(), 0.0);
    for (full, part) in full.stress.iter().zip(&part.stress) {
        for (&t, &s) in steps.iter().zip(part) {
            errors.push(mises(minus(s, full[t])));
            square += mises(full[t]).powi(2);
        }
    }
    let count = errors.len() as f64;
    let rms = (errors.iter().map(|e| e * e).sum::<f64>() / count).sqrt();
    let largest = percentile(&mut errors, 0.99);
    let all = test.problem()?.evaluate(params)?.residuals;
    let few = coarse.problem()?.evaluate(params)?.residuals;
    let force = (steps.iter().zip(few))
        .map(|(&t, r)| (r - all[t]).abs())
        .fold(0.0, f64::max);
    let top = test
        .force
        .values
        .iter()
        .fold(0.0_f64, |m, f| m.max(f.abs()));
    Ok([rms, largest, (square / count).sqrt(), 100.0 * force / top])
}

/// In the order of [`MEASURES`]; the worst of several tests.
fn measures<M: Law>(
    tests: &[Test],
    fields: Fields,
    params: M,
    top: f64,
) -> Result<[f64; 8], Failure> {
    let mut out = [0.0_f64; 8];
    out[0] = f64::INFINITY;
    let yield_strain = params.y0() / E;
    for test in tests {
        let h = Histories::new(test, params)?;
        let n = h.steps();
        out[0] = out[0].min(n as f64);
        let mut worst = |i: usize, v: f64| out[i] = out[i].max(v);
        worst(
            1,
            100.0 * h.largest(|i, t| size(increment(&h.strain[i], t)), 0..n),
        );
        worst(
            2,
            h.largest(|i, t| size(increment(&h.plastic[i], t)), 0..n) / yield_strain,
        );
        let mut first: Vec<f64> = (h.strain.iter().zip(&h.plastic))
            .filter_map(|(e, p)| {
                let t = (0..n).find(|&t| size(p[t]) > 1e-6)?;
                Some(size(increment(e, t)))
            })
            .collect();
        worst(3, percentile(&mut first, 0.95) / yield_strain);
        let before = |e: &[Vector], t: usize| if t == 0 { [0.0; 3] } else { e[t - 1] };
        let turning = |i: usize, t: usize| {
            let e = &h.strain[i];
            off_line(before(e, t), e[t], e[t + 1])
        };
        worst(4, h.largest(turning, 0..n - 1) / yield_strain);
        for steps in halves(n) {
            let [rms, _, stress, force] = stress_change(test, &steps, params)?;
            worst(5, 100.0 * rms / stress);
            worst(6, force);
        }
    }
    for steps in halves(tests[0].len()) {
        let change = match identify(&all_kept(tests, &steps), fields, &[params]) {
            Ok(fit) if fit.converged => in_limits(fit.params.difference(&params, top)?) * LIMIT[0],
            _ => f64::INFINITY,
        };
        out[7] = out[7].max(change);
    }
    Ok(out)
}

/// Of a step error, in units of the limit: above 1, there are too few steps.
fn in_limits(error: [f64; 2]) -> f64 {
    (error[0] / LIMIT[0]).max(error[1] / LIMIT[1])
}

// --------------------------------------------------------------------------- cases

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn data() -> PathBuf {
    std::env::var_os("LOAD_STEPS_DATA").map_or_else(|| root().join("data"), PathBuf::from)
}

const DEMO: LudwikParams = ludwik(174.0, 504.0, 0.51);
const HOLE: LudwikParams = ludwik(300.0, 600.0, 0.2);
const DOUBLE: LudwikParams = ludwik(250.0, 400.0, 0.35);

fn hill_truth() -> Hill {
    Hill::from_values([174.3, 504.4, 0.51, 176.7, 190.5, 106.3])
}

/// Plastic strain at the true parameters which 99% of the points stay below.
fn top<M: Law>(tests: &[Test], truth: M) -> Result<f64, Failure> {
    let mut all = Vec::new();
    for test in tests {
        all.extend(FastModel::new(ELASTICITY, truth)?.plastic_strain(test.problem()?.strain()));
    }
    Ok(percentile(&mut all, 0.99))
}

/// One test of `steps`, as stored for `rule`.
struct Row {
    set: String,
    fields: String,
    label: String,
    /// In units of the limit, infinite if the fit did not converge.
    error: f64,
    measures: [f64; 8],
}

impl Row {
    fn text(&self) -> String {
        let numbers: Vec<_> = self.measures.iter().map(f64::to_string).collect();
        format!(
            "{},{},{},{},{}",
            self.set,
            self.fields,
            self.label,
            self.error,
            numbers.join(",")
        )
    }

    fn parse(line: &str) -> Option<Self> {
        let parts: Vec<&str> = line.split(',').collect();
        let numbers =
            (parts.get(3..)?.iter().map(|v| v.parse().ok())).collect::<Option<Vec<f64>>>()?;
        Some(Self {
            set: parts[0].into(),
            fields: parts[1].into(),
            label: parts[2].into(),
            error: *numbers.first()?,
            measures: numbers.get(1..)?.try_into().ok()?,
        })
    }
}

fn stored() -> PathBuf {
    root().join("target/load_steps")
}

fn numbers(values: &[f64]) -> String {
    let digits = |v: f64| if v.abs() < 3.0 { 4 } else { 2 };
    let text: Vec<_> = values
        .iter()
        .map(|&v| format!("{v:.*}", digits(v)))
        .collect();
    text.join(", ")
}

/// Stress in %, and r if it can differ.
fn pair(e: [f64; 2]) -> String {
    if e[1] == 0.0 {
        format!("{:.3}", e[0])
    } else {
        format!("{:.3} / {:.4}", e[0], e[1])
    }
}

/// Fits with the steps of every entry of `lists`, printed and stored.
fn study<M: Law>(
    set: &str,
    tests: &[Test],
    truth: M,
    fields: Fields,
    lists: &[(String, Vec<usize>)],
) -> Result<(), Failure> {
    let top = top(tests, truth)?;
    let all = identify(tests, fields, &M::starts())?;
    let shape = tests[0].len();
    println!(
        "\n### {set}, {}: {} test(s), {shape} steps, curves to {top:.4}\n\nAll steps: {}; error against the truth {}; converged {}\n",
        fields.name(),
        tests.len(),
        numbers(all.params.values().as_ref()),
        pair(all.params.difference(&truth, top)?),
        all.converged
    );
    println!(
        "| Steps | N | Step error | From the truth | Path | Residuals | Stress at the truth: RMS, 99%, MPa | Force, % | {} |",
        MEASURES.map(|m| m.0).join(" | ")
    );
    println!("|{}", "---|".repeat(8 + MEASURES.len()));
    let mut out = String::new();
    let whole = ("all".to_string(), (0..shape).collect());
    for (label, steps) in std::iter::once(&whole).chain(lists) {
        let is_whole = steps.len() == shape;
        let kept = all_kept(tests, steps);
        let fit = if is_whole {
            all
        } else {
            identify(&kept, fields, &M::starts())?
        };
        let error = fit.params.difference(&all.params, top)?;
        let (mut path, mut residuals) = ("0".to_string(), "0".to_string());
        // The split takes most of the time, so the shifted sets of three tests go without.
        if !is_whole && tests.len() > 1 && label.ends_with('\'') {
            (path, residuals) = ("-".into(), "-".into());
        } else if !is_whole {
            (path, residuals) = match identify_full_path(tests, steps, fields, fit.params)? {
                Some(middle) => (
                    pair(fit.params.difference(&middle, top)?),
                    pair(middle.difference(&all.params, top)?),
                ),
                None => ("not settled".into(), "not settled".into()),
            };
        }
        let mut alone = [0.0_f64; 4];
        for test in tests {
            let change = stress_change(test, steps, truth)?;
            alone = std::array::from_fn(|i| alone[i].max(change[i]));
        }
        let measures = measures(&kept, fields, fit.params, top)?;
        println!(
            "| {label} | {} | {}{} | {} | {path} | {residuals} | {:.3}, {:.2} | {:.3} | {} |",
            steps.len(),
            pair(error),
            if fit.converged {
                ""
            } else {
                " (not converged)"
            },
            pair(fit.params.difference(&truth, top)?),
            alone[0],
            alone[1],
            alone[3],
            measures.map(|m| format!("{m:.3}")).join(" | ")
        );
        let row = Row {
            set: set.into(),
            fields: fields.name().into(),
            label: label.clone(),
            error: if fit.converged && all.converged {
                in_limits(error)
            } else {
                f64::INFINITY
            },
            measures,
        };
        writeln!(out, "{}", row.text())?;
    }
    fs::create_dir_all(stored())?;
    fs::write(stored().join(format!("{set}-{}.csv", fields.name())), out)?;
    Ok(())
}

fn schedules(all: usize) -> Vec<(String, Vec<usize>)> {
    let numbers = [100, 56, 50, 36, 28, 20, 14, 10, 7, 5];
    let mut out: Vec<(String, Vec<usize>)> = Vec::new();
    for (name, power) in [("ramp", 1.5), ("even", 1.0), ("early", 3.0)] {
        for n in numbers.into_iter().filter(|n| 2 * n <= all) {
            for (shift, mark) in [(0.0, ""), (0.5, "'")] {
                let steps = schedule(all, n, power, shift);
                // Too many near yield for a history of this fineness.
                if steps.len() == n && !out.iter().any(|(_, s)| *s == steps) {
                    out.push((format!("{name} {n}{mark}"), steps));
                }
            }
        }
    }
    out
}

/// Every k-th step, down to four of them.
fn thinnings(all: usize) -> Vec<(String, Vec<usize>)> {
    let mut out = Vec::new();
    for k in (2..=all / 4).filter(|k| *k <= 5 || [7, 8, 10, 16, 32].contains(k)) {
        out.push((format!("every {k}"), every(all, k)));
        if k == 2 {
            out.push(("the other half".into(), halves(all)[1].clone()));
        }
    }
    out
}

fn parts<M: Law>(set: &str, tests: &[Test], truth: M, fields: Fields) -> Result<(), Failure> {
    let top = top(tests, truth)?;
    let all = identify(tests, fields, &M::starts())?;
    let n = tests[0].len();
    let plastic = Histories::new(&tests[0], truth)?.accumulated();
    let median = |t: usize| percentile(&mut plastic.iter().map(|p| p[t]).collect::<Vec<_>>(), 0.5);
    let cut = 1
        + (0..n)
            .find(|&t| median(t) > PART)
            .ok_or("no plastic strain")?;
    let force = &tests[0].force.values;
    println!(
        "\n### {set}, {}: {cut} of {n} steps up to a median plastic strain of {PART}, {:.0}% of the force\n",
        fields.name(),
        100.0 * force[cut - 1] / force[n - 1]
    );
    println!("| Early steps | Late steps | Step error | Path | Residuals |\n|---|---|---|---|---|");
    let mut list = Vec::new();
    for k in [1, 2, 4, 8] {
        list.push((k, n - cut));
    }
    for k in [1, 2, 4, 8] {
        list.push((cut, k));
    }
    for early in [2, 4, 6, 8, 10] {
        list.push((early, 12 - early));
    }
    for (early, late) in list {
        let mut steps = thinned(0, cut, early);
        steps.extend(thinned(cut, n, late));
        let Ok(fit) = identify(&all_kept(tests, &steps), fields, &M::starts()) else {
            println!("| {early} | {late} | every start failed | | |");
            continue;
        };
        let middle = identify_full_path(tests, &steps, fields, fit.params)?;
        let split = |a: M, b: M| Ok::<_, Failure>(pair(a.difference(&b, top)?));
        let (path, residuals) = match middle {
            Some(m) => (split(fit.params, m)?, split(m, all.params)?),
            None => ("not settled".into(), "not settled".into()),
        };
        println!(
            "| {early} | {late} | {}{} | {path} | {residuals} |",
            split(fit.params, all.params)?,
            if fit.converged {
                ""
            } else {
                " (not converged)"
            }
        );
    }
    Ok(())
}

/// What noise changes at every number of steps: noisy against exact displacements, both
/// through the local fit. The error of smoothing is in both.
fn bias(short: &str, fields: &[Fields]) -> Result<(), Failure> {
    let truth = if short == "demo" { DEMO } else { HOLE };
    let clean = [Test::measured(&format!("load_steps/{short}"), 0.0)?];
    let noisy = (1..=3)
        .map(|seed| {
            Ok([Test::measured(
                &format!("load_steps/{short}_noise{seed}"),
                0.0,
            )?])
        })
        .collect::<Result<Vec<_>, Failure>>()?;
    let (all, top) = (clean[0].len(), top(&clean, truth)?);
    for &fields in fields {
        println!(
            "\n### {short}, {}\n\n| Steps | N | Exact displacements from the truth, % | Noisy from exact, seeds 1, 2, 3, % | Noisy from the truth, % |\n|---|---|---|---|---|",
            fields.name()
        );
        let whole = ("all".to_string(), (0..all).collect());
        for (label, steps) in std::iter::once(whole).chain(thinnings(all)) {
            let fit = |tests: &[Test]| {
                identify(&all_kept(tests, &steps), fields, &LudwikParams::starts())
            };
            let exact = fit(&clean)?.params;
            let (mut from_exact, mut from_truth) = (Vec::new(), Vec::new());
            for test in &noisy {
                let found = fit(test)?.params;
                from_exact.push(found.difference(&exact, top)?[0]);
                from_truth.push(found.difference(&truth, top)?[0]);
            }
            println!(
                "| {label} | {} | {:.3} | {} | {} |",
                steps.len(),
                exact.difference(&truth, top)?[0],
                numbers(&from_exact),
                numbers(&from_truth)
            );
        }
    }
    Ok(())
}

/// What to do with the tests of a case.
#[derive(Clone, Copy, PartialEq)]
enum Task {
    Steps,
    Parts,
    Noise,
    Bias,
}

fn run<M: Law>(
    task: Task,
    set: &str,
    tests: &[Test],
    truth: M,
    fields: &[Fields],
) -> Result<(), Failure> {
    for &fields in fields {
        match task {
            Task::Parts => parts(set, tests, truth, fields)?,
            Task::Steps => study(set, tests, truth, fields, &schedules(tests[0].len()))?,
            Task::Bias => unreachable!("has its own data"),
            Task::Noise => study(set, tests, truth, fields, &thinnings(tests[0].len()))?,
        }
    }
    Ok(())
}

fn case(task: Task, name: &str, fields: &[Fields]) -> Result<(), Failure> {
    let pulls: &[u32] = if name.ends_with("45") {
        &[45]
    } else {
        &[30, 45, 60]
    };
    let angle = |pull: u32| 90.0 - f64::from(pull);
    if task == Task::Noise {
        for seed in 1..=3 {
            let set = format!("{name}-noise{seed}");
            let each = |folder: &str| {
                (pulls.iter())
                    .map(|&p| Test::measured(&format!("{folder}/dic{seed}/{p}"), angle(p)))
                    .collect::<Result<Vec<_>, _>>()
            };
            match name {
                "demo" => {
                    let folder = format!("demonstrator_bench_t6/dic/noise{seed}");
                    run(task, &set, &[Test::measured(&folder, 0.0)?], DEMO, fields)?;
                }
                "demo-fine" | "hole-fine" => {
                    let short = &name[..4];
                    let truth = if short == "demo" { DEMO } else { HOLE };
                    let folder = format!("load_steps/{short}_noise{seed}");
                    run(task, &set, &[Test::measured(&folder, 0.0)?], truth, fields)?;
                }
                "hill45" | "hill" => run(task, &set, &each("hill_dn")?, hill_truth(), fields)?,
                "yld2000" => run(task, &set, &each("yld2000_dn")?, YLD2000.rolling(), fields)?,
                other => return Err(format!("no noisy data for {other}").into()),
            }
        }
        return Ok(());
    }
    let each = |folder: &dyn Fn(u32) -> String| {
        (pulls.iter())
            .map(|&p| Test::exact(&folder(p), angle(p)))
            .collect::<Result<Vec<_>, _>>()
    };
    match name {
        "demo" => run(
            task,
            name,
            &[Test::exact("load_steps/demo_exact", 0.0)?],
            DEMO,
            fields,
        ),
        "hole" => run(
            task,
            name,
            &[Test::exact("load_steps/hole_exact", 0.0)?],
            HOLE,
            fields,
        ),
        "double" => {
            let tests = [Test::exact("load_steps/double_exact", 0.0)?];
            run(task, name, &tests, DOUBLE, fields)
        }
        "hill-axes" => {
            let tests = ([0, 45, 90].iter())
                .map(|&p| Test::exact(&format!("hill_dn/{p}_exact"), angle(p)))
                .collect::<Result<Vec<_>, _>>()?;
            run(task, name, &tests, hill_truth(), fields)
        }
        "hill45" | "hill" => {
            let tests = each(&|p| format!("load_steps/hill{p}_exact"))?;
            run(task, name, &tests, hill_truth(), fields)
        }
        "yld2000" => {
            let tests = each(&|p| format!("yld2000_dn/{p}_exact"))?;
            run(task, name, &tests, YLD2000.rolling(), fields)
        }
        other => Err(format!("unknown case {other}").into()),
    }
}

// ---------------------------------------------------------------------------- rule

/// Whether a value is on the wrong side of a threshold. Few steps are bad, whereas large
/// values of the other measures are.
fn flagged(measure: usize, value: f64, threshold: f64) -> bool {
    if measure == 0 {
        value < threshold
    } else {
        value > threshold
    }
}

/// From the tests with too few steps, with [`MARGIN`].
fn threshold(measure: usize, rows: &[Row]) -> f64 {
    let bad = rows
        .iter()
        .filter(|r| r.error > 1.0)
        .map(|r| r.measures[measure]);
    if measure == 0 {
        bad.fold(0.0, f64::max) / MARGIN
    } else {
        MARGIN * bad.fold(f64::INFINITY, f64::min)
    }
}

/// Tests above the limit, those of them which are missed, tests below half of it, and
/// those of them which are flagged.
fn judge(measure: usize, threshold: f64, rows: &[Row]) -> [usize; 4] {
    let mut out = [0; 4];
    for row in rows {
        let hit = flagged(measure, row.measures[measure], threshold);
        if row.error > 1.0 {
            out[0] += 1;
            out[1] += usize::from(!hit);
        } else if row.error < 0.5 {
            out[2] += 1;
            out[3] += usize::from(hit);
        }
    }
    out
}

fn read_rows(names: &[&str]) -> Result<Vec<Row>, Failure> {
    let mut out = Vec::new();
    for name in names {
        let path = stored().join(format!("{name}.csv"));
        let text = fs::read_to_string(&path)
            .map_err(|e| format!("{}: {e}; run `steps` or `noise` first", path.display()))?;
        for line in text.lines() {
            out.push(Row::parse(line).ok_or_else(|| format!("{}: {line}", path.display()))?);
        }
    }
    Ok(out)
}

fn rule() -> Result<(), Failure> {
    let set = read_rows(&[
        "demo-uniform",
        "demo-total",
        "hill45-total",
        "hill-uniform",
        "hill-total",
    ])?;
    let judged = [
        ("hole", vec!["hole-uniform", "hole-total"]),
        ("yld2000", vec!["yld2000-total"]),
        (
            "incremental",
            vec!["demo-incremental", "hill45-incremental", "hole-incremental"],
        ),
    ];
    let mut rows = Vec::new();
    for (name, files) in judged {
        rows.push((name, read_rows(&files)?));
    }
    println!(
        "| Measure | Threshold | Set on: missed, false alarms | {} |",
        rows.iter().map(|r| r.0).collect::<Vec<_>>().join(" | ")
    );
    println!("|---|---|---|{}", "---|".repeat(rows.len()));
    let thresholds: Vec<f64> = (0..MEASURES.len()).map(|m| threshold(m, &set)).collect();
    let text =
        |[bad, missed, good, alarms]: [usize; 4]| format!("{missed} of {bad}, {alarms} of {good}");
    for (m, (letter, what)) in MEASURES.iter().enumerate() {
        let results: Vec<_> = (rows.iter())
            .map(|(_, rows)| text(judge(m, thresholds[m], rows)))
            .collect();
        println!(
            "| {letter}, {what} | {:.3} | {} | {} |",
            thresholds[m],
            text(judge(m, thresholds[m], &set)),
            results.join(" | ")
        );
    }
    println!(
        "\nSecond rule: warn below {} steps, or if the result changes by more than {}%. With at least {} steps:\n\n| Data | Missed | False alarms | Error / estimate: median, largest |\n|---|---|---|---|",
        RULE[0], RULE[1], RULE[0]
    );
    for name in [
        "demo-uniform",
        "demo-total",
        "hill45-total",
        "hill-uniform",
        "hill-total",
        "hole-uniform",
        "hole-total",
        "yld2000-total",
        "double-uniform",
        "double-total",
        "hill-axes-uniform",
        "hill-axes-total",
        "demo-incremental",
        "hill45-incremental",
        "hole-incremental",
    ] {
        let mut rows = read_rows(&[name])?;
        rows.retain(|r| r.measures[0] >= RULE[0] && r.label != "all");
        let [bad, missed, good, alarms] = judge(7, RULE[1], &rows);
        let mut ratios: Vec<f64> = (rows.iter())
            .map(|r| r.error * LIMIT[0] / r.measures[7])
            .collect();
        println!(
            "| {name} | {missed} of {bad} | {alarms} of {good} | {:.2}, {:.2} |",
            percentile(&mut ratios, 0.5),
            percentile(&mut ratios, 1.0)
        );
    }
    println!("\nWith noise, all steps of the data; flagged by:\n");
    let mut files: Vec<_> = fs::read_dir(stored())?
        .flatten()
        .filter_map(|f| Some(f.path().file_stem()?.to_str()?.to_string()))
        .filter(|f| f.contains("-noise"))
        .collect();
    files.sort();
    println!(
        "| Data | Values: {} | Flagged by |\n|---|---|---|",
        MEASURES.map(|m| m.0).join(", ")
    );
    for file in files {
        for row in read_rows(&[&file])?.iter().filter(|r| r.label == "all") {
            let hits: Vec<_> = (0..MEASURES.len())
                .filter(|&m| flagged(m, row.measures[m], thresholds[m]))
                .map(|m| MEASURES[m].0)
                .collect();
            println!(
                "| {} {} | {} | {} |",
                row.set,
                row.fields,
                numbers(&row.measures),
                hits.join(" ")
            );
        }
    }
    Ok(())
}

/// Copies the CSV files below `source`, with the steps numbered again. `FGlob.csv` has one
/// line per step; every other file is kept as it is.
fn thin(source: &Path, output: &Path, steps: &[usize]) -> Result<(), Failure> {
    fs::create_dir_all(output)?;
    for entry in fs::read_dir(source)? {
        let from = entry?.path();
        let name = from.file_name().ok_or("no name")?;
        let step = from
            .file_stem()
            .and_then(|s| s.to_str()?.parse::<usize>().ok());
        if from.is_dir() {
            thin(&from, &output.join(name), steps)?;
        } else if name == "FGlob.csv" {
            let text = fs::read_to_string(&from)?;
            let lines: Vec<&str> = text.lines().collect();
            let kept: Vec<&str> = steps.iter().map(|&t| lines[t]).collect();
            fs::write(output.join(name), kept.join("\n") + "\n")?;
        } else if let Some(step) = step {
            if let Some(i) = steps.iter().position(|&t| t == step) {
                fs::copy(&from, output.join(format!("{i}.csv")))?;
            }
        } else {
            fs::copy(&from, output.join(name))?;
        }
    }
    Ok(())
}

fn main() -> Result<(), Failure> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let task = match args.first().map(String::as_str) {
        Some("steps") => Task::Steps,
        Some("parts") => Task::Parts,
        Some("noise") => Task::Noise,
        Some("rule") => return rule(),
        Some("bias") => Task::Bias,
        Some("thin") => {
            let [_, source, output, half] = args.as_slice() else {
                return Err("thin needs FOLDER OUTPUT even|odd".into());
            };
            let source = Path::new(source);
            let [even, odd] = halves(Force::from_csv(&source.join("FGlob.csv"))?.len());
            let steps = match half.as_str() {
                "even" => even,
                "odd" => odd,
                other => return Err(format!("{other} is not even or odd").into()),
            };
            return thin(source, Path::new(output), &steps);
        }
        _ => {
            return Err(
                "use steps, parts, noise, bias, rule or thin; see the top of examples/load_steps.rs"
                    .into(),
            );
        }
    };
    let name = args.get(1).ok_or("which case?")?;
    let mut fields = Vec::new();
    for arg in &args[2..] {
        let found = Fields::ALL.into_iter().find(|f| f.name() == arg);
        fields.push(found.ok_or_else(|| format!("unknown fields {arg}"))?);
    }
    if fields.is_empty() {
        fields = Fields::ALL.to_vec();
    }
    if task == Task::Bias {
        return match name.as_str() {
            "demo" | "hole" => bias(name, &fields),
            other => Err(format!("no exact displacements for {other}").into()),
        };
    }
    case(task, name, &fields)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn schedules_keep_the_last_step() {
        // The spacing of the history itself: every eighth step.
        let ramp: Vec<usize> = (1..=28).map(|i| 8 * i - 1).collect();
        assert_eq!(schedule(224, 28, 1.5, 0.0), ramp);
        // Even steps of the pull: the first of 8 is at an eighth, (j / 64)^1.5 = 1 / 8.
        assert_eq!(schedule(64, 8, 1.0, 0.0)[0], 15);
        for (_, steps) in schedules(224).iter().chain(&thinnings(224)) {
            assert_eq!(*steps.last().unwrap(), 223);
            assert!(steps.windows(2).all(|w| w[0] < w[1]));
        }
    }

    #[test]
    fn halves_share_only_the_last_step() {
        assert_eq!(halves(6), [vec![1, 3, 5], vec![0, 2, 4, 5]]);
        assert_eq!(halves(5), [vec![0, 2, 4], vec![1, 3, 4]]);
        assert_eq!(every(10, 4), [1, 5, 9]);
        assert_eq!(thinned(10, 20, 2), [14, 19]);
        assert_eq!(thinned(0, 3, 8), [0, 1, 2]);
    }

    #[test]
    fn strain_size_is_that_of_tension_and_turning_is_a_distance() {
        // Uniaxial tension at constant volume, and simple shear.
        assert!((size([-0.005, 0.01, 0.0]) - 0.01).abs() < 1e-15);
        assert!((size([0.0, 0.0, 0.01]) - 0.02 / 3.0_f64.sqrt()).abs() < 1e-15);
        let tension = |e: f64| [-0.5 * e, e, 0.0];
        assert!(off_line([0.0; 3], tension(0.3), tension(1.0)) < 1e-15);
        // Shear is at a right angle to tension in this measure.
        let turned = [-0.25, 0.5, 0.1];
        let expected = size([0.0, 0.0, 0.1]);
        assert!((off_line([0.0; 3], turned, tension(1.0)) - expected).abs() < 1e-15);
    }

    #[test]
    fn a_threshold_catches_every_test_it_was_set_on() {
        let row = |error: f64, value: f64| Row {
            set: String::new(),
            fields: String::new(),
            label: String::new(),
            error,
            measures: [10.0 / value, value, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        };
        let rows = [
            row(3.0, 5.0),
            row(1.5, 2.0),
            row(0.7, 1.9),
            row(0.2, 1.7),
            row(0.1, 0.5),
        ];
        assert_eq!(threshold(1, &rows), 1.6);
        assert_eq!(threshold(0, &rows), 6.25);
        assert_eq!(judge(1, 1.6, &rows), [2, 0, 2, 1]);
        assert_eq!(judge(0, 6.25, &rows), [2, 0, 2, 1]);
        let text = rows[0].text();
        assert_eq!(Row::parse(&text).unwrap().text(), text);
    }

    /// Tension which turns into shear, stronger towards one side, in equilibrium with the
    /// uniform field.
    fn turning_test(steps: usize) -> Test {
        let (ny, nx) = (12, 12);
        let mut coords = Coords::new(ny, nx);
        let mut deformation = GradientSeries {
            time_steps: Vec::new(),
            shape: (ny, nx),
        };
        for y in 0..ny {
            for x in 0..nx {
                coords.set_point(y, x, x as f64, y as f64);
                coords.area[[y, x]] = 1.5;
            }
        }
        for t in 1..=steps {
            let s = t as f64 / steps as f64;
            let mut f = Gradient2D::zeros(ny, nx);
            for y in 0..ny {
                for x in 0..nx {
                    let e = 0.02 * s * (0.4 + x as f64 / nx as f64);
                    let g = 0.02 * s * s * (0.2 + y as f64 / ny as f64);
                    f.set_point(y, x, [1.0 - 0.45 * e, g, 0.0, 1.0 + e]);
                }
            }
            deformation.time_steps.push(f);
        }
        let mut test = Test {
            coords,
            force: Force::new(steps),
            deformation,
            angle: 0.0,
        };
        // Without a force, the residual is the internal work.
        let work = test.problem().unwrap().evaluate(DEMO).unwrap().residuals;
        test.force = Force::from_vec(work);
        test
    }

    #[test]
    fn the_full_path_removes_the_path_error() {
        let tests = [turning_test(64)];
        let steps = every(64, 16);
        let coarse = identify(&all_kept(&tests, &steps), Fields::Uniform, &[DEMO]).unwrap();
        let error = |p: LudwikParams| p.difference(&DEMO, 0.02).unwrap()[0];
        assert!(error(coarse.params) > 1e-3, "{:?}", coarse.params);
        // The remaining steps are fewer, but exact.
        let full = identify_full_path(&tests, &steps, Fields::Uniform, coarse.params)
            .unwrap()
            .unwrap();
        assert!(error(full) < 1e-3 * error(coarse.params), "{full:?}");
    }

    #[test]
    fn spread_fields_give_the_same_residuals() {
        let test = turning_test(32);
        let steps = every(32, 4);
        for kind in [Fields::Total, Fields::Incremental] {
            // Few steps in the fields, the same path in both: the fields of the test with
            // few steps, at the stress of the one with all.
            let kept = test.kept(&steps);
            let mut coarse = kept.problem().unwrap();
            let mut generator =
                SensitivityFields::for_model(&coarse, &test.coords, kind.options()).unwrap();
            coarse
                .update_sensitivity_fields(&mut generator, DEMO)
                .unwrap();
            let every_step: Vec<usize> = (0..steps.len()).collect();
            let list = spread_all(&generator, &test.coords, &every_step, steps.len());
            let mut same = kept.problem().unwrap();
            same.set_virtual_fields(&list).unwrap();
            let other = ludwik(200.0, 400.0, 0.4);
            let expected = coarse.evaluate(other).unwrap().residuals;
            let found = same.evaluate(other).unwrap().residuals;
            for (a, b) in found.iter().zip(&expected) {
                assert!((a - b).abs() < 1e-5, "{a} {b}");
            }
            // Spread over all steps, the others have no residual.
            let mut full = test.problem().unwrap();
            full.set_virtual_fields(&spread_all(&generator, &test.coords, &steps, 32))
                .unwrap();
            let residuals = full.evaluate(other).unwrap().residuals;
            for (t, r) in residuals.chunks(3).enumerate() {
                // Incremental fields vanish at the first step.
                let first = usize::from(kind == Fields::Incremental);
                let kept = steps[first..].contains(&t);
                assert_eq!(r.iter().any(|r| *r != 0.0), kept, "step {t}");
            }
        }
    }

    #[test]
    fn measures_fall_with_more_steps() {
        let fine = [turning_test(64)];
        let coarse = all_kept(&fine, &every(64, 8));
        let [few, many] =
            [&coarse[..], &fine[..]].map(|t| measures(t, Fields::Uniform, DEMO, 0.02).unwrap());
        assert_eq!((few[0], many[0]), (8.0, 64.0));
        for i in 1..MEASURES.len() {
            assert!(
                few[i] > many[i],
                "{}: {} {}",
                MEASURES[i].0,
                few[i],
                many[i]
            );
        }
    }
}
