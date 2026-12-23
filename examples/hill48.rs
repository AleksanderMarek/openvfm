//! Hill48 in the fast path: timings, what synthetic tests identify, and the real test.
//!
//! ```text
//! cargo run --release --example hill48 -- bench
//! cargo run --release --example hill48 -- study [starts] [noise draws]
//! cargo run --release --example hill48 -- real [starts]
//! cargo run --release --example hill48 -- unloading [starts]
//! ```
//!
//! `unloading` fits the real test with Ludwik hardening and total fields, once for each
//! treatment of elastic steps of yielding points.
//!
//! # Synthetic tests
//! The strain is that of `full_data`, a von Mises specimen, for every material angle.
//! Its Hill48 stress, from the scalar reference, is not in equilibrium: the force which
//! balances the uniform virtual field does not balance any other. Force times virtual
//! displacement would therefore add a model error to sensitivity-based fields, and to
//! them only. Instead the external work of every field is the internal work of the true
//! stress, which is what the principle of virtual work gives for a real specimen. The
//! residuals `∫ (σ(p) - σ_true) : ε* dV` are those of a specimen in equilibrium with
//! this strain field. For the uniform field this is the synthetic force as before.
//!
//! Force noise enters as noise times the virtual displacement of the loaded edge, the
//! same noise for all fields. With strain noise the true stress comes from the exact
//! strain, and everything else, virtual fields included, from the noisy one.

use std::hint::black_box;
use std::path::Path;
use std::time::Instant;

use nalgebra::DMatrix;
use vfm_rust::constitutive::hardening::LinearHardening;
use vfm_rust::constitutive::hill_plasticity::HillPlasticity;
use vfm_rust::datasets::{Dataset, Measurements};
use vfm_rust::fast::{
    Bounds, Elasticity, FastError, FastModel, Fit, HillParams, LinearHardeningParams, LmOptions,
    LudwikParams, Parameters, Problem, SensitivityFields, SensitivityKind, SensitivityOptions,
    StressHistory, SwiftParams, Unloading, UpdateRule, YieldStresses, identify_tests,
    identify_tests_with_sensitivity,
};
use vfm_rust::{Force, GradientSeries, TimeSeries};

type Failure = Box<dyn std::error::Error>;
type LinearHill = HillParams<LinearHardeningParams>;
type LudwikHill = HillParams<LudwikParams>;

const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: 200_000.0,
    poisson_ratio: 0.3,
};
/// `[Y0, H, s22, s33, s12]`
const TRUTH: [f64; 5] = [180.0, 1500.0, 160.0, 210.0, 95.0];
/// Virtual fields: uniform, or sensitivity-based.
const FIELDS: [(&str, Option<SensitivityKind>); 3] = [
    ("uniform", None),
    ("total", Some(SensitivityKind::Total)),
    ("incremental", Some(SensitivityKind::Incremental)),
];

fn options(kind: SensitivityKind) -> SensitivityOptions {
    SensitivityOptions {
        kind,
        ..Default::default()
    }
}

/// Deterministic pseudo-random numbers.
struct Random(u64);

impl Random {
    /// From 0 to 1.
    fn uniform(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }

    fn normal(&mut self) -> f64 {
        let radius = (-2.0 * (1.0 - self.uniform()).ln()).sqrt();
        radius * (std::f64::consts::TAU * self.uniform()).cos()
    }

    /// Admissible parameters spread over the bounds, evenly in their logarithm.
    fn start<M: Parameters>(&mut self, bounds: &Bounds<M>) -> M {
        let (lower, upper) = (bounds.lower.values(), bounds.upper.values());
        loop {
            let mut values = lower;
            for (i, v) in values.as_mut().iter_mut().enumerate() {
                *v *= (upper[i] / lower[i]).powf(self.uniform());
            }
            let params = M::from_values(values);
            if params.is_admissible() {
                return params;
            }
        }
    }
}

/// Tests with or without sensitivity-based fields.
enum Tests<M> {
    Fixed(Vec<Problem>),
    Sensitivity(Vec<(Problem, SensitivityFields<M>)>),
}

impl<M: Parameters> Tests<M> {
    fn new(
        problems: Vec<Problem>,
        coords: &vfm_rust::Coords,
        kind: Option<SensitivityKind>,
    ) -> Result<Self, FastError> {
        let Some(kind) = kind else {
            return Ok(Self::Fixed(problems));
        };
        let with_fields = |problem: Problem| {
            let fields = SensitivityFields::for_model(&problem, coords, options(kind))?;
            Ok((problem, fields))
        };
        let tests: Result<_, FastError> = problems.into_iter().map(with_fields).collect();
        Ok(Self::Sensitivity(tests?))
    }

    fn identify(&mut self, start: M, bounds: &Bounds<M>) -> Result<Fit<M>, FastError> {
        let options = LmOptions {
            max_evaluations: 500,
            ..Default::default()
        };
        match self {
            Self::Fixed(tests) => identify_tests(tests, start, Some(bounds), &options),
            Self::Sensitivity(tests) => identify_tests_with_sensitivity(
                tests,
                start,
                Some(bounds),
                &options,
                UpdateRule::SELECTIVE,
            ),
        }
    }

    /// Singular values of the Jacobian with fields computed at `params`, for relative
    /// changes of the parameters and residuals over the largest work (its 30% mean).
    fn singular_values(&mut self, params: M) -> Result<(Vec<f64>, Vec<f64>), FastError> {
        let mut rows = Vec::new();
        let mut add = |problem: &Problem, scale: f64| -> Result<(), FastError> {
            for row in problem.evaluate(params)?.jacobian {
                let relative = row.as_ref().iter().zip(params.values().as_ref().to_vec());
                rows.extend(relative.map(|(d, p)| d * p * scale));
            }
            Ok(())
        };
        match self {
            Self::Fixed(tests) => {
                for problem in tests {
                    let model = FastModel::new(ELASTICITY, params)?;
                    let mut work = model.internal_work(problem.strain(), problem.fields())?;
                    work.sort_by(|a, b| b.abs().total_cmp(&a.abs()));
                    let count = (0.3 * work.len() as f64) as usize;
                    let mean = work[..count].iter().map(|w| w.abs()).sum::<f64>() / count as f64;
                    add(problem, 1.0 / mean)?;
                }
            }
            Self::Sensitivity(tests) => {
                for (problem, fields) in tests {
                    problem.update_sensitivity_fields(fields, params)?;
                    add(problem, 1.0)?;
                }
            }
        }
        let n = M::NAMES.len();
        let svd = DMatrix::from_row_slice(rows.len() / n, n, &rows).svd(false, true);
        let v_t = svd.v_t.ok_or(FastError::Empty)?;
        let weakest = v_t.row(n - 1).iter().copied().collect();
        Ok((svd.singular_values.iter().copied().collect(), weakest))
    }
}

// ------------------------------------------------------------------ synthetic tests

struct Synthetic {
    data: Measurements,
    /// True stress by angle.
    stress: Vec<(f64, TimeSeries)>,
}

impl Synthetic {
    fn new() -> Result<Self, Failure> {
        let data = Dataset::find("full_data")
            .ok_or("unknown dataset")?
            .load()?;
        let increments = data.strain.compute_increments();
        let [y0, h, s22, s33, s12] = TRUTH;
        let mut stress = Vec::new();
        for angle in [0.0, 45.0, 90.0] {
            let law = Box::new(LinearHardening {
                yield_stress_0: y0,
                hardening_modulus: h,
            });
            let others = YieldStresses { s22, s33, s12 };
            let model = HillPlasticity::new(200_000.0, 0.3, law, others, angle)?;
            let (mut history, _) = model.calc_stress_from_increments(&increments);
            for step in &mut history.time_steps {
                step.c11.mapv_inplace(|v| if v.is_nan() { 0.0 } else { v });
            }
            stress.push((angle, history));
        }
        Ok(Self { data, stress })
    }

    /// Tests at `angles` with noise on the force in N, and on strain.
    fn problems(
        &self,
        angles: &[f64],
        force_noise: f64,
        strain_noise: f64,
        random: &mut Random,
    ) -> Result<Vec<Problem>, FastError> {
        let fields = [self.data.uniform_gradient()];
        let mut out = Vec::new();
        for (angle, stress) in self.stress.iter().filter(|(a, _)| angles.contains(a)) {
            let force = (0..self.data.force.len()).map(|_| force_noise * random.normal());
            let force = Force::from_vec(force.collect());
            let mut noisy;
            let mut strain = &self.data.strain;
            if strain_noise > 0.0 {
                noisy = strain.clone();
                for step in &mut noisy.time_steps {
                    for grid in [&mut step.c11, &mut step.c22, &mut step.c12] {
                        grid.mapv_inplace(|v| v + strain_noise * random.normal());
                    }
                }
                strain = &noisy;
            }
            let area = &self.data.coords.area;
            let mut problem = Problem::small_strain(ELASTICITY, strain, &fields, area, &force)?
                .with_material_angle(*angle)?;
            problem.set_balanced_stress(stress)?;
            out.push(problem);
        }
        Ok(out)
    }
}

/// Mean and standard deviation of each parameter over the truth, in %.
fn scatter(found: &[LinearHill]) -> String {
    let count = found.len() as f64;
    let column = |i: usize| {
        let ratios: Vec<f64> = (found.iter())
            .map(|p| 100.0 * (p.values()[i] / TRUTH[i] - 1.0))
            .collect();
        let mean = ratios.iter().sum::<f64>() / count;
        let variance = ratios.iter().map(|r| (r - mean).powi(2)).sum::<f64>() / (count - 1.0);
        format!("{mean:+.2} ± {:.2}", variance.sqrt())
    };
    (0..5).map(column).collect::<Vec<_>>().join(" | ")
}

fn study(starts: usize, draws: usize) -> Result<(), Failure> {
    let synthetic = Synthetic::new()?;
    let coords = &synthetic.data.coords;
    let truth = LinearHill::from_values(TRUTH);
    let bounds = Bounds {
        lower: LinearHill::from_values([60.0, 100.0, 60.0, 60.0, 30.0]),
        upper: LinearHill::from_values([500.0, 8000.0, 500.0, 500.0, 300.0]),
    };
    println!("truth {TRUTH:?}, {starts} starts between");
    println!(
        "{:?} and {:?}",
        bounds.lower.values(),
        bounds.upper.values()
    );
    let cases: [&[f64]; 4] = [&[0.0], &[45.0], &[90.0], &[0.0, 45.0, 90.0]];
    for angles in cases {
        for (name, kind) in FIELDS {
            println!("\n## angles {angles:?}, {name} fields");
            let exact = synthetic.problems(angles, 0.0, 0.0, &mut Random(1))?;
            let mut tests = Tests::new(exact, coords, kind)?;
            let (singular, weakest) = tests.singular_values(truth)?;
            println!(
                "singular values {singular:.4?}, ratio {:.0}",
                singular[0] / singular[4]
            );
            println!("weakest direction {weakest:.2?}");

            // Every fit is counted: recovered within 1%, or where it ended.
            let mut random = Random(7);
            let (mut recovered, mut evaluations) = (0, Vec::new());
            for _ in 0..starts {
                let start = random.start(&bounds);
                let fit = tests.identify(start, &bounds)?;
                let error = (fit.params.values().iter().zip(TRUTH))
                    .fold(0.0_f64, |m, (p, t)| m.max((p / t - 1.0).abs()));
                evaluations.push(fit.evaluations + fit.field_updates);
                if error < 0.01 {
                    recovered += 1;
                    if !fit.converged {
                        println!("  within {error:.1e}, but not converged");
                    }
                    continue;
                }
                println!(
                    "  from {:.0?}: {:.1?}, SSR {:.2e}, {} + {}, converged {}, on bounds {:?}",
                    start.values(),
                    fit.params.values(),
                    fit.ssr,
                    fit.evaluations,
                    fit.field_updates,
                    fit.converged,
                    bounds.active(&fit.params)
                );
            }
            evaluations.sort_unstable();
            println!(
                "recovered from {recovered} of {starts} starts; evaluations and updates: \
                 median {}, most {}",
                evaluations[starts / 2],
                evaluations[starts - 1]
            );

            println!("error in %: {}", LinearHill::NAMES.join(" | "));
            for (what, force, strain) in [
                ("force 10 N", 10.0, 0.0),
                ("strain 20e-6", 0.0, 20e-6),
                ("strain 200e-6", 0.0, 200e-6),
            ] {
                let mut random = Random(11);
                let mut found = Vec::new();
                let (mut unconverged, mut limited) = (0, 0);
                for _ in 0..draws {
                    let noisy = synthetic.problems(angles, force, strain, &mut random)?;
                    let fit = Tests::new(noisy, coords, kind)?.identify(truth, &bounds)?;
                    unconverged += usize::from(!fit.converged);
                    limited += usize::from(!bounds.active(&fit.params).is_empty());
                    found.push(fit.params);
                }
                println!(
                    "  {what:13} {}   ({unconverged} not converged, {limited} on a bound)",
                    scatter(&found)
                );
            }
        }
    }
    Ok(())
}

// ------------------------------------------------------------------ the real test

struct Real {
    data: Measurements,
    deformation: GradientSeries,
    unloading: Unloading,
}

impl Real {
    fn load() -> Result<Self, Failure> {
        let folder = Path::new(env!("CARGO_MANIFEST_DIR")).join("data/dn45");
        Ok(Self {
            data: Measurements::from_folder(&folder)?,
            deformation: GradientSeries::from_folder(&folder.join("F"))?,
            unloading: Unloading::Elastic,
        })
    }

    fn problem(&self) -> Result<Problem, FastError> {
        let fields = [self.data.uniform_gradient()];
        let (area, force) = (&self.data.coords.area, &self.data.force);
        Problem::large_deformation(ELASTICITY, &self.deformation, &fields, area, force)?
            .with_unloading(self.unloading)
            .with_material_angle(45.0)
    }

    /// RMS of the force residual with the uniform field, in N, and internal over
    /// external work.
    fn force_error<M: Parameters>(&self, params: M) -> Result<(f64, Vec<f64>), FastError> {
        let residuals = self.problem()?.evaluate(params)?.residuals;
        let square: f64 = residuals.iter().map(|r| r * r).sum();
        let ratios = residuals.iter().zip(&self.data.force.values);
        Ok((
            (square / residuals.len() as f64).sqrt(),
            ratios.map(|(r, f)| 1.0 + r / f).collect(),
        ))
    }

    /// Fits from many starts, printed in order of the residual.
    fn fits<M: Parameters>(
        &self,
        law: &str,
        bounds: &Bounds<M>,
        starts: usize,
    ) -> Result<(), FastError> {
        println!("\n# Hill48 with {law}, {:?}", M::NAMES);
        println!(
            "bounds {:?} to {:?}",
            bounds.lower.values(),
            bounds.upper.values()
        );
        for (name, kind) in FIELDS {
            println!("## {name} fields");
            let mut tests = Tests::new(vec![self.problem()?], &self.data.coords, kind)?;
            let mut random = Random(3);
            let mut fits = Vec::new();
            for _ in 0..starts {
                fits.push(tests.identify(random.start(bounds), bounds)?);
            }
            fits.sort_by(|a, b| a.ssr.total_cmp(&b.ssr));
            for fit in &fits {
                println!(
                    "  {:.3?}, SSR {:.5e}, uniform-field RMS {:.1} N, {} + {}, converged {}, \
                     on bounds {:?}",
                    fit.params.values(),
                    fit.ssr,
                    self.force_error(fit.params)?.0,
                    fit.evaluations,
                    fit.field_updates,
                    fit.converged,
                    bounds.active(&fit.params)
                );
            }
            let best = fits[0].params;
            println!(
                "  best, internal / external {:.3?}",
                self.force_error(best)?.1
            );
            let (singular, weakest) = tests.singular_values(best)?;
            println!("  singular values there {singular:.4?}, weakest direction {weakest:.2?}");
        }
        Ok(())
    }
}

impl Real {
    /// How the settings of sensitivity-based fields, which are free choices, and the
    /// elastic load steps change the parameters. Three starts each.
    fn settings<M: Parameters>(&self, bounds: &Bounds<M>) -> Result<(), FastError> {
        println!("\n# Other settings, best of three starts");
        let mut cases = Vec::new();
        for kind in [SensitivityKind::Total, SensitivityKind::Incremental] {
            for (elements, perturbation) in [
                ([10, 10], 0.15),
                ([6, 6], 0.15),
                ([14, 14], 0.15),
                ([10, 10], 0.05),
                ([10, 10], 0.3),
            ] {
                cases.push(SensitivityOptions {
                    kind,
                    elements,
                    perturbation,
                    ..Default::default()
                });
            }
        }
        for options in cases {
            let problem = self.problem()?;
            let fields = SensitivityFields::for_model(&problem, &self.data.coords, options)?;
            let mut tests = Tests::Sensitivity(vec![(problem, fields)]);
            let mut random = Random(5);
            let mut fits = Vec::new();
            for _ in 0..3 {
                fits.push(tests.identify(random.start(bounds), bounds)?);
            }
            fits.sort_by(|a, b| a.ssr.total_cmp(&b.ssr));
            let same = |fit: &&Fit<M>| fit.ssr < 1.001 * fits[0].ssr;
            println!(
                "  {:?} {:?} dX {}: {:.1?}, {} of 3 starts, on bounds {:?}",
                options.kind,
                options.elements,
                options.perturbation,
                fits[0].params.values(),
                fits.iter().filter(same).count(),
                bounds.active(&fits[0].params)
            );
        }
        Ok(())
    }
}

fn isotropic(y0: f64, k: f64, n: f64) -> LudwikHill {
    HillParams {
        hardening: LudwikParams { y0, k, n },
        yield_stresses: YieldStresses::isotropic(y0),
    }
}

fn ludwik_bounds() -> Bounds<LudwikHill> {
    Bounds {
        lower: LudwikHill::from_values([80.0, 100.0, 0.1, 80.0, 80.0, 45.0]),
        upper: LudwikHill::from_values([300.0, 1500.0, 0.9, 300.0, 300.0, 180.0]),
    }
}

fn unloading(starts: usize) -> Result<(), Failure> {
    let mut real = Real::load()?;
    let bounds = ludwik_bounds();
    println!(
        "| Unloading | {} | RMS, N | Starts within 0.1% | After plastic, % | After yield, % |",
        LudwikHill::NAMES.join(" | ")
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|");
    for unloading in [
        Unloading::Elastic,
        Unloading::Hold,
        Unloading::Extrapolate,
        Unloading::HoldUntilYield,
    ] {
        real.unloading = unloading;
        let kind = Some(SensitivityKind::Total);
        let mut tests = Tests::new(vec![real.problem()?], &real.data.coords, kind)?;
        let mut random = Random(3);
        let mut fits = (0..starts)
            .map(|_| tests.identify(random.start(&bounds), &bounds))
            .collect::<Result<Vec<_>, _>>()?;
        fits.sort_by(|a, b| a.ssr.total_cmp(&b.ssr));
        let best = fits[0].params;
        let same = |fit: &&Fit<LudwikHill>| {
            let pairs = fit.params.values().into_iter().zip(best.values());
            fit.converged && pairs.into_iter().all(|(a, b)| (a / b - 1.0).abs() < 1e-3)
        };
        let count = real.problem()?.count_unloading(best)?;
        let part = |n: usize| 100.0 * n as f64 / count.plastic as f64;
        println!(
            "| {unloading:?} | {} | {:.1} | {} / {starts} | {:.1} | {:.1} |",
            best.values().map(|v| format!("{v:.3}")).join(" | "),
            real.force_error(best)?.0,
            fits.iter().filter(same).count(),
            part(count.unloading),
            part(count.elastic_after_yield)
        );
    }
    Ok(())
}

fn real(starts: usize) -> Result<(), Failure> {
    let real = Real::load()?;
    let problem = real.problem()?;
    println!(
        "{} points x {} steps",
        problem.strain().len(),
        problem.strain().ntime()
    );
    let (rms, ratios) = real.force_error(isotropic(164.0, 459.0, 0.43))?;
    println!("isotropic reference values: RMS {rms:.1} N, internal / external {ratios:.3?}");

    // Isotropic Ludwik: K and n at fixed Y0, over a range of Y0.
    let fixed = |y0: f64| -> Result<Fit<LudwikHill>, FastError> {
        let bounds = Bounds {
            lower: isotropic(y0, 10.0, 0.05),
            upper: isotropic(y0, 3000.0, 1.0),
        };
        let start = isotropic(y0, 459.0, 0.43);
        identify_tests(
            std::slice::from_ref(&problem),
            start,
            Some(&bounds),
            &LmOptions::default(),
        )
    };
    let mut best = fixed(164.0)?;
    for i in 0..=190 {
        let fit = fixed(20.0 + i as f64)?;
        if fit.ssr < best.ssr {
            best = fit;
        }
    }
    println!(
        "best isotropic fit, uniform field, Y0 to 1 MPa: {:?}, RMS {:.1} N",
        best.params.hardening,
        (best.ssr / real.data.force.len() as f64).sqrt()
    );

    let ludwik = ludwik_bounds();
    real.fits("Ludwik hardening", &ludwik, starts)?;
    real.settings(&ludwik)?;
    let swift = Bounds {
        lower: HillParams::<SwiftParams>::from_values([200.0, 1e-4, 0.05, 80.0, 80.0, 45.0]),
        upper: HillParams::<SwiftParams>::from_values([1500.0, 0.1, 0.9, 300.0, 300.0, 180.0]),
    };
    real.fits("Swift hardening", &swift, starts)?;
    Ok(())
}

// ------------------------------------------------------------------ timings

/// Minimum and median of repeated runs, after a few which do not count.
fn time<R>(name: &str, repeats: usize, mut f: impl FnMut() -> R) {
    let mut ms: Vec<f64> = (0..repeats + 3)
        .map(|_| {
            let start = Instant::now();
            black_box(f());
            start.elapsed().as_secs_f64() * 1e3
        })
        .skip(3)
        .collect();
    ms.sort_by(f64::total_cmp);
    println!("  {name:<44} {:>8.2} / {:>8.2}", ms[0], ms[ms.len() / 2]);
}

/// Everything for one model, each on small and large deformation.
fn bench_model<M: Parameters>(
    name: &str,
    data: &Measurements,
    deformation: &GradientSeries,
    params: M,
    start: M,
) -> Result<(), FastError> {
    println!("{name}");
    let uniform = [data.uniform_gradient()];
    let (area, zero) = (
        &data.coords.area,
        Force::from_vec(vec![0.0; data.force.len()]),
    );
    let small = || Problem::small_strain(ELASTICITY, &data.strain, &uniform, area, &zero);
    let large = || Problem::large_deformation(ELASTICITY, deformation, &uniform, area, &zero);
    let model = FastModel::new(ELASTICITY, params)?;
    let problem = small()?.with_material_angle(30.0)?;
    let mut stress = StressHistory::for_strain(problem.strain());
    time("stress, small strain", 40, || {
        model.stress_into(problem.strain(), &mut stress)
    });
    time("work and Jacobian, small strain", 40, || {
        problem.evaluate(params)
    });
    // One uniform field and one test do not determine Hill48, so its models get three
    // tests. The forces are those of the material itself.
    let angles: &[f64] = if M::NAMES.len() > 2 {
        &[0.0, 45.0, 90.0]
    } else {
        &[0.0]
    };
    let problems = || -> Result<Vec<Problem>, FastError> {
        let with_angle = |angle: &f64| {
            let mut problem = small()?.with_material_angle(*angle)?;
            let mut stress = StressHistory::for_strain(problem.strain());
            model.stress_into(problem.strain(), &mut stress)?;
            problem.set_balanced_stress(&stress.to_time_series(problem.strain()))?;
            Ok(problem)
        };
        angles.iter().map(with_angle).collect()
    };
    let lm = LmOptions::default();
    let converged = |yes: bool| if yes { "" } else { " (not converged)" };
    let fixed = problems()?;
    let run = || identify_tests(&fixed, start, None, &lm);
    let fit = run()?;
    let text = format!(
        "identify, {} tests, uniform, {} evaluations{}",
        angles.len(),
        fit.evaluations,
        converged(fit.converged)
    );
    time(&text, 8, run);
    for kind in [SensitivityKind::Total, SensitivityKind::Incremental] {
        let mut tests = Vec::new();
        for problem in problems()? {
            let fields = SensitivityFields::for_model(&problem, &data.coords, options(kind))?;
            tests.push((problem, fields));
        }
        let mut run =
            || identify_tests_with_sensitivity(&mut tests, start, None, &lm, UpdateRule::SELECTIVE);
        let fit = run()?;
        let text = format!(
            "identify, {} tests, {kind:?}, {} evaluations + {} updates{}",
            angles.len(),
            fit.evaluations,
            fit.field_updates,
            converged(fit.converged)
        );
        time(&text, 5, run);
    }
    let mut problem = large()?.with_material_angle(30.0)?;
    time("work and Jacobian, large deformation", 40, || {
        problem.evaluate(params)
    });
    let kind = SensitivityKind::Total;
    let mut fields = SensitivityFields::for_model(&problem, &data.coords, options(kind))?;
    time("update of all fields, large deformation", 15, || {
        problem.update_sensitivity_fields(&mut fields, params)
    });
    Ok(())
}

fn bench() -> Result<(), Failure> {
    let dataset = Dataset::find("full_data").ok_or("unknown dataset")?;
    let data = dataset.load()?;
    let f = dataset.load_deformation(&data)?;
    let linear = |y0, h| LinearHardeningParams { y0, h };
    let hill = |scale: f64| YieldStresses {
        s22: 160.0 * scale,
        s33: 210.0 * scale,
        s12: 95.0 * scale,
    };
    let swift = |k, epsilon_0, n| SwiftParams { k, epsilon_0, n };
    let ludwik = |y0, k, n| LudwikParams { y0, k, n };
    fn with<L>(hardening: L, yield_stresses: YieldStresses) -> HillParams<L> {
        HillParams {
            hardening,
            yield_stresses,
        }
    }
    for threads in [1, 4, 8] {
        println!("\n{threads} threads, minimum / median in ms");
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()?;
        pool.install(|| -> Result<(), FastError> {
            let (truth, start) = (linear(180.0, 1500.0), linear(120.0, 500.0));
            bench_model("von Mises, linear", &data, &f, truth, start)?;
            let start = linear(150.0, 1000.0);
            let (a, b) = (with(truth, hill(1.0)), with(start, hill(0.9)));
            bench_model("Hill48, linear", &data, &f, a, b)?;
            let (a, b) = (swift(530.0, 0.01, 0.23), swift(450.0, 0.012, 0.2));
            let (a, b) = (with(a, hill(1.0)), with(b, hill(0.9)));
            bench_model("Hill48, Swift", &data, &f, a, b)?;
            let (a, b) = (ludwik(164.0, 459.0, 0.43), ludwik(150.0, 400.0, 0.4));
            let (a, b) = (with(a, hill(1.0)), with(b, hill(0.9)));
            bench_model("Hill48, Ludwik", &data, &f, a, b)
        })?;
    }
    Ok(())
}

fn main() -> Result<(), Failure> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let number = |i: usize, default: usize| args.get(i).map_or(Ok(default), |a| a.parse());
    match args.first().map(String::as_str) {
        Some("bench") => bench(),
        Some("study") => study(number(1, 20)?, number(2, 20)?),
        Some("real") => real(number(1, 12)?),
        Some("unloading") => unloading(number(1, 8)?),
        _ => Err("use bench, study, real or unloading; see the top of examples/hill48.rs".into()),
    }
}
