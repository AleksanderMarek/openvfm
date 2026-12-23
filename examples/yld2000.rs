//! Yld2000-2D in the fast path: timings, what synthetic tests identify, and the real test.
//!
//! ```text
//! cargo run --release --example yld2000 -- bench [threads...]
//! cargo run --release --example yld2000 -- paper [threads...]
//! cargo run --release --example yld2000 -- study [starts] [threads]
//! cargo run --release --example yld2000 -- real [starts]
//! ```
//!
//! `paper` repeats the size of the problem in the 2019 paper, whose section
//! "Computational efficiency" gives times for MATLAB with a compiled stress update.
//!
//! The synthetic tests are made as in `examples/hill48.rs`: strain of `full_data`, stress
//! of the model itself, and external work from that stress for every field, as
//! equilibrium would give.
//!
//! Eight `alphas` and a hardening law are redundant by one (see `Yld2000Params`), so
//! there are two ways to identify them:
//!
//! - **curve known**: the hardening law is held, and all eight `alphas` are free;
//! - **curve free**: the law and `alpha_2..alpha_8` are free, and the law is the flow curve along
//!   the rolling direction.
//!
//! Results are compared by yield stress and r-value against angle, not one by one.

use std::hint::black_box;
use std::path::Path;
use std::time::Instant;

use nalgebra::DMatrix;
use ndarray::Array2;
use vfm_rust::constitutive::yld2000::Yld2000;
use vfm_rust::datasets::{Dataset, Measurements};
use vfm_rust::fast::{
    Bounds, Elasticity, FastError, FastModel, Fit, HillParams, LinearHardeningParams, LmOptions,
    LudwikParams, Parameters, Problem, SensitivityFields, SensitivityKind, SensitivityOptions,
    StressHistory, UpdateRule, YieldStresses, Yld2000Law, Yld2000Params, Yld2000Rolling,
    identify_tests, identify_tests_with_sensitivity,
};
use vfm_rust::{Coords, Force, GradientSeries, Tensor2D, TimeSeries, VirtualGradient};

type Failure = Box<dyn std::error::Error>;

const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: 200_000.0,
    poisson_ratio: 0.3,
};
/// DC04 steel, 2020 paper.
const DC04: Yld2000Params<LudwikParams> = Yld2000Params {
    hardening: LudwikParams {
        y0: 164.0,
        k: 459.0,
        n: 0.43,
    },
    alphas: [1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010],
};
/// BH340 steel, 2019 paper.
const BH340: Yld2000Params<LinearHardeningParams> = Yld2000Params {
    hardening: LinearHardeningParams {
        y0: 256.0,
        h: 855.0,
    },
    alphas: [1.11, 1.35, 1.21, 1.11, 1.07, 0.96, 1.21, 1.15],
};
const TOTAL: Option<SensitivityKind> = Some(SensitivityKind::Total);
const INCREMENTAL: Option<SensitivityKind> = Some(SensitivityKind::Incremental);

/// Deterministic pseudo-random numbers.
struct Random(u64);

impl Random {
    fn between(&mut self, low: f64, high: f64) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        low + (high - low) * (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }

    /// Eight values between 0.5 and 1.5.
    fn alphas(&mut self) -> [f64; 8] {
        std::array::from_fn(|_| self.between(0.5, 1.5))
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
        coords: &Coords,
        kind: Option<SensitivityKind>,
    ) -> Result<Self, FastError> {
        let Some(kind) = kind else {
            return Ok(Self::Fixed(problems));
        };
        let mut tests = Vec::new();
        for problem in problems {
            let options = SensitivityOptions {
                kind,
                ..Default::default()
            };
            let fields = SensitivityFields::for_model(&problem, coords, options)?;
            tests.push((problem, fields));
        }
        Ok(Self::Sensitivity(tests))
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

    /// Singular values and directions of the Jacobian with fields computed at `params`,
    /// for relative changes of the parameters which are not held by `bounds`.
    fn singular_values(
        &mut self,
        params: M,
        bounds: &Bounds<M>,
    ) -> Result<(Vec<f64>, DMatrix<f64>), FastError> {
        let values = params.values();
        let (lower, upper) = (bounds.lower.values(), bounds.upper.values());
        let free: Vec<usize> = (0..M::NAMES.len())
            .filter(|&i| lower[i] < upper[i])
            .collect();
        let mut rows = Vec::new();
        let mut add = |problem: &Problem| -> Result<(), FastError> {
            for row in problem.evaluate(params)?.jacobian {
                rows.extend(free.iter().map(|&i| row[i] * values[i]));
            }
            Ok(())
        };
        match self {
            Self::Fixed(tests) => tests.iter().try_for_each(&mut add)?,
            Self::Sensitivity(tests) => {
                for (problem, fields) in tests {
                    problem.update_sensitivity_fields(fields, params)?;
                    add(problem)?;
                }
            }
        }
        let n = free.len();
        let svd = DMatrix::from_row_slice(rows.len() / n, n, &rows).svd(false, true);
        let v_t = svd.v_t.ok_or(FastError::Empty)?;
        Ok((svd.singular_values.iter().copied().collect(), v_t))
    }
}

/// Strain, coordinates and the uniform field, with synthetic forces.
struct Specimen {
    strain: TimeSeries,
    coords: Coords,
    uniform: VirtualGradient,
}

impl Specimen {
    fn new() -> Result<Self, Failure> {
        let data = Dataset::find("full_data")
            .ok_or("unknown dataset")?
            .load()?;
        Ok(Self {
            uniform: data.uniform_gradient(),
            strain: data.strain,
            coords: data.coords,
        })
    }

    /// Every point split into 2 x 2, spread evenly down to `points`, and `steps` load
    /// steps from first to last.
    fn resized(&self, points: usize, steps: usize) -> Self {
        let (ny, nx) = self.strain.shape;
        let shape = (2 * ny, 2 * nx);
        let last = &self.strain.time_steps[self.strain.ntime() - 1];
        let mut total = 0;
        for i in 0..ny {
            total += (0..nx).filter(|&j| !last.is_nan_at(i, j)).count();
        }
        let total = 4 * total;
        // Points outside the specimen stay NaN, and so do those left out.
        let (mut seen, mut kept) = (0, Array2::from_elem(shape, false));
        for ((i, j), kept) in kept.indexed_iter_mut() {
            if !last.is_nan_at(i / 2, j / 2) {
                *kept = (seen + 1) * points / total > seen * points / total;
                seen += 1;
            }
        }
        let split = |a: &Array2<f64>| {
            Array2::from_shape_fn(shape, |at| {
                if kept[at] {
                    a[[at.0 / 2, at.1 / 2]]
                } else {
                    f64::NAN
                }
            })
        };
        let steps: Vec<Tensor2D> = (1..=steps)
            .map(|k| &self.strain.time_steps[k * self.strain.ntime() / steps - 1])
            .map(|e| Tensor2D::from_components(split(&e.c11), split(&e.c22), split(&e.c12)))
            .collect();
        let quarter = |a: &Array2<f64>, axis: usize| {
            // Between the first neighbours inside the specimen.
            let (di, dj) = if axis == 0 { (1, 0) } else { (0, 1) };
            let spacing = (0..ny - di)
                .flat_map(|i| (0..nx - dj).map(move |j| (i, j)))
                .map(|(i, j)| a[[i + di, j + dj]] - a[[i, j]])
                .find(|d| d.is_finite())
                .unwrap_or(f64::NAN);
            Array2::from_shape_fn(shape, |(i, j)| {
                let side = [i % 2, j % 2][axis] as f64 - 0.5;
                a[[i / 2, j / 2]] + 0.5 * side * spacing
            })
        };
        let area = self.coords.area.sum() / total as f64;
        let area = Array2::from_elem(shape, area * total as f64 / points as f64);
        Self {
            uniform: VirtualGradient::uniform_tension(
                shape,
                steps.len(),
                self.coords.calc_roi_height(),
            ),
            coords: Coords::from_arrays(
                quarter(&self.coords.x, 1),
                quarter(&self.coords.y, 0),
                area,
            ),
            strain: TimeSeries {
                time_steps: steps,
                shape,
            },
        }
    }

    /// Tests at `angles` for a material `truth`.
    fn problems<M: Parameters>(&self, angles: &[f64], truth: M) -> Result<Vec<Problem>, FastError> {
        let zero = Force::from_vec(vec![0.0; self.strain.ntime()]);
        let fields = std::slice::from_ref(&self.uniform);
        let area = &self.coords.area;
        let model = FastModel::new(ELASTICITY, truth)?;
        let mut out = Vec::new();
        for angle in angles {
            let mut problem = Problem::small_strain(ELASTICITY, &self.strain, fields, area, &zero)?
                .with_material_angle(*angle)?;
            let mut stress = StressHistory::for_strain(problem.strain());
            model.stress_into(problem.strain(), &mut stress)?;
            problem.set_balanced_stress(&stress.to_time_series(problem.strain()))?;
            out.push(problem);
        }
        Ok(out)
    }
}

// ------------------------------------------------------------------ timings

/// Minimum and median of repeated runs, after one which does not count.
fn time<R>(name: &str, repeats: usize, mut f: impl FnMut() -> R) -> f64 {
    let mut ms: Vec<f64> = (0..=repeats)
        .map(|_| {
            let start = Instant::now();
            black_box(f());
            start.elapsed().as_secs_f64() * 1e3
        })
        .skip(1)
        .collect();
    ms.sort_by(f64::total_cmp);
    println!("  {name:<58} {:>8.2} / {:>8.2}", ms[0], ms[ms.len() / 2]);
    ms[0]
}

/// All timings of one model. Identification uses small strain and tests at `angles`.
fn bench_model<M: Parameters>(
    name: &str,
    specimen: &Specimen,
    deformation: &GradientSeries,
    angles: &[f64],
    truth: M,
    start: M,
    bounds: &Bounds<M>,
) -> Result<(), FastError> {
    println!("{name}");
    let problem = specimen.problems(&[30.0], truth)?.remove(0);
    let model = FastModel::new(ELASTICITY, truth)?;
    let mut stress = StressHistory::for_strain(problem.strain());
    time("stress, small strain", 40, || {
        model.stress_into(problem.strain(), &mut stress)
    });
    time("work, small strain", 40, || {
        model.internal_work(problem.strain(), problem.fields())
    });
    time("work and Jacobian, small strain", 40, || {
        problem.evaluate(truth)
    });
    let zero = Force::from_vec(vec![0.0; specimen.strain.ntime()]);
    let fields = std::slice::from_ref(&specimen.uniform);
    let area = &specimen.coords.area;
    let mut large = Problem::large_deformation(ELASTICITY, deformation, fields, area, &zero)?
        .with_material_angle(30.0)?;
    time("work and Jacobian, large deformation", 40, || {
        large.evaluate(truth)
    });
    let options = SensitivityOptions::default();
    let mut fields = SensitivityFields::for_model(&large, &specimen.coords, options)?;
    time("update of all fields, large deformation", 15, || {
        large.update_sensitivity_fields(&mut fields, truth)
    });
    for (fields, kind) in [("uniform", None), ("total", TOTAL)] {
        let mut tests = Tests::new(specimen.problems(angles, truth)?, &specimen.coords, kind)?;
        let fit = tests.identify(start, bounds)?;
        let text = format!(
            "identify, {} tests, {fields}, {} evaluations + {} updates{}",
            angles.len(),
            fit.evaluations,
            fit.field_updates,
            if fit.converged { "" } else { ", not converged" }
        );
        time(&text, 4, || tests.identify(start, bounds));
    }
    Ok(())
}

fn in_pools(
    threads: &[usize],
    f: impl Fn() -> Result<(), FastError> + Sync,
) -> Result<(), Failure> {
    for &threads in threads {
        println!("\n{threads} threads, minimum / median in ms");
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()?;
        pool.install(&f)?;
    }
    Ok(())
}

/// Between a third and three times `params`.
fn around<M: Parameters>(params: M) -> Bounds<M> {
    let scaled = |c: f64| {
        let mut values = params.values();
        values.as_mut().iter_mut().for_each(|v| *v *= c);
        M::from_values(values)
    };
    Bounds {
        lower: scaled(1.0 / 3.0),
        upper: scaled(3.0),
    }
}

fn bench(threads: &[usize]) -> Result<(), Failure> {
    let dataset = Dataset::find("full_data").ok_or("unknown dataset")?;
    let deformation = dataset.load_deformation(&dataset.load()?)?;
    let specimen = Specimen::new()?;
    let linear = |y0, h| LinearHardeningParams { y0, h };
    let ludwik = |y0, k, n| LudwikParams { y0, k, n };
    fn hill<L>(hardening: L, scale: f64) -> HillParams<L> {
        HillParams {
            hardening,
            yield_stresses: YieldStresses {
                s22: 160.0 * scale,
                s33: 210.0 * scale,
                s12: 95.0 * scale,
            },
        }
    }
    let start_alphas = [0.9, 0.9, 1.0, 1.0, 1.05, 1.0, 0.9, 0.9];
    let three = [0.0, 45.0, 90.0];
    in_pools(threads, || {
        let (specimen, f) = (&specimen, &deformation);
        let (truth, start) = (linear(180.0, 1500.0), linear(120.0, 500.0));
        let limits = |p: f64| linear(180.0 * p, 1500.0 * p);
        let wide = Bounds {
            lower: limits(0.1),
            upper: limits(10.0),
        };
        bench_model(
            "von Mises, linear",
            specimen,
            f,
            &[0.0],
            truth,
            start,
            &wide,
        )?;
        let (truth, start) = (hill(truth, 1.0), hill(linear(150.0, 1000.0), 0.9));
        // Narrow enough to stay convex.
        let bounds = |truth: Bounds<_>| truth;
        let b = bounds(around(truth));
        bench_model("Hill48, linear", specimen, f, &three, truth, start, &b)?;
        let truth = hill(ludwik(164.0, 459.0, 0.43), 1.0);
        let start = hill(ludwik(150.0, 400.0, 0.4), 0.9);
        let mut b = around(truth);
        b.upper.hardening.n = 1.0;
        bench_model("Hill48, Ludwik", specimen, f, &three, truth, start, &b)?;

        let truth = Yld2000Params::<_, 6> {
            hardening: linear(180.0, 1500.0),
            alphas: DC04.alphas,
        };
        let start = Yld2000Params::<_, 6> {
            hardening: linear(150.0, 1000.0),
            alphas: start_alphas,
        };
        let (truth, start) = (truth.rolling(), start.rolling());
        let b = around(truth);
        bench_model(
            "Yld2000, a = 6, linear",
            specimen,
            f,
            &three,
            truth,
            start,
            &b,
        )?;
        let start = Yld2000Params::<_, 6> {
            hardening: ludwik(150.0, 400.0, 0.4),
            alphas: start_alphas,
        };
        let (truth, start) = (DC04.rolling(), start.rolling());
        let mut b = around(truth);
        b.upper.hardening.n = 1.0;
        bench_model(
            "Yld2000, a = 6, Ludwik",
            specimen,
            f,
            &three,
            truth,
            start,
            &b,
        )?;
        let eight = |p: Yld2000Rolling<LudwikParams, 6>| Yld2000Rolling::<_, 8> {
            hardening: p.hardening,
            others: p.others,
        };
        let b = Bounds {
            lower: eight(b.lower),
            upper: eight(b.upper),
        };
        let (truth, start) = (eight(truth), eight(start));
        bench_model(
            "Yld2000, a = 8, Ludwik",
            specimen,
            f,
            &three,
            truth,
            start,
            &b,
        )
    })
}

/// The problem of the 2019 paper: one test at 45 degrees, linear hardening, 27 load steps,
/// starts between 50% and 200% of the truth, which are also the bounds.
fn paper(threads: &[usize]) -> Result<(), Failure> {
    let specimen = Specimen::new()?;
    // The grid used for Yld2000-2D, and the full one.
    for points in [20_024, 57_392] {
        let specimen = specimen.resized(points, 27);
        in_pools(threads, || {
            let problem = specimen.problems(&[45.0], BH340)?.remove(0);
            println!(
                "{} points x {} steps",
                problem.strain().len(),
                problem.strain().ntime()
            );
            let model = FastModel::new(ELASTICITY, BH340)?;
            let mut stress = StressHistory::for_strain(problem.strain());
            time("stress reconstruction", 20, || {
                model.stress_into(problem.strain(), &mut stress)
            });
            let truth = BH340.rolling();
            time("work and Jacobian", 20, || problem.evaluate(truth));
            let bounds = {
                let scaled = |c: f64| {
                    let values = truth.values().map(|v| c * v);
                    Yld2000Rolling::<LinearHardeningParams>::from_values(values)
                };
                Bounds {
                    lower: scaled(0.25),
                    upper: scaled(4.0),
                }
            };
            let mut random = Random(5);
            for which in 1..=2 {
                let start = Yld2000Params::<LinearHardeningParams, 6>::from_values(
                    BH340.values().map(|v| v * random.between(0.5, 2.0)),
                );
                for (name, kind) in [
                    ("uniform", None),
                    ("total", TOTAL),
                    ("incremental", INCREMENTAL),
                ] {
                    let problems = specimen.problems(&[45.0], BH340)?;
                    let mut tests = Tests::new(problems, &specimen.coords, kind)?;
                    let fit = tests.identify(start.rolling(), &bounds)?;
                    let error = Difference::new(fit.params.full(), BH340)?;
                    let text = format!(
                        "identify from start {which}, {name}, {} + {}",
                        fit.evaluations, fit.field_updates
                    );
                    time(&text, 3, || tests.identify(start.rolling(), &bounds));
                    println!("    converged {}, {error}", fit.converged);
                }
            }
            Ok(())
        })?;
    }
    Ok(())
}

// ------------------------------------------------------------------ comparison

/// Angles from the rolling direction.
fn angles() -> impl Iterator<Item = f64> {
    (0..=18).map(|i| 5.0 * f64::from(i))
}

/// Largest differences between two materials.
struct Difference {
    /// Of the initial yield stress in tension at any angle, relative.
    tension: f64,
    /// Of the r-value at any angle.
    lankford: f64,
    /// Of the biaxial yield stress, relative, and of the biaxial strain ratio.
    biaxial: [f64; 2],
    /// Of a single value of the parameters, relative, at the scale of the rolling
    /// direction.
    parameter: f64,
}

impl Difference {
    fn new<L: Yld2000Law>(
        found: Yld2000Params<L>,
        truth: Yld2000Params<L>,
    ) -> Result<Self, FastError> {
        let (found, truth) = (found.rolling().full(), truth.rolling().full());
        let (a, b) = (found.criterion()?, truth.criterion()?);
        // The first value of both laws used here is the initial yield stress.
        let scale = found.values()[0] / truth.values()[0];
        let ratio = |a: f64, b: f64| (scale * a / b - 1.0).abs();
        let mut out = Self {
            tension: 0.0,
            lankford: 0.0,
            biaxial: [
                ratio(a.biaxial().0, b.biaxial().0),
                (a.biaxial().1 - b.biaxial().1).abs(),
            ],
            parameter: 0.0,
        };
        for angle in angles() {
            out.tension = out.tension.max(ratio(
                a.yield_stress_ratio(angle),
                b.yield_stress_ratio(angle),
            ));
            out.lankford = out
                .lankford
                .max((a.lankford(angle) - b.lankford(angle)).abs());
        }
        for (a, b) in found.values().as_ref().iter().zip(truth.values().as_ref()) {
            out.parameter = out.parameter.max((a / b - 1.0).abs());
        }
        Ok(out)
    }

    /// Same yield stress within 1% and r-values within 0.02 in tension.
    fn is_small(&self) -> bool {
        self.tension < 0.01 && self.lankford < 0.02
    }
}

impl std::fmt::Display for Difference {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "yield {:.2}%, r {:.3}, biaxial {:.2}% and {:.3}, parameters {:.1}%",
            100.0 * self.tension,
            self.lankford,
            100.0 * self.biaxial[0],
            self.biaxial[1],
            100.0 * self.parameter
        )
    }
}

// ------------------------------------------------------------------ synthetic tests

/// Random starts for one way to identify one material.
struct Case<M> {
    name: String,
    bounds: Bounds<M>,
    starts: Vec<M>,
}

impl<M: Parameters> Case<M> {
    fn run<L: Yld2000Law>(
        &self,
        specimen: &Specimen,
        truth: Yld2000Params<L>,
        parameters: M,
        full: impl Fn(M) -> Yld2000Params<L>,
    ) -> Result<(), FastError> {
        let sets: [&[f64]; 3] = [&[45.0], &[30.0, 45.0, 60.0], &[0.0, 45.0, 90.0]];
        for angles in sets {
            for (fields, kind) in [("uniform", None), ("total", TOTAL)] {
                println!("\n## {}, tests at {angles:?}, {fields} fields", self.name);
                let problems = specimen.problems(angles, truth)?;
                let mut tests = Tests::new(problems, &specimen.coords, kind)?;
                let (singular, directions) = tests.singular_values(parameters, &self.bounds)?;
                let count = singular.len();
                let relative: Vec<f64> = singular.iter().map(|s| singular[0] / s).collect();
                println!("largest over each singular value {relative:.0?}");
                let weakest: Vec<f64> = directions.row(count - 1).iter().copied().collect();
                println!("weakest direction {weakest:.2?}");
                // Same material; all parameters within 1%; neither.
                let (mut same, mut exact, mut evaluations) = (0, 0, Vec::new());
                for start in &self.starts {
                    let fit = tests.identify(*start, &self.bounds)?;
                    let error = Difference::new(full(fit.params), truth)?;
                    evaluations.push(fit.evaluations + fit.field_updates);
                    same += usize::from(error.is_small());
                    exact += usize::from(error.parameter < 0.01);
                    if !error.is_small() || !fit.converged {
                        println!(
                            "  {:.3?}, SSR {:.2e}, {} + {}, converged {}, {:?}: {error}",
                            full(fit.params).values(),
                            fit.ssr,
                            fit.evaluations,
                            fit.field_updates,
                            fit.converged,
                            self.bounds.active(&fit.params),
                        );
                    }
                }
                evaluations.sort_unstable();
                println!(
                    "same material from {same} of {n} starts, every parameter from {exact}; \
                     evaluations and updates: median {}, most {}",
                    evaluations[evaluations.len() / 2],
                    evaluations[evaluations.len() - 1],
                    n = self.starts.len()
                );
            }
        }
        Ok(())
    }
}

/// Both ways for one material. `law` gives a random law within 50% and 200%.
fn study_material<L: Yld2000Law>(
    name: &str,
    specimen: &Specimen,
    truth: Yld2000Params<L>,
    starts: usize,
    limits: Bounds<L>,
    mut law: impl FnMut(&mut Random) -> L,
) -> Result<(), FastError> {
    let mut random = Random(7);
    let alphas: Vec<[f64; 8]> = (0..starts).map(|_| random.alphas()).collect();
    let known = |alphas| Yld2000Params {
        hardening: truth.hardening,
        alphas,
    };
    let case = Case {
        name: format!("{name}, curve known"),
        bounds: Bounds {
            lower: known([0.5; 8]),
            upper: known([1.5; 8]),
        },
        starts: alphas.iter().map(|a| known(*a)).collect(),
    };
    case.run(specimen, truth, truth, |p| p)?;
    let free = |hardening, value| Yld2000Rolling {
        hardening,
        others: [value; 7],
    };
    let case = Case {
        name: format!("{name}, curve free"),
        bounds: Bounds {
            lower: free(limits.lower, 0.3),
            upper: free(limits.upper, 3.0),
        },
        starts: (alphas.iter())
            .map(|a| Yld2000Rolling {
                hardening: law(&mut random),
                ..known(*a).rolling()
            })
            .collect(),
    };
    case.run(specimen, truth, truth.rolling(), |p| p.full())
}

fn study(starts: usize) -> Result<(), Failure> {
    // Fewer points for speed; there is no noise to average.
    let specimen = Specimen::new()?.resized(6000, 50);
    println!("{starts} starts, alphas between 0.5 and 1.5, laws 50% to 200% of the truth");
    let ludwik = |y0, k, n| LudwikParams { y0, k, n };
    let limits = Bounds {
        lower: ludwik(50.0, 100.0, 0.1),
        upper: ludwik(500.0, 1500.0, 1.0),
    };
    study_material("DC04", &specimen, DC04, starts, limits, |random| {
        ludwik(
            164.0 * random.between(0.5, 2.0),
            459.0 * random.between(0.5, 2.0),
            0.43 * random.between(0.5, 2.0),
        )
    })?;
    let linear = |y0, h| LinearHardeningParams { y0, h };
    let limits = Bounds {
        lower: linear(50.0, 100.0),
        upper: linear(800.0, 4000.0),
    };
    study_material("BH340", &specimen, BH340, starts, limits, |random| {
        linear(
            256.0 * random.between(0.5, 2.0),
            855.0 * random.between(0.5, 2.0),
        )
    })?;
    Ok(())
}

// ------------------------------------------------------------------ the real test

struct Real {
    data: Measurements,
    deformation: GradientSeries,
}

impl Real {
    fn problem(&self) -> Result<Problem, FastError> {
        let fields = [self.data.uniform_gradient()];
        let (area, force) = (&self.data.coords.area, &self.data.force);
        Problem::large_deformation(ELASTICITY, &self.deformation, &fields, area, force)?
            .with_material_angle(45.0)
    }

    /// RMS of the force residual with the uniform field, in N.
    fn force_error<M: Parameters>(&self, params: M) -> Result<f64, FastError> {
        let evaluation = self.problem()?.evaluate(params)?;
        Ok((evaluation.ssr() / evaluation.residuals.len() as f64).sqrt())
    }

    fn fits<M: Parameters>(
        &self,
        name: &str,
        bounds: &Bounds<M>,
        starts: &[M],
        full: impl Fn(M) -> Yld2000Params<LudwikParams>,
    ) -> Result<(), FastError> {
        for (fields, kind) in [("total", TOTAL), ("uniform", None)] {
            println!("\n## {name}, {fields} fields");
            let mut tests = Tests::new(vec![self.problem()?], &self.data.coords, kind)?;
            let mut fits = Vec::new();
            for start in starts {
                fits.push(tests.identify(*start, bounds)?);
            }
            fits.sort_by(|a, b| a.ssr.total_cmp(&b.ssr));
            for fit in &fits {
                let params = full(fit.params);
                println!(
                    "  {:.3?} {:.3?}, SSR {:.4e}, RMS {:.1} N, {} + {}, converged {}, on bounds {:?}",
                    params.hardening.values_ludwik(),
                    params.alphas,
                    fit.ssr,
                    self.force_error(fit.params)?,
                    fit.evaluations,
                    fit.field_updates,
                    fit.converged,
                    bounds.active(&fit.params)
                );
            }
            print_directions("best", full(fits[0].params))?;
            println!(
                "against the dogbone tests: {}",
                Difference::new(full(fits[0].params), DC04)?
            );
            let (singular, directions) = tests.singular_values(fits[0].params, bounds)?;
            let relative: Vec<f64> = singular.iter().map(|s| singular[0] / s).collect();
            println!("largest over each singular value {relative:.0?}");
            let weakest = directions.row(singular.len() - 1);
            let weakest: Vec<f64> = weakest.iter().copied().collect();
            println!("weakest direction {weakest:.2?}");
        }
        Ok(())
    }
}

trait LudwikValues {
    fn values_ludwik(&self) -> [f64; 3];
}

impl LudwikValues for LudwikParams {
    fn values_ludwik(&self) -> [f64; 3] {
        [self.y0, self.k, self.n]
    }
}

/// Yield stress at 0.2% plastic strain in MPa, and r-value, every 15 degrees.
fn print_directions(name: &str, params: Yld2000Params<LudwikParams>) -> Result<(), FastError> {
    let criterion: Yld2000 = params.criterion()?;
    let LudwikParams { y0, k, n } = params.hardening;
    let curve = y0 + k * 0.002_f64.powf(n);
    let every = || (0..=6).map(|i| 15.0 * f64::from(i));
    let stress: Vec<f64> = every()
        .map(|angle| curve * criterion.yield_stress_ratio(angle))
        .collect();
    let r: Vec<f64> = every().map(|angle| criterion.lankford(angle)).collect();
    let (biaxial, ratio) = criterion.biaxial();
    println!(
        "{name}: yield stress {stress:.1?}, r {r:.2?}, biaxial {:.1}, {ratio:.2}",
        curve * biaxial
    );
    Ok(())
}

fn real(starts: usize) -> Result<(), Failure> {
    let folder = Path::new(env!("CARGO_MANIFEST_DIR")).join("data/dn45");
    let real = Real {
        data: Measurements::from_folder(&folder)?,
        deformation: GradientSeries::from_folder(&folder.join("F"))?,
    };
    print_directions("dogbone and bulge tests, 2020 paper", DC04)?;
    println!("RMS of the force there {:.1} N", real.force_error(DC04)?);
    let published = Yld2000Params {
        alphas: [1.120, 0.979, 0.913, 0.900, 0.930, 1.067, 1.009, 0.857],
        ..DC04
    };
    print_directions("three notched tests, 2020 paper", published)?;
    println!(
        "RMS of the force there {:.1} N",
        real.force_error(published)?
    );

    let mut random = Random(3);
    let alphas: Vec<[f64; 8]> = (0..starts).map(|_| random.alphas()).collect();
    let known = |alphas| Yld2000Params { alphas, ..DC04 };
    let rolling = |hardening, value| Yld2000Rolling::<LudwikParams, 6> {
        hardening,
        others: [value; 7],
    };
    let starts: Vec<_> = alphas.iter().map(|a| known(*a)).collect();
    let with_curve: Vec<_> = (starts.iter())
        .map(|p| Yld2000Rolling {
            hardening: DC04.hardening,
            ..p.rolling()
        })
        .collect();
    // As in the paper: seven values, with the curve along the rolling direction.
    let bounds = Bounds {
        lower: rolling(DC04.hardening, 0.3),
        upper: rolling(DC04.hardening, 3.0),
    };
    let name = "curve along the rolling direction known";
    real.fits(name, &bounds, &with_curve, |p| p.full())?;
    let bounds = Bounds {
        lower: known([0.5; 8]),
        upper: known([1.5; 8]),
    };
    real.fits("curve known, scale free", &bounds, &starts, |p| p)?;
    Ok(())
}

fn main() -> Result<(), Failure> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let numbers: Vec<usize> = (args.iter().skip(1))
        .map(|a| a.parse())
        .collect::<Result<_, _>>()?;
    let number = |i: usize, default: usize| numbers.get(i).copied().unwrap_or(default);
    let threads = if numbers.is_empty() {
        &[1, 4, 8]
    } else {
        numbers.as_slice()
    };
    match args.first().map(String::as_str) {
        Some("bench") => bench(threads),
        Some("paper") => paper(threads),
        Some("study") => {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(number(1, 3))
                .build()?;
            // The error type cannot leave the pool.
            pool.install(|| study(number(0, 20)).map_err(|e| e.to_string()))?;
            Ok(())
        }
        Some("real") => real(number(0, 12)),
        _ => Err("use bench, paper, study or real; see the top of examples/yld2000.rs".into()),
    }
}
