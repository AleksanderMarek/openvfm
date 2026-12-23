//! Yld2000-2D in the fast path: against the scalar reference and differences.

use std::sync::OnceLock;

use ndarray::{Array2, s};
use vfm_rust::constitutive::Unloading;
use vfm_rust::constitutive::hardening::{
    Hardening, LinearHardening, LudwikHardening, SwiftHardening,
};
use vfm_rust::constitutive::yld2000::{Yld2000, Yld2000Plasticity};
use vfm_rust::datasets::Dataset;
use vfm_rust::fast::{
    Backend, Bounds, Elasticity, FastError, FastModel, LinearHardeningParams, LmOptions,
    LudwikParams, PackedStrain, Parameters, Problem, SensitivityFields, SensitivityOptions,
    StressHistory, SwiftParams, UpdateRule, Yld2000Law, Yld2000Params, Yld2000Rolling,
    identify_tests, identify_tests_with_sensitivity,
};
use vfm_rust::kinematics::log_strain;
use vfm_rust::{Coords, Force, Gradient2D, GradientSeries, Tensor2D, TimeSeries, VirtualGradient};

const E: f64 = 200_000.0;
const NU: f64 = 0.3;
const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: E,
    poisson_ratio: NU,
};
const LINEAR: LinearHardeningParams = LinearHardeningParams {
    y0: 256.0,
    h: 855.0,
};
const SWIFT: SwiftParams = SwiftParams {
    k: 530.0,
    epsilon_0: 0.01,
    n: 0.23,
};
const LUDWIK: LudwikParams = LudwikParams {
    y0: 164.0,
    k: 459.0,
    n: 0.43,
};
/// DC04 of the 2020 paper, the 2019 paper, and a strongly anisotropic set.
const SETS: [[f64; 8]; 3] = [
    [1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010],
    [1.11, 1.35, 1.21, 1.11, 1.07, 0.96, 1.21, 1.15],
    [0.6, 1.4, 0.9, 1.3, 0.7, 1.2, 0.55, 1.45],
];

/// A law in the scalar reference.
trait Scalar: Yld2000Law {
    fn scalar(&self) -> Box<dyn Hardening>;
}

impl Scalar for LinearHardeningParams {
    fn scalar(&self) -> Box<dyn Hardening> {
        Box::new(LinearHardening {
            yield_stress_0: self.y0,
            hardening_modulus: self.h,
        })
    }
}

impl Scalar for SwiftParams {
    fn scalar(&self) -> Box<dyn Hardening> {
        Box::new(SwiftHardening {
            k: self.k,
            epsilon_0: self.epsilon_0,
            n: self.n,
        })
    }
}

impl Scalar for LudwikParams {
    fn scalar(&self) -> Box<dyn Hardening> {
        Box::new(LudwikHardening {
            yield_stress_0: self.y0,
            hardening_modulus: self.k,
            n: self.n,
        })
    }
}

fn yld<L, const A: usize>(hardening: L, alphas: [f64; 8]) -> Yld2000Params<L, A> {
    Yld2000Params { hardening, alphas }
}

struct Data {
    strain: TimeSeries,
    deformation: GradientSeries,
    coords: Coords,
    force: Force,
    uniform: VirtualGradient,
}

/// `full_data`, every `stride`-th row and column.
fn load(stride: usize) -> Data {
    let dataset = Dataset::find("full_data").unwrap();
    let data = dataset.load().unwrap();
    let deformation = dataset.load_deformation(&data).unwrap();
    let thin = |a: &Array2<f64>| a.slice(s![..;stride, ..;stride]).to_owned();
    let strain: Vec<_> = (data.strain.time_steps.iter())
        .map(|e| Tensor2D::from_components(thin(&e.c11), thin(&e.c22), thin(&e.c12)))
        .collect();
    let f: Vec<_> = (deformation.time_steps.iter())
        .map(|f| Gradient2D {
            c11: thin(&f.c11),
            c12: thin(&f.c12),
            c21: thin(&f.c21),
            c22: thin(&f.c22),
        })
        .collect();
    let shape = strain[0].shape();
    let area = thin(&data.coords.area) * (stride * stride) as f64;
    Data {
        uniform: VirtualGradient::uniform_tension(shape, f.len(), data.coords.calc_roi_height()),
        coords: Coords::from_arrays(thin(&data.coords.x), thin(&data.coords.y), area),
        strain: TimeSeries {
            time_steps: strain,
            shape,
        },
        deformation: GradientSeries {
            time_steps: f,
            shape,
        },
        force: data.force,
    }
}

fn thinned() -> &'static Data {
    static DATA: OnceLock<Data> = OnceLock::new();
    DATA.get_or_init(|| load(3))
}

impl Data {
    fn problem(&self, angle: f64, large: bool) -> Problem {
        let fields = std::slice::from_ref(&self.uniform);
        let (area, force) = (&self.coords.area, &self.force);
        if large {
            Problem::large_deformation(ELASTICITY, &self.deformation, fields, area, force)
        } else {
            Problem::small_strain(ELASTICITY, &self.strain, fields, area, force)
        }
        .unwrap()
        .with_material_angle(angle)
        .unwrap()
    }
}

fn backends() -> impl Iterator<Item = Backend> {
    [Backend::Avx512, Backend::Avx2, Backend::Portable]
        .into_iter()
        .filter(|b| b.is_available())
}

/// Largest difference of stress in MPa, and of final plastic strain.
#[derive(Clone, Copy, Default)]
struct Worst {
    stress: f64,
    peeq: f64,
}

impl std::fmt::Debug for Worst {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:.2e} MPa {:.1e}", self.stress, self.peeq)
    }
}

impl Worst {
    fn max(self, other: Self) -> Self {
        Self {
            stress: self.stress.max(other.stress),
            peeq: self.peeq.max(other.peeq),
        }
    }
}

/// The fast path against the scalar reference, on every backend.
fn compare<L: Scalar, const A: usize>(
    params: Yld2000Params<L, A>,
    increments: &TimeSeries,
    packed: &PackedStrain,
) -> Worst {
    let criterion = Yld2000::new(params.alphas, A as f64).unwrap();
    let law = params.hardening.scalar();
    let scalar = Yld2000Plasticity::new(E, NU, law, criterion, packed.material_angle()).unwrap();
    let (expected, expected_peeq) = scalar.calc_stress_from_increments(increments);
    let nx = increments.shape.1;
    let valid: Vec<usize> = (0..expected_peeq.len())
        .filter(|g| {
            let steps = &increments.time_steps;
            !steps.iter().any(|e| e.is_nan_at(g / nx, g % nx))
        })
        .collect();
    assert_eq!(valid.len(), packed.len());
    let yielded = valid
        .iter()
        .filter(|&&g| expected_peeq[[g / nx, g % nx]] > 0.0);
    assert!(yielded.count() > packed.len() / 20);

    let mut history = StressHistory::for_strain(packed);
    let mut worst = Worst::default();
    for backend in backends() {
        let model = FastModel::new(ELASTICITY, params)
            .unwrap()
            .with_backend(backend);
        model.stress_into(packed, &mut history).unwrap();
        for (peeq, &g) in model.plastic_strain(packed).iter().zip(&valid) {
            let error = (peeq - expected_peeq[[g / nx, g % nx]]).abs();
            assert!(error.is_finite());
            worst.peeq = worst.peeq.max(error);
        }
        for (i, &g) in valid.iter().enumerate() {
            for (t, expected) in expected.time_steps.iter().enumerate() {
                let (a, e) = (history.at(i, t), expected.at_point(g / nx, g % nx));
                for error in [a.0 - e.0, a.1 - e.1, a.2 - e.2] {
                    assert!(error.is_finite());
                    worst.stress = worst.stress.max(error.abs());
                }
            }
        }
    }
    worst
}

/// Largest differences over laws, exponents, formulations, angles and sets.
/// The limit for the last set, whose yield surface has sharp corners, is wider because of
/// the strain increments stored as f32: the largest error on the whole dataset is 1.01e-4
/// MPa, and 2.3e-5 with f64. Tighter tolerances of the kernel do not change it.
fn compare_all(data: &Data, angles: &[f64]) {
    let mut worst = [Worst::default(); 3];
    let large = log_strain(&data.deformation).unwrap().compute_increments();
    for (name, increments) in [
        ("small", data.strain.compute_increments()),
        ("large", large),
    ] {
        for &angle in angles {
            let packed = PackedStrain::from_increments(&increments)
                .unwrap()
                .with_material_angle(angle)
                .unwrap();
            for ((alphas, worst), limit) in SETS.into_iter().zip(&mut worst).zip([5e-5, 5e-5, 2e-4])
            {
                let found = [
                    compare::<_, 6>(yld(LINEAR, alphas), &increments, &packed),
                    compare::<_, 6>(yld(SWIFT, alphas), &increments, &packed),
                    compare::<_, 6>(yld(LUDWIK, alphas), &increments, &packed),
                    compare::<_, 8>(yld(LINEAR, alphas), &increments, &packed),
                    compare::<_, 8>(yld(SWIFT, alphas), &increments, &packed),
                    compare::<_, 8>(yld(LUDWIK, alphas), &increments, &packed),
                ];
                println!("{name} {angle} {alphas:?}: {found:?}");
                *worst = found.into_iter().fold(*worst, Worst::max);
                assert!(worst.stress < limit && worst.peeq < 1e-8, "{worst:?}");
            }
        }
    }
    println!("largest for each set: {worst:?}");
}

#[test]
fn stress_and_plastic_strain_match_the_scalar_reference() {
    compare_all(&load(8), &[30.0]);
}

#[test]
#[ignore = "the same on every point and at four angles, minutes"]
fn stress_matches_the_scalar_reference_on_the_whole_dataset() {
    compare_all(&load(1), &[0.0, 30.0, 45.0, 90.0]);
}

/// Random strain paths with steps from 1e-7 to 0.1, and random parameters. Hard for
/// the return mapping: tiny excess over the yield stress, very long returns, reversals.
#[test]
fn return_mapping_holds_for_extreme_steps_and_parameters() {
    let mut seed = 1_u64;
    let mut random = || {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (seed >> 11) as f64 / (1_u64 << 53) as f64
    };
    let shape = (16, 16);
    let mut worst = Worst::default();
    for round in 0..40 {
        let steps = (0..12).map(|_| {
            let mut step = Tensor2D::new(shape.0, shape.1);
            for y in 0..shape.0 {
                for x in 0..shape.1 {
                    let size = 10_f64.powf(-7.0 + 6.0 * random());
                    // As stored, so that rounding of the input is not measured.
                    let mut value = || f64::from((size * (2.0 * random() - 1.0)) as f32);
                    step.set_point(y, x, value(), value(), value());
                }
            }
            step
        });
        let increments = TimeSeries {
            time_steps: steps.collect(),
            shape,
        };
        let packed = PackedStrain::from_increments(&increments).unwrap();
        let alphas = std::array::from_fn(|_| 0.5 + random());
        let laws = (
            LinearHardeningParams {
                y0: 50.0 + 400.0 * random(),
                h: 5000.0 * random(),
            },
            SwiftParams {
                k: 100.0 + 900.0 * random(),
                epsilon_0: 10_f64.powf(-5.0 + 4.0 * random()),
                n: 0.05 + 0.9 * random(),
            },
            LudwikParams {
                y0: 50.0 + 400.0 * random(),
                k: 10_f64.powf(3.5 * random()),
                n: 0.1 + 0.9 * random(),
            },
        );
        let found = [
            compare::<_, 6>(yld(laws.0, alphas), &increments, &packed),
            compare::<_, 6>(yld(laws.1, alphas), &increments, &packed),
            compare::<_, 6>(yld(laws.2, alphas), &increments, &packed),
            compare::<_, 8>(yld(laws.0, alphas), &increments, &packed),
            compare::<_, 8>(yld(laws.1, alphas), &increments, &packed),
            compare::<_, 8>(yld(laws.2, alphas), &increments, &packed),
        ];
        println!("{round} {found:?}");
        for found in found {
            assert!(
                found.stress < 1e-3 && found.peeq < 1e-7,
                "round {round}: {found:?} {laws:?} {alphas:?}"
            );
            worst = worst.max(found);
        }
    }
    println!("{worst:?}");
}

/// Exact against central differences, as fractions of the largest value.
fn check_jacobian<M: Parameters>(problem: &Problem, params: M) -> f64 {
    let exact = problem.evaluate(params).unwrap().jacobian;
    let values = params.values();
    let mut largest = 0.0_f64;
    for (j, name) in M::NAMES.iter().enumerate() {
        let step = 1e-5 * values[j];
        let side = |sign: f64| {
            let mut values = values;
            values[j] += sign * step;
            problem.evaluate(M::from_values(values)).unwrap().residuals
        };
        let (up, down) = (side(1.0), side(-1.0));
        let scale = exact.iter().fold(0.0_f64, |m, row| m.max(row[j].abs()));
        let mut worst = 0.0_f64;
        for (i, row) in exact.iter().enumerate() {
            worst = worst.max((row[j] - (up[i] - down[i]) / (2.0 * step)).abs() / scale);
        }
        println!("  {name:5} {worst:.1e} of {scale:.2e}");
        assert!(scale > 0.0 && worst < 2e-3, "{name}: {worst}");
        largest = largest.max(worst);
    }
    largest
}

#[test]
fn jacobian_matches_central_differences() {
    let mut worst = 0.0_f64;
    for (angle, large) in [(0.0, false), (30.0, true), (45.0, false), (90.0, true)] {
        let problem = thinned().problem(angle, large);
        println!("{angle} {large}");
        let all = yld::<_, 6>(LINEAR, SETS[1]);
        worst = worst.max(check_jacobian(&problem, all));
        worst = worst.max(check_jacobian(&problem, all.rolling()));
        worst = worst.max(check_jacobian(&problem, yld::<_, 6>(SWIFT, SETS[0])));
        worst = worst.max(check_jacobian(&problem, yld::<_, 8>(LUDWIK, SETS[0])));
        let ludwik = yld::<_, 6>(LUDWIK, SETS[0]);
        worst = worst.max(check_jacobian(&problem, ludwik.rolling()));
    }
    println!("largest {worst:.1e}");
}

/// Scaling all parameters with the law changes nothing, so the Jacobian has a null
/// vector, and the parameters of [`Yld2000Rolling`] lack just that direction.
#[test]
fn the_scale_of_the_parameters_is_redundant() {
    fn check<L: Yld2000Law>(problem: &Problem, law: L, null: &[f64]) {
        let params = yld::<_, 6>(law, SETS[1]);
        let one = problem.evaluate(params).unwrap();
        let rolling = params.rolling();
        for other in [params.rescaled(1.3), params.rescaled(0.8), rolling.full()] {
            let other = problem.evaluate(other).unwrap();
            for (a, b) in one.residuals.iter().zip(&other.residuals) {
                assert!((a - b).abs() < 1e-4, "{a} {b}");
            }
        }
        for row in &one.jacobian {
            let row = row.as_ref();
            // d/dc of the law at c = 1, then of the alphas.
            let change = null.iter().chain(&params.alphas);
            let terms: Vec<f64> = row.iter().zip(change).map(|(d, v)| d * v).collect();
            let size: f64 = terms.iter().map(|t| t.abs()).sum();
            assert!(terms.iter().sum::<f64>().abs() <= 1e-7 * size + 1e-9);
        }
        let q = rolling.full().criterion().unwrap().yield_stress_ratio(0.0);
        assert!((q - 1.0).abs() < 1e-14);
        let back = rolling.full().rolling();
        for (a, b) in back.others.iter().zip(rolling.others) {
            assert!((a / b - 1.0).abs() < 1e-14);
        }
        // Values for which no `α1` exists are moved to some for which it does.
        for others in [[0.3; 7], [3.0; 7]].into_iter().chain((0..7).flat_map(|i| {
            [0.3, 3.0].map(|value| {
                let mut others = [1.0; 7];
                others[i] = value;
                others
            })
        })) {
            assert!(
                Yld2000Rolling { others, ..rolling }
                    .repaired()
                    .is_admissible()
            );
        }
    }
    let problem = thinned().problem(45.0, true);
    check(&problem, LINEAR, &[LINEAR.y0, 2.0 * LINEAR.h]);
    let k = 1.0 + SWIFT.n;
    check(&problem, SWIFT, &[k * SWIFT.k, -SWIFT.epsilon_0, 0.0]);
    let k = (1.0 + LUDWIK.n) * LUDWIK.k;
    check(&problem, LUDWIK, &[LUDWIK.y0, k, 0.0]);
}

#[test]
fn results_do_not_depend_on_threads() {
    let data = thinned();
    let params = yld::<_, 6>(LUDWIK, SETS[0]).rolling();
    let run = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build();
        pool.unwrap().install(|| {
            let mut problem = data.problem(30.0, true);
            let options = SensitivityOptions::default();
            let mut fields = SensitivityFields::for_model(&problem, &data.coords, options).unwrap();
            let uniform = problem.evaluate(params).unwrap();
            problem
                .update_sensitivity_fields(&mut fields, params)
                .unwrap();
            let based = problem.evaluate(params).unwrap();
            (
                uniform.residuals,
                uniform.jacobian,
                based.residuals,
                based.jacobian,
            )
        })
    };
    let first = run(1);
    assert_eq!(first, run(2));
    assert_eq!(first, run(4));
}

/// Three tests give back law and criterion from forces of the scalar reference.
#[test]
fn three_tests_together_give_back_the_material() {
    let data = thinned();
    let truth = yld::<_, 6>(LUDWIK, SETS[0]);
    let increments = data.strain.compute_increments();
    let zero = Force::from_vec(vec![0.0; data.force.len()]);
    let problems = || -> Vec<Problem> {
        ([30.0, 45.0, 60.0].iter())
            .map(|&angle| {
                let criterion = truth.criterion().unwrap();
                let law = truth.hardening.scalar();
                let scalar = Yld2000Plasticity::new(E, NU, law, criterion, angle).unwrap();
                let (stress, _) = scalar.calc_stress_from_increments(&increments);
                let fields = std::slice::from_ref(&data.uniform);
                let (strain, area) = (&data.strain, &data.coords.area);
                let mut problem = Problem::small_strain(ELASTICITY, strain, fields, area, &zero)
                    .unwrap()
                    .with_material_angle(angle)
                    .unwrap();
                problem.set_balanced_stress(&stress).unwrap();
                problem
            })
            .collect()
    };
    let check = |found: Yld2000Params<LudwikParams>| {
        let (a, b) = (found.criterion().unwrap(), truth.criterion().unwrap());
        let scale = found.hardening.y0 / truth.hardening.y0;
        for angle in (0..=90).step_by(15).map(f64::from) {
            let (yield_a, yield_b) = (a.yield_stress_ratio(angle), b.yield_stress_ratio(angle));
            assert!((scale * yield_a / yield_b - 1.0).abs() < 1e-3, "{angle}");
            assert!((a.lankford(angle) / b.lankford(angle) - 1.0).abs() < 1e-2);
        }
    };
    let options = LmOptions::default();
    // The flow curve is known: hold it with equal bounds.
    let bounds = Bounds {
        lower: yld(LUDWIK, [0.3; 8]),
        upper: yld(LUDWIK, [3.0; 8]),
    };
    let start = yld(LUDWIK, [1.2, 0.8, 1.0, 1.1, 0.8, 1.1, 1.1, 0.9]);
    let fit = identify_tests(&problems(), start, Some(&bounds), &options).unwrap();
    println!("uniform, curve known: {fit:?}");
    assert!(fit.converged && fit.params.hardening == LUDWIK);
    check(fit.params);

    // The curve is identified too, with total sensitivity fields.
    let mut tests: Vec<_> = problems()
        .into_iter()
        .map(|problem| {
            let options = SensitivityOptions::default();
            let fields = SensitivityFields::for_model(&problem, &data.coords, options).unwrap();
            (problem, fields)
        })
        .collect();
    let law = |y0, k, n| LudwikParams { y0, k, n };
    let bounds = Bounds {
        lower: Yld2000Rolling {
            hardening: law(60.0, 50.0, 0.1),
            others: [0.3; 7],
        },
        upper: Yld2000Rolling {
            hardening: law(500.0, 2000.0, 1.0),
            others: [3.0; 7],
        },
    };
    let start = Yld2000Rolling {
        hardening: law(200.0, 600.0, 0.6),
        ..start.rolling()
    };
    let rule = UpdateRule::SELECTIVE;
    let fit =
        identify_tests_with_sensitivity(&mut tests, start, Some(&bounds), &options, rule).unwrap();
    println!("total, curve identified: {fit:?} {:?}", fit.params.full());
    assert!(fit.converged);
    check(fit.params.full());
}

#[test]
fn rejects_what_it_cannot_solve() {
    let mut alphas = SETS[0];
    alphas[2] = -0.1;
    let error = FastModel::new(ELASTICITY, yld::<_, 6>(LINEAR, alphas)).unwrap_err();
    assert_eq!(error, FastError::InvalidAlphas);
    let law = LudwikParams { n: 1.2, ..LUDWIK };
    assert!(FastModel::new(ELASTICITY, yld::<_, 6>(law, SETS[0])).is_err());

    // Strain so large that stress overflows.
    let mut step = Tensor2D::new(4, 4);
    step.c22.fill(1e38);
    let increments = TimeSeries {
        time_steps: vec![step],
        shape: (4, 4),
    };
    let field = VirtualGradient::uniform_tension((4, 4), 1, 1.0);
    let (area, force) = (Array2::ones((4, 4)), Force::from_vec(vec![0.0]));
    let problem = Problem::small_strain(ELASTICITY, &increments, &[field], &area, &force).unwrap();
    let params = yld::<_, 8>(LINEAR, SETS[0]);
    assert!(matches!(
        problem.evaluate(params),
        Err(FastError::NotConverged)
    ));
}

/// Holding the stress of a point which stops yielding needs the kernel to know which
/// steps are plastic. Here that comes from the plastic strain without treatment, after
/// every number of steps.
#[test]
fn held_stress_is_the_last_plastic_one() {
    const STEPS: usize = 30;
    let mut seed = 7_u64;
    let mut random = || {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (seed >> 11) as f64 / (1_u64 << 53) as f64
    };
    let shape = (20, 20);
    let mut increments = TimeSeries {
        time_steps: Vec::new(),
        shape,
    };
    for _ in 0..STEPS {
        let mut step = Tensor2D::new(shape.0, shape.1);
        for y in 0..shape.0 {
            for x in 0..shape.1 {
                // Loading along 2 with noise strong enough to unload now and then.
                let mut value = |mean: f64| mean + 1.5e-3 * (random() - 0.5);
                step.set_point(y, x, value(-1.2e-4), value(3e-4), value(5e-5));
            }
        }
        increments.time_steps.push(step);
    }
    let packed = PackedStrain::from_increments(&increments).unwrap();

    for backend in backends() {
        let model = |unloading| {
            FastModel::new(ELASTICITY, yld::<_, 6>(LUDWIK, SETS[0]))
                .unwrap()
                .with_backend(backend)
                .with_unloading(unloading)
        };
        let stress = |unloading| {
            let mut out = StressHistory::for_strain(&packed);
            model(unloading).stress_into(&packed, &mut out).unwrap();
            out
        };
        let plain = stress(Unloading::Elastic);
        let hold = stress(Unloading::Hold);
        let until = stress(Unloading::HoldUntilYield);
        let plastic_strain: Vec<_> = (1..=STEPS)
            .map(|n| {
                let first = TimeSeries {
                    time_steps: increments.time_steps[..n].to_vec(),
                    shape,
                };
                let packed = PackedStrain::from_increments(&first).unwrap();
                model(Unloading::Elastic).plastic_strain(&packed)
            })
            .collect();

        let mut held = 0;
        for i in 0..packed.len() {
            let mut before = 0.0;
            let mut was_plastic = false;
            let mut last_plastic = None;
            for (t, now) in plastic_strain.iter().enumerate() {
                let plastic = now[i] > before;
                let stopped = was_plastic && !plastic;
                if plastic {
                    last_plastic = Some(plain.at(i, t));
                }
                held += usize::from(stopped);
                let expected = plain.at(i, if stopped { t - 1 } else { t });
                assert_eq!(hold.at(i, t), expected, "{backend:?}, point {i}, step {t}");
                let expected = last_plastic.unwrap_or(plain.at(i, t));
                assert_eq!(until.at(i, t), expected, "{backend:?}, point {i}, step {t}");
                was_plastic = plastic;
                before = now[i];
            }
        }
        let count = model(Unloading::Elastic).count_unloading(&packed);
        println!("{backend:?}: {held} held, {count:?}");
        assert!(held > 1000 && held == count.unloading);
    }
}
