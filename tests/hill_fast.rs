//! Hill48 in the fast path: against the scalar reference, von Mises, and differences.

use std::sync::OnceLock;

use ndarray::{Array2, s};
use vfm_rust::constitutive::hardening::{
    Hardening, LinearHardening, LudwikHardening, SwiftHardening,
};
use vfm_rust::constitutive::hill_plasticity::HillPlasticity;
use vfm_rust::datasets::Dataset;
use vfm_rust::fast::{
    Backend, Bounds, Elasticity, FastError, FastHill, FastModel, FastVonMises, HardeningParameters,
    HillParams, LinearHardeningParams, LmOptions, LudwikParams, PackedStrain, Parameters, Problem,
    SensitivityFields, SensitivityKind, SensitivityOptions, StressHistory, SwiftParams, UpdateRule,
    YieldStresses, identify_tests, identify_tests_with_sensitivity,
};
use vfm_rust::kinematics::log_strain;
use vfm_rust::{Coords, Force, Gradient2D, GradientSeries, Tensor2D, TimeSeries, VirtualGradient};

const E: f64 = 200_000.0;
const NU: f64 = 0.3;
const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: E,
    poisson_ratio: NU,
};
const ANGLES: [f64; 4] = [0.0, 30.0, 45.0, 90.0];

const LINEAR: LinearHardeningParams = LinearHardeningParams {
    y0: 180.0,
    h: 1500.0,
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
/// Yield stresses over `Y(0)`: mild, strong, and close to the limit of convexity.
const RATIOS: [(f64, f64, f64); 3] = [(0.889, 1.167, 0.528), (1.5, 0.75, 0.8), (0.6, 1.4, 0.4)];

/// A law in the scalar reference.
trait Scalar: HardeningParameters {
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

fn hill<L: Scalar>(hardening: L, (s22, s33, s12): (f64, f64, f64)) -> HillParams<L> {
    let y0 = hardening.scalar().yield_stress(0.0).0;
    HillParams {
        hardening,
        yield_stresses: YieldStresses {
            s22: s22 * y0,
            s33: s33 * y0,
            s12: s12 * y0,
        },
    }
}

fn reference<L: Scalar>(params: &HillParams<L>, angle: f64) -> HillPlasticity {
    let law = params.hardening.scalar();
    HillPlasticity::new(E, NU, law, params.yield_stresses, angle).unwrap()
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
fn compare<L: Scalar>(
    params: HillParams<L>,
    increments: &TimeSeries,
    packed: &PackedStrain,
) -> Worst {
    let scalar = reference(&params, packed.material_angle());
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
        let model: FastHill<L> = FastModel::new(ELASTICITY, params)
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

/// Largest differences by law, over all formulations, angles and ratios given.
fn compare_all(data: &Data, ratios: &[(f64, f64, f64)]) -> [Worst; 3] {
    let mut worst = [Worst::default(); 3];
    let large = log_strain(&data.deformation).unwrap().compute_increments();
    for (name, increments) in [
        ("small", data.strain.compute_increments()),
        ("large", large),
    ] {
        for angle in ANGLES {
            let packed = PackedStrain::from_increments(&increments)
                .unwrap()
                .with_material_angle(angle)
                .unwrap();
            for &ratios in ratios {
                let found = [
                    compare(hill(LINEAR, ratios), &increments, &packed),
                    compare(hill(SWIFT, ratios), &increments, &packed),
                    compare(hill(LUDWIK, ratios), &increments, &packed),
                ];
                println!("{name} {angle} {ratios:?}: {found:?}");
                for (worst, found) in worst.iter_mut().zip(found) {
                    *worst = worst.max(found);
                }
            }
        }
    }
    println!("largest, linear, Swift, Ludwik: {worst:?}");
    worst
}

#[test]
fn stress_and_plastic_strain_match_the_scalar_reference() {
    for worst in compare_all(thinned(), &RATIOS[..2]) {
        assert!(worst.stress < 1e-4 && worst.peeq < 1e-8, "{worst:?}");
    }
}

#[test]
#[ignore = "the same on every point and with a third set of ratios, one minute"]
fn stress_matches_the_scalar_reference_on_the_whole_dataset() {
    for worst in compare_all(&load(1), &RATIOS) {
        assert!(worst.stress < 1e-4 && worst.peeq < 1e-8, "{worst:?}");
    }
}

/// Random strain paths with steps from 1e-7 to 0.1, and random parameters. Hard for
/// the return mapping: tiny excess over the yield stress, and very long returns.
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
        let mut ratio = || 0.6 * 2.5_f64.powf(random());
        let ratios = (ratio(), ratio(), ratio());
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
        if !hill(laws.0, ratios).is_admissible() {
            continue;
        }
        let found = [
            compare(hill(laws.0, ratios), &increments, &packed),
            compare(hill(laws.1, ratios), &increments, &packed),
            compare(hill(laws.2, ratios), &increments, &packed),
        ];
        for found in found {
            assert!(
                found.stress < 1e-3 && found.peeq < 1e-7,
                "round {round}: {found:?} {laws:?} {ratios:?}"
            );
            worst = worst.max(found);
        }
    }
    println!("{worst:?}");
}

#[test]
fn isotropic_parameters_reproduce_von_mises() {
    let y0 = LINEAR.y0;
    let isotropic = HillParams {
        hardening: LINEAR,
        yield_stresses: YieldStresses::isotropic(y0),
    };
    for (angle, large) in [(0.0, false), (0.0, true), (35.0, true)] {
        let problem = thinned().problem(angle, large);
        let strain = problem.strain();
        let mises = FastVonMises::new(ELASTICITY, LINEAR).unwrap();
        let hill = FastHill::new(ELASTICITY, isotropic).unwrap();
        let mut a = StressHistory::for_strain(strain);
        let mut b = StressHistory::for_strain(strain);
        mises.stress_into(strain, &mut a).unwrap();
        hill.stress_into(strain, &mut b).unwrap();
        let mut worst = 0.0_f64;
        for (i, t) in (0..strain.len()).flat_map(|i| (0..strain.ntime()).map(move |t| (i, t))) {
            let (a, b) = (a.at(i, t), b.at(i, t));
            for error in [a.0 - b.0, a.1 - b.1, a.2 - b.2] {
                worst = worst.max(error.abs());
            }
        }
        let pairs = mises.plastic_strain(strain).into_iter();
        let peeq = pairs
            .zip(hill.plastic_strain(strain))
            .fold(0.0_f64, |m, (a, b)| m.max((a - b).abs()));

        // Y0 of von Mises scales all four yield stresses.
        let mises = problem.evaluate(LINEAR).unwrap();
        let hill = problem.evaluate(isotropic).unwrap();
        let (mut work, mut slope) = (0.0_f64, 0.0_f64);
        for i in 0..mises.residuals.len() {
            work = work.max((mises.residuals[i] - hill.residuals[i]).abs());
            let [y, h, s22, s33, s12] = hill.jacobian[i];
            let all = y + s22 + s33 + s12 / 3.0_f64.sqrt();
            slope = slope.max((all - mises.jacobian[i][0]).abs());
            slope = slope.max((h - mises.jacobian[i][1]).abs());
        }
        println!(
            "{angle} {large}: {worst:.1e} MPa, {peeq:.1e}, work {work:.1e} N, slope {slope:.1e}"
        );
        assert!(worst < 1e-5 && peeq < 1e-10 && work < 1e-4 && slope < 1e-5);
    }
}

/// Exact against central differences, as fractions of the largest value.
fn check_jacobian<L: HardeningParameters>(problem: &Problem, params: HillParams<L>) {
    let exact = problem.evaluate(params).unwrap().jacobian;
    let values = params.values();
    for (j, name) in HillParams::<L>::NAMES.iter().enumerate() {
        let step = 1e-5 * values[j];
        let side = |sign: f64| {
            let mut values = values;
            values[j] += sign * step;
            problem
                .evaluate(HillParams::<L>::from_values(values))
                .unwrap()
                .residuals
        };
        let (up, down) = (side(1.0), side(-1.0));
        let scale = exact.iter().fold(0.0_f64, |m, row| m.max(row[j].abs()));
        let mut worst = 0.0_f64;
        for (i, row) in exact.iter().enumerate() {
            worst = worst.max((row[j] - (up[i] - down[i]) / (2.0 * step)).abs() / scale);
        }
        println!("  {name:4} {worst:.1e} of {scale:.2e}");
        assert!(scale > 0.0 && worst < 2e-3, "{name}: {worst}");
    }
}

#[test]
fn jacobian_matches_central_differences() {
    for (angle, large) in [(0.0, false), (30.0, true), (45.0, false), (90.0, true)] {
        let problem = thinned().problem(angle, large);
        println!("{angle} {large}");
        check_jacobian(&problem, hill(LINEAR, RATIOS[0]));
        check_jacobian(&problem, hill(SWIFT, RATIOS[1]));
        check_jacobian(&problem, hill(LUDWIK, RATIOS[0]));
    }
}

#[test]
fn work_is_that_of_the_scalar_stress() {
    let data = thinned();
    let params = hill(SWIFT, RATIOS[0]);
    for angle in [0.0, 30.0] {
        let (stress, _) = reference(&params, angle)
            .calc_stress_from_increments(&data.strain.compute_increments());
        let mut problem = data.problem(angle, false);
        let mut fields =
            SensitivityFields::for_model(&problem, &data.coords, SensitivityOptions::default())
                .unwrap();
        problem
            .update_sensitivity_fields(&mut fields, params)
            .unwrap();
        // Internal work of the scalar stress, on the grid.
        let grids: Vec<_> = (0..6)
            .map(|i| fields.to_gradient(i, &data.coords))
            .collect();
        let zero = Force::from_vec(vec![0.0; data.force.len()]);
        let mut plain = data.problem(angle, false);
        plain.set_virtual_fields(&grids).unwrap();
        let model = FastHill::new(ELASTICITY, params).unwrap();
        let work = model.internal_work(plain.strain(), plain.fields()).unwrap();
        let mut worst = 0.0_f64;
        for (field, grid) in grids.iter().enumerate() {
            let mut size = 0.0_f64;
            let mut error = 0.0_f64;
            for (t, (s, g)) in stress
                .time_steps
                .iter()
                .zip(&grid.gradient.time_steps)
                .enumerate()
            {
                let density = &s.c11 * &g.c11 + &s.c22 * &g.c22 + &s.c12 * &(&g.c12 + &g.c21);
                let expected: f64 = (density * &data.coords.area)
                    .iter()
                    .filter(|v| v.is_finite())
                    .sum();
                size = size.max(expected.abs());
                error = error.max((work[t * 6 + field] - expected).abs());
            }
            worst = worst.max(error / size);
        }
        println!("{angle}: {worst:.1e} of the largest work");
        assert!(worst < 1e-6);

        // The balanced stress gives the same as external work, for any later field.
        let fields_slice = std::slice::from_ref(&data.uniform);
        let mut balanced = Problem::small_strain(
            ELASTICITY,
            &data.strain,
            fields_slice,
            &data.coords.area,
            &zero,
        )
        .unwrap()
        .with_material_angle(angle)
        .unwrap();
        balanced.set_balanced_stress(&stress).unwrap();
        for r in balanced.evaluate(params).unwrap().residuals {
            assert!(r.abs() < 0.01, "{r} N");
        }
        balanced
            .update_sensitivity_fields(&mut fields, params)
            .unwrap();
        for r in balanced.evaluate(params).unwrap().residuals {
            assert!(r.abs() < 1e-6, "{r}");
        }
        assert!(
            balanced
                .set_balanced_stress(&TimeSeries::new(2, 2, 50))
                .is_err()
        );
    }
}

#[test]
fn results_do_not_depend_on_threads_or_the_order_of_turns() {
    let data = thinned();
    let params = hill(LUDWIK, RATIOS[0]);
    let run = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build();
        pool.unwrap().install(|| {
            let mut problem = data.problem(30.0, true);
            let mut fields =
                SensitivityFields::for_model(&problem, &data.coords, SensitivityOptions::default())
                    .unwrap();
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

    // Turned in two steps, before and after the fields are set.
    let mut twice = data.problem(75.0, true).with_material_angle(30.0).unwrap();
    twice
        .set_virtual_fields(std::slice::from_ref(&data.uniform))
        .unwrap();
    for (a, b) in twice
        .evaluate(params)
        .unwrap()
        .residuals
        .iter()
        .zip(&first.0)
    {
        assert!((a - b).abs() < 1e-3);
    }
}

fn balanced_tests(params: &HillParams<LinearHardeningParams>, angles: &[f64]) -> Vec<Problem> {
    let data = thinned();
    let increments = data.strain.compute_increments();
    let zero = Force::from_vec(vec![0.0; data.force.len()]);
    (angles.iter())
        .map(|&angle| {
            let (stress, _) = reference(params, angle).calc_stress_from_increments(&increments);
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
}

fn linear_hill([y0, h, s22, s33, s12]: [f64; 5]) -> HillParams<LinearHardeningParams> {
    HillParams::from_values([y0, h, s22, s33, s12])
}

const TRUTH: [f64; 5] = [180.0, 1500.0, 160.0, 210.0, 95.0];
const FAR: [f64; 5] = [240.0, 3000.0, 230.0, 240.0, 140.0];

fn bounds() -> Bounds<HillParams<LinearHardeningParams>> {
    Bounds {
        lower: linear_hill([60.0, 100.0, 60.0, 60.0, 30.0]),
        upper: linear_hill([500.0, 8000.0, 500.0, 500.0, 300.0]),
    }
}

fn assert_truth(params: HillParams<LinearHardeningParams>) {
    for (found, truth) in params.values().iter().zip(TRUTH) {
        assert!((found / truth - 1.0).abs() < 1e-3, "{params:?}");
    }
}

#[test]
fn three_tests_together_give_back_all_parameters() {
    let truth = linear_hill(TRUTH);
    let tests = balanced_tests(&truth, &[0.0, 45.0, 90.0]);
    let options = LmOptions::default();
    let start = linear_hill(FAR);
    let fit = identify_tests(&tests, start, Some(&bounds()), &options).unwrap();
    println!("uniform: {fit:?}");
    assert!(fit.converged);
    assert_truth(fit.params);

    for kind in [SensitivityKind::Total, SensitivityKind::Incremental] {
        let mut tests: Vec<_> = balanced_tests(&truth, &[0.0, 45.0, 90.0])
            .into_iter()
            .map(|problem| {
                let options = SensitivityOptions {
                    kind,
                    ..Default::default()
                };
                let fields =
                    SensitivityFields::for_model(&problem, &thinned().coords, options).unwrap();
                (problem, fields)
            })
            .collect();
        let rule = UpdateRule::SELECTIVE;
        let fit =
            identify_tests_with_sensitivity(&mut tests, start, Some(&bounds()), &options, rule)
                .unwrap();
        println!("{kind:?}: {fit:?}");
        assert!(fit.converged);
        assert_truth(fit.params);
    }
}

#[test]
fn bounds_hold_and_the_other_parameters_still_move() {
    let tests = balanced_tests(&linear_hill(TRUTH), &[0.0, 45.0, 90.0]);
    let mut limits = bounds();
    limits.upper.yield_stresses.s12 = 90.0;
    let fit = identify_tests(
        &tests,
        linear_hill(FAR),
        Some(&limits),
        &LmOptions::default(),
    )
    .unwrap();
    println!("{fit:?}");
    assert!(fit.converged);
    assert_eq!(limits.active(&fit.params), ["s12"]);
    assert_eq!(fit.params.yield_stresses.s12, 90.0);
    // The best point under this limit: no gain from any other parameter.
    let problem_ssr = |p: [f64; 5]| -> f64 {
        let evaluate = |t: &Problem| t.evaluate(linear_hill(p)).unwrap().ssr();
        tests.iter().map(evaluate).sum()
    };
    let best = fit.params.values();
    for j in 0..4 {
        for factor in [0.999, 1.001] {
            let mut other = best;
            other[j] *= factor;
            assert!(problem_ssr(other) > fit.ssr);
        }
    }
    std::mem::swap(&mut limits.lower, &mut limits.upper);
    let error = identify_tests(
        &tests,
        linear_hill(FAR),
        Some(&limits),
        &LmOptions::default(),
    );
    assert!(matches!(error, Err(FastError::InvalidOption(_))));
}

#[test]
fn rejects_parameters_without_meaning() {
    let error = |p| FastHill::new(ELASTICITY, linear_hill(p)).unwrap_err();
    assert_eq!(
        error([0.0, 1500.0, 160.0, 210.0, 95.0]),
        FastError::InvalidParameters
    );
    assert_eq!(
        error([180.0, 1500.0, f64::NAN, 210.0, 95.0]),
        FastError::InvalidYieldStress
    );
    assert_eq!(
        error([180.0, 1500.0, 160.0, 80.0, 95.0]),
        FastError::NotConvex
    );
    for n in [0.0, 1.1] {
        let swift = hill(SwiftParams { n, ..SWIFT }, RATIOS[0]);
        assert!(matches!(
            FastHill::new(ELASTICITY, swift),
            Err(FastError::InvalidHardening(_))
        ));
    }
    let problem = thinned().problem(0.0, false);
    assert!(problem.with_material_angle(f64::NAN).is_err());
}

/// Fields for all five parameters, against tests/hill_sbvf_reference.py: whole dataset,
/// large deformation, rolling direction at 30 degrees.
#[test]
fn sensitivity_fields_match_the_python_version() {
    let data = load(1);
    let params = linear_hill(TRUTH);
    let reference: std::collections::HashMap<String, Vec<f64>> =
        include_str!("fixtures/sbvf_hill_large.csv")
            .lines()
            .map(|line| {
                let cells: Vec<&str> = line.split(',').collect();
                let (keys, values) = cells.split_at(if cells[0] == "nodal" { 4 } else { 3 });
                let values = values.iter().map(|v| v.parse().unwrap()).collect();
                (keys.join(","), values)
            })
            .collect();
    let largest = |values: &[f64]| values.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let model = FastHill::new(ELASTICITY, params)
        .unwrap()
        .with_volume_change(true);
    let mut worst = [0.0_f64; 4];
    for (kind, name) in [
        (SensitivityKind::Total, "total"),
        (SensitivityKind::Incremental, "incremental"),
    ] {
        let mut problem = data.problem(30.0, true);
        let options = SensitivityOptions {
            kind,
            ..Default::default()
        };
        let mut fields = SensitivityFields::for_model(&problem, &data.coords, options).unwrap();
        problem
            .update_sensitivity_fields(&mut fields, params)
            .unwrap();
        let internal = model
            .internal_work(problem.strain(), problem.fields())
            .unwrap();
        for i in 0..5 {
            for step in [12, 49] {
                let expected = &reference[&format!("nodal,{name},{i},{step}")];
                let actual = fields.displacements(i, step);
                assert_eq!(actual.len(), expected.len());
                for (a, e) in actual.iter().zip(expected) {
                    worst[0] = worst[0].max((a - e).abs() / largest(expected));
                }
            }
            let work = &reference[&format!("work,{name},{i}")];
            let edge = &reference[&format!("edge,{name},{i}")];
            let scale = fields.scale(i);
            worst[1] = worst[1].max((scale / work[0] - 1.0).abs());
            for t in 0..50 {
                let error = (internal[5 * t + i] / scale - work[1 + t]).abs();
                worst[2] = worst[2].max(error / largest(&work[1..]));
                let u = fields.mesh().edge_displacement(fields.displacements(i, t));
                worst[3] = worst[3].max((u - edge[t]).abs() / largest(edge));
            }
        }
    }
    println!("relative errors: nodal, scale, work, edge {worst:?}");
    assert!(
        worst[0] < 1e-4 && worst[1..].iter().all(|e| *e < 1e-5),
        "{worst:?}"
    );
}
