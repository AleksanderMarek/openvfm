//! Voce hardening in the fast path, for von Mises, Hill48 and Yld2000-2D. All data are made
//! here, from formulas and random numbers which are always the same.

use std::f64::consts::PI;
use std::hint::black_box;
use std::path::PathBuf;
use std::process::{Command, Output};
use std::sync::OnceLock;
use std::time::Instant;

use nalgebra::DMatrix;
use ndarray::Array2;
use vfm_rust::constitutive::hardening::{Hardening, VoceHardening};
use vfm_rust::constitutive::hill_plasticity::HillPlasticity;
use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::constitutive::yld2000::Yld2000Plasticity;
use vfm_rust::fast::{
    Backend, Bounds, Elasticity, FastError, FastModel, Fit, HardeningParameters, HillParams,
    LinearHardeningParams, LmOptions, LudwikParams, PackedStrain, Parameters, Problem,
    SensitivityFields, SensitivityKind, SensitivityOptions, StressHistory, SwiftParams, UpdateRule,
    VoceParams, YieldStresses, Yld2000Law, Yld2000Params, Yld2000Rolling, identify_tests,
    identify_tests_with_sensitivity,
};
use vfm_rust::io::datasets::Dataset;
use vfm_rust::reference::kinematics::{
    apply_elastic_volume_change, log_strain, spatial_log_strain,
};
use vfm_rust::{Coords, Force, Gradient2D, GradientSeries, Tensor2D, TimeSeries, VirtualGradient};

const E: f64 = 200_000.0;
const NU: f64 = 0.3;
const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: E,
    poisson_ratio: NU,
};
const TRUTH: VoceParams = voce(180.0, 380.0, 12.0);
/// Relative to `Y0`: yield stresses of Hill48, along x to the rolling direction.
const RATIOS: YieldStresses = YieldStresses {
    s22: 0.92,
    s33: 1.1,
    s12: 0.55,
};
/// DC04 of the 2020 paper.
const ALPHAS: [f64; 8] = [1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010];
const KINDS: [Option<SensitivityKind>; 3] = [
    None,
    Some(SensitivityKind::Total),
    Some(SensitivityKind::Incremental),
];

const fn voce(y0: f64, y_inf: f64, c: f64) -> VoceParams {
    VoceParams { y0, y_inf, c }
}

fn hill<L: HardeningParameters>(hardening: L) -> HillParams<L> {
    let y0 = hardening.initial().0;
    HillParams {
        hardening,
        yield_stresses: YieldStresses {
            s22: RATIOS.s22 * y0,
            s33: RATIOS.s33 * y0,
            s12: RATIOS.s12 * y0,
        },
    }
}

fn yld<L, const A: usize>(hardening: L) -> Yld2000Params<L, A> {
    Yld2000Params {
        hardening,
        alphas: ALPHAS,
    }
}

/// A material with a scalar reference: stress and final plastic strain.
trait Reference: Parameters {
    fn reference(&self, increments: &TimeSeries, angle: f64) -> (TimeSeries, Array2<f64>);
}

fn scalar(law: VoceParams) -> Box<dyn Hardening> {
    Box::new(VoceHardening {
        yield_stress_0: law.y0,
        yield_stress_inf: law.y_inf,
        c: law.c,
    })
}

impl Reference for VoceParams {
    fn reference(&self, increments: &TimeSeries, _angle: f64) -> (TimeSeries, Array2<f64>) {
        VMPlasticity::new(E, NU, scalar(*self)).calc_stress_from_increments(increments)
    }
}

impl Reference for HillParams<VoceParams> {
    fn reference(&self, increments: &TimeSeries, angle: f64) -> (TimeSeries, Array2<f64>) {
        HillPlasticity::new(E, NU, scalar(self.hardening), self.yield_stresses, angle)
            .unwrap()
            .calc_stress_from_increments(increments)
    }
}

impl<const A: usize> Reference for Yld2000Params<VoceParams, A> {
    fn reference(&self, increments: &TimeSeries, angle: f64) -> (TimeSeries, Array2<f64>) {
        let criterion = self.criterion().unwrap();
        Yld2000Plasticity::new(E, NU, scalar(self.hardening), criterion, angle)
            .unwrap()
            .calc_stress_from_increments(increments)
    }
}

impl<const A: usize> Reference for Yld2000Rolling<VoceParams, A> {
    fn reference(&self, increments: &TimeSeries, angle: f64) -> (TimeSeries, Array2<f64>) {
        self.full().reference(increments, angle)
    }
}

/// Numbers from 0 to 1, always the same.
fn random(seed: u64) -> impl FnMut() -> f64 {
    let mut state = seed;
    move || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1_u64 << 53) as f64
    }
}

// ----------------------------------------------------------------------- stress

/// Size of the strain along the paths of [`paths`]: load, unload after step 4, load again
/// from step 8, reverse at step 12 and load far into saturation.
const SIZES: [f64; 19] = [
    0.001, 0.003, 0.01, 0.02, 0.03, 0.0297, 0.0294, 0.0297, 0.0305, 0.035, 0.06, 0.12, 0.119, 0.11,
    0.05, 0.1, 0.3, 0.7, 1.2,
];

/// Strain increments of 256 single points, each in its own direction, which turns a little
/// in every step.
fn paths() -> TimeSeries {
    let shape = (16, 16);
    let mut draw = random(3);
    let mut component = || 2.0 * draw() - 1.0;
    let directions: Vec<[f64; 3]> = (0..shape.0 * shape.1)
        .map(|_| {
            let d = [component(), component(), component()];
            let size = d.iter().map(|v| v * v).sum::<f64>().sqrt();
            d.map(|v| v / size)
        })
        .collect();
    let mut before = 0.0;
    let steps = SIZES.map(|size| {
        let change = size - before;
        before = size;
        let mut step = Tensor2D::new(shape.0, shape.1);
        for (i, d) in directions.iter().enumerate() {
            // As stored, so that rounding of the input is not measured.
            let [a, b, c] = d.map(|v| f64::from((change * (v + 0.05 * component())) as f32));
            step.set_point(i / shape.1, i % shape.1, a, b, c);
        }
        step
    });
    TimeSeries {
        time_steps: steps.into(),
        shape,
    }
}

fn backends() -> impl Iterator<Item = Backend> {
    [Backend::Avx512, Backend::Avx2, Backend::Portable]
        .into_iter()
        .filter(|b| b.is_available())
}

/// Largest difference from the scalar reference in stress, MPa, and in final plastic
/// strain, over all points, load steps and backends.
fn compare<M: Reference>(params: M, increments: &TimeSeries, angle: f64) -> (f64, f64) {
    let packed = PackedStrain::from_increments(increments)
        .unwrap()
        .with_material_angle(angle)
        .unwrap();
    let (expected, expected_peeq) = params.reference(increments, angle);
    let nx = increments.shape.1;
    assert_eq!(expected_peeq.len(), packed.len());
    let mut history = StressHistory::for_strain(&packed);
    let (mut stress, mut peeq) = (0.0_f64, 0.0_f64);
    for backend in backends() {
        let model = FastModel::new(ELASTICITY, params).unwrap();
        let model = model.with_backend(backend);
        model.stress_into(&packed, &mut history).unwrap();
        for (i, found) in model.plastic_strain(&packed).iter().enumerate() {
            let error = (found - expected_peeq[[i / nx, i % nx]]).abs();
            assert!(error.is_finite());
            peeq = peeq.max(error);
            for (t, expected) in expected.time_steps.iter().enumerate() {
                let (a, e) = (history.at(i, t), expected.at_point(i / nx, i % nx));
                for error in [a.0 - e.0, a.1 - e.1, a.2 - e.2] {
                    assert!(error.is_finite());
                    stress = stress.max(error.abs());
                }
            }
        }
    }
    (stress, peeq)
}

/// Pairs of stress and plastic strain.
fn short(errors: &[(f64, f64)]) -> String {
    let parts = errors.iter().map(|(s, p)| format!("{s:.1e} MPa {p:.1e}"));
    parts.collect::<Vec<_>>().join(", ")
}

fn compare_all(law: VoceParams, increments: &TimeSeries, angle: f64) -> [(f64, f64); 4] {
    [
        compare(law, increments, angle),
        compare(hill(law), increments, angle),
        compare(yld::<_, 6>(law), increments, angle),
        compare(yld::<_, 8>(law), increments, angle),
    ]
}

#[test]
fn stress_and_plastic_strain_match_the_scalar_reference() {
    let increments = paths();
    // The paths do what they should: at most a few points flow in steps 5 to 7, and all are
    // in saturation at the end.
    let plastic = |steps: usize| {
        let part = TimeSeries {
            time_steps: increments.time_steps[..steps].to_vec(),
            shape: increments.shape,
        };
        TRUTH.reference(&part, 0.0).1
    };
    let (loaded, unloaded, again) = (plastic(5), plastic(8), plastic(9));
    let same = |a: &Array2<f64>, b: &Array2<f64>| a.iter().zip(b).filter(|(a, b)| a == b).count();
    assert!(same(&loaded, &unloaded) > 240 && same(&unloaded, &again) < 16);
    assert!(plastic(SIZES.len()).iter().all(|p| TRUTH.c * p > 5.0));

    let mut worst = [(0.0_f64, 0.0_f64); 4];
    for law in [
        TRUTH,
        voce(150.0, 320.0, 60.0),
        // Saturated within a step, almost linear, and perfectly plastic.
        voce(150.0, 320.0, 3000.0),
        voce(250.0, 5000.0, 0.02),
        voce(200.0, 200.0, 10.0),
    ] {
        for angle in [0.0, 30.0] {
            let found = compare_all(law, &increments, angle);
            println!("{law:?} {angle}: {}", short(&found));
            for (worst, found) in worst.iter_mut().zip(found) {
                *worst = (worst.0.max(found.0), worst.1.max(found.1));
            }
        }
    }
    println!(
        "largest, von Mises, Hill48, Yld2000 with 6 and 8: {}",
        short(&worst)
    );
    for (stress, peeq) in worst {
        // Strain is stored as f32, which leaves 1e-7 of a path of length 1.7.
        assert!(stress < 1e-4 && peeq < 3e-7);
    }
}

/// Random paths with steps from 1e-7 to 0.1, and random parameters. Hard for the return
/// mapping: tiny excess over the yield stress, very long returns, reversals, and laws which
/// saturate within a small part of a step.
#[test]
fn return_mapping_holds_for_extreme_steps_and_parameters() {
    let mut draw = random(1);
    let shape = (16, 16);
    let mut worst = [(0.0_f64, 0.0_f64); 4];
    for round in 0..60 {
        let steps = (0..12).map(|_| {
            let mut step = Tensor2D::new(shape.0, shape.1);
            for i in 0..shape.0 * shape.1 {
                let size = 10_f64.powf(-7.0 + 6.0 * draw());
                let mut value = || f64::from((size * (2.0 * draw() - 1.0)) as f32);
                step.set_point(i / shape.1, i % shape.1, value(), value(), value());
            }
            step
        });
        let increments = TimeSeries {
            time_steps: steps.collect(),
            shape,
        };
        let y0 = 50.0 + 400.0 * draw();
        let law = voce(
            y0,
            y0 + 10_f64.powf(-2.0 + 5.5 * draw()),
            10_f64.powf(-3.0 + 8.0 * draw()),
        );
        let found = compare_all(law, &increments, 90.0 * draw());
        for (worst, found) in worst.iter_mut().zip(found) {
            assert!(
                found.0 < 1e-3 && found.1 < 1e-7,
                "round {round}: {found:?} {law:?}"
            );
            *worst = (worst.0.max(found.0), worst.1.max(found.1));
        }
    }
    println!("largest: {}", short(&worst));
}

// --------------------------------------------------------------- a field of strain

struct Data {
    /// ln V, for small strain.
    strain: TimeSeries,
    deformation: GradientSeries,
    coords: Coords,
    uniform: VirtualGradient,
}

/// A sheet of 20 x 24 mm under tension with a band of high strain in the middle, up to
/// about `largest`, shear and rotation. The shape of the field changes with the load, and
/// one corner is outside the specimen.
fn made_up(largest: f64, shape: (usize, usize), steps: usize) -> Data {
    let (width, height) = (20.0, 24.0);
    let axis = |i: usize, n: usize, l: f64| l * ((i as f64 + 0.5) / n as f64 - 0.5);
    let inside = |i: usize, j: usize| i + j > shape.0 / 6;
    let grid = |f: &dyn Fn(usize, usize) -> f64| {
        Array2::from_shape_fn(
            shape,
            |(i, j)| if inside(i, j) { f(i, j) } else { f64::NAN },
        )
    };
    let x = grid(&|_, j| axis(j, shape.1, width));
    let y = grid(&|i, _| axis(i, shape.0, height));
    let time_steps = (1..=steps).map(|t| {
        let load = (t as f64 / steps as f64).powf(1.5);
        let mut parts = [(); 4].map(|_| Array2::from_elem(shape, f64::NAN));
        for ((i, j), x) in x.indexed_iter().filter(|(_, x)| x.is_finite()) {
            let y = y[[i, j]];
            // The band narrows as the load grows.
            let across = y + 0.25 * x;
            let band = (-(across / (6.0 - 3.0 * load)).powi(2)).exp();
            let size =
                largest * load * (0.02 + 0.98 * band * (1.0 + 0.5 * (PI * x / width).sin()) / 1.5);
            let values = [
                1.0 - 0.42 * size,
                0.25 * size * (PI * y / height).cos(),
                -0.1 * size,
                1.0 + size,
            ];
            for (part, value) in parts.iter_mut().zip(values) {
                part[[i, j]] = value;
            }
        }
        let [c11, c12, c21, c22] = parts;
        Gradient2D { c11, c12, c21, c22 }
    });
    let deformation = GradientSeries {
        time_steps: time_steps.collect(),
        shape,
    };
    let cell = width * height / (shape.0 * shape.1) as f64;
    Data {
        strain: spatial_log_strain(&deformation),
        uniform: VirtualGradient::uniform_tension(shape, steps, height),
        coords: Coords::from_arrays(x, y, Array2::from_elem(shape, 1.5 * cell)),
        deformation,
    }
}

fn sheet() -> &'static Data {
    static DATA: OnceLock<Data> = OnceLock::new();
    DATA.get_or_init(|| made_up(0.12, (24, 20), 20))
}

impl Data {
    /// With a force of zero.
    fn problem(&self, large: bool, angle: f64) -> Problem {
        let fields = std::slice::from_ref(&self.uniform);
        let area = &self.coords.area;
        let zero = Force::from_vec(vec![0.0; self.strain.ntime()]);
        if large {
            Problem::large_deformation(ELASTICITY, &self.deformation, fields, area, &zero)
        } else {
            Problem::small_strain(ELASTICITY, &self.strain, fields, area, &zero)
        }
        .unwrap()
        .with_material_angle(angle)
        .unwrap()
    }

    /// In equilibrium with the stress of the scalar reference, for every virtual field.
    fn balanced<M: Reference>(&self, truth: M, large: bool, angle: f64) -> Problem {
        let increments = if large {
            log_strain(&self.deformation).unwrap().compute_increments()
        } else {
            self.strain.compute_increments()
        };
        let (mut stress, _) = truth.reference(&increments, angle);
        if large {
            apply_elastic_volume_change(&mut stress, E, NU);
        }
        let mut problem = self.problem(large, angle);
        problem.set_balanced_stress(&stress).unwrap();
        problem
    }

    fn fields<M: Parameters>(
        &self,
        problem: &Problem,
        kind: SensitivityKind,
        perturbation: f64,
    ) -> SensitivityFields<M> {
        let options = SensitivityOptions {
            kind,
            elements: [6, 6],
            perturbation,
            ..Default::default()
        };
        SensitivityFields::for_model(problem, &self.coords, options).unwrap()
    }

    /// From tests at several `angles`, with the uniform field if `kind` is `None`.
    fn identify<M: Reference, N: Parameters>(
        &self,
        truth: M,
        large: bool,
        angles: &[f64],
        kind: Option<SensitivityKind>,
        (start, bounds): (N, Option<&Bounds<N>>),
    ) -> Fit<N> {
        let tests = angles.iter().map(|&a| self.balanced(truth, large, a));
        let lm = LmOptions::default();
        let Some(kind) = kind else {
            let tests: Vec<_> = tests.collect();
            return identify_tests(&tests, start, bounds, &lm).unwrap();
        };
        let mut tests: Vec<_> = tests
            .map(|problem| {
                let fields = self.fields(&problem, kind, 0.15);
                (problem, fields)
            })
            .collect();
        let rule = UpdateRule::SELECTIVE;
        identify_tests_with_sensitivity(&mut tests, start, bounds, &lm, rule).unwrap()
    }
}

// --------------------------------------------------------------------- derivatives

/// Exact against central differences, as a fraction of the largest value.
fn check_jacobian<M: Parameters>(problem: &Problem, params: M) -> f64 {
    let exact = problem.evaluate(params).unwrap().jacobian;
    let values = params.values();
    let mut largest = 0.0_f64;
    for (j, name) in M::NAMES.iter().enumerate() {
        let step = 1e-5 * values[j];
        let side = |change: f64| {
            let mut values = values;
            values[j] += change;
            problem.evaluate(M::from_values(values)).unwrap().residuals
        };
        let (up, down) = (side(step), side(-step));
        let scale = exact.iter().fold(0.0_f64, |m, row| m.max(row[j].abs()));
        let error =
            |(i, row): (usize, &M::Values)| (row[j] - (up[i] - down[i]) / (2.0 * step)).abs();
        let worst = exact.iter().enumerate().map(error).fold(0.0, f64::max) / scale;
        assert!(
            scale > 0.0 && worst < 1e-4,
            "{params:?} {name}: {worst:.1e}"
        );
        largest = largest.max(worst);
    }
    largest
}

fn check_jacobian_with_fields<M: Parameters>(large: bool, angle: f64, params: M) -> f64 {
    let errors = KINDS.map(|kind| {
        let mut problem = sheet().problem(large, angle);
        if let Some(kind) = kind {
            let mut fields = sheet().fields(&problem, kind, 0.15);
            problem
                .update_sensitivity_fields(&mut fields, params)
                .unwrap();
        }
        check_jacobian(&problem, params)
    });
    errors.into_iter().fold(0.0, f64::max)
}

#[test]
fn jacobian_matches_central_differences() {
    let mut worst = [0.0_f64; 4];
    for law in [TRUTH, voce(150.0, 320.0, 80.0), voce(200.0, 210.0, 3.0)] {
        for (large, angle) in [(false, 0.0), (true, 30.0)] {
            let found = [
                check_jacobian_with_fields(large, angle, law),
                check_jacobian_with_fields(large, angle, hill(law)),
                check_jacobian_with_fields(large, angle, yld::<_, 6>(law)),
                check_jacobian_with_fields(large, angle, yld::<_, 8>(law).rolling()),
            ];
            println!("{law:?} large {large} {angle}: {found:?}");
            for (worst, found) in worst.iter_mut().zip(found) {
                *worst = worst.max(found);
            }
        }
    }
    println!("largest: {worst:?}");
}

/// Yield stresses tied to `Y0` make Hill48 von Mises, by another kernel.
#[test]
fn hill48_with_equal_yield_stresses_is_the_same() {
    let problem = sheet().problem(true, 0.0);
    let isotropic = HillParams {
        hardening: TRUTH,
        yield_stresses: YieldStresses::isotropic(TRUTH.y0),
    };
    let one = problem.evaluate(TRUTH).unwrap();
    let other = problem.evaluate(isotropic).unwrap();
    for (a, b) in one.residuals.iter().zip(&other.residuals) {
        assert!((a - b).abs() < 1e-5, "{a} {b}");
    }
    let largest = |j: usize| (one.jacobian.iter()).fold(0.0_f64, |m, row| m.max(row[j].abs()));
    for (row, other) in one.jacobian.iter().zip(&other.jacobian) {
        let [y0, y_inf, c, s22, s33, s12] = *other;
        let tied = [y0 + s22 + s33 + s12 / 3.0_f64.sqrt(), y_inf, c];
        for j in 0..3 {
            assert!((row[j] - tied[j]).abs() < 1e-7 * largest(j));
        }
    }
}

/// `c alphas` with the law `c Y(c p)` is the same Yld2000-2D material.
#[test]
fn rescaled_yld2000_is_the_same_material() {
    let problem = sheet().problem(true, 45.0);
    let params = yld::<_, 6>(TRUTH);
    let other = params.rescaled(1.3).hardening;
    for (found, expected) in other.values().iter().zip(TRUTH.values()) {
        assert!((found / expected - 1.3).abs() < 1e-12);
    }
    let one = problem.evaluate(params).unwrap().residuals;
    let size = one.iter().fold(0.0_f64, |m, r| m.max(r.abs()));
    for other in [params.rescaled(1.3), params.rolling().full()] {
        let other = problem.evaluate(other).unwrap().residuals;
        for (a, b) in one.iter().zip(&other) {
            assert!((a - b).abs() < 1e-8 * size, "{a} {b}");
        }
    }
}

// ------------------------------------------------------------------------ recovery

fn largest_error<M: Parameters>(found: M, truth: M) -> f64 {
    let (found, truth) = (found.values(), truth.values());
    let pairs = found.as_ref().iter().zip(truth.as_ref());
    pairs.map(|(f, t)| (f / t - 1.0).abs()).fold(0.0, f64::max)
}

/// Wide limits, which say little more than that the material is a metal: those of the
/// command line.
const BOUNDS: Bounds<VoceParams> = Bounds {
    lower: voce(10.0, 10.0, 0.01),
    upper: voce(2000.0, 10_000.0, 1000.0),
};

/// The first three are those of the command line.
const STARTS: [VoceParams; 5] = [
    voce(200.0, 400.0, 10.0),
    voce(300.0, 350.0, 50.0),
    voce(100.0, 1000.0, 3.0),
    voce(400.0, 2000.0, 30.0),
    voce(60.0, 70.0, 1.0),
];

#[test]
fn von_mises_parameters_are_recovered_from_far_starts() {
    let mut failed = 0;
    for truth in [TRUTH, voce(150.0, 250.0, 60.0), voce(230.0, 800.0, 4.0)] {
        for (large, kind) in [false, true]
            .into_iter()
            .flat_map(|l| KINDS.map(|k| (l, k)))
        {
            for start in STARTS {
                let from = (start, Some(&BOUNDS));
                let fit = sheet().identify(truth, large, &[0.0], kind, from);
                let error = largest_error(fit.params, truth);
                println!(
                    "{truth:?} large {large} {kind:?} from {start:?}: {error:.1e}, {} + {}",
                    fit.evaluations, fit.field_updates
                );
                // With the uniform field, nearly perfect plasticity can lead to a false
                // minimum, which shows: `C` is on its bound.
                let known = start == STARTS[4] && kind.is_none();
                if known && BOUNDS.active(&fit.params) == ["C"] {
                    println!("  on a bound {fit:?}");
                } else if !fit.converged || error > 1e-3 {
                    println!("  FAILED {fit:?}");
                    failed += 1;
                }
            }
        }
    }
    assert_eq!(failed, 0);
}

#[test]
fn hill48_parameters_are_recovered_from_far_starts() {
    let truth = hill(TRUTH);
    let set = |values| HillParams::<VoceParams>::from_values(values);
    let bounds = Bounds {
        lower: set([40.0, 40.0, 0.1, 60.0, 60.0, 30.0]),
        upper: set([800.0, 3000.0, 500.0, 500.0, 500.0, 300.0]),
    };
    let mut failed = 0;
    for start in [
        [200.0, 400.0, 10.0, 200.0, 200.0, 115.0],
        [300.0, 350.0, 50.0, 260.0, 280.0, 150.0],
        [100.0, 1000.0, 3.0, 110.0, 105.0, 70.0],
    ] {
        for (large, kind) in [false, true].into_iter().zip([None, KINDS[1]]) {
            let from = (set(start), Some(&bounds));
            let fit = sheet().identify(truth, large, &[0.0, 45.0, 90.0], kind, from);
            let error = largest_error(fit.params, truth);
            println!("large {large} {kind:?}: {error:.1e} {fit:?}");
            failed += usize::from(!fit.converged || error > 1e-3);
        }
    }
    assert_eq!(failed, 0);
}

#[test]
fn yld2000_materials_are_recovered_from_far_starts() {
    let truth = yld::<_, 6>(TRUTH).rolling();
    let set = |hardening, others| Yld2000Rolling::<VoceParams, 6> { hardening, others };
    let bounds = Bounds {
        lower: set(voce(40.0, 40.0, 0.1), [0.3; 7]),
        upper: set(voce(800.0, 3000.0, 500.0), [3.0; 7]),
    };
    let criterion = truth.full().criterion().unwrap();
    let mut failed = 0;
    for start in [
        set(STARTS[0], [1.0; 7]),
        set(STARTS[1], [0.8, 1.0, 1.1, 0.8, 1.1, 1.1, 0.9]),
        set(STARTS[2], [1.0; 7]),
    ] {
        let from = (start, Some(&bounds));
        let fit = sheet().identify(truth, true, &[30.0, 45.0, 60.0], KINDS[1], from);
        let mut error = largest_error(fit.params.hardening, TRUTH);
        // The alphas themselves are not unique.
        let found = fit.params.full().criterion().unwrap();
        for angle in (0..=90).step_by(15).map(f64::from) {
            let ratio = found.yield_stress_ratio(angle) / criterion.yield_stress_ratio(angle);
            let lankford = found.lankford(angle) / criterion.lankford(angle);
            error = error.max((ratio - 1.0).abs().max(0.1 * (lankford - 1.0).abs()));
        }
        println!("{error:.1e} {fit:?}");
        failed += usize::from(!fit.converged || error > 1e-3);
    }
    assert_eq!(failed, 0);
}

// ----------------------------------------------------------------- what is allowed

#[test]
fn softening_and_rates_without_meaning_are_rejected() {
    let bad = [
        voce(0.0, 300.0, 10.0),
        voce(200.0, 199.9, 10.0),
        voce(200.0, 300.0, 0.0),
        voce(200.0, 300.0, -5.0),
        // Would harden, but faster and faster.
        voce(200.0, 100.0, -5.0),
        voce(200.0, f64::INFINITY, 10.0),
        voce(200.0, f64::NAN, 10.0),
        voce(200.0, 300.0, f64::NAN),
    ];
    for law in bad {
        for error in [
            FastModel::new(ELASTICITY, law).unwrap_err(),
            FastModel::new(ELASTICITY, hill(law)).unwrap_err(),
            FastModel::new(ELASTICITY, yld::<_, 6>(law)).unwrap_err(),
        ] {
            assert!(
                matches!(error, FastError::InvalidHardening(what) if what.contains("Yinf >= Y0")),
                "{law:?}: {error:?}"
            );
        }
    }
    assert_eq!(VoceParams::NAMES, ["Y0", "Yinf", "C"]);
    assert_eq!(TRUTH.values(), [180.0, 380.0, 12.0]);
    assert_eq!(hill(TRUTH).values()[..3], TRUTH.values());
    assert_eq!(yld::<_, 6>(TRUTH).values()[..3], TRUTH.values());
}

/// `Yinf = Y0` is linear hardening without H, and a small `C p` is linear hardening.
#[test]
fn the_limits_are_perfect_plasticity_and_linear_hardening() {
    let problem = sheet().problem(true, 0.0);
    let linear = |y0, h| problem.evaluate(LinearHardeningParams { y0, h }).unwrap();
    let perfect = problem.evaluate(voce(200.0, 200.0, 10.0)).unwrap();
    let expected = linear(200.0, 0.0).residuals;
    let size = expected.iter().fold(0.0_f64, |m, r| m.max(r.abs()));
    for ((a, b), row) in perfect
        .residuals
        .iter()
        .zip(&expected)
        .zip(&perfect.jacobian)
    {
        assert!((a - b).abs() < 1e-8 * size, "{a} {b}");
        assert!(row[1].is_finite() && row[2] == 0.0);
    }
    let gentle = problem.evaluate(voce(200.0, 1.5e7 + 200.0, 1e-4)).unwrap();
    for (a, b) in gentle
        .residuals
        .iter()
        .zip(&linear(200.0, 1500.0).residuals)
    {
        // C p / 2 of the hardening is missing.
        assert!((a - b).abs() < 1e-5 * size, "{a} {b}");
    }
}

/// `Yinf` within `dX` of `Y0` goes up instead of down, as going down means softening.
#[test]
fn sensitivity_fields_work_close_to_perfect_plasticity() {
    fn check<M: Reference>(params: M) {
        for perturbation in [0.01, 0.15, 0.5] {
            for kind in [SensitivityKind::Total, SensitivityKind::Incremental] {
                let mut problem = sheet().balanced(params, true, 30.0);
                let mut fields = sheet().fields(&problem, kind, perturbation);
                problem
                    .update_sensitivity_fields(&mut fields, params)
                    .unwrap();
                let found = problem.evaluate(params).unwrap();
                assert!(found.residuals.iter().all(|r| r.abs() < 1e-5));
                for j in 0..M::NAMES.len() {
                    // Every field exists, and every parameter acts on some residual.
                    let node = (0..sheet().strain.ntime())
                        .flat_map(|t| fields.displacements(j, t))
                        .fold(0.0_f64, |m, u| m.max(u.abs()));
                    let slope = (found.jacobian.iter()).fold(0.0_f64, |m, r| m.max(r[j].abs()));
                    assert!(node > 0.0 && slope > 0.0, "{params:?} {}", M::NAMES[j]);
                }
            }
        }
    }
    for law in [TRUTH, voce(200.0, 220.0, 10.0)] {
        check(law);
        check(hill(law));
        check(yld::<_, 6>(law).rolling());
    }
}

/// A step into softening is turned back, also without bounds, and a bound holds.
#[test]
fn identification_stays_out_of_softening() {
    let truth = voce(200.0, 215.0, 20.0);
    for kind in KINDS {
        let from = (voce(120.0, 500.0, 5.0), None);
        let fit = sheet().identify(truth, false, &[0.0], kind, from);
        println!("{kind:?}: {fit:?}");
        assert!(fit.converged && largest_error(fit.params, truth) < 1e-3);
    }
    let mut limits = BOUNDS;
    limits.upper.c = 8.0;
    let from = (STARTS[2], Some(&limits));
    let fit = sheet().identify(TRUTH, false, &[0.0], None, from);
    println!("{fit:?}");
    assert!(fit.converged && fit.params.c == 8.0);
    assert_eq!(limits.active(&fit.params), ["C"]);
    assert!(fit.params.y_inf > TRUTH.y_inf);
}

/// Linear hardening is the end of the valley of `Yinf` and `C`: the fit goes to the bound of
/// `Yinf` in a few steps, and gives the initial slope.
#[test]
fn linear_hardening_ends_on_the_bound_of_saturation() {
    let truth = voce(210.0, 1.6e6 + 210.0, 1e-3);
    for kind in [None, KINDS[1]] {
        for start in &STARTS[..3] {
            let fit = sheet().identify(truth, true, &[0.0], kind, (*start, Some(&BOUNDS)));
            println!("{kind:?} from {start:?}: {fit:?}");
            assert!(fit.converged && fit.evaluations < 60);
            assert_eq!(BOUNDS.active(&fit.params), ["Yinf"]);
            let VoceParams { y0, y_inf, c } = fit.params;
            assert!(((y_inf - y0) * c / 1600.0 - 1.0).abs() < 0.02);
        }
    }
}

/// Standard deviations in percent of the parameters, and the correlation of `Yinf` and
/// `C`, for noise of 10 N in every force and the uniform field.
fn identifiability(data: &Data, law: VoceParams) -> ([f64; 3], f64) {
    let jacobian = data.problem(true, 0.0).evaluate(law).unwrap().jacobian;
    let values = law.values();
    let j = DMatrix::from_fn(jacobian.len(), 3, |i, j| jacobian[i][j] * values[j]);
    let covariance = (j.transpose() * j).try_inverse().unwrap() * 100.0;
    let deviation = |i: usize| covariance[(i, i)].sqrt();
    let correlation = covariance[(1, 2)] / (deviation(1) * deviation(2));
    ([0, 1, 2].map(|i| 100.0 * deviation(i)), correlation)
}

/// While `C p` is small only the initial slope `(Yinf - Y0) C` counts.
#[test]
fn small_strain_determines_only_the_initial_slope() {
    println!("largest strain x C | Y0, Yinf, C in % | correlation of Yinf and C");
    let mut found = Vec::new();
    for largest in [0.004, 0.01, 0.03, 0.12, 0.5] {
        let data = made_up(largest, (24, 20), 20);
        let (deviations, correlation) = identifiability(&data, TRUTH);
        println!(
            "| {largest} | {:.2} | {deviations:.2?} | {correlation:.4} |",
            largest * TRUTH.c
        );
        found.push((deviations, correlation));
    }
    let (few, many) = (found[1], found[3]);
    assert!(few.1 < -0.99 && few.0[1] > 20.0 * many.0[1] && few.0[2] > 20.0 * many.0[2]);
    assert!(many.0[1] < 5.0 && many.0[2] < 10.0 && found[4].0[1] < 1.0);
}

// -------------------------------------------------------------------- command line

/// A folder of raw displacements: homogeneous uniaxial tension in large deformation of a
/// material with Voce hardening.
struct Folder(PathBuf);

const THICKNESS: f64 = 2.0;

impl Folder {
    fn new(name: &str, law: VoceParams) -> Self {
        let dir = std::env::temp_dir().join(format!("vfm_voce_{}_{name}", std::process::id()));
        for sub in ["Ux", "Uy"] {
            std::fs::create_dir_all(dir.join(sub)).unwrap();
        }
        let (ny, nx, pitch) = (15, 9, 0.5);
        let grid = |file: &str, value: &dyn Fn(f64, f64) -> f64| {
            let line = |row: usize| {
                let y = (ny - 1 - row) as f64 * pitch;
                let cells = (0..nx).map(|col| value(col as f64 * pitch, y).to_string());
                cells.collect::<Vec<_>>().join(",") + "\n"
            };
            std::fs::write(dir.join(file), (0..ny).map(line).collect::<String>()).unwrap();
        };
        grid("X.csv", &|x, _| x);
        grid("Y.csv", &|_, y| y);
        let mut force = String::new();
        for t in 0..16 {
            // Up to 15% plastic strain, the first steps elastic.
            let plastic = 0.15 * (f64::from(t - 2).max(0.0) / 13.0).powi(2);
            let stress = match t {
                0..3 => law.y0 * f64::from(t + 1) / 3.0,
                _ => law.y_inf - (law.y_inf - law.y0) * (-law.c * plastic).exp(),
            };
            let across = (-NU * stress / E - 0.5 * plastic).exp();
            let along = (stress / E + plastic).exp();
            grid(&format!("Ux/{t}.csv"), &|x, _| (across - 1.0) * x);
            grid(&format!("Uy/{t}.csv"), &|_, y| (along - 1.0) * y);
            let volume = ((1.0 - 2.0 * NU) / E * stress).exp();
            let section = nx as f64 * pitch * THICKNESS;
            force += &format!("{}\n", volume * stress / along * section);
        }
        std::fs::write(dir.join("FGlob.csv"), force).unwrap();
        Self(dir)
    }

    fn run(&self, extra: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_vfm_rust"))
            .arg(&self.0)
            .args(["--smoothing", "none", "--hardening", "voce"])
            .args(["--youngs-modulus", "200000", "--poisson-ratio", "0.3"])
            .args(["--thickness", "2", "--repeats", "1", "--threads", "2"])
            .args(extra)
            .output()
            .unwrap()
    }

    fn output(&self, extra: &[&str]) -> String {
        let out = self.run(extra);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "{extra:?}: {stderr}");
        String::from_utf8(out.stdout).unwrap()
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// The rows of the table of results: the start, then the three parameters.
fn rows(text: &str) -> Vec<(String, Vec<f64>)> {
    let table = text
        .lines()
        .skip_while(|l| !l.starts_with("start (Y0, Yinf, C)"));
    let rows = table.skip(1).take_while(|l| !l.is_empty());
    rows.map(|line| {
        let words = line.split_whitespace();
        let numbers = words.filter_map(|w| w.trim_end_matches(',').parse().ok());
        (
            line.to_string(),
            numbers.skip(3).take(3).collect::<Vec<f64>>(),
        )
    })
    .collect()
}

#[test]
fn the_command_line_identifies_voce_hardening() {
    let folder = Folder::new("recovery", TRUTH);
    for (extra, count) in [
        (&["--scalar"][..], 3),
        (&["--start", "60,70,1", "--start", "500,3000,80"], 2),
    ] {
        let text = folder.output(extra);
        let rows = rows(&text);
        assert_eq!(rows.len(), count, "{text}");
        for (line, found) in rows {
            assert!(
                !line.contains("NOT CONVERGED") && !line.contains("BOUND"),
                "{line}"
            );
            for (found, truth) in found.iter().zip(TRUTH.values()) {
                assert!((found / truth - 1.0).abs() < 2e-3, "{line}");
            }
        }
    }
    let limits = ["--lower", "10,10,20", "--upper", "900,900,100"];
    let text = folder.output(&limits);
    for (line, found) in rows(&text) {
        assert!(
            found[2] == 20.0 && line.ends_with("ON A BOUND: C"),
            "{line}"
        );
    }
}

#[test]
fn the_command_line_explains_voce_hardening() {
    let folder = Folder::new("errors", TRUTH);
    for (extra, expected) in [
        (
            &["--start", "300,200,10"][..],
            "a start point Y0,Yinf,C with Y0 > 0, Yinf >= Y0 and C > 0",
        ),
        (&["--start", "200,300,0"], "C > 0"),
        (&["--start", "200,300"], "a start point Y0,Yinf,C"),
        (&["--lower", "200,100,1"], "a bound --lower Y0,Yinf,C"),
    ] {
        let out = folder.run(extra);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success(), "{extra:?} succeeded");
        assert!(
            stderr.contains(expected) && !stderr.contains("panicked"),
            "{stderr}"
        );
    }
    let help = folder.output(&["--help"]);
    for expected in [
        "Y = Yinf - (Yinf - Y0) exp(-C p)",
        "Y0,Yinf,C for voce",
        "200,400,10  300,350,50  100,1000,3 for voce",
    ] {
        assert!(help.contains(expected), "{expected}: {help}");
    }
}

// -------------------------------------------------------------------------- timing

/// The made-up sheet with as many points as `full_data`, or the strain of the dataset
/// named by `VFM_TIMING_DATASET`.
fn timing_data() -> Data {
    let Ok(name) = std::env::var("VFM_TIMING_DATASET") else {
        return made_up(0.05, (145, 120), 50);
    };
    let dataset = Dataset::find(&name).unwrap();
    let data = dataset.load().unwrap();
    Data {
        deformation: dataset.load_deformation(&data).unwrap(),
        uniform: data.uniform_gradient(),
        strain: data.strain,
        coords: data.coords,
    }
}

/// Milliseconds of `repeats` runs.
fn time(repeats: usize, mut run: impl FnMut()) -> Vec<f64> {
    let times = (0..repeats).map(|_| {
        let start = Instant::now();
        run();
        start.elapsed().as_secs_f64() * 1e3
    });
    times.collect()
}

/// Stress alone, then work and Jacobian, for large deformation.
fn kernel_times<M: Parameters>(problem: &Problem, params: M) -> [Vec<f64>; 2] {
    const REPEATS: usize = 10;
    let mut history = StressHistory::for_strain(problem.strain());
    let model = FastModel::new(ELASTICITY, params).unwrap();
    let stress = time(REPEATS, || {
        model.stress_into(problem.strain(), &mut history).unwrap();
    });
    let work = time(REPEATS, || {
        black_box(problem.evaluate(params).unwrap());
    });
    [stress, work]
}

fn law_times<L: Yld2000Law + Parameters>(problem: &Problem, law: L) -> [[Vec<f64>; 2]; 3] {
    [
        kernel_times(problem, law),
        kernel_times(problem, hill(law)),
        kernel_times(problem, yld::<_, 6>(law)),
    ]
}

/// The laws give about the same flow curve up to 5% strain.
#[test]
#[ignore = "timings for docs/agents/records/voce-hardening.md, prints only; run alone and in release mode"]
fn study_timings() {
    let data = timing_data();
    let problem = data.problem(true, 0.0);
    println!("{} points", problem.strain().len());
    type Run<'a> = dyn Fn() -> [[Vec<f64>; 2]; 3] + Sync + 'a;
    let laws: [(&str, &Run); 4] = [
        ("linear", &|| {
            law_times(
                &problem,
                LinearHardeningParams {
                    y0: 210.0,
                    h: 1600.0,
                },
            )
        }),
        ("Swift", &|| {
            let (k, epsilon_0, n) = (530.0, 0.01, 0.23);
            law_times(&problem, SwiftParams { k, epsilon_0, n })
        }),
        ("Ludwik", &|| {
            let (y0, k, n) = (174.0, 504.0, 0.51);
            law_times(&problem, LudwikParams { y0, k, n })
        }),
        ("Voce", &|| law_times(&problem, voce(185.0, 300.0, 25.0))),
    ];
    println!("| threads | criterion | law | stress, min / median ms | work and J |");
    for threads in [1, 4] {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build();
        pool.unwrap().install(|| {
            // In turn, so that a disturbance from outside does not hit one alone.
            let mut times = laws.map(|_| [(); 3].map(|_| [(); 2].map(|_| Vec::new())));
            for _ in 0..5 {
                for ((_, run), times) in laws.iter().zip(&mut times) {
                    for (all, new) in times.iter_mut().flatten().zip(run().into_iter().flatten()) {
                        all.extend(new);
                    }
                }
            }
            for (i, criterion) in ["von Mises", "Hill48", "Yld2000-2D"].iter().enumerate() {
                for ((law, _), times) in laws.iter().zip(&mut times) {
                    let [stress, work] = times[i].each_mut().map(|t| {
                        t.sort_by(f64::total_cmp);
                        format!("{:.2} / {:.2}", t[0], t[t.len() / 2])
                    });
                    println!("| {threads} | {criterion} | {law} | {stress} | {work} |");
                }
            }
        });
    }
}
