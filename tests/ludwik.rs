//! Von Mises with Ludwik (and Swift) hardening in the fast path. Most tests use a made-up
//! strain field and need no data.

use std::f64::consts::PI;
use std::hint::black_box;
use std::sync::OnceLock;
use std::time::Instant;

use nalgebra::DMatrix;
use ndarray::Array2;
use vfm_rust::constitutive::Unloading;
use vfm_rust::constitutive::hardening::{Hardening, LudwikHardening, SwiftHardening};
use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::datasets::{Dataset, LUDWIK_DATASETS};
use vfm_rust::fast::{
    Backend, Bounds, Elasticity, FastError, FastModel, Fit, HardeningParameters, HillParams,
    LinearHardeningParams, LmOptions, LudwikParams, PackedStrain, Parameters, Problem,
    SensitivityFields, SensitivityKind, SensitivityOptions, StressHistory, SwiftParams, UpdateRule,
    YieldStresses, identify_tests, identify_tests_with_sensitivity,
};
use vfm_rust::kinematics::{apply_elastic_volume_change, log_strain, spatial_log_strain};
use vfm_rust::{Coords, Force, Gradient2D, GradientSeries, Tensor2D, TimeSeries, VirtualGradient};

const E: f64 = 200_000.0;
const NU: f64 = 0.3;
const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: E,
    poisson_ratio: NU,
};
/// About DC04 steel.
const TRUTH: LudwikParams = ludwik(174.0, 504.0, 0.51);
const SWIFT: SwiftParams = SwiftParams {
    k: 530.0,
    epsilon_0: 0.01,
    n: 0.23,
};
const OPTIONS: [Unloading; 4] = [
    Unloading::Elastic,
    Unloading::Hold,
    Unloading::Extrapolate,
    Unloading::HoldUntilYield,
];
const KINDS: [Option<SensitivityKind>; 3] = [
    None,
    Some(SensitivityKind::Total),
    Some(SensitivityKind::Incremental),
];

const fn ludwik(y0: f64, k: f64, n: f64) -> LudwikParams {
    LudwikParams { y0, k, n }
}

/// Wide limits, which say little more than that the material is a metal.
fn bounds() -> Bounds<LudwikParams> {
    Bounds {
        lower: ludwik(20.0, 20.0, 0.05),
        upper: ludwik(1000.0, 5000.0, 1.0),
    }
}

/// A law in the scalar reference.
trait Scalar: HardeningParameters + Parameters {
    fn law(&self) -> Box<dyn Hardening>;

    fn scalar(&self) -> VMPlasticity {
        VMPlasticity::new(E, NU, self.law())
    }
}

impl Scalar for LudwikParams {
    fn law(&self) -> Box<dyn Hardening> {
        Box::new(LudwikHardening {
            yield_stress_0: self.y0,
            hardening_modulus: self.k,
            n: self.n,
        })
    }
}

impl Scalar for SwiftParams {
    fn law(&self) -> Box<dyn Hardening> {
        Box::new(SwiftHardening {
            k: self.k,
            epsilon_0: self.epsilon_0,
            n: self.n,
        })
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

struct Data {
    /// ln V, for small strain.
    strain: TimeSeries,
    deformation: GradientSeries,
    coords: Coords,
    uniform: VirtualGradient,
}

/// A sheet of 20 x 24 mm under tension with a band of high strain in the middle, up to
/// `largest`, and shear, over 40 load steps. The shape of the field changes with the
/// load, and one corner is outside the specimen. `noise` is the amplitude of random
/// numbers on every component.
fn made_up(largest: f64, noise: f64) -> Data {
    let shape = (30, 25);
    let (width, height) = (20.0, 24.0);
    let steps = 40;
    let mut draw = random(7);
    let axis = |i: usize, n: usize, l: f64| l * ((i as f64 + 0.5) / n as f64 - 0.5);
    let inside = |i: usize, j: usize| i + j > 5;
    let grid = |f: &mut dyn FnMut(usize, usize) -> f64| {
        Array2::from_shape_fn(
            shape,
            |(i, j)| if inside(i, j) { f(i, j) } else { f64::NAN },
        )
    };
    let x = grid(&mut |_, j| axis(j, shape.1, width));
    let y = grid(&mut |i, _| axis(i, shape.0, height));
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
                part[[i, j]] = value + noise * (2.0 * draw() - 1.0);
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

fn clean() -> &'static Data {
    static DATA: OnceLock<Data> = OnceLock::new();
    DATA.get_or_init(|| made_up(0.12, 0.0))
}

fn noisy() -> &'static Data {
    static DATA: OnceLock<Data> = OnceLock::new();
    DATA.get_or_init(|| made_up(0.04, 3e-4))
}

impl Data {
    fn increments(&self, large: bool) -> TimeSeries {
        if large {
            log_strain(&self.deformation).unwrap().compute_increments()
        } else {
            self.strain.compute_increments()
        }
    }

    fn with_force(&self, large: bool, force: &Force) -> Problem {
        let fields = std::slice::from_ref(&self.uniform);
        let area = &self.coords.area;
        if large {
            Problem::large_deformation(ELASTICITY, &self.deformation, fields, area, force)
        } else {
            Problem::small_strain(ELASTICITY, &self.strain, fields, area, force)
        }
        .unwrap()
    }

    /// In equilibrium with the stress of the scalar reference, for every virtual field.
    fn balanced<M: Scalar>(&self, truth: M, large: bool, option: Unloading) -> Problem {
        let zero = Force::from_vec(vec![0.0; self.strain.ntime()]);
        let mut problem = self.with_force(large, &zero).with_unloading(option);
        let model = truth.scalar().with_unloading(option);
        let (mut stress, _) = model.calc_stress_from_increments(&self.increments(large));
        if large {
            apply_elastic_volume_change(&mut stress, E, NU);
        }
        problem.set_balanced_stress(&stress).unwrap();
        problem
    }

    fn fields<M: Parameters>(
        &self,
        problem: &Problem,
        kind: SensitivityKind,
    ) -> SensitivityFields<M> {
        let options = SensitivityOptions {
            kind,
            elements: [6, 6],
            ..Default::default()
        };
        SensitivityFields::for_model(problem, &self.coords, options).unwrap()
    }

    /// From one start, with one uniform field if `kind` is `None`.
    fn identify<M: Parameters>(
        &self,
        problem: Problem,
        kind: Option<SensitivityKind>,
        start: M,
        bounds: Option<&Bounds<M>>,
    ) -> Fit<M> {
        let lm = LmOptions::default();
        match kind {
            None => identify_tests(&[problem], start, bounds, &lm),
            Some(kind) => {
                let fields = self.fields(&problem, kind);
                let rule = UpdateRule::SELECTIVE;
                identify_tests_with_sensitivity(&mut [(problem, fields)], start, bounds, &lm, rule)
            }
        }
        .unwrap()
    }
}

fn backends() -> impl Iterator<Item = Backend> {
    [Backend::Avx512, Backend::Avx2, Backend::Portable]
        .into_iter()
        .filter(|b| b.is_available())
}

/// Largest difference from the scalar reference in stress, MPa, and in final plastic
/// strain, over all points, load steps and backends. The third value counts points which
/// differ by more than 1e-3 MPa, which are left out of the others.
fn compare<M: Scalar>(params: M, increments: &TimeSeries, option: Unloading) -> (f64, f64, usize) {
    // As stored, so that rounding of the input is not measured.
    let stored = |a: &Array2<f64>| a.mapv(|v| f64::from(v as f32));
    let increments = &TimeSeries {
        time_steps: (increments.time_steps.iter())
            .map(|e| Tensor2D::from_components(stored(&e.c11), stored(&e.c22), stored(&e.c12)))
            .collect(),
        shape: increments.shape,
    };
    let packed = PackedStrain::from_increments(increments).unwrap();
    let model = params.scalar().with_unloading(option);
    let (expected, expected_peeq) = model.calc_stress_from_increments(increments);
    let nx = increments.shape.1;
    let valid: Vec<usize> = (0..expected_peeq.len())
        .filter(|g| {
            let steps = &increments.time_steps;
            !steps.iter().any(|e| e.is_nan_at(g / nx, g % nx))
        })
        .collect();
    assert_eq!(valid.len(), packed.len());
    let mut history = StressHistory::for_strain(&packed);
    let (mut stress, mut peeq, mut different) = (0.0_f64, 0.0_f64, 0);
    for backend in backends() {
        let model = FastModel::new(ELASTICITY, params).unwrap();
        let model = model.with_backend(backend).with_unloading(option);
        model.stress_into(&packed, &mut history).unwrap();
        let found = model.plastic_strain(&packed);
        for (i, &g) in valid.iter().enumerate() {
            let mut error = 0.0_f64;
            for (t, expected) in expected.time_steps.iter().enumerate() {
                let (a, e) = (history.at(i, t), expected.at_point(g / nx, g % nx));
                for d in [a.0 - e.0, a.1 - e.1, a.2 - e.2] {
                    assert!(d.is_finite());
                    error = error.max(d.abs());
                }
            }
            if error > 1e-3 {
                different += 1;
                continue;
            }
            stress = stress.max(error);
            peeq = peeq.max((found[i] - expected_peeq[[g / nx, g % nx]]).abs());
        }
    }
    (stress, peeq, different)
}

#[test]
fn stress_and_plastic_strain_match_the_scalar_reference() {
    for large in [false, true] {
        let increments = clean().increments(large);
        let laws = [
            TRUTH,
            ludwik(120.0, 900.0, 0.12),
            ludwik(250.0, 1500.0, 1.0),
        ];
        let mut found = laws
            .map(|p| compare(p, &increments, Unloading::Elastic))
            .to_vec();
        found.push(compare(SWIFT, &increments, Unloading::Elastic));
        for (stress, peeq, different) in found {
            println!("large {large}: {stress:.1e} MPa, {peeq:.1e}");
            assert!(stress < 1e-4 && peeq < 1e-8 && different == 0);
        }
    }
}

/// `full_data`, on every point.
#[test]
fn stress_matches_the_scalar_reference_on_image_data() {
    let dataset = Dataset::find("full_data").unwrap();
    let data = dataset.load().unwrap();
    let f = dataset.load_deformation(&data).unwrap();
    for (name, increments) in [
        ("small", data.strain.compute_increments()),
        ("large", log_strain(&f).unwrap().compute_increments()),
    ] {
        let (stress, peeq, different) = compare(TRUTH, &increments, Unloading::Elastic);
        println!("{name}: {stress:.1e} MPa, {peeq:.1e}");
        assert!(stress < 1e-4 && peeq < 1e-8 && different == 0);
    }
}

/// Random strain paths with steps from 1e-7 to 0.1, and random parameters. Hard for the
/// return mapping: tiny excess over the yield stress, and very long returns.
#[test]
fn return_mapping_holds_for_extreme_steps_and_parameters() {
    let mut draw = random(1);
    let shape = (16, 16);
    let mut worst = [(0.0_f64, 0.0_f64); 2];
    for round in 0..60 {
        let steps = (0..12).map(|_| {
            let mut step = Tensor2D::new(shape.0, shape.1);
            for (y, x) in (0..shape.0).flat_map(|y| (0..shape.1).map(move |x| (y, x))) {
                let size = 10_f64.powf(-7.0 + 6.0 * draw());
                let mut value = || size * (2.0 * draw() - 1.0);
                step.set_point(y, x, value(), value(), value());
            }
            step
        });
        let increments = TimeSeries {
            time_steps: steps.collect(),
            shape,
        };
        let y0 = 50.0 + 400.0 * draw();
        let law = ludwik(y0, 10_f64.powf(3.5 * draw()), 0.05 + 0.95 * draw());
        let swift = SwiftParams {
            k: 100.0 + 900.0 * draw(),
            epsilon_0: 10_f64.powf(-5.0 + 4.0 * draw()),
            n: 0.05 + 0.95 * draw(),
        };
        let found = [
            compare(law, &increments, Unloading::Elastic),
            compare(swift, &increments, Unloading::Elastic),
        ];
        for (worst, found) in worst.iter_mut().zip(found) {
            assert!(
                found.2 == 0 && found.1 < 1e-7,
                "round {round}: {found:?} {law:?} {swift:?}"
            );
            *worst = (worst.0.max(found.0), worst.1.max(found.1));
        }
    }
    println!("largest, Ludwik and Swift: {worst:?}");
}

/// The general kernel for Hill48 with the yield stresses tied to `Y(0)`.
#[test]
fn hill48_with_equal_yield_stresses_is_the_same() {
    for large in [false, true] {
        let force = Force::from_vec(vec![1000.0; clean().strain.ntime()]);
        let problem = clean().with_force(large, &force);
        let hill = HillParams {
            hardening: TRUTH,
            yield_stresses: YieldStresses::isotropic(TRUTH.y0),
        };
        let (a, b) = (
            problem.evaluate(TRUTH).unwrap(),
            problem.evaluate(hill).unwrap(),
        );
        let largest = |j: usize| {
            a.jacobian
                .iter()
                .fold(0.0_f64, |m, row| m.max(row[j].abs()))
        };
        for (i, row) in a.jacobian.iter().enumerate() {
            assert!((a.residuals[i] - b.residuals[i]).abs() < 1e-5);
            let [y0, k, n, s22, s33, s12] = b.jacobian[i];
            // Y0 scales all four yield stresses.
            let tied = [y0 + s22 + s33 + s12 / 3.0_f64.sqrt(), k, n];
            for j in 0..3 {
                assert!(
                    (row[j] - tied[j]).abs() < 1e-7 * largest(j),
                    "{row:?} {tied:?}"
                );
            }
        }
    }
}

/// Exact against central differences, as fractions of the largest value.
fn check_jacobian<M: Parameters>(problem: &Problem, params: M, limit: f64) -> f64 {
    let exact = problem.evaluate(params).unwrap().jacobian;
    let values = params.values();
    let mut worst_of_all = 0.0_f64;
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
        assert!(scale > 0.0 && worst < limit, "{name}: {worst}");
        worst_of_all = worst_of_all.max(worst);
    }
    worst_of_all
}

#[test]
fn jacobian_matches_central_differences() {
    for large in [false, true] {
        for kind in KINDS {
            let force = Force::from_vec(vec![1000.0; clean().strain.ntime()]);
            let mut problem = clean().with_force(large, &force);
            if let Some(kind) = kind {
                let mut fields = clean().fields(&problem, kind);
                problem
                    .update_sensitivity_fields(&mut fields, TRUTH)
                    .unwrap();
            }
            let worst = [
                check_jacobian(&problem, TRUTH, 1e-3),
                check_jacobian(&problem, ludwik(120.0, 900.0, 0.12), 1e-3),
                check_jacobian(&problem, SWIFT, 1e-3),
            ];
            println!("large {large}, {kind:?}: {worst:?}");
        }
    }
}

#[test]
fn every_treatment_of_unloading_works_with_noise() {
    let increments = noisy().increments(false);
    for option in OPTIONS {
        let (stress, peeq, different) = compare(TRUTH, &increments, option);
        let force = Force::from_vec(vec![1000.0; increments.ntime()]);
        let problem = noisy().with_force(false, &force).with_unloading(option);
        let count = problem.count_unloading(TRUTH).unwrap();
        assert!(count.unloading > 500, "{count:?}");
        // A point which starts or stops to yield makes the residuals jump, and with noise
        // some always do.
        let slope = check_jacobian(&problem, TRUTH, 0.05);
        println!("{option:?}: {stress:.1e} MPa, {peeq:.1e}, {different} differ, slope {slope:.1e}");
        // On the yield surface to rounding, the two may decide differently.
        assert!(stress < 1e-3 && different <= 3);
        assert!(option != Unloading::Elastic || different == 0);

        // Forces with the same treatment give back the parameters.
        for kind in [None, Some(SensitivityKind::Total)] {
            let problem = noisy().balanced(TRUTH, false, option);
            let fit = noisy().identify(problem, kind, ludwik(210.0, 700.0, 0.4), Some(&bounds()));
            println!("  {kind:?}: {fit:?}");
            // Extrapolation makes the residuals jump, and may stop on the way.
            let limit = if option == Unloading::Extrapolate {
                0.2
            } else {
                1e-3
            };
            assert!(largest_error(fit.params, TRUTH) < limit);
        }
    }
}

fn largest_error<M: Parameters>(found: M, truth: M) -> f64 {
    let (found, truth) = (found.values(), truth.values());
    let errors = found
        .as_ref()
        .iter()
        .zip(truth.as_ref())
        .map(|(f, t)| (f / t - 1.0).abs());
    errors.fold(0.0, f64::max)
}

/// None is close to any of the materials below.
const STARTS: [LudwikParams; 5] = [
    ludwik(300.0, 1500.0, 0.9),
    ludwik(80.0, 200.0, 0.2),
    ludwik(100.0, 3000.0, 0.95),
    ludwik(400.0, 100.0, 0.3),
    ludwik(210.0, 1600.0, 1.0),
];

#[test]
fn parameters_are_recovered_from_far_starts() {
    let materials = [
        TRUTH,
        ludwik(150.0, 400.0, 0.12),
        ludwik(230.0, 1200.0, 0.8),
    ];
    for truth in materials {
        for large in [false, true] {
            for kind in KINDS {
                for start in STARTS {
                    let problem = clean().balanced(truth, large, Unloading::Elastic);
                    let fit = clean().identify(problem, kind, start, Some(&bounds()));
                    let error = largest_error(fit.params, truth);
                    println!(
                        "{truth:?} large {large} {kind:?} from {start:?}: {error:.1e}, {} + {}",
                        fit.evaluations, fit.field_updates
                    );
                    assert!(fit.converged && error < 1e-3, "{fit:?}");
                }
            }
        }
    }
}

#[test]
fn bounds_hold_and_the_other_parameters_still_move() {
    let mut limits = bounds();
    limits.upper.n = 0.4;
    let problem = clean().balanced(TRUTH, false, Unloading::Elastic);
    let fit = clean().identify(problem, None, STARTS[1], Some(&limits));
    println!("{fit:?}");
    assert!(fit.converged && fit.params.n == 0.4);
    assert_eq!(limits.active(&fit.params), ["n"]);
    assert!(fit.params.y0 < TRUTH.y0 && fit.params.k < TRUTH.k);
}

#[test]
fn rejects_parameters_without_meaning() {
    for bad in [
        ludwik(0.0, 500.0, 0.5),
        ludwik(200.0, 0.0, 0.5),
        ludwik(200.0, 500.0, 0.0),
        ludwik(200.0, 500.0, 1.1),
        ludwik(200.0, f64::NAN, 0.5),
    ] {
        let error = FastModel::new(ELASTICITY, bad).unwrap_err();
        assert!(matches!(error, FastError::InvalidHardening(_)), "{bad:?}");
    }
    assert_eq!(LudwikParams::NAMES, ["Y0", "K", "n"]);
    assert_eq!(TRUTH.values(), [174.0, 504.0, 0.51]);
    assert_eq!(SwiftParams::NAMES, ["K", "e0", "n"]);
}

/// Integration points of a CalculiX model, see `ludwik_fe_reference.py`.
#[test]
fn stress_matches_calculix_at_integration_points() {
    let rows: Vec<Vec<f64>> = include_str!("fixtures/ludwik_fe.csv")
        .lines()
        .skip(1)
        .map(|line| line.split(',').map(|v| v.parse().unwrap()).collect())
        .collect();
    let steps = 50;
    let shape = (1, rows.len() / steps);
    let mut f = vec![Gradient2D::uniform(1, shape.1, [f64::NAN; 4]); steps];
    for row in &rows {
        let values = [row[2], row[3], row[4], row[5]];
        f[row[1] as usize].set_point(0, row[0] as usize, values);
    }
    let deformation = GradientSeries {
        time_steps: f,
        shape,
    };
    let strain = log_strain(&deformation).unwrap();
    let packed = PackedStrain::from_strain(&strain).unwrap();
    let mut history = StressHistory::for_strain(&packed);
    let model = FastModel::new(ELASTICITY, TRUTH).unwrap();
    model.stress_into(&packed, &mut history).unwrap();
    let plastic = model.plastic_strain(&packed);
    let yielded = plastic.iter().filter(|p| **p > 0.0).count();
    let highest = plastic.iter().fold(0.0_f64, |m, p| m.max(*p));
    assert!(yielded >= 8 && highest > 0.03, "{plastic:?}");

    let mises = |s: [f64; 3]| (s[0] * s[0] + s[1] * s[1] - s[0] * s[1] + 3.0 * s[2] * s[2]).sqrt();
    let (mut component, mut equivalent, mut squares) = (0.0_f64, 0.0_f64, 0.0);
    for row in &rows {
        // Turn the stress from the material frame to the fixed axes of the FE.
        let (a, b, t) = history.at(row[0] as usize, row[1] as usize);
        let angle = (row[4] - row[3]).atan2(row[2] + row[5]);
        let (c, s) = (angle.cos(), angle.sin());
        let ours = [
            c * c * a + s * s * b - 2.0 * c * s * t,
            s * s * a + c * c * b + 2.0 * c * s * t,
            c * s * (a - b) + (c * c - s * s) * t,
        ];
        let fe = [row[6], row[7], row[8]];
        for (ours, fe) in ours.iter().zip(fe) {
            component = component.max((ours - fe).abs());
            squares += (ours - fe).powi(2);
        }
        equivalent = equivalent.max((mises(ours) - mises(fe)).abs());
    }
    let rms = (squares / (3 * rows.len()) as f64).sqrt();
    println!(
        "plastic strain up to {highest:.3}: equivalent stress within {equivalent:.3} MPa, \
         components {rms:.3} RMS, {component:.3} at most"
    );
    // One component is far less exact than the equivalent stress where the strain turns:
    // with four times the load steps the largest error is 0.25 MPa.
    assert!(equivalent < 0.1 && rms < 0.1 && component < 1.0);
}

/// `data/fe_ludwik_exact` from CalculiX, if it is there; `scripts/fe/README.md` says how to
/// make it.
fn calculix() -> Option<Data> {
    let dataset = &LUDWIK_DATASETS[0];
    if !dataset.path().is_dir() {
        eprintln!("skipped: no {}", dataset.dir);
        return None;
    }
    let data = dataset.load().unwrap();
    Some(Data {
        deformation: dataset.load_deformation(&data).unwrap(),
        uniform: data.uniform_gradient(),
        strain: data.strain,
        coords: data.coords,
    })
}

fn flow(p: LudwikParams, plastic: f64) -> f64 {
    p.y0 + p.k * plastic.powf(p.n)
}

/// Largest relative error of the flow curve between two plastic strains.
fn flow_error(found: LudwikParams, truth: LudwikParams, (from, to): (f64, f64)) -> f64 {
    (0..=200)
        .map(|i| from * (to / from).powf(f64::from(i) / 200.0))
        .map(|p| (flow(found, p) / flow(truth, p) - 1.0).abs())
        .fold(0.0, f64::max)
}

/// The numbers are in `docs/records/ludwik-hardening.md`.
#[test]
fn calculix_data_give_the_flow_curve_which_made_them() {
    let Some(data) = calculix() else { return };
    let dataset = &LUDWIK_DATASETS[0];
    assert_eq!(
        (dataset.truth, dataset.elasticity.youngs_modulus),
        (TRUTH, E)
    );
    let force = dataset.load().unwrap().force;
    for kind in KINDS {
        for start in [STARTS[0], STARTS[1]] {
            let problem = data.with_force(true, &force);
            let fit = data.identify(problem, kind, start, Some(&bounds()));
            let curve = flow_error(fit.params, TRUTH, (1e-4, 0.1));
            println!(
                "{kind:?}: {:?}, flow curve within {:.2}%",
                fit.params,
                100.0 * curve
            );
            assert!(fit.converged && curve < 5e-3);
            assert!((fit.params.y0 / TRUTH.y0 - 1.0).abs() < 5e-3);
            // They trade against each other, so each is far less exact than the curve.
            assert!(largest_error(fit.params, TRUTH) < 0.05);
        }
    }
}

/// How well one test determines `Y0`, `K` and `n`: at the true parameters, with exact
/// strain.
fn report_identifiability(name: &str, data: &Data, problem: impl Fn() -> Problem) {
    let last = {
        let problem = problem();
        let model = FastModel::new(ELASTICITY, TRUTH).unwrap();
        let mut plastic = model.plastic_strain(problem.strain());
        plastic.sort_by(f64::total_cmp);
        let at = |q: f64| plastic[(q * (plastic.len() - 1) as f64) as usize];
        println!(
            "\n{name}: plastic strain at the end, quantiles 25, 50, 75, 95, 99, 100%: \
             {:.4} {:.4} {:.4} {:.4} {:.4} {:.4}",
            at(0.25),
            at(0.5),
            at(0.75),
            at(0.95),
            at(0.99),
            at(1.0)
        );
        at(0.99)
    };
    for kind in KINDS {
        let mut problem = problem();
        if let Some(kind) = kind {
            let options = SensitivityOptions {
                kind,
                ..Default::default()
            };
            let mut fields = SensitivityFields::for_model(&problem, &data.coords, options).unwrap();
            problem
                .update_sensitivity_fields(&mut fields, TRUTH)
                .unwrap();
        }
        let evaluation = problem.evaluate(TRUTH).unwrap();
        let values = TRUTH.values();
        let rows = evaluation.jacobian.len();
        let j = DMatrix::from_fn(rows, 3, |i, k| evaluation.jacobian[i][k] * values[k]);
        // Columns of unit length, which leaves how alike they are, and as relative changes.
        let mut unit = j.clone();
        unit.column_iter_mut().for_each(|mut c| c /= c.norm());
        let condition = |m: &DMatrix<f64>| {
            let s = m.clone().singular_values();
            s.max() / s.min()
        };
        let inverse = (j.transpose() * &j).try_inverse().unwrap();
        let correlation =
            |a: usize, b: usize| inverse[(a, b)] / (inverse[(a, a)] * inverse[(b, b)]).sqrt();

        // White noise of 10 N on the force moves all fields of a step together, by the
        // virtual displacement of the loaded edge.
        let steps = data.strain.ntime();
        let fields = rows / steps;
        let mut displacement = DMatrix::zeros(rows, steps);
        let zero = Force::from_vec(vec![0.0; steps]);
        let one = Force::from_vec(vec![1.0; steps]);
        let residuals = |force: &Force| {
            let mut other = data.with_force(problem.is_large_deformation(), force);
            if let Some(kind) = kind {
                let options = SensitivityOptions {
                    kind,
                    ..Default::default()
                };
                let mut fields =
                    SensitivityFields::for_model(&other, &data.coords, options).unwrap();
                other.update_sensitivity_fields(&mut fields, TRUTH).unwrap();
            }
            other.evaluate(TRUTH).unwrap().residuals
        };
        let (without, with) = (residuals(&zero), residuals(&one));
        for i in 0..rows {
            displacement[(i, i / fields)] = without[i] - with[i];
        }
        let change = &inverse * j.transpose() * displacement * 10.0;
        let covariance = &change * change.transpose();
        let deviation = |k: usize| 100.0 * covariance[(k, k)].sqrt();
        let curve = |p: f64| {
            let g = DMatrix::from_row_slice(
                1,
                3,
                &[
                    TRUTH.y0,
                    TRUTH.k * p.powf(TRUTH.n),
                    TRUTH.k * p.powf(TRUTH.n) * p.ln() * TRUTH.n,
                ],
            );
            100.0 * (&g * &covariance * g.transpose())[(0, 0)].sqrt() / flow(TRUTH, p)
        };
        println!(
            "{kind:?}: condition {:.0} (relative changes), {:.0} (columns of unit length); \
             correlation Y0-K {:+.4}, Y0-n {:+.4}, K-n {:+.4}",
            condition(&j),
            condition(&unit),
            correlation(0, 1),
            correlation(0, 2),
            correlation(1, 2)
        );
        println!(
            "   10 N noise of force: Y0 {:.2}%, K {:.2}%, n {:.2}%; flow curve at 0.001, 0.01, \
             0.05, 0.1: {:.2} {:.2} {:.2} {:.2}%",
            deviation(0),
            deviation(1),
            deviation(2),
            curve(0.001),
            curve(0.01),
            curve(0.05),
            curve(0.1)
        );
    }

    println!("n held, Y0 and K free, uniform field:");
    let problem = problem();
    for n in [0.3, 0.4, 0.45, 0.48, 0.51, 0.54, 0.57, 0.65, 0.8, 1.0] {
        let limits = Bounds {
            lower: LudwikParams {
                n,
                ..bounds().lower
            },
            upper: LudwikParams {
                n,
                ..bounds().upper
            },
        };
        let start = ludwik(200.0, 500.0, n);
        let tests = std::slice::from_ref(&problem);
        let fit = identify_tests(tests, start, Some(&limits), &LmOptions::default()).unwrap();
        println!(
            "  n {n:.2}: Y0 {:.2}, K {:.1}, RMS residual {:.2} N, flow curve from 0.001 to \
             {last:.3} within {:.2}%",
            fit.params.y0,
            fit.params.k,
            (fit.ssr / data.strain.ntime() as f64).sqrt(),
            100.0 * flow_error(fit.params, TRUTH, (0.001, last))
        );
    }
}

/// `full_data`, with the strain of another material and so without its force.
fn image_data() -> Data {
    let dataset = Dataset::find("full_data").unwrap();
    let data = dataset.load().unwrap();
    Data {
        deformation: dataset.load_deformation(&data).unwrap(),
        uniform: data.uniform_gradient(),
        strain: data.strain,
        coords: data.coords,
    }
}

#[test]
#[ignore = "a study for docs/perf-log.md, prints only"]
fn study_identifiability() {
    if let Some(data) = calculix() {
        let force = LUDWIK_DATASETS[0].load().unwrap().force;
        report_identifiability("fe_ludwik_exact", &data, || data.with_force(true, &force));
    }
    let data = image_data();
    report_identifiability("strain of full_data", &data, || {
        data.balanced(TRUTH, true, Unloading::Elastic)
    });
}

/// Times in ms.
fn time(repeats: usize, mut run: impl FnMut()) -> Vec<f64> {
    let times = (0..repeats).map(|_| {
        let start = Instant::now();
        run();
        start.elapsed().as_secs_f64() * 1e3
    });
    times.collect()
}

fn minimum_and_median(times: &mut [f64]) -> String {
    times.sort_by(f64::total_cmp);
    format!("{:.2} / {:.2}", times[0], times[times.len() / 2])
}

type Timed<'a> = dyn Fn() -> [Vec<f64>; 4] + Sync + 'a;

/// Stress, then work and Jacobian for small strain and large deformation, then an update
/// of the total sensitivity fields for large deformation.
fn kernel_times<M: Parameters>(params: M, data: &Data) -> [Vec<f64>; 4] {
    const REPEATS: usize = 20;
    let force = Force::from_vec(vec![0.0; data.strain.ntime()]);
    let [small, mut large] = [false, true].map(|large| data.with_force(large, &force));
    let mut history = StressHistory::for_strain(small.strain());
    let model = FastModel::new(ELASTICITY, params).unwrap();
    let stress = time(REPEATS, || {
        model.stress_into(small.strain(), &mut history).unwrap()
    });
    let work = |problem: &Problem| {
        time(REPEATS, || {
            black_box(problem.evaluate(params).unwrap());
        })
    };
    let (small, uniform) = (work(&small), work(&large));
    let options = SensitivityOptions::default();
    let mut fields = SensitivityFields::for_model(&large, &data.coords, options).unwrap();
    let update = time(REPEATS / 5, || {
        large
            .update_sensitivity_fields(&mut fields, params)
            .unwrap()
    });
    [stress, small, uniform, update]
}

#[test]
#[ignore = "timings for docs/perf-log.md, prints only; run alone and in release mode"]
fn study_timings() {
    let data = image_data();
    let hill = HillParams {
        hardening: TRUTH,
        yield_stresses: YieldStresses::isotropic(TRUTH.y0),
    };
    let linear = LinearHardeningParams {
        y0: 210.0,
        h: 1600.0,
    };
    let load = || std::fs::read_to_string("/proc/loadavg").unwrap_or_default();
    println!("load average before: {}", load());
    let kernels: [(&str, &Timed); 4] = [
        ("von Mises, linear", &|| kernel_times(linear, &data)),
        ("von Mises, Ludwik", &|| kernel_times(TRUTH, &data)),
        ("von Mises, Swift", &|| kernel_times(SWIFT, &data)),
        ("Hill48, Ludwik", &|| kernel_times(hill, &data)),
    ];
    for threads in [1, 4] {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build();
        pool.unwrap().install(|| {
            println!("{threads} threads: stress | work + J, small | same, large | update, large");
            // In turn, so that a disturbance from outside does not hit one alone.
            let mut times = kernels.map(|_| [(); 4].map(|_| Vec::new()));
            for _ in 0..5 {
                for ((_, run), times) in kernels.iter().zip(&mut times) {
                    for (all, new) in times.iter_mut().zip(run()) {
                        all.extend(new);
                    }
                }
            }
            for ((name, _), times) in kernels.iter().zip(&mut times) {
                let cells = times.each_mut().map(|t| minimum_and_median(t));
                println!("| {name} | {threads} | {} |", cells.join(" | "));
            }
            for kind in KINDS {
                for (law, start, line) in [
                    ("linear", None, "(120, 500)"),
                    ("Ludwik", Some(STARTS[0]), "(300, 1500, 0.9)"),
                ] {
                    let (mut times, evaluations, updates) = match start {
                        None => identification_times(&data, linear_problem(linear, &data), kind, FAR),
                        Some(start) => {
                            let problem = data.balanced(TRUTH, true, Unloading::Elastic);
                            identification_times(&data, problem, kind, start)
                        }
                    };
                    println!(
                        "| {law} from {line} | {kind:?} | {threads} | {} | {evaluations} + {updates} |",
                        minimum_and_median(&mut times)
                    );
                }
            }
        });
    }
    println!("load average after: {}", load());
}

const FAR: LinearHardeningParams = LinearHardeningParams {
    y0: 120.0,
    h: 500.0,
};

fn linear_problem(truth: LinearHardeningParams, data: &Data) -> Problem {
    let zero = Force::from_vec(vec![0.0; data.strain.ntime()]);
    let mut problem = data.with_force(true, &zero);
    let model = VMPlasticity::with_linear_hardening(E, NU, truth.y0, truth.h);
    let (mut stress, _) = model.calc_stress_from_increments(&data.increments(true));
    apply_elastic_volume_change(&mut stress, E, NU);
    problem.set_balanced_stress(&stress).unwrap();
    problem
}

/// Large deformation, without bounds. Also the evaluations and updates of the fields.
fn identification_times<M: Parameters>(
    data: &Data,
    problem: Problem,
    kind: Option<SensitivityKind>,
    start: M,
) -> (Vec<f64>, usize, usize) {
    let lm = LmOptions::default();
    let mut last = None;
    let times = match kind {
        None => time(10, || {
            last = Some(problem.identify(start, &lm).unwrap());
        }),
        Some(kind) => {
            let options = SensitivityOptions {
                kind,
                ..Default::default()
            };
            let fields = SensitivityFields::for_model(&problem, &data.coords, options).unwrap();
            let mut tests = [(problem, fields)];
            let rule = UpdateRule::SELECTIVE;
            time(10, || {
                let fit = identify_tests_with_sensitivity(&mut tests, start, None, &lm, rule);
                last = Some(fit.unwrap());
            })
        }
    };
    let fit = last.unwrap();
    assert!(fit.converged);
    (times, fit.evaluations, fit.field_updates)
}
