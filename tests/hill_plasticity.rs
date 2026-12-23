//! Hill48 plasticity: reference values, theory, invariances, and what one test
//! identifies.

use std::collections::BTreeMap;
use std::sync::OnceLock;

use nalgebra::DMatrix;
use vfm_rust::constitutive::hardening::{
    Hardening, LinearHardening, LudwikHardening, PerfectlyPlastic, SwiftHardening, VoceHardening,
};
use vfm_rust::constitutive::hill_plasticity::{
    HillError, HillPlasticity, YIELD_TOLERANCE, YieldStresses,
};
use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::constitutive::{ConstitutiveModel, IdentifiableModel};
use vfm_rust::cost_func::compute_residuals;
use vfm_rust::datasets::{Dataset, Measurements};
use vfm_rust::kinematics::{apply_elastic_volume_change, log_strain, material_virtual_field};
use vfm_rust::optimization::{FreeParameters, LevenbergMarquardtOptimizer, OptimizationResult};
use vfm_rust::{
    Coords, Force, Gradient2D, GradientSeries, StrainInput, StrainWithIncrement, TimeSeries,
    VirtualField, VirtualGradient,
};

const E: f64 = 200_000.0;
const NU: f64 = 0.3;

type Tensor = (f64, f64, f64);

fn linear(y0: f64, h: f64) -> Box<dyn Hardening> {
    Box::new(LinearHardening {
        yield_stress_0: y0,
        hardening_modulus: h,
    })
}

fn swift(k: f64, epsilon_0: f64, n: f64) -> Box<dyn Hardening> {
    Box::new(SwiftHardening { k, epsilon_0, n })
}

const ANISOTROPIC: YieldStresses = YieldStresses {
    s22: 160.0,
    s33: 210.0,
    s12: 95.0,
};

fn model(hardening: Box<dyn Hardening>, others: YieldStresses, angle: f64) -> HillPlasticity {
    HillPlasticity::new(E, NU, hardening, others, angle).unwrap()
}

/// A single point with the given total strain.
fn series(steps: impl IntoIterator<Item = Tensor>) -> TimeSeries {
    let mut out = TimeSeries::new(1, 1, 0);
    for (a, b, c) in steps {
        let mut step = vfm_rust::Tensor2D::new(1, 1);
        step.set_point(0, 0, a, b, c);
        out.time_steps.push(step);
    }
    out
}

/// Stress history and equivalent plastic strain history of a single point.
fn respond(model: &HillPlasticity, strain: &TimeSeries) -> Vec<(Tensor, f64)> {
    let increments = strain.compute_increments();
    let (stress, _) = model.calc_stress_from_increments(&increments);
    (0..strain.ntime())
        .map(|t| {
            let mut part = increments.clone();
            part.time_steps.truncate(t + 1);
            let (_, peeq) = model.calc_stress_from_increments(&part);
            (stress.at_time(t).at_point(0, 0), peeq[[0, 0]])
        })
        .collect()
}

fn difference(a: Tensor, b: Tensor) -> f64 {
    (a.0 - b.0)
        .abs()
        .max((a.1 - b.1).abs())
        .max((a.2 - b.2).abs())
}

/// Components in axes turned counter-clockwise, written as a matrix product.
fn turned(t: Tensor, degrees: f64) -> Tensor {
    let (s, c) = degrees.to_radians().sin_cos();
    let r = nalgebra::Matrix2::new(c, s, -s, c);
    let m = r * nalgebra::Matrix2::new(t.0, t.2, t.2, t.1) * r.transpose();
    (m[(0, 0)], m[(1, 1)], m[(0, 1)])
}

/// Smooth strain history with shear, up to several percent, with a reversal.
fn wandering_strain(steps: usize) -> Vec<Tensor> {
    (1..=steps)
        .map(|t| {
            let a = t as f64 / steps as f64;
            (
                -0.02 * a + 0.01 * (7.0 * a).sin(),
                0.05 * a - 0.02 * (5.0 * a).sin(),
                0.015 * (6.0 * a).sin(),
            )
        })
        .collect()
}

#[derive(Default)]
struct ReferenceCase {
    rotation: Vec<f64>,
    strain: Vec<Tensor>,
    stress: Vec<Tensor>,
    peeq: Vec<f64>,
}

/// Values from tests/hill48_reference/generate.py, by case, hardening and angle.
fn reference() -> BTreeMap<(String, String, u32), ReferenceCase> {
    let mut cases: BTreeMap<_, ReferenceCase> = BTreeMap::new();
    for line in include_str!("hill48_reference/reference.csv")
        .lines()
        .skip(1)
    {
        let cells: Vec<&str> = line.split(',').collect();
        let v: Vec<f64> = cells[2..].iter().map(|c| c.parse().unwrap()).collect();
        let key = (cells[0].to_string(), cells[1].to_string(), v[0] as u32);
        let case = cases.entry(key).or_default();
        case.rotation.push(v[1]);
        case.strain.push((v[2], v[3], v[4]));
        case.stress.push((v[5], v[6], v[7]));
        case.peeq.push(v[8]);
    }
    cases
}

/// The parameters in generate.py, and the ratio of MATLAB to our plastic strain.
fn reference_model(hardening: &str, angle: f64) -> (HillPlasticity, f64) {
    if hardening == "linear" {
        let params = [180.0, 160.0, 210.0, 95.0, 1500.0];
        let model = HillPlasticity::from_matlab_linear(E, NU, params, angle).unwrap();
        (model, 1.0)
    } else {
        let params = [170.0, 190.0, 200.0, 105.0, 530.0, 0.01, 0.23];
        let model = HillPlasticity::from_matlab_swift(E, NU, params, angle).unwrap();
        (model, 170.0 / (530.0 * 0.01_f64.powf(0.23)))
    }
}

#[test]
fn agrees_with_the_matlab_algorithm() {
    let mut compared = 0;
    for ((name, hardening, angle), case) in reference() {
        if name.starts_with("rotating") {
            continue;
        }
        let (model, ratio) = reference_model(&hardening, angle as f64);
        let (mut stress_error, mut peeq_error) = (0.0_f64, 0.0_f64);
        let actual = respond(&model, &series(case.strain));
        for (t, (stress, peeq)) in actual.into_iter().enumerate() {
            stress_error = stress_error.max(difference(stress, case.stress[t]));
            peeq_error = peeq_error.max((ratio * peeq - case.peeq[t]).abs());
        }
        println!(
            "{name:22} {hardening:6} {angle:2}: stress {stress_error:.1e} MPa, peeq {peeq_error:.1e}"
        );
        assert!(stress_error < 1e-5 && peeq_error < 1e-9);
        compared += 1;
    }
    assert_eq!(compared, 18);
}

#[test]
fn matlab_stress_changes_with_rotation_and_ours_does_not() {
    for ((name, hardening, _), case) in reference() {
        if !name.starts_with("rotating") {
            continue;
        }
        let (model, _) = reference_model(&hardening, 0.0);
        let still = respond(&model, &series(case.strain.iter().copied()));
        // F = R U, with U = exp(ln U).
        let steps = case.strain.iter().zip(&case.rotation).map(|(e, angle)| {
            let u = nalgebra::Matrix2::new(e.0, e.2, e.2, e.1).exp();
            let (s, c) = angle.to_radians().sin_cos();
            let f = nalgebra::Matrix2::new(c, -s, s, c) * u;
            Gradient2D::uniform(1, 1, [f[(0, 0)], f[(0, 1)], f[(1, 0)], f[(1, 1)]])
        });
        let deformation = GradientSeries {
            time_steps: steps.collect(),
            shape: (1, 1),
        };
        let rotating = respond(&model, &log_strain(&deformation).unwrap());
        let (mut ours, mut matlab, mut matlab_stretching) = (0.0_f64, 0.0_f64, 0.0_f64);
        for t in 0..still.len() {
            ours = ours.max(difference(still[t].0, rotating[t].0));
            let error = difference(still[t].0, case.stress[t]);
            matlab = matlab.max(error);
            if t < 20 {
                matlab_stretching = matlab_stretching.max(error);
            }
        }
        println!(
            "{name:17} {hardening:6}: ours {ours:.1e} MPa, MATLAB {matlab:.1} MPa \
             ({matlab_stretching:.2} MPa in the first 20 steps)"
        );
        assert!(ours < 1e-8);
        assert!(matlab > 10.0);
    }
}

#[test]
fn isotropic_parameters_reproduce_von_mises() {
    let strain = &data().strain;
    let StrainInput::StrainWithIncrement(StrainWithIncrement {
        strain_increment, ..
    }) = strain
    else {
        unreachable!()
    };
    let laws: [(&str, [Box<dyn Hardening>; 2]); 2] = [
        ("linear", [linear(210.0, 1600.0), linear(210.0, 1600.0)]),
        ("Swift", [swift(500.0, 0.01, 0.2), swift(500.0, 0.01, 0.2)]),
    ];
    for (name, [for_hill, for_mises]) in laws {
        let y0 = for_hill.yield_stress(0.0).0;
        let hill = model(for_hill, YieldStresses::isotropic(y0), 35.0);
        let mises = VMPlasticity::new(E, NU, for_mises);
        let (a, peeq_a) = hill.calc_stress_from_increments(strain_increment);
        let (b, peeq_b) = mises.calc_stress_from_increments(strain_increment);
        let mut worst = 0.0_f64;
        for (a, b) in a.time_steps.iter().zip(&b.time_steps) {
            for (y, x) in strain_increment.iter_points() {
                worst = worst.max(difference(a.at_point(y, x), b.at_point(y, x)));
            }
        }
        let peeq = (&peeq_a - &peeq_b).fold(0.0_f64, |m, d| m.max(d.abs()));
        println!("{name}: stress {worst:.1e} MPa, peeq {peeq:.1e}");
        // VMPlasticity stops at 1e-6 in its own measure, about 1e-6 MPa.
        assert!(worst < 1e-5 && peeq < 1e-9);
    }
}

/// Uniaxial tension along specimen axis 2. Textbook Hill48, with the tensile
/// axis at `theta` from the rolling direction, gives the yield stress, the
/// Lankford ratio and the total strain for a given stress; the model must return
/// uniaxial stress for that strain.
#[test]
fn uniaxial_tension_gives_the_theoretical_yield_stress_and_lankford_ratio() {
    let (y0, h) = (180.0, 1500.0);
    let YieldStresses { s22, s33, s12 } = ANISOTROPIC;
    let square = |s: f64| (y0 / s).powi(2);
    let hill_h = 0.5 * (square(y0) + square(s22) - square(s33));
    let (g, f, n) = (square(y0) - hill_h, square(s22) - hill_h, 0.5 * square(s12));
    for theta in [0.0_f64, 45.0, 90.0] {
        let (s, c) = theta.to_radians().sin_cos();
        let (s2, c2) = (s * s, c * c);
        let shape = f * s2 * s2 + g * c2 * c2 + hill_h * (c2 - s2).powi(2) + 2.0 * n * s2 * c2;
        let expected_yield = y0 / shape.sqrt();
        let expected_ratio =
            (hill_h + (2.0 * n - f - g - 4.0 * hill_h) * s2 * c2) / (f * s2 + g * c2);
        // Specimen axis 2 at theta from the rolling direction.
        let model = model(linear(y0, h), ANISOTROPIC, 90.0 - theta);
        let criterion = model.coefficients();
        assert!((criterion.yield_stress_ratio(theta) * y0 - expected_yield).abs() < 1e-10);
        assert!((criterion.lankford(theta) - expected_ratio).abs() < 1e-12);
        // Under equal biaxial stress the strain rates are G and F, the stress is s33.
        let (stress, strain_ratio) = criterion.biaxial();
        assert!((stress * y0 - s33).abs() < 1e-10 && (strain_ratio - f / g).abs() < 1e-12);

        // Strain for the uniaxial stress `sigma`; the plastic part is
        // p / Y times the flow direction, in material axes.
        let strain = |sigma: f64| -> (Tensor, Tensor) {
            let y = sigma / expected_yield * y0;
            let factor = ((y - y0) / h).max(0.0) / y;
            let t = turned((0.0, sigma, 0.0), 90.0 - theta);
            let plastic = (
                factor * ((g + hill_h) * t.0 - hill_h * t.1),
                factor * ((f + hill_h) * t.1 - hill_h * t.0),
                factor * n * t.2,
            );
            let plastic = turned(plastic, theta - 90.0);
            let elastic = (-NU * sigma / E, sigma / E, 0.0);
            let total = (
                elastic.0 + plastic.0,
                elastic.1 + plastic.1,
                elastic.2 + plastic.2,
            );
            (total, plastic)
        };
        let load = [0.5, 0.999999, 1.000001, 1.1, 1.3].map(|k| k * expected_yield);
        let response = respond(&model, &series(load.map(|s| strain(s).0)));
        let mut worst = 0.0_f64;
        for (&sigma, &(stress, peeq)) in load.iter().zip(&response) {
            worst = worst.max(difference(stress, (0.0, sigma, 0.0)));
            assert_eq!(peeq > 0.0, sigma > expected_yield);
        }
        // Lankford ratio from the total strain and the stress of the model.
        let (total, _) = strain(load[4]);
        let stress = response[4].0;
        let width = total.0 - (stress.0 - NU * stress.1) / E;
        let length = total.1 - (stress.1 - NU * stress.0) / E;
        let ratio = width / -(width + length);
        println!(
            "{theta:2}: yield {expected_yield:.3} MPa, r {expected_ratio:.4} (model {ratio:.4}), \
             stress error {worst:.1e} MPa"
        );
        assert!(worst < 1e-6);
        assert!((ratio - expected_ratio).abs() < 1e-8);
    }
}

#[test]
fn turning_specimen_and_material_together_changes_nothing() {
    let strain = wandering_strain(40);
    let expected = respond(
        &model(linear(180.0, 1500.0), ANISOTROPIC, 20.0),
        &series(strain.iter().copied()),
    );
    let mut effect_of_angle = 0.0_f64;
    for turn in [15.0, 45.0, 90.0, -130.0] {
        // The strain of a specimen turned by `turn`, seen in fixed axes.
        let strain = series(strain.iter().map(|&e| turned(e, -turn)));
        let of_angle = |angle| respond(&model(linear(180.0, 1500.0), ANISOTROPIC, angle), &strain);
        let (together, alone) = (of_angle(20.0 + turn), of_angle(20.0));
        let mut worst = 0.0_f64;
        for (t, (expected, _)) in expected.iter().enumerate() {
            let expected = turned(*expected, -turn);
            worst = worst.max(difference(expected, together[t].0));
            effect_of_angle = effect_of_angle.max(difference(expected, alone[t].0));
        }
        println!("{turn}: {worst:.1e} MPa");
        assert!(worst < 1e-7);
    }
    assert!(effect_of_angle > 10.0);
}

#[test]
fn stress_stays_on_the_yield_surface() {
    let laws: [Box<dyn Hardening>; 5] = [
        linear(180.0, 1500.0),
        swift(530.0, 0.01, 0.23),
        Box::new(VoceHardening {
            yield_stress_0: 180.0,
            yield_stress_inf: 320.0,
            c: 12.0,
        }),
        Box::new(LudwikHardening {
            yield_stress_0: 180.0,
            hardening_modulus: 459.0,
            n: 0.43,
        }),
        Box::new(PerfectlyPlastic {
            yield_stress_0: 180.0,
        }),
    ];
    for hardening in laws {
        let params = hardening.get_parameters();
        let model = model(hardening, ANISOTROPIC, 0.0);
        // Many steps, then few with up to 5% strain in one.
        for steps in [400, 40, 4, 1] {
            let (mut plastic_steps, mut last) = (0, 0.0);
            for (stress, peeq) in respond(&model, &series(wandering_strain(steps))) {
                let ratio =
                    model.coefficients().equivalent_stress(stress) / model.yield_stress(peeq);
                assert!(ratio <= 1.0 + YIELD_TOLERANCE, "{params:?}: {ratio}");
                if peeq > last {
                    assert!((ratio - 1.0).abs() <= YIELD_TOLERANCE + 1e-14);
                    plastic_steps += 1;
                }
                assert!(peeq >= last);
                last = peeq;
            }
            assert!(2 * plastic_steps > steps);
        }
    }
}

#[test]
fn converges_with_the_step_size() {
    let model = model(linear(180.0, 1500.0), ANISOTROPIC, 0.0);
    let last = |steps: usize| {
        let strain = series(wandering_strain(steps)).compute_increments();
        let (stress, peeq) = model.calc_stress_from_increments(&strain);
        (stress.at_time(steps - 1).at_point(0, 0), peeq[[0, 0]])
    };
    let exact = last(200_000);
    let errors = [50, 100, 200, 400, 800].map(|n| difference(last(n).0, exact.0));
    println!("stress errors {errors:?} MPa");
    for pair in errors.windows(2) {
        // First order.
        assert!((1.7..2.4).contains(&(pair[0] / pair[1])));
    }
}

#[test]
fn rejects_invalid_parameters() {
    let build = |hardening, s22, s33, s12| {
        let others = YieldStresses { s22, s33, s12 };
        HillPlasticity::new(E, NU, hardening, others, 0.0).err()
    };
    let good = || linear(200.0, 1000.0);
    assert_eq!(build(good(), 200.0, 200.0, 115.0), None);
    for bad in [0.0, -200.0, f64::NAN, f64::INFINITY] {
        for (s22, s33, s12) in [
            (bad, 200.0, 115.0),
            (200.0, bad, 115.0),
            (200.0, 200.0, bad),
        ] {
            assert!(matches!(
                build(good(), s22, s33, s12),
                Some(HillError::YieldStress(_))
            ));
        }
        assert!(matches!(
            build(linear(bad, 1000.0), 200.0, 200.0, 115.0),
            Some(HillError::Hardening(_))
        ));
    }
    // Limits of 1/s33 for s11 = 200, s22 = 100: 1/200 and 3/200.
    for (s33, convex) in [(199.0, true), (201.0, false), (67.0, true), (66.0, false)] {
        let error = build(good(), 100.0, s33, 115.0);
        assert_eq!(error.is_none(), convex, "{s33}: {error:?}");
        assert!(convex || matches!(error, Some(HillError::NotConvex { .. })));
    }
    for hardening in [
        linear(200.0, -1.0),
        swift(500.0, 0.0, 0.2),
        swift(500.0, 0.01, -0.2),
    ] {
        assert!(matches!(
            build(hardening, 200.0, 200.0, 115.0),
            Some(HillError::Hardening(_))
        ));
    }
    for (e, nu) in [(0.0, 0.3), (E, 0.5), (E, -1.0), (f64::NAN, 0.3)] {
        let error = HillPlasticity::new(e, nu, good(), ANISOTROPIC, 0.0).err();
        assert!(matches!(error, Some(HillError::Elasticity { .. })));
    }
    assert!(HillPlasticity::new(E, NU, good(), ANISOTROPIC, f64::NAN).is_err());

    // A rejected change leaves the model as it was.
    let mut model = model(linear(180.0, 1500.0), ANISOTROPIC, 0.0);
    let before = model.get_parameters();
    assert!(
        model
            .set_parameters(&[180.0, 1500.0, 160.0, 50.0, 95.0])
            .is_err()
    );
    assert!(matches!(
        model.set_parameters(&[180.0]),
        Err(HillError::ParameterCount {
            expected: 5,
            actual: 1
        })
    ));
    assert_eq!(model.get_parameters(), before);
}

#[test]
fn points_outside_the_specimen_have_no_stress() {
    let nan = f64::NAN;
    let strain = series([(nan, nan, nan), (nan, nan, nan)]);
    let response = respond(&model(linear(180.0, 1500.0), ANISOTROPIC, 45.0), &strain);
    assert!(response.iter().all(|r| *r == ((0.0, 0.0, 0.0), 0.0)));
}

// Identification from one test with the uniform virtual field.

/// Every `STRIDE`-th row and column of the grid is used.
const STRIDE: usize = 4;

/// Every `stride`-th row and column.
fn thin(grid: &ndarray::Array2<f64>, stride: usize) -> ndarray::Array2<f64> {
    grid.slice(ndarray::s![..;stride, ..;stride]).to_owned()
}

/// Coordinates of the thinned grid, with the total area of the whole one.
fn thin_coords(full: &Coords, stride: usize) -> Coords {
    let area = thin(&full.area, stride) * (stride * stride) as f64;
    Coords::from_arrays(thin(&full.x, stride), thin(&full.y, stride), area)
}

struct Data {
    strain: StrainInput,
    coords: Coords,
    fields: Vec<VirtualField>,
    ntime: usize,
}

fn data() -> &'static Data {
    static DATA: OnceLock<Data> = OnceLock::new();
    DATA.get_or_init(|| {
        let full = Dataset::find("full_data").unwrap().load().unwrap();
        let thin = |a: &ndarray::Array2<f64>| thin(a, STRIDE);
        let time_steps: Vec<_> = full
            .strain
            .time_steps
            .iter()
            .map(|e| vfm_rust::Tensor2D::from_components(thin(&e.c11), thin(&e.c22), thin(&e.c12)))
            .collect();
        let shape = time_steps[0].shape();
        let ntime = time_steps.len();
        let measurements = Measurements {
            strain: TimeSeries { time_steps, shape },
            coords: thin_coords(&full.coords, STRIDE),
            force: Force::new(ntime),
        };
        Data {
            fields: vec![measurements.uniform_field()],
            strain: StrainInput::StrainWithIncrement(StrainWithIncrement::from_time_series(
                measurements.strain,
            )),
            coords: measurements.coords,
            ntime,
        }
    })
}

/// Force which balances the internal work at the parameters of `model`.
fn synthetic_force(model: &HillPlasticity) -> Force {
    let d = data();
    let zero = Force::new(d.ntime);
    let stress = model.calc_stress(&d.strain);
    Force::from_vec(compute_residuals(&stress, &d.fields, &d.coords.area, &zero))
}

/// Change of force per unit relative change of each parameter, in N.
fn jacobian(hardening: Box<dyn Hardening>, others: YieldStresses, angle: f64) -> DMatrix<f64> {
    const STEP: f64 = 1e-4;
    let mut model = model(hardening, others, angle);
    let params = model.get_parameters();
    let mut out = DMatrix::zeros(data().ntime, params.len());
    for j in 0..params.len() {
        let mut side = |sign: f64| {
            let mut p = params.clone();
            p[j] *= 1.0 + sign * STEP;
            model.set_parameters(&p).unwrap();
            nalgebra::DVector::from_vec(synthetic_force(&model).values)
        };
        let column = (side(1.0) - side(-1.0)) / (2.0 * STEP);
        out.set_column(j, &column);
    }
    out
}

/// How well the parameters are determined.
struct Conditioning {
    /// In N per unit relative change of the parameters.
    singular_values: Vec<f64>,
    /// Relative parameter errors for independent force noise of 1 N.
    deviation: Vec<f64>,
}

fn conditioning(names: &[&str], jacobian: &DMatrix<f64>) -> Conditioning {
    let n = names.len();
    let svd = jacobian.clone().svd(false, true);
    let v_t = svd.v_t.unwrap();
    let singular_values: Vec<f64> = svd.singular_values.iter().copied().collect();
    let covariance = |i: usize, j: usize| -> f64 {
        (0..n)
            .map(|k| v_t[(k, i)] * v_t[(k, j)] / singular_values[k].powi(2))
            .sum()
    };
    let deviation: Vec<f64> = (0..n).map(|i| covariance(i, i).sqrt()).collect();
    let percent: Vec<f64> = deviation.iter().map(|d| 100.0 * d).collect();
    println!("  parameters             {names:?}");
    println!("  singular values, N     {singular_values:.0?}");
    println!("  error, % per N of noise {percent:.3?}");
    let weakest: Vec<f64> = v_t.row(n - 1).iter().copied().collect();
    println!("  weakest direction      {weakest:.2?}");
    for i in 0..n {
        let row: Vec<f64> = (0..n)
            .map(|j| covariance(i, j) / (deviation[i] * deviation[j]))
            .collect();
        println!("  correlation {:3} {row:6.3?}", names[i]);
    }
    Conditioning {
        singular_values,
        deviation,
    }
}

const LINEAR_NAMES: [&str; 5] = ["Y0", "H", "s22", "s33", "s12"];
const SWIFT_NAMES: [&str; 6] = ["K", "e0", "n", "s22", "s33", "s12"];

/// Identify from `scale` times the parameters of `truth`. Gives identified over
/// true parameters.
fn identify(
    truth: &mut HillPlasticity,
    scale: &[f64],
    force: &Force,
) -> Option<(Vec<f64>, OptimizationResult)> {
    let d = data();
    let expected = truth.get_parameters();
    let start: Vec<f64> = expected.iter().zip(scale).map(|(p, s)| p * s).collect();
    truth.set_parameters(&start).ok()?;
    let optimizer = LevenbergMarquardtOptimizer {
        max_iterations: 300,
        ..Default::default()
    };
    let fit = optimizer
        .optimize(truth, &d.strain, &d.fields, &d.coords, force)
        .unwrap();
    truth.set_parameters(&expected).unwrap();
    let pairs = fit.parameters.iter().zip(&expected);
    Some((pairs.map(|(a, b)| a / b).collect(), fit))
}

#[test]
fn one_test_determines_three_combinations_of_parameters() {
    let mut stacked = DMatrix::zeros(0, 5);
    let mut worst_single = [f64::INFINITY; 5];
    for angle in [0.0, 45.0, 90.0] {
        println!("material angle {angle}");
        let jacobian = jacobian(linear(180.0, 1500.0), ANISOTROPIC, angle);
        let c = conditioning(&LINEAR_NAMES, &jacobian);
        // 10 N of force noise, 0.1% of the maximum, changes a combination with a
        // singular value of 1000 N by 1%.
        let determined = c.singular_values.iter().filter(|&&s| s > 1000.0).count();
        assert_eq!(determined, 3);
        assert!(c.singular_values[0] / c.singular_values[4] > 500.0);
        for (best, d) in worst_single.iter_mut().zip(&c.deviation) {
            *best = best.min(*d);
        }
        let rows = stacked.nrows();
        stacked = stacked.insert_rows(rows, jacobian.nrows(), 0.0);
        stacked
            .rows_mut(rows, jacobian.nrows())
            .copy_from(&jacobian);
    }
    println!("all three tests together");
    let together = conditioning(&LINEAR_NAMES, &stacked);
    assert!(together.singular_values.iter().all(|&s| s > 1000.0));
    for (together, single) in together.deviation.iter().zip(worst_single) {
        assert!(*together < single);
    }
}

#[test]
fn exact_forces_give_back_all_parameters_from_a_near_start() {
    for angle in [0.0, 45.0, 90.0] {
        let mut truth = model(linear(180.0, 1500.0), ANISOTROPIC, angle);
        let force = synthetic_force(&truth);
        let scale = [0.8, 1.5, 0.85, 0.95, 0.9];
        let (ratio, fit) = identify(&mut truth, &scale, &force).unwrap();
        println!("{angle}: {ratio:.6?}, SSR {:.1e} N^2", fit.cost);
        assert!(fit.converged);
        assert!(ratio.iter().all(|r| (r - 1.0).abs() < 1e-3));
    }
}

#[test]
fn fixed_parameters_stay_and_free_ones_are_identified() {
    let mut truth = model(linear(180.0, 1500.0), ANISOTROPIC, 45.0);
    let force = synthetic_force(&truth);
    let expected = truth.get_parameters();
    assert!(FreeParameters::new(&mut truth, &[]).is_none());
    assert!(FreeParameters::new(&mut truth, &[0, 0]).is_none());
    assert!(FreeParameters::new(&mut truth, &[5]).is_none());
    let d = data();
    let mut identify_from = |start: [f64; 5]| {
        truth.set_parameters(&start).unwrap();
        let mut free = FreeParameters::new(&mut truth, &[0, 1, 4]).unwrap();
        assert_eq!(free.identified_parameters(), [start[0], start[1], start[4]]);
        let fit = LevenbergMarquardtOptimizer::default()
            .optimize(&mut free, &d.strain, &d.fields, &d.coords, &force)
            .unwrap();
        println!("{start:?}: {:.4?}, SSR {:.1e}", fit.parameters, fit.cost);
        assert!(fit.converged);
        (truth.get_parameters(), fit.cost)
    };
    for start in [
        [172.0, 1350.0, 160.0, 210.0, 94.0],
        [190.0, 1700.0, 160.0, 210.0, 96.0],
    ] {
        let (found, _) = identify_from(start);
        for (a, b) in found.iter().zip(&expected) {
            assert!((a / b - 1.0).abs() < 1e-4);
        }
    }
    // There is a second minimum, 18% off in Y0, with a residual of 4.6 N RMS.
    let (found, cost) = identify_from([120.0, 500.0, 160.0, 210.0, 70.0]);
    assert_eq!(found[2..4], expected[2..4]);
    assert!((found[0] - 148.0).abs() < 0.1 && (cost - 1057.7).abs() < 1.0);
}

const FAR_STARTS: [[f64; 6]; 4] = [
    [1.15, 0.7, 1.1, 1.05, 1.1, 1.05],
    [0.8, 1.5, 0.85, 0.95, 0.9, 0.8],
    [1.3, 1.6, 1.3, 1.3, 1.2, 1.35],
    [0.7, 0.5, 0.8, 0.8, 0.75, 1.3],
];

fn study(names: &[&str], law: &dyn Fn() -> Box<dyn Hardening>) {
    for angle in [0.0, 45.0, 90.0] {
        println!("material angle {angle}");
        conditioning(names, &jacobian(law(), ANISOTROPIC, angle));
        let mut truth = model(law(), ANISOTROPIC, angle);
        let force = synthetic_force(&truth);
        for scale in &FAR_STARTS {
            let scale = &scale[..names.len()];
            match identify(&mut truth, scale, &force) {
                Some((ratio, fit)) => println!(
                    "  exact force, start {scale:?}: found {ratio:.4?}, RMS {:.1e} N, {:?}, {} evaluations",
                    (fit.cost / force.len() as f64).sqrt(),
                    fit.termination,
                    fit.stress_evaluations
                ),
                None => println!("  start {scale:?} is not convex"),
            }
        }
        // Fixed pseudo-random noise of unit variance, scaled to 10 N.
        let mut seed = 1_u64;
        let mut uniform = || {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (seed >> 11) as f64 / (1_u64 << 53) as f64
        };
        for _ in 0..4 {
            let mut noise = || (0..12).map(|_| uniform()).sum::<f64>() - 6.0;
            let noisy = force.values.iter().map(|f| f + 10.0 * noise()).collect();
            let ones = vec![1.0; names.len()];
            let (ratio, fit) = identify(&mut truth, &ones, &Force::from_vec(noisy)).unwrap();
            println!(
                "  10 N noise, start at truth: found {ratio:.3?}, RMS {:.1} N",
                (fit.cost / force.len() as f64).sqrt()
            );
        }
    }
}

#[test]
#[ignore = "study: many starts and noisy forces, prints only"]
fn study_linear() {
    study(&LINEAR_NAMES, &|| linear(180.0, 1500.0));
}

#[test]
#[ignore = "study: many starts and noisy forces, prints only; about ten minutes"]
fn study_swift() {
    study(&SWIFT_NAMES, &|| swift(530.0, 0.01, 0.23));
}

/// The real test at 45 degrees, `DN_45_3_deformation_data.mat` exported to
/// `data/dn45`. Virtual work at the parameters of the 2021 reports, Ludwik
/// hardening: `[s11, s22, s33, s12, H, n]`. The reference values are those in
/// main_Identification.m, of unknown origin.
#[test]
#[ignore = "needs data/dn45, prints only"]
fn study_real_test_at_45_degrees() {
    let folder = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("data/dn45");
    let measured = Measurements::from_folder(&folder).unwrap();
    let deformation = GradientSeries::from_folder(&folder.join("F")).unwrap();
    let height = measured.coords.calc_roi_height();
    let force = &measured.force;
    let prepare = |stride: usize| {
        let thinned = deformation.time_steps.iter().map(|f| Gradient2D {
            c11: thin(&f.c11, stride),
            c12: thin(&f.c12, stride),
            c21: thin(&f.c21, stride),
            c22: thin(&f.c22, stride),
        });
        let coords = thin_coords(&measured.coords, stride);
        let f = GradientSeries {
            time_steps: thinned.collect(),
            shape: coords.shape(),
        };
        let field = VirtualGradient::uniform_tension(f.shape, f.ntime(), height);
        let fields = [material_virtual_field(&f, &field).unwrap()];
        let increments = log_strain(&f).unwrap().compute_increments();
        (StrainInput::StrainIncr(increments), fields, coords)
    };
    let (strain, fields, coords) = prepare(1);
    // Identification uses every fourth row and column.
    let (thin_strain, thin_fields, thinned_coords) = prepare(4);
    for (name, [s11, s22, s33, s12, h, n]) in [
        ("reference values", [164.0, 166.3, 201.2, 94.1, 459.0, 0.43]),
        ("13:59", [221.71, 250.00, 66.29, 68.24, 212.05, 0.58]),
        ("14:25", [64.15, 50.00, 190.05, 76.97, 674.95, 0.20]),
        ("16:47", [50.00, 81.54, 95.89, 144.34, 75.49, 0.51]),
    ] {
        let hardening = Box::new(LudwikHardening {
            yield_stress_0: s11,
            hardening_modulus: h,
            n,
        });
        let others = YieldStresses { s22, s33, s12 };
        let mut model = match HillPlasticity::new(E, NU, hardening, others, 45.0) {
            Ok(model) => model,
            Err(error) => {
                println!("{name}: {error}");
                continue;
            }
        };
        let mut stress = model.calc_stress(&strain);
        apply_elastic_volume_change(&mut stress, E, NU);
        let residuals = compute_residuals(&stress, &fields, &coords.area, force);
        let ratio: Vec<f64> = residuals
            .iter()
            .zip(&force.values)
            .map(|(r, f)| 1.0 + r / f)
            .collect();
        let rms = (residuals.iter().map(|r| r * r).sum::<f64>() / residuals.len() as f64).sqrt();
        println!("{name}: RMS {rms:.0} N, internal / external {ratio:.3?}");
        // costFunction.m scales by the mean of the largest 30% of internal work.
        let mut work: Vec<f64> = residuals
            .iter()
            .zip(&force.values)
            .map(|(r, f)| (r + f).abs())
            .collect();
        work.sort_by(|a, b| b.total_cmp(a));
        let count = (0.3 * work.len() as f64) as usize;
        let scale = work[..count].iter().sum::<f64>() / count as f64;
        let cost: f64 = residuals.iter().map(|r| (r / scale).powi(2)).sum();
        println!("  cost of this field as in MATLAB: {cost:.5}");

        if name != "14:25" {
            let optimizer = LevenbergMarquardtOptimizer {
                volume_change: true,
                ..Default::default()
            };
            let fit = optimizer
                .optimize(
                    &mut model,
                    &thin_strain,
                    &thin_fields,
                    &thinned_coords,
                    force,
                )
                .unwrap();
            println!(
                "  identified from there [s11, H, n, s22, s33, s12] = {:.2?}, RMS {:.1} N, {:?}, {} evaluations",
                fit.parameters,
                (fit.cost / force.len() as f64).sqrt(),
                fit.termination,
                fit.stress_evaluations
            );
        }
    }
}
