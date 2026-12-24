//! What one test with the uniform virtual field says about Hill48, on `full_data`, and the
//! studies behind it.

use std::sync::OnceLock;

use vfm_rust::constitutive::ConstitutiveModel;
use vfm_rust::constitutive::hardening::{Hardening, LudwikHardening};
use vfm_rust::constitutive::hill_plasticity::{HillPlasticity, YieldStresses};
use vfm_rust::io::datasets::{Dataset, Measurements};
use vfm_rust::reference::cost_func::compute_residuals;
use vfm_rust::reference::kinematics::{
    apply_elastic_volume_change, log_strain, material_virtual_field,
};
use vfm_rust::reference::optimization::LevenbergMarquardtOptimizer;
use vfm_rust::{
    Coords, Force, Gradient2D, GradientSeries, StrainInput, TimeSeries, VirtualGradient,
};

use super::common;
use common::one_test::{
    ANISOTROPIC, Data, E, LINEAR_NAMES, NU, SWIFT_NAMES, conditioning, identify,
    identify_three_of_five, jacobian, linear, model, one_and_three_tests, swift, synthetic_force,
};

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
        measurements.into()
    })
}

pub fn one_test_determines_three_combinations_of_parameters() {
    let (single, together) = one_and_three_tests(data());
    // 10 N of force noise, 0.1% of the maximum, changes a combination with a singular
    // value of 1000 N by 1%.
    for c in &single {
        let determined = c.singular_values.iter().filter(|&&s| s > 1000.0).count();
        assert_eq!(determined, 3);
        assert!(c.singular_values[0] / c.singular_values[4] > 500.0);
    }
    assert!(together.singular_values.iter().all(|&s| s > 1000.0));
}

pub fn three_of_five_parameters_have_a_second_minimum() {
    let (found, _) = identify_three_of_five(data(), [172.0, 1350.0, 160.0, 210.0, 94.0]);
    for (a, b) in found.iter().zip([180.0, 1500.0, 160.0, 210.0, 95.0]) {
        assert!((a / b - 1.0).abs() < 1e-4);
    }
    // 18% off in Y0, with a residual of 4.6 N RMS.
    let (found, cost) = identify_three_of_five(data(), [120.0, 500.0, 160.0, 210.0, 70.0]);
    assert_eq!(found[2..4], [160.0, 210.0]);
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
        conditioning(names, &jacobian(data(), law(), ANISOTROPIC, angle));
        let mut truth = model(law(), ANISOTROPIC, angle);
        let force = synthetic_force(data(), &truth);
        for scale in &FAR_STARTS {
            let scale = &scale[..names.len()];
            match identify(data(), &mut truth, scale, &force) {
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
            let (ratio, fit) =
                identify(data(), &mut truth, &ones, &Force::from_vec(noisy)).unwrap();
            println!(
                "  10 N noise, start at truth: found {ratio:.3?}, RMS {:.1} N",
                (fit.cost / force.len() as f64).sqrt()
            );
        }
    }
}

#[test]
#[ignore = "study: many starts and noisy forces, prints only; needs data/full_data"]
fn study_linear() {
    study(&LINEAR_NAMES, &|| linear(180.0, 1500.0));
}

#[test]
#[ignore = "study: many starts and noisy forces, prints only; needs data/full_data, about ten minutes"]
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
