//! Parameters identified from the datasets, with the library. Where nothing else is said,
//! expected values come from an independent Python implementation.

use std::path::Path;
use std::sync::OnceLock;

use ndarray::Array2;
use vfm_rust::constitutive::Unloading;
use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::fast::{
    Bounds, Elasticity, Fit, LinearHardeningParams, LmOptions, LudwikParams, Problem,
    SensitivityFields, SensitivityKind, SensitivityOptions, UpdateRule, identify_tests,
    identify_tests_with_sensitivity,
};
use vfm_rust::io::datasets::{Dataset, Formulation, Measurements};
use vfm_rust::io::report::{self, ViewOptions};
use vfm_rust::reference::kinematics::{log_strain, material_virtual_field};
use vfm_rust::reference::optimization::LevenbergMarquardtOptimizer;
use vfm_rust::strain::bending::Bending;
use vfm_rust::strain::displacement::{
    Displacements, GradientOptions, Smoothing, Spacing, Trim, specimen_fields,
};
use vfm_rust::strain::local_fit::{FitOptions, LocalFit, fitted_fields};
use vfm_rust::strain::modes::Modes;
use vfm_rust::{
    Force, GradientSeries, StrainInput, StrainWithIncrement, Tensor2D, VirtualGradient,
};

use super::common;
use common::sbvf::Reference;

// Only one of its functions is used here.
#[allow(dead_code)]
#[path = "../../examples/study/mod.rs"]
mod study;

/// The E of the recorded results on `full_data`, not that of the dataset.
const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: 205_000.0,
    poisson_ratio: 0.3,
};
const TRUTH: LinearHardeningParams = LinearHardeningParams {
    y0: 210.0,
    h: 1600.0,
};
const STARTS: [(f64, f64); 4] = [
    (210.0, 1600.0),
    (120.0, 500.0),
    (350.0, 4000.0),
    (150.0, 3000.0),
];

fn params((y0, h): (f64, f64)) -> LinearHardeningParams {
    LinearHardeningParams { y0, h }
}

fn exact_linear() -> &'static Measurements {
    static DATA: OnceLock<Measurements> = OnceLock::new();
    DATA.get_or_init(|| Dataset::find("exact_linear").unwrap().load().unwrap())
}

fn full_data() -> &'static (Measurements, GradientSeries) {
    static DATA: OnceLock<(Measurements, GradientSeries)> = OnceLock::new();
    DATA.get_or_init(|| {
        let dataset = Dataset::find("full_data").unwrap();
        let data = dataset.load().unwrap();
        let f = dataset.load_deformation(&data).unwrap();
        (data, f)
    })
}

/// With the uniform virtual field.
fn small_strain(data: &Measurements, elasticity: Elasticity) -> Problem {
    let (area, force) = (&data.coords.area, &data.force);
    Problem::small_strain(
        elasticity,
        &data.strain,
        &[data.uniform_gradient()],
        area,
        force,
    )
    .unwrap()
}

fn large_deformation() -> Problem {
    let (data, f) = full_data();
    let (area, force) = (&data.coords.area, &data.force);
    Problem::large_deformation(ELASTICITY, f, &[data.uniform_gradient()], area, force).unwrap()
}

/// `[Y0, H]` within `(0.05, 1)`, from every start.
fn assert_all_starts_give(problem: &Problem, (y0, h): (f64, f64)) -> [Fit; 4] {
    STARTS.map(|start| {
        let fit = problem
            .identify(params(start), &LmOptions::default())
            .unwrap();
        println!("from {start:?}: {fit:?}");
        assert!(fit.converged);
        assert!((fit.params.y0 - y0).abs() < 0.05);
        assert!((fit.params.h - h).abs() < 1.0);
        fit
    })
}

pub fn exact_linear_gives_the_true_parameters() {
    let data = exact_linear();
    let problem = small_strain(data, ELASTICITY);
    assert_eq!(
        (problem.strain().len(), problem.strain().ntime()),
        (13670, 50)
    );
    assert!((data.coords.calc_roi_height() - 20.4).abs() < 1e-9);
    for fit in assert_all_starts_give(&problem, (209.974, 1598.58)) {
        assert!((fit.ssr - 4.519).abs() < 0.01);
    }
}

pub fn full_data_with_small_strain() {
    let data = &full_data().0;
    let problem = small_strain(data, ELASTICITY);
    for fit in assert_all_starts_give(&problem, (210.6714, 1280.668)) {
        assert!((fit.ssr - 11722.09).abs() < 0.1);
    }
    let problem = small_strain(data, Elasticity::new(200_000.0, 0.3));
    for fit in assert_all_starts_give(&problem, (211.4414, 1244.034)) {
        assert!((fit.params.y0 - 211.4414).abs() < 0.01);
        assert!((fit.params.h - 1244.034).abs() < 0.5);
        assert!((fit.ssr - 13480.1).abs() < 0.1);
    }
}

pub fn full_data_with_the_scalar_optimiser() {
    let (data, f) = full_data();
    // Small strain, E = 200000.
    let strain = StrainInput::StrainWithIncrement(StrainWithIncrement::from_time_series(
        data.strain.clone(),
    ));
    std::thread::scope(|scope| {
        for (y0, h) in &STARTS[..3] {
            let strain = &strain;
            scope.spawn(move || {
                let mut model = VMPlasticity::with_linear_hardening(200_000.0, 0.3, *y0, *h);
                let fields = [data.uniform_field()];
                let r = LevenbergMarquardtOptimizer::default()
                    .optimize(&mut model, strain, &fields, &data.coords, &data.force)
                    .unwrap();
                println!("from ({y0}, {h}): {:?}, {}", r.parameters, r.cost);
                assert!(r.converged, "{:?}", r.termination);
                assert!((r.parameters[0] - 211.4414).abs() < 0.01);
                assert!((r.parameters[1] - 1244.034).abs() < 0.5);
                assert!((r.cost - 13480.1).abs() < 1.0);
            });
        }
    });

    // Large deformation, against the fast path.
    let increments = log_strain(f).unwrap().compute_increments();
    let fields = [material_virtual_field(f, &data.uniform_gradient()).unwrap()];
    let mut model = VMPlasticity::with_linear_hardening(205_000.0, 0.3, 120.0, 500.0);
    let optimizer = LevenbergMarquardtOptimizer {
        volume_change: true,
        ..Default::default()
    };
    let increments = StrainInput::StrainIncr(increments);
    let scalar = optimizer
        .optimize(&mut model, &increments, &fields, &data.coords, &data.force)
        .unwrap();
    let start = params((120.0, 500.0));
    let fast = large_deformation()
        .identify(start, &LmOptions::default())
        .unwrap();
    println!(
        "scalar {:?} {}, fast {fast:?}",
        scalar.parameters, scalar.cost
    );
    assert!(scalar.converged && fast.converged);
    assert!((scalar.parameters[0] - fast.params.y0).abs() < 1e-3);
    assert!((scalar.parameters[1] - fast.params.h).abs() < 1e-2);
    assert!((scalar.cost - fast.ssr).abs() < 0.01);
}

pub fn full_data_with_large_deformation() {
    for (volume, expected, ssr) in [
        (true, (210.601, 1524.92), 1.028e4),
        (false, (210.730, 1526.59), 9725.0),
    ] {
        let problem = large_deformation().with_volume_change(volume);
        for fit in assert_all_starts_give(&problem, expected) {
            assert!((fit.ssr / ssr - 1.0).abs() < 2e-3);
        }
    }
}

pub fn force_ratio_at_the_true_parameters() {
    let residuals = large_deformation().evaluate(TRUTH).unwrap().residuals;
    for (t, expected) in [
        (0, 1.01142),
        (3, 0.99848),
        (10, 0.99852),
        (25, 1.00123),
        (49, 1.00334),
    ] {
        let ratio = 1.0 + residuals[t] / full_data().0.force.values[t];
        println!("step {t}: {ratio:.5}");
        // The CSV area is rounded to six decimals, about 1e-5 of its value.
        assert!((ratio - expected).abs() < 2e-5);
    }
}

/// The one comparison with `tests/sbvf_reference.py` on a whole dataset, where some
/// columns of the virtual mesh are nearly empty and singular values are dropped.
pub fn sensitivity_fields_match_the_python_version() {
    let reference = Reference::parse(include_str!("../fixtures/sbvf_full_data_large.csv"));
    let coords = &full_data().0.coords;
    let mut problem = large_deformation();
    let errors = reference.compare(
        &mut problem,
        coords,
        ELASTICITY,
        TRUTH,
        [10, 10],
        &[3, 12, 49],
    );
    // The outer columns of this grid are empty, and the two versions extrapolate their
    // coordinates differently: the outer node lines are 8e-6 of an element apart.
    assert!(errors.nodal < 1e-5 && errors.scale < 1e-6);
    assert!(errors.work < 1e-6 && errors.edge < 1e-6);
}

/// The same parameters for every start and update rule, near those expected.
fn assert_sensitivity_fields_give(
    data: &Measurements,
    problem: impl Fn() -> Problem,
    kind: SensitivityKind,
    (y0, h): (f64, f64),
    (tolerance_y0, tolerance_h): (f64, f64),
) {
    let mut first: Option<LinearHardeningParams> = None;
    for rule in [UpdateRule::EveryIteration, UpdateRule::SELECTIVE] {
        for start in STARTS {
            let mut problem = problem();
            let options = SensitivityOptions {
                kind,
                ..Default::default()
            };
            let mut fields = SensitivityFields::new(&problem, &data.coords, options).unwrap();
            let lm = LmOptions::default();
            let fit = problem
                .identify_with_sensitivity(&mut fields, params(start), &lm, rule)
                .unwrap();
            println!("{kind:?} from {start:?}: {fit:?}");
            assert!(fit.converged && fit.field_updates > 0);
            let first = *first.get_or_insert(fit.params);
            assert!((fit.params.y0 - first.y0).abs() < 1e-3);
            assert!((fit.params.h - first.h).abs() < 2e-2);
        }
    }
    let found = first.unwrap();
    assert!((found.y0 - y0).abs() < tolerance_y0);
    assert!((found.h - h).abs() < tolerance_h);
}

pub fn exact_linear_with_sensitivity_fields() {
    let data = exact_linear();
    let problem = || small_strain(data, ELASTICITY);
    for kind in [SensitivityKind::Total, SensitivityKind::Incremental] {
        assert_sensitivity_fields_give(data, problem, kind, (TRUTH.y0, TRUTH.h), (0.1, 8.0));
    }
}

/// The 2020 MATLAB reports have 209.90, 1547.32 and 208.49, 1605.34.
pub fn full_data_with_sensitivity_fields() {
    let data = &full_data().0;
    for (kind, expected) in [
        (SensitivityKind::Total, (209.888, 1547.76)),
        (SensitivityKind::Incremental, (208.453, 1607.11)),
    ] {
        assert_sensitivity_fields_give(data, large_deformation, kind, expected, (0.01, 0.1));
    }
}

/// With 200 microstrain of noise. The residuals jump, which must not keep fits with held
/// stress from converging, and they come closer to the truth, also with the uniform field.
/// Extrapolation does not always converge.
pub fn holding_the_stress_reduces_the_bias_from_noise() {
    let data = exact_linear();
    let mut normal = common::normal(1);
    let mut noisy = |a: &Array2<f64>| a.mapv(|v| v + 200e-6 * normal());
    let mut strain = data.strain.clone();
    for e in &mut strain.time_steps {
        *e = Tensor2D::from_components(noisy(&e.c11), noisy(&e.c22), noisy(&e.c12));
    }
    let fit = |option, kind| {
        let fields = [data.uniform_gradient()];
        let (area, force) = (&data.coords.area, &data.force);
        let mut problem = Problem::small_strain(ELASTICITY, &strain, &fields, area, force)
            .unwrap()
            .with_unloading(option);
        let lm = LmOptions::default();
        let fit = match kind {
            None => problem.identify(TRUTH, &lm),
            Some(kind) => {
                let options = SensitivityOptions {
                    kind,
                    ..Default::default()
                };
                let mut fields = SensitivityFields::new(&problem, &data.coords, options).unwrap();
                problem.identify_with_sensitivity(&mut fields, TRUTH, &lm, UpdateRule::SELECTIVE)
            }
        }
        .unwrap();
        let may_fail = option == Unloading::Extrapolate;
        assert!(fit.converged || may_fail, "{option:?} {kind:?}");
        (fit.params.h / TRUTH.h - 1.0).abs()
    };
    for kind in [None, Some(SensitivityKind::Total)] {
        let [elastic, hold, _, until] = [
            Unloading::Elastic,
            Unloading::Hold,
            Unloading::Extrapolate,
            Unloading::HoldUntilYield,
        ]
        .map(|option| fit(option, kind));
        println!("{kind:?}: error of H {elastic:.3}, {hold:.3} held, {until:.3} until yield");
        assert!(until < 0.7 * hold && hold < 0.8 * elastic);
    }
}

const fn ludwik(y0: f64, k: f64, n: f64) -> LudwikParams {
    LudwikParams { y0, k, n }
}

/// The numbers are in `docs/agents/records/ludwik-hardening.md`; `scripts/fe/README.md` says how to make the data.
pub fn calculix_data_give_the_flow_curve_which_made_them() {
    let dataset = Dataset::find_ludwik("fe_ludwik_exact").unwrap();
    let truth = ludwik(174.0, 504.0, 0.51);
    assert_eq!(
        (dataset.truth, dataset.elasticity.youngs_modulus),
        (truth, 200_000.0)
    );
    let data = dataset.load().unwrap();
    let f = dataset.load_deformation(&data).unwrap();
    // Wide limits, which say little more than that the material is a metal.
    let bounds = Bounds {
        lower: ludwik(20.0, 20.0, 0.05),
        upper: ludwik(1000.0, 5000.0, 1.0),
    };
    let flow = |p: LudwikParams, plastic: f64| p.y0 + p.k * plastic.powf(p.n);
    let lm = LmOptions::default();
    for kind in [
        None,
        Some(SensitivityKind::Total),
        Some(SensitivityKind::Incremental),
    ] {
        for start in [ludwik(300.0, 1500.0, 0.9), ludwik(80.0, 200.0, 0.2)] {
            let fields = [data.uniform_gradient()];
            let (area, force) = (&data.coords.area, &data.force);
            let problem =
                Problem::large_deformation(dataset.elasticity, &f, &fields, area, force).unwrap();
            let fit = match kind {
                None => identify_tests(&[problem], start, Some(&bounds), &lm),
                Some(kind) => {
                    let options = SensitivityOptions {
                        kind,
                        elements: [6, 6],
                        ..Default::default()
                    };
                    let fields =
                        SensitivityFields::for_model(&problem, &data.coords, options).unwrap();
                    let tests = &mut [(problem, fields)];
                    let rule = UpdateRule::SELECTIVE;
                    identify_tests_with_sensitivity(tests, start, Some(&bounds), &lm, rule)
                }
            }
            .unwrap();
            // Between plastic strains of 1e-4 and 0.1.
            let curve = (0..=200)
                .map(|i| 1e-4 * 1e3_f64.powf(f64::from(i) / 200.0))
                .map(|p| (flow(fit.params, p) / flow(truth, p) - 1.0).abs())
                .fold(0.0, f64::max);
            println!(
                "{kind:?}: {:?}, flow curve within {:.2}%",
                fit.params,
                100.0 * curve
            );
            assert!(fit.converged && curve < 5e-3);
            let error = |a: f64, b: f64| (a / b - 1.0).abs();
            assert!(error(fit.params.y0, truth.y0) < 5e-3);
            // They trade against each other, so each is far less exact than the curve.
            assert!(error(fit.params.k, truth.k) < 0.05 && error(fit.params.n, truth.n) < 0.05);
        }
    }
}

/// `docs/agents/records/displacements-from-images.md` tabulates the results. The folders are made by
/// `scripts/dic/correlate.py`.
fn assert_displacements_give(name: &str, y0: f64, h: f64) {
    let folder = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("data")
        .join(name);
    let options = GradientOptions {
        smoothing: Some(Smoothing::off_centre(2.0)),
        spacing: Spacing::Mean,
        trim: Some(Trim {
            rows: 1..108,
            cols: 1..206,
        }),
        ..Default::default()
    };
    let measured = Displacements::from_folder(&folder).unwrap();
    let fields = specimen_fields(&measured, 1.5, &options).unwrap();
    let (coords, deformation) = (fields.coords, fields.deformation);
    let force = Force::from_csv(&folder.join("FGlob.csv")).unwrap();
    let field = VirtualGradient::uniform_tension(
        deformation.shape,
        deformation.ntime(),
        coords.calc_roi_height(),
    );
    let mut problem =
        Problem::large_deformation(ELASTICITY, &deformation, &[field], &coords.area, &force)
            .unwrap();
    let fit = study::fit(&mut problem, &coords, None).unwrap().unwrap();
    println!("{name}: Y0 {:.3}, H {:.2}", fit.params.y0, fit.params.h);
    assert!((fit.params.y0 - y0).abs() < 0.05);
    assert!((fit.params.h - h).abs() < 1.0);
}

pub fn displacements_of_clean_images() {
    assert_displacements_give("image_clean", 210.68, 1522.0);
}

pub fn displacements_of_noisy_images() {
    assert_displacements_give("image_noise1pc", 211.36, 1515.9);
}

/// `docs/agents/records/smoothing-and-local-fits.md` tabulates the results.
fn assert_local_fits_give(name: &str, y0: f64, h: f64) {
    let folder = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("data")
        .join(name);
    let measured = Displacements::from_folder(&folder).unwrap();
    let force = Force::from_csv(&folder.join("FGlob.csv")).unwrap();
    let options = FitOptions {
        fit: LocalFit::linear(2.7),
        modes: Modes::Automatic,
        trim: Some(Trim {
            rows: 1..108,
            cols: 1..206,
        }),
        bending: Bending::default(),
    };
    let (fields, _) = fitted_fields(&measured, 1.5, &options).unwrap();
    let (coords, deformation) = (fields.coords, fields.deformation);
    let field = VirtualGradient::uniform_tension(
        deformation.shape,
        deformation.ntime(),
        coords.calc_roi_height(),
    );
    let elasticity = Elasticity {
        youngs_modulus: 200_500.0,
        poisson_ratio: 0.3,
    };
    let mut problem =
        Problem::large_deformation(elasticity, &deformation, &[field], &coords.area, &force)
            .unwrap();
    let fit = study::fit(&mut problem, &coords, None).unwrap().unwrap();
    println!("{name}: Y0 {:.3}, H {:.2}", fit.params.y0, fit.params.h);
    assert!((fit.params.y0 - y0).abs() < 0.05);
    assert!((fit.params.h - h).abs() < 1.0);
}

pub fn local_fits_of_clean_images() {
    assert_local_fits_give("image_clean", 209.47, 1585.0);
}

pub fn local_fits_of_noisy_images() {
    assert_local_fits_give("image_noise1pc", 209.77, 1588.0);
}

pub fn formulation_and_page_of_the_datasets() {
    let exact = Dataset::find("exact_linear").unwrap();
    assert_eq!(exact.default_formulation(), Formulation::SmallStrain);
    assert!(exact.load_deformation(exact_linear()).is_err());
    let full = Dataset::find("full_data").unwrap();
    assert_eq!(full.default_formulation(), Formulation::LargeDeformation);

    // Small enough for a browser.
    let options = ViewOptions {
        fields: Some(SensitivityKind::Incremental),
        ..Default::default()
    };
    let html = report::build(&exact, options)
        .unwrap()
        .to_html(include_str!("../../examples/view/template.html"))
        .unwrap();
    println!("page of {:.1} MB", html.len() as f64 / 1e6);
    assert!(html.len() < 60_000_000);
}
