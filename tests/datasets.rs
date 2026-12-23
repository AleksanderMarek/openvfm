//! Accuracy of the fast path on the benchmark datasets, with their own E and nu
//! except where a recorded result was made with another.
//!
//! Expected values come from an independent Python implementation.

use std::sync::OnceLock;

use vfm_rust::TimeSeries;
use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::datasets::{DATASETS, DISPLACEMENT_DATASETS, Dataset, Measurements, stress_errors};
use vfm_rust::fast::{FastVonMises, Fit, LinearHardeningParams, LmOptions, Problem, StressHistory};
use vfm_rust::loaders::LoadError;

const STARTS: [(f64, f64); 4] = [
    (210.0, 1600.0),
    (120.0, 500.0),
    (350.0, 4000.0),
    (150.0, 3000.0),
];

fn dataset(name: &str) -> &'static Dataset {
    Dataset::find(name).unwrap()
}

fn problem(dataset: &Dataset, data: &Measurements) -> Problem {
    Problem::new(
        dataset.elasticity,
        &data.strain.compute_increments(),
        &[data.uniform_field()],
        &data.coords.area,
        &data.force,
    )
    .unwrap()
}

struct Exact {
    data: Measurements,
    problem: Problem,
}

fn exact() -> &'static Exact {
    static EXACT: OnceLock<Exact> = OnceLock::new();
    EXACT.get_or_init(|| {
        let dataset = dataset("exact_linear");
        let data = dataset.load().unwrap();
        let problem = problem(dataset, &data);
        Exact { data, problem }
    })
}

fn identify_from_all_starts(problem: &Problem) -> [Fit; 4] {
    STARTS.map(|(y0, h)| {
        let start = LinearHardeningParams { y0, h };
        let fit = problem.identify(start, &LmOptions::default()).unwrap();
        println!("from ({y0}, {h}): {fit:?}");
        assert!(fit.converged);
        fit
    })
}

/// Stress from the fast path at the true parameters.
fn stress_at_truth() -> TimeSeries {
    let d = dataset("exact_linear");
    let strain = exact().problem.strain();
    let mut history = StressHistory::for_strain(strain);
    FastVonMises::new(d.elasticity, d.truth)
        .unwrap()
        .stress_into(strain, &mut history)
        .unwrap();
    history.to_time_series(strain)
}

#[test]
fn exact_data_give_the_true_parameters() {
    let Exact { data, problem } = exact();
    assert_eq!(
        (problem.strain().len(), problem.strain().ntime()),
        (13670, 50)
    );
    assert!((data.coords.calc_roi_height() - 20.4).abs() < 1e-9);
    for fit in identify_from_all_starts(problem) {
        assert!((fit.params.y0 - 209.974).abs() < 0.05);
        assert!((fit.params.h - 1598.58).abs() < 1.0);
        assert!((fit.ssr - 4.519).abs() < 0.01);
    }
}

#[test]
fn image_data_give_the_known_small_strain_result() {
    // The E of the recorded numbers, not that of the dataset.
    let mut dataset = *dataset("full_data");
    dataset.elasticity.youngs_modulus = 205_000.0;
    let problem = problem(&dataset, &dataset.load().unwrap());
    for fit in identify_from_all_starts(&problem) {
        assert!((fit.params.y0 - 210.6714).abs() < 0.05);
        assert!((fit.params.h - 1280.668).abs() < 1.0);
        assert!((fit.ssr - 11722.09).abs() < 0.1);
    }
}

#[test]
fn stress_agrees_with_fe_at_the_true_parameters() {
    let expected = dataset("exact_linear").load_fe_stress().unwrap().unwrap();
    let errors = stress_errors(&stress_at_truth(), &expected).unwrap();
    println!("{errors:?}");
    // The maxima sit at a few points on the free edge, where FE strain and FE
    // stress disagree with each other.
    for (e, (rms, max)) in errors
        .iter()
        .zip([(0.272, 26.63), (0.609, 87.36), (0.429, 44.48)])
    {
        assert!((e.rms - rms).abs() < 0.001);
        assert!((e.max - max).abs() < 0.01);
    }
}

#[test]
fn stress_agrees_with_the_scalar_reference_on_exact_data() {
    let d = dataset("exact_linear");
    let (mut reference, _) = VMPlasticity::with_linear_hardening(
        d.elasticity.youngs_modulus,
        d.elasticity.poisson_ratio,
        d.truth.y0,
        d.truth.h,
    )
    .calc_stress_from_increments(&exact().data.strain.compute_increments());
    // The reference is zero outside the specimen; compare measured points only.
    for (s, e) in reference
        .time_steps
        .iter_mut()
        .zip(&exact().data.strain.time_steps)
    {
        s.c11.zip_mut_with(&e.c11, |s, e| {
            if e.is_nan() {
                *s = f64::NAN;
            }
        });
    }
    let errors = stress_errors(&stress_at_truth(), &reference).unwrap();
    println!("{errors:?}");
    assert!(errors.iter().all(|e| e.max < 1e-3));
}

#[test]
fn a_missing_dataset_says_how_to_create_it() {
    let missing = Dataset {
        name: "nowhere",
        dir: "data/nowhere",
        ..*dataset("exact_linear")
    };
    let error = missing.load().err().unwrap();
    assert!(matches!(error, LoadError::MissingDataset { .. }));
    assert!(error.to_string().contains("export_data.py"));
}

#[test]
fn image_datasets_have_the_youngs_modulus_of_the_images() {
    let prepared = DATASETS.map(|d| (d.name, d.elasticity.youngs_modulus));
    let raw = DISPLACEMENT_DATASETS
        .each_ref()
        .map(|d| (d.name, d.elasticity.youngs_modulus));
    for (name, e) in prepared.into_iter().chain(raw) {
        let expected = if name == "exact_linear" {
            205_000.0
        } else {
            200_500.0
        };
        assert_eq!(e, expected, "{name}");
    }
}
