//! Datasets: loading a folder, and the list of those with known parameters. The accuracy on
//! the real ones is checked in `tests/published`.

mod common;

use common::{TempFolder, specimen};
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

fn identify_from_all_starts(problem: &Problem) -> [Fit; 4] {
    STARTS.map(|(y0, h)| {
        let start = LinearHardeningParams { y0, h };
        let fit = problem.identify(start, &LmOptions::default()).unwrap();
        println!("from ({y0}, {h}): {fit:?}");
        assert!(fit.converged);
        fit
    })
}

/// The specimen in a folder like that of `exact_linear`, with the stress of the scalar
/// reference in place of the FE.
#[test]
fn a_folder_gives_the_parameters_and_the_stress_which_made_it() {
    let folder = TempFolder::new("datasets");
    let dataset = specimen().as_dataset(&folder, dataset("exact_linear"), false);
    let data = dataset.load().unwrap();
    let problem = problem(dataset, &data);
    let strain = problem.strain();
    assert_eq!(
        (strain.len(), strain.ntime()),
        (specimen().points().len(), 10)
    );
    assert!((data.coords.calc_roi_height() - 26.4).abs() < 1e-9);
    for fit in identify_from_all_starts(&problem) {
        assert!((fit.params.y0 - 210.0).abs() < 1e-3);
        assert!((fit.params.h - 1600.0).abs() < 1e-2);
        assert!(fit.ssr < 1e-5);
    }

    let mut history = StressHistory::for_strain(strain);
    FastVonMises::new(dataset.elasticity, dataset.truth)
        .unwrap()
        .stress_into(strain, &mut history)
        .unwrap();
    let found = history.to_time_series(strain);
    let mut expected = dataset.load_fe_stress().unwrap().unwrap();
    let errors = stress_errors(&found, &expected).unwrap();
    println!("{errors:?}");
    assert!(errors.iter().all(|e| e.max < 1e-3));

    // 3 MPa in one component of one state.
    let (y, x) = specimen().points()[100];
    let (a, b, c) = expected.time_steps[7].at_point(y, x);
    expected.time_steps[7].set_point(y, x, a, b, c - 3.0);
    let [s11, s22, s12] = stress_errors(&found, &expected).unwrap();
    assert!(s11.max < 1e-3 && s22.max < 1e-3);
    assert!((s12.max - 3.0).abs() < 1e-3);
    let states = (strain.len() * strain.ntime()) as f64;
    assert!((s12.rms * states.sqrt() - 3.0).abs() < 1e-3);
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
