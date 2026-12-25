//! Datasets: loading a folder, and the list of those with known parameters. The accuracy on
//! the real ones is checked in `tests/published`.

mod common;

use std::fs;

use common::{TempFolder, specimen};
use vfm_rust::Force;
use vfm_rust::fast::{
    FastVonMises, Fit, LinearHardeningParams, LmOptions, LudwikParams, Problem, StressHistory,
};
use vfm_rust::io::datasets::{
    Dataset, Datasets, Entry, FOLDER_FILE, Found, Layout, Measurements, Truth, coords_and_force,
    deformation_from_folder, find_tests, stress_errors,
};
use vfm_rust::io::loaders::LoadError;
use vfm_rust::strain::displacement::Trim;

const STARTS: [(f64, f64); 4] = [
    (210.0, 1600.0),
    (120.0, 500.0),
    (350.0, 4000.0),
    (150.0, 3000.0),
];

fn dataset(name: &str) -> Dataset {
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
    let dataset = specimen().as_dataset(&folder, &dataset("exact_linear"), false);
    let data = dataset.load().unwrap();
    let problem = problem(&dataset, &data);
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
        name: "nowhere".to_string(),
        dir: "data/nowhere".into(),
        ..dataset("exact_linear")
    };
    let error = missing.load().err().unwrap();
    assert!(matches!(error, LoadError::MissingDataset { .. }));
    assert!(error.to_string().contains("export_data.py"));
}

#[test]
fn image_datasets_have_the_youngs_modulus_of_the_images() {
    let known = Datasets::of_repository().unwrap();
    let linear = |truth: Truth| matches!(truth, Truth::Linear(_));
    let prepared = known.prepared.iter().filter(|d| linear(d.truth));
    let prepared = prepared.map(|d| (d.name.as_str(), d.elasticity.youngs_modulus));
    let raw = known.displacements.iter().filter(|d| linear(d.truth));
    let raw = raw.map(|d| (d.name.as_str(), d.elasticity.youngs_modulus));
    for (name, e) in prepared.chain(raw) {
        let expected = if name == "exact_linear" {
            205_000.0
        } else {
            200_500.0
        };
        assert_eq!(e, expected, "{name}");
    }
}

const STRAIN: &str = r#"
[second]
description = "prepared"
data = "strain"
dir = "data/second"
youngs_modulus = 70_000
poisson_ratio = 0.33
truth = { hardening = "ludwik", y0 = 100, k = 300.5, n = 0.4 }
"#;

const DISPLACEMENTS: &str = r#"
# A comment.
[first]
description = "raw"
data = "displacements"
dir = "elsewhere/first"
youngs_modulus = 2.1e5
poisson_ratio = 0.3
truth = { hardening = "linear", y0 = 200, h = 1000 }
thickness = 2
trim = "1:5,2:9"
origin = "make it so"
"#;

fn read(folder: &TempFolder, text: &str) -> Result<Datasets, LoadError> {
    let file = folder.0.join("datasets.toml");
    fs::write(&file, text).unwrap();
    Datasets::from_file(&file)
}

fn of_folder(
    folder: &TempFolder,
    text: &str,
    displacements: bool,
) -> Result<Option<Entry>, LoadError> {
    fs::write(folder.0.join(FOLDER_FILE), text).unwrap();
    Entry::of_folder(&folder.0, displacements)
}

#[test]
fn a_file_of_datasets_is_read_as_written() {
    let folder = TempFolder::new("config");
    let both = format!(
        "{DISPLACEMENTS}{STRAIN}{}",
        STRAIN.replace("second", "a_third")
    );
    let known = read(&folder, &both).unwrap();
    // In the order of the file, not of the names.
    let names: Vec<&str> = known.prepared.iter().map(|d| d.name.as_str()).collect();
    assert_eq!(names, ["second", "a_third"]);
    let prepared = &known.prepared[0];
    assert_eq!(prepared.description, "prepared");
    assert_eq!(prepared.path(), folder.0.join("data/second"));
    assert_eq!(prepared.elasticity.youngs_modulus, 70_000.0);
    assert_eq!(prepared.elasticity.poisson_ratio, 0.33);
    let ludwik = LudwikParams {
        y0: 100.0,
        k: 300.5,
        n: 0.4,
    };
    assert_eq!(prepared.truth, Truth::Ludwik(ludwik));

    let [raw] = &known.displacements[..] else {
        panic!("{known:?}");
    };
    assert_eq!((raw.name.as_str(), raw.thickness), ("first", 2.0));
    assert_eq!(raw.path(), folder.0.join("elsewhere/first"));
    assert_eq!(raw.elasticity.youngs_modulus, 210_000.0);
    let linear = LinearHardeningParams {
        y0: 200.0,
        h: 1000.0,
    };
    assert_eq!(raw.truth, Truth::Linear(linear));
    let trim = raw.trim.as_ref().unwrap();
    assert_eq!((trim.rows.clone(), trim.cols.clone()), (1..5, 2..9));
    let error = raw.load().err().unwrap().to_string();
    assert!(error.contains("elsewhere/first: make it so"), "{error}");
}

#[test]
fn wrong_entries_name_the_file_and_the_key() {
    let folder = TempFolder::new("config_errors");
    let fails = |text: String, expected: &[&str]| {
        let error = read(&folder, &text).err();
        let error = error.unwrap_or_else(|| panic!("read: {text}")).to_string();
        for part in expected.iter().chain(&["datasets.toml"]) {
            assert!(error.contains(part), "no {part} in: {error}");
        }
    };
    // Each key which must be there.
    for (text, name, keys) in [
        (STRAIN, "second", &["description", "data", "dir"][..]),
        (
            STRAIN,
            "second",
            &["youngs_modulus", "poisson_ratio", "truth"],
        ),
        (DISPLACEMENTS, "first", &["thickness"]),
    ] {
        for key in keys {
            let start = format!("{key} =");
            let lines = text.lines().filter(|l| !l.starts_with(&start));
            let expected = format!("[{name}] missing key '{key}'");
            fails(lines.collect::<Vec<_>>().join("\n"), &[&expected]);
        }
    }
    // One change each.
    for (from, to, expected) in [
        (
            "poisson_ratio = 0.33",
            "poisson_ratio = 0.33\npoison = 1",
            "[second] unknown key 'poison'",
        ),
        (
            "poisson_ratio = 0.33",
            "poisson_ratio = 0.5",
            "key 'poisson_ratio' must be between",
        ),
        ("70_000", "-1", "key 'youngs_modulus' must be positive"),
        (
            "70_000",
            "inf",
            "key 'youngs_modulus' must be a finite number",
        ),
        (
            "70_000",
            "\"70000\"",
            "key 'youngs_modulus' must be a number",
        ),
        ("\"prepared\"", "3", "key 'description' must be a string"),
        ("\"strain\"", "\"stress\"", "key 'data' is 'stress'"),
        (
            "\"ludwik\"",
            "\"swift\"",
            "[second.truth] key 'hardening' is 'swift'",
        ),
        ("\"ludwik\"", "\"linear\"", "[second.truth] unknown key 'k'"),
        (", n = 0.4", "", "[second.truth] missing key 'n'"),
        (
            "n = 0.4",
            "n = 1.5",
            "[second.truth] keys 'y0', 'k', 'n' need",
        ),
        (
            "hardening = \"ludwik\", ",
            "",
            "[second.truth] missing key 'hardening'",
        ),
        (
            "{ hardening = \"ludwik\", y0 = 100, k = 300.5, n = 0.4 }",
            "1",
            "key 'truth' must be a table",
        ),
    ] {
        assert!(STRAIN.contains(from), "{from}");
        fails(STRAIN.replace(from, to), &[expected]);
    }
    for key in ["thickness = 1", "trim = \"0:1,0:1\"", "origin = \"o\""] {
        let name = key.split(' ').next().unwrap();
        let expected = format!("[second] key '{name}' is for displacements");
        fails(format!("{STRAIN}{key}"), &[&expected]);
    }
    for (from, to, expected) in [
        (
            "thickness = 2",
            "thickness = 0",
            "key 'thickness' must be positive",
        ),
        ("1:5,2:9", "5:1,2:9", "key 'trim' must be R0:R1,C0:C1"),
    ] {
        fails(DISPLACEMENTS.replace(from, to), &["[first]", expected]);
    }
    fails(
        format!("youngs_modulus = 1\n{STRAIN}"),
        &["'youngs_modulus' is not an entry"],
    );
    // Errors of TOML itself give the line.
    fails(format!("{STRAIN}{STRAIN}"), &["line", "second"]);
    fails("[second\n".to_string(), &["line 1"]);

    let missing = Datasets::from_file(&folder.0.join("no_such.toml"));
    assert!(missing.err().unwrap().to_string().contains("no_such.toml"));
}

#[test]
fn a_folder_can_describe_its_data() {
    let folder = TempFolder::new("folder_entry");
    assert!(Entry::of_folder(&folder.0, true).unwrap().is_none());
    let least = "youngs_modulus = 200000\npoisson_ratio = 0.3\n";
    let entry = of_folder(&folder, least, false).unwrap().unwrap();
    assert_eq!(entry.youngs_modulus, Some(200_000.0));
    assert!(entry.truth.is_none() && entry.thickness.is_none() && entry.description.is_none());
    let text = format!("data = \"displacements\"\n{least}thickness = 1.5\ntrim = \"0:2,1:3\"\n");
    let entry = of_folder(&folder, &text, true).unwrap().unwrap();
    assert_eq!(entry.thickness, Some(1.5));
    assert_eq!(
        entry.trim.map(|t: Trim| (t.rows, t.cols)),
        Some((0..2, 1..3))
    );

    let fails = |text: &str, displacements: bool, expected: &str| {
        let error = of_folder(&folder, text, displacements).err();
        let error = error.unwrap_or_else(|| panic!("read: {text}")).to_string();
        assert!(
            error.contains(expected) && error.contains(FOLDER_FILE),
            "{error}"
        );
    };
    fails(
        "material_angle = 300",
        true,
        "key 'material_angle' must be between",
    );
    fails(&format!("{least}E = 1"), false, "unknown key 'E'");
    fails(
        &format!("{least}dir = \"x\""),
        false,
        "key 'dir' belongs to datasets.toml",
    );
    fails(
        &format!("{least}origin = \"x\""),
        true,
        "key 'origin' belongs to",
    );
    fails(
        &format!("{least}thickness = 1.5"),
        false,
        "is for displacements, not prepared data",
    );
}

#[test]
fn folders_with_data_are_found_and_take_what_is_missing_from_above() {
    let folder = TempFolder::new("folder_of_folders");
    let nothing = find_tests(&folder.0).err().unwrap().to_string();
    assert!(nothing.contains("strain/") && nothing.contains("Ux/"));
    for sub in ["b/strain", "a/Ux", "notes"] {
        fs::create_dir_all(folder.0.join(sub)).unwrap();
    }
    let Found::Several { tests, skipped } = find_tests(&folder.0).unwrap() else {
        panic!("the folder itself has no data");
    };
    let [a, b, notes] = ["a", "b", "notes"].map(|name| folder.0.join(name));
    assert_eq!(
        tests,
        [
            (a.clone(), Layout::Displacements),
            (b.clone(), Layout::Prepared)
        ]
    );
    assert_eq!(skipped, std::slice::from_ref(&notes));
    let one = find_tests(&b).unwrap();
    assert!(matches!(one, Found::One(Layout::Prepared)));
    // F/ is prepared data too. Displacements count before F/ and strain/.
    fs::create_dir_all(folder.0.join("notes/F")).unwrap();
    assert_eq!(Layout::of(&notes), Some(Layout::Prepared));
    fs::create_dir_all(a.join("F")).unwrap();
    fs::create_dir_all(a.join("strain")).unwrap();
    assert_eq!(Layout::of(&a), Some(Layout::Displacements));

    let above = "youngs_modulus = 200000\npoisson_ratio = 0.3\nthickness = 1.5\n";
    fs::write(folder.0.join(FOLDER_FILE), above).unwrap();
    let own = "youngs_modulus = 210000\nmaterial_angle = -30\n";
    fs::write(a.join(FOLDER_FILE), own).unwrap();
    let above = Entry::of_folder_above(&folder.0).unwrap().unwrap();
    let own = Entry::of_folder(&a, true).unwrap().unwrap();
    let both = own.or_above(&above);
    assert_eq!(both.youngs_modulus, Some(210_000.0));
    assert_eq!(both.poisson_ratio, Some(0.3));
    assert_eq!(
        (both.thickness, both.material_angle),
        (Some(1.5), Some(-30.0))
    );

    fs::write(folder.0.join(FOLDER_FILE), "trim = \"0:2,1:3\"").unwrap();
    let error = Entry::of_folder_above(&folder.0).err().unwrap().to_string();
    assert!(error.contains("key 'trim' belongs to"), "{error}");
}

#[test]
fn a_folder_with_f_only_is_prepared_data_and_is_checked_against_grid_and_force() {
    let folder = TempFolder::new("f_only");
    let specimen = specimen();
    let force = Force::from_vec(vec![1.0; specimen.ntime()]);
    specimen.write(&folder.0, &force, true, None);
    fs::remove_dir_all(folder.0.join("strain")).unwrap();
    assert_eq!(Layout::of(&folder.0), Some(Layout::Prepared));

    // The specimen's strain is ln V of its F.
    let data = Measurements::from_folder(&folder.0).unwrap();
    assert_eq!(data.strain.ntime(), specimen.ntime());
    for (t, expected) in specimen.strain.time_steps.iter().enumerate() {
        for (y, x) in specimen.points() {
            let read = data.strain.time_steps[t].at_point(y, x);
            assert_eq!(read, expected.at_point(y, x));
        }
    }

    let fails = |expected: &str| {
        let large = coords_and_force(&folder.0)
            .and_then(|(coords, force)| deformation_from_folder(&folder.0, &coords, &force));
        let small = Measurements::from_folder(&folder.0);
        for error in [large.err(), small.err()] {
            let error = error.expect("loaded").to_string();
            let named = folder.0.join("F").display().to_string();
            assert!(
                error.contains(&named) && error.contains(expected),
                "{error}"
            );
        }
    };
    let force = folder.0.join("FGlob.csv");
    let whole = fs::read_to_string(&force).unwrap();
    fs::write(&force, format!("{whole}1\n")).unwrap();
    fails("10 load steps, but 11 in FGlob.csv");
    fs::write(&force, whole).unwrap();
    for name in ["X.csv", "Y.csv", "area.csv"] {
        let file = folder.0.join(name);
        let text = fs::read_to_string(&file).unwrap();
        let fewer: Vec<&str> = text.lines().skip(1).collect();
        fs::write(file, fewer.join("\n")).unwrap();
    }
    fails("a grid of 24 x 14, but 23 x 14 in X.csv and Y.csv");
}

#[test]
fn a_dataset_is_found_by_name_and_law() {
    assert_eq!(dataset("full_data").name, "full_data");
    let ludwik = Dataset::find_ludwik("fe_ludwik_exact").unwrap();
    assert_eq!(ludwik.truth.y0, 174.0);
    for error in [
        Dataset::find("fe_ludwik_exact").err().unwrap(),
        Dataset::find("image_clean").err().unwrap(),
        Dataset::find_ludwik("full_data").err().unwrap(),
    ] {
        let error = error.to_string();
        assert!(error.contains("datasets.toml: no dataset"), "{error}");
    }
}
