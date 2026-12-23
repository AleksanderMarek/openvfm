//! The command line on raw displacements.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const E: f64 = 200_000.0;
const NU: f64 = 0.3;
const Y0: f64 = 250.0;
const H: f64 = 2000.0;
const THICKNESS: f64 = 2.0;

const MATERIAL: [&str; 6] = [
    "--youngs-modulus",
    "200000",
    "--poisson-ratio",
    "0.3",
    "--thickness",
    "2",
];

/// A folder in the raw layout: homogeneous uniaxial tension in large deformation,
/// with `Y` pointing down the rows and a column outside the specimen.
struct Folder(PathBuf);

impl Folder {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("vfm_cli_{}_{name}", std::process::id()));
        for sub in ["Ux", "Uy"] {
            fs::create_dir_all(dir.join(sub)).unwrap();
        }
        let (ny, nx, pitch) = (15, 9, 0.5);
        let grid = |file: PathBuf, value: &dyn Fn(f64, f64) -> f64| {
            let lines: String = (0..ny)
                .map(|row| {
                    let y = (ny - 1 - row) as f64 * pitch;
                    let cells: Vec<String> = (0..nx)
                        .map(|col| value(col as f64 * pitch, y).to_string())
                        .collect();
                    format!(",{}\n", cells.join(","))
                })
                .collect();
            fs::write(file, lines).unwrap();
        };
        grid(dir.join("X.csv"), &|x, _| x);
        grid(dir.join("Y.csv"), &|_, y| y);

        let mut force = String::new();
        for (t, stress) in [100.0, 200.0, 260.0, 280.0, 300.0, 320.0]
            .into_iter()
            .enumerate()
        {
            let plastic = f64::max(stress - Y0, 0.0) / H;
            let across = (-NU * stress / E - 0.5 * plastic).exp();
            let along = (stress / E + plastic).exp();
            grid(dir.join(format!("Ux/{t}.csv")), &|x, _| (across - 1.0) * x);
            grid(dir.join(format!("Uy/{t}.csv")), &|_, y| (along - 1.0) * y);
            let volume = ((1.0 - 2.0 * NU) / E * stress).exp();
            let section = nx as f64 * pitch * THICKNESS;
            force += &format!("{}\n", volume * stress / along * section);
        }
        fs::write(dir.join("FGlob.csv"), force).unwrap();
        Self(dir)
    }

    /// Leave only one point of the first row, which then has no neighbour along it.
    fn make_ragged(&self) {
        let mut files = vec![self.0.join("X.csv"), self.0.join("Y.csv")];
        for sub in ["Ux", "Uy"] {
            let entries = fs::read_dir(self.0.join(sub)).unwrap();
            files.extend(entries.map(|e| e.unwrap().path()));
        }
        for file in files {
            let text = fs::read_to_string(&file).unwrap();
            let (first, rest) = text.split_once('\n').unwrap();
            let cells = first.split(',').enumerate();
            let cells: Vec<&str> = cells.map(|(i, v)| if i == 4 { v } else { "" }).collect();
            fs::write(&file, format!("{}\n{rest}", cells.join(","))).unwrap();
        }
    }

    fn path(&self) -> &str {
        self.0.to_str().unwrap()
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_vfm_rust"))
        .args(args)
        .args(["--repeats", "1", "--threads", "2"])
        .output()
        .unwrap()
}

fn output(args: &[&str]) -> String {
    let out = run(args);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{args:?}: {stderr}");
    String::from_utf8(out.stdout).unwrap()
}

/// `(Y0, H)` of the row from the start `210, 1600`.
fn fit(args: &[&str]) -> (f64, f64) {
    let mut args = args.to_vec();
    args.extend(["--start", "210,1600"]);
    let text = output(&args);
    let row = text.lines().find(|l| l.starts_with("210, 1600")).unwrap();
    assert!(!row.contains("NOT CONVERGED"), "{row}");
    let numbers: Vec<f64> = row
        .split_whitespace()
        .skip(2)
        .filter(|w| !w.ends_with('%'))
        .map(|w| w.parse().unwrap())
        .collect();
    (numbers[0], numbers[1])
}

#[test]
fn a_folder_gives_the_parameters_which_made_it() {
    let folder = Folder::new("recovery");
    let mut args = vec![folder.path(), "--smoothing", "none"];
    args.extend(MATERIAL);
    let (y0, h) = fit(&args);
    assert!((y0 - Y0).abs() < 0.01, "Y0 {y0}");
    assert!((h - H).abs() < 1.0, "H {h}");

    args.push("--scalar");
    let text = output(&args);
    assert!(text.contains("scalar reference"));
    assert!(text.contains("F and areas"));
    // Without known parameters there is nothing to compare with.
    assert!(!text.contains("truth") && !text.contains("error"));
}

#[test]
fn both_methods_drop_points_of_a_ragged_outline() {
    let folder = Folder::new("ragged");
    folder.make_ragged();
    for method in [&["--smoothing", "none"][..], &["--method", "linear"]] {
        let mut args = vec![folder.path()];
        args.extend(MATERIAL);
        args.extend(method);
        // Area and height leave out the same row, so the work balance still holds.
        let (y0, h) = fit(&args);
        assert!((y0 - Y0).abs() < 0.01, "Y0 {y0}");
        assert!((h - H).abs() < 1.0, "H {h}");
        let text = output(&args);
        assert!(text.contains("dropped 1 point without"), "{text}");
        assert!(text.contains("(0, 4)") && text.contains("ROI height 7.00 mm"));
    }
}

#[test]
fn the_linear_method_reports_modes_and_subtracts_unloaded_images() {
    let folder = Folder::new("linear");
    let mut args = vec![folder.path(), "--method", "linear", "--smoothing", "1.5"];
    args.extend(MATERIAL);
    let text = output(&args);
    assert!(text.contains("local linear fit, sigma 1.5"));
    // Six load steps are too few to tell noise from deformation.
    assert!(text.contains("modes in time kept: 6 of 6") && text.contains("not known"));
    args.extend(["--modes", "2"]);
    let (y0, h) = fit(&args);
    assert!((y0 - Y0).abs() < 0.01 && (h - H).abs() < 1.0, "{y0}, {h}");
    assert!(output(&args).contains("modes in time kept: 2 of 6"));

    // The displacements of the loaded steps as if taken before loading.
    args.extend(["--unloaded", folder.path()]);
    let text = output(&args);
    assert!(text.contains("subtracted"));
    let row = |text: &str| -> String {
        let row = text.lines().find(|l| l.starts_with("210, 1600"));
        row.unwrap().split_whitespace().nth(2).unwrap().to_string()
    };
    assert_ne!(row(&text), format!("{Y0:.4}"));
}

#[test]
fn bad_input_is_an_error_without_a_panic() {
    let folder = Folder::new("bad");
    let fails = |args: &[&str], expected: &str| {
        let out = run(args);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success(), "{args:?} succeeded");
        assert!(
            stderr.contains(expected) && !stderr.contains("panicked"),
            "{args:?}: {stderr}"
        );
    };
    let with = |extra: &[&'static str]| {
        let mut args = vec![folder.path()];
        args.extend(MATERIAL);
        args.extend(extra);
        args
    };

    fails(&["no_such_folder"], "unknown dataset or folder");
    fails(&[folder.path()], "a folder needs --youngs-modulus");
    fails(
        &[
            folder.path(),
            "--youngs-modulus",
            "2e5",
            "--poisson-ratio",
            "0.3",
        ],
        "a folder needs --thickness",
    );
    fails(&["full_data", "--smoothing", "1"], "is for displacements");
    for (args, expected) in [
        (["--smoothing", "0"], "smoothing must be"),
        (["--window", "square"], "unknown window"),
        (["--trim", "3:2,0:4"], "is not none or a trim"),
        (["--trim", "0:99,0:4"], "trim ranges"),
        (["--thickness", "-1"], "thickness must be positive"),
        (["--poisson-ratio", "0.5"], "Poisson's ratio"),
        (["--method", "cubic"], "unknown method"),
        (["--modes", "0"], "modes must be"),
        (["--unloading", "yes"], "unknown treatment of unloading"),
        (["--modes", "7"], "number of modes"),
        (["--modes", "auto"], "at least 20 load steps"),
        (["--unloaded", "no_such_folder"], "no_such_folder"),
    ] {
        fails(&with(&args), expected);
    }
    fails(
        &with(&["--window", "matlab", "--smoothing", "none"]),
        "needs smoothing",
    );
    fails(
        &with(&["--method", "linear", "--window", "centred"]),
        "for --method gaussian",
    );
    fails(
        &with(&["--method", "linear", "--smoothing", "none"]),
        "needs a --smoothing width",
    );
    fails(&["full_data", "--method", "linear"], "is for displacements");

    let file = |name: &str| folder.0.join(name);
    let break_file = |name: &str, content: &str, expected: &str| {
        let kept = fs::read(file(name)).unwrap();
        fs::write(file(name), content).unwrap();
        fails(&with(&[]), expected);
        fs::write(file(name), kept).unwrap();
    };
    break_file("FGlob.csv", "1\n2\n", "number of steps");
    break_file("Uy/2.csv", "1,2\n", "differ in shape");
    break_file("Uy/2.csv", "a,b\n", "not numeric");
    fs::remove_file(file("Uy/2.csv")).unwrap();
    fails(&with(&[]), "same, non-zero number of steps");
    fs::remove_file(file("FGlob.csv")).unwrap();
    fs::write(file("Uy/2.csv"), "1\n").unwrap();
    fails(&with(&[]), "differ in shape");
    fs::remove_file(file("X.csv")).unwrap();
    fails(&with(&[]), "X.csv");
}

/// The folder loads without noise, so no option has anything to do.
#[test]
fn every_treatment_of_unloading_is_accepted_and_counts() {
    let folder = Folder::new("unloading");
    let mut args = vec![folder.path(), "--smoothing", "none"];
    args.extend(MATERIAL);
    let expected = fit(&args);
    assert!(output(&args).contains("elastic right after a plastic step: 0 point-steps"));
    for option in ["none", "hold", "extrapolate", "hold-until-yield"] {
        let mut args = args.clone();
        args.extend(["--unloading", option]);
        assert_eq!(fit(&args), expected);
    }
}

/// Values of `examples/dic_study.rs` and `tests/displacement.rs`, in
/// `docs/perf-log.md`, with the E and method they were made with. Without the data
/// there is nothing to check.
#[test]
fn named_displacements_give_the_documented_parameters() {
    const OLD_E: [&str; 2] = ["--youngs-modulus", "205000"];
    const GAUSSIAN: [&str; 2] = ["--method", "gaussian"];
    let cases: [(&[&str], f64, f64); 8] = [
        (
            &["full_data_displacement", "--window", "matlab"],
            210.53,
            1527.7,
        ),
        (&["image_clean", "--window", "matlab"], 210.68, 1522.0),
        (&["image_clean"], 210.73, 1518.4),
        (&["image_noise1pc"], 211.38, 1512.8),
        (&["image_clean", "--trim", "none"], 214.21, 1416.6),
        (
            &[
                "image_clean",
                "--method",
                "linear",
                "--smoothing",
                "2.7",
                "--modes",
                "auto",
                "--youngs-modulus",
                "200500",
            ],
            209.47,
            1585.2,
        ),
        (&["image_clean", "--formulation", "small"], 210.80, 1274.3),
        (
            &[
                "image_clean",
                "--formulation",
                "small",
                "--fields",
                "incremental",
            ],
            207.72,
            1384.9,
        ),
    ];
    for (args, y0, h) in cases {
        if !has_data(args[0]) {
            continue;
        }
        let mut args = args.to_vec();
        // `--window` implies the Gaussian already.
        if !args.contains(&"--method") && !args.contains(&"--window") {
            args.extend(GAUSSIAN);
        }
        if !args.contains(&"--youngs-modulus") {
            args.extend(OLD_E);
        }
        let found = fit(&args);
        assert!(
            (found.0 - y0).abs() < 0.05 && (found.1 - h).abs() < 0.5,
            "{args:?}: {found:?}"
        );
    }
}

fn has_data(name: &str) -> bool {
    let data = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("data")
        .join(name);
    if !data.is_dir() {
        eprintln!("skipped: no data/{name}");
    }
    data.is_dir()
}

#[test]
fn the_default_method_is_the_linear_fit_with_all_modes() {
    let folder = Folder::new("defaults");
    let printed = |extra: &[&str]| {
        let mut args = vec![folder.path()];
        args.extend(MATERIAL);
        args.extend(extra);
        output(&args)
    };
    let text = printed(&[]);
    assert!(text.contains("local linear fit, sigma 2.65"), "{text}");
    assert!(text.contains("modes in time kept: 6 of 6"), "{text}");

    // The options of the Gaussian alone choose it, without modes in time.
    for (extra, expected) in [
        (
            &["--method", "gaussian"][..],
            "centred window of 13 points, sigma 2;",
        ),
        (
            &["--window", "centred"],
            "centred window of 13 points, sigma 2;",
        ),
        (
            &["--window", "matlab"],
            "MATLAB window of 12 points, sigma 2;",
        ),
        (&["--smoothing", "none"], "smoothing: none;"),
    ] {
        let text = printed(extra);
        assert!(text.contains(expected), "{extra:?}: {text}");
        assert!(!text.contains("modes in time"), "{extra:?}: {text}");
    }
    // A width alone does not.
    let text = printed(&["--smoothing", "3"]);
    assert!(text.contains("local linear fit, sigma 3"), "{text}");
}

/// The "New defaults" table of `docs/perf-log.md`. Fifty load steps, so that all
/// modes differs from the automatic choice.
#[test]
fn image_data_use_the_new_defaults() {
    if has_data("image_clean") {
        let text = output(&["image_clean", "--start", "210,1600"]);
        for expected in [
            "E = 200500, nu = 0.3",
            "local linear fit, sigma 2.65",
            "modes in time kept: 50 of 50",
            "suggested --smoothing",
        ] {
            assert!(text.contains(expected), "{expected}: {text}");
        }
    }
    for (name, y0, h) in [
        ("image_clean", 209.55, 1584.0),
        ("full_data", 211.30, 1491.6),
    ] {
        if !has_data(name) {
            continue;
        }
        let found = fit(&[name]);
        assert!(
            (found.0 - y0).abs() < 0.05 && (found.1 - h).abs() < 0.5,
            "{name}: {found:?}"
        );
    }
}
