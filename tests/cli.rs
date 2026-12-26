//! The command line on small folders of raw and prepared data. The public dataset is in
//! `tests/public.rs`.

mod common;

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use common::{Specimen, TempFolder};
use openvfm::constitutive::hardening::LinearHardening;
use openvfm::constitutive::hill_plasticity::{HillPlasticity, YieldStresses};
use openvfm::constitutive::yld2000::{Yld2000, Yld2000Plasticity};
use openvfm::fast::{Elasticity, LinearHardeningParams};
use openvfm::reference::cost_func::compute_residuals;
use openvfm::strain::bending::Bending;
use openvfm::strain::load_steps::select;
use openvfm::{Coords, Force, GradientSeries, TimeSeries};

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
    /// With linear hardening.
    fn new(name: &str) -> Self {
        let stresses = [100.0, 200.0, 260.0, 280.0, 300.0, 320.0];
        Self::with(name, &stresses, |stress| f64::max(stress - Y0, 0.0) / H)
    }

    /// `plastic` is the plastic strain at a stress.
    fn with(name: &str, stresses: &[f64], plastic: impl Fn(f64) -> f64) -> Self {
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
        for (t, &stress) in stresses.iter().enumerate() {
            let plastic = plastic(stress);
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

    /// Bend the sheet about x from the second load step on, which adds to `Uy` of the
    /// measured face, and write `Uz/`.
    fn bend(&self, curvature: f64) {
        fs::create_dir_all(self.0.join("Uz")).unwrap();
        let read = |name: &str| fs::read_to_string(self.0.join(name)).unwrap();
        let (y, steps) = (
            read("Y.csv"),
            fs::read_dir(self.0.join("Uy")).unwrap().count(),
        );
        for t in 0..steps {
            let k = if t > 0 { curvature } else { 0.0 };
            let name = format!("Uy/{t}.csv");
            let (mut along, mut out) = (String::new(), String::new());
            for (ys, us) in y.lines().zip(read(&name).lines()) {
                let cells = ys.split(',').zip(us.split(','));
                let pairs = cells.map(|(y, u)| Some((y.parse().ok()?, u.parse().ok()?)));
                let bent: Vec<_> = pairs
                    .map(|p: Option<(f64, f64)>| {
                        p.map_or((String::new(), String::new()), |(y, u)| {
                            let face = u - 0.5 * THICKNESS * k * y;
                            (face.to_string(), (0.5 * k * y * y).to_string())
                        })
                    })
                    .collect();
                let line = |i: usize| -> String {
                    let cells = bent.iter().map(|b| if i == 0 { &*b.0 } else { &*b.1 });
                    cells.collect::<Vec<_>>().join(",") + "\n"
                };
                along += &line(0);
                out += &line(1);
            }
            fs::write(self.0.join(name), along).unwrap();
            fs::write(self.0.join(format!("Uz/{t}.csv")), out).unwrap();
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
    Command::new(env!("CARGO_BIN_EXE_vfm"))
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
    for method in [
        &["--smoothing", "none"][..],
        &["--method", "linear"],
        &["--method", "quadratic"],
    ] {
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
fn the_quadratic_method_prints_both_widths() {
    let folder = Folder::new("quadratic");
    let mut args = vec![folder.path(), "--method", "quadratic"];
    args.extend(MATERIAL);
    let text = output(&args);
    let expected = "local quadratic fit, sigma 2.65, 3.97 at the outermost points";
    assert!(text.contains(expected), "{text}");
    args.extend(["--smoothing", "1.2"]);
    assert!(output(&args).contains("local quadratic fit, sigma 1.2, 1.80"));
    let (y0, h) = fit(&args);
    assert!((y0 - Y0).abs() < 0.01 && (h - H).abs() < 1.0, "{y0}, {h}");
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
fn bending_is_removed_unless_it_is_kept() {
    let folder = Folder::new("bent");
    let mut args = vec![folder.path()];
    args.extend(MATERIAL);
    // Without Uz/ the option changes nothing, and nothing is said.
    let numbers = |args: &[&str]| {
        let text = output(args);
        let fits = text.lines().filter(|l| l.starts_with("210, 1600"));
        let words = fits.flat_map(|l| l.split_whitespace().take(7));
        let words: Vec<String> = words.map(str::to_owned).collect();
        (words, text)
    };
    let (plain, text) = numbers(&args);
    assert!(!text.contains("bending"), "{text}");
    for choice in ["keep", "remove", "remove:4"] {
        args.extend(["--bending", choice]);
        assert_eq!(numbers(&args).0, plain, "{choice}");
        args.truncate(7);
    }

    folder.bend(1e-4);
    let text = output(&args);
    let found = format!(
        "bending removed, by a polynomial of order {} for W: at the surface up to 1",
        Bending::DEFAULT_ORDER
    );
    assert!(text.contains(&found), "{text}");
    for method in ["linear", "quadratic", "gaussian"] {
        args.extend(["--method", method]);
        if method == "gaussian" {
            args.extend(["--smoothing", "none"]);
        }
        let (y0, h) = fit(&args);
        assert!((y0 - Y0).abs() < 0.05, "{method}: Y0 {y0}");
        assert!((h - H).abs() < 2.0, "{method}: H {h}");
        args.truncate(7);
    }
    args.extend(["--bending", "keep"]);
    assert!(output(&args).contains("bending kept"));
    let (y0, _) = fit(&args);
    assert!((y0 - Y0).abs() > 1.0, "Y0 {y0}");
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
    fails(&["full_data", "--bending", "keep"], "is for displacements");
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
        (["--bending", "flat"], "unknown treatment of bending"),
        (["--bending", "remove:1"], "unknown treatment of bending"),
    ] {
        fails(&with(&args), expected);
    }
    fails(
        &with(&["--window", "off-centre", "--smoothing", "none"]),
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
    fails(
        &with(&["--method", "quadratic", "--window", "centred"]),
        "for --method gaussian",
    );
    fails(
        &with(&["--method", "cubic"]),
        "gaussian, linear or quadratic",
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
            &["--window", "off-centre"],
            "off-centre window of 12 points, sigma 2;",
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

/// The numbers of the row of the start `start`, without errors against truth, and the row.
fn row(text: &str, start: &str) -> (Vec<f64>, String) {
    let row = text.lines().find(|l| l.starts_with(start)).unwrap();
    let words = row[start.len()..].split_whitespace();
    let numbers = words
        .filter(|w| !w.ends_with('%'))
        .map_while(|w| w.parse().ok());
    (numbers.collect(), row.to_string())
}

#[test]
fn ludwik_and_swift_folders_give_the_parameters_which_made_them() {
    let ludwik = |s: f64| (f64::max(s - 174.0, 0.0) / 504.0).powf(1.0 / 0.51);
    let swift = |s: f64| f64::max((s / 530.0).powf(1.0 / 0.23) - 0.01, 0.0);
    let stresses: Vec<f64> = (1..=16).map(|i| 20.0 * f64::from(i)).collect();
    let cases = [
        (
            "ludwik",
            Folder::with("ludwik", &stresses, ludwik),
            [174.0, 504.0, 0.51],
            "Y0",
        ),
        (
            "swift",
            Folder::with("swift", &stresses, swift),
            [530.0, 0.01, 0.23],
            "K",
        ),
    ];
    for (law, folder, truth, first) in cases {
        let mut args = vec![folder.path(), "--smoothing", "none", "--hardening", law];
        args.extend(MATERIAL);
        let text = output(&args);
        let table = text
            .lines()
            .skip_while(|l| !l.starts_with("start ("))
            .skip(1);
        let rows: Vec<&str> = table.take_while(|l| !l.is_empty()).collect();
        assert_eq!(rows.len(), 3, "{text}");
        assert!(text.contains(&format!("start ({first}, ")), "{text}");
        for line in rows {
            assert!(
                !line.contains("NOT CONVERGED") && !line.contains("BOUND"),
                "{line}"
            );
            let numbers: Vec<f64> = line
                .split_whitespace()
                .filter_map(|w| w.trim_end_matches(',').parse().ok())
                .collect();
            for (found, truth) in numbers[3..6].iter().zip(truth) {
                assert!((found / truth - 1.0).abs() < 2e-3, "{line}");
            }
        }
    }
}

#[test]
fn starts_and_bounds_follow_the_law() {
    let folder = Folder::new("bounds");
    let with = |extra: &[&'static str]| {
        let mut args = vec![folder.path(), "--smoothing", "none"];
        args.extend(MATERIAL);
        args.extend(extra);
        args
    };
    // Linear hardening is Ludwik hardening with n = 1, a bound by default.
    let start = ["--hardening", "ludwik", "--start", "300,900,0.7"];
    let (found, line) = row(&output(&with(&start)), "300, 900, 0.7");
    assert!(
        (found[0] - Y0).abs() < 0.01 && (found[1] - H).abs() < 1.0,
        "{line}"
    );
    assert!((found[2] - 1.0).abs() < 1e-4, "{line}");

    let limited = [&start[..], &["--upper", "240,5000,0.9"]].concat();
    let (found, line) = row(&output(&with(&limited)), "300, 900, 0.7");
    assert!(
        found[0] == 240.0 && line.contains("ON A BOUND: Y0"),
        "{line}"
    );
    let limits = [
        "--start", "300,900", "--lower", "255,1", "--upper", "400,9000",
    ];
    let (found, line) = row(&output(&with(&limits)), "300, 900");
    assert!(
        found[0] == 255.0 && line.ends_with("ON A BOUND: Y0"),
        "{line}"
    );
    // Without them, linear hardening has no bounds, as before.
    assert!(!output(&with(&[])).contains("BOUND"));

    for (extra, expected) in [
        (
            &["--hardening", "norton"][..],
            "unknown hardening law 'norton'",
        ),
        (
            &["--hardening", "ludwik", "--start", "210,1600"],
            "start point Y0,K,n with",
        ),
        (
            &["--hardening", "ludwik", "--start", "210,500,1.5"],
            "0 < n <= 1",
        ),
        (
            &["--hardening", "swift", "--start", "500,0,0.2"],
            "start point K,e0,n with",
        ),
        (
            &["--start", "210,500,0.5"],
            "not a start point Y0,H with Y0 > 0 and H >= 0",
        ),
        (&["--start", "210,nan"], "not a start point Y0,H"),
        (
            &["--lower", "100,100"],
            "linear hardening needs --upper too",
        ),
        (
            &["--hardening", "ludwik", "--lower", "100"],
            "a bound --lower Y0,K,n",
        ),
        (
            &[
                "--hardening",
                "ludwik",
                "--lower",
                "300,1,0.1",
                "--upper",
                "200,9,1",
            ],
            "above --upper",
        ),
    ] {
        let out = run(&with(extra));
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success(), "{extra:?} succeeded");
        assert!(
            stderr.contains(expected) && !stderr.contains("panicked"),
            "{stderr}"
        );
    }
}

/// What `--write` leaves is a folder which gives the same fit, with residuals and stress
/// that belong to it.
#[test]
fn written_results_can_be_identified_again() {
    let folder = Folder::new("write");
    let written = folder.0.join("written");
    for (formulation, fields) in [
        ("large", "uniform"),
        ("small", "uniform"),
        ("large", "total"),
    ] {
        let options = ["--formulation", formulation, "--fields", fields];
        let mut args = vec![folder.path(), "--write", written.to_str().unwrap()];
        args.extend(MATERIAL);
        args.extend(options);
        let expected = fit(&args);
        let elasticity = ["--youngs-modulus", "200000", "--poisson-ratio", "0.3"];
        let mut again = vec![written.to_str().unwrap()];
        again.extend(elasticity);
        again.extend(options);
        assert_eq!(fit(&again), expected);
        assert!(output(&again).contains("prepared data"));

        let table = |name: &str| -> Vec<Vec<String>> {
            let text = fs::read_to_string(written.join(name)).unwrap();
            let cells = |line: &str| line.split(',').map(str::to_string).collect();
            text.lines().skip(1).map(cells).collect()
        };
        let fits = table("fits.csv");
        let number = |text: &str| text.parse::<f64>().unwrap();
        assert!((number(&fits[0][2]) - expected.0).abs() < 1e-4);
        assert_eq!(fits[0][6], "true");
        let name = if fields == "total" {
            "work_sensitivity.csv"
        } else {
            "work_uniform.csv"
        };
        let work = table(name);
        let ssr: f64 = (work.iter())
            .map(|row| (number(&row[2]) - number(&row[3])).powi(2))
            .sum();
        // The internal work was written as residual plus external work.
        assert!(
            (ssr - number(&fits[0][4])).abs() < 1e-9 * (1.0 + ssr),
            "{ssr}"
        );
        let external = table("work_uniform.csv")
            .iter()
            .map(|r| number(&r[3]))
            .collect::<Vec<_>>();
        let force = fs::read_to_string(folder.0.join("FGlob.csv")).unwrap();
        for (work, force) in external.iter().zip(force.lines()) {
            assert!((work - number(force)).abs() < 1e-9 * work);
        }
        let stress = fs::read_to_string(written.join("stress/c22/5.csv")).unwrap();
        let middle = stress.lines().nth(7).unwrap().split(',').nth(5).unwrap();
        // With small strain the force belongs to a section which has not shrunk.
        let true_stress = if formulation == "large" { 320.0 } else { 308.9 };
        assert!((number(middle) - true_stress).abs() < 0.1, "{middle}");
        fs::remove_dir_all(&written).unwrap();
    }

    let mut args = vec![written.to_str().unwrap()];
    args.extend(MATERIAL);
    fs::create_dir_all(written.join("strain")).unwrap();
    let error = String::from_utf8(run(&args).stderr).unwrap();
    assert!(
        error.contains("--thickness is for displacements"),
        "{error}"
    );
}

/// What the generated folder is, as its `dataset.toml`.
const DESCRIPTION: &str = r#"
description = "homogeneous tension"
youngs_modulus = 200000
poisson_ratio = 0.3
thickness = 2
truth = { hardening = "linear", y0 = 250, h = 2000 }
"#;

#[test]
fn a_folder_with_dataset_toml_needs_no_options_and_options_win() {
    let folder = Folder::new("described");
    let file = folder.0.join("dataset.toml");
    fs::write(&file, DESCRIPTION).unwrap();
    let plain = [folder.path(), "--smoothing", "none"];
    let text = output(&plain);
    assert!(text.contains(": homogeneous tension\n"), "{text}");
    assert!(text.contains("E = 200000, nu = 0.3"), "{text}");
    assert!(text.contains("thickness 2 mm") && text.contains("trim: none"));
    assert!(text.contains("truth: Y0 = 250, H = 2000 MPa") && text.contains("error"));
    let (y0, h) = fit(&plain);
    assert!((y0 - Y0).abs() < 0.01 && (h - H).abs() < 1.0, "{y0}, {h}");

    // The truth is shown, but a fit with another law is not compared with it.
    let mut args = plain.to_vec();
    args.extend(["--hardening", "ludwik"]);
    let text = output(&args);
    assert!(text.contains("truth: Y0 = 250, H = 2000 MPa"), "{text}");
    let note = "made with linear hardening, and the fit is with Ludwik";
    assert!(text.contains(note), "{text}");
    let header = text.lines().find(|l| l.starts_with("start (")).unwrap();
    assert!(!header.contains("error"), "{header}");

    // Every value of the file, replaced.
    let mut args = plain.to_vec();
    args.extend(["--youngs-modulus", "210000", "--poisson-ratio", "0.25"]);
    args.extend(["--thickness", "4"]);
    let text = output(&args);
    assert!(text.contains("E = 210000, nu = 0.25"), "{text}");
    assert!(text.contains("thickness 4 mm"), "{text}");
    // A thicker sheet for the same force: less stress.
    let mut args = plain.to_vec();
    args.extend(["--thickness", "2.1"]);
    let (y0, _) = fit(&args);
    assert!((y0 - Y0 * 2.0 / 2.1).abs() < 1.0, "{y0}");

    fs::write(&file, format!("{DESCRIPTION}trim = \"1:15,0:9\"\n")).unwrap();
    assert!(output(&plain).contains("trim: rows 1..15, columns 0..9"));
    let mut args = plain.to_vec();
    args.extend(["--trim", "none"]);
    assert!(output(&args).contains("trim: none"));

    // A wrong file is an error even if the options would do.
    fs::write(&file, DESCRIPTION.replace("linear", "cubic")).unwrap();
    let mut args = vec![folder.path()];
    args.extend(MATERIAL);
    let out = run(&args);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success() && !stderr.contains("panicked"));
    assert!(
        stderr.contains("dataset.toml: [truth] key 'hardening' is 'cubic'"),
        "{stderr}"
    );
}

#[test]
fn a_folder_of_prepared_strain_can_have_dataset_toml() {
    let folder = Folder::new("described_strain");
    let written = folder.0.join("written");
    let mut args = vec![folder.path(), "--smoothing", "none"];
    args.extend(["--write", written.to_str().unwrap()]);
    args.extend(MATERIAL);
    let expected = fit(&args);
    let entry = DESCRIPTION.replace("thickness = 2\n", "");
    fs::write(written.join("dataset.toml"), entry).unwrap();
    let prepared = [written.to_str().unwrap()];
    assert_eq!(fit(&prepared), expected);
    let text = output(&prepared);
    assert!(text.contains(": homogeneous tension\n"), "{text}");
    assert!(text.contains("truth: Y0 = 250"), "{text}");
    let mut args = prepared.to_vec();
    args.extend(["--youngs-modulus", "210000"]);
    assert!(output(&args).contains("E = 210000, nu = 0.3"));

    // Without strain/, both formulations come from F/.
    let small = [prepared[0], "--formulation", "small"];
    let small_from_strain = fit(&small);
    fs::remove_dir_all(written.join("strain")).unwrap();
    assert_eq!(fit(&prepared), expected);
    assert_eq!(fit(&small), small_from_strain);
}

/// `from` over `to`, one folder of grids.
fn copy_grids(from: &Path, to: &Path) {
    fs::create_dir_all(to).unwrap();
    for entry in fs::read_dir(from).unwrap() {
        let file = entry.unwrap().path();
        if file.is_dir() {
            copy_grids(&file, &to.join(file.file_name().unwrap()));
        } else {
            fs::copy(&file, to.join(file.file_name().unwrap())).unwrap();
        }
    }
}

#[test]
fn a_complete_folder_is_identified_from_what_is_asked_for() {
    // Displacements with H = 2000, F/ with about twice and strain/ with four times that.
    let folder = Folder::new("complete");
    let stresses = [100.0, 200.0, 260.0, 280.0, 300.0, 320.0];
    for (name, hardening, part) in [("stiffer", 2.0 * H, "F"), ("stiffest", 4.0 * H, "strain")] {
        let other = Folder::with(&format!("complete_{name}"), &stresses, |stress| {
            f64::max(stress - Y0, 0.0) / hardening
        });
        let written = other.0.join("written");
        let mut args = vec![other.path(), "--smoothing", "none"];
        args.extend(["--write", written.to_str().unwrap()]);
        args.extend(MATERIAL);
        output(&args);
        copy_grids(&written.join(part), &folder.0.join(part));
        fs::copy(written.join("area.csv"), folder.0.join("area.csv")).unwrap();
    }
    let file = folder.0.join("dataset.toml");
    let entry = DESCRIPTION.replace("truth", "# truth");
    fs::write(&file, &entry).unwrap();
    let run_from = |from: &[&str]| output(&[&[folder.path()], from].concat());
    let h = |from: &[&str]| fit(&[&[folder.path()], from].concat()).1;

    // Without a word, the displacements.
    let displacements = ["--smoothing", "none"];
    assert!(run_from(&displacements).contains("large deformation, from displacements"));
    let from_u = h(&displacements);
    assert!((from_u - H).abs() < 1.0, "{from_u}");
    assert!(run_from(&["--from", "F"]).contains("large deformation, from F"));
    let from_f = h(&["--from", "F"]);
    assert!(from_f > 1.5 * from_u, "{from_f}");
    let text = run_from(&["--from", "strain"]);
    assert!(text.contains("small strain, from strain"), "{text}");
    assert!(h(&["--from", "strain"]) > 1.5 * from_f);
    // Small strain from F is ln V, whatever strain/ holds.
    let small = h(&["--from", "f", "--formulation", "small"]);
    assert!(small < 1.5 * from_f, "{small}");

    // The key of the file, which the option beats.
    fs::write(&file, format!("{entry}data = \"F\"\n")).unwrap();
    assert_eq!(h(&[]), from_f);
    assert_eq!(
        h(&["--from", "displacements", "--smoothing", "none"]),
        from_u
    );
    // A trim cuts F too.
    fs::write(&file, format!("{entry}trim = \"1:15,0:9\"\n")).unwrap();
    let text = run_from(&["--from", "F"]);
    assert!(
        text.contains("trim of F: rows 1..15, columns 0..9"),
        "{text}"
    );

    let fails = |args: &[&str], expected: &str| {
        let out = run(&[&[folder.path()], args].concat());
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success(), "{args:?}");
        assert!(stderr.contains(expected), "{stderr}");
    };
    fails(&["--from", "F", "--thickness", "2"], "is for displacements");
    fails(
        &["--from", "strain", "--formulation", "large"],
        "use --from F",
    );
    fs::write(&file, &entry).unwrap();
    for (from, missing) in [("F", "F"), ("strain", "strain"), ("displacements", "Uy")] {
        fs::rename(folder.0.join(missing), folder.0.join("away")).unwrap();
        fails(&["--from", from], &format!("no {missing}/"));
        fails(&["--from", from], folder.path());
        fs::rename(folder.0.join("away"), folder.0.join(missing)).unwrap();
    }
}

#[test]
fn help_lists_the_datasets_of_the_file() {
    let text = output(&["--help"]);
    let known = openvfm::io::datasets::Datasets::of_repository().unwrap();
    let first = &known.prepared[0].name;
    assert!(
        text.contains(&format!("Datasets (default {first}):")),
        "{text}"
    );
    let names = known.prepared.iter().map(|d| &d.name);
    for name in names.chain(known.displacements.iter().map(|d| &d.name)) {
        assert!(text.contains(&format!("\n  {name} ")), "{name}: {text}");
    }
}

/// The part of the output which `--check-steps` adds, as lines.
fn check_section(text: &str) -> Vec<&str> {
    let lines = text.lines().skip_while(|l| !l.starts_with("load steps:"));
    lines.collect()
}

/// Steps, parameters and change in % of the row `half` of a linear fit.
fn half_row(text: &str, half: &str) -> (usize, [f64; 2], f64) {
    let section = check_section(text);
    let row = section.iter().find(|l| l.starts_with(half));
    let row = row.unwrap_or_else(|| panic!("no row {half}: {text}"));
    let words: Vec<&str> = row.split_whitespace().collect();
    let number = |w: &str| w.trim_end_matches('%').parse::<f64>().unwrap();
    let params = [number(words[2]), number(words[3])];
    (words[1].parse().unwrap(), params, number(words[4]))
}

/// Load steps of [`thinned_specimen`] before its force falls.
const LOADING: usize = 48;

/// The made-up notched specimen of [`common`] with its non-proportional strain path, at
/// the steps `kept` of the first [`LOADING`] of the 80 which made its force. The force
/// balances the uniform field at E and these Y0 and H.
fn thinned_specimen(kept: &[usize], large: bool) -> TempFolder {
    let elasticity = Elasticity {
        youngs_modulus: E,
        poisson_ratio: NU,
    };
    let truth = LinearHardeningParams { y0: Y0, h: H };
    let fine = Specimen::new(1, 80);
    let force = fine.force(elasticity, truth, large);
    let Coords { x, y, area } = &fine.coords;
    let thinned = Specimen {
        coords: Coords::from_arrays(x.clone(), y.clone(), area.clone()),
        deformation: GradientSeries {
            time_steps: select(&fine.deformation.time_steps, kept).unwrap(),
            shape: fine.deformation.shape,
        },
        strain: TimeSeries {
            time_steps: select(&fine.strain.time_steps, kept).unwrap(),
            shape: fine.strain.shape,
        },
    };
    // The tests run at the same time, each with its own folders.
    let name = std::thread::current().name().unwrap_or("").to_string();
    let folder = TempFolder::new(&format!("cli_{name}_{large}_{}_{}", kept.len(), kept[0]));
    let force = Force::from_vec(select(&force.values, kept).unwrap());
    thinned.write(&folder.0, &force, large, None);
    folder
}

fn prepared_output(folder: &TempFolder, extra: &[&str]) -> String {
    let mut args = vec![folder.0.to_str().unwrap()];
    args.extend([
        "--youngs-modulus",
        "200000",
        "--poisson-ratio",
        "0.3",
        "--start",
        "210,1600",
    ]);
    args.extend(extra);
    output(&args)
}

#[test]
fn check_steps_moves_little_with_fine_steps_and_more_with_coarse_ones() {
    let largest = |kept: &[usize], counts: [usize; 2]| {
        let folder = thinned_specimen(kept, true);
        let text = prepared_output(&folder, &["--check-steps"]);
        assert!(text.contains("plastic strain 0.001 to 0."), "{text}");
        let guidance = "guidance: with a change above 0.35% in stress, or fewer than 10 steps";
        assert!(text.contains(guidance), "{text}");
        let halves = ["even", "odd"].map(|half| half_row(&text, half));
        assert_eq!(halves.map(|h| h.0), counts, "{text}");
        halves[0].2.max(halves[1].2)
    };
    // All the loading, and every sixth step of it.
    let every_step: Vec<usize> = (0..LOADING).collect();
    let sixth: Vec<usize> = (0..8).map(|i| 6 * i + 5).collect();
    let fine = largest(&every_step, [24, 25]);
    let coarse = largest(&sixth, [4, 5]);
    assert!(fine < 0.35 && coarse > 2.0 * fine, "{coarse} {fine}");
}

#[test]
fn check_steps_fits_the_halves_it_says_in_both_formulations() {
    let fourth: Vec<usize> = (0..12).map(|i| 4 * i + 3).collect();
    // `even` counts back from the last step, `odd` takes the others and the last.
    let even: Vec<usize> = (0..6).map(|i| fourth[2 * i + 1]).collect();
    let mut odd: Vec<usize> = (0..6).map(|i| fourth[2 * i]).collect();
    odd.push(fourth[11]);
    // The force balances the uniform field only, so the sensitivity-based fields see a
    // material which is not there, and with large deformation a half does not converge.
    let cases: [(bool, &[&str]); 2] = [(true, &["uniform"]), (false, &["uniform", "total"])];
    for (large, fields) in cases {
        let whole = thinned_specimen(&fourth, large);
        let halves = [&even, &odd].map(|steps| thinned_specimen(steps, large));
        for &fields in fields {
            let extra = ["--fields", fields];
            let text = prepared_output(&whole, &[&extra[..], &["--check-steps"]].concat());
            for (name, folder) in ["even", "odd"].into_iter().zip(&halves) {
                let (_, params, _) = half_row(&text, name);
                let (alone, row) = row(&prepared_output(folder, &extra), "210, 1600");
                assert!(!row.contains("NOT CONVERGED"), "{row}");
                // From another start, so not to the last digit.
                assert!(
                    (params[0] - alone[0]).abs() < 0.01 && (params[1] - alone[1]).abs() < 0.5,
                    "{large}, {fields}, {name}: {params:?} {row}"
                );
            }
        }
    }
}

#[test]
fn check_steps_takes_displacements_and_adds_to_the_output_without_it() {
    let folder = Folder::new("check_steps");
    // Without the timings, which differ from run to run.
    let untimed = |text: &str| -> Vec<String> {
        let timed = [
            "load  ",
            "F and areas",
            "prepare",
            "virtual mesh",
            "fits, ",
            "total  ",
        ];
        let line = |l: &str| {
            if l.starts_with("210, 1600") {
                let words: Vec<&str> = l.split_whitespace().collect();
                words[..words.len() - 2].join(" ")
            } else if timed.iter().any(|t| l.starts_with(t)) {
                String::new()
            } else {
                l.to_string()
            }
        };
        text.lines().map(line).collect()
    };
    for fields in ["uniform", "total", "incremental"] {
        let mut args = vec![folder.path(), "--start", "210,1600", "--fields", fields];
        args.extend(MATERIAL);
        let plain = untimed(&output(&args));
        args.push("--check-steps");
        let text = output(&args);
        let checked = untimed(&text);
        assert_eq!(checked[..plain.len()], plain[..], "{text}");
        assert!(!plain.iter().any(|l| l.contains("load steps:")));
        assert_eq!(checked[plain.len()], "");
        assert!(
            checked[plain.len() + 1].starts_with("load steps:"),
            "{text}"
        );
        assert_eq!(half_row(&text, "even").0, 3);
        assert_eq!(half_row(&text, "odd").0, 4);
        let incremental = fields == "incremental";
        assert_eq!(
            text.contains("NOTE: not valid for incremental"),
            incremental
        );
        assert_eq!(text.contains("guidance:"), !incremental);
    }
}

#[test]
fn check_steps_says_when_there_are_too_few_to_halve() {
    let plastic = |stress: f64| f64::max(stress - Y0, 0.0) / H;
    let cases = [
        (
            &[260.0, 300.0][..],
            "linear",
            "2 are too few to halve; --check-steps needs at least 3",
        ),
        (
            &[200.0, 260.0, 280.0, 300.0],
            "ludwik",
            "4 are too few to halve; --check-steps needs at least 5",
        ),
    ];
    for (stresses, law, expected) in cases {
        let folder = Folder::with(&format!("few_{law}"), stresses, plastic);
        let mut args = vec![folder.path(), "--smoothing", "none", "--hardening", law];
        args.extend(MATERIAL);
        args.push("--check-steps");
        let out = run(&args);
        let text = String::from_utf8_lossy(&out.stdout);
        assert!(out.status.success(), "{out:?}");
        assert!(text.contains(expected), "{text}");
    }
}

/// Yield stress and r of the row of the table which starts with `first`.
fn behaviour(text: &str, first: &str) -> Vec<f64> {
    let table = text.lines().skip_while(|l| !l.starts_with("tension, by"));
    let row = table.skip(2).find(|l| l.starts_with(first)).unwrap();
    let words = row.split_whitespace().skip(1);
    words.map(|w| w.parse().unwrap()).collect()
}

/// A folder of the made-up specimen at three angles, small strain, with forces of the
/// scalar reference: the fit gives back its yield stresses and r-values.
fn fit_gives_back(
    criterion: &str,
    stress: impl Fn(&TimeSeries, f64) -> TimeSeries,
    expected: impl Fn(f64) -> [f64; 2],
) {
    let folder = TempFolder::new(&format!("cli_{criterion}"));
    let specimen = Specimen::new(1, 30);
    let zero = Force::new(specimen.ntime());
    let field = [specimen.uniform_field()];
    fs::write(
        folder.0.join("dataset.toml"),
        "youngs_modulus = 200000\npoisson_ratio = 0.3\n",
    )
    .unwrap();
    fs::create_dir_all(folder.0.join("notes")).unwrap();
    for angle in [0.0, 45.0, 90.0] {
        let stress = stress(&specimen.increments(false), angle);
        let work = compute_residuals(&stress, &field, &specimen.coords.area, &zero);
        let test = folder.0.join(format!("angle_{angle}"));
        specimen.write(&test, &Force::from_vec(work), false, None);
        let entry = format!("material_angle = {angle}\n");
        fs::write(test.join("dataset.toml"), entry).unwrap();
    }
    let text = output(&[folder.0.to_str().unwrap(), "--yield", criterion]);
    assert!(text.contains("skipped, no data: notes"), "{text}");
    assert!(text.contains("3 mechanical tests, fitted together"));
    for angle in [0.0, 45.0, 90.0] {
        let found = behaviour(&text, &format!("{angle} "));
        let [stress, r] = expected(angle);
        assert!(
            (found[0] / stress - 1.0).abs() < 2e-3 && (found[2] - r).abs() < 0.02,
            "{angle}: {stress}, {r}: {text}"
        );
    }
}

fn hardening() -> Box<LinearHardening> {
    Box::new(LinearHardening {
        yield_stress_0: 180.0,
        hardening_modulus: 1500.0,
    })
}

#[test]
fn hill48_is_fitted_to_a_folder_of_folders() {
    let others = YieldStresses {
        s22: 160.0,
        s33: 210.0,
        s12: 95.0,
    };
    let model = |angle| HillPlasticity::new(E, NU, hardening(), others, angle).unwrap();
    let criterion = model(0.0).coefficients();
    fit_gives_back(
        "hill48",
        |increments, angle| model(angle).calc_stress_from_increments(increments).0,
        |angle| {
            [
                180.0 * criterion.yield_stress_ratio(angle),
                criterion.lankford(angle),
            ]
        },
    );
}

#[test]
fn yld2000_is_fitted_to_a_folder_of_folders() {
    let alphas = [1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010];
    let criterion = Yld2000::new(alphas, 6.0).unwrap().normalised();
    fit_gives_back(
        "yld2000",
        |increments, angle| {
            let model = Yld2000Plasticity::new(E, NU, hardening(), criterion, angle).unwrap();
            model.calc_stress_from_increments(increments).0
        },
        |angle| {
            [
                180.0 * criterion.yield_stress_ratio(angle),
                criterion.lankford(angle),
            ]
        },
    );
}

#[test]
fn an_anisotropic_material_needs_the_angle_of_the_rolling_direction() {
    let folder = Folder::new("no_angle");
    let mut args = vec![folder.path(), "--yield", "hill48"];
    args.extend(MATERIAL);
    let out = run(&args);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && stderr.contains("material_angle"),
        "{stderr}"
    );
    args.extend(["--material-angle", "60", "--start", "210,1600,200,200,120"]);
    let text = output(&args);
    assert!(
        text.contains("pulled at 30 degrees to the rolling"),
        "{text}"
    );
    assert!(text.contains("NOTE: one mechanical test with the uniform"));
}
