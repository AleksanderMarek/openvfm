//! The command line on named datasets.

use std::process::{Command, Output};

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

/// Values of `examples/dic_study.rs` and `tests/displacement.rs`, in
/// `docs/agents/records/displacements-from-images.md`,
/// with the E and method they were made with.
fn assert_gives(args: &[&str], y0: f64, h: f64) {
    const OLD_E: [&str; 2] = ["--youngs-modulus", "205000"];
    const GAUSSIAN: [&str; 2] = ["--method", "gaussian"];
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

pub fn matchid_displacements() {
    let args = ["full_data_displacement", "--window", "off-centre"];
    assert_gives(&args, 210.53, 1527.7);
}

pub fn clean_images() {
    assert_gives(&["image_clean", "--window", "off-centre"], 210.68, 1522.0);
    assert_gives(&["image_clean"], 210.73, 1518.4);
    assert_gives(&["image_clean", "--trim", "none"], 214.21, 1416.6);
    let linear = "image_clean --method linear --smoothing 2.7 --modes auto --youngs-modulus 200500";
    let linear: Vec<&str> = linear.split(' ').collect();
    assert_gives(&linear, 209.47, 1585.2);
    let mut small = vec!["image_clean", "--formulation", "small"];
    assert_gives(&small, 210.80, 1274.3);
    small.extend(["--fields", "incremental"]);
    assert_gives(&small, 207.72, 1384.9);
}

pub fn noisy_images() {
    assert_gives(&["image_noise1pc"], 211.38, 1512.8);
}

/// The "New defaults" table of `docs/agents/records/smoothing-and-local-fits.md`.
fn assert_defaults_give(name: &str, y0: f64, h: f64) {
    let found = fit(&[name]);
    assert!(
        (found.0 - y0).abs() < 0.05 && (found.1 - h).abs() < 0.5,
        "{name}: {found:?}"
    );
}

/// Fifty load steps, so that all modes differs from the automatic choice.
pub fn new_defaults_with_clean_images() {
    let text = output(&["image_clean", "--start", "210,1600"]);
    for expected in [
        "E = 200500, nu = 0.3",
        "local linear fit, sigma 2.65",
        "modes in time kept: 50 of 50",
        "suggested --smoothing",
    ] {
        assert!(text.contains(expected), "{expected}: {text}");
    }
    assert_defaults_give("image_clean", 209.55, 1584.0);
}

pub fn new_defaults_with_full_data() {
    assert_defaults_give("full_data", 211.30, 1491.6);
}

/// The truth of a named dataset is shown, but not compared with if the fit has another law.
fn assert_truth_of_another_law(name: &str, law: &str, expected: &str) {
    let text = output(&[name, "--hardening", law]);
    assert!(
        text.contains("\ntruth: ") && text.contains(expected),
        "{text}"
    );
    let header = text.lines().find(|l| l.starts_with("start (")).unwrap();
    assert!(!header.contains("error"), "{header}");
}

pub fn truth_of_exact_linear_with_ludwik() {
    let expected = "made with linear hardening, and the fit is with Ludwik";
    assert_truth_of_another_law("exact_linear", "ludwik", expected);
}

pub fn truth_of_fe_ludwik_with_swift() {
    let expected = "made with Ludwik hardening, and the fit is with Swift";
    assert_truth_of_another_law("fe_ludwik", "swift", expected);
}

pub fn truth_of_fe_ludwik_exact() {
    let expected = "made with Ludwik hardening, and the fit is with linear";
    assert_truth_of_another_law("fe_ludwik_exact", "linear", expected);

    let text = output(&["fe_ludwik_exact", "--hardening", "ludwik"]);
    assert!(
        text.contains("truth: Y0 = 174, K = 504, n = 0.51 MPa"),
        "{text}"
    );
    assert!(!text.contains("NOTE"), "{text}");
    let line = text
        .lines()
        .find(|l| l.starts_with("300, 1000, 0.6"))
        .unwrap();
    let numbers: Vec<f64> = line
        .split_whitespace()
        .skip(3)
        .filter(|w| !w.ends_with('%'))
        .map_while(|w| w.parse().ok())
        .collect();
    assert!(
        (numbers[0] - 174.245).abs() < 0.01 && (numbers[1] - 515.62).abs() < 0.1,
        "{line}"
    );
    assert!(line.contains("+0.14%"), "{line}");
}
