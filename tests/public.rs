//! Checks on the public dataset, for everybody:
//!
//! ```sh
//! python3 scripts/dataset/download.py
//! cargo test --release --test public
//! ```
//!
//! With exact strain, the program must find the parameters which made the data. With noisy
//! data, it must give the numbers which we published: that checks the program and says
//! nothing about how good they are. Without the dataset the checks are skipped;
//! `VFM_REQUIRE_DATA=1` makes that an error.

mod common;

use std::process::Command;

const DATASET: &str = "vfm_dataset_1.0";
// The dataset can be downloaded in parts, so each check names the one it needs.
const VON_MISES: &str = "vfm_dataset_1.0/von_mises";
const YLD2000: &str = "vfm_dataset_1.0/yld2000";
const CHECKS: [(&str, &[&str]); 4] = [
    ("exact_strain_gives_the_true_flow_curve", &[VON_MISES]),
    (
        "noisy_von_mises_gives_the_published_flow_curves",
        &[VON_MISES],
    ),
    (
        "three_noisy_yld2000_tests_give_the_published_material",
        &[YLD2000],
    ),
    ("displacements_give_the_same_material_as_f", &[YLD2000]),
];

fn available(check: usize) -> bool {
    let (name, needed) = CHECKS[check];
    common::data::available(name, needed)
}

fn output(folder: &str, options: &str) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_vfm"))
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .arg(format!("data/{DATASET}/{folder}"))
        .args("--hardening ludwik --repeats 1".split(' '))
        .args(options.split(' '))
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{folder} {options}: {stderr}");
    String::from_utf8(out.stdout).unwrap()
}

/// Y0, K and n from the first start.
fn ludwik(folder: &str, fields: &str) -> [f64; 3] {
    let text = output(folder, &format!("--fields {fields}"));
    let start = "300, 1000, 0.6";
    let row = text.lines().find(|l| l.starts_with(start)).unwrap();
    assert!(!row.contains("NOT CONVERGED"), "{row}");
    let values = row[start.len()..].split_whitespace();
    let mut values = values.filter(|w| !w.ends_with('%'));
    [(); 3].map(|()| values.next().unwrap().parse().unwrap())
}

/// Largest difference of two flow curves in %, for plastic strains of 0.001 to 0.18.
fn difference(a: [f64; 3], b: [f64; 3]) -> f64 {
    let stress = |[y0, k, n]: [f64; 3], p: f64| y0 + k * p.powf(n);
    (1..=180)
        .map(|i| f64::from(i) * 1e-3)
        .map(|p| 100.0 * (stress(a, p) / stress(b, p) - 1.0).abs())
        .fold(0.0, f64::max)
}

#[test]
fn exact_strain_gives_the_true_flow_curve() {
    if !available(0) {
        return;
    }
    // 0.06 and 0.10% when this was written, from the size of the load steps.
    for fields in ["uniform", "total"] {
        let found = ludwik("von_mises/exact", fields);
        let error = difference(found, [174.0, 504.0, 0.51]);
        assert!(error < 0.2, "{fields}: {found:?}, {error:.3}%");
    }
}

#[test]
fn noisy_von_mises_gives_the_published_flow_curves() {
    if !available(1) {
        return;
    }
    for (fields, published) in [
        ("uniform", [173.711, 500.541, 0.51101]),
        ("total", [174.019, 502.464, 0.51198]),
    ] {
        let found = ludwik("von_mises/noisy", fields);
        let change = difference(found, published);
        assert!(change < 0.01, "{fields}: {found:?}, {change:.4}%");
    }
}

/// Of the three tests together: yield stress at a plastic strain of 0.002 and r at 0, 45
/// and 90 degrees to the rolling direction, and the equibiaxial yield stress.
fn assert_published_material(text: &str) {
    let row = |name: &str| -> Vec<f64> {
        let mut rows = text.lines().filter(|l| l.split(' ').next() == Some(name));
        let values = rows.next().unwrap().split_whitespace().skip(1);
        values.map(|v| v.parse().unwrap()).collect()
    };
    for (name, stress, r) in [
        ("0", 195.83, 1.840),
        ("45", 203.53, 1.374),
        ("90", 197.73, 2.036),
    ] {
        let found = row(name);
        assert!((found[1] - stress).abs() < 0.03, "{name}: {found:?}");
        assert!((found[2] - r).abs() < 0.003, "{name}: {found:?}");
    }
    let found = row("equibiaxial");
    assert!((found[1] - 221.43).abs() < 0.03, "equibiaxial: {found:?}");
}

/// The part after the list of the tests, which are named by an angle too.
fn result(text: &str) -> &str {
    &text[text
        .find("tension, by the angle")
        .expect("table of tension")..]
}

#[test]
fn three_noisy_yld2000_tests_give_the_published_material() {
    if !available(2) {
        return;
    }
    let text = output("yld2000", "--yield yld2000 --fields total");
    assert!(
        text.contains("6 of 6 starting points lead to the best minimum, 6 converged"),
        "{text}"
    );
    assert_published_material(result(&text));
}

#[test]
fn displacements_give_the_same_material_as_f() {
    if !available(3) {
        return;
    }
    let text = output(
        "yld2000",
        "--yield yld2000 --fields total --from displacements \
         --start 300,1000,0.6,1,1,1,1,1,1,1",
    );
    assert_published_material(result(&text));
}

#[test]
fn count_of_skipped_checks() {
    common::data::report_skipped(&CHECKS);
}
