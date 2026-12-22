//! Sensitivity-based virtual fields on the exact FE dataset.

use std::collections::HashMap;
use std::path::Path;
use std::sync::OnceLock;

use vfm_rust::datasets::{Dataset, Measurements};
use vfm_rust::fast::{
    Elasticity, FastError, FastVonMises, Fit, LinearHardeningParams, LmOptions, Problem,
    SensitivityFields, SensitivityKind, SensitivityOptions, UpdateRule,
};
use vfm_rust::{Force, VirtualGradient};

const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: 205_000.0,
    poisson_ratio: 0.3,
};
const TRUTH: LinearHardeningParams = LinearHardeningParams {
    y0: 210.0,
    h: 1600.0,
};
const KINDS: [(SensitivityKind, &str); 2] = [
    (SensitivityKind::Total, "total"),
    (SensitivityKind::Incremental, "incremental"),
];
const RULES: [UpdateRule; 2] = [UpdateRule::EveryIteration, UpdateRule::SELECTIVE];

fn data() -> &'static Measurements {
    static DATA: OnceLock<Measurements> = OnceLock::new();
    DATA.get_or_init(|| Dataset::find("exact_linear").unwrap().load().unwrap())
}

fn problem_with(fields: &[VirtualGradient], force: &Force) -> Problem {
    let d = data();
    Problem::small_strain(ELASTICITY, &d.strain, fields, &d.coords.area, force).unwrap()
}

fn options(kind: SensitivityKind) -> SensitivityOptions {
    SensitivityOptions {
        kind,
        ..Default::default()
    }
}

fn setup(kind: SensitivityKind) -> (Problem, SensitivityFields) {
    let problem = problem_with(&[data().uniform_gradient()], &data().force);
    let fields = SensitivityFields::new(&problem, &data().coords, options(kind)).unwrap();
    (problem, fields)
}

fn close(actual: f64, expected: f64, tolerance: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{what}: {actual} instead of {expected}"
    );
}

fn largest(values: &[f64]) -> f64 {
    values.iter().fold(0.0, |max, v| v.abs().max(max))
}

/// Rows of the fixture by everything before the numbers.
fn reference() -> HashMap<String, Vec<f64>> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/sbvf_exact_linear.csv");
    let text = std::fs::read_to_string(path).unwrap();
    text.lines()
        .map(|line| {
            let keys = match line.split(',').next() {
                Some("nodal") => 4,
                Some("singular") => 1,
                _ => 3,
            };
            let cells: Vec<&str> = line.split(',').collect();
            let values = cells[keys..].iter().map(|v| v.parse().unwrap()).collect();
            (cells[..keys].join(","), values)
        })
        .collect()
}

#[test]
fn fields_match_the_python_version() {
    let reference = reference();
    let model = FastVonMises::new(ELASTICITY, TRUTH).unwrap();
    for (kind, name) in KINDS {
        let (mut problem, mut fields) = setup(kind);
        assert_eq!(fields.mesh().rank() as f64, reference["singular"][3]);
        problem
            .update_sensitivity_fields(&mut fields, TRUTH)
            .unwrap();
        let internal = model
            .internal_work(problem.strain(), problem.fields())
            .unwrap();
        for (i, scale) in fields.scales().into_iter().enumerate() {
            for step in [3, 12, 49] {
                let expected = &reference[&format!("nodal,{name},{i},{step}")];
                let actual = fields.displacements(i, step);
                assert_eq!(actual.len(), expected.len());
                for (a, e) in actual.iter().zip(expected) {
                    close(*a, *e, 2e-6 * largest(expected), "nodal displacement");
                }
            }
            let work = &reference[&format!("work,{name},{i}")];
            let edge = &reference[&format!("edge,{name},{i}")];
            close(scale / work[0], 1.0, 1e-6, "scale");
            for t in 0..50 {
                let (expected, u) = (work[1 + t], fields.displacements(i, t));
                close(
                    internal[2 * t + i] / scale,
                    expected,
                    1e-6 * largest(&work[1..]),
                    "internal work",
                );
                let displacement = fields.mesh().edge_displacement(u);
                close(displacement, edge[t], 1e-6 * largest(edge), "edge");
            }
        }
    }
}

#[test]
fn packed_fields_equal_the_grid_fields() {
    let (mut problem, mut fields) = setup(SensitivityKind::Incremental);
    let params = LinearHardeningParams {
        y0: 190.0,
        h: 2000.0,
    };
    problem
        .update_sensitivity_fields(&mut fields, params)
        .unwrap();
    let grids = fields.to_gradients(&data().coords);
    let plain = problem_with(&grids, &data().force);
    let (a, b) = (
        problem.evaluate(TRUTH).unwrap(),
        plain.evaluate(TRUTH).unwrap(),
    );
    // Residuals are small differences of works of order 1 once scaled.
    for (n, scale) in fields.scales().into_iter().cycle().take(100).enumerate() {
        close(a.residuals[n], scale * b.residuals[n], 1e-7, "residual");
        for (a, b) in a.jacobian[n].iter().zip(b.jacobian[n]) {
            close(*a, scale * b, 1e-9, "derivative");
        }
    }
}

#[test]
fn jacobian_holds_for_frozen_fields() {
    let (mut problem, mut fields) = setup(SensitivityKind::Total);
    problem
        .update_sensitivity_fields(&mut fields, TRUTH)
        .unwrap();
    let at = |y0, h| problem.evaluate(LinearHardeningParams { y0, h }).unwrap();
    let exact = at(205.0, 1700.0).jacobian;
    let steps = [
        (0, 1e-3, at(205.001, 1700.0), at(204.999, 1700.0)),
        (1, 0.1, at(205.0, 1700.1), at(205.0, 1699.9)),
    ];
    for (p, size, up, down) in steps {
        let scale = exact.iter().fold(0.0, |m: f64, j| m.max(j[p].abs()));
        for (n, j) in exact.iter().enumerate() {
            let numeric = (up.residuals[n] - down.residuals[n]) / (2.0 * size);
            close(j[p], numeric, 1e-4 * scale, "derivative");
        }
    }
}

fn identify(kind: SensitivityKind, force: &Force, start: (f64, f64), rule: UpdateRule) -> Fit {
    let mut problem = problem_with(&[data().uniform_gradient()], force);
    let mut fields = SensitivityFields::new(&problem, &data().coords, options(kind)).unwrap();
    let start = LinearHardeningParams {
        y0: start.0,
        h: start.1,
    };
    problem
        .identify_with_sensitivity(&mut fields, start, &LmOptions::default(), rule)
        .unwrap()
}

#[test]
fn every_start_and_rule_gives_the_same_parameters() {
    for (kind, name) in KINDS {
        let mut found = Vec::new();
        for rule in RULES {
            for start in [(210.0, 1600.0), (120.0, 500.0), (350.0, 4000.0)] {
                let fit = identify(kind, &data().force, start, rule);
                assert!(
                    fit.converged && fit.field_updates > 0,
                    "{name} {start:?} {fit:?}"
                );
                close(fit.params.y0, TRUTH.y0, 0.1, name);
                close(fit.params.h, TRUTH.h, 8.0, name);
                found.push(fit.params);
            }
        }
        for p in &found {
            close(p.y0, found[0].y0, 1e-4, name);
            close(p.h, found[0].h, 1e-2, name);
        }
    }
}

#[test]
fn unusable_settings_are_errors() {
    let (mut problem, mut fields) = setup(SensitivityKind::Total);
    let new = |change: fn(&mut SensitivityOptions)| {
        let mut options = SensitivityOptions::default();
        change(&mut options);
        SensitivityFields::new(&problem, &data().coords, options).err()
    };
    let invalid = |e| matches!(e, Some(FastError::InvalidOption(_)));
    assert!(invalid(new(|o| o.perturbation = 0.0)));
    assert!(invalid(new(|o| o.perturbation = 1.0)));
    assert!(invalid(new(|o| o.scaling_fraction = f64::NAN)));
    assert!(matches!(
        new(|o| o.elements = [0, 10]),
        Some(FastError::Mesh(_))
    ));
    let no_hardening = LinearHardeningParams { y0: 210.0, h: 0.0 };
    let error = problem.update_sensitivity_fields(&mut fields, no_hardening);
    assert!(invalid(error.err()));
    // Everything elastic: no sensitivity, and no claim of convergence.
    let start = LinearHardeningParams { y0: 1e5, h: 10.0 };
    let fit = problem
        .identify_with_sensitivity(
            &mut fields,
            start,
            &LmOptions::default(),
            UpdateRule::EveryIteration,
        )
        .unwrap();
    assert!(!fit.converged);
}
