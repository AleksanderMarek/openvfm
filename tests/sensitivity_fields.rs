//! Sensitivity-based virtual fields: small strain on the exact FE dataset, and large
//! deformation on the image dataset.

use std::collections::HashMap;
use std::path::Path;
use std::sync::OnceLock;

use vfm_rust::datasets::{Dataset, Measurements};
use vfm_rust::fast::{
    Elasticity, FastError, FastVonMises, Fit, LinearHardeningParams, LmOptions, Problem,
    SensitivityFields, SensitivityKind, SensitivityOptions, UpdateRule,
};
use vfm_rust::vfs::{Target, VirtualMesh};
use vfm_rust::{Coords, Force, Gradient2D, GradientSeries, VirtualGradient};

type Matrix = nalgebra::Matrix2<f64>;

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

/// A dataset; large deformation if it has a deformation gradient.
struct Case {
    fixture: &'static str,
    data: Measurements,
    deformation: Option<GradientSeries>,
}

fn small() -> &'static Case {
    static CASE: OnceLock<Case> = OnceLock::new();
    CASE.get_or_init(|| Case {
        fixture: "sbvf_exact_linear.csv",
        data: Dataset::find("exact_linear").unwrap().load().unwrap(),
        deformation: None,
    })
}

fn large() -> &'static Case {
    static CASE: OnceLock<Case> = OnceLock::new();
    CASE.get_or_init(|| {
        let dataset = Dataset::find("full_data").unwrap();
        let data = dataset.load().unwrap();
        Case {
            fixture: "sbvf_full_data_large.csv",
            deformation: Some(dataset.load_deformation(&data).unwrap()),
            data,
        }
    })
}

impl Case {
    fn problem_with(&self, fields: &[VirtualGradient], force: &Force) -> Problem {
        let Measurements { strain, coords, .. } = &self.data;
        match &self.deformation {
            None => Problem::small_strain(ELASTICITY, strain, fields, &coords.area, force),
            Some(f) => Problem::large_deformation(ELASTICITY, f, fields, &coords.area, force),
        }
        .unwrap()
    }

    fn setup(&self, kind: SensitivityKind) -> (Problem, SensitivityFields) {
        let problem = self.problem_with(&[self.data.uniform_gradient()], &self.data.force);
        let fields = SensitivityFields::new(&problem, &self.data.coords, options(kind)).unwrap();
        (problem, fields)
    }

    /// Rows of the fixture by everything before the numbers.
    fn reference(&self) -> HashMap<String, Vec<f64>> {
        let folder = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
        let text = std::fs::read_to_string(folder.join(self.fixture)).unwrap();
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
}

fn options(kind: SensitivityKind) -> SensitivityOptions {
    SensitivityOptions {
        kind,
        ..Default::default()
    }
}

fn params(y0: f64, h: f64) -> LinearHardeningParams {
    LinearHardeningParams { y0, h }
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

#[test]
fn fields_match_the_python_version() {
    compare_with_python(small(), 2e-6);
    // The outer columns of this grid are empty, and the two versions extrapolate their
    // coordinates differently: the outer node lines are 8e-6 of an element apart.
    compare_with_python(large(), 1e-5);
}

fn compare_with_python(case: &Case, nodal: f64) {
    let reference = case.reference();
    let model = FastVonMises::new(ELASTICITY, TRUTH)
        .unwrap()
        .with_volume_change(case.deformation.is_some());
    for (kind, name) in KINDS {
        let (mut problem, mut fields) = case.setup(kind);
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
                    close(*a, *e, nodal * largest(expected), "nodal displacement");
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
    compare_with_grids(small());
    compare_with_grids(large());
}

fn compare_with_grids(case: &Case) {
    let (mut problem, mut fields) = case.setup(SensitivityKind::Incremental);
    problem
        .update_sensitivity_fields(&mut fields, params(190.0, 2000.0))
        .unwrap();
    let grids = fields.to_gradients(&case.data.coords);
    let plain = case.problem_with(&grids, &case.data.force);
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
    check_jacobian(small());
    check_jacobian(large());
}

fn check_jacobian(case: &Case) {
    let (mut problem, mut fields) = case.setup(SensitivityKind::Total);
    problem
        .update_sensitivity_fields(&mut fields, TRUTH)
        .unwrap();
    let at = |y0, h| problem.evaluate(params(y0, h)).unwrap();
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

fn identify(case: &Case, kind: SensitivityKind, start: (f64, f64), rule: UpdateRule) -> Fit {
    let (mut problem, mut fields) = case.setup(kind);
    let start = params(start.0, start.1);
    problem
        .identify_with_sensitivity(&mut fields, start, &LmOptions::default(), rule)
        .unwrap()
}

/// Parameters which every start and rule must give for one kind of field.
fn found_by_all(case: &Case, kind: SensitivityKind) -> LinearHardeningParams {
    let starts = [
        (210.0, 1600.0),
        (120.0, 500.0),
        (350.0, 4000.0),
        (150.0, 3000.0),
    ];
    let mut found: Option<LinearHardeningParams> = None;
    for rule in RULES {
        for start in starts {
            let fit = identify(case, kind, start, rule);
            assert!(
                fit.converged && fit.field_updates > 0,
                "{kind:?} {start:?} {fit:?}"
            );
            let first = *found.get_or_insert(fit.params);
            close(fit.params.y0, first.y0, 1e-3, "Y0");
            close(fit.params.h, first.h, 2e-2, "H");
        }
    }
    found.unwrap()
}

#[test]
fn every_start_and_rule_gives_the_same_parameters() {
    for (kind, name) in KINDS {
        let found = found_by_all(small(), kind);
        close(found.y0, TRUTH.y0, 0.1, name);
        close(found.h, TRUTH.h, 8.0, name);
    }
}

#[test]
fn large_deformation_gives_the_expected_parameters() {
    // From an independent Python identification. The 2020 MATLAB reports have
    // 209.90, 1547.32 and 208.49, 1605.34.
    for ((kind, name), (y0, h)) in KINDS
        .into_iter()
        .zip([(209.888, 1547.76), (208.453, 1607.11)])
    {
        let found = found_by_all(large(), kind);
        close(found.y0, y0, 0.01, name);
        close(found.h, h, 0.1, name);
    }
}

fn rotation(angle: f64) -> Matrix {
    let (s, c) = angle.sin_cos();
    Matrix::new(c, -s, s, c)
}

/// `Q(t) M` at every point.
fn turned(series: &GradientSeries, angle: impl Fn(usize) -> f64) -> GradientSeries {
    let turn = |(t, m): (usize, &Gradient2D)| {
        let q = rotation(angle(t));
        Gradient2D {
            c11: &m.c11 * q.m11 + &m.c21 * q.m12,
            c12: &m.c12 * q.m11 + &m.c22 * q.m12,
            c21: &m.c11 * q.m21 + &m.c21 * q.m22,
            c22: &m.c12 * q.m21 + &m.c22 * q.m22,
        }
    };
    GradientSeries {
        time_steps: series.time_steps.iter().enumerate().map(turn).collect(),
        shape: series.shape,
    }
}

#[test]
fn turning_deformation_and_fields_together_leaves_the_work_unchanged() {
    let case = large();
    let Measurements { coords, force, .. } = &case.data;
    let f = case.deformation.as_ref().unwrap();
    let new = |f: &GradientSeries, fields: &[VirtualGradient]| {
        Problem::large_deformation(ELASTICITY, f, fields, &coords.area, force).unwrap()
    };
    let (mut problem, mut fields) = case.setup(SensitivityKind::Total);
    problem
        .update_sensitivity_fields(&mut fields, TRUTH)
        .unwrap();
    let grids = fields.to_gradients(coords);
    let work = |p: &Problem| {
        let model = FastVonMises::new(ELASTICITY, TRUTH)
            .unwrap()
            .with_volume_change(true);
        model.internal_work(p.strain(), p.fields()).unwrap()
    };
    let expected = work(&new(f, &grids));

    // Up to 98 degrees, a different angle at each load step.
    let angle = |t: usize| 2.0 * (t as f64).to_radians();
    let turned_grids = grids.clone().map(|field| VirtualGradient {
        gradient: turned(&field.gradient, angle),
        displacement: field.displacement,
    });
    let turned_work = work(&new(&turned(f, angle), &turned_grids));
    // It matters: the same fields without the turn do other work.
    let wrong = work(&new(&turned(f, angle), &grids));
    let size = largest(&expected);
    for ((a, e), step) in turned_work.iter().zip(&expected).zip(0..) {
        close(*a, *e, 1e-6 * size, &format!("work {step}"));
    }
    assert!((wrong[98] - expected[98]).abs() > 0.1 * size);

    // Half a turn keeps the boundary conditions, so the whole chain must follow it:
    // stress and sensitivity change sign, and the fields with them.
    let mut opposite = new(
        &turned(f, |_| std::f64::consts::PI),
        &[case.data.uniform_gradient()],
    );
    let mut turned_fields =
        SensitivityFields::new(&opposite, coords, options(SensitivityKind::Total)).unwrap();
    opposite
        .update_sensitivity_fields(&mut turned_fields, TRUTH)
        .unwrap();
    for field in 0..2 {
        let (a, b) = (
            turned_fields.displacements(field, 49),
            fields.displacements(field, 49),
        );
        for (a, e) in a.iter().zip(b) {
            close(-a, *e, 1e-6 * largest(b), "nodal displacement");
        }
        close(
            turned_fields.scales()[field] / fields.scales()[field],
            1.0,
            1e-6,
            "scale",
        );
    }
}

/// A full plate under uniaxial Cauchy stress along its turning, stretched y fibres,
/// far into plasticity. Hence P e1 = 0: the sides are free, and P12 is not zero.
#[test]
fn equilibrated_uniform_stress_balances_with_any_mesh_field() {
    const STEPS: usize = 6;
    let (ny, nx, pitch) = (30, 24, 0.1);
    let mut coords = Coords::new(ny, nx);
    let points: Vec<usize> = (0..ny * nx).collect();
    for (i, j) in (0..ny).flat_map(|i| (0..nx).map(move |j| (i, j))) {
        coords.set_point(i, j, pitch * j as f64, -pitch * i as f64);
    }
    coords.area.fill(pitch * pitch);
    let Elasticity {
        youngs_modulus: e,
        poisson_ratio: nu,
    } = ELASTICITY;
    let mut force = Vec::new();
    let mut time_steps = Vec::new();
    for t in 1..=STEPS {
        let p = 0.05 * t as f64;
        let stress = TRUTH.y0 + TRUTH.h * p;
        let (axial, lateral) = (stress / e + p, -nu * stress / e - 0.5 * p);
        let (l1, l2) = (lateral.exp(), axial.exp());
        let r = rotation(0.2 * t as f64);
        let f = r * Matrix::new(l1, 0.0, 0.0, l2);
        let volume = ((1.0 - 2.0 * nu) / e * stress).exp();
        // P = J stress n n^T F^-T, with n = R e2 and F^-1 n = e2 / l2.
        let p22 = volume * stress * r.m22 / l2;
        assert!(r.m12.abs() > 0.1);
        force.push(p22 * nx as f64 * pitch);
        time_steps.push(Gradient2D::uniform(ny, nx, [f.m11, f.m12, f.m21, f.m22]));
    }
    let force = Force::from_vec(force);
    let f = GradientSeries {
        time_steps,
        shape: (ny, nx),
    };

    // Any displacements which satisfy the boundary conditions, new at each step.
    let mesh = VirtualMesh::new(&coords, &points, [4, 5], Target::Gradient).unwrap();
    let mut displacement = Vec::new();
    let steps = (0..STEPS).map(|t| {
        let mut u: Vec<f64> = (0..mesh.ndofs())
            .map(|i| (1.7 * i as f64 + t as f64).sin())
            .collect();
        for column in 0..=4 {
            let (first, last) = (2 * mesh.node(column, 0), 2 * mesh.node(column, 5));
            (u[first], u[first + 1]) = (0.0, 0.8);
            (u[last], u[last + 1]) = (0.0, 0.0);
        }
        displacement.push(mesh.edge_displacement(&u));
        let mut step = Gradient2D::zeros(ny, nx);
        for (i, j) in (0..ny).flat_map(|i| (0..nx).map(move |j| (i, j))) {
            let (x, y) = coords.at_point(i, j);
            let at = mesh.locate(x, y);
            let c = mesh.gradient(&u, at.element);
            let local = [at.r, at.s, at.r, at.s];
            step.set_point(i, j, std::array::from_fn(|k| c[k][0] + c[k][1] * local[k]));
        }
        step
    });
    let gradient = GradientSeries {
        time_steps: steps.collect(),
        shape: (ny, nx),
    };
    let field = VirtualGradient {
        gradient,
        displacement,
    };
    let external: Vec<f64> = (force.values.iter())
        .zip(&field.displacement)
        .map(|(f, u)| f * u)
        .collect();
    let mut problem =
        Problem::large_deformation(ELASTICITY, &f, &[field], &coords.area, &force).unwrap();
    for r in problem.evaluate(TRUTH).unwrap().residuals {
        close(r, 0.0, 1e-6 * largest(&external), "imbalance");
    }

    // The same for the generated fields. Residuals are scaled to order 1.
    for (kind, name) in KINDS {
        let options = SensitivityOptions {
            elements: [4, 5],
            ..options(kind)
        };
        let mut fields = SensitivityFields::new(&problem, &coords, options).unwrap();
        problem
            .update_sensitivity_fields(&mut fields, TRUTH)
            .unwrap();
        let edge = fields.mesh().edge_displacement(fields.displacements(0, 3));
        assert!((edge * fields.scales()[0] * force.values[3]).abs() > 1e-3);
        for r in problem.evaluate(TRUTH).unwrap().residuals {
            close(r, 0.0, 1e-6, name);
        }
    }
}

/// The projections differ in shear even then, so the fields of the large-deformation
/// problem are used for both.
#[test]
fn work_tends_to_that_of_small_strain_near_the_undeformed_state() {
    let case = large();
    let Measurements {
        strain,
        coords,
        force,
        ..
    } = &case.data;
    let uniform = [case.data.uniform_gradient()];
    let zero = Force::from_vec(vec![0.0; force.len()]);
    let difference = |scale: f64| {
        let mut f = case.deformation.clone().unwrap();
        let mut strain = strain.clone();
        for (f, e) in f.time_steps.iter_mut().zip(&mut strain.time_steps) {
            f.c11.mapv_inplace(|v| 1.0 + scale * (v - 1.0));
            f.c22.mapv_inplace(|v| 1.0 + scale * (v - 1.0));
            f.c12 *= scale;
            f.c21 *= scale;
            e.c11 = &f.c11 - 1.0;
            e.c22 = &f.c22 - 1.0;
            e.c12 = 0.5 * (&f.c12 + &f.c21);
        }
        // Yield stress falls with the strain, so that plasticity remains.
        let p = params(210.0 * scale, 1600.0);
        let mut large =
            Problem::large_deformation(ELASTICITY, &f, &uniform, &coords.area, &zero).unwrap();
        let mut fields =
            SensitivityFields::new(&large, coords, options(SensitivityKind::Incremental)).unwrap();
        large.update_sensitivity_fields(&mut fields, p).unwrap();
        let grids = fields.to_gradients(coords);
        let small =
            Problem::small_strain(ELASTICITY, &strain, &grids, &coords.area, &zero).unwrap();
        let (large, small) = (large.evaluate(p).unwrap(), small.evaluate(p).unwrap());
        let scales = fields.scales().into_iter().cycle();
        let pairs = large.residuals.iter().zip(&small.residuals).zip(scales);
        let squares = pairs.map(|((a, b), scale)| (a - scale * b).powi(2));
        (squares.sum::<f64>() / large.ssr()).sqrt()
    };
    let errors = [1.0, 1e-1, 1e-2].map(difference);
    println!("relative differences {errors:?}");
    for pair in errors.windows(2) {
        assert!((0.05..0.2).contains(&(pair[1] / pair[0])), "{errors:?}");
    }
}

#[test]
fn unusable_settings_are_errors() {
    let (mut problem, mut fields) = small().setup(SensitivityKind::Total);
    let new = |change: fn(&mut SensitivityOptions)| {
        let mut options = SensitivityOptions::default();
        change(&mut options);
        SensitivityFields::new(&problem, &small().data.coords, options).err()
    };
    let invalid = |e| matches!(e, Some(FastError::InvalidOption(_)));
    assert!(invalid(new(|o| o.perturbation = 0.0)));
    assert!(invalid(new(|o| o.perturbation = 1.0)));
    assert!(invalid(new(|o| o.scaling_fraction = f64::NAN)));
    assert!(matches!(
        new(|o| o.elements = [0, 10]),
        Some(FastError::Mesh(_))
    ));
    let error = problem.update_sensitivity_fields(&mut fields, params(210.0, 0.0));
    assert!(invalid(error.err()));
    // Everything elastic: no sensitivity, and no claim of convergence.
    let start = params(1e5, 10.0);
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
