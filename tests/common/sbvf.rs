//! Sensitivity-based fields against `tests/sbvf_reference.py` and
//! `tests/hill_sbvf_reference.py`, which describe the rows of the fixtures.

use std::collections::HashMap;

use vfm_rust::Coords;
use vfm_rust::fast::{
    Elasticity, FastModel, Parameters, Problem, SensitivityFields, SensitivityKind,
    SensitivityOptions,
};

use super::Specimen;

/// Numbers of a fixture by what stands before them in the row.
pub struct Reference(HashMap<String, Vec<f64>>);

/// Largest errors, as fractions of the largest value of a row.
#[derive(Clone, Copy, Debug, Default)]
pub struct Errors {
    pub nodal: f64,
    pub scale: f64,
    pub work: f64,
    pub edge: f64,
}

fn largest(values: &[f64]) -> f64 {
    values.iter().fold(0.0, |max, v| v.abs().max(max))
}

impl Reference {
    pub fn parse(text: &str) -> Self {
        let row = |line: &str| {
            let cells: Vec<&str> = line.split(',').collect();
            let keys = match cells[0] {
                "nodal" | "field" => 4,
                "singular" => 1,
                _ => 3,
            };
            let values = cells[keys..].iter().map(|v| v.parse().unwrap()).collect();
            (cells[..keys].join(","), values)
        };
        Self(text.lines().map(row).collect())
    }

    /// The Python scripts make the specimen from their own copy of the formula.
    pub fn assert_same_specimen(&self, specimen: &Specimen) {
        let rows: Vec<_> = self.0.iter().filter(|r| r.0.starts_with("field")).collect();
        assert_eq!(rows.len(), 8);
        for (key, expected) in rows {
            let at: Vec<usize> = key.split(',').skip(1).map(|v| v.parse().unwrap()).collect();
            let found = specimen.deformation.time_steps[at[2]].at_point(at[0], at[1]);
            for (a, b) in found.iter().zip(expected) {
                assert!((a - b).abs() < 1e-14, "{key}: {a} instead of {b}");
            }
        }
    }

    /// Both kinds of fields, at `steps` for the nodal displacements and at every load step
    /// for the rest.
    pub fn compare<M: Parameters>(
        &self,
        problem: &mut Problem,
        coords: &Coords,
        elasticity: Elasticity,
        params: M,
        elements: [usize; 2],
        steps: &[usize],
    ) -> Errors {
        let mut errors = Errors::default();
        let model = FastModel::new(elasticity, params)
            .unwrap()
            .with_volume_change(problem.is_large_deformation());
        let nfields = M::NAMES.len();
        for (kind, name) in [
            (SensitivityKind::Total, "total"),
            (SensitivityKind::Incremental, "incremental"),
        ] {
            let options = SensitivityOptions {
                kind,
                elements,
                ..Default::default()
            };
            let mut fields = SensitivityFields::for_model(problem, coords, options).unwrap();
            if let Some(singular) = self.0.get("singular") {
                assert_eq!(fields.mesh().rank() as f64, singular[3]);
            }
            problem
                .update_sensitivity_fields(&mut fields, params)
                .unwrap();
            let internal = model
                .internal_work(problem.strain(), problem.fields())
                .unwrap();
            for i in 0..nfields {
                for step in steps {
                    let expected = &self.0[&format!("nodal,{name},{i},{step}")];
                    let actual = fields.displacements(i, *step);
                    assert_eq!(actual.len(), expected.len());
                    for (a, e) in actual.iter().zip(expected) {
                        errors.nodal = errors.nodal.max((a - e).abs() / largest(expected));
                    }
                }
                let work = &self.0[&format!("work,{name},{i}")];
                let edge = &self.0[&format!("edge,{name},{i}")];
                let scale = fields.scale(i);
                errors.scale = errors.scale.max((scale / work[0] - 1.0).abs());
                assert_eq!(edge.len(), problem.strain().ntime());
                for (t, expected) in edge.iter().enumerate() {
                    let error = (internal[nfields * t + i] / scale - work[1 + t]).abs();
                    errors.work = errors.work.max(error / largest(&work[1..]));
                    let u = fields.mesh().edge_displacement(fields.displacements(i, t));
                    errors.edge = errors.edge.max((u - expected).abs() / largest(edge));
                }
            }
        }
        println!("relative errors {errors:?}");
        errors
    }
}
