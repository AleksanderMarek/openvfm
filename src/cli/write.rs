//! What `--write` writes.

use std::error::Error;
use std::path::Path;

use ndarray::Array2;
use vfm_rust::TimeSeries;
use vfm_rust::fast::{Elasticity, FastModel, Fit, Problem, StressHistory, Unloading};
use vfm_rust::reference::kinematics;

use super::materials::Material;
use super::read::{Input, Kinematics};

/// `fits.csv`: every start and what it led to, in full precision.
pub(super) fn write_fits<M: Material>(
    folder: &Path,
    fits: &[(M, Fit<M>)],
) -> Result<(), Box<dyn Error>> {
    std::fs::create_dir_all(folder)?;
    let starts = M::NAMES.iter().map(|name| format!("start {name}"));
    let mut text = starts.collect::<Vec<_>>().join(",");
    text += &format!(",{},SSR,evaluations,converged\n", M::NAMES.join(","));
    for (start, fit) in fits {
        for point in [start, &fit.params] {
            for value in point.values().as_ref() {
                text += &format!("{value},");
            }
        }
        text += &format!("{},{},{}\n", fit.ssr, fit.evaluations, fit.converged);
    }
    std::fs::write(folder.join("fits.csv"), text)?;
    Ok(())
}

/// The input of the solver, as a folder of prepared strain, and stress and virtual work at `params`. `used` has the
/// sensitivity-based fields of the fit; `uniform` has the uniform field.
pub(super) fn write_results<M: Material>(
    folder: &Path,
    params: M,
    (elasticity, unloading): (Elasticity, Unloading),
    input: &Input,
    uniform: &Problem,
    used: Option<&Problem>,
) -> Result<(), Box<dyn Error>> {
    let grid = |name: String, values: &Array2<f64>| -> Result<(), Box<dyn Error>> {
        let path = folder.join(name);
        if let Some(parent) = path.parent() {
            std::fs::create_dir_all(parent)?;
        }
        std::fs::write(path, to_csv(values))?;
        Ok(())
    };
    let coords = &input.coords;
    for (name, values) in [("X", &coords.x), ("Y", &coords.y), ("area", &coords.area)] {
        grid(format!("{name}.csv"), values)?;
    }
    let force: String = (input.force.values.iter())
        .map(|f| format!("{f}\n"))
        .collect();
    std::fs::write(folder.join("FGlob.csv"), force)?;
    match &input.kinematics {
        Kinematics::LargeDeformation(f) => {
            for (t, step) in f.time_steps.iter().enumerate() {
                for (name, values) in ["c11", "c12", "c21", "c22"].iter().zip(step.components()) {
                    grid(format!("F/{name}/{t}.csv"), values)?;
                }
            }
            write_tensors("strain", &kinematics::spatial_log_strain(f), grid)?;
        }
        Kinematics::SmallStrain(e) => write_tensors("strain", e, grid)?,
    }
    let mut history = StressHistory::for_strain(uniform.strain());
    FastModel::new(elasticity, params)?
        .with_unloading(unloading)
        .stress_into(uniform.strain(), &mut history)?;
    write_tensors("stress", &history.to_time_series(uniform.strain()), grid)?;

    let work = |name: &str, problem: &Problem| -> Result<(), Box<dyn Error>> {
        let evaluation = problem.evaluate(params)?;
        let fields = problem.external().len() / problem.strain().ntime();
        let derivatives = M::NAMES.iter().map(|name| format!("d residual / d {name}"));
        let derivatives: Vec<String> = derivatives.collect();
        let mut text = format!("step,field,internal,external,{}\n", derivatives.join(","));
        let external = problem.external().iter();
        let rows = external
            .zip(&evaluation.residuals)
            .zip(&evaluation.jacobian);
        for (i, ((external, residual), derivatives)) in rows.enumerate() {
            let (step, field) = (i / fields, i % fields);
            text += &format!("{step},{field},{},{external}", residual + external);
            for value in derivatives.as_ref() {
                text += &format!(",{value}");
            }
            text.push('\n');
        }
        std::fs::write(folder.join(name), text)?;
        Ok(())
    };
    work("work_uniform.csv", uniform)?;
    if let Some(problem) = used {
        work("work_sensitivity.csv", problem)?;
    }
    Ok(())
}

/// `<name>/{c11,c22,c12}/<step>.csv`, with tensor shear.
fn write_tensors(
    name: &str,
    series: &TimeSeries,
    grid: impl Fn(String, &Array2<f64>) -> Result<(), Box<dyn Error>>,
) -> Result<(), Box<dyn Error>> {
    for (t, step) in series.time_steps.iter().enumerate() {
        for (part, values) in [("c11", &step.c11), ("c22", &step.c22), ("c12", &step.c12)] {
            grid(format!("{name}/{part}/{t}.csv"), values)?;
        }
    }
    Ok(())
}

/// One line for each row, with empty cells for NaN.
fn to_csv(values: &Array2<f64>) -> String {
    let mut text = String::new();
    for row in values.rows() {
        let cell = |v: &f64| {
            if v.is_nan() {
                String::new()
            } else {
                v.to_string()
            }
        };
        text += &row.iter().map(cell).collect::<Vec<_>>().join(",");
        text.push('\n');
    }
    text
}
