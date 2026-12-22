use std::error::Error;
use std::path::Path;
use std::time::Instant;

use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::models::{Coords, TimeSeries};
use vfm_rust::optimization::LevenbergMarquardtOptimizer;
use vfm_rust::vfs::create_uniform_c22_virtual_field;
use vfm_rust::{Force, StrainInput, StrainWithIncrement};

const E: f64 = 200_000.0;
const NU: f64 = 0.3;
const START: (f64, f64) = (210.0, 1600.0);

fn main() -> Result<(), Box<dyn Error>> {
    let data = Path::new("data/full_data");

    let timer = Instant::now();
    let strain = StrainInput::StrainWithIncrement(StrainWithIncrement::from_time_series(
        TimeSeries::from_folder(&data.join("strain")),
    ));
    let coords = Coords::from_files(
        &data.join("X.csv"),
        &data.join("Y.csv"),
        &data.join("area.csv"),
    );
    let force = Force::from_csv(&data.join("FGlob.csv"));
    let load_time = timer.elapsed();

    let (ny, nx) = coords.shape();
    let vf = create_uniform_c22_virtual_field(
        ny,
        nx,
        strain.ntime(),
        force.len(),
        coords.calc_roi_height(),
    );
    let mut model = VMPlasticity::with_linear_hardening(E, NU, START.0, START.1);

    let timer = Instant::now();
    let result = LevenbergMarquardtOptimizer::default().optimize(
        &mut model,
        &strain,
        &[vf],
        &coords,
        &force,
    )?;
    let identification_time = timer.elapsed();

    println!("Y0 = {:.4} MPa", result.parameters[0]);
    println!("H  = {:.3} MPa", result.parameters[1]);
    println!("sum of squared residuals = {:.1} N^2", result.cost);
    println!(
        "converged = {} ({:?})",
        result.converged, result.termination
    );
    println!(
        "solver evaluations = {}, stress evaluations = {}",
        result.iterations, result.stress_evaluations
    );
    println!("load           {:>9.1} ms", load_time.as_secs_f64() * 1e3);
    println!(
        "stress         {:>9.1} ms ({:.1} ms per evaluation)",
        result.stress_time.as_secs_f64() * 1e3,
        result.stress_time.as_secs_f64() * 1e3 / result.stress_evaluations as f64
    );
    println!(
        "identification {:>9.1} ms (includes stress)",
        identification_time.as_secs_f64() * 1e3
    );
    Ok(())
}
