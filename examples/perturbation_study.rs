//! How the stress sensitivity perturbation dX affects identification.
//!
//! `cargo run --release --example perturbation_study [-- DRAWS [OUTPUT.csv [NOISE]]]`
//!
//! Identifies (Y0, H) of `exact_linear` with the uniform field and with total and
//! incremental sensitivity-based fields, for a range of dX: once on the exact
//! strain, and on DRAWS copies [default: 40] with Gaussian noise of NOISE microstrain
//! [default: 200] on each component, point and load step. All settings see the same noise, which
//! only depends on the number of the draw.
//!
//! `converged` counts the fits which reach the default step tolerance of 1e-6. With
//! noise a few alternate between two parameter sets about 1e-5 apart, because
//! points start or stop yielding; `accepted` adds those which converge to 1e-4, and
//! bias and scatter are over all accepted fits.
//!
//! A state (a point at a load step) counts as active in a field if the von Mises
//! norm of its sensitivity map, total or incremental, exceeds 10% of the largest
//! value of that map. Counts are at the true parameters, on exact strain.

use std::error::Error;
use std::fmt::Write;
use std::path::PathBuf;

use rayon::prelude::*;
use vfm_rust::TimeSeries;
use vfm_rust::datasets::{Dataset, Measurements};
use vfm_rust::fast::{
    FastError, FastVonMises, LinearHardeningParams, LmOptions, Problem, SensitivityFields,
    SensitivityKind, SensitivityOptions, StressHistory, UpdateRule,
};

const DX: [f64; 9] = [0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5];
const ACTIVE: f64 = 0.1;
const START: LinearHardeningParams = LinearHardeningParams {
    y0: 120.0,
    h: 500.0,
};

/// SplitMix64, with the Box-Muller transform for normal numbers.
struct Random(u64);

impl Random {
    fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        // In (0, 1], so that its logarithm is finite.
        ((z ^ (z >> 31)) >> 11) as f64 / (1_u64 << 53) as f64 + f64::EPSILON / 4.0
    }

    fn normal(&mut self) -> f64 {
        let radius = (-2.0 * self.uniform().ln()).sqrt();
        radius * (std::f64::consts::TAU * self.uniform()).cos()
    }
}

fn add_noise(strain: &TimeSeries, noise: f64, draw: usize) -> TimeSeries {
    let mut noisy = strain.clone();
    let mut random = Random(0x5eed_0000 + (draw as u64) * 0x1_0000_0001);
    for step in &mut noisy.time_steps {
        for grid in [&mut step.c11, &mut step.c22, &mut step.c12] {
            for v in grid.iter_mut().filter(|v| v.is_finite()) {
                *v += noise * random.normal();
            }
        }
    }
    noisy
}

/// `None` for the uniform field.
type Setting = Option<(SensitivityKind, f64)>;

fn problem(
    dataset: &Dataset,
    data: &Measurements,
    strain: &TimeSeries,
) -> Result<Problem, FastError> {
    Problem::small_strain(
        dataset.elasticity,
        strain,
        &[data.uniform_gradient()],
        &data.coords.area,
        &data.force,
    )
}

/// Parameters, and whether they converged to the default tolerance.
type Found = Option<(LinearHardeningParams, bool)>;

/// Parameters found with each setting; `None` where neither tolerance was reached.
fn identify(
    dataset: &Dataset,
    data: &Measurements,
    strain: &TimeSeries,
    settings: &[Setting],
) -> Result<Vec<Found>, FastError> {
    let strict = LmOptions::default();
    let loose = LmOptions {
        step_tolerance: 1e-4,
        ..strict
    };
    // The first setting is the uniform field, before the problem changes.
    let mut problem = problem(dataset, data, strain)?;
    let mut fit = |setting: &Setting, lm: &LmOptions| match *setting {
        None => problem.identify(START, lm),
        Some((kind, perturbation)) => {
            let options = SensitivityOptions {
                kind,
                perturbation,
                ..Default::default()
            };
            let mut fields = SensitivityFields::new(&problem, &data.coords, options)?;
            problem.identify_with_sensitivity(&mut fields, START, lm, UpdateRule::SELECTIVE)
        }
    };
    settings
        .iter()
        .map(|setting| {
            let first = fit(setting, &strict)?;
            if first.converged {
                return Ok(Some((first.params, true)));
            }
            let second = fit(setting, &loose)?;
            Ok(second.converged.then_some((second.params, false)))
        })
        .collect()
}

/// Mean number of active points per load step, for Y0 and H.
fn active_points(
    dataset: &Dataset,
    problem: &Problem,
    kind: SensitivityKind,
    dx: f64,
) -> Result<[f64; 2], FastError> {
    let strain = problem.strain();
    let LinearHardeningParams { y0, h } = dataset.truth;
    let stress = |y0: f64, h: f64| -> Result<StressHistory, FastError> {
        let mut out = StressHistory::for_strain(strain);
        FastVonMises::new(dataset.elasticity, LinearHardeningParams { y0, h })?
            .stress_into(strain, &mut out)?;
        Ok(out)
    };
    let reference = stress(y0, h)?;
    let mut counts = [0.0; 2];
    for (count, (y0, h)) in counts
        .iter_mut()
        .zip([(y0 * (1.0 - dx), h), (y0, h * (1.0 - dx))])
    {
        let varied = stress(y0, h)?;
        let mut sizes = Vec::with_capacity(strain.len() * strain.ntime());
        for i in 0..strain.len() {
            let mut previous = [0.0; 3];
            for t in 0..strain.ntime() {
                let (a, b) = (reference.at(i, t), varied.at(i, t));
                let total = [a.0 - b.0, a.1 - b.1, a.2 - b.2];
                let [s11, s22, s12] = match kind {
                    SensitivityKind::Total => total,
                    SensitivityKind::Incremental if t == 0 => [0.0; 3],
                    SensitivityKind::Incremental => std::array::from_fn(|c| total[c] - previous[c]),
                };
                previous = total;
                sizes.push((s11 * s11 - s11 * s22 + s22 * s22 + 3.0 * s12 * s12).sqrt());
            }
        }
        let largest = sizes.iter().copied().fold(0.0, f64::max);
        let active = sizes.iter().filter(|&&s| s > ACTIVE * largest).count();
        *count = active as f64 / strain.ntime() as f64;
    }
    Ok(counts)
}

/// Mean error and standard deviation in percent of the true value.
fn statistics(values: &[f64], truth: f64) -> (f64, f64) {
    let n = values.len() as f64;
    let mean = values.iter().sum::<f64>() / n;
    let squares: f64 = values.iter().map(|v| (v - mean).powi(2)).sum();
    let deviation = (squares / (n - 1.0).max(1.0)).sqrt();
    (100.0 * (mean / truth - 1.0), 100.0 * deviation / truth)
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let draws: usize = args.next().map_or(Ok(40), |n| n.parse())?;
    let output = args.next().map_or_else(
        || PathBuf::from("target/perturbation_study.csv"),
        PathBuf::from,
    );

    let microstrain: f64 = args.next().map_or(Ok(200.0), |n| n.parse())?;
    let noise = microstrain * 1e-6;

    let dataset = Dataset::find("exact_linear").ok_or("unknown dataset")?;
    let data = dataset.load()?;
    let kinds = [SensitivityKind::Total, SensitivityKind::Incremental];
    let mut settings: Vec<Setting> = vec![None];
    settings.extend(kinds.iter().flat_map(|&k| DX.map(|dx| Some((k, dx)))));

    let exact = identify(dataset, &data, &data.strain, &settings)?;
    let noisy = (0..draws)
        .into_par_iter()
        .map(|draw| {
            let strain = add_noise(&data.strain, noise, draw);
            identify(dataset, &data, &strain, &settings)
        })
        .collect::<Result<Vec<_>, _>>()?;

    let problem = problem(dataset, &data, &data.strain)?;
    let mut csv = String::from(
        "fields,dx,active_y0,active_h,noise_microstrain,draws,converged,accepted,\
         y0_bias_percent,y0_scatter_percent,h_bias_percent,h_scatter_percent\n",
    );
    for (i, setting) in settings.iter().enumerate() {
        let name = match setting {
            None => "uniform,,,".to_string(),
            Some((kind, dx)) => {
                let [y0, h] = active_points(dataset, &problem, *kind, *dx)?;
                format!("{kind:?},{dx},{y0:.0},{h:.0}").to_lowercase()
            }
        };
        let of_draws: Vec<_> = noisy.iter().map(|fits| fits[i]).collect();
        for (level, fits) in [(0.0, vec![exact[i]]), (microstrain, of_draws)] {
            let converged = fits.iter().flatten().filter(|f| f.1).count();
            let found: Vec<LinearHardeningParams> = fits.iter().flatten().map(|f| f.0).collect();
            let of = |get: fn(&LinearHardeningParams) -> f64| {
                let values: Vec<f64> = found.iter().map(get).collect();
                statistics(&values, get(&dataset.truth))
            };
            let ((y0, y0_sd), (h, h_sd)) = (of(|p| p.y0), of(|p| p.h));
            writeln!(
                csv,
                "{name},{level},{},{converged},{},{y0:.4},{y0_sd:.4},{h:.4},{h_sd:.4}",
                fits.len(),
                found.len(),
            )?;
        }
    }
    print!("{csv}");
    if let Some(folder) = output.parent() {
        std::fs::create_dir_all(folder)?;
    }
    std::fs::write(&output, csv)?;
    println!("\nwritten to {}", output.display());
    Ok(())
}
