use std::error::Error;
use std::process::ExitCode;
use std::time::Instant;

use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::datasets::{DATASETS, Dataset, Formulation, Measurements, stress_errors};
use vfm_rust::fast::{
    FastError, FastVonMises, LinearHardeningParams, LmOptions, Problem, StressHistory,
};
use vfm_rust::kinematics;
use vfm_rust::loaders::LoadError;
use vfm_rust::optimization::LevenbergMarquardtOptimizer;
use vfm_rust::{GradientSeries, StrainInput};

const USAGE: &str = "\
Identify Y0 and H of a von Mises material with linear hardening.

Usage: vfm_rust [DATASET] [OPTIONS]

  --start Y0,H    starting point in MPa; repeat for several
                  [default: 210,1600  120,500  350,4000]
  --formulation F small (strain) or large (deformation gradient)
                  [default: large if the dataset has F, else small]
  --threads N     worker threads [default: all logical cores]
  --repeats N     runs behind each min and median time [default: 20]
  --scalar        also run the slow scalar reference
  --help          show this text
";

const DEFAULT_STARTS: [(f64, f64); 3] = [(210.0, 1600.0), (120.0, 500.0), (350.0, 4000.0)];

struct Options {
    dataset: &'static Dataset,
    /// `None` for the default of the dataset.
    formulation: Option<Formulation>,
    starts: Vec<LinearHardeningParams>,
    /// 0 lets rayon choose.
    threads: usize,
    repeats: usize,
    scalar: bool,
}

fn dataset_list() -> String {
    let lines = DATASETS.map(|d| format!("  {:<14}  {}\n", d.name, d.description));
    format!(
        "Datasets (default {}):\n{}",
        DATASETS[0].name,
        lines.concat()
    )
}

/// `None` if help was requested.
fn parse_args(mut args: impl Iterator<Item = String>) -> Result<Option<Options>, String> {
    let mut options = Options {
        dataset: &DATASETS[0],
        formulation: None,
        starts: Vec::new(),
        threads: 0,
        repeats: 20,
        scalar: false,
    };
    while let Some(arg) = args.next() {
        let mut value = || args.next().ok_or(format!("{arg} needs a value"));
        match arg.as_str() {
            "--help" | "-h" => return Ok(None),
            "--scalar" => options.scalar = true,
            "--threads" => options.threads = parse_count(&value()?)?,
            "--repeats" => options.repeats = parse_count(&value()?)?,
            "--formulation" => options.formulation = Some(parse_formulation(&value()?)?),
            "--start" => options.starts.push(parse_start(&value()?)?),
            name if name.starts_with('-') => return Err(format!("unknown option {name}")),
            name => {
                options.dataset = Dataset::find(name)
                    .ok_or_else(|| format!("unknown dataset '{name}'\n{}", dataset_list()))?;
            }
        }
    }
    if options.starts.is_empty() {
        options.starts = DEFAULT_STARTS
            .map(|(y0, h)| LinearHardeningParams { y0, h })
            .to_vec();
    }
    Ok(Some(options))
}

fn parse_formulation(text: &str) -> Result<Formulation, String> {
    match text {
        "small" => Ok(Formulation::SmallStrain),
        "large" => Ok(Formulation::LargeDeformation),
        _ => Err(format!("unknown formulation '{text}': use small or large")),
    }
}

fn parse_count(text: &str) -> Result<usize, String> {
    match text.parse() {
        Ok(n) if n > 0 => Ok(n),
        _ => Err(format!("'{text}' is not a positive whole number")),
    }
}

fn parse_start(text: &str) -> Result<LinearHardeningParams, String> {
    let parsed = text
        .split_once(',')
        .and_then(|(y0, h)| Some((y0.trim().parse().ok()?, h.trim().parse().ok()?)));
    match parsed {
        Some((y0, h)) if y0 > 0.0 && h >= 0.0 && f64::is_finite(y0 + h) => {
            Ok(LinearHardeningParams { y0, h })
        }
        _ => Err(format!(
            "'{text}' is not a start point Y0,H with Y0 > 0 and H >= 0"
        )),
    }
}

/// Minimum and median wall time in ms, and the last result.
struct Timed<R> {
    result: R,
    min: f64,
    median: f64,
}

fn time<R, E>(repeats: usize, mut run: impl FnMut() -> Result<R, E>) -> Result<Timed<R>, E> {
    let mut ms = Vec::with_capacity(repeats);
    loop {
        let start = Instant::now();
        let result = run()?;
        ms.push(start.elapsed().as_secs_f64() * 1e3);
        if ms.len() >= repeats {
            ms.sort_by(f64::total_cmp);
            let (min, median) = (ms[0], ms[ms.len() / 2]);
            return Ok(Timed {
                result,
                min,
                median,
            });
        }
    }
}

/// Everything read from disk. `deformation` is `None` for small strain.
struct Input {
    data: Measurements,
    deformation: Option<GradientSeries>,
}

fn load(dataset: &Dataset, formulation: Formulation) -> Result<Input, LoadError> {
    let data = dataset.load()?;
    let deformation = match formulation {
        Formulation::SmallStrain => None,
        Formulation::LargeDeformation => Some(dataset.load_deformation(&data)?),
    };
    Ok(Input { data, deformation })
}

fn prepare(dataset: &Dataset, input: &Input) -> Result<Problem, FastError> {
    let Input { data, deformation } = input;
    let fields = [data.uniform_gradient()];
    let (area, force) = (&data.coords.area, &data.force);
    match deformation {
        Some(f) => Problem::large_deformation(dataset.elasticity, f, &fields, area, force),
        None => Problem::small_strain(dataset.elasticity, &data.strain, &fields, area, force),
    }
}

fn print_header() {
    println!(
        "\n{:<18}{:>10}{:>9}{:>11}{:>9}{:>13}{:>7}{:>11}{:>11}",
        "start (Y0, H)", "Y0", "error", "H", "error", "SSR [N^2]", "evals", "min ms", "median ms"
    );
}

fn print_row(
    start: LinearHardeningParams,
    fit: LinearHardeningParams,
    truth: LinearHardeningParams,
    ssr: f64,
    evaluations: usize,
    converged: bool,
    (min, median): (f64, f64),
) {
    let percent = |value: f64, truth: f64| format!("{:+.2}%", (value / truth - 1.0) * 100.0);
    println!(
        "{:<18}{:>10.4}{:>9}{:>11.3}{:>9}{:>13.3}{:>7}{:>11.3}{:>11.3}{}",
        format!("{}, {}", start.y0, start.h),
        fit.y0,
        percent(fit.y0, truth.y0),
        fit.h,
        percent(fit.h, truth.h),
        ssr,
        evaluations,
        min,
        median,
        if converged { "" } else { "  NOT CONVERGED" }
    );
}

fn run(options: &Options) -> Result<(), Box<dyn Error>> {
    let Options {
        dataset, repeats, ..
    } = *options;
    let truth = dataset.truth;

    let formulation = options
        .formulation
        .unwrap_or_else(|| dataset.default_formulation());

    let load = time(repeats, || load(dataset, formulation))?;
    let input = load.result;
    let data = &input.data;
    let prepared = time(repeats, || prepare(dataset, &input))?;
    let problem = prepared.result;

    println!("{}: {}", dataset.name, dataset.description);
    println!(
        "{} points x {} steps, ROI height {:.2} mm, E = {}, nu = {}",
        problem.strain().len(),
        problem.strain().ntime(),
        data.coords.calc_roi_height(),
        dataset.elasticity.youngs_modulus,
        dataset.elasticity.poisson_ratio,
    );
    println!(
        "formulation: {}",
        match formulation {
            Formulation::SmallStrain => "small strain",
            Formulation::LargeDeformation => "large deformation",
        }
    );
    println!("truth: Y0 = {}, H = {} MPa", truth.y0, truth.h);
    println!(
        "{} threads, {repeats} repeats",
        rayon::current_num_threads()
    );

    print_header();
    for &start in &options.starts {
        let fit = time(repeats, || problem.identify(start, &LmOptions::default()))?;
        let Timed {
            result,
            min,
            median,
        } = fit;
        print_row(
            start,
            result.params,
            truth,
            result.ssr,
            result.evaluations,
            result.converged,
            (min, median),
        );
    }
    println!("\n{:<18}{:>11}{:>11}", "", "min ms", "median ms");
    println!("{:<18}{:>11.3}{:>11.3}", "load", load.min, load.median);
    println!(
        "{:<18}{:>11.3}{:>11.3}",
        "prepare", prepared.min, prepared.median
    );

    // FE stress is in the global frame, so it compares with small strain only.
    if formulation == Formulation::SmallStrain
        && let Some(expected) = dataset.load_fe_stress()?
    {
        let mut history = StressHistory::for_strain(problem.strain());
        FastVonMises::new(dataset.elasticity, truth)?
            .stress_into(problem.strain(), &mut history)?;
        let errors = stress_errors(&history.to_time_series(problem.strain()), &expected)?;
        println!("\nstress at the true parameters against FE, MPa");
        println!("{:<18}{:>11}{:>11}", "", "RMS", "max");
        for (name, e) in ["s11", "s22", "s12"].into_iter().zip(errors) {
            println!("{name:<18}{:>11.3}{:>11.3}", e.rms, e.max);
        }
    }

    if options.scalar {
        run_scalar(options, &input)?;
    }
    Ok(())
}

/// Single runs: each takes seconds.
fn run_scalar(options: &Options, input: &Input) -> Result<(), Box<dyn Error>> {
    let Dataset {
        elasticity, truth, ..
    } = *options.dataset;
    let data = &input.data;
    let (strain, field) = match &input.deformation {
        Some(f) => (
            kinematics::log_strain(f)?.compute_increments(),
            kinematics::material_virtual_field(f, &data.uniform_gradient())?,
        ),
        None => (data.strain.compute_increments(), data.uniform_field()),
    };
    let strain = StrainInput::StrainIncr(strain);
    let fields = [field];
    let optimizer = LevenbergMarquardtOptimizer {
        volume_change: input.deformation.is_some(),
        ..Default::default()
    };
    println!("\nscalar reference, 1 thread, single run");
    print_header();
    for &start in &options.starts {
        let mut model = VMPlasticity::with_linear_hardening(
            elasticity.youngs_modulus,
            elasticity.poisson_ratio,
            start.y0,
            start.h,
        );
        let fit = time(1, || {
            optimizer.optimize(&mut model, &strain, &fields, &data.coords, &data.force)
        })?;
        let params = LinearHardeningParams {
            y0: fit.result.parameters[0],
            h: fit.result.parameters[1],
        };
        print_row(
            start,
            params,
            truth,
            fit.result.cost,
            fit.result.stress_evaluations,
            fit.result.converged,
            (fit.min, fit.median),
        );
    }
    Ok(())
}

fn main() -> ExitCode {
    let options = match parse_args(std::env::args().skip(1)) {
        Ok(Some(options)) => options,
        Ok(None) => {
            print!("{USAGE}\n{}", dataset_list());
            return ExitCode::SUCCESS;
        }
        Err(message) => {
            eprintln!("error: {message}\n(see --help)");
            return ExitCode::from(2);
        }
    };
    let result = rayon::ThreadPoolBuilder::new()
        .num_threads(options.threads)
        .build()
        .map_err(Into::into)
        .and_then(|pool| {
            // Errors cross the pool boundary as text: Box<dyn Error> is not Send.
            pool.install(|| run(&options).map_err(|e| e.to_string()))
                .map_err(Into::<Box<dyn Error>>::into)
        });
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("error: {error}");
            ExitCode::FAILURE
        }
    }
}
