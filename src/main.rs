use std::error::Error;
use std::process::ExitCode;
use std::time::Instant;

use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::datasets::{DATASETS, Dataset, Formulation, Measurements, stress_errors};
use vfm_rust::fast::{
    FastError, FastVonMises, Fit, LinearHardeningParams, LmOptions, Problem, SensitivityFields,
    SensitivityKind, SensitivityOptions, StressHistory, UpdateRule,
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
  --fields F      virtual fields: uniform, or sensitivity-based from the total or
                  incremental stress sensitivity [default: uniform]
  --youngs-modulus E
                  in MPa [default: that of the dataset]
  --threads N     worker threads [default: all logical cores]
  --repeats N     runs behind each min and median time [default: 20]
  --scalar        also run the slow scalar reference
  --help          show this text

Sensitivity-based virtual fields only:
  --mesh NX,NY    virtual elements along x and y [default: 10,10]
  --dx D          relative perturbation of each parameter; a tuning parameter,
                  between 0 and 1 [default: 0.15]
  --scale-fraction S
                  part of the load steps, those with most internal work, whose
                  mean scales the residuals [default: 0.3]
  --update U      every (iteration), selective, or selective:TOL,DIV: once a
                  step is below TOL, which each update divides by DIV
                  [default: selective:0.1,3.1]
";

const DEFAULT_STARTS: [(f64, f64); 3] = [(210.0, 1600.0), (120.0, 500.0), (350.0, 4000.0)];

struct Options {
    dataset: &'static Dataset,
    /// `None` for that of the dataset.
    youngs_modulus: Option<f64>,
    /// `None` for the default of the dataset.
    formulation: Option<Formulation>,
    /// `None` for the uniform virtual field.
    kind: Option<SensitivityKind>,
    /// Settings of the sensitivity-based fields; `kind` there is not used.
    sensitivity: SensitivityOptions,
    update: UpdateRule,
    /// A setting of the sensitivity-based fields which was given.
    sensitivity_setting: Option<String>,
    starts: Vec<LinearHardeningParams>,
    /// 0 lets rayon choose.
    threads: usize,
    repeats: usize,
    scalar: bool,
}

impl Options {
    /// The chosen dataset, with the chosen Young's modulus.
    fn dataset(&self) -> Dataset {
        let mut dataset = *self.dataset;
        if let Some(e) = self.youngs_modulus {
            dataset.elasticity.youngs_modulus = e;
        }
        dataset
    }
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
        youngs_modulus: None,
        formulation: None,
        kind: None,
        sensitivity: SensitivityOptions::default(),
        update: UpdateRule::SELECTIVE,
        sensitivity_setting: None,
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
            "--youngs-modulus" => options.youngs_modulus = Some(parse_modulus(&value()?)?),
            "--fields" => options.kind = parse_fields(&value()?)?,
            "--mesh" => options.sensitivity.elements = parse_mesh(&value()?)?,
            "--dx" => options.sensitivity.perturbation = parse_number(&value()?)?,
            "--scale-fraction" => options.sensitivity.scaling_fraction = parse_number(&value()?)?,
            "--update" => options.update = parse_update(&value()?)?,
            "--start" => options.starts.push(parse_start(&value()?)?),
            name if name.starts_with('-') => return Err(format!("unknown option {name}")),
            name => {
                options.dataset = Dataset::find(name)
                    .ok_or_else(|| format!("unknown dataset '{name}'\n{}", dataset_list()))?;
            }
        }
        if ["--mesh", "--dx", "--scale-fraction", "--update"].contains(&arg.as_str()) {
            options.sensitivity_setting = Some(arg);
        }
    }
    if let (Some(setting), None) = (&options.sensitivity_setting, options.kind) {
        return Err(format!("{setting} needs --fields total or incremental"));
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

fn parse_fields(text: &str) -> Result<Option<SensitivityKind>, String> {
    match text {
        "uniform" => Ok(None),
        "total" => Ok(Some(SensitivityKind::Total)),
        "incremental" => Ok(Some(SensitivityKind::Incremental)),
        _ => Err(format!(
            "unknown virtual fields '{text}': use uniform, total or incremental"
        )),
    }
}

fn parse_number(text: &str) -> Result<f64, String> {
    match text.trim().parse() {
        Ok(v) if f64::is_finite(v) => Ok(v),
        _ => Err(format!("'{text}' is not a number")),
    }
}

fn parse_modulus(text: &str) -> Result<f64, String> {
    match parse_number(text)? {
        e if e > 0.0 => Ok(e),
        _ => Err(format!("Young's modulus must be positive, not {text}")),
    }
}

fn parse_mesh(text: &str) -> Result<[usize; 2], String> {
    let (x, y) = text
        .split_once(',')
        .ok_or(format!("'{text}' is not a mesh size NX,NY"))?;
    Ok([parse_count(x.trim())?, parse_count(y.trim())?])
}

fn parse_update(text: &str) -> Result<UpdateRule, String> {
    match text {
        "every" => return Ok(UpdateRule::EveryIteration),
        "selective" => return Ok(UpdateRule::SELECTIVE),
        _ => {}
    }
    let (tolerance, tightening) = text
        .strip_prefix("selective:")
        .and_then(|numbers| numbers.split_once(','))
        .ok_or(format!(
            "unknown update rule '{text}': use every, selective or selective:TOL,DIV"
        ))?;
    Ok(UpdateRule::Selective {
        tolerance: parse_number(tolerance)?,
        tightening: parse_number(tightening)?,
    })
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
        "\n{:<18}{:>10}{:>9}{:>11}{:>9}{:>13}{:>7}{:>9}{:>11}{:>11}",
        "start (Y0, H)",
        "Y0",
        "error",
        "H",
        "error",
        "SSR",
        "evals",
        "updates",
        "min ms",
        "median ms"
    );
}

fn print_row(
    start: LinearHardeningParams,
    fit: &Fit,
    truth: LinearHardeningParams,
    (min, median): (f64, f64),
) {
    let percent = |value: f64, truth: f64| format!("{:+.2}%", (value / truth - 1.0) * 100.0);
    println!(
        "{:<18}{:>10.4}{:>9}{:>11.3}{:>9}{:>13.6}{:>7}{:>9}{:>11.3}{:>11.3}{}",
        format!("{}, {}", start.y0, start.h),
        fit.params.y0,
        percent(fit.params.y0, truth.y0),
        fit.params.h,
        percent(fit.params.h, truth.h),
        fit.ssr,
        fit.evaluations,
        fit.field_updates,
        min,
        median,
        if fit.converged { "" } else { "  NOT CONVERGED" }
    );
}

fn run(options: &Options) -> Result<(), Box<dyn Error>> {
    let repeats = options.repeats;
    let dataset = &options.dataset();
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

    // Sensitivity-based fields change the problem they belong to.
    let mut mesh_time = None;
    let mut sensitivity = match options.kind {
        Some(kind) => {
            let settings = SensitivityOptions {
                kind,
                ..options.sensitivity
            };
            let mesh = time(repeats, || {
                SensitivityFields::new(&problem, &data.coords, settings)
            })?;
            mesh_time = Some((mesh.min, mesh.median));
            println!(
                "virtual fields: {kind:?} sensitivity, mesh {:?}, dX = {}, scaling fraction {}, \
                 update {:?}",
                settings.elements, settings.perturbation, settings.scaling_fraction, options.update,
            );
            println!("SSR is scaled, so it has no unit");
            Some((prepare(dataset, &input)?, mesh.result))
        }
        None => {
            println!("virtual fields: uniform; SSR in N^2");
            None
        }
    };

    print_header();
    for &start in &options.starts {
        let lm = LmOptions::default();
        let fit = match &mut sensitivity {
            Some((problem, fields)) => time(repeats, || {
                problem.identify_with_sensitivity(fields, start, &lm, options.update)
            })?,
            None => time(repeats, || problem.identify(start, &lm))?,
        };
        print_row(start, &fit.result, truth, (fit.min, fit.median));
    }
    println!("\n{:<18}{:>11}{:>11}", "", "min ms", "median ms");
    println!("{:<18}{:>11.3}{:>11.3}", "load", load.min, load.median);
    println!(
        "{:<18}{:>11.3}{:>11.3}",
        "prepare", prepared.min, prepared.median
    );
    if let Some((min, median)) = mesh_time {
        println!("{:<18}{min:>11.3}{median:>11.3}", "virtual mesh");
    }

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
    } = options.dataset();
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
        let result = Fit {
            params: LinearHardeningParams {
                y0: fit.result.parameters[0],
                h: fit.result.parameters[1],
            },
            ssr: fit.result.cost,
            evaluations: fit.result.stress_evaluations,
            field_updates: 0,
            converged: fit.result.converged,
        };
        print_row(start, &result, truth, (fit.min, fit.median));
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
