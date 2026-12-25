//! The fits: reading the mechanical tests, all starting points, and what is told of them.

use std::error::Error;
use std::time::Instant;

use vfm_rust::TimeSeries;
use vfm_rust::fast::{
    Bounds, Elasticity, FastError, FastModel, Fit, LmOptions, PackedStrain, Parameters, Problem,
    SensitivityFields, SensitivityOptions, StressHistory, Unloading, identify_tests,
    identify_tests_with_sensitivity,
};
use vfm_rust::io::datasets::{DataKind, Formulation, Truth, stress_errors};
use vfm_rust::models::Coords;

use super::check::check_steps;
use super::materials::{Material, Task, with_material};
use super::options::Options;
use super::print::{
    print_header, print_noise, print_row, print_several, print_single, print_truth, print_unloading,
};
use super::read::{Loaded, prepare, read};
use super::report::{BestFit, print_fits, print_material, print_parameters};
use super::scalar::run_scalar;
use super::sources::{MechanicalTest, Source};
use super::write::{write_fits, write_results};

/// Minimum and median wall time in ms, and the last result.
pub(super) struct Timed<R> {
    pub(super) result: R,
    pub(super) min: f64,
    pub(super) median: f64,
}

pub(super) fn time<R, E>(
    repeats: usize,
    mut run: impl FnMut() -> Result<R, E>,
) -> Result<Timed<R>, E> {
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

/// At the true parameters, with the law which made the data.
fn stress_at(
    truth: Truth,
    elasticity: Elasticity,
    unloading: Unloading,
    strain: &PackedStrain,
) -> Result<TimeSeries, FastError> {
    fn stress<M: Parameters>(
        params: M,
        elasticity: Elasticity,
        unloading: Unloading,
        strain: &PackedStrain,
    ) -> Result<TimeSeries, FastError> {
        let mut history = StressHistory::for_strain(strain);
        FastModel::new(elasticity, params)?
            .with_unloading(unloading)
            .stress_into(strain, &mut history)?;
        Ok(history.to_time_series(strain))
    }
    match truth {
        Truth::Linear(params) => stress(params, elasticity, unloading, strain),
        Truth::Ludwik(params) => stress(params, elasticity, unloading, strain),
    }
}

/// One mechanical test as it was read.
pub(super) struct ReadTest<'a> {
    pub(super) what: &'a MechanicalTest,
    pub(super) formulation: Formulation,
    pub(super) loaded: Loaded,
}

fn read_test<'a>(
    what: &'a MechanicalTest,
    options: &Options,
    repeats: usize,
) -> Result<ReadTest<'a>, Box<dyn Error>> {
    let formulation = options.formulation.unwrap_or_else(|| match &what.source {
        Source::Prepared(dataset) => dataset.default_formulation(),
        Source::PreparedFolder(folder) => match folder.data {
            Some(DataKind::Strain) => Formulation::SmallStrain,
            None if !folder.path.join("F").is_dir() => Formulation::SmallStrain,
            _ => Formulation::LargeDeformation,
        },
        Source::Displacements(_) => Formulation::LargeDeformation,
    });
    let loaded = read(&what.source, formulation, repeats);
    Ok(ReadTest {
        what,
        formulation,
        loaded: loaded.map_err(|e| {
            if options.data.tests.len() > 1 {
                format!("{}: {e}", what.name).into()
            } else {
                e
            }
        })?,
    })
}

/// Problems with their sensitivity-based fields, which change them.
type WithFields<M> = Vec<(Problem, SensitivityFields<M>)>;

/// The mesh and settings of the sensitivity-based fields, `None` for the uniform field.
fn sensitivity_options(options: &Options) -> Option<SensitivityOptions> {
    options.kind.map(|kind| SensitivityOptions {
        kind,
        ..options.sensitivity
    })
}

pub(super) fn with_fields<'a, M: Material>(
    problems: Vec<Problem>,
    coords: impl Iterator<Item = &'a Coords>,
    options: &Options,
) -> Result<Option<WithFields<M>>, FastError> {
    let Some(settings) = sensitivity_options(options) else {
        return Ok(None);
    };
    (problems.into_iter().zip(coords))
        .map(|(problem, coords)| {
            let fields = SensitivityFields::for_model(&problem, coords, settings)?;
            Ok((problem, fields))
        })
        .collect::<Result<_, _>>()
        .map(Some)
}

/// Fit with the sensitivity-based fields if there are any, else with the uniform field of
/// `problems`.
pub(super) fn fit_from<M: Material>(
    start: M,
    problems: &[Problem],
    sensitivity: &mut Option<WithFields<M>>,
    limits: Option<&Bounds<M>>,
    options: &Options,
) -> Result<Fit<M>, FastError> {
    let mut lm = LmOptions::default();
    if M::ANISOTROPIC {
        // More parameters, some of them in curved valleys.
        lm.max_evaluations = 500;
    }
    match sensitivity {
        Some(tests) => identify_tests_with_sensitivity(tests, start, limits, &lm, options.update),
        None => identify_tests(problems, start, limits, &lm),
    }
}

struct Run<'a>(&'a Options);

impl Task for Run<'_> {
    type Output = Result<(), Box<dyn Error>>;

    fn run<M: Material>(self) -> Self::Output {
        run_material::<M>(self.0)
    }
}

pub(super) fn run(options: &Options) -> Result<(), Box<dyn Error>> {
    with_material(options.criterion, options.law, Run(options))
}

fn run_material<M: Material>(options: &Options) -> Result<(), Box<dyn Error>> {
    let named = &options.data.tests;
    let single = named.len() == 1;
    let (starts, bounds) = options.points.points::<M>()?;
    // Longer fits, whose times matter less.
    let repeats = (options.repeats).unwrap_or(if M::ANISOTROPIC || !single { 1 } else { 20 });

    let mut tests = Vec::new();
    let mut problems = Vec::new();
    let mut prepare_time = (0.0, 0.0);
    for what in named {
        let test = read_test(what, options, repeats)?;
        let prepared = time(repeats, || prepare::<M>(what, &test.loaded.input, options))?;
        add(&mut prepare_time, (prepared.min, prepared.median));
        tests.push(test);
        problems.push(prepared.result);
    }
    let formulation = tests[0].formulation;
    let other = |t: &&ReadTest| t.formulation != formulation;
    if let Some(differs) = tests.iter().find(other) {
        return Err(format!(
            "the mechanical tests differ in formulation: {} is identified from {} and {} from \
             {}. Choose --formulation small, or --from F if all have F/",
            tests[0].what.name,
            tests[0].loaded.data.name(),
            differs.what.name,
            differs.loaded.data.name()
        )
        .into());
    }

    if let Some(group) = &options.data.group {
        print_several::<M>(group, &tests, &problems);
    } else {
        print_single::<M>(&tests[0], &problems[0]);
    }
    let truth = named[0].source.truth();
    let truth = truth.filter(|_| named.iter().all(|t| t.source.truth() == truth));
    if let Some(truth) = truth {
        print_truth::<M>(truth);
    }
    let known = truth.and_then(M::from_truth);
    println!(
        "{} threads, {repeats} repeat{}",
        rayon::current_num_threads(),
        if repeats == 1 && (M::ANISOTROPIC || !single) {
            ""
        } else {
            "s"
        }
    );

    let mut mesh_time = None;
    let mut sensitivity: Option<WithFields<M>> = None;
    if let Some(settings) = sensitivity_options(options) {
        let mut total = (0.0, 0.0);
        let mut with_fields = Vec::new();
        for (test, problem) in tests.iter().zip(&problems) {
            let input = &test.loaded.input;
            let mesh = time(repeats, || {
                SensitivityFields::<M>::for_model(problem, &input.coords, settings)
            })?;
            add(&mut total, (mesh.min, mesh.median));
            with_fields.push((prepare::<M>(test.what, input, options)?, mesh.result));
        }
        mesh_time = Some(total);
        println!(
            "virtual fields: {:?} sensitivity, mesh {:?}, dX = {}, scaling fraction {}, \
             update {:?}",
            settings.kind,
            settings.elements,
            settings.perturbation,
            settings.scaling_fraction,
            options.update,
        );
        println!("SSR is scaled, so it has no unit");
        sensitivity = Some(with_fields);
    } else {
        println!("virtual fields: uniform; SSR in N^2");
    }
    if options.unloading != Unloading::Elastic {
        println!("elastic steps after plastic ones: {:?}", options.unloading);
    }

    let limits = bounds.as_ref();
    if !M::ANISOTROPIC {
        print_header(known);
    }
    // The first which converged; the best of them for a material with several minima.
    let mut found: Option<(M, f64)> = None;
    let mut fits = Vec::new();
    let mut times = Vec::new();
    for &start in &starts {
        let fit = time(repeats, || {
            fit_from(start, &problems, &mut sensitivity, limits, options)
        })?;
        if !M::ANISOTROPIC {
            print_row(start, &fit.result, known, limits, (fit.min, fit.median));
        }
        let better = found.is_none_or(|(_, ssr)| M::ANISOTROPIC && fit.result.ssr < ssr);
        if fit.result.converged && better {
            found = Some((fit.result.params, fit.result.ssr));
            // With sensitivity-based fields, before the next start changes them.
            if let Some(folder) = &options.write {
                for (i, test) in tests.iter().enumerate() {
                    let folder = match single {
                        true => folder.clone(),
                        false => folder.join(&test.what.name),
                    };
                    let model = (test.what.source.elasticity(), options.unloading);
                    let used = sensitivity.as_ref().map(|all| &all[i].0);
                    let input = &test.loaded.input;
                    write_results(&folder, fit.result.params, model, input, &problems[i], used)?;
                }
            }
        }
        fits.push((start, fit.result));
        times.push((fit.min, fit.median));
    }
    if let Some(folder) = &options.write {
        write_fits(folder, &fits)?;
    }
    let found = found.map(|(params, _)| params);
    if M::ANISOTROPIC {
        let best = BestFit::among(&fits, &tests, &problems, options)?;
        print_fits(&fits, &times, &best, limits);
        print_material(&best, &tests, &problems, options)?;
        print_parameters(&fits, &best);
    }
    if let Some(params) = found {
        let counts = problems.iter().map(|p| p.count_unloading(params));
        print_unloading(&counts.collect::<Result<Vec<_>, _>>()?);
    }
    for test in &tests {
        if let (Source::Displacements(raw), Some((fields, _))) =
            (&test.what.source, &test.loaded.fields)
            && let Some(modes) = &fields.modes
        {
            if !single {
                print!("\n{}:", test.what.name);
            }
            let y0 = found.map(|p| p.initial_yield_stress());
            print_noise(raw, modes, y0, test.what.source.elasticity());
        }
    }

    let (mut load_time, mut fields_time) = ((0.0, 0.0), None);
    for test in &tests {
        add(&mut load_time, test.loaded.load);
        if let Some((_, taken)) = &test.loaded.fields {
            add(fields_time.get_or_insert((0.0, 0.0)), *taken);
        }
    }
    println!("\n{:<18}{:>11}{:>11}", "", "min ms", "median ms");
    let row = |name: &str, (min, median): (f64, f64)| {
        println!("{name:<18}{min:>11.3}{median:>11.3}");
    };
    row("load", load_time);
    if let Some(taken) = fields_time {
        row("F and areas", taken);
    }
    row("prepare", prepare_time);
    if let Some(taken) = mesh_time {
        row("virtual mesh", taken);
    }
    let mut fit_time = (0.0, 0.0);
    for taken in &times {
        add(&mut fit_time, *taken);
    }
    let count = times.len();
    let name = format!("fits, {count} start{}", if count == 1 { "" } else { "s" });
    row(&name, fit_time);
    // Of one run from the files to the results: of each part, its minimum or median.
    let mut total = fit_time;
    for taken in [Some(load_time), fields_time, Some(prepare_time), mesh_time] {
        add(&mut total, taken.unwrap_or_default());
    }
    row("total", total);

    // FE stress is in the global frame, so it compares with small strain only.
    if formulation == Formulation::SmallStrain
        && !M::ANISOTROPIC
        && let [test] = &tests[..]
        && let Source::Prepared(dataset) = &test.what.source
        && let Some(expected) = dataset.load_fe_stress()?
    {
        let found = stress_at(
            dataset.truth,
            dataset.elasticity,
            options.unloading,
            problems[0].strain(),
        )?;
        let errors = stress_errors(&found, &expected)?;
        println!("\nstress at the true parameters against FE, MPa");
        println!("{:<18}{:>11}{:>11}", "", "RMS", "max");
        for (name, e) in ["s11", "s22", "s12"].into_iter().zip(errors) {
            println!("{name:<18}{:>11.3}{:>11.3}", e.rms, e.max);
        }
    }

    if options.scalar {
        run_scalar(options, &starts, &tests[0])?;
    }
    if options.check_steps {
        let best = (fits.iter().map(|(_, fit)| fit))
            .filter(|fit| fit.converged)
            .min_by(|a, b| a.ssr.total_cmp(&b.ssr));
        match best {
            Some(fit) => check_steps(options, &tests, &problems, fit.params, limits)?,
            None => println!("\nload steps: no fit converged, so there is nothing to check"),
        }
    }
    Ok(())
}

/// Minimum and median of one more test.
fn add(sum: &mut (f64, f64), (min, median): (f64, f64)) {
    sum.0 += min;
    sum.1 += median;
}
