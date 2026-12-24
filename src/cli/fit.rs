//! The fits: all starting points, the check of the load steps and the scalar reference.

use std::error::Error;
use std::path::Path;
use std::time::Instant;

use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::fast::{
    Bounds, Elasticity, FastError, FastModel, Fit, LinearHardeningParams, LmOptions, LudwikParams,
    PackedStrain, Parameters, Problem, SensitivityFields, SensitivityKind, SensitivityOptions,
    StressHistory, SwiftParams, Unloading, VoceParams, identify_tests,
    identify_tests_with_sensitivity,
};
use vfm_rust::io::datasets::{Formulation, Truth, stress_errors};
use vfm_rust::models::Coords;
use vfm_rust::reference::kinematics;
use vfm_rust::reference::optimization::LevenbergMarquardtOptimizer;
use vfm_rust::strain::load_steps::{self, CURVES_FROM, FEWEST_STEPS, LARGEST_CHANGE};
use vfm_rust::vfs::create_uniform_c22_virtual_field;
use vfm_rust::{StrainInput, TimeSeries};

use super::laws::{Law, points};
use super::options::{LawName, Options, Source};
use super::print::{
    print_bending, print_dropped, print_header, print_noise, print_row, print_source, print_truth,
    print_unloading,
};
use super::read::{Input, Kinematics, prepare, read};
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

pub(super) fn run(options: &Options) -> Result<(), Box<dyn Error>> {
    match options.law {
        LawName::Linear => run_law::<LinearHardeningParams>(options),
        LawName::Ludwik => run_law::<LudwikParams>(options),
        LawName::Swift => run_law::<SwiftParams>(options),
        LawName::Voce => run_law::<VoceParams>(options),
    }
}

fn run_law<M: Law>(options: &Options) -> Result<(), Box<dyn Error>> {
    let repeats = options.repeats;
    let source = &options.source;
    let elasticity = source.elasticity();
    let truth = source.truth().and_then(M::from_truth);
    let (starts, bounds) = points::<M>(&options.starts, &options.lower, &options.upper)?;

    let formulation = options.formulation.unwrap_or_else(|| match source {
        Source::Prepared(dataset) => dataset.default_formulation(),
        Source::PreparedFolder(folder) if !Path::new(&folder.path).join("F").is_dir() => {
            Formulation::SmallStrain
        }
        Source::PreparedFolder(..) => Formulation::LargeDeformation,
        Source::Displacements(_) => Formulation::LargeDeformation,
    });

    let loaded = read(source, formulation, repeats)?;
    let input = &loaded.input;
    let prepared = time(repeats, || prepare(elasticity, input))?;
    let problem = prepared.result.with_unloading(options.unloading);

    let description = match source {
        Source::Prepared(dataset) => Some(dataset.description.as_str()),
        Source::PreparedFolder(folder) => {
            Some(folder.description.as_deref().unwrap_or("prepared strain"))
        }
        Source::Displacements(raw) => raw.description.as_deref(),
    };
    println!(
        "{}: {}",
        source.name(),
        description.unwrap_or("raw displacements")
    );
    println!(
        "{} points x {} steps, ROI height {:.2} mm, E = {}, nu = {}",
        problem.strain().len(),
        problem.strain().ntime(),
        input.coords.calc_roi_height(),
        elasticity.youngs_modulus,
        elasticity.poisson_ratio,
    );
    if let Source::Displacements(raw) = source {
        print_source(raw);
    }
    if let Some((found, _)) = &loaded.fields {
        print_dropped(found);
        print_bending(found);
    }
    println!(
        "formulation: {}",
        match formulation {
            Formulation::SmallStrain => "small strain",
            Formulation::LargeDeformation => "large deformation",
        }
    );
    if let Some(truth) = source.truth() {
        print_truth::<M>(truth);
    }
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
                SensitivityFields::<M>::for_model(&problem, &input.coords, settings)
            })?;
            mesh_time = Some((mesh.min, mesh.median));
            println!(
                "virtual fields: {kind:?} sensitivity, mesh {:?}, dX = {}, scaling fraction {}, \
                 update {:?}",
                settings.elements, settings.perturbation, settings.scaling_fraction, options.update,
            );
            println!("SSR is scaled, so it has no unit");
            let problem = prepare(elasticity, input)?.with_unloading(options.unloading);
            Some([(problem, mesh.result)])
        }
        None => {
            println!("virtual fields: uniform; SSR in N^2");
            None
        }
    };

    if options.unloading != Unloading::Elastic {
        println!("elastic steps after plastic ones: {:?}", options.unloading);
    }

    print_header(truth);
    let mut found = None;
    let limits = bounds.as_ref();
    let mut fits = Vec::new();
    for &start in &starts {
        let lm = LmOptions::default();
        let fit = match &mut sensitivity {
            Some(tests) => time(repeats, || {
                identify_tests_with_sensitivity(tests, start, limits, &lm, options.update)
            })?,
            None => {
                let tests = std::slice::from_ref(&problem);
                time(repeats, || identify_tests(tests, start, limits, &lm))?
            }
        };
        print_row(start, &fit.result, truth, limits, (fit.min, fit.median));
        if fit.result.converged {
            // With sensitivity-based fields, before the next start changes them.
            if let (None, Some(folder)) = (found, &options.write) {
                let used = sensitivity.as_ref().map(|[(problem, _)]| problem);
                let model = (elasticity, options.unloading);
                write_results(folder, fit.result.params, model, input, &problem, used)?;
            }
            found = found.or(Some(fit.result.params));
        }
        fits.push((start, fit.result));
    }
    if let Some(folder) = &options.write {
        write_fits(folder, &fits)?;
    }
    if let Some(params) = found {
        print_unloading(problem.count_unloading(params)?);
    }
    if let (Source::Displacements(raw), Some((fields, _))) = (source, &loaded.fields)
        && let Some(modes) = &fields.modes
    {
        let y0 = found.map(|p: M| p.initial_yield_stress());
        print_noise(raw, modes, y0, elasticity);
    }
    println!("\n{:<18}{:>11}{:>11}", "", "min ms", "median ms");
    println!(
        "{:<18}{:>11.3}{:>11.3}",
        "load", loaded.load.0, loaded.load.1
    );
    if let Some((_, (min, median))) = loaded.fields {
        println!("{:<18}{min:>11.3}{median:>11.3}", "F and areas");
    }
    println!(
        "{:<18}{:>11.3}{:>11.3}",
        "prepare", prepared.min, prepared.median
    );
    if let Some((min, median)) = mesh_time {
        println!("{:<18}{min:>11.3}{median:>11.3}", "virtual mesh");
    }

    // FE stress is in the global frame, so it compares with small strain only.
    if formulation == Formulation::SmallStrain
        && let Source::Prepared(dataset) = source
        && let Some(expected) = dataset.load_fe_stress()?
    {
        let found = stress_at(
            dataset.truth,
            elasticity,
            options.unloading,
            problem.strain(),
        )?;
        let errors = stress_errors(&found, &expected)?;
        println!("\nstress at the true parameters against FE, MPa");
        println!("{:<18}{:>11}{:>11}", "", "RMS", "max");
        for (name, e) in ["s11", "s22", "s12"].into_iter().zip(errors) {
            println!("{name:<18}{:>11.3}{:>11.3}", e.rms, e.max);
        }
    }

    if options.scalar {
        run_scalar(options, &starts, input)?;
    }
    if options.check_steps {
        let best = (fits.iter().map(|(_, fit)| fit))
            .filter(|fit| fit.converged)
            .min_by(|a, b| a.ssr.total_cmp(&b.ssr));
        match best {
            Some(fit) => check_steps(options, input, &problem, fit.params, limits)?,
            None => println!("\nload steps: no fit converged, so there is nothing to check"),
        }
    }
    Ok(())
}

/// `--check-steps`: fit each half of the load steps from `all`, the fit of all of them,
/// and report how far the flow curve moves. `problem` is that of all steps.
fn check_steps<M: Law>(
    options: &Options,
    input: &Input,
    problem: &Problem,
    all: M,
    limits: Option<&Bounds<M>>,
) -> Result<(), Box<dyn Error>> {
    let (elasticity, unloading) = (options.source.elasticity(), options.unloading);
    let steps = problem.strain().ntime();
    let fewest = load_steps::fewest_to_halve(M::NAMES.len());
    if steps < fewest {
        println!(
            "\nload steps: {steps} are too few to halve; --check-steps needs at least {fewest} \
             for {} hardening, and a test with fewer than {FEWEST_STEPS} has too few",
            M::TITLE
        );
        return Ok(());
    }
    let mut plastic = FastModel::new(elasticity, all)?
        .with_unloading(unloading)
        .plastic_strain(problem.strain());
    let top = load_steps::percentile(&mut plastic, 0.99);
    if top <= CURVES_FROM {
        println!(
            "\nload steps: the plastic strain reached, {top:.5}, is below {CURVES_FROM}, so \
             there is no flow curve to compare"
        );
        return Ok(());
    }

    println!(
        "\nload steps: every second one left out, once for each half; largest change of the \
         flow curve from that of all steps, plastic strain {CURVES_FROM} to {top:.4}"
    );
    print!("{:<8}{:>6}", "", "steps");
    for (name, (column, _)) in M::NAMES.iter().zip(M::COLUMNS) {
        print!("{name:>column$}");
    }
    println!("{:>11}", "change");
    let row = |name: &str, count: usize, params: M| {
        print!("{name:<8}{count:>6}");
        for (value, (column, decimals)) in params.values().as_ref().iter().zip(M::COLUMNS) {
            print!("{value:>column$.decimals$}");
        }
    };
    row("all", steps, all);
    println!();

    let curve = |params: M| {
        let law = params.scalar();
        move |p: f64| law.yield_stress(p).0
    };
    for (name, kept) in ["even", "odd"].into_iter().zip(load_steps::halves(steps)) {
        let half = input.at_steps(&kept).ok_or("a load step is missing")?;
        let fit = prepare(elasticity, &half)
            .map(|problem| problem.with_unloading(unloading))
            .and_then(|problem| {
                let lm = LmOptions::default();
                match options.kind {
                    Some(kind) => {
                        let settings = SensitivityOptions {
                            kind,
                            ..options.sensitivity
                        };
                        let mesh =
                            SensitivityFields::<M>::for_model(&problem, &half.coords, settings)?;
                        let mut tests = [(problem, mesh)];
                        identify_tests_with_sensitivity(
                            &mut tests,
                            all,
                            limits,
                            &lm,
                            options.update,
                        )
                    }
                    None => identify_tests(&[problem], all, limits, &lm),
                }
            });
        match fit {
            Ok(fit) => {
                row(name, kept.len(), fit.params);
                let change = load_steps::curve_change(curve(fit.params), curve(all), top);
                let active = limits.map_or_else(Vec::new, |b| b.active(&fit.params));
                println!(
                    "{change:>10.3}%{}{}",
                    if fit.converged { "" } else { "  NOT CONVERGED" },
                    if active.is_empty() {
                        String::new()
                    } else {
                        format!("  ON A BOUND: {}", active.join(", "))
                    }
                );
            }
            Err(error) => println!("{name:<8}{:>6}  no fit: {error}", kept.len()),
        }
    }
    if options.kind == Some(SensitivityKind::Incremental) {
        println!(
            "NOTE: not valid for incremental fields: a small change does not show that there \
             are enough steps (docs/lessons/load-steps.md)"
        );
    } else {
        println!(
            "guidance: with a change above {LARGEST_CHANGE}% in stress, or fewer than \
             {FEWEST_STEPS} steps, the result depends on the load steps; many noisy steps can \
             cause it too"
        );
    }
    Ok(())
}

/// Single runs: each takes seconds.
fn run_scalar<M: Law>(
    options: &Options,
    starts: &[M],
    input: &Input,
) -> Result<(), Box<dyn Error>> {
    let elasticity = options.source.elasticity();
    let truth = options.source.truth().and_then(M::from_truth);
    let coords = &input.coords;
    // The reference sums over the whole grid, where its stress is zero outside the
    // specimen, so the area there, NaN from displacements, must be a number.
    let area = coords.area.mapv(|a| if a.is_finite() { a } else { 0.0 });
    let coords = &Coords::from_arrays(coords.x.clone(), coords.y.clone(), area);
    let (strain, field) = match &input.kinematics {
        Kinematics::LargeDeformation(f) => (
            kinematics::log_strain(f)?.compute_increments(),
            kinematics::material_virtual_field(f, &input.uniform_gradient())?,
        ),
        Kinematics::SmallStrain(e) => {
            let (ny, nx) = e.shape;
            let field = create_uniform_c22_virtual_field(
                ny,
                nx,
                e.ntime(),
                input.force.len(),
                coords.calc_roi_height(),
            );
            (e.compute_increments(), field)
        }
    };
    let strain = StrainInput::StrainIncr(strain);
    let fields = [field];
    let optimizer = LevenbergMarquardtOptimizer {
        volume_change: matches!(input.kinematics, Kinematics::LargeDeformation(_)),
        ..Default::default()
    };
    let unbounded = if M::BOUNDS.is_some() || options.lower.is_some() {
        ", without bounds"
    } else {
        ""
    };
    println!("\nscalar reference, 1 thread, single run{unbounded}");
    print_header(truth);
    for &start in starts {
        let mut model = VMPlasticity::new(
            elasticity.youngs_modulus,
            elasticity.poisson_ratio,
            start.scalar(),
        )
        .with_unloading(options.unloading);
        let fit = time(1, || {
            optimizer.optimize(&mut model, &strain, &fields, coords, &input.force)
        })?;
        let mut values = start.values();
        values.as_mut().copy_from_slice(&fit.result.parameters);
        let result = Fit {
            params: M::from_values(values),
            ssr: fit.result.cost,
            evaluations: fit.result.stress_evaluations,
            field_updates: 0,
            converged: fit.result.converged,
        };
        print_row(start, &result, truth, None, (fit.min, fit.median));
    }
    Ok(())
}
