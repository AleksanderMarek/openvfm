//! `--check-steps`: whether the mechanical tests have enough load steps.

use std::error::Error;

use vfm_rust::fast::{Bounds, FastModel, Problem, SensitivityKind};
use vfm_rust::strain::load_steps::{
    self, CURVES_FROM, FEWEST_STEPS, LARGEST_CHANGE, LARGEST_CHANGE_OF_R,
};

use super::fit::{ReadTest, fit_from, with_fields};
use super::materials::{Behaviour, Material};
use super::options::Options;
use super::print::bounds_reached;
use super::read::prepare;

/// The plastic strain which 1% of all points and load steps exceed.
pub(super) fn largest_plastic_strain<M: Material>(
    tests: &[ReadTest],
    problems: &[Problem],
    params: M,
    options: &Options,
) -> Result<f64, Box<dyn Error>> {
    let mut plastic = Vec::new();
    for (test, problem) in tests.iter().zip(problems) {
        let model = FastModel::new(test.what.source.elasticity(), params)?;
        let model = model.with_unloading(options.unloading);
        plastic.extend(model.plastic_strain(problem.strain()));
    }
    Ok(load_steps::percentile(&mut plastic, 0.99))
}

/// Fit each half of the load steps from `all`, the fit of all of them, and report how far
/// the flow curve moves, for an anisotropic material that of every angle, and r.
/// `problems` are those of all steps.
pub(super) fn check_steps<M: Material>(
    options: &Options,
    tests: &[ReadTest],
    problems: &[Problem],
    all: M,
    limits: Option<&Bounds<M>>,
) -> Result<(), Box<dyn Error>> {
    let counts: Vec<usize> = problems.iter().map(|p| p.strain().ntime()).collect();
    let steps: usize = counts.iter().sum();
    let fewest = load_steps::fewest_to_halve(M::NAMES.len());
    if steps < fewest || counts.iter().any(|count| *count < 3) {
        let material = match M::ANISOTROPIC {
            true => format!("{} with {} hardening", M::TITLE, M::LAW),
            false => format!("{} hardening", M::LAW),
        };
        println!(
            "\nload steps: {steps} are too few to halve; --check-steps needs at least {fewest} \
             for {material}, and a test with fewer than {FEWEST_STEPS} has too few"
        );
        return Ok(());
    }
    let top = largest_plastic_strain(tests, problems, all, options)?;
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
    let whole = Behaviour::of(&all);
    print!("{:<8}{:>6}", "", "steps");
    if whole.is_some() {
        println!("{:>14}{:>10}{:>14}", "any angle", "r", "equibiaxial");
    } else {
        for (name, (column, _)) in M::NAMES.iter().zip(M::columns()) {
            print!("{name:>column$}");
        }
        println!("{:>11}", "change");
    }
    let row = |name: &str, count: usize, params: M| {
        print!("{name:<8}{count:>6}");
        if !M::ANISOTROPIC {
            for (value, (column, decimals)) in params.values().as_ref().iter().zip(M::columns()) {
                print!("{value:>column$.decimals$}");
            }
        }
    };
    row("all", steps, all);
    println!();

    let curve = |params: M| {
        let law = params.hardening();
        move |p: f64| law.yield_stress(p).0
    };
    for (half, name) in ["even", "odd"].into_iter().enumerate() {
        let mut inputs = Vec::new();
        for (test, count) in tests.iter().zip(&counts) {
            let kept = &load_steps::halves(*count)[half];
            let input = test.loaded.input.at_steps(kept);
            inputs.push(input.ok_or("a load step is missing")?);
        }
        let kept = (counts.iter())
            .map(|count| load_steps::halves(*count)[half].len())
            .sum();
        let fit = (tests.iter().zip(&inputs))
            .map(|(test, input)| prepare::<M>(test.what, input, options))
            .collect::<Result<Vec<_>, _>>()
            .and_then(|problems| {
                if options.kind.is_none() {
                    return fit_from(all, &problems, &mut None, limits, options);
                }
                let coords = inputs.iter().map(|input| &input.coords);
                let mut sensitivity = with_fields(problems, coords, options)?;
                fit_from(all, &[], &mut sensitivity, limits, options)
            });
        match fit {
            Ok(fit) => {
                row(name, kept, fit.params);
                if let (Some(whole), Some(half)) = (&whole, Behaviour::of(&fit.params)) {
                    let change = half.difference(whole, top);
                    print!("{:>13.3}%{:>10.4}", change.stress, change.r);
                    print!("{:>13.3}%", change.biaxial);
                } else {
                    let change = load_steps::curve_change(curve(fit.params), curve(all), top);
                    print!("{change:>10.3}%");
                }
                println!(
                    "{}{}",
                    if fit.converged { "" } else { "  NOT CONVERGED" },
                    bounds_reached(limits, &fit.params)
                );
            }
            Err(error) => println!("{name:<8}{kept:>6}  no fit: {error}"),
        }
    }
    if options.kind == Some(SensitivityKind::Incremental) {
        println!(
            "NOTE: not valid for incremental fields: a small change does not show that there \
             are enough steps (docs/lessons/load-steps.md)"
        );
    } else {
        let or_r = match M::ANISOTROPIC {
            true => format!(" or {LARGEST_CHANGE_OF_R} in r"),
            false => String::new(),
        };
        println!(
            "guidance: with a change above {LARGEST_CHANGE}% in stress{or_r}, or fewer than \
             {FEWEST_STEPS} steps, the result depends on the load steps; many noisy steps can \
             cause it too"
        );
    }
    Ok(())
}
