//! The printed tables and lines.

use vfm_rust::fast::{
    Bounds, Elasticity, Fit, LinearHardeningParams, LudwikParams, Parameters, Problem,
    UnloadingCount,
};
use vfm_rust::io::datasets::{Formulation, Truth};
use vfm_rust::strain::displacement::Spacing;
use vfm_rust::strain::local_fit::{EDGE_WIDENING, suggested_width};
use vfm_rust::strain::modes::{MIN_STEPS, ModesFound};

use super::fit::ReadTest;
use super::laws::Law;
use super::materials::Material;
use super::read::FieldsFound;
use super::sources::{Group, Method, Raw, Source};

fn formulation_name(formulation: Formulation) -> &'static str {
    match formulation {
        Formulation::SmallStrain => "small strain",
        Formulation::LargeDeformation => "large deformation",
    }
}

/// Between the pull, along y, and the rolling direction, from 0 to 90 degrees.
fn pull_angle(material_angle: f64) -> f64 {
    ((180.0 - material_angle).rem_euclid(180.0) - 90.0).abs()
}

/// Only for a material with axes.
fn print_axes<M: Material>() {
    if M::ANISOTROPIC {
        println!("material: {} with {} hardening", M::TITLE, M::LAW);
    }
}

/// What came with one mechanical test, for displacements.
fn print_displacements(test: &ReadTest) {
    if let Source::Displacements(raw) = &test.what.source {
        print_source(raw);
    }
    if let Some((found, _)) = &test.loaded.fields {
        print_dropped(found);
        print_bending(found);
    }
}

/// The trim of F or strain; that of displacements is printed with them.
fn print_trim(test: &ReadTest) {
    if let Some(trim) = &test.loaded.trim {
        println!(
            "{}: trim of {}: rows {}..{}, columns {}..{}",
            test.what.name,
            test.loaded.data.name(),
            trim.rows.start,
            trim.rows.end,
            trim.cols.start,
            trim.cols.end
        );
    }
}

/// The one mechanical test.
pub(super) fn print_single<M: Material>(test: &ReadTest, problem: &Problem) {
    let source = &test.what.source;
    let default = match source {
        Source::Displacements(_) => "raw displacements",
        _ => "prepared data",
    };
    println!(
        "{}: {}",
        test.what.name,
        source.description().unwrap_or(default)
    );
    let elasticity = source.elasticity();
    println!(
        "{} points x {} steps, ROI height {:.2} mm, E = {}, nu = {}",
        problem.strain().len(),
        problem.strain().ntime(),
        test.loaded.input.coords.calc_roi_height(),
        elasticity.youngs_modulus,
        elasticity.poisson_ratio,
    );
    print_displacements(test);
    println!(
        "formulation: {}, from {}",
        formulation_name(test.formulation),
        test.loaded.data.name()
    );
    print_trim(test);
    print_axes::<M>();
    if let (Some(angle), true) = (test.what.angle, M::ANISOTROPIC) {
        println!(
            "material angle {angle} degrees, from x to the rolling direction: pulled at {} \
             degrees to the rolling direction",
            pull_angle(angle)
        );
    }
}

/// The mechanical tests of a folder, in the order in which they are fitted.
pub(super) fn print_several<M: Material>(group: &Group, tests: &[ReadTest], problems: &[Problem]) {
    let description = group.description.as_deref().unwrap_or("folders with data");
    println!("{}: {description}", group.folder);
    if !group.skipped.is_empty() {
        println!("skipped, no data: {}", group.skipped.join(", "));
    }
    let names = tests.iter().map(|t| t.what.name.chars().count());
    let first = names.max().unwrap_or(0).max(15) + 1;
    println!(
        "\n{:<first$}{:<15}{:>14}{:>8}{:>9}{:>7}{:>10}{:>7}",
        "mechanical test", "data", "material angle", "pull", "points", "steps", "E", "nu"
    );
    for (test, problem) in tests.iter().zip(problems) {
        let source = &test.what.source;
        let data = test.loaded.data.name();
        let angle = test.what.angle;
        let written = |angle: Option<f64>| angle.map_or("-".to_string(), |a| a.to_string());
        let elasticity = source.elasticity();
        println!(
            "{:<first$}{data:<15}{:>14}{:>8}{:>9}{:>7}{:>10}{:>7}",
            test.what.name,
            written(angle),
            written(angle.map(pull_angle)),
            problem.strain().len(),
            problem.strain().ntime(),
            elasticity.youngs_modulus,
            elasticity.poisson_ratio
        );
    }
    println!(
        "material angle: from x to the rolling direction; pull: from the rolling direction to y; \
         in degrees\n"
    );
    for test in tests {
        if let Source::Displacements(_) = &test.what.source {
            print!("{}: ", test.what.name);
            print_displacements(test);
        }
        print_trim(test);
    }
    match tests {
        [_] => println!("one mechanical test"),
        _ => println!("{} mechanical tests, fitted together", tests.len()),
    }
    println!("formulation: {}", formulation_name(tests[0].formulation));
    print_axes::<M>();
}

/// `  ON A BOUND: Y0, n`, or nothing.
pub(super) fn bounds_reached<M: Material>(bounds: Option<&Bounds<M>>, params: &M) -> String {
    match bounds.map_or_else(Vec::new, |b| b.active(params)) {
        active if active.is_empty() => String::new(),
        active => format!("  ON A BOUND: {}", active.join(", ")),
    }
}

/// Width of the first column.
fn start_width<M: Material>() -> usize {
    if M::NAMES.len() > 2 { 22 } else { 18 }
}

pub(super) fn print_header<M: Material>(truth: Option<M>) {
    let error = if truth.is_some() { "error" } else { "" };
    let width = if truth.is_some() { 9 } else { 0 };
    let first = start_width::<M>();
    print!("\n{:<first$}", format!("start ({})", M::NAMES.join(", ")));
    for (name, (column, _)) in M::NAMES.iter().zip(M::columns()) {
        print!("{name:>column$}{error:>width$}");
    }
    println!(
        "{:>13}{:>7}{:>9}{:>11}{:>11}",
        "SSR", "evals", "updates", "min ms", "median ms"
    );
}

pub(super) fn print_row<M: Material>(
    start: M,
    fit: &Fit<M>,
    truth: Option<M>,
    bounds: Option<&Bounds<M>>,
    (min, median): (f64, f64),
) {
    let start: Vec<String> = (start.values().as_ref().iter().map(f64::to_string)).collect();
    let first = start_width::<M>();
    print!("{:<first$}", start.join(", "));
    let (found, truth) = (fit.params.values(), truth.map(|t| t.values()));
    for (i, (column, decimals)) in M::columns().iter().enumerate() {
        print!("{:>column$.decimals$}", found[i]);
        if let Some(truth) = &truth {
            let error = format!("{:+.2}%", (found[i] / truth[i] - 1.0) * 100.0);
            print!("{error:>9}");
        }
    }
    println!(
        "{:>13.6}{:>7}{:>9}{:>11.3}{:>11.3}{}{}",
        fit.ssr,
        fit.evaluations,
        fit.field_updates,
        min,
        median,
        if fit.converged { "" } else { "  NOT CONVERGED" },
        bounds_reached(bounds, &fit.params)
    );
}

/// `Y0 = 210, H = 1600`
fn listed<M: Parameters>(params: M) -> String {
    let values = params.values();
    let pairs = M::NAMES.iter().zip(values.as_ref());
    let pairs: Vec<String> = pairs.map(|(name, v)| format!("{name} = {v}")).collect();
    pairs.join(", ")
}

pub(super) fn print_truth<M: Material>(truth: Truth) {
    let (law, values) = match truth {
        Truth::Linear(params) => (<LinearHardeningParams as Law>::TITLE, listed(params)),
        Truth::Ludwik(params) => (<LudwikParams as Law>::TITLE, listed(params)),
    };
    println!("truth: {values} MPa");
    if M::ANISOTROPIC {
        println!(
            "NOTE: the data were made with von Mises and {law} hardening, of which {} is a \
             general form: no errors are given",
            M::TITLE
        );
    } else if M::from_truth(truth).is_none() {
        println!(
            "NOTE: the data were made with {law} hardening, and the fit is with {}: its \
             parameters have no true values here, so no errors are given",
            M::LAW
        );
    }
}

fn print_source(raw: &Raw) {
    let smoothing = match raw.method {
        Method::Gaussian {
            smoothing: Some(s),
            spacing,
        } => format!(
            "{} window of {} points, sigma {}",
            if spacing == Spacing::Mean {
                "off-centre"
            } else {
                "centred"
            },
            s.window,
            s.sigma
        ),
        Method::Gaussian {
            smoothing: None, ..
        } => "none".to_string(),
        Method::Linear { sigma } => format!("local linear fit, sigma {sigma}"),
        Method::Quadratic { sigma } => {
            let edge = EDGE_WIDENING * sigma;
            format!("local quadratic fit, sigma {sigma}, {edge:.2} at the outermost points")
        }
        Method::ByEdge { sigma } => {
            let edge = EDGE_WIDENING * sigma;
            format!(
                "local fit by kind of edge, sigma {sigma}: quadratic at notches and holes, \
                 {edge:.2} at their outermost points, linear elsewhere"
            )
        }
    };
    let trim = raw.trim.as_ref().map_or_else(
        || "none".to_string(),
        |t| format!("rows {:?}, columns {:?}", t.rows, t.cols),
    );
    println!(
        "thickness {} mm, smoothing: {smoothing}; trim: {trim}",
        raw.thickness
    );
    if raw.ends > 0 {
        println!("{} rows removed at each loaded end", raw.ends);
    }
    if let Some(folder) = &raw.unloaded {
        println!("mean of the images in {} subtracted", folder.display());
    }
}

fn print_dropped(found: &FieldsFound) {
    /// Positions to print.
    const MOST: usize = 20;
    let count = found.dropped.len();
    if count == 0 {
        return;
    }
    let positions: Vec<String> = found.dropped[..count.min(MOST)]
        .iter()
        .map(|(row, col)| format!("({row}, {col})"))
        .collect();
    let more = count.saturating_sub(MOST);
    let more = if more > 0 {
        format!(" and {more} more")
    } else {
        String::new()
    };
    println!(
        "dropped {count} point{} without a neighbour along an axis, {:.3} mm^3 or {:.3}% of the \
         specimen, at (row, column) {}{more}",
        if count == 1 { "" } else { "s" },
        found.dropped_area.0,
        100.0 * found.dropped_area.1,
        positions.join(", ")
    );
}

/// Nothing for data without the displacement out of the plane.
fn print_bending(found: &FieldsFound) {
    match &found.bending {
        Some(b) => println!(
            "bending removed, by a polynomial of order {} for W: at the surface up to {:.0}e-6, \
             twist up to {:.0}e-6; W leaves it by {:.4} mm RMS",
            b.order,
            1e6 * b.bending,
            1e6 * b.twist,
            b.residual
        ),
        None if found.has_uz => println!("bending kept: F is that of the measured face"),
        None => {}
    }
}

/// The noise in `F` and, for local fits, the width which suits it at the yield stress
/// `y0` which was found.
pub(super) fn print_noise(raw: &Raw, modes: &ModesFound, y0: Option<f64>, elasticity: Elasticity) {
    println!(
        "\nmodes in time kept: {} of {}",
        modes.kept,
        modes.singular_values.len()
    );
    let Some(noise) = modes.noise else {
        println!("noise of F: not known from fewer than {MIN_STEPS} load steps");
        return;
    };
    println!(
        "noise of F which changes between steps, before that: {:.1}e-6 RMS",
        1e6 * noise
    );
    if let (Method::Linear { sigma }, Some(y0)) = (raw.method, y0) {
        let width = suggested_width(sigma, noise, y0 / elasticity.youngs_modulus);
        println!(
            "suggested --smoothing {width:.1} for Y0 = {y0:.1} (used: {sigma}); wider if the \
             reference image is noisy, which this does not see"
        );
    }
}

/// How many point-steps `--unloading` is about, one count for each mechanical test.
pub(super) fn print_unloading(counts: &[UnloadingCount]) {
    let sum = |of: fn(&UnloadingCount) -> usize| counts.iter().map(of).sum();
    let count = UnloadingCount {
        plastic: sum(|c| c.plastic),
        unloading: sum(|c| c.unloading),
        elastic_after_yield: sum(|c| c.elastic_after_yield),
    };
    let part = |n: usize| 100.0 * n as f64 / count.plastic.max(1) as f64;
    println!(
        "\nelastic right after a plastic step: {} point-steps, {:.2}% of the {} plastic ones \
         (elastic at any time after yield: {}, {:.2}%)",
        count.unloading,
        part(count.unloading),
        count.plastic,
        count.elastic_after_yield,
        part(count.elastic_after_yield),
    );
}
