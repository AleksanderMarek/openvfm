//! The printed tables and lines.

use vfm_rust::fast::{
    Bounds, Elasticity, Fit, LinearHardeningParams, LudwikParams, Parameters, UnloadingCount,
};
use vfm_rust::io::datasets::Truth;
use vfm_rust::strain::displacement::Spacing;
use vfm_rust::strain::local_fit::{EDGE_WIDENING, suggested_width};
use vfm_rust::strain::modes::{MIN_STEPS, ModesFound};

use super::laws::Law;
use super::options::{Method, Raw};
use super::read::FieldsFound;

/// Width of the first column.
fn start_width<M: Law>() -> usize {
    if M::NAMES.len() > 2 { 22 } else { 18 }
}

pub(super) fn print_header<M: Law>(truth: Option<M>) {
    let error = if truth.is_some() { "error" } else { "" };
    let width = if truth.is_some() { 9 } else { 0 };
    let first = start_width::<M>();
    print!("\n{:<first$}", format!("start ({})", M::NAMES.join(", ")));
    for (name, (column, _)) in M::NAMES.iter().zip(M::COLUMNS) {
        print!("{name:>column$}{error:>width$}");
    }
    println!(
        "{:>13}{:>7}{:>9}{:>11}{:>11}",
        "SSR", "evals", "updates", "min ms", "median ms"
    );
}

pub(super) fn print_row<M: Law>(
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
    for (i, (column, decimals)) in M::COLUMNS.iter().enumerate() {
        print!("{:>column$.decimals$}", found[i]);
        if let Some(truth) = &truth {
            let error = format!("{:+.2}%", (found[i] / truth[i] - 1.0) * 100.0);
            print!("{error:>9}");
        }
    }
    let active = bounds.map_or_else(Vec::new, |b| b.active(&fit.params));
    println!(
        "{:>13.6}{:>7}{:>9}{:>11.3}{:>11.3}{}{}",
        fit.ssr,
        fit.evaluations,
        fit.field_updates,
        min,
        median,
        if fit.converged { "" } else { "  NOT CONVERGED" },
        if active.is_empty() {
            String::new()
        } else {
            format!("  ON A BOUND: {}", active.join(", "))
        }
    );
}

/// `Y0 = 210, H = 1600`
fn listed<M: Parameters>(params: M) -> String {
    let values = params.values();
    let pairs = M::NAMES.iter().zip(values.as_ref());
    let pairs: Vec<String> = pairs.map(|(name, v)| format!("{name} = {v}")).collect();
    pairs.join(", ")
}

pub(super) fn print_truth<M: Law>(truth: Truth) {
    let (law, values) = match truth {
        Truth::Linear(params) => (LinearHardeningParams::TITLE, listed(params)),
        Truth::Ludwik(params) => (LudwikParams::TITLE, listed(params)),
    };
    println!("truth: {values} MPa");
    if M::from_truth(truth).is_none() {
        println!(
            "NOTE: the data were made with {law} hardening, and the fit is with {}: its \
             parameters have no true values here, so no errors are given",
            M::TITLE
        );
    }
}

pub(super) fn print_source(raw: &Raw) {
    let smoothing = match raw.method {
        Method::Gaussian {
            smoothing: Some(s),
            spacing,
        } => format!(
            "{} window of {} points, sigma {}",
            if spacing == Spacing::Mean {
                "MATLAB"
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

pub(super) fn print_dropped(found: &FieldsFound) {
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
pub(super) fn print_bending(found: &FieldsFound) {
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

/// How many point-steps `--unloading` is about.
pub(super) fn print_unloading(count: UnloadingCount) {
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
