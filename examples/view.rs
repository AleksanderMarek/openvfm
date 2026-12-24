//! Identify a dataset and write one HTML page of full-field maps, which opens in
//! a browser without a server or internet access.
//!
//! `cargo run --release --example view -- <dataset> [--fields uniform|total|incremental]
//! [--formulation small|large] [--dx 0.15] [--output target/view/<dataset>.html]`

use std::error::Error;
use std::path::PathBuf;
use std::process::ExitCode;

use vfm_rust::fast::SensitivityKind;
use vfm_rust::io::datasets::{Dataset, Datasets, Formulation, Truth};
use vfm_rust::io::report::{self, ViewOptions};

const TEMPLATE: &str = include_str!("view/template.html");

const USAGE: &str = "usage: view <dataset> [--fields uniform|total|incremental] \
[--formulation small|large] [--dx 0.15] [--output FILE.html]";

struct Arguments {
    dataset: Dataset,
    options: ViewOptions,
    output: PathBuf,
}

fn parse(mut args: impl Iterator<Item = String>) -> Result<Arguments, String> {
    let mut dataset = None;
    let mut options = ViewOptions::default();
    let mut output = None;
    while let Some(arg) = args.next() {
        let mut value = || args.next().ok_or(format!("{arg} needs a value"));
        match arg.as_str() {
            "--fields" => {
                options.fields = match value()?.as_str() {
                    "uniform" => None,
                    "total" => Some(SensitivityKind::Total),
                    "incremental" => Some(SensitivityKind::Incremental),
                    other => return Err(format!("unknown virtual fields '{other}'")),
                }
            }
            "--formulation" => {
                options.formulation = Some(match value()?.as_str() {
                    "small" => Formulation::SmallStrain,
                    "large" => Formulation::LargeDeformation,
                    other => return Err(format!("unknown formulation '{other}'")),
                })
            }
            "--dx" => {
                let text = value()?;
                options.perturbation = text
                    .parse()
                    .ok()
                    .filter(|dx| *dx > 0.0 && *dx < 1.0)
                    .ok_or(format!("--dx must be between 0 and 1, not '{text}'"))?;
            }
            "--output" => output = Some(PathBuf::from(value()?)),
            name if name.starts_with('-') => return Err(format!("unknown option {name}")),
            name => {
                dataset = Some(Dataset::find(name).map_err(|e| e.to_string())?);
            }
        }
    }
    let Some(dataset) = dataset else {
        let known = Datasets::of_repository().map_err(|e| e.to_string())?;
        let linear = known.prepared.iter();
        let linear = linear.filter(|d| matches!(d.truth, Truth::Linear(_)));
        let names: Vec<&str> = linear.map(|d| d.name.as_str()).collect();
        return Err(format!("which dataset? one of {}", names.join(", ")));
    };
    let output = output
        .unwrap_or_else(|| PathBuf::from("target/view").join(format!("{}.html", dataset.name)));
    Ok(Arguments {
        dataset,
        options,
        output,
    })
}

fn run(arguments: &Arguments) -> Result<(), Box<dyn Error>> {
    let report = report::build(&arguments.dataset, arguments.options)?;
    let html = report.to_html(TEMPLATE)?;
    if let Some(folder) = arguments.output.parent() {
        std::fs::create_dir_all(folder)?;
    }
    std::fs::write(&arguments.output, &html)?;
    println!(
        "Y0 = {:.4}, H = {:.3} MPa, {} evaluations{}",
        report.fit.params.y0,
        report.fit.params.h,
        report.fit.evaluations,
        if report.fit.converged {
            ""
        } else {
            ", NOT CONVERGED"
        }
    );
    println!(
        "{} maps, {:.1} MB, written to {}",
        report.maps.len(),
        html.len() as f64 / 1e6,
        arguments.output.display()
    );
    Ok(())
}

fn main() -> ExitCode {
    let arguments = match parse(std::env::args().skip(1)) {
        Ok(arguments) => arguments,
        Err(message) => {
            eprintln!("error: {message}\n{USAGE}");
            return ExitCode::from(2);
        }
    };
    match run(&arguments) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("error: {error}");
            ExitCode::FAILURE
        }
    }
}
