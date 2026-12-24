//! What the way from displacements to strain does to the identified parameters.
//!
//! `cargo run --release --example smoothing_study -- [OPTIONS] EXACT CLEAN [NOISY...]`
//!
//! Each argument is a folder in the layout of `data/full_data_displacement`: exact FE
//! displacements (`scripts/dic/fe_displacements.py`), and those from clean and noisy
//! images (`scripts/dic/correlate.py`).
//!
//! `--method LIST`  methods separated by commas, each one of
//!     g:SIGMA                  Gaussian smoothing and differences; g:0 for no smoothing
//!     p:ORDER:SIGMA[:WEIGHT]   local fit, with the weight of edge points [1]
//!   and, after a `/`, how many modes in time to keep: a number or `auto`.
//! `--unloaded DIR`  displacements of images taken before loading, whose mean is
//!     subtracted from the NOISY folders. They must share their reference image.
//! `--trim R0:R1,C0:C1`  rows and columns to identify from, or `none`
//!     [default: 1:108,1:206, the trim of `data/full_data`].
//! `--time`  the time of each method on CLEAN instead, minimum and median of 30 runs.
//!
//! Prints, with E = 200500 and large deformation,
//!
//! - RMS differences of the components of F in 1e-6, at all points and at those within
//!   two points of an edge: from the exact F, and from CLEAN by the same method;
//! - the noise which the modes show, as a user would see it, and the modes kept;
//! - Y0 and H for the uniform field and for total and incremental sensitivity
//!   (dX = 0.15).

use std::error::Error;
use std::path::{Path, PathBuf};
use std::time::Instant;

use ndarray::Array2;
use vfm_rust::fast::{Elasticity, Problem, SensitivityKind};
use vfm_rust::models::Coords;
use vfm_rust::strain::bending::Bending;
use vfm_rust::strain::displacement::{
    Displacements, GradientOptions, Smoothing, Spacing, Trim, specimen_fields,
};
use vfm_rust::strain::local_fit::{FitOptions, LocalFit, fitted_fields};
use vfm_rust::strain::modes::{Modes, ModesFound, keep_modes};
use vfm_rust::{Force, GradientSeries, VirtualGradient};

#[allow(dead_code)]
mod study;
use study::fit;

const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: 200_500.0,
    poisson_ratio: 0.3,
};
const THICKNESS: f64 = 1.5;
const DX: f64 = 0.15;
const RUNS: usize = 30;
const METHODS: &str = "g:0,g:2,g:2/auto,p:1:2,p:1:2/auto,p:1:2.7,p:1:2.7/auto,p:3:5:0.1/auto";

#[derive(Clone, Copy)]
enum Space {
    Gauss(f64),
    Fit(LocalFit),
}

struct Method {
    name: String,
    space: Space,
    modes: Modes,
}

impl Method {
    fn parse(name: &str) -> Result<Self, Box<dyn Error>> {
        let (space, modes) = name.split_once('/').unwrap_or((name, "all"));
        let modes = match modes {
            "all" => Modes::All,
            "auto" => Modes::Automatic,
            count => Modes::Count(count.parse()?),
        };
        let parts: Vec<&str> = space.split(':').collect();
        let space = match parts[..] {
            ["g", sigma] => Space::Gauss(sigma.parse()?),
            ["p", order, sigma, ref weight @ ..] if weight.len() < 2 => Space::Fit(LocalFit {
                order: order.parse()?,
                sigma: sigma.parse()?,
                edge_weight: weight.first().map_or(Ok(1.0), |w| w.parse())?,
            }),
            _ => return Err(format!("unknown method {name}").into()),
        };
        Ok(Self {
            name: name.to_string(),
            space,
            modes,
        })
    }

    fn run(
        &self,
        measured: &Displacements,
        trim: Option<Trim>,
    ) -> Result<(Coords, GradientSeries, ModesFound), Box<dyn Error>> {
        Ok(match self.space {
            Space::Fit(fit) => {
                let options = FitOptions {
                    fit,
                    modes: self.modes,
                    trim,
                    // The sheets are flat.
                    bending: Bending::Keep,
                };
                let (fields, modes) = fitted_fields(measured, THICKNESS, &options)?;
                (fields.coords, fields.deformation, modes)
            }
            Space::Gauss(sigma) => {
                let options = GradientOptions {
                    smoothing: (sigma > 0.0).then(|| Smoothing::centred(sigma)),
                    spacing: Spacing::PerAxis,
                    trim,
                    bending: Bending::Keep,
                };
                let mut fields = specimen_fields(measured, THICKNESS, &options)?;
                let modes = keep_modes(&mut fields.deformation, self.modes)?;
                (fields.coords, fields.deformation, modes)
            }
        })
    }
}

fn parse_trim(text: &str) -> Result<Option<Trim>, Box<dyn Error>> {
    if text == "none" {
        return Ok(None);
    }
    let range = |text: &str| -> Result<std::ops::Range<usize>, Box<dyn Error>> {
        let (start, end) = text.split_once(':').ok_or("a range is START:END")?;
        Ok(start.parse()?..end.parse()?)
    };
    let (rows, cols) = text.split_once(',').ok_or("--trim needs R0:R1,C0:C1")?;
    Ok(Some(Trim {
        rows: range(rows)?,
        cols: range(cols)?,
    }))
}

/// Points within two grid points of one without data.
fn near_edges(field: &Array2<f64>) -> Array2<bool> {
    let (rows, cols) = field.dim();
    Array2::from_shape_fn((rows, cols), |(r, c)| {
        r < 2
            || c < 2
            || (r - 2..=r + 2)
                .any(|r| (c - 2..=c + 2).any(|c| field.get((r, c)).is_none_or(|v| v.is_nan())))
    })
}

/// Root mean square difference in 1e-6, at all points and at the edges.
fn difference(a: &GradientSeries, b: &GradientSeries, edges: &Array2<bool>) -> [f64; 2] {
    let mut sums = [(0.0, 0.0); 2];
    for (a, b) in a.time_steps.iter().zip(&b.time_steps) {
        for (a, b) in a.components().into_iter().zip(b.components()) {
            for ((a, b), &edge) in a.iter().zip(b).zip(edges) {
                let square = (a - b).powi(2);
                if square.is_finite() {
                    for (sum, count) in &mut sums[..1 + usize::from(edge)] {
                        *sum += square;
                        *count += 1.0;
                    }
                }
            }
        }
    }
    sums.map(|(sum, count)| 1e6 * (sum / count).sqrt())
}

fn identify(
    coords: &Coords,
    deformation: &GradientSeries,
    force: &Force,
) -> Result<String, Box<dyn Error>> {
    let uniform = VirtualGradient::uniform_tension(
        deformation.shape,
        deformation.ntime(),
        coords.calc_roi_height(),
    );
    let mut problem =
        Problem::large_deformation(ELASTICITY, deformation, &[uniform], &coords.area, force)?;
    let fields = [
        None,
        Some((SensitivityKind::Total, DX)),
        Some((SensitivityKind::Incremental, DX)),
    ];
    let mut row = String::new();
    for fields in fields {
        row += &match fit(&mut problem, coords, fields)? {
            Some(fit) => format!(" | {:.2}, {:.0}", fit.params.y0, fit.params.h),
            None => " | not converged".to_string(),
        };
    }
    Ok(row)
}

fn time(
    methods: &[Method],
    measured: &Displacements,
    trim: &Option<Trim>,
) -> Result<(), Box<dyn Error>> {
    println!("method | minimum, ms | median, ms");
    for method in methods {
        let mut times = Vec::with_capacity(RUNS);
        for _ in 0..RUNS {
            let start = Instant::now();
            std::hint::black_box(method.run(measured, trim.clone())?);
            times.push(1e3 * start.elapsed().as_secs_f64());
        }
        times.sort_by(f64::total_cmp);
        println!("{} | {:.1} | {:.1}", method.name, times[0], times[RUNS / 2]);
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut methods = METHODS.to_string();
    let mut unloaded = None;
    let mut only_time = false;
    // The trim of `data/full_data`.
    let mut trim = parse_trim("1:108,1:206")?;
    let mut folders = Vec::<PathBuf>::new();
    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--method" => methods = args.next().ok_or("--method needs a list")?,
            "--unloaded" => unloaded = Some(args.next().ok_or("--unloaded needs a folder")?),
            "--trim" => trim = parse_trim(&args.next().ok_or("--trim needs a value")?)?,
            "--time" => only_time = true,
            _ => folders.push(arg.into()),
        }
    }
    if folders.len() < 2 {
        return Err("needs the folders of exact displacements and of clean images".into());
    }
    let methods = methods
        .split(',')
        .map(Method::parse)
        .collect::<Result<Vec<_>, _>>()?;
    let mut tests = folders
        .iter()
        .map(|folder| {
            let force = Force::from_csv(&folder.join("FGlob.csv"))?;
            Ok((Displacements::from_folder(folder)?, force))
        })
        .collect::<Result<Vec<_>, Box<dyn Error>>>()?;
    if only_time {
        return time(&methods, &tests[1].0, &trim);
    }
    if let Some(folder) = unloaded {
        let unloaded = Displacements::from_folder(Path::new(&folder))?;
        for (measured, _) in &mut tests[2..] {
            measured.subtract_unloaded(&unloaded)?;
        }
    }

    let (_, exact, _) = Method::parse("g:0")?.run(&tests[0].0, trim.clone())?;
    let edges = near_edges(&exact.time_steps[0].c11);
    println!(
        "method | data | from exact: all, edges | from clean: all, edges | noise seen, modes \
         | uniform | total | incremental"
    );
    for method in &methods {
        let mut clean = None;
        for (i, (measured, force)) in tests.iter().enumerate() {
            let (coords, deformation, modes) = method.run(measured, trim.clone())?;
            let [all, edge] = difference(&deformation, &exact, &edges);
            let noise = clean.as_ref().map_or("-".to_string(), |clean| {
                let [all, edge] = difference(&deformation, clean, &edges);
                format!("{all:.0}, {edge:.0}")
            });
            println!(
                "{} | {} | {all:.0}, {edge:.0} | {noise} | {:.0}, {}{}",
                method.name,
                folders[i].file_name().unwrap_or_default().to_string_lossy(),
                1e6 * modes.noise.unwrap_or(f64::NAN),
                modes.kept,
                identify(&coords, &deformation, force)?
            );
            if i == 1 {
                clean = Some(deformation);
            }
        }
    }
    Ok(())
}
