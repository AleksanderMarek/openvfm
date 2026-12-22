//! Identification from DIC displacements, clean and noisy.
//!
//! `cargo run --release --example dic_study [-- [--youngs-modulus E] CLEAN [OTHER...]]`
//!
//! Each argument is a folder in the layout of `data/full_data_displacement`
//! [default: `data/image_clean data/image_noise1pc`]. For a range of smoothing
//! widths, prints
//!
//! - the strain noise of each OTHER folder: the difference from CLEAN after the
//!   same smoothing, in microstrain. `step to step` is the RMS change of that
//!   difference between load steps over sqrt(2): what it would be if the noise were
//!   independent at every step. Noise of the reference image is the same at every
//!   step and is missing from it.
//! - the mean plastic strain at the last load step, at the true parameters;
//! - Y0 and H [E = 205000 by default]: uniform field in large and in small strain,
//!   total and incremental sensitivity-based fields in small strain (dX = 0.15);
//! - the sum of squared residuals in large strain, in N².
//!
//! Small strain means `ln V` as the strain and work over the undeformed specimen,
//! as in `data/full_data/strain`.

use std::error::Error;
use std::path::{Path, PathBuf};

use vfm_rust::datasets::Dataset;
use vfm_rust::displacement::{
    Displacements, GradientOptions, Smoothing, Spacing, Trim, specimen_fields,
};
use vfm_rust::fast::{PackedStrain, Problem, SensitivityKind};
use vfm_rust::kinematics::Polar;
use vfm_rust::models::Coords;
use vfm_rust::{Force, GradientSeries, TimeSeries, VirtualGradient};

mod study;
use study::{fit, mean_plastic_strain};

const THICKNESS: f64 = 1.5;
const DX: f64 = 0.15;

/// `ln V = R ln U R^T`.
fn spatial_log_strain(deformation: &GradientSeries) -> TimeSeries {
    let (ny, nx) = deformation.shape;
    let mut out = TimeSeries::new(ny, nx, deformation.ntime());
    for (f, e) in deformation.time_steps.iter().zip(&mut out.time_steps) {
        for (y, x) in (0..ny).flat_map(|y| (0..nx).map(move |x| (y, x))) {
            let (e11, e22, e12) = match Polar::new(f.at_point(y, x)) {
                Some(Polar {
                    cos,
                    sin,
                    log_stretch: (u11, u22, u12),
                }) => {
                    let (c2, s2, cs) = (cos * cos, sin * sin, cos * sin);
                    (
                        c2 * u11 + s2 * u22 - 2.0 * cs * u12,
                        s2 * u11 + c2 * u22 + 2.0 * cs * u12,
                        cs * (u11 - u22) + (c2 - s2) * u12,
                    )
                }
                None => (f64::NAN, f64::NAN, f64::NAN),
            };
            e.set_point(y, x, e11, e22, e12);
        }
    }
    out
}

struct Test {
    name: String,
    measured: Displacements,
    force: Force,
}

struct Prepared {
    coords: Coords,
    deformation: GradientSeries,
    strain: TimeSeries,
}

fn load(folder: &Path) -> Result<Test, Box<dyn Error>> {
    Ok(Test {
        name: folder
            .file_name()
            .map_or_else(String::new, |n| n.to_string_lossy().into_owned()),
        measured: Displacements::from_folder(folder)?,
        force: Force::from_csv(&folder.join("FGlob.csv"))?,
    })
}

fn prepare(
    test: &Test,
    smoothing: Option<Smoothing>,
    spacing: Spacing,
) -> Result<Prepared, Box<dyn Error>> {
    let options = GradientOptions {
        smoothing,
        spacing,
        // The trim of `data/full_data`, here also to compare with it.
        trim: Some(Trim {
            rows: 1..108,
            cols: 1..206,
        }),
    };
    let (coords, deformation) = specimen_fields(&test.measured, THICKNESS, &options)?;
    let strain = spatial_log_strain(&deformation);
    Ok(Prepared {
        coords,
        deformation,
        strain,
    })
}

/// Strain of `a` minus that of `b`.
fn difference(a: &TimeSeries, b: &TimeSeries) -> TimeSeries {
    let mut out = a.clone();
    for (a, b) in out.time_steps.iter_mut().zip(&b.time_steps) {
        a.c11 -= &b.c11;
        a.c22 -= &b.c22;
        a.c12 -= &b.c12;
    }
    out
}

/// Root mean square of `f(a, b)` over the points and steps where it is finite.
fn rms(a: &TimeSeries, b: &TimeSeries, f: impl Fn((f64, f64, f64), (f64, f64, f64)) -> f64) -> f64 {
    let (mut sum, mut count) = (0.0, 0);
    for (a, b) in a.time_steps.iter().zip(&b.time_steps) {
        for y in 0..a.shape().0 {
            for x in 0..a.shape().1 {
                let v = f(a.at_point(y, x), b.at_point(y, x));
                if v.is_finite() {
                    sum += v * v;
                    count += 1;
                }
            }
        }
    }
    (sum / f64::from(count)).sqrt()
}

/// Picks a component of `(e11, e22, e12)`.
type Component = fn((f64, f64, f64)) -> f64;

fn noise_row(noise: &TimeSeries) -> String {
    let zero = TimeSeries::new(noise.shape.0, noise.shape.1, noise.ntime());
    let mut previous = noise.clone();
    previous.time_steps.rotate_right(1);
    let mut later = noise.clone();
    // The first step has none before it.
    later.time_steps.remove(0);
    previous.time_steps.remove(0);
    let parts: [Component; 3] = [|e| e.0, |e| e.1, |e| e.2];
    let all = parts.map(|part| 1e6 * rms(noise, &zero, |a, _| part(a)));
    let steps = parts.map(|part| {
        1e6 * std::f64::consts::FRAC_1_SQRT_2 * rms(&later, &previous, |a, b| part(a) - part(b))
    });
    format!(
        "{:.0} {:.0} {:.0} | {:.0} {:.0} {:.0}",
        all[0], all[1], all[2], steps[0], steps[1], steps[2]
    )
}

fn identification_row(
    dataset: &Dataset,
    prepared: &Prepared,
    force: &Force,
) -> Result<String, Box<dyn Error>> {
    let Prepared {
        coords,
        deformation,
        strain,
    } = prepared;
    let uniform = [VirtualGradient::uniform_tension(
        strain.shape,
        strain.ntime(),
        coords.calc_roi_height(),
    )];
    let elasticity = dataset.elasticity;
    let packed = PackedStrain::from_strain(strain)?;
    let plastic = mean_plastic_strain(elasticity, dataset.truth, &packed)?;
    let mut row = format!("{:.3}", 100.0 * plastic.last().ok_or("no load steps")?);

    let mut large =
        Problem::large_deformation(elasticity, deformation, &uniform, &coords.area, force)?;
    let mut small = Problem::small_strain(elasticity, strain, &uniform, &coords.area, force)?;
    let fits = [
        fit(&mut large, coords, None)?,
        fit(&mut small, coords, None)?,
        fit(&mut small, coords, Some((SensitivityKind::Total, DX)))?,
        fit(&mut small, coords, Some((SensitivityKind::Incremental, DX)))?,
    ];
    for fit in &fits {
        row += &match fit {
            Some(fit) => format!(" | {:.2} {:.1}", fit.params.y0, fit.params.h),
            None => " | not converged".to_string(),
        };
    }
    if let Some(fit) = &fits[0] {
        row += &format!(" | {:.0}", fit.ssr);
    }
    Ok(row)
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut dataset = *Dataset::find("full_data").ok_or("unknown dataset")?;
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    if args.first().is_some_and(|a| a == "--youngs-modulus") {
        let value = args.drain(..2.min(args.len())).nth(1);
        dataset.elasticity.youngs_modulus =
            value.ok_or("--youngs-modulus needs a value")?.parse()?;
    }
    let mut folders: Vec<PathBuf> = args.into_iter().map(PathBuf::from).collect();
    if folders.is_empty() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("data");
        folders = ["image_clean", "image_noise1pc"]
            .map(|name| root.join(name))
            .to_vec();
    }
    let tests = folders
        .iter()
        .map(|f| load(f))
        .collect::<Result<Vec<_>, _>>()?;

    let mut settings = vec![
        ("none".to_string(), None, Spacing::PerAxis),
        (
            "MATLAB, 2".to_string(),
            Some(Smoothing::matlab(2.0)),
            Spacing::Mean,
        ),
    ];
    for sigma in [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0] {
        let smoothing = Smoothing::centred(sigma);
        settings.push((
            format!("centred, {sigma}"),
            Some(smoothing),
            Spacing::PerAxis,
        ));
    }

    println!("smoothing (sigma in points) | data | noise e11 e22 e12 | step to step e11 e22 e12");
    println!(
        "    | plastic strain, % | uniform, large: Y0 H | uniform, small | total, small \
         | incremental, small | SSR, large"
    );
    for (label, smoothing, spacing) in settings {
        let clean = prepare(&tests[0], smoothing, spacing)?;
        for (i, test) in tests.iter().enumerate() {
            let noisy;
            let (prepared, noise) = if i == 0 {
                (&clean, "- | -".to_string())
            } else {
                noisy = prepare(test, smoothing, spacing)?;
                let noise = noise_row(&difference(&noisy.strain, &clean.strain));
                (&noisy, noise)
            };
            let found = identification_row(&dataset, prepared, &test.force)?;
            println!("{label} | {} | {noise}\n    | {found}", test.name);
        }
    }
    Ok(())
}
