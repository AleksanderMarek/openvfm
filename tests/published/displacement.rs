//! The displacements of the image deformation dataset, against the F, coordinates and areas
//! which MATLAB computed from them.

use std::sync::OnceLock;

use vfm_rust::fast::{Elasticity, LinearHardeningParams, LmOptions, Problem};
use vfm_rust::io::datasets::{Dataset, Measurements};
use vfm_rust::strain::displacement::{
    DeformationField, Displacements, GradientOptions, Smoothing, Spacing, Trim, cell_areas,
    deformation_gradient, specimen_fields,
};
use vfm_rust::{Force, GradientSeries, VirtualGradient};

const THICKNESS: f64 = 1.5;

const COMPONENTS: [&str; 4] = ["F11", "F12", "F21", "F22"];

struct Images {
    raw: Displacements,
    measured: Measurements,
    stored: GradientSeries,
}

fn images() -> &'static Images {
    static DATA: OnceLock<Images> = OnceLock::new();
    DATA.get_or_init(|| {
        let folder =
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("data/full_data_displacement");
        let dataset = Dataset::find("full_data").unwrap();
        let measured = dataset.load().unwrap();
        Images {
            raw: Displacements::from_folder(&folder).unwrap(),
            stored: dataset.load_deformation(&measured).unwrap(),
            measured,
        }
    })
}

/// The settings in `dataInfo` of the MATLAB result: sigma 2, rows 2 to 108 and
/// columns 2 to 206, counting from 1.
fn computed(smoothing: Smoothing, spacing: Spacing) -> DeformationField {
    let trim = Some(Trim {
        rows: 1..108,
        cols: 1..206,
    });
    let options = GradientOptions {
        smoothing: Some(smoothing),
        spacing,
        trim,
        ..Default::default()
    };
    deformation_gradient(&images().raw, &options).unwrap()
}

/// Whether all four neighbours of a trimmed point are on the specimen.
fn is_interior(row: usize, col: usize) -> bool {
    let x = &images().raw.x;
    let (row, col) = (row + 1, col + 1);
    [
        (row, col),
        (row - 1, col),
        (row + 1, col),
        (row, col - 1),
        (row, col + 1),
    ]
    .into_iter()
    .all(|p| !x[p].is_nan())
}

/// Maximum and RMS difference of each component, for interior and edge points.
fn compare(label: &str, field: &DeformationField) -> [[(f64, f64); 4]; 2] {
    let stored = &images().stored;
    assert_eq!(field.deformation.shape, stored.shape);
    let mut sums = [[(0.0_f64, 0.0_f64); 4]; 2];
    let mut counts = [0_usize; 2];
    for (a, b) in field.deformation.time_steps.iter().zip(&stored.time_steps) {
        for ((row, col), &expected) in b.c11.indexed_iter() {
            let (a, b) = (a.at_point(row, col), b.at_point(row, col));
            assert_eq!(a[0].is_nan(), expected.is_nan(), "({row}, {col})");
            if expected.is_nan() {
                continue;
            }
            let region = usize::from(!is_interior(row, col));
            for c in 0..4 {
                let error = (a[c] - b[c]).abs();
                assert!(error.is_finite());
                sums[region][c].0 = sums[region][c].0.max(error);
                sums[region][c].1 += error * error;
            }
            counts[region] += 1;
        }
    }
    for (region, name) in ["interior", "edge"].into_iter().enumerate() {
        let points = counts[region] / stored.ntime();
        for (c, component) in COMPONENTS.into_iter().enumerate() {
            let sum = &mut sums[region][c];
            sum.1 = (sum.1 / counts[region] as f64).sqrt();
            println!(
                "{label}: {name} ({points} points) {component}: max {:.1e}, rms {:.1e}",
                sum.0, sum.1
            );
        }
    }
    sums
}

pub fn exported_coordinates_are_those_of_the_prepared_data() {
    let field = computed(Smoothing::off_centre(2.0), Spacing::Mean);
    let coords = &images().measured.coords;
    for (a, b) in [(&field.x, &coords.x), (&field.y, &coords.y)] {
        for (a, b) in a.iter().zip(b) {
            assert!(a.is_nan() && b.is_nan() || (a - b).abs() <= 5e-7);
        }
    }
    // Y decreases along the rows.
    assert!(field.y[[1, 100]] < field.y[[0, 100]]);
}

pub fn matlab_settings_reproduce_the_stored_gradient() {
    let smoothing = Smoothing::off_centre(2.0);
    assert_eq!(smoothing.window, 12);
    let [interior, _] = compare("MATLAB", &computed(smoothing, Spacing::Mean));
    assert!(interior.iter().all(|&(max, _)| max < 1e-13));
}

pub fn spacing_per_axis_and_edge_differences_are_small() {
    let [interior, edge] = compare(
        "per axis",
        &computed(Smoothing::off_centre(2.0), Spacing::PerAxis),
    );
    assert!(interior.iter().all(|&(max, _)| max < 2e-6));
    // MATLAB fills edge points by interpolation across the convex hull, not by
    // one-sided differences.
    assert!(edge.iter().all(|&(max, _)| max < 1e-2));
}

pub fn centred_window_differs_by_the_half_point_shift() {
    let smoothing = Smoothing::centred(2.0);
    assert_eq!(smoothing.window, 13);
    let [interior, _] = compare("centred", &computed(smoothing, Spacing::PerAxis));
    assert!(interior.iter().all(|&(max, _)| max > 1e-4 && max < 1e-2));

    // Averaging the MATLAB result over the four points around (row - 1/2,
    // col - 1/2) undoes most of its shift.
    let centred = computed(smoothing, Spacing::Mean).deformation;
    let shifted = computed(Smoothing::off_centre(2.0), Spacing::Mean).deformation;
    let t = centred.ntime() - 1;
    let (a, b) = (&centred.time_steps[t].c22, &shifted.time_steps[t].c22);
    let (mut same_point, mut half_point) = (0.0, 0.0);
    for ((row, col), &value) in a.indexed_iter().filter(|((r, c), _)| *r > 0 && *c > 0) {
        let corners = [
            (row, col),
            (row - 1, col),
            (row, col - 1),
            (row - 1, col - 1),
        ];
        if corners.iter().all(|&(r, c)| is_interior(r, c)) {
            let mean = corners.iter().map(|&p| b[p]).sum::<f64>() / 4.0;
            same_point += (value - b[[row, col]]).powi(2);
            half_point += (value - mean).powi(2);
        }
    }
    println!("F22 sum of squares: {same_point:.2e} at the point, {half_point:.2e} shifted back");
    assert!(half_point < 0.05 * same_point);
}

pub fn identification_from_displacements() {
    let coords = &images().measured.coords;
    let identify = |label: &str, deformation: &GradientSeries| {
        let field = VirtualGradient::uniform_tension(
            deformation.shape,
            deformation.ntime(),
            coords.calc_roi_height(),
        );
        let elasticity = Elasticity {
            youngs_modulus: 205_000.0,
            poisson_ratio: 0.3,
        };
        let force = &images().measured.force;
        let fit =
            Problem::large_deformation(elasticity, deformation, &[field], &coords.area, force)
                .unwrap()
                .identify(
                    LinearHardeningParams {
                        y0: 150.0,
                        h: 3000.0,
                    },
                    &LmOptions::default(),
                )
                .unwrap();
        assert!(fit.converged);
        println!(
            "{label}: Y0 {:.3}, H {:.2}, SSR {:.1}",
            fit.params.y0, fit.params.h, fit.ssr
        );
        (fit.params.y0, fit.params.h)
    };
    let stored = identify("stored F", &images().stored);
    assert!((stored.0 - 210.600).abs() < 0.05 && (stored.1 - 1524.92).abs() < 1.0);

    // Even with the MATLAB settings the result differs a little: the 216 edge
    // points are filled differently.
    for (label, smoothing, spacing) in [
        ("MATLAB settings", Smoothing::off_centre(2.0), Spacing::Mean),
        (
            "per axis, window 12",
            Smoothing::off_centre(2.0),
            Spacing::PerAxis,
        ),
        (
            "per axis, window 13",
            Smoothing::centred(2.0),
            Spacing::PerAxis,
        ),
    ] {
        let fit = identify(label, &computed(smoothing, spacing).deformation);
        assert!((fit.0 - stored.0).abs() < 0.2 && (fit.1 - stored.1).abs() < 5.0);
    }
}

/// Outline points of the trimmed grid are those without all four neighbours in
/// the untrimmed one.
pub fn areas_agree_with_the_stored_ones() {
    let field = computed(Smoothing::off_centre(2.0), Spacing::Mean);
    let raw = &images().raw;
    let trim = Trim {
        rows: 1..108,
        cols: 1..206,
    };
    let area = cell_areas(&raw.x, &raw.y, THICKNESS, Some(&trim)).unwrap();
    let stored = &images().measured.coords.area;
    assert_eq!(area.dim(), stored.dim());

    // [maximum, sum of squares, points] of the relative difference.
    let mut sums = [[0.0_f64; 3]; 2];
    let mut totals = [0.0; 2];
    for ((row, col), &a) in area.indexed_iter() {
        assert_eq!(a.is_nan(), field.x[[row, col]].is_nan());
        if a.is_nan() {
            continue;
        }
        let b = stored[[row, col]];
        let error = (a - b).abs() / b;
        let region = &mut sums[usize::from(!is_interior(row, col))];
        region[0] = region[0].max(error);
        region[1] += error * error;
        region[2] += 1.0;
        totals[0] += a;
        totals[1] += b;
    }
    for ([max, squares, count], name) in sums.into_iter().zip(["interior", "edge"]) {
        println!(
            "area: {name} ({count} points) relative max {max:.2e}, rms {:.2e}",
            (squares / count).sqrt()
        );
        // The coordinates are exported with six significant digits and the
        // areas with six decimals.
        assert!(max < 5e-4);
    }
    println!(
        "area: total {:.6} computed, {:.6} stored, relative difference {:.2e}",
        totals[0],
        totals[1],
        totals[0] / totals[1] - 1.0
    );
    assert!((totals[0] / totals[1] - 1.0).abs() < 1e-5);
}

pub fn identification_from_displacements_coordinates_force_and_thickness() {
    let folder =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("data/full_data_displacement");
    let force = Force::from_csv(&folder.join("FGlob.csv")).unwrap();
    let options = GradientOptions {
        smoothing: Some(Smoothing::off_centre(2.0)),
        spacing: Spacing::Mean,
        trim: Some(Trim {
            rows: 1..108,
            cols: 1..206,
        }),
        ..Default::default()
    };
    let fields = specimen_fields(&images().raw, THICKNESS, &options).unwrap();
    let (coords, deformation) = (fields.coords, fields.deformation);
    let height = coords.calc_roi_height();

    let identify = |label: &str, height: f64| {
        let field =
            VirtualGradient::uniform_tension(deformation.shape, deformation.ntime(), height);
        let elasticity = Elasticity {
            youngs_modulus: 205_000.0,
            poisson_ratio: 0.3,
        };
        let fit =
            Problem::large_deformation(elasticity, &deformation, &[field], &coords.area, &force)
                .unwrap()
                .identify(
                    LinearHardeningParams {
                        y0: 150.0,
                        h: 3000.0,
                    },
                    &LmOptions::default(),
                )
                .unwrap();
        assert!(fit.converged);
        println!(
            "{label}, H_roi {height:.4}: Y0 {:.3}, H {:.2}, SSR {:.1}",
            fit.params.y0, fit.params.h, fit.ssr
        );
        (fit.params.y0, fit.params.h, fit.ssr)
    };

    // With the stored areas these settings give 210.528, 1527.71 and 11731.
    // The stored areas, rounded to six decimals, are 3.5e-6 larger in total,
    // which the sum of squared residuals is sensitive enough to show.
    let fit = identify("computed F and area", height);
    assert!((fit.0 - 210.528).abs() < 0.01);
    assert!((fit.1 - 1527.71).abs() < 0.1);
    assert!((fit.2 - 11731.0).abs() < 10.0);

    let pitch = height / deformation.shape.0 as f64;
    println!("ROI height {height:.6}, pitch {pitch:.6}");
    for (label, height) in [
        ("one pitch less", height - pitch),
        ("one pitch more", height + pitch),
        ("1% less", 0.99 * height),
        ("1% more", 1.01 * height),
    ] {
        identify(label, height);
    }
}
