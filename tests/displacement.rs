//! Deformation gradient from displacements.

use std::sync::OnceLock;

use ndarray::Array2;
use vfm_rust::datasets::{Dataset, Measurements};
use vfm_rust::displacement::{
    DeformationField, DisplacementError, Displacements, GradientOptions, Smoothing, Spacing, Trim,
    deformation_gradient,
};
use vfm_rust::fast::{Elasticity, LinearHardeningParams, LmOptions, Problem};
use vfm_rust::{GradientSeries, VirtualGradient};

const PITCH: (f64, f64) = (0.2, 0.15);
/// Grid with a notch in the left side and a hole.
const SHAPE: (usize, usize) = (30, 36);

fn outside(row: usize, col: usize) -> bool {
    let notch = col < 14 && (row as isize - 15).unsigned_abs() + col / 3 < 6;
    let hole = (8..11).contains(&row) && (24..28).contains(&col);
    notch || hole
}

/// Displacements `current(X) - X`, with `Y` increasing or decreasing downwards.
fn synthetic(downwards: f64, current: impl Fn(f64, f64) -> (f64, f64)) -> Displacements {
    let grid = |value: &dyn Fn(f64, f64) -> f64| {
        Array2::from_shape_fn(SHAPE, |(row, col)| {
            if outside(row, col) {
                f64::NAN
            } else {
                value(
                    3.0 + PITCH.0 * col as f64,
                    20.0 + downwards * PITCH.1 * row as f64,
                )
            }
        })
    };
    Displacements {
        x: grid(&|x, _| x),
        y: grid(&|_, y| y),
        steps: vec![(
            grid(&|x, y| current(x, y).0 - x),
            grid(&|x, y| current(x, y).1 - y),
        )],
    }
}

/// Largest error of `F` over the points `keep` selects.
fn worst(
    field: &DeformationField,
    expected: impl Fn(f64, f64) -> [f64; 4],
    keep: impl Fn(usize, usize) -> bool,
) -> f64 {
    let f = &field.deformation.time_steps[0];
    let mut worst = 0.0_f64;
    let mut count = 0;
    for ((row, col), &x) in field.x.indexed_iter() {
        if outside(row, col) {
            assert!(f.at_point(row, col).iter().all(|v| v.is_nan()));
        } else if keep(row, col) {
            let expected = expected(x, field.y[[row, col]]);
            for (a, b) in f.at_point(row, col).into_iter().zip(expected) {
                assert!(a.is_finite(), "F is {a} at ({row}, {col})");
                worst = worst.max((a - b).abs());
            }
            count += 1;
        }
    }
    assert!(count > 0);
    worst
}

/// Whether the whole smoothing window and its neighbours lie on the specimen.
fn full_support(window: usize, row: usize, col: usize) -> bool {
    let (low, high) = ((window - 1 - window / 2) + 1, window / 2 + 1);
    row >= low
        && col >= low
        && row + high < SHAPE.0
        && col + high < SHAPE.1
        && (row - low..=row + high).all(|r| (col - low..=col + high).all(|c| !outside(r, c)))
}

fn options(smoothing: Option<Smoothing>, spacing: Spacing) -> GradientOptions {
    GradientOptions {
        smoothing,
        spacing,
        trim: None,
    }
}

#[test]
fn rigid_motion_with_large_rotation_gives_the_rotation() {
    for angle in [0.3_f64, 1.9, -2.8] {
        let (s, c) = angle.sin_cos();
        let rotation = |_, _| [c, -s, s, c];
        for downwards in [1.0, -1.0] {
            let data = synthetic(downwards, |x, y| (c * x - s * y + 5.0, s * x + c * y - 2.0));
            let field = deformation_gradient(&data, &GradientOptions::default()).unwrap();
            assert!(worst(&field, rotation, |_, _| true) < 1e-12);
            for smoothing in [Smoothing::centred(1.0), Smoothing::matlab(1.0)] {
                let options = options(Some(smoothing), Spacing::PerAxis);
                let field = deformation_gradient(&data, &options).unwrap();
                let inside = |r, c| full_support(smoothing.window, r, c);
                assert!(worst(&field, rotation, inside) < 1e-12);
            }
        }
    }
}

#[test]
fn linear_field_is_exact_at_interior_edges_and_notch() {
    let f = [1.04, -0.03, 0.07, 0.95];
    let expected = |_, _| f;
    for downwards in [1.0, -1.0] {
        let data = synthetic(downwards, |x, y| {
            (f[0] * x + f[1] * y + 0.4, f[2] * x + f[3] * y - 0.1)
        });
        let field = deformation_gradient(&data, &GradientOptions::default()).unwrap();
        assert!(worst(&field, expected, |_, _| true) < 1e-12);

        // Smoothing keeps the gradient where the window is complete, and biases
        // it nearer to the edges.
        for smoothing in [Smoothing::centred(2.0), Smoothing::matlab(1.0)] {
            let options = options(Some(smoothing), Spacing::PerAxis);
            let field = deformation_gradient(&data, &options).unwrap();
            let inside = |r, c| full_support(smoothing.window, r, c);
            if smoothing.window < 10 {
                assert!(worst(&field, expected, inside) < 1e-12);
            }
            assert!(
                worst(&field, expected, |r, c| !full_support(
                    smoothing.window,
                    r,
                    c
                )) > 1e-3
            );
        }
    }
}

#[test]
fn quadratic_field_is_exact_where_three_points_line_up() {
    let data = synthetic(-1.0, |x, y| {
        (x + 0.01 * x * x, y + 0.02 * y * y - 0.01 * x * x)
    });
    let field = deformation_gradient(&data, &GradientOptions::default()).unwrap();
    let expected = |x: f64, y: f64| [1.0 + 0.02 * x, 0.0, -0.02 * x, 1.0 + 0.04 * y];
    assert!(worst(&field, expected, |_, _| true) < 1e-11);
}

#[test]
fn trimming_keeps_the_values_of_the_full_grid() {
    let data = synthetic(-1.0, |x, y| (x + 0.01 * (x * y).sin(), y + 0.02 * x.cos()));
    let smoothing = Some(Smoothing::centred(1.0));
    let full = deformation_gradient(&data, &options(smoothing, Spacing::PerAxis)).unwrap();
    let trim = Trim {
        rows: 2..27,
        cols: 3..36,
    };
    let trimmed = deformation_gradient(
        &data,
        &GradientOptions {
            trim: Some(trim),
            ..options(smoothing, Spacing::PerAxis)
        },
    )
    .unwrap();
    assert_eq!(trimmed.deformation.shape, (25, 33));
    assert_eq!(trimmed.x.dim(), (25, 33));
    let (a, b) = (
        &trimmed.deformation.time_steps[0],
        &full.deformation.time_steps[0],
    );
    for (r, c) in (0..25).flat_map(|r| (0..33).map(move |c| (r, c))) {
        let (a, b) = (a.at_point(r, c), b.at_point(r + 2, c + 3));
        assert_eq!(a.map(f64::to_bits), b.map(f64::to_bits));
    }
}

#[test]
fn bad_input_is_an_error() {
    let good = synthetic(-1.0, |x, y| (x, y));
    let run =
        |data: &Displacements, options: &GradientOptions| deformation_gradient(data, options).err();
    let plain = GradientOptions::default();

    let trimmed = |rows, cols| GradientOptions {
        trim: Some(Trim { rows, cols }),
        ..Default::default()
    };
    for bad in [trimmed(0..31, 0..36), trimmed(4..4, 0..36)] {
        assert!(matches!(
            run(&good, &bad),
            Some(DisplacementError::Options(_))
        ));
    }
    for (sigma, window) in [(0.0, 5), (f64::NAN, 5), (1.0, 0), (1e-3, 4)] {
        let bad = options(Some(Smoothing { sigma, window }), Spacing::PerAxis);
        assert!(matches!(
            run(&good, &bad),
            Some(DisplacementError::Options(_))
        ));
    }

    let mut data = good.clone();
    data.steps.clear();
    assert!(matches!(
        run(&data, &plain),
        Some(DisplacementError::Shape(_))
    ));
    let mut data = good.clone();
    data.y = Array2::zeros((3, 3));
    assert!(matches!(
        run(&data, &plain),
        Some(DisplacementError::Shape(_))
    ));

    let mut data = good.clone();
    data.steps[0].1[[4, 5]] = f64::NAN;
    assert_eq!(
        run(&data, &plain),
        Some(DisplacementError::Unmeasured {
            step: 0,
            row: 4,
            col: 5
        })
    );

    // A point with no neighbour in its row, unless it is trimmed off.
    let mut data = good.clone();
    for col in [4, 6] {
        data.x[[2, col]] = f64::NAN;
    }
    assert_eq!(
        run(&data, &plain),
        Some(DisplacementError::Isolated { row: 2, col: 5 })
    );
    assert_eq!(run(&data, &trimmed(3..30, 0..36)), None);

    // A rotated grid, and repeated coordinates.
    let mut data = good.clone();
    data.y = &data.y + &(&data.x * 0.1);
    assert!(matches!(
        run(&data, &plain),
        Some(DisplacementError::Grid { .. })
    ));
    let mut data = good.clone();
    data.x.fill(1.0);
    assert!(matches!(
        run(&data, &plain),
        Some(DisplacementError::Grid { .. })
    ));
}

// The image deformation dataset, against the F which MATLAB computed from it.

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

#[test]
fn exported_coordinates_are_those_of_the_prepared_data() {
    let field = computed(Smoothing::matlab(2.0), Spacing::Mean);
    let coords = &images().measured.coords;
    for (a, b) in [(&field.x, &coords.x), (&field.y, &coords.y)] {
        for (a, b) in a.iter().zip(b) {
            assert!(a.is_nan() && b.is_nan() || (a - b).abs() <= 5e-7);
        }
    }
    // Y decreases along the rows.
    assert!(field.y[[1, 100]] < field.y[[0, 100]]);
}

#[test]
fn matlab_settings_reproduce_the_stored_gradient() {
    let smoothing = Smoothing::matlab(2.0);
    assert_eq!(smoothing.window, 12);
    let [interior, _] = compare("MATLAB", &computed(smoothing, Spacing::Mean));
    assert!(interior.iter().all(|&(max, _)| max < 1e-13));
}

#[test]
fn spacing_per_axis_and_edge_differences_are_small() {
    let [interior, edge] = compare(
        "per axis",
        &computed(Smoothing::matlab(2.0), Spacing::PerAxis),
    );
    assert!(interior.iter().all(|&(max, _)| max < 2e-6));
    // MATLAB fills edge points by interpolation across the convex hull, not by
    // one-sided differences.
    assert!(edge.iter().all(|&(max, _)| max < 1e-2));
}

#[test]
fn centred_window_differs_by_the_half_point_shift() {
    let smoothing = Smoothing::centred(2.0);
    assert_eq!(smoothing.window, 13);
    let [interior, _] = compare("centred", &computed(smoothing, Spacing::PerAxis));
    assert!(interior.iter().all(|&(max, _)| max > 1e-4 && max < 1e-2));

    // Averaging the MATLAB result over the four points around (row - 1/2,
    // col - 1/2) undoes most of its shift.
    let centred = computed(smoothing, Spacing::Mean).deformation;
    let shifted = computed(Smoothing::matlab(2.0), Spacing::Mean).deformation;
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

#[test]
fn identification_from_displacements() {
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
        ("MATLAB settings", Smoothing::matlab(2.0), Spacing::Mean),
        (
            "per axis, window 12",
            Smoothing::matlab(2.0),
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
