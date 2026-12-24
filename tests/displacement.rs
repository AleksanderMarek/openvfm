//! Deformation gradient and point areas from displacements.

use std::sync::OnceLock;

use ndarray::Array2;
use vfm_rust::datasets::{Dataset, Measurements};
use vfm_rust::displacement::{
    Cut, DeformationField, DisplacementError, Displacements, GradientOptions, Outline, Smoothing,
    Spacing, Trim, cell_areas, cell_areas_within, deformation_gradient, specimen_fields,
    without_ends,
};
use vfm_rust::fast::{Elasticity, LinearHardeningParams, LmOptions, Problem};
use vfm_rust::{Force, GradientSeries, VirtualGradient};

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
        uz: None,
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
        ..Default::default()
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

    // Single points in every other place have no neighbours at all.
    let mut data = good.clone();
    for ((row, col), x) in data.x.indexed_iter_mut() {
        if (row + col) % 2 == 0 {
            *x = f64::NAN;
        }
    }
    assert!(matches!(
        run(&data, &plain),
        Some(DisplacementError::Shape(_))
    ));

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

/// A ragged outline: a lone point, a chain of points in a row and one in a column.
#[test]
fn points_without_neighbours_along_an_axis_are_dropped() {
    let current = |x: f64, y: f64| (x + 0.01 * (x * y).sin(), y + 0.02 * x.cos());
    let mut data = synthetic(-1.0, current);
    let remove = |data: &mut Displacements, points: &[(usize, usize)]| {
        for &at in points {
            data.x[at] = f64::NAN;
            data.y[at] = f64::NAN;
            data.steps[0].0[at] = f64::NAN;
            data.steps[0].1[at] = f64::NAN;
        }
    };
    // Of row 0 only (0, 5), and (0, 20) to (0, 22) above a gap in row 1, are left;
    // of the last column (10, 35) and (11, 35) beside a gap in column 34.
    let row: Vec<_> = (0..36)
        .filter(|c| *c != 5 && !(20..23).contains(c))
        .map(|c| (0, c))
        .collect();
    let col: Vec<_> = (0..30)
        .filter(|r| !(10..12).contains(r))
        .map(|r| (r, 35))
        .collect();
    let gaps = [(1, 20), (1, 21), (1, 22), (10, 34), (11, 34)];
    for points in [&row[..], &col, &gaps] {
        remove(&mut data, points);
    }
    let expected = [(0, 5), (0, 20), (0, 21), (0, 22), (10, 35), (11, 35)];

    for smoothing in [None, Some(Smoothing::centred(1.0))] {
        let options = options(smoothing, Spacing::PerAxis);
        let fields = specimen_fields(&data, THICKNESS, &options).unwrap();
        assert_eq!(fields.dropped, expected);
        let f = &fields.deformation.time_steps[0];
        for at in expected {
            assert!(f.at_point(at.0, at.1).iter().all(|v| v.is_nan()));
            let coords = &fields.coords;
            assert!(
                [&coords.x, &coords.y, &coords.area]
                    .iter()
                    .all(|c| c[at].is_nan())
            );
        }
        // Every other point keeps its place in the result, also (1, 5) below a
        // dropped point, whose displacement it still uses.
        for (at, x) in data
            .x
            .indexed_iter()
            .filter(|(at, _)| !expected.contains(at))
        {
            assert_eq!(x.is_nan(), f.c11[at].is_nan(), "{at:?}");
            assert_eq!(x.is_nan(), fields.coords.area[at].is_nan(), "{at:?}");
        }
        let kept = fields.coords.area.iter().filter(|a| a.is_finite()).count();
        let (area, part) = fields.dropped_area();
        assert!((area - 6.0 * PITCH.0 * PITCH.1 * THICKNESS).abs() < 1e-9);
        assert!((part - 6.0 / (kept + 6) as f64).abs() < 1e-12);
        // The first row has nothing left, so the region is one row less high.
        let height = fields.coords.calc_roi_height();
        assert!((height - 29.0 * PITCH.1).abs() < 1e-9, "{height}");

        // A trim changes neither the values nor what is dropped inside it.
        let trim = Trim {
            rows: 1..30,
            cols: 0..36,
        };
        let trimmed = GradientOptions {
            trim: Some(trim),
            ..options.clone()
        };
        let trimmed = specimen_fields(&data, THICKNESS, &trimmed).unwrap();
        assert_eq!(trimmed.dropped, expected[4..]);
        let g = &trimmed.deformation.time_steps[0];
        for (r, c) in (1..30).flat_map(|r| (0..36).map(move |c| (r, c))) {
            let (a, b) = (f.at_point(r, c), g.at_point(r - 1, c));
            assert_eq!(a.map(f64::to_bits), b.map(f64::to_bits));
        }
    }

    // The central difference at (1, 5) uses the dropped (0, 5).
    let field = deformation_gradient(&data, &GradientOptions::default()).unwrap();
    let uy = &data.steps[0].1;
    let expected = 1.0 + (uy[[2, 5]] - uy[[0, 5]]) / (data.y[[2, 5]] - data.y[[0, 5]]);
    assert!((field.deformation.time_steps[0].c22[[1, 5]] - expected).abs() < 1e-13);
}

const THICKNESS: f64 = 1.5;

/// A grid with the given coordinates of columns and rows, NaN where `hole`.
fn grid(xs: &[f64], ys: &[f64], hole: impl Fn(usize, usize) -> bool) -> (Array2<f64>, Array2<f64>) {
    let shape = (ys.len(), xs.len());
    let fill = |of: &dyn Fn(usize, usize) -> f64| {
        Array2::from_shape_fn(shape, |(r, c)| if hole(r, c) { f64::NAN } else { of(r, c) })
    };
    (fill(&|_, c| xs[c]), fill(&|r, _| ys[r]))
}

#[test]
fn uniform_grid_gives_every_point_a_full_cell() {
    let expected = PITCH.0 * PITCH.1 * THICKNESS;
    for downwards in [1.0, -1.0] {
        let data = synthetic(downwards, |x, y| (x, y));
        let area = cell_areas(&data.x, &data.y, THICKNESS, None).unwrap();
        let mut count = 0;
        for ((row, col), &a) in area.indexed_iter() {
            if outside(row, col) {
                assert!(a.is_nan());
            } else {
                // Also at the outline, the notch and the hole.
                assert!((a - expected).abs() < 1e-12, "{a} at ({row}, {col})");
                count += 1;
            }
        }
        let total: f64 = area.iter().filter(|a| !a.is_nan()).sum();
        assert!((total - count as f64 * expected).abs() < 1e-9);
    }
}

#[test]
fn non_uniform_grid_gives_cells_between_the_midpoints() {
    let xs = [0.0, 1.0, 3.0, 3.5, 6.0];
    let widths = [1.0, 1.5, 1.25, 1.5, 2.5];
    let ys = [10.0, 9.0, 6.0, 5.0];
    let heights = [1.0, 2.0, 2.0, 1.0];
    for reverse in [false, true] {
        let mut ys = ys;
        let mut heights = heights;
        if reverse {
            ys.reverse();
            heights.reverse();
        }
        let (x, y) = grid(&xs, &ys, |_, _| false);
        let area = cell_areas(&x, &y, THICKNESS, None).unwrap();
        for ((r, c), &a) in area.indexed_iter() {
            assert!((a - widths[c] * heights[r] * THICKNESS).abs() < 1e-12);
        }
        // The cells tile a rectangle reaching half the end pitches outwards.
        let total = (6.0 - 0.0 + 0.5 + 1.25) * (10.0 - 5.0 + 0.5 + 0.5) * THICKNESS;
        assert!((area.sum() - total).abs() < 1e-12);

        // Without its neighbour at column 2, column 1 takes the pitch on the
        // other side, and so does column 3.
        let (x, y) = grid(&xs, &ys, |r, c| r == 0 && c == 2);
        let area = cell_areas(&x, &y, THICKNESS, None).unwrap();
        assert!((area[[0, 1]] - 1.0 * heights[0] * THICKNESS).abs() < 1e-12);
        assert!((area[[0, 3]] - 2.5 * heights[0] * THICKNESS).abs() < 1e-12);
        assert!(area[[0, 2]].is_nan());
    }
}

#[test]
fn rows_at_the_loaded_ends_are_counted_from_the_measured_ones() {
    let xs: Vec<f64> = (0..6).map(f64::from).collect();
    let ys: Vec<f64> = (0..12).map(f64::from).collect();
    // The first two rows are empty.
    let (x, _) = grid(&xs, &ys, |r, c| r < 2 || (r, c) == (2, 0));
    let trim = Trim {
        rows: 0..11,
        cols: 1..6,
    };
    assert_eq!(without_ends(&x, None, 0).unwrap().rows, 2..12);
    assert_eq!(
        without_ends(&x, None, 3).unwrap(),
        Trim {
            rows: 5..9,
            cols: 0..6
        }
    );
    assert_eq!(
        without_ends(&x, Some(&trim), 3).unwrap(),
        Trim {
            rows: 5..8,
            cols: 1..6
        }
    );
    assert!(without_ends(&x, None, 4).is_ok());
    assert!(without_ends(&x, None, 5).is_err());
    assert!(without_ends(&x, None, usize::MAX / 2).is_err());
}

#[test]
fn true_areas_add_up_to_the_sheet_less_its_cuts() {
    let (pitch, n) = (0.2, 50);
    // Cells fill a sheet of 10 x 10 mm; y falls along the rows.
    let xs: Vec<f64> = (0..n).map(|i| pitch * (i as f64 + 0.5)).collect();
    let ys: Vec<f64> = xs.iter().rev().copied().collect();
    let whole = Outline {
        sides: [0.0, 10.0],
        cuts: Vec::new(),
    };
    let (x, y) = grid(&xs, &ys, |_, _| false);
    let [cells, within] = [
        cell_areas(&x, &y, THICKNESS, None).unwrap(),
        cell_areas_within(&x, &y, THICKNESS, &whole).unwrap(),
    ];
    assert!(
        cells
            .iter()
            .zip(&within)
            .all(|(a, b)| (a - b).abs() < 1e-12)
    );

    // A round notch on the left and a tilted elliptical hole.
    let outline = Outline {
        cuts: vec![
            Cut {
                centre: [0.0, 6.0],
                radii: [2.03, 2.03],
                angle: 0.0,
            },
            Cut {
                centre: [6.5, 3.5],
                radii: [1.7, 0.9],
                angle: 30.0,
            },
        ],
        ..whole
    };
    // 0.5 mm along the long axis of the hole from its centre is inside, across is not.
    let along = |angle: f64| {
        let (sin, cos) = f64::to_radians(angle).sin_cos();
        outline.contains(6.5 + 1.3 * cos, 3.5 + 1.3 * sin)
    };
    assert!(!along(30.0) && along(-30.0) && along(120.0));
    let (x, y) = grid(&xs, &ys, |r, c| !outline.contains(xs[c], ys[r]));
    let pi = std::f64::consts::PI;
    let expected = THICKNESS * (100.0 - 0.5 * pi * 2.03 * 2.03 - pi * 1.7 * 0.9);
    let sum = |areas: Array2<f64>| areas.iter().filter(|a| a.is_finite()).sum::<f64>();
    let found = sum(cell_areas_within(&x, &y, THICKNESS, &outline).unwrap());
    assert!((found / expected - 1.0).abs() < 2e-4, "{found} {expected}");
    let cells = sum(cell_areas(&x, &y, THICKNESS, None).unwrap());
    assert!((cells / expected - 1.0).abs() > 4e-4, "{cells} {expected}");

    // Varying pitch.
    let xs: Vec<f64> = xs.iter().map(|x| x * x).collect();
    let (x, y) = grid(&xs, &ys, |_, _| false);
    assert!(cell_areas_within(&x, &y, THICKNESS, &outline).is_err());
}

#[test]
fn bad_area_input_is_an_error() {
    let good = synthetic(-1.0, |x, y| (x, y));
    let areas = |data: &Displacements, thickness, trim: Option<&Trim>| {
        cell_areas(&data.x, &data.y, thickness, trim).map(|_| ())
    };
    for thickness in [0.0, -1.5, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            areas(&good, thickness, None),
            Err(DisplacementError::Options(_))
        ));
        assert!(specimen_fields(&good, thickness, &GradientOptions::default()).is_err());
    }
    let outside_grid = Trim {
        rows: 0..31,
        cols: 0..36,
    };
    assert!(matches!(
        areas(&good, 1.5, Some(&outside_grid)),
        Err(DisplacementError::Options(_))
    ));
    assert!(matches!(
        cell_areas(&good.x, &Array2::zeros((3, 3)), 1.5, None),
        Err(DisplacementError::Shape(_))
    ));

    // A rotated grid.
    let mut data = good.clone();
    data.y = &data.y + &(&data.x * 0.1);
    assert!(matches!(
        areas(&data, 1.5, None),
        Err(DisplacementError::Grid { .. })
    ));

    // A coordinate which turns back, and repeated coordinates.
    for x in [[0.0, 2.0, 1.0, 3.0], [1.0; 4]] {
        let (x, y) = grid(&x, &[0.0, 1.0, 2.0], |_, _| false);
        assert!(matches!(
            cell_areas(&x, &y, 1.5, None),
            Err(DisplacementError::Grid { .. })
        ));
    }
}

#[test]
fn specimen_fields_are_trimmed_together_after_computing() {
    let data = synthetic(-1.0, |x, y| (1.01 * x, 0.99 * y));
    let trim = Trim {
        rows: 2..27,
        cols: 3..36,
    };
    let options = GradientOptions {
        trim: Some(trim),
        ..Default::default()
    };
    let fields = specimen_fields(&data, THICKNESS, &options).unwrap();
    let (coords, deformation) = (fields.coords, fields.deformation);
    assert_eq!(coords.shape(), (25, 33));
    assert_eq!(coords.area.dim(), (25, 33));
    assert_eq!(deformation.shape, (25, 33));
    let full = cell_areas(&data.x, &data.y, THICKNESS, None).unwrap();
    for ((r, c), a) in coords.area.indexed_iter() {
        assert_eq!(a.to_bits(), full[[r + 2, c + 3]].to_bits());
    }

    // The kept edge takes its pitch from the points trimmed off, not its own
    // side only.
    let (x, y) = grid(&[0.0, 1.0, 4.0], &[0.0, 1.0, 2.0], |_, _| false);
    let trim = Trim {
        rows: 0..3,
        cols: 1..3,
    };
    let area = cell_areas(&x, &y, 1.0, Some(&trim)).unwrap();
    assert_eq!(area[[0, 0]], 2.0);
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

/// Outline points of the trimmed grid are those without all four neighbours in
/// the untrimmed one.
#[test]
fn areas_agree_with_the_stored_ones() {
    let field = computed(Smoothing::matlab(2.0), Spacing::Mean);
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

#[test]
fn identification_from_displacements_coordinates_force_and_thickness() {
    let folder =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("data/full_data_displacement");
    let force = Force::from_csv(&folder.join("FGlob.csv")).unwrap();
    let options = GradientOptions {
        smoothing: Some(Smoothing::matlab(2.0)),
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
