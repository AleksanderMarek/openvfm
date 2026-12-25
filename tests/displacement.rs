//! Deformation gradient and point areas from displacements.

mod common;

use common::sheet;
use ndarray::Array2;
use vfm_rust::fast::{Elasticity, LinearHardeningParams, LmOptions, Problem};
use vfm_rust::strain::displacement::{
    Cut, DeformationField, DisplacementError, Displacements, GradientOptions, Outline, Smoothing,
    Spacing, Trim, cell_areas, cell_areas_within, deformation_gradient, specimen_fields,
    without_ends,
};
use vfm_rust::{Coords, Force, GradientSeries};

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
            for smoothing in [Smoothing::centred(1.0), Smoothing::off_centre(1.0)] {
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
        for smoothing in [Smoothing::centred(2.0), Smoothing::off_centre(1.0)] {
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

// The notched sheet of `common::sheet`, whose exact gradient is known. `tests/published`
// has the same questions for the image deformation dataset.

const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: 205_000.0,
    poisson_ratio: 0.3,
};
const TRUTH: LinearHardeningParams = LinearHardeningParams {
    y0: 210.0,
    h: 1600.0,
};

fn whole() -> Trim {
    Trim {
        rows: 0..sheet::SHAPE.0,
        cols: 0..sheet::SHAPE.1,
    }
}

/// `nanconv(U, fspecial('gaussian', 12, 2), 'edge', 'nanout')` and the central differences of
/// `deformationGradient.m`, written out as in `reference/matlab`. `None` where MATLAB
/// interpolates because a neighbour is missing.
fn matlab_gradient(data: &Displacements, step: usize, at: (usize, usize)) -> Option<[f64; 4]> {
    const WINDOW: usize = 12;
    const SIGMA: f64 = 2.0;
    let shape = data.x.dim();
    let filter = |k: usize| {
        let r = k as f64 - 0.5 * (WINDOW - 1) as f64;
        (-r * r / (2.0 * SIGMA * SIGMA)).exp()
    };
    // `conv2(..., 'same')` keeps the full convolution from element `WINDOW / 2` on.
    let from = |i: usize, k: usize| (i + WINDOW / 2).checked_sub(k);
    let smooth = |u: &Array2<f64>, (row, col): (usize, usize)| {
        let (mut sum, mut weight) = (0.0, 0.0);
        for (i, j) in (0..WINDOW).flat_map(|i| (0..WINDOW).map(move |j| (i, j))) {
            let (Some(r), Some(c)) = (from(row, i), from(col, j)) else {
                continue;
            };
            if r < shape.0 && c < shape.1 && !u[(r, c)].is_nan() {
                sum += filter(i) * filter(j) * u[(r, c)];
                weight += filter(i) * filter(j);
            }
        }
        sum / weight
    };
    let (row, col) = at;
    if row == 0 || col == 0 || row + 1 == shape.0 || col + 1 == shape.1 {
        return None;
    }
    let along_x = [(row, col - 1), (row, col + 1)];
    let along_y = [(row - 1, col), (row + 1, col)];
    let points = [at].into_iter().chain(along_x).chain(along_y);
    if points.into_iter().any(|p| data.x[p].is_nan()) {
        return None;
    }
    let pitch_x = (data.x[along_x[1]] - data.x[along_x[0]]) / 2.0;
    let pitch_y = (data.y[along_y[1]] - data.y[along_y[0]]) / 2.0;
    let pitch = (pitch_x.abs() + pitch_y.abs()) / 2.0;
    let (ux, uy) = &data.steps[step];
    let slope =
        |u, [a, b]: [(usize, usize); 2], pitch: f64| (smooth(u, b) - smooth(u, a)) / pitch / 2.0;
    // Y decreases downwards.
    Some([
        slope(ux, along_x, pitch) + 1.0,
        slope(ux, along_y, -pitch),
        slope(uy, along_x, pitch),
        slope(uy, along_y, -pitch) + 1.0,
    ])
}

#[test]
fn matlab_settings_reproduce_the_matlab_algorithm() {
    let smoothing = Smoothing::off_centre(2.0);
    assert_eq!(smoothing.window, 12);
    // Rows closer than columns, so that the mean pitch is neither of them.
    let mut data = sheet::sheet().measured;
    data.y *= 0.95;
    let trim = Trim {
        rows: 1..59,
        cols: 1..35,
    };
    let trimmed = GradientOptions {
        trim: Some(trim),
        ..options(Some(smoothing), Spacing::Mean)
    };
    let field = deformation_gradient(&data, &trimmed).unwrap();
    let mut worst = 0.0_f64;
    let mut count = 0;
    for step in [0, sheet::STEPS - 1] {
        let f = &field.deformation.time_steps[step];
        for ((row, col), x) in field.x.indexed_iter() {
            let at = (row + 1, col + 1);
            // The coordinates of the point stay with it.
            assert_eq!(x.to_bits(), data.x[at].to_bits());
            assert_eq!(field.y[(row, col)].to_bits(), data.y[at].to_bits());
            if let Some(expected) = matlab_gradient(&data, step, at) {
                for (a, b) in f.at_point(row, col).into_iter().zip(expected) {
                    assert!(a.is_finite());
                    worst = worst.max((a - b).abs());
                }
                count += 1;
            }
        }
    }
    println!("{count} points, largest difference {worst:.1e}");
    assert!(count > 3000 && worst < 1e-13);
}

/// One length for both axes scales each difference by the ratio of pitches.
#[test]
fn spacing_per_axis_is_exact_and_the_mean_pitch_is_not() {
    let f = [1.04, -0.03, 0.07, 0.95];
    let data = synthetic(-1.0, |x, y| (f[0] * x + f[1] * y, f[2] * x + f[3] * y));
    let inside = |r: usize, c: usize| full_support(1, r, c);
    let gradient = |spacing| deformation_gradient(&data, &options(None, spacing)).unwrap();
    assert!(worst(&gradient(Spacing::PerAxis), |_, _| f, inside) < 1e-12);
    let mean = 0.5 * (PITCH.0 + PITCH.1);
    let (a, b) = (PITCH.0 / mean, PITCH.1 / mean);
    let scaled = [
        1.0 + (f[0] - 1.0) * a,
        f[1] * b,
        f[2] * a,
        1.0 + (f[3] - 1.0) * b,
    ];
    assert!(worst(&gradient(Spacing::Mean), |_, _| scaled, inside) < 1e-12);
}

/// Smoothing a field whose gradient is linear in space does not change the gradient, but the
/// even window of MATLAB moves it by half a point along rows and columns.
#[test]
fn centred_window_differs_by_the_half_point_shift() {
    let data = synthetic(-1.0, |x, y| {
        (
            x + 0.01 * x * x + 0.004 * x * y,
            y + 0.02 * y * y - 0.01 * x * x,
        )
    });
    let exact = |x: f64, y: f64| {
        [
            1.0 + 0.02 * x + 0.004 * y,
            0.004 * x,
            -0.02 * x,
            1.0 + 0.04 * y,
        ]
    };
    // Y decreases with the row.
    let shifted = |x: f64, y: f64| exact(x + 0.5 * PITCH.0, y - 0.5 * PITCH.1);
    let gradient = |smoothing: Smoothing| {
        let options = options(Some(smoothing), Spacing::PerAxis);
        let inside = move |r, c| full_support(smoothing.window, r, c);
        (deformation_gradient(&data, &options).unwrap(), inside)
    };
    assert_eq!(Smoothing::centred(2.0).window, 13);
    let (centred, inside) = gradient(Smoothing::centred(1.0));
    assert!(worst(&centred, exact, inside) < 1e-11);
    let (matlab, inside) = gradient(Smoothing::off_centre(1.0));
    assert!(worst(&matlab, shifted, inside) < 1e-11);
    assert!(worst(&matlab, exact, inside) > 1e-3);
}

fn identify(deformation: &GradientSeries, coords: &Coords, force: &Force) -> (f64, f64, f64) {
    let field = sheet::uniform(coords);
    let start = LinearHardeningParams {
        y0: 150.0,
        h: 3000.0,
    };
    let fit = Problem::large_deformation(ELASTICITY, deformation, &[field], &coords.area, force)
        .unwrap()
        .identify(start, &LmOptions::default())
        .unwrap();
    assert!(fit.converged);
    (fit.params.y0, fit.params.h, fit.ssr)
}

#[test]
fn identification_from_displacements() {
    let sheet = sheet::sheet();
    // Without the rows at the loaded ends, whose windows are cut. The notch and the sides stay.
    let trim = Trim {
        rows: 7..53,
        cols: 0..sheet::SHAPE.1,
    };
    let force = sheet.force(&trim, ELASTICITY, TRUTH);
    let exact = sheet.exact(&trim);
    let (y0, h, _) = identify(&exact.deformation, &exact.coords, &force);
    println!("exact F: Y0 {y0:.4}, H {h:.3}");
    assert!((y0 - TRUTH.y0).abs() < 1e-3 && (h - TRUTH.h).abs() < 0.02);

    let run = |label: &str, smoothing, spacing| {
        let options = GradientOptions {
            trim: Some(trim.clone()),
            ..options(smoothing, spacing)
        };
        let fields = specimen_fields(&sheet.measured, THICKNESS, &options).unwrap();
        let (y0, h, _) = identify(&fields.deformation, &fields.coords, &force);
        println!("{label}: Y0 {y0:.3}, H {h:.2}");
        (y0, h)
    };
    let (y0, h) = run("differences alone", None, Spacing::PerAxis);
    assert!((y0 - TRUTH.y0).abs() < 0.1 && (h - TRUTH.h).abs() < 2.0);

    // A window as wide as the notch is deep lowers the strain there, so stress has to rise
    // faster with it.
    let matlab = Some(Smoothing::off_centre(2.0));
    let mean = run("MATLAB settings", matlab, Spacing::Mean);
    let per_axis = run("per axis, window 12", matlab, Spacing::PerAxis);
    let centred = run("window 13", Some(Smoothing::centred(2.0)), Spacing::PerAxis);
    for (y0, h) in [mean, per_axis, centred] {
        assert!((y0 / TRUTH.y0 - 1.0).abs() < 0.01);
        assert!((1.05..1.08).contains(&(h / TRUTH.h)));
    }
    // The pitch is the same along both axes.
    assert!((mean.0 - per_axis.0).abs() < 1e-6 && (mean.1 - per_axis.1).abs() < 1e-4);
}

/// From files: coordinates, force and thickness as the only other input.
#[test]
fn identification_from_displacements_coordinates_force_and_thickness() {
    let folder = common::TempFolder::new("sheet");
    let sheet = sheet::sheet();
    sheet.write(&folder.0, &sheet.force(&whole(), ELASTICITY, TRUTH));
    let measured = Displacements::from_folder(&folder.0).unwrap();
    let force = Force::from_csv(&folder.0.join("FGlob.csv")).unwrap();
    let run = |thickness| {
        let fields = specimen_fields(&measured, thickness, &GradientOptions::default()).unwrap();
        let height = fields.coords.calc_roi_height();
        assert!((height - sheet::SHAPE.0 as f64 * sheet::PITCH).abs() < 1e-9);
        identify(&fields.deformation, &fields.coords, &force)
    };
    let (y0, h, ssr) = run(THICKNESS);
    println!("Y0 {y0:.4}, H {h:.3}, SSR {ssr:.3}");
    assert!((y0 - TRUTH.y0).abs() < 0.1 && (h - TRUTH.h).abs() < 2.5);
    assert!(ssr < 1.0);
    // The stress which balances the force falls as the thickness rises.
    let (thick, _, _) = run(1.01 * THICKNESS);
    println!("1% thicker: Y0 {thick:.4}");
    assert!((0.985..0.992).contains(&(thick / y0)));
}
