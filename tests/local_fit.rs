//! Deformation gradient from local fits, and its reduction to modes in time.

mod common;

use common::sheet;
use nalgebra::{DMatrix, DVector};
use ndarray::Array2;
use vfm_rust::fast::{Elasticity, LinearHardeningParams, LmOptions, Problem};
use vfm_rust::strain::bending::Bending;
use vfm_rust::strain::displacement::{DisplacementError, Displacements, Trim, without_ends};
use vfm_rust::strain::local_fit::{
    EDGE_WIDENING, EdgeKind, FitOptions, LocalFit, edge_kinds, fitted_fields,
    fitted_fields_at_edges, fitted_fields_by_edge, fitted_gradient, fitted_gradient_by_edge,
    suggested_width,
};
use vfm_rust::strain::modes::{Modes, keep_modes};
use vfm_rust::{Gradient2D, GradientSeries};

const SHAPE: (usize, usize) = (34, 40);

/// A notch in the left side, a hole and a single missing point.
fn outside(row: usize, col: usize) -> bool {
    let notch = col < 12 && row.abs_diff(16) + col / 3 < 5;
    let hole = (8..11).contains(&row) && (26..30).contains(&col);
    notch || hole || (row, col) == (25, 20)
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Spacing {
    Uniform,
    Varying,
}

/// Displacements `u(x, y)` at each step, on a grid whose rows run down.
fn displacements(
    spacing: Spacing,
    steps: usize,
    u: impl Fn(usize, f64, f64) -> (f64, f64),
) -> Displacements {
    let stretch = |i: usize| match spacing {
        Spacing::Uniform => i as f64,
        Spacing::Varying => i as f64 + 0.3 * (i as f64 * 0.7).sin(),
    };
    let place = |(row, col): (usize, usize)| (0.2 * stretch(col), 7.0 - 0.15 * stretch(row));
    let grid = |value: &dyn Fn(f64, f64) -> f64| {
        Array2::from_shape_fn(SHAPE, |at| {
            let (x, y) = place(at);
            if outside(at.0, at.1) {
                f64::NAN
            } else {
                value(x, y)
            }
        })
    };
    Displacements {
        x: grid(&|x, _| x),
        y: grid(&|_, y| y),
        steps: (0..steps)
            .map(|t| (grid(&|x, y| u(t, x, y).0), grid(&|x, y| u(t, x, y).1)))
            .collect(),
        uz: None,
    }
}

fn options(order: usize, sigma: f64, edge_weight: f64) -> FitOptions {
    FitOptions {
        fit: LocalFit {
            order,
            sigma,
            edge_weight,
        },
        modes: Modes::All,
        trim: None,
        bending: Bending::default(),
    }
}

/// Uniform random numbers from -1 to 1.
fn random(seed: u64) -> impl FnMut() -> f64 {
    let mut state = seed;
    move || {
        // SplitMix64.
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    }
}

#[test]
fn polynomials_up_to_the_order_are_exact_at_edges_and_missing_points() {
    // Every term of order n, with d/dx and d/dy.
    let term = |c: f64, n: i32, x: f64, y: f64| -> [f64; 3] {
        let mut sum = [0.0; 3];
        for p in 0..=n {
            let c = c * (1.0 + 0.4 * f64::from(p));
            let (a, b) = (n - p, p);
            sum[0] += c * x.powi(a) * y.powi(b);
            sum[1] += c * f64::from(a) * x.powi((a - 1).max(0)) * y.powi(b);
            sum[2] += c * f64::from(b) * x.powi(a) * y.powi((b - 1).max(0));
        }
        sum
    };
    let field = |order: usize, scale: f64, x: f64, y: f64| -> [f64; 3] {
        let mut sum = [0.0; 3];
        for n in 0..=order as i32 {
            for (s, t) in sum
                .iter_mut()
                .zip(term(scale * 0.1_f64.powi(n), n, x - 4.0, y - 4.0))
            {
                *s += t;
            }
        }
        sum
    };
    for spacing in [Spacing::Uniform, Spacing::Varying] {
        for order in 1..=4 {
            let data = displacements(spacing, 1, |_, x, y| {
                (field(order, 0.3, x, y)[0], field(order, -0.2, x, y)[0])
            });
            for (sigma, edge_weight) in [(1.5, 1.0), (2.5, 0.1)] {
                let (found, _) =
                    fitted_gradient(&data, &options(order, sigma, edge_weight)).unwrap();
                let f = &found.deformation.time_steps[0];
                for ((r, c), &x) in data.x.indexed_iter() {
                    if outside(r, c) {
                        assert!(f.at_point(r, c).iter().all(|v| v.is_nan()));
                        continue;
                    }
                    let (a, b) = (
                        field(order, 0.3, x, data.y[[r, c]]),
                        field(order, -0.2, x, data.y[[r, c]]),
                    );
                    let expected = [1.0 + a[1], a[2], b[1], 1.0 + b[2]];
                    for (found, expected) in f.at_point(r, c).into_iter().zip(expected) {
                        assert!(
                            (found - expected).abs() < 1e-10,
                            "{spacing:?}, order {order}, ({r}, {c}): {found} not {expected}"
                        );
                    }
                }
            }
        }
    }
}

/// The derivatives by a least squares solution of the whole window at once.
fn direct(data: &Displacements, u: &Array2<f64>, fit: LocalFit, at: (usize, usize)) -> [f64; 2] {
    let sigma = [0.2 * fit.sigma, 0.15 * fit.sigma];
    let reach = (3.0 * fit.sigma).ceil() as usize;
    let measured = |r: usize, c: usize| r < SHAPE.0 && c < SHAPE.1 && !outside(r, c);
    let (mut terms, mut values) = (Vec::new(), Vec::new());
    for r in at.0.saturating_sub(reach)..=at.0 + reach {
        for c in at.1.saturating_sub(reach)..=at.1 + reach {
            if !measured(r, c) {
                continue;
            }
            let (dx, dy) = (data.x[[r, c]] - data.x[at], data.y[[r, c]] - data.y[at]);
            let around = (0..9).all(|k| {
                let (r, c) = ((r + k / 3).checked_sub(1), (c + k % 3).checked_sub(1));
                r.zip(c).is_some_and(|(r, c)| measured(r, c))
            });
            let trust = if around { 1.0 } else { fit.edge_weight };
            let distance = (dx / sigma[0]).powi(2) + (dy / sigma[1]).powi(2);
            let root = (trust * (-0.5 * distance).exp()).sqrt();
            for order in 0..=fit.order as i32 {
                terms.extend((0..=order).map(|p| root * dx.powi(order - p) * dy.powi(p)));
            }
            values.push(root * u[[r, c]]);
        }
    }
    let matrix = DMatrix::from_row_slice(values.len(), terms.len() / values.len(), &terms);
    let solution = matrix
        .svd(true, true)
        .solve(&DVector::from_vec(values), 1e-14)
        .unwrap();
    [solution[1], solution[2]]
}

#[test]
fn derivatives_are_those_of_a_direct_least_squares_fit() {
    let mut next = random(1);
    let noise = Array2::from_shape_simple_fn(SHAPE, &mut next);
    let mut data = displacements(Spacing::Uniform, 1, |_, _, _| (0.0, 0.0));
    data.steps[0].0 += &noise;
    // Complete windows, corners, sides, and next to the notch, hole and lone point.
    let points = [
        (17, 24),
        (18, 27),
        (0, 0),
        (33, 39),
        (0, 20),
        (15, 39),
        (16, 13),
        (11, 1),
        (11, 27),
        (25, 21),
    ];
    for order in 1..=3 {
        for (sigma, edge_weight) in [(1.3, 1.0), (2.0, 0.1), (2.7, 1.0)] {
            let options = options(order, sigma, edge_weight);
            let (found, _) = fitted_gradient(&data, &options).unwrap();
            for at in points {
                let [f11, f12, f21, f22] = found.deformation.time_steps[0].at_point(at.0, at.1);
                let expected = direct(&data, &data.steps[0].0, options.fit, at);
                for (found, expected) in [f11 - 1.0, f12].into_iter().zip(expected) {
                    assert!(
                        (found - expected).abs() < 1e-9 * (1.0 + expected.abs()),
                        "order {order}, sigma {sigma}, {at:?}: {found} not {expected}"
                    );
                }
                assert_eq!([f21, f22], [0.0, 1.0]);
            }
        }
    }
}

/// Points without a neighbour above, below, left or right.
fn outermost((row, col): (usize, usize)) -> bool {
    let measured = |r: Option<usize>, c: Option<usize>| {
        r.zip(c)
            .is_some_and(|(r, c)| r < SHAPE.0 && c < SHAPE.1 && !outside(r, c))
    };
    !(measured(row.checked_sub(1), Some(col))
        && measured(Some(row + 1), Some(col))
        && measured(Some(row), col.checked_sub(1))
        && measured(Some(row), Some(col + 1)))
}

#[test]
fn fits_at_edges_are_quadratics_with_a_wider_window_at_the_outermost_points() {
    let mut next = random(2);
    let noise = Array2::from_shape_simple_fn(SHAPE, &mut next);
    let mut data = displacements(Spacing::Uniform, 1, |_, _, _| (0.0, 0.0));
    data.steps[0].0 += &noise;
    let sigma = 1.6;
    let found = |data: &Displacements| {
        let (fields, _) =
            fitted_fields_at_edges(data, 1.5, sigma, Modes::All, None, Bending::default()).unwrap();
        fields.deformation.time_steps[0].clone()
    };
    let f = found(&data);
    let (plane, _) = fitted_gradient(&data, &options(1, sigma, 1.0)).unwrap();
    // Two complete windows, then sides, corners, notch, hole and lone point, then one
    // step inside a side.
    let points = [
        (17, 24),
        (20, 28),
        (0, 0),
        (0, 20),
        (16, 12),
        (11, 27),
        (25, 21),
        (1, 20),
    ];
    for (i, at) in points.into_iter().enumerate() {
        assert_eq!(outermost(at), (2..7).contains(&i), "{at:?}");
        let width = if outermost(at) {
            EDGE_WIDENING * sigma
        } else {
            sigma
        };
        let fit = LocalFit {
            order: 2,
            ..LocalFit::linear(width)
        };
        let expected = direct(&data, &data.steps[0].0, fit, at);
        let [f11, f12, ..] = f.at_point(at.0, at.1);
        for (found, expected) in [f11 - 1.0, f12].into_iter().zip(expected) {
            assert!(
                (found - expected).abs() < 1e-9 * (1.0 + expected.abs()),
                "{at:?}"
            );
        }
        if i < 2 {
            let plane = plane.deformation.time_steps[0].at_point(at.0, at.1);
            assert!((f11 - plane[0]).abs() < 1e-12 && (f12 - plane[1]).abs() < 1e-12);
        }
    }

    // Exact for quadratics, everywhere and on any grid.
    let u = |_, x: f64, y: f64| (0.01 * x * x - 0.02 * x * y, 0.03 * y * y + 0.01 * x);
    for spacing in [Spacing::Uniform, Spacing::Varying] {
        let data = displacements(spacing, 1, u);
        let f = found(&data);
        for ((r, c), &x) in data.x.indexed_iter().filter(|(_, x)| x.is_finite()) {
            let y = data.y[[r, c]];
            let expected = [1.0 + 0.02 * x - 0.02 * y, -0.02 * x, 0.01, 1.0 + 0.06 * y];
            for (found, expected) in f.at_point(r, c).into_iter().zip(expected) {
                assert!((found - expected).abs() < 1e-10, "{spacing:?} ({r}, {c})");
            }
        }
    }
}

/// Points around the centre of a window, each with the weight of its value.
type Weights = Vec<([f64; 2], f64)>;

/// Derivative along x at the centre of a complete window of `2 reach + 1` points at unit
/// distance, as weights of the values, by least squares with the terms up to `order`.
fn slope_weights(order: i32, reach: i32, weight: impl Fn(f64) -> f64) -> Weights {
    let offsets = || (-reach..=reach).map(f64::from);
    let points: Vec<_> = offsets()
        .flat_map(|y| offsets().map(move |x| [x, y]))
        .collect();
    let terms: Vec<(i32, i32)> = (0..=order)
        .flat_map(|n| (0..=n).map(move |p| (n - p, p)))
        .collect();
    let of = |[x, y]: [f64; 2], (a, b): (i32, i32)| x.powi(a) * y.powi(b);
    let design = DMatrix::from_fn(points.len(), terms.len(), |i, k| of(points[i], terms[k]));
    let weights: Vec<f64> = points.iter().map(|p| weight(p[0]) * weight(p[1])).collect();
    let weighted = DMatrix::from_fn(points.len(), terms.len(), |i, k| {
        weights[i] * design[(i, k)]
    });
    let solution = (weighted.transpose() * design).try_inverse().unwrap() * weighted.transpose();
    let row = solution.row(1);
    points.into_iter().zip(row.iter().copied()).collect()
}

/// The two statements on strain windows in `GLOSSARY.md`.
#[test]
fn strain_windows_compare_as_the_glossary_says() {
    let sigma = 2.65;
    let gauss = |d: f64| (-0.5 * (d / sigma).powi(2)).exp();
    let gaussian = slope_weights(1, 8, gauss);
    let equal = |n: i32| slope_weights(1, (n - 1) / 2, |_| 1.0);

    // In a complete window the quadratic terms leave the slope at the centre as it is.
    for (linear, quadratic) in [
        (&gaussian, slope_weights(2, 8, gauss)),
        (&equal(11), slope_weights(2, 5, |_| 1.0)),
    ] {
        for ((_, a), (_, b)) in linear.iter().zip(&quadratic) {
            assert!((a - b).abs() < 1e-12, "{a} not {b}");
        }
    }

    // The noise is as in an equal window of 11 points, 4.2 sigma.
    let noise = |w: &Weights| w.iter().map(|(_, w)| w * w).sum::<f64>().sqrt();
    // The slope found for x^3 and x y^2, where the true one is 0.
    let error = |w: &Weights, a: i32, b: i32| -> f64 {
        w.iter().map(|([x, y], w)| w * x.powi(a) * y.powi(b)).sum()
    };
    let window = |of: &dyn Fn(&Weights) -> f64| {
        // Between odd numbers of points by the power law which fits both.
        let (target, sizes) = (of(&gaussian), [7, 9, 11, 13]);
        let pairs = sizes.windows(2).map(|n| (n[0], n[1]));
        let mut found = pairs.filter_map(|(n, m)| {
            let (a, b) = (of(&equal(n)), of(&equal(m)));
            let part = (target / a).ln() / (b / a).ln();
            (0.0..=1.0)
                .contains(&part)
                .then(|| f64::from(n) * (f64::from(m) / f64::from(n)).powf(part))
        });
        found.next().unwrap() / sigma
    };
    let (noise, along, across) = (
        window(&noise),
        window(&|w| error(w, 3, 0)),
        window(&|w| error(w, 1, 2)),
    );
    println!("N / sigma: noise {noise:.3}, smoothing along {along:.3}, across {across:.3}");
    assert!((noise - 4.17).abs() < 0.05, "{noise}");
    assert!((along - 4.47).abs() < 0.08, "{along}");
    assert!((across - 3.46).abs() < 0.08, "{across}");
}

#[test]
fn kinds_of_edges_follow_from_the_places_without_data() {
    let shape = (60, 50);
    // Round notches of 14 points on both sides around row 30, whose roots are straight in
    // a small window, below an empty row and beside an empty column.
    let hole = |r: usize, c: usize| {
        let notch = |side: f64| (r as f64 - 30.0).hypot(c as f64 - side) < 14.0;
        r == 0 || c == 0 || notch(1.0) || notch(49.0)
    };
    let of = |value: &dyn Fn(usize, usize) -> f64| {
        Array2::from_shape_fn(
            shape,
            |(r, c)| if hole(r, c) { f64::NAN } else { value(r, c) },
        )
    };
    let (x, y) = (of(&|_, c| 0.2 * c as f64), of(&|r, _| -0.2 * r as f64));
    // Windows of 6 points on each side.
    let kinds = edge_kinds(&x, &y, 2.0);
    for (at, kind) in [
        ((30, 25), EdgeKind::Inside),
        ((30, 15), EdgeKind::Notch),
        ((30, 21), EdgeKind::Inside),
        ((30, 20), EdgeKind::Notch),
        ((1, 25), EdgeKind::LoadedEnd),
        ((6, 25), EdgeKind::LoadedEnd),
        ((7, 25), EdgeKind::Inside),
        ((59, 25), EdgeKind::LoadedEnd),
        ((8, 1), EdgeKind::StraightSide),
        ((1, 1), EdgeKind::StraightSide),
        ((8, 49), EdgeKind::StraightSide),
        ((14, 1), EdgeKind::Notch),
    ] {
        assert_eq!(kinds[at], Some(kind), "{at:?}");
    }
    assert_eq!(kinds[(30, 5)], None);
    assert_eq!(kinds[(0, 25)], None);
    // Without the rows beyond the notch, it meets the loaded end.
    let cut = |of: &Array2<f64>| of.slice(ndarray::s![20.., ..]).to_owned();
    let kinds = edge_kinds(&cut(&x), &cut(&y), 2.0);
    assert_eq!(kinds[(0, 14)], Some(EdgeKind::NotchAtEnd));
    assert_eq!(kinds[(0, 25)], Some(EdgeKind::LoadedEnd));
}

#[test]
fn fits_by_edge_are_quadratics_at_notches_and_planes_elsewhere() {
    let mut next = random(5);
    let noise = Array2::from_shape_simple_fn(SHAPE, &mut next);
    for spacing in [Spacing::Uniform, Spacing::Varying] {
        let mut data = displacements(spacing, 3, |t, x, y| {
            (0.01 * (x * y).sin() * t as f64, 0.02 * x.cos())
        });
        data.steps[1].0.scaled_add(1e-3, &noise);
        data.steps[2].1.scaled_add(1e-3, &noise);
        let sigma = 1.6;
        let plane = fitted_gradient(&data, &options(1, sigma, 1.0)).unwrap().0;
        let bending = Bending::default();
        let quadratic = fitted_fields_at_edges(&data, 1.5, sigma, Modes::All, None, bending);
        let quadratic = quadratic.unwrap().0;
        let found = fitted_fields_by_edge(&data, 1.5, sigma, Modes::All, None, bending);
        let found = found.unwrap().0;
        assert_eq!(found.dropped, quadratic.dropped);
        let kinds = edge_kinds(&data.x, &data.y, sigma);
        let mut count = [0; 2];
        for t in 0..3 {
            let at = |series: &GradientSeries, (r, c)| series.time_steps[t].at_point(r, c);
            for (place, kind) in kinds.indexed_iter() {
                let found = at(&found.deformation, place);
                match kind {
                    None => assert!(found.iter().all(|f| f.is_nan())),
                    Some(kind) if kind.is_notch() => {
                        count[0] += 1;
                        let expected = at(&quadratic.deformation, place);
                        for (a, b) in found.into_iter().zip(expected) {
                            assert!((a - b).abs() < 1e-12, "{place:?}: {a} {b}");
                        }
                    }
                    Some(_) => {
                        count[1] += 1;
                        let expected = at(&plane.deformation, place);
                        assert_eq!(found.map(f64::to_bits), expected.map(f64::to_bits));
                    }
                }
            }
        }
        assert!(count.iter().all(|&n| n > 300), "{count:?}");

        // Rows are removed after the fit.
        let trim = without_ends(&data.x, None, 4).unwrap();
        let part = fitted_gradient_by_edge(&data, sigma, Modes::All, Some(trim))
            .unwrap()
            .0;
        assert_eq!(part.deformation.shape, (SHAPE.0 - 8, SHAPE.1));
        for (a, b) in (part.deformation.time_steps.iter()).zip(&found.deformation.time_steps) {
            let b = b.c22.slice(ndarray::s![4..SHAPE.0 - 4, ..]);
            let same =
                |(a, b): (&f64, &f64)| a.to_bits() == b.to_bits() || a.is_nan() && b.is_nan();
            assert!(a.c22.iter().zip(b).all(same));
        }
    }
}

/// The command line: without the new options everything stays as it was.
#[test]
fn the_command_line_removes_rows_and_fits_by_edge_only_if_asked() {
    let folder = std::env::temp_dir().join(format!("vfm_by_edge_{}", std::process::id()));
    let write = |name: &str, grid: &Array2<f64>| {
        let line = |row: ndarray::ArrayView1<f64>| {
            let cells = row.iter().map(|v| {
                if v.is_nan() {
                    String::new()
                } else {
                    v.to_string()
                }
            });
            cells.collect::<Vec<_>>().join(",")
        };
        let lines: Vec<_> = grid.rows().into_iter().map(line).collect();
        std::fs::write(folder.join(name), lines.join("\n")).unwrap();
    };
    // Uniform tension along y, whose force is known in the elastic range.
    let steps = 6;
    let strain = |t: usize| 1.5e-4 * (t + 1) as f64;
    let data = displacements(Spacing::Uniform, steps, |t, x, y| {
        (
            x * ((-0.3 * strain(t)).exp() - 1.0),
            y * (strain(t).exp() - 1.0),
        )
    });
    for name in ["Ux", "Uy"] {
        std::fs::create_dir_all(folder.join(name)).unwrap();
    }
    write("X.csv", &data.x);
    write("Y.csv", &data.y);
    for (t, (ux, uy)) in data.steps.iter().enumerate() {
        write(&format!("Ux/{t}.csv"), ux);
        write(&format!("Uy/{t}.csv"), uy);
    }
    let force = Array2::from_shape_fn((steps, 1), |(t, _)| 200_000.0 * strain(t) * 7.8 * 1.5);
    write("FGlob.csv", &force);
    let run = |extra: &[&str]| {
        let out = std::process::Command::new(env!("CARGO_BIN_EXE_vfm_rust"))
            .arg(&folder)
            .args([
                "--thickness",
                "1.5",
                "--youngs-modulus",
                "2e5",
                "--poisson-ratio",
                "0.3",
            ])
            .args(["--repeats", "1", "--threads", "2", "--start", "210,1600"])
            .args(extra)
            .output()
            .unwrap();
        (
            String::from_utf8(out.stdout).unwrap(),
            String::from_utf8(out.stderr).unwrap(),
        )
    };
    let height = |text: &str| {
        let line = text
            .lines()
            .find(|l| l.contains("ROI height"))
            .unwrap_or_default();
        line.to_string()
    };
    let (default, _) = run(&[]);
    assert!(
        default.contains("smoothing: local linear fit, sigma 2.65; trim: none"),
        "{default}"
    );
    assert!(!default.contains("removed at each loaded end"));
    let (explicit, _) = run(&["--method", "linear", "--ends", "0"]);
    assert_eq!(height(&default), height(&explicit));
    assert!(height(&default).contains("5.10 mm"), "{default}");

    let (by_edge, _) = run(&["--method", "by-edge", "--ends", "4"]);
    assert!(
        by_edge.contains("local fit by kind of edge, sigma 2.65"),
        "{by_edge}"
    );
    assert!(by_edge.contains("4 rows removed at each loaded end"));
    assert!(height(&by_edge).contains("3.90 mm"), "{by_edge}");
    let (_, error) = run(&["--ends", "17"]);
    assert!(error.contains("leaves fewer than two"), "{error}");
    let (_, error) = run(&["--ends", "some"]);
    assert!(error.contains("--ends needs a number of rows"), "{error}");
    std::fs::remove_dir_all(&folder).unwrap();
}

/// Strain which rises towards the left side, as at a notch.
#[test]
fn fits_at_edges_follow_strain_which_rises_towards_them() {
    let data = displacements(Spacing::Uniform, 1, |_, x, y| {
        (-0.01 * (-x).exp(), 0.02 * y)
    });
    let error = |f: &Gradient2D| {
        (20..30)
            .map(|r| (f.c11[[r, 0]] - 1.0 - 0.01).abs())
            .fold(0.0, f64::max)
    };
    let (plane, _) = fitted_gradient(&data, &options(1, 2.0, 1.0)).unwrap();
    let (edges, _) =
        fitted_fields_at_edges(&data, 1.5, 2.0, Modes::All, None, Bending::default()).unwrap();
    let plane = error(&plane.deformation.time_steps[0]);
    let edges = error(&edges.deformation.time_steps[0]);
    assert!(edges < 0.5 * plane, "{edges} against {plane}");
}

#[test]
fn trimming_keeps_the_values_of_the_full_grid() {
    let data = displacements(Spacing::Uniform, 3, |t, x, y| {
        (0.01 * (x * y).sin() * t as f64, 0.02 * x.cos())
    });
    let full = options(1, 1.5, 1.0);
    let trim = Trim {
        rows: 2..31,
        cols: 3..40,
    };
    let trimmed = FitOptions {
        trim: Some(trim),
        ..full.clone()
    };
    let (full, _) = fitted_gradient(&data, &full).unwrap();
    let (fields, _) = fitted_fields(&data, 1.5, &trimmed).unwrap();
    let (coords, deformation) = (fields.coords, fields.deformation);
    assert_eq!(deformation.shape, (29, 37));
    assert_eq!(coords.shape(), (29, 37));
    for (a, b) in deformation
        .time_steps
        .iter()
        .zip(&full.deformation.time_steps)
    {
        for (r, c) in (0..29).flat_map(|r| (0..37).map(move |c| (r, c))) {
            let (a, b) = (a.at_point(r, c), b.at_point(r + 2, c + 3));
            assert_eq!(a.map(f64::to_bits), b.map(f64::to_bits));
        }
    }
}

#[test]
fn bad_input_is_an_error() {
    let data = displacements(Spacing::Uniform, 2, |_, x, _| (x, 0.0));
    let run = |data: &Displacements, options: &FitOptions| fitted_gradient(data, options).err();
    for (order, sigma, edge_weight) in [
        (0, 2.0, 1.0),
        (6, 2.0, 1.0),
        (1, 0.0, 1.0),
        (1, f64::NAN, 1.0),
        (1, 2.0, 0.0),
    ] {
        assert!(matches!(
            run(&data, &options(order, sigma, edge_weight)),
            Some(DisplacementError::Options(_))
        ));
    }
    // Two load steps are too few to choose modes.
    let automatic = FitOptions {
        modes: Modes::Automatic,
        ..options(1, 2.0, 1.0)
    };
    assert!(matches!(
        run(&data, &automatic),
        Some(DisplacementError::Options(_))
    ));

    let mut missing = data.clone();
    missing.steps[1].0[[3, 4]] = f64::NAN;
    assert_eq!(
        run(&missing, &options(1, 2.0, 1.0)),
        Some(DisplacementError::Unmeasured {
            step: 1,
            row: 3,
            col: 4
        })
    );
}

#[test]
fn points_without_neighbours_along_an_axis_are_dropped() {
    let linear = |_, x: f64, y: f64| (0.02 * x - 0.01 * y, 0.03 * x + 0.04 * y);
    let expected = [1.02, -0.01, 0.03, 1.04];
    for spacing in [Spacing::Uniform, Spacing::Varying] {
        // Above row 20 only row 4 is left, out of reach of the others, and a corner of
        // three points, enough for a plane at the one with neighbours along both axes.
        let mut data = displacements(spacing, 1, linear);
        let corner = [(12, 30), (12, 31), (13, 30)];
        for (at, x) in data.x.indexed_iter_mut() {
            if at.0 != 4 && at.0 < 20 && !corner.contains(&at) {
                *x = f64::NAN;
            }
        }
        for order in [1, 2] {
            let (fields, _) = fitted_fields(&data, 1.5, &options(order, 1.0, 1.0)).unwrap();
            let row = (0..SHAPE.1).map(|col| (4, col));
            let dropped: Vec<_> = row.chain(corner[1..].iter().copied()).collect();
            assert_eq!(fields.dropped, dropped, "order {order}");
            let f = &fields.deformation.time_steps[0];
            for (at, x) in data.x.indexed_iter() {
                let found = f.at_point(at.0, at.1);
                if x.is_nan() || dropped.contains(&at) {
                    assert!(found.iter().all(|v| v.is_nan()));
                    assert!(fields.coords.area[at].is_nan() && fields.coords.y[at].is_nan());
                } else {
                    for (a, b) in found.into_iter().zip(expected) {
                        assert!((a - b).abs() < 1e-10, "{at:?}: {a} not {b}");
                    }
                }
            }
        }
    }

    // Two crossed lines of points have neighbours along both axes only where they meet.
    let mut cross = displacements(Spacing::Uniform, 1, linear);
    for ((row, col), x) in cross.x.indexed_iter_mut() {
        if row != 30 && col != 5 {
            *x = f64::NAN;
        }
    }
    let (fields, _) = fitted_fields(&cross, 1.5, &options(1, 2.0, 1.0)).unwrap();
    let kept = fields
        .coords
        .x
        .indexed_iter()
        .filter(|(_, x)| x.is_finite());
    assert_eq!(kept.map(|(at, _)| at).collect::<Vec<_>>(), [(30, 5)]);
}

#[test]
fn the_suggested_width_follows_the_noise() {
    let yield_strain = 210.0 / 200_500.0;
    // The example in `docs/agents/records/smoothing-and-local-fits.md`.
    assert!((suggested_width(2.0, 125e-6, yield_strain) - 2.7).abs() < 0.05);
    // Noise falls as 1 / sigma^2, so another trial gives the same answer.
    let again = suggested_width(3.0, 125e-6 * 4.0 / 9.0, yield_strain);
    assert!((again - suggested_width(2.0, 125e-6, yield_strain)).abs() < 1e-12);
    assert_eq!(suggested_width(2.0, 1e-6, yield_strain), 2.0);
}

/// `F = I + sum of history * map`, for three histories.
fn low_rank(steps: usize) -> GradientSeries {
    let shape = (30, 40);
    let time_steps = (0..steps)
        .map(|t| {
            let t = t as f64 / steps as f64;
            let history = [t, (t - 0.3).max(0.0), t * t];
            let map = |k: usize, i: usize| {
                Array2::from_shape_fn(shape, |(r, c)| {
                    if (r, c) == (4, 5) {
                        return f64::NAN;
                    }
                    let phase = (r * (k + 1) + c * (i + 1)) as f64;
                    0.02 * history[k] * (0.1 * phase).cos()
                })
            };
            let component = |i: usize, identity: f64| {
                (0..3).fold(map(0, i) * 0.0 + identity, |s, k| s + map(k, i))
            };
            Gradient2D {
                c11: component(0, 1.0),
                c12: component(1, 0.0),
                c21: component(2, 0.0),
                c22: component(3, 1.0),
            }
        })
        .collect();
    GradientSeries { time_steps, shape }
}

fn rms(a: &GradientSeries, b: &GradientSeries) -> f64 {
    let steps = a.time_steps.iter().zip(&b.time_steps);
    let squares: Vec<f64> = steps
        .flat_map(|(a, b)| a.components().into_iter().zip(b.components()))
        .flat_map(|(a, b)| a.iter().zip(b).map(|(a, b)| (a - b).powi(2)))
        .filter(|s| s.is_finite())
        .collect();
    (squares.iter().sum::<f64>() / squares.len() as f64).sqrt()
}

#[test]
fn modes_keep_the_deformation_and_drop_noise() {
    let exact = low_rank(40);
    let mut found = exact.clone();
    let modes = keep_modes(&mut found, Modes::Count(3)).unwrap();
    assert!(rms(&found, &exact) < 1e-14);
    assert!(modes.singular_values[3] < 1e-9);
    assert!(found.time_steps[7].c12[[4, 5]].is_nan());

    let mut next = random(2);
    let mut noisy = exact.clone();
    for f in &mut noisy.time_steps {
        for c in [&mut f.c11, &mut f.c12, &mut f.c21, &mut f.c22] {
            c.mapv_inplace(|v| v + 1e-4 * next());
        }
    }
    let noise = 1e-4 / 3.0_f64.sqrt();
    let mut all = noisy.clone();
    let seen = keep_modes(&mut all, Modes::All).unwrap();
    assert_eq!(rms(&all, &noisy), 0.0);
    assert_eq!(seen.kept, 40);
    assert!((seen.noise.unwrap() / noise - 1.0).abs() < 0.02);

    let mut reduced = noisy.clone();
    let modes = keep_modes(&mut reduced, Modes::Automatic).unwrap();
    assert_eq!(modes.kept, 3);
    assert_eq!(modes.noise, seen.noise);
    // Three modes of forty hold 3 / 40 of the noise variance.
    let ratio = rms(&reduced, &exact) / noise / (3.0_f64 / 40.0).sqrt();
    assert!((ratio - 1.0).abs() < 0.05, "{ratio}");

    for bad in [0, 41] {
        assert!(keep_modes(&mut reduced, Modes::Count(bad)).is_err());
    }
}

#[test]
fn unloaded_images_remove_the_noise_of_the_reference() {
    let exact = displacements(Spacing::Uniform, 4, |t, x, y| (x * t as f64, -y * t as f64));
    let mut next = random(3);
    let reference = Array2::from_shape_simple_fn(SHAPE, &mut next);
    let add_reference = |data: &mut Displacements| {
        for (ux, uy) in &mut data.steps {
            *ux += &reference;
            *uy -= &reference;
        }
    };
    let mut loaded = exact.clone();
    add_reference(&mut loaded);
    // Noise of the unloaded images which cancels in their mean.
    let mut unloaded = displacements(Spacing::Uniform, 2, |t, x, _| (x * (t as f64 - 0.5), 0.0));
    add_reference(&mut unloaded);
    loaded.subtract_unloaded(&unloaded).unwrap();
    for ((ax, ay), (bx, by)) in loaded.steps.iter().zip(&exact.steps) {
        for (a, b) in ax.iter().zip(bx).chain(ay.iter().zip(by)) {
            assert!(a.is_nan() && b.is_nan() || (a - b).abs() < 1e-13);
        }
    }

    unloaded.x[[20, 20]] = f64::NAN;
    assert!(loaded.subtract_unloaded(&unloaded).is_err());
}

/// The notched sheet of `common::sheet`, against the parameters behind its force.
/// `tests/published` does the same with displacements from images.
#[test]
fn local_fits_of_a_notched_sheet_give_its_parameters() {
    let elasticity = Elasticity {
        youngs_modulus: 200_500.0,
        poisson_ratio: 0.3,
    };
    let truth = LinearHardeningParams {
        y0: 210.0,
        h: 1600.0,
    };
    let sheet = sheet::sheet();
    let trim = Trim {
        rows: 7..53,
        cols: 0..sheet::SHAPE.1,
    };
    let force = sheet.force(&trim, elasticity, truth);
    let identify = |label: &str, at_edges: bool, modes: Modes| {
        let (data, trim) = (&sheet.measured, Some(trim.clone()));
        let fields = if at_edges {
            let bending = Bending::default();
            fitted_fields_at_edges(data, sheet::THICKNESS, 2.7, modes, trim, bending)
        } else {
            let options = FitOptions {
                fit: LocalFit::linear(2.7),
                modes,
                trim,
                bending: Bending::default(),
            };
            fitted_fields(data, sheet::THICKNESS, &options)
        };
        let fields = fields.unwrap().0;
        let (coords, f) = (&fields.coords, &fields.deformation);
        let field = sheet::uniform(coords);
        let start = LinearHardeningParams {
            y0: 120.0,
            h: 500.0,
        };
        let fit = Problem::large_deformation(elasticity, f, &[field], &coords.area, &force)
            .unwrap()
            .identify(start, &LmOptions::default())
            .unwrap();
        println!("{label}: Y0 {:.3}, H {:.2}", fit.params.y0, fit.params.h);
        assert!(fit.converged);
        (fit.params.y0, fit.params.h)
    };
    let error = |(y0, h): (f64, f64)| (y0 / truth.y0 - 1.0, h / truth.h - 1.0);
    // Without noise nothing is lost by the choice of modes.
    let planes = identify("planes", false, Modes::Automatic);
    let all = identify("planes, all modes", false, Modes::All);
    assert!((planes.0 - all.0).abs() < 1e-3 && (planes.1 - all.1).abs() < 1e-2);
    // The window is as wide as the notch is deep. Quadratics at the edges lose less.
    let planes = error(planes);
    assert!(planes.0.abs() < 0.012 && planes.1.abs() < 0.025);
    let quadratics = error(identify("quadratics at edges", true, Modes::All));
    assert!(quadratics.0.abs() < 0.8 * planes.0.abs() && quadratics.1.abs() < 0.9 * planes.1.abs());
}
