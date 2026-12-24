//! Bending and twist taken out of the deformation gradient.

use ndarray::Array2;
use vfm_rust::strain::bending::{Bending, Surfaces};
use vfm_rust::strain::displacement::{
    DeformationField, DisplacementError, Displacements, GradientOptions, Smoothing, Trim,
    specimen_fields,
};
use vfm_rust::strain::local_fit::{FitOptions, LocalFit, fitted_fields, fitted_fields_at_edges};
use vfm_rust::strain::modes::Modes;
use vfm_rust::{Gradient2D, GradientSeries};

const SHAPE: (usize, usize) = (41, 37);
const PITCH: f64 = 0.25;
const T: f64 = 1.5;

fn outside(row: usize, col: usize) -> bool {
    col < 12 && row.abs_diff(20) + col / 3 < 6
}

fn grid(value: impl Fn(f64, f64) -> f64) -> Array2<f64> {
    Array2::from_shape_fn(SHAPE, |(row, col)| {
        if outside(row, col) {
            f64::NAN
        } else {
            value(100.0 + PITCH * col as f64, 7.0 - PITCH * row as f64)
        }
    })
}

/// A polynomial of X and Y, `c x^i y^j` about the middle of the grid.
#[derive(Clone)]
struct Polynomial(Vec<(f64, i32, i32)>);

impl Polynomial {
    /// Value, and derivatives 1, 2, 11, 22, 12.
    fn at(&self, x: f64, y: f64) -> [f64; 6] {
        let (x, y) = (x - 104.0, y - 2.0);
        let mut out = [0.0; 6];
        let power = |v: f64, n: i32| if n < 0 { 0.0 } else { v.powi(n) };
        for &(c, i, j) in &self.0 {
            let (a, b) = (f64::from(i), f64::from(j));
            out[0] += c * power(x, i) * power(y, j);
            out[1] += c * a * power(x, i - 1) * power(y, j);
            out[2] += c * b * power(x, i) * power(y, j - 1);
            out[3] += c * a * (a - 1.0) * power(x, i - 2) * power(y, j);
            out[4] += c * b * (b - 1.0) * power(x, i) * power(y, j - 2);
            out[5] += c * a * b * power(x, i - 1) * power(y, j - 1);
        }
        out
    }
}

/// Surface strains of up to 2e-3 at the corners.
fn quartic() -> Polynomial {
    Polynomial(vec![
        (0.3, 0, 0),
        (2e-3, 1, 0),
        (-1e-3, 0, 1),
        (4e-4, 2, 0),
        (-3e-4, 1, 1),
        (2e-4, 0, 2),
        (3e-5, 3, 0),
        (-2e-5, 1, 2),
        (5e-6, 4, 0),
        (-4e-6, 2, 2),
        (3e-6, 1, 3),
        (6e-6, 0, 4),
    ])
}

/// What a camera sees of a sheet with `mid(x, y)` as F in the middle and the shape `w`:
/// F of the face and its displacement out of the plane, both without approximation of the
/// thickness.
fn seen(
    mid: impl Fn(f64, f64) -> [f64; 4],
    w: &Polynomial,
) -> (DeformationField, Vec<Array2<f64>>) {
    let j = |x, y| {
        let [a, b, c, d] = mid(x, y);
        a * d - b * c
    };
    let face = |i: usize| {
        let mid = &mid;
        grid(move |x, y| {
            let [_, _, _, w11, w22, w12] = w.at(x, y);
            mid(x, y)[i] - 0.5 * T / j(x, y) * [w11, w12, w12, w22][i]
        })
    };
    let f = Gradient2D {
        c11: face(0),
        c12: face(1),
        c21: face(2),
        c22: face(3),
    };
    let field = DeformationField {
        x: grid(|x, _| x),
        y: grid(|_, y| y),
        deformation: GradientSeries {
            time_steps: vec![f],
            shape: SHAPE,
        },
        dropped: Vec::new(),
    };
    let recedes = |x: f64, y: f64| 0.5 * T * (1.0 - 1.0 / j(x, y));
    (field, vec![grid(|x, y| w.at(x, y)[0] - recedes(x, y))])
}

/// Largest error of F after the correction.
fn error(mid: impl Fn(f64, f64) -> [f64; 4] + Copy, w: &Polynomial, order: usize) -> f64 {
    let (mut field, uz) = seen(mid, w);
    let surfaces = Surfaces::fit(&field, &uz, T, order).unwrap();
    let places = (&field.x, &field.y);
    surfaces
        .remove_from(&mut field.deformation, places, T, None)
        .unwrap();
    largest_error(&field, mid)
}

fn largest_error(field: &DeformationField, expected: impl Fn(f64, f64) -> [f64; 4]) -> f64 {
    let mut worst = 0.0_f64;
    for ((row, col), &x) in field.x.indexed_iter().filter(|(_, x)| x.is_finite()) {
        let found = field.deformation.time_steps[0].at_point(row, col);
        for (a, b) in found.iter().zip(expected(x, field.y[[row, col]])) {
            worst = worst.max((a - b).abs());
        }
    }
    worst
}

#[test]
fn a_bent_and_twisted_sheet_gives_the_strain_of_its_middle() {
    // Not stretched, with constant curvature: exact up to the J of the face, a product of
    // two bending strains.
    let small = Polynomial(vec![(1e-6, 2, 0), (-2e-6, 1, 1), (3e-6, 0, 2)]);
    let identity = |_: f64, _: f64| [1.0, 0.0, 0.0, 1.0];
    assert!(error(identity, &small, 2) < 1e-10);
    assert!(error(identity, &small, 4) < 1e-10);

    // A neck: 10% strain which varies over the sheet, with shear. J of the face is not that
    // of the middle, which costs 3% of the correction here.
    let neck = |x: f64, y: f64| {
        let e = 0.1 * (-((y - 2.0) / 2.0).powi(2)).exp() * (1.0 + 0.05 * (x - 104.0));
        [1.0 - 0.4 * e, 0.2 * e, 0.1 * e, 1.0 + e]
    };
    let w = quartic();
    let before = largest_error(&seen(neck, &w).0, neck);
    let after = error(neck, &w, 4);
    println!("neck, largest error of F: {before:.2e} before, {after:.2e} after");
    assert!(before > 2e-3);
    assert!(after < 0.03 * before, "{after}");
    // Too low an order leaves a part.
    assert!(error(neck, &quartic(), 3) > 0.1 * before);
}

#[test]
fn thinning_is_not_taken_for_bending() {
    let neck = |_: f64, y: f64| {
        let e = 0.1 * (-((y - 2.0) / 2.0).powi(2)).exp();
        [1.0 - 0.4 * e, 0.0, 0.0, 1.0 + e]
    };
    let flat = Polynomial(vec![]);
    assert!(error(neck, &flat, 4) < 1e-12);
    // The same with the face taken for the middle.
    let (mut field, uz) = seen(neck, &flat);
    let wrong: Vec<_> = uz.iter().map(|w| w * 2.0).collect();
    let places = (&field.x, &field.y);
    Surfaces::fit(&field, &wrong, T, 4)
        .unwrap()
        .remove_from(&mut field.deformation, places, T, None)
        .unwrap();
    assert!(largest_error(&field, neck) > 1e-3);
}

/// Displacements of the face: stretched, then bent with constant curvature, so that every
/// method differentiates them exactly; and a rigid tilt and shift of W.
fn displacements(curvature: [f64; 3], tilt: [f64; 3]) -> Displacements {
    let [a, b] = [0.98, 1.05];
    let half = 0.5 * T / (a * b);
    let [k11, k22, k12] = curvature;
    let recedes = 0.5 * T * (1.0 - 1.0 / (a * b));
    let place = |x: f64, y: f64| (x - 104.0, y - 2.0);
    let ux = grid(|x, y| {
        let (dx, dy) = place(x, y);
        (a - 1.0) * dx - half * (k11 * dx + k12 * dy)
    });
    let uy = grid(|x, y| {
        let (dx, dy) = place(x, y);
        (b - 1.0) * dy - half * (k12 * dx + k22 * dy)
    });
    let uz = grid(|x, y| {
        let (dx, dy) = place(x, y);
        0.5 * (k11 * dx * dx + k22 * dy * dy) + k12 * dx * dy - recedes
            + tilt[0]
            + tilt[1] * dx
            + tilt[2] * dy
    });
    Displacements {
        x: grid(|x, _| x),
        y: grid(|_, y| y),
        steps: vec![(ux, uy)],
        uz: Some(vec![uz]),
    }
}

/// F at the first load step by every method.
fn every_method(
    data: &Displacements,
    bending: Bending,
    trim: Option<Trim>,
) -> Vec<(&'static str, Gradient2D)> {
    let fit = FitOptions {
        fit: LocalFit::linear(1.5),
        modes: Modes::All,
        trim: trim.clone(),
        bending,
    };
    let gaussian = GradientOptions {
        trim: trim.clone(),
        bending,
        ..Default::default()
    };
    let smoothed = GradientOptions {
        smoothing: Some(Smoothing::centred(1.0)),
        ..gaussian.clone()
    };
    let first = |series: GradientSeries| series.time_steps.into_iter().next().unwrap();
    vec![
        (
            "linear",
            first(fitted_fields(data, T, &fit).unwrap().0.deformation),
        ),
        (
            "quadratic",
            first(
                fitted_fields_at_edges(data, T, 1.5, Modes::All, trim, bending)
                    .unwrap()
                    .0
                    .deformation,
            ),
        ),
        (
            "differences",
            first(specimen_fields(data, T, &gaussian).unwrap().deformation),
        ),
        (
            "gaussian",
            first(specimen_fields(data, T, &smoothed).unwrap().deformation),
        ),
    ]
}

fn finite_differences(a: &Gradient2D, b: &Gradient2D) -> f64 {
    let pairs = a.components().into_iter().zip(b.components());
    pairs
        .flat_map(|(a, b)| a.iter().zip(b))
        .inspect(|(a, b)| assert_eq!(a.is_nan(), b.is_nan()))
        .filter(|(a, _)| a.is_finite())
        .fold(0.0, |m, (a, b)| m.max((a - b).abs()))
}

#[test]
fn every_method_removes_bending_by_default_and_a_rigid_tilt_is_none() {
    let curvature = [4e-4, -3e-4, 2e-4];
    let tilt = [0.4, 0.01, -0.02];
    let bent = displacements(curvature, tilt);
    let flat = displacements([0.0; 3], [0.0; 3]);
    let tilted = displacements([0.0; 3], tilt);
    let expected = every_method(&flat, Bending::Keep, None);
    for (i, (name, f)) in every_method(&bent, Bending::default(), None)
        .into_iter()
        .enumerate()
    {
        // Gaussian averages are biased at edges, for bending strain too.
        if name != "gaussian" {
            let error = finite_differences(&f, &expected[i].1);
            assert!(error < 2e-7, "{name}: {error}");
        }
    }
    for (i, (name, f)) in every_method(&tilted, Bending::default(), None)
        .into_iter()
        .enumerate()
    {
        let error = finite_differences(&f, &expected[i].1);
        assert!(error < 1e-12, "{name}, tilted: {error}");
    }
    let found = specimen_fields(&bent, T, &GradientOptions::default())
        .unwrap()
        .bending
        .unwrap();
    let half = 0.5 * T / (0.98 * 1.05);
    assert!((found.bending - half * 4e-4).abs() < 1e-6, "{found:?}");
    assert!((found.twist - half * 2e-4).abs() < 1e-6, "{found:?}");
    assert!(found.residual < 1e-10, "{found:?}");
}

#[test]
fn without_w_or_with_keep_nothing_changes() {
    let bent = displacements([4e-4, -3e-4, 2e-4], [0.0; 3]);
    let plain = Displacements {
        uz: None,
        ..bent.clone()
    };
    let trim = Trim {
        rows: 2..33,
        cols: 1..30,
    };
    let bits = |f: &Gradient2D| -> Vec<u64> {
        let all = f.components().into_iter().flatten();
        all.map(|v| v.to_bits()).collect()
    };
    for trim in [None, Some(trim)] {
        let all = [
            every_method(&plain, Bending::default(), trim.clone()),
            every_method(&bent, Bending::Keep, trim.clone()),
        ];
        let expected = every_method(&plain, Bending::Keep, trim);
        for found in &all {
            for ((name, a), (_, b)) in found.iter().zip(&expected) {
                assert!(bits(a) == bits(b), "{name}");
            }
        }
    }
    let options = GradientOptions::default();
    let fields = specimen_fields(&plain, T, &options).unwrap();
    assert!(fields.bending.is_none());
}

#[test]
fn a_trim_keeps_the_values_of_the_whole_grid() {
    let bent = displacements([4e-4, -3e-4, 2e-4], [0.0; 3]);
    let trim = Trim {
        rows: 3..35,
        cols: 4..36,
    };
    let whole = every_method(&bent, Bending::default(), None);
    let part = every_method(&bent, Bending::default(), Some(trim));
    for ((name, whole), (_, part)) in whole.iter().zip(&part) {
        assert_eq!(part.c11.dim(), (32, 32));
        for ((row, col), value) in part.c22.indexed_iter() {
            let expected = whole.c22[[row + 3, col + 4]];
            assert_eq!(value.to_bits(), expected.to_bits(), "{name}");
        }
    }
}

#[test]
fn surfaces_between_images_are_linear_in_time() {
    let w = quartic();
    let (one, first) = seen(|_, _| [1.0, 0.0, 0.0, 1.0], &w);
    let mut field = one.clone();
    field.deformation.time_steps = vec![one.deformation.time_steps[0].clone(); 2];
    let uz = vec![first[0].clone(), &first[0] * 3.0];
    let surfaces = Surfaces::fit(&field, &uz, T, 4).unwrap();
    let between = surfaces.at_times(&[10.0, 20.0], &[10.0, 15.0]).unwrap();
    let [a, b, c] = [
        surfaces.curvature(0, 103.0, 1.0),
        surfaces.curvature(1, 103.0, 1.0),
        between.curvature(1, 103.0, 1.0),
    ];
    for i in 0..3 {
        assert!((c[i] - 0.5 * (a[i] + b[i])).abs() < 1e-12);
        assert_eq!(a[i], between.curvature(0, 103.0, 1.0)[i]);
        // The bending strain in J counts as thinning, and this sheet is small.
        let expected = w.at(103.0, 1.0)[3 + i];
        assert!((a[i] / expected - 1.0).abs() < 0.15, "{} {expected}", a[i]);
    }
    assert!(surfaces.at_times(&[10.0, 20.0], &[21.0]).is_err());
    assert!(surfaces.at_times(&[20.0, 10.0], &[15.0]).is_err());
}

#[test]
fn bad_input_is_an_error() {
    let good = displacements([4e-4, 0.0, 0.0], [0.0; 3]);
    let run = |data: &Displacements, order: usize| {
        let options = GradientOptions {
            bending: Bending::Remove { order },
            ..Default::default()
        };
        specimen_fields(data, T, &options).err()
    };
    assert!(run(&good, 4).is_none());
    for order in [0, 1, 11] {
        assert!(matches!(
            run(&good, order),
            Some(DisplacementError::Options(_))
        ));
    }
    let mut missing = good.clone();
    missing.uz.as_mut().unwrap()[0][[5, 20]] = f64::NAN;
    assert_eq!(
        run(&missing, 4),
        Some(DisplacementError::Unmeasured {
            step: 0,
            row: 5,
            col: 20
        })
    );
    let mut short = good.clone();
    short.uz = Some(Vec::new());
    assert!(matches!(run(&short, 4), Some(DisplacementError::Shape(_))));

    // Three columns do not determine a cubic, and eight points no quartic.
    let narrow = |rows: usize, cols: usize| {
        let mut data = good.clone();
        for ((row, col), x) in data.x.indexed_iter_mut() {
            if row >= rows || !(20..20 + cols).contains(&col) {
                *x = f64::NAN;
            }
        }
        data
    };
    assert!(run(&narrow(30, 3), 2).is_none());
    for data in [narrow(30, 3), narrow(4, 2)] {
        assert!(matches!(run(&data, 4), Some(DisplacementError::Options(_))));
    }
}
