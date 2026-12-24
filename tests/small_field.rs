//! The specimen which the other tests use has what they need: see `common::Specimen`.

mod common;

use common::{Specimen, specimen};
use vfm_rust::fast::{
    Elasticity, FastVonMises, LinearHardeningParams, PackedStrain, StressHistory,
};
use vfm_rust::reference::kinematics::Polar;

const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: 200_000.0,
    poisson_ratio: 0.3,
};

/// Smallest and largest.
fn range(values: impl Iterator<Item = f64>) -> (f64, f64) {
    values.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| {
        (a.min(v), b.max(v))
    })
}

#[test]
fn some_points_are_outside_and_the_last_block_is_partly_filled() {
    let field = specimen();
    assert_eq!((field.strain.shape, field.ntime()), ((24, 14), 10));
    let points = field.points();
    let on_grid = 24 * 13;
    assert!((on_grid - 40..on_grid - 15).contains(&points.len()));
    assert!(points.iter().all(|&(_, x)| x < 13));
    assert!(!points.len().is_multiple_of(32));
    // Rows with a notch at the left, at the right, and with none.
    let width = |row: usize| points.iter().filter(|p| p.0 == row).count();
    assert_eq!((width(0), width(23)), (13, 13));
    assert!(field.strain.time_steps[9].is_nan_at(9, 0));
    assert!(field.strain.time_steps[9].is_nan_at(14, 12));
    // Every step has the same points, and the coordinates say which.
    for (y, x) in field.strain.iter_points() {
        let outside = !points.contains(&(y, x));
        assert_eq!(field.coords.x[[y, x]].is_nan(), outside);
        for (e, f) in (field.strain.time_steps.iter()).zip(&field.deformation.time_steps) {
            assert_eq!(e.is_nan_at(y, x), outside);
            assert!(f.at_point(y, x).iter().all(|v| v.is_nan() == outside));
        }
    }
    // y falls along the rows, and the pitch differs between the axes.
    let (a, b) = (field.coords.at_point(0, 0), field.coords.at_point(1, 1));
    assert!((b.0 - a.0 - 0.9).abs() < 1e-12 && (b.1 - a.1 + 1.1).abs() < 1e-12);
    assert!((field.coords.calc_roi_height() - 26.4).abs() < 1e-9);
}

#[test]
fn strain_is_concentrated_with_shear_and_changing_rotation() {
    let field = specimen();
    let points = field.points();
    let last = &field.strain.time_steps[9];
    let at = |i: usize| {
        let points = points.iter();
        range(points.map(|&(y, x)| {
            let (a, b, c) = last.at_point(y, x);
            [a, b, c][i]
        }))
    };
    let (e11, e22, e12) = (at(0), at(1), at(2));
    println!("ln V 11 {e11:?}, 22 {e22:?}, 12 {e12:?}");
    assert!(e22.0 < 5.0e-4 && e22.1 > 0.05);
    assert!(e11.0 < -0.02);
    assert!(e12.0 < -0.01 && e12.1 > 0.01);

    let angle = |t: usize, (y, x): (usize, usize)| {
        let f = field.deformation.time_steps[t].at_point(y, x);
        let r = Polar::new(f).unwrap().rotation();
        r[(1, 0)].atan2(r[(0, 0)]).to_degrees()
    };
    let turned = range(points.iter().map(|&p| angle(9, p)));
    println!("rotation at the end {turned:?} degrees");
    assert!(turned.0 < -4.0 && turned.1 > 7.0);
    let changes = range(points.iter().map(|&p| angle(9, p) - angle(8, p)));
    assert!(changes.0 < -0.5 && changes.1 > 1.0);
    // So the formulations receive different strain, far beyond rounding.
    let (small, large) = (field.increments(false), field.increments(true));
    let shear = points.iter().map(|&(y, x)| {
        let step = |s: &vfm_rust::TimeSeries| s.time_steps[9].at_point(y, x).2;
        (step(&small) - step(&large)).abs()
    });
    assert!(range(shear).1 > 1e-3);
}

/// For the parameters which the tests use.
#[test]
fn there_are_elastic_plastic_and_unloading_points() {
    for (refine, large) in [(1, false), (1, true), (2, true)] {
        let field = Specimen::new(refine, 10);
        let packed = PackedStrain::from_increments(&field.increments(large)).unwrap();
        assert_eq!(packed.len(), field.points().len());
        for (y0, h) in [
            (120.0, 500.0),
            (180.0, 1500.0),
            (210.0, 1600.0),
            (350.0, 4000.0),
        ] {
            let model = FastVonMises::new(ELASTICITY, LinearHardeningParams { y0, h }).unwrap();
            let mut stress = StressHistory::for_strain(&packed);
            model.stress_into(&packed, &mut stress).unwrap();
            let plastic = model.plastic_strain(&packed);
            let count = plastic.iter().filter(|p| **p > 0.0).count() as f64;
            let fraction = count / plastic.len() as f64;
            let steps = model.count_unloading(&packed);
            println!("{refine} {large} ({y0}, {h}): {fraction:.2} yield, {steps:?}");
            assert!((0.3..0.95).contains(&fraction));
            assert!(steps.unloading > packed.len() / 50);
            // Only the soft material yields in the first load step, all do by the third.
            let mises = |i: usize, t: usize| {
                let (a, b, c) = stress.at(i, t);
                (a * a - a * b + b * b + 3.0 * c * c).sqrt()
            };
            let largest = |t: usize| range((0..packed.len()).map(|i| mises(i, t))).1;
            assert!((largest(0) > y0) == (y0 < 150.0) && largest(2) > y0);
        }
    }
}
