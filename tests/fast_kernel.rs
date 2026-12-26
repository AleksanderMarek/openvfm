//! The fast kernel against the scalar reference. `tests/public.rs` repeats the comparison
//! on every point of the public dataset.

mod common;

use std::sync::OnceLock;

use common::{Specimen, specimen};
use openvfm::constitutive::vm_plasticity::VMPlasticity;
use openvfm::fast::{
    Backend, Elasticity, FastError, FastVonMises, LinearHardeningParams, LmOptions, PackedStrain,
    Problem, StressHistory,
};
use openvfm::{Coords, Force, Tensor2D, TimeSeries, VirtualField};

const E: f64 = 200_000.0;
const NU: f64 = 0.3;
const STARTS: [(f64, f64); 3] = [(210.0, 1600.0), (120.0, 500.0), (350.0, 4000.0)];

struct Data {
    increments: TimeSeries,
    coords: Coords,
    force: Force,
    field: VirtualField,
}

fn data() -> &'static Data {
    static DATA: OnceLock<Data> = OnceLock::new();
    DATA.get_or_init(|| data_on(specimen()))
}

fn data_on(specimen: &Specimen) -> Data {
    let coords = &specimen.coords;
    Data {
        increments: specimen.increments(false),
        field: specimen.uniform_field(),
        coords: Coords::from_arrays(coords.x.clone(), coords.y.clone(), coords.area.clone()),
        force: specimen.imperfect_force(Elasticity::new(E, NU), params(210.0, 1600.0), false),
    }
}

fn params(y0: f64, h: f64) -> LinearHardeningParams {
    LinearHardeningParams { y0, h }
}

fn model(y0: f64, h: f64) -> FastVonMises {
    FastVonMises::new(Elasticity::new(E, NU), params(y0, h)).unwrap()
}

fn problem_with(fields: &[VirtualField], force: &Force) -> Result<Problem, FastError> {
    let d = data();
    let elasticity = Elasticity::new(E, NU);
    Problem::new(elasticity, &d.increments, fields, &d.coords.area, force)
}

fn problem() -> Problem {
    let d = data();
    problem_with(std::slice::from_ref(&d.field), &d.force).unwrap()
}

#[test]
fn stress_matches_scalar_reference() {
    let d = data();
    let strain = PackedStrain::from_increments(&d.increments).unwrap();
    let mut history = StressHistory::for_strain(&strain);
    for (y0, h) in [
        (211.44, 1244.0),
        (120.0, 500.0),
        (350.0, 4000.0),
        (200.0, 0.0),
    ] {
        let reference = VMPlasticity::with_linear_hardening(E, NU, y0, h);
        let (expected, peeq) = reference.calc_stress_from_increments(&d.increments);
        // Both regimes must be present for the comparison to mean anything.
        let yielded = peeq.iter().filter(|&&p| p > 0.0).count();
        assert!(yielded > strain.len() / 3, "only {yielded} points yielded");

        for backend in [Backend::Avx512, Backend::Avx2, Backend::Portable] {
            if !backend.is_available() {
                continue;
            }
            model(y0, h)
                .with_backend(backend)
                .stress_into(&strain, &mut history)
                .unwrap();
            let actual = history.to_time_series(&strain);
            // Largest error in steps where q < Y0 (elastic so far), and in the rest.
            let mut max_err = [0.0_f64; 2];
            let mut count = [0_usize; 2];
            for (a, e) in actual.time_steps.iter().zip(&expected.time_steps) {
                for (y, x) in expected.iter_points() {
                    if d.increments.time_steps[0].is_nan_at(y, x) {
                        continue;
                    }
                    let (a11, a22, a12) = a.at_point(y, x);
                    let (e11, e22, e12) = e.at_point(y, x);
                    let q2 = e11 * e11 + e22 * e22 - e11 * e22 + 3.0 * e12 * e12;
                    let regime = usize::from(q2.sqrt() >= y0 * (1.0 - 1e-6));
                    count[regime] += 1;
                    for err in [a11 - e11, a22 - e22, a12 - e12] {
                        assert!(err.is_finite());
                        max_err[regime] = max_err[regime].max(err.abs());
                    }
                }
            }
            println!(
                "Y0={y0} H={h} {backend:?}: max |error| below Y0 {:.2e} MPa ({} states), \
                 at or above {:.2e} MPa ({} states)",
                max_err[0], count[0], max_err[1], count[1]
            );
            let states = strain.len() * strain.ntime();
            assert!(count.iter().all(|&count| count > states / 4));
            assert!(max_err[0] < 1e-3 && max_err[1] < 1e-3);
        }
    }
}

/// A partly filled last block (70 points), and strain steps far larger than those of a
/// test, which are the hard case for the Newton solve.
#[test]
fn small_grids_and_large_steps_match_reference() {
    // Across the band, between the notches.
    let crop = ndarray::s![20..27, 8..18];
    let all = Specimen::new(2, 10).increments(false);
    for scale in [1.0, 30.0] {
        let steps = all.time_steps.iter().map(|s| {
            let cut = |a: &ndarray::Array2<f64>| a.slice(crop).mapv(|v| v * scale);
            Tensor2D::from_components(cut(&s.c11), cut(&s.c22), cut(&s.c12))
        });
        let increments = TimeSeries {
            time_steps: steps.collect(),
            shape: (7, 10),
        };
        let strain = PackedStrain::from_increments(&increments).unwrap();
        assert_eq!(strain.len(), 70);
        let (expected, _) = VMPlasticity::with_linear_hardening(E, NU, 211.0, 1244.0)
            .calc_stress_from_increments(&increments);
        let mut history = StressHistory::for_strain(&strain);
        for backend in [Backend::Avx512, Backend::Avx2, Backend::Portable] {
            model(211.0, 1244.0)
                .with_backend(backend)
                .stress_into(&strain, &mut history)
                .unwrap();
            let actual = history.to_time_series(&strain);
            let mut max_err = 0.0_f64;
            for (a, e) in actual.time_steps.iter().zip(&expected.time_steps) {
                for (a, e) in [(&a.c11, &e.c11), (&a.c22, &e.c22), (&a.c12, &e.c12)] {
                    for (a, e) in a.iter().zip(e) {
                        assert!(a.is_finite());
                        max_err = max_err.max((a - e).abs());
                    }
                }
            }
            println!("strain x{scale} {backend:?}: max |error| {max_err:.2e} MPa");
            assert!(max_err < 1e-3);
        }
    }
}

#[test]
fn work_matches_stress_history() {
    // Fields with all components, varying in space: more general than the uniform one.
    let d = data();
    let mut general = d.field.clone();
    for step in &mut general.strain.time_steps {
        step.c11 = d
            .coords
            .x
            .mapv(|x| if x.is_nan() { 0.0 } else { (0.3 * x).sin() });
        step.c12 = d
            .coords
            .y
            .mapv(|y| if y.is_nan() { 0.0 } else { (0.2 * y).cos() });
    }
    let fields = [d.field.clone(), general];
    let problem = problem_with(&fields, &d.force).unwrap();

    let reference = VMPlasticity::with_linear_hardening(E, NU, 211.0, 1244.0);
    let (stress, _) = reference.calc_stress_from_increments(&d.increments);
    for backend in [Backend::Avx512, Backend::Avx2, Backend::Portable] {
        let work = model(211.0, 1244.0)
            .with_backend(backend)
            .internal_work(problem.strain(), problem.fields())
            .unwrap();
        for (t, s) in stress.time_steps.iter().enumerate() {
            for (k, field) in fields.iter().enumerate() {
                let v = &field.strain.time_steps[t];
                let density = &s.c11 * &v.c11 + &s.c22 * &v.c22 + 2.0 * &s.c12 * &v.c12;
                let expected = (density * &d.coords.area).sum();
                let scale = (&s.c22 * &s.c22 * &d.coords.area).sum().sqrt();
                let error = (work[t * fields.len() + k] - expected).abs();
                assert!(error < 1e-5 * scale, "{backend:?} t={t} k={k}: {error}");
            }
        }
    }
}

#[test]
fn time_varying_virtual_strain_scales_each_step() {
    let d = data();
    let mut varying = d.field.clone();
    for (t, step) in varying.strain.time_steps.iter_mut().enumerate() {
        step.c22 *= 1.0 + t as f64;
    }
    let varying = problem_with(&[varying], &d.force).unwrap();
    let constant = problem();
    assert!(varying.fields().varies_in_time() && !constant.fields().varies_in_time());
    let work = |p: &Problem| {
        model(211.0, 1244.0)
            .internal_work(p.strain(), p.fields())
            .unwrap()
    };
    for (t, (v, c)) in work(&varying).iter().zip(work(&constant)).enumerate() {
        assert!((v / (c * (1.0 + t as f64)) - 1.0).abs() < 1e-7);
    }
}

#[test]
fn jacobian_matches_finite_differences() {
    let problem = problem();
    let work = |y0, h| {
        model(y0, h)
            .internal_work(problem.strain(), problem.fields())
            .unwrap()
    };
    for (y0, h) in STARTS {
        let jacobian = problem.evaluate(params(y0, h)).unwrap().jacobian;
        // So small that no point starts to yield in between, which one would notice in a
        // field of a few hundred.
        let (dy, dh) = (1e-6 * y0, 1e-6 * h);
        let pairs = [
            (work(y0 + dy, h), work(y0 - dy, h), dy),
            (work(y0, h + dh), work(y0, h - dh), dh),
        ];
        for (j, (plus, minus, step)) in pairs.iter().enumerate() {
            let scale = jacobian.iter().map(|r| r[j].abs()).fold(0.0, f64::max);
            let mut worst = 0.0_f64;
            for (t, row) in jacobian.iter().enumerate() {
                let fd = (plus[t] - minus[t]) / (2.0 * step);
                worst = worst.max((row[j] - fd).abs() / scale);
            }
            println!("({y0}, {h}) parameter {j}: max error / max |J| = {worst:.2e}");
            assert!(worst < 1e-4);
        }
    }
}

#[test]
fn recovers_parameters_from_synthetic_force() {
    // Forces come from the scalar reference, not from the code under test.
    let d = data();
    let (true_y0, true_h) = (187.0, 2345.0);
    let (stress, _) = VMPlasticity::with_linear_hardening(E, NU, true_y0, true_h)
        .calc_stress_from_increments(&d.increments);
    let inv_height = 1.0 / d.coords.calc_roi_height();
    let force = stress
        .time_steps
        .iter()
        .map(|s| (&s.c22 * &d.coords.area).sum() * inv_height)
        .collect();
    let force = Force::from_vec(force);
    let problem = problem_with(std::slice::from_ref(&d.field), &force).unwrap();
    for (y0, h) in STARTS {
        let fit = problem
            .identify(params(y0, h), &LmOptions::default())
            .unwrap();
        println!("from ({y0}, {h}): {fit:?}");
        assert!(fit.converged);
        assert!((fit.params.y0 / true_y0 - 1.0).abs() < 1e-4);
        assert!((fit.params.h / true_h - 1.0).abs() < 1e-4);
    }
}

#[test]
fn result_does_not_depend_on_thread_count() {
    // Several tasks of 512 points for every thread.
    let d = data_on(&Specimen::new(3, 10));
    let points = PackedStrain::from_increments(&d.increments).unwrap().len();
    assert!(points > 4 * 512);
    let problem = Problem::new(
        Elasticity::new(E, NU),
        &d.increments,
        std::slice::from_ref(&d.field),
        &d.coords.area,
        &d.force,
    )
    .unwrap();
    let run = |threads| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| problem.evaluate(params(210.0, 1600.0)).unwrap().residuals)
    };
    assert_eq!(run(1), run(4));
}

#[test]
fn rejects_bad_input() {
    let d = data();
    let elasticity = Elasticity::new(E, NU);
    for (y0, h) in [(0.0, 100.0), (f64::NAN, 100.0), (200.0, -1.0)] {
        let error = FastVonMises::new(elasticity, params(y0, h)).unwrap_err();
        assert_eq!(error, FastError::InvalidParameters);
    }
    let mut infinite = d.field.clone();
    infinite.strain.time_steps[7].c22.fill(f64::INFINITY);
    let error = problem_with(&[infinite], &d.force).err();
    assert!(matches!(error, Some(FastError::NonFinite(_))));
    let short = Force::from_vec(vec![1.0; 3]);
    let error = problem_with(std::slice::from_ref(&d.field), &short).err();
    assert!(matches!(error, Some(FastError::Shape(_))));
}
