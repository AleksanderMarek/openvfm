//! Large deformation: identification from the deformation gradient. The numbers of
//! `full_data` are checked in `tests/published`.

mod common;

use std::sync::OnceLock;

use common::{TempFolder, specimen};
use vfm_rust::constitutive::ConstitutiveModel;
use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::fast::{
    Backend, Elasticity, FastError, FastVonMises, LinearHardeningParams, LmOptions, PackedStrain,
    Problem, StressHistory,
};
use vfm_rust::io::datasets::{Dataset, Formulation, Measurements};
use vfm_rust::reference::cost_func::compute_residuals;
use vfm_rust::reference::kinematics::{
    KinematicsError, apply_elastic_volume_change, log_strain, material_virtual_field,
};
use vfm_rust::reference::optimization::LevenbergMarquardtOptimizer;
use vfm_rust::{
    Force, Gradient2D, GradientSeries, StrainInput, TimeSeries, VirtualField, VirtualGradient,
};

const E: f64 = 205_000.0;
const NU: f64 = 0.3;
const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: E,
    poisson_ratio: NU,
};
const TRUTH: LinearHardeningParams = LinearHardeningParams {
    y0: 210.0,
    h: 1600.0,
};
const STARTS: [(f64, f64); 4] = [
    (210.0, 1600.0),
    (120.0, 500.0),
    (350.0, 4000.0),
    (150.0, 3000.0),
];
const BACKENDS: [Backend; 3] = [Backend::Avx512, Backend::Avx2, Backend::Portable];

struct Data {
    measured: Measurements,
    deformation: GradientSeries,
    /// Prepared for the scalar reference.
    increments: TimeSeries,
}

fn data() -> &'static Data {
    static DATA: OnceLock<Data> = OnceLock::new();
    DATA.get_or_init(|| {
        let specimen = specimen();
        Data {
            measured: specimen.measurements(specimen.imperfect_force(ELASTICITY, TRUTH, true)),
            deformation: specimen.deformation.clone(),
            increments: specimen.increments(true),
        }
    })
}

fn problem_with(fields: &[VirtualGradient], force: &Force) -> Problem {
    let d = data();
    let area = &d.measured.coords.area;
    Problem::large_deformation(ELASTICITY, &d.deformation, fields, area, force).unwrap()
}

fn uniform_problem() -> Problem {
    let d = data();
    problem_with(&[d.measured.uniform_gradient()], &d.measured.force)
}

fn params(y0: f64, h: f64) -> LinearHardeningParams {
    LinearHardeningParams { y0, h }
}

/// A non-symmetric gradient which varies in space and time.
fn general_field() -> VirtualGradient {
    let coords = &data().measured.coords;
    let ntime = data().deformation.ntime();
    let wave = |grid: &ndarray::Array2<f64>, k: f64, phase: f64| {
        grid.mapv(|v| {
            if v.is_nan() {
                f64::NAN
            } else {
                0.1 * (k * v + phase).sin()
            }
        })
    };
    let time_steps = (0..ntime)
        .map(|t| {
            let phase = 0.1 * t as f64;
            Gradient2D {
                c11: wave(&coords.x, 0.3, phase),
                c12: wave(&coords.y, 0.5, 1.0 + phase),
                c21: wave(&coords.x, 0.7, 2.0 - phase),
                c22: wave(&coords.y, 0.2, 3.0 - phase),
            }
        })
        .collect();
    VirtualGradient {
        gradient: GradientSeries {
            time_steps,
            shape: data().deformation.shape,
        },
        displacement: (0..ntime).map(|t| 1.0 + 0.01 * t as f64).collect(),
    }
}

/// Internal work from the scalar reference, all steps of the first field first.
fn reference_work(p: LinearHardeningParams, fields: &[VirtualGradient], volume: bool) -> Vec<f64> {
    let d = data();
    let model = VMPlasticity::with_linear_hardening(E, NU, p.y0, p.h);
    let (mut stress, _) = model.calc_stress_from_increments(&d.increments);
    if volume {
        apply_elastic_volume_change(&mut stress, E, NU);
    }
    let mapped: Vec<VirtualField> = fields
        .iter()
        .map(|f| {
            let mut mapped = material_virtual_field(&d.deformation, f).unwrap();
            mapped.displacement.fill(0.0);
            mapped
        })
        .collect();
    compute_residuals(&stress, &mapped, &d.measured.coords.area, &d.measured.force)
}

#[test]
fn hencky_strain_is_the_logarithm_of_the_stretch() {
    // By the inverse: exp(2 ln U) = F^T F and exp(2 ln V) = F F^T.
    let exp_of_twice = |(a, b, c): (f64, f64, f64)| {
        let m = 2.0 * Matrix::new(a, c, c, b);
        let (mut sum, mut term) = (Matrix::identity(), Matrix::identity());
        for n in 1..20 {
            term = term * m / n as f64;
            sum += term;
        }
        sum
    };
    let d = data();
    let log_u = log_strain(&d.deformation).unwrap();
    let steps = log_u.time_steps.iter().zip(&d.measured.strain.time_steps);
    let (mut worst, mut turned) = (0.0_f64, 0.0_f64);
    for ((u, v), f) in steps.zip(&d.deformation.time_steps) {
        for (y, x) in log_u.iter_points().filter(|&(y, x)| !v.is_nan_at(y, x)) {
            let [f11, f12, f21, f22] = f.at_point(y, x);
            let f = Matrix::new(f11, f12, f21, f22);
            for (strain, square) in [
                (u.at_point(y, x), f.transpose() * f),
                (v.at_point(y, x), f * f.transpose()),
            ] {
                worst = worst.max((exp_of_twice(strain) - square).abs().max());
            }
            turned = turned.max((u.at_point(y, x).2 - v.at_point(y, x).2).abs());
        }
    }
    println!("max difference: {worst:.1e}; between ln U and ln V {turned:.1e}");
    assert!(worst < 1e-12 && turned > 1e-3);
}

#[test]
fn scalar_path_identifies_the_same_parameters() {
    let d = data();
    let fields = [material_virtual_field(&d.deformation, &d.measured.uniform_gradient()).unwrap()];
    let mut model = VMPlasticity::with_linear_hardening(E, NU, 120.0, 500.0);
    let optimizer = LevenbergMarquardtOptimizer {
        volume_change: true,
        ..Default::default()
    };
    let scalar = optimizer
        .optimize(
            &mut model,
            &StrainInput::StrainIncr(d.increments.clone()),
            &fields,
            &d.measured.coords,
            &d.measured.force,
        )
        .unwrap();
    let fast = uniform_problem()
        .identify(params(120.0, 500.0), &LmOptions::default())
        .unwrap();
    println!(
        "scalar {:?} {}, fast {fast:?}",
        scalar.parameters, scalar.cost
    );
    assert!(scalar.converged && fast.converged);
    assert!((scalar.parameters[0] - fast.params.y0).abs() < 1e-3);
    assert!((scalar.parameters[1] - fast.params.h).abs() < 1e-2);
    assert!((scalar.cost - fast.ssr).abs() < 0.01);
}

#[test]
fn work_and_stress_match_the_scalar_reference() {
    let d = data();
    let fields = [d.measured.uniform_gradient(), general_field()];
    let problem = problem_with(&fields, &d.measured.force);
    let p = params(190.0, 1300.0);
    let ntime = d.deformation.ntime();
    for volume in [true, false] {
        let expected = reference_work(p, &fields, volume);
        for backend in BACKENDS.into_iter().filter(|b| b.is_available()) {
            let model = FastVonMises::new(ELASTICITY, p)
                .unwrap()
                .with_backend(backend)
                .with_volume_change(volume);
            let work = model
                .internal_work(problem.strain(), problem.fields())
                .unwrap();
            let (with_jacobian, _) = model
                .internal_work_and_jacobian(problem.strain(), problem.fields())
                .unwrap();
            for k in 0..fields.len() {
                let expected = &expected[k * ntime..][..ntime];
                let scale = expected.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
                let mut worst = 0.0_f64;
                for (t, e) in expected.iter().enumerate() {
                    let i = t * fields.len() + k;
                    worst = worst.max((work[i] - e).abs() / scale);
                    assert!((with_jacobian[i] - work[i]).abs() < 1e-12 * scale);
                }
                println!("J {volume} {backend:?} field {k}: max relative error {worst:.1e}");
                assert!(worst < 1e-7);
            }
        }
    }
}

#[test]
fn small_strain_accepts_a_time_varying_non_symmetric_gradient() {
    let d = data();
    let (area, force) = (&d.measured.coords.area, &d.measured.force);
    let strain = &d.measured.strain;
    let field = general_field();
    let steps = field.gradient.time_steps.iter();
    let symmetric = VirtualField {
        strain: TimeSeries {
            time_steps: steps
                .map(|g| {
                    let shear = 0.5 * (&g.c12 + &g.c21);
                    vfm_rust::Tensor2D::from_components(g.c11.clone(), g.c22.clone(), shear)
                })
                .collect(),
            shape: strain.shape,
        },
        displacement: field.displacement.clone(),
    };
    let from_gradient = Problem::small_strain(ELASTICITY, strain, &[field], area, force).unwrap();
    let increments = strain.compute_increments();
    let from_strain = Problem::new(ELASTICITY, &increments, &[symmetric], area, force).unwrap();
    let (a, b) = (
        from_gradient.evaluate(TRUTH).unwrap().residuals,
        from_strain.evaluate(TRUTH).unwrap().residuals,
    );
    let scale = b.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    assert!(a.iter().zip(&b).all(|(a, b)| (a - b).abs() < 1e-7 * scale));
}

#[test]
fn replacing_fields_equals_a_new_problem() {
    let d = data();
    let force = &d.measured.force;
    let uniform = || d.measured.uniform_gradient();
    let evaluate = |p: &Problem| p.evaluate(TRUTH).unwrap().residuals;
    let mut problem = uniform_problem();
    let first = evaluate(&problem);
    problem
        .set_virtual_fields(&[general_field(), uniform()])
        .unwrap();
    let both = evaluate(&problem_with(&[general_field(), uniform()], force));
    assert_eq!(evaluate(&problem), both);

    // Bad input: a wrong shape changes nothing, NaN leaves an unusable problem.
    let mut short = general_field();
    short.gradient.time_steps.truncate(3);
    assert!(matches!(
        problem.set_virtual_fields(&[short]),
        Err(FastError::Shape(_))
    ));
    assert_eq!(evaluate(&problem), both);
    let mut nan = general_field();
    nan.gradient.time_steps[4].c21.fill(f64::NAN);
    assert!(matches!(
        problem.set_virtual_fields(&[nan]),
        Err(FastError::NonFinite(_))
    ));
    assert!(problem.evaluate(TRUTH).is_err());
    problem.set_virtual_fields(&[uniform()]).unwrap();
    assert_eq!(evaluate(&problem), first);
}

#[test]
fn jacobian_matches_central_differences() {
    let d = data();
    let fields = [d.measured.uniform_gradient(), general_field()];
    let problem = problem_with(&fields, &d.measured.force);
    let without = problem_with(&fields, &d.measured.force).with_volume_change(false);
    for (y0, h) in STARTS {
        let work = |p: &Problem, y0, h| p.evaluate(params(y0, h)).unwrap().residuals;
        let (dy, dh) = (1e-4 * y0, 1e-4 * h);
        let difference = |p: &Problem| {
            [
                (work(p, y0 + dy, h), work(p, y0 - dy, h), dy),
                (work(p, y0, h + dh), work(p, y0, h - dh), dh),
            ]
            .map(|(plus, minus, step)| -> Vec<f64> {
                let pairs = plus.iter().zip(&minus);
                pairs.map(|(a, b)| (a - b) / (2.0 * step)).collect()
            })
        };
        let jacobian = problem.evaluate(params(y0, h)).unwrap().jacobian;
        let jacobian_without = without.evaluate(params(y0, h)).unwrap().jacobian;
        let (fd, fd_without) = (difference(&problem), difference(&without));
        for j in 0..2 {
            for k in 0..fields.len() {
                let of_field = |t: usize| t * fields.len() + k;
                let steps = 0..d.deformation.ntime();
                let max = |f: &dyn Fn(usize) -> f64| {
                    steps
                        .clone()
                        .map(|t| f(of_field(t)).abs())
                        .fold(0.0, f64::max)
                };
                let error = max(&|i| jacobian[i][j] - fd[j][i]) / max(&|i| jacobian[i][j]);
                // The contribution of J alone, which is small.
                let volume = |i: usize| jacobian[i][j] - jacobian_without[i][j];
                let volume_error =
                    max(&|i| volume(i) - (fd[j][i] - fd_without[j][i])) / max(&volume);
                println!(
                    "({y0}, {h}) parameter {j} field {k}: error {error:.1e}, \
                     in the J part {volume_error:.1e}"
                );
                assert!(error < 1e-3 && volume_error < 2e-2);
            }
        }
    }
}

#[test]
fn recovers_synthetic_parameters() {
    // Forces come from the scalar reference with the uniform field.
    let truth = params(187.0, 2345.0);
    let field = [data().measured.uniform_gradient()];
    let force = Force::from_vec(reference_work(truth, &field, true));
    let problem = problem_with(&field, &force);
    for (y0, h) in STARTS {
        let fit = problem
            .identify(params(y0, h), &LmOptions::default())
            .unwrap();
        println!("from ({y0}, {h}): {fit:?}");
        assert!(fit.converged);
        assert!((fit.params.y0 / truth.y0 - 1.0).abs() < 1e-5);
        assert!((fit.params.h / truth.h - 1.0).abs() < 1e-5);
    }
}

type Matrix = nalgebra::Matrix2<f64>;

fn rotation(degrees: f64) -> Matrix {
    let (s, c) = degrees.to_radians().sin_cos();
    Matrix::new(c, -s, s, c)
}

/// A single point with the given history.
fn history(steps: impl IntoIterator<Item = Matrix>) -> GradientSeries {
    let time_steps = steps
        .into_iter()
        .map(|m| Gradient2D::uniform(1, 1, [m[(0, 0)], m[(0, 1)], m[(1, 0)], m[(1, 1)]]))
        .collect();
    GradientSeries {
        time_steps,
        shape: (1, 1),
    }
}

/// Material-frame stress history, and internal work, of a single point.
fn respond(f: &[Matrix], g: &[Matrix]) -> (Vec<(f64, f64, f64)>, Vec<f64>) {
    let field = VirtualGradient {
        gradient: history(g.iter().copied()),
        displacement: vec![0.0; f.len()],
    };
    let force = Force::new(f.len());
    let area = ndarray::Array2::ones((1, 1));
    let f = history(f.iter().copied());
    let problem = Problem::large_deformation(ELASTICITY, &f, &[field], &area, &force).unwrap();
    let mut stress = StressHistory::for_strain(problem.strain());
    FastVonMises::new(ELASTICITY, TRUTH)
        .unwrap()
        .stress_into(problem.strain(), &mut stress)
        .unwrap();
    let stress = (0..force.len()).map(|t| stress.at(0, t)).collect();
    (stress, problem.evaluate(TRUTH).unwrap().residuals)
}

#[test]
fn superimposed_rotation_changes_neither_stress_nor_work() {
    const STEPS: usize = 40;
    // Plastic stretch with shear up to 5% over 20 steps, then held.
    let stretch: Vec<Matrix> = (1..=STEPS)
        .map(|t| {
            let e = 0.05 * (t.min(STEPS / 2) as f64) / (STEPS / 2) as f64;
            Matrix::new(1.0 - 0.45 * e, 0.3 * e, 0.3 * e, 1.0 + e)
        })
        .collect();
    let gradient: Vec<Matrix> = (0..STEPS)
        .map(|t| Matrix::new(0.2, -0.7, 0.4, 1.0 + 0.01 * t as f64))
        .collect();
    let (stress, work) = respond(&stretch, &gradient);
    assert!(stress[STEPS - 1].1 > 210.0);

    let during = |t: usize| 90.0 * (t + 1) as f64 / STEPS as f64;
    // 45 degrees in one step, or spread over the held part, after 5% strain.
    let sudden = |t: usize| if t >= STEPS / 2 { 45.0 } else { 0.0 };
    let after = |t: usize| 45.0 * (t + 1).saturating_sub(STEPS / 2) as f64 / (STEPS / 2) as f64;
    let angles: [&dyn Fn(usize) -> f64; 3] = [&during, &sudden, &after];
    for angle in angles {
        let turn = |m: &[Matrix]| -> Vec<Matrix> {
            let steps = m.iter().enumerate();
            steps.map(|(t, m)| rotation(angle(t)) * m).collect()
        };
        let (turned_stress, turned_work) = respond(&turn(&stretch), &turn(&gradient));
        let stress_error = stress
            .iter()
            .zip(&turned_stress)
            .flat_map(|(a, b)| [a.0 - b.0, a.1 - b.1, a.2 - b.2])
            .fold(0.0_f64, |m, e| m.max(e.abs()));
        let pairs = work.iter().zip(&turned_work);
        let work_error = pairs.fold(0.0_f64, |m, (a, b)| m.max((a - b).abs()));
        println!("max difference: stress {stress_error:.1e} MPa, work {work_error:.1e}");
        // Strain increments and F are stored as f32.
        assert!(stress_error < 1e-4 && work_error < 1e-4);
        // The rotation matters: without turning G, the work is different.
        let (_, wrong) = respond(&turn(&stretch), &gradient);
        assert!((wrong[STEPS - 1] - work[STEPS - 1]).abs() > 10.0);
    }
}

#[test]
fn small_displacement_gradients_give_the_small_strain_result() {
    // Scale F - I, and the yield stress with it, so that plasticity remains. The
    // relative difference must fall in proportion to the strain.
    let d = data();
    let fields = [d.measured.uniform_gradient(), general_field()];
    let (area, force) = (&d.measured.coords.area, Force::new(d.deformation.ntime()));
    let difference = |scale: f64| {
        let mut f = d.deformation.clone();
        let mut strain = d.measured.strain.clone();
        for (f, e) in f.time_steps.iter_mut().zip(&mut strain.time_steps) {
            f.c11.mapv_inplace(|v| 1.0 + scale * (v - 1.0));
            f.c22.mapv_inplace(|v| 1.0 + scale * (v - 1.0));
            f.c12 *= scale;
            f.c21 *= scale;
            e.c11 = &f.c11 - 1.0;
            e.c22 = &f.c22 - 1.0;
            e.c12 = 0.5 * (&f.c12 + &f.c21);
        }
        let large = Problem::large_deformation(ELASTICITY, &f, &fields, area, &force).unwrap();
        let small = Problem::small_strain(ELASTICITY, &strain, &fields, area, &force).unwrap();
        let p = params(210.0 * scale, 1600.0);
        let (large, small) = (large.evaluate(p).unwrap(), small.evaluate(p).unwrap());
        let norm = small.ssr().sqrt();
        let pairs = large.residuals.iter().zip(&small.residuals);
        pairs.map(|(a, b)| (a - b).powi(2)).sum::<f64>().sqrt() / norm
    };
    // The whole field turns by up to 8 degrees, where terms of second order count.
    let errors = [1e-1, 1e-2, 1e-3, 1e-4].map(difference);
    println!("relative differences {errors:?}");
    for pair in errors.windows(2) {
        assert!((0.08..0.12).contains(&(pair[1] / pair[0])));
    }
    assert!(errors[3] < 1e-4);
}

#[test]
fn rejects_bad_input() {
    let folded = history([Matrix::identity(), Matrix::new(1.0, 0.0, 0.0, -0.5)]);
    let error = PackedStrain::from_deformation(&folded).err();
    assert_eq!(error, Some(FastError::NonPositiveVolume));
    let error = log_strain(&folded).err();
    assert_eq!(error, Some(KinematicsError::NonPositiveVolume));
}

#[test]
fn default_formulation_follows_what_the_dataset_is_identified_from() {
    let d = data();
    for (name, expected) in [
        ("without_f", Formulation::SmallStrain),
        ("with_f", Formulation::LargeDeformation),
    ] {
        let folder = TempFolder::new(name);
        let large = expected == Formulation::LargeDeformation;
        // One dataset identified from strain/, one from F/.
        let like = if large { "full_data" } else { "exact_linear" };
        let like = Dataset::find(like).unwrap();
        let dataset = specimen().as_dataset(&folder, &like, large);
        assert_eq!(dataset.default_formulation(), expected);
        let measured = dataset.load().unwrap();
        let force = specimen().force(like.elasticity, like.truth, large);
        assert_eq!(measured.force.values, force.values);
        let deformation = dataset.load_deformation(&measured);
        assert_eq!(deformation.is_ok(), large);
        if let Ok(f) = deformation {
            for (a, b) in f.time_steps.iter().zip(&d.deformation.time_steps) {
                for (y, x) in specimen().points() {
                    assert_eq!(a.at_point(y, x), b.at_point(y, x));
                }
            }
        }
    }
}

#[test]
fn scalar_model_sees_only_increments_of_the_material_frame() {
    // A pure rotation gives no stress at all.
    let turning = history((0..10).map(|t| rotation(20.0 * t as f64)));
    let increments = log_strain(&turning).unwrap().compute_increments();
    let stress = VMPlasticity::with_linear_hardening(E, NU, 210.0, 1600.0)
        .calc_stress(&StrainInput::StrainIncr(increments));
    for step in &stress.time_steps {
        let (s11, s22, s12) = step.at_point(0, 0);
        assert!(s11.abs() < 1e-9 && s22.abs() < 1e-9 && s12.abs() < 1e-9);
    }
}
