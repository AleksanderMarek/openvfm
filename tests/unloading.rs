//! Elastic steps of yielding points: every option, scalar and fast.

mod common;

use std::sync::OnceLock;

use common::Specimen;
use ndarray::Array2;
use vfm_rust::constitutive::Unloading;
use vfm_rust::constitutive::hardening::{
    Hardening, LinearHardening, LudwikHardening, SwiftHardening,
};
use vfm_rust::constitutive::hill_plasticity::HillPlasticity;
use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::fast::{
    Backend, Elasticity, FastModel, HillParams, LinearHardeningParams, LmOptions, LudwikParams,
    PackedStrain, Parameters, Problem, SensitivityFields, SensitivityKind, SensitivityOptions,
    StressHistory, SwiftParams, UnloadingCount, UpdateRule, YieldStresses,
};
use vfm_rust::{Coords, Force, Tensor2D, TimeSeries, VirtualGradient};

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
const OPTIONS: [Unloading; 4] = [
    Unloading::Elastic,
    Unloading::Hold,
    Unloading::Extrapolate,
    Unloading::HoldUntilYield,
];

/// One point, from the total strain `(e11, e22, e12)` at each step.
fn one_point(strain: &[(f64, f64, f64)]) -> TimeSeries {
    let steps = strain.iter().map(|&(a, b, c)| {
        let mut step = Tensor2D::new(1, 1);
        step.set_point(0, 0, a, b, c);
        step
    });
    TimeSeries {
        time_steps: steps.collect(),
        shape: (1, 1),
    }
}

/// `s22` of one point strained along 2. Two dips follow each other, then loading goes on.
#[test]
fn options_do_what_they_say_on_a_single_point() {
    let total = [0.5e-3, 2.0e-3, 3.0e-3, 2.9e-3, 2.8e-3, 4.0e-3, 5.0e-3];
    let path = |e: &[f64]| one_point(&e.iter().map(|&e| (0.0, e, 0.0)).collect::<Vec<_>>());
    let stress = |strain: &TimeSeries, option| -> Vec<f64> {
        let model = VMPlasticity::with_linear_hardening(E, NU, 210.0, 1600.0);
        let (stress, _) = model
            .with_unloading(option)
            .calc_stress_from_increments(&strain.compute_increments());
        stress.time_steps.iter().map(|s| s.c22[[0, 0]]).collect()
    };
    let near = |a: &[f64], b: &[f64]| {
        for (a, b) in a.iter().zip(b) {
            assert!((a - b).abs() < 1e-6, "{a} instead of {b}");
        }
    };
    let measured = stress(&path(&total), Unloading::Elastic);
    let elastic = 1e-4 * E / (1.0 - NU * NU);
    near(
        &measured[3..5],
        &[measured[2] - elastic, measured[2] - 2.0 * elastic],
    );

    // The first dip is held, the second is not, and the state follows both.
    let mut expected = measured.clone();
    expected[3] = measured[2];
    near(&stress(&path(&total), Unloading::Hold), &expected);
    expected[4] = measured[2];
    near(&stress(&path(&total), Unloading::HoldUntilYield), &expected);

    // Both dips repeat the increment of 1e-3 before them, and the rest comes on top.
    let replaced = [0.5e-3, 2.0e-3, 3.0e-3, 4.0e-3, 5.0e-3, 6.2e-3, 7.2e-3];
    near(
        &stress(&path(&total), Unloading::Extrapolate),
        &stress(&path(&replaced), Unloading::Elastic),
    );

    let packed = PackedStrain::from_strain(&path(&total)).unwrap();
    let count = |option| {
        let model = FastModel::new(ELASTICITY, TRUTH).unwrap();
        model.with_unloading(option).count_unloading(&packed)
    };
    for option in [
        Unloading::Elastic,
        Unloading::Hold,
        Unloading::HoldUntilYield,
    ] {
        let expected = UnloadingCount {
            plastic: 4,
            unloading: 1,
            elastic_after_yield: 2,
        };
        assert_eq!(count(option), expected);
    }
    let expected = UnloadingCount {
        plastic: 6,
        unloading: 2,
        elastic_after_yield: 2,
    };
    assert_eq!(count(Unloading::Extrapolate), expected);
}

struct Data {
    strain: TimeSeries,
    coords: Coords,
    /// Of the scalar reference at `TRUTH`, without noise.
    stress: TimeSeries,
    uniform: VirtualGradient,
}

/// `specimen` with 200 microstrain of noise.
fn noisy(specimen: Specimen) -> Data {
    let mut normal = common::normal(1);
    let mut noisy = |a: &Array2<f64>| a.mapv(|v| v + 200e-6 * normal());
    let steps: Vec<_> = (specimen.strain.time_steps.iter())
        .map(|e| Tensor2D::from_components(noisy(&e.c11), noisy(&e.c22), noisy(&e.c12)))
        .collect();
    Data {
        uniform: specimen.uniform_gradient(),
        stress: specimen.stress(ELASTICITY, TRUTH, false),
        strain: TimeSeries {
            time_steps: steps,
            shape: specimen.strain.shape,
        },
        coords: specimen.coords,
    }
}

/// A specimen where no point unloads without noise: its last strain, and 0.3% of uniform
/// tension, both in proportion to the time.
fn loading_only(refine: usize) -> Specimen {
    let mut specimen = Specimen::new(refine, 50);
    let last = specimen.strain.time_steps[49].clone();
    for (t, e) in specimen.strain.time_steps.iter_mut().enumerate() {
        let time = (t + 1) as f64 / 50.0;
        e.c11 = (&last.c11 - 0.0015) * time;
        e.c22 = (&last.c22 + 0.003) * time;
        e.c12 = &last.c12 * time;
    }
    let packed = PackedStrain::from_strain(&specimen.strain).unwrap();
    let count = FastModel::new(ELASTICITY, TRUTH)
        .unwrap()
        .count_unloading(&packed);
    assert!(count.elastic_after_yield == 0 && count.plastic > packed.len() * 25);
    specimen
}

fn few() -> &'static Data {
    static DATA: OnceLock<Data> = OnceLock::new();
    DATA.get_or_init(|| noisy(Specimen::new(1, 50)))
}

impl Data {
    fn problem(&self, option: Unloading) -> Problem {
        let fields = std::slice::from_ref(&self.uniform);
        let zero = Force::new(self.strain.ntime());
        let (strain, area) = (&self.strain, &self.coords.area);
        let mut problem = Problem::small_strain(ELASTICITY, strain, fields, area, &zero).unwrap();
        problem.set_balanced_stress(&self.stress).unwrap();
        problem.with_unloading(option)
    }
}

const OTHERS: YieldStresses = YieldStresses {
    s22: 187.0,
    s33: 230.0,
    s12: 112.0,
};
const SWIFT: HillParams<SwiftParams> = HillParams {
    hardening: SwiftParams {
        k: 530.0,
        epsilon_0: 0.018,
        n: 0.23,
    },
    yield_stresses: OTHERS,
};
const LUDWIK: HillParams<LudwikParams> = HillParams {
    hardening: LudwikParams {
        y0: 205.0,
        k: 459.0,
        n: 0.43,
    },
    yield_stresses: OTHERS,
};
const LINEAR: HillParams<LinearHardeningParams> = HillParams {
    hardening: TRUTH,
    yield_stresses: OTHERS,
};

/// Largest difference in MPa between the scalar stress and that of every backend, apart
/// from points which differ by more than 1e-3 MPa somewhere, and the number of those.
///
/// Where a trial stress is on the yield surface to rounding, the two may decide
/// differently. The stress is continuous there, but what replaces it is not.
fn compare<M: Parameters>(
    params: M,
    option: Unloading,
    expected: &TimeSeries,
    packed: &PackedStrain,
) -> (f64, usize) {
    let nx = expected.shape.1;
    let first = &few().strain.time_steps[0];
    let valid: Vec<usize> = (0..expected.shape.0 * nx)
        .filter(|g| !first.is_nan_at(g / nx, g % nx))
        .collect();
    assert_eq!(valid.len(), packed.len());
    let mut history = StressHistory::for_strain(packed);
    let (mut worst, mut different) = (0.0_f64, 0);
    for backend in [Backend::Avx512, Backend::Avx2, Backend::Portable] {
        if !backend.is_available() {
            continue;
        }
        let model = FastModel::new(ELASTICITY, params).unwrap();
        let model = model.with_backend(backend).with_unloading(option);
        model.stress_into(packed, &mut history).unwrap();
        for (i, &g) in valid.iter().enumerate() {
            let mut error = 0.0_f64;
            for (t, expected) in expected.time_steps.iter().enumerate() {
                let (a, e) = (history.at(i, t), expected.at_point(g / nx, g % nx));
                for d in [a.0 - e.0, a.1 - e.1, a.2 - e.2] {
                    assert!(d.is_finite());
                    error = error.max(d.abs());
                }
            }
            if error > 1e-3 {
                different += 1;
            } else {
                worst = worst.max(error);
            }
        }
    }
    (worst, different)
}

#[test]
fn fast_stress_matches_the_scalar_reference_with_noise() {
    let data = few();
    let increments = data.strain.compute_increments();
    let packed = PackedStrain::from_increments(&increments).unwrap();
    let turned = PackedStrain::from_increments(&increments)
        .unwrap()
        .with_material_angle(30.0)
        .unwrap();
    for option in OPTIONS {
        let mises = VMPlasticity::with_linear_hardening(E, NU, 210.0, 1600.0)
            .with_unloading(option)
            .calc_stress_from_increments(&increments)
            .0;
        let hill = |law: Box<dyn Hardening>| {
            HillPlasticity::new(E, NU, law, OTHERS, 30.0)
                .unwrap()
                .with_unloading(option)
                .calc_stress_from_increments(&increments)
                .0
        };
        let linear = hill(Box::new(LinearHardening {
            yield_stress_0: TRUTH.y0,
            hardening_modulus: TRUTH.h,
        }));
        let law = SWIFT.hardening;
        let swift = hill(Box::new(SwiftHardening {
            k: law.k,
            epsilon_0: law.epsilon_0,
            n: law.n,
        }));
        let law = LUDWIK.hardening;
        let ludwik = hill(Box::new(LudwikHardening {
            yield_stress_0: law.y0,
            hardening_modulus: law.k,
            n: law.n,
        }));
        for (name, (worst, different)) in [
            ("von Mises", compare(TRUTH, option, &mises, &packed)),
            ("Hill, linear", compare(LINEAR, option, &linear, &turned)),
            ("Hill, Swift", compare(SWIFT, option, &swift, &turned)),
            ("Hill, Ludwik", compare(LUDWIK, option, &ludwik, &turned)),
        ] {
            println!("{option:?}, {name}: {worst:.1e} MPa, {different} points differ");
            assert!(worst < 1e-3 && different <= 3);
            assert!(option != Unloading::Elastic || different == 0);
        }
    }
}

/// Exact against central differences. Over so small a step of the parameters the counts
/// stay the same, so no point starts or stops to yield.
fn check_jacobian<M: Parameters>(params: M, option: Unloading, volume_change: bool) {
    let problem = few()
        .problem(option)
        .with_material_angle(30.0)
        .unwrap()
        .with_volume_change(volume_change);
    let count = problem.count_unloading(params).unwrap();
    assert!(count.unloading > 50, "{count:?}");
    let exact = problem.evaluate(params).unwrap().jacobian;
    let values = params.values();
    for j in 0..M::NAMES.len() {
        let step = 1e-6 * values[j];
        let at = |change: f64| {
            let mut values = values;
            values[j] += change;
            let params = M::from_values(values);
            assert_eq!(problem.count_unloading(params).unwrap(), count);
            problem.evaluate(params).unwrap().residuals
        };
        let (above, below) = (at(step), at(-step));
        let largest = exact.iter().fold(0.0_f64, |m, row| m.max(row[j].abs()));
        let worst = (exact.iter().zip(above.iter().zip(&below)))
            .map(|(row, (a, b))| (row[j] - (a - b) / (2.0 * step)).abs())
            .fold(0.0, f64::max);
        println!("{option:?} {}: {:.1e}", M::NAMES[j], worst / largest);
        assert!(worst < 1e-3 * largest);
    }
}

#[test]
fn jacobian_matches_central_differences() {
    for option in OPTIONS {
        for volume_change in [false, true] {
            check_jacobian(TRUTH, option, volume_change);
            check_jacobian(LINEAR, option, volume_change);
            check_jacobian(SWIFT, option, volume_change);
            check_jacobian(LUDWIK, option, volume_change);
        }
    }
}

/// If the stress and the perturbed one were treated differently, their difference would
/// not vanish with the perturbation. The scale comes from the stress alone.
#[test]
fn sensitivity_fields_use_the_option_for_every_stress() {
    let data = few();
    let update = |option, perturbation| {
        let mut problem = data.problem(option);
        let options = SensitivityOptions {
            perturbation,
            scaling_fraction: 0.0,
            ..common::sensitivity(SensitivityKind::Total)
        };
        let mut fields = SensitivityFields::new(&problem, &data.coords, options).unwrap();
        problem
            .update_sensitivity_fields(&mut fields, TRUTH)
            .unwrap();
        let ntime = data.strain.ntime();
        let largest = (0..ntime)
            .flat_map(|t| fields.displacements(0, t))
            .fold(0.0_f64, |m, u| m.max(u.abs()));
        // Without a force the residual is the internal work, scaled to at most 1.
        problem.set_external_work(vec![0.0; 2 * ntime]).unwrap();
        let work = problem.evaluate(TRUTH).unwrap().residuals;
        let work = work.iter().fold(0.0_f64, |m, w| m.max(w.abs()));
        (largest, work)
    };
    for option in OPTIONS {
        let (usual, work) = update(option, 0.15);
        assert!((work - 1.0).abs() < 1e-6, "{option:?}: {work}");
        let (tiny, _) = update(option, 1e-7);
        println!("{option:?}: {:.1e}", tiny / usual);
        assert!(tiny < 1e-3 * usual);
    }
}

/// Where no point really unloads. The residuals jump, which must not keep fits with held stress from converging, and
/// they come closer to the truth. Extrapolation does not always converge.
#[test]
fn holding_the_stress_reduces_the_bias_from_noise() {
    // Every jump is larger with fewer points.
    let data = noisy(loading_only(4));
    let fit = |option, kind| {
        let mut problem = data.problem(option);
        let lm = LmOptions::default();
        let fit = match kind {
            None => problem.identify(TRUTH, &lm),
            Some(kind) => {
                let options = SensitivityOptions {
                    kind,
                    ..Default::default()
                };
                let mut fields = SensitivityFields::new(&problem, &data.coords, options).unwrap();
                problem.identify_with_sensitivity(&mut fields, TRUTH, &lm, UpdateRule::SELECTIVE)
            }
        }
        .unwrap();
        let may_fail = option == Unloading::Extrapolate;
        assert!(fit.converged || may_fail, "{option:?} {kind:?}");
        (fit.params.h / TRUTH.h - 1.0).abs()
    };
    for kind in [None, Some(SensitivityKind::Total)] {
        let [elastic, hold, _, until] = OPTIONS.map(|option| fit(option, kind));
        println!("{kind:?}: error of H {elastic:.3}, {hold:.3} held, {until:.3} until yield");
        // With the uniform field the gain depends on the specimen: see `tests/published` for
        // `exact_linear`.
        assert!(kind.is_none() || (until < 0.7 * hold && hold < 0.8 * elastic));
    }
}
