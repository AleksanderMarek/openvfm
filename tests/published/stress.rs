//! Stress and strain against FE results, the scalar reference and the stored values.

use std::cell::RefCell;

use vfm_rust::constitutive::hardening::{
    Hardening, LinearHardening, LudwikHardening, SwiftHardening,
};
use vfm_rust::constitutive::hill_plasticity::HillPlasticity;
use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::constitutive::yld2000::{Yld2000, Yld2000Plasticity};
use vfm_rust::fast::{
    Backend, Elasticity, FastModel, HillParams, LinearHardeningParams, LudwikParams, PackedStrain,
    Parameters, StressHistory, SwiftParams, YieldStresses, Yld2000Params,
};
use vfm_rust::io::datasets::{Dataset, Measurements, stress_errors};
use vfm_rust::reference::kinematics::log_strain;
use vfm_rust::{GradientSeries, Tensor2D, TimeSeries};

const E: f64 = 200_000.0;
const NU: f64 = 0.3;

/// Largest difference in MPa, and of final plastic strain, on every backend, and the number
/// of points which yield.
fn compare<M: Parameters>(
    elasticity: Elasticity,
    params: M,
    packed: &PackedStrain,
    increments: &TimeSeries,
    (expected, expected_peeq): (TimeSeries, ndarray::Array2<f64>),
) -> (f64, f64, usize) {
    let steps = &increments.time_steps;
    let points: Vec<_> = (increments.iter_points())
        .filter(|&(y, x)| !steps.iter().any(|e| e.is_nan_at(y, x)))
        .collect();
    assert_eq!(points.len(), packed.len());
    let yielded = points.iter().filter(|&&at| expected_peeq[at] > 0.0).count();
    assert!(yielded > packed.len() / 20);

    let mut history = StressHistory::for_strain(packed);
    let (mut stress, mut peeq) = (0.0_f64, 0.0_f64);
    for backend in [Backend::Avx512, Backend::Avx2, Backend::Portable] {
        if !backend.is_available() {
            continue;
        }
        let model = FastModel::new(elasticity, params)
            .unwrap()
            .with_backend(backend);
        model.stress_into(packed, &mut history).unwrap();
        for (i, (found, &(y, x))) in model.plastic_strain(packed).iter().zip(&points).enumerate() {
            let error = (found - expected_peeq[(y, x)]).abs();
            assert!(error.is_finite());
            peeq = peeq.max(error);
            for (t, expected) in expected.time_steps.iter().enumerate() {
                let (a, e) = (history.at(i, t), expected.at_point(y, x));
                for error in [a.0 - e.0, a.1 - e.1, a.2 - e.2] {
                    assert!(error.is_finite());
                    stress = stress.max(error.abs());
                }
            }
        }
    }
    (stress, peeq, yielded)
}

fn exact_linear() -> (Dataset, Measurements) {
    let dataset = Dataset::find("exact_linear").unwrap();
    let data = dataset.load().unwrap();
    (dataset, data)
}

pub fn fe_stress_of_exact_linear() {
    let (dataset, data) = exact_linear();
    let packed = PackedStrain::from_strain(&data.strain).unwrap();
    let mut history = StressHistory::for_strain(&packed);
    FastModel::new(dataset.elasticity, dataset.truth)
        .unwrap()
        .stress_into(&packed, &mut history)
        .unwrap();
    let expected = dataset.load_fe_stress().unwrap().unwrap();
    let errors = stress_errors(&history.to_time_series(&packed), &expected).unwrap();
    println!("{errors:?}");
    // The maxima sit at a few points on the free edge, where FE strain and FE
    // stress disagree with each other.
    for (e, (rms, max)) in errors
        .iter()
        .zip([(0.272, 26.63), (0.609, 87.36), (0.429, 44.48)])
    {
        assert!((e.rms - rms).abs() < 0.001);
        assert!((e.max - max).abs() < 0.01);
    }
}

pub fn scalar_reference_on_exact_linear() {
    let (dataset, data) = exact_linear();
    let increments = data.strain.compute_increments();
    let packed = PackedStrain::from_increments(&increments).unwrap();
    let Elasticity {
        youngs_modulus: e,
        poisson_ratio: nu,
    } = dataset.elasticity;
    let LinearHardeningParams { y0, h } = dataset.truth;
    let expected =
        VMPlasticity::with_linear_hardening(e, nu, y0, h).calc_stress_from_increments(&increments);
    let (stress, _, yielded) = compare(
        dataset.elasticity,
        dataset.truth,
        &packed,
        &increments,
        expected,
    );
    println!("{stress:.1e} MPa, {yielded} points yield");
    assert!(stress < 1e-3);
}

/// Strain increments for small strain and for large deformation.
fn full_data() -> [(&'static str, TimeSeries); 2] {
    let (data, f) = load_full_data();
    [
        ("small", data.strain.compute_increments()),
        ("large", log_strain(&f).unwrap().compute_increments()),
    ]
}

fn load_full_data() -> (Measurements, GradientSeries) {
    let dataset = Dataset::find("full_data").unwrap();
    let data = dataset.load().unwrap();
    let f = dataset.load_deformation(&data).unwrap();
    (data, f)
}

/// Every point, von Mises with linear and Ludwik hardening.
pub fn scalar_reference_on_full_data() {
    let elasticity = Elasticity::new(E, NU);
    for (name, increments) in full_data() {
        let packed = PackedStrain::from_increments(&increments).unwrap();
        for (y0, h) in [
            (211.44, 1244.0),
            (120.0, 500.0),
            (350.0, 4000.0),
            (200.0, 0.0),
        ] {
            let expected = VMPlasticity::with_linear_hardening(E, NU, y0, h)
                .calc_stress_from_increments(&increments);
            let params = LinearHardeningParams { y0, h };
            let (stress, _, yielded) = compare(elasticity, params, &packed, &increments, expected);
            println!("{name} Y0={y0} H={h}: {stress:.1e} MPa, {yielded} points yield");
            assert!(yielded > 1000 && stress < 1e-3);
        }
        let expected =
            VMPlasticity::new(E, NU, scalar_ludwik(DC04)).calc_stress_from_increments(&increments);
        let (stress, peeq, _) = compare(elasticity, DC04, &packed, &increments, expected);
        println!("{name} Ludwik: {stress:.1e} MPa, {peeq:.1e}");
        assert!(stress < 1e-4 && peeq < 1e-8);
    }
}

const DC04: LudwikParams = LudwikParams {
    y0: 174.0,
    k: 504.0,
    n: 0.51,
};

fn scalar_ludwik(law: LudwikParams) -> Box<dyn Hardening> {
    Box::new(LudwikHardening {
        yield_stress_0: law.y0,
        hardening_modulus: law.k,
        n: law.n,
    })
}

pub fn hencky_strain_agrees_with_the_stored_one() {
    // The file stores ln V = R ln U R^T; compare the invariants, which are equal.
    let (data, f) = load_full_data();
    let log_u = log_strain(&f).unwrap();
    let mut worst = 0.0_f64;
    for (u, v) in log_u.time_steps.iter().zip(&data.strain.time_steps) {
        for (y, x) in log_u.iter_points().filter(|&(y, x)| !v.is_nan_at(y, x)) {
            let invariants = |(a, b, c): (f64, f64, f64)| (a + b, (0.5 * (a - b)).hypot(c));
            let (u, v) = (invariants(u.at_point(y, x)), invariants(v.at_point(y, x)));
            worst = worst.max((u.0 - v.0).abs()).max((u.1 - v.1).abs());
        }
    }
    println!("max difference of invariants: {worst:.1e}");
    assert!(worst < 1e-12);
}

/// Hill48 on every point: all laws, formulations, angles and three sets of yield stresses
/// over `Y(0)`.
#[test]
#[ignore = "needs data/full_data, about one minute"]
fn hill48_against_the_scalar_reference_on_full_data() {
    const LINEAR: LinearHardeningParams = LinearHardeningParams {
        y0: 180.0,
        h: 1500.0,
    };
    const SWIFT: SwiftParams = SwiftParams {
        k: 530.0,
        epsilon_0: 0.01,
        n: 0.23,
    };
    const LUDWIK: LudwikParams = LudwikParams {
        y0: 164.0,
        k: 459.0,
        n: 0.43,
    };
    let elasticity = Elasticity::new(E, NU);
    let worst = RefCell::new((0.0_f64, 0.0_f64));
    for (name, increments) in full_data() {
        for angle in [0.0, 30.0, 45.0, 90.0] {
            let packed = PackedStrain::from_increments(&increments)
                .unwrap()
                .with_material_angle(angle)
                .unwrap();
            for (s22, s33, s12) in [(0.889, 1.167, 0.528), (1.5, 0.75, 0.8), (0.6, 1.4, 0.4)] {
                let others = |y0: f64| YieldStresses {
                    s22: s22 * y0,
                    s33: s33 * y0,
                    s12: s12 * y0,
                };
                let expected = |law: Box<dyn Hardening>| {
                    let others = others(law.yield_stress(0.0).0);
                    HillPlasticity::new(E, NU, law, others, angle)
                        .unwrap()
                        .calc_stress_from_increments(&increments)
                };
                let check = |(stress, peeq, _): (f64, f64, usize)| {
                    println!("{name} {angle}: {stress:.1e} MPa, {peeq:.1e}");
                    assert!(stress < 1e-4 && peeq < 1e-8);
                    let mut worst = worst.borrow_mut();
                    *worst = (worst.0.max(stress), worst.1.max(peeq));
                };
                let linear = expected(Box::new(LinearHardening {
                    yield_stress_0: LINEAR.y0,
                    hardening_modulus: LINEAR.h,
                }));
                let params = HillParams {
                    hardening: LINEAR,
                    yield_stresses: others(LINEAR.y0),
                };
                check(compare(elasticity, params, &packed, &increments, linear));
                let swift = expected(Box::new(SwiftHardening {
                    k: SWIFT.k,
                    epsilon_0: SWIFT.epsilon_0,
                    n: SWIFT.n,
                }));
                let params = HillParams {
                    hardening: SWIFT,
                    yield_stresses: others(SWIFT.k * SWIFT.epsilon_0.powf(SWIFT.n)),
                };
                check(compare(elasticity, params, &packed, &increments, swift));
                let ludwik = expected(scalar_ludwik(LUDWIK));
                let params = HillParams {
                    hardening: LUDWIK,
                    yield_stresses: others(LUDWIK.y0),
                };
                check(compare(elasticity, params, &packed, &increments, ludwik));
            }
        }
    }
    println!("largest: {:?}", worst.borrow());
}

/// Every 8th row and column of `full_data`, 30 degrees.
pub fn yld2000_against_the_scalar_reference_on_full_data() {
    yld2000_on_full_data(8, &[30.0]);
}

#[test]
#[ignore = "needs data/full_data, the same on every point and at four angles, minutes"]
fn yld2000_against_the_scalar_reference_on_every_point() {
    yld2000_on_full_data(1, &[0.0, 30.0, 45.0, 90.0]);
}

/// Yld2000-2D with three laws and both exponents, for DC04 of the 2020 paper, of the 2019
/// paper, and a strongly anisotropic set. The limit for the last, whose yield surface has
/// sharp corners, is wider because of the strain increments stored as f32: the largest
/// error on the whole dataset is 1.01e-4 MPa, and 2.3e-5 with f64.
fn yld2000_on_full_data(stride: usize, angles: &[f64]) {
    const SETS: [([f64; 8], f64); 3] = [
        (
            [1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010],
            5e-5,
        ),
        ([1.11, 1.35, 1.21, 1.11, 1.07, 0.96, 1.21, 1.15], 5e-5),
        ([0.6, 1.4, 0.9, 1.3, 0.7, 1.2, 0.55, 1.45], 2e-4),
    ];
    const LINEAR: LinearHardeningParams = LinearHardeningParams {
        y0: 256.0,
        h: 855.0,
    };
    const SWIFT: SwiftParams = SwiftParams {
        k: 530.0,
        epsilon_0: 0.01,
        n: 0.23,
    };
    const LUDWIK: LudwikParams = LudwikParams {
        y0: 164.0,
        k: 459.0,
        n: 0.43,
    };
    for (name, increments) in full_data() {
        let increments = thinned(&increments, stride);
        for &angle in angles {
            let packed = PackedStrain::from_increments(&increments)
                .unwrap()
                .with_material_angle(angle)
                .unwrap();
            for (alphas, limit) in SETS {
                let linear = || -> Box<dyn Hardening> {
                    Box::new(LinearHardening {
                        yield_stress_0: LINEAR.y0,
                        hardening_modulus: LINEAR.h,
                    })
                };
                let swift = || -> Box<dyn Hardening> {
                    Box::new(SwiftHardening {
                        k: SWIFT.k,
                        epsilon_0: SWIFT.epsilon_0,
                        n: SWIFT.n,
                    })
                };
                let of = (&packed, &increments);
                let found = [
                    yld2000::<_, 6>(LINEAR, linear(), alphas, of),
                    yld2000::<_, 6>(SWIFT, swift(), alphas, of),
                    yld2000::<_, 6>(LUDWIK, scalar_ludwik(LUDWIK), alphas, of),
                    yld2000::<_, 8>(LINEAR, linear(), alphas, of),
                    yld2000::<_, 8>(SWIFT, swift(), alphas, of),
                    yld2000::<_, 8>(LUDWIK, scalar_ludwik(LUDWIK), alphas, of),
                ];
                for (stress, peeq) in found {
                    println!("{name} {angle} {alphas:?}: {stress:.1e} MPa, {peeq:.1e}");
                    assert!(stress < limit && peeq < 1e-8);
                }
            }
        }
    }
}

fn yld2000<L: Copy, const A: usize>(
    hardening: L,
    law: Box<dyn Hardening>,
    alphas: [f64; 8],
    (packed, increments): (&PackedStrain, &TimeSeries),
) -> (f64, f64)
where
    Yld2000Params<L, A>: Parameters,
{
    let criterion = Yld2000::new(alphas, A as f64).unwrap();
    let expected = Yld2000Plasticity::new(E, NU, law, criterion, packed.material_angle())
        .unwrap()
        .calc_stress_from_increments(increments);
    let params = Yld2000Params { hardening, alphas };
    let (stress, peeq, _) = compare(Elasticity::new(E, NU), params, packed, increments, expected);
    (stress, peeq)
}

fn thinned(series: &TimeSeries, stride: usize) -> TimeSeries {
    let thin = |a: &ndarray::Array2<f64>| a.slice(ndarray::s![..;stride, ..;stride]).to_owned();
    let steps = series.time_steps.iter();
    let time_steps: Vec<_> = steps
        .map(|e| Tensor2D::from_components(thin(&e.c11), thin(&e.c22), thin(&e.c12)))
        .collect();
    TimeSeries {
        shape: time_steps[0].shape(),
        time_steps,
    }
}
