//! Scalar reference of Yld2000-2D: against von Mises, an independent integration, closed
//! forms and the conditions which define associated plasticity.

use vfm_rust::constitutive::hardening::{
    Hardening, LinearHardening, LudwikHardening, SwiftHardening,
};
use vfm_rust::constitutive::hill_plasticity::{HillPlasticity, YieldStresses};
use vfm_rust::constitutive::yld2000::{Yld2000, Yld2000Plasticity};

const E: f64 = 200_000.0;
const NU: f64 = 0.3;
/// DC04, 2020 paper.
const DC04: [f64; 8] = [1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010];
/// 2019 paper.
const PAPER_2019: [f64; 8] = [1.11, 1.35, 1.21, 1.11, 1.07, 0.96, 1.21, 1.15];
const STRONG: [f64; 8] = [0.6, 1.4, 0.9, 1.3, 0.7, 1.2, 0.55, 1.45];
const SETS: [[f64; 8]; 3] = [DC04, PAPER_2019, STRONG];

fn linear(y0: f64, h: f64) -> Box<dyn Hardening> {
    Box::new(LinearHardening {
        yield_stress_0: y0,
        hardening_modulus: h,
    })
}

fn ludwik(y0: f64, k: f64, n: f64) -> Box<dyn Hardening> {
    Box::new(LudwikHardening {
        yield_stress_0: y0,
        hardening_modulus: k,
        n,
    })
}

fn swift(k: f64, epsilon_0: f64, n: f64) -> Box<dyn Hardening> {
    Box::new(SwiftHardening { k, epsilon_0, n })
}

fn material(
    alphas: [f64; 8],
    exponent: f64,
    hardening: Box<dyn Hardening>,
    angle: f64,
) -> Yld2000Plasticity {
    let criterion = Yld2000::new(alphas, exponent).unwrap();
    Yld2000Plasticity::new(E, NU, hardening, criterion, angle).unwrap()
}

/// Elastic strain, with tensor shear.
fn elastic_strain([s11, s22, s12]: [f64; 3]) -> [f64; 3] {
    [
        (s11 - NU * s22) / E,
        (s22 - NU * s11) / E,
        (1.0 + NU) * s12 / E,
    ]
}

struct Random(u64);

impl Random {
    fn uniform(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }

    fn vector(&mut self, size: f64) -> [f64; 3] {
        std::array::from_fn(|_| size * (2.0 * self.uniform() - 1.0))
    }
}

fn largest(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).fold(0.0, |m, i| m.max((a[i] - b[i]).abs()))
}

#[test]
fn isotropic_with_exponents_2_and_4_is_von_mises() {
    let mises = HillPlasticity::new(
        E,
        NU,
        linear(210.0, 1600.0),
        YieldStresses::isotropic(210.0),
        0.0,
    )
    .unwrap();
    let mut random = Random(1);
    for exponent in [2.0, 4.0] {
        let yld = material([1.0; 8], exponent, linear(210.0, 1600.0), 0.0);
        let mut worst = (0.0_f64, 0.0_f64);
        for _ in 0..200 {
            let (mut a, mut b) = (([0.0; 3], 0.0), ((0.0, 0.0, 0.0), 0.0));
            for _ in 0..10 {
                let de = random.vector(5e-3);
                a = yld.update(a.0, a.1, de);
                b = mises.update(b.0, b.1, (de[0], de[1], de[2]));
                worst.0 = worst.0.max(largest(a.0, [b.0.0, b.0.1, b.0.2]));
                worst.1 = worst.1.max((a.1 - b.1).abs());
            }
        }
        println!("a = {exponent}: {:.1e} MPa, {:.1e}", worst.0, worst.1);
        assert!(worst.0 < 1e-6 && worst.1 < 1e-11);
    }
}

/// Isotropic, a = 6: the criterion of Hershey and Hosford, written in the principal
/// stresses themselves, integrated by the explicit midpoint rule in very small steps.
#[test]
fn isotropic_with_exponent_6_matches_an_independent_integration() {
    fn equivalent([s11, s22, s12]: [f64; 3]) -> f64 {
        let (mean, radius) = (0.5 * (s11 + s22), (0.5 * (s11 - s22)).hypot(s12));
        let (s1, s2) = (mean + radius, mean - radius);
        (0.5 * (s1.powi(6) + s2.powi(6) + (s1 - s2).powi(6))).powf(1.0 / 6.0)
    }
    let normal = |s: [f64; 3]| -> [f64; 3] {
        std::array::from_fn(|i| {
            let side = |h: f64| {
                let mut s = s;
                s[i] += h;
                equivalent(s)
            };
            (side(0.01) - side(-0.01)) / 0.02
        })
    };
    let hooke = |[a, b, g]: [f64; 3]| {
        let d = E / (1.0 - NU * NU);
        [d * (a + NU * b), d * (NU * a + b), 0.5 * d * (1.0 - NU) * g]
    };
    let (y0, h) = (210.0, 1600.0);
    // Rates of stress and plastic strain for a strain rate with engineering shear.
    let rate = |s: [f64; 3], p: f64, de: [f64; 3]| -> ([f64; 3], f64) {
        let trial = hooke(de);
        if equivalent(s) < y0 + h * p {
            return (trial, 0.0);
        }
        let n = normal(s);
        let dn = hooke(n);
        let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let dp = (dot(n, trial) / (dot(n, dn) + h)).max(0.0);
        (std::array::from_fn(|i| trial[i] - dp * dn[i]), dp)
    };
    // Tension, then shear, then compression across.
    let path = [
        [0.004, -0.001, 0.0],
        [0.001, 0.001, 0.006],
        [-0.001, -0.006, 0.001],
    ];
    let steps = 40_000;
    let (mut s, mut p) = ([0.0; 3], 0.0);
    for leg in path {
        let de = [leg[0], leg[1], 2.0 * leg[2]].map(|e| e / steps as f64);
        for _ in 0..steps {
            let (ds, dp) = rate(s, p, de);
            let middle = std::array::from_fn(|i| s[i] + 0.5 * ds[i]);
            let (ds, dp) = rate(middle, p + 0.5 * dp, de);
            (s, p) = (std::array::from_fn(|i| s[i] + ds[i]), p + dp);
        }
    }
    // Backward Euler has an error proportional to the step, which extrapolation removes.
    let implicit = |steps: usize| {
        let yld = material([1.0; 8], 6.0, linear(y0, h), 0.0);
        let mut state = ([0.0; 3], 0.0);
        for leg in path {
            for _ in 0..steps {
                state = yld.update(state.0, state.1, leg.map(|e| e / steps as f64));
            }
        }
        state
    };
    let (coarse, fine) = (implicit(1000), implicit(2000));
    let extrapolated: [f64; 3] = std::array::from_fn(|i| 2.0 * fine.0[i] - coarse.0[i]);
    let peeq = 2.0 * fine.1 - coarse.1;
    println!("explicit {s:?} {p}, implicit {extrapolated:?} {peeq}, last step {fine:?}");
    assert!(largest(s, extrapolated) < 0.02 && (p - peeq).abs() < 1e-6);
}

#[test]
fn derivatives_match_differences_even_for_equal_principal_values() {
    let mut random = Random(2);
    let mut stresses: Vec<[f64; 3]> = (0..100).map(|_| random.vector(300.0)).collect();
    // Isotropic parameters have equal principal values of X' and X'' here.
    stresses.extend([[200.0, 200.0, 0.0], [-150.0, -150.0, 0.0], [0.0, 0.0, 90.0]]);
    for exponent in [6.0, 8.0] {
        for alphas in [[1.0; 8], DC04, PAPER_2019, STRONG] {
            let criterion = Yld2000::new(alphas, exponent).unwrap();
            for &s in &stresses {
                let (q, n, hessian) = criterion.derivatives(s);
                assert_eq!(q, criterion.equivalent_stress(s));
                let euler: f64 = (0..3).map(|i| n[i] * s[i]).sum();
                assert!((euler / q - 1.0).abs() < 1e-12);
                for i in 0..3 {
                    let side = |h: f64| {
                        let mut s = s;
                        s[i] += h;
                        criterion.derivatives(s)
                    };
                    let (up, down) = (side(1e-3), side(-1e-3));
                    assert!((n[i] - (up.0 - down.0) / 2e-3).abs() < 1e-7);
                    for (j, second) in hessian[i].iter().enumerate() {
                        let difference = (up.1[j] - down.1[j]) / 2e-3;
                        let error = (second - difference).abs() * q;
                        assert!(error < 1e-5, "{s:?} {i}{j}: {error:.1e}");
                    }
                }
            }
        }
    }
}

/// Stress on the yield surface, plastic strain along its normal, and equal plastic work.
#[test]
fn steps_satisfy_the_equations_of_associated_plasticity() {
    let mut random = Random(3);
    let mut plastic = 0;
    for exponent in [6.0, 8.0] {
        for alphas in SETS {
            for law in 0..3 {
                let law = match law {
                    0 => linear(210.0, 1600.0),
                    1 => ludwik(164.0, 459.0, 0.43),
                    _ => swift(530.0, 0.01, 0.23),
                };
                let yld = material(alphas, exponent, law, 0.0);
                for _ in 0..30 {
                    let mut state = ([0.0; 3], 0.0);
                    for _ in 0..8 {
                        let size = 10_f64.powf(-5.0 + 4.0 * random.uniform());
                        let de = random.vector(size);
                        let (s, p) = yld.update(state.0, state.1, de);
                        let x = p - state.1;
                        let y = yld.yield_stress(p);
                        let (q, n, _) = yld.criterion().derivatives(s);
                        let change = std::array::from_fn(|i| s[i] - state.0[i]);
                        let elastic = elastic_strain(change);
                        let dep: [f64; 3] = std::array::from_fn(|i| de[i] - elastic[i]);
                        if x > 0.0 {
                            plastic += 1;
                            assert!((q / y - 1.0).abs() < 1e-10, "{q} {y}");
                            // Rounding of the elastic strain.
                            let slack = 1e-10 * size + 1e-15;
                            let flow = [n[0] * x, n[1] * x, 0.5 * n[2] * x];
                            assert!(largest(dep, flow) < slack, "{dep:?} {flow:?}");
                            let work = s[0] * dep[0] + s[1] * dep[1] + 2.0 * s[2] * dep[2];
                            assert!((work - y * x).abs() < 4.0 * slack * y);
                        } else {
                            assert!(q <= y * (1.0 + 1e-12) && largest(dep, [0.0; 3]) < 1e-16);
                        }
                        state = (s, p);
                    }
                }
            }
        }
    }
    assert!(plastic > 1000, "{plastic}");
}

/// Yield stresses and r-values in closed form, from the published definition.
#[test]
fn tension_along_the_axes_has_the_published_closed_form() {
    for a in [6.0, 8.0] {
        for alphas in SETS {
            let criterion = Yld2000::new(alphas, a).unwrap();
            let [a1, a2, a3, a4, a5, a6, a7, a8] = alphas;
            let ratio = |terms: [f64; 3]| {
                let sum: f64 = terms.iter().map(|t| (t / 3.0).abs().powf(a)).sum();
                (2.0 / sum).powf(1.0 / a)
            };
            // Equation 29 of the 2020 paper has the first.
            let along = ratio([2.0 * a1 + a2, 2.0 * a3 - 2.0 * a4, 4.0 * a5 - a6]);
            let across = ratio([a1 + 2.0 * a2, 4.0 * a4 - a3, 2.0 * a5 - 2.0 * a6]);
            let biaxial = ratio([a1 - a2, a3 + 2.0 * a4, 2.0 * a5 + a6]);
            // Tension at 45 degrees.
            let half = 0.5 * (a3 + 2.0 * a4 + 2.0 * a5 + a6) / 6.0 * 3.0;
            let shear = 0.5 * ((2.0 * a5 + a6 - a3 - 2.0 * a4) / 6.0).hypot(a8);
            let first = 3.0 * ((a1 - a2) / 6.0).hypot(a7);
            let diagonal = ratio([first, half - 3.0 * shear, half + 3.0 * shear]);
            for (found, expected) in [
                (criterion.yield_stress_ratio(0.0), along),
                (criterion.yield_stress_ratio(90.0), across),
                (criterion.yield_stress_ratio(45.0), diagonal),
                (criterion.biaxial().0, biaxial),
            ] {
                assert!((found / expected - 1.0).abs() < 1e-12, "{found} {expected}");
            }
        }
    }
    let isotropic = Yld2000::new([1.0; 8], 6.0).unwrap();
    for angle in [0.0, 17.0, 45.0, 90.0] {
        assert!((isotropic.yield_stress_ratio(angle) - 1.0).abs() < 1e-14);
        assert!((isotropic.lankford(angle) - 1.0).abs() < 1e-12);
    }
}

/// Tension along the vertical specimen axis with free sides, against the criterion.
#[test]
fn simulated_tension_gives_yield_stress_and_r_value() {
    for exponent in [6.0, 8.0] {
        for alphas in SETS {
            for load in [0.0, 22.5, 45.0, 70.0, 90.0] {
                // The rolling direction is `load` degrees away from the vertical.
                let angle = 90.0 - load;
                let yld = material(alphas, exponent, ludwik(164.0, 459.0, 0.43), angle);
                let turned = |[t11, t22, t12]: [f64; 3], degrees: f64| {
                    let (s, c) = degrees.to_radians().sin_cos();
                    [
                        c * c * t11 + s * s * t22 + 2.0 * s * c * t12,
                        s * s * t11 + c * c * t22 - 2.0 * s * c * t12,
                        s * c * (t22 - t11) + (c * c - s * s) * t12,
                    ]
                };
                let (mut stress, mut peeq) = ([0.0; 3], 0.0);
                // Total strain in specimen axes, for the plastic part.
                let mut total = [0.0; 3];
                let mut before = [0.0; 3];
                let mut rates = [0.0; 3];
                let mut guess = [-3e-4, 0.0];
                for _ in 0..20 {
                    let step = |[lateral, shear]: [f64; 2]| {
                        let de = [lateral, 1e-3, shear];
                        let (s, p) = yld.update(stress, peeq, turned(de, angle));
                        (de, s, p, turned(s, -angle))
                    };
                    // Newton for no stress across and no shear.
                    for _ in 0..30 {
                        let r = step(guess).3;
                        let h = 1e-8;
                        let a = step([guess[0] + h, guess[1]]).3;
                        let b = step([guess[0], guess[1] + h]).3;
                        let j = [
                            [(a[0] - r[0]) / h, (b[0] - r[0]) / h],
                            [(a[2] - r[2]) / h, (b[2] - r[2]) / h],
                        ];
                        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
                        guess[0] -= (j[1][1] * r[0] - j[0][1] * r[2]) / det;
                        guess[1] -= (j[0][0] * r[2] - j[1][0] * r[0]) / det;
                    }
                    let (de, s, p, specimen) = step(guess);
                    assert!(specimen[0].abs() < 1e-5 && specimen[2].abs() < 1e-5);
                    (stress, peeq) = (s, p);
                    let elastic = elastic_strain(specimen);
                    total = std::array::from_fn(|i| total[i] + de[i]);
                    let plastic: [f64; 3] = std::array::from_fn(|i| total[i] - elastic[i]);
                    rates = std::array::from_fn(|i| plastic[i] - before[i]);
                    before = plastic;
                }
                let criterion = yld.criterion();
                let vertical = turned(stress, -angle)[1];
                let expected = criterion.yield_stress_ratio(load) * yld.yield_stress(peeq);
                assert!((vertical / expected - 1.0).abs() < 1e-8);
                let r = rates[0] / -(rates[0] + rates[1]);
                let expected = criterion.lankford(load);
                assert!((r - expected).abs() < 1e-5, "{load}: {r} {expected}");
            }
        }
    }
}

/// `c alpha` with `c Y(c p)` is the same material, for every hardening law.
#[test]
fn the_scale_of_the_parameters_belongs_to_the_hardening_law() {
    let c = 1.3_f64;
    let (k, e0, n) = (530.0, 0.01, 0.23);
    let pairs = [
        (linear(210.0, 1600.0), linear(210.0 * c, 1600.0 * c * c)),
        (
            ludwik(164.0, 459.0, 0.43),
            ludwik(164.0 * c, 459.0 * c.powf(1.43), 0.43),
        ),
        (swift(k, e0, n), swift(k * c.powf(1.0 + n), e0 / c, n)),
    ];
    let mut random = Random(4);
    for (one, other) in pairs {
        let a = material(DC04, 6.0, one, 0.0);
        let b = material(DC04.map(|v| c * v), 6.0, other, 0.0);
        let (mut x, mut y) = (([0.0; 3], 0.0), ([0.0; 3], 0.0));
        for _ in 0..50 {
            let de = random.vector(3e-3);
            x = a.update(x.0, x.1, de);
            y = b.update(y.0, y.1, de);
            assert!(largest(x.0, y.0) < 1e-6);
            assert!((x.1 - c * y.1).abs() < 1e-11);
        }
    }
    let normal = Yld2000::new(PAPER_2019, 6.0).unwrap().normalised();
    assert!((normal.yield_stress_ratio(0.0) - 1.0).abs() < 1e-14);
    let [a1, a2, a3, a4, a5, a6, ..] = normal.alphas();
    let sum = ((2.0 * a1 + a2) / 3.0).powi(6)
        + ((2.0 * a3 - 2.0 * a4) / 3.0).powi(6)
        + ((4.0 * a5 - a6) / 3.0).powi(6);
    assert!((sum - 2.0).abs() < 1e-13);
}

#[test]
fn rejects_parameters_without_meaning() {
    let with = |value: f64| {
        let mut alphas = DC04;
        alphas[3] = value;
        Yld2000::new(alphas, 6.0)
    };
    assert!(with(0.0).is_err() && with(-1.0).is_err() && with(f64::NAN).is_err());
    assert!(Yld2000::new(DC04, 1.0).is_err());
    let criterion = Yld2000::new(DC04, 6.0).unwrap();
    assert!(Yld2000Plasticity::new(E, 0.5, linear(210.0, 1600.0), criterion, 0.0).is_err());
    assert!(Yld2000Plasticity::new(E, NU, linear(0.0, 1600.0), criterion, 0.0).is_err());
    assert!(Yld2000Plasticity::new(E, NU, linear(210.0, 1600.0), criterion, f64::NAN).is_err());
}

/// The criterion only has squares of the forms `u` and `v`, so the sign of one of them
/// can change: two sets of parameters describe exactly the same material.
#[test]
fn a_second_set_of_parameters_gives_the_same_criterion() {
    let mut random = Random(5);
    for exponent in [6.0, 8.0] {
        for alphas in SETS {
            let [a1, a2, a3, a4, a5, a6, a7, a8] = alphas;
            let mirrored = [a1, a2, 2.0 * a5, 0.5 * a6, 0.5 * a3, 2.0 * a4, a7, a8];
            let one = Yld2000::new(alphas, exponent).unwrap();
            let other = Yld2000::new(mirrored, exponent).unwrap();
            for _ in 0..100 {
                let s = random.vector(300.0);
                let (a, b) = (one.equivalent_stress(s), other.equivalent_stress(s));
                assert!((a / b - 1.0).abs() < 1e-13, "{alphas:?} {s:?}: {a} {b}");
            }
        }
    }
}
