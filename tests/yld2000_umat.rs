//! The Fortran UMAT behind `data/yld2000_dn` against the scalar reference of Yld2000-2D:
//! same criterion, angle, shear and plastic strain. `tests/yld2000_umat_reference.py`
//! writes the fixture and says how the UMAT, which is for solids, is held in plane stress.

use vfm_rust::constitutive::hardening::LudwikHardening;
use vfm_rust::constitutive::yld2000::{Yld2000, Yld2000Plasticity};
use vfm_rust::{Tensor2D, TimeSeries};

/// Alphas and exponent, as in the script.
const MATERIALS: [([f64; 8], f64); 3] = [
    (
        [1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010],
        6.0,
    ),
    ([1.45, 0.60, 0.55, 1.30, 0.80, 1.40, 0.70, 1.25], 8.0),
    ([1.0; 8], 6.0),
];

#[test]
fn umat_gives_the_stress_of_the_scalar_reference() {
    let rows: Vec<Vec<f64>> = include_str!("fixtures/yld2000_umat.csv")
        .lines()
        .skip(1)
        .map(|line| line.split(',').map(|v| v.parse().unwrap()).collect())
        .collect();
    let (mut cases, mut compressed, mut biaxial) = (0, 0, 0);
    for path in rows.chunk_by(|a, b| a[..2] == b[..2]) {
        let (alphas, exponent) = MATERIALS[path[0][0] as usize];
        let law = Box::new(LudwikHardening {
            yield_stress_0: 164.0,
            hardening_modulus: 459.0,
            n: 0.43,
        });
        let criterion = Yld2000::new(alphas, exponent).unwrap();
        let model = Yld2000Plasticity::new(200_000.0, 0.3, law, criterion, path[0][1]).unwrap();
        let mut increments = TimeSeries::new(1, 1, path.len());
        for (t, row) in path.iter().enumerate() {
            let step: &mut Tensor2D = increments.at_time_mut(t);
            step.set_point(0, 0, row[2], row[3], row[4]);
        }
        let (stress, p) = model.calc_stress_from_increments(&increments);
        let (mut worst, mut largest) = (0.0_f64, 0.0_f64);
        for (t, row) in path.iter().enumerate() {
            let (s11, s22, s12) = stress.time_steps[t].at_point(0, 0);
            for (ours, umat) in [s11, s22, s12].into_iter().zip(&row[5..8]) {
                worst = worst.max((ours - umat).abs());
                largest = largest.max(umat.abs());
            }
            compressed += usize::from(row[6] < 0.0);
            biaxial += usize::from(row[5].min(row[6]) > 150.0);
        }
        let p_error = (p[[0, 0]] - path[path.len() - 1][8]).abs();
        println!(
            "material {}, angle {}: {worst:.1e} of {largest:.0} MPa, p {:.3} within {p_error:.1e}",
            path[0][0],
            path[0][1],
            p[[0, 0]]
        );
        assert!(worst < 1e-5 && p_error < 1e-10 && p[[0, 0]] > 0.03);
        cases += 1;
    }
    // The path does turn: compression and equal biaxial tension as well.
    assert!(cases == 15 && compressed > 100 && biaxial > 50);
}
