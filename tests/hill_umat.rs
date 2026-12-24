//! The Fortran UMAT behind `data/hill_dn` against the scalar reference of Hill48: same
//! coefficients, angle, shear and plastic strain. `tests/hill_umat_reference.py` writes
//! the fixture and says how the UMAT, which is for solids, is held in plane stress.

use vfm_rust::constitutive::hardening::LudwikHardening;
use vfm_rust::constitutive::hill_plasticity::{HillPlasticity, YieldStresses};
use vfm_rust::{Tensor2D, TimeSeries};

/// Y0, K, n, s22, s33, s12, as in the script.
const MATERIALS: [[f64; 6]; 2] = [
    [174.3, 504.4, 0.51, 176.7, 190.5, 106.3],
    [174.3, 504.4, 0.51, 140.0, 230.0, 80.0],
];

#[test]
fn umat_gives_the_stress_of_the_scalar_reference() {
    let rows: Vec<Vec<f64>> = include_str!("fixtures/hill_umat.csv")
        .lines()
        .skip(1)
        .map(|line| line.split(',').map(|v| v.parse().unwrap()).collect())
        .collect();
    let (mut cases, mut directions) = (0, 0);
    for path in rows.chunk_by(|a, b| a[..2] == b[..2]) {
        let [y0, k, n, s22, s33, s12] = MATERIALS[path[0][0] as usize];
        let law = Box::new(LudwikHardening {
            yield_stress_0: y0,
            hardening_modulus: k,
            n,
        });
        let others = YieldStresses { s22, s33, s12 };
        let model = HillPlasticity::new(200_000.0, 0.3, law, others, path[0][1]).unwrap();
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
            directions += usize::from(row[6] < 0.0);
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
    // The path does turn: compression as well as tension.
    assert!(cases == 10 && directions > 100);
}
