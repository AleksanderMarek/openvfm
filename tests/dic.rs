//! The measure of plastic strain in the noise studies. The displacements of `scripts/dic`
//! are checked in `tests/published`.

use vfm_rust::TimeSeries;
use vfm_rust::fast::{Elasticity, LinearHardeningParams, PackedStrain};

// Only one of its functions is used here.
#[allow(dead_code)]
#[path = "../examples/study/mod.rs"]
mod study;

const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: 205_000.0,
    poisson_ratio: 0.3,
};

/// Uniaxial tension: a proportional path, which one return per step follows exactly.
#[test]
fn plastic_strain_is_read_off_the_stress() {
    let params = LinearHardeningParams {
        y0: 210.0,
        h: 1600.0,
    };
    // The last step unloads elastically, which must not change the plastic strain.
    let states = [(100.0, 0.0), (218.0, 0.005), (242.0, 0.02), (150.0, 0.02)];
    let mut strain = TimeSeries::new(2, 3, states.len());
    for (step, (stress, plastic)) in strain.time_steps.iter_mut().zip(states) {
        let elastic = stress / ELASTICITY.youngs_modulus;
        for (y, x) in (0..2).flat_map(|y| (0..3).map(move |x| (y, x))) {
            let across = -ELASTICITY.poisson_ratio * elastic - 0.5 * plastic;
            step.set_point(y, x, across, elastic + plastic, 0.0);
        }
    }
    let packed = PackedStrain::from_strain(&strain).unwrap();
    let mean = study::mean_plastic_strain(ELASTICITY, params, &packed).unwrap();
    for (mean, (_, plastic)) in mean.into_iter().zip(states) {
        // Strain increments are stored as f32.
        assert!((mean - plastic).abs() < 1e-7, "{mean} instead of {plastic}");
    }
}
