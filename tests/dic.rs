//! Identification from the displacements of `scripts/dic`, and the measure of plastic
//! strain in the noise studies.

use std::path::Path;

use vfm_rust::displacement::{
    Displacements, GradientOptions, Smoothing, Spacing, Trim, specimen_fields,
};
use vfm_rust::fast::{Elasticity, LinearHardeningParams, PackedStrain, Problem};
use vfm_rust::{Force, TimeSeries, VirtualGradient};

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

/// `docs/records/displacements-from-images.md` tabulates the results. The folders are made by
/// `scripts/dic/correlate.py`, so without them there is nothing to check.
#[test]
fn image_displacements_give_the_documented_parameters() {
    for (name, y0, h) in [
        ("image_clean", 210.68, 1522.0),
        ("image_noise1pc", 211.36, 1515.9),
    ] {
        let folder = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("data")
            .join(name);
        if !folder.is_dir() {
            eprintln!("skipped: no data/{name}");
            continue;
        }
        let options = GradientOptions {
            smoothing: Some(Smoothing::matlab(2.0)),
            spacing: Spacing::Mean,
            trim: Some(Trim {
                rows: 1..108,
                cols: 1..206,
            }),
            ..Default::default()
        };
        let measured = Displacements::from_folder(&folder).unwrap();
        let fields = specimen_fields(&measured, 1.5, &options).unwrap();
        let (coords, deformation) = (fields.coords, fields.deformation);
        let force = Force::from_csv(&folder.join("FGlob.csv")).unwrap();
        let field = VirtualGradient::uniform_tension(
            deformation.shape,
            deformation.ntime(),
            coords.calc_roi_height(),
        );
        let mut problem =
            Problem::large_deformation(ELASTICITY, &deformation, &[field], &coords.area, &force)
                .unwrap();
        let fit = study::fit(&mut problem, &coords, None).unwrap().unwrap();
        println!("{name}: Y0 {:.3}, H {:.2}", fit.params.y0, fit.params.h);
        assert!((fit.params.y0 - y0).abs() < 0.05);
        assert!((fit.params.h - h).abs() < 1.0);
    }
}
