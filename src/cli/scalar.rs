//! `--scalar`: the slow scalar reference, from the same starting points.

use std::error::Error;

use vfm_rust::StrainInput;
use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::fast::Fit;
use vfm_rust::models::Coords;
use vfm_rust::reference::kinematics;
use vfm_rust::reference::optimization::LevenbergMarquardtOptimizer;
use vfm_rust::vfs::create_uniform_c22_virtual_field;

use super::fit::{ReadTest, time};
use super::materials::Material;
use super::options::Options;
use super::print::{print_header, print_row};
use super::read::Kinematics;

/// Single runs: each takes seconds. For von Mises and one mechanical test.
pub(super) fn run_scalar<M: Material>(
    options: &Options,
    starts: &[M],
    test: &ReadTest,
) -> Result<(), Box<dyn Error>> {
    let (source, input) = (&test.what.source, &test.loaded.input);
    let elasticity = source.elasticity();
    let truth = source.truth().and_then(M::from_truth);
    let coords = &input.coords;
    // The reference sums over the whole grid, where its stress is zero outside the
    // specimen, so the area there, NaN from displacements, must be a number.
    let area = coords.area.mapv(|a| if a.is_finite() { a } else { 0.0 });
    let coords = &Coords::from_arrays(coords.x.clone(), coords.y.clone(), area);
    let (strain, field) = match &input.kinematics {
        Kinematics::LargeDeformation(f) => (
            kinematics::log_strain(f)?.compute_increments(),
            kinematics::material_virtual_field(f, &input.uniform_gradient())?,
        ),
        Kinematics::SmallStrain(e) => {
            let (ny, nx) = e.shape;
            let field = create_uniform_c22_virtual_field(
                ny,
                nx,
                e.ntime(),
                input.force.len(),
                coords.calc_roi_height(),
            );
            (e.compute_increments(), field)
        }
    };
    let strain = StrainInput::StrainIncr(strain);
    let fields = [field];
    let optimizer = LevenbergMarquardtOptimizer {
        volume_change: matches!(input.kinematics, Kinematics::LargeDeformation(_)),
        ..Default::default()
    };
    let unbounded = if M::default_bounds().is_some() || options.points.lower.is_some() {
        ", without bounds"
    } else {
        ""
    };
    println!("\nscalar reference, 1 thread, single run{unbounded}");
    print_header(truth);
    for &start in starts {
        let mut model = VMPlasticity::new(
            elasticity.youngs_modulus,
            elasticity.poisson_ratio,
            start.hardening(),
        )
        .with_unloading(options.unloading);
        let fit = time(1, || {
            optimizer.optimize(&mut model, &strain, &fields, coords, &input.force)
        })?;
        let mut values = start.values();
        values.as_mut().copy_from_slice(&fit.result.parameters);
        let result = Fit {
            params: M::from_values(values),
            ssr: fit.result.cost,
            evaluations: fit.result.stress_evaluations,
            field_updates: 0,
            converged: fit.result.converged,
        };
        print_row(start, &result, truth, None, (fit.min, fit.median));
    }
    Ok(())
}
