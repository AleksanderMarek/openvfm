//! Identification with the readable optimiser and the scalar reference.

mod common;

use std::sync::OnceLock;
use std::thread;

use common::specimen;
use vfm_rust::constitutive::ConstitutiveModel;
use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::fast::{Elasticity, LinearHardeningParams, LmOptions, Problem};
use vfm_rust::reference::cost_func::compute_residuals;
use vfm_rust::reference::optimization::{
    IdentificationError, LevenbergMarquardtOptimizer, OptimizationResult,
};
use vfm_rust::{Coords, Force, StrainInput, StrainWithIncrement, VirtualField};

const E: f64 = 200_000.0;
const NU: f64 = 0.3;
const STARTS: [(f64, f64); 3] = [(210.0, 1600.0), (120.0, 500.0), (350.0, 4000.0)];

struct Data {
    strain: StrainInput,
    coords: &'static Coords,
    force: Force,
    virtual_fields: Vec<VirtualField>,
}

fn data() -> &'static Data {
    static DATA: OnceLock<Data> = OnceLock::new();
    DATA.get_or_init(|| {
        let specimen = specimen();
        let truth = LinearHardeningParams {
            y0: 210.0,
            h: 1600.0,
        };
        Data {
            virtual_fields: vec![specimen.uniform_field()],
            strain: StrainInput::StrainWithIncrement(StrainWithIncrement::from_time_series(
                specimen.strain.clone(),
            )),
            coords: &specimen.coords,
            force: specimen.imperfect_force(Elasticity::new(E, NU), truth, false),
        }
    })
}

fn identify_from_all_starts(force: &Force) -> Vec<((f64, f64), OptimizationResult)> {
    let data = data();
    thread::scope(|scope| {
        let handles = STARTS.map(|(y0, h)| {
            scope.spawn(move || {
                let mut model = VMPlasticity::with_linear_hardening(E, NU, y0, h);
                let result = LevenbergMarquardtOptimizer::default()
                    .optimize(
                        &mut model,
                        &data.strain,
                        &data.virtual_fields,
                        data.coords,
                        force,
                    )
                    .unwrap();
                assert_eq!(model.get_parameters(), result.parameters);
                ((y0, h), result)
            })
        });
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    })
}

fn report(case: &str, start: (f64, f64), r: &OptimizationResult) {
    println!(
        "{case} from {start:?}: Y0={:.6} H={:.6} SSR={:.6e} solver={} stress={} {:?}",
        r.parameters[0], r.parameters[1], r.cost, r.iterations, r.stress_evaluations, r.termination
    );
}

#[test]
fn recovers_parameters_from_synthetic_forces() {
    let data = data();
    let (y0, h) = (187.0, 2345.0);
    let stress = VMPlasticity::with_linear_hardening(E, NU, y0, h).calc_stress(&data.strain);
    // With zero force the residual is the internal virtual work, and the
    // uniform field has unit virtual displacement.
    let zero = Force::new(data.force.len());
    let force = Force::from_vec(compute_residuals(
        &stress,
        &data.virtual_fields,
        &data.coords.area,
        &zero,
    ));

    for (start, r) in identify_from_all_starts(&force) {
        report("synthetic", start, &r);
        assert!(r.converged, "{start:?}: {:?}", r.termination);
        assert!(((r.parameters[0] - y0) / y0).abs() < 1e-4, "{start:?}");
        assert!(((r.parameters[1] - h) / h).abs() < 1e-4, "{start:?}");
    }
}

/// With a force which no parameters balance. `tests/published` has the numbers of
/// `full_data`.
#[test]
fn every_start_finds_the_minimum_of_the_fast_path() {
    let data = data();
    let specimen = specimen();
    let problem = Problem::small_strain(
        Elasticity::new(E, NU),
        &specimen.strain,
        &[specimen.uniform_gradient()],
        &specimen.coords.area,
        &data.force,
    )
    .unwrap();
    for ((y0, h), r) in identify_from_all_starts(&data.force) {
        let start = LinearHardeningParams { y0, h };
        let fast = problem.identify(start, &LmOptions::default()).unwrap();
        report("imperfect", (y0, h), &r);
        println!("fast: {fast:?}");
        assert!(
            r.converged && fast.converged,
            "{start:?}: {:?}",
            r.termination
        );
        // Far from an exact fit, so that this is a minimum and not a zero.
        assert!(r.cost > 1000.0);
        assert!((r.parameters[0] - fast.params.y0).abs() < 0.01);
        assert!((r.parameters[1] - fast.params.h).abs() < 0.5);
        assert!((r.cost - fast.ssr).abs() < 0.1);
    }
}

#[test]
fn rejects_an_inadmissible_start() {
    let data = data();
    let mut model = VMPlasticity::with_linear_hardening(E, NU, -10.0, 1600.0);
    let result = LevenbergMarquardtOptimizer::default().optimize(
        &mut model,
        &data.strain,
        &data.virtual_fields,
        data.coords,
        &data.force,
    );
    assert_eq!(
        result.err(),
        Some(IdentificationError::InadmissibleStart(vec![-10.0, 1600.0]))
    );
}
