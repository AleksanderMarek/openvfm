use std::path::Path;
use std::sync::OnceLock;
use std::thread;

use vfm_rust::constitutive::ConstitutiveModel;
use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::cost_func::compute_residuals;
use vfm_rust::models::{Coords, TimeSeries};
use vfm_rust::optimization::{
    IdentificationError, LevenbergMarquardtOptimizer, OptimizationResult,
};
use vfm_rust::vfs::create_uniform_c22_virtual_field;
use vfm_rust::{Force, StrainInput, StrainWithIncrement, VirtualField};

const E: f64 = 200_000.0;
const NU: f64 = 0.3;
const STARTS: [(f64, f64); 3] = [(210.0, 1600.0), (120.0, 500.0), (350.0, 4000.0)];

struct Data {
    strain: StrainInput,
    coords: Coords,
    force: Force,
    virtual_fields: Vec<VirtualField>,
}

fn data() -> &'static Data {
    static DATA: OnceLock<Data> = OnceLock::new();
    DATA.get_or_init(|| {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("data/full_data");
        let strain = StrainInput::StrainWithIncrement(StrainWithIncrement::from_time_series(
            TimeSeries::from_folder(&dir.join("strain")),
        ));
        let coords = Coords::from_files(
            &dir.join("X.csv"),
            &dir.join("Y.csv"),
            &dir.join("area.csv"),
        );
        let force = Force::from_csv(&dir.join("FGlob.csv"));
        let (ny, nx) = coords.shape();
        let virtual_fields = vec![create_uniform_c22_virtual_field(
            ny,
            nx,
            strain.ntime(),
            force.len(),
            coords.calc_roi_height(),
        )];
        Data {
            strain,
            coords,
            force,
            virtual_fields,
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
                        &data.coords,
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

#[test]
fn identifies_parameters_from_measured_forces() {
    for (start, r) in identify_from_all_starts(&data().force) {
        report("measured", start, &r);
        assert!(r.converged, "{start:?}: {:?}", r.termination);
        assert!((r.parameters[0] - 211.4414).abs() < 0.01, "{start:?}");
        assert!((r.parameters[1] - 1244.034).abs() < 0.5, "{start:?}");
        assert!((r.cost - 13480.1).abs() < 1.0, "{start:?}");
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
        &data.coords,
        &data.force,
    );
    assert_eq!(
        result.err(),
        Some(IdentificationError::InadmissibleStart(vec![-10.0, 1600.0]))
    );
}
