//! What one test with the uniform virtual field says about Hill48: for the small specimen in
//! `tests/hill_plasticity.rs` and for `full_data` in `tests/published`.

use nalgebra::DMatrix;
use vfm_rust::constitutive::hardening::{Hardening, LinearHardening, SwiftHardening};
use vfm_rust::constitutive::hill_plasticity::{HillPlasticity, YieldStresses};
use vfm_rust::constitutive::{ConstitutiveModel, IdentifiableModel};
use vfm_rust::io::datasets::Measurements;
use vfm_rust::reference::cost_func::compute_residuals;
use vfm_rust::reference::optimization::{
    FreeParameters, LevenbergMarquardtOptimizer, OptimizationResult,
};
use vfm_rust::{Coords, Force, StrainInput, StrainWithIncrement, VirtualField};

pub const E: f64 = 200_000.0;
pub const NU: f64 = 0.3;

pub fn linear(y0: f64, h: f64) -> Box<dyn Hardening> {
    Box::new(LinearHardening {
        yield_stress_0: y0,
        hardening_modulus: h,
    })
}

pub fn swift(k: f64, epsilon_0: f64, n: f64) -> Box<dyn Hardening> {
    Box::new(SwiftHardening { k, epsilon_0, n })
}

pub const ANISOTROPIC: YieldStresses = YieldStresses {
    s22: 160.0,
    s33: 210.0,
    s12: 95.0,
};

pub fn model(hardening: Box<dyn Hardening>, others: YieldStresses, angle: f64) -> HillPlasticity {
    HillPlasticity::new(E, NU, hardening, others, angle).unwrap()
}

/// A test without its force.
pub struct Data {
    pub strain: StrainInput,
    pub coords: Coords,
    pub fields: Vec<VirtualField>,
    pub ntime: usize,
}

impl From<Measurements> for Data {
    fn from(measurements: Measurements) -> Self {
        Self {
            fields: vec![measurements.uniform_field()],
            ntime: measurements.strain.ntime(),
            strain: StrainInput::StrainWithIncrement(StrainWithIncrement::from_time_series(
                measurements.strain,
            )),
            coords: measurements.coords,
        }
    }
}

/// Force which balances the internal work at the parameters of `model`.
pub fn synthetic_force(d: &Data, model: &HillPlasticity) -> Force {
    let zero = Force::new(d.ntime);
    let stress = model.calc_stress(&d.strain);
    Force::from_vec(compute_residuals(&stress, &d.fields, &d.coords.area, &zero))
}

/// Change of force per unit relative change of each parameter, in N.
pub fn jacobian(
    d: &Data,
    hardening: Box<dyn Hardening>,
    others: YieldStresses,
    angle: f64,
) -> DMatrix<f64> {
    const STEP: f64 = 1e-4;
    let mut model = model(hardening, others, angle);
    let params = model.get_parameters();
    let mut out = DMatrix::zeros(d.ntime, params.len());
    for j in 0..params.len() {
        let mut side = |sign: f64| {
            let mut p = params.clone();
            p[j] *= 1.0 + sign * STEP;
            model.set_parameters(&p).unwrap();
            nalgebra::DVector::from_vec(synthetic_force(d, &model).values)
        };
        let column = (side(1.0) - side(-1.0)) / (2.0 * STEP);
        out.set_column(j, &column);
    }
    out
}

/// How well the parameters are determined.
pub struct Conditioning {
    /// In N per unit relative change of the parameters.
    pub singular_values: Vec<f64>,
    /// Relative parameter errors for independent force noise of 1 N.
    pub deviation: Vec<f64>,
}

pub fn conditioning(names: &[&str], jacobian: &DMatrix<f64>) -> Conditioning {
    let n = names.len();
    let svd = jacobian.clone().svd(false, true);
    let v_t = svd.v_t.unwrap();
    let singular_values: Vec<f64> = svd.singular_values.iter().copied().collect();
    let covariance = |i: usize, j: usize| -> f64 {
        (0..n)
            .map(|k| v_t[(k, i)] * v_t[(k, j)] / singular_values[k].powi(2))
            .sum()
    };
    let deviation: Vec<f64> = (0..n).map(|i| covariance(i, i).sqrt()).collect();
    let percent: Vec<f64> = deviation.iter().map(|d| 100.0 * d).collect();
    println!("  parameters             {names:?}");
    println!("  singular values, N     {singular_values:.0?}");
    println!("  error, % per N of noise {percent:.3?}");
    let weakest: Vec<f64> = v_t.row(n - 1).iter().copied().collect();
    println!("  weakest direction      {weakest:.2?}");
    for i in 0..n {
        let row: Vec<f64> = (0..n)
            .map(|j| covariance(i, j) / (deviation[i] * deviation[j]))
            .collect();
        println!("  correlation {:3} {row:6.3?}", names[i]);
    }
    Conditioning {
        singular_values,
        deviation,
    }
}

pub const LINEAR_NAMES: [&str; 5] = ["Y0", "H", "s22", "s33", "s12"];
pub const SWIFT_NAMES: [&str; 6] = ["K", "e0", "n", "s22", "s33", "s12"];

/// Identify from `scale` times the parameters of `truth`. Gives identified over
/// true parameters.
pub fn identify(
    d: &Data,
    truth: &mut HillPlasticity,
    scale: &[f64],
    force: &Force,
) -> Option<(Vec<f64>, OptimizationResult)> {
    let expected = truth.get_parameters();
    let start: Vec<f64> = expected.iter().zip(scale).map(|(p, s)| p * s).collect();
    truth.set_parameters(&start).ok()?;
    let optimizer = LevenbergMarquardtOptimizer {
        max_iterations: 300,
        ..Default::default()
    };
    let fit = optimizer
        .optimize(truth, &d.strain, &d.fields, &d.coords, force)
        .unwrap();
    truth.set_parameters(&expected).unwrap();
    let pairs = fit.parameters.iter().zip(&expected);
    Some((pairs.map(|(a, b)| a / b).collect(), fit))
}

/// For one test at 0, 45 and 90 degrees each, and for the three together, which must
/// determine every parameter better.
pub fn one_and_three_tests(d: &Data) -> ([Conditioning; 3], Conditioning) {
    let mut stacked = DMatrix::zeros(0, 5);
    let single = [0.0, 45.0, 90.0].map(|angle| {
        println!("material angle {angle}");
        let jacobian = jacobian(d, linear(180.0, 1500.0), ANISOTROPIC, angle);
        let rows = stacked.nrows();
        let grown = std::mem::replace(&mut stacked, DMatrix::zeros(0, 5));
        stacked = grown.insert_rows(rows, jacobian.nrows(), 0.0);
        stacked
            .rows_mut(rows, jacobian.nrows())
            .copy_from(&jacobian);
        conditioning(&LINEAR_NAMES, &jacobian)
    });
    println!("all three tests together");
    let together = conditioning(&LINEAR_NAMES, &stacked);
    for (j, together) in together.deviation.iter().enumerate() {
        assert!(single.iter().all(|c| *together < c.deviation[j]));
    }
    (single, together)
}

/// Identify `[Y0, H, s12]` of a test at 45 degrees and `linear(180, 1500)`, with `s22` and
/// `s33` held at the start. Gives all five parameters and the sum of squared residuals.
pub fn identify_three_of_five(d: &Data, start: [f64; 5]) -> (Vec<f64>, f64) {
    let mut model = model(linear(180.0, 1500.0), ANISOTROPIC, 45.0);
    let force = synthetic_force(d, &model);
    model.set_parameters(&start).unwrap();
    let mut free = FreeParameters::new(&mut model, &[0, 1, 4]).unwrap();
    assert_eq!(free.identified_parameters(), [start[0], start[1], start[4]]);
    let fit = LevenbergMarquardtOptimizer::default()
        .optimize(&mut free, &d.strain, &d.fields, &d.coords, &force)
        .unwrap();
    println!("{start:?}: {:.4?}, SSR {:.1e}", fit.parameters, fit.cost);
    assert!(fit.converged);
    (model.get_parameters(), fit.cost)
}
