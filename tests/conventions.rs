//! The conventions of `docs/conventions.md`, with the numbers of its worked examples.
//! Nothing here needs `data/`.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use nalgebra::Matrix2;
use ndarray::Array2;
use vfm_rust::constitutive::hardening::{Hardening, LinearHardening, VoceHardening};
use vfm_rust::constitutive::hill_plasticity::{HillPlasticity, YieldStresses};
use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::constitutive::yld2000::{Yld2000, Yld2000Plasticity};
use vfm_rust::fast::{
    Elasticity, FastModel, HillParams, LinearHardeningParams, LudwikParams, PackedStrain,
    Parameters, Problem, SensitivityFields, SensitivityKind, SensitivityOptions, StressHistory,
    SwiftParams, Unloading, Yld2000Params, Yld2000Rolling,
};
use vfm_rust::reference::cost_func::compute_residuals;
use vfm_rust::reference::kinematics::{log_strain, material_virtual_field, spatial_log_strain};
use vfm_rust::strain::displacement::{Displacements, GradientOptions, specimen_fields};
use vfm_rust::{
    Coords, Force, Gradient2D, GradientSeries, Tensor2D, TimeSeries, VirtualField, VirtualGradient,
};

const E: f64 = 200_000.0;
const NU: f64 = 0.3;
const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: E,
    poisson_ratio: NU,
};
/// Never yields here.
const STRONG: LinearHardeningParams = LinearHardeningParams {
    y0: 1000.0,
    h: 1000.0,
};
/// Of the examples for Hill48: Y0 = 180 along the rolling direction.
const LAW: LinearHardeningParams = LinearHardeningParams {
    y0: 180.0,
    h: 1500.0,
};
const OTHERS: YieldStresses = YieldStresses {
    s22: 160.0,
    s33: 210.0,
    s12: 95.0,
};
const HILL: HillParams<LinearHardeningParams> = HillParams {
    hardening: LAW,
    yield_stresses: OTHERS,
};
const DC04: [f64; 8] = [1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010];

type Tensor = (f64, f64, f64);

#[track_caller]
fn near(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual} instead of {expected}"
    );
}

#[track_caller]
fn near_all(actual: Tensor, expected: Tensor, tolerance: f64) {
    near(actual.0, expected.0, tolerance);
    near(actual.1, expected.1, tolerance);
    near(actual.2, expected.2, tolerance);
}

/// Total strain of one point at every load step.
fn history(steps: &[Tensor]) -> TimeSeries {
    let mut out = TimeSeries::new(1, 1, steps.len());
    for (step, &(a, b, c)) in out.time_steps.iter_mut().zip(steps) {
        step.set_point(0, 0, a, b, c);
    }
    out
}

fn gradients(shape: (usize, usize), components: [f64; 4]) -> GradientSeries {
    GradientSeries {
        time_steps: vec![Gradient2D::uniform(shape.0, shape.1, components)],
        shape,
    }
}

fn hardening(law: LinearHardeningParams) -> Box<dyn Hardening> {
    Box::new(LinearHardening {
        yield_stress_0: law.y0,
        hardening_modulus: law.h,
    })
}

fn hill(angle: f64) -> HillPlasticity {
    HillPlasticity::new(E, NU, hardening(LAW), OTHERS, angle).unwrap()
}

fn yld2000(law: LinearHardeningParams, angle: f64) -> Yld2000Plasticity {
    let criterion = Yld2000::new(DC04, 6.0).unwrap();
    Yld2000Plasticity::new(E, NU, hardening(law), criterion, angle).unwrap()
}

/// Stress after the last step and plastic strain of one point, in the fast path.
fn fast<M: Parameters>(params: M, strain: &TimeSeries, angle: f64) -> (Tensor, f64) {
    let packed = PackedStrain::from_strain(strain).unwrap();
    let packed = packed.with_material_angle(angle).unwrap();
    let model = FastModel::new(ELASTICITY, params).unwrap();
    let mut stress = StressHistory::for_strain(&packed);
    model.stress_into(&packed, &mut stress).unwrap();
    let last = strain.ntime() - 1;
    (stress.at(0, last), model.plastic_strain(&packed)[0])
}

fn last((stress, peeq): (TimeSeries, Array2<f64>)) -> (Tensor, f64) {
    let step = stress.time_steps.last().unwrap();
    (step.at_point(0, 0), peeq[[0, 0]])
}

// ------------------------------------------------------------------------- shear

/// Tensor shear 0.001 gives E / (1 + nu) x 0.001 = 153.846 MPa in every model.
#[test]
fn strain_c12_is_tensor_shear() {
    let strain = history(&[(0.0, 0.0, 0.001)]);
    let expected = (0.0, 0.0, 153.846);
    let check = |stress: Tensor| near_all(stress, expected, 1e-3);

    let mises = VMPlasticity::with_linear_hardening(E, NU, STRONG.y0, STRONG.h);
    check(last(mises.calc_stress_from_increments(&strain)).0);
    let isotropic = YieldStresses::isotropic(STRONG.y0);
    let model = HillPlasticity::new(E, NU, hardening(STRONG), isotropic, 0.0).unwrap();
    check(last(model.calc_stress_from_increments(&strain)).0);
    let model = yld2000(STRONG, 0.0);
    check(last(model.calc_stress_from_increments(&strain)).0);

    check(fast(STRONG, &strain, 0.0).0);
    let hill = HillParams {
        hardening: STRONG,
        yield_stresses: isotropic,
    };
    check(fast(hill, &strain, 0.0).0);
    let yld = Yld2000Params::<_, 6> {
        hardening: STRONG,
        alphas: DC04,
    };
    check(fast(yld, &strain, 0.0).0);
}

/// The work of s12 is s12 (G12 + G21), or 2 s12 W12 with a virtual strain.
#[test]
fn shear_work_counts_both_components() {
    let strain = history(&[(0.0, 0.0, 0.001)]);
    let area = Array2::ones((1, 1));
    let force = Force::from_vec(vec![0.0]);
    let expected = 153.846 * (0.01 + 0.03);
    let gradient = VirtualGradient {
        gradient: gradients((1, 1), [0.0, 0.01, 0.03, 0.0]),
        displacement: vec![0.0],
    };
    let problem = Problem::small_strain(ELASTICITY, &strain, &[gradient], &area, &force).unwrap();
    let work = problem.evaluate(STRONG).unwrap().residuals[0];
    near(work, expected, 1e-4);

    let field = VirtualField {
        strain: history(&[(0.0, 0.0, 0.02)]),
        displacement: vec![0.0],
    };
    let fields = [field];
    let problem = Problem::new(ELASTICITY, &strain, &fields, &area, &force).unwrap();
    near(
        problem.evaluate(STRONG).unwrap().residuals[0],
        expected,
        1e-4,
    );
    let stress = history(&[(0.0, 0.0, 153.846)]);
    let work = compute_residuals(&stress, &fields, &area, &force)[0];
    near(work, expected, 1e-4);
}

// ------------------------------------------------------------------------ frames

/// F = R U: 200 MPa of tension along y, then a turn of 30 degrees counter-clockwise.
fn turned_tension() -> GradientSeries {
    let (sin, cos) = 30_f64.to_radians().sin_cos();
    let r = Matrix2::new(cos, -sin, sin, cos);
    let f = r * Matrix2::new((-0.0003_f64).exp(), 0.0, 0.0, 0.001_f64.exp());
    gradients((1, 1), [f.m11, f.m12, f.m21, f.m22])
}

#[test]
fn large_deformation_strain_is_ln_u_and_small_strain_ln_v() {
    let f = turned_tension();
    let u = log_strain(&f).unwrap().time_steps[0].at_point(0, 0);
    near_all(u, (-0.0003, 0.001, 0.0), 1e-12);
    let v = spatial_log_strain(&f).time_steps[0].at_point(0, 0);
    near_all(v, (0.000025, 0.000675, -0.000563), 1e-6);
}

/// Each component of G in turn: its work is the component of P = J sigma F^-T with the
/// same indices. The MATLAB original has P12 and P21 the other way round.
#[test]
fn stress_is_in_the_material_frame_and_work_is_first_piola_kirchhoff() {
    let f = turned_tension();
    let packed = PackedStrain::from_deformation(&f).unwrap();
    let mut stress = StressHistory::for_strain(&packed);
    let model = FastModel::new(ELASTICITY, STRONG).unwrap();
    model.stress_into(&packed, &mut stress).unwrap();
    near_all(stress.at(0, 0), (0.0, 200.0, 0.0), 1e-3);

    let area = Array2::ones((1, 1));
    let force = Force::from_vec(vec![0.0]);
    let piola = [0.0, -99.940, 0.0, 173.101];
    for (component, expected) in piola.into_iter().enumerate() {
        let mut g = [0.0; 4];
        g[component] = 1.0;
        let field = VirtualGradient {
            gradient: gradients((1, 1), g),
            displacement: vec![0.0],
        };
        let fields = std::slice::from_ref(&field);
        let problem = Problem::large_deformation(ELASTICITY, &f, fields, &area, &force).unwrap();
        near(
            problem.evaluate(STRONG).unwrap().residuals[0],
            expected,
            1e-3,
        );
        // The scalar reference, whose stress lacks the factor J = 1.0004.
        let mapped = [material_virtual_field(&f, &field).unwrap()];
        let stress = history(&[(0.0, 200.0, 0.0)]);
        let work = compute_residuals(&stress, &mapped, &area, &force)[0];
        near(1.000_400_08 * work, expected, 1e-3);
    }
}

// ---------------------------------------------------------------- material angle

/// Whether `stress`, elastic so far, yields. Both paths must agree, and report the
/// stress in specimen axes.
fn yields(stress: Tensor, angle: f64) -> bool {
    let (s11, s22, s12) = stress;
    let strain = history(&[(
        (s11 - NU * s22) / E,
        (s22 - NU * s11) / E,
        (1.0 + NU) * s12 / E,
    )]);
    let (scalar, peeq) = last(hill(angle).calc_stress_from_increments(&strain));
    let (packed, fast_peeq) = fast(HILL, &strain, angle);
    assert_eq!(peeq > 0.0, fast_peeq > 0.0);
    near_all(packed, scalar, 1e-3);
    if peeq == 0.0 {
        near_all(scalar, stress, 1e-9);
    }
    peeq > 0.0
}

/// Tension is along y. Rolling direction along x at 0 degrees, along y at 90.
#[test]
fn material_angle_runs_from_x_to_the_rolling_direction() {
    for (angle, expected) in [
        (0.0, 160.0),
        (30.0, 167.09),
        (45.0, 173.11),
        (60.0, 177.56),
        (90.0, 180.0),
    ] {
        assert!(!yields((0.0, 0.9999 * expected, 0.0), angle), "{angle}");
        assert!(yields((0.0, 1.0001 * expected, 0.0), angle), "{angle}");
    }
}

/// Rolling direction 30 degrees from x towards y: tension along it yields at Y0, and
/// tension along its mirror image, 60 degrees away, does not.
#[test]
fn material_angle_is_positive_from_x_towards_y() {
    let (sin, cos) = 30_f64.to_radians().sin_cos();
    let along = |stress: f64, side: f64| {
        (
            stress * cos * cos,
            stress * sin * sin,
            stress * side * sin * cos,
        )
    };
    for (side, expected) in [(1.0, 180.0), (-1.0, 167.09)] {
        assert!(!yields(along(0.9999 * expected, side), 30.0));
        assert!(yields(along(1.0001 * expected, side), 30.0));
    }
}

/// `yield_stress_ratio` takes the angle from the rolling direction to the load, which is
/// 90 degrees minus the material angle of a specimen pulled along y.
#[test]
fn yield_stress_against_angle_counts_from_the_rolling_direction() {
    let criterion = Yld2000::new(DC04, 6.0).unwrap();
    for angle in [0.0, 30.0, 90.0] {
        let expected = LAW.y0 * criterion.yield_stress_ratio(90.0 - angle);
        for (factor, plastic) in [(0.9999, false), (1.0001, true)] {
            let stress = factor * expected;
            let strain = history(&[(-NU * stress / E, stress / E, 0.0)]);
            let peeq = last(yld2000(LAW, angle).calc_stress_from_increments(&strain)).1;
            assert_eq!(peeq > 0.0, plastic, "{angle}");
            let params = Yld2000Params::<_, 6> {
                hardening: LAW,
                alphas: DC04,
            };
            assert_eq!(fast(params, &strain, angle).1 > 0.0, plastic, "{angle}");
        }
    }
}

// -------------------------------------------------------------------- parameters

/// Tension along the transverse direction to p = 0.01: 173.333 MPa and an axial plastic
/// strain of 0.01125, since s : dep = Y dp.
#[test]
fn plastic_strain_is_work_conjugate_to_the_flow_curve() {
    let (stress, axial, lateral) = (173.3333, 0.01125, -0.006804);
    let strain = history(&[(lateral - NU * stress / E, axial + stress / E, 0.0)]);
    for ((s, p), tolerance) in [
        (last(hill(0.0).calc_stress_from_increments(&strain)), 1e-6),
        (fast(HILL, &strain, 0.0), 1e-6),
    ] {
        near_all(s, (0.0, stress, 0.0), 0.02);
        near(p, 0.01, tolerance);
    }
}

#[test]
fn parameters_have_a_fixed_order() {
    type Linear = LinearHardeningParams;
    assert_eq!(Linear::NAMES, ["Y0", "H"]);
    let names = HillParams::<Linear>::NAMES;
    assert_eq!(names, ["Y0", "H", "s22", "s33", "s12"]);
    let names = HillParams::<SwiftParams>::NAMES;
    assert_eq!(names, ["K", "e0", "n", "s22", "s33", "s12"]);
    let names = HillParams::<LudwikParams>::NAMES;
    assert_eq!(names, ["Y0", "K", "n", "s22", "s33", "s12"]);
    assert_eq!(HILL.values(), [180.0, 1500.0, 160.0, 210.0, 95.0]);
    assert_eq!(hill(0.0).get_parameters(), HILL.values());
    // The alphas from 1 to 8, or from 2 where alpha_1 follows from the others.
    assert_eq!(Yld2000Params::<Linear, 6>::NAMES.len(), 2 + 8);
    assert_eq!(Yld2000Rolling::<Linear, 6>::NAMES.len(), 2 + 7);
}

/// The second parameter of Voce hardening is the final yield stress, not the increase.
#[test]
fn voce_hardening_saturates_at_its_second_parameter() {
    let law = VoceHardening {
        yield_stress_0: 200.0,
        yield_stress_inf: 300.0,
        c: 10.0,
    };
    assert_eq!(law.get_parameters(), [200.0, 300.0, 10.0]);
    near(law.yield_stress(0.0).0, 200.0, 1e-12);
    near(law.yield_stress(10.0).0, 300.0, 1e-9);
}

// ----------------------------------------------------- virtual work and residuals

/// 6 columns and 10 rows, 0.5 mm apart, with `Y` against or along the rows.
fn coordinates(downwards: f64, thickness: f64) -> Coords {
    let mut coords = Coords::new(10, 6);
    for (row, col) in (0..10).flat_map(|r| (0..6).map(move |c| (r, c))) {
        let y = downwards * 0.5 * row as f64;
        coords.set_point(row, col, 0.5 * col as f64, y);
    }
    coords.area.fill(0.25 * thickness);
    coords
}

/// 200 MPa on 3 mm x 1.5 mm is 900 N. With 890 N measured the residual is +10 N.
#[test]
fn residual_is_internal_minus_external_work_in_newtons() {
    for downwards in [1.0, -1.0] {
        let coords = coordinates(downwards, 1.5);
        // From edge to edge of the cells, not from point to point.
        near(coords.calc_roi_height(), 5.0, 1e-12);
        let mut strain = TimeSeries::new(10, 6, 1);
        strain.time_steps[0].c11.fill(-0.0003);
        strain.time_steps[0].c22.fill(0.001);
        let field = VirtualGradient::uniform_tension((10, 6), 1, coords.calc_roi_height());
        assert_eq!(field.displacement, [1.0]);
        let force = Force::from_vec(vec![890.0]);
        let problem =
            Problem::small_strain(ELASTICITY, &strain, &[field], &coords.area, &force).unwrap();
        let evaluation = problem.evaluate(STRONG).unwrap();
        near(evaluation.residuals[0], 10.0, 1e-3);
        near(evaluation.ssr(), 100.0, 0.02);
    }
}

/// Twice the thickness and force: 4 times the SSR in N², but the same scaled SSR.
#[test]
fn only_the_ssr_of_unscaled_fields_has_a_unit() {
    let mut strain = TimeSeries::new(10, 6, 6);
    for (t, step) in strain.time_steps.iter_mut().enumerate() {
        for (row, col) in (0..10).flat_map(|r| (0..6).map(move |c| (r, c))) {
            let e = 0.0005 * (t + 1) as f64 * (1.0 + 0.1 * col as f64 + 0.02 * row as f64);
            step.set_point(row, col, -0.4 * e, e, 0.1 * e);
        }
    }
    let evaluate = |factor: f64, pull: f64, scaled: bool| {
        let coords = coordinates(-1.0, 1.5 * factor);
        let force = Force::from_vec(vec![pull * factor; 6]);
        let height = coords.calc_roi_height();
        let field = VirtualGradient::uniform_tension((10, 6), 6, height);
        let mut problem =
            Problem::small_strain(ELASTICITY, &strain, &[field], &coords.area, &force).unwrap();
        let options = SensitivityOptions {
            kind: SensitivityKind::Total,
            elements: [2, 3],
            ..Default::default()
        };
        let mut fields = SensitivityFields::new(&problem, &coords, options).unwrap();
        if scaled {
            problem.update_sensitivity_fields(&mut fields, LAW).unwrap();
        }
        let edge = [0, 1].map(|k| {
            let displacement = fields.to_gradient(k, &coords).displacement[5];
            fields.scale(k) * displacement
        });
        (problem.evaluate(LAW).unwrap(), edge)
    };
    for (scaled, ratio) in [(false, 4.0), (true, 1.0)] {
        let (once, twice) = (
            evaluate(1.0, 700.0, scaled).0,
            evaluate(2.0, 700.0, scaled).0,
        );
        assert!(once.ssr() > 0.0);
        near(twice.ssr() / once.ssr(), ratio, 1e-5);
    }
    // Scaled residuals are internal minus external work too: scale x (IVW - F u).
    let ((with, edge), (without, _)) = (evaluate(1.0, 700.0, true), evaluate(1.0, 0.0, true));
    for (k, edge) in edge.into_iter().enumerate() {
        assert!(edge.abs() > 0.0);
        let change = with.residuals[5 * 2 + k] - without.residuals[5 * 2 + k];
        near(change / (-700.0 * edge), 1.0, 1e-6);
    }
}

#[test]
fn elastic_steps_are_taken_as_measured_by_default() {
    assert_eq!(Unloading::default(), Unloading::Elastic);
}

// -------------------------------------------------------------------- data files

/// A folder which is removed again.
struct Folder(PathBuf);

impl Folder {
    fn new(name: &str) -> Self {
        let id = std::process::id();
        let dir = std::env::temp_dir().join(format!("vfm_conventions_{id}_{name}"));
        fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }

    fn write(&self, name: &str, text: &str) {
        let file = self.0.join(name);
        fs::create_dir_all(file.parent().unwrap()).unwrap();
        fs::write(file, text).unwrap();
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// Files are numbered from 0 and read as numbers: 10 comes after 9. Step 0 is already
/// loaded, and its increment starts from zero strain.
#[test]
fn step_0_is_the_first_loaded_state() {
    let folder = Folder::new("steps");
    for t in 0..12 {
        let value = format!("{}\n", t + 1);
        for name in ["strain/c11", "strain/c22", "strain/c12", "Ux", "Uy"] {
            folder.write(&format!("{name}/{t}.csv"), &value);
        }
        for name in ["c11", "c12", "c21", "c22"] {
            folder.write(&format!("F/{name}/{t}.csv"), &value);
        }
    }
    folder.write("X.csv", "0\n");
    folder.write("Y.csv", "0\n");
    let strain = TimeSeries::from_folder(&folder.0.join("strain")).unwrap();
    let f = GradientSeries::from_folder(&folder.0.join("F")).unwrap();
    let u = Displacements::from_folder(&folder.0).unwrap();
    assert_eq!((strain.ntime(), f.ntime(), u.steps.len()), (12, 12, 12));
    let increments = strain.compute_increments();
    for t in 0..12 {
        let value = (t + 1) as f64;
        assert_eq!(strain.at_time(t).c22[[0, 0]], value);
        assert_eq!(f.time_steps[t].c22[[0, 0]], value);
        assert_eq!(u.steps[t].1[[0, 0]], value);
        assert_eq!(increments.at_time(t).c22[[0, 0]], 1.0);
    }
    // The fast path starts from zero as well.
    let once = history(&[(-0.0003, 0.001, 0.0)]);
    near_all(fast(STRONG, &once, 0.0).0, (0.0, 200.0, 0.0), 1e-3);
}

/// Rows of a file are rows of the grid. Empty cells and NaN are not measured, and a
/// point is used only if it is measured at every load step.
#[test]
fn a_point_missing_at_any_step_is_left_out() {
    let folder = Folder::new("missing");
    for name in ["c11", "c22", "c12"] {
        folder.write(
            &format!("{name}/0.csv"),
            "0.001,,0.003\n0.004,0.005,0.006\n",
        );
        folder.write(&format!("{name}/1.csv"), "0.001,,0.003\n0.004,0.005,NaN\n");
    }
    let strain = TimeSeries::from_folder(&folder.0).unwrap();
    assert_eq!(strain.shape, (2, 3));
    assert_eq!(strain.at_time(0).c11[[1, 0]], 0.004);
    let packed = PackedStrain::from_strain(&strain).unwrap();
    assert_eq!(packed.len(), 4);
    let model = FastModel::new(ELASTICITY, STRONG).unwrap();
    let mut stress = StressHistory::for_strain(&packed);
    model.stress_into(&packed, &mut stress).unwrap();
    // Left out is zero stress, not NaN.
    let first: &Tensor2D = &stress.to_time_series(&packed).time_steps[0];
    assert_eq!(first.at_point(0, 1), (0.0, 0.0, 0.0));
    assert_eq!(first.at_point(1, 2), (0.0, 0.0, 0.0));
    assert!(first.at_point(1, 1).1 > 0.0);
}

/// Small strain from displacements is ln V. A specimen pulled along y and turned by 30
/// degrees then has s22 = 0.75 sigma, with ln U it would be sigma.
#[test]
fn small_strain_from_displacements_is_ln_v() {
    let folder = Folder::new("turned");
    let (ny, nx, pitch, thickness) = (15, 9, 0.5, 2.0);
    let (y0, h) = (250.0, 2000.0);
    let grid = |value: &dyn Fn(f64, f64) -> f64| -> String {
        let row = |row: usize| {
            let y = pitch * (ny - 1 - row) as f64;
            let cells: Vec<String> = (0..nx)
                .map(|col| value(pitch * col as f64, y).to_string())
                .collect();
            cells.join(",") + "\n"
        };
        (0..ny).map(row).collect()
    };
    folder.write("X.csv", &grid(&|x, _| x));
    folder.write("Y.csv", &grid(&|_, y| y));
    let (sin, cos) = 30_f64.to_radians().sin_cos();
    let mut force = String::new();
    let loads = [100.0, 200.0, 260.0, 280.0, 300.0, 320.0_f64];
    for (t, stress) in loads.into_iter().enumerate() {
        let plastic = (stress - y0).max(0.0) / h;
        let across = (-NU * stress / E - 0.5 * plastic).exp();
        let along = (stress / E + plastic).exp();
        let ux = grid(&|x, y| cos * across * x - sin * along * y - x);
        let uy = grid(&|x, y| sin * across * x + cos * along * y - y);
        folder.write(&format!("Ux/{t}.csv"), &ux);
        folder.write(&format!("Uy/{t}.csv"), &uy);
        let section = nx as f64 * pitch * thickness;
        force += &format!("{}\n", 0.75 * stress * section);
    }
    folder.write("FGlob.csv", &force);
    let (found_y0, found_h) = identify(&folder.0);
    near(found_y0, y0, 0.1);
    near(found_h, h, 5.0);
}

/// W is positive towards the cameras. A sheet 1.5 mm thick, bent about x with the middle
/// further from them than the ends (`w,22` = +0.001 / mm), is compressed by 0.00075 along
/// y on the face they see, and not strained in its middle. A twist `w,12` goes to both
/// shear components.
#[test]
fn w_is_positive_towards_the_cameras_and_bending_is_removed() {
    let grid = |value: &dyn Fn(f64, f64) -> f64| {
        Array2::from_shape_fn((21, 15), |(row, col)| {
            value(0.5 * (col as f64 - 7.0), 0.5 * (10.0 - row as f64))
        })
    };
    // In-plane displacement of a face on the side of positive W is -(t / 2) grad w.
    let (k22, k12, thickness) = (1e-3, 2e-4, 1.5);
    let half = 0.5 * thickness;
    let mut measured = Displacements {
        x: grid(&|x, _| x),
        y: grid(&|_, y| y),
        steps: vec![(
            grid(&|_, y| -half * k12 * y),
            grid(&|x, y| -half * (k12 * x + k22 * y)),
        )],
        uz: Some(vec![grid(&|x, y| 0.5 * k22 * y * y + k12 * x * y)]),
    };
    let options = GradientOptions::default();
    let mut deformation = |keep: bool| {
        if keep {
            measured.uz = None;
        }
        let fields = specimen_fields(&measured, thickness, &options).unwrap();
        fields.deformation.time_steps[0].at_point(4, 5)
    };
    // J of the face takes the thickness as 0.075% too large.
    for (found, expected) in deformation(false).into_iter().zip([1.0, 0.0, 0.0, 1.0]) {
        near(found, expected, 1e-6);
    }
    let face = deformation(true);
    for (found, expected) in face.into_iter().zip([1.0, -0.00015, -0.00015, 0.99925]) {
        near(found, expected, 1e-12);
    }
}

/// `(Y0, H)` from the command line with small strain.
fn identify(folder: &Path) -> (f64, f64) {
    let out = Command::new(env!("CARGO_BIN_EXE_vfm_rust"))
        .arg(folder)
        .args(["--youngs-modulus", "200000", "--poisson-ratio", "0.3"])
        .args(["--thickness", "2", "--formulation", "small"])
        .args(["--start", "210,1600", "--repeats", "1", "--threads", "2"])
        .output()
        .unwrap();
    let error = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{error}");
    let text = String::from_utf8(out.stdout).unwrap();
    let row = text.lines().find(|l| l.starts_with("210, 1600")).unwrap();
    assert!(!row.contains("NOT CONVERGED"), "{row}");
    let mut numbers = row.split_whitespace().skip(2).map(|w| w.parse().unwrap());
    (numbers.next().unwrap(), numbers.next().unwrap())
}
