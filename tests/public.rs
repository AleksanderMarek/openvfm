//! Checks on the public dataset, for everybody. No test needs other data.
//!
//! ```sh
//! python3 scripts/dataset/download.py
//! VFM_REQUIRE_DATA=1 cargo test --release --test public
//! ```
//!
//! There are three kinds. The fast code is compared with something independent on a whole
//! mechanical test: the scalar reference, FE results, or the Python version of the virtual
//! fields. With exact strain, the program must find the parameters which made the data.
//! With noisy data, it must give the numbers which we published: that checks the program and
//! says nothing about how accurate they are.
//!
//! Without the dataset the checks are skipped, which cargo counts as passed; the skipped ones
//! are printed, and `VFM_REQUIRE_DATA=1` makes them an error.
//!
//! `VFM_MEASURED=<file>` writes every measured value to that file as CSV, see [`record`].

mod common;

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::{Mutex, OnceLock, PoisonError};

use common::sbvf::Reference;
use ndarray::{Array2, s};
use openvfm::constitutive::hardening::{Hardening, LudwikHardening};
use openvfm::constitutive::hill_plasticity::HillPlasticity;
use openvfm::constitutive::vm_plasticity::VMPlasticity;
use openvfm::constitutive::yld2000::{Yld2000, Yld2000Plasticity};
use openvfm::fast::{
    Backend, Elasticity, FastModel, HillParams, LinearHardeningParams, LmOptions, LudwikParams,
    PackedStrain, Parameters, Problem, StressHistory, YieldStresses, Yld2000Params,
};
use openvfm::io::datasets::{Measurements, coords_and_force, deformation_from_folder};
use openvfm::reference::cost_func::compute_residuals;
use openvfm::reference::kinematics::{
    Polar, apply_elastic_volume_change, log_strain, material_virtual_field, spatial_log_strain,
};
use openvfm::reference::optimization::LevenbergMarquardtOptimizer;
use openvfm::strain::bending::Bending;
use openvfm::strain::displacement::Displacements;
use openvfm::strain::local_fit::{FitOptions, LocalFit, fitted_fields};
use openvfm::strain::modes::Modes;
use openvfm::vfs::create_uniform_c22_virtual_field;
use openvfm::{
    Coords, Gradient2D, GradientSeries, StrainInput, Tensor2D, TimeSeries, VirtualGradient,
};

const DATASET: &str = "vfm_dataset_1.0";
/// Set to 1 to make a missing dataset an error.
const REQUIRE: &str = "VFM_REQUIRE_DATA";
/// The path of the file for the measured values.
const MEASURED: &str = "VFM_MEASURED";

fn folder(name: &str) -> PathBuf {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("data");
    data.join(DATASET).join(name)
}

/// Past the capture of the test harness, which hides what a passing test prints. In one
/// piece, since other tests print at the same time.
fn say(text: &str) {
    let _ = std::io::stderr().write_all(format!("{text}\n").as_bytes());
}

/// What a measured value is held to.
#[derive(Clone, Copy)]
enum Limit {
    Below(f64),
    /// A published number, and how far the value may be from it.
    Near(f64, f64),
    Unlimited,
}

/// Prints the value and, if [`MEASURED`] is set, writes it to that file. True if the value
/// is within the limit. Call it before the assertion, so that a value which fails is in the
/// file too.
///
/// The name is that of the check, a colon, and that of the value. CI compares the values of
/// two runs by name (`.github/scripts/measured_table.py`), so a name appears only once.
fn record(name: &str, value: f64, unit: &str, limit: Limit) -> bool {
    println!("{name}: {value} {unit}");
    if let Some(file) = std::env::var_os(MEASURED).filter(|f| !f.is_empty()) {
        write_row(Path::new(&file), name, value, unit, limit);
    }
    match limit {
        Limit::Below(limit) => value < limit,
        Limit::Near(target, tolerance) => (value - target).abs() < tolerance,
        Limit::Unlimited => true,
    }
}

/// Writes the whole file again, with the checks in alphabetical order and the values of one
/// check in the order of the code. The order is then the same in every run, although the
/// tests run in parallel.
fn write_row(file: &Path, name: &str, value: f64, unit: &str, limit: Limit) {
    static ROWS: Mutex<Vec<(String, String)>> = Mutex::new(Vec::new());
    let (limit, target) = match limit {
        Limit::Below(limit) => (format!("{limit:e}"), String::new()),
        Limit::Near(target, tolerance) => (format!("{tolerance:e}"), target.to_string()),
        Limit::Unlimited => Default::default(),
    };
    let check = name.split(':').next().unwrap().to_string();
    // Names have commas, but no quotation marks.
    let row = format!("\"{name}\",{value:e},{unit},{limit},{target}\n");
    let mut rows = ROWS.lock().unwrap_or_else(PoisonError::into_inner);
    rows.push((check, row));
    rows.sort_by(|a, b| a.0.cmp(&b.0));
    let text: String = rows.iter().map(|(_, row)| row.as_str()).collect();
    std::fs::write(file, format!("name,value,unit,limit,target\n{text}")).unwrap();
}

/// Whether a part of the dataset is there. The parts can be downloaded one by one.
fn available(part: &str) -> bool {
    let required = std::env::var(REQUIRE).is_ok_and(|v| !v.is_empty() && v != "0");
    let there = folder(part).is_dir();
    assert!(
        there || !required,
        "no data/{DATASET}/{part}, and {REQUIRE} is set"
    );
    there
}

/// A test for every line, which runs the function of that name if its part of the dataset is
/// there.
macro_rules! checks {
    ($($name:ident needs $part:literal;)+) => {
        mod check {
            $(
                #[test]
                fn $name() {
                    if super::available($part) {
                        super::$name();
                    } else {
                        super::say(concat!("SKIPPED ", stringify!($name)));
                    }
                }
            )+
        }

        #[test]
        fn count_of_skipped_checks() {
            let there = [$(available($part)),+];
            let count = there.len();
            let skipped = there.iter().filter(|&&t| !t).count();
            say(&if skipped == 0 {
                format!("All {count} checks on the public dataset run.")
            } else {
                format!(
                    "SKIPPED {skipped} of {count} checks on the public dataset: data/{DATASET} \
                     is missing or not complete. scripts/dataset/download.py fetches it; \
                     {REQUIRE}=1 makes this an error."
                )
            });
        }
    };
}

checks! {
    stored_strain_is_ln_v_of_f needs "von_mises";
    fe_stress_balances_the_force needs "von_mises";
    stress_update_gives_the_fe_stress needs "von_mises";
    fast_stress_is_that_of_the_scalar_reference needs "von_mises";
    both_optimisers_find_the_same_minimum needs "von_mises";
    sensitivity_fields_match_the_python_version needs "von_mises";
    exact_strain_gives_the_true_flow_curve needs "von_mises";
    displacements_give_the_published_f_and_areas needs "von_mises";
    noisy_von_mises_gives_the_published_flow_curves needs "von_mises";
    three_noisy_yld2000_tests_give_the_published_material needs "yld2000";
    displacements_give_the_same_material_as_f needs "yld2000";
}

const E: f64 = 200_000.0;
const NU: f64 = 0.3;
const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: E,
    poisson_ratio: NU,
};
const TRUTH: LudwikParams = LudwikParams {
    y0: 174.0,
    k: 504.0,
    n: 0.51,
};

fn scalar_law(law: LudwikParams) -> Box<dyn Hardening> {
    Box::new(LudwikHardening {
        yield_stress_0: law.y0,
        hardening_modulus: law.k,
        n: law.n,
    })
}

// ------------------------------------------------------- exact fields, with the library

/// `von_mises/exact`.
struct Exact {
    /// With `ln V` as stored, computed by the FE scripts in Python.
    data: Measurements,
    f: GradientSeries,
    /// Cauchy stress of CalculiX, turned from x and y to the material frame of the solver.
    fe_stress: TimeSeries,
}

fn exact() -> &'static Exact {
    static DATA: OnceLock<Exact> = OnceLock::new();
    DATA.get_or_init(|| {
        let folder = folder("von_mises/exact");
        let data = Measurements::from_strain(&folder).unwrap();
        let f = deformation_from_folder(&folder, &data.coords, &data.force).unwrap();
        let mut fe_stress = TimeSeries::from_folder(&folder.join("stress")).unwrap();
        for (stress, f) in fe_stress.time_steps.iter_mut().zip(&f.time_steps) {
            for (y, x) in data.strain.iter_points() {
                if stress.is_nan_at(y, x) {
                    continue;
                }
                // R' s R
                let Polar { cos, sin, .. } = Polar::new(f.at_point(y, x)).unwrap();
                let (s11, s22, s12) = stress.at_point(y, x);
                let (cc, ss, cs) = (cos * cos, sin * sin, cos * sin);
                stress.set_point(
                    y,
                    x,
                    cc * s11 + ss * s22 + 2.0 * cs * s12,
                    ss * s11 + cc * s22 - 2.0 * cs * s12,
                    cs * (s22 - s11) + (cc - ss) * s12,
                );
            }
        }
        Exact { data, f, fe_stress }
    })
}

/// Zero where there is no specimen, because the sums of the scalar reference go over the
/// whole grid.
fn or_zero(grid: &Array2<f64>) -> Array2<f64> {
    grid.mapv(|v| if v.is_nan() { 0.0 } else { v })
}

/// The dataset stores 7 significant digits, so each component of F is off by up to 5e-7.
/// `c12` as engineering shear, a wrong frame or a transposed F would be off by up to 1e-2.
fn stored_strain_is_ln_v_of_f() {
    let Exact { data, f, .. } = exact();
    let mut worst = 0.0_f64;
    let found = spatial_log_strain(f);
    for (a, b) in found.time_steps.iter().zip(&data.strain.time_steps) {
        for (y, x) in found.iter_points().filter(|&(y, x)| !b.is_nan_at(y, x)) {
            let (a, b) = (a.at_point(y, x), b.at_point(y, x));
            for error in [a.0 - b.0, a.1 - b.1, a.2 - b.2] {
                assert!(error.is_finite());
                worst = worst.max(error.abs());
            }
        }
    }
    // Two components of F at most act on one of ln V.
    assert!(record(
        "exact strain, stored ln V against ln V of F: largest difference",
        worst,
        "",
        Limit::Below(1e-6),
    ));
}

/// Virtual work without any material model: kinematics, areas, height and units.
///
/// The smallest part of it which must be seen is the elastic volume change J, which adds up
/// to 0.07% to the force here. The limit is a seventh of that. Rounding to 7 digits is far
/// below it, so what is left is the sum over points in place of an integral.
fn fe_stress_balances_the_force() {
    let Exact { data, f, fe_stress } = exact();
    let field = material_virtual_field(f, &data.uniform_gradient()).unwrap();
    let steps = fe_stress.time_steps.iter();
    let mut stress = TimeSeries {
        time_steps: steps
            .map(|s| Tensor2D::from_components(or_zero(&s.c11), or_zero(&s.c22), or_zero(&s.c12)))
            .collect(),
        shape: fe_stress.shape,
    };
    apply_elastic_volume_change(&mut stress, E, NU);
    let (area, force) = (or_zero(&data.coords.area), &data.force);
    let residuals = compute_residuals(&stress, &[field], &area, force);
    let errors = residuals.iter().zip(&force.values);
    let worst = errors.fold(0.0_f64, |m, (r, f)| m.max((100.0 * r / f).abs()));
    assert!(record(
        "force balance of the FE stress: largest error of the force",
        worst,
        "%",
        Limit::Below(0.01),
    ));
}

/// At the true parameters, further than two thicknesses (3 mm) from the notches, which are
/// 73% of the points. Closer to them the FE model, as thick as the sheet, is not in plane
/// stress, and stress is interpolated where it is steepest: up to 62 MPa off.
fn stress_update_gives_the_fe_stress() {
    const NOTCH_CENTRE: f64 = 22.5; // on both sides, at y = 0
    const NOTCH_RADIUS: f64 = 11.0;
    let Exact { data, f, fe_stress } = exact();
    let increments = log_strain(f).unwrap().compute_increments();
    let packed = PackedStrain::from_increments(&increments).unwrap();
    let mut history = StressHistory::for_strain(&packed);
    let model = FastModel::new(ELASTICITY, TRUTH).unwrap();
    model.stress_into(&packed, &mut history).unwrap();
    let ours = history.to_time_series(&packed);

    let mises = |(a, b, c): (f64, f64, f64)| (a * a + b * b - a * b + 3.0 * c * c).sqrt();
    let (mut components, mut equivalent, mut count) = (0.0, 0.0, 0);
    for (a, e) in ours.time_steps.iter().zip(&fe_stress.time_steps) {
        for (y, x) in ours.iter_points().filter(|&(y, x)| !e.is_nan_at(y, x)) {
            let at = data.coords.at_point(y, x);
            if (at.0.abs() - NOTCH_CENTRE).hypot(at.1) < NOTCH_RADIUS + 3.0 {
                continue;
            }
            let (a, e) = (a.at_point(y, x), e.at_point(y, x));
            let errors = [a.0 - e.0, a.1 - e.1, a.2 - e.2];
            components += errors.iter().map(|v| v * v).sum::<f64>();
            equivalent += (mises(a) - mises(e)).powi(2);
            count += 1;
        }
    }
    assert!(count > 900_000);
    let components = (components / f64::from(3 * count)).sqrt();
    let equivalent = (equivalent / f64::from(count)).sqrt();
    // The size of the load steps alone moves the components by 0.3 MPa RMS: the difference
    // between fits of all steps and of every second one, which for a method of first order
    // is the error left with all. The limit allows as much again for the FE model.
    let components_fine = record(
        "stress update against the FE stress: RMS error of the components",
        components,
        "MPa",
        Limit::Below(0.6),
    );
    // The equivalent stress follows from the flow curve and hardly depends on the steps. An
    // error of 0.2% of Y0 is what the flow curve below may have.
    let equivalent_fine = record(
        "stress update against the FE stress: RMS error of the equivalent stress",
        equivalent,
        "MPa",
        Limit::Below(0.002 * TRUTH.y0),
    );
    assert!(components_fine && equivalent_fine);
}

/// Every `stride`-th row and column: `ln V`, F, and coordinates with the area of all points
/// which are left out added, so that force and stress have about the right ratio.
fn thinned(stride: usize) -> (TimeSeries, GradientSeries, Coords) {
    let Exact { data, f, .. } = exact();
    let thin = |a: &Array2<f64>| a.slice(s![..;stride, ..;stride]).to_owned();
    let strain = data.strain.time_steps.iter();
    let strain =
        strain.map(|e| Tensor2D::from_components(thin(&e.c11), thin(&e.c22), thin(&e.c12)));
    let gradients = f.time_steps.iter().map(|f| Gradient2D {
        c11: thin(&f.c11),
        c12: thin(&f.c12),
        c21: thin(&f.c21),
        c22: thin(&f.c22),
    });
    let area = or_zero(&thin(&data.coords.area)) * (stride * stride) as f64;
    let coords = Coords::from_arrays(thin(&data.coords.x), thin(&data.coords.y), area);
    let shape = coords.shape();
    let strain = TimeSeries {
        time_steps: strain.collect(),
        shape,
    };
    let f = GradientSeries {
        time_steps: gradients.collect(),
        shape,
    };
    (strain, f, coords)
}

/// On every kernel. The strain increments are stored as `f32`, which rounds one of 0.006, the
/// largest here, by up to 2.3e-10. E times that is 5e-5 MPa, and two components add up.
fn assert_same_stress<M: Parameters>(
    name: &str,
    params: M,
    packed: &PackedStrain,
    increments: &TimeSeries,
    (expected, expected_peeq): (TimeSeries, Array2<f64>),
) {
    let first = &increments.time_steps[0];
    let points = increments.iter_points();
    let points: Vec<_> = points.filter(|&(y, x)| !first.is_nan_at(y, x)).collect();
    assert_eq!(points.len(), packed.len());
    // Both regimes must be present for the comparison to mean anything.
    let yielded = points.iter().filter(|&&at| expected_peeq[at] > 0.0).count();
    assert!(yielded > points.len() / 2 && yielded < points.len());

    let mut history = StressHistory::for_strain(packed);
    // The largest errors of stress and plastic strain, of AVX-512 apart from the others.
    let (mut common, mut wide) = ([0.0_f64; 2], [0.0_f64; 2]);
    for backend in [Backend::Avx512, Backend::Avx2, Backend::Portable] {
        if !backend.is_available() {
            continue;
        }
        let model = FastModel::new(ELASTICITY, params).unwrap();
        let model = model.with_backend(backend);
        model.stress_into(packed, &mut history).unwrap();
        let [stress, peeq] = if backend == Backend::Avx512 {
            &mut wide
        } else {
            &mut common
        };
        for (i, (found, &(y, x))) in model.plastic_strain(packed).iter().zip(&points).enumerate() {
            *peeq = peeq.max((found - expected_peeq[(y, x)]).abs());
            for (t, expected) in expected.time_steps.iter().enumerate() {
                let (a, e) = (history.at(i, t), expected.at_point(y, x));
                for error in [a.0 - e.0, a.1 - e.1, a.2 - e.2] {
                    assert!(error.is_finite());
                    *stress = stress.max(error.abs());
                }
            }
        }
    }
    println!("{name}: {yielded} points yield");
    // AVX2 and the portable kernel are recorded together, since every machine of CI has
    // both. Not every one has AVX-512, and a value which comes and goes with the machine
    // cannot be compared between runs. It is recorded only if it fails.
    let check = format!("fast stress against the scalar reference, {name}");
    let limits = [("stress", "MPa", 1e-4), ("plastic strain", "", 1e-8)];
    let mut fine = true;
    for (i, (of, unit, limit)) in limits.into_iter().enumerate() {
        let value = format!("{check}: largest error of {of}");
        fine &= record(&value, common[i], unit, Limit::Below(limit));
        if wide[i] >= limit {
            let value = format!("{value} with AVX-512");
            fine &= record(&value, wide[i], unit, Limit::Below(limit));
        }
    }
    assert!(fine);
}

/// Von Mises at every point, with the kernel for linear hardening and the one for all other
/// laws. The anisotropic criteria, whose reference is slow, at every fourth row and column.
fn fast_stress_is_that_of_the_scalar_reference() {
    let increments = log_strain(&exact().f).unwrap().compute_increments();
    let packed = PackedStrain::from_increments(&increments).unwrap();
    // The strain of the dataset does not depend on the law which it is tried with.
    let linear = LinearHardeningParams {
        y0: 210.0,
        h: 1600.0,
    };
    let expected = VMPlasticity::with_linear_hardening(E, NU, linear.y0, linear.h)
        .calc_stress_from_increments(&increments);
    assert_same_stress("linear", linear, &packed, &increments, expected);
    let expected =
        VMPlasticity::new(E, NU, scalar_law(TRUTH)).calc_stress_from_increments(&increments);
    assert_same_stress("Ludwik", TRUTH, &packed, &increments, expected);

    const ANGLE: f64 = 30.0;
    let (_, f, _) = thinned(4);
    let increments = log_strain(&f).unwrap().compute_increments();
    let packed = PackedStrain::from_increments(&increments).unwrap();
    let packed = packed.with_material_angle(ANGLE).unwrap();
    let yield_stresses = YieldStresses {
        s22: 160.0,
        s33: 210.0,
        s12: 95.0,
    };
    let expected = HillPlasticity::new(E, NU, scalar_law(TRUTH), yield_stresses, ANGLE)
        .unwrap()
        .calc_stress_from_increments(&increments);
    let hill = HillParams {
        hardening: TRUTH,
        yield_stresses,
    };
    assert_same_stress("Hill48", hill, &packed, &increments, expected);
    let alphas = [1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010];
    let criterion = Yld2000::new(alphas, 6.0).unwrap();
    let expected = Yld2000Plasticity::new(E, NU, scalar_law(TRUTH), criterion, ANGLE)
        .unwrap()
        .calc_stress_from_increments(&increments);
    let yld2000 = Yld2000Params::<_, 6> {
        hardening: TRUTH,
        alphas,
    };
    assert_same_stress("Yld2000-2D", yld2000, &packed, &increments, expected);
}

/// The fast optimiser with exact derivatives against the scalar reference with its own
/// optimiser and differences. Neither formulation gives the truth: small strain is wrong for
/// strains this large, and every fourth row and column balances the force only roughly. So
/// this is a minimum with residuals, which both must find.
fn both_optimisers_find_the_same_minimum() {
    let (strain, f, coords) = thinned(4);
    let (area, force) = (&coords.area, &exact().data.force);
    let height = exact().data.coords.calc_roi_height();
    let field = VirtualGradient::uniform_tension(f.shape, f.ntime(), height);
    let fields = std::slice::from_ref(&field);
    let start = LudwikParams {
        y0: 200.0,
        k: 600.0,
        n: 0.6,
    };
    let (rows, columns, steps) = (f.shape.0, f.shape.1, f.ntime());
    for (name, large, increments, scalar_field, problem) in [
        (
            "small strain",
            false,
            strain.compute_increments(),
            create_uniform_c22_virtual_field(rows, columns, steps, steps, height),
            Problem::small_strain(ELASTICITY, &strain, fields, area, force),
        ),
        (
            "large deformation",
            true,
            log_strain(&f).unwrap().compute_increments(),
            material_virtual_field(&f, &field).unwrap(),
            Problem::large_deformation(ELASTICITY, &f, fields, area, force),
        ),
    ] {
        let mut model = VMPlasticity::new(E, NU, scalar_law(start));
        let optimiser = LevenbergMarquardtOptimizer {
            volume_change: large,
            ..Default::default()
        };
        let strain = StrainInput::StrainIncr(increments);
        let scalar = optimiser
            .optimize(&mut model, &strain, &[scalar_field], &coords, force)
            .unwrap();
        let lm = LmOptions::default();
        let fast = problem.unwrap().identify(start, &lm).unwrap();
        println!(
            "{name}: scalar {:?} {}, fast {fast:?}",
            scalar.parameters, scalar.cost
        );
        assert!(scalar.converged && fast.converged);
        assert!(fast.ssr > 100.0);
        // Both stop when a step changes the parameters by about 1e-6.
        let found = [fast.params.y0, fast.params.k, fast.params.n, fast.ssr];
        let expected = scalar.parameters.iter().chain([&scalar.cost]);
        let worst = found.iter().zip(expected).fold(0.0_f64, |largest, (a, b)| {
            let difference = (a / b - 1.0).abs();
            assert!(difference.is_finite(), "{name}: {a} instead of {b}");
            largest.max(difference)
        });
        assert!(record(
            &format!(
                "fast optimiser against the scalar reference, {name}: \
                 largest relative difference of parameters and residuals"
            ),
            worst,
            "",
            Limit::Below(1e-5),
        ));
    }
}

/// On exact data almost any virtual field gives the true parameters, so only this shows that
/// the fields are right. `tests/sensitivity_fields.rs` and `tests/hill_fast.rs` do the same
/// on a small specimen, for small strain and Hill48 too. Here some elements of the virtual
/// mesh lie in the notches, so singular values are dropped, and hardening is a power law.
fn sensitivity_fields_match_the_python_version() {
    let Exact { data, f, .. } = exact();
    let reference = Reference::parse(include_str!("fixtures/sbvf_public_large.csv"));
    let (coords, fields) = (&data.coords, [data.uniform_gradient()]);
    let mut problem =
        Problem::large_deformation(ELASTICITY, f, &fields, &coords.area, &data.force).unwrap();
    let errors = reference.compare(&mut problem, coords, ELASTICITY, TRUTH, [10, 10], &[12, 49]);
    // The fixture has 7 digits. Nodes of nearly empty elements are the least certain.
    let fine = [
        ("nodal displacements", errors.nodal, 1e-5),
        ("residual scales", errors.scale, 1e-6),
        ("internal virtual work", errors.work, 1e-6),
        ("edge displacements", errors.edge, 1e-6),
    ]
    .map(|(of, error, limit)| {
        let name = format!("SBVFs against the Python version: largest relative error of {of}");
        record(&name, error, "", Limit::Below(limit))
    });
    assert_eq!(fine, [true; 4]);
}

// ----------------------------------------------------------------------- noisy fields

/// F and areas from the displacements, point by point, against those of the dataset, which
/// this program made. The noise of F is 5e-5, far above these limits.
fn displacements_give_the_published_f_and_areas() {
    let folder = folder("von_mises/noisy");
    let measured = Displacements::from_folder(&folder).unwrap();
    let (coords, force) = coords_and_force(&folder).unwrap();
    let published = deformation_from_folder(&folder, &coords, &force).unwrap();
    let options = FitOptions {
        fit: LocalFit::linear(2.65),
        modes: Modes::All,
        trim: None,
        bending: Bending::default(),
    };
    let (found, _) = fitted_fields(&measured, 1.5, &options).unwrap();
    let largest = |a: &Array2<f64>, b: &Array2<f64>, error: fn(f64, f64) -> f64| {
        assert_eq!(a.dim(), b.dim());
        a.iter().zip(b).fold(0.0_f64, |largest, (&a, &b)| {
            assert_eq!(a.is_nan(), b.is_nan());
            if a.is_nan() {
                largest
            } else {
                largest.max(error(a, b).abs())
            }
        })
    };
    let mut worst = 0.0_f64;
    let steps = &found.deformation.time_steps;
    assert_eq!(steps.len(), published.time_steps.len());
    for (a, b) in steps.iter().zip(&published.time_steps) {
        for (a, b) in a.components().iter().zip(b.components()) {
            worst = worst.max(largest(a, b, |a, b| a - b));
        }
    }
    let area = largest(&found.coords.area, &coords.area, |a, b| a / b - 1.0);
    // Everything is rounded to 7 digits: F by 5e-7, displacements by 5e-7 mm and coordinates
    // by 5e-6 mm. The slope of a plane fit of sigma 2.65 points of 0.182 mm is at most 1.7
    // per mm times an error of all points: 8e-7 from the displacements, and 1.7e-6 from the
    // coordinates at a strain of 0.2.
    let f_fine = record(
        "F and areas from the displacements: largest error of F",
        worst,
        "",
        Limit::Below(3e-6),
    );
    // At an edge a cell is as wide as the distance to its one neighbour, 1e-5 of 0.182 mm
    // off, and there are two sides.
    let area_fine = record(
        "F and areas from the displacements: largest relative error of the areas",
        area,
        "",
        Limit::Below(1.1e-4),
    );
    assert!(f_fine && area_fine);
}

// --------------------------------------------------------------------- the command line

fn output(folder: &str, options: &str) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_vfm"))
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .arg(format!("data/{DATASET}/{folder}"))
        .args("--hardening ludwik --repeats 1".split(' '))
        .args(options.split(' '))
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{folder} {options}: {stderr}");
    String::from_utf8(out.stdout).unwrap()
}
/// Y0, K and n from the first start.
fn ludwik(folder: &str, fields: &str) -> [f64; 3] {
    let text = output(folder, &format!("--fields {fields}"));
    let start = "300, 1000, 0.6";
    let row = text.lines().find(|l| l.starts_with(start)).unwrap();
    assert!(!row.contains("NOT CONVERGED"), "{row}");
    let values = row[start.len()..].split_whitespace();
    let mut values = values.filter(|w| !w.ends_with('%'));
    [(); 3].map(|()| values.next().unwrap().parse().unwrap())
}

/// Largest difference of two flow curves in %, for plastic strains of 0.001 to 0.18.
fn difference(a: [f64; 3], b: [f64; 3]) -> f64 {
    let stress = |[y0, k, n]: [f64; 3], p: f64| y0 + k * p.powf(n);
    (1..=180)
        .map(|i| f64::from(i) * 1e-3)
        .map(|p| 100.0 * (stress(a, p) / stress(b, p) - 1.0).abs())
        .fold(0.0, f64::max)
}

/// The error is that of the load steps: with every second one left out (`--check-steps`)
/// the curve changes by about 0.1%, and the error of stress falls in proportion to the
/// steps, so about as much is left with all of them. The limit is twice that. Incremental
/// fields follow the change of stress in a single step and feel its size more: their limit
/// is that of the demonstrator for exact F, which was set before its first identification.
fn exact_strain_gives_the_true_flow_curve() {
    let fine = [
        ("uniform", "uniform virtual field", 0.2),
        ("total", "SBVFs", 0.2),
        ("incremental", "incremental SBVFs", 0.5),
    ]
    .map(|(fields, of, limit)| {
        let found = ludwik("von_mises/exact", fields);
        let error = difference(found, [TRUTH.y0, TRUTH.k, TRUTH.n]);
        println!("{fields}: {found:?}");
        let name = format!("flow curve from exact strain, {of}: largest error");
        record(&name, error, "%", Limit::Below(limit))
    });
    assert_eq!(fine, [true; 3]);
}

/// Published numbers: these check the program and not the accuracy.
fn noisy_von_mises_gives_the_published_flow_curves() {
    let fine = [
        (
            "uniform",
            "uniform virtual field",
            [173.711, 500.541, 0.51101],
        ),
        ("total", "SBVFs", [174.019, 502.464, 0.51198]),
    ]
    .map(|(fields, of, published)| {
        let found = ludwik("von_mises/noisy", fields);
        let check = format!("flow curve from noisy von Mises data, {of}");
        for (name, value, unit) in [
            ("Y0", found[0], "MPa"),
            ("K", found[1], "MPa"),
            ("n", found[2], ""),
        ] {
            record(&format!("{check}: {name}"), value, unit, Limit::Unlimited);
        }
        let name = format!("{check}: largest change from the published curve");
        record(&name, difference(found, published), "%", Limit::Below(0.01))
    });
    assert_eq!(fine, [true; 2]);
}

/// Of the three tests together: yield stress at a plastic strain of 0.002 and r at 0, 45
/// and 90 degrees to the rolling direction, and the equibiaxial yield stress. `from` says
/// which data they were identified from.
fn assert_published_material(text: &str, from: &str) {
    let row = |name: &str| -> Vec<f64> {
        let mut rows = text.lines().filter(|l| l.split(' ').next() == Some(name));
        let values = rows.next().unwrap().split_whitespace().skip(1);
        values.map(|v| v.parse().unwrap()).collect()
    };
    let check = format!("noisy Yld2000-2D data, from {from}");
    let near = |name: &str, value: f64, unit: &str, published: f64, tolerance: f64| {
        let limit = Limit::Near(published, tolerance);
        record(&format!("{check}: {name}"), value, unit, limit)
    };
    let mut fine = Vec::new();
    for (angle, stress, r) in [
        ("0", 195.83, 1.840),
        ("45", 203.53, 1.374),
        ("90", 197.73, 2.036),
    ] {
        let found = row(angle);
        let name = format!("yield stress at {angle} degrees");
        fine.push(near(&name, found[1], "MPa", stress, 0.03));
        let name = format!("r-value at {angle} degrees");
        fine.push(near(&name, found[2], "", r, 0.003));
    }
    let found = row("equibiaxial")[1];
    fine.push(near("equibiaxial yield stress", found, "MPa", 221.43, 0.03));
    assert!(fine.iter().all(|&f| f), "{check}: {fine:?}");
}

/// The part after the list of the tests, which are named by an angle too.
fn result(text: &str) -> &str {
    &text[text
        .find("tension, by the angle")
        .expect("table of tension")..]
}

/// Published numbers of three mechanical tests: these check the program and not the accuracy.
fn three_noisy_yld2000_tests_give_the_published_material() {
    let text = output("yld2000", "--yield yld2000 --fields total");
    assert!(
        text.contains("6 of 6 starting points lead to the best minimum, 6 converged"),
        "{text}"
    );
    assert_published_material(result(&text), "F");
}

fn displacements_give_the_same_material_as_f() {
    let text = output(
        "yld2000",
        "--yield yld2000 --fields total --from displacements \
         --start 300,1000,0.6,1,1,1,1,1,1,1",
    );
    assert_published_material(result(&text), "displacements");
}
