//! Shared by the tests: a small specimen made from a formula, and the datasets in `data/`
//! which only the checks of published numbers need.

// Every test file compiles this module for itself and uses a part of it.
#![allow(dead_code)]

pub mod data;
pub mod one_test;
pub mod sbvf;
pub mod sheet;

use std::f64::consts::PI;
use std::fs;
use std::path::Path;
use std::sync::OnceLock;

use ndarray::Array2;
use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::cost_func::compute_residuals;
use vfm_rust::datasets::{Dataset, Measurements};
use vfm_rust::fast::{Elasticity, LinearHardeningParams, SensitivityKind, SensitivityOptions};
use vfm_rust::kinematics::{
    apply_elastic_volume_change, log_strain, material_virtual_field, spatial_log_strain,
};
use vfm_rust::vfs::create_uniform_c22_virtual_field;
use vfm_rust::{
    Coords, Force, Gradient2D, GradientSeries, Tensor2D, TimeSeries, VirtualField, VirtualGradient,
};

/// Half width and half height of the specimen, in mm.
const HALF: (f64, f64) = (5.85, 13.2);
const THICKNESS: f64 = 1.5;
/// Centre and radius of the notches, one in each side.
const NOTCHES: [(f64, f64, f64); 2] = [(-5.85, 2.2, 2.6), (5.85, -3.3, 1.9)];

/// Strain and deformation gradient of a made-up tension test, without a force.
pub struct Specimen {
    pub coords: Coords,
    pub deformation: GradientSeries,
    /// `ln V`, for small strain, as in the prepared datasets.
    pub strain: TimeSeries,
}

/// 24 rows, 14 columns and 10 load steps; `tests/small_field.rs` says what is in it, and
/// `tests/small_field.py` makes the same.
pub fn specimen() -> &'static Specimen {
    static SPECIMEN: OnceLock<Specimen> = OnceLock::new();
    SPECIMEN.get_or_init(|| Specimen::new(1, 10))
}

impl Specimen {
    /// With `refine` times the rows and columns of [`specimen`], on the same area.
    ///
    /// `F = R U`: strain along y in a band across the specimen, up to 7.7%, which narrows
    /// with the load, so that points beside it unload. Contraction and shear are fractions
    /// of it which vary in space, and R changes with the load step, up to 8 degrees. There
    /// is no point in the notches and in the last columns. The displacements would not be
    /// continuous, which nothing here needs.
    pub fn new(refine: usize, steps: usize) -> Self {
        let (rows, cols) = (24 * refine, 13 * refine);
        let shape = (rows, cols + refine);
        let centre = |i: usize, n: usize| (2.0 * i as f64 + 1.0) / n as f64 - 1.0;
        let position = |(i, j): (usize, usize)| {
            let (x, y) = (HALF.0 * centre(j, cols), -HALF.1 * centre(i, rows));
            let notched = NOTCHES
                .iter()
                .any(|(cx, cy, r)| (x - cx).powi(2) + (y - cy).powi(2) < r * r);
            (j < cols && !notched).then_some((x, y))
        };
        let grid = |f: &dyn Fn(f64, f64) -> f64| {
            Array2::from_shape_fn(shape, |at| position(at).map_or(f64::NAN, |(x, y)| f(x, y)))
        };
        let time_steps = (1..=steps).map(|t| {
            let time = t as f64 / steps as f64;
            let mut out = Gradient2D::uniform(shape.0, shape.1, [f64::NAN; 4]);
            for i in 0..shape.0 {
                for j in 0..shape.1 {
                    if let Some((x, y)) = position((i, j)) {
                        out.set_point(i, j, deformation_at(x / HALF.0, y / HALF.1, time));
                    }
                }
            }
            out
        });
        let deformation = GradientSeries {
            time_steps: time_steps.collect(),
            shape,
        };
        let cell = 4.0 * HALF.0 * HALF.1 / (rows * cols) as f64;
        Self {
            // As in the real datasets, the area does not say where the specimen ends.
            coords: Coords::from_arrays(
                grid(&|x, _| x),
                grid(&|_, y| y),
                Array2::from_elem(shape, cell * THICKNESS),
            ),
            strain: spatial_log_strain(&deformation),
            deformation,
        }
    }

    pub fn ntime(&self) -> usize {
        self.strain.ntime()
    }

    /// A copy with a force, as a prepared dataset is loaded.
    pub fn measurements(&self, force: Force) -> Measurements {
        let Coords { x, y, area } = &self.coords;
        Measurements {
            strain: self.strain.clone(),
            coords: Coords::from_arrays(x.clone(), y.clone(), area.clone()),
            force,
        }
    }

    /// Row and column of the points on the specimen, in the order of the fast path.
    pub fn points(&self) -> Vec<(usize, usize)> {
        let first = &self.strain.time_steps[0];
        let points = self.strain.iter_points();
        points.filter(|&(y, x)| !first.is_nan_at(y, x)).collect()
    }

    /// Of the strain which the stress update receives.
    pub fn increments(&self, large: bool) -> TimeSeries {
        if large {
            log_strain(&self.deformation).unwrap().compute_increments()
        } else {
            self.strain.compute_increments()
        }
    }

    pub fn uniform_gradient(&self) -> VirtualGradient {
        VirtualGradient::uniform_tension(
            self.strain.shape,
            self.ntime(),
            self.coords.calc_roi_height(),
        )
    }

    pub fn uniform_field(&self) -> VirtualField {
        let (ny, nx) = self.strain.shape;
        let height = self.coords.calc_roi_height();
        create_uniform_c22_virtual_field(ny, nx, self.ntime(), self.ntime(), height)
    }

    /// Stress of the scalar reference, for large deformation with the factor J.
    pub fn stress(
        &self,
        elasticity: Elasticity,
        truth: LinearHardeningParams,
        large: bool,
    ) -> TimeSeries {
        let (e, nu) = (elasticity.youngs_modulus, elasticity.poisson_ratio);
        let model = VMPlasticity::with_linear_hardening(e, nu, truth.y0, truth.h);
        let (mut stress, _) = model.calc_stress_from_increments(&self.increments(large));
        if large {
            apply_elastic_volume_change(&mut stress, e, nu);
        }
        stress
    }

    /// Force which balances the uniform field, from the scalar reference.
    pub fn force(
        &self,
        elasticity: Elasticity,
        truth: LinearHardeningParams,
        large: bool,
    ) -> Force {
        let field = if large {
            material_virtual_field(&self.deformation, &self.uniform_gradient()).unwrap()
        } else {
            self.uniform_field()
        };
        let stress = self.stress(elasticity, truth, large);
        let zero = Force::new(self.ntime());
        // Without a force, the residual is the internal work.
        let work = compute_residuals(&stress, &[field], &self.coords.area, &zero);
        Force::from_vec(work)
    }

    /// The force with an error of up to 1%, so that no parameters balance it.
    pub fn imperfect_force(
        &self,
        elasticity: Elasticity,
        truth: LinearHardeningParams,
        large: bool,
    ) -> Force {
        let mut force = self.force(elasticity, truth, large);
        for (t, value) in force.values.iter_mut().enumerate() {
            *value *= 1.0 + 0.01 * (2.0 * t as f64).cos();
        }
        force
    }

    /// Written to `folder` as a dataset with material `like`: strain, the force which
    /// balances the uniform field and the stress behind it, and `F` for large deformation.
    pub fn as_dataset(&self, folder: &TempFolder, like: &Dataset, large: bool) -> &'static Dataset {
        let force = self.force(like.elasticity, like.truth, large);
        let mut stress = self.stress(like.elasticity, like.truth, large);
        // The scalar reference is zero outside the specimen, FE results are missing there.
        for (s, e) in stress.time_steps.iter_mut().zip(&self.strain.time_steps) {
            for (y, x) in self
                .strain
                .iter_points()
                .filter(|&(y, x)| e.is_nan_at(y, x))
            {
                s.set_point(y, x, f64::NAN, f64::NAN, f64::NAN);
            }
        }
        self.write(&folder.0, &force, large, Some(&stress));
        Box::leak(Box::new(Dataset {
            // An absolute path replaces the root of the repository.
            dir: folder.0.to_str().unwrap().to_string().leak(),
            ..*like
        }))
    }

    /// Write the specimen in the layout of a prepared dataset, with `F/` and `stress/`
    /// if there are any.
    pub fn write(
        &self,
        folder: &Path,
        force: &Force,
        with_deformation: bool,
        stress: Option<&TimeSeries>,
    ) {
        let grid = |name: String, values: &Array2<f64>| {
            let file = folder.join(name);
            fs::create_dir_all(file.parent().unwrap()).unwrap();
            let cell = |v: &f64| {
                if v.is_nan() {
                    String::new()
                } else {
                    v.to_string()
                }
            };
            let lines = values.rows().into_iter().map(|row| {
                let cells: Vec<String> = row.iter().map(cell).collect();
                cells.join(",") + "\n"
            });
            fs::write(file, lines.collect::<String>()).unwrap();
        };
        grid("X.csv".into(), &self.coords.x);
        grid("Y.csv".into(), &self.coords.y);
        grid("area.csv".into(), &self.coords.area);
        let lines: String = force.values.iter().map(|v| format!("{v}\n")).collect();
        fs::write(folder.join("FGlob.csv"), lines).unwrap();
        let tensors = |name: &str, series: &TimeSeries| {
            for (t, Tensor2D { c11, c22, c12 }) in series.time_steps.iter().enumerate() {
                grid(format!("{name}/c11/{t}.csv"), c11);
                grid(format!("{name}/c22/{t}.csv"), c22);
                grid(format!("{name}/c12/{t}.csv"), c12);
            }
        };
        tensors("strain", &self.strain);
        if let Some(stress) = stress {
            tensors("stress", stress);
        }
        if with_deformation {
            for (t, f) in self.deformation.time_steps.iter().enumerate() {
                for (name, values) in ["c11", "c12", "c21", "c22"].iter().zip(f.components()) {
                    grid(format!("F/{name}/{t}.csv"), values);
                }
            }
        }
    }
}

/// `[F11, F12, F21, F22]` at a point, `xi` and `eta` from -1 to 1, `time` up to 1.
fn deformation_at(xi: f64, eta: f64, time: f64) -> [f64; 4] {
    let load = time * time;
    let width = 0.4 - 0.22 * load;
    let band = (-((eta - 0.15 * xi) / width).powi(2)).exp();
    let e = load * (0.0004 + 0.055 * band * (1.0 + 0.4 * xi));
    let across = -e * (0.3 + 0.18 * (PI * xi).cos());
    let shear = 0.4 * e * (2.5 * xi + 4.0 * eta).sin();
    let angle = 0.12 * load * (2.0 * xi - 1.5 * eta).sin() + 0.03 * time;
    let (s, c) = angle.sin_cos();
    [
        c * (1.0 + across) - s * shear,
        c * shear - s * (1.0 + e),
        s * (1.0 + across) + c * shear,
        s * shear + c * (1.0 + e),
    ]
}

/// Sensitivity-based fields on a mesh with at least three points per element each way.
pub fn sensitivity(kind: SensitivityKind) -> SensitivityOptions {
    SensitivityOptions {
        kind,
        elements: [3, 5],
        ..Default::default()
    }
}

/// Numbers from 0 to 1, always the same.
pub fn random(seed: u64) -> impl FnMut() -> f64 {
    let mut state = seed;
    move || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1_u64 << 53) as f64
    }
}

/// Close enough to normal, with deviation 1.
pub fn normal(seed: u64) -> impl FnMut() -> f64 {
    let mut uniform = random(seed);
    move || (0..12).map(|_| uniform()).sum::<f64>() - 6.0
}

/// A folder for files of a test, removed at the end.
pub struct TempFolder(pub std::path::PathBuf);

impl TempFolder {
    pub fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("vfm_test_{}_{name}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }
}

impl Drop for TempFolder {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
