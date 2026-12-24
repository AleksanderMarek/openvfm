//! A notched sheet whose displacements follow from a formula, with their exact gradient:
//! for tests which start from displacements, as DIC gives them.

use std::fs;
use std::path::Path;

use ndarray::{Array2, s};
use vfm_rust::fast::{Elasticity, LinearHardeningParams};
use vfm_rust::reference::kinematics::spatial_log_strain;
use vfm_rust::strain::displacement::{Displacements, Trim};
use vfm_rust::{Coords, Force, Gradient2D, GradientSeries, VirtualGradient};

use super::Specimen;

pub const THICKNESS: f64 = 1.5;
pub const PITCH: f64 = 0.2;
pub const SHAPE: (usize, usize) = (60, 36);
pub const STEPS: usize = 20;
/// Of the round notch in the left side, at half height.
const NOTCH: f64 = 1.5;

pub struct Sheet {
    pub measured: Displacements,
    /// NaN outside the sheet, like the displacements.
    pub gradient: GradientSeries,
}

/// Position of a point in mm, y from the middle and upwards, so against the rows.
fn place((row, col): (usize, usize)) -> (f64, f64) {
    let middle = 0.5 * (SHAPE.0 - 1) as f64;
    (PITCH * (col as f64 + 0.5), PITCH * (middle - row as f64))
}

fn outside(at: (usize, usize)) -> bool {
    let (x, y) = place(at);
    x.hypot(y) < NOTCH
}

/// Displacement at a point and its exact gradient, `[F11, F12, F21, F22]`.
///
/// Tension along y in a band across the sheet at the notch, 3 mm wide to each side and
/// strongest there, with contraction; then the sheet turns by up to 3 degrees.
fn motion(x: f64, y: f64, load: f64) -> ((f64, f64), [f64; 4]) {
    const WIDTH: f64 = 3.0;
    const FAR: f64 = 0.002;
    const NEAR: f64 = 0.03;
    const DECAY: f64 = 2.5;
    let (tanh, over) = ((y / WIDTH).tanh(), (y / WIDTH).cosh().powi(-2));
    let decay = (-x / DECAY).exp();
    // Rise towards the notch, its integral from 0 and its derivative along x.
    let rise = 1.0 + 0.8 * decay;
    let integral = x + 0.8 * DECAY * (1.0 - decay);
    let slope = -0.8 / DECAY * decay;
    let across = -0.4 * load;

    let ux = across * (FAR * x + NEAR * over * integral);
    let uy = load * (FAR * y + NEAR * WIDTH * tanh * rise);
    let f = [
        1.0 + across * (FAR + NEAR * over * rise),
        across * NEAR * integral * -2.0 * over * tanh / WIDTH,
        load * NEAR * WIDTH * tanh * slope,
        1.0 + load * (FAR + NEAR * over * rise),
    ];
    let (sin, cos) = (3.0 * load).to_radians().sin_cos();
    let (px, py) = (x + ux, y + uy);
    (
        (cos * px - sin * py - x, sin * px + cos * py - y),
        [
            cos * f[0] - sin * f[2],
            cos * f[1] - sin * f[3],
            sin * f[0] + cos * f[2],
            sin * f[1] + cos * f[3],
        ],
    )
}

pub fn sheet() -> Sheet {
    let grid = |value: &dyn Fn(f64, f64) -> f64| {
        Array2::from_shape_fn(SHAPE, |at| {
            let (x, y) = place(at);
            if outside(at) { f64::NAN } else { value(x, y) }
        })
    };
    let load = |t: usize| (t + 1) as f64 / STEPS as f64;
    let displacement = |t: usize| {
        (
            grid(&|x, y| motion(x, y, load(t)).0.0),
            grid(&|x, y| motion(x, y, load(t)).0.1),
        )
    };
    let gradient = |t: usize| {
        let of = |k: usize| grid(&move |x, y| motion(x, y, load(t)).1[k]);
        Gradient2D {
            c11: of(0),
            c12: of(1),
            c21: of(2),
            c22: of(3),
        }
    };
    Sheet {
        measured: Displacements {
            x: grid(&|x, _| x),
            y: grid(&|_, y| y),
            steps: (0..STEPS).map(displacement).collect(),
            uz: None,
        },
        gradient: GradientSeries {
            time_steps: (0..STEPS).map(gradient).collect(),
            shape: SHAPE,
        },
    }
}

impl Sheet {
    /// The part in `trim` with the exact gradient, and every point the area of a full cell.
    pub fn exact(&self, trim: &Trim) -> Specimen {
        let cut = |a: &Array2<f64>| a.slice(s![trim.rows.clone(), trim.cols.clone()]).to_owned();
        let steps = self.gradient.time_steps.iter().map(|f| Gradient2D {
            c11: cut(&f.c11),
            c12: cut(&f.c12),
            c21: cut(&f.c21),
            c22: cut(&f.c22),
        });
        let x = cut(&self.measured.x);
        let shape = x.dim();
        let deformation = GradientSeries {
            time_steps: steps.collect(),
            shape,
        };
        // Also outside, as in the prepared datasets.
        let area = Array2::from_elem(shape, PITCH * PITCH * THICKNESS);
        Specimen {
            coords: Coords::from_arrays(x, cut(&self.measured.y), area),
            strain: spatial_log_strain(&deformation),
            deformation,
        }
    }

    /// Force which balances the uniform field over the part in `trim`: from the exact
    /// gradient and the scalar reference, for large deformation.
    pub fn force(
        &self,
        trim: &Trim,
        elasticity: Elasticity,
        truth: LinearHardeningParams,
    ) -> Force {
        self.exact(trim).force(elasticity, truth, true)
    }

    /// Written in the layout of raw DIC displacements.
    pub fn write(&self, folder: &Path, force: &Force) {
        let grid = |name: String, values: &Array2<f64>| {
            let file = folder.join(name);
            fs::create_dir_all(file.parent().unwrap()).unwrap();
            let cell = |v: &f64| match v.is_nan() {
                true => String::new(),
                false => v.to_string(),
            };
            let lines = values.rows().into_iter().map(|row| {
                let cells: Vec<String> = row.iter().map(cell).collect();
                cells.join(",") + "\n"
            });
            fs::write(file, lines.collect::<String>()).unwrap();
        };
        grid("X.csv".into(), &self.measured.x);
        grid("Y.csv".into(), &self.measured.y);
        for (t, (ux, uy)) in self.measured.steps.iter().enumerate() {
            grid(format!("Ux/{t}.csv"), ux);
            grid(format!("Uy/{t}.csv"), uy);
        }
        let lines: String = force.values.iter().map(|v| format!("{v}\n")).collect();
        fs::write(folder.join("FGlob.csv"), lines).unwrap();
    }
}

/// The uniform field of the points with these coordinates.
pub fn uniform(coords: &Coords) -> VirtualGradient {
    VirtualGradient::uniform_tension(coords.shape(), STEPS, coords.calc_roi_height())
}
