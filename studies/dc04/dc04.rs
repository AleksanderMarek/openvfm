//! Hill48 with Ludwik hardening on the author's ten measured deep-notched DC04 tests, and
//! what the fits predict of tests they have not seen. Settings and error measures are
//! those of `studies/dc04/protocol.md`; the data come from `scripts/export_data/dc04.py`.
//!
//! ```text
//! cargo run --release --example dc04 -- export
//! cargo run --release --example dc04 -- angles
//! cargo run --release --example dc04 -- lean
//! cargo run --release --example dc04 -- fit ROUTE [FIELDS] [GROUP...]
//! cargo run --release --example dc04 -- report ROUTE
//! cargo run --release --example dc04 -- edges
//! cargo run --release --example dc04 -- truth [exact|noise|sign]
//! cargo run --release --example dc04 -- fit ROUTE+ORDER [FIELDS] [GROUP...]
//! cargo run --release --example dc04 -- orders [ROWS]
//! cargo run --release --example dc04 -- bending ROUTE [FIELDS]
//! cargo run --release --example dc04 -- fit ROUTE[+ORDER][:ends8][:even|:odd|:double] [FIELDS] [GROUP...]
//! cargo run --release --example dc04 -- compare ROUTE ROUTE...
//! cargo run --release --example dc04 -- path ROUTE [FIELDS]
//! ```
//!
//! - `export` compares the new export of DN-45-3 with `data/dn45`.
//! - `angles` fits three tests with right and wrong material angles.
//! - `lean` does the same for the sign of the angle, with fixed virtual fields.
//! - ROUTE is where the deformation gradient comes from: `prepared` (the author's, at the
//!   load steps of the author's files), `raw` (DIC displacements at the same steps, with
//!   the defaults of this project), `quadratic` (as `raw`, with less bias at free edges) or
//!   `table7` (as `raw`, at the steps of the paper).
//! - `fit` identifies the groups named, or all of them, with FIELDS `total` (default),
//!   `uniform`, `manual` (the three chosen by hand in the paper) or `fixed` (sensitivity
//!   fields of an isotropic material, not updated), and stores each result in `target/dc04/ROUTE/`.
//! - `report` prints the tables from what is stored.
//! - `edges` compares the stored fits of `raw` and `quadratic`, and counts the points near
//!   free edges.
//! - `truth` identifies known materials on the strain of three of the tests, exact, with
//!   noise, or with a wrong sign of the material angle: `studies/dc04/fixed-fields.md`.
//! - `fit` with `ROUTE+4` takes bending out of F by a polynomial of order 4 for the
//!   displacement out of the plane, from `data/dc04_w` (`scripts/dic/dc04_stereo.py`), which
//!   six tests have. Plain routes keep F as measured. As controls, `ROUTE-4` reverses the
//!   sign, and `ROUTE+4thin` leaves the thinning in W. Groups with six tests: `45+60good`
//!   and `30+45+60good` (epipolar error below 1 pixel), `45+60w` and `30+45+60w` (all six).
//! - `orders` compares orders of the polynomial, without ROWS rows at each loaded end, and
//!   `bending` prints the stored fits.
//! - `:ends8` leaves out 8 rows at each loaded end, after the fit of F and the removal of
//!   bending, which use them. `:even` and `:odd` leave out every second load step, and
//!   `:double` has one more between any two, from `data/dc04_double`
//!   (`scripts/export_data/dc04.py --double`). Each is stored in a folder of its own.
//! - `compare` prints the stored fits of several routes, how far they are from those of the
//!   first, how far repeats of one angle are apart, and the force of tests not in the fit.
//! - `path` fits the residuals of ROUTE again with the stress integrated through twice as
//!   many load steps: the error which the steps make.
//!
//! `DC04_THREADS` sets the number of threads, 4 by default.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use ndarray::{Array2, s};
use vfm_rust::constitutive::hill_plasticity::HillCoefficients;
use vfm_rust::fast::{
    Bounds, Elasticity, FastError, FastModel, HillParams, LmOptions, LudwikParams, Parameters,
    Problem, SensitivityFields, SensitivityOptions, StressHistory, UpdateRule, YieldStresses,
    identify_tests, identify_tests_with_sensitivity,
};
use vfm_rust::io::datasets::DisplacementTest;
use vfm_rust::io::loaders::{read_1d_array_from_csv, read_2d_array_from_csv};
use vfm_rust::reference::kinematics::apply_elastic_volume_change;
use vfm_rust::strain::bending::{Bending, Surfaces, THINNING_SIGMA};
use vfm_rust::strain::displacement::{DeformationField, Displacements, without_ends};
use vfm_rust::strain::load_steps::{halves, select};
use vfm_rust::strain::local_fit::{
    FitOptions, LocalFit, fitted_gradient, fitted_gradient_at_edges,
};
use vfm_rust::strain::modes::{Modes, ModesFound};
use vfm_rust::{Coords, Force, Gradient2D, GradientSeries, TimeSeries, VirtualGradient};

type Failure = Box<dyn std::error::Error>;
type Hill = HillParams<LudwikParams>;

const ELASTICITY: Elasticity = Elasticity {
    youngs_modulus: 200_000.0,
    poisson_ratio: 0.3,
};
const THICKNESS: f64 = 1.5;
const STARTS: usize = 8;
/// Starts end at the same minimum if every parameter agrees within this part.
const SAME: f64 = 0.01;

/// Tests, with those which the paper left out for bending marked `false`.
const TESTS: [(&str, bool); 10] = [
    ("DN-30-1", true),
    ("DN-30-2", true),
    ("DN-30-3", false),
    ("DN-45-1", true),
    ("DN-45-2", false),
    ("DN-45-3", true),
    ("DN-45-4", true),
    ("DN-60-1", true),
    ("DN-60-2", true),
    ("DN-60-3", false),
];

/// Tests whose raw images give the displacement out of the plane.
const WITH_W: [&str; 6] = [
    "DN-30-1", "DN-30-2", "DN-45-3", "DN-45-4", "DN-60-1", "DN-60-2",
];

/// Published parameters `[Y0, K, n, s22, s33, s12]` of the 2020 paper.
const DOGBONE_YIELD: [f64; 6] = [164.0, 459.0, 0.43, 166.3, 201.2, 94.1];
const DOGBONE_LANKFORD: [f64; 6] = [164.0, 459.0, 0.43, 166.1, 201.2, 104.6];
/// Table 5: sensitivity-based fields, then the three fields chosen by hand.
const TABLE_5: [(&str, [f64; 6]); 3] = [
    ("DN-45-1", [176.4, 511.7, 0.55, 182.4, 196.3, 110.4]),
    ("DN-45-3", [174.3, 504.4, 0.51, 176.7, 190.5, 106.3]),
    ("DN-45-4", [177.7, 534.0, 0.51, 177.3, 190.0, 106.2]),
];
const TABLE_5_MANUAL: [(&str, [f64; 6]); 3] = [
    ("DN-45-1", [179.1, 525.4, 0.57, 218.4, 199.0, 109.0]),
    ("DN-45-3", [130.4, 317.0, 0.57, 229.2, 164.0, 111.8]),
    ("DN-45-4", [169.9, 480.5, 0.53, 100.0, 145.9, 115.7]),
];

fn root() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
}

/// Angle between pull and rolling direction, from the name.
fn pull(test: &str) -> f64 {
    test[3..5].parse().expect("names are DN-<angle>-<number>")
}

// ------------------------------------------------------------------------- groups

/// Sets of tests identified together.
fn groups() -> Vec<(String, Vec<&'static str>)> {
    let select = |angles: &[f64], all: bool| -> Vec<&'static str> {
        let chosen = TESTS
            .iter()
            .filter(|(t, sound)| (all || *sound) && angles.contains(&pull(t)));
        chosen.map(|(t, _)| *t).collect()
    };
    let mut out: Vec<(String, Vec<&str>)> = TESTS
        .iter()
        .map(|(t, _)| (t.to_string(), vec![*t]))
        .collect();
    for (name, angles) in [
        ("30", &[30.0][..]),
        ("45", &[45.0]),
        ("60", &[60.0]),
        ("30+45", &[30.0, 45.0]),
        ("30+60", &[30.0, 60.0]),
        ("45+60", &[45.0, 60.0]),
        ("30+45+60", &[30.0, 45.0, 60.0]),
    ] {
        out.push((name.into(), select(angles, false)));
    }
    for (name, angles) in [
        ("30all", &[30.0][..]),
        ("45all", &[45.0]),
        ("60all", &[60.0]),
        ("ten", &[30.0, 45.0, 60.0]),
    ] {
        out.push((name.into(), select(angles, true)));
    }
    out.push(("set1".into(), vec!["DN-30-2", "DN-45-3", "DN-60-2"]));
    out.push(("set2".into(), vec!["DN-30-1", "DN-45-1", "DN-60-1"]));
    // Tests with W, those with a good calibration and all.
    out.push(("45w".into(), WITH_W[2..4].to_vec()));
    out.push(("45+60good".into(), WITH_W[2..5].to_vec()));
    out.push((
        "30+45+60good".into(),
        vec!["DN-30-1", "DN-45-3", "DN-45-4", "DN-60-1"],
    ));
    out.push(("45+60w".into(), WITH_W[2..].to_vec()));
    out.push(("30+45+60w".into(), WITH_W.to_vec()));
    out
}

// --------------------------------------------------------------------------- data

#[derive(Clone, Copy, PartialEq)]
enum Route {
    Prepared,
    Raw,
    Quadratic,
    Table7,
}

impl Route {
    const ALL: [(&'static str, Self); 4] = [
        ("prepared", Self::Prepared),
        ("raw", Self::Raw),
        ("quadratic", Self::Quadratic),
        ("table7", Self::Table7),
    ];

    fn parse(name: &str) -> Result<Self, Failure> {
        let found = Self::ALL.iter().find(|(n, _)| *n == name);
        Ok(found
            .ok_or("the route is prepared, raw, quadratic or table7")?
            .1)
    }

    fn name(self) -> &'static str {
        Self::ALL
            .iter()
            .find(|(_, r)| *r == self)
            .expect("listed")
            .0
    }
}

struct Test {
    coords: Coords,
    force: Force,
    deformation: GradientSeries,
    /// Degrees from the horizontal to the rolling direction.
    material_angle: f64,
    /// Of a synthetic test: its stress, in place of the measured force.
    true_stress: Option<TimeSeries>,
}

/// Rows of a CSV file with a header.
fn table(file: &Path) -> Result<Vec<Vec<f64>>, Failure> {
    let text = std::fs::read_to_string(file).map_err(|e| format!("{}: {e}", file.display()))?;
    let row = |line: &str| line.split(',').map(str::parse).collect::<Result<_, _>>();
    Ok(text.lines().skip(1).map(row).collect::<Result<_, _>>()?)
}

/// Load steps of a test which are fitted.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
enum Steps {
    /// Those of the author's files, or of Table 7.
    #[default]
    All,
    /// Every second one, counted back from the last.
    Even,
    /// The others, and the last.
    Odd,
    /// All, and one image between any two.
    Double,
}

/// What `fit` does with the data of a test, `raw+3:ends8:odd` for example.
#[derive(Clone, Copy)]
struct Treatment {
    route: Route,
    correction: Option<Correction>,
    /// Rows to leave out at each loaded end.
    ends: usize,
    steps: Steps,
}

impl Treatment {
    fn parse(text: &str) -> Result<Self, Failure> {
        let mut parts = text.split(':');
        let (route, correction) = parse_route(parts.next().unwrap_or_default())?;
        let mut out = Self {
            route,
            correction,
            ends: 0,
            steps: Steps::All,
        };
        for part in parts {
            let steps = match part {
                "even" => Steps::Even,
                "odd" => Steps::Odd,
                "double" => Steps::Double,
                _ => {
                    let rows = part.strip_prefix("ends").and_then(|n| n.parse().ok());
                    match rows {
                        // Always written in one way, since results are stored by name.
                        Some(rows) if rows > 0 && out.ends == 0 && out.steps == Steps::All => {
                            out.ends = rows;
                            continue;
                        }
                        _ => {
                            return Err(format!(
                                "{part}: use ROUTE[:endsN][:even|:odd|:double], in this order"
                            )
                            .into());
                        }
                    }
                }
            };
            if out.steps != Steps::All {
                return Err("only one of even, odd and double".into());
            }
            out.steps = steps;
        }
        if out.steps == Steps::Double && !matches!(route, Route::Raw | Route::Quadratic) {
            return Err("twice the load steps exist for raw and quadratic only".into());
        }
        Ok(out)
    }
}

/// Folder with the data of a test, and the column of its `steps.csv` which marks the load
/// steps to use.
fn source(name: &str, route: Route, steps: Steps) -> (PathBuf, usize) {
    let data = root().join("data");
    match (route, steps) {
        (Route::Prepared, _) => (data.join("dc04").join(name), 1),
        (_, Steps::Double) => (data.join(format!("dc04_double/{name}_displacement")), 3),
        (Route::Table7, _) => (data.join(format!("dc04/{name}_displacement")), 2),
        _ => (data.join(format!("dc04/{name}_displacement")), 1),
    }
}

fn read_prepared(folder: &Path) -> Result<(Coords, Force, GradientSeries), Failure> {
    let file = |name: &str| folder.join(name);
    let coords = Coords::from_files(&file("X.csv"), &file("Y.csv"), &file("area.csv"))?;
    let force = Force::from_csv(&file("FGlob.csv"))?;
    let deformation = GradientSeries::from_folder(&file("F"))?;
    if deformation.ntime() != force.len() || deformation.shape != coords.shape() {
        return Err(format!("{}: files do not match", folder.display()).into());
    }
    Ok((coords, force, deformation))
}

/// DIC displacements and force at the load steps marked in `column` of `steps.csv`.
fn read_displacements(folder: &Path, column: usize) -> Result<(Displacements, Force), Failure> {
    let steps = table(&folder.join("steps.csv"))?;
    let use_step: Vec<bool> = steps.iter().map(|s| s[column] > 0.0).collect();
    let DisplacementTest { measured, force } = DisplacementTest::from_folder(folder)?;
    let kept = |i: &usize| use_step[*i];
    let force: Vec<f64> = (0..force.len())
        .filter(kept)
        .map(|i| force.values[i])
        .collect();
    let steps = measured.steps.into_iter().zip(&use_step);
    let measured = Displacements {
        x: measured.x,
        y: measured.y,
        steps: steps.filter(|(_, keep)| **keep).map(|(s, _)| s).collect(),
        uz: None,
    };
    Ok((measured, Force::from_vec(force)))
}

/// F by local fits of the DIC displacements, planes or with less bias at the `edges`, at
/// the load steps marked in `column` of `steps.csv`.
fn read_raw(
    folder: &Path,
    column: usize,
    edges: bool,
) -> Result<(Coords, Force, GradientSeries), Failure> {
    let (measured, force) = read_displacements(folder, column)?;
    let (field, _) = if edges {
        fitted_gradient_at_edges(&measured, 2.65, Modes::All, None)?
    } else {
        let options = FitOptions {
            fit: LocalFit::linear(2.65),
            modes: Modes::All,
            trim: None,
            bending: Bending::Keep,
        };
        fitted_gradient(&measured, &options)?
    };
    let area = cell_areas(&field.x, &field.y);
    let coords = Coords {
        x: field.x,
        y: field.y,
        area,
    };
    Ok((coords, force, field.deformation))
}

/// Area of the parallelogram between the neighbours of each point, times thickness.
///
/// The grid of these stereo tests is curved: a row leaves its straight line by up to
/// 0.09 mm, more than `vfm_rust::strain::displacement::cell_areas` accepts. The local fits use
/// the coordinates of each point, so they need no straight grid.
fn cell_areas(x: &Array2<f64>, y: &Array2<f64>) -> Array2<f64> {
    let (rows, cols) = x.dim();
    // Mean step of a coordinate from one column, or row, to the next.
    let step = |of: &Array2<f64>, (row, col): (usize, usize), along_row: bool| {
        let (at, end) = if along_row { (col, cols) } else { (row, rows) };
        let value = |k: usize| of[if along_row { [row, k] } else { [k, col] }];
        let low = if at > 0 { value(at - 1) } else { f64::NAN };
        let high = if at + 1 < end {
            value(at + 1)
        } else {
            f64::NAN
        };
        match (low.is_finite(), high.is_finite()) {
            (true, true) => 0.5 * (high - low),
            (true, false) => value(at) - low,
            _ => high - value(at),
        }
    };
    Array2::from_shape_fn((rows, cols), |point| {
        let [a, b] =
            [true, false].map(|along_row| (step(x, point, along_row), step(y, point, along_row)));
        THICKNESS * (a.0 * b.1 - a.1 * b.0).abs()
    })
}

impl Test {
    fn load(name: &str, route: Route) -> Result<Self, Failure> {
        Self::read(name, route, Steps::All)
    }

    /// Thinned steps are left to [`Test::prepare`].
    fn read(name: &str, route: Route, steps: Steps) -> Result<Self, Failure> {
        let (folder, column) = source(name, route, steps);
        let (coords, force, deformation) = match route {
            Route::Prepared => read_prepared(&folder)?,
            _ => read_raw(&folder, column, route == Route::Quadratic)?,
        };
        Ok(Self {
            coords,
            force,
            deformation,
            material_angle: 90.0 - pull(name),
            true_stress: None,
        })
    }

    /// Load steps and rows are left out last, so that bending is paired with all load steps
    /// and every window uses all rows.
    fn prepare(name: &str, how: Treatment) -> Result<Self, Failure> {
        let mut test = Self::read(name, how.route, how.steps)?;
        let stereo = match how.correction {
            Some(_) => {
                let steps = step_numbers(name, how.route, how.steps)?;
                Some((OutOfPlane::load(name, "")?, steps))
            }
            None => None,
        };
        test.treat(name, how, stereo)?;
        Ok(test)
    }

    /// `stereo` is needed for bending, with the numbers of the load steps of this test.
    fn treat(
        &mut self,
        name: &str,
        how: Treatment,
        stereo: Option<(OutOfPlane, Vec<f64>)>,
    ) -> Result<(), Failure> {
        if let Some(correction) = how.correction {
            let (stereo, steps) = stereo.ok_or("bending needs stereo DIC")?;
            self.correct(name, &stereo, &steps, correction)?;
        }
        let [even, odd] = halves(self.force.len());
        match how.steps {
            Steps::Even => self.keep_steps(&even)?,
            Steps::Odd => self.keep_steps(&odd)?,
            Steps::All | Steps::Double => {}
        }
        self.remove_ends(how.ends)
    }

    fn keep_steps(&mut self, steps: &[usize]) -> Result<(), Failure> {
        let missing = "a load step is not there";
        self.force = Force::from_vec(select(&self.force.values, steps).ok_or(missing)?);
        self.deformation.time_steps = select(&self.deformation.time_steps, steps).ok_or(missing)?;
        Ok(())
    }

    /// Leave out `count` rows at each loaded end. The height of the region follows from the
    /// points which are left; their areas stay.
    fn remove_ends(&mut self, count: usize) -> Result<(), Failure> {
        if count == 0 {
            return Ok(());
        }
        let kept = without_ends(&self.coords.x, None, count)?;
        let cut = |of: &Array2<f64>| {
            of.slice(s![kept.rows.clone(), kept.cols.clone()])
                .to_owned()
        };
        let Coords { x, y, area } = &self.coords;
        self.coords = Coords::from_arrays(cut(x), cut(y), cut(area));
        for step in &mut self.deformation.time_steps {
            let [c11, c12, c21, c22] = step.components().map(cut);
            *step = Gradient2D { c11, c12, c21, c22 };
        }
        self.deformation.shape = self.coords.shape();
        Ok(())
    }

    /// With the uniform virtual field.
    fn problem(&self) -> Result<Problem, FastError> {
        let (shape, ntime) = (self.deformation.shape, self.force.len());
        let height = self.coords.calc_roi_height();
        let fields = [VirtualGradient::uniform_tension(shape, ntime, height)];
        let (f, area) = (&self.deformation, &self.coords.area);
        let mut problem = Problem::large_deformation(ELASTICITY, f, &fields, area, &self.force)?
            .with_material_angle(self.material_angle)?;
        if let Some(stress) = &self.true_stress {
            problem.set_balanced_stress(stress)?;
        }
        Ok(problem)
    }

    /// Reconstructed minus measured force: RMS over RMS of the force and mean over mean
    /// of the force, in %, and the RMS in N.
    fn force_error(&self, params: Hill) -> Result<[f64; 3], FastError> {
        let residuals = self.problem()?.evaluate(params)?.residuals;
        let rms = |v: &[f64]| (v.iter().map(|x| x * x).sum::<f64>() / v.len() as f64).sqrt();
        let (error, force) = (rms(&residuals), rms(&self.force.values));
        let sums = (
            residuals.iter().sum::<f64>(),
            self.force.values.iter().sum::<f64>(),
        );
        Ok([100.0 * error / force, 100.0 * sums.0 / sums.1, error])
    }
}

/// Virtual fields of an identification.
#[derive(Clone, Copy, PartialEq)]
enum Fields {
    Total,
    Uniform,
    /// The three which the paper chose by hand, equations 26 to 28.
    Manual,
    /// Those of [`symmetric_fields`], which stay the same during the fit.
    Fixed,
}

impl Fields {
    const ALL: [(&'static str, Self); 4] = [
        ("total", Self::Total),
        ("uniform", Self::Uniform),
        ("manual", Self::Manual),
        ("fixed", Self::Fixed),
    ];

    fn parse(name: &str) -> Result<Self, Failure> {
        let found = Self::ALL.iter().find(|(n, _)| *n == name);
        Ok(found
            .ok_or("the fields are total, uniform, manual or fixed")?
            .1)
    }
}

/// Gradients of `(0, y / H)`, `(x (|y| - H) / (W H), 0)` and `(1, 1) sin(pi x / W)
/// cos(pi y / 2H) / pi`, with x and y from the centre of the region, and W and H half its
/// width and height. Only the first has virtual displacement at the loaded edge.
fn manual_fields(test: &Test) -> [VirtualGradient; 3] {
    use std::f64::consts::PI;
    let Coords { x, y, .. } = &test.coords;
    let half = |v: &Array2<f64>, whole: f64| {
        let finite = || v.iter().copied().filter(|v| v.is_finite());
        let (low, high) = (
            finite().fold(f64::MAX, f64::min),
            finite().fold(f64::MIN, f64::max),
        );
        (0.5 * (low + high), 0.5 * whole.max(high - low))
    };
    let ((x0, w), (y0, h)) = (half(x, 0.0), half(y, test.coords.calc_roi_height()));
    let field = |edge: f64, gradient: &dyn Fn(f64, f64) -> [f64; 4]| {
        let mut step = Gradient2D::uniform(x.nrows(), x.ncols(), [f64::NAN; 4]);
        for ((i, j), &x) in x.indexed_iter().filter(|(_, x)| x.is_finite()) {
            step.set_point(i, j, gradient(x - x0, y[[i, j]] - y0));
        }
        VirtualGradient {
            gradient: GradientSeries {
                time_steps: vec![step],
                shape: x.dim(),
            },
            displacement: vec![edge; test.force.len()],
        }
    };
    [
        field(2.0, &|_, _| [0.0, 0.0, 0.0, 1.0 / h]),
        field(0.0, &|x, y| {
            [(y.abs() - h) / (w * h), y.signum() * x / (w * h), 0.0, 0.0]
        }),
        field(0.0, &|x, y| {
            let (sx, cx) = (PI * x / w).sin_cos();
            let (sy, cy) = (0.5 * PI * y / h).sin_cos();
            let [along_x, along_y] = [cx * cy / w, -0.5 * sx * sy / h];
            [along_x, along_y, along_x, along_y]
        }),
    ]
}

// ------------------------------------------------------------------------ bending

/// What `fit` does with bending.
#[derive(Clone, Copy)]
struct Correction {
    order: usize,
    /// 1, or -1 for the control with the wrong sign.
    sign: f64,
    /// Whether thinning is taken out of W, as it should be.
    thinning: bool,
}

/// `prepared+4` and the like.
fn parse_route(text: &str) -> Result<(Route, Option<Correction>), Failure> {
    let Some(at) = text.find(['+', '-']) else {
        return Ok((Route::parse(text)?, None));
    };
    let (order, thinning) = match text[at + 1..].strip_suffix("thin") {
        Some(order) => (order, false),
        None => (&text[at + 1..], true),
    };
    let correction = Correction {
        order: order.parse()?,
        sign: if text[at..].starts_with('+') {
            1.0
        } else {
            -1.0
        },
        thinning,
    };
    Ok((Route::parse(&text[..at])?, Some(correction)))
}

/// The stereo DIC of a test at the images, and their load steps.
struct OutOfPlane {
    measured: Displacements,
    times: Vec<f64>,
}

impl OutOfPlane {
    /// `suffix` is `_unloaded` for the images before loading.
    fn load(name: &str, suffix: &str) -> Result<Self, Failure> {
        let folder = root().join(format!("data/dc04_w/{name}{suffix}"));
        let measured = Displacements::from_folder(&folder)
            .map_err(|e| format!("{e}; make it with scripts/dic/dc04_stereo.py"))?;
        let times = table(&folder.join("steps.csv"))?;
        Ok(Self {
            measured,
            times: times.iter().map(|row| row[0]).collect(),
        })
    }

    fn surfaces(&self, order: usize, thinning: bool) -> Result<Surfaces, Failure> {
        if thinning {
            return Ok(Surfaces::measured(&self.measured, THICKNESS, order)?);
        }
        let options = FitOptions {
            fit: LocalFit::linear(THINNING_SIGMA),
            modes: Modes::All,
            trim: None,
            bending: Bending::Keep,
        };
        let (field, _) = fitted_gradient(&self.measured, &options)?;
        let mut uz = self.measured.uz.clone().ok_or("no Uz")?;
        // The fit adds this.
        for (uz, f) in uz.iter_mut().zip(&field.deformation.time_steps) {
            for (at, w) in uz.indexed_iter_mut() {
                let [a, b, c, d] = f.at_point(at.0, at.1);
                *w -= 0.5 * THICKNESS * (1.0 - 1.0 / (a * d - b * c));
            }
        }
        Ok(Surfaces::fit(&field, &uz, THICKNESS, order)?)
    }
}

/// The load steps of a test, as numbered in the files.
fn step_numbers(name: &str, route: Route, steps: Steps) -> Result<Vec<f64>, Failure> {
    let (folder, column) = source(name, route, steps);
    let rows = table(&folder.join("steps.csv"))?;
    let used = rows.iter().filter(|row| row[column] > 0.0);
    Ok(used.map(|row| row[0]).collect())
}

impl Test {
    fn correct(
        &mut self,
        name: &str,
        stereo: &OutOfPlane,
        steps: &[f64],
        how: Correction,
    ) -> Result<(), Failure> {
        let surfaces = stereo.surfaces(how.order, how.thinning)?;
        let surfaces = surfaces.at_times(&stereo.times, steps)?;
        let measured = self.deformation.clone();
        let places = (&self.coords.x, &self.coords.y);
        let found = surfaces.remove_from(&mut self.deformation, places, THICKNESS, None)?;
        if how.sign < 0.0 {
            for (f, face) in (self.deformation.time_steps.iter_mut()).zip(&measured.time_steps) {
                let pairs = [
                    (&mut f.c11, &face.c11),
                    (&mut f.c12, &face.c12),
                    (&mut f.c21, &face.c21),
                    (&mut f.c22, &face.c22),
                ];
                for (f, face) in pairs {
                    f.zip_mut_with(face, |f, face| *f = 2.0 * face - *f);
                }
            }
        }
        println!(
            "{name}: bending up to {:.0}e-6 and twist up to {:.0}e-6 at the surface, residual \
             {:.2} um, {} of {} steps between images",
            1e6 * found.bending,
            1e6 * found.twist,
            1e3 * found.residual,
            steps.iter().filter(|s| !stereo.times.contains(s)).count(),
            steps.len(),
        );
        Ok(())
    }
}

/// Fit residual, noise of the curvature, and swing at the edges against the order of the
/// polynomial. Strains are those at the surface, `(t / 2) w,ij`, in 1e-6.
fn orders(ends: usize) -> Result<(), Failure> {
    let half = 0.5 * THICKNESS;
    println!(
        "| Test | Order | Residual unloaded, um | last step | Noise of bending strain 11, 22, 12, RMS | the same in the middle | Removed at the last step: 11, 22, 12, RMS | Largest within 1 mm of the outline, over all steps | elsewhere |"
    );
    println!("|---|---|---|---|---|---|---|---|---|");
    for name in WITH_W {
        let (unloaded, loaded) = (
            OutOfPlane::load(name, "_unloaded")?,
            OutOfPlane::load(name, "")?,
        );
        let mut test = Test::load(name, Route::Prepared)?;
        test.remove_ends(ends)?;
        let (x, y) = (&test.coords.x, &test.coords.y);
        let points: Vec<_> = (x.indexed_iter())
            .filter(|(_, x)| x.is_finite())
            .map(|(at, x)| (at, *x, y[at]))
            .collect();
        // Points without a neighbour on some side, and the distance to them.
        let (rows, cols) = x.dim();
        let has = |r: usize, c: usize| r < rows && c < cols && x[[r, c]].is_finite();
        let outline: Vec<_> = points
            .iter()
            .filter(|((r, c), ..)| {
                !(has(r.wrapping_sub(1), *c)
                    && has(r + 1, *c)
                    && has(*r, c.wrapping_sub(1))
                    && has(*r, c + 1))
            })
            .collect();
        let samples: Vec<_> = (points.iter().step_by(7))
            .map(|(_, x, y)| {
                let near = outline.iter().any(|(_, a, b)| (a - x).hypot(b - y) < 1.0);
                (*x, *y, near)
            })
            .collect();
        let centre = |v: &Array2<f64>| {
            let finite = v.iter().filter(|v| v.is_finite());
            let (low, high) = finite.fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(*v), b.max(*v)));
            0.5 * (low + high)
        };
        let (x0, y0) = (centre(x), centre(y));
        for order in 2..=6 {
            let noise = unloaded.surfaces(order, true)?;
            let surfaces = loaded.surfaces(order, true)?;
            // Fast enough: a few thousand points.
            let strains = |s: &Surfaces, step: usize| -> Vec<[f64; 3]> {
                let at = samples.iter();
                at.map(|(x, y, _)| s.curvature(step, *x, *y).map(|k| half * k))
                    .collect()
            };
            let rms = |of: &[[f64; 3]]| {
                let square = |i: usize| of.iter().map(|v| v[i] * v[i]).sum::<f64>();
                let text =
                    [0, 1, 2].map(|i| format!("{:.0}", 1e6 * (square(i) / of.len() as f64).sqrt()));
                text.join(", ")
            };
            let (mut all, mut middle) = (Vec::new(), Vec::new());
            for step in 0..unloaded.times.len() {
                let found = strains(&noise, step);
                for (strain, (x, y, _)) in found.iter().zip(&samples) {
                    all.push(*strain);
                    if (x - x0).abs() < 6.0 && (y - y0).abs() < 3.0 {
                        middle.push(*strain);
                    }
                }
            }
            let last = loaded.times.len() - 1;
            let (mut edge, mut inside) = (0.0_f64, 0.0_f64);
            for step in 0..=last {
                for (strain, (.., near)) in strains(&surfaces, step).iter().zip(&samples) {
                    let largest = strain.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
                    let kind = if *near { &mut edge } else { &mut inside };
                    *kind = kind.max(largest);
                }
            }
            let residual = noise.residuals.iter().map(|r| r * r).sum::<f64>();
            println!(
                "| {name} | {order} | {:.2} | {:.2} | {} | {} | {} | {:.0} | {:.0} |",
                1e3 * (residual / noise.residuals.len() as f64).sqrt(),
                1e3 * surfaces.residuals[last],
                rms(&all),
                rms(&middle),
                rms(&strains(&surfaces, last)),
                1e6 * edge,
                1e6 * inside,
            );
        }
    }
    Ok(())
}

/// The stored fits of a route as measured and with every correction there is.
fn print_bending(route: Route, fields: &str) -> Result<(), Failure> {
    println!(
        "| Tests | Bending | Y0 | K | n | s22 | s33 | s12 | Stress at 0.002, 0/45/90 | r, 0/45/90 | On bounds | SSR | Converged | Same |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|");
    let kinds = ["", "+4", "+2", "+4thin", "-4"];
    let mut all = Vec::new();
    for kind in kinds {
        all.push(read_fits(
            &stored(&format!("{}{kind}", route.name())),
            fields,
        )?);
    }
    for (group, _) in groups() {
        // Only groups with a correction.
        if all[1..].iter().all(|f| f.iter().all(|f| f.group != group)) {
            continue;
        }
        for (kind, fits) in kinds.iter().zip(&all) {
            for fit in fits.iter().filter(|f| f.group == group) {
                println!(
                    "| {group} | {} | {} | {:.3e} | {} / {STARTS} | {} / {STARTS} |",
                    match *kind {
                        "" => "as measured",
                        "+4" => "removed",
                        "+2" => "removed, order 2",
                        "+4thin" => "removed, thinning left in W",
                        _ => "wrong sign",
                    },
                    describe(fit.params)?,
                    fit.ssr,
                    fit.converged,
                    fit.same
                );
            }
        }
    }
    Ok(())
}

fn prepare(
    names: &[&'static str],
    how: Treatment,
) -> Result<BTreeMap<&'static str, Test>, Failure> {
    names
        .iter()
        .map(|n| Ok((*n, Test::prepare(n, how)?)))
        .collect()
}

fn load(names: &[&'static str], route: Route) -> Result<BTreeMap<&'static str, Test>, Failure> {
    names
        .iter()
        .map(|n| Ok((*n, Test::load(n, route)?)))
        .collect()
}

// --------------------------------------------------------------------------- fits

fn bounds() -> Bounds<Hill> {
    Bounds {
        lower: Hill::from_values([80.0, 100.0, 0.1, 80.0, 80.0, 45.0]),
        upper: Hill::from_values([300.0, 1500.0, 0.9, 300.0, 300.0, 180.0]),
    }
}

/// Deterministic starts, spread evenly in the logarithm of the parameters.
struct Random(u64);

impl Random {
    fn uniform(&mut self) -> f64 {
        self.0 = (self.0.wrapping_mul(6_364_136_223_846_793_005))
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }

    fn normal(&mut self) -> f64 {
        let radius = (-2.0 * (1.0 - self.uniform()).ln()).sqrt();
        radius * (std::f64::consts::TAU * self.uniform()).cos()
    }

    fn start(&mut self, bounds: &Bounds<Hill>) -> Hill {
        let (lower, upper) = (bounds.lower.values(), bounds.upper.values());
        loop {
            let values =
                std::array::from_fn(|i| lower[i] * (upper[i] / lower[i]).powf(self.uniform()));
            let params = Hill::from_values(values);
            if params.is_admissible() {
                return params;
            }
        }
    }
}

struct Found {
    params: Hill,
    ssr: f64,
    /// Starts which converged, and which converged to these parameters.
    converged: usize,
    same: usize,
    /// Median of evaluations and updates of the fields.
    evaluations: usize,
    /// SSR and parameters of the next minimum, if any.
    second: Option<(f64, Hill)>,
    /// Parameters of all starts which converged, best first.
    ends: Vec<Hill>,
}

fn same(a: &Hill, b: &Hill) -> bool {
    let pairs = a.values().into_iter().zip(b.values());
    pairs.into_iter().all(|(a, b)| (a / b - 1.0).abs() < SAME)
}

/// The best of the starts, where a converged fit comes before one which is not.
fn identify(tests: &[&Test], fields: Fields) -> Result<Found, FastError> {
    let bounds = bounds();
    let options = LmOptions {
        max_evaluations: 500,
        ..Default::default()
    };
    let mut problems: Vec<Problem> = tests
        .iter()
        .map(|t| t.problem())
        .collect::<Result<_, _>>()?;
    let mut with_fields = Vec::new();
    for (problem, test) in problems.iter_mut().zip(tests) {
        match fields {
            Fields::Manual => problem.set_virtual_fields(&manual_fields(test))?,
            Fields::Fixed => problem.set_virtual_fields(&symmetric_fields(test)?)?,
            Fields::Total | Fields::Uniform => {}
        }
    }
    if fields == Fields::Total {
        for test in tests {
            let problem = test.problem()?;
            let settings = SensitivityOptions::default();
            let fields = SensitivityFields::for_model(&problem, &test.coords, settings)?;
            with_fields.push((problem, fields));
        }
    }
    let mut random = Random(3);
    let mut fits = Vec::new();
    for _ in 0..STARTS {
        let start = random.start(&bounds);
        fits.push(if fields == Fields::Total {
            let rule = UpdateRule::SELECTIVE;
            identify_tests_with_sensitivity(&mut with_fields, start, Some(&bounds), &options, rule)?
        } else {
            identify_tests(&problems, start, Some(&bounds), &options)?
        });
    }
    fits.sort_by(|a, b| {
        (!a.converged, a.ssr)
            .partial_cmp(&(!b.converged, b.ssr))
            .expect("finite")
    });
    let best = fits[0].params;
    let mut evaluations: Vec<_> = fits
        .iter()
        .map(|f| f.evaluations + f.field_updates)
        .collect();
    evaluations.sort_unstable();
    let other = fits.iter().find(|f| f.converged && !same(&f.params, &best));
    Ok(Found {
        params: best,
        ssr: fits[0].ssr,
        converged: fits.iter().filter(|f| f.converged).count(),
        same: fits
            .iter()
            .filter(|f| f.converged && same(&f.params, &best))
            .count(),
        evaluations: evaluations[STARTS / 2],
        second: other.map(|f| (f.ssr, f.params)),
        ends: (fits.iter().filter(|f| f.converged))
            .map(|f| f.params)
            .collect(),
    })
}

/// Folder of the fits of a route, with its correction if it has one.
fn stored(route: &str) -> PathBuf {
    root().join("target/dc04").join(route)
}

fn fit(name: &str, fields: &str, wanted: &[String]) -> Result<(), Failure> {
    let how = Treatment::parse(name)?;
    let folder = stored(name);
    let kind = Fields::parse(fields)?;
    let chosen: Vec<_> = (groups().into_iter())
        .filter(|(name, tests)| {
            let possible = how.correction.is_none() || tests.iter().all(|t| WITH_W.contains(t));
            // Those which only this comparison needs are not part of the protocol.
            let extra = name.ends_with("good") || name.ends_with('w');
            let asked = if wanted.is_empty() {
                how.correction.is_some() || !extra
            } else {
                wanted.contains(name)
            };
            possible && asked
        })
        .collect();
    if let Some(unknown) = wanted.iter().find(|w| !chosen.iter().any(|(n, _)| n == *w)) {
        return Err(format!("no group {unknown}, or not with this route").into());
    }
    let mut names: Vec<&str> = chosen.iter().flat_map(|(_, t)| t.clone()).collect();
    names.sort_unstable();
    names.dedup();
    let tests = prepare(&names, how)?;
    std::fs::create_dir_all(&folder)?;
    for (name, members) in chosen {
        let members: Vec<&Test> = members.iter().map(|t| &tests[t]).collect();
        let found = identify(&members, kind)?;
        let mut text = String::new();
        let v = found.params.values();
        let list = |v: [f64; 6]| v.map(|x| x.to_string()).join(",");
        writeln!(text, "{}", list(v))?;
        writeln!(
            text,
            "{},{},{},{}",
            found.ssr, found.converged, found.same, found.evaluations
        )?;
        if let Some((ssr, second)) = found.second {
            writeln!(text, "{ssr},{}", list(second.values()))?;
        }
        std::fs::write(folder.join(format!("{name}_{fields}.csv")), text)?;
        println!(
            "{name} {fields}: {v:.3?}, SSR {:.4e}, {} of {STARTS} converged, {} the same, \
             {} evaluations, on bounds {:?}, next {:.4?}",
            found.ssr,
            found.converged,
            found.same,
            found.evaluations,
            bounds().active(&found.params),
            found.second.map(|(s, p)| (s, p.values())),
        );
    }
    Ok(())
}

struct Stored {
    group: String,
    members: Vec<&'static str>,
    params: Hill,
    ssr: f64,
    converged: usize,
    same: usize,
    /// SSR and parameters of the next minimum.
    second: Option<(f64, Hill)>,
}

fn read_fits(folder: &Path, fields: &str) -> Result<Vec<Stored>, Failure> {
    let mut out = Vec::new();
    for (group, members) in groups() {
        let file = folder.join(format!("{group}_{fields}.csv"));
        let Ok(text) = std::fs::read_to_string(file) else {
            continue;
        };
        let mut lines = text.lines();
        let mut numbers = || -> Result<Vec<f64>, Failure> {
            let line = lines.next().ok_or("a stored fit is cut off")?;
            Ok(line.split(',').map(str::parse).collect::<Result<_, _>>()?)
        };
        let (params, rest) = (numbers()?, numbers()?);
        let second = match numbers() {
            Ok(v) => Some((v[0], Hill::from_values(v[1..].try_into()?))),
            Err(_) => None,
        };
        out.push(Stored {
            group,
            members,
            params: Hill::from_values(params.as_slice().try_into()?),
            ssr: rest[0],
            converged: rest[1] as usize,
            same: rest[2] as usize,
            second,
        });
    }
    Ok(out)
}

// -------------------------------------------------- the material under simple loading

/// A material with its flow curve along the rolling direction.
struct Material {
    law: LudwikParams,
    criterion: HillCoefficients,
}

/// Plastic strains at which curves are compared.
fn grid(from: f64, to: f64) -> Vec<f64> {
    (0..=49)
        .map(|i| from + (to - from) * i as f64 / 49.0)
        .collect()
}

/// RMS, mean and largest absolute difference in %.
fn differences(model: &[f64], reference: &[f64]) -> [f64; 3] {
    let d: Vec<f64> = (model.iter().zip(reference))
        .map(|(m, r)| 100.0 * (m / r - 1.0))
        .collect();
    let n = d.len() as f64;
    [
        (d.iter().map(|x| x * x).sum::<f64>() / n).sqrt(),
        d.iter().sum::<f64>() / n,
        d.iter().fold(0.0, |m, x| m.max(x.abs())),
    ]
}

impl Material {
    fn new(params: Hill) -> Result<Self, Failure> {
        let law = params.hardening;
        Ok(Self {
            law,
            criterion: HillCoefficients::new(law.y0, params.yield_stresses)?,
        })
    }

    /// Stress for the plastic strain which works with it, in a state of stress whose
    /// yield stress is `ratio` times that along the rolling direction.
    fn stress(&self, ratio: f64, strain: f64) -> f64 {
        ratio * (self.law.y0 + self.law.k * (strain * ratio).powf(self.law.n))
    }

    /// True stress in tension at `angle` from the rolling direction, against the axial
    /// plastic strain.
    fn tension(&self, angle: f64, strain: &[f64]) -> Vec<f64> {
        let ratio = self.criterion.yield_stress_ratio(angle);
        strain.iter().map(|e| self.stress(ratio, *e)).collect()
    }

    /// Mean absolute difference of the yield stress in % over angles from 0 to 90 degrees
    /// and equivalent plastic strain from 0 to 0.1, in the way of the paper.
    fn mean_difference(&self, reference: &Material) -> f64 {
        let mut sum = 0.0;
        for angle in 0..=90 {
            let [a, b] = [self, reference].map(|m| m.criterion.yield_stress_ratio(angle.into()));
            for step in 0..=100 {
                let p = 0.1 * f64::from(step) / 100.0;
                let [y, r] = [self, reference].map(|m| m.law.y0 + m.law.k * p.powf(m.law.n));
                sum += (a * y / (b * r) - 1.0).abs();
            }
        }
        100.0 * sum / (91.0 * 101.0)
    }
}

const DIRECTIONS: [f64; 3] = [0.0, 45.0, 90.0];

/// Curves and strain ratios of the dogbone and bulge tests.
struct Reference {
    /// By direction: stress on `grid(0.002, 0.1)`, mean of three specimens.
    dogbone: [Vec<f64>; 3],
    lankford: [f64; 3],
    /// Membrane stress on both ranges of the thickness plastic strain, mean of two.
    bulge: [Vec<f64>; 2],
}

const BULGE_RANGES: [(f64, f64); 2] = [(0.01, 0.1), (0.1, 0.3)];
/// Published ratio of the plastic strains in the bulge test.
const BIAXIAL_STRAIN_RATIO: f64 = 0.77;

/// Linear between the first point beyond each strain and the one before it.
fn interpolate(strain: &[f64], stress: &[f64], at: &[f64]) -> Result<Vec<f64>, Failure> {
    let value = |e: &f64| {
        let i = strain.iter().position(|s| s >= e).filter(|i| *i > 0);
        let i = i.ok_or("a curve does not cover the range of strain")?;
        let part = (e - strain[i - 1]) / (strain[i] - strain[i - 1]);
        Ok(stress[i - 1] + part * (stress[i] - stress[i - 1]))
    };
    at.iter().map(value).collect()
}

fn mean(curves: &[Vec<f64>]) -> Vec<f64> {
    let sum = |i: usize| curves.iter().map(|c| c[i]).sum::<f64>();
    (0..curves[0].len())
        .map(|i| sum(i) / curves.len() as f64)
        .collect()
}

impl Reference {
    fn load() -> Result<Self, Failure> {
        let folder = root().join("data/dc04/reference");
        let column = |rows: &[Vec<f64>], i: usize| rows.iter().map(|r| r[i]).collect::<Vec<_>>();
        let mut names: Vec<String> = std::fs::read_dir(&folder)
            .map_err(|e| format!("{}: {e}", folder.display()))?
            .map(|entry| Ok(entry?.file_name().to_string_lossy().into_owned()))
            .collect::<Result<_, std::io::Error>>()?;
        names.sort_unstable();
        let (mut dogbone, mut lankford) = (Vec::new(), Vec::new());
        for angle in DIRECTIONS {
            let (mut curves, mut ratios) = (Vec::new(), Vec::new());
            for name in names
                .iter()
                .filter(|n| n.starts_with(&format!("DB-{angle}-")))
            {
                let rows = table(&folder.join(name))?;
                let (axial, stress) = (column(&rows, 0), column(&rows, 2));
                curves.push(interpolate(&axial, &stress, &grid(0.002, 0.1))?);
                // A line through the origin, from 8 to 12% as in the paper.
                let used = rows.iter().filter(|r| r[0] > 0.08 && r[0] < 0.12);
                let sums = used.fold((0.0, 0.0), |s, r| (s.0 + r[0] * r[1], s.1 + r[0] * r[0]));
                let slope = sums.0 / sums.1;
                ratios.push(-slope / (1.0 + slope));
            }
            if curves.len() != 3 {
                return Err(format!("{} dogbone tests at {angle} degrees", curves.len()).into());
            }
            dogbone.push(mean(&curves));
            lankford.push(ratios.iter().sum::<f64>() / 3.0);
        }
        let mut bulge = Vec::new();
        for (from, to) in BULGE_RANGES {
            let mut curves = Vec::new();
            for name in ["bulge-1.csv", "bulge-2.csv"] {
                let rows = table(&folder.join(name))?;
                // The thickness strain in the file is the sum of the in-plane strains.
                let elastic = 2.0 * (1.0 - ELASTICITY.poisson_ratio) / ELASTICITY.youngs_modulus;
                let strain: Vec<f64> = rows.iter().map(|r| r[0] + r[1] - elastic * r[2]).collect();
                curves.push(interpolate(&strain, &column(&rows, 2), &grid(from, to))?);
            }
            bulge.push(mean(&curves));
        }
        let missing = |_| "three directions and two ranges";
        Ok(Self {
            dogbone: dogbone.try_into().map_err(missing)?,
            lankford: lankford.try_into().map_err(|_| "three directions")?,
            bulge: bulge.try_into().map_err(missing)?,
        })
    }
}

// ------------------------------------------------------------------------- tables

fn describe(params: Hill) -> Result<String, Failure> {
    let m = Material::new(params)?;
    let [y0, k, n, s22, s33, s12] = params.values();
    let at = |angle: f64| m.tension(angle, &[0.002])[0];
    let on = bounds().active(&params);
    Ok(format!(
        "{y0:.1} | {k:.0} | {n:.3} | {s22:.1} | {s33:.1} | {s12:.1} | {} | {} | {}",
        DIRECTIONS.map(|a| format!("{:.0}", at(a))).join(", "),
        DIRECTIONS
            .map(|a| format!("{:.2}", m.criterion.lankford(a)))
            .join(", "),
        if on.is_empty() {
            "-".into()
        } else {
            on.join(", ")
        }
    ))
}

/// Sources of parameters which do not come from the fits here.
fn others() -> Vec<(String, Hill)> {
    let y0 = DOGBONE_YIELD[0];
    let isotropic = HillParams {
        hardening: Hill::from_values(DOGBONE_YIELD).hardening,
        yield_stresses: YieldStresses::isotropic(y0),
    };
    let mut out = vec![
        (
            "dogbones, yield stresses".into(),
            Hill::from_values(DOGBONE_YIELD),
        ),
        (
            "dogbones, Lankford".into(),
            Hill::from_values(DOGBONE_LANKFORD),
        ),
        ("dogbone at 0, isotropic".into(), isotropic),
    ];
    for (name, values) in TABLE_5 {
        out.push((format!("paper {name}"), Hill::from_values(values)));
    }
    out
}

fn print_fits(route: Route, fields: &str) -> Result<(), Failure> {
    println!("\n### Fits, {} data, {fields} fields\n", route.name());
    println!(
        "| Tests | Y0 | K | n | s22 | s33 | s12 | Stress at 0.002, 0/45/90 | r, 0/45/90 | On bounds | SSR | Converged | Same |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|---|---|");
    for fit in read_fits(&stored(route.name()), fields)? {
        println!(
            "| {} | {} | {:.3e} | {} / {STARTS} | {} / {STARTS} |",
            fit.group,
            describe(fit.params)?,
            fit.ssr,
            fit.converged,
            fit.same
        );
        if let Some((ssr, params)) = fit.second {
            println!("| next | {} | {ssr:.3e} | | |", describe(params)?);
        }
    }
    Ok(())
}

fn print_published(route: Route) -> Result<(), Failure> {
    let reference = Material::new(Hill::from_values(DOGBONE_YIELD))?;
    println!(
        "\n### Against Table 5 of the paper, {} data\n",
        route.name()
    );
    println!(
        "| Test, fields | Difference of Y0, K, n, s22, s33, s12, % | Tension at 0/45/90, RMS % (largest) | r here - paper, 0/45/90 | Mean difference from dogbones, % (paper's values) |"
    );
    println!("|---|---|---|---|---|");
    for (kind, published) in [("total", TABLE_5), ("manual", TABLE_5_MANUAL)] {
        let fits = read_fits(&stored(route.name()), kind)?;
        for (name, values) in published {
            let Some(fit) = fits.iter().find(|f| f.group == name) else {
                continue;
            };
            let paper = Hill::from_values(values);
            let mut relative = fit.params.values();
            relative
                .iter_mut()
                .zip(values)
                .for_each(|(a, b)| *a = 100.0 * (*a / b - 1.0));
            let ours = Material::new(fit.params)?;
            let Ok(paper) = Material::new(paper) else {
                println!("| {name}, {kind} | {relative:+.1?} | paper's set is not convex | | |");
                continue;
            };
            let strain = grid(0.002, 0.1);
            let curves = DIRECTIONS.map(|a| {
                let d = differences(&ours.tension(a, &strain), &paper.tension(a, &strain));
                format!("{:.1} ({:.1})", d[0], d[2])
            });
            let r = DIRECTIONS.map(|a| {
                format!(
                    "{:+.2}",
                    ours.criterion.lankford(a) - paper.criterion.lankford(a)
                )
            });
            println!(
                "| {name}, {kind} | {} | {} | {} | {:.1} ({:.1}) |",
                relative.map(|x| format!("{x:+.1}")).join(", "),
                curves.join(", "),
                r.join(", "),
                ours.mean_difference(&reference),
                paper.mean_difference(&reference),
            );
        }
    }
    Ok(())
}

/// Error of the force of every test, in bold where the parameters have seen the test.
fn print_forces(route: Route, sources: &[(String, Vec<&str>, Hill)]) -> Result<(), Failure> {
    let names = TESTS.map(|(t, _)| t);
    let tests = load(&names, route)?;
    println!(
        "\n### Force error, RMS % (mean %), {} data; brackets [ ] = test was fitted\n",
        route.name()
    );
    println!(
        "| Parameters | {} | Unseen sound tests |",
        names.join(" | ")
    );
    println!("|---{}|---|", "|---".repeat(names.len()));
    for (source, members, params) in sources {
        let (mut cells, mut unseen) = (Vec::new(), Vec::new());
        for (name, sound) in TESTS {
            let [rms, mean, _] = tests[name].force_error(*params)?;
            let seen = members.contains(&name);
            if sound && !seen {
                unseen.push(rms);
            }
            let text = format!("{rms:.1} ({mean:+.1})");
            cells.push(if seen { format!("[{text}]") } else { text });
        }
        let average = unseen.iter().sum::<f64>() / unseen.len() as f64;
        let average = if unseen.is_empty() {
            "-".into()
        } else {
            format!("{average:.1}")
        };
        println!("| {source} | {} | {average} |", cells.join(" | "));
    }
    Ok(())
}

/// Errors against the dogbone and bulge tests.
fn print_simple_tests(sources: &[(String, Vec<&str>, Hill)]) -> Result<(), Failure> {
    let reference = Reference::load()?;
    let r = reference.lankford;
    println!("\n### Dogbone and bulge tests, model minus test\n");
    println!(
        "Measured: r = {:.2}, {:.2}, {:.2}; rb = {BIAXIAL_STRAIN_RATIO}",
        r[0], r[1], r[2]
    );
    println!(
        "\n| Parameters | Tension 0, RMS % (mean %) | 45 | 90 | r 0/45/90 | Bulge to 0.1, RMS % (mean %) | Bulge 0.1 to 0.3 | rb |"
    );
    println!("|---|---|---|---|---|---|---|---|");
    for (source, _, params) in sources {
        let m = Material::new(*params)?;
        let show = |model: &[f64], test: &[f64]| {
            let d = differences(model, test);
            format!("{:.1} ({:+.1})", d[0], d[1])
        };
        let strain = grid(0.002, 0.1);
        let tension = DIRECTIONS.map(|a| m.tension(a, &strain));
        let tension: Vec<_> = (tension.iter().zip(&reference.dogbone))
            .map(|(model, test)| show(model, test))
            .collect();
        let (ratio, strain_ratio) = m.criterion.biaxial();
        let bulge: Vec<_> = (BULGE_RANGES.iter().zip(&reference.bulge))
            .map(|((from, to), test)| {
                let model = grid(*from, *to)
                    .iter()
                    .map(|e| m.stress(ratio, *e))
                    .collect::<Vec<_>>();
                show(&model, test)
            })
            .collect();
        let lankford: Vec<_> = (DIRECTIONS.iter().zip(r))
            .map(|(a, r)| format!("{:+.2}", m.criterion.lankford(*a) - r))
            .collect();
        println!(
            "| {source} | {} | {} | {} | {strain_ratio:.2} |",
            tension.join(" | "),
            lankford.join(", "),
            bulge.join(" | "),
        );
    }
    Ok(())
}

fn report(route: Route) -> Result<(), Failure> {
    print_fits(route, "total")?;
    print_fits(route, "uniform")?;
    print_fits(route, "manual")?;
    print_fits(route, "fixed")?;
    print_published(route)?;
    let mut sources: Vec<(String, Vec<&str>, Hill)> = Vec::new();
    for (name, params) in others() {
        let seen = name
            .strip_prefix("paper ")
            .map(|n| vec![n.to_owned()])
            .unwrap_or_default();
        let seen = TESTS
            .map(|(t, _)| t)
            .into_iter()
            .filter(|t| seen.iter().any(|s| s == t));
        sources.push((name.clone(), seen.collect(), params));
    }
    for (fields, _) in Fields::ALL {
        for fit in read_fits(&stored(route.name()), fields)? {
            sources.push((format!("{}, {fields}", fit.group), fit.members, fit.params));
        }
    }
    print_forces(route, &sources)?;
    print_simple_tests(&sources)
}

/// Largest distance to a free edge of points counted by [`near_free_edges`], in points.
const NEAR: [usize; 3] = [1, 3, 8];

/// Points with a result, and those of them within each distance of [`NEAR`] of a free edge:
/// of a place without a result, or of the first or last column. Rows are along the pull, so
/// the first and last row are loaded edges.
fn near_free_edges(test: &Test) -> (usize, [usize; 3]) {
    let f = &test.deformation.time_steps[0].c22;
    let (rows, cols) = f.dim();
    let near = |(row, col): (usize, usize), d: usize| {
        col < d
            || col + d >= cols
            || (row.saturating_sub(d)..=(row + d).min(rows - 1))
                .any(|i| (col - d..=col + d).any(|j| !f[[i, j]].is_finite()))
    };
    let mut counts = [0; 3];
    let points = f.indexed_iter().filter(|(_, v)| v.is_finite());
    let mut total = 0;
    for (at, _) in points {
        total += 1;
        for (count, d) in counts.iter_mut().zip(NEAR) {
            *count += usize::from(near(at, d));
        }
    }
    (total, counts)
}

/// The stored fits with planes (`raw`) against those with quadratics at the edges.
fn edges() -> Result<(), Failure> {
    let names = TESTS.map(|(t, _)| t);
    let routes = [Route::Raw, Route::Quadratic];
    let data = [load(&names, routes[0])?, load(&names, routes[1])?];
    println!(
        "| Test | Points | Within {NEAR:?} points of a free edge, % | RMS change of F at the last step, 1e-6, there and elsewhere |"
    );
    println!("|---|---|---|---|");
    for name in names {
        let [plane, quadratic] = [&data[0][name], &data[1][name]];
        let (total, near) = near_free_edges(plane);
        let part = near.map(|n| format!("{:.1}", 100.0 * n as f64 / total as f64));
        let last = plane.force.len() - 1;
        let [a, b] = [plane, quadratic].map(|t| &t.deformation.time_steps[last]);
        let (mut sums, mut counts) = ([0.0; 2], [0_usize; 2]);
        let (rows, cols) = a.c22.dim();
        for ((i, j), value) in a.c22.indexed_iter() {
            let d = b.c22[[i, j]] - value;
            if d.is_finite() {
                // Rows at the loaded edges have cut windows as well.
                let cut = i < 8
                    || j < 8
                    || i + 8 >= rows
                    || j + 8 >= cols
                    || (i - 8..=i + 8).any(|i| (j - 8..=j + 8).any(|j| !a.c22[[i, j]].is_finite()));
                sums[usize::from(!cut)] += d * d;
                counts[usize::from(!cut)] += 1;
            }
        }
        let rms = [0, 1].map(|i| format!("{:.0}", 1e6 * (sums[i] / counts[i] as f64).sqrt()));
        println!(
            "| {name} | {total} | {} | {} |",
            part.join(", "),
            rms.join(", ")
        );
    }
    let reference = Reference::load()?;
    println!(
        "\n| Tests, fields | Fit | Same minimum | Stress at 0.002, 0/45/90 | r, 0/45/90 | Force of unseen sound tests, RMS % by angle | On the F of the other fit | Dogbones 0/45/90, RMS % | Bulge to 0.1, to 0.3, RMS % |"
    );
    println!("|---|---|---|---|---|---|---|---|---|");
    for fields in ["total", "fixed"] {
        let fits = [
            read_fits(&stored(routes[0].name()), fields)?,
            read_fits(&stored(routes[1].name()), fields)?,
        ];
        for second in &fits[1] {
            let Some(first) = fits[0].iter().find(|f| f.group == second.group) else {
                continue;
            };
            for (i, fit) in [first, second].into_iter().enumerate() {
                let m = Material::new(fit.params)?;
                let unseen = |data: &BTreeMap<&str, Test>| -> Result<String, Failure> {
                    let mut cells = Vec::new();
                    for angle in [30.0, 45.0, 60.0] {
                        let tests = TESTS.iter().filter(|(t, sound)| {
                            *sound && pull(t) == angle && !fit.members.contains(t)
                        });
                        let errors = tests
                            .map(|(t, _)| Ok(data[t].force_error(fit.params)?[0]))
                            .collect::<Result<Vec<_>, FastError>>()?;
                        if !errors.is_empty() {
                            let mean = errors.iter().sum::<f64>() / errors.len() as f64;
                            cells.push(format!("{angle}: {mean:.2}"));
                        }
                    }
                    Ok(cells.join(", "))
                };
                let strain = grid(0.002, 0.1);
                let dogbones: Vec<_> = (DIRECTIONS.iter().zip(&reference.dogbone))
                    .map(|(a, test)| {
                        format!("{:.1}", differences(&m.tension(*a, &strain), test)[0])
                    })
                    .collect();
                let ratio = m.criterion.biaxial().0;
                let bulge: Vec<_> = (BULGE_RANGES.iter().zip(&reference.bulge))
                    .map(|((from, to), test)| {
                        let model: Vec<_> = grid(*from, *to)
                            .iter()
                            .map(|e| m.stress(ratio, *e))
                            .collect();
                        format!("{:.1}", differences(&model, test)[0])
                    })
                    .collect();
                println!(
                    "| {}, {fields} | {} | {} / {STARTS} | {} | {} | {} | {} | {} | {} |",
                    fit.group,
                    ["plane", "quadratic"][i],
                    fit.same,
                    DIRECTIONS
                        .map(|a| format!("{:.1}", m.tension(a, &[0.002])[0]))
                        .join(", "),
                    DIRECTIONS
                        .map(|a| format!("{:.2}", m.criterion.lankford(a)))
                        .join(", "),
                    unseen(&data[i])?,
                    unseen(&data[1 - i])?,
                    dogbones.join(", "),
                    bulge.join(", "),
                );
            }
        }
    }
    Ok(())
}

// ------------------------------------------------------------------------- checks

/// The new export of DN-45-3 against `data/dn45`, by points and load steps in common.
/// Whether a fit is one to compare with: converged, with r-values above 0, off the bounds.
fn sound(fit: &Stored) -> Result<bool, Failure> {
    let criterion = Material::new(fit.params)?.criterion;
    Ok(fit.converged > 0
        && DIRECTIONS.iter().all(|a| criterion.lankford(*a) > 0.0)
        && bounds().active(&fit.params).is_empty())
}

/// Stored fits of several routes side by side, in the measures of the second part of
/// `studies/dc04/protocol.md`.
fn compare(routes: &[String]) -> Result<(), Failure> {
    if routes.is_empty() {
        return Err("compare needs at least one route".into());
    }
    let reference = Reference::load()?;
    let mut data = Vec::new();
    for name in routes {
        let how = Treatment::parse(name)?;
        let names: Vec<_> = (TESTS.iter())
            .filter(|(t, sound)| *sound && (how.correction.is_none() || WITH_W.contains(t)))
            .map(|(t, _)| *t)
            .collect();
        data.push(prepare(&names, how)?);
    }
    for fields in ["total", "fixed"] {
        let fits = (routes.iter())
            .map(|r| read_fits(&stored(r), fields))
            .collect::<Result<Vec<_>, _>>()?;
        println!(
            "\n### {fields} fields\n\n| Tests | Route | Y0, K, n | Stress at 0.002, 0/45/90 | r, 0/45/90 | SSR | Converged, same | Sound | From the first route: stress, % / r | Force of unseen tests, RMS %, by angle: mean | Dogbones 0/45/90, RMS % |"
        );
        println!("|---|---|---|---|---|---|---|---|---|---|---|");
        for (group, _) in groups() {
            let first = fits[0].iter().find(|f| f.group == group);
            for ((route, fits), tests) in routes.iter().zip(&fits).zip(&data) {
                let Some(fit) = fits.iter().find(|f| f.group == group) else {
                    continue;
                };
                let m = Material::new(fit.params)?;
                let distance = match first {
                    Some(first) if sound(first)? && sound(fit)? => {
                        let [stress, r] = largest_errors(fit.params, first.params)?;
                        format!("{stress:.2} / {r:.3}")
                    }
                    _ => "-".into(),
                };
                let (mut angles, mut means) = (Vec::new(), Vec::new());
                for angle in [30.0, 45.0, 60.0] {
                    let unseen = (tests.iter())
                        .filter(|(t, _)| pull(t) == angle && !fit.members.contains(t));
                    let errors = unseen
                        .map(|(_, t)| Ok(t.force_error(fit.params)?[0]))
                        .collect::<Result<Vec<_>, FastError>>()?;
                    if !errors.is_empty() {
                        let mean = errors.iter().sum::<f64>() / errors.len() as f64;
                        angles.push(format!("{angle}: {mean:.2}"));
                        means.push(mean);
                    }
                }
                let unseen = if means.is_empty() {
                    "-".into()
                } else {
                    let mean = means.iter().sum::<f64>() / means.len() as f64;
                    format!("{}: **{mean:.2}**", angles.join(", "))
                };
                let strain = grid(0.002, 0.1);
                let dogbones: Vec<_> = (DIRECTIONS.iter().zip(&reference.dogbone))
                    .map(|(a, t)| format!("{:.1}", differences(&m.tension(*a, &strain), t)[0]))
                    .collect();
                let [y0, k, n, ..] = fit.params.values();
                println!(
                    "| {group} | {route} | {y0:.1}, {k:.0}, {n:.3} | {} | {} | {:.3e} | {}, {} | {} | {distance} | {unseen} | {} |",
                    DIRECTIONS
                        .map(|a| format!("{:.1}", m.tension(a, &[0.002])[0]))
                        .join(", "),
                    DIRECTIONS
                        .map(|a| format!("{:.2}", m.criterion.lankford(a)))
                        .join(", "),
                    fit.ssr,
                    fit.converged,
                    fit.same,
                    if sound(fit)? { "yes" } else { "NO" },
                    dogbones.join(", "),
                );
            }
        }
        println!("\nRepeats of one angle, {fields} fields: stress, % / r between single fits\n");
        println!("| Tests | {} |", routes.join(" | "));
        println!("|---{}|", "|---".repeat(routes.len()));
        for (i, (a, _)) in TESTS.iter().enumerate() {
            for (b, _) in &TESTS[i + 1..] {
                if pull(a) != pull(b) {
                    continue;
                }
                let mut cells = Vec::new();
                for fits in &fits {
                    let one = |name: &str| fits.iter().find(|f| f.group == name);
                    cells.push(match (one(a), one(b)) {
                        (Some(a), Some(b)) if sound(a)? && sound(b)? => {
                            let [stress, r] = largest_errors(a.params, b.params)?;
                            format!("{stress:.2} / {r:.3}")
                        }
                        _ => "-".into(),
                    });
                }
                if cells.iter().any(|c| c != "-") {
                    println!("| {a}, {b} | {} |", cells.join(" | "));
                }
            }
        }
    }
    Ok(())
}

/// `field` of a test with the load steps `steps` of `all`, for the one with all of them:
/// nothing at the others.
fn spread(field: &VirtualGradient, scale: f64, steps: &[usize], all: usize) -> VirtualGradient {
    let (rows, cols) = field.gradient.shape;
    let mut out = VirtualGradient {
        gradient: GradientSeries {
            time_steps: vec![Gradient2D::zeros(rows, cols); all],
            shape: field.gradient.shape,
        },
        displacement: vec![0.0; all],
    };
    for (i, &t) in steps.iter().enumerate() {
        let [c11, c12, c21, c22] = field.at_time(i).components().map(|c| c * scale);
        out.gradient.time_steps[t] = Gradient2D { c11, c12, c21, c22 };
        out.displacement[t] = scale * field.displacement[i];
    }
    out
}

/// The stored sound fits of a route against fits of the same residuals (load steps, virtual
/// fields, scales) with the stress integrated through twice as many load steps.
fn path(name: &str, fields: &str) -> Result<(), Failure> {
    let coarse_data = Treatment::parse(name)?;
    let fine_data = Treatment {
        steps: Steps::Double,
        ..coarse_data
    };
    if coarse_data.steps != Steps::All {
        return Err("path needs a route with all load steps".into());
    }
    let kind = Fields::parse(fields)?;
    let options = LmOptions {
        max_evaluations: 500,
        ..Default::default()
    };
    println!(
        "| Tests, {fields} | Load steps | Stress, % | r | Converged | Stress at 0.002, 0/45/90, before | after |\n|---|---|---|---|---|---|---|"
    );
    for fit in read_fits(&stored(name), fields)? {
        if !sound(&fit)? {
            continue;
        }
        let coarse = prepare(&fit.members, coarse_data)?;
        let fine = prepare(&fit.members, fine_data)?;
        let (mut full, mut generators, mut places) = (Vec::new(), Vec::new(), Vec::new());
        for test in &fit.members {
            let all = step_numbers(test, fine_data.route, Steps::Double)?;
            let used = step_numbers(test, coarse_data.route, Steps::All)?;
            let place = (used.iter())
                .map(|step| all.iter().position(|a| a == step))
                .collect::<Option<Vec<_>>>()
                .ok_or("a load step is missing in the doubled data")?;
            places.push((place, all.len()));
            full.push(fine[test].problem()?);
            let problem = coarse[test].problem()?;
            let generator = SensitivityFields::for_model(
                &problem,
                &coarse[test].coords,
                SensitivityOptions::default(),
            )?;
            generators.push((problem, generator));
        }
        let mut params = fit.params;
        let mut converged = false;
        for _ in 0..20 {
            for (i, test) in fit.members.iter().enumerate() {
                let test = &coarse[test];
                let (problem, generator) = &mut generators[i];
                let list: Vec<_> = if kind == Fields::Total {
                    problem.update_sensitivity_fields(generator, params)?;
                    (0..6)
                        .map(|p| (generator.to_gradient(p, &test.coords), generator.scale(p)))
                        .collect()
                } else {
                    let list = symmetric_fields(test)?;
                    list.into_iter().map(|field| (field, 1.0)).collect()
                };
                let (place, all) = &places[i];
                let list: Vec<_> = (list.iter())
                    .map(|(field, scale)| spread(field, *scale, place, *all))
                    .collect();
                full[i].set_virtual_fields(&list)?;
            }
            let next = identify_tests(&full, params, Some(&bounds()), &options)?;
            let pairs = params.values().into_iter().zip(next.params.values());
            let settled = pairs.into_iter().all(|(a, b)| (a / b - 1.0).abs() < 1e-5);
            params = next.params;
            converged = next.converged && (settled || kind != Fields::Total);
            if converged || !next.converged {
                break;
            }
        }
        let [stress, r] = largest_errors(params, fit.params)?;
        let mut low = [String::new(), String::new()];
        for (text, params) in low.iter_mut().zip([fit.params, params]) {
            let m = Material::new(params)?;
            *text = DIRECTIONS
                .map(|a| format!("{:.2}", m.tension(a, &[0.002])[0]))
                .join(", ");
        }
        let steps: Vec<_> = (places.iter())
            .map(|(place, all)| format!("{} in {all}", place.len()))
            .collect();
        println!(
            "| {} | {} | {stress:.3} | {r:.4} | {converged} | {} | {} |",
            fit.group,
            steps.join(", "),
            low[0],
            low[1],
        );
    }
    Ok(())
}

fn export() -> Result<(), Failure> {
    let folder = root().join("data/dn45");
    let (coords, force, old) = read_prepared(&folder)?;
    let new = Test::load("DN-45-3", Route::Prepared)?;
    println!(
        "grids {:?} and {:?}, steps {} and {}",
        old.shape,
        new.deformation.shape,
        force.len(),
        new.force.len()
    );
    let (x, y) = (
        read_2d_array_from_csv(&folder.join("X.csv"))?,
        read_2d_array_from_csv(&folder.join("Y.csv"))?,
    );
    let worst = |a: &Array2<f64>, b: &Array2<f64>| {
        let pairs = a
            .iter()
            .zip(b)
            .filter(|(a, b)| a.is_finite() && b.is_finite());
        pairs.fold((0_usize, 0.0_f64), |(n, m), (a, b)| {
            (n + 1, m.max((a - b).abs()))
        })
    };
    println!(
        "largest difference of X, Y: {:?}, {:?}",
        worst(&x, &new.coords.x),
        worst(&y, &new.coords.y)
    );
    println!("of area: {:?} mm3", worst(&coords.area, &new.coords.area));
    let raw_steps = read_1d_array_from_csv(&root().join("data/dn45/FGlob.csv"))?;
    let (mut largest, mut common) = ([0.0_f64; 4], 0);
    for (t, value) in raw_steps.iter().enumerate() {
        let close = |f: &f64| (f - value).abs() < 1e-3;
        let Some(k) = new.force.values.iter().position(close) else {
            println!("step {t} of dn45, {value:.1} N, is not in the new export");
            continue;
        };
        common += 1;
        let (a, b) = (&old.time_steps[t], &new.deformation.time_steps[k]);
        let grids = [
            (&a.c11, &b.c11),
            (&a.c12, &b.c12),
            (&a.c21, &b.c21),
            (&a.c22, &b.c22),
        ];
        for (m, (a, b)) in largest.iter_mut().zip(grids) {
            *m = m.max(worst(a, b).1);
        }
    }
    println!(
        "{common} common steps; largest difference of F11, F12, F21, F22: {:?}",
        largest.map(|x| format!("{x:.1e}"))
    );
    let extra = new
        .force
        .values
        .iter()
        .filter(|f| !raw_steps.iter().any(|o| (*f - o).abs() < 1e-3));
    println!(
        "only in the new export: {:.1?} N",
        extra.collect::<Vec<_>>()
    );
    let old = Test {
        coords,
        force,
        deformation: old,
        material_angle: 45.0,
        true_stress: None,
    };
    for (name, test) in [("data/dn45", &old), ("new export", &new)] {
        let found = identify(&[test], Fields::Total)?;
        println!(
            "{name}: {:.3?}, SSR {:.4e}, {} of {STARTS} the same, force RMS {:.1} N",
            found.params.values(),
            found.ssr,
            found.same,
            test.force_error(found.params)?[2]
        );
    }
    Ok(())
}

/// Virtual fields which do not depend on the parameters to find, nor on which way the
/// rolling direction leans: the sensitivity fields of the isotropic material with its
/// axes at 0 degrees, and those of `s22` and `s12` at 45 and -45. Scaled as usual.
fn symmetric_fields(test: &Test) -> Result<Vec<VirtualGradient>, FastError> {
    let isotropic = others()[2].1;
    let mut out = Vec::new();
    for (angle, parameters) in [
        (0.0, &[0, 1, 2, 3, 4, 5][..]),
        (45.0, &[3, 5]),
        (-45.0, &[3]),
    ] {
        let mut problem = test.problem()?.with_material_angle(angle)?;
        let mut fields =
            SensitivityFields::for_model(&problem, &test.coords, SensitivityOptions::default())?;
        problem.update_sensitivity_fields(&mut fields, isotropic)?;
        for &i in parameters {
            let scale = fields.scale(i);
            let mut field = fields.to_gradient(i, &test.coords);
            field.displacement.iter_mut().for_each(|u| *u *= scale);
            for step in &mut field.gradient.time_steps {
                for grid in [&mut step.c11, &mut step.c12, &mut step.c21, &mut step.c22] {
                    grid.mapv_inplace(|g| g * scale);
                }
            }
            out.push(field);
        }
    }
    Ok(out)
}

/// Which way the rolling direction leans, with the same virtual fields for all cases, so
/// that the SSRs compare.
fn lean() -> Result<(), Failure> {
    let options = LmOptions {
        max_evaluations: 500,
        ..Default::default()
    };
    let bounds = bounds();
    println!("\n| Tests | Material angles | SSR | Force RMS, % | Converged, same | Parameters |");
    println!("|---|---|---|---|---|---|");
    let combined = ["DN-30-1", "DN-45-3", "DN-60-1"];
    let sound = TESTS
        .iter()
        .filter(|(t, sound)| *sound && !t.starts_with("DN-45"));
    let mut cases: Vec<Vec<&'static str>> = sound.map(|(t, _)| vec![*t]).collect();
    cases.push(combined.to_vec());
    for names in cases {
        let tests = load(&names, Route::Prepared)?;
        let mut problems = Vec::new();
        for name in &names {
            let mut problem = tests[name].problem()?;
            problem.set_virtual_fields(&symmetric_fields(&tests[name])?)?;
            problems.push(problem);
        }
        // Every choice of sign; bit i belongs to test i.
        for signs in 0..1_u32 << names.len() {
            let mut angles = Vec::new();
            let mut turned = Vec::new();
            for (i, problem) in problems.drain(..).enumerate() {
                let sign = if signs >> i & 1 == 1 { -1.0 } else { 1.0 };
                angles.push(sign * tests[names[i]].material_angle);
                turned.push(problem.with_material_angle(angles[i])?);
            }
            problems = turned;
            let mut random = Random(3);
            let mut fits = (0..4)
                .map(|_| identify_tests(&problems, random.start(&bounds), Some(&bounds), &options))
                .collect::<Result<Vec<_>, _>>()?;
            fits.sort_by(|a, b| a.ssr.total_cmp(&b.ssr));
            let best = fits[0].params;
            let errors = names.iter().zip(&angles).map(|(name, angle)| {
                let problem = tests[name].problem()?.with_material_angle(*angle)?;
                let residuals = problem.evaluate(best)?.residuals;
                let square = |v: &[f64]| v.iter().map(|x| x * x).sum::<f64>();
                Ok(100.0 * (square(&residuals) / square(&tests[name].force.values)).sqrt())
            });
            let errors: Vec<f64> = errors.collect::<Result<_, FastError>>()?;
            println!(
                "| {} | {angles:?} | {:.4e} | {errors:.2?} | {} / 4, {} / 4 | {:.3?} |",
                names.join(", "),
                fits[0].ssr,
                fits.iter().filter(|f| f.converged).count(),
                fits.iter().filter(|f| same(&f.params, &best)).count(),
                best.values()
            );
        }
    }
    Ok(())
}

// ------------------------------------------------------------------- known materials

/// Hill48 with these r-values at 0, 45 and 90 degrees.
fn with_lankford(law: [f64; 3], [r0, r45, r90]: [f64; 3]) -> Hill {
    let (g, h) = (1.0 / (1.0 + r0), r0 / (1.0 + r0));
    let f = h / r90;
    let n = (r45 + 0.5) * (f + g);
    let [y0, k, exponent] = law;
    let yields = [f + h, f + g, 2.0 * n].map(|sum| y0 / sum.sqrt());
    Hill::from_values([y0, k, exponent, yields[0], yields[1], yields[2]])
}

/// Flow curve and r-values close to the fit of 30+45+60 (`raw`, total fields), and those
/// of the dogbone tests.
fn known_materials() -> [(&'static str, Hill); 2] {
    [
        (
            "notched",
            with_lankford([171.8, 476.0, 0.455], [1.22, 1.23, 1.35]),
        ),
        (
            "dogbone",
            with_lankford([164.0, 459.0, 0.43], [1.89, 1.38, 2.08]),
        ),
    ]
}

/// The strain of a real test, and what its noise is.
struct Borrowed {
    name: &'static str,
    /// Coordinates and F at the prepared steps, less the modes in time which are noise.
    test: Test,
    measured: Displacements,
    /// RMS noise of F which changes between steps, as measured.
    noise: f64,
}

fn plane_fit(
    measured: &Displacements,
    modes: Modes,
) -> Result<(DeformationField, ModesFound), Failure> {
    let options = FitOptions {
        fit: LocalFit::linear(2.65),
        modes,
        trim: None,
        bending: Bending::Keep,
    };
    Ok(fitted_gradient(measured, &options)?)
}

impl Borrowed {
    fn load(name: &'static str) -> Result<Self, Failure> {
        let folder = root().join(format!("data/dc04/{name}_displacement"));
        let (measured, force) = read_displacements(&folder, 1)?;
        let (field, modes) = plane_fit(&measured, Modes::Automatic)?;
        let noise = modes.noise.ok_or("too few load steps")?;
        println!(
            "{name}: {} steps, {} modes kept, noise of F {:.1}e-6",
            force.len(),
            modes.kept,
            1e6 * noise
        );
        let area = cell_areas(&field.x, &field.y);
        Ok(Self {
            name,
            test: Test {
                coords: Coords {
                    x: field.x,
                    y: field.y,
                    area,
                },
                // The balanced stress gives the external work.
                force: Force::from_vec(vec![0.0; force.len()]),
                deformation: field.deformation,
                material_angle: 90.0 - pull(name),
                true_stress: None,
            },
            measured,
            noise,
        })
    }

    /// A test of the known material whose rolling direction lies at `sign` times the
    /// angle of the test, to be fitted with the angle of the test. With a seed, F has the
    /// noise of white displacement noise after the local fit, as strong as measured.
    fn synthetic(&self, truth: Hill, sign: f64, seed: Option<u64>) -> Result<Test, Failure> {
        let test = &self.test;
        let turned = test
            .problem()?
            .with_material_angle(sign * test.material_angle)?;
        let mut history = StressHistory::for_strain(turned.strain());
        FastModel::new(ELASTICITY, truth)?.stress_into(turned.strain(), &mut history)?;
        let mut stress = history.to_time_series(turned.strain());
        let Elasticity {
            youngs_modulus,
            poisson_ratio,
        } = ELASTICITY;
        apply_elastic_volume_change(&mut stress, youngs_modulus, poisson_ratio);
        let mut deformation = test.deformation.clone();
        if let Some(seed) = seed {
            let mut random = Random(seed);
            let mut noise = Displacements {
                x: self.measured.x.clone(),
                y: self.measured.y.clone(),
                steps: self.measured.steps.clone(),
                uz: None,
            };
            // Small, so that F stays close to one; the fit is linear.
            for (ux, uy) in &mut noise.steps {
                for grid in [ux, uy] {
                    grid.mapv_inplace(|u| u * 0.0 + 1e-4 * random.normal());
                }
            }
            let (field, modes) = plane_fit(&noise, Modes::All)?;
            let factor = self.noise / modes.noise.ok_or("too few load steps")?;
            for (step, noise) in
                (deformation.time_steps.iter_mut()).zip(&field.deformation.time_steps)
            {
                step.c11
                    .zip_mut_with(&noise.c11, |f, n| *f += factor * (n - 1.0));
                step.c22
                    .zip_mut_with(&noise.c22, |f, n| *f += factor * (n - 1.0));
                step.c12.zip_mut_with(&noise.c12, |f, n| *f += factor * n);
                step.c21.zip_mut_with(&noise.c21, |f, n| *f += factor * n);
            }
        }
        Ok(Test {
            coords: Coords {
                x: test.coords.x.clone(),
                y: test.coords.y.clone(),
                area: test.coords.area.clone(),
            },
            force: Force::from_vec(test.force.values.clone()),
            deformation,
            material_angle: test.material_angle,
            true_stress: Some(stress),
        })
    }
}

/// Errors of a material: largest RMS difference of the flow curves in tension in %, and
/// largest difference of the r-values, both over every 5 degrees from 0 to 90.
fn largest_errors(found: Hill, truth: Hill) -> Result<[f64; 2], Failure> {
    let (found, truth) = (Material::new(found)?, Material::new(truth)?);
    let strain = grid(0.002, 0.1);
    let mut worst = [0.0_f64; 2];
    for angle in (0..=90).step_by(5).map(f64::from) {
        let curves = differences(
            &found.tension(angle, &strain),
            &truth.tension(angle, &strain),
        );
        let r = found.criterion.lankford(angle) - truth.criterion.lankford(angle);
        worst = [worst[0].max(curves[0]), worst[1].max(r.abs())];
    }
    Ok(worst)
}

/// Limits in % and in r within which a fit is true: with exact strain, and with noise.
const TRUE_EXACT: [f64; 2] = [0.1, 0.01];
const TRUE_NOISE: [f64; 2] = [3.0, 0.2];
const SEEDS: [u64; 3] = [101, 102, 103];

/// Known materials on borrowed strain, by the design in `studies/dc04/fixed-fields.md`.
fn truth(what: &str) -> Result<(), Failure> {
    let (groups, seeds): (&[&[&str]], Vec<Option<u64>>) = match what {
        "exact" => (
            &[
                &["DN-30-1"],
                &["DN-45-3"],
                &["DN-60-1"],
                &["DN-60-2"],
                &["DN-30-1", "DN-45-3"],
                &["DN-30-1", "DN-60-1"],
                &["DN-45-3", "DN-60-1"],
                &["DN-30-1", "DN-45-3", "DN-60-1"],
            ],
            vec![None],
        ),
        "noise" => (
            &[
                &["DN-30-1"],
                &["DN-45-3"],
                &["DN-60-1"],
                &["DN-30-1", "DN-45-3"],
                &["DN-30-1", "DN-60-1"],
                &["DN-45-3", "DN-60-1"],
                &["DN-30-1", "DN-45-3", "DN-60-1"],
            ],
            SEEDS.map(Some).to_vec(),
        ),
        "sign" => (
            &[
                &["DN-60-1"],
                &["DN-45-3", "DN-60-1"],
                &["DN-30-1", "DN-45-3", "DN-60-1"],
            ],
            vec![None, Some(SEEDS[0])],
        ),
        _ => return Err("use truth exact, truth noise or truth sign".into()),
    };
    let mut names: Vec<&'static str> = groups.iter().flat_map(|g| g.iter().copied()).collect();
    names.sort_unstable();
    names.dedup();
    let borrowed = names
        .iter()
        .map(|n| Borrowed::load(n))
        .collect::<Result<Vec<_>, _>>()?;
    println!(
        "\n| Material | Tests | Seed | Fields | Stress error, % | r error | Curves at 0/45/90, mean % | r, 0/45/90 | Best is true | Starts at the best, at a true, converged | False minima | On bounds |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|---|");
    for (material, known) in known_materials() {
        for seed in &seeds {
            // DN-60 alone leans the other way in the check of the sign.
            let tests = (borrowed.iter())
                .map(|b| {
                    let sign = if what == "sign" && b.name.starts_with("DN-60") {
                        -1.0
                    } else {
                        1.0
                    };
                    // Every test has noise of its own.
                    let index = names.iter().position(|n| *n == b.name).expect("listed") as u64;
                    b.synthetic(known, sign, seed.map(|s| 1000 * (index + 1) + s))
                })
                .collect::<Result<Vec<_>, _>>()?;
            for group in groups {
                let members: Vec<&Test> = (names.iter().zip(&tests))
                    .filter(|(n, _)| group.contains(n))
                    .map(|(_, t)| t)
                    .collect();
                for (fields, kind) in [("total", Fields::Total), ("fixed", Fields::Fixed)] {
                    if seed.is_none() && what == "exact" {
                        for (test, name) in members.iter().zip(*group) {
                            let largest = (test.problem()?.evaluate(known)?.residuals.iter())
                                .fold(0.0_f64, |m, r| m.max(r.abs()));
                            if largest > 0.01 {
                                return Err(format!("{name}: {largest} N at the truth").into());
                            }
                        }
                    }
                    let found = identify(&members, kind)?;
                    let limits = if seed.is_none() {
                        TRUE_EXACT
                    } else {
                        TRUE_NOISE
                    };
                    let within = |p: &Hill| -> Result<bool, Failure> {
                        let e = largest_errors(*p, known)?;
                        Ok(e[0] <= limits[0] && e[1] <= limits[1])
                    };
                    let [stress, r] = largest_errors(found.params, known)?;
                    let (mut at_true, mut wrong) = (0, Vec::<Hill>::new());
                    for end in &found.ends {
                        if within(end)? {
                            at_true += 1;
                        } else if !wrong.iter().any(|w| same(w, end)) {
                            wrong.push(*end);
                        }
                    }
                    let [ours, reference] = [Material::new(found.params)?, Material::new(known)?];
                    let strain = grid(0.002, 0.1);
                    let curves = DIRECTIONS.map(|a| {
                        let d =
                            differences(&ours.tension(a, &strain), &reference.tension(a, &strain));
                        format!("{:+.2}", d[1])
                    });
                    println!(
                        "| {material} | {} | {} | {fields} | {stress:.2} | {r:.3} | {} | {} | {} | {}, {at_true}, {} | {} | {:?} |",
                        group.join(", "),
                        seed.map_or("exact".into(), |s| s.to_string()),
                        curves.join(", "),
                        DIRECTIONS
                            .map(|a| format!("{:.2}", ours.criterion.lankford(a)))
                            .join(", "),
                        if found.converged > 0 && within(&found.params)? {
                            "yes"
                        } else {
                            "NO"
                        },
                        found.same,
                        found.converged,
                        wrong.len(),
                        bounds().active(&found.params),
                    );
                }
            }
        }
    }
    Ok(())
}

/// One test per angle fitted together with right and wrong material angles.
fn angles() -> Result<(), Failure> {
    let names = ["DN-30-1", "DN-45-3", "DN-60-1"];
    let mut tests = load(&names, Route::Prepared)?;
    println!(
        "| Material angles of {} | Total fields: SSR | Force RMS, % | Same | Parameters |",
        names.join(", ")
    );
    println!("|---|---|---|---|---|");
    for (what, wrong) in [
        ("90 - pull", [60.0, 45.0, 30.0]),
        ("pull", [30.0, 45.0, 60.0]),
        ("mirrored, pull - 90", [-60.0, -45.0, -30.0]),
        ("mirrored, -pull", [-30.0, -45.0, -60.0]),
        ("all 45", [45.0; 3]),
    ] {
        for (name, angle) in names.iter().zip(wrong) {
            tests.get_mut(name).expect("loaded").material_angle = angle;
        }
        let members: Vec<&Test> = names.iter().map(|n| &tests[n]).collect();
        let found = identify(&members, Fields::Total)?;
        let errors = members.iter().map(|t| Ok(t.force_error(found.params)?[0]));
        let errors: Vec<f64> = errors.collect::<Result<_, FastError>>()?;
        println!(
            "| {what}: {wrong:?} | {:.4e} | {errors:.2?} | {} / {STARTS} | {:.3?} |",
            found.ssr,
            found.same,
            found.params.values()
        );
    }
    Ok(())
}

fn main() -> Result<(), Failure> {
    let threads = std::env::var("DC04_THREADS").map_or(Ok(4), |t| t.parse())?;
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()?;
    let args: Vec<String> = std::env::args().skip(1).collect();
    let route = || Route::parse(args.get(1).map_or("", String::as_str));
    match args.first().map(String::as_str) {
        Some("export") => export(),
        Some("angles") => angles(),
        Some("lean") => lean(),
        Some("fit") => {
            let fields = args.get(2).map_or("total", String::as_str);
            fit(args.get(1).map_or("", String::as_str), fields, args.get(3..).unwrap_or_default())
        }
        Some("report") => report(route()?),
        Some("edges") => edges(),
        Some("orders") => orders(args.get(1).map_or(Ok(0), |n| n.parse())?),
        Some("compare") => compare(args.get(1..).unwrap_or_default()),
        Some("path") => path(args.get(1).map_or("", String::as_str), args.get(2).map_or("total", String::as_str)),
        Some("bending") => print_bending(route()?, args.get(2).map_or("total", String::as_str)),
        Some("truth") => truth(args.get(1).map_or("", String::as_str)),
        _ => Err(
            "use export, angles, lean, fit, report, edges, orders, bending, compare, path or truth; see the top of studies/dc04/dc04.rs"
                .into(),
        ),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn routes_with_rows_and_load_steps_are_told_apart() {
        let plain = Treatment::parse("raw").unwrap();
        assert!(plain.route == Route::Raw && plain.correction.is_none());
        assert_eq!((plain.ends, plain.steps), (0, Steps::All));
        let all = Treatment::parse("quadratic+3:ends8:odd").unwrap();
        assert!(all.route == Route::Quadratic);
        assert_eq!(all.correction.map(|c| (c.order, c.sign)), Some((3, 1.0)));
        assert_eq!((all.ends, all.steps), (8, Steps::Odd));
        let control = Treatment::parse("prepared-4:ends2").unwrap();
        assert_eq!(control.correction.map(|c| c.sign), Some(-1.0));
        assert_eq!(control.ends, 2);
        for wrong in [
            "raw:ends0",
            "raw:ends",
            "raw:odd:ends8",
            "raw:even:odd",
            "raw:ends8:ends8",
            "raw:8",
            "raw:",
            "prepared:double",
            "table7:double",
            "raw+:ends8",
        ] {
            assert!(Treatment::parse(wrong).is_err(), "{wrong}");
        }
        assert_ne!(stored("raw+3:ends8"), stored("raw+3"));
    }

    const ROWS: usize = 24;
    const COLS: usize = 12;
    const PITCH: f64 = 0.5;
    /// Numbers of the load steps, and the curvature 22 of the sheet at each, in 1/mm. It
    /// does not follow the load, so that a wrong pairing shows.
    const NUMBERS: [f64; 5] = [10.0, 20.0, 40.0, 50.0, 60.0];
    const CURVATURE: [f64; 5] = [1e-4, 9e-4, 2e-4, 7e-4, 4e-4];
    /// The gradient 22 of the middle of the sheet at the last row and last load step.
    const LARGEST: f64 = 5e-4;

    fn grid(f: impl Fn(f64, f64) -> f64) -> Array2<f64> {
        let at = |k: usize, count: usize| PITCH * (k as f64 - 0.5 * (count - 1) as f64);
        Array2::from_shape_fn((ROWS, COLS), |(i, j)| f(at(j, COLS), -at(i, ROWS)))
    }

    /// 1 at the middle of the first row, falling to 0.5 at the last.
    fn along(y: f64) -> f64 {
        0.75 + 0.25 * y / (0.5 * PITCH * (ROWS - 1) as f64)
    }

    /// F22 - 1 of the middle of the sheet at a load step.
    fn middle(step: usize, y: f64) -> f64 {
        LARGEST * (step + 1) as f64 / 5.0 * along(y)
    }

    /// A strip which bends in its length, measured at its face, and its stereo DIC.
    fn bent_strip() -> (Test, OutOfPlane) {
        let steps = (0..NUMBERS.len()).map(|t| Gradient2D {
            c11: grid(|_, _| 1.0),
            c12: grid(|_, _| 0.0),
            c21: grid(|_, _| 0.0),
            c22: grid(|_, y| 1.0 + middle(t, y) - 0.5 * THICKNESS * CURVATURE[t]),
        });
        let deformation = GradientSeries {
            time_steps: steps.collect(),
            shape: (ROWS, COLS),
        };
        let area = Array2::from_elem((ROWS, COLS), THICKNESS * PITCH * PITCH);
        let test = Test {
            coords: Coords::from_arrays(grid(|x, _| x), grid(|_, y| y), area),
            force: Force::from_vec((1..=5).map(|t| 100.0 * f64::from(t)).collect()),
            deformation,
            material_angle: 45.0,
            true_stress: None,
        };
        let measured = Displacements {
            x: grid(|x, _| x),
            y: grid(|_, y| y),
            steps: vec![(grid(|_, _| 0.0), grid(|_, _| 0.0)); 5],
            uz: Some(CURVATURE.map(|k| grid(|_, y| 0.5 * k * y * y)).to_vec()),
        };
        let times = NUMBERS.to_vec();
        (test, OutOfPlane { measured, times })
    }

    fn treated(how: &str) -> Test {
        let (mut test, stereo) = bent_strip();
        let how = Treatment::parse(how).unwrap();
        test.treat("strip", how, Some((stereo, NUMBERS.to_vec())))
            .unwrap();
        test
    }

    #[test]
    fn rows_and_load_steps_are_left_out_after_bending() {
        let whole = treated("raw+2");
        let height = PITCH * ROWS as f64;
        assert!((whole.coords.calc_roi_height() - height).abs() < 1e-9);
        for (how, steps) in [
            ("raw+2:ends3", &[0, 1, 2, 3, 4][..]),
            ("raw+2:ends3:odd", &[1, 3, 4]),
        ] {
            let test = treated(how);
            assert_eq!(test.deformation.shape, (ROWS - 6, COLS));
            assert_eq!(test.deformation.ntime(), steps.len());
            assert!((test.coords.calc_roi_height() - (height - 6.0 * PITCH)).abs() < 1e-9);
            for (i, &t) in steps.iter().enumerate() {
                assert_eq!(test.force.values[i], 100.0 * (t + 1) as f64);
                let [kept, all] = [&test, &whole].map(|s| &s.deformation.time_steps);
                for ((row, col), &f) in kept[i].c22.indexed_iter() {
                    // The same as without rows removed, to the last bit, and right.
                    assert_eq!(f, all[t].c22[[row + 3, col]]);
                    let y = test.coords.y[[row, col]];
                    assert_eq!(y, whole.coords.y[[row + 3, col]]);
                    assert!(
                        (f - 1.0 - middle(t, y)).abs() < 2e-6,
                        "{how} {t} {row}: {f}"
                    );
                }
            }
        }
    }

    /// The force of the uniform field is the mean of the stress over the region which is
    /// left, times the cross-section, and does not depend on how many rows are removed
    /// where the stress is the same along the strip.
    #[test]
    fn the_shorter_region_carries_the_same_force() {
        let (mut test, _) = bent_strip();
        for (t, f) in test.deformation.time_steps.iter_mut().enumerate() {
            let axial = LARGEST * (t + 1) as f64 / 5.0;
            f.c22.fill(1.0 + axial);
            f.c11.fill(1.0 - ELASTICITY.poisson_ratio * axial);
        }
        let section = THICKNESS * PITCH * COLS as f64;
        let strong = Hill::from_values([300.0, 100.0, 0.5, 300.0, 300.0, 173.2]);
        let mut forces = Vec::new();
        for ends in [0, 3, 8] {
            test.remove_ends(ends).unwrap();
            let found = test.problem().unwrap().evaluate(strong).unwrap();
            let force = found.residuals.iter().zip(&test.force.values);
            forces.push(force.map(|(r, f)| r + f).collect::<Vec<_>>());
        }
        let expected = ELASTICITY.youngs_modulus * LARGEST * section;
        let last = forces[0].last().unwrap();
        assert!((last / expected - 1.0).abs() < 2e-3, "{last} {expected}");
        for other in &forces[1..] {
            for (a, b) in other.iter().zip(&forces[0]) {
                assert!((a / b - 1.0).abs() < 1e-7, "{a} {b}");
            }
        }
    }

    #[test]
    fn fields_of_fewer_steps_are_spread_over_all() {
        let mut field = VirtualGradient::uniform_tension((2, 3), 2, 4.0);
        field.displacement = vec![1.0, 2.0];
        let out = spread(&field, 3.0, &[1, 3], 4);
        assert_eq!(out.displacement, [0.0, 3.0, 0.0, 6.0]);
        assert_eq!(out.at_time(0).at_point(0, 0), [0.0; 4]);
        let used = field.at_time(1).at_point(1, 2).map(|g| 3.0 * g);
        assert_eq!(out.at_time(3).at_point(1, 2), used);
    }
}
