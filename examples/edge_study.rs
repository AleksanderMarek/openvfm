//! What the way from displacements to F loses near free edges, and what that does to
//! the flow curve.
//!
//! `cargo run --release --example edge_study -- SPECIMEN [--method LIST]`
//!
//! SPECIMEN is `demonstrator`, `hole` or `hole-ludwik`; `docs/perf-log.md`, "Free
//! edges", says what they are and how they were judged. Folders are read from `data/`.
//!
//! `--method LIST`  separated by commas, each one of
//!     exact             F of the finite element model
//!     p:ORDER:SIGMA     local fit of the library
//!     edges:SIGMA       `--method quadratic` of the command line
//!     q:ORDER:EDGE:RAMP:SIGMA[:RIDGE]
//!                       prototype: the width is EDGE at the edge and SIGMA from RAMP
//!                       points further inside, and the terms above order 1 are held
//!                       back by RIDGE
//!     n:ORDER:SIGMA[:RIDGE]
//!                       prototype: the width at every point is such that the sum of
//!                       the weights is that of a complete window of SIGMA
//!     x:METHOD          METHOD with exact F at points near free edges
//!   with `+s` behind, no shear on the free edge; with `+mN`, the difference from the
//!   plane fit is reduced to N modes in time, automatic for 0.

use std::error::Error;
use std::path::{Path, PathBuf};

use nalgebra::{DMatrix, DVector};
use ndarray::Array2;
use rayon::prelude::*;
use vfm_rust::bending::Bending;
use vfm_rust::datasets::{Measurements, deformation_from_folder};
use vfm_rust::displacement::{Displacements, cell_areas};
use vfm_rust::fast::{
    Bounds, Elasticity, FastModel, LinearHardeningParams, LmOptions, LudwikParams, Parameters,
    Problem, SensitivityFields, SensitivityKind, SensitivityOptions, UpdateRule, identify_tests,
    identify_tests_with_sensitivity,
};
use vfm_rust::kinematics::log_strain;
use vfm_rust::local_fit::{FitOptions, LocalFit, fitted_fields, fitted_fields_at_edges};
use vfm_rust::models::Coords;
use vfm_rust::modes::{Modes, keep_modes};
use vfm_rust::{Force, GradientSeries, VirtualGradient};

const THICKNESS: f64 = 1.5;
/// Within this distance of a free edge, in grid points, noise is raised.
const RAISED_WITHIN: f64 = 5.0;
const RAISED: f64 = 1.4;
/// Distance to the free edge, in grid points, up to which `x:` takes exact F.
const EXACT_WITHIN: f64 = 8.0;
/// Upper ends of the bins of the distance to the free edge, in grid points.
const BINS: [f64; 5] = [1.5, 2.5, 4.5, 8.5, f64::INFINITY];
const METHODS: &str = "exact,p:1:2.65,x:p:1:2.65,p:2:2.65";

type Result<T> = std::result::Result<T, Box<dyn Error>>;

trait Law: Parameters {
    const START: Self;
    const BOUNDS: Option<Bounds<Self>>;
    fn stress(&self, p: f64) -> f64;
}

impl Law for LudwikParams {
    const START: Self = Self {
        y0: 300.0,
        k: 1000.0,
        n: 0.6,
    };
    const BOUNDS: Option<Bounds<Self>> = Some(Bounds {
        lower: Self {
            y0: 10.0,
            k: 10.0,
            n: 0.05,
        },
        upper: Self {
            y0: 2000.0,
            k: 10_000.0,
            n: 1.0,
        },
    });
    fn stress(&self, p: f64) -> f64 {
        self.y0 + self.k * p.powf(self.n)
    }
}

impl Law for LinearHardeningParams {
    const START: Self = Self {
        y0: 210.0,
        h: 1600.0,
    };
    const BOUNDS: Option<Bounds<Self>> = None;
    fn stress(&self, p: f64) -> f64 {
        self.y0 + self.h * p
    }
}

/// Distances in grid points to the nearest place without data.
struct Distances {
    /// To the free edge: a place in one of the rows of the grid.
    free: Array2<f64>,
    /// To any, also above the first and below the last row.
    any: Array2<f64>,
}

impl Distances {
    fn new(x: &Array2<f64>) -> Self {
        let (rows, cols) = x.dim();
        let missing = |r: isize, c: isize| {
            r < 0 || c < 0 || x.get((r as usize, c as usize)).is_none_or(|v| v.is_nan())
        };
        const REACH: isize = 12;
        let distance = |free: bool| {
            Array2::from_shape_fn((rows, cols), |(r, c)| {
                let (r, c) = (r as isize, c as isize);
                if missing(r, c) {
                    return f64::NAN;
                }
                let mut least = f64::INFINITY;
                for i in -REACH..=REACH {
                    for j in -REACH..=REACH {
                        let outside = r + i < 0 || r + i >= rows as isize;
                        if !(free && outside) && missing(r + i, c + j) {
                            least = least.min((i as f64).hypot(j as f64));
                        }
                    }
                }
                least
            })
        };
        Self {
            free: distance(true),
            any: distance(false),
        }
    }
}

struct Test {
    name: String,
    measured: Displacements,
    force: Force,
}

fn load(name: &str, folder: &Path, force: &Path) -> Result<Test> {
    Ok(Test {
        name: name.to_string(),
        measured: Displacements::from_folder(folder)?,
        force: Force::from_csv(&force.join("FGlob.csv"))?,
    })
}

/// `noisy` with its noise raised near free edges.
fn raise(noisy: &Test, clean: &Test, distances: &Distances) -> Test {
    let (x, y) = (&noisy.measured.x, &noisy.measured.y);
    let points: Vec<_> = x
        .indexed_iter()
        .filter(|(_, v)| v.is_finite())
        .map(|(at, _)| at)
        .collect();
    let terms = DMatrix::from_fn(points.len(), 3, |i, j| {
        [1.0, x[points[i]] - 10.0, y[points[i]] - 10.0][j]
    });
    let svd = terms.clone().svd(true, true);
    let raised = |noisy: &Array2<f64>, clean: &Array2<f64>| {
        let noise =
            DVector::from_iterator(points.len(), points.iter().map(|&p| noisy[p] - clean[p]));
        let plane = &terms
            * svd
                .solve(&noise, 1e-12)
                .unwrap_or_else(|_| DVector::zeros(3));
        let mut out = noisy.clone();
        for (i, &p) in points.iter().enumerate() {
            if distances.free[p] <= RAISED_WITHIN {
                out[p] += (RAISED - 1.0) * (noise[i] - plane[i]);
            }
        }
        out
    };
    let steps = noisy.measured.steps.iter().zip(&clean.measured.steps);
    Test {
        name: format!("{} raised", noisy.name),
        measured: Displacements {
            x: x.clone(),
            y: y.clone(),
            steps: steps
                .map(|((nx, ny), (cx, cy))| (raised(nx, cx), raised(ny, cy)))
                .collect(),
            uz: None,
        },
        force: Force::from_vec(noisy.force.values.clone()),
    }
}

#[derive(Clone, Debug)]
enum Space {
    Exact,
    Library(LocalFit),
    Edges(f64),
    Prototype(Prototype),
    ExactAtEdges(Box<Method>),
}

#[derive(Clone, Copy, Debug)]
struct Prototype {
    order: usize,
    edge: f64,
    ramp: f64,
    sigma: f64,
    ridge: f64,
}

#[derive(Clone, Debug)]
struct Method {
    name: String,
    space: Space,
    no_shear: bool,
    modes: Option<usize>,
}

impl Method {
    fn parse(name: &str) -> Result<Self> {
        if let Some(inner) = name.strip_prefix("x:") {
            return Ok(Self {
                name: name.to_string(),
                space: Space::ExactAtEdges(Box::new(Self::parse(inner)?)),
                no_shear: false,
                modes: None,
            });
        }
        let mut parts = name.split('+');
        let head = parts.next().unwrap_or_default();
        let (mut no_shear, mut modes) = (false, None);
        for extra in parts {
            match extra.strip_prefix('m') {
                Some(n) => modes = Some(n.parse()?),
                None if extra == "s" => no_shear = true,
                None => return Err(format!("unknown method {name}").into()),
            }
        }
        let numbers = |parts: &[&str]| -> Result<Vec<f64>> {
            Ok(parts
                .iter()
                .map(|p| p.parse())
                .collect::<std::result::Result<_, _>>()?)
        };
        let parts: Vec<&str> = head.split(':').collect();
        let space = match parts[..] {
            ["exact"] => Space::Exact,
            ["p", order, sigma] => Space::Library(LocalFit {
                order: order.parse()?,
                sigma: sigma.parse()?,
                edge_weight: 1.0,
            }),
            ["edges", sigma] => Space::Edges(sigma.parse()?),
            ["q", order, ref rest @ ..] => {
                let rest = numbers(rest)?;
                let [edge, ramp, sigma, ref ridge @ ..] = rest[..] else {
                    return Err(format!("unknown method {name}").into());
                };
                Space::Prototype(Prototype {
                    order: order.parse()?,
                    edge,
                    ramp,
                    sigma,
                    ridge: ridge.first().copied().unwrap_or(0.0),
                })
            }
            ["n", order, sigma, ref ridge @ ..] => Space::Prototype(Prototype {
                order: order.parse()?,
                edge: sigma.parse()?,
                ramp: 0.0,
                sigma: sigma.parse()?,
                ridge: numbers(ridge)?.first().copied().unwrap_or(0.0),
            }),
            _ => return Err(format!("unknown method {name}").into()),
        };
        Ok(Self {
            name: name.to_string(),
            space,
            no_shear,
            modes,
        })
    }

    fn run(
        &self,
        measured: &Displacements,
        exact: &GradientSeries,
        distances: &Distances,
    ) -> Result<GradientSeries> {
        let mut f = match &self.space {
            Space::Exact => exact.clone(),
            Space::Library(fit) => {
                let options = FitOptions {
                    fit: *fit,
                    modes: Modes::All,
                    trim: None,
                    // The sheets are flat.
                    bending: Bending::Keep,
                };
                fitted_fields(measured, THICKNESS, &options)?.0.deformation
            }
            Space::Edges(sigma) => {
                let modes = Modes::All;
                fitted_fields_at_edges(measured, THICKNESS, *sigma, modes, None, Bending::Keep)?
                    .0
                    .deformation
            }
            Space::Prototype(p) => p.fit(measured, distances),
            Space::ExactAtEdges(method) => {
                let mut f = method.run(measured, exact, distances)?;
                for (f, exact) in f.time_steps.iter_mut().zip(&exact.time_steps) {
                    for ((r, c), &d) in distances.free.indexed_iter() {
                        if d <= EXACT_WITHIN {
                            f.set_point(r, c, exact.at_point(r, c));
                        }
                    }
                }
                f
            }
        };
        if let Some(modes) = self.modes {
            let options = FitOptions {
                fit: LocalFit::linear(2.65),
                modes: Modes::All,
                trim: None,
                bending: Bending::Keep,
            };
            let plane = fitted_fields(measured, THICKNESS, &options)?.0.deformation;
            let combine = |a: &mut GradientSeries, b: &GradientSeries, sign: f64| {
                for (a, b) in a.time_steps.iter_mut().zip(&b.time_steps) {
                    let Gradient2DParts(parts) = parts(a);
                    for (a, b) in parts.into_iter().zip(b.components()) {
                        a.zip_mut_with(b, |a, b| *a += sign * b);
                    }
                }
            };
            let mut difference = f;
            combine(&mut difference, &plane, -1.0);
            // `keep_modes` works on F - I.
            let identity = |f: &mut GradientSeries, by: f64| {
                for f in &mut f.time_steps {
                    f.c11.mapv_inplace(|v| v + by);
                    f.c22.mapv_inplace(|v| v + by);
                }
            };
            identity(&mut difference, 1.0);
            let modes = if modes == 0 {
                Modes::Automatic
            } else {
                Modes::Count(modes)
            };
            keep_modes(&mut difference, modes)?;
            identity(&mut difference, -1.0);
            combine(&mut difference, &plane, 1.0);
            f = difference;
        }
        if self.no_shear {
            remove_shear(&mut f, &measured.y, distances);
        }
        Ok(f)
    }
}

struct Gradient2DParts<'a>([&'a mut Array2<f64>; 4]);

fn parts(f: &mut vfm_rust::models::Gradient2D) -> Gradient2DParts<'_> {
    Gradient2DParts([&mut f.c11, &mut f.c12, &mut f.c21, &mut f.c22])
}

/// In an isotropic material without traction, stretches are along and across the edge.
/// Takes the shear in those axes out of `F` at the points next to a free edge, by a
/// change of `du_t / dn` alone.
fn remove_shear(f: &mut GradientSeries, y: &Array2<f64>, distances: &Distances) {
    let (rows, cols) = distances.free.dim();
    let up = if increases(y) { 1.0 } else { -1.0 };
    let normals: Vec<_> = distances
        .free
        .indexed_iter()
        .filter(|&(_, &d)| d < 1.5)
        .filter_map(|((r, c), _)| {
            // Towards the missing places around the point.
            let (mut nx, mut ny) = (0.0, 0.0);
            for i in -4_isize..=4 {
                for j in -4_isize..=4 {
                    let (ri, cj) = (r as isize + i, c as isize + j);
                    if ri < 0 || ri >= rows as isize {
                        continue;
                    }
                    let missing = cj < 0
                        || cj >= cols as isize
                        || distances.free[[ri as usize, cj as usize]].is_nan();
                    if missing {
                        let w = (-((i * i + j * j) as f64) / 8.0).exp();
                        nx += w * j as f64;
                        ny += w * i as f64;
                    }
                }
            }
            let length = f64::hypot(nx, ny);
            (length > 0.0).then(|| ((r, c), [nx / length, up * ny / length]))
        })
        .collect();
    for f in &mut f.time_steps {
        for &((r, c), [nx, ny]) in &normals {
            let [f11, f12, f21, f22] = f.at_point(r, c);
            let (tx, ty) = (-ny, nx);
            let fn_ = [f11 * nx + f12 * ny, f21 * nx + f22 * ny];
            let ft = [f11 * tx + f12 * ty, f21 * tx + f22 * ty];
            let share = (fn_[0] * ft[0] + fn_[1] * ft[1]) / (ft[0] * ft[0] + ft[1] * ft[1]);
            let d = [-share * ft[0], -share * ft[1]];
            f.set_point(
                r,
                c,
                [
                    f11 + d[0] * nx,
                    f12 + d[0] * ny,
                    f21 + d[1] * nx,
                    f22 + d[1] * ny,
                ],
            );
        }
    }
}

/// The width at which the weights of the points around `at` have the sum of a complete
/// window of `sigma`, at most twice `sigma`.
fn even_width(x: &Array2<f64>, at: (usize, usize), sigma: f64) -> f64 {
    let sum = |width: f64, all: bool| {
        let reach = (3.0 * sigma).ceil() as isize * 2;
        let mut sum = 0.0;
        for i in -reach..=reach {
            for j in -reach..=reach {
                let (r, c) = (at.0 as isize + i, at.1 as isize + j);
                let point = r >= 0
                    && c >= 0
                    && x.get((r as usize, c as usize))
                        .is_some_and(|x| x.is_finite());
                if all || point {
                    sum += (-0.5 * (i * i + j * j) as f64 / (width * width)).exp();
                }
            }
        }
        sum
    };
    let wanted = sum(sigma, true);
    let (mut low, mut high) = (sigma, 2.0 * sigma);
    for _ in 0..20 {
        let middle = 0.5 * (low + high);
        if sum(middle, false) < wanted {
            low = middle;
        } else {
            high = middle;
        }
    }
    0.5 * (low + high)
}

impl Prototype {
    fn fit(&self, measured: &Displacements, distances: &Distances) -> GradientSeries {
        let (rows, cols) = measured.x.dim();
        let ntime = measured.steps.len();
        let points: Vec<_> = measured
            .x
            .indexed_iter()
            .filter(|(_, x)| x.is_finite())
            .map(|(at, _)| at)
            .collect();
        let gap = |of: &Array2<f64>, along: (usize, usize)| {
            let pairs = of.indexed_iter().filter_map(|((r, c), a)| {
                let b = of.get((r + along.0, c + along.1))?;
                Some(b - a).filter(|gap| gap.is_finite())
            });
            pairs.into_iter().next().unwrap_or(f64::NAN)
        };
        let pitch = [gap(&measured.x, (0, 1)), gap(&measured.y, (1, 0))];
        let found: Vec<Vec<[f64; 4]>> = points
            .par_iter()
            .map(|&(row, col)| {
                let d = distances.any[[row, col]];
                let sigma = if self.ramp > 0.0 {
                    let inside = ((d - 1.0) / self.ramp).clamp(0.0, 1.0);
                    self.edge + (self.sigma - self.edge) * inside
                } else {
                    even_width(&measured.x, (row, col), self.sigma)
                };
                let reach = (3.0 * sigma).ceil() as usize;
                let mut near = Vec::new();
                for r in row.saturating_sub(reach)..(row + reach + 1).min(rows) {
                    for c in col.saturating_sub(reach)..(col + reach + 1).min(cols) {
                        if measured.x[[r, c]].is_finite() {
                            let dx = (c as f64 - col as f64) / sigma;
                            let dy = (r as f64 - row as f64) / sigma;
                            near.push((r, c, dx, dy, (-0.25 * (dx * dx + dy * dy)).exp()));
                        }
                    }
                }
                let powers: Vec<(i32, i32)> = (0..=self.order as i32)
                    .flat_map(|order| (0..=order).map(move |p| (order - p, p)))
                    .collect();
                let extra = if self.ridge > 0.0 {
                    powers.len() - 3
                } else {
                    0
                };
                let a =
                    DMatrix::from_fn(near.len() + extra, powers.len(), |i, j| match near.get(i) {
                        Some(&(_, _, dx, dy, w)) => w * dx.powi(powers[j].0) * dy.powi(powers[j].1),
                        None if i - near.len() + 3 == j => self.ridge.sqrt(),
                        None => 0.0,
                    });
                let inverse = a
                    .pseudo_inverse(1e-9)
                    .unwrap_or_else(|_| DMatrix::zeros(6, 6));
                (0..ntime)
                    .map(|t| {
                        let (ux, uy) = &measured.steps[t];
                        let mut f = [0.0; 4];
                        for (i, &(r, c, _, _, w)) in near.iter().enumerate() {
                            let wx = inverse[(1, i)] * w / (sigma * pitch[0]);
                            let wy = inverse[(2, i)] * w / (sigma * pitch[1]);
                            let (ux, uy) = (ux[[r, c]], uy[[r, c]]);
                            f[0] += wx * ux;
                            f[1] += wy * ux;
                            f[2] += wx * uy;
                            f[3] += wy * uy;
                        }
                        [1.0 + f[0], f[1], f[2], 1.0 + f[3]]
                    })
                    .collect()
            })
            .collect();
        let mut series = GradientSeries {
            time_steps: Vec::new(),
            shape: (rows, cols),
        };
        for t in 0..ntime {
            let mut f = vfm_rust::models::Gradient2D::uniform(rows, cols, [f64::NAN; 4]);
            for (&(r, c), found) in points.iter().zip(&found) {
                f.set_point(r, c, found[t]);
            }
            series.time_steps.push(f);
        }
        series
    }
}

/// Whether y increases along the rows.
fn increases(y: &Array2<f64>) -> bool {
    let mut gaps = y
        .indexed_iter()
        .filter_map(|((r, c), a)| Some(y.get((r + 1, c))? - a))
        .filter(|gap| gap.is_finite());
    gaps.next().unwrap_or(1.0) > 0.0
}

/// The exact F on the grid of `measured`, whose rows and y may run the other way.
fn on_grid(
    exact: &GradientSeries,
    exact_y: &Array2<f64>,
    measured: &Displacements,
) -> Result<GradientSeries> {
    let rows = exact.shape.0;
    let place = |r: usize, flip: bool| if flip { rows - 1 - r } else { r };
    let agree = |flip: bool| {
        measured
            .x
            .indexed_iter()
            .filter(|&((r, c), x)| x.is_nan() != exact_y[[place(r, flip), c]].is_nan())
            .count()
    };
    let (same, turned) = (agree(false), agree(true));
    let flip = turned < same;
    println!(
        "grids differ at {} points, rows turned: {flip}",
        same.min(turned)
    );
    let mirrored = increases(exact_y) != (increases(&measured.y) != flip);
    let sign = if mirrored { -1.0 } else { 1.0 };
    let time_steps = exact.time_steps.iter().map(|f| {
        let mut out = f.clone();
        for ((r, c), x) in measured.x.indexed_iter() {
            let [a, b, d, e] = f.at_point(place(r, flip), c);
            let ok = x.is_finite();
            out.set_point(
                r,
                c,
                if ok {
                    [a, sign * b, sign * d, e]
                } else {
                    [f64::NAN; 4]
                },
            );
        }
        out
    });
    Ok(GradientSeries {
        time_steps: time_steps.collect(),
        shape: exact.shape,
    })
}

const ALONG: usize = 400;

struct Outcome {
    /// Error of the flow curve in % along the plastic strain, for the three fields.
    curve: [Vec<f64>; 3],
    /// Not converged to the default tolerance, but perhaps to 1e-4.
    loose: [bool; 3],
    strain: [f64; BINS.len()],
}

/// The value farthest from zero.
fn largest(curve: &[f64]) -> f64 {
    curve.iter().fold(0.0, |a: f64, &b| {
        if b.abs() > a.abs() || b.is_nan() {
            b
        } else {
            a
        }
    })
}

fn judge<M: Law>(
    test: &Test,
    f: &GradientSeries,
    exact: &GradientSeries,
    distances: &Distances,
    setup: &Setup<M>,
) -> Result<Outcome> {
    let (measured, force) = (&test.measured, &test.force);
    let area = cell_areas(&measured.x, &measured.y, THICKNESS, None)?;
    // Points which the library drops have no area.
    let mut f = f.clone();
    for ((r, c), _) in area.indexed_iter().filter(|(_, a)| a.is_nan()) {
        f.time_steps
            .iter_mut()
            .for_each(|f| f.set_point(r, c, [f64::NAN; 4]));
    }
    let f = &f;
    let coords = Coords::from_arrays(measured.x.clone(), measured.y.clone(), area);
    let uniform = VirtualGradient::uniform_tension(f.shape, f.ntime(), coords.calc_roi_height());
    let make = || {
        Problem::large_deformation(
            setup.elasticity,
            f,
            std::slice::from_ref(&uniform),
            &coords.area,
            force,
        )
    };
    let limits = M::BOUNDS;
    let error = |params: M| -> Vec<f64> {
        (0..ALONG)
            .map(|i| {
                let p = 1e-3 + (setup.top - 1e-3) * i as f64 / (ALONG - 1) as f64;
                100.0 * (params.stress(p) / setup.truth.stress(p) - 1.0)
            })
            .collect()
    };
    let kinds = [
        None,
        Some(SensitivityKind::Total),
        Some(SensitivityKind::Incremental),
    ];
    let mut curve = [0; 3].map(|_| vec![f64::NAN; ALONG]);
    let mut loose = [false; 3];
    for ((kind, curve), loose) in kinds.into_iter().zip(&mut curve).zip(&mut loose) {
        // With noise a few fits alternate between parameters about 1e-5 apart.
        for step_tolerance in [LmOptions::default().step_tolerance, 1e-4] {
            let lm = LmOptions {
                step_tolerance,
                ..Default::default()
            };
            let problem = make()?;
            let fit = match kind {
                None => identify_tests(&[problem], M::START, limits.as_ref(), &lm),
                Some(kind) => {
                    let options = SensitivityOptions {
                        kind,
                        ..Default::default()
                    };
                    let fields = SensitivityFields::<M>::for_model(&problem, &coords, options)?;
                    let tests = &mut [(problem, fields)];
                    let rule = UpdateRule::SELECTIVE;
                    identify_tests_with_sensitivity(tests, M::START, limits.as_ref(), &lm, rule)
                }
            };
            if let Ok(fit) = fit
                && fit.converged
            {
                *curve = error(fit.params);
                break;
            }
            *loose = true;
        }
    }

    let last = |f: &GradientSeries| -> Result<_> {
        let one = GradientSeries {
            time_steps: vec![f.time_steps[f.ntime() - 1].clone()],
            shape: f.shape,
        };
        Ok(log_strain(&one)?.time_steps.remove(0))
    };
    let (found, exact) = (last(f)?, last(exact)?);
    let mut sums = [(0.0, 0.0); BINS.len()];
    for ((r, c), &d) in distances.free.indexed_iter() {
        // The upper and lower ends are not free edges.
        if d.is_nan() || (d > BINS[3] && distances.any[[r, c]] < 8.5) {
            continue;
        }
        let bin = BINS.iter().position(|&b| d <= b).unwrap_or(0);
        for (a, b) in [
            (&found.c11, &exact.c11),
            (&found.c22, &exact.c22),
            (&found.c12, &exact.c12),
        ] {
            let square = (a[[r, c]] - b[[r, c]]).powi(2);
            if square.is_finite() {
                sums[bin].0 += square;
                sums[bin].1 += 1.0;
            }
        }
    }
    Ok(Outcome {
        curve,
        loose,
        strain: sums.map(|(sum, n)| 1e6 * f64::sqrt(sum / n)),
    })
}

struct Setup<M> {
    elasticity: Elasticity,
    truth: M,
    /// Largest plastic strain of the flow curve.
    top: f64,
}

struct Specimen {
    exact: PathBuf,
    displacements: PathBuf,
    /// Without noise, then with.
    images: Vec<PathBuf>,
    youngs_modulus: f64,
}

fn study<M: Law>(specimen: &Specimen, truth: M, methods: &[Method], raised: bool) -> Result<()> {
    let elasticity = Elasticity {
        youngs_modulus: specimen.youngs_modulus,
        poisson_ratio: 0.3,
    };
    let exact_y = Displacements::from_folder(&specimen.displacements)?.y;
    let exact = deformation_from_folder(
        &specimen.exact,
        &Measurements::from_folder(&specimen.exact)?,
    )?;
    let exact_test = load("exact u", &specimen.displacements, &specimen.exact)?;
    let area = Array2::from_elem(exact.shape, 1.0);
    let field = VirtualGradient::uniform_tension(exact.shape, exact.ntime(), 1.0);
    let problem =
        Problem::large_deformation(elasticity, &exact, &[field], &area, &exact_test.force)?;
    let mut plastic = FastModel::new(elasticity, truth)?.plastic_strain(problem.strain());
    plastic.sort_by(f64::total_cmp);
    let top = plastic[(0.99 * (plastic.len() - 1) as f64) as usize];
    let setup = Setup {
        elasticity,
        truth,
        top,
    };

    // Tests on the grid of FE, then of DIC.
    let mut groups = vec![(vec![exact_test], exact.clone())];
    if let Some((clean, noisy)) = specimen.images.split_first() {
        let clean = load("no noise", clean, &specimen.exact)?;
        let distances = Distances::new(&clean.measured.x);
        let dic_exact = on_grid(&exact, &exact_y, &clean.measured)?;
        let noisy = noisy
            .iter()
            .enumerate()
            .map(|(i, folder)| load(&format!("noise {}", i + 1), folder, &specimen.exact))
            .collect::<Result<Vec<_>>>()?;
        let more: Vec<_> = noisy
            .iter()
            .filter(|_| raised)
            .map(|n| raise(n, &clean, &distances))
            .collect();
        groups.push((
            [vec![clean], noisy, more].into_iter().flatten().collect(),
            dic_exact,
        ));
    }

    println!(
        "flow curve from p = 0.001 to {top:.4}; largest error in %: uniform, total, incremental"
    );
    println!(
        "RMS error of ln U, last step, 1e-6, at distances up to {:?} points",
        &BINS[..4]
    );
    for method in methods {
        println!("\n{}", method.name);
        let tests: Vec<_> = groups
            .iter()
            .flat_map(|(tests, exact)| tests.iter().map(move |test| (test, exact)))
            .collect();
        let found = tests
            .par_iter()
            .map(|(test, exact)| {
                let distances = Distances::new(&test.measured.x);
                let f = method.run(&test.measured, exact, &distances);
                f.and_then(|f| judge(test, &f, exact, &distances, &setup))
                    .map_err(|e| e.to_string())
            })
            .collect::<std::result::Result<Vec<_>, _>>()?;
        for ((test, _), found) in tests.iter().zip(&found) {
            let [u, t, i] = found.curve.each_ref().map(|c| largest(c));
            let strain: Vec<_> = found.strain.iter().map(|v| format!("{v:5.0}")).collect();
            println!(
                "  {:<15} {u:+6.2} {t:+6.2} {i:+7.2}  | {}{}",
                test.name,
                strain.join(" "),
                if found.loose.contains(&true) {
                    format!("  loose: {:?}", found.loose)
                } else {
                    String::new()
                }
            );
        }
        // The worst of the noisy sets, and the largest distance between their curves.
        let over = |raised: bool| {
            let of = tests.iter().zip(&found).filter(|((test, _), _)| {
                test.name.starts_with("noise") && test.name.ends_with("raised") == raised
            });
            let of: Vec<_> = of.map(|(_, found)| found).collect();
            [0, 1].map(|field| {
                let curves = || of.iter().map(|found| &found.curve[field]);
                let worst = curves()
                    .map(|c| largest(c).abs())
                    .fold(0.0, |a: f64, b| if b > a || b.is_nan() { b } else { a });
                let spread = (0..ALONG).map(|p| {
                    let at = || curves().map(|c| c[p]);
                    at().fold(f64::MIN, f64::max) - at().fold(f64::MAX, f64::min)
                });
                (worst, spread.fold(0.0, f64::max))
            })
        };
        let ([u, t], [ur, tr]) = (over(false), over(true));
        println!(
            "SUM {:<28} exact {:.2}/{:.2}  worst {:.2}/{:.2}  raised {:.2}/{:.2}  spread {:.2}/{:.2} ({:.2}/{:.2})",
            method.name,
            largest(&found[0].curve[0]).abs(),
            largest(&found[0].curve[1]).abs(),
            u.0,
            t.0,
            ur.0,
            tr.0,
            u.1,
            t.1,
            ur.1,
            tr.1,
        );
    }
    Ok(())
}

fn main() -> Result<()> {
    let mut methods = METHODS.to_string();
    let mut name = None;
    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--method" => methods = args.next().ok_or("--method needs a list")?,
            _ => name = Some(arg),
        }
    }
    let methods = methods
        .split(',')
        .map(Method::parse)
        .collect::<Result<Vec<_>>>()?;
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("data");
    let sets = |prefix: &str, clean: &str| {
        let noisy = (1..=3).map(|k| data.join(format!("{prefix}noise{k}")));
        std::iter::once(data.join(format!("{prefix}{clean}")))
            .chain(noisy)
            .collect()
    };
    let ludwik = LudwikParams {
        y0: 174.0,
        k: 504.0,
        n: 0.51,
    };
    match name.as_deref() {
        Some("demonstrator") => {
            let fe = data.join("demonstrator_realistic/fe");
            let specimen = Specimen {
                exact: fe.join("exact"),
                displacements: fe.join("displacements"),
                images: sets("demonstrator_realistic/dic/", "clean"),
                youngs_modulus: 200_000.0,
            };
            study(&specimen, ludwik, &methods, true)
        }
        Some("hole") => {
            let specimen = Specimen {
                exact: data.join("fe_hole_notches_exact"),
                displacements: data.join("fe_hole_notches"),
                images: sets("edge_test_", "clean"),
                youngs_modulus: 200_500.0,
            };
            let truth = LinearHardeningParams {
                y0: 210.0,
                h: 1600.0,
            };
            study(&specimen, truth, &methods, true)
        }
        Some("hole-ludwik") => {
            let specimen = Specimen {
                exact: data.join("fe_ludwik_exact"),
                displacements: data.join("fe_ludwik"),
                images: Vec::new(),
                youngs_modulus: 200_000.0,
            };
            study(&specimen, ludwik, &methods, false)
        }
        _ => Err("name a specimen: demonstrator, hole or hole-ludwik".into()),
    }
}
