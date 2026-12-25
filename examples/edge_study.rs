//! What the way from displacements to F loses near free edges, and what that does to
//! the flow curve.
//!
//! `cargo run --release --example edge_study -- SPECIMEN [--method LIST] [--data DIR]
//! [--group PULL+PULL...]... [--errors]`
//!
//! SPECIMEN is `demonstrator`, `hole` or `hole-ludwik`; `docs/agents/records/free-edges.md` says
//! what they are and how they were judged. `third` and the Hill48 specimens `dn`
//! (deep-notched) and `third-hill`, fitted by pull or groups of pulls, are those of
//! `docs/agents/records/edges-by-kind.md`. Folders are read from DIR, `data/` by default.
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
//!     by-edge           `--method by-edge` of the command line
//!     k:NCSE            by kind of edge (`EdgeKind`): four letters for notches, notches
//!                       at a loaded end, straight sides and loaded ends, each p (plane),
//!                       q (as `edges:2.65`) or x (exact F); planes inside
//!   with `+s` behind, no shear on the free edge; with `+mN`, the difference from the
//!   plane fit is reduced to N modes in time, automatic for 0; with `+tN`, N rows removed
//!   at each loaded end after the fit; with `+a`, true areas of cells cut by the outline.

use std::error::Error;
use std::path::{Path, PathBuf};

use nalgebra::{DMatrix, DVector};
use ndarray::{Array2, s};
use rayon::prelude::*;
use vfm_rust::constitutive::hill_plasticity::HillCoefficients;
use vfm_rust::fast::{
    Bounds, Elasticity, FastModel, HillParams, LinearHardeningParams, LmOptions, LudwikParams,
    Parameters, Problem, SensitivityFields, SensitivityKind, SensitivityOptions, StressHistory,
    UpdateRule, identify_tests, identify_tests_with_sensitivity,
};
use vfm_rust::io::datasets::{coords_and_force, deformation_from_folder};
use vfm_rust::models::Coords;
use vfm_rust::reference::kinematics::log_strain;
use vfm_rust::strain::bending::Bending;
use vfm_rust::strain::displacement::{
    Cut, Displacements, Outline, cell_areas, cell_areas_within, without_ends,
};
use vfm_rust::strain::local_fit::{
    EdgeKind, FitOptions, LocalFit, edge_kinds, fitted_fields, fitted_fields_at_edges,
    fitted_fields_by_edge,
};
use vfm_rust::strain::modes::{Modes, keep_modes};
use vfm_rust::{Force, Gradient2D, GradientSeries, VirtualGradient};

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
    ByEdge,
    /// By kind of edge: notch, notch at an end, straight side, loaded end.
    Kinds([Kind; 4]),
    Prototype(Prototype),
    ExactAtEdges(Box<Method>),
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    Plane,
    Quadratic,
    Exact,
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
    /// Rows removed at each loaded end.
    ends: usize,
    true_area: bool,
}

impl Method {
    fn parse(name: &str) -> Result<Self> {
        if let Some(inner) = name.strip_prefix("x:") {
            let inner = Self::parse(inner)?;
            return Ok(Self {
                name: name.to_string(),
                no_shear: false,
                modes: None,
                ends: inner.ends,
                true_area: inner.true_area,
                space: Space::ExactAtEdges(Box::new(inner)),
            });
        }
        let mut parts = name.split('+');
        let head = parts.next().unwrap_or_default();
        let (mut no_shear, mut modes) = (false, None);
        let (mut ends, mut true_area) = (0, false);
        for extra in parts {
            if let Some(n) = extra.strip_prefix('t') {
                ends = n.parse()?;
                continue;
            }
            if extra == "a" {
                true_area = true;
                continue;
            }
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
            ["by-edge"] => Space::ByEdge,
            ["k", letters] => {
                let kinds: Option<Vec<_>> = (letters.chars())
                    .map(|c| match c {
                        'p' => Some(Kind::Plane),
                        'q' => Some(Kind::Quadratic),
                        'x' => Some(Kind::Exact),
                        _ => None,
                    })
                    .collect();
                let kinds = kinds.and_then(|kinds| <[Kind; 4]>::try_from(kinds).ok());
                Space::Kinds(kinds.ok_or("k: needs four letters of p, q and x")?)
            }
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
            ends,
            true_area,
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
            Space::ByEdge => {
                let modes = Modes::All;
                fitted_fields_by_edge(measured, THICKNESS, 2.65, modes, None, Bending::Keep)?
                    .0
                    .deformation
            }
            Space::Kinds(kinds) => {
                let of = |name: &str| Self::parse(name)?.run(measured, exact, distances);
                let mut f = of("p:1:2.65")?;
                let quadratic = of("edges:2.65")?;
                let at = edge_kinds(&measured.x, &measured.y, 2.65);
                for (t, f) in f.time_steps.iter_mut().enumerate() {
                    for ((r, c), at) in at.indexed_iter() {
                        let kind = match at {
                            None | Some(EdgeKind::Inside) => continue,
                            Some(EdgeKind::Notch) => kinds[0],
                            Some(EdgeKind::NotchAtEnd) => kinds[1],
                            Some(EdgeKind::StraightSide) => kinds[2],
                            Some(EdgeKind::LoadedEnd) => kinds[3],
                        };
                        let from = match kind {
                            Kind::Plane => continue,
                            Kind::Quadratic => &quadratic,
                            Kind::Exact => exact,
                        };
                        f.set_point(r, c, from.time_steps[t].at_point(r, c));
                    }
                }
                f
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

fn parts(f: &mut Gradient2D) -> Gradient2DParts<'_> {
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
            let mut f = Gradient2D::uniform(rows, cols, [f64::NAN; 4]);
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

/// The exact F on the grid of `measured`, whose rows and y may run the other way. NaN if
/// it is another grid.
fn on_grid(
    exact: &GradientSeries,
    exact_y: &Array2<f64>,
    measured: &Displacements,
) -> Result<GradientSeries> {
    if measured.x.dim() != exact.shape {
        let (rows, cols) = measured.x.dim();
        return Ok(GradientSeries {
            time_steps: vec![Gradient2D::uniform(rows, cols, [f64::NAN; 4]); exact.ntime()],
            shape: (rows, cols),
        });
    }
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
    method: &Method,
) -> Result<Outcome> {
    let force = &test.force;
    let whole = f;
    let (coords, f) = &region(&test.measured, f, method, &setup.outline)?;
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
                    let fields = SensitivityFields::<M>::for_model(&problem, coords, options)?;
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
    let (found, exact) = (last(whole)?, last(exact)?);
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
    outline: Outline,
}

struct Specimen {
    exact: PathBuf,
    displacements: PathBuf,
    /// Without noise, then with.
    images: Vec<PathBuf>,
    youngs_modulus: f64,
    outline: Outline,
}

/// A sheet of this width with its centre at the origin, and cuts `[x, y, rx, ry]`.
fn sheet(width: f64, cuts: &[[f64; 4]]) -> Outline {
    Outline {
        sides: [-0.5 * width, 0.5 * width],
        cuts: (cuts.iter())
            .map(|&[x, y, rx, ry]| Cut {
                centre: [x, y],
                radii: [rx, ry],
                angle: 0.0,
            })
            .collect(),
    }
}

/// `outline` in the coordinates of a grid, whose origin and direction of y may be others.
/// The grid is centred on the sheet.
fn placed(outline: &Outline, x: &Array2<f64>, y: &Array2<f64>) -> Outline {
    let middle = |of: &Array2<f64>| {
        let known = || of.iter().copied().filter(|v| v.is_finite());
        0.5 * (known().fold(f64::MAX, f64::min) + known().fold(f64::MIN, f64::max))
    };
    let (mx, my) = (middle(x), middle(y));
    let turned = |sign: f64| Outline {
        sides: outline.sides.map(|side| side + mx),
        cuts: (outline.cuts.iter())
            .map(|cut| Cut {
                centre: [cut.centre[0] + mx, sign * cut.centre[1] + my],
                angle: sign * cut.angle,
                ..*cut
            })
            .collect(),
    };
    let outside = |outline: &Outline| {
        let points = x.iter().zip(y).filter(|(x, _)| x.is_finite());
        points.filter(|&(&x, &y)| !outline.contains(x, y)).count()
    };
    let (same, mirrored) = (turned(1.0), turned(-1.0));
    if outside(&mirrored) < outside(&same) {
        mirrored
    } else {
        same
    }
}

/// Coordinates with areas, and F, of the points from which `method` identifies.
fn region(
    measured: &Displacements,
    f: &GradientSeries,
    method: &Method,
    outline: &Outline,
) -> Result<(Coords, GradientSeries)> {
    let (x, y) = (&measured.x, &measured.y);
    let area = if method.true_area {
        cell_areas_within(x, y, THICKNESS, &placed(outline, x, y))?
    } else {
        cell_areas(x, y, THICKNESS, None)?
    };
    let kept = without_ends(x, None, method.ends)?;
    let cut = |of: &Array2<f64>| of.slice(s![kept.rows.clone(), ..]).to_owned();
    let area = cut(&area);
    let mut steps: Vec<_> = (f.time_steps.iter())
        .map(|f| Gradient2D {
            c11: cut(&f.c11),
            c12: cut(&f.c12),
            c21: cut(&f.c21),
            c22: cut(&f.c22),
        })
        .collect();
    // Points which the library drops have no area.
    for ((r, c), _) in area.indexed_iter().filter(|(_, a)| a.is_nan()) {
        (steps.iter_mut()).for_each(|f| f.set_point(r, c, [f64::NAN; 4]));
    }
    let f = GradientSeries {
        shape: area.dim(),
        time_steps: steps,
    };
    Ok((Coords::from_arrays(cut(x), cut(y), area), f))
}

fn study<M: Law>(specimen: &Specimen, truth: M, methods: &[Method], raised: bool) -> Result<()> {
    let elasticity = Elasticity {
        youngs_modulus: specimen.youngs_modulus,
        poisson_ratio: 0.3,
    };
    let exact_y = Displacements::from_folder(&specimen.displacements)?.y;
    let (coords, force) = coords_and_force(&specimen.exact)?;
    let exact = deformation_from_folder(&specimen.exact, &coords, &force)?;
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
        outline: specimen.outline.clone(),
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
                f.and_then(|f| judge(test, &f, exact, &distances, &setup, method))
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

type Hill = HillParams<LudwikParams>;

/// Material of the FE tests with Hill48 (`scripts/fe`), and wide bounds.
const HILL: [f64; 6] = [174.3, 504.4, 0.51, 176.7, 190.5, 106.3];
const HILL_LOWER: [f64; 6] = [80.0, 100.0, 0.1, 80.0, 80.0, 45.0];
const HILL_UPPER: [f64; 6] = [300.0, 1500.0, 0.9, 300.0, 300.0, 180.0];
/// Neither is near the truth.
const HILL_STARTS: [[f64; 6]; 2] = [
    [120.0, 300.0, 0.35, 120.0, 120.0, 70.0],
    [220.0, 800.0, 0.7, 230.0, 160.0, 130.0],
];

/// The largest RMS difference in % of the flow curves in tension from
/// 0.002 to 0.1, and of the r-values, over every 5 degrees from 0 to 90.
fn hill_errors(found: Hill) -> Result<[f64; 2]> {
    let of = |p: Hill| HillCoefficients::new(p.hardening.y0, p.yield_stresses);
    let truth = Hill::from_values(HILL);
    let materials = [(found, of(found)?), (truth, of(truth)?)];
    let mut worst = [0.0_f64; 2];
    for angle in (0..=90).step_by(5).map(f64::from) {
        let tension = |i: usize, strain: f64| {
            let (p, criterion) = &materials[i];
            let ratio = criterion.yield_stress_ratio(angle);
            ratio * p.hardening.stress(strain * ratio)
        };
        let square: f64 = (0..50)
            .map(|i| 0.002 + 0.098 * f64::from(i) / 49.0)
            .map(|e| (tension(0, e) / tension(1, e) - 1.0).powi(2))
            .sum();
        let r = materials[0].1.lankford(angle) - materials[1].1.lankford(angle);
        worst[0] = worst[0].max(100.0 * (square / 50.0).sqrt());
        worst[1] = worst[1].max(r.abs());
    }
    Ok(worst)
}

/// Error of the components of F at the last step in 1e-6 by kind of edge, RMS and, with its
/// sign, the largest: what the letters of `k:` exchange. Also the points which are still
/// elastic then, and the RMS error of the stress components, both with `model`.
fn print_errors(
    measured: &Displacements,
    f: &GradientSeries,
    exact: &GradientSeries,
    model: &FastModel<Hill>,
    problem: impl Fn(&GradientSeries) -> Result<Problem>,
) -> Result<()> {
    let (found, truth) = (problem(f)?, problem(exact)?);
    let stress = |problem: &Problem| -> Result<_> {
        let mut history = StressHistory::for_strain(problem.strain());
        model.stress_into(problem.strain(), &mut history)?;
        Ok(history.to_time_series(problem.strain()).time_steps.pop())
    };
    let Some((found, true_stress)) = stress(&found)?.zip(stress(&truth)?) else {
        return Ok(());
    };
    // Row by row, over the points which have F.
    let mut plastic = model.plastic_strain(truth.strain()).into_iter();
    let elastic = exact.time_steps[0]
        .c11
        .mapv(|f| f.is_finite() && plastic.next() == Some(0.0));
    let at = edge_kinds(&measured.x, &measured.y, 2.65);
    let (f, exact) = (f.time_steps.last(), exact.time_steps.last());
    let Some((f, exact)) = f.zip(exact) else {
        return Ok(());
    };
    for kind in [
        EdgeKind::Notch,
        EdgeKind::NotchAtEnd,
        EdgeKind::StraightSide,
        EdgeKind::LoadedEnd,
        EdgeKind::Inside,
    ] {
        let points = at.indexed_iter().filter(|(_, at)| **at == Some(kind));
        let errors: Vec<[f64; 4]> = points
            .map(|((r, c), _)| {
                let (a, b) = (f.at_point(r, c), exact.at_point(r, c));
                std::array::from_fn(|i| 1e6 * (a[i] - b[i]))
            })
            .filter(|e: &[f64; 4]| e.iter().all(|e| e.is_finite()))
            .collect();
        let text = [0, 1, 2, 3].map(|i| {
            let of: Vec<f64> = errors.iter().map(|e| e[i]).collect();
            let rms = (of.iter().map(|e| e * e).sum::<f64>() / of.len() as f64).sqrt();
            format!("{rms:.0} ({:+.0})", largest(&of))
        });
        let (mut count, mut square) = (0, 0.0);
        for ((r, c), _) in at.indexed_iter().filter(|(_, at)| **at == Some(kind)) {
            count += usize::from(elastic[[r, c]]);
            let (a, b) = (found.at_point(r, c), true_stress.at_point(r, c));
            square += ((a.0 - b.0).powi(2) + (a.1 - b.1).powi(2) + (a.2 - b.2).powi(2)) / 3.0;
        }
        println!(
            "  {kind:?}, {} points: 11, 12, 21, 22: {}; {:.0}% elastic, stress {:.1} MPa",
            errors.len(),
            text.join(", "),
            100.0 * count as f64 / errors.len() as f64,
            (square / errors.len() as f64).sqrt(),
        );
    }
    Ok(())
}

/// Hill48 from total fields, for groups of pulls. Folders are `PREFIX<pull>`,
/// `PREFIX<pull>_exact` and, if there are images, `noise1` to `noise3` in
/// `PREFIX<pull>_dic`, with `clean` for raised noise.
fn hill_study(
    data: &Path,
    prefix: &str,
    outline: &Outline,
    groups: &[String],
    methods: &[Method],
    errors: bool,
) -> Result<()> {
    struct Pull {
        angle: f64,
        /// Displacements by name, each with the exact F on its grid.
        tests: Vec<(Test, GradientSeries)>,
    }
    let load_pull = |pull: &str| -> Result<Pull> {
        let folder = |end: &str| data.join(format!("{prefix}{pull}{end}"));
        let exact = folder("_exact");
        let (coords, force) = coords_and_force(&exact)?;
        let f = deformation_from_folder(&exact, &coords, &force)?;
        let fe = load("exact u", &folder(""), &exact)?;
        let mut tests = Vec::new();
        let images = folder("_dic");
        if images.is_dir() {
            let clean = (images.join("clean").is_dir())
                .then(|| load("no noise", &images.join("clean"), &exact))
                .transpose()?;
            for k in 1..=3 {
                let folder = images.join(format!("noise{k}"));
                let noisy = load(&format!("noise {k}"), &folder, &exact)?;
                let on_images = on_grid(&f, &fe.measured.y, &noisy.measured)?;
                if let Some(clean) = &clean {
                    let distances = Distances::new(&clean.measured.x);
                    tests.push((raise(&noisy, clean, &distances), on_images.clone()));
                }
                tests.push((noisy, on_images));
            }
            if let Some(clean) = clean {
                let on_images = on_grid(&f, &fe.measured.y, &clean.measured)?;
                tests.push((clean, on_images));
            }
        }
        tests.push((fe, f));
        tests.sort_by_key(|(test, _)| {
            (
                !test.name.starts_with("exact"),
                test.name.ends_with("raised"),
                test.name.clone(),
            )
        });
        Ok(Pull {
            angle: 90.0 - pull.parse::<f64>()?,
            tests,
        })
    };
    let bounds = Bounds {
        lower: Hill::from_values(HILL_LOWER),
        upper: Hill::from_values(HILL_UPPER),
    };
    let elasticity = Elasticity {
        youngs_modulus: 200_000.0,
        poisson_ratio: 0.3,
    };
    let truth = Hill::from_values(HILL);
    println!(
        "| Pull | Data | Method | Stress error, % | r error | Y0, K, n, s22, s33, s12 | RMS residual at the truth, uniform field, N | SSR, at the truth | Weakest singular value |"
    );
    println!("|---|---|---|---|---|---|---|---|---|");
    for group in groups {
        let pulls = (group.split('+').map(load_pull)).collect::<Result<Vec<_>>>()?;
        let cases = pulls.iter().map(|p| p.tests.len()).min().unwrap_or(0);
        for method in methods {
            let mut worst = [[0.0_f64; 2]; 3];
            for case in 0..cases {
                let mut tests = Vec::new();
                let (mut uniform, mut steps) = (0.0, 0);
                for pull in &pulls {
                    let (test, exact) = &pull.tests[case];
                    let distances = Distances::new(&test.measured.x);
                    let f = method.run(&test.measured, exact, &distances)?;
                    if errors && case == 0 {
                        println!("{} at {:.0} degrees:", method.name, 90.0 - pull.angle);
                        print_errors(
                            &test.measured,
                            &f,
                            exact,
                            &FastModel::new(elasticity, truth)?,
                            |f| {
                                let (area, force) =
                                    (f.time_steps[0].c11.mapv(|_| 1.0), &test.force);
                                let field =
                                    VirtualGradient::uniform_tension(f.shape, f.ntime(), 1.0);
                                let problem = Problem::large_deformation(
                                    elasticity,
                                    f,
                                    &[field],
                                    &area,
                                    force,
                                )?;
                                Ok(problem.with_material_angle(pull.angle)?)
                            },
                        )?;
                    }
                    let (coords, f) = region(&test.measured, &f, method, outline)?;
                    let height = coords.calc_roi_height();
                    let field = VirtualGradient::uniform_tension(f.shape, f.ntime(), height);
                    let (area, force) = (&coords.area, &test.force);
                    let problem =
                        Problem::large_deformation(elasticity, &f, &[field], area, force)?
                            .with_material_angle(pull.angle)?;
                    uniform += problem.evaluate(truth)?.ssr();
                    steps += f.ntime();
                    let options = SensitivityOptions::default();
                    let fields = SensitivityFields::<Hill>::for_model(&problem, &coords, options)?;
                    tests.push((problem, fields));
                }
                let lm = LmOptions {
                    max_evaluations: 500,
                    ..Default::default()
                };
                let mut fits = Vec::new();
                for start in HILL_STARTS {
                    let (start, rule) = (Hill::from_values(start), UpdateRule::SELECTIVE);
                    fits.push(identify_tests_with_sensitivity(
                        &mut tests,
                        start,
                        Some(&bounds),
                        &lm,
                        rule,
                    )?);
                }
                fits.sort_by(|a, b| {
                    (!a.converged, a.ssr)
                        .partial_cmp(&(!b.converged, b.ssr))
                        .expect("finite")
                });
                let best = &fits[0];
                // Relative changes of the parameters, fields computed at the truth.
                let (mut rows, mut ssr) = (Vec::new(), 0.0);
                for (problem, fields) in &mut tests {
                    problem.update_sensitivity_fields(fields, truth)?;
                    let found = problem.evaluate(truth)?;
                    ssr += found.ssr();
                    let scaled =
                        |row: &[f64; 6]| std::array::from_fn::<_, 6, _>(|i| row[i] * HILL[i]);
                    rows.extend(found.jacobian.iter().flat_map(scaled));
                }
                let jacobian = DMatrix::from_row_slice(rows.len() / 6, 6, &rows);
                let weakest = jacobian.singular_values().min();
                let [stress, r] = hill_errors(best.params)?;
                let name = &pulls[0].tests[case].0.name;
                let kind = match name.as_str() {
                    "exact u" => Some(0),
                    n if n.ends_with("raised") => Some(2),
                    n if n.starts_with("noise") => Some(1),
                    _ => None,
                };
                if let Some(kind) = kind {
                    worst[kind] = [worst[kind][0].max(stress), worst[kind][1].max(r)];
                }
                let params: Vec<_> = (best.params.values().iter().enumerate())
                    .map(|(i, v)| format!("{v:.*}", if i == 2 { 4 } else { 2 }))
                    .collect();
                let apart = (fits[0].params.values().iter().zip(fits[1].params.values()))
                    .any(|(a, b)| (a / b - 1.0).abs() > 0.01);
                println!(
                    "| {group} | {name} | {} | {stress:.2} | {r:.3} | {} | {:.1} | {:.1e}, {ssr:.1e} | {weakest:.4} |{}{}",
                    method.name,
                    params.join(", "),
                    f64::sqrt(uniform / steps as f64),
                    best.ssr,
                    if best.converged { "" } else { " not converged" },
                    if apart { " starts differ" } else { "" },
                );
            }
            println!(
                "SUM {group} {:<16} exact {:.2} {:.3}  worst {:.2} {:.3}  raised {:.2} {:.3}",
                method.name,
                worst[0][0],
                worst[0][1],
                worst[1][0],
                worst[1][1],
                worst[2][0],
                worst[2][1]
            );
        }
    }
    Ok(())
}

fn main() -> Result<()> {
    let mut methods = METHODS.to_string();
    let mut name = None;
    let mut data = Path::new(env!("CARGO_MANIFEST_DIR")).join("data");
    let mut groups = Vec::new();
    let mut errors = false;
    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--method" => methods = args.next().ok_or("--method needs a list")?,
            "--data" => data = args.next().ok_or("--data needs a folder")?.into(),
            "--errors" => errors = true,
            "--group" => groups.push(args.next().ok_or("--group needs pulls, as 0+90")?),
            _ => name = Some(arg),
        }
    }
    let methods = methods
        .split(',')
        .map(Method::parse)
        .collect::<Result<Vec<_>>>()?;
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
    let hole = sheet(
        24.0,
        &[
            [-3.5, 2.0, 3.0, 3.0],
            [12.0, -4.0, 2.5, 2.5],
            [-12.0, -6.0, 1.5, 1.5],
        ],
    );
    let third = sheet(
        24.0,
        &[
            [12.0, 3.0, 3.5, 2.0],
            [-12.0, -4.0, 2.0, 2.0],
            [1.0, -1.0, 1.8, 1.8],
        ],
    );
    let deep = sheet(45.0, &[[-22.5, 0.0, 11.0, 11.0], [22.5, 0.0, 11.0, 11.0]]);
    match name.as_deref() {
        Some("third") => {
            let specimen = Specimen {
                exact: data.join("third_exact"),
                displacements: data.join("third"),
                images: sets("third_dic/", "clean"),
                youngs_modulus: 200_000.0,
                outline: third,
            };
            study(&specimen, ludwik, &methods, true)
        }
        Some("dn") => hill_study(&data, "dn", &deep, &groups, &methods, errors),
        Some("third-hill") => hill_study(&data, "third_hill", &third, &groups, &methods, errors),
        Some("demonstrator") => {
            let fe = data.join("demonstrator_realistic/fe");
            let specimen = Specimen {
                exact: fe.join("exact"),
                displacements: fe.join("displacements"),
                images: sets("demonstrator_realistic/dic/", "clean"),
                youngs_modulus: 200_000.0,
                outline: sheet(24.0, &[[-12.0, 2.5, 5.5, 7.0], [12.0, -2.5, 4.5, 6.0]]),
            };
            study(&specimen, ludwik, &methods, true)
        }
        Some("hole") => {
            let specimen = Specimen {
                exact: data.join("fe_hole_notches_exact"),
                displacements: data.join("fe_hole_notches"),
                images: sets("edge_test_", "clean"),
                youngs_modulus: 200_500.0,
                outline: hole,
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
                outline: hole,
            };
            study(&specimen, ludwik, &methods, false)
        }
        _ => {
            Err("name a specimen: demonstrator, hole, hole-ludwik, third, dn or third-hill".into())
        }
    }
}
