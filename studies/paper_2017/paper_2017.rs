//! Tables 2 and 3 of Marek, Davis and Pierron (2017), linear hardening, and what
//! separates that test from the noise study on `exact_linear`.
//!
//! `cargo run --release --example paper_2017 [-- PART [DRAWS]]`
//!
//! PART `tables` [default]: the specimen, noise and settings of the paper. 30 draws by
//! default. Every fit of the exact data and of the first two draws is repeated from
//! [`STARTS`] starts; the largest difference between them is printed.
//!
//! PART `changes`: one setting at a time changed from the paper's to ours, and back,
//! 10 draws by default.
//!
//! PART `reset`, 5 draws by default: Table 3 with a slow stress update of its own,
//! as it should be, and with the plastic strain of a point set to zero whenever a step
//! is elastic. The second gives the uniform column of the paper, see [`stress_history`].
//! It exists for this comparison only.
//!
//! Needs `data/paper_2017_linear`; `studies/paper_2017/log.md` has the command which makes it.
//! White noise on strain is what the paper uses. It is not the noise of DIC.

use std::error::Error;
use std::path::Path;

use rayon::prelude::*;
use vfm_rust::fast::{
    Bounds, Elasticity, FastError, LinearHardeningParams, LmOptions, Problem, SensitivityFields,
    SensitivityKind, SensitivityOptions, UpdateRule, identify_tests,
    identify_tests_with_sensitivity,
};
use vfm_rust::io::datasets::{DataKind, Dataset, Measurements};
use vfm_rust::models::{Force, Tensor2D, TimeSeries, VirtualGradient};
use vfm_rust::vfs::mesh::{ElementGradient, Location, Moments, Target, VirtualMesh};

type Params = LinearHardeningParams;

/// The dataset of this study, which is not in `datasets.toml`.
fn paper() -> Dataset {
    Dataset {
        name: "paper_2017_linear".to_string(),
        description: "double-notched specimen of the 2017 paper, from scripts/fe".to_string(),
        dir: Path::new(env!("CARGO_MANIFEST_DIR")).join("data/paper_2017_linear"),
        data: DataKind::Strain,
        elasticity: Elasticity {
            youngs_modulus: 199_000.0,
            poisson_ratio: 0.32,
        },
        truth: Params {
            y0: 297.5,
            h: 3170.0,
        },
    }
}

/// Starts of repeated fits.
const STARTS: usize = 6;
/// Lower bounds stand for zero: without hardening its sensitivity would vanish.
const BOUNDS: Bounds<Params> = Bounds {
    lower: Params { y0: 1.0, h: 1.0 },
    upper: Params { y0: 5e3, h: 1e6 },
};

/// SplitMix64, with the Box-Muller transform for normal numbers.
struct Random(u64);

impl Random {
    fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        // In (0, 1], so that its logarithm is finite.
        ((z ^ (z >> 31)) >> 11) as f64 / (1_u64 << 53) as f64 + f64::EPSILON / 4.0
    }

    fn normal(&mut self) -> f64 {
        let radius = (-2.0 * self.uniform().ln()).sqrt();
        radius * (std::f64::consts::TAU * self.uniform()).cos()
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Updates {
    /// Fields and scales held between updates, as in the library.
    Held,
    /// Fields and scales belong to the parameters at every evaluation, so the
    /// optimiser also sees them change. Equation 8 of the paper read literally.
    Live,
}

#[derive(Clone, Copy, PartialEq)]
enum Stress {
    /// The kernel of the library.
    Library,
    /// The same algorithm written out here.
    Own,
    /// As `Own`, but an elastic step sets the plastic strain to zero.
    OwnReset,
}

/// Number of largest internal work values whose mean is the scale of a field.
#[derive(Clone, Copy)]
enum ScaledBy {
    Values(usize),
    Share(f64),
}

/// One way to identify from one kind of noisy data.
#[derive(Clone, Copy)]
struct Setup {
    /// Every so many load steps, counted from the first multiple.
    every: usize,
    /// Standard deviation of strain.
    noise: f64,
    /// Noise of the tensor shear strain relative to that of the others.
    shear_noise: f64,
    /// None for the uniform field.
    kind: Option<SensitivityKind>,
    perturbation: f64,
    elements: usize,
    scaled_by: ScaledBy,
    updates: Updates,
    stress: Stress,
}

impl Setup {
    /// Table 3 of the paper. Two things are read into it. Abaqus gives engineering
    /// shear, so noise on its output is half as large on the tensor shear used here.
    /// The "15 highest values" of 100 load steps are taken as 15% of any number of steps.
    fn paper(every: usize, kind: Option<SensitivityKind>) -> Self {
        Self {
            every,
            noise: 150e-6,
            shear_noise: 0.5,
            kind,
            perturbation: 0.05,
            elements: 7,
            scaled_by: ScaledBy::Share(0.15),
            updates: Updates::Held,
            stress: Stress::Library,
        }
    }

    fn options(&self, ntime: usize) -> Option<SensitivityOptions> {
        self.kind.map(|kind| SensitivityOptions {
            kind,
            elements: [self.elements; 2],
            perturbation: self.perturbation,
            scaling_fraction: match self.scaled_by {
                // Half a step more, so that rounding down gives the number wanted.
                ScaledBy::Values(n) => ((n as f64 + 0.5) / ntime as f64).min(1.0),
                ScaledBy::Share(share) => share,
            },
        })
    }
}

struct Test {
    dataset: Dataset,
    data: Measurements,
}

impl Test {
    fn load(dataset: Dataset) -> Result<Self, Box<dyn Error>> {
        if !Path::new(&dataset.path()).is_dir() {
            return Err(format!(
                "{} is missing: studies/paper_2017/log.md tells how to make it",
                dataset.dir.display()
            )
            .into());
        }
        let data = dataset.load()?;
        Ok(Self { dataset, data })
    }

    /// Strain with noise, and force, at the load steps used.
    fn measured(&self, setup: &Setup, draw: Option<usize>) -> (TimeSeries, Force) {
        let steps = (setup.every - 1..self.data.force.len()).step_by(setup.every);
        let shape = self.data.strain.shape;
        let time_steps: Vec<Tensor2D> = steps
            .clone()
            .map(|t| {
                let mut strain = self.data.strain.time_steps[t].clone();
                if let Some(draw) = draw {
                    // The noise of a load step does not depend on which others are used.
                    let seed = 0x5eed_0000 + draw as u64 * 0x1_0000_0001 + t as u64 * 0x1_0000;
                    let mut random = Random(seed.wrapping_mul(0x2545_f491_4f6c_dd1d));
                    let shear = setup.noise * setup.shear_noise;
                    for (grid, size) in [
                        (&mut strain.c11, setup.noise),
                        (&mut strain.c22, setup.noise),
                        (&mut strain.c12, shear),
                    ] {
                        grid.mapv_inplace(|v| v + size * random.normal());
                    }
                }
                strain
            })
            .collect();
        let force = Force::from_vec(steps.map(|t| self.data.force.values[t]).collect());
        (TimeSeries { time_steps, shape }, force)
    }

    /// The problem with a uniform field.
    fn problem(&self, setup: &Setup, draw: Option<usize>) -> Result<Problem, FastError> {
        let (strain, force) = self.measured(setup, draw);
        let height = self.data.coords.calc_roi_height();
        let uniform = VirtualGradient::uniform_tension(strain.shape, strain.ntime(), height);
        Problem::small_strain(
            self.dataset.elasticity,
            &strain,
            &[uniform],
            &self.data.coords.area,
            &force,
        )
    }

    /// Starts spread evenly in logarithm: Y0 from 0.4 to 2.5 and H from 0.1 to 10 times
    /// the truth.
    fn start(&self, i: usize) -> Params {
        let part = |ratio: f64| 2.0 * ((i as f64 + 1.0) * ratio).fract() - 1.0;
        Params {
            y0: self.dataset.truth.y0 * 2.5_f64.powf(part(0.754_877_666)),
            h: self.dataset.truth.h * 10_f64.powf(part(0.569_840_291)),
        }
    }

    /// `None` where the fit does not converge.
    fn fit(
        &self,
        setup: &Setup,
        draw: Option<usize>,
        start: usize,
    ) -> Result<Option<Params>, FastError> {
        let start = self.start(start);
        if setup.stress != Stress::Library {
            return Own::new(self, setup, draw)?.fit(start);
        }
        let problem = self.problem(setup, draw)?;
        let Some(options) = setup.options(problem.strain().ntime()) else {
            let fit = identify_tests(&[problem], start, Some(&BOUNDS), &LmOptions::default())?;
            return Ok(fit.converged.then_some(fit.params));
        };
        let fields = SensitivityFields::new(&problem, &self.data.coords, options)?;
        if setup.updates == Updates::Live {
            let (mut problem, mut fields) = (problem, fields);
            return minimise(start, |params| {
                problem.update_sensitivity_fields(&mut fields, params)?;
                Ok(problem.evaluate(params)?.residuals)
            });
        }
        // With noise, some fits alternate between parameters about 1e-5 apart.
        let mut tests = [(problem, fields)];
        for step_tolerance in [1e-6, 1e-4] {
            let lm = LmOptions {
                step_tolerance,
                ..Default::default()
            };
            let rule = UpdateRule::SELECTIVE;
            let fit = identify_tests_with_sensitivity(&mut tests, start, Some(&BOUNDS), &lm, rule)?;
            if fit.converged {
                return Ok(Some(fit.params));
            }
        }
        Ok(None)
    }

    fn fits(&self, setup: &Setup, draws: usize) -> Result<Fits, FastError> {
        let found = (0..draws)
            .map(|draw| self.fit(setup, Some(draw), 0))
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Fits {
            truth: self.dataset.truth,
            found: found.iter().flatten().copied().collect(),
            failed: found.iter().filter(|f| f.is_none()).count(),
        })
    }

    /// Largest difference of either parameter between fits from all starts, relative to
    /// the truth, and how many did not converge.
    fn spread(&self, setup: &Setup, draw: Option<usize>) -> Result<(f64, usize), FastError> {
        let found = (0..STARTS)
            .map(|start| self.fit(setup, draw, start))
            .collect::<Result<Vec<_>, _>>()?;
        let range = |get: fn(&Params) -> f64| {
            let values = found.iter().flatten().map(get);
            let (low, high) = values.fold((f64::INFINITY, 0.0_f64), |(low, high), v| {
                (low.min(v), high.max(v))
            });
            (high - low) / get(&self.dataset.truth)
        };
        let failed = found.iter().filter(|f| f.is_none()).count();
        Ok((range(|p| p.y0).max(range(|p| p.h)), failed))
    }
}

struct Fits {
    truth: Params,
    found: Vec<Params>,
    failed: usize,
}

impl Fits {
    /// Mean relative to the truth, with the coefficient of variation in percent.
    fn cells(&self) -> String {
        let of = |get: fn(&Params) -> f64| {
            let n = self.found.len() as f64;
            let mean = self.found.iter().map(get).sum::<f64>() / n;
            let squares: f64 = self.found.iter().map(|p| (get(p) - mean).powi(2)).sum();
            let relative = mean / get(&self.truth);
            match self.found.len() {
                0 => "-".to_string(),
                1 => format!("{relative:.3}"),
                _ if relative < 0.001 => "0".to_string(),
                _ => format!(
                    "{relative:.3} ± {:.2}%",
                    100.0 * (squares / (n - 1.0)).sqrt() / mean
                ),
            }
        };
        let failed = match self.failed {
            0 => String::new(),
            n => format!(" ({n} not converged)"),
        };
        format!("{} | {}{failed}", of(|p| p.y0), of(|p| p.h))
    }
}

/// Minimise a sum of squares: Levenberg-Marquardt with forward differences.
fn minimise(
    start: Params,
    mut residuals_at: impl FnMut(Params) -> Result<Vec<f64>, FastError>,
) -> Result<Option<Params>, FastError> {
    // Logarithms keep the parameters positive.
    let (lower, upper) = (BOUNDS.lower, BOUNDS.upper);
    let of = |x: [f64; 2]| Params {
        y0: x[0].exp(),
        h: x[1].exp(),
    };
    let mut residuals = |x| residuals_at(of(x));
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    let mut x = [start.y0.ln(), start.h.ln()];
    let mut now = residuals(x)?;
    let mut damping = 1e-3;
    for _ in 0..100 {
        let mut slopes = Vec::new();
        for i in 0..2 {
            // Large enough to smooth over single points which start to yield.
            let difference = 1e-4;
            let mut there = x;
            there[i] += difference;
            let ahead = residuals(there)?;
            slopes.push(
                ahead
                    .iter()
                    .zip(&now)
                    .map(|(a, b)| (a - b) / difference)
                    .collect::<Vec<_>>(),
            );
        }
        let (a, b, d) = (
            dot(&slopes[0], &slopes[0]),
            dot(&slopes[0], &slopes[1]),
            dot(&slopes[1], &slopes[1]),
        );
        let (g, h) = (dot(&slopes[0], &now), dot(&slopes[1], &now));
        let before = dot(&now, &now);
        loop {
            let (p, q) = (a * (1.0 + damping), d * (1.0 + damping));
            let determinant = p * q - b * b;
            let mut step = [(b * h - q * g) / determinant, (b * g - p * h) / determinant];
            // On the bound H stays, and the best Y0 is that for a fixed H.
            if x[1] <= lower.h.ln() && step[1] < 0.0 {
                step = [-g / p, 0.0];
            }
            let trial = [
                (x[0] + step[0].clamp(-1.0, 1.0)).clamp(lower.y0.ln(), upper.y0.ln()),
                (x[1] + step[1].clamp(-1.0, 1.0)).clamp(lower.h.ln(), upper.h.ln()),
            ];
            let moved = (trial[0] - x[0]).abs().max((trial[1] - x[1]).abs());
            if moved < 1e-5 {
                return Ok(Some(of(x)));
            }
            let next = residuals(trial)?;
            if dot(&next, &next) < before {
                (x, now) = (trial, next);
                damping *= 0.1;
                break;
            }
            damping = (damping * 5.0).max(1e-8);
        }
    }
    Ok(None)
}

/// Radial return for plane stress with linear hardening, as in `vonMises.m`, for one
/// point. With `reset`, every elastic step sets the plastic strain to zero. That is what
/// `vonMises.m` would do without the line which carries `PEEQ` over from the previous
/// step ("for elastic unloading"). It makes no difference to exact data, but noise
/// unloads many points at every step, and each then loses its hardening.
fn stress_history(
    elasticity: Elasticity,
    params: Params,
    reset: bool,
    strain: &[[f64; 3]],
    out: &mut [[f64; 3]],
) {
    let (e, nu) = (elasticity.youngs_modulus, elasticity.poisson_ratio);
    let (plane, twice_g) = (e / (1.0 - nu * nu), e / (1.0 + nu));
    let (ka, kb) = (e / (3.0 * (1.0 - nu)), twice_g);
    let (mut s, mut plastic_strain, mut before) = ([0.0; 3], 0.0, [0.0; 3]);
    for (now, out) in strain.iter().zip(out) {
        let d: [f64; 3] = std::array::from_fn(|k| now[k] - before[k]);
        before = *now;
        s[0] += plane * (d[0] + nu * d[1]);
        s[1] += plane * (d[1] + nu * d[0]);
        s[2] += twice_g * d[2];
        let a = (s[0] + s[1]).powi(2) / 6.0;
        let b = 0.5 * (s[1] - s[0]).powi(2) + 2.0 * s[2] * s[2];
        let ksi = |l: f64| a / (1.0 + ka * l).powi(2) + b / (1.0 + kb * l).powi(2);
        let yield_stress = params.y0 + params.h * plastic_strain;
        if 0.5 * (a + b) > yield_stress * yield_stress / 3.0 {
            let mut l = 0.0;
            for _ in 0..50 {
                let slope =
                    -2.0 * ka * a / (1.0 + ka * l).powi(3) - 2.0 * kb * b / (1.0 + kb * l).powi(3);
                let root = (2.0 / 3.0 * ksi(l)).sqrt();
                let y = yield_stress + params.h * l * root;
                let dy = params.h * (root + l * slope / (3.0 * root));
                let step = (0.5 * ksi(l) - y * y / 3.0) / (0.5 * slope - 2.0 / 3.0 * y * dy);
                l -= step;
                if step.abs() < 1e-11 * l.abs() {
                    break;
                }
            }
            plastic_strain += l * (2.0 / 3.0 * ksi(l)).sqrt();
            let mean = 0.5 * (s[0] + s[1]) / (1.0 + ka * l);
            let half = 0.5 * (s[1] - s[0]) / (1.0 + kb * l);
            s = [mean - half, mean + half, s[2] / (1.0 + kb * l)];
        } else if reset {
            plastic_strain = 0.0;
        }
        *out = s;
    }
}

/// Identification with [`stress_history`], through the virtual mesh of the library.
struct Own<'a> {
    test: &'a Test,
    reset: bool,
    options: Option<SensitivityOptions>,
    ntime: usize,
    /// `[point][time]`
    strain: Vec<[f64; 3]>,
    /// Location in the mesh and area.
    points: Vec<(Location, f64)>,
    force: Vec<f64>,
    mesh: VirtualMesh,
}

/// Of each field, scaled: gradients `[time][element]` and external work.
type OwnFields = Vec<(Vec<ElementGradient>, Vec<f64>)>;

fn work(gradient: &[ElementGradient], moments: &[Moments]) -> f64 {
    let (a, b) = (gradient.as_flattened(), moments.as_flattened());
    let pairs = a.as_flattened().iter().zip(b.as_flattened());
    pairs.map(|(a, b)| a * b).sum()
}

impl<'a> Own<'a> {
    fn new(test: &'a Test, setup: &Setup, draw: Option<usize>) -> Result<Self, FastError> {
        let coords = &test.data.coords;
        let (series, force) = test.measured(setup, draw);
        let nx = series.shape.1;
        let finite = |&g: &usize| {
            let strain = series.time_steps[0].at_point(g / nx, g % nx);
            coords.at_point(g / nx, g % nx).0.is_finite() && strain.0.is_finite()
        };
        let grid: Vec<usize> = (0..coords.area.len()).filter(finite).collect();
        let elements = [setup.elements; 2];
        let mesh =
            VirtualMesh::new(coords, &grid, elements, Target::Strain).map_err(FastError::Mesh)?;
        let points = grid.iter().map(|g| {
            let (i, j) = (g / nx, g % nx);
            let (x, y) = coords.at_point(i, j);
            (mesh.locate(x, y), coords.area[[i, j]])
        });
        let strain = grid.iter().flat_map(|g| {
            series.time_steps.iter().map(move |step| {
                let (e11, e22, e12) = step.at_point(g / nx, g % nx);
                [e11, e22, e12]
            })
        });
        Ok(Self {
            test,
            reset: setup.stress == Stress::OwnReset,
            options: setup.options(series.ntime()),
            ntime: series.ntime(),
            strain: strain.collect(),
            points: points.collect(),
            force: force.values,
            mesh,
        })
    }

    fn stress(&self, params: Params) -> Vec<[f64; 3]> {
        let mut stress = vec![[0.0; 3]; self.strain.len()];
        stress
            .par_chunks_mut(self.ntime)
            .zip(self.strain.par_chunks(self.ntime))
            .for_each(|(out, strain)| {
                let elasticity = self.test.dataset.elasticity;
                stress_history(elasticity, params, self.reset, strain, out);
            });
        stress
    }

    /// `[time][element]` of a map given at each point and step.
    fn moments(&self, map: impl Fn(usize, usize) -> [f64; 3] + Sync) -> Vec<Moments> {
        let ne = self.mesh.nelements();
        let zero = || vec![Moments::default(); self.ntime * ne];
        let point = |mut sums: Vec<Moments>, i: usize| {
            let Location { element, s, r } = self.points[i].0;
            for t in 0..self.ntime {
                let [s11, s22, s12] = map(i, t);
                let terms = [(s11, r), (s12, s), (s12, r), (s22, s)];
                for (sum, (v, local)) in sums[t * ne + element].iter_mut().zip(terms) {
                    sum[0] += v;
                    sum[1] += v * local;
                }
            }
            sums
        };
        (0..self.points.len())
            .into_par_iter()
            .fold(zero, point)
            .reduce(zero, |mut a, b| {
                for (a, b) in a.iter_mut().flatten().zip(b.iter().flatten()) {
                    a[0] += b[0];
                    a[1] += b[1];
                }
                a
            })
    }

    fn weighted(&self, stress: &[[f64; 3]]) -> Vec<Moments> {
        self.moments(|i, t| stress[i * self.ntime + t].map(|s| s * self.points[i].1))
    }

    fn fields(&self, params: Params) -> OwnFields {
        let (ne, ndofs) = (self.mesh.nelements(), self.mesh.ndofs());
        let Some(options) = self.options else {
            let mut uniform = ElementGradient::default();
            uniform[3][0] = 1.0 / self.test.data.coords.calc_roi_height();
            return vec![(vec![uniform; self.ntime * ne], self.force.clone())];
        };
        let stress = self.stress(params);
        let weighted = self.weighted(&stress);
        let less = 1.0 - options.perturbation;
        let perturbed = [
            Params {
                y0: params.y0 * less,
                ..params
            },
            Params {
                h: params.h * less,
                ..params
            },
        ];
        let field = |params| {
            let varied = self.stress(params);
            let sensitivity = |i: usize, t: usize| -> [f64; 3] {
                let at = i * self.ntime + t;
                std::array::from_fn(|k| stress[at][k] - varied[at][k])
            };
            let maps = self.moments(|i, t| match options.kind {
                SensitivityKind::Total => sensitivity(i, t),
                SensitivityKind::Incremental if t == 0 => [0.0; 3],
                SensitivityKind::Incremental => {
                    let (now, before) = (sensitivity(i, t), sensitivity(i, t - 1));
                    std::array::from_fn(|k| now[k] - before[k])
                }
            });
            let u = self.mesh.project(&maps);
            let steps = u.chunks_exact(ndofs);
            let mut gradients: Vec<_> = steps
                .clone()
                .flat_map(|u| (0..ne).map(move |e| self.mesh.gradient(u, e)))
                .collect();
            let mut external: Vec<_> = steps
                .zip(&self.force)
                .map(|(u, f)| f * self.mesh.edge_displacement(u))
                .collect();
            let mut sizes: Vec<f64> = gradients
                .chunks_exact(ne)
                .zip(weighted.chunks_exact(ne))
                .map(|(gradient, moments)| work(gradient, moments).abs())
                .collect();
            sizes.sort_by(|a, b| b.total_cmp(a));
            let count = (options.scaling_fraction * self.ntime as f64) as usize;
            let count = count.max(1);
            let scale = count as f64 / sizes[..count].iter().sum::<f64>();
            let values = gradients.as_flattened_mut().as_flattened_mut();
            values.iter_mut().for_each(|v| *v *= scale);
            external.iter_mut().for_each(|v| *v *= scale);
            (gradients, external)
        };
        perturbed.into_iter().map(field).collect()
    }

    fn residuals(&self, fields: &OwnFields, params: Params) -> Vec<f64> {
        let ne = self.mesh.nelements();
        let weighted = self.weighted(&self.stress(params));
        let mut out = Vec::new();
        for (gradients, external) in fields {
            let steps = gradients.chunks_exact(ne).zip(weighted.chunks_exact(ne));
            out.extend(steps.zip(external).map(|((g, m), e)| work(g, m) - e));
        }
        out
    }

    /// Fields are updated after each fit with fixed ones, until they
    /// move it by less than 0.1%, far below the effect of noise.
    fn fit(&self, start: Params) -> Result<Option<Params>, FastError> {
        let mut params = start;
        for _ in 0..30 {
            let fields = self.fields(params);
            let Some(next) = minimise(params, |p| Ok(self.residuals(&fields, p)))? else {
                return Ok(None);
            };
            let truth = self.test.dataset.truth;
            let moved = ((next.y0 - params.y0) / truth.y0)
                .abs()
                .max(((next.h - params.h) / truth.h).abs());
            params = next;
            if self.options.is_none() || moved < 1e-3 {
                return Ok(Some(params));
            }
        }
        Ok(None)
    }
}

const FIELDS: [(&str, Option<SensitivityKind>); 3] = [
    ("uniform", None),
    ("incremental", Some(SensitivityKind::Incremental)),
    ("total", Some(SensitivityKind::Total)),
];

fn ways() -> Vec<(String, Setup)> {
    let mut ways = Vec::new();
    for (name, kind) in FIELDS {
        ways.push((name.to_string(), Setup::paper(1, kind)));
        if kind.is_some() {
            let live = Setup {
                updates: Updates::Live,
                ..Setup::paper(1, kind)
            };
            ways.push((format!("{name}, live"), live));
        }
    }
    ways
}

fn tables(draws: usize) -> Result<(), Box<dyn Error>> {
    let test = Test::load(paper())?;
    let steps = [1, 2, 3, 4];
    println!("| Fields | Steps | Noise | Y0 | H | Spread between starts | Not converged |");
    println!("|---|---|---|---|---|---|---|");
    for (name, setup) in ways() {
        for every in steps {
            let setup = Setup { every, ..setup };
            let ntime = test.data.force.len() / every;
            let (spread, failed) = test.spread(&setup, None)?;
            let exact = Fits {
                truth: test.dataset.truth,
                found: test.fit(&setup, None, 0)?.into_iter().collect(),
                failed: 0,
            };
            println!(
                "| {name} | {ntime} | none | {} | {spread:.1e} | {failed} of {STARTS} |",
                exact.cells()
            );
        }
        for every in steps {
            let setup = Setup { every, ..setup };
            let ntime = test.data.force.len() / every;
            let (mut spread, mut failed) = (0.0_f64, 0);
            for draw in 0..2 {
                let (s, f) = test.spread(&setup, Some(draw))?;
                spread = spread.max(s);
                failed += f;
            }
            println!(
                "| {name} | {ntime} | 150 | {} | {spread:.1e} | {failed} of {} |",
                test.fits(&setup, draws)?.cells(),
                2 * STARTS
            );
        }
    }
    Ok(())
}

fn reset(draws: usize) -> Result<(), Box<dyn Error>> {
    let test = Test::load(paper())?;
    println!("| Stress | Steps | Uniform Y0 | H | Incremental Y0 | H | Total Y0 | H |");
    println!("|---|---|---|---|---|---|---|---|");
    for (name, stress, scaled_by, shear_noise, draws) in [
        // Must repeat `tables`.
        ("correct", Stress::Own, ScaledBy::Share(0.15), 0.5, 2),
        ("reset", Stress::OwnReset, ScaledBy::Share(0.15), 0.5, draws),
        (
            "reset, always 15 values",
            Stress::OwnReset,
            ScaledBy::Values(15),
            0.5,
            draws.min(5),
        ),
        (
            "reset, 150 on tensor shear",
            Stress::OwnReset,
            ScaledBy::Share(0.15),
            1.0,
            draws.min(5),
        ),
    ] {
        for every in 1..=4 {
            let mut cells = Vec::new();
            for (_, kind) in FIELDS {
                let setup = Setup {
                    stress,
                    scaled_by,
                    shear_noise,
                    ..Setup::paper(every, kind)
                };
                cells.push(test.fits(&setup, draws)?.cells());
            }
            let ntime = test.data.force.len() / every;
            println!("| {name} | {ntime} | {} |", cells.join(" | "));
        }
    }
    Ok(())
}

/// Settings of our noise study, `examples/noise_study.rs`, with its noise and steps.
fn ours(kind: Option<SensitivityKind>) -> Setup {
    Setup {
        every: 1,
        noise: 200e-6,
        shear_noise: 1.0,
        perturbation: 0.15,
        elements: 10,
        scaled_by: ScaledBy::Share(0.3),
        ..Setup::paper(1, kind)
    }
}

fn changes(draws: usize) -> Result<(), Box<dyn Error>> {
    type Change = (&'static str, fn(&mut Setup));
    type Base = (Dataset, fn(Option<SensitivityKind>) -> Setup);
    // Each row sets one thing; the row which repeats the base shows nothing new.
    let changes: [Change; 14] = [
        ("dX 0.05", |s| s.perturbation = 0.05),
        ("dX 0.15", |s| s.perturbation = 0.15),
        ("mesh 7 x 7", |s| s.elements = 7),
        ("mesh 10 x 10", |s| s.elements = 10),
        ("scaled by the largest value", |s| {
            s.scaled_by = ScaledBy::Values(1)
        }),
        ("scaled by 10%", |s| s.scaled_by = ScaledBy::Share(0.1)),
        ("scaled by 15%", |s| s.scaled_by = ScaledBy::Share(0.15)),
        ("scaled by 30%", |s| s.scaled_by = ScaledBy::Share(0.3)),
        ("scaled by 100%", |s| s.scaled_by = ScaledBy::Share(1.0)),
        ("live fields", |s| s.updates = Updates::Live),
        ("noise 150", |s| s.noise = 150e-6),
        ("noise 200", |s| s.noise = 200e-6),
        ("full noise on tensor shear", |s| s.shear_noise = 1.0),
        ("half noise on tensor shear", |s| s.shear_noise = 0.5),
    ];
    println!("| Specimen | Changed | Uniform Y0 | H | Incremental Y0 | H | Total Y0 | H |");
    println!("|---|---|---|---|---|---|---|---|");
    let exact_linear = Dataset::find("exact_linear")?;
    let base: [Base; 2] = [
        (paper(), |kind| Setup::paper(2, kind)),
        (exact_linear, ours),
    ];
    for (dataset, base) in base {
        let test = Test::load(dataset.clone())?;
        let row = |name: &str, change: fn(&mut Setup)| -> Result<(), FastError> {
            let mut cells = Vec::new();
            for (_, kind) in FIELDS {
                let mut setup = base(kind);
                change(&mut setup);
                cells.push(test.fits(&setup, draws)?.cells());
            }
            println!("| {} | {name} | {} |", dataset.name, cells.join(" | "));
            Ok(())
        };
        row("nothing", |_| ())?;
        for (name, change) in changes {
            row(name, change)?;
        }
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let part = args.next().unwrap_or_else(|| "tables".to_string());
    let draws = args.next().map(|n| n.parse()).transpose()?;
    match part.as_str() {
        "tables" => tables(draws.unwrap_or(30)),
        "reset" => reset(draws.unwrap_or(5)),
        "changes" => changes(draws.unwrap_or(10)),
        _ => Err("PART is tables, reset or changes".into()),
    }
}
