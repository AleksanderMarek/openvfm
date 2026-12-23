//! Why strain noise biases the identification, on `exact_linear`.
//!
//! `cargo run --release --example noise_study [-- PART [DRAWS [NOISE]]]`
//!
//! Gaussian noise of NOISE microstrain [default: 200] is added to each strain
//! component and point, over DRAWS draws [default: 20].
//!
//! PART `history` [default]: noise independent at every step, or one field constant
//! in time, or independent noise with smoothing over time or with load steps left
//! out. Constant noise has the same amplitude but no increments after the first
//! step.
//!
//! PART `refined`: load steps split into 1, 5 and 10 by linear interpolation of the
//! strain, for a range of the perturbation dX of sensitivity-based fields. Noise is
//! independent at every fine step, or interpolated between the original steps, or
//! constant in time. Between two steps the interpolated strain gives no stress in
//! equilibrium, so no single force suits all virtual fields. The fields are therefore
//! computed once, at the true parameters from the noisy strain, and the external work
//! of each is the internal work of the exact strain at the true parameters.
//!
//! PART `amplitude`: the first two cases of `history` for 5 to 400 microstrain,
//! with the uniform field.
//!
//! PART `mechanism`: where the bias comes from, at the true parameters. The error of
//! the internal work of the uniform field, next to that of the von Mises stress,
//! both of the noisy stress (mean over draws and points) and of the stress averaged
//! over the draws. The yield surface is convex, so scatter of the stress around it
//! averages to a point inside. False plastic strain alone would raise the stress.
//! Few draws leave noise in the averaged stress, which hides part of its deficit.
//!
//! PART `unloading`: the options for elastic steps of yielding points, on 50 steps and
//! on every 2nd, without noise and with independent noise. In `50 + 5 unloading`,
//! without noise only, five steps of real elastic unloading to half the load follow the
//! test: stress and force shrink in proportion, which keeps equilibrium, and strain by
//! Hooke's law. The last columns count, at the true parameters, the elastic steps right
//! after a plastic one, and all those after first yield, in % of the plastic ones. Fits
//! which did not converge are left out of the means and counted.
//!
//! Every treatment is also applied to the exact strain; that error is not from
//! noise. Bias is relative to the truth and includes it. Plastic strain is the mean
//! over the points at the last step, at the true parameters.

use std::error::Error;

use ndarray::Zip;
use vfm_rust::datasets::{Dataset, Measurements};
use vfm_rust::fast::{
    FastError, FastVonMises, LinearHardeningParams, PackedStrain, Problem, SensitivityFields,
    SensitivityKind, SensitivityOptions, StressHistory, Unloading,
};
use vfm_rust::models::Tensor2D;
use vfm_rust::{Force, TimeSeries, VirtualGradient};

mod study;
use study::{Fields, fit, mean_plastic_strain};

const TOTAL: SensitivityKind = SensitivityKind::Total;
const INCREMENTAL: SensitivityKind = SensitivityKind::Incremental;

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

    fn field(&mut self, shape: (usize, usize), amplitude: f64) -> Tensor2D {
        let mut field = Tensor2D::new(shape.0, shape.1);
        for grid in [&mut field.c11, &mut field.c22, &mut field.c12] {
            grid.mapv_inplace(|_| amplitude * self.normal());
        }
        field
    }
}

/// `sum w_i a_i` of some steps.
fn combine<'a>(
    shape: (usize, usize),
    terms: impl IntoIterator<Item = (f64, &'a Tensor2D)>,
) -> Tensor2D {
    let mut out = Tensor2D::new(shape.0, shape.1);
    for (w, a) in terms {
        for (out, a) in [
            (&mut out.c11, &a.c11),
            (&mut out.c22, &a.c22),
            (&mut out.c12, &a.c12),
        ] {
            Zip::from(out).and(a).for_each(|o, &a| *o += w * a);
        }
    }
    out
}

/// Split every load step into `parts` by linear interpolation, from zero strain.
fn refine(strain: &TimeSeries, parts: usize) -> TimeSeries {
    let mut time_steps = Vec::with_capacity(strain.ntime() * parts);
    for (t, end) in strain.time_steps.iter().enumerate() {
        for k in 1..=parts {
            let w = k as f64 / parts as f64;
            let start = t.checked_sub(1).map(|t| (1.0 - w, &strain.time_steps[t]));
            time_steps.push(combine(strain.shape, start.into_iter().chain([(w, end)])));
        }
    }
    TimeSeries {
        time_steps,
        shape: strain.shape,
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Noise {
    /// Another field at every step.
    Independent,
    /// Another field at every step of the original history, interpolated.
    Interpolated,
    /// The same field at every step.
    Constant,
}

/// Add noise to a history of which every original step has `parts`.
fn add_noise(
    strain: &TimeSeries,
    noise: Noise,
    amplitude: f64,
    parts: usize,
    draw: usize,
) -> TimeSeries {
    let shape = strain.shape;
    let ntime = strain.ntime();
    let mut random = Random(0x5eed_0000 + (draw as u64) * 0x1_0000_0001);
    let fields = match noise {
        Noise::Constant => TimeSeries {
            time_steps: vec![random.field(shape, amplitude); ntime],
            shape,
        },
        Noise::Independent | Noise::Interpolated => {
            let split = if noise == Noise::Independent {
                1
            } else {
                parts
            };
            let coarse = TimeSeries {
                time_steps: (0..ntime / split)
                    .map(|_| random.field(shape, amplitude))
                    .collect(),
                shape,
            };
            if split == 1 {
                coarse
            } else {
                refine(&coarse, split)
            }
        }
    };
    let time_steps = strain
        .time_steps
        .iter()
        .zip(&fields.time_steps)
        .map(|(a, b)| combine(shape, [(1.0, a), (1.0, b)]))
        .collect();
    TimeSeries { time_steps, shape }
}

#[derive(Clone, Copy)]
enum Treatment {
    None,
    /// Straight line fitted around each step, with Gaussian weights of this
    /// standard deviation in steps. It keeps a history which is linear in time.
    Smooth(f64),
    /// Every so many steps, counted so that the last one is kept.
    Skip(usize),
}

impl Treatment {
    fn apply(self, strain: &TimeSeries) -> TimeSeries {
        let time_steps = match self {
            Self::None => strain.time_steps.clone(),
            Self::Skip(_) => self
                .kept(strain.ntime())
                .map(|t| strain.time_steps[t].clone())
                .collect(),
            Self::Smooth(sigma) => (0..strain.ntime())
                .map(|t| {
                    let weight = |s: usize| {
                        let d = s as f64 - t as f64;
                        (d, (-0.5 * (d / sigma).powi(2)).exp())
                    };
                    let (mut m0, mut m1, mut m2) = (0.0, 0.0, 0.0);
                    for (d, w) in (0..strain.ntime()).map(weight) {
                        m0 += w;
                        m1 += w * d;
                        m2 += w * d * d;
                    }
                    let terms = strain.time_steps.iter().enumerate().map(|(s, a)| {
                        let (d, w) = weight(s);
                        (w * (m2 - m1 * d) / (m0 * m2 - m1 * m1), a)
                    });
                    combine(strain.shape, terms)
                })
                .collect(),
        };
        TimeSeries {
            time_steps,
            shape: strain.shape,
        }
    }

    fn kept(self, ntime: usize) -> impl Iterator<Item = usize> {
        let every = if let Self::Skip(n) = self { n } else { 1 };
        ((ntime - 1) % every..ntime).step_by(every)
    }
}

/// Identifies one strain history with each of the fields, and its plastic strain.
struct Study<'a> {
    dataset: &'a Dataset,
    data: &'a Measurements,
    force: Force,
    fields: Vec<Fields>,
    unloading: Unloading,
}

type Found = (f64, Vec<Option<LinearHardeningParams>>);

impl Study<'_> {
    fn uniform(&self, ntime: usize) -> VirtualGradient {
        VirtualGradient::uniform_tension(
            self.data.strain.shape,
            ntime,
            self.data.coords.calc_roi_height(),
        )
    }

    fn problem(&self, strain: &TimeSeries) -> Result<Problem, FastError> {
        let problem = Problem::small_strain(
            self.dataset.elasticity,
            strain,
            &[self.uniform(strain.ntime())],
            &self.data.coords.area,
            &self.force,
        )?;
        Ok(problem.with_unloading(self.unloading))
    }

    fn run(&self, strain: &TimeSeries) -> Result<Found, FastError> {
        let packed = PackedStrain::from_strain(strain)?;
        let plastic = mean_plastic_strain(self.dataset.elasticity, self.dataset.truth, &packed)?;
        let fits = self
            .fields
            .iter()
            // The uniform field needs a fresh problem: the others replace it.
            .map(|&fields| {
                let fit = fit(&mut self.problem(strain)?, &self.data.coords, fields)?;
                Ok(fit.map(|fit| fit.params))
            })
            .collect::<Result<_, FastError>>()?;
        Ok((plastic.last().copied().unwrap_or(0.0), fits))
    }

    /// As `run`, with fields and external work from the true parameters: see the
    /// `refined` part in the documentation at the top.
    fn run_consistent(&self, exact: &TimeSeries, strain: &TimeSeries) -> Result<Found, FastError> {
        let coords = &self.data.coords;
        let truth = self.dataset.truth;
        let model = FastVonMises::new(self.dataset.elasticity, truth)?;
        let mut exact = self.problem(exact)?;
        let mut noisy = self.problem(strain)?;
        let plastic = mean_plastic_strain(self.dataset.elasticity, truth, noisy.strain())?;
        let mut fits = Vec::new();
        for &fields in &self.fields {
            let gradients = match fields {
                None => vec![self.uniform(strain.ntime())],
                Some((kind, perturbation)) => {
                    let options = SensitivityOptions {
                        kind,
                        perturbation,
                        ..Default::default()
                    };
                    let mut fields = SensitivityFields::new(&noisy, coords, options)?;
                    noisy.update_sensitivity_fields(&mut fields, truth)?;
                    let mut gradients = fields.to_gradients(coords);
                    for (field, scale) in gradients.iter_mut().zip(fields.scales()) {
                        for step in &mut field.gradient.time_steps {
                            for c in [&mut step.c11, &mut step.c12, &mut step.c21, &mut step.c22] {
                                *c *= scale;
                            }
                        }
                    }
                    gradients.into()
                }
            };
            exact.set_virtual_fields(&gradients)?;
            noisy.set_virtual_fields(&gradients)?;
            noisy.set_external_work(model.internal_work(exact.strain(), exact.fields())?)?;
            fits.push(fit(&mut noisy, coords, None)?.map(|fit| fit.params));
        }
        Ok((plastic.last().copied().unwrap_or(0.0), fits))
    }

    /// Mean and standard deviation of the errors, in % of the truth.
    fn errors(&self, runs: &[Found], field: usize) -> String {
        let found: Vec<_> = runs.iter().filter_map(|r| r.1[field]).collect();
        let truth = self.dataset.truth;
        let of = |get: fn(&LinearHardeningParams) -> f64| {
            let errors: Vec<f64> = found
                .iter()
                .map(|p| 100.0 * (get(p) / get(&truth) - 1.0))
                .collect();
            let n = errors.len() as f64;
            let mean = errors.iter().sum::<f64>() / n;
            let squares: f64 = errors.iter().map(|e| (e - mean).powi(2)).sum();
            match errors.len() {
                0 => "-".to_string(),
                1 => format!("{mean:+.4}"),
                _ => format!("{mean:+.3} ± {:.3}", (squares / (n - 1.0)).sqrt()),
            }
        };
        let missing = match runs.len() - found.len() {
            0 => String::new(),
            n => format!(" ({n} of {} fits failed)", runs.len()),
        };
        format!("{}, {}{missing}", of(|p| p.y0), of(|p| p.h))
    }
}

fn plastic_percent(runs: &[Found]) -> f64 {
    100.0 * runs.iter().map(|r| r.0).sum::<f64>() / runs.len() as f64
}

fn history(
    dataset: &Dataset,
    data: &Measurements,
    draws: usize,
    amplitude: f64,
) -> Result<(), Box<dyn Error>> {
    println!(
        "| History | Noise | Plastic strain, % | Uniform: Y0, H | Total: Y0, H | Incremental: Y0, H |\n\
         |---|---|---|---|---|---|"
    );
    for (name, treatment, noises) in [
        (
            "50 steps",
            Treatment::None,
            &[Noise::Independent, Noise::Constant][..],
        ),
        (
            "smoothed over time, sigma 1",
            Treatment::Smooth(1.0),
            &[Noise::Independent],
        ),
        (
            "smoothed over time, sigma 2",
            Treatment::Smooth(2.0),
            &[Noise::Independent],
        ),
        ("every 2nd step", Treatment::Skip(2), &[Noise::Independent]),
        ("every 5th step", Treatment::Skip(5), &[Noise::Independent]),
        (
            "every 10th step",
            Treatment::Skip(10),
            &[Noise::Independent],
        ),
    ] {
        let force = treatment
            .kept(data.force.len())
            .map(|t| data.force.values[t])
            .collect();
        let study = Study {
            dataset,
            data,
            force: Force::from_vec(force),
            fields: vec![None, Some((TOTAL, 0.15)), Some((INCREMENTAL, 0.15))],
            unloading: Unloading::Elastic,
        };
        let print = |noise: &str, runs: &[Found]| {
            let errors: Vec<_> = (0..3).map(|i| study.errors(runs, i)).collect();
            println!(
                "| {name} | {noise} | {:.4} | {} |",
                plastic_percent(runs),
                errors.join(" | ")
            );
        };
        print("none", &[study.run(&treatment.apply(&data.strain))?]);
        for &noise in noises {
            let runs = (0..draws)
                .map(|draw| {
                    let noisy = add_noise(&data.strain, noise, amplitude, 1, draw);
                    study.run(&treatment.apply(&noisy))
                })
                .collect::<Result<Vec<_>, _>>()?;
            let label = if noise == Noise::Constant {
                "constant"
            } else {
                "independent"
            };
            print(label, &runs);
        }
    }
    Ok(())
}

fn unloading(
    dataset: &Dataset,
    data: &Measurements,
    draws: usize,
    amplitude: f64,
) -> Result<(), Box<dyn Error>> {
    println!(
        "| History | Noise | Unloading | Uniform: Y0, H | Total: Y0, H | Incremental: Y0, H | After plastic, % | After yield, % |\n\
         |---|---|---|---|---|---|---|---|"
    );
    let (unloaded, unloaded_force) = with_real_unloading(dataset, data)?;
    let original = (&data.strain, &data.force.values);
    let unloaded = (&unloaded, &unloaded_force);
    for (name, (strain, force), treatment, draws) in [
        ("50 steps", original, Treatment::None, draws),
        ("every 2nd step", original, Treatment::Skip(2), draws),
        ("50 + 5 unloading", unloaded, Treatment::None, 0),
    ] {
        let kept = treatment.kept(force.len());
        let exact = [treatment.apply(strain)];
        let noisy: Vec<_> = (0..draws)
            .map(|draw| {
                let noisy = add_noise(strain, Noise::Independent, amplitude, 1, draw);
                treatment.apply(&noisy)
            })
            .collect();
        let mut study = Study {
            dataset,
            data,
            force: Force::from_vec(kept.map(|t| force[t]).collect()),
            fields: vec![None, Some((TOTAL, 0.15)), Some((INCREMENTAL, 0.15))],
            unloading: Unloading::Elastic,
        };
        for (noise, strains) in [("none", &exact[..]), ("independent", &noisy)] {
            if strains.is_empty() {
                continue;
            }
            for unloading in [
                Unloading::Elastic,
                Unloading::Hold,
                Unloading::Extrapolate,
                Unloading::HoldUntilYield,
            ] {
                study.unloading = unloading;
                let runs = strains
                    .iter()
                    .map(|strain| study.run(strain))
                    .collect::<Result<Vec<_>, _>>()?;
                let errors: Vec<_> = (0..3).map(|i| study.errors(&runs, i)).collect();
                let count = study.problem(&strains[0])?.count_unloading(dataset.truth)?;
                let part = |n: usize| 100.0 * n as f64 / count.plastic as f64;
                println!(
                    "| {name} | {noise} | {unloading:?} | {} | {:.1} | {:.1} |",
                    errors.join(" | "),
                    part(count.unloading),
                    part(count.elastic_after_yield)
                );
            }
        }
    }
    Ok(())
}

/// The history with elastic unloading to half the load in five more steps, and its force.
fn with_real_unloading(
    dataset: &Dataset,
    data: &Measurements,
) -> Result<(TimeSeries, Vec<f64>), Box<dyn Error>> {
    let stress = dataset.load_fe_stress()?.ok_or("needs the FE stress")?;
    let (e, nu) = (
        dataset.elasticity.youngs_modulus,
        dataset.elasticity.poisson_ratio,
    );
    let mut strain = data.strain.clone();
    let mut force = data.force.values.clone();
    let (Some(last), Some(s), Some(&peak)) = (
        data.strain.time_steps.last(),
        stress.time_steps.last(),
        force.last(),
    ) else {
        return Err("no load steps".into());
    };
    let elastic = Tensor2D::from_components(
        (&s.c11 - &(&s.c22 * nu)) / e,
        (&s.c22 - &(&s.c11 * nu)) / e,
        &s.c12 * ((1.0 + nu) / e),
    );
    for k in 1..=5 {
        let part = 0.1 * f64::from(k);
        let terms = [(1.0, last), (-part, &elastic)];
        strain.time_steps.push(combine(strain.shape, terms));
        force.push((1.0 - part) * peak);
    }
    Ok((strain, force))
}

fn amplitudes(dataset: &Dataset, data: &Measurements, draws: usize) -> Result<(), Box<dyn Error>> {
    let study = Study {
        dataset,
        data,
        force: Force::from_vec(data.force.values.clone()),
        fields: vec![None],
        unloading: Unloading::Elastic,
    };
    println!(
        "| Noise, microstrain | Independent: plastic strain, % | Y0, H | Constant: plastic strain, % | Y0, H |\n\
         |---|---|---|---|---|"
    );
    for microstrain in [0.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 400.0] {
        let mut row = format!("| {microstrain}");
        for noise in [Noise::Independent, Noise::Constant] {
            let runs = (0..draws)
                .map(|draw| study.run(&add_noise(&data.strain, noise, microstrain * 1e-6, 1, draw)))
                .collect::<Result<Vec<_>, _>>()?;
            row += &format!(
                " | {:.4} | {}",
                plastic_percent(&runs),
                study.errors(&runs, 0)
            );
        }
        println!("{row} |");
    }
    Ok(())
}

fn mises((s11, s22, s12): (f64, f64, f64)) -> f64 {
    (s11 * s11 - s11 * s22 + s22 * s22 + 3.0 * s12 * s12).sqrt()
}

fn mechanism(
    dataset: &Dataset,
    data: &Measurements,
    draws: usize,
    amplitude: f64,
) -> Result<(), Box<dyn Error>> {
    let study = Study {
        dataset,
        data,
        force: Force::from_vec(data.force.values.clone()),
        fields: Vec::new(),
        unloading: Unloading::Elastic,
    };
    let model = FastVonMises::new(dataset.elasticity, dataset.truth)?;
    // Stress history, work of the uniform field, and mean plastic strain.
    let evaluate = |strain: &TimeSeries| -> Result<_, FastError> {
        let problem = study.problem(strain)?;
        let mut stress = StressHistory::for_strain(problem.strain());
        model.stress_into(problem.strain(), &mut stress)?;
        let work = model.internal_work(problem.strain(), problem.fields())?;
        let plastic = mean_plastic_strain(dataset.elasticity, dataset.truth, problem.strain())?;
        Ok((stress, work, plastic, problem.strain().len()))
    };
    let (exact, exact_work, exact_plastic, npoints) = evaluate(&data.strain)?;
    let ntime = exact_work.len();
    println!(
        "| Load step | Noise | Work error, % | Mises of noisy stress, % | Mises of averaged stress, % \
         | H times false plastic strain, % |\n|---|---|---|---|---|---|"
    );
    let steps = [2, 3, 4, 6, 10, 20, 35, 49];
    for (name, noise) in [
        ("independent", Noise::Independent),
        ("constant", Noise::Constant),
    ] {
        let mut work = vec![0.0; ntime];
        let mut plastic = vec![0.0; ntime];
        let mut noisy_mises = vec![0.0; ntime];
        let mut average = vec![(0.0, 0.0, 0.0); ntime * npoints];
        let share = 1.0 / draws as f64;
        for draw in 0..draws {
            let noisy = add_noise(&data.strain, noise, amplitude, 1, draw);
            let (stress, w, p, _) = evaluate(&noisy)?;
            for t in 0..ntime {
                work[t] += share * w[t];
                plastic[t] += share * p[t];
                for i in 0..npoints {
                    let s = stress.at(i, t);
                    noisy_mises[t] += share * mises(s) / npoints as f64;
                    let a = &mut average[t * npoints + i];
                    *a = (a.0 + share * s.0, a.1 + share * s.1, a.2 + share * s.2);
                }
            }
        }
        for t in steps {
            let mean =
                |of: &dyn Fn(usize) -> f64| (0..npoints).map(of).sum::<f64>() / npoints as f64;
            let base = mean(&|i| mises(exact.at(i, t)));
            let averaged = mean(&|i| mises(average[t * npoints + i]));
            let false_hardening = dataset.truth.h * (plastic[t] - exact_plastic[t]);
            println!(
                "| {t} | {name} | {:+.3} | {:+.3} | {:+.3} | {:+.3} |",
                100.0 * (work[t] / exact_work[t] - 1.0),
                100.0 * (noisy_mises[t] / base - 1.0),
                100.0 * (averaged / base - 1.0),
                100.0 * false_hardening / base,
            );
        }
    }
    Ok(())
}

/// Mean number of points per step whose sensitivity to Y0, total or incremental,
/// exceeds 10% of the largest of the map.
fn active_points(
    dataset: &Dataset,
    strain: &PackedStrain,
    kind: SensitivityKind,
    dx: f64,
) -> Result<f64, FastError> {
    let stress = |y0| -> Result<StressHistory, FastError> {
        let mut out = StressHistory::for_strain(strain);
        let params = LinearHardeningParams {
            y0,
            ..dataset.truth
        };
        FastVonMises::new(dataset.elasticity, params)?.stress_into(strain, &mut out)?;
        Ok(out)
    };
    let y0 = dataset.truth.y0;
    let (base, lower) = (stress(y0)?, stress(y0 * (1.0 - dx))?);
    let at = |i, t| {
        let ((a11, a22, a12), (b11, b22, b12)) = (base.at(i, t), lower.at(i, t));
        [a11 - b11, a22 - b22, a12 - b12]
    };
    let mut norms = Vec::with_capacity(strain.len() * strain.ntime());
    for i in 0..strain.len() {
        let mut previous = [0.0; 3];
        for t in 0..strain.ntime() {
            let now = at(i, t);
            let s: [f64; 3] = match kind {
                SensitivityKind::Total => now,
                SensitivityKind::Incremental => std::array::from_fn(|c| now[c] - previous[c]),
            };
            previous = now;
            norms.push((s[0] * s[0] - s[0] * s[1] + s[1] * s[1] + 3.0 * s[2] * s[2]).sqrt());
        }
    }
    let largest = norms.iter().copied().fold(0.0, f64::max);
    let active = norms.iter().filter(|&&v| v > 0.1 * largest).count();
    Ok(active as f64 / strain.ntime() as f64)
}

fn refined(
    dataset: &Dataset,
    data: &Measurements,
    draws: usize,
    amplitude: f64,
) -> Result<(), Box<dyn Error>> {
    let mut fields = vec![None];
    for kind in [TOTAL, INCREMENTAL] {
        fields.extend([0.01, 0.05, 0.15, 0.3, 0.5].map(|dx| Some((kind, dx))));
    }
    println!(
        "| Steps | Fields | dX | Active, Y0 | No noise: Y0, H | Independent: Y0, H | Interpolated: Y0, H | Constant: Y0, H |\n\
         |---|---|---|---|---|---|---|---|"
    );
    for parts in [1, 5, 10] {
        let strain = refine(&data.strain, parts);
        let ntime = strain.ntime();
        let study = Study {
            dataset,
            data,
            // Replaced by consistent external work.
            force: Force::new(ntime),
            fields: fields.clone(),
            unloading: Unloading::Elastic,
        };
        let exact = [study.run_consistent(&strain, &strain)?];
        let packed = PackedStrain::from_strain(&strain)?;
        let mut noisy = Vec::new();
        for noise in [Noise::Independent, Noise::Interpolated, Noise::Constant] {
            // For the original steps, interpolation changes nothing.
            if parts == 1 && noise == Noise::Interpolated {
                noisy.push(None);
                continue;
            }
            let runs = (0..draws)
                .map(|draw| {
                    let noisy = add_noise(&strain, noise, amplitude, parts, draw);
                    study.run_consistent(&strain, &noisy)
                })
                .collect::<Result<Vec<_>, _>>()?;
            noisy.push(Some(runs));
        }
        let cell = |runs: &Option<Vec<Found>>, of: &dyn Fn(&[Found]) -> String| {
            runs.as_deref()
                .map_or_else(|| "as independent".to_string(), of)
        };
        println!(
            "| {ntime} | plastic strain, % | | | {:.4} | {} |",
            plastic_percent(&exact),
            noisy
                .iter()
                .map(|r| cell(r, &|r| format!("{:.4}", plastic_percent(r))))
                .collect::<Vec<_>>()
                .join(" | ")
        );
        for (i, setting) in study.fields.iter().enumerate() {
            let name = match setting {
                None => "uniform | | ".to_string(),
                Some((kind, dx)) => format!(
                    "{} | {dx} | {:.0}",
                    format!("{kind:?}").to_lowercase(),
                    active_points(dataset, &packed, *kind, *dx)?
                ),
            };
            let errors: Vec<_> = noisy
                .iter()
                .map(|r| cell(r, &|r| study.errors(r, i)))
                .collect();
            println!(
                "| {ntime} | {name} | {} | {} |",
                study.errors(&exact, i),
                errors.join(" | ")
            );
        }
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let part = args.next().unwrap_or_else(|| "history".to_string());
    let draws: usize = args.next().map_or(Ok(20), |n| n.parse())?;
    let microstrain: f64 = args.next().map_or(Ok(200.0), |n| n.parse())?;
    let dataset = Dataset::find("exact_linear").ok_or("unknown dataset")?;
    let data = dataset.load()?;
    match part.as_str() {
        "history" => history(dataset, &data, draws, microstrain * 1e-6),
        "unloading" => unloading(dataset, &data, draws, microstrain * 1e-6),
        "amplitude" => amplitudes(dataset, &data, draws),
        "mechanism" => mechanism(dataset, &data, draws, microstrain * 1e-6),
        "refined" => refined(dataset, &data, draws, microstrain * 1e-6),
        _ => Err("PART is history, unloading, amplitude, mechanism or refined".into()),
    }
}
