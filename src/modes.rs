//! Noise reduction in time, by the modes of a deformation history.
//!
//! The gradients of all points and load steps form a matrix `[steps x values]`. Its
//! singular vectors are histories common to the whole specimen, and a few of them
//! describe a test, however sharply single points yield. Noise which is independent
//! between images spreads evenly over all of them. Keeping the few and dropping the
//! rest removes most of that noise without averaging over neighbouring steps, which
//! would blur the onset of yielding.
//!
//! Noise of the reference image is the same at every step. It looks like
//! deformation here and stays.

use nalgebra::{DMatrix, SymmetricEigen};
use rayon::prelude::*;

use crate::displacement::DisplacementError;
use crate::models::GradientSeries;

/// How many modes to keep.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Modes {
    /// Leave the history as it is.
    All,
    /// Those which stand out from noise: singular values above sqrt(2) times the
    /// median one, the best threshold for far more points than steps (Gavish and
    /// Donoho, 2014). Needs at least [`MIN_STEPS`] load steps, so that most modes are
    /// noise.
    #[default]
    Automatic,
    Count(usize),
}

pub const MIN_STEPS: usize = 20;

#[derive(Clone, Debug)]
pub struct ModesFound {
    /// Largest first, as the root mean square over points and components of the
    /// part of `F - I` at one step which the mode makes up.
    pub singular_values: Vec<f64>,
    pub kept: usize,
    /// Root mean square of the noise in the components of `F` before reduction, as far
    /// as it changes between steps: from the modes which [`Modes::Automatic`] drops.
    /// `None` with fewer than [`MIN_STEPS`] steps.
    pub noise: Option<f64>,
}

const NOT_CONTIGUOUS: DisplacementError =
    DisplacementError::Shape("components must be stored row by row");
const IDENTITY: [f64; 4] = [1.0, 0.0, 0.0, 1.0];

/// `F - I` at the points which have it, all components in one row per step.
fn displacement_gradients(deformation: &GradientSeries) -> Vec<Vec<f64>> {
    let steps = deformation.time_steps.par_iter();
    steps
        .map(|f| {
            let components = f.components().into_iter().zip(IDENTITY);
            components
                .flat_map(|(c, identity)| c.iter().map(move |v| v - identity))
                .filter(|v| v.is_finite())
                .collect()
        })
        .collect()
}

/// Products of every two rows, over the length of the rows.
fn gram(rows: &[Vec<f64>]) -> DMatrix<f64> {
    let (n, length) = (rows.len(), rows[0].len());
    let sum = (0..length.div_ceil(BLOCK))
        .into_par_iter()
        .fold(
            || vec![0.0; n * n],
            |mut sum, block| {
                let range = block * BLOCK..((block + 1) * BLOCK).min(length);
                for i in 0..n {
                    let a = &rows[i][range.clone()];
                    for j in 0..=i {
                        let b = &rows[j][range.clone()];
                        // Eight sums side by side, which the compiler can vectorise.
                        let mut lanes = [0.0; 8];
                        let (a8, b8) = (a.chunks_exact(8), b.chunks_exact(8));
                        let rest = a8.remainder().iter().zip(b8.remainder());
                        sum[i * n + j] += rest.map(|(a, b)| a * b).sum::<f64>();
                        for (a, b) in a8.zip(b8) {
                            for k in 0..8 {
                                lanes[k] += a[k] * b[k];
                            }
                        }
                        sum[i * n + j] += lanes.iter().sum::<f64>();
                    }
                }
                sum
            },
        )
        .reduce(
            || vec![0.0; n * n],
            |mut a, b| {
                a.iter_mut().zip(b).for_each(|(a, b)| *a += b);
                a
            },
        );
    DMatrix::from_fn(n, n, |i, j| sum[i.max(j) * n + i.min(j)] / length as f64)
}

/// Reduce `deformation` to its strongest modes in place.
pub fn keep_modes(
    deformation: &mut GradientSeries,
    modes: Modes,
) -> Result<ModesFound, DisplacementError> {
    let ntime = deformation.ntime();
    match modes {
        Modes::Automatic if ntime < MIN_STEPS => {
            return Err(DisplacementError::Options(
                "choosing modes automatically needs at least 20 load steps",
            ));
        }
        Modes::Count(count) if count == 0 || count > ntime => {
            return Err(DisplacementError::Options(
                "the number of modes must be from 1 to the number of load steps",
            ));
        }
        _ => {}
    }
    let rows = displacement_gradients(deformation);
    let length = rows.first().map_or(0, Vec::len);
    if length == 0 || rows.iter().any(|row| row.len() != length) {
        return Err(DisplacementError::Shape(
            "every load step needs the same, non-zero number of points",
        ));
    }
    let eigen = SymmetricEigen::new(gram(&rows));
    let mut order: Vec<usize> = (0..ntime).collect();
    order.sort_by(|&a, &b| eigen.eigenvalues[b].total_cmp(&eigen.eigenvalues[a]));
    // Rounding can make the smallest eigenvalues negative.
    let energy: Vec<f64> = order
        .iter()
        .map(|&k| eigen.eigenvalues[k].max(0.0))
        .collect();

    let median = 0.5 * (energy[(ntime - 1) / 2].sqrt() + energy[ntime / 2].sqrt());
    let above = |e: &&f64| e.sqrt() > std::f64::consts::SQRT_2 * median;
    let distinct = energy.iter().filter(above).count();
    let noise = (ntime >= MIN_STEPS).then(|| {
        let dropped = &energy[distinct..];
        (dropped.iter().sum::<f64>() / dropped.len() as f64).sqrt()
    });
    let kept = match modes {
        Modes::All => ntime,
        Modes::Automatic => distinct.max(1),
        Modes::Count(count) => count,
    };
    if kept < ntime {
        project(deformation, &eigen, &order[..kept])?;
    }
    Ok(ModesFound {
        singular_values: energy.iter().map(|e| (e / ntime as f64).sqrt()).collect(),
        kept,
        noise,
    })
}

/// Values handled together, so that they stay in the fastest cache.
const BLOCK: usize = 512;

/// `out = offset + sum of weight * values`.
fn combine(out: &mut [f64], offset: f64, terms: &[(f64, &[f64])]) {
    for (block, out) in out.chunks_mut(BLOCK).enumerate() {
        out.fill(offset);
        for (weight, values) in terms {
            for (out, v) in out.iter_mut().zip(&values[block * BLOCK..]) {
                *out += weight * v;
            }
        }
    }
}

/// Replace each step by its part in the span of the `kept` eigenvectors.
fn project(
    deformation: &mut GradientSeries,
    eigen: &SymmetricEigen<f64, nalgebra::Dyn>,
    kept: &[usize],
) -> Result<(), DisplacementError> {
    let vectors = &eigen.eigenvectors;
    for (i, identity) in IDENTITY.into_iter().enumerate() {
        let steps = deformation
            .time_steps
            .iter()
            .map(|f| f.components()[i].as_slice().ok_or(NOT_CONTIGUOUS))
            .collect::<Result<Vec<_>, _>>()?;
        let modes: Vec<Vec<f64>> = kept
            .par_iter()
            .map(|&k| {
                let weights = vectors.column(k);
                let terms: Vec<_> = weights.iter().copied().zip(steps.iter().copied()).collect();
                let mut mode = vec![0.0; steps[0].len()];
                combine(&mut mode, -identity * weights.sum(), &terms);
                mode
            })
            .collect();
        deformation
            .time_steps
            .par_iter_mut()
            .enumerate()
            .try_for_each(|(t, f)| {
                let component = [&mut f.c11, &mut f.c12, &mut f.c21, &mut f.c22]
                    .into_iter()
                    .nth(i)
                    .and_then(|c| c.as_slice_mut())
                    .ok_or(NOT_CONTIGUOUS)?;
                let modes = kept.iter().zip(&modes);
                let terms: Vec<_> = modes.map(|(&k, m)| (vectors[(t, k)], &m[..])).collect();
                combine(component, identity, &terms);
                Ok(())
            })?;
    }
    Ok(())
}
