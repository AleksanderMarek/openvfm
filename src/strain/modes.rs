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

use crate::fast::simd::{Backend, Simd, SimdTask, dispatch};
use crate::models::{Gradient2D, GradientSeries};
use crate::strain::displacement::DisplacementError;
use crate::strain::filter::{Aligned, combine};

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

/// Points handled together at all load steps, so that they stay in the first two
/// levels of cache.
const BLOCK: usize = 256;
/// Blocks whose products one thread sums.
const BLOCKS_PER_TASK: usize = 8;
/// Load steps whose products are formed at once.
const TILE: usize = 4;

/// One component of `F - I` at all steps.
struct Component<'a> {
    steps: Vec<&'a [f64]>,
    identity: f64,
}

fn components(deformation: &GradientSeries) -> Result<Vec<Component<'_>>, DisplacementError> {
    let component = |(i, identity): (usize, f64)| {
        let steps = deformation.time_steps.iter();
        let steps = steps.map(|f| f.components()[i].as_slice().ok_or(NOT_CONTIGUOUS));
        Ok(Component {
            steps: steps.collect::<Result<_, _>>()?,
            identity,
        })
    };
    IDENTITY.into_iter().enumerate().map(component).collect()
}

/// Products of every two steps, summed over a range of points, and the number of
/// finite values of each step.
struct Products {
    /// `[i][j]` for whole tiles on and below the diagonal, `i` up to `padded`.
    sums: Vec<f64>,
    padded: usize,
    counts: Vec<usize>,
}

struct AddProducts<'a> {
    component: &'a Component<'a>,
    from: usize,
    to: usize,
    products: &'a mut Products,
}

impl SimdTask for AddProducts<'_> {
    #[inline(always)]
    unsafe fn run<S: Simd>(self) {
        let Component { steps, identity } = self.component;
        let padded = self.products.padded;
        // `F - I`, zero outside the specimen and in the padding.
        let mut block = Aligned::zeros(padded * BLOCK);
        for start in (self.from..self.to).step_by(BLOCK) {
            let end = (start + BLOCK).min(self.to);
            for (t, values) in steps.iter().enumerate() {
                let row = &mut block[t * BLOCK..][..BLOCK];
                row[end - start..].fill(0.0);
                let mut count = 0_u64;
                for (out, v) in row.iter_mut().zip(&values[start..end]) {
                    let finite = v.is_finite();
                    *out = if finite { v - identity } else { 0.0 };
                    count += u64::from(finite);
                }
                self.products.counts[t] += count as usize;
            }
            for i in (0..padded).step_by(TILE) {
                for j in (0..=i).step_by(TILE) {
                    let mut sums = [[S::splat(0.0); TILE]; TILE];
                    for at in (0..BLOCK).step_by(S::LANES) {
                        // SAFETY: rows below `padded` hold `BLOCK` numbers, a multiple
                        // of `LANES`.
                        unsafe {
                            let mut b = [S::splat(0.0); TILE];
                            for (n, b) in b.iter_mut().enumerate() {
                                *b = S::load(block.as_ptr().add((j + n) * BLOCK + at));
                            }
                            for (m, sums) in sums.iter_mut().enumerate() {
                                let a = S::load(block.as_ptr().add((i + m) * BLOCK + at));
                                for (sum, b) in sums.iter_mut().zip(&b) {
                                    *sum = a.mul_add(*b, *sum);
                                }
                            }
                        }
                    }
                    for (m, sums) in sums.iter().enumerate() {
                        for (n, sum) in sums.iter().enumerate() {
                            self.products.sums[(i + m) * padded + j + n] += sum.sum();
                        }
                    }
                }
            }
        }
    }
}

/// Mean product of every two steps over the points and components which have a value.
fn gram(components: &[Component]) -> Result<DMatrix<f64>, DisplacementError> {
    let n = components[0].steps.len();
    let points = components[0].steps[0].len();
    let padded = n.next_multiple_of(TILE);
    let empty = || Products {
        sums: vec![0.0; padded * padded],
        padded,
        counts: vec![0; n],
    };
    let length = BLOCK * BLOCKS_PER_TASK;
    let tasks: Vec<_> = components
        .iter()
        .flat_map(|c| (0..points).step_by(length).map(move |from| (c, from)))
        .collect();
    // Summed in a fixed order, so that repeated runs agree to the last bit.
    let parts: Vec<Products> = tasks
        .into_par_iter()
        .map(|(component, from)| {
            let mut products = empty();
            let task = AddProducts {
                component,
                from,
                to: (from + length).min(points),
                products: &mut products,
            };
            dispatch(Backend::detect(), task);
            products
        })
        .collect();
    let total = parts.into_iter().fold(empty(), |mut total, part| {
        let sums = total.sums.iter_mut().zip(part.sums);
        sums.for_each(|(a, b)| *a += b);
        let counts = total.counts.iter_mut().zip(part.counts);
        counts.for_each(|(a, b)| *a += b);
        total
    });
    let count = total.counts[0];
    if count == 0 || total.counts.iter().any(|&c| c != count) {
        return Err(DisplacementError::Shape(
            "every load step needs the same, non-zero number of points",
        ));
    }
    Ok(DMatrix::from_fn(n, n, |i, j| {
        total.sums[i.max(j) * padded + i.min(j)] / count as f64
    }))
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
    if ntime == 0 {
        return Err(DisplacementError::Shape("no load steps"));
    }
    let eigen = SymmetricEigen::new(gram(&components(deformation)?)?);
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
        project(deformation, &eigen.eigenvectors, &order[..kept])?;
    }
    Ok(ModesFound {
        singular_values: energy.iter().map(|e| (e / ntime as f64).sqrt()).collect(),
        kept,
        noise,
    })
}

/// Blocks of one component at every step.
struct Tile<'a> {
    steps: Vec<&'a mut [f64]>,
    /// Of the component: what the span of the modes of `F - I` leaves of the identity
    /// at each step.
    offsets: &'a [f64],
}

/// Replace each step of a tile by its part in the span of the modes.
struct Project<'a> {
    tile: Tile<'a>,
    /// Weights of each step in the modes, four modes at a time.
    vectors: &'a [Vec<[f64; TILE]>],
}

impl SimdTask for Project<'_> {
    #[inline(always)]
    unsafe fn run<S: Simd>(self) {
        let Tile { mut steps, offsets } = self.tile;
        let length = steps[0].len();
        let ntime = steps.len();
        let mut modes = Aligned::zeros(self.vectors.len() * TILE * BLOCK);
        for start in (0..length).step_by(BLOCK) {
            let n = BLOCK.min(length - start);
            // NaN outside the specimen goes through both products.
            let mut inputs: Vec<&[f64]> = Vec::with_capacity(ntime);
            for step in &steps {
                inputs.push(&step[start..start + n]);
            }
            for (modes, weights) in modes
                .as_chunks_mut::<{ TILE * BLOCK }>()
                .0
                .iter_mut()
                .zip(self.vectors)
            {
                let (a, rest) = modes.split_at_mut(BLOCK);
                let (b, rest) = rest.split_at_mut(BLOCK);
                let (c, d) = rest.split_at_mut(BLOCK);
                combine::<S, TILE>(&inputs, weights, &mut [a, b, c, d], n);
            }
            drop(inputs);

            let mut inputs: Vec<&[f64]> = Vec::with_capacity(modes.len() / BLOCK);
            for mode in modes.as_chunks::<BLOCK>().0 {
                inputs.push(mode);
            }
            let mut weights = Vec::with_capacity(inputs.len());
            for (t, step) in steps.iter_mut().enumerate() {
                weights.clear();
                for four in self.vectors {
                    for w in four[t] {
                        weights.push([w]);
                    }
                }
                let out = &mut step[start..start + n];
                combine::<S, 1>(&inputs, &weights, &mut [&mut *out], n);
                for out in out {
                    *out += offsets[t];
                }
            }
        }
    }
}

/// Replace each step by its part in the span of the `kept` vectors.
fn project(
    deformation: &mut GradientSeries,
    vectors: &DMatrix<f64>,
    kept: &[usize],
) -> Result<(), DisplacementError> {
    let ntime = deformation.ntime();
    // Padded with zeros to whole groups of modes.
    let weight = |t: usize, k: Option<&usize>| k.map_or(0.0, |&k| vectors[(t, k)]);
    let grouped: Vec<Vec<[f64; TILE]>> = kept
        .chunks(TILE)
        .map(|modes| {
            let weights = |t| std::array::from_fn(|n| weight(t, modes.get(n)));
            (0..ntime).map(weights).collect()
        })
        .collect();
    let sums: Vec<f64> = kept.iter().map(|&k| vectors.column(k).sum()).collect();
    let offsets = IDENTITY.map(|identity| -> Vec<f64> {
        let spanned = |t| {
            let terms = kept.iter().zip(&sums);
            terms.map(|(&k, sum)| vectors[(t, k)] * sum).sum::<f64>()
        };
        (0..ntime).map(|t| identity * (1.0 - spanned(t))).collect()
    });

    let length = BLOCK * BLOCKS_PER_TASK;
    let points = deformation.time_steps[0].c11.len();
    let tasks = points.div_ceil(length);
    let mut tiles: Vec<Tile> = (0..IDENTITY.len() * tasks)
        .map(|at| Tile {
            steps: Vec::with_capacity(ntime),
            offsets: &offsets[at / tasks],
        })
        .collect();
    for Gradient2D { c11, c12, c21, c22 } in &mut deformation.time_steps {
        for (i, component) in [c11, c12, c21, c22].into_iter().enumerate() {
            let values = component.as_slice_mut().ok_or(NOT_CONTIGUOUS)?;
            for (at, values) in values.chunks_mut(length).enumerate() {
                tiles[i * tasks + at].steps.push(values);
            }
        }
    }
    tiles.into_par_iter().for_each(|tile| {
        let task = Project {
            tile,
            vectors: &grouped,
        };
        dispatch(Backend::detect(), task);
    });
    Ok(())
}
