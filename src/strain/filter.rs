//! Filters over the DIC grid, organised for speed: the work behind
//! [`crate::strain::displacement`] and [`crate::strain::local_fit`].
//!
//! Gaussian weights are separable, so each filter is a pass over neighbouring rows
//! and one over neighbouring columns. Points outside the specimen have weight zero
//! and need no other treatment. Everything which depends on the coordinates only is
//! computed once; then each load step is filtered on its own, in buffers which stay
//! in the second-level cache.

use std::ops::{Deref, DerefMut, Range};

use ndarray::Array2;
use rayon::prelude::*;

use crate::fast::simd::{Backend, Simd, SimdTask, dispatch};

/// Vectors handled together, enough to hide the latency of an addition.
const UNROLL: usize = 4;
/// Rows of a [`Grid`] are padded to a multiple of this, for any vector type.
const PADDING: usize = 8 * UNROLL;

/// Numbers which start at a cache line, so that vectors do not straddle two.
#[derive(Clone)]
pub(crate) struct Aligned {
    lines: Vec<Line>,
    len: usize,
}

#[derive(Clone, Copy)]
#[repr(align(64))]
struct Line(#[expect(dead_code, reason = "read through a pointer")] [f64; 8]);

impl Aligned {
    pub fn zeros(len: usize) -> Self {
        Self {
            lines: vec![Line([0.0; 8]); len.div_ceil(8)],
            len,
        }
    }
}

impl Deref for Aligned {
    type Target = [f64];
    fn deref(&self) -> &[f64] {
        // SAFETY: lines are arrays of numbers without padding, at least `len` of them.
        unsafe { std::slice::from_raw_parts(self.lines.as_ptr().cast(), self.len) }
    }
}

impl DerefMut for Aligned {
    fn deref_mut(&mut self) -> &mut [f64] {
        // SAFETY: as above.
        unsafe { std::slice::from_raw_parts_mut(self.lines.as_mut_ptr().cast(), self.len) }
    }
}

/// A field as rows of `stride` numbers, of which the first `cols` have a meaning.
#[derive(Clone)]
pub(crate) struct Grid {
    pub cols: usize,
    pub stride: usize,
    pub values: Aligned,
}

impl Grid {
    pub fn zeros((rows, cols): (usize, usize)) -> Self {
        let stride = cols.next_multiple_of(PADDING);
        Self {
            cols,
            stride,
            values: Aligned::zeros(rows * stride),
        }
    }

    pub fn from_array(array: &Array2<f64>) -> Self {
        let mut grid = Self::zeros(array.dim());
        for (row, out) in array.rows().into_iter().zip(grid.rows_mut()) {
            row.iter().zip(out).for_each(|(v, out)| *out = *v);
        }
        grid
    }

    pub fn row(&self, row: usize) -> &[f64] {
        &self.values[row * self.stride..][..self.stride]
    }

    pub fn row_mut(&mut self, row: usize) -> &mut [f64] {
        &mut self.values[row * self.stride..][..self.stride]
    }

    pub fn rows_mut(&mut self) -> std::slice::ChunksExactMut<'_, f64> {
        self.values.chunks_exact_mut(self.stride)
    }

    /// The row `offset` rows from `row`, or `zeros` outside the grid.
    fn row_or<'a>(&'a self, row: usize, offset: isize, zeros: &'a [f64]) -> &'a [f64] {
        let rows = self.values.len() / self.stride;
        match row.checked_add_signed(offset) {
            Some(row) if row < rows => self.row(row),
            _ => &zeros[..self.stride],
        }
    }

    /// `self = field * weight` where the weight is positive, 0 elsewhere. Whether all
    /// values used are finite.
    pub fn fill_weighted(&mut self, field: &Array2<f64>, weight: &Grid) -> bool {
        struct Fill<'a> {
            field: &'a [f64],
            weight: &'a Grid,
            out: &'a mut Grid,
            finite: &'a mut bool,
        }
        impl SimdTask for Fill<'_> {
            #[inline(always)]
            unsafe fn run<S: Simd>(self) {
                let rows = self.field.chunks_exact(self.out.cols);
                let weights = self.weight.values.chunks_exact(self.weight.stride);
                for ((field, weight), out) in rows.zip(weights).zip(self.out.rows_mut()) {
                    let mut wrong = 0_u64;
                    for ((v, w), out) in field.iter().zip(weight).zip(out) {
                        let value = if *w > 0.0 { v * w } else { 0.0 };
                        wrong += u64::from(!value.is_finite());
                        *out = value;
                    }
                    *self.finite &= wrong == 0;
                }
            }
        }
        let field = field.as_standard_layout();
        let mut finite = true;
        let task = Fill {
            field: field.as_slice().unwrap_or(&[]),
            weight,
            out: self,
            finite: &mut finite,
        };
        dispatch(Backend::detect(), task);
        finite
    }
}

/// `outputs[m] = sum over k of weights[k][m] * inputs[k]`, for the first `len` numbers.
#[inline(always)]
pub(crate) fn combine<S: Simd, const M: usize>(
    inputs: &[&[f64]],
    weights: &[[f64; M]],
    outputs: &mut [&mut [f64]; M],
    len: usize,
) {
    assert!(inputs.len() == weights.len());
    assert!(inputs.iter().all(|input| input.len() >= len));
    assert!(outputs.iter().all(|output| output.len() >= len));
    let mut at = 0;
    // SAFETY (both loops): every slice holds `len` numbers.
    while at + UNROLL * S::LANES <= len {
        let mut sums = [[S::splat(0.0); UNROLL]; M];
        for (input, weights) in inputs.iter().zip(weights) {
            for u in 0..UNROLL {
                let v = unsafe { S::load(input.as_ptr().add(at + u * S::LANES)) };
                for (sums, w) in sums.iter_mut().zip(weights) {
                    sums[u] = v.mul_add(S::splat(*w), sums[u]);
                }
            }
        }
        for (sums, output) in sums.iter().zip(&mut *outputs) {
            for (u, sum) in sums.iter().enumerate() {
                unsafe { sum.store(output.as_mut_ptr().add(at + u * S::LANES)) };
            }
        }
        at += UNROLL * S::LANES;
    }
    while at + S::LANES <= len {
        for m in 0..M {
            let mut sum = S::splat(0.0);
            for (input, weights) in inputs.iter().zip(weights) {
                let v = unsafe { S::load(input.as_ptr().add(at)) };
                sum = v.mul_add(S::splat(weights[m]), sum);
            }
            unsafe { sum.store(outputs[m].as_mut_ptr().add(at)) };
        }
        at += S::LANES;
    }
    for at in at..len {
        for m in 0..M {
            let terms = inputs.iter().zip(weights);
            outputs[m][at] = terms.map(|(input, w)| w[m] * input[at]).sum();
        }
    }
}

/// Weights along both axes, the same at every point.
pub(crate) struct Window {
    /// Of the points with a weight, from the point the result belongs to.
    offsets: Vec<isize>,
    weights: Vec<[f64; 1]>,
}

impl Window {
    /// `weights[k]` belongs to the point at `weights.len() / 2 - k`.
    pub fn new(weights: &[f64], (rows, cols): (usize, usize)) -> Self {
        let half = (weights.len() / 2) as isize;
        let reachable = rows.max(cols) as isize;
        let (offsets, weights) = weights
            .iter()
            .enumerate()
            .map(|(k, w)| (half - k as isize, [*w]))
            .filter(|(offset, _)| offset.abs() < reachable)
            .unzip();
        Self { offsets, weights }
    }

    fn reach(&self) -> usize {
        let reach = self.offsets.iter().map(|k| k.unsigned_abs());
        reach.max().unwrap_or(0)
    }

    /// Convolve the given rows of `input`, then multiply by `scale`.
    pub fn apply(&self, input: &Grid, scale: Option<&Grid>, rows: Range<usize>, output: &mut Grid) {
        self.apply_with(Backend::detect(), input, scale, rows, output);
    }

    fn apply_with(
        &self,
        backend: Backend,
        input: &Grid,
        scale: Option<&Grid>,
        rows: Range<usize>,
        output: &mut Grid,
    ) {
        struct Apply<'a> {
            window: &'a Window,
            input: &'a Grid,
            scale: Option<&'a Grid>,
            rows: Range<usize>,
            output: &'a mut Grid,
        }
        impl SimdTask for Apply<'_> {
            #[inline(always)]
            unsafe fn run<S: Simd>(self) {
                let (window, stride) = (self.window, self.input.stride);
                let reach = window.reach();
                let zeros = vec![0.0; stride];
                // The pass over rows, with zeros on both sides.
                let mut across = Aligned::zeros(stride + 2 * reach);
                let mut inputs = Vec::with_capacity(window.offsets.len());
                for row in self.rows {
                    inputs.clear();
                    for &offset in &window.offsets {
                        inputs.push(self.input.row_or(row, offset, &zeros));
                    }
                    let mut out = [&mut across[reach..reach + stride]];
                    combine::<S, 1>(&inputs, &window.weights, &mut out, stride);

                    let mut shifted = Vec::with_capacity(window.offsets.len());
                    for &offset in &window.offsets {
                        shifted.push(&across[reach.wrapping_add_signed(offset)..][..stride]);
                    }
                    let out = self.output.row_mut(row);
                    combine::<S, 1>(&shifted, &window.weights, &mut [&mut *out], stride);
                    if let Some(scale) = self.scale {
                        for (out, scale) in out.iter_mut().zip(scale.row(row)) {
                            *out *= scale;
                        }
                    }
                }
            }
        }
        let task = Apply {
            window: self,
            input,
            scale,
            rows,
            output,
        };
        dispatch(backend, task);
    }
}

/// `out[i] = identity + (values[i + 1] - values[i - 1]) * scale[i]` for the points of
/// a row which have both neighbours in it.
pub(crate) fn differences_in_row(values: &[f64], scale: &[f64], identity: f64, out: &mut [f64]) {
    let n = out.len();
    if n > 2 {
        let (low, high) = (&values[..n - 2], &values[2..n]);
        differences(low, high, &scale[1..n - 1], identity, &mut out[1..n - 1]);
    }
}

/// `out = identity + (high - low) * scale`
pub(crate) fn differences(
    low: &[f64],
    high: &[f64],
    scale: &[f64],
    identity: f64,
    out: &mut [f64],
) {
    struct Differences<'a>(&'a [f64], &'a [f64], &'a [f64], f64, &'a mut [f64]);
    impl SimdTask for Differences<'_> {
        #[inline(always)]
        unsafe fn run<S: Simd>(self) {
            let Self(low, high, scale, identity, out) = self;
            for (((low, high), scale), out) in low.iter().zip(high).zip(scale).zip(out) {
                *out = identity + (high - low) * scale;
            }
        }
    }
    let task = Differences(low, high, scale, identity, out);
    dispatch(Backend::detect(), task);
}

/// Weights `g` along one axis and their moments `g d` and `g d^2`, where `d` is the
/// distance from each point over the width. They differ from point to point if the
/// spacing does.
struct Moments {
    /// Of the points in the window.
    offsets: Vec<isize>,
    /// `[tap][moment][point]`, zero for points outside the grid.
    weights: Vec<[Aligned; 3]>,
}

impl Moments {
    /// `positions` along the axis, NaN where there are no points. `width` in their unit.
    fn new(positions: &[f64], width: f64, reach: usize) -> Self {
        let n = positions.len();
        let reach = reach.min(n - 1) as isize;
        let padded = n.next_multiple_of(PADDING);
        let offsets: Vec<isize> = (-reach..=reach).collect();
        let weights = offsets
            .iter()
            .map(|&offset| {
                let mut moments = [0; 3].map(|_| Aligned::zeros(padded));
                for (i, from) in positions.iter().enumerate() {
                    let to = i.checked_add_signed(offset).and_then(|i| positions.get(i));
                    let d = to.map_or(f64::NAN, |to| (to - from) / width);
                    if d.is_finite() {
                        let g = (-0.5 * d * d).exp();
                        moments[0][i] = g;
                        moments[1][i] = g * d;
                        moments[2][i] = g * d * d;
                    }
                }
                moments
            })
            .collect();
        Self { offsets, weights }
    }

    fn reach(&self) -> usize {
        self.offsets.len() / 2
    }
}

/// The derivatives of planes fitted around every point of a grid whose columns and
/// rows are lines of constant X and Y.
///
/// With `S_ab` the sum of `w u dx^a dy^b` over the window, the slope of the plane is
/// a combination of `S_00`, `S_10` and `S_01`, whose coefficients depend on the
/// weights only: they come from the normal equations, whose terms are the same sums
/// without `u`.
pub(crate) struct PlaneFit {
    x: Moments,
    y: Moments,
    /// Factor on the weight of each point.
    trust: Grid,
    /// `[row][coefficient][column]`: those of `S_00`, `S_10` and `S_01` for `d/dX`,
    /// then for `d/dY`. NaN where there is no derivative.
    coefficients: Aligned,
}

const COEFFICIENTS: usize = 6;

impl PlaneFit {
    /// `widths` are the standard deviations of the weights along X and Y, `reach` the
    /// points on each side. `independent` is the part of a term which must differ from
    /// the terms before it for the points to determine it.
    pub fn new(
        [x, y]: [&[f64]; 2],
        widths: [f64; 2],
        reach: usize,
        trust: &Array2<f64>,
        independent: f64,
    ) -> Self {
        let trust = Grid::from_array(trust);
        let mut fit = Self {
            x: Moments::new(x, widths[0], reach),
            y: Moments::new(y, widths[1], reach),
            coefficients: Aligned::zeros(COEFFICIENTS * trust.values.len()),
            trust,
        };
        let mut coefficients = std::mem::replace(&mut fit.coefficients, Aligned::zeros(0));
        coefficients
            .par_chunks_exact_mut(COEFFICIENTS * fit.trust.stride)
            .enumerate()
            .for_each(|(row, out)| {
                let solve = SolveRow {
                    fit: &fit,
                    row,
                    widths,
                    independent,
                    out,
                };
                dispatch(Backend::detect(), solve);
            });
        fit.coefficients = coefficients;
        fit
    }

    pub fn trust(&self) -> &Grid {
        &self.trust
    }

    fn row(&self, row: usize) -> &[f64] {
        let length = COEFFICIENTS * self.trust.stride;
        &self.coefficients[row * length..][..length]
    }

    /// Whether the points around this one determine its derivatives.
    pub fn is_determined(&self, (row, col): (usize, usize)) -> bool {
        !self.row(row)[col].is_nan()
    }

    /// Sums over neighbouring rows of `field`, weighted by the first `M` moments along
    /// Y, into the middle of `sums`, which have `reach` more numbers on each side.
    #[inline(always)]
    fn over_rows<S: Simd, const M: usize>(
        &self,
        field: &Grid,
        row: usize,
        zeros: &[f64],
        sums: &mut [Aligned; M],
    ) {
        let taps = self.y.offsets.len();
        let mut inputs = Vec::with_capacity(taps);
        let mut weights = Vec::with_capacity(taps);
        for (&offset, moments) in self.y.offsets.iter().zip(&self.y.weights) {
            inputs.push(field.row_or(row, offset, zeros));
            let mut weight = [0.0; M];
            for m in 0..M {
                weight[m] = moments[m][row];
            }
            weights.push(weight);
        }
        let reach = self.x.reach();
        let mut out = sums
            .each_mut()
            .map(|sum| &mut sum[reach..reach + field.stride]);
        combine::<S, M>(&inputs, &weights, &mut out, field.stride);
    }

    /// Derivatives of `fields` in one row: `identity[i][j] + d fields[i] / dX_j` into
    /// `out[i][j]`. The fields must be multiplied by [`Self::trust`].
    pub fn derivatives(
        &self,
        fields: &[Grid; 2],
        rows: Range<usize>,
        store: impl FnMut(&[[Aligned; 2]; 2]),
    ) {
        self.derivatives_with(Backend::detect(), fields, rows, store);
    }

    fn derivatives_with(
        &self,
        backend: Backend,
        fields: &[Grid; 2],
        rows: Range<usize>,
        store: impl FnMut(&[[Aligned; 2]; 2]),
    ) {
        dispatch(
            backend,
            Derivatives {
                fit: self,
                fields,
                rows,
                store,
            },
        );
    }
}

/// Finds the coefficients of one row.
struct SolveRow<'a> {
    fit: &'a PlaneFit,
    row: usize,
    widths: [f64; 2],
    independent: f64,
    out: &'a mut [f64],
}

impl SimdTask for SolveRow<'_> {
    #[inline(always)]
    unsafe fn run<S: Simd>(self) {
        let (fit, stride) = (self.fit, self.fit.trust.stride);
        let reach = fit.x.reach();
        let zeros = vec![0.0; stride];
        let mut rows = [0; 3].map(|_| Aligned::zeros(stride + 2 * reach));
        fit.over_rows::<S, 3>(&fit.trust, self.row, &zeros, &mut rows);
        // Moments of the weights, by powers of dx and dy.
        let mut sums = [0; 6].map(|_| Aligned::zeros(stride));
        let [m00, m10, m20, m01, m11, m02] = &mut sums;
        for (tap, [g, gd, gdd]) in fit.x.weights.iter().enumerate() {
            let [r0, r1, r2] = &rows;
            let (r0, r1, r2) = (&r0[tap..], &r1[tap..], &r2[tap..]);
            for (sum, weights, row) in [
                (&mut *m00, g, r0),
                (&mut *m10, gd, r0),
                (&mut *m20, gdd, r0),
                (&mut *m01, g, r1),
                (&mut *m11, gd, r1),
                (&mut *m02, g, r2),
            ] {
                for ((sum, w), v) in sum.iter_mut().zip(weights.iter()).zip(row) {
                    *sum += w * v;
                }
            }
        }

        let least = self.independent * self.independent;
        for col in 0..stride {
            let mut coefficients = [f64::NAN; COEFFICIENTS];
            let weight = m00[col];
            let (mean_x, mean_y) = (m10[col] / weight, m01[col] / weight);
            let cxx = m20[col] - m10[col] * mean_x;
            let cxy = m11[col] - m10[col] * mean_y;
            let cyy = m02[col] - m01[col] * mean_y;
            let measured = fit.trust.row(self.row)[col] > 0.0;
            if measured && cxx > least * m20[col] && cyy - cxy * cxy / cxx > least * m02[col] {
                let determinant = cxx * cyy - cxy * cxy;
                let [wx, wy] = self.widths;
                for (at, along_x, along_y) in [
                    (0, cyy / determinant / wx, -cxy / determinant / wx),
                    (3, -cxy / determinant / wy, cxx / determinant / wy),
                ] {
                    coefficients[at] = -(mean_x * along_x + mean_y * along_y);
                    coefficients[at + 1] = along_x;
                    coefficients[at + 2] = along_y;
                }
            }
            for (i, c) in coefficients.into_iter().enumerate() {
                self.out[i * stride + col] = c;
            }
        }
    }
}

struct Derivatives<'a, F> {
    fit: &'a PlaneFit,
    fields: &'a [Grid; 2],
    rows: Range<usize>,
    store: F,
}

impl<F: FnMut(&[[Aligned; 2]; 2])> SimdTask for Derivatives<'_, F> {
    #[inline(always)]
    unsafe fn run<S: Simd>(mut self) {
        let (fit, stride) = (self.fit, self.fit.trust.stride);
        let zeros = vec![0.0; stride];
        let sums = || [0; 2].map(|_| Aligned::zeros(stride + 2 * fit.x.reach()));
        let mut sums = [sums(), sums()];
        let mut out = [0; 2].map(|_| [0; 2].map(|_| Aligned::zeros(stride)));
        for row in self.rows {
            for (field, sums) in self.fields.iter().zip(&mut sums) {
                fit.over_rows::<S, 2>(field, row, &zeros, sums);
            }
            fit.over_columns::<S>(row, &sums, &mut out);
            (self.store)(&out);
        }
    }
}

impl PlaneFit {
    /// The pass over neighbouring columns for both components of the displacement, and
    /// the slopes.
    #[inline(always)]
    fn over_columns<S: Simd>(
        &self,
        row: usize,
        sums: &[[Aligned; 2]; 2],
        out: &mut [[Aligned; 2]; 2],
    ) {
        /// Fewer than elsewhere, as there are six sums.
        const UNROLL: usize = 2;
        let stride = self.trust.stride;
        let coefficients = self.row(row);
        let taps = &self.x.weights;
        let summed = stride + 2 * self.x.reach();
        assert!(stride.is_multiple_of(UNROLL * S::LANES));
        assert!(sums.iter().flatten().all(|s| s.len() == summed));
        assert!(taps.len() == 2 * self.x.reach() + 1);
        assert!(taps.iter().flatten().all(|w| w.len() == stride));
        assert!(out.iter().flatten().all(|out| out.len() == stride));
        for at in (0..stride).step_by(UNROLL * S::LANES) {
            let mut s = [[[S::splat(0.0); 3]; UNROLL]; 2];
            // SAFETY: a vector starts at most at `stride - LANES` in the weights, the
            // coefficients and the output, and up to `2 reach` later in the sums.
            unsafe {
                for (tap, [g, gd, _]) in taps.iter().enumerate() {
                    for u in 0..UNROLL {
                        let at = at + u * S::LANES;
                        let g = S::load(g.as_ptr().add(at));
                        let gd = S::load(gd.as_ptr().add(at));
                        for i in 0..2 {
                            let even = S::load(sums[i][0].as_ptr().add(at + tap));
                            let odd = S::load(sums[i][1].as_ptr().add(at + tap));
                            let s = &mut s[i][u];
                            s[0] = g.mul_add(even, s[0]);
                            s[1] = gd.mul_add(even, s[1]);
                            s[2] = g.mul_add(odd, s[2]);
                        }
                    }
                }
                for u in 0..UNROLL {
                    let at = at + u * S::LANES;
                    for j in 0..2 {
                        let c = coefficients.as_ptr().add(3 * j * stride + at);
                        let c0 = S::load(c);
                        let c1 = S::load(c.add(stride));
                        let c2 = S::load(c.add(2 * stride));
                        for (i, out) in out.iter_mut().enumerate() {
                            let s = &s[i][u];
                            let slope = c2.mul_add(s[2], c1.mul_add(s[1], c0 * s[0]));
                            let identity = S::splat(if i == j { 1.0 } else { 0.0 });
                            (identity + slope).store(out[j].as_mut_ptr().add(at));
                        }
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const BACKENDS: [Backend; 3] = [Backend::Avx512, Backend::Avx2, Backend::Portable];

    fn backends() -> impl Iterator<Item = Backend> {
        BACKENDS.into_iter().filter(|b| b.is_available())
    }

    fn field((rows, cols): (usize, usize)) -> Array2<f64> {
        Array2::from_shape_fn((rows, cols), |(r, c)| ((r * 37 + c * c) as f64).sin())
    }

    #[test]
    fn a_window_is_placed_as_matlab_same() {
        // conv([0 0 1 0 0], [a b], 'same') is [0 a b 0 0] shifted: MATLAB keeps
        // the full convolution from index len / 2.
        let mut impulse = Grid::zeros((5, 5));
        impulse.row_mut(2)[2] = 1.0;
        for (weights, expected) in [
            (vec![2.0, 3.0], [0.0, 2.0, 3.0, 0.0, 0.0]),
            (vec![2.0, 3.0, 4.0], [0.0, 2.0, 3.0, 4.0, 0.0]),
        ] {
            let mut out = Grid::zeros((5, 5));
            Window::new(&weights, (5, 5)).apply(&impulse, None, 0..5, &mut out);
            for (r, row) in expected.iter().enumerate() {
                for (c, col) in expected.iter().enumerate() {
                    assert_eq!(out.row(r)[c], row * col);
                }
            }
        }
    }

    #[test]
    fn a_window_sums_weighted_neighbours_with_any_vector_type() {
        let shape = (9, 45);
        let input = field(shape);
        // The last ones reach beyond the grid.
        for length in [1_usize, 2, 7, 12, 31, 200] {
            let weights: Vec<f64> = (0..length).map(|k| 1.0 / (k + 2) as f64).collect();
            let window = Window::new(&weights, shape);
            for backend in backends() {
                let mut out = Grid::zeros(shape);
                window.apply_with(backend, &Grid::from_array(&input), None, 1..8, &mut out);
                for (r, c) in (1..8).flat_map(|r| (0..shape.1).map(move |c| (r, c))) {
                    let mut expected = 0.0;
                    for (i, a) in weights.iter().enumerate() {
                        for (j, b) in weights.iter().enumerate() {
                            let row = (r + length / 2).checked_sub(i);
                            let col = (c + length / 2).checked_sub(j);
                            let value = row.zip(col).and_then(|at| input.get(at));
                            expected += a * b * value.unwrap_or(&0.0);
                        }
                    }
                    let found = out.row(r)[c];
                    assert!((found - expected).abs() < 1e-12, "{backend:?} {length}");
                }
                assert!(out.row(0).iter().chain(out.row(8)).all(|v| *v == 0.0));
            }
        }
    }

    #[test]
    fn planes_have_exact_slopes_with_any_vector_type() {
        let shape = (12, 45);
        let x: Vec<f64> = (0..45)
            .map(|i| 0.2 * (i as f64 + 0.3 * (i as f64).sin()))
            .collect();
        let y: Vec<f64> = (0..12).map(|i| 9.0 - 0.15 * i as f64).collect();
        let mut trust = Array2::from_elem(shape, 1.0);
        for at in [(0, 0), (5, 7), (5, 8), (11, 44)] {
            trust[at] = 0.0;
        }
        let plane =
            |a: f64, b: f64| Array2::from_shape_fn(shape, |(r, c)| 3.0 + a * x[c] + b * y[r]);
        // The last window is larger than the grid.
        for reach in [2, 9, 60] {
            let widths = [0.2, 0.15].map(|pitch| pitch * reach as f64 / 3.0);
            let fit = PlaneFit::new([&x, &y], widths, reach, &trust, 0.02);
            for backend in backends() {
                let mut fields = [0; 2].map(|_| Grid::zeros(shape));
                assert!(fields[0].fill_weighted(&plane(0.3, -0.1), fit.trust()));
                assert!(fields[1].fill_weighted(&plane(0.05, 0.2), fit.trust()));
                let mut row = 0;
                fit.derivatives_with(backend, &fields, 0..12, |found| {
                    let expected = [[1.3, -0.1], [0.05, 1.2]];
                    for (found, expected) in found.iter().flatten().zip(expected.as_flattened()) {
                        for (col, v) in found[..45].iter().enumerate() {
                            if trust[[row, col]] == 0.0 {
                                assert!(v.is_nan());
                            } else {
                                assert!((v - expected).abs() < 1e-12, "{backend:?} {v}");
                            }
                        }
                    }
                    row += 1;
                });
                assert_eq!(row, 12);
            }
        }
    }

    #[test]
    fn missing_values_are_found_only_where_there_is_weight() {
        let mut values = field((3, 4));
        values[[1, 2]] = f64::NAN;
        let mut weight = Grid::from_array(&Array2::from_elem((3, 4), 0.5));
        let mut out = Grid::zeros((3, 4));
        assert!(!out.fill_weighted(&values, &weight));
        weight.row_mut(1)[2] = 0.0;
        assert!(out.fill_weighted(&values, &weight));
        assert_eq!(out.row(1)[1..3], [0.5 * values[[1, 1]], 0.0]);
    }
}
