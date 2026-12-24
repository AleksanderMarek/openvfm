//! Whether a test has enough load steps. The solver takes the strain path as straight
//! within a step, and what that costs shows only if the fit is repeated with every second
//! step left out: `docs/lessons/load-steps.md`.
//!
//! Leave steps out after the strain or deformation gradient has been computed, so that
//! smoothing and any filter in time are those of the whole test.

/// Fewer steps than this are too few.
pub const FEWEST_STEPS: usize = 10;
/// Change of the flow curve, in %, above which the result depends on the load steps.
/// Guidance, found on synthetic tests with uniform and total fields.
pub const LARGEST_CHANGE: f64 = 0.35;
/// The same for the change of an r-value.
pub const LARGEST_CHANGE_OF_R: f64 = 0.035;
/// Plastic strain from which flow curves are compared.
pub const CURVES_FROM: f64 = 0.001;

/// Every `k`-th of `all` steps, counted back from the last; indices from 0.
pub fn every(all: usize, k: usize) -> Vec<usize> {
    let mut out: Vec<usize> = (0..all).rev().step_by(k).collect();
    out.reverse();
    out
}

/// Both ways to leave out every second of `all` steps but not the last: `even` counts
/// back from the last step, `odd` takes the others and the last.
pub fn halves(all: usize) -> [Vec<usize>; 2] {
    let mut odd = every(all.saturating_sub(1), 2);
    if all > 0 {
        odd.push(all - 1);
    }
    [every(all, 2), odd]
}

/// Fewest steps which can be halved for a fit of `parameters` parameters: each half
/// keeps at least as many steps as there are parameters, and leaves one out.
pub fn fewest_to_halve(parameters: usize) -> usize {
    (2 * parameters).saturating_sub(1).max(3)
}

/// Those of `values`, one for each load step, at `steps`. `None` if a step is not there.
pub fn select<T: Clone>(values: &[T], steps: &[usize]) -> Option<Vec<T>> {
    steps.iter().map(|&t| values.get(t).cloned()).collect()
}

/// The value below which `share` (0 to 1) of `values` are, which it sorts; 0 of none.
pub fn percentile(values: &mut [f64], share: f64) -> f64 {
    if values.is_empty() {
        return 0.0;
    }
    values.sort_by(f64::total_cmp);
    values[((values.len() - 1) as f64 * share).round() as usize]
}

/// Largest relative difference in % of the flow curve `curve` from `reference`, over the
/// plastic strain from [`CURVES_FROM`] to `top`.
pub fn curve_change(curve: impl Fn(f64) -> f64, reference: impl Fn(f64) -> f64, top: f64) -> f64 {
    let largest = (0..=200)
        .map(|i| CURVES_FROM + (top - CURVES_FROM) * f64::from(i) / 200.0)
        .map(|p| (curve(p) / reference(p) - 1.0).abs())
        .fold(0.0, f64::max);
    100.0 * largest
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn halves_share_only_the_last_step() {
        assert_eq!(halves(6), [vec![1, 3, 5], vec![0, 2, 4, 5]]);
        assert_eq!(halves(5), [vec![0, 2, 4], vec![1, 3, 4]]);
        assert_eq!(halves(3), [vec![0, 2], vec![1, 2]]);
        assert_eq!(halves(0), [vec![], vec![]]);
        assert_eq!(every(10, 4), [1, 5, 9]);
    }

    #[test]
    fn each_half_of_the_fewest_steps_has_one_for_each_parameter() {
        for parameters in 1..=8 {
            let all = fewest_to_halve(parameters);
            for half in halves(all) {
                assert!(half.len() >= parameters && half.len() < all, "{all}");
            }
            if all > 3 {
                assert!(halves(all - 1).iter().any(|h| h.len() < parameters));
            }
        }
    }

    #[test]
    fn a_change_of_the_curve_is_the_largest_over_the_range() {
        let reference = |p: f64| 100.0 + 1000.0 * p;
        let curve = |p: f64| 101.0 + 1000.0 * p;
        // Largest at the start of the range.
        let expected = 100.0 / reference(CURVES_FROM);
        assert!((curve_change(curve, reference, 0.1) - expected).abs() < 1e-12);
        assert_eq!(select(&[1, 2, 3], &[2, 0]), Some(vec![3, 1]));
        assert_eq!(select(&[1, 2, 3], &[3]), None);
        assert_eq!(percentile(&mut [3.0, 1.0, 2.0], 0.5), 2.0);
    }
}
