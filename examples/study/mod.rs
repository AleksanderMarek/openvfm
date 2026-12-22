//! Shared by the noise studies.

use vfm_rust::fast::{
    Elasticity, FastError, FastVonMises, Fit, LinearHardeningParams, LmOptions, PackedStrain,
    Problem, SensitivityFields, SensitivityKind, SensitivityOptions, StressHistory, UpdateRule,
};
use vfm_rust::models::Coords;

pub const START: LinearHardeningParams = LinearHardeningParams {
    y0: 120.0,
    h: 500.0,
};

/// Virtual fields to identify with: `None` for the ones the problem has.
pub type Fields = Option<(SensitivityKind, f64)>;

/// Parameters found, first to a step of 1e-6 and otherwise to 1e-4: with noise a
/// few fits alternate between two parameter sets about 1e-5 apart. `None` where
/// neither is reached, or where a step leaves the range of valid parameters.
pub fn fit(
    problem: &mut Problem,
    coords: &Coords,
    fields: Fields,
) -> Result<Option<Fit>, FastError> {
    for step_tolerance in [1e-6, 1e-4] {
        let lm = LmOptions {
            step_tolerance,
            ..Default::default()
        };
        let fit = match fields {
            None => problem.identify(START, &lm)?,
            Some((kind, perturbation)) => {
                let options = SensitivityOptions {
                    kind,
                    perturbation,
                    ..Default::default()
                };
                let mut fields = SensitivityFields::new(problem, coords, options)?;
                problem.identify_with_sensitivity(&mut fields, START, &lm, UpdateRule::SELECTIVE)?
            }
        };
        if fit.converged {
            return Ok(Some(fit));
        }
    }
    Ok(None)
}

/// Mean over the points of the plastic strain accumulated up to each load step.
///
/// Read off the hardening: stress on the yield surface is `y0 + h p`, so `p` is
/// `(peak von Mises stress so far - y0) / h`.
pub fn mean_plastic_strain(
    elasticity: Elasticity,
    params: LinearHardeningParams,
    strain: &PackedStrain,
) -> Result<Vec<f64>, FastError> {
    let mut stress = StressHistory::for_strain(strain);
    FastVonMises::new(elasticity, params)?.stress_into(strain, &mut stress)?;
    let mut mean = vec![0.0; strain.ntime()];
    for i in 0..strain.len() {
        let mut peak = params.y0;
        for (t, mean) in mean.iter_mut().enumerate() {
            let (s11, s22, s12) = stress.at(i, t);
            let mises = (s11 * s11 - s11 * s22 + s22 * s22 + 3.0 * s12 * s12).sqrt();
            peak = peak.max(mises);
            *mean += (peak - params.y0) / params.h / strain.len() as f64;
        }
    }
    Ok(mean)
}
