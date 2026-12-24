//! What is told of an anisotropic material: how it behaves first, its parameters last.

use std::error::Error;

use vfm_rust::fast::{Bounds, FastError, Fit, Problem};

use super::check::largest_plastic_strain;
use super::fit::ReadTest;
use super::materials::{Behaviour, Difference, Material};
use super::options::Options;
use super::print::bounds_reached;

/// Plastic strain at which tables of metal sheets often give the yield stress.
const OFFSET: f64 = 0.002;

/// The best fit of all starting points, and what sets the others apart from it.
pub(super) struct BestFit<M> {
    /// Of the start, from 0.
    index: usize,
    fit: Fit<M>,
    behaviour: Behaviour,
    /// See [`largest_plastic_strain`].
    top: f64,
    /// Of the material each start leads to.
    differences: Vec<Option<Difference>>,
}

impl<M: Material> BestFit<M> {
    /// The smallest SSR of those which converged, or of all if none did.
    pub(super) fn among(
        fits: &[(M, Fit<M>)],
        tests: &[ReadTest],
        problems: &[Problem],
        options: &Options,
    ) -> Result<Self, Box<dyn Error>> {
        let order = |fit: &Fit<M>| (!fit.converged, fit.ssr);
        let (index, (_, fit)) = (fits.iter().enumerate())
            .min_by(|(_, (_, a)), (_, (_, b))| {
                let (a, b) = (order(a), order(b));
                a.0.cmp(&b.0).then(a.1.total_cmp(&b.1))
            })
            .ok_or("no starting point")?;
        let behaviour = Behaviour::of(&fit.params).ok_or(FastError::InvalidParameters)?;
        let top = largest_plastic_strain(tests, problems, fit.params, options)?;
        let differences = fits.iter().map(|(_, fit)| {
            Behaviour::of(&fit.params).map(|other| other.difference(&behaviour, top))
        });
        Ok(Self {
            index,
            fit: *fit,
            differences: differences.collect(),
            behaviour,
            top,
        })
    }

    fn is_reached_from(&self, index: usize, fit: &Fit<M>) -> bool {
        fit.converged && (self.differences[index].as_ref()).is_some_and(Difference::is_none)
    }
}

/// One line for each starting point.
pub(super) fn print_fits<M: Material>(
    fits: &[(M, Fit<M>)],
    times: &[(f64, f64)],
    best: &BestFit<M>,
    limits: Option<&Bounds<M>>,
) {
    println!(
        "\n{:<6}{:>13}{:>7}{:>9}{:>11}{:>11}  material",
        "start", "SSR", "evals", "updates", "min ms", "median ms"
    );
    for (i, ((_, fit), (min, median))) in fits.iter().zip(times).enumerate() {
        let material = match &best.differences[i] {
            _ if i == best.index => "best".to_string(),
            _ if best.is_reached_from(i, fit) => "the same".to_string(),
            Some(d) => format!(
                "another: up to {:.1}% in stress, {:.2} in r, {:.1}% in equibiaxial stress",
                d.stress, d.r, d.biaxial
            ),
            None => "none".to_string(),
        };
        println!(
            "{:<6}{:>13.6e}{:>7}{:>9}{min:>11.3}{median:>11.3}  {material}{}{}",
            i + 1,
            fit.ssr,
            fit.evaluations,
            fit.field_updates,
            if fit.converged { "" } else { "  NOT CONVERGED" },
            bounds_reached(limits, &fit.params)
        );
    }
    let converged = fits.iter().filter(|(_, fit)| fit.converged).count();
    if converged == 0 {
        println!(
            "NO FIT CONVERGED: what follows is of the smallest SSR, and is not an identified \
             material"
        );
        return;
    }
    let reached = (fits.iter().enumerate()).filter(|(i, (_, fit))| best.is_reached_from(*i, fit));
    println!(
        "{} of {} starting points lead to the best minimum, {converged} converged",
        reached.count(),
        fits.len()
    );
}

/// Yield stress and r-value against angle, equibiaxial stress and flow curve.
pub(super) fn print_material<M: Material>(
    best: &BestFit<M>,
    tests: &[ReadTest],
    problems: &[Problem],
    options: &Options,
) -> Result<(), Box<dyn Error>> {
    let axial = |test: &ReadTest| test.what.angle.map(|a| a.rem_euclid(180.0));
    if options.kind.is_none() && tests.iter().all(|t| axial(t) == axial(&tests[0])) {
        let which = match tests {
            [_] => "one mechanical test",
            _ => "mechanical tests at one angle",
        };
        println!(
            "NOTE: {which} with the uniform virtual field does not determine {}: a small SSR \
             says little. Use --fields total, or tests at several angles together",
            M::TITLE
        );
    }
    let material = &best.behaviour;
    println!(
        "\ntension, by the angle from the rolling direction to the pull\n\
         {:<14}{:>18}{:>30}{:>9}",
        "angle, deg", "yield stress, MPa", "at plastic strain 0.002, MPa", "r"
    );
    for angle in (0..=90).step_by(15).map(f64::from) {
        println!(
            "{angle:<14}{:>18.2}{:>30.2}{:>9.3}",
            material.tension(angle, 0.0),
            material.tension(angle, OFFSET),
            material.lankford(angle)
        );
    }
    println!(
        "{:<14}{:>18.2}{:>30.2}",
        "equibiaxial",
        material.biaxial(0.0),
        material.biaxial(OFFSET)
    );

    println!(
        "\nflow curve along the rolling direction, up to the plastic strain which 1% of the \
         points and load steps exceed"
    );
    let round = [0.0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5];
    let mut strains: Vec<f64> = round.into_iter().filter(|p| *p < 0.95 * best.top).collect();
    strains.push(best.top);
    let cells = |values: Vec<String>| values.iter().map(|v| format!("{v:>9}")).collect::<String>();
    let strain = |p: &f64| match round.contains(p) {
        true => p.to_string(),
        false => format!("{p:.4}"),
    };
    println!(
        "{:<16}{}",
        "plastic strain",
        cells(strains.iter().map(strain).collect())
    );
    let stress = |p: &f64| format!("{:.2}", material.yield_stress(*p));
    println!(
        "{:<16}{}",
        "stress, MPa",
        cells(strains.iter().map(stress).collect())
    );

    println!("\nuniform virtual field at the best fit, RMS of the residual over that of the force");
    for (test, problem) in tests.iter().zip(problems) {
        let sum = |values: &[f64]| values.iter().map(|v| v * v).sum::<f64>();
        let residuals = problem.evaluate(best.fit.params)?.residuals;
        let part = (sum(&residuals) / sum(problem.external())).sqrt();
        println!("{:<16}{:>8.3}%", test.what.name, 100.0 * part);
    }
    Ok(())
}

/// Where every fit started and ended.
pub(super) fn print_parameters<M: Material>(fits: &[(M, Fit<M>)], best: &BestFit<M>) {
    println!(
        "\nparameters. Different sets can describe the same material: compare the tables above, \
         not these"
    );
    let columns = M::columns();
    print!("{:<12}", "");
    for (name, (width, _)) in M::NAMES.iter().zip(&columns) {
        print!("{name:>width$}");
    }
    println!();
    let row = |name: String, params: &M| {
        print!("{name:<12}");
        for (value, (width, decimals)) in params.values().as_ref().iter().zip(&columns) {
            print!("{value:>width$.decimals$}");
        }
    };
    row("best".to_string(), &best.fit.params);
    println!();
    for (i, (start, fit)) in fits.iter().enumerate() {
        row(format!("{} from", i + 1), start);
        println!();
        row("  to".to_string(), &fit.params);
        println!();
    }
    if let Some(remark) = best.fit.params.remark() {
        println!("{remark}");
    }
}
