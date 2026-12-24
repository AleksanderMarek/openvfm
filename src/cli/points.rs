//! Starting points and bounds as written on the command line.

use vfm_rust::fast::Bounds;

use super::materials::{Material, Task};

/// Starting points and bounds, `None` without bounds.
type Points<M> = (Vec<M>, Option<Bounds<M>>);

/// As written, because what they mean depends on the material.
#[derive(Clone, Default)]
pub(super) struct Written {
    /// None for the defaults of the material.
    pub(super) starts: Vec<String>,
    pub(super) lower: Option<String>,
    pub(super) upper: Option<String>,
}

/// `what` names it in the message.
fn parse_point<M: Material>(
    text: &str,
    what: &str,
    is_valid: impl Fn(&M) -> bool,
) -> Result<M, String> {
    let error = || {
        format!(
            "'{text}' is not {what} {} with {}",
            M::NAMES.join(","),
            M::rule()
        )
    };
    let parts: Option<Vec<f64>> = text.split(',').map(|v| v.trim().parse().ok()).collect();
    let parts = parts
        .filter(|p| p.len() == M::NAMES.len())
        .ok_or_else(error)?;
    // Any valid point has a place for every value.
    let mut values = M::starts()[0].values();
    values.as_mut().copy_from_slice(&parts);
    let point = M::from_values(values);
    if is_valid(&point) {
        Ok(point)
    } else {
        Err(error())
    }
}

impl Written {
    /// With the defaults of the material where nothing is written.
    pub(super) fn points<M: Material>(&self) -> Result<Points<M>, String> {
        let starts = match &self.starts[..] {
            [] => M::starts(),
            given => (given.iter())
                .map(|text| parse_point(text, "a start point", M::is_admissible))
                .collect::<Result<_, _>>()?,
        };
        let bounds = match (&self.lower, &self.upper, M::default_bounds()) {
            (None, None, default) => default,
            (lower, upper, default) => {
                let side = |text: &Option<String>, name: &str, default: Option<M>| match text {
                    Some(text) => parse_point(text, &format!("a bound {name}"), M::can_bound),
                    None => default.ok_or(format!("{} hardening needs {name} too", M::LAW)),
                };
                let bounds = Bounds {
                    lower: side(lower, "--lower", default.map(|b| b.lower))?,
                    upper: side(upper, "--upper", default.map(|b| b.upper))?,
                };
                let (low, high) = (bounds.lower.values(), bounds.upper.values());
                if (low.as_ref().iter().zip(high.as_ref())).any(|(l, u)| l > u) {
                    return Err("--lower must not be above --upper".to_string());
                }
                Some(bounds)
            }
        };
        Ok((starts, bounds))
    }
}

/// Finds mistakes before any data are read.
pub(super) struct Check<'a>(pub(super) &'a Written);

impl Task for Check<'_> {
    type Output = Result<(), String>;

    fn run<M: Material>(self) -> Self::Output {
        self.0.points::<M>().map(|_| ())
    }
}
