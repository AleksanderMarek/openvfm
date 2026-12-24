//! The hardening laws as the command line has them: starting points, bounds and
//! the columns of the tables.

use vfm_rust::constitutive::hardening::{
    Hardening, LinearHardening, LudwikHardening, SwiftHardening, VoceHardening,
};
use vfm_rust::fast::{
    Bounds, LinearHardeningParams, LudwikParams, Parameters, SwiftParams, VoceParams,
};
use vfm_rust::io::datasets::Truth;

/// A hardening law on the command line.
pub(super) trait Law: Parameters {
    const TITLE: &'static str;
    const STARTS: &'static [Self];
    const BOUNDS: Option<Bounds<Self>>;
    /// Width and decimals of each parameter in the table.
    const COLUMNS: &'static [(usize, usize)];
    /// What a starting point must satisfy.
    const RULE: &'static str;

    fn initial_yield_stress(&self) -> f64;
    /// For the scalar reference.
    fn scalar(&self) -> Box<dyn Hardening>;
    /// If the dataset was made with this law.
    fn from_truth(truth: Truth) -> Option<Self>;
}

impl Law for LinearHardeningParams {
    const TITLE: &'static str = "linear";
    const STARTS: &'static [Self] = &[
        Self {
            y0: 210.0,
            h: 1600.0,
        },
        Self {
            y0: 120.0,
            h: 500.0,
        },
        Self {
            y0: 350.0,
            h: 4000.0,
        },
    ];
    const BOUNDS: Option<Bounds<Self>> = None;
    const COLUMNS: &'static [(usize, usize)] = &[(10, 4), (11, 3)];
    const RULE: &'static str = "Y0 > 0 and H >= 0";

    fn initial_yield_stress(&self) -> f64 {
        self.y0
    }

    fn scalar(&self) -> Box<dyn Hardening> {
        Box::new(LinearHardening {
            yield_stress_0: self.y0,
            hardening_modulus: self.h,
        })
    }

    fn from_truth(truth: Truth) -> Option<Self> {
        match truth {
            Truth::Linear(params) => Some(params),
            Truth::Ludwik(_) => None,
        }
    }
}

const fn ludwik(y0: f64, k: f64, n: f64) -> LudwikParams {
    LudwikParams { y0, k, n }
}

impl Law for LudwikParams {
    const TITLE: &'static str = "Ludwik";
    const STARTS: &'static [Self] = &[
        ludwik(300.0, 1000.0, 0.6),
        ludwik(100.0, 200.0, 0.2),
        ludwik(210.0, 1600.0, 1.0),
    ];
    const BOUNDS: Option<Bounds<Self>> = Some(Bounds {
        lower: ludwik(10.0, 10.0, 0.05),
        upper: ludwik(2000.0, 10_000.0, 1.0),
    });
    const COLUMNS: &'static [(usize, usize)] = &[(10, 4), (11, 3), (9, 5)];
    const RULE: &'static str = "Y0 > 0, K > 0 and 0 < n <= 1";

    fn initial_yield_stress(&self) -> f64 {
        self.y0
    }

    fn scalar(&self) -> Box<dyn Hardening> {
        Box::new(LudwikHardening {
            yield_stress_0: self.y0,
            hardening_modulus: self.k,
            n: self.n,
        })
    }

    fn from_truth(truth: Truth) -> Option<Self> {
        match truth {
            Truth::Ludwik(params) => Some(params),
            Truth::Linear(_) => None,
        }
    }
}

const fn swift(k: f64, epsilon_0: f64, n: f64) -> SwiftParams {
    SwiftParams { k, epsilon_0, n }
}

impl Law for SwiftParams {
    const TITLE: &'static str = "Swift";
    const STARTS: &'static [Self] = &[
        swift(500.0, 0.01, 0.2),
        swift(1500.0, 0.1, 0.5),
        swift(200.0, 0.001, 0.05),
    ];
    const BOUNDS: Option<Bounds<Self>> = Some(Bounds {
        lower: swift(10.0, 1e-6, 0.01),
        upper: swift(10_000.0, 1.0, 1.0),
    });
    const COLUMNS: &'static [(usize, usize)] = &[(11, 3), (11, 7), (9, 5)];
    const RULE: &'static str = "K > 0, e0 > 0 and 0 < n <= 1";

    fn initial_yield_stress(&self) -> f64 {
        self.k * self.epsilon_0.powf(self.n)
    }

    fn scalar(&self) -> Box<dyn Hardening> {
        Box::new(SwiftHardening {
            k: self.k,
            epsilon_0: self.epsilon_0,
            n: self.n,
        })
    }

    fn from_truth(_: Truth) -> Option<Self> {
        None
    }
}

const fn voce(y0: f64, y_inf: f64, c: f64) -> VoceParams {
    VoceParams { y0, y_inf, c }
}

impl Law for VoceParams {
    const TITLE: &'static str = "Voce";
    const STARTS: &'static [Self] = &[
        voce(200.0, 400.0, 10.0),
        voce(300.0, 350.0, 50.0),
        voce(100.0, 1000.0, 3.0),
    ];
    const BOUNDS: Option<Bounds<Self>> = Some(Bounds {
        lower: voce(10.0, 10.0, 0.01),
        upper: voce(2000.0, 10_000.0, 1000.0),
    });
    const COLUMNS: &'static [(usize, usize)] = &[(10, 4), (11, 3), (10, 4)];
    const RULE: &'static str = "Y0 > 0, Yinf >= Y0 and C > 0";

    fn initial_yield_stress(&self) -> f64 {
        self.y0
    }

    fn scalar(&self) -> Box<dyn Hardening> {
        Box::new(VoceHardening {
            yield_stress_0: self.y0,
            yield_stress_inf: self.y_inf,
            c: self.c,
        })
    }

    fn from_truth(_: Truth) -> Option<Self> {
        None
    }
}

/// `what` names it in the message.
fn parse_point<M: Law>(text: &str, what: &str) -> Result<M, String> {
    let error = || {
        format!(
            "'{text}' is not {what} {} with {}",
            M::NAMES.join(","),
            M::RULE
        )
    };
    let parts: Option<Vec<f64>> = text.split(',').map(|v| v.trim().parse().ok()).collect();
    let parts = parts
        .filter(|p| p.len() == M::NAMES.len())
        .ok_or_else(error)?;
    // Any valid point has a place for every value.
    let mut values = M::STARTS[0].values();
    values.as_mut().copy_from_slice(&parts);
    let point = M::from_values(values);
    if point.is_admissible() {
        Ok(point)
    } else {
        Err(error())
    }
}

type Points<M> = (Vec<M>, Option<Bounds<M>>);

/// Starting points and bounds, the defaults of the law where none are given.
pub(super) fn points<M: Law>(
    starts: &[String],
    lower: &Option<String>,
    upper: &Option<String>,
) -> Result<Points<M>, String> {
    let starts = match starts {
        [] => M::STARTS.to_vec(),
        given => (given.iter())
            .map(|text| parse_point(text, "a start point"))
            .collect::<Result<_, _>>()?,
    };
    let bounds = match (lower, upper, M::BOUNDS) {
        (None, None, default) => default,
        (lower, upper, default) => {
            let side = |text: &Option<String>, name: &str, default: Option<M>| match text {
                Some(text) => parse_point(text, &format!("a bound {name}")),
                None => default.ok_or(format!("{} hardening needs {name} too", M::TITLE)),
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

pub(super) fn check_points<M: Law>(
    starts: &[String],
    lower: &Option<String>,
    upper: &Option<String>,
) -> Result<(), String> {
    points::<M>(starts, lower, upper).map(|_| ())
}
