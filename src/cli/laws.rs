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
    /// For Hill48 and Yld2000-2D, which always have some.
    const ANISOTROPIC_BOUNDS: Bounds<Self>;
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
    const ANISOTROPIC_BOUNDS: Bounds<Self> = Bounds {
        lower: Self { y0: 10.0, h: 0.0 },
        upper: Self {
            y0: 2000.0,
            h: 20_000.0,
        },
    };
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
    const ANISOTROPIC_BOUNDS: Bounds<Self> = Bounds {
        lower: ludwik(10.0, 10.0, 0.05),
        upper: ludwik(2000.0, 10_000.0, 1.0),
    };
    const BOUNDS: Option<Bounds<Self>> = Some(Self::ANISOTROPIC_BOUNDS);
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
    const ANISOTROPIC_BOUNDS: Bounds<Self> = Bounds {
        lower: swift(10.0, 1e-6, 0.01),
        upper: swift(10_000.0, 1.0, 1.0),
    };
    const BOUNDS: Option<Bounds<Self>> = Some(Self::ANISOTROPIC_BOUNDS);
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
    const ANISOTROPIC_BOUNDS: Bounds<Self> = Bounds {
        lower: voce(10.0, 10.0, 0.01),
        upper: voce(2000.0, 10_000.0, 1000.0),
    };
    const BOUNDS: Option<Bounds<Self>> = Some(Self::ANISOTROPIC_BOUNDS);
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
