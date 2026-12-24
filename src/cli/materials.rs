//! The materials as the command line has them: a yield criterion with a hardening law. Von
//! Mises is the law alone; see `laws.rs`.

use vfm_rust::constitutive::hardening::Hardening;
use vfm_rust::constitutive::hill_plasticity::HillCoefficients;
use vfm_rust::constitutive::yld2000::Yld2000;
use vfm_rust::fast::{
    Bounds, HillParams, LinearHardeningParams, LudwikParams, Parameters, SwiftParams, VoceParams,
    YieldStresses, Yld2000Law, Yld2000Rolling,
};
use vfm_rust::io::datasets::Truth;
use vfm_rust::strain::load_steps::{CURVES_FROM, curve_change};

use super::laws::Law;
use super::options::LawName;

/// The choice of `--yield`, with the exponent of Yld2000-2D.
#[derive(Clone, Copy, Default, PartialEq)]
pub(super) enum CriterionName {
    #[default]
    VonMises,
    Hill48,
    Yld2000 {
        exponent: usize,
    },
}

/// Parameters of a yield criterion and a hardening law, on the command line.
pub(super) trait Material: Parameters {
    /// Of the yield criterion.
    const TITLE: &'static str;
    /// Of the hardening law.
    const LAW: &'static str;
    /// Whether the material has axes, so that the angle of the rolling direction counts.
    const ANISOTROPIC: bool;

    fn starts() -> Vec<Self>;
    fn default_bounds() -> Option<Bounds<Self>>;
    /// Width and decimals of each parameter in a table.
    fn columns() -> Vec<(usize, usize)>;
    /// What a starting point must satisfy.
    fn rule() -> String;
    /// Whether it can bound the parameters. A corner of the bounds need not be a material.
    fn can_bound(&self) -> bool;
    /// If the dataset was made with this material.
    fn from_truth(truth: Truth) -> Option<Self>;
    /// In tension along the rolling direction.
    fn initial_yield_stress(&self) -> f64;
    /// The flow curve, along the rolling direction.
    fn hardening(&self) -> Box<dyn Hardening>;
    /// `None` for an isotropic material.
    fn criterion(&self) -> Option<Criterion>;
    /// What to know about the parameters themselves.
    fn remark(&self) -> Option<String> {
        None
    }
}

impl<L: Law> Material for L {
    const TITLE: &'static str = "von Mises";
    const LAW: &'static str = <L as Law>::TITLE;
    const ANISOTROPIC: bool = false;

    fn starts() -> Vec<Self> {
        L::STARTS.to_vec()
    }

    fn default_bounds() -> Option<Bounds<Self>> {
        L::BOUNDS
    }

    fn columns() -> Vec<(usize, usize)> {
        L::COLUMNS.to_vec()
    }

    fn rule() -> String {
        L::RULE.to_string()
    }

    fn can_bound(&self) -> bool {
        self.is_admissible()
    }

    fn from_truth(truth: Truth) -> Option<Self> {
        <L as Law>::from_truth(truth)
    }

    fn initial_yield_stress(&self) -> f64 {
        <L as Law>::initial_yield_stress(self)
    }

    fn hardening(&self) -> Box<dyn Hardening> {
        self.scalar()
    }

    fn criterion(&self) -> Option<Criterion> {
        None
    }
}

/// Every start of the law with the first shape, and with one of the others in turn.
fn combined<L: Law, S, M>(shapes: &[S], material: impl Fn(L, &S) -> M) -> Vec<M> {
    let (first, others) = shapes.split_at(1);
    let isotropic = L::STARTS.iter().zip(first.iter().cycle());
    let rest = L::STARTS.iter().zip(others.iter().cycle());
    (isotropic.chain(rest))
        .map(|(&law, shape)| material(law, shape))
        .collect()
}

/// `s22`, `s33` over `s11` and `s12` over `s11 / sqrt(3)` of the starts; the first is
/// isotropic.
const HILL_SHAPES: [[f64; 3]; 3] = [[1.0, 1.0, 1.0], [0.85, 1.15, 1.1], [1.15, 0.9, 0.9]];

impl<L: Law + Yld2000Law> Material for HillParams<L> {
    const TITLE: &'static str = "Hill48";
    const LAW: &'static str = <L as Law>::TITLE;
    const ANISOTROPIC: bool = true;

    fn starts() -> Vec<Self> {
        combined(&HILL_SHAPES, |hardening: L, [s22, s33, s12]| {
            let y0 = Law::initial_yield_stress(&hardening);
            Self {
                hardening,
                yield_stresses: YieldStresses {
                    s22: s22 * y0,
                    s33: s33 * y0,
                    s12: s12 * y0 / 3.0_f64.sqrt(),
                },
            }
        })
    }

    fn default_bounds() -> Option<Bounds<Self>> {
        let with = |hardening, s, s12| Self {
            hardening,
            yield_stresses: YieldStresses {
                s22: s,
                s33: s,
                s12,
            },
        };
        let Bounds { lower, upper } = L::ANISOTROPIC_BOUNDS;
        Some(Bounds {
            lower: with(lower, 10.0, 5.0),
            upper: with(upper, 2000.0, 1200.0),
        })
    }

    fn columns() -> Vec<(usize, usize)> {
        [L::COLUMNS, &[(10, 3); 3]].concat()
    }

    fn rule() -> String {
        format!(
            "{}, s22, s33 and s12 > 0 and |1/s11 - 1/s22| < 1/s33 < 1/s11 + 1/s22, where s11 is \
             the initial yield stress of the law",
            L::RULE
        )
    }

    fn can_bound(&self) -> bool {
        let YieldStresses { s22, s33, s12 } = self.yield_stresses;
        self.hardening.is_admissible() && [s22, s33, s12].iter().all(|s| *s > 0.0 && s.is_finite())
    }

    fn from_truth(_: Truth) -> Option<Self> {
        None
    }

    fn initial_yield_stress(&self) -> f64 {
        Law::initial_yield_stress(&self.hardening)
    }

    fn hardening(&self) -> Box<dyn Hardening> {
        self.hardening.scalar()
    }

    fn criterion(&self) -> Option<Criterion> {
        let s11 = Law::initial_yield_stress(&self.hardening);
        let found = HillCoefficients::new(s11, self.yield_stresses);
        found.ok().map(Criterion::Hill48)
    }
}

/// `a2` to `a8` of the starts; the first is isotropic.
const YLD2000_SHAPES: [[f64; 7]; 3] = [
    [1.0; 7],
    [0.8, 0.8, 1.2, 0.9, 1.1, 1.2, 0.8],
    [1.2, 1.2, 0.8, 0.95, 0.9, 0.8, 1.2],
];

impl<L: Law + Yld2000Law, const A: usize> Material for Yld2000Rolling<L, A> {
    const TITLE: &'static str = "Yld2000-2D";
    const LAW: &'static str = <L as Law>::TITLE;
    const ANISOTROPIC: bool = true;

    fn starts() -> Vec<Self> {
        combined(&YLD2000_SHAPES, |hardening, &others| Self {
            hardening,
            others,
        })
    }

    fn default_bounds() -> Option<Bounds<Self>> {
        let with = |hardening, alpha| Self {
            hardening,
            others: [alpha; 7],
        };
        let Bounds { lower, upper } = L::ANISOTROPIC_BOUNDS;
        Some(Bounds {
            lower: with(lower, 0.3),
            upper: with(upper, 3.0),
        })
    }

    fn columns() -> Vec<(usize, usize)> {
        [L::COLUMNS, &[(8, 4); 7]].concat()
    }

    fn rule() -> String {
        format!(
            "{}, a2 to a8 > 0, and a1 > 0 where the yield stress along the rolling direction is \
             that of the law",
            L::RULE
        )
    }

    fn can_bound(&self) -> bool {
        self.hardening.is_admissible() && self.others.iter().all(|a| *a > 0.0 && a.is_finite())
    }

    fn from_truth(_: Truth) -> Option<Self> {
        None
    }

    fn initial_yield_stress(&self) -> f64 {
        Law::initial_yield_stress(&self.hardening)
    }

    fn hardening(&self) -> Box<dyn Hardening> {
        self.hardening.scalar()
    }

    fn criterion(&self) -> Option<Criterion> {
        self.full().criterion().ok().map(Criterion::Yld2000)
    }

    fn remark(&self) -> Option<String> {
        Some(format!(
            "exponent {A}; a1 = {:.4} of the best fit follows from the others. (2 a5, a6 / 2, \
             a3 / 2, 2 a4) in place of (a3, a4, a5, a6) is exactly the same material",
            self.full().alphas[0]
        ))
    }
}

/// Something to do with the material which the command line names.
pub(super) trait Task {
    type Output;
    fn run<M: Material>(self) -> Self::Output;
}

pub(super) fn with_material<T: Task>(criterion: CriterionName, law: LawName, task: T) -> T::Output {
    match law {
        LawName::Linear => with_law::<LinearHardeningParams, T>(criterion, task),
        LawName::Ludwik => with_law::<LudwikParams, T>(criterion, task),
        LawName::Swift => with_law::<SwiftParams, T>(criterion, task),
        LawName::Voce => with_law::<VoceParams, T>(criterion, task),
    }
}

fn with_law<L: Law + Yld2000Law, T: Task>(criterion: CriterionName, task: T) -> T::Output {
    match criterion {
        CriterionName::VonMises => task.run::<L>(),
        CriterionName::Hill48 => task.run::<HillParams<L>>(),
        CriterionName::Yld2000 { exponent: 8 } => task.run::<Yld2000Rolling<L, 8>>(),
        CriterionName::Yld2000 { .. } => task.run::<Yld2000Rolling<L, 6>>(),
    }
}

pub(super) enum Criterion {
    Hill48(HillCoefficients),
    Yld2000(Yld2000),
}

/// What an anisotropic material does, whatever its parameters are called.
pub(super) struct Behaviour {
    law: Box<dyn Hardening>,
    criterion: Criterion,
}

/// Largest differences between two materials.
pub(super) struct Difference {
    /// Of the flow curves in tension, over all angles, in %.
    pub(super) stress: f64,
    pub(super) r: f64,
    /// Of the flow curve in equibiaxial tension, in %.
    pub(super) biaxial: f64,
}

impl Behaviour {
    /// `None` for an isotropic material.
    pub(super) fn of<M: Material>(params: &M) -> Option<Self> {
        Some(Self {
            law: params.hardening(),
            criterion: params.criterion()?,
        })
    }

    /// `Y(p)`, along the rolling direction.
    pub(super) fn yield_stress(&self, p: f64) -> f64 {
        self.law.yield_stress(p).0
    }

    /// Stress where the plastic strain which works with it is `strain`; `ratio` is that of
    /// yield stresses to the rolling direction.
    fn stress(&self, ratio: f64, strain: f64) -> f64 {
        ratio * self.yield_stress(strain * ratio)
    }

    /// In tension at `angle` degrees from the rolling direction, at an axial plastic strain.
    pub(super) fn tension(&self, angle: f64, strain: f64) -> f64 {
        let ratio = match &self.criterion {
            Criterion::Hill48(c) => c.yield_stress_ratio(angle),
            Criterion::Yld2000(c) => c.yield_stress_ratio(angle),
        };
        self.stress(ratio, strain)
    }

    /// In equibiaxial tension, at a plastic strain through the thickness.
    pub(super) fn biaxial(&self, strain: f64) -> f64 {
        let (ratio, _) = match &self.criterion {
            Criterion::Hill48(c) => c.biaxial(),
            Criterion::Yld2000(c) => c.biaxial(),
        };
        self.stress(ratio, strain)
    }

    pub(super) fn lankford(&self, angle: f64) -> f64 {
        match &self.criterion {
            Criterion::Hill48(c) => c.lankford(angle),
            Criterion::Yld2000(c) => c.lankford(angle),
        }
    }

    /// From `other`, over plastic strain up to `top` and every 5 degrees.
    pub(super) fn difference(&self, other: &Self, top: f64) -> Difference {
        let top = top.max(2.0 * CURVES_FROM);
        let mut out = Difference {
            stress: 0.0,
            r: 0.0,
            biaxial: curve_change(|e| self.biaxial(e), |e| other.biaxial(e), top),
        };
        for angle in (0..=90).step_by(5).map(f64::from) {
            let stress = curve_change(|e| self.tension(angle, e), |e| other.tension(angle, e), top);
            out.stress = out.stress.max(stress);
            out.r = (out.r).max((self.lankford(angle) - other.lankford(angle)).abs());
        }
        out
    }
}

impl Difference {
    /// Whether two fits ended at the same material, and not only near it.
    pub(super) fn is_none(&self) -> bool {
        self.stress < 0.1 && self.r < 0.01 && self.biaxial < 0.5
    }
}
