//! Elastic steps of points which were yielding.

/// `(c11, c22, c12)`, with tensor shear.
pub(super) type Tensor = (f64, f64, f64);

/// What to do where a point flows plastically in one load step and is elastic, with the
/// trial stress inside the yield surface, in the next.
///
/// In a monotonic test that is mostly noise in the measured strain ("spurious elastic
/// unloading"). It cannot be told from real unloading, which every option except
/// [`Elastic`](Self::Elastic) gets wrong. `options.unloading` in
/// `reference/matlab/vonMises.m`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Unloading {
    /// Take the measured strain as it is. MATLAB's 0.
    #[default]
    Elastic,
    /// Report the stress of the previous step. The state follows the elastic step all
    /// the same, and a second elastic step in a row is reported as it is. MATLAB's 1.
    Hold,
    /// Repeat the previous strain increment, itself perhaps a repeated one, instead of
    /// the measured one. If that is elastic too, the next step is taken as measured.
    /// The measured strain which was replaced is lost. MATLAB's 2.
    Extrapolate,
    /// As [`Hold`](Self::Hold), but report the stress of the last plastic step until
    /// the point yields again, however long that takes. Not in MATLAB.
    HoldUntilYield,
}

/// What the treatment remembers of the previous load steps of one point.
pub(super) struct Memory {
    option: Unloading,
    /// Whether an elastic step now is taken for spurious.
    plastic: bool,
    /// Whether the reported stress is held at this step.
    held: bool,
    /// Last strain increment, as used.
    increment: Tensor,
    /// Last reported stress.
    stress: Tensor,
}

impl Memory {
    pub fn new(option: Unloading) -> Self {
        Self {
            option,
            plastic: false,
            held: false,
            increment: (0.0, 0.0, 0.0),
            stress: (0.0, 0.0, 0.0),
        }
    }

    /// Before the step: the strain increment to use for the measured one. `yields`
    /// tells whether an increment from the present state is plastic.
    pub fn increment(&mut self, measured: Tensor, yields: impl Fn(Tensor) -> bool) -> Tensor {
        let plastic = yields(measured);
        let spurious = self.plastic && !plastic;
        self.plastic = plastic;
        match self.option {
            Unloading::Elastic => {}
            Unloading::Hold => self.held = spurious,
            Unloading::HoldUntilYield => {
                self.held = spurious;
                self.plastic |= spurious;
            }
            Unloading::Extrapolate => {
                if spurious {
                    self.plastic = yields(self.increment);
                } else {
                    self.increment = measured;
                }
                return self.increment;
            }
        }
        measured
    }

    /// After the step: the stress to report for the one reached.
    pub fn report(&mut self, stress: Tensor) -> Tensor {
        if !self.held {
            self.stress = stress;
        }
        self.stress
    }
}
