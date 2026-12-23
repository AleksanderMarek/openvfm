use super::TimeSeries;

/// Strain: Total strain time series only.
///
/// Use this when you only need the total strain (e.g., linear elasticity).
/// More memory efficient than storing both strain and increments.
pub type Strain = TimeSeries;

/// StrainIncr: Strain increment time series only.
///
/// Use this when you only need increments (e.g., plasticity models).
/// More memory efficient than storing both strain and increments.
pub type StrainIncr = TimeSeries;

/// StrainWithIncrement: Contains both strain and strain increment time series.
///
/// Use this when you need both (e.g., models that switch between total and incremental).
/// Less memory efficient but provides flexibility.
pub struct StrainWithIncrement {
    /// Total strain time series
    pub strain: TimeSeries,
    /// Strain increment time series (computed from strain)
    pub strain_increment: TimeSeries,
}

impl StrainWithIncrement {
    /// Create from a TimeSeries, computing increments automatically.
    pub fn from_time_series(strain: TimeSeries) -> Self {
        let strain_increment = strain.compute_increments();
        Self {
            strain,
            strain_increment,
        }
    }

    /// Create from both strain and increments (when you already have both).
    pub fn from_both(strain: TimeSeries, strain_increment: TimeSeries) -> Self {
        Self {
            strain,
            strain_increment,
        }
    }

    /// Get the grid shape: (ny, nx)
    pub fn shape(&self) -> (usize, usize) {
        self.strain.shape
    }

    /// Get the number of time steps
    pub fn ntime(&self) -> usize {
        self.strain.ntime()
    }

    /// Iterate over all points (y, x) in the grid
    pub fn iter_points(&self) -> impl Iterator<Item = (usize, usize)> {
        self.strain.iter_points()
    }
}

/// Stress: Time series of stress tensor fields
/// Type alias - Stress is just another name for TimeSeries
pub type Stress = TimeSeries;

/// StrainInput: Union type for different strain representations.
///
/// Allows constitutive models to accept any of:
/// - `Strain`: Total strain only
/// - `StrainIncr`: Increments only
/// - `StrainWithIncrement`: Both (for flexibility)
///
/// This is Rust's equivalent of TypeScript's `Strain | StrainIncr | StrainWithIncrement`.
pub enum StrainInput {
    /// Total strain only
    Strain(Strain),
    /// Strain increments only
    StrainIncr(StrainIncr),
    /// Both strain and increments
    StrainWithIncrement(StrainWithIncrement),
}

impl StrainInput {
    /// Get the grid shape: (ny, nx)
    pub fn shape(&self) -> (usize, usize) {
        match self {
            StrainInput::Strain(s) => s.shape,
            StrainInput::StrainIncr(s) => s.shape,
            StrainInput::StrainWithIncrement(s) => s.shape(),
        }
    }

    /// Get the number of time steps
    pub fn ntime(&self) -> usize {
        match self {
            StrainInput::Strain(s) => s.ntime(),
            StrainInput::StrainIncr(s) => s.ntime(),
            StrainInput::StrainWithIncrement(s) => s.ntime(),
        }
    }

    /// Get total strain (computes if needed)
    pub fn get_strain(&self) -> &TimeSeries {
        match self {
            StrainInput::Strain(s) => s,
            StrainInput::StrainIncr(_) => {
                panic!("Cannot get total strain from StrainIncr - use StrainWithIncrement");
            }
            StrainInput::StrainWithIncrement(s) => &s.strain,
        }
    }

    /// Get strain increments (computes if needed)
    pub fn get_strain_increment(&self) -> &TimeSeries {
        match self {
            StrainInput::Strain(_) => {
                // Would need to compute - but we can't store it
                // Better to use StrainWithIncrement if you need both
                panic!("Cannot get increments from Strain - use StrainWithIncrement");
            }
            StrainInput::StrainIncr(s) => s,
            StrainInput::StrainWithIncrement(s) => &s.strain_increment,
        }
    }
}

/// VirtualField: Virtual field used in VFM formulation
#[derive(Clone)]
pub struct VirtualField {
    /// Virtual strain field
    pub strain: TimeSeries,
    /// Virtual displacement of the loaded boundary, one value per load step
    pub displacement: Vec<f64>,
}
