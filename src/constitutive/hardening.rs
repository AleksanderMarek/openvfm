/// Trait for hardening laws in plasticity models.
///
/// In Python/OOP terms, this is like an abstract base class that defines
/// the interface. In Rust, traits are more flexible - they can be implemented
/// by any type, and you can have multiple trait implementations per type.
///
/// The key difference from inheritance:
/// - **Inheritance**: One class extends another, inheriting both data and behavior
/// - **Traits**: Define behavior only, no data. Types implement traits independently.
///
/// This allows for "composition over inheritance" - VMPlasticity can contain
/// any type that implements Hardening, rather than being locked into a class hierarchy.
pub trait Hardening {
    /// Compute yield stress and its derivative with respect to PEEQ.
    ///
    /// # Arguments
    /// * `peeq` - Equivalent plastic strain
    ///
    /// # Returns
    /// `(yield_stress, dY_dPEEQ)` - Yield stress and hardening modulus
    fn yield_stress(&self, peeq: f64) -> (f64, f64);

    /// Get the number of parameters for this hardening law.
    fn num_parameters(&self) -> usize;

    /// Get parameters as a vector.
    ///
    /// The order and meaning of parameters depends on the hardening type.
    /// - Linear: `[yield_stress_0, hardening_modulus]`
    /// - Swift: `[k, epsilon_0, n]`
    /// - Voce: `[yield_stress_0, yield_stress_inf, c]`
    /// - Ludwik: `[yield_stress_0, hardening_modulus, n]`
    /// - PerfectlyPlastic: `[yield_stress_0]`
    fn get_parameters(&self) -> Vec<f64>;

    /// Set parameters from a vector.
    ///
    /// # Arguments
    /// * `params` - Vector of parameters (must match num_parameters())
    ///
    /// # Returns
    /// New hardening instance with updated parameters, or None if params is invalid
    fn set_parameters(&self, params: &[f64]) -> Option<Box<dyn Hardening>>;
}

/// Linear hardening: Y = Y0 + H * PEEQ
///
/// This is a simple struct that holds the parameters.
/// In Python, this would be a class with __init__ and a method.
/// In Rust, it's a struct with an impl block.
pub struct LinearHardening {
    pub yield_stress_0: f64,    // Y0
    pub hardening_modulus: f64, // H
}

impl Hardening for LinearHardening {
    fn yield_stress(&self, peeq: f64) -> (f64, f64) {
        let y = self.yield_stress_0 + self.hardening_modulus * peeq;
        let dydpeeq = self.hardening_modulus;
        (y, dydpeeq)
    }

    fn num_parameters(&self) -> usize {
        2
    }

    fn get_parameters(&self) -> Vec<f64> {
        vec![self.yield_stress_0, self.hardening_modulus]
    }

    fn set_parameters(&self, params: &[f64]) -> Option<Box<dyn Hardening>> {
        if params.len() != 2 {
            return None;
        }
        Some(Box::new(LinearHardening {
            yield_stress_0: params[0],
            hardening_modulus: params[1],
        }))
    }
}

/// Swift hardening: Y = K * (ε0 + PEEQ)^n
///
/// Power-law hardening model commonly used in metal plasticity.
pub struct SwiftHardening {
    pub k: f64,         // Strength coefficient
    pub epsilon_0: f64, // Reference strain
    pub n: f64,         // Hardening exponent (0 < n < 1)
}

impl Hardening for SwiftHardening {
    fn yield_stress(&self, peeq: f64) -> (f64, f64) {
        let eps_total = self.epsilon_0 + peeq;
        if eps_total <= 0.0 {
            return (0.0, 0.0);
        }
        let y = self.k * eps_total.powf(self.n);
        let dydpeeq = self.k * self.n * eps_total.powf(self.n - 1.0);
        (y, dydpeeq)
    }

    fn num_parameters(&self) -> usize {
        3
    }

    fn get_parameters(&self) -> Vec<f64> {
        vec![self.k, self.epsilon_0, self.n]
    }

    fn set_parameters(&self, params: &[f64]) -> Option<Box<dyn Hardening>> {
        if params.len() != 3 {
            return None;
        }
        Some(Box::new(SwiftHardening {
            k: params[0],
            epsilon_0: params[1],
            n: params[2],
        }))
    }
}

/// Voce hardening: Y = Y∞ - (Y∞ - Y0) * exp(-C * PEEQ)
///
/// Exponential saturation model - yield stress approaches Y∞ asymptotically.
pub struct VoceHardening {
    pub yield_stress_0: f64,   // Initial yield stress
    pub yield_stress_inf: f64, // Saturation yield stress
    pub c: f64,                // Hardening rate
}

impl Hardening for VoceHardening {
    fn yield_stress(&self, peeq: f64) -> (f64, f64) {
        let delta_y = self.yield_stress_inf - self.yield_stress_0;
        let exp_term = (-self.c * peeq).exp();
        let y = self.yield_stress_inf - delta_y * exp_term;
        let dydpeeq = delta_y * self.c * exp_term;
        (y, dydpeeq)
    }

    fn num_parameters(&self) -> usize {
        3
    }

    fn get_parameters(&self) -> Vec<f64> {
        vec![self.yield_stress_0, self.yield_stress_inf, self.c]
    }

    fn set_parameters(&self, params: &[f64]) -> Option<Box<dyn Hardening>> {
        if params.len() != 3 {
            return None;
        }
        Some(Box::new(VoceHardening {
            yield_stress_0: params[0],
            yield_stress_inf: params[1],
            c: params[2],
        }))
    }
}

/// Ludwik hardening: Y = Y0 + H * PEEQ^n
pub struct LudwikHardening {
    pub yield_stress_0: f64,
    pub hardening_modulus: f64, // H
    pub n: f64,
}

impl Hardening for LudwikHardening {
    fn yield_stress(&self, peeq: f64) -> (f64, f64) {
        let y = self.yield_stress_0 + self.hardening_modulus * peeq.powf(self.n);
        // The slope is infinite at zero for n < 1; as in MATLAB, use a nearby one.
        let slope_at = if peeq == 0.0 { 1e-10 } else { peeq };
        let dydpeeq = self.hardening_modulus * self.n * slope_at.powf(self.n - 1.0);
        (y, dydpeeq)
    }

    fn num_parameters(&self) -> usize {
        3
    }

    fn get_parameters(&self) -> Vec<f64> {
        vec![self.yield_stress_0, self.hardening_modulus, self.n]
    }

    fn set_parameters(&self, params: &[f64]) -> Option<Box<dyn Hardening>> {
        let &[yield_stress_0, hardening_modulus, n] = params else {
            return None;
        };
        Some(Box::new(LudwikHardening {
            yield_stress_0,
            hardening_modulus,
            n,
        }))
    }
}

/// Perfectly plastic (no hardening): Y = Y0
///
/// Constant yield stress - no hardening.
pub struct PerfectlyPlastic {
    pub yield_stress_0: f64,
}

impl Hardening for PerfectlyPlastic {
    fn yield_stress(&self, _peeq: f64) -> (f64, f64) {
        (self.yield_stress_0, 0.0)
    }

    fn num_parameters(&self) -> usize {
        1
    }

    fn get_parameters(&self) -> Vec<f64> {
        vec![self.yield_stress_0]
    }

    fn set_parameters(&self, params: &[f64]) -> Option<Box<dyn Hardening>> {
        if params.len() != 1 {
            return None;
        }
        Some(Box::new(PerfectlyPlastic {
            yield_stress_0: params[0],
        }))
    }
}

/// Enum for different hardening types - used in factory pattern.
///
/// This is Rust's way of doing "sum types" or "tagged unions".
/// Each variant can hold different data. This is more type-safe than
/// Python's approach of checking isinstance() or duck typing.
#[derive(Debug, Clone, Copy)]
pub enum HardeningType {
    Linear,
    Swift,
    Voce,
    PerfectlyPlastic,
}

/// Factory function to create hardening implementations from enum.
///
/// In Python, you might use a dictionary mapping or if/elif chain.
/// In Rust, match expressions are exhaustive (compiler ensures all cases handled)
/// and more efficient than dynamic dispatch.
pub fn create_hardening(
    hardening_type: HardeningType,
    params: HardeningParams,
) -> Box<dyn Hardening> {
    match hardening_type {
        HardeningType::Linear => Box::new(LinearHardening {
            yield_stress_0: params.yield_stress_0,
            hardening_modulus: params.hardening_modulus.unwrap_or(0.0),
        }),
        HardeningType::Swift => Box::new(SwiftHardening {
            k: params.k.unwrap_or(0.0),
            epsilon_0: params.epsilon_0.unwrap_or(0.0),
            n: params.n.unwrap_or(0.0),
        }),
        HardeningType::Voce => Box::new(VoceHardening {
            yield_stress_0: params.yield_stress_0,
            yield_stress_inf: params.yield_stress_inf.unwrap_or(params.yield_stress_0),
            c: params.c.unwrap_or(0.0),
        }),
        HardeningType::PerfectlyPlastic => Box::new(PerfectlyPlastic {
            yield_stress_0: params.yield_stress_0,
        }),
    }
}

/// Parameters for creating hardening models.
///
/// Using `Option<T>` for optional parameters is idiomatic Rust.
/// In Python, you'd use None or keyword arguments with defaults.
pub struct HardeningParams {
    pub yield_stress_0: f64,
    pub hardening_modulus: Option<f64>,
    pub k: Option<f64>,
    pub epsilon_0: Option<f64>,
    pub n: Option<f64>,
    pub yield_stress_inf: Option<f64>,
    pub c: Option<f64>,
}

impl HardeningParams {
    /// Create parameters for linear hardening (most common case).
    pub fn linear(yield_stress_0: f64, hardening_modulus: f64) -> Self {
        Self {
            yield_stress_0,
            hardening_modulus: Some(hardening_modulus),
            k: None,
            epsilon_0: None,
            n: None,
            yield_stress_inf: None,
            c: None,
        }
    }

    /// Create parameters for Swift hardening.
    pub fn swift(k: f64, epsilon_0: f64, n: f64) -> Self {
        Self {
            yield_stress_0: 0.0, // Not used for Swift
            hardening_modulus: None,
            k: Some(k),
            epsilon_0: Some(epsilon_0),
            n: Some(n),
            yield_stress_inf: None,
            c: None,
        }
    }

    /// Create parameters for Voce hardening.
    pub fn voce(yield_stress_0: f64, yield_stress_inf: f64, c: f64) -> Self {
        Self {
            yield_stress_0,
            hardening_modulus: None,
            k: None,
            epsilon_0: None,
            n: None,
            yield_stress_inf: Some(yield_stress_inf),
            c: Some(c),
        }
    }

    /// Create parameters for perfectly plastic.
    pub fn perfectly_plastic(yield_stress_0: f64) -> Self {
        Self {
            yield_stress_0,
            hardening_modulus: None,
            k: None,
            epsilon_0: None,
            n: None,
            yield_stress_inf: None,
            c: None,
        }
    }
}
