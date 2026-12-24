use crate::constitutive::hardening::Hardening;
use crate::constitutive::{IdentifiableModel, Memory, Unloading};
use crate::models::{StrainInput, Stress, TimeSeries};
use ndarray::Array2;

pub struct VMPlasticity {
    pub youngs_modulus: f64,
    pub poisson_ratio: f64,
    // Hardening law - uses trait object for polymorphism
    // Box<dyn Hardening> means "a boxed value of any type that implements Hardening"
    // This is Rust's way of doing dynamic dispatch (like Python's duck typing or OOP polymorphism)
    // The "dyn" keyword means "dynamic" - the exact type is determined at runtime
    hardening: Box<dyn Hardening>,
    // Precomputed elasticity matrix components (plane stress)
    // These are computed once in new() and reused in radial_return().
    // The compiler cannot automatically cache these because they depend on
    // instance fields. Precomputing avoids redundant calculations when
    // radial_return() is called many times (once per point per time step).
    // D = E/(1-ν²) * [1  ν  0 ]
    //                 [ν  1  0 ]
    //                 [0  0  (1-ν)/2]
    // Stored as: d11, d12, d66 (Voigt notation)
    d11: f64,
    d12: f64,
    d66: f64,
    // Precomputed shear modulus G = E / (2*(1+ν))
    shear_modulus: f64,
    unloading: Unloading,
}

impl VMPlasticity {
    /// Create a new VMPlasticity model with a hardening law.
    ///
    /// This is the generic constructor that accepts any type implementing Hardening.
    /// This is more flexible than inheritance - you can pass any hardening implementation
    /// without being locked into a class hierarchy.
    pub fn new(youngs_modulus: f64, poisson_ratio: f64, hardening: Box<dyn Hardening>) -> Self {
        // Precompute elasticity matrix components once
        // These are constant for the material, so compute once and reuse
        let denom = 1.0 - poisson_ratio * poisson_ratio;
        let d11 = youngs_modulus / denom;
        let d12 = poisson_ratio * d11;
        let d66 = 0.5 * (1.0 - poisson_ratio) * d11;
        let shear_modulus = youngs_modulus / (2.0 * (1.0 + poisson_ratio));

        Self {
            youngs_modulus,
            poisson_ratio,
            hardening,
            d11,
            d12,
            d66,
            shear_modulus,
            unloading: Unloading::default(),
        }
    }

    /// How to treat elastic steps of yielding points.
    pub fn with_unloading(mut self, unloading: Unloading) -> Self {
        self.unloading = unloading;
        self
    }

    /// Convenience constructor for linear hardening (backward compatibility).
    ///
    /// This uses the factory pattern internally to create a LinearHardening.
    /// In Python, you might have multiple constructors or class methods.
    /// In Rust, you just have multiple functions with different names.
    pub fn with_linear_hardening(
        youngs_modulus: f64,
        poisson_ratio: f64,
        yield_stress_0: f64,
        hardening_modulus: f64,
    ) -> Self {
        use crate::constitutive::hardening::LinearHardening;
        Self::new(
            youngs_modulus,
            poisson_ratio,
            Box::new(LinearHardening {
                yield_stress_0,
                hardening_modulus,
            }),
        )
    }

    /// Get all optimizable parameters as a vector.
    ///
    /// **Note**: Currently only hardening parameters are optimized.
    /// Elastic parameters (E, ν) are fixed during optimization.
    ///
    /// Parameter order depends on hardening type:
    /// - LinearHardening: `[Y0, H]`
    /// - SwiftHardening: `[k, epsilon_0, n]`
    /// - VoceHardening: `[yield_stress_0, yield_stress_inf, c]`
    /// - PerfectlyPlastic: `[yield_stress_0]`
    pub fn get_parameters(&self) -> Vec<f64> {
        self.hardening.get_parameters()
    }

    /// Set all optimizable parameters from a vector.
    ///
    /// **Note**: Only hardening parameters are updated.
    /// Elastic parameters (E, ν) remain unchanged.
    ///
    /// # Arguments
    /// * `params` - Vector of hardening parameters (must match hardening.num_parameters())
    ///
    /// # Returns
    /// `Ok(())` if successful, `Err` if params length is incorrect
    pub fn set_parameters(&mut self, params: &[f64]) -> Result<(), String> {
        let expected_len = self.hardening.num_parameters();
        if params.len() != expected_len {
            return Err(format!(
                "Expected {} parameters, got {}",
                expected_len,
                params.len()
            ));
        }

        // Update only hardening parameters
        // Elastic parameters (E, ν) are fixed and not updated
        if let Some(new_hardening) = self.hardening.set_parameters(params) {
            self.hardening = new_hardening;
            Ok(())
        } else {
            Err("Failed to set hardening parameters".to_string())
        }
    }

    /// Get the number of optimizable parameters.
    ///
    /// **Note**: Currently only hardening parameters are counted.
    /// For LinearHardening, this returns 2 (Y0, H).
    pub fn num_optimizable_parameters(&self) -> usize {
        self.hardening.num_parameters()
    }

    /// Calculate stress from strain increments.
    ///
    /// This method takes pre-computed strain increments (computed once before optimization)
    /// and processes them with the plasticity model. PEEQ is maintained per point.
    ///
    /// # Efficient Iteration Strategy for PEEQ:
    ///
    /// **Point-by-point processing** (current approach):
    /// - Iterate over points first, then time steps
    /// - PEEQ stored as `Array2<f64>` with shape `(ny, nx)` - one value per point
    /// - Only current PEEQ needed, not full history (memory efficient)
    /// - Each point's PEEQ state evolves independently across time
    /// - Cache-friendly: process all time steps for one point before moving to next
    ///
    /// **Alternative (vectorized, like MATLAB)**:
    /// - Process all points at once for each time step
    /// - Would require `Array2<f64>` with shape `(n_points, n_time)` for PEEQ history
    /// - More memory usage, but potentially faster with SIMD
    /// - Current approach is better for memory-constrained scenarios
    ///
    /// # Arguments
    /// * `strain_increments` - Pre-computed strain increments (use `TimeSeries::compute_increments()`)
    ///
    /// # Returns
    /// Stress time series and final PEEQ map
    pub fn calc_stress_from_increments(
        &self,
        strain_increments: &TimeSeries,
    ) -> (TimeSeries, Array2<f64>) {
        let (ny, nx) = strain_increments.shape;
        let ntime = strain_increments.ntime();

        // Preallocate stress output - we need mutability for random access writes
        // Since Stress is a type alias for TimeSeries, we can construct TimeSeries directly
        let mut stress_ts = TimeSeries::new(ny, nx, ntime);

        // PEEQ map: stores accumulated PEEQ for each point (updated as we process)
        let mut peeq_map = Array2::zeros((ny, nx));

        // Iterate over points first, then process all time steps
        // This maintains PEEQ state per point across time
        for (y, x) in strain_increments.iter_points() {
            // Skip NaN points
            if strain_increments.at_time(0).is_nan_at(y, x) {
                continue;
            }

            // Get strain increment history for this point
            let incr_history = strain_increments.point_time_series(y, x);

            // Process all time steps for this point
            let mut s11 = 0.0;
            let mut s22 = 0.0;
            let mut s12 = 0.0;
            let mut memory = Memory::new(self.unloading);
            for (t, &strain_increment) in incr_history.iter().enumerate() {
                let peeq = peeq_map[[y, x]];
                let increment = memory.increment(strain_increment, |de| {
                    self.yields(&self.trial_stress(&(s11, s22, s12), &de), peeq)
                });

                // Radial return: compute stress and update PEEQ
                let ((s11_new, s22_new, s12_new), new_peeq) =
                    self.radial_return(&(s11, s22, s12), &increment, &peeq);

                // Update stress for next iteration
                s11 = s11_new;
                s22 = s22_new;
                s12 = s12_new;

                // Update PEEQ map for this point
                peeq_map[[y, x]] = new_peeq;

                // Store stress at this point and time
                let (s11, s22, s12) = memory.report((s11, s22, s12));
                stress_ts.at_time_mut(t).set_point(y, x, s11, s22, s12);
            }
        }

        // Return TimeSeries (which is Stress via type alias)
        (stress_ts, peeq_map)
    }

    /// Get yield stress and hardening modulus from the hardening law.
    ///
    /// This now delegates to the trait object. The exact implementation
    /// depends on which hardening type was passed to new().
    fn hardening(&self, peeq: f64) -> (f64, f64) {
        self.hardening.yield_stress(peeq)
    }

    /// Newton-Raphson radial return for plane stress von Mises plasticity.
    ///
    /// Solves for plastic multiplier λ iteratively such that the yield function f = 0.
    /// Based on "Computational Methods in Plasticity" by de Souza Neto et al.
    ///
    /// # Algorithm:
    /// 1. Initialize λ = 0
    /// 2. Compute ksi (related to equivalent stress)
    /// 3. Update PEEQ based on current λ
    /// 4. Get Y and dY/dPEEQ from hardening function
    /// 5. Compute yield function f = 0.5*ksi - (1/3)*Y²
    /// 6. Compute df/dλ
    /// 7. Update λ using Newton-Raphson: λ = λ - f/(df/dλ)
    /// 8. Repeat until convergence
    /// 9. Update stress using return mapping formulas
    fn newton_raphson_return(
        &self,
        stress_trial: (f64, f64, f64),
        previous_peeq: f64,
    ) -> ((f64, f64, f64), f64) {
        const TOL: f64 = 1e-6; // Tolerance for convergence
        const MAX_ITER: usize = 200; // Maximum iterations

        let (s11_trial, s22_trial, s12_trial) = stress_trial;
        let e = self.youngs_modulus;
        let nu = self.poisson_ratio;
        let g = self.shear_modulus;

        // Precompute stress invariants (for efficiency)
        let stress_sum = s11_trial + s22_trial;
        let stress_sum_sq = stress_sum * stress_sum;
        let stress_diff_sq = (s22_trial - s11_trial) * (s22_trial - s11_trial);
        let s12_sq = s12_trial * s12_trial;

        // Initialize plastic multiplier
        let mut dlambda = 0.0;
        let mut peeq = previous_peeq;
        // f falls from positive to negative at the solution, so its sign gives bounds.
        // Newton leaves them only where the slope of the hardening law is infinite or
        // nearly so: Ludwik hardening at first yield.
        let (mut low, mut high) = (0.0_f64, f64::INFINITY);

        // Newton-Raphson iteration
        for _iter in 0..MAX_ITER {
            // Compute ksi (related to equivalent stress squared)
            // ksi = stressSum²/(6*(1+E*λ/(3*(1-ν)))²) + (0.5*stressDiff²+2*σ12²)/((1+2*G*λ)²)
            let denom1 = 1.0 + e * dlambda / (3.0 * (1.0 - nu));
            let denom2 = 1.0 + 2.0 * g * dlambda;
            let ksi = stress_sum_sq / (6.0 * denom1 * denom1)
                + (0.5 * stress_diff_sq + 2.0 * s12_sq) / (denom2 * denom2);
            let ksi = ksi.max(0.0); // Ensure non-negative

            // Update PEEQ: ΔPEEQ = λ*sqrt(2/3*ksi)
            let dpeeq = dlambda * (2.0_f64 / 3.0_f64 * ksi).sqrt();
            peeq = previous_peeq + dpeeq;

            // Get yield stress and hardening modulus from hardening function
            let (y, dydpeeq) = self.hardening(peeq);

            // Compute yield function: f = 0.5*ksi - (1/3)*Y²
            let f = 0.5 * ksi - (1.0 / 3.0) * y * y;

            // Check convergence (normalized by sqrt(ksi) for stability)
            let ksi_sqrt = ksi.sqrt();
            let error = if ksi_sqrt > 1e-12 {
                f.abs() / ksi_sqrt
            } else {
                f.abs()
            };

            if error < TOL {
                // Converged: compute final stress using return mapping
                let a11star = 3.0 * (1.0 - nu) / (3.0 * (1.0 - nu) + e * dlambda);
                let a22star = 1.0 / (1.0 + 2.0 * g * dlambda);
                let asum = 0.5 * (a11star + a22star);
                let adiff = 0.5 * (a11star - a22star);

                let s11 = asum * s11_trial + adiff * s22_trial;
                let s22 = adiff * s11_trial + asum * s22_trial;
                let s12 = a22star * s12_trial;

                return ((s11, s22, s12), peeq);
            }

            // Compute derivative dksi/dλ
            let dksi_dlam = -e / (1.0 - nu) * stress_sum_sq / (9.0 * denom1 * denom1 * denom1)
                - 2.0 * g * (stress_diff_sq + 4.0 * s12_sq) / (denom2 * denom2 * denom2);

            // Compute Hbar (hardening term)
            let hbar = 2.0
                * y
                * dydpeeq
                * (2.0_f64 / 3.0_f64).sqrt()
                * (ksi_sqrt + dlambda * dksi_dlam / (2.0 * ksi_sqrt.max(1e-12)));

            // Compute derivative of yield function: df/dλ = 0.5*dksi/dλ - (1/3)*Hbar
            let df_dlam = 0.5 * dksi_dlam - (1.0 / 3.0) * hbar;

            if f > 0.0 {
                low = dlambda;
            } else {
                high = dlambda;
            }

            // Update plastic multiplier using Newton-Raphson
            if df_dlam.abs() > 1e-12 {
                dlambda -= f / df_dlam;
                if high.is_finite() && !(dlambda > low && dlambda < high) {
                    dlambda = 0.5 * (low + high);
                }
                dlambda = dlambda.max(0.0); // Ensure non-negative
            } else {
                // Derivative too small, use bisection or small step
                dlambda += 1e-6;
            }
        }

        // If we reach here, didn't converge - use last computed values
        // (In practice, this should rarely happen with reasonable tolerances)
        let a11star = 3.0 * (1.0 - nu) / (3.0 * (1.0 - nu) + e * dlambda);
        let a22star = 1.0 / (1.0 + 2.0 * g * dlambda);
        let asum = 0.5 * (a11star + a22star);
        let adiff = 0.5 * (a11star - a22star);

        let s11 = asum * s11_trial + adiff * s22_trial;
        let s22 = adiff * s11_trial + asum * s22_trial;
        let s12 = a22star * s12_trial;

        ((s11, s22, s12), peeq)
    }

    /// Radial return algorithm for von Mises plasticity with Newton-Raphson iteration.
    ///
    /// # Design Choices:
    /// - **Local stress tensor**: Uses tuples `(f64, f64, f64)` for single-point operations.
    ///   This is zero-overhead, stack-allocated, and perfect for point-wise computations.
    ///   No need for Array2D/Array1D at the local level - those are for field-wide operations.
    ///
    /// - **PEEQ management**: PEEQ is stored as `Array2<f64>` (one value per point) and
    ///   passed as `f64` to this function. We only need current/previous PEEQ per point,
    ///   not full history, making this memory-efficient.
    ///
    /// # Algorithm:
    /// 1. Compute elastic predictor: σ_trial = σ_prev + D·Δε
    /// 2. Check yield criterion: σ_eq > Y(PEEQ)
    /// 3. If elastic: σ = σ_trial, PEEQ unchanged
    /// 4. If plastic: Radial return to yield surface, update PEEQ
    ///
    /// # Returns:
    /// `((s11, s22, s12), new_peeq)` - Updated stress and PEEQ
    fn radial_return(
        &self,
        previous_stress: &(f64, f64, f64),
        strain_incr: &(f64, f64, f64),
        previous_peeq: &f64,
    ) -> ((f64, f64, f64), f64) {
        let trial = self.trial_stress(previous_stress, strain_incr);
        if !self.yields(&trial, *previous_peeq) {
            // Elastic: trial stress is final stress, PEEQ unchanged
            (trial, *previous_peeq)
        } else {
            // Plastic: Newton-Raphson radial return algorithm
            // Solve for plastic multiplier λ such that yield function f = 0
            self.newton_raphson_return(trial, *previous_peeq)
        }
    }

    /// Elastic predictor `σ_trial = σ_prev + D·Δε`. In Voigt notation:
    /// `[σ11, σ22, σ12] = [σ11_prev, σ22_prev, σ12_prev] + D·[Δε11, Δε22, 2Δε12]`
    fn trial_stress(
        &self,
        previous_stress: &(f64, f64, f64),
        strain_incr: &(f64, f64, f64),
    ) -> (f64, f64, f64) {
        // Use precomputed elasticity matrix components (computed once in new())
        let (d11, d12, d66) = (self.d11, self.d12, self.d66);
        let (s11_prev, s22_prev, s12_prev) = previous_stress;
        let (de11, de22, de12) = strain_incr;
        (
            s11_prev + d11 * de11 + d12 * de22,
            s22_prev + d12 * de11 + d11 * de22,
            s12_prev + d66 * (2.0 * de12), // Note: engineering shear strain is 2*ε12
        )
    }

    /// Whether a trial stress lies outside the yield surface.
    fn yields(&self, trial: &(f64, f64, f64), previous_peeq: f64) -> bool {
        let &(s11, s22, s12) = trial;
        // σ_eq² = 1/3 * (σ11² + σ22² - σ11*σ22 + 3*σ12²)
        // Squared values are compared to avoid the square root.
        let sigma_eq_squared = 1.0 / 3.0 * (s11 * s11 + s22 * s22 - s11 * s22 + 3.0 * s12 * s12);
        let (y, _dydpeeq) = self.hardening(previous_peeq);
        sigma_eq_squared > (1.0 / 3.0) * y * y
    }
}

// Plane stress assumption
impl crate::constitutive::ConstitutiveModel for VMPlasticity {
    fn calc_stress(&self, strain: &StrainInput) -> Stress {
        // Use pre-computed strain increments (no recomputation needed!)
        let increments = match strain {
            StrainInput::Strain(_) => {
                panic!("VMPlasticity requires strain increments, not total strain");
            }
            StrainInput::StrainIncr(s) => s,
            StrainInput::StrainWithIncrement(s) => &s.strain_increment,
        };
        let (stress_ts, _peeq) = self.calc_stress_from_increments(increments);
        stress_ts
    }

    fn num_parameters(&self) -> usize {
        // Return total number of constitutive parameters (including fixed ones)
        // For documentation: E, ν are fixed; only hardening params are optimized
        2 + self.num_optimizable_parameters()
    }
}

impl IdentifiableModel for VMPlasticity {
    fn elasticity(&self) -> (f64, f64) {
        (self.youngs_modulus, self.poisson_ratio)
    }

    fn identified_parameters(&self) -> Vec<f64> {
        self.get_parameters()
    }

    fn set_identified_parameters(&mut self, params: &[f64]) -> Result<(), String> {
        self.set_parameters(params)
    }
}
