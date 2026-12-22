# Optimization Design for VFM Rust

## Overview
Implement Levenberg-Marquardt optimization to minimize the VFM cost function by adjusting constitutive parameters.

## Design Decisions

### 1. Parameter Management
**Challenge**: `VMPlasticity` uses `Box<dyn Hardening>` which is opaque - we can't directly access hardening parameters.

**Solution Options**:
- **Option A**: Add `get_parameters()` and `set_parameters()` methods to `Hardening` trait
  - Pros: Clean, extensible
  - Cons: Requires all hardening types to implement parameter access
  
- **Option B**: Store hardening type enum + parameters separately
  - Pros: Easy parameter access
  - Cons: Duplicates information, less flexible
  
- **Option C**: Use downcasting for known hardening types (pragmatic)
  - Pros: Works immediately for common cases
  - Cons: Not fully generic

**Chosen**: Option A (trait methods) for clean design, with Option C as fallback for complex cases.

### 2. Parameter Vector Ordering
For `VMPlasticity` with `LinearHardening`:
- `params[0]` = Young's modulus (E)
- `params[1]` = Poisson's ratio (ν)
- `params[2]` = Initial yield stress (Y0)
- `params[3]` = Hardening modulus (H)

### 3. Optimization Library
Use `levenberg-marquardt` crate (or `argmin` for more flexibility).

### 4. Cost Function Interface
The optimizer needs:
- Function: `f(params: &[f64]) -> f64`
- Optionally: Jacobian `df/dparams` for faster convergence

## Implementation Plan

1. **Extend Hardening trait** with parameter access methods
2. **Add parameter getters/setters to VMPlasticity**
3. **Create optimization module** with Levenberg-Marquardt wrapper
4. **Create cost function wrapper** that:
   - Takes parameters
   - Updates VMPlasticity
   - Computes stress
   - Returns cost

