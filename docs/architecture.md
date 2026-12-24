# Map of the program

For a reader who knows the virtual fields method and not the code. Paths are under `src/` unless they start elsewhere. The program is `cargo run --release -- <dataset or folder>`; `cargo doc --open` documents the library.

## Two implementations

| | Readable reference | Fast path |
|---|---|---|
| Stress update | `constitutive/`: `vm_plasticity.rs`, `hill_plasticity.rs`, `yld2000.rs` | `fast/`: `kernel.rs`, `mises.rs`, `hill.rs`, `yld2000.rs` |
| Kinematics | `reference/kinematics.rs` | `fast/prepare.rs` |
| Virtual work, residuals | `reference/cost_func.rs`, from a stored stress field | `FastModel::internal_work_and_jacobian` in `fast/mod.rs`, summed while the stress is computed |
| Fit | `reference/optimization.rs`: `LevenbergMarquardtOptimizer`, finite differences, no bounds | `fast/identify.rs`: `identify_tests`, exact derivatives, bounds |
| Sensitivity-based fields | none | `fast/sensitivity.rs` |
| Can identify | von Mises and Hill48 | von Mises, Hill48 and Yld2000-2D |
| Who runs it | `--scalar` (von Mises, uniform field), tests | the program (von Mises), examples, studies |

The reference fit needs a model with `calc_stress` (the `ConstitutiveModel` trait in `constitutive/mod.rs`). The reference Yld2000-2D in `constitutive/yld2000.rs` computes stress and has no `calc_stress`, so the reference fit cannot identify it. Hill48 and Yld2000-2D are fitted from code, through `fast`: see the top of `fast/mod.rs`.

The fast path is tested against the reference. It also borrows from `reference/kinematics.rs`: `Polar` for very large stretches, and `spatial_log_strain` for small strain from displacements.

## The way of the data

`run_law` in `cli/fit.rs` calls the steps in this order.

| Step | Open | What comes out |
|---|---|---|
| Options | `parse_args` in `cli/options.rs` | what to read and how to fit |
| Read | `read` in `cli/read.rs` | strain or F, areas, force |
| from prepared files | `Measurements::from_folder`, `deformation_from_folder` in `io/datasets.rs` | |
| from displacements | `fitted_fields` in `strain/local_fit.rs` (default); `specimen_fields` in `strain/displacement.rs` (`--method gaussian`) | F and areas |
| bending, filter in time | `strain/bending.rs`, `strain/modes.rs`, both called by the functions above | |
| `Problem` | `prepare` in `cli/read.rs`, then `Problem::large_deformation` or `small_strain` in `fast/identify.rs` | strain increments in the material frame and weights of the virtual work (`fast/prepare.rs`, `fast/layout.rs`) |
| Virtual fields | uniform: `VirtualGradient::uniform_tension` in `models/gradient.rs`. Sensitivity-based: `SensitivityFields` in `fast/sensitivity.rs`, mesh in `vfs/mesh.rs` | |
| Residuals | `Problem::evaluate` in `fast/identify.rs` | internal minus external work of each field and load step, and derivatives |
| Fit | `identify_tests` in `fast/identify.rs`, or `identify_tests_with_sensitivity` in `fast/sensitivity.rs`; both end in `levenberg_marquardt` in `fast/identify.rs` | parameters |
| Output | `cli/print.rs`; `--write` in `cli/write.rs` | |

The package for Python is in `python/` at the root, a crate of its own over the same library: `deformation.rs` does the work of `read`, `problem.rs` of `prepare`, `fit.rs` of the fits, and `with_model!` in `material.rs` picks the types of criterion and law at run time.

The command line is in `cli/` and belongs to the program, not the library. The fits, the load step check (`strain/load_steps.rs`) and `--scalar` are in `cli/fit.rs`. The hardening laws with their starting points and bounds are in `cli/laws.rs`. The full-field maps come from `examples/view.rs` and `io/report.rs`.

## When sensitivity-based fields are updated

With `--fields total` or `incremental`, the fields and the scales of the residuals **are recomputed during the identification**:

- first at each starting point;
- then by `--update`. The default, `selective` (`UpdateRule::SELECTIVE`), recomputes them at the accepted parameters once the next step would change every parameter by less than 10%, and divides that threshold by 3.1 at each update. `every` recomputes after every accepted step.

Between updates they are held, and the Jacobian treats them as constant. The decision is in `Updating::update`, the computation in `Problem::update_sensitivity_fields`, both in `fast/sensitivity.rs`. The table of the program counts the updates of each fit.

## Reading order

The mechanics are easiest to read in the reference:

1. [`conventions.md`](conventions.md): units, axes, shear, frames, residuals.
2. `reference/kinematics.rs`: F = R U, the material frame, virtual work.
3. `constitutive/vm_plasticity.rs`: the return mapping, one point at a time (`calc_stress_from_increments`).
4. `reference/cost_func.rs`: `compute_residuals`.
5. `reference/optimization.rs`: the fit.

Then the program: `run_law` in `cli/fit.rs`, `fast/identify.rs`, and the header of `fast/sensitivity.rs`. Read `fast/kernel.rs` for the speed: its header has the form of the return mapping which it solves.
