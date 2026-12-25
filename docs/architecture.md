# Map of the program

This page explains how the program finds material parameters, and where each step is in the code. The first two sections need no knowledge of the code. The rest is for a reader who wants to change it.

## From images to parameters

The diagram shows the complete way from a test to the parameters. The program does everything after the DIC.

```mermaid
flowchart TD
  A["Photograph the specimen<br/>and record the force"] --> B["Measure displacements with DIC<br/>(outside this program)"]
  B --> C["Calculate strain from the displacements"]
  C --> D["Calculate stress with the current parameters"]
  D --> E{"Is the stress in equilibrium<br/>with the measured force?"}
  E -- "No: change the parameters" --> D
  E -- "Yes" --> F["Material parameters found"]
```

To check the equilibrium, the program uses the principle of virtual work. We choose a virtual field, a displacement field which is not measured. The stress in the specimen then does internal virtual work, and the measured force does external virtual work. If the stress is correct, the two are equal in every load step. Their difference is the residual.

Tests of the program can use simulated images. The scripts in `scripts/fe` and `scripts/dic` make them, and also run the DIC with the project pyvale.

## How the solver works

The diagram shows what happens after DIC. The data are prepared once, and only the last part is repeated. The force enters in the comparison of the virtual work.

```mermaid
flowchart TD
  subgraph data ["1. From displacements to deformation"]
    U["Displacements in the plane"] --> FIT["Fit a plane around each point"]
    W["Displacement out of the plane,<br/>if measured"] --> BEND["Strain caused by bending"]
    FIT --> F["Deformation gradient F<br/>in the middle of the sheet"]
    BEND --> F
  end
  subgraph prep ["2. Preparation, done once"]
    F --> INC["Strain increments in axes<br/>which follow the material"]
    F --> MAP["Terms which adapt virtual fields<br/>to the deformation"]
  end
  subgraph fit ["3. Fit, repeated"]
    INC --> S["Stress with the<br/>current parameters"]
    S --> IVW["Internal virtual work"]
    MAP --> IVW
    IVW --> R{"Equal to the external virtual<br/>work of the measured force?"}
    R -- "No: change the parameters,<br/>sometimes also<br/>the virtual fields" --> S
  end
  R -- "Yes" --> OUT["Material parameters found"]
```

1. **From displacements to deformation.** The linear strain fit fits a plane to the displacements around each point. Its slopes give the deformation gradient F. If the displacement out of the plane was measured, the program removes the strain caused by bending. The program skips this part if it identifies from stored F or strain. The option `--from` chooses, see [Use of the command line](usage.md#what-the-program-identifies-from). Large deformation needs F.
2. **Preparation.** The program calculates the strain increments in axes which follow the material. It also calculates the terms which adapt the virtual fields to the deformation. After this, the stress calculation is the same for small strain and large deformation.
3. **Fit.** The optimiser (Levenberg-Marquardt) changes the parameters until the sum of the squared residuals is as small as possible. With real data the two works never become exactly equal. The identification ends when the next step would hardly change the parameters.

### When the virtual fields are updated

The uniform virtual field never changes. Sensitivity-based virtual fields (SBVFs) give more weight to points whose stress reacts to a parameter. They depend on the parameters, so the program calculates them again during the identification. It also calculates the scale of the residuals again at the same time. The option `--update` decides when this happens:

- **At each starting point**, the program always calculates the virtual fields.
- **`selective`, the default**, calculates them again when the optimiser comes close to a solution. This is the case when its next step would change every parameter by less than 10%. After each update, this limit is divided by 3.1.
- **`every`** calculates them again after every accepted step.

Between two updates the virtual fields stay fixed, and the optimiser treats them as constant. The table which the program prints counts the updates.

In the code, the rule is `UpdateRule` and the decision is in `Updating::update`. The calculation is in `Problem::update_sensitivity_fields`. All three are in `src/fast/sensitivity.rs`.

## Two implementations

Most calculations exist twice. The **reference** is written to be read, and handles one point at a time. The **fast version** gives the same results within a very small tolerance, and the program normally uses it. Tests compare the two.

All paths from here on are inside `src/`, unless they start elsewhere.

| | Reference | Fast version |
|---|---|---|
| Stress | `constitutive/`: `vm_plasticity.rs`, `hill_plasticity.rs`, `yld2000.rs` | `fast/`: `kernel.rs`, `mises.rs`, `hill.rs`, `yld2000.rs` |
| Large deformation | `reference/kinematics.rs` | `fast/prepare.rs` |
| Virtual work and residuals | `reference/cost_func.rs`, from a stored stress field | `FastModel::internal_work_and_jacobian` in `fast/mod.rs`, added up while the stress is calculated |
| Optimiser | `reference/optimization.rs`: `LevenbergMarquardtOptimizer`, derivatives by finite differences, no limits for the parameters | `fast/identify.rs`: `identify_tests`, exact derivatives, limits possible |
| SBVFs | none | `fast/sensitivity.rs` |
| Can identify | von Mises and Hill48 | von Mises, Hill48 and Yld2000-2D |
| Used by | the option `--scalar` (von Mises, uniform virtual field) and tests | the program, examples and studies |

- **The reference cannot identify Yld2000-2D.** Its optimiser needs a model with the function `calc_stress`, from the trait `ConstitutiveModel` in `constitutive/mod.rs`. The reference for Yld2000-2D calculates stress but does not have this function.
- **The program identifies Hill48 and Yld2000-2D with the fast version**, through the option `--yield`. The top of `fast/mod.rs` shows how to do it from code.
- **The fast version uses two parts of the reference**, both from `reference/kinematics.rs`: `Polar` for very large stretches, and `spatial_log_strain` for small strain from displacements.

## Where each step is in the code

You start the program with `cargo run --release -- <dataset or folder>`. A folder contains one mechanical test or several. The function `run_material` in `cli/fit.rs` calls these steps in order. The steps before the fit are repeated for each mechanical test.

| Step | Where to look | Result |
|---|---|---|
| Read the options | `parse_args` in `cli/options.rs` | what to read and how to fit |
| Find the data | `DataArgs::selection` in `cli/sources.rs`, `find_tests` in `io/datasets/folders.rs`; `dataset.toml` is read in `io/datasets/config.rs` | the mechanical tests with their elastic parameters, thickness and angle, and what to identify from (`DataKind`) |
| Read the data | `read` in `cli/read.rs` | strain or F, areas and force |
| - from files with strain or F | in `io/datasets.rs`: for large deformation `coords_and_force` and `deformation_from_folder`, for small strain `Measurements::from_strain` or `from_deformation` | strain or F, areas and force |
| - from displacements | `fitted_fields` in `strain/local_fit.rs`, the default; `specimen_fields` in `strain/displacement.rs` for `--method gaussian` | F and areas |
| - bending and smoothing in time | `strain/bending.rs` and `strain/modes.rs`, for data from displacements | corrected F |
| Prepare the solver | `prepare` in `cli/read.rs`, then `Problem::large_deformation` or `Problem::small_strain` in `fast/identify.rs`; the work is in `fast/prepare.rs` and `fast/layout.rs` | a `Problem`: strain increments in axes which follow the material, and weights for the virtual work |
| Make the virtual fields | uniform: `VirtualGradient::uniform_tension` in `models/gradient.rs`; SBVFs: `SensitivityFields` in `fast/sensitivity.rs`, with the virtual mesh in `vfs/mesh.rs` | virtual fields |
| Calculate the residuals | `Problem::evaluate` in `fast/identify.rs` | internal minus external virtual work for each virtual field and load step, and the derivatives |
| Fit the parameters | `identify_tests` in `fast/identify.rs`, or `identify_tests_with_sensitivity` in `fast/sensitivity.rs`; both use `levenberg_marquardt` in `fast/identify.rs` | parameters |
| Print and write | `cli/print.rs`; `cli/report.rs` for Hill48 and Yld2000-2D; `cli/write.rs` for `--write` | tables and files |

## The command line

The folder `cli/` belongs to the program and not to the library.

- **The fits** are in `cli/fit.rs`. The check of the load steps is in `cli/check.rs`, with its limits in `strain/load_steps.rs`. The option `--scalar` is in `cli/scalar.rs`.
- **Each function is written once for all materials.** A `Material` in `cli/materials.rs` is a yield criterion with a hardening law, its starting points, its limits and its columns in the tables. The function `with_material` turns the options `--yield` and `--hardening` into the matching type, and runs a `Task` with it.
- **The hardening laws** are in `cli/laws.rs`. A hardening law alone is a von Mises material. The options `--start`, `--lower` and `--upper` are read in `cli/points.rs`.
- **Two materials are compared by their behaviour.** `Behaviour` in `cli/materials.rs` calculates the stress and the r-value for each angle. The program uses it to decide whether two fits found the same material, and for `--check-steps`.
- **Building the program is slow**, because all combinations of criterion and hardening law are compiled into it. There are 16, since Yld2000-2D has a version for each of its two exponents. Yld2000-2D takes two thirds of the time.

## Other parts

- **Maps of the specimen**: `examples/view.rs` writes the page with the maps, and `io/report.rs` collects the values.
- **The Python package** is in `python/` at the root of the repository. It is a separate crate which uses the same library. The folder `python/package/` contains the enums and the type hints. In `python/src/`, `deformation.rs` corresponds to `read`, `problem.rs` to `prepare` and `fit.rs` to the fits. The macro `with_model!` in `material.rs` selects the criterion and the hardening law while the program runs.
- **Documentation of the library**: `cargo doc --open` shows it.

## Where to start reading

The mechanics are easiest to understand in the reference. Read in this order:

1. [`conventions.md`](conventions.md): units, axes, shear, frames and residuals.
2. `reference/kinematics.rs`: the split of F into rotation and stretch, axes which follow the material, and the virtual work.
3. `constitutive/vm_plasticity.rs`: the stress at one point (`calc_stress_from_increments`).
4. `reference/cost_func.rs`: the residuals (`compute_residuals`).
5. `reference/optimization.rs`: the fit.

Then read the fast version:

6. `run_material` in `cli/fit.rs`: the order of all steps.
7. `fast/identify.rs`: the data of one problem and the optimiser.
8. The text at the top of `fast/sensitivity.rs`: SBVFs.
9. `fast/kernel.rs`: the fast stress calculation. The text at its top explains the equation which it solves.
