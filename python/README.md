# openvfm for Python

The solver from NumPy arrays, without files: displacements to F, preparation, identification, stress.

## Install

It needs [Rust](https://rustup.rs) 1.89 or newer and Python 3.12 or newer. In your own uv project:

```sh
uv add numpy "openvfm @ /path/to/openvfm/python"
```

A build takes 2 to 3 minutes. uv repeats it when the Rust code has changed. A wheel for other machines (x86-64 Linux, Python 3.12 and later, with or without AVX-512) comes from `uvx maturin build --release` in this folder, in `../target/wheels`.

## Example

A made-up test: displacements, noise, the force of a known material, and the fit. With real data, `x`, `y`, `ux`, `uy` and `force` come from DIC and the machine.

```python
import numpy as np
import openvfm as vfm

# Reference coordinates in mm, [rows, columns]; NaN outside the specimen.
x, y = np.meshgrid(np.arange(60) * 0.2, -np.arange(120) * 0.2)
x[(x - 11.8) ** 2 + (y + 10) ** 2 < 9] = np.nan

# Displacements in mm, [steps, rows, columns]. Step 0 is loaded already.
time = np.linspace(0.05, 1, 30)[:, None, None]
uy = time * (0.02 * y + 0.12 * np.tanh((y + 12) / 4) * (1 + 0.03 * x))
ux = time * -0.012 * x

material = vfm.Material(vfm.YieldCriterion.VON_MISES, vfm.HardeningLaw.LUDWIK)
truth = {"Y0": 174, "K": 504, "n": 0.51}

# The force in N which balances the exact displacements of this material.
exact = vfm.deformation(x, y, ux, uy, thickness=1.5)
unloaded = exact.problem(np.zeros(30), youngs_modulus=200_000, poisson_ratio=0.3)
force = unloaded.residuals(truth, material)

rng = np.random.default_rng(1)
noisy = [u + rng.normal(0, 0.0005, u.shape) for u in (ux, uy)]
for smoothing in (1.5, 2.65, 4):
    fields = vfm.deformation(x, y, *noisy, thickness=1.5, smoothing=smoothing)
    problem = fields.problem(force, youngs_modulus=200_000, poisson_ratio=0.3)
    start = {"Y0": 300, "K": 1000, "n": 0.6}
    fit = vfm.identify(problem, material, start, lower=[10, 10, 0.05], upper=[2000, 10_000, 1])
    print(f"{smoothing}: noise of F {fields.noise:.1e}, {fit}")
```

```text
1.5: noise of F 2.5e-04, Fit(Y0=177.272076, K=463.448684, n=0.479498, ssr=1970.139091, converged, 8 evaluations, 0 field updates)
2.65: noise of F 8.6e-05, Fit(Y0=173.243956, K=485.184820, n=0.494909, ssr=836.788343, converged, 18 evaluations, 0 field updates)
4: noise of F 4.1e-05, Fit(Y0=173.178039, K=493.812298, n=0.501913, ssr=551.888961, converged, 15 evaluations, 0 field updates)
```

## The parts

| | |
|---|---|
| `deformation(x, y, ux, uy, thickness=...)` | F, areas and noise. `method`, `smoothing`, `modes`, `bending_correction`, `trim`, `ends`; the defaults are those of the command line |
| `Deformation.problem(force, ...)` | prepares a test; `formulation`, `unloading`, and `material_angle` for anisotropy |
| `Problem.large_deformation(f, x, y, area, force, ...)`, `Problem.small_strain(strain, ...)` | the same from your own F or strain |
| `Problem.set_fields(...)` | a `VirtualFields`: the uniform virtual field or sensitivity-based virtual fields (SBVFs); or your own virtual fields |
| `identify(problems, material, start, ...)` | one or several tests; `lower`, `upper`, `update` |
| `Problem.stress`, `.plastic_strain`, `.residuals`, `.jacobian` | at given parameters; the last two suit `scipy.optimize.least_squares` |
| `Material(criterion, hardening)` | a `YieldCriterion` with a `HardeningLaw`; flow curve, yield stress and r-value against angle |
| `set_threads(n)` | for all calls; use 1 with many processes |

`help(openvfm.identify)` and the others have the arguments with their units.

- Arrays are `[step, row, column]`, F is `[..., 2, 2]` with `F[..., 0, 1]` = dx/dY, strain and stress are `[..., 3]` with 11, 22, 12 and tensor shear. The rest is in [`docs/conventions.md`](../docs/conventions.md).
- **Give a start and bounds.** Unlike the command line, there are no default ones.
- `identify` with several tests pulled at different angles: give each its `material_angle`, from x to the rolling direction, 90 degrees minus the angle between pull and rolling direction.
- Wrong arguments raise `ValueError`, `TypeError` or `KeyError`; what the solver refuses raises `VfmError`, a `ValueError`.
- The lock of Python is released while the solver runs. A `Problem` with sensitivity-based fields is changed by a fit, so use one for each thread.

## Choices

Where an argument is a choice between fixed names, give a member of an enum, for example `vfm.HardeningLaw.LUDWIK`. Your editor lists the members and shows what each one means. The matching string, here `"ludwik"`, works too, although type checkers accept the members only. A string which matches no member is a `ValueError`, whose message lists the strings.

| Enum | Argument | Members |
|---|---|---|
| `YieldCriterion` | `criterion` of `Material` | `VON_MISES` (default), `HILL48`, `YLD2000_ROLLING`, `YLD2000` |
| `HardeningLaw` | `hardening` of `Material` | `LINEAR` (default), `LUDWIK`, `SWIFT`, `VOCE` |
| `StrainMethod` | `method` of `deformation` | `LINEAR_FIT` (default), `QUADRATIC_FIT_NEAR_EDGES`, `QUADRATIC_FIT_AT_NOTCHES`, `GAUSSIAN_AVERAGE` |
| `Formulation` | `formulation` of `Deformation.problem` | `LARGE_DEFORMATION` (default), `SMALL_STRAIN` |
| `VirtualFields` | `fields` of `set_fields` | `UNIFORM` (default), `TOTAL_SBVF`, `INCREMENTAL_SBVF` |
| `Unloading` | `unloading`, where a test is prepared | `NONE` (default), `HOLD`, `EXTRAPOLATE`, `HOLD_UNTIL_YIELD` |
| `UpdateRule` | `update` of `identify` | `SELECTIVE` (default), `EVERY_STEP` |

Three arguments of `deformation` take a number or a member of an enum:

| Argument | Number | Enum |
|---|---|---|
| `smoothing` | width of the Gaussian weights, in grid points | `Smoothing.NONE`: differences alone |
| `modes` | how many modes in time to keep | `Modes.ALL` (default), `Modes.AUTOMATIC` |
| `bending_correction` | order of the polynomial for W, 3 by default | `BendingCorrection.NONE`: keep the bending in |

W is the displacement out of the plane, `uz`. Without `uz` there is no bending to correct, and an order is ignored.

The string of a member is also the word of the command line, with two exceptions.

- `--yield yld2000` on the command line is `YieldCriterion.YLD2000_ROLLING`, which is `"yld2000-rolling"` here. The string `"yld2000"` in Python is `YieldCriterion.YLD2000`, with all eight alphas.
- `--bending keep` on the command line is `BendingCorrection.NONE`, which is `"none"` here.

## Documentation

A site with this page, the API with every docstring, and the documents of `docs/`. From the root of the repository:

```sh
uv run --project python --group docs mkdocs serve             # http://127.0.0.1:8000, Ctrl+C stops
uv run --project python --group docs mkdocs build --strict    # HTML in target/docs-site
```

The built pages open from disk too, without search. Both commands build the module first. After a change to the Rust code, start `serve` again.

## Work on it

```sh
uv run --project python pytest python                             # from the root; builds first
uv run --project python python/against_command_line.py            # the same parameters as the command line?
cargo clippy --locked -p openvfm_python -- -D warnings
```

The second command needs the public dataset, which `python3 scripts/dataset/download.py` fetches. It repeats fits of the command line from Python and compares all digits.

`cargo build` and `cargo test` in the root leave this crate out and need no Python.
