# VFM in Rust

A fast solver for the Virtual Fields Method (VFM). It identifies the parameters of plane-stress plasticity models from full-field strain, measured by digital image correlation (DIC), and the force.

The project asks how fast coding agents can make stress reconstruction and identification without losing accuracy. A fit that took minutes in the MATLAB original now takes milliseconds.

## Speed

Von Mises with linear hardening, large deformation, 16,896 points x 50 load steps (`full_data`):

| Virtual fields | MATLAB, 2020 | Here, 8 threads | Ratio |
|---|---|---|---|
| Uniform | 4 min 09 s | 9 ms | about 27,000 |
| Sensitivity-based, total | 3 min 28 s | 51 ms | about 4,000 |
| Sensitivity-based, incremental | 6 min 07 s | 107 ms | about 3,400 |

These are the fastest of repeated runs on a laptop processor (i5-1135G7, 4 cores), without reading files (about 80 ms) and preparing the data (about 11 ms); sensitivity-based fields need another 7 to 8 ms for the virtual mesh. MATLAB ran on another computer and from other starting points, so the ratios are approximate.

Yld2000-2D at the size of the 2019 paper (20,024 points x 27 steps, one 45 degree test, exact data):

| | MATLAB with compiled C, 2019 | Here, 8 threads |
|---|---|---|
| One stress reconstruction | about 10 min | 2.9 ms |
| Identification, incremental fields, Levenberg-Marquardt | 26 h | 0.4 and 1.2 s, from two starts |

The strain field here is another one of the same size, so this too is approximate.

Most of the gain comes from the solver, not the language: a return mapping which needs fewer and cheaper iterations, exact derivatives from the same pass as the stress, 8 points at a time with AVX-512, and threads. Present times are in [`docs/speed.md`](docs/speed.md), what we learned in [`docs/lessons`](docs/lessons/README.md).

## Accuracy

The true values are Y0 = 210 MPa and H = 1600 MPa. Errors with the default settings, in %:

| Dataset | What it holds | Uniform, Y0 / H | Total, Y0 / H |
|---|---|---|---|
| `exact_linear` | exact strain from FE | 0.0 / -0.1 | 0.0 / 0.0 |
| `full_data_displacement` | DIC displacements from synthetic images (MatchID) | -0.3 / -0.7 | -0.4 / +1.1 |
| `image_noise1pc` | the same images with noise, by pyvale | -0.1 / -0.8 | -0.4 / +1.9 |
| `fe_hole_notches` | exact FE displacements, hole and tight notches | -3.0 / +4.3 | -2.9 / +5.6 |

The last row shows a known limit: the fit that turns displacements into strain is too wide for tight notches.

On a real 45 degree test of DC04 steel, the Hill48 fit agrees with the [published parameters](reference/papers/README.md) within 5.1%. Yld2000-2D is not determined by that test alone: its fit does not converge.

## What it does

- **Materials**: von Mises, Hill48 and Yld2000-2D (exponent 6 or 8), each with linear, Swift, Ludwik or Voce hardening, from one mechanical test or several together.
- **Small strain or large deformation**, chosen when the data are prepared.
- **Virtual fields**: uniform, your own, or sensitivity-based (total or incremental).
- **From raw DIC displacements** to the deformation gradient, with local fits that are not biased at edges.
- **E and nu are inputs.** They are identified separately, from elastic images or elastic unloading.

## Prerequisites and setup

The commands are run from the root of the repository. Only the solver is needed to fit your own data; add the others for what you want to do.

| For | You need |
|---|---|
| the solver | Linux, `git`, a C linker, Rust 1.89 or newer |
| export of `.mat` files | [uv](https://docs.astral.sh/uv/) |
| the demonstrator | uv, CalculiX and pyvale, as in the next two rows |
| new FE data | uv, CalculiX (about 1.3 GB), a few system libraries |
| speckle images and DIC | uv, about 2.7 GB for [pyvale](https://github.com/Computer-Aided-Validation-Laboratory/pyvale) and what it needs |

### The solver

On Debian or Ubuntu, then Rust from [rustup.rs](https://rustup.rs):

```sh
sudo apt install git curl build-essential
git clone https://github.com/AleksanderMarek/vfm_rust.git
cd vfm_rust
cargo build --release
```

Rust 1.89 is the oldest which compiles it (the AVX-512 code needs it). No build flags: the processor is checked at run time. With AVX-512 the kernel works on 8 points at a time, with AVX2 and FMA on 4, and otherwise in portable code. Without AVX-512 expect longer times than those above. Only x86-64 Linux has been used.

### Python

uv fetches Python and the packages at the first `uv run`; there is nothing else to install. Versions: 3.12 or newer for `scripts/fe`, 3.12 or 3.13 for `scripts/dic`, 3.13 or newer according to the project file of `scripts/export_data`.

### CalculiX

**CalculiX is only needed to make FE data. One script installs it, without root:**

```sh
sh scripts/fe/install_ccx.sh
export CCX="$HOME/.local/share/vfm-fe/envs/fe/bin/ccx"
```

See [`scripts/fe/README.md`](scripts/fe/README.md) for what it does. The mesher of `scripts/fe` (gmsh) and the image library of `scripts/dic` (OpenCV) also use graphics libraries which a server or minimal install may lack:

```sh
sudo apt install libgl1 libglu1-mesa libglib2.0-0 libgomp1 libfontconfig1 \
    libx11-6 libxext6 libxrender1 libxfixes3 libxcursor1 libxft2 libxinerama1
```

That list comes from what the libraries link to; it has not been tried on a clean machine.

### Data

**No data are in git.** Everything goes in `data/`.

| Dataset | Where it comes from |
|---|---|
| `exact_linear`, `full_data`, `full_data_displacement` | the author's `.mat` files, by `uv run scripts/export_data/export_data.py <input.mat> data/<dataset>` |
| `dn45` (real test) | the author |
| `image_clean`, `image_noise1pc` | `scripts/dic`, from the author's synthetic images |
| `fe_hole_notches`, `fe_hole_notches_exact` | made here with CalculiX, [`scripts/fe/README.md`](scripts/fe/README.md) |
| `fe_ludwik`, `fe_ludwik_exact` | the same specimen with Ludwik hardening, [`scripts/fe/README.md`](scripts/fe/README.md) |
| `demonstrator` | made here by `scripts/demonstrator/run.py`, see below |
| `paper_2017_linear` | made here with CalculiX, command in [`studies/paper_2017/log.md`](studies/paper_2017/log.md) |

- [`datasets.toml`](datasets.toml) lists those which have a name on the command line, with their folder, E, nu and true parameters. Add yours there.
- `cargo run --release -- <dataset>` needs that dataset.
- `--example view` takes `exact_linear`, `full_data` or `fe_hole_notches_exact`.
- `bench_fast`, `hill48` and `yld2000` need `full_data`; their `real` parts use `dn45`.
- `noise_study` and `perturbation_study` need `exact_linear`; `paper_2017` also `paper_2017_linear`.
- `--help` and `cargo doc` need no data.

`cargo test --release` uses a small specimen made in code; see [Tests](#tests) for the few tests which need datasets.

### A first result without the author's data

**[`docs/demonstrator.md`](docs/demonstrator.md) shows one virtual test from start to end**: FE with a known flow curve, images by two cameras with noise, stereo DIC, strain, and the identified parameters against the truth, with every tolerance that was met or missed. It needs uv and CalculiX, and one command makes it again:

```sh
sh scripts/fe/install_ccx.sh
export CCX="$HOME/.local/share/vfm-fe/envs/fe/bin/ccx"
uv run --project scripts/demonstrator scripts/demonstrator/run.py --quick    # about 3 minutes
uv run --project scripts/demonstrator scripts/demonstrator/run.py            # about 10 minutes
```

The quick run writes its own copy of the page to `data/demonstrator_quick/report/demonstrator.md`. The first run also downloads the packages of `scripts/dic`, about 2.7 GB.

### Check the setup

| Command | Expected |
|---|---|
| `cargo --version` | 1.89 or newer |
| `cargo run --release -- --help` | starts with `Identify Y0 and H` |
| `cargo test --release --lib --test cli --test dic --test fast_kernel --test hill_fast --test published` | all pass; without data, `SKIPPED 37 of 37 checks of published numbers` |
| `"$CCX" -v` | `This is Version 2.23` |
| `uv run --project scripts/fe --with pytest pytest scripts/fe` | all pass, with `CCX` set |
| `uv run --project scripts/dic --with pytest pytest scripts/dic` | all pass |
| `uv run --project scripts/demonstrator --with pytest pytest scripts/demonstrator` | all pass |
| `cargo run --release -- exact_linear` | Y0 = 209.974, H = 1598.580, with that dataset |

## Use

The commands below expect the datasets in `data/` (see above).

```sh
cargo run --release -- exact_linear                             # exact FE strain, uniform field
cargo run --release -- full_data_displacement --fields total    # DIC displacements, sensitivity-based fields
cargo run --release -- fe_ludwik_exact --hardening ludwik       # Y0, K and n instead of Y0 and H
cargo run --release -- fe_ludwik_exact --hardening ludwik --check-steps  # are there enough load steps?
cargo run --release -- --help                                   # all options and datasets
```

For your own test, give a folder with raw displacements on a grid aligned with the axes: `X.csv` and `Y.csv` in mm, `Ux/<step>.csv` and `Uy/<step>.csv`, and `FGlob.csv` in N. Points outside the specimen are empty or NaN.

```sh
cargo run --release -- path/to/test --thickness 1.5 --youngs-modulus 200000 --poisson-ratio 0.3 --fields total
```

To leave these three out, put a `dataset.toml` in the folder. Options on the command line win over it.

```toml
thickness = 1.5          # mm
youngs_modulus = 200000  # MPa
poisson_ratio = 0.3
```

A folder with prepared strain works too (`--help` has the layout), and `--write DIR` stores F, strain, stress and the virtual work of every load step as CSV files.

### Hill48 and Yld2000-2D, from several mechanical tests

Put the folders of the mechanical tests in one folder. What they share goes in a `dataset.toml` beside them, the angle of the rolling direction in each:

```text
sheet/
  dataset.toml        youngs_modulus = 200000
                      poisson_ratio = 0.3
                      thickness = 1.5
  pull_30/
    dataset.toml      material_angle = 60
    X.csv  Y.csv  Ux/  Uy/  FGlob.csv
  pull_45/
    dataset.toml      material_angle = 45
    ...
  pull_60/
    dataset.toml      material_angle = 30
    ...
```

```sh
cargo run --release -- sheet --yield hill48 --hardening ludwik --fields total
cargo run --release -- sheet --yield yld2000 --hardening ludwik --fields total   # --exponent 8 for a = 8
cargo run --release -- sheet/pull_45 --yield hill48 --fields total               # one mechanical test
```

- **`material_angle` runs from the horizontal axis x to the rolling direction**, in degrees, positive towards y. It is 90 minus the angle between the pull and the rolling direction ([conventions](docs/conventions.md#material-angle)). The program prints both, so check them.
- Every folder with data takes part, prepared strain and displacements alike. Folders without data are skipped and named. To fit only some, or data kept elsewhere, make a folder of links: `ln -s /path/to/pull_30 sheet/pull_30`. If the data must stay untouched, make a real folder with a `dataset.toml` and link the files into it.
- The fit starts from six points and tells which of them reach the best minimum. Read the yield stress and r-value against angle, not the parameters: different sets can describe the same material.
- Without `--yield` the same folder is fitted with von Mises.

### More options

With `--hardening ludwik`, judge the flow curve and not K and n alone: one test determines them poorly (see [`docs/lessons/flow-curve.md`](docs/lessons/flow-curve.md)).

`--check-steps` tells whether a test has enough load steps: it fits again with every second step left out and reports how far the flow curve moves (see [`docs/lessons/load-steps.md`](docs/lessons/load-steps.md)).

Full-field maps, as one HTML page in `target/view/`:

```sh
cargo run --release --example view -- full_data
```

Every use from code goes through `vfm_rust::fast`. `cargo doc --open` shows examples.

## Where things are

| Path | Contents |
|---|---|
| [`docs/architecture.md`](docs/architecture.md) | **map of the program: start here to read the code** |
| [`datasets.toml`](datasets.toml) | the datasets with known material parameters |
| `src/fast` | the fast solver |
| `src/constitutive`, `src/reference` | readable reference versions, which the fast ones are tested against |
| `src/strain` | from displacements to the deformation gradient |
| `src/vfs` | virtual fields and the virtual mesh |
| `src/io` | CSV readers, datasets, results for the map viewer |
| `src/cli` | the command line |
| [`python`](python/README.md) | the same solver as a Python package, from NumPy arrays |
| `examples` | benchmarks and studies of noise, smoothing, Hill48 and Yld2000-2D |
| `scripts` | FE test data (CalculiX), speckle images of FE models and DIC (pyvale), export from `.mat` files |
| `reference` | the original MATLAB code, its reports, and papers |
| [`docs/demonstrator.md`](docs/demonstrator.md) | one virtual test from FE to parameters, by `scripts/demonstrator` |
| [`docs/conventions.md`](docs/conventions.md) | conventions and assumptions: units, axes, shear, frames, angles |
| [`docs/lessons`](docs/lessons/README.md) | what we learned about speed, accuracy, noise and images, one short document for each lesson |
| [`docs/speed.md`](docs/speed.md) | present speed of the solver |
| [`docs/agents/records`](docs/agents/records/README.md) | the measurements in full, with the command behind each number |
| [`docs/data-preparation.md`](docs/data-preparation.md) | how to prepare measured data, and why |
| [`studies/`](studies/README.md) | questions about one material, specimen or paper, answered with the solver |
| [`docs/literature`](docs/literature/README.md) | notes on papers |
| [`AGENTS.md`](AGENTS.md) | rules for agents, facts about the data, and decisions on the formulation |

**To read the documentation in a browser**, with the Python API: `uv run --project python --group docs mkdocs serve` ([details](python/README.md#documentation)).

## Tests

```sh
cargo test --release
```

Most tests need no data. They use a small notched specimen made from a formula in `tests/common/mod.rs`, which yields, unloads, shears and turns, and small fixtures from independent Python and Fortran versions in `tests/fixtures`.

`tests/published` holds the checks of published numbers, which need the datasets (see [Data](#data)). Those whose dataset is missing are skipped, with a count and the names of the missing datasets. To make missing data an error instead:

```sh
VFM_REQUIRE_DATA=1 cargo test --release
```


## CI

GitHub Actions runs these on every push and pull request, one job each ([`ci.yml`](.github/workflows/ci.yml)). Run them from the root before pushing:

```sh
cargo fmt --check
cargo clippy --all-targets -- -D warnings
cargo test --release --no-fail-fast
cargo +1.89 check --all-targets                      # the oldest Rust which is supported
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps
uv run --project scripts/fe --with pytest pytest -rs scripts/fe    # without CCX
uvx ruff@0.17.8 check
```

CI uses Rust 1.100.1 and no data, so the checks of published numbers are reported as skipped, with a count. It runs `cargo test` once with each kernel which the processor of its machine has, and says which; not every machine has AVX-512. To do the same:

```sh
VFM_BACKEND=portable cargo test --release            # or avx2, avx512
```

The tests which run CalculiX, and those of `scripts/dic` and `python`, run only by hand: "CalculiX, DIC and Python tests" under Actions, "Run workflow" ([`manual.yml`](.github/workflows/manual.yml)). CI sets no limits on speed.

Planned work is in the [issues](https://github.com/AleksanderMarek/vfm_rust/issues).
