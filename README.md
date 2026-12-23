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

Most of the gain comes from the solver, not the language: a return mapping which needs fewer and cheaper iterations, exact derivatives from the same pass as the stress, 8 points at a time with AVX-512, and threads. All measurements are in [`docs/perf-log.md`](docs/perf-log.md).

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

- **Materials**: von Mises with linear hardening; Hill48 and Yld2000-2D (exponent 6 or 8) with linear, Swift or Ludwik hardening, for one or several tests. The last two are used from the library, not the command line.
- **Small strain or large deformation**, chosen when the data are prepared.
- **Virtual fields**: uniform, your own, or sensitivity-based (total or incremental).
- **From raw DIC displacements** to the deformation gradient, with local fits that are not biased at edges.
- **E and nu are inputs.** They are identified separately, from elastic images or elastic unloading.

## Use

You need stable Rust. The datasets are not in the repository; the commands below expect them in `data/`.

```sh
cargo run --release -- exact_linear                             # exact FE strain, uniform field
cargo run --release -- full_data_displacement --fields total    # DIC displacements, sensitivity-based fields
cargo run --release -- --help                                   # all options and datasets
```

For your own test, give a folder with raw displacements on a grid aligned with the axes: `X.csv` and `Y.csv` in mm, `Ux/<step>.csv` and `Uy/<step>.csv`, and `FGlob.csv` in N. Points outside the specimen are empty or NaN.

```sh
cargo run --release -- path/to/test --thickness 1.5 --youngs-modulus 200000 --poisson-ratio 0.3 --fields total
```

Full-field maps, as one HTML page in `target/view/`:

```sh
cargo run --release --example view -- full_data
```

Hill48 and Yld2000-2D fits, and every other use from code, go through `vfm_rust::fast`. `cargo doc --open` shows examples.

## Where things are

| Path | Contents |
|---|---|
| `src/fast` | the fast solver |
| `src/constitutive`, `src/kinematics.rs` | readable reference versions, which the fast ones are tested against |
| `src/local_fit.rs`, `src/displacement.rs` | from displacements to the deformation gradient |
| `src/vfs` | virtual fields and the virtual mesh |
| `examples` | benchmarks and studies of noise, smoothing, Hill48 and Yld2000-2D |
| `scripts` | FE test data (CalculiX), speckle images of FE models and DIC (pyvale), export from `.mat` files |
| `reference` | the original MATLAB code, its reports, and papers |
| [`docs/perf-log.md`](docs/perf-log.md) | every measurement, with the command behind it |
| [`docs/literature`](docs/literature/README.md) | notes on papers |
| [`AGENTS.md`](AGENTS.md) | rules for agents, facts about the data, and decisions on the formulation |

## Tests

```sh
cargo test --release
```

Many tests compare against the datasets, so they need `data/`.

Planned work is in the [issues](https://github.com/AleksanderMarek/vfm_rust/issues).
