# Setup

The commands are run from the root of the repository. Only the solver is needed to fit your own data; add the others for what you want to do.

| For | You need |
|---|---|
| the solver | Linux, `git`, a C linker, Rust 1.89 or newer |
| export of `.mat` files | [uv](https://docs.astral.sh/uv/) |
| the demonstrator | uv, CalculiX and pyvale, as in the next two rows |
| new FE data | uv, CalculiX (about 1.3 GB), a few system libraries |
| speckle images and DIC | uv, about 2.7 GB for [pyvale](https://github.com/Computer-Aided-Validation-Laboratory/pyvale) and what it needs |

## The solver

On Debian or Ubuntu, then Rust from [rustup.rs](https://rustup.rs):

```sh
sudo apt install git curl build-essential
git clone https://github.com/AleksanderMarek/openvfm.git
cd openvfm
cargo build --release
```

Rust 1.89 is the oldest which compiles it (the AVX-512 code needs it). No build flags: the processor is checked at run time. With AVX-512 the kernel works on 8 points at a time, with AVX2 and FMA on 4, and otherwise in portable code. Without AVX-512 expect longer times than those above. Only x86-64 Linux has been used.

## Python

uv fetches Python and the packages at the first `uv run`; there is nothing else to install. Versions: 3.12 or newer for `scripts/fe`, 3.12 or 3.13 for `scripts/dic`, 3.13 or newer according to the project file of `scripts/export_data`.

## CalculiX

**CalculiX is only needed to make FE data. One script installs it, without root:**

```sh
sh scripts/fe/install_ccx.sh
export CCX="$HOME/.local/share/vfm-fe/envs/fe/bin/ccx"
```

See [`scripts/fe/README.md`](../scripts/fe/README.md) for what it does. The mesher of `scripts/fe` (gmsh) and the image library of `scripts/dic` (OpenCV) also use graphics libraries which a server or minimal install may lack:

```sh
sudo apt install libgl1 libglu1-mesa libglib2.0-0 libgomp1 libfontconfig1 \
    libx11-6 libxext6 libxrender1 libxfixes3 libxcursor1 libxft2 libxinerama1
```

That list comes from what the libraries link to; it has not been tried on a clean machine.

## Data

**No data are in git.** Everything goes in `data/`. Start with the public dataset, which everybody can download:

```sh
python3 scripts/dataset/download.py    # about 200 MB
```

It holds simulated tension tests with known material parameters ([description](../scripts/dataset/dataset.md)). It is the only dataset which the tests of the program use.

The older datasets below are not public. Our records and some examples use them, but no test does.

| Dataset | Where it comes from |
|---|---|
| `exact_linear`, `full_data`, `full_data_displacement` | the author's `.mat` files, by `uv run scripts/export_data/export_data.py <input.mat> data/<dataset>` |
| `dn45` (real test) | the author |
| `image_clean`, `image_noise1pc` | `scripts/dic`, from the author's synthetic images |
| `fe_hole_notches`, `fe_hole_notches_exact` | made here with CalculiX, [`scripts/fe/README.md`](../scripts/fe/README.md) |
| `fe_ludwik`, `fe_ludwik_exact` | the same specimen with Ludwik hardening, [`scripts/fe/README.md`](../scripts/fe/README.md) |
| `demonstrator` | made here by `scripts/demonstrator/run.py`, see below |
| `paper_2017_linear` | made here with CalculiX, command in [`studies/paper_2017/log.md`](../studies/paper_2017/log.md) |

- [`datasets.toml`](../datasets.toml) lists those which have a name on the command line, with their folder, E, nu and true parameters. Add yours there.
- `cargo run --release -- <dataset>` needs that dataset.
- `--example view` takes `exact_linear`, `full_data` or `fe_hole_notches_exact`.
- `bench_fast`, `hill48` and `yld2000` need `full_data`; their `real` parts use `dn45`.
- `noise_study` and `perturbation_study` need `exact_linear`; `paper_2017` also `paper_2017_linear`.
- `--help` and `cargo doc` need no data.

`cargo test --release` uses small specimens made in code and the public dataset. Without the dataset, it skips the checks which need it; see [Tests](development.md#tests).

## A first result without the author's data

**[`docs/demonstrator.md`](demonstrator.md) shows one virtual test from start to end**: FE with a known flow curve, images by two cameras with noise, stereo DIC, strain, and the identified parameters against the truth, with every tolerance that was met or missed. It needs uv and CalculiX, and one command makes it again:

```sh
sh scripts/fe/install_ccx.sh
export CCX="$HOME/.local/share/vfm-fe/envs/fe/bin/ccx"
uv run --project scripts/demonstrator scripts/demonstrator/run.py --quick    # about 3 minutes
uv run --project scripts/demonstrator scripts/demonstrator/run.py            # about 16 minutes
```

The quick run writes its own copy of the page to `data/demonstrator_quick/report/demonstrator.md`. The first run also downloads the packages of `scripts/dic`, about 2.7 GB.

## Check the setup

| Command | Expected |
|---|---|
| `cargo --version` | 1.89 or newer |
| `cargo run --release -- --help` | starts with `Identify Y0 and H` |
| `cargo test --release --lib --test cli --test dic --test fast_kernel --test hill_fast --test public` | all pass; without the public dataset, `SKIPPED all 11 checks on the public dataset` |
| `"$CCX" -v` | `This is Version 2.23` |
| `uv run --project scripts/fe --with pytest pytest scripts/fe` | all pass, with `CCX` set |
| `uv run --project scripts/dic --with pytest pytest scripts/dic` | all pass |
| `uv run --project scripts/demonstrator --with pytest pytest scripts/demonstrator` | all pass |
| `cargo run --release -- data/vfm_dataset_1.0/von_mises/exact --hardening ludwik` | Y0 = 174.198, K = 504.183, n = 0.51098, with the public dataset |
