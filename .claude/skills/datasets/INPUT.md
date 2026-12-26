# How the program reads data

The keys of `datasets.toml` and `dataset.toml` are explained at the top of `datasets.toml`.

## Where a dataset is described

- `datasets.toml` lists the datasets with their location, E, nu and true parameters; `src/` names none, `src/io/datasets.rs` reads the file (`Datasets`, `Dataset::find`). `cargo run --release -- <dataset>` identifies one and reports accuracy and time (`--help` for options). The formulation defaults to large deformation, except from strain.
- A data folder can hold a `dataset.toml` with the same keys (`data` and `truth` optional, no `dir` or `origin`), so `cargo run --release -- <folder>` needs no options; options win. Unknown keys, missing values and a wrong law are errors.
- **A folder of folders with data is several mechanical tests, fitted together** (`find_tests`), also for von Mises. What the `dataset.toml` of one leaves out comes from that of the folder above (E, nu, thickness, angle, truth). `material_angle` is there only, not in `datasets.toml`.

## What the program starts from

- **What to identify from** (`DataKind`): `--from displacements|F|strain`, else the key `data` of `dataset.toml` or `datasets.toml`, else the most raw data in the folder (`Ux/` or `Uy/`; else `F/` or `strain/`, `Layout::of`). What was asked for and is not there is an error; there is no fallback. `F` never reads `strain/` (small strain takes ln V from F); `strain` is small strain only. Without a choice, prepared data give large deformation from `F/`, and small strain from `strain/`, or ln V from `F/` if there is none. `X.csv` and `Y.csv` give the grid, `FGlob.csv` the load steps, and `F/` and `strain/` are each checked against them. A trim of `dataset.toml` cuts F and strain too. Datasets should be complete folders, with the program told what to use (the user's wish).
- The same command identifies from raw DIC displacements: the datasets with `data = "displacements"`, or any folder with `X.csv`, `Y.csv`, `Ux/`, `Uy/` and `FGlob.csv`, with a `dataset.toml` or given `--thickness`, `--youngs-modulus` and `--poisson-ratio`. Large deformation and local linear fits (`--method linear`) of sigma 2.65 points with all modes in time are the defaults, and the noise and a suitable width are reported; `--modes` and `--unloaded DIR` reduce noise. `--method gaussian` (implied by `--window` or `--smoothing none`) smooths and differences, in a centred window of sigma 2. Small strain uses ln V. Outline points without a neighbour along an axis are dropped and listed.

## Files

- Layout of prepared data: `X.csv`, `Y.csv`, `area.csv`, `FGlob.csv` and `strain/{c11,c22,c12}/<step>.csv`, the deformation gradient `F/{c11,c12,c21,c22}/` or both (`full_data` has both); `exact_linear` has `stress/` in the form of `strain/`. The `F` in `vonMises_exact_linear.mat` is an identity placeholder, so the export skips it.
- Data files are local only: git ignores everything in `data/` except `.gitkeep`. The public dataset has checksums and is on Zenodo; `scripts/dataset/download.py` checks them. The other datasets have neither.
- `scripts/export_data` produces the CSVs from the `.mat` files named in `INVENTORY.md` (ask the user for them): `uv run scripts/export_data/export_data.py <input.mat> <output-dir>`.
