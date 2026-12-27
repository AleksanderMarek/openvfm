# The datasets one by one

"The user" is the author of the project. Data of the studies (`dc04`, `dc04_w`, `dc04_double`, `hill_dn`, `yld2000_dn`, `paper_2017_linear`) are described in the `AGENTS.md` of the study which makes them, listed in [`studies/AGENTS.md`](../../../studies/AGENTS.md).

## Public

- `data/vfm_dataset_1.0`, from `python3 scripts/dataset/download.py`: von Mises (`von_mises/exact`, `von_mises/noisy`) and Yld2000-2D pulled at 30, 45 and 60 degrees (`yld2000/`), and with `--parts von_mises fe_models` the FE models for drawing the images. `scripts/dataset/dataset.md` is its README, with truth, settings, seeds and errors; `docs/agents/records/sensitivity-fields.md`, "Final data of the public dataset", has the measured noise.

## Older, from Abaqus and MatchID: not public, records only

**Records, not checks**: no test uses these older datasets, which are not public. `exact_linear` (E = 205000) and `full_data` (E = 200500) come from nu = 0.3, Y0 = 210 MPa, H = 1600 MPa.
- **`full_data` was made with E = 200500 MPa**, although the 2020 reports used 205000. On the FE displacements behind the images, with stress evaluated at the integration points of the Abaqus mesh, E = 200500 returns Y0 = 209.90, H = 1597.7 with 73 N² residual, against 208.94, 1644.2 and 39600 N² with 205000. From the DIC data the large-deformation fit with 200500 is 211.30, 1491.6; most of the missing H is the effect of spatial smoothing (`docs/lessons/smoothing-edges.md`). The datasets from the images and their displacements are configured with 200500; `--youngs-modulus 205000` compares with the reports.
- **Recorded results on `data/full_data`** (uniform virtual field, `--formulation small`, E by `--youngs-modulus`): E = 200000 gives Y0 = 211.44, H = 1244.0, sum of squared residuals 13480 N²; E = 205000 gives 210.67, 1280.7, 11722 N². H is biased low because the small-strain form ignores up to 5% strain. The large-deformation form, the default for this dataset, gives 210.600, 1524.92, 10292 N² with E = 205000 (without the factor J: 210.728, 1526.59, 9735 N²).
- `data/exact_linear`, the accuracy benchmark of the older records: exact FE strain, stress and force, small strain, from `vonMises_exact_linear.mat`. 102 x 183 grid, 13670 valid points, 50 load steps, ROI height 20.4 mm. The uniform virtual field gives Y0 = 209.974, H = 1598.58, sum of squared residuals 4.52 N². FE strain and FE stress disagree at 30 points on the notch edges (see `docs/agents/records/solver-accuracy.md`).
- `data/full_data`: von Mises, linear hardening, from `deformation_vonMises_linear_imageDef.mat` (synthetic image deformation). 107 x 205 grid, 16896 valid points, 50 load steps.
- `data/full_data_displacement`: the raw DIC displacements behind `full_data` (`vonMises_linear_imageDef.mat`, untrimmed 110 x 208: `X.csv`, `Y.csv`, `Ux/`, `Uy/`, `FGlob.csv`). `src/strain/displacement.rs` computes F and the point areas from them and the 1.5 mm thickness (`specimen_fields`), so identification needs nothing from `full_data`.
- `data/image_clean`, `data/image_noise1pc`: displacements of the same points from the clean and noisy synthetic images, by `scripts/dic` (pyvale) with the MatchID settings, in the layout of `data/full_data_displacement`. The noise is one pattern fixed to the pixels of all images, so it hardly changes between load steps and understates the effect of camera noise. `scripts/dic/fe_displacements.py` gives the exact displacements of the FE model behind the images.
- `reference/reports` holds the 2020 MATLAB identification results for `data/full_data`, kept as a record: changes are judged by known ground truth, not by them.

## Older, from CalculiX

- `data/fe_hole_notches`, `data/fe_hole_notches_exact`: a second specimen (off-centre hole, two unequal notches) from CalculiX by `scripts/fe`, E = 200500, truth as above: exact displacements, and exact strain, F and stress. The exact set returns 210.06, 1605.6 (uniform). `scripts/fe/README.md` says how to install CalculiX, make other shapes and use Fortran UMATs; `scripts/fe/noise.py` adds the noise of DIC without images.
- `data/fe_ludwik`, `data/fe_ludwik_exact`: the same specimen with Ludwik hardening, Y0 = 174, K = 504, n = 0.51, E = 200000, on a coarse mesh. `cargo run --release -- fe_ludwik_exact --hardening ludwik` returns 174.25, 515.6, 0.5162 (uniform, large deformation), a flow curve within 0.5%. Listed in `datasets.toml`; `examples/` and `view` know linear hardening only.
- **"The demonstrator" in older records** is another specimen, 24 mm wide, with ideal and with realistic images (`data/demonstrator*`, `examples/edge_study.rs`, `examples/load_steps.rs`). The last commit which makes it is aa64480.

## Measured

- `data/dn45`: a real 45 degree Hill48 test on DC04 steel, specimen DN-45-3 of the 2020 paper in `reference/papers`, large deformation, E = 200000, 21832 points x 37 steps, true parameters unknown, so not in `datasets.toml`. `cargo run --release --example hill48 -- real` fits it. Total sensitivity fields with Ludwik hardening agree with the published fit within 5.1%; incremental fields fail there, as the paper reports (see `docs/agents/records/hill48.md`).
