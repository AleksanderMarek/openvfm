# VFM in Rust

A Virtual Fields Method (VFM) solver that identifies constitutive parameters from full-field strain and force data. The goal is **runtime**: find out how fast agents can make stress reconstruction and parameter identification, on CPU first and GPU later, without losing accuracy.

The user has a PhD in VFM and wrote the MATLAB original. Speak to them as a domain expert. They read results and decisions more than code, so report numbers, trade-offs and surprises.

## Orchestrator and subagents

- The user talks to the **orchestrator** (the main session). It investigates, decides scope with the user, writes briefs, verifies results and reports.
- **Subagents implement every feature in full**: code, tests and measurements. Use `opus` for numerical kernels, solver maths and GPU work; use `sonnet` for well-specified plumbing, tooling and refactors.
- A brief states the goal, the files owned, the acceptance criteria and the known facts. Agents running at the same time own disjoint files.
- The orchestrator reruns the tests and headline benchmark itself before reporting a feature as done.
- Subagents work in their own git worktree and commit to its branch. The orchestrator verifies, merges to `master`, pushes directly (no pull requests while the user works alone) and closes the ticket.
- If you were given a brief, you are a subagent: implement it yourself.

## Core and studies

This repository is a **general VFM module**: `src/`, its tests, and the tools in `scripts/`. `studies/` holds questions about one material, specimen or paper (DC04, specimen shapes, cruciforms).

- **Studies use the core, never the other way round.** Nothing in `src/` or its unit tests may depend on a study, its data or its parameters.
- What a study teaches enters the core as a general feature or as a guideline in `docs/data-preparation.md`, not as a finding about that material.
- Results of a study go to its own `log.md`. For the solver and its tools, a new measurement goes to `docs/agents/records`, its lesson to `docs/lessons`.
- Tickets carry the label `core` or `study`. Core comes first unless the user says otherwise. Do not start a new study without asking.
- Before work on a study, read `studies/AGENTS.md`.

## Correctness gate

A speedup counts only when these hold:

- **Ground truth**: both datasets below come from nu = 0.3, Y0 = 210 MPa, H = 1600 MPa; `exact_linear` from E = 205000 MPa, `full_data` from 200500 MPa (next point).
- **`full_data` was made with E = 200500 MPa**, although the 2020 reports used 205000. On the FE displacements behind the images, with stress evaluated at the integration points of the Abaqus mesh, E = 200500 returns Y0 = 209.90, H = 1597.7 with 73 N² residual, against 208.94, 1644.2 and 39600 N² with 205000. From the DIC data the large-deformation fit with 200500 is 211.30, 1491.6; most of the missing H is the effect of spatial smoothing (`docs/lessons/smoothing-edges.md`). The datasets from the images and their displacements are configured with 200500; `--youngs-modulus 205000` compares with the reports.
- **Synthetic recovery**: forces generated from known parameters are recovered from several starting points.
- **Regression on `data/full_data`** (uniform virtual field, `--formulation small`, E by `--youngs-modulus`): E = 200000 gives Y0 = 211.44, H = 1244.0, sum of squared residuals 13480 N²; E = 205000 gives 210.67, 1280.7, 11722 N². These check the code; H is biased low because the small-strain form ignores up to 5% strain. The large-deformation form, the default for this dataset, gives 210.600, 1524.92, 10292 N² with E = 205000 (without the factor J: 210.728, 1526.59, 9735 N²).
- **Stress agreement**: fast kernels are compared pointwise with the scalar reference, `VMPlasticity`, and the maximum error is reported.

Report timings as the minimum and median of repeated release-mode runs, with file loading separate, and record them: a new measurement goes to `docs/agents/records`, its lesson to `docs/lessons`.

## Conventions

**`docs/architecture.md` is the map of the program**: the reference and the fast implementation, the way of the data, the layout of `src/`. Change it when code moves.

**Read `docs/data-preparation.md` before you change how measured data become strain.**

**DIC terms and settings follow the iDICs Good Practices Guide**, edition 2: `docs/literature/idics-2025-good-practices-guide.md`. Say "step size" for DIC and "load step" for time; `--smoothing` is a sigma, not a window size.

**Read `docs/conventions.md` before you touch data, equations or results**: units, axes, shear, strain measures, frames, stress and virtual work, residuals, material angle, parameters, assumptions, and where MATLAB differs. `tests/conventions.rs` pins them. Change both together.

## Data

- `datasets.toml` lists the datasets with their location, E, nu and true parameters; `src/` names none, `src/io/datasets.rs` reads the file (`Datasets`, `Dataset::find`). `cargo run --release -- <dataset>` identifies one and reports accuracy and time (`--help` for options). The formulation defaults to large deformation if the dataset has an `F/` folder.
- A data folder can hold a `dataset.toml` with the same keys (`data` and `truth` optional, no `dir` or `origin`), so `cargo run --release -- <folder>` needs no options; options win. Unknown keys, missing values and a wrong law are errors.
- **Prepared data** are a folder with `strain/` or `F/` (`Layout::of`). `X.csv` and `Y.csv` give the grid, `FGlob.csv` the load steps, and each of the two is checked against them. Large deformation reads `F/` alone; small strain reads `strain/`, or takes ln V from `F/`. `F/` beside `Ux/` without `strain/` is read as displacements.
- **A folder of folders with data is several mechanical tests, fitted together** (`find_tests`), also for von Mises. What the `dataset.toml` of one leaves out comes from that of the folder above (E, nu, thickness, angle, truth). `material_angle` is there only, not in `datasets.toml`.
- The same command identifies from raw DIC displacements: the datasets with `data = "displacements"`, or any folder with `X.csv`, `Y.csv`, `Ux/`, `Uy/` and `FGlob.csv`, with a `dataset.toml` or given `--thickness`, `--youngs-modulus` and `--poisson-ratio`. Large deformation and local linear fits (`--method linear`) of sigma 2.65 points with all modes in time are the defaults, and the noise and a suitable width are reported; `--modes` and `--unloaded DIR` reduce noise. `--method gaussian` (implied by `--window` or `--smoothing none`) smooths and differences, in a centred window of sigma 2. Small strain uses ln V. Outline points without a neighbour along an axis are dropped and listed.
- `data/exact_linear`, the main accuracy benchmark: exact FE strain, stress and force, small strain, from `vonMises_exact_linear.mat`. 102 x 183 grid, 13670 valid points, 50 load steps, ROI height 20.4 mm. The uniform virtual field gives Y0 = 209.974, H = 1598.58, sum of squared residuals 4.52 N². FE strain and FE stress disagree at 30 points on the notch edges (see `docs/agents/records/solver-accuracy.md`).
- `data/full_data`: von Mises, linear hardening, from `deformation_vonMises_linear_imageDef.mat` (synthetic image deformation). 107 x 205 grid, 16896 valid points, 50 load steps.
- `data/dn45`: a real 45 degree Hill48 test on DC04 steel, specimen DN-45-3 of the 2020 paper in `reference/papers`, large deformation, E = 200000, 21832 points x 37 steps, true parameters unknown, so not in `datasets.toml`. `cargo run --release --example hill48 -- real` fits it. Total sensitivity fields with Ludwik hardening agree with the published fit within 5.1%; incremental fields fail there, as the paper reports (see `docs/agents/records/hill48.md`).
- Layout of prepared data: `X.csv`, `Y.csv`, `area.csv`, `FGlob.csv` and `strain/{c11,c22,c12}/<step>.csv`, the deformation gradient `F/{c11,c12,c21,c22}/` or both (`full_data` has both); `exact_linear` has `stress/` in the form of `strain/`. The `F` in `vonMises_exact_linear.mat` is an identity placeholder, so the export skips it.
- Data files are local only: git ignores everything in `data/` except `.gitkeep`. Manifests, checksums and remote hosting are deferred.
- `scripts/export_data` produces the CSVs from these `.mat` files (ask the user for them): `uv run scripts/export_data/export_data.py <input.mat> <output-dir>`.
- `data/full_data_displacement`: the raw DIC displacements behind `full_data` (`vonMises_linear_imageDef.mat`, untrimmed 110 x 208: `X.csv`, `Y.csv`, `Ux/`, `Uy/`, `FGlob.csv`). `src/strain/displacement.rs` computes F and the point areas from them and the 1.5 mm thickness (`specimen_fields`), so identification needs nothing from `full_data`.
- `data/image_clean`, `data/image_noise1pc`: displacements of the same points from the clean and noisy synthetic images, by `scripts/dic` (pyvale) with the MatchID settings, in the layout of `data/full_data_displacement`. The noise is one pattern fixed to the pixels of all images, so it hardly changes between load steps and understates the effect of camera noise. `scripts/dic/fe_displacements.py` gives the exact displacements of the FE model behind the images.
- `data/fe_hole_notches`, `data/fe_hole_notches_exact`: a second specimen (off-centre hole, two unequal notches) from CalculiX by `scripts/fe`, E = 200500, truth as above: exact displacements, and exact strain, F and stress. The exact set returns 210.06, 1605.6 (uniform). `scripts/fe/README.md` says how to install CalculiX, make other shapes and use Fortran UMATs; `scripts/fe/noise.py` adds the noise of DIC without images.
- `data/fe_ludwik`, `data/fe_ludwik_exact`: the same specimen with Ludwik hardening, Y0 = 174, K = 504, n = 0.51, E = 200000, on a coarse mesh. `cargo run --release -- fe_ludwik_exact --hardening ludwik` returns 174.25, 515.6, 0.5162 (uniform, large deformation), a flow curve within 0.5%. Listed in `datasets.toml`; `examples/` and `view` know linear hardening only.
- `scripts/dic/images.py` makes speckle images of either FE model with pyvale's rasteriser Riley, and `correlate.py --noise A B SEED` adds camera noise (variance A + B x grey level, assumed values) before DIC: the chain from FE to parameters without MatchID. The renderer adds no measurable error to that of DIC; commands and settings in `scripts/dic/README.md`, numbers in `docs/agents/records/riley-images.md`.
- **Never adjust a measured calibration** or any other measured value to make data look better (the user's rule). Report the error; if it is too large, call the data unusable.
- **Stereo DIC**: `scripts/dic/stereo_images.py` and `stereo_correlate.py`, two cameras calibrated from rendered targets, `Uz/` beside `Ux/` and `Uy/`. In-plane errors are no larger than in 2D, and motion out of plane adds none, whereas a shift of 0.5 mm towards the camera gives 2D DIC a false strain of 1.7e-3. Two rules: identify in axes which tilt with the sheet (the default; compare with `exact_level/`, not `exact/`), since a tilt of 0.4 degrees moves H by 60 MPa even with exact displacements; and keep points with less than 0.6 of their subset on the specimen out, since pyvale correlates the background too.
- **The demonstrator**: `scripts/demonstrator/run.py` makes `docs/demonstrator.md` with its figures and numbers, from FE to the flow curve; `--quick` is the smoke test of the whole chain. Change `template.md` there, not the document. Tolerances in `settings.toml` were set before the first identification: do not loosen those which are there to pass. Flow curves from smoothed or measured displacements, and their spread between noise seeds, have none by the user's decision: report the numbers. The only limit on a flow curve is from exact F.
- **Realistic images**: `--realistic` for `images.py` and `stereo_images.py` and `run.py --realistic` for the demonstrator, matched to static photographs of 2018 (`data/photos`, private: commit numbers only, never images). Use `--noise 0.41 0.0385 SEED --vibration 0.02` with them. Virtual DIC noise is then 83 to 91% of the real one (ideal images: 45%), but only 68 to 81% near edges, where real light fades. Judge methods against noise on these, not on the ideal images. `image_statistics.py` and `static_noise.py` measure real and virtual images alike.
- **Camera noise measured by the user**: Manta A = 0.504, B = 0.0155; Blackfly A = 0.111, B = 0.0111 (variance A + B x grey level, 8 bit, fitted to the curves in the user's `eq-net` repository). Prefer them to the assumed 0.065, 0.0255 of the older datasets.
- `cargo run --release --example view -- <dataset>` writes an HTML page of full-field maps to `target/view/` (options as for identification, see `examples/view.rs`). `src/io/report.rs` collects and stores the values, `examples/view/template.html` draws them.
- **From Python**: `python/` is the package `vfm_rust` (PyO3, NumPy arrays, no files), a crate which `cargo build` and `cargo test` in the root leave out. Use it for studies with many fits. `python/README.md` has an example, `python/against_command_line.py` checks that it gives the parameters of the command line; when the library changes, run both that and its tests.
- `scripts/stress_states/stress_states.py DATA --criterion ... --parameters ... --output FILE` draws the points of a test on the yield surface, as Fig. 26a of the 2020 paper, and gives the share of plastic work by kind of stress. For displacements or `F/`, measured ones included; stress comes from the solver at the given parameters.
- `reference/papers` holds the user's three papers on the method, with the published DC04 parameters in its `README.md`.
- `reference/reports` holds the 2020 MATLAB identification results for `data/full_data`; compare against them when changing the formulation or virtual fields.
- `reference/matlab` holds the original algorithms (without the Yld2000-2D routine, see its `README.md`): von Mises and Hill48 stress updates, deformation gradient, virtual mesh, sensitivity-based virtual fields, cost function.

## Formulation decisions

- **Large deformation is data preparation.** The solver receives strain increments in the material frame, and virtual work weights which are mapped through F and R once, so the stress update is the same as for small strain. `src/reference/kinematics.rs` is the readable reference, `src/fast/prepare.rs` the fast version; `Problem::small_strain` and `Problem::large_deformation` choose between the formulations.
- **Bending is removed by default** where there is a `Uz/` (`src/strain/bending.rs`, `--bending remove|remove:N|keep`): one polynomial in X and Y for W of each image, of order `Bending::DEFAULT_ORDER` = 3 (the user's choice; 2 to 4 are reasonable), do not replace it by local fits. It matters on real tests (35 to 215e-6 RMS of strain at the surface with order 4, less with 3) and costs a little on flat ones. See "Bending" in `docs/conventions.md` and "Bending removed" in `docs/agents/records/bending.md`. `studies/dc04/dc04.rs` keeps it in unless the route says `+4`.
- **Smoothing bias comes from edges.** A Gaussian average is biased wherever an edge cuts its window, so the command line fits planes by default (`local_fit::fitted_fields`, `LocalFit::linear(2.65)`, `Modes::All`); `specimen_fields` with `Smoothing` is the Gaussian. The filter in time (`--modes auto`) helps on the first specimen (independent image noise, sigma 2.7: H 1562 uniform, 1611 total, 1561 incremental, against 1395, 1467, 1270 with the Gaussian) but stays off, as it breaks incremental fields on the second. The Gaussian needs a trim of the loaded ends: untrimmed, `image_clean` loses 100 MPa of H, with the linear fit 6. `src/strain/local_fit.rs` has the rule for `sigma`, `src/strain/filter.rs` the fast filters behind both. `cargo run --release --example smoothing_study` compares methods; judge them on exact displacements too, since smoothing and noise bias cancel.
- **The local linear fit and its width are calibrated on one specimen.** On the second it still beats the Gaussian for uniform and total fields, but tight notches still bias Y0 by about -3% at the default width, even with exact displacements, and the automatic number of modes is too small for incremental fields (H +37%). See `docs/lessons/strain-fit.md` and `docs/lessons/smoothing-in-time.md`; with `--modes auto`, check incremental results against `--modes 12` and more.
- **`--method quadratic`** (`fitted_fields_at_edges`): local quadratics near edges, 1.5 times wider at outermost points. Largest flow curve error on exact displacements, uniform / total: 0.20 / 0.22% against 1.62 / 0.74% on the demonstrator, 1.82 / 1.80% against 2.98 / 2.84% at tight notches. Not the default: with noise at tight notches total fields are equal (1.81 against 1.78%) and incremental ones worse. The default is the user's decision; see "Free edges" in `docs/agents/records/free-edges.md`.
- **Corners where a notch meets a loaded end do the harm at edges.** `--ends N` removes N rows at each loaded end after the fit, `--method by-edge` fits quadratics at notches and planes elsewhere (no better than quadratics everywhere). `--method quadratic --ends 8` with total fields was no worse than the default in every judged synthetic case, but this was seen after the decision, and real tests do not support it (0.61 against 0.55% on `image_noise1pc`; on DC04 removed rows turn good fits into false minima); with the uniform field and noise removed rows can double the error. The default is unchanged. See `docs/lessons/strain-fit.md`.
- **Load steps**: refit with every second step left out; a change above 0.35% in stress or 0.035 in r, or fewer than 10 steps, means the result cannot be trusted. Not valid for incremental fields. The real DC04 tests fail it almost everywhere (5 of 38 fits pass), and twice the steps do not make repeats agree better: noise and a wrong model raise it as well. `--check-steps` of the command line does this (off by default, the user's decision; the numbers are guidance, not pass or fail; `src/strain/load_steps.rs`), `examples/load_steps.rs` is the study behind it. See `docs/lessons/load-steps.md`.
- **CalculiX has no true plane stress element.** Only `CPS8R` in a thin model with scaled force matches Abaqus S4R (0.06% in force); four-node elements are up to 1% too stiff after yield.
- **E and nu are fixed inputs to the plastic identification.** In practice they are identified separately, from elastic-only images or elastic unloading, not in the optimisation loop (the user's decision).
- **Virtual fields** are `VirtualGradient`s. `Problem::set_virtual_fields` replaces them without preparing the strain again.
- **Spurious elastic unloading** (`Unloading`, `--unloading none|hold|extrapolate|hold-until-yield`, default none): what to do where noise makes a yielding point elastic for a step. Holding the stress removes much of the bias from strong noise and gains 1 to 2% in H with the default smoothing. It is wrong for tests which really unload, and makes residuals jump. See `docs/lessons/elastic-unloading.md`; the default is the user's decision.
- **`--yield mises|hill48|yld2000`** on the command line, with every hardening law (`src/cli/materials.rs`; the default is von Mises). Hill48 and Yld2000-2D start from six points and report stress and r against angle before the parameters. Checked with the FE tests of `studies/anisotropy_fe` at 30, 45 and 60 degrees: the same parameters as its programs.
- **Von Mises in the fast path** is `FastModel<P>` with `P` one of `LinearHardeningParams` (own kernel, `src/fast/kernel.rs`), `LudwikParams`, `SwiftParams` (`src/fast/mises.rs`); `--hardening linear|ludwik|swift|voce`, default linear, with `--start`, `--lower` and `--upper` in the order of the parameters. Not Hill48 with tied yield stresses, which gives the same results more slowly (`docs/agents/records/ludwik-hardening.md`).
- **Voce** (`VoceParams`, Y0, Yinf, C) works with all three yield criteria. It needs Yinf >= Y0 and C > 0; while C p stays below 0.4 only (Yinf - Y0) C is determined, so use it where the flow curve bends. See `docs/agents/records/voce-hardening.md`.
- **One test determines the flow curve, not Y0, K and n**: K and n correlate by 0.99. Compare flow curves over the strains reached, not parameters.
- **Hill48 in the fast path** is `FastHill<L>` with parameters `HillParams<L>`, `L` one of `LinearHardeningParams`, `SwiftParams`, `LudwikParams`. `Problem::with_material_angle` turns strain and weights once, so the kernel never rotates. Give `identify_tests` and `identify_tests_with_sensitivity` bounds.
- **One uniform field does not determine Hill48.** Sensitivity-based fields do, from almost any start. That needs a model which holds: on the real DN-60 tests total fields end at false minima. Fields of an isotropic material which stay fixed (`studies/dc04/dc04.rs`) are as good for several tests together and scatter 1.6 times more on one; if the two kinds disagree by more than noise, suspect the model or the test ("DC04 again" in `studies/dc04/log.md`). Tests at several angles with the uniform field do too, apart from one false minimum with a large residual. Neither removes the bias from strain noise.
- **Synthetic tests on a borrowed strain field** use `Problem::set_balanced_stress`, because a force that balances the uniform field does not balance the others.
- **The stress sensitivity perturbation is a tuning parameter** (`dX`, 15% in MATLAB), kept as a finite perturbation. Its size sets how many points near the yield transition are activated in the virtual fields, especially with incremental sensitivity: too small leaves few points and residuals sensitive to noise, too large blurs where the information is encoded. The optimiser's Jacobian is separate and uses exact derivatives.
- **The scale of the residuals is a tuning parameter for incremental fields** (`scaling_fraction`, 30% as in the 2020 reports, 15% in the 2017 paper). With white noise it decides whether they beat the uniform field; total fields hardly react. See "Tables 2 and 3 of the 2017 paper" in `studies/paper_2017/log.md`, which also has the likely fault behind the paper's H at high noise.
- **Sensitivity-based virtual fields** (`SensitivityFields`, `Problem::identify_with_sensitivity`; `--fields total|incremental`). Fields and residual scales ARE recomputed during the identification: first at the start point, then, by default (`UpdateRule::SELECTIVE`), at the accepted parameters once the next step would change every parameter by less than 10%, a threshold divided by 3.1 at each update (`--update every`: after every accepted step). Between updates they are held, and the Jacobian treats them as constant. Only the `fixed` fields of `studies/dc04` are never updated. `src/vfs/mesh.rs` has the virtual mesh and projection, `src/fast/sensitivity.rs` the rest. `tests/sbvf_reference.py` is an independent Python version and writes the test fixtures. Large deformation projects all four components of P, small strain matches engineering shear, so the fields differ even at small strain. Expected at E = 205000 (`--youngs-modulus 205000` for `full_data`): `full_data` with large deformation, total 209.888 / 1547.76, incremental 208.453 / 1607.12 (MATLAB: 209.90 / 1547.32 and 208.49 / 1605.34); `full_data` with small strain, total 209.844 / 1301.19, incremental 208.301 / 1369.27 (MATLAB: 209.84 / 1301.37 and 208.33 / 1367.88); `exact_linear` 209.990 / 1599.96 and 210.007 / 1599.65.
- **The scalar reference of Hill48** is `src/constitutive/hill_plasticity.rs`.
- **Yld2000-2D in the fast path** is `Yld2000Params<L, A>` (law and `alpha_1..alpha_8`, `A` 6 or 8) and `Yld2000Rolling<L, A>` (law and `alpha_2..alpha_8`). A hardening law and all eight `alphas` are redundant by one: use `Yld2000Rolling`, whose law is the flow curve along the rolling direction, or hold the law with equal bounds. Written from the published equations. The user's MATLAB routine was based on a source by someone else with unknown licence: it is no longer in the repository, so do not bring it back from the history.
- **Judge Yld2000-2D by yield stress and r-value against angle, not by `alphas`**, some of which change together. A second set, `(2 a5, a6 / 2, a3 / 2, 2 a4)` in place of `(a3, a4, a5, a6)`, is exactly the same material. With exact data, total fields recover the material from one test at 45 degrees; the fit of `data/dn45` does not converge and is not established.
- **One Hill48 test with the uniform field determines about three parameter combinations**, of five (linear) or six (Swift), and has several minima. Do not read a small residual as identified parameters; `tests/published/hill.rs` has the numbers, and more in its ignored `study_*` tests.

## Tests

- **The core keeps few software tests** (the user's rule): small ones for reading data and settings, and one short fit for each yield criterion on the made-up specimen. No matrix of models and options. Full-scale checks of a model belong to `studies/`.
- **New tests need no `data/`**: use `common::Specimen` (`tests/common/mod.rs`), a notched specimen made from a formula, or a small fixture. All of `tests/fixtures` stays below 300 KB, and expected values come from an independent version, never from the Rust output.
- **Checks of published numbers** go in `tests/published`, through its `checks!` table, which skips and counts those without data. `VFM_REQUIRE_DATA=1 cargo test --release` makes missing data an error: use it where the datasets exist, or a skip can pass for a success.

## Constraints

- pyvale is a core dependency for making images and for DIC; speckle patterns come from the user's `speckle` library. See `docs/adr/0001-pyvale-for-images-and-dic.md`. Refer to pyvale as a project, not to its authors.
- Stable Rust. The development machine is an i5-1135G7 (4 cores, 8 threads, AVX-512) with Intel Iris Xe graphics and no CUDA.
- Library code returns `Result` for operations that can fail.
- Tracked files use repo-relative paths only.

## Agent skills

### Issue tracker

Issues and specs live as GitHub issues in `AleksanderMarek/vfm_rust`. See `docs/agents/issue-tracker.md`.

### Triage labels

The five default roles, with label names unchanged. See `docs/agents/triage-labels.md`.

### Documentation

Text which people read (README files, `docs/`, `studies/`, reports, diagrams) follows the skill `technical-docs` in `.claude/skills`. Read it before you write or change such text, and before you explain a result of a study to the user. Notes by agents for agents go to `docs/agents/`. Before work on a problem which has a page in `docs/open-problems/`, read the page: a new attempt needs a new idea and the user's agreement.

### Domain docs

Single-context: `GLOSSARY.md` and `docs/adr/` at the repo root, created when first needed. See `docs/agents/domain.md`.

`docs/literature` has notes on papers and what they mean for this project; read its `README.md` before choosing a method (derivatives, optimiser, virtual fields, noise, FEMU) or adding a material.
