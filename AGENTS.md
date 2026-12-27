# OpenVFM

A Virtual Fields Method (VFM) solver that identifies constitutive parameters from full-field strain and force data. The goal is **runtime**: find out how fast agents can make stress reconstruction and parameter identification, on CPU first and GPU later, without losing accuracy.

The user is the author of this project, has a PhD in VFM and wrote the MATLAB original. Speak to them as a domain expert. They read results and decisions more than code, so report numbers, trade-offs and surprises.

## Orchestrator and subagents

- The user talks to the **orchestrator** (the main session). It investigates, decides scope with the user, writes briefs, verifies results and reports.
- **Subagents implement every feature in full**: code, tests and measurements. Use `opus` for numerical kernels, solver maths and GPU work; use `sonnet` for well-specified plumbing, tooling and refactors.
- A brief states the goal, the files owned, the acceptance criteria and the known facts. Agents running at the same time own disjoint files.
- The orchestrator reruns the tests and headline benchmark itself before reporting a feature as done.
- Subagents work in their own git worktree and commit to its branch. The orchestrator verifies, merges to `master`, pushes directly and closes the ticket. **Studies, and changes to their conclusions, go through a pull request** which the author reviews and merges.
- **A newer decision of the author replaces the text of a ticket**, and the ticket is corrected at once. Search the issues, their comments and `docs/history.md` for a decision before you ask or propose something again.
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

- `VFM_REQUIRE_DATA=1 cargo test --release --test public` passes on the public dataset (`data/vfm_dataset_1.0`, from `python3 scripts/dataset/download.py`). Its truth is E = 200000 MPa, nu = 0.3 and, for von Mises, Ludwik hardening with Y0 = 174, K = 504, n = 0.51.
- **Ground truth**: exact strain gives the true flow curve within 0.2% (uniform and total fields; now 0.06 and 0.10%) and 0.5% (incremental; now 0.19%).
- **Virtual fields**: on exact data almost any field gives the true parameters, so SBVFs are compared pointwise with the independent Python version (`tests/sbvf_reference.py`, `tests/hill_sbvf_reference.py`), for small strain, large deformation and Hill48.
- **Stress agreement**: fast kernels are compared pointwise with the scalar references, and the maximum error is reported.
- **Synthetic recovery**: forces generated from known parameters are recovered from several starting points.
- **Noisy data** are compared with our published numbers only, without a limit on accuracy.

Report timings as the minimum and median of repeated release-mode runs, with file loading separate, and record them: a new measurement goes to `docs/agents/records`, its lesson to `docs/lessons`.

## Hard rules

- **The public dataset is the only data which tests use**, beside data made in code. Never change a published version of it.
- **Software tests stay few and small.** Expected values come from an independent version, never from the Rust output.
- **Never adjust a measured calibration** or any other measured value to make data look better (the user's rule). Report the error; if it is too large, call the data unusable.
- **No limits on results from noisy data**: report sizes and scatter. Limits are for exact F only, and neither limits nor expectations change after the first fit.
- **Defaults are the author's decision** where `docs/agents/formulation.md` says so. Bring evidence and ask.
- **E and nu are fixed inputs** of the plastic identification, never part of the optimisation loop.
- **`data/photos` is private**: commit numbers only, never images. Data files are not in git.
- **The author's MATLAB routine for Yld2000-2D** had an unknown licence and was removed: do not bring it back from the history.

## Conventions

**`docs/architecture.md` is the map of the program**: the reference and the fast implementation, the way of the data, the layout of `src/`. Change it when code moves.

**Read `docs/data-preparation.md` before you change how measured data become strain.**

**DIC terms and settings follow the iDICs Good Practices Guide**, edition 2: `docs/literature/idics-2025-good-practices-guide.md`. Say "step size" for DIC and "load step" for time; `--smoothing` is a sigma, not a window size.

**Read `docs/conventions.md` before you touch data, equations or results**: units, axes, shear, strain measures, frames, stress and virtual work, residuals, material angle, parameters, assumptions, and where MATLAB differs. `tests/conventions.rs` pins them. Change both together.

## Constraints

- pyvale is a core dependency for making images and for DIC; speckle patterns come from the user's `speckle` library. See `docs/adr/0001-pyvale-for-images-and-dic.md`. Refer to pyvale as a project, not to its authors.
- Stable Rust. Two development machines: a laptop with an i5-1135G7 (4 cores, 8 threads, AVX-512) without CUDA, and a desktop with a Ryzen 9 7950X (16 cores, 32 threads, AVX-512) and an RTX 4090. Name the machine with every timing.
- Library code returns `Result` for operations that can fail.
- Tracked files use repo-relative paths only.

## What to read when

| Before you | Read |
|---|---|
| use, choose or make data | skill `datasets` |
| make an FE model, images, noise or a dataset | skill `virtual-test` |
| report numbers or a conclusion, or change a default | skill `judge-results` |
| finish a study, or make slides or a video of one | skill `study-overview` |
| write or change text for people, or explain a result of a study to the user | skill `technical-docs` |
| change the solver, the strain fit, virtual fields, a material or a default | `docs/agents/formulation.md`, the group you touch |
| write or change software tests or the checks of the public dataset | `docs/agents/testing.md` |
| look for maps of results, the Python package, yield surface plots, papers or the MATLAB code | `docs/agents/tools.md` |
| work on a problem with a page in `docs/open-problems/` | that page: a new attempt needs a new idea and the user's agreement |
| choose a method (derivatives, optimiser, virtual fields, noise, FEMU) or add a material | `docs/literature/README.md` |
| use the issue tracker, or its labels | `docs/agents/issue-tracker.md`, `docs/agents/triage-labels.md` |

Text which people read is in README files, `docs/`, `studies/`, reports and diagrams. Notes by agents for agents go to `docs/agents/`.

Issues and specs live as GitHub issues in `AleksanderMarek/openvfm`; the five default triage roles have their label names unchanged. Domain docs are single-context: `GLOSSARY.md` and `docs/adr/` at the repo root, created when first needed, see `docs/agents/domain.md`.
