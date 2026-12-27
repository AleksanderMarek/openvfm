---
name: datasets
description: Choose, read or make test data for the solver. Use before you run an identification, a test, a study or a timing on a dataset, set up a data folder, or export, simulate or correlate new data.
---

# Data for the solver

`ls data` first: except for the public dataset, data are not in git and each computer has only some of them. Never replace a missing dataset by another one without saying so.

## Choose

| Question | Data |
|---|---|
| Anything which a software test, a README or a user repeats | the public dataset, `data/vfm_dataset_1.0`; the only data for tests |
| Is the solver correct? | exact F: `von_mises/exact` of the public dataset; for linear hardening `fe_hole_notches_exact` |
| Is a strain fit or a filter good? | exact displacements **and** realistic noise with several seeds, on two specimens: the public one and `fe_hole_notches` (tight notches) |
| Does it stand real noise? | simulated data with a chosen noise level, see `virtual-test`; then the measured DC04 tests, whose parameters are unknown |
| Anisotropy with a known answer | `yld2000/` of the public dataset; `hill_dn`, `yld2000_dn` (`studies/anisotropy_fe/AGENTS.md`) |
| Comparison with the 2020 reports or older records | `full_data`, `exact_linear` and the image datasets |

## Traps

- **E differs between datasets.** The older image datasets are made with 200500 MPa, although the reports used 205000. A wrong E still fits.
- **`image_noise1pc` understates noise**: one pattern is fixed to all images.
- **A folder can hold displacements, F and strain.** The program chooses by the rules in INPUT.md. Say what you want with `--from`.
- **"The demonstrator" means two specimens**, before and after 2026-12-26.
- **An old local folder can hold data made before a repair.** Look at its date and rerun the unchanged method before you blame the change you study.
- **The public dataset has less noise than a good real test**, see the table in the skill `judge-results`.
- The hard rules of `AGENTS.md` on calibrations, photographs and published versions apply.

## Read on

- [INPUT.md](INPUT.md): files of a data folder, `dataset.toml`, how the program chooses its input, several tests in one fit. Read it before you set up a folder.
- [INVENTORY.md](INVENTORY.md): each dataset with origin, grid, truth and recorded results. Read the entry of a dataset before you use it.
- `studies/<study>/AGENTS.md`: the data which a study makes, the measured DC04 tests included. Read the entry of a dataset before you use it.
- [SIMULATE.md](SIMULATE.md): FE models, speckle images, stereo DIC, camera noise, the demonstrator. Read it before you make data.
