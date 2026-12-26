# The demonstrator: runs and times

One virtual test from FE to the flow curve, made by one command. **The present results are in [`demonstrator.md`](../../demonstrator.md)**, whose numbers come from the run itself. This is how they came about.

**Two specimens.** Since 2026-12-26 (#69) the test is `von_mises` of the public dataset, 45 mm wide. The sections of 2026-12-23 and 24, and all other records which say "demonstrator", are about the first one, 24 mm wide. Commit aa64480 is the last whose `run.py` makes it (`--realistic` for its realistic images, `--repeat`; its `real_images.json` has the statistics of the photographs). `data/demonstrator_realistic`, `data/demonstrator_bench_t6` and `data/demonstrator_bench_t16`, which `examples/edge_study.rs` and `examples/load_steps.rs` read, come from there:

```sh
git worktree add ../openvfm-aa64480 aa64480 && cd ../openvfm-aa64480
CCX=$CCX uv run --project scripts/demonstrator scripts/demonstrator/run.py --realistic --output data/demonstrator_realistic
CCX=$CCX uv run --project scripts/demonstrator scripts/demonstrator/run.py --output data/demonstrator_bench_t6
```

## The public von Mises test, 2026-12-26

26347 points x 50 steps, 11827 N, Ludwik 174 / 504 / 0.51, realistic images, five noise seeds with 10 unloaded pairs each, linear fit of sigma 2.65, bending kept (the published fields have no `Uz`). Limits and expectations are in `settings.toml`, commit a157ae2, before the first fit. Errors are RMS of the flow curve in % from p = 0.001 to 0.18, the definition of the dataset, not the largest error as below.

| | Uniform | SBVFs |
|---|---|---|
| Exact F | 0.026 | 0.021 |
| Exact displacements | 0.534 | 0.368 |
| DIC, no noise | 0.517 | 0.369 |
| DIC, seeds 1 to 5 | 0.498, 0.477, 0.595, 0.649, 0.388 | 0.336, 0.344, 0.369, 0.391, 0.269 |
| Unloaded images subtracted, seeds 1 to 5 | 0.469, 0.336, 0.630, 0.631, 0.357 | 0.338, 0.317, 0.381, 0.391, 0.274 |
| Largest RMS between two seeds | 0.779 | 0.209 |
| Sigma 1, exact displacements / seed 1 | 0.152 / 2.063 | 0.152 / 1.116 |

- **Published results reproduced.** `Ux` and `Uy` of seed 1 equal those of the dataset in all 7 digits, F after the fit within 5e-7, and the errors are 0.498 and 0.336 (published 0.50 and 0.34; exact 0.03 and 0.02).
- **All 6 limits met, 11 of 12 expectations and 7 of 7 predictions for wrong inputs right.** The miss: seeds agree within 0.78% with the uniform field, where 0.4% was expected.
- **Subtracting the unloaded images** changes single seeds by up to 0.14 points, in both directions.
- **Removing bending** (order 3) changes no error by more than 0.004 points.
- **Rows beyond the region**: without the 8 rows at each end, strain 22 in the end rows is wrong by 1002e-6 instead of 54e-6 RMS, but the flow curve only changes from 0.534 to 0.563 (uniform) and 0.368 to 0.412.

### The same run without vibration

`--set noise.vibration=0`, everything else the same, camera noise included. It explains the miss.

| | Vibration 0.02 pixels | None |
|---|---|---|
| Largest RMS between two seeds, uniform / SBVFs, % | 0.779 / 0.209 | 0.114 / 0.012 |
| Errors of the seeds, uniform, % | 0.39 to 0.65 | 0.39 to 0.50 |
| Errors of the seeds, SBVFs, % | 0.27 to 0.39 | 0.337 to 0.344 |
| Residual of the uniform field, N RMS | 28 to 40 | 4.9 to 5.3 |
| Even false strain 22 of an image, 1e-6 RMS | 6.7 | 0.37 |
| Scatter of U and V without even motion, pixels | 0.0103, 0.0110 | 0.0103, 0.0110 |

- **The even false strain times the elastic stiffness gives the residual**: 196 N against 201 N at step 2 of seed 1, and the changes from step to step correlate by 0.90 to 0.97.
- `--vibration` moves the two cameras independently, twice the relative motion of the photographs ([realistic-images.md](realistic-images.md)), so it overstates this scatter.

```sh
python3 scripts/dataset/download.py --parts von_mises fe_models
uv run --project scripts/demonstrator scripts/demonstrator/run.py
uv run --project scripts/demonstrator scripts/demonstrator/run.py --set noise.vibration=0 --output data/demonstrator_still
```

**Times**, Ryzen 9 7950X, 16 cores, 32 threads, Rust 1.100.1, machine otherwise idle, one run from an empty folder: images 1.6 minutes (16 threads), DIC 10.1 (6 runs at once, one thread and about 3 GB each), fits 1.6, with build check and report 14.2. `--quick` 0.9, a `--quick` run with a new FE model 1.9. One identification from (300, 1000, 0.6), 16 threads, minimum / median of 10, without loading and F: 7.2 / 7.5 ms uniform, 63 / 66 ms SBVFs. A second run from an empty folder gave every parameter and every error of DIC again, bit for bit.

Data: `data/demonstrator`, `data/demonstrator_still`. Public dataset 1.0.

## The demonstrator, 2026-12-23

Specimen, tolerances and predictions were committed before the first identification. Two unequal elliptical notches, 12540 points x 28 steps, 6217 N, Ludwik with Y0 = 174, K = 504, n = 0.51, stereo images with the noise of the Manta camera, bending kept in.

| Largest error of the flow curve, % | Uniform | Total | Tolerance |
|---|---|---|---|
| Exact F | 0.07 | 0.12 | 0.5 |
| Exact displacements, default fit | **1.63** | 0.75 | 1.0 |
| Stereo DIC, no noise | **1.53** | 0.76 | 1.5 |
| Stereo DIC, camera noise, worst of 3 | 1.34 | 0.73 | 2.0 |

- **21 of 24 tolerances met.** Missed: the two in bold (the second is marginal: 1.51% in a second run) and the strain itself, 716e-6 RMS against 500e-6. With realistic images 16 of 24.
- **The error enters in the plane fit from displacements to strain**, near the outline, not in DIC and not by noise.
- **A narrower fit is no cure**: `--smoothing 1` on exact displacements gives 0.33% (uniform) and 0.14% (total), but with noise it biases Y0 to 190 and 184 MPa.
- Two predictions of deliberate faults were wrong. Force x 1.05 raises the curve by 4.9 to 6.4%, not evenly by 5%, as E is held. The small strain formulation lowers it by 6.9% at p = 0.098, not 9.4%, and leaves almost no residual in the uniform field.
- CalculiX failed on Ludwik tables of more than 200 rows (n below about 0.48 at K = 504), and with plastic strains of 1e-23 in them the force at first yield was 1.6 times too high. `fe.py` writes at most 200 rows and starts at 1e-12.

**Changed since, by the user on 2026-12-24**: only the flow curve from exact F keeps a limit (0.5%). The others, and the one on the spread between seeds, were removed with the results known, because the data are noisy and a limit makes sense only on F directly from FE. The document was then made again with bending of order 3 removed: 1.36 / 0.74% for the worst seed, 11 of 12 tolerances met, the strain is still missed; 8 of 12 with realistic images.

## The demonstrator on a Ryzen 9 7950X, 2026-12-24

16 cores, 32 threads, Rust 1.97, machine otherwise idle, single runs of the whole chain in minutes:

| Stage | i5-1135G7, 6 threads | 7950X, 6 threads | 7950X, 16 threads |
|---|---|---|---|
| FE | 3.2 | 1.28 | 1.10 |
| Images | 1.3 | 0.48 | 0.28 |
| DIC | 4.3 | 1.60 | 0.87 |
| Fits | 0.6 | 0.28 | 0.27 |
| **Total, with build check and report** | **9.7** | **3.8** | **2.7** |

`--quick` takes 1.0 minutes there and 2.5 on the laptop.

The solver alone, exact F of the demonstrator, large deformation, minimum / median in ms of 30 runs (10 for total fields), loading and preparation excluded:

| Fit | 1 thread | 4 threads | 8 threads | 16 threads |
|---|---|---|---|---|
| Linear, uniform, from (120, 500), 6 evaluations | 9.65 / 9.66 | 2.57 / 2.62 | 1.38 / 1.49 | 0.95 / 1.18 |
| Ludwik, uniform, from (300, 1000, 0.6), 8 evaluations | 40.7 / 40.7 | 10.6 / 10.8 | 5.82 / 6.08 | 3.60 / 3.81 |
| Ludwik, total, from (300, 1000, 0.6), 11 + 5 updates | 199 / 201 | 53.9 / 54.4 | not run | 22.6 / 23.6 |

F and areas from the displacements of seed 1, default fit: 10.3 / 10.5 on 1 thread, 3.35 / 3.61 on 4, 2.18 / 2.54 on 8.

```sh
uv run --project scripts/demonstrator scripts/demonstrator/run.py --output data/demonstrator_bench_t6
uv run --project scripts/demonstrator scripts/demonstrator/run.py --set run.threads=16 --output data/demonstrator_bench_t16
cargo run --release -- data/demonstrator_bench_t6/fe/exact --youngs-modulus 200000 --poisson-ratio 0.3 --hardening ludwik --threads 4 --repeats 30
```
