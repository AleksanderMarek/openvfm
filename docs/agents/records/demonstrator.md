# The demonstrator: runs and times

One virtual test from FE to the flow curve, made by one command. **The present results are in [`demonstrator.md`](../../demonstrator.md)**, whose numbers come from the run itself. This is how they came about.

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
