# Performance log

Machine: i5-1135G7, 4 cores / 8 threads. Data: `data/full_data` (16896 points x 50 steps).

| Date | Version | Stress reconstruction | Identification (Y0, H) | Result |
|---|---|---|---|---|
| 2026-12-22 | Original | 165 ms (single run) | 9.86 s (single run) | Y0 = 208.54, H = 1476.55, SSR 197802: wrong, Jacobian step below f64 resolution |
| 2026-12-22 | Fixed optimiser, same scalar stress code | 159 ms (mean of 16) | 2.59 s min, 2.63 s median (5 runs) | Y0 = 211.44, H = 1244.03, SSR 13480; 16 stress evaluations |
| 2026-12-22 | `src/fast`, 1 thread, AVX-512 | 3.08 ms min, 3.22 ms median | 18.4 ms min, 18.7 ms median | Same parameters; 3 evaluations of forces and Jacobian |
| 2026-12-22 | `src/fast`, 4 threads (stress) / 8 threads (identification) | 1.24 ms min, 1.46 ms median | 4.58 ms min, 4.80 ms median | Same parameters |

Identification times start from (210, 1600). From (120, 500) and (350, 4000) the fast version needs 5 evaluations: 7.5 to 7.8 ms minimum on 8 threads. Loading the CSVs (about 150 ms) and packing the strain (about 6 ms) are excluded. Reproduce with `cargo run --release --example bench_fast -- quick`.

### Per dataset, with E = 205000

2026-12-22, `cargo run --release -- <dataset> --threads <n> --repeats 50`. Times are minimum / median in ms.

| Dataset | Threads | Load | Prepare | From (210, 1600) | From (120, 500) | From (350, 4000) |
|---|---|---|---|---|---|---|
| `exact_linear` | 1 | 98.8 / 100.4 | 16.6 / 17.6 | 9.12 / 9.47 | 24.1 / 24.3 | 23.4 / 23.6 |
| `exact_linear` | 4 | 29.1 / 31.5 | 19.2 / 21.2 | 2.58 / 2.93 | 7.04 / 8.51 | 6.88 / 7.28 |
| `exact_linear` | 8 | 28.8 / 30.4 | 19.6 / 21.1 | 1.93 / 2.36 | 5.95 / 6.36 | 5.83 / 6.86 |
| `full_data` | 1 | 121.1 / 126.1 | 16.9 / 17.3 | 18.9 / 19.4 | 32.6 / 32.9 | 32.0 / 32.3 |
| `full_data` | 4 | 34.7 / 38.8 | 24.7 / 25.4 | 5.02 / 5.79 | 9.64 / 10.2 | 9.28 / 9.64 |
| `full_data` | 8 | 35.4 / 37.2 | 25.2 / 25.9 | 4.02 / 4.95 | 8.09 / 8.42 | 7.97 / 8.31 |

- `exact_linear` gives Y0 = 209.974, H = 1598.58, SSR 4.52 N²; `full_data` gives Y0 = 210.671, H = 1280.67, SSR 11722.09 N².
- Evaluations from the three starts: 2, 5, 5 for `exact_linear` and 3, 5, 5 for `full_data`. (210, 1600) is the true parameter set, so the other starts are the fair benchmark.
- Load reads the strain files in parallel, with file contents already in the OS cache. Prepare computes strain increments, builds the virtual field and packs both; it is single-threaded.
- The scalar reference takes 3.22 s on `exact_linear` from (120, 500) (single run, `--scalar`).

### Large deformation and parallel preparation

2026-12-22, E = 205000, same command with `--repeats 30` and `--formulation`, a pause before each run. Minimum / median in ms. A browser and an editor were open.

| Dataset, formulation | Threads | Load | Prepare | From (210, 1600) | From (120, 500) | From (350, 4000) |
|---|---|---|---|---|---|---|
| `full_data`, large | 1 | 273 / 275 | 27.5 / 28.2 | 20.8 / 21.3 | 35.5 / 35.9 | 34.9 / 35.2 |
| `full_data`, large | 4 | 77.3 / 85.5 | 11.8 / 15.8 | 5.47 / 6.61 | 10.7 / 11.0 | 10.4 / 10.8 |
| `full_data`, large | 8 | 77.6 / 82.6 | 11.0 / 16.5 | 4.49 / 5.50 | 9.07 / 9.33 | 8.85 / 9.08 |
| `full_data`, small | 1 | 121 / 124 | 6.03 / 6.16 | 19.3 / 19.8 | 33.1 / 33.4 | 32.5 / 32.7 |
| `full_data`, small | 4 | 34.1 / 37.5 | 3.06 / 3.20 | 5.84 / 5.98 | 9.86 / 9.99 | 9.53 / 9.79 |
| `full_data`, small | 8 | 31.6 / 36.8 | 2.86 / 2.92 | 4.17 / 5.00 | 8.32 / 8.76 | 7.85 / 8.19 |
| `exact_linear`, small | 1 | 99.1 / 102 | 5.01 / 5.06 | 9.46 / 9.91 | 25.2 / 25.3 | 24.5 / 24.7 |
| `exact_linear`, small | 4 | 28.9 / 32.2 | 2.32 / 2.48 | 2.69 / 3.02 | 7.48 / 7.74 | 7.25 / 7.68 |
| `exact_linear`, small | 8 | 26.5 / 29.5 | 2.37 / 2.52 | 2.12 / 2.57 | 6.21 / 6.52 | 6.11 / 6.36 |

- Small-strain preparation was 17 ms (1 thread) and 24 ms (8 threads) before. Large deformation also reads the strain CSVs, which it does not use, plus four components of F.
- The scalar reference takes 4.28 s for large deformation from (120, 500) (single run).
- Sustained load on 4 or 8 threads makes the processor throttle: the same run then takes 10 to 15 ms instead of 7 to 8. Compare versions with pauses, in alternation.
- Problems with constant weights and no J, before and after the change, from (120, 500), 12 alternating runs each. Minimum over all runs / median of the run medians: 1 thread 30.55 / 31.85 before, 30.62 / 31.68 after; 4 threads 8.45 / 12.2 and 8.45 / 12.4; 8 threads 6.65 / 15.7 and 6.60 / 15.5. No measurable difference (medians on 4 and 8 threads are throttled).

One evaluation (work and Jacobian) and the replacement of virtual fields on `full_data`, from `bench_fast -- quick`:

| Threads | Constant weights | Time-varying weights | Large (varying, with J) | Large, 3 fields | Replace 1 field | Replace 3 fields | Prepare, large |
|---|---|---|---|---|---|---|---|
| 1 | 6.47 / 6.57 | 6.59 / 6.69 | 7.02 / 7.12 | 8.82 / 9.02 | 8.00 / 8.11 | 21.7 / 21.9 | 29.6 / 30.3 |
| 4 | 1.94 / 2.01 | 1.97 / 2.06 | 2.05 / 2.25 | 2.65 / 2.81 | 2.49 / 2.66 | 6.91 / 7.20 | 7.38 / 7.84 |
| 8 | 1.63 / 1.75 | 1.70 / 1.80 | 1.78 / 1.92 | 2.28 / 2.46 | 2.42 / 2.55 | 6.64 / 6.95 | 7.47 / 7.86 |

- Time-varying weights cost 2 to 4%, and the factor J another 4 to 7%.
- Replaced fields vary in time here. A field costs about 1.5 evaluations to replace, mostly reading the gradient grids.

## Findings from the fast CPU version

- Single-thread gains: a new return-mapping formulation 6.5x, AVX-512 6.5x, contiguous memory layout 1.14x, removing dynamic dispatch 1.02x. The Newton solve was the bottleneck, not the memory layout.
- Maximum stress difference from the scalar reference: 1.8e-5 MPa, mostly from storing strain increments as f32. Arithmetic is f64.
- All-f32 arithmetic was about 1.4 to 1.7x faster with 1.9e-4 MPa error, but identification failed its convergence test from (120, 500). Using f32 early and f64 to finish is untested.
- Limit: linear hardening only.

## Large deformation against the reference

- ln V and R computed from F match the strain and `Rmatdef` in the .mat file to 1.4e-15.
- Internal work from `src/fast` differs from the scalar reference by at most 1.3e-9 of its peak, for a uniform and for a general time-varying field.
- An independent Python prototype gave SSR 9725 instead of 9735 N² (J = 1), and force ratios up to 1e-5 lower. The CSV area, rounded to six decimals, is 3e-6 larger in total than the area in the .mat file; this probably explains the difference but was not tested.

## Accuracy on the exact FE dataset

At the true parameters, `src/fast` differs from the FE stress by (s11, s22, s12) = (0.27, 0.61, 0.43) MPa RMS and (26.6, 87.4, 44.5) MPa maximum. It differs from the scalar reference by at most 1.0e-5 MPa there.

- All errors above 5 MPa come from 30 of the 13670 points, each in the outermost cell on the curved notch edges. Without them the maximum is 4.6 MPa and the RMS is (0.13, 0.11, 0.06) MPa.
- At these points the FE strain and FE stress disagree with each other: at the worst one, elastic strain computed from the FE stress leaves 0.78e-3 equivalent strain unexplained, while the FE stress never exceeds 139 MPa (yield is 210).
- How the FE results were put on the grid is not recorded in the file, so the cause is not established.
