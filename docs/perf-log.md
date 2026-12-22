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

## Findings from the fast CPU version

- Single-thread gains: a new return-mapping formulation 6.5x, AVX-512 6.5x, contiguous memory layout 1.14x, removing dynamic dispatch 1.02x. The Newton solve was the bottleneck, not the memory layout.
- Maximum stress difference from the scalar reference: 1.8e-5 MPa, mostly from storing strain increments as f32. Arithmetic is f64.
- All-f32 arithmetic was about 1.4 to 1.7x faster with 1.9e-4 MPa error, but identification failed its convergence test from (120, 500). Using f32 early and f64 to finish is untested.
- Limits: linear hardening only, and virtual strain fields must be constant in time.

## Accuracy on the exact FE dataset

At the true parameters, `src/fast` differs from the FE stress by (s11, s22, s12) = (0.27, 0.61, 0.43) MPa RMS and (26.6, 87.4, 44.5) MPa maximum. It differs from the scalar reference by at most 1.0e-5 MPa there.

- All errors above 5 MPa come from 30 of the 13670 points, each in the outermost cell on the curved notch edges. Without them the maximum is 4.6 MPa and the RMS is (0.13, 0.11, 0.06) MPa.
- At these points the FE strain and FE stress disagree with each other: at the worst one, elastic strain computed from the FE stress leaves 0.78e-3 equivalent strain unexplained, while the FE stress never exceeds 139 MPa (yield is 210).
- How the FE results were put on the grid is not recorded in the file, so the cause is not established.
