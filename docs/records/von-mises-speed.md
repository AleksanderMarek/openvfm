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

### Sensitivity-based virtual fields, small strain

2026-12-22, E = 205000, mesh 10 x 10, dX = 0.15, `cargo run --release -- <dataset> --fields <f> --update <u> --threads <n> --repeats 12`. Minimum / median in ms, then evaluations + field updates, which do not depend on threads. Another agent, a browser and an editor shared the machine, so medians on 4 and 8 threads may be high.

| Dataset, fields, update | From (120, 500), 1 thread | 4 threads | 8 threads | Work | From (350, 4000), 8 threads | Work |
|---|---|---|---|---|---|---|
| `exact_linear`, total, every | 121 / 122 | 41.0 / 43.8 | 38.2 / 38.8 | 9 + 4 | 37.5 / 39.3 | 9 + 4 |
| `exact_linear`, total, selective | 101 / 102 | 33.4 / 36.2 | 32.5 / 33.5 | 8 + 3 | 39.3 / 40.5 | 9 + 4 |
| `exact_linear`, incremental, every | 181 / 182 | 63.4 / 70.2 | 59.7 / 62.4 | 13 + 6 | 59.9 / 62.2 | 13 + 6 |
| `exact_linear`, incremental, selective | 116 / 117 | 39.2 / 41.3 | 35.6 / 37.3 | 9 + 3 | 34.7 / 35.5 | 8 + 3 |
| `full_data`, total, every | 130 / 131 | 42.2 / 51.1 | 40.2 / 41.2 | 7 + 3 | 50.2 / 51.6 | 9 + 4 |
| `full_data`, total, selective | 134 / 134 | 45.7 / 46.0 | 41.7 / 42.6 | 8 + 3 | 41.0 / 42.1 | 8 + 3 |
| `full_data`, incremental, every | 366 / 367 | 125 / 130 | 118 / 119 | 21 + 10 | 106 / 108 | 19 + 9 |
| `full_data`, incremental, selective | 246 / 247 | 82.9 / 84.9 | 78.0 / 79.3 | 15 + 6 | 76.1 / 76.9 | 14 + 6 |

The 2020 MATLAB runs on `full_data` took 2 min 54 s (total) and 5 min 35 s (incremental), on another machine and from other starting points. On top comes the virtual mesh with its factorised projection, once per dataset: 7 to 8 ms on any number of threads.

One step of each kind on `full_data`, from `bench_fast -- quick`:

| Threads | Update 2 fields | Evaluate 2 fields | Replace 1 varying field, large | Replace 3 varying fields, large |
|---|---|---|---|---|
| 1 | 19.1 / 19.5 | 7.17 / 7.33 | 6.86 / 6.97 | 14.6 / 14.8 |
| 4 | 6.62 / 7.21 | 2.02 / 2.22 | 2.20 / 2.31 | 5.46 / 5.77 |
| 8 | 6.65 / 7.13 | 1.75 / 1.88 | 2.22 / 2.33 | 5.62 / 5.88 |

- An update is three stress passes with sums per element, one small dense product and the packing of weights. About half of it is the three stress passes.
- Packing weights became faster for all virtual fields: the check for NaN is now vectorised (three large fields took 21.7 ms on 1 thread).
- The constant uniform field is as fast as before. From (120, 500), old and new build in alternation, 6 runs of 25 each, minimum in ms: `exact_linear` 23.83 before and 23.82 after on 1 thread, 5.18 and 5.50 on 8; `full_data` 31.21 and 31.74 on 1 thread, 7.03 and 7.03 on 8. Run medians overlap.

### Sensitivity-based virtual fields, large deformation

2026-12-22, `full_data`, E = 205000, same command and settings, large deformation by default. Three passes of 5 repeats: minimum of all / median of the pass medians, in ms. Two other agents were computing (load average 4.4 to 6.2 besides this), so **these times are high**: just before, one update and one evaluation with small strain took 1.5 times as long on 1 thread as in the table above.

| Fields, update | From (120, 500), 1 thread | 4 threads | 8 threads | Work | From (350, 4000), 8 threads | Work | MATLAB 2020 |
|---|---|---|---|---|---|---|---|
| total, every | 189 / 207 | 85 / 97 | 69 / 80 | 7 + 3 | 66 / 79 | 7 + 3 | |
| total, selective | 169 / 222 | 62 / 113 | 60 / 96 | 8 + 3 | 62 / 83 | 7 + 3 | 3 min 28 s |
| incremental, every | 495 / 609 | 164 / 297 | 201 / 252 | 23 + 11 | 187 / 234 | 21 + 10 | |
| incremental, selective | 344 / 437 | 173 / 197 | 145 / 159 | 17 + 7 | 129 / 144 | 14 + 6 | 6 min 07 s |

MATLAB ran on another machine and from other starts, (260.98, 9502.22) for total and (162.06, 4387.44) for incremental. From those, selective updating needs 8 + 3 and 19 + 8 here.

- One update of two fields on 1 thread takes 28.8 ms, against 20.8 ms for small strain in the same run (`bench_fast -- quick`); an evaluation 9.0 against 8.1 ms. The extra is the first Piola-Kirchhoff stress of three histories, with J.
- Closures given to `array::map` in the SIMD code are compiled without AVX-512: the first version of the update took 140 ms.
- Nothing else became slower. Old and new build in fine alternation from (120, 500), 1 thread, 14 runs each, minimum / median in ms: uniform small 31.8 / 38.6 before, 32.4 / 38.0 after; uniform large 35.1 / 41.2 and 35.1 / 40.8; total small 135.6 / 162.1 and 133.9 / 158.7; total on `exact_linear` 108.0 / 127.7 and 106.6 / 126.8. On 8 threads (8 runs) no consistent difference either.

## Findings from the fast CPU version

- Single-thread gains: a new return-mapping formulation 6.5x, AVX-512 6.5x, contiguous memory layout 1.14x, removing dynamic dispatch 1.02x. The Newton solve was the bottleneck, not the memory layout.
- Maximum stress difference from the scalar reference: 1.8e-5 MPa, mostly from storing strain increments as f32. Arithmetic is f64.
- All-f32 arithmetic was about 1.4 to 1.7x faster with 1.9e-4 MPa error, but identification failed its convergence test from (120, 500). Using f32 early and f64 to finish is untested.
- Limit: von Mises has linear hardening only. Hill48 also has Swift and Ludwik (below).
