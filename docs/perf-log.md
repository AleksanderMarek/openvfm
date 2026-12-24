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

## Large deformation against the reference

- ln V and R computed from F match the strain and `Rmatdef` in the .mat file to 1.4e-15.
- Internal work from `src/fast` differs from the scalar reference by at most 1.3e-9 of its peak, for a uniform and for a general time-varying field.
- An independent Python prototype gave SSR 9725 instead of 9735 N² (J = 1), and force ratios up to 1e-5 lower. The CSV area, rounded to six decimals, is 3e-6 larger in total than the area in the .mat file; this probably explains the difference but was not tested.

## Accuracy on the exact FE dataset

At the true parameters, `src/fast` differs from the FE stress by (s11, s22, s12) = (0.27, 0.61, 0.43) MPa RMS and (26.6, 87.4, 44.5) MPa maximum. It differs from the scalar reference by at most 1.0e-5 MPa there.

- All errors above 5 MPa come from 30 of the 13670 points, each in the outermost cell on the curved notch edges. Without them the maximum is 4.6 MPa and the RMS is (0.13, 0.11, 0.06) MPa.
- At these points the FE strain and FE stress disagree with each other: at the worst one, elastic strain computed from the FE stress leaves 0.78e-3 equivalent strain unexplained, while the FE stress never exceeds 139 MPa (yield is 210).
- How the FE results were put on the grid is not recorded in the file, so the cause is not established.

## Sensitivity-based virtual fields

Parameters found, E = 205000, small strain. Every fit from 35 starts (Y0 from 20 to 1000, H from 1 to 50000) converged to the values given, for both update rules.

| Dataset | Fields | Y0 | H | MATLAB Y0 | MATLAB H |
|---|---|---|---|---|---|
| `full_data` | uniform | 210.671 | 1280.67 | 206.18 | 1283.62 |
| `full_data` | total | 209.844 | 1301.19 | 209.84 | 1301.37 |
| `full_data` | incremental | 208.301 | 1369.27 | 208.33 | 1367.88 |
| `exact_linear` (truth 210, 1600) | uniform | 209.974 | 1598.58 | | |
| `exact_linear` | total | 209.990 | 1599.96 | | |
| `exact_linear` | incremental | 210.007 | 1599.65 | | |

- MATLAB computes the residual scale again at every evaluation of the cost function; here it is held with the fields. With MATLAB's way the incremental fit moves from 1369.57 to 1368.25 (measured on a mesh with some node lines one data cell away, see next point).
- On `full_data` a tenth of the grid width is 20.5 columns, so every other node line falls half-way between two cell corners and the rounding of the coordinates decides. The code takes the first corner. The other choice changes H by 0.2 to 0.3 MPa.
- Nodal displacements agree with the independent Python version within 1e-5 of the largest, on both datasets.

### Size of the perturbation dX

`cargo run --release --example perturbation_study -- 40 <output.csv> <microstrain>`, 2026-12-22, `exact_linear`, selective updating, from (120, 500). 40 draws of independent Gaussian noise on each strain component, point and load step. Active: mean number of points per load step, of 13670, whose sensitivity exceeds 10% of the map's largest value. Noise columns: bias ± standard deviation, in % of the truth.

| Fields | dX | Active, Y0 / H | Exact: Y0, H error % | 20 microstrain: Y0 | H | 200 microstrain: Y0 | H |
|---|---|---|---|---|---|---|---|
| uniform |  |  | -0.0123, -0.089 | +0.052 ± 0.0031 | -0.35 ± 0.024 | +7.43 ± 0.035 | -22.8 ± 0.27 |
| total | 0.01 | 11288 / 7862 | +0.0019, -0.035 | +0.045 ± 0.0014 | -0.13 ± 0.011 | +6.29 ± 0.025 | -16.1 ± 0.18 |
| total | 0.05 | 11611 / 7862 | +0.0006, -0.029 | +0.046 ± 0.0015 | -0.14 ± 0.011 | +6.35 ± 0.026 | -16.5 ± 0.18 |
| total | 0.15 | 12151 / 7862 | -0.0046, -0.003 | +0.045 ± 0.0016 | -0.13 ± 0.012 | +6.48 ± 0.026 | -17.2 ± 0.18 |
| total | 0.3 | 12619 / 7863 | -0.0097, +0.024 | +0.042 ± 0.0018 | -0.12 ± 0.013 | +6.63 ± 0.027 | -18.0 ± 0.19 |
| total | 0.5 | 13034 / 7863 | -0.0125, +0.040 | +0.041 ± 0.0019 | -0.11 ± 0.013 | +6.76 ± 0.028 | -18.8 ± 0.19 |
| incremental | 0.01 | 349 / 10172 | +0.0036, -0.024 | +0.101 ± 0.0110 | -0.54 ± 0.079 | +7.37 ± 0.088 | -30.8 ± 0.61 |
| incremental | 0.05 | 621 / 10172 | +0.0027, -0.018 | +0.131 ± 0.0144 | -0.75 ± 0.104 | +7.50 ± 0.090 | -31.7 ± 0.63 |
| incremental | 0.15 | 502 / 10172 | +0.0032, -0.022 | +0.141 ± 0.0180 | -0.82 ± 0.129 | +7.74 ± 0.100 | -33.3 ± 0.69 |
| incremental | 0.3 | 533 / 10171 | -0.0010, +0.009 | +0.099 ± 0.0172 | -0.52 ± 0.123 | +7.83 ± 0.105 | -34.0 ± 0.73 |
| incremental | 0.5 | 814 / 10171 | -0.0016, +0.013 | +0.075 ± 0.0152 | -0.35 ± 0.109 | +7.51 ± 0.115 | -31.8 ± 0.79 |

- Noise causes bias far more than scatter. Ten times the noise gives 40 to 170 times the bias, for the uniform field too. A likely cause is that noise between load steps acts as real strain increments and accumulates plastic strain (200 microstrain is 41 MPa of elastic stress). Tested below, under "How noise causes bias".
- With dX = 0.15 at 200 microstrain, total sensitivity has less bias and scatter than the uniform field, and incremental sensitivity more, above all in H.
- A smaller dX does activate fewer points for Y0 with incremental sensitivity (814 to 349 per step), though not steadily, but it did **not** make the fits more sensitive to noise: scatter is smallest at the smallest dX. For H the sensitivity is almost proportional to dX, so the active points do not change.
- A possible reason: one elastic load step here adds about 46 MPa, more than the window dX Y0 of 31.5 MPa at dX = 0.15, so most points cross the window within a step or two whatever dX is. With finer load steps dX should matter more, which it does: see "How noise causes bias".
- At 200 microstrain, 12 of the 360 incremental fits do not reach the step tolerance of 1e-6; all reach 1e-4 and are included. In the two such fits examined, the identification alternates between two parameter sets about 1e-5 apart.

## Sensitivity-based virtual fields with large deformation

`full_data`, E = 205000. Every fit from five starts, (210, 1600), (120, 500), (350, 4000), (260.98, 9502.22) and (162.06, 4387.44), converged to the values given within 0.002 MPa, for both update rules.

| Fields | Y0 | H | MATLAB Y0 | MATLAB H |
|---|---|---|---|---|
| total | 209.888 | 1547.76 | 209.90 | 1547.32 |
| incremental | 208.453 | 1607.12 | 208.49 | 1605.34 |

An independent Python identification gives 209.888 / 1547.76 and 208.453 / 1607.11.

### Transposed stress in MATLAB

First Piola-Kirchhoff work is `P_ij G_ij` with `P = J σ F^-T` and `G_ij = du_i/dX_j`. `stressPullback.m` computes `J F^-1 σ`, the transpose of P, and `generateVirtualMesh.m` pairs its component 12 with `du_1/dX_2`. So MATLAB sums `P21 G12 + P12 G21`, both in the work and in the projection of the sensitivity. This is not in equilibrium with the force when P is not symmetric. The uniform field has only `G22` and is not affected.

A Python copy of the MATLAB scheme, with its differences from this code switched on one at a time (total, then incremental):

| Scheme | Y0 | H | Y0 | H |
|---|---|---|---|---|
| this code | 209.888 | 1547.76 | 208.453 | 1607.11 |
| + stress turned with the rotation of the next step | 209.914 | 1546.60 | 208.459 | 1607.24 |
| + stress of elastic points left in the material frame | 209.889 | 1547.70 | 208.458 | 1606.84 |
| + J = det(F_2D) (1 + eps33) | 209.875 | 1550.10 | 208.449 | 1608.88 |
| + transposed P | 209.887 | 1545.91 | 208.460 | 1604.66 |
| + scale computed at every evaluation | 209.888 | 1547.79 | 208.478 | 1605.76 |
| all of them | 209.901 | 1547.02 | 208.493 | 1604.91 |
| all but the transposed P | 209.902 | 1548.91 | 208.485 | 1607.40 |
| reports | 209.90 | 1547.32 | 208.49 | 1605.34 |

- With everything on, the copy is within 0.5 MPa of the reports in H. Without the transposition it is 1.6 and 2.1 MPa away, so the reports most likely contain it. Its effect is 0.15% of H here; with larger shear or rotation it would grow.
- Elastic points: `vonMises.m` stores their stress before turning it to global axes.

### Which E fits `full_data`

Settled since: the FE displacements behind the images show E = 200500, see "The FE model behind the images has E = 200500".

| Fields | E | Y0 | H | Residual over external work, field of Y0 / of H |
|---|---|---|---|---|
| uniform | 200500 | 211.299 | 1491.64 | 1.65e-3 |
| uniform | 205000 | 210.600 | 1524.92 | 1.61e-3 |
| total | 200500 | 210.186 | 1536.45 | 0.71e-3 / 1.34e-3 |
| total | 205000 | 209.888 | 1547.76 | 1.02e-3 / 1.23e-3 |
| incremental | 200500 | 210.965 | 1471.36 | 1.75e-3 / 4.02e-3 |
| incremental | 205000 | 208.453 | 1607.12 | 8.70e-3 / 0.97e-3 |

Internal over external work at the fitted parameters. Sensitivity is zero in step 0. "Weight" is the external work of the step over the largest one.

| Step | Uniform, 200500 / 205000 | Total, Y0 field (weight at 205000) | Incremental, Y0 field (weight at 205000) |
|---|---|---|---|
| 0 | 0.9892 / 1.0114 | | |
| 1 | 0.9905 / 1.0125 | 0.9934 / 1.0122 (0.01) | 0.9940 / 1.0113 (0.05) |
| 2 | 0.9904 / 1.0089 | 0.9977 / 1.0129 (0.31) | 0.9992 / 1.0118 (0.98) |
| 3 | 0.9959 / 1.0004 | 0.9976 / 1.0014 (0.68) | 0.9981 / 0.9962 (1.00) |

- Over a scan from 196000 to 207500 the sum of squared residuals is lowest near E = 202800 (uniform), 201800 (total) and 201400 (incremental), from parabolas through three points. Of the two candidates, the sensitivity-based residuals fit 200500 better, incremental 6 times in the sum of squares; the uniform field does not separate them.
- The parameters say otherwise: H is closer to 1600 with 205000 for all fields. Y0 is closer with 205000 for uniform and total, and with 200500 for incremental.
- An error of about 1% in strain, area or force shifts the balance of the elastic steps like an error in E, and the strain comes from DIC, so this does not show which E made the data.
- Incremental fields are by far the most sensitive to E: 4500 MPa moves H by 136 MPa, against 11 for total and 33 for uniform. At 202500 they give 209.97 / 1524.8. The good H at 205000 may therefore be two errors which cancel.

## Displacements from the images

2026-12-22, `scripts/dic`: pyvale 2026.11.2 with the settings of the MatchID job (subset 21, step 8, quadratic, bicubic spline, Gaussian prefilter of 5 pixels, for which pyvale's sigma of 1 was assumed). ZNSSD stands in for MatchID's ANSSD; both ignore brightness and contrast. 50 images take 190 to 210 s on 3 threads, on a busy machine and with writing the CSVs.

- The 50 load steps are images 2 to 51, correlated with image 0. Image 1 is the undeformed model. One pixel is 0.020225 mm; `X` and `Y` are pixel positions times that, so `Y` points **down** the image, and so does `Uy`.
- `scripts/dic/fe_displacements.py` gives the displacements of the FE model behind the images, on the same points.

Differences on the clean images in pixels, over all 50 steps. Edge points miss at least one of eight neighbours.

| Pair | Component | Interior bias | RMS | Max | Edge RMS | Max |
|---|---|---|---|---|---|---|
| pyvale - MatchID | Ux | -0.00001 | 0.0036 | 0.064 | 0.024 | 0.32 |
| | Uy | 0.00000 | 0.0033 | 0.038 | 0.021 | 0.29 |
| pyvale - FE | Ux | -0.00002 | 0.0043 | 0.062 | 0.027 | 0.41 |
| | Uy | -0.00004 | 0.0054 | 0.055 | 0.024 | 0.38 |
| MatchID - FE | Ux | 0.00000 | 0.0054 | 0.072 | 0.015 | 0.32 |
| | Uy | -0.00004 | 0.0064 | 0.064 | 0.016 | 0.33 |

pyvale is a little closer to the FE model inside, MatchID on the 710 edge points. With the MATLAB smoothing and E = 205000, the uniform field in large deformation gives Y0 = 210.68, H = 1522.0 from pyvale and 210.53, 1527.7 from MatchID.

### The FE model behind the images has E = 200500

Uniform field, large deformation, on the FE displacements without smoothing:

| E | 199500 | 200000 | 200500 | 201000 | 202000 | 205000 |
|---|---|---|---|---|---|---|
| Y0 | 210.26 | 210.17 | **210.07** | 209.98 | 209.81 | 209.30 |
| H | 1587.4 | 1591.8 | **1596.2** | 1600.6 | 1609.1 | 1633.7 |
| SSR, N² | 2071 | 568 | **65** | 554 | 4477 | 38967 |

A separate calculation at the integration points of the Abaqus mesh, without the DIC grid, gives 209.90 / 1597.7 and 73 N² with 200500, and 208.94 / 1644.2 and 39600 N² with 205000.

E = 200500, the value in the Abaqus input, fits the force 600 times better than 205000 and returns the true parameters. So the tables below, with E = 205000 to compare with the reports, contain a systematic error, which partly cancels that of smoothing.

### Smoothing alone biases H

`fe` is free of measurement noise, so its error at a given width comes from smoothing (and, at 205000, from E). Uniform field, large deformation, centred window:

| Sigma, points | fe, E = 200500: Y0, H | fe, E = 205000 | pyvale, clean, E = 205000 |
|---|---|---|---|
| none | 210.07, 1596.2 | 209.30, 1633.7 | 222.50, 1194.2 |
| 1 | 209.92, 1574.8 | 209.12, 1613.1 | 210.86, 1554.0 |
| 2 | 211.15, 1501.8 | 210.38, 1538.7 | 210.73, 1518.4 |
| 3 | 212.73, 1411.9 | 212.00, 1446.8 | 212.04, 1442.9 |
| 4 | 214.13, 1323.8 | 213.44, 1357.0 | 213.25, 1364.3 |

At the sigma of 2 used so far, most of the missing H is the effect of smoothing, not of noise. It comes from the edges and can be avoided, see "Bias from smoothing, and local fits".

### Noise of the images

The noise in `noise1pc` has a standard deviation of 1.9 to 2.0 grey levels and grows with brightness (1.1 below grey level 20, 2.6 above 120). **It is the same pattern in every image, fixed to the pixels**: in a window of 500 x 450 pixels, the noise of images 2, 3, 10, 30 and 51 correlates with that of image 1 at 0.86 at the same pixel, and at 0.03 or less along the material once this has moved 2 pixels. Image 0 against the clean image 0 also shows an apparent displacement which varies smoothly (mean 0.031 pixels in y, RMS of the smooth part 0.019 in x). Added independent noise would not do that; the source of the pattern is not recorded.

Displacement noise therefore starts at 0.006 pixels, where reference and image share their noise, and grows to 0.025 as points move over the pattern. From one step to the next it hardly changes (correlation up to 0.97). For comparison, `independent` below is noise with the same dependence on brightness, but drawn anew for every image, the reference included (`correlate.py --noise 0.95 0.039 1` on the clean images).

Noise minus clean, in pixels, interior points. `Constant` is the mean over the load steps.

| Images | Component | Bias | RMS | Constant | Varying |
|---|---|---|---|---|---|
| `noise1pc` | Ux | -0.0007 | 0.0218 | 0.0177 | 0.0129 |
| | Uy | -0.0257 | 0.0356 | 0.0309 | 0.0177 |
| independent | Ux | +0.0001 | 0.0171 | 0.0122 | 0.0119 |
| | Uy | +0.0002 | 0.0154 | 0.0110 | 0.0108 |

Strain noise, RMS in microstrain for e11, e22, e12 at all points. `Step to step` is the RMS change between steps over sqrt(2): the part which is independent from step to step.

| Sigma, points | `noise1pc` | step to step | independent | step to step |
|---|---|---|---|---|
| none | 1480, 1421, 1024 | 404, 382, 273 | 1618, 1448, 1057 | 1143, 1021, 752 |
| 1 | 449, 459, 320 | 119, 115, 83 | 485, 430, 321 | 341, 308, 229 |
| 1.5 | 239, 273, 175 | 62, 61, 43 | 254, 226, 168 | 177, 161, 119 |
| 2 | 148, 201, 111 | 37, 38, 26 | 152, 136, 100 | 106, 96, 71 |
| 3 | 81, 155, 65 | 18, 20, 12 | 71, 64, 46 | 49, 44, 33 |
| 4 | 61, 139, 50 | 10, 14, 7 | 41, 37, 26 | 28, 25, 19 |
| 6 | 50, 122, 41 | 5, 10, 4 | 19, 17, 12 | 13, 11, 9 |

The smooth part of the `noise1pc` pattern is why its strain noise stops falling with wider windows.

### Identification from the images

`cargo run --release --example dic_study`. E = 205000, dX = 0.15, centred window, Y0 and H. One realisation of each kind of noise.

| Sigma | Images | Uniform, large | Uniform, small | Total, small | Incremental, small |
|---|---|---|---|---|---|
| none | clean | 222.50, 1194 | 222.52, 960 | 220.33, 1031 | not converged |
| | `noise1pc` | 269.73, 625 | 269.55, 404 | 252.71, 978 | not converged |
| | independent | not converged | not converged | 367.61, 887 | not converged |
| 1 | clean | 210.86, 1554 | 210.93, 1310 | 210.73, 1308 | 209.88, 1205 |
| | `noise1pc` | 218.69, 1366 | 218.72, 1125 | 216.24, 1207 | 218.40, 869 |
| | independent | 244.94, 807 | 244.87, 585 | 239.09, 829 | not converged |
| 1.5 | clean | 210.24, 1553 | 210.32, 1309 | 209.90, 1313 | 207.75, 1384 |
| | `noise1pc` | 212.40, 1508 | 212.47, 1264 | 211.09, 1302 | 210.90, 1243 |
| | independent | 220.90, 1252 | 220.92, 1015 | 218.38, 1118 | 221.73, 803 |
| 2 | clean | 210.73, 1518 | 210.80, 1274 | 209.85, 1300 | 207.72, 1385 |
| | `noise1pc` | 211.38, 1513 | 211.45, 1269 | 209.96, 1311 | 209.25, 1309 |
| | independent | 214.52, 1406 | 214.57, 1165 | 212.75, 1230 | 213.11, 1132 |
| 3 | clean | 212.04, 1443 | 212.10, 1200 | 210.15, 1258 | 208.50, 1318 |
| | `noise1pc` | 212.04, 1454 | 212.10, 1211 | 209.83, 1277 | 209.26, 1275 |
| | independent | 212.79, 1423 | 212.85, 1180 | 210.72, 1244 | 209.39, 1265 |
| 4 | clean | 213.25, 1364 | 213.30, 1123 | 210.18, 1226 | 208.83, 1264 |
| | `noise1pc` | 213.11, 1378 | 213.16, 1136 | 209.82, 1244 | 209.43, 1229 |
| | independent | 213.54, 1356 | 213.58, 1115 | 210.41, 1219 | 209.10, 1242 |
| 6 | clean | 214.76, 1236 | 214.78, 998 | 209.51, 1191 | 208.29, 1212 |
| | `noise1pc` | 214.49, 1253 | 214.52, 1015 | 209.16, 1208 | 208.75, 1185 |
| | independent | 214.86, 1232 | 214.88, 995 | 209.60, 1188 | 208.45, 1200 |

- With the MATLAB smoothing, noise moves the uniform large-deformation fit from (210.68, 1522.0) to (211.36, 1515.9) for `noise1pc`, but to (214.54, 1407.0) for independent noise of the same strain amplitude. How the noise changes between steps matters more than its size.
- `noise1pc` understates the effect of camera noise, which is mostly independent between images.
- From sigma 3 on, either noise changes H by at most 4%, while smoothing has already removed 10 to 25% of it with the uniform field.
- Total sensitivity changes least with smoothing. Small strain biases H by about 240 MPa on this dataset whatever the noise.

## Bias from smoothing, and local fits

2026-12-23, `cargo run --release --example smoothing_study -- EXACT CLEAN NOISY...`, issue 16. Large deformation, E = 200500, dX = 0.15. `Exact` is the FE displacements on the DIC points, `clean` the noise-free images, `noisy` the mean of three sets of images with independent noise (`correlate.py --noise 0.95 0.039`, seeds 1 to 3). Truth is 210, 1600.

| Method | Data | Uniform: Y0, H | Total | Incremental |
|---|---|---|---|---|
| no smoothing | exact | 210.07, 1596 | 210.11, 1591 | 210.10, 1588 |
| Gaussian, sigma 2 (default) | exact | 211.15, 1502 | 210.32, 1528 | 210.59, 1494 |
| | clean | 211.43, 1485 | 210.20, 1535 | 210.45, 1485 |
| | noisy | 214.72, 1395 | 212.95, 1467 | 214.94, 1270 |
| linear fit, sigma 2.7 | exact | 209.18, 1609 | 209.41, 1606 | 209.39, 1609 |
| | clean | 209.49, 1585 | 209.05, 1621 | 208.96, 1603 |
| | noisy | 210.86, 1550 | 210.09, 1595 | 210.44, 1507 |
| linear fit, sigma 2.7, modes in time | exact | 209.18, 1609 | 209.41, 1606 | 209.39, 1609 |
| | clean | 209.47, 1585 | 209.03, 1622 | 209.00, 1604 |
| | noisy | **210.00, 1562** | **209.29, 1611** | **209.86, 1561** |

H of the three noisy sets with the last method: 1548, 1564, 1573 (uniform), 1610, 1613, 1610 (total), 1531, 1595, 1556 (incremental); with the default 1382, 1404, 1399, then 1463, 1472, 1466 and 1259, 1289, 1262.

### The bias comes from the edges

- **Nearly all of it arises where the window is cut by an edge.** With the Gaussian average only at the 13602 points with complete windows and a linear fit elsewhere, exact displacements give H = 1605; the other way round 1501, as with the Gaussian everywhere. Inside, a linear fit and the derivative of a Gaussian average are the same filter.
- The average of a one-sided window belongs to a point further inside, so the difference of two of them underestimates the gradient, even in a homogeneous field. A linear fit is exact there.
- Against exact F, the RMS error of its components at sigma 2 falls from 516e-6 to 90e-6, and within two points of an edge from 1688e-6 to 273e-6. The default at sigma 2 has 144e-6 of noise, so its error was mostly bias.

### Width and order

Modes in time are on in all rows. Noise is the RMS over the components of F in 1e-6, noisy minus clean, for the first noisy set, all points and edges. Exact, then mean of the noisy sets, as Y0, H.

| Fit | Noise | Uniform, exact | noisy | Total, exact | noisy | Incremental, exact | noisy |
|---|---|---|---|---|---|---|---|
| Gaussian, 2 | 113, 149 | 211.15, 1501 | 212.57, 1423 | 210.32, 1528 | 210.83, 1503 | 210.59, 1494 | 213.91, 1308 |
| linear, 1.5 | 218, 364 | 209.84, 1600 | 214.23, 1378 | 209.87, 1597 | 212.07, 1500 | 209.85, 1597 | 220.25, 991 |
| linear, 2 | 131, 229 | 209.62, 1604 | 211.47, 1506 | 209.71, 1600 | 210.31, 1573 | 209.69, 1602 | 213.68, 1347 |
| linear, 2.5 | 87, 159 | 209.32, 1607 | 210.31, 1550 | 209.50, 1604 | 209.53, 1602 | 209.49, 1607 | 210.66, 1518 |
| linear, 2.7 | 76, 140 | 209.18, 1609 | 210.00, 1562 | 209.41, 1606 | 209.29, 1611 | 209.39, 1609 | 209.86, 1561 |
| linear, 3 | 63, 119 | 209.00, 1611 | 209.64, 1571 | 209.28, 1608 | 209.03, 1619 | 209.27, 1612 | 209.24, 1596 |
| linear, 4 | 38, 73 | 208.19, 1620 | 208.54, 1598 | 208.72, 1617 | 208.32, 1635 | 208.72, 1624 | 208.23, 1643 |
| cubic, 5, edge weight 0.1 | 80, 219 | 210.90, 1569 | 211.63, 1525 | 210.30, 1580 | 210.41, 1574 | 210.28, 1575 | 210.19, 1536 |

- **Errors cancel.** Wider linear fits lower Y0 and raise H, noise does the opposite. The good uniform Y0 at 2.7 is -0.9 from smoothing and +0.8 from images and noise, and at sigma 4 the noisy H looks best for the uniform field while Y0 is wrong by 0.7%. The rows for exact displacements separate the two.
- **Noise bias follows the square of the noise.** Without modes, noisy minus clean over widths 2 to 4, in the first set, is dY0 / Y0 = 1.65 q² and dH / H = -6.6 q² for the uniform field, where q is the noise which changes between steps (`ModesFound::noise`) over the yield strain Y0 / E. Noise itself falls as 1 / sigma².
- **Rule for the width**: from one trial with width sigma and noise n, use `sigma sqrt(n / (0.065 Y0 / E))`, at least 2. Here n = 125e-6 at sigma 2, which gives 2.7. That bounds the noise bias before modes to about 0.7% in Y0 and 3% in H. The 6.5% was chosen on this specimen, knowing the truth, where the two biases are of similar size; other shapes and hardening may want another value. From 2.5 to 3, the noisy means move by at most 0.7% in Y0, and in H by 21 (uniform), 16 (total) and 78 MPa (incremental).
- Orders above 1 follow F more closely (cubic: 121e-6 from exact with noise, linear 189e-6), but the parameters are no better at equal noise. They amplify the poor DIC values at edge points: without a lower weight there, incremental fields go far wrong even on clean images (H = 1363 at order 3, sigma 5). A quadratic fit differs from a linear one only near edges.

### Modes in time

`src/modes.rs` keeps the strongest singular vectors in time of F - I, those above sqrt(2) times the median singular value: for linear fits 7 to 11 of 50 with independent noise, 13 to 19 without. Exact data are unchanged by it.

- Noise from step to step falls from 65e-6 to 24e-6 at sigma 2.7. Noise of the reference image is the same in all steps and remains: 76e-6 of 94e-6.
- It helps incremental sensitivity too, unlike averaging neighbouring steps: with a line over sigma = 1 step, incremental H is 1894 on exact displacements (linear fit, sigma 3), against 1612 without and with modes. For uniform and total fields both do equally well.
- It needs many more steps than modes; automatic choice refuses fewer than 20 steps.
- For `image_noise1pc`, whose noise hardly changes between steps, it does nothing (H = 1588 against 1589).

### Images before loading remove the noise of the reference

Subtracting the mean displacement of n images taken before loading (`Displacements::subtract_unloaded`), first noisy set, linear fit with modes. In a test this costs only a few more pictures.

| Sigma | n | Noise | Uniform | Total | Incremental |
|---|---|---|---|---|---|
| 2 | 0 | 131 | 211.75, 1490 | 210.46, 1567 | 214.12, 1324 |
| 2 | 5 | 79 | 210.91, 1534 | 209.97, 1589 | 210.54, 1522 |
| 2 | 10 | 70 | 210.72, 1542 | 209.95, 1589 | 210.16, 1543 |
| 2 | 50 | 63 | 210.53, 1551 | 209.90, 1592 | 209.90, 1558 |
| 2.7 | 0 | 76 | 210.24, 1548 | 209.32, 1610 | 210.41, 1531 |
| 2.7 | 10 | 41 | 209.91, 1563 | 209.22, 1613 | 209.07, 1608 |

### What remains

At sigma 2.7 with modes, change of Y0 and H from each source, in MPa:

| Source | Uniform | Total | Incremental |
|---|---|---|---|
| smoothing (exact, against no smoothing) | -0.9, +13 | -0.7, +15 | -0.7, +21 |
| DIC without noise (clean - exact) | +0.3, -24 | -0.4, +16 | -0.4, -5 |
| noise (noisy - clean) | +0.5, -23 | +0.3, -11 | +0.9, -43 |

### Tried and dropped

Prototypes, not in the code.

- **Smoothing the smoothed field again** (2 S - S²). Of the Gaussian average, sigma 3: exact 211.10, 1514 and first noisy set 213.15, 1447 (uniform) at 105e-6 of noise; the edge error remains. Of the linear fit, sigma 4: exact 210.59, 1568, noisy 211.40, 1530 at 70e-6, no better than one linear fit of sigma 3 (78e-6: 210.41, 1553). It multiplies the noise by about 1.5 at the same width.
- **Extrapolating the parameters** to zero noise and width, by a fit of a + b n² + c sigma² over five widths: 210.36, 1567 (uniform), 209.27, 1622 (total), 209.41, 1559 (incremental). The model fits within 0.02 and 1.3 MPa, but removes neither the DIC error nor the noise of the reference.

### Cost

All 50 steps from displacements to F and areas, 30 runs, 8 threads, other work running on the machine. Minimum / median in ms. These are the times of the first version; "Faster F and areas" below has the present ones.

| Method | Time |
|---|---|
| Gaussian, sigma 2 (default) | 47 / 49 |
| Gaussian, sigma 2, modes | 63 / 65 |
| linear fit, sigma 2 | 43 / 45 |
| linear fit, sigma 2, modes | 61 / 64 |
| linear fit, sigma 2.7 | 65 / 67 |
| **linear fit, sigma 2.7, modes** | **84 / 87** |
| quadratic fit, sigma 4, modes | 149 / 154 |
| cubic fit, sigma 5, modes | 648 / 667 |

For orders 1 and 2 on a uniform grid, complete windows share separable weights, so most of the time goes to the points near edges. Orders above 2 have no such shortcut here. Order 1 no longer needs it.

## How noise causes bias

2026-12-22, `exact_linear`, small strain, `cargo run --release --example noise_study -- <part> <draws> <microstrain>`.

### Noise with and without changes between steps

200 microstrain, 20 draws. Error ± standard deviation in % of the truth, for Y0, H. Plastic strain is the mean at the last step.

| History | Noise | Plastic strain, % | Uniform | Total | Incremental |
|---|---|---|---|---|---|
| 50 steps | none | 2.3444 | -0.01, -0.09 | 0.00, 0.00 | 0.00, -0.02 |
| | independent | 2.3969 | +7.43 ± 0.03, -22.8 ± 0.2 | +6.48 ± 0.02, -17.2 ± 0.2 | +7.78 ± 0.07, -33.6 ± 0.4 |
| | constant | 2.3467 | +2.27 ± 0.10, -15.1 ± 0.6 | +1.14 ± 0.05, -6.8 ± 0.2 | +4.62 ± 0.12, -33.2 ± 0.8 |
| smoothed over time, sigma 1 step | none | 2.3444 | 0.00, -0.19 | -0.08, +0.46 | -2.94, +21.3 |
| | independent | 2.3557 | +1.21 ± 0.03, -3.6 ± 0.2 | +0.84 ± 0.01, -1.5 ± 0.1 | -0.58 ± 0.07, +7.5 ± 0.5 |
| sigma 2 steps | none | 2.3447 | +0.12, -1.13 | -0.20, +1.21 | -6.22, +45.0 |
| | independent | 2.3487 | +0.46 ± 0.03, -1.7 ± 0.2 | +0.04 ± 0.01, +1.1 ± 0.1 | -4.72 ± 0.10, +35.1 ± 0.7 |
| every 2nd step | none | 2.3443 | +0.04, -0.34 | +0.05, -0.27 | +0.04, -0.22 |
| | independent | 2.3768 | +4.95 ± 0.04, -17.7 ± 0.3 | +4.01 ± 0.02, -12.1 ± 0.1 | +5.15 ± 0.07, -25.1 ± 0.5 |
| every 5th step | none | 2.3441 | +0.17, -0.84 | +0.17, -0.86 | +0.26, -1.50 |
| | independent | 2.3574 | +3.68 ± 0.06, -17.5 ± 0.5 | +2.47 ± 0.03, -9.8 ± 0.2 | +3.47 ± 0.06, -19.6 ± 0.4 |
| every 10th step | none | 2.3439 | +0.30, -1.18 | +0.31, -1.41 | +0.48, -2.67 |
| | independent | 2.3494 | +2.14 ± 0.07, -9.6 ± 0.5 | +1.50 ± 0.03, -6.4 ± 0.2 | +2.74 ± 0.14, -15.6 ± 0.8 |

Temporal smoothing fits a line around each step with Gaussian weights. It is the strongest remedy tried for the uniform field and total sensitivity, and harmful for incremental sensitivity, whose maps it blurs even without noise.

### Where the bias comes from

Errors in % at the true parameters, 200 microstrain, 20 draws. `Averaged stress` is the von Mises stress of the stress tensor averaged over the draws.

| Load step | Noise | Internal work | Mises, noisy stress | Mises, averaged stress | H times false plastic strain |
|---|---|---|---|---|---|
| 4 | independent | -6.68 | -2.74 | -7.07 | +0.07 |
| | constant | -4.60 | -0.92 | -4.78 | +0.05 |
| 10 | independent | -6.52 | -3.61 | -7.25 | +0.11 |
| | constant | -1.32 | -0.08 | -1.52 | +0.03 |
| 20 | independent | -4.89 | -2.55 | -5.64 | +0.18 |
| | constant | -0.44 | -0.04 | -0.64 | +0.02 |
| 49 | independent | -3.35 | -1.20 | -3.76 | +0.34 |
| | constant | -0.07 | +0.01 | -0.16 | +0.02 |

- **The hypothesis holds in part.** False plastic strain does accumulate, but its hardening is small and *raises* the stress, which would lower the identified parameters. The model stress is too *low*.
- The deficit in work follows that of the averaged stress. Noise turns the stress around the yield surface, or takes it inside, and the average of points on a convex surface lies inside it.
- Constant noise turns the stress once, and plastic flow turns it back: the deficit is gone by the end. It is largest just after yielding, which still gives large errors, above all in H. Noise that changes between steps renews the deflection.
- With 20 microstrain, constant noise gives H errors like independent noise (-0.32% and -0.35%) and a Y0 error less than half as large (+0.02% and +0.05%).

### Finer load steps and the size of dX

Load steps split by linear interpolation of the strain, 20 microstrain, 10 draws, error in % for Y0, H. Virtual fields and external work come from the true parameters, so without noise every fit returns them to 1e-4 % and all errors are from noise. (With one force for all fields, the incremental fits on interpolated strain were wrong by up to -3.1% and +23% without any noise, since interpolated states are not in equilibrium.) Active: points per step whose Y0 sensitivity exceeds 10% of the largest. Interpolated noise is drawn at the 50 original steps.

| Steps | Fields | dX | Active | Independent | Interpolated | Constant |
|---|---|---|---|---|---|---|
| 50 | uniform |  |  | +0.065 ± 0.004, -0.256 ± 0.026 | as independent | +0.030 ± 0.013, -0.199 ± 0.088 |
| 50 | total | 0.01 | 11288 | +0.043 ± 0.001, -0.092 ± 0.009 | as independent | +0.013 ± 0.006, -0.078 ± 0.030 |
| 50 | total | 0.15 | 12151 | +0.050 ± 0.001, -0.131 ± 0.010 | as independent | +0.018 ± 0.007, -0.110 ± 0.040 |
| 50 | total | 0.5 | 13034 | +0.053 ± 0.002, -0.149 ± 0.011 | as independent | +0.021 ± 0.008, -0.124 ± 0.048 |
| 50 | incremental | 0.01 | 349 | +0.097 ± 0.009, -0.510 ± 0.065 | as independent | +0.084 ± 0.015, -0.602 ± 0.101 |
| 50 | incremental | 0.05 | 621 | +0.127 ± 0.010, -0.727 ± 0.073 | as independent | +0.115 ± 0.020, -0.822 ± 0.140 |
| 50 | incremental | 0.15 | 502 | +0.136 ± 0.011, -0.790 ± 0.077 | as independent | +0.123 ± 0.027, -0.884 ± 0.191 |
| 50 | incremental | 0.3 | 533 | +0.105 ± 0.012, -0.568 ± 0.087 | as independent | +0.083 ± 0.032, -0.597 ± 0.225 |
| 50 | incremental | 0.5 | 814 | +0.081 ± 0.012, -0.398 ± 0.086 | as independent | +0.058 ± 0.031, -0.417 ± 0.217 |
| 250 | uniform |  |  | +0.163 ± 0.002, -0.698 ± 0.014 | +0.047 ± 0.004, -0.171 ± 0.026 | +0.025 ± 0.013, -0.165 ± 0.088 |
| 250 | total | 0.01 | 11199 | +0.128 ± 0.001, -0.381 ± 0.004 | +0.033 ± 0.001, -0.070 ± 0.010 | +0.011 ± 0.006, -0.069 ± 0.029 |
| 250 | total | 0.15 | 12056 | +0.138 ± 0.001, -0.437 ± 0.005 | +0.037 ± 0.001, -0.096 ± 0.011 | +0.016 ± 0.007, -0.094 ± 0.039 |
| 250 | total | 0.5 | 12908 | +0.142 ± 0.001, -0.461 ± 0.006 | +0.039 ± 0.002, -0.109 ± 0.012 | +0.017 ± 0.008, -0.105 ± 0.048 |
| 250 | incremental | 0.01 | 98 | +0.177 ± 0.012, -0.844 ± 0.085 | +0.090 ± 0.011, -0.510 ± 0.082 | +0.114 ± 0.016, -0.827 ± 0.110 |
| 250 | incremental | 0.05 | 94 | +0.166 ± 0.016, -0.765 ± 0.119 | +0.095 ± 0.015, -0.550 ± 0.108 | +0.120 ± 0.019, -0.867 ± 0.136 |
| 250 | incremental | 0.15 | 151 | +0.123 ± 0.025, -0.450 ± 0.179 | +0.077 ± 0.022, -0.416 ± 0.158 | +0.083 ± 0.029, -0.599 ± 0.205 |
| 250 | incremental | 0.3 | 275 | +0.106 ± 0.018, -0.329 ± 0.129 | +0.061 ± 0.020, -0.300 ± 0.145 | +0.055 ± 0.033, -0.401 ± 0.231 |
| 250 | incremental | 0.5 | 518 | +0.095 ± 0.012, -0.254 ± 0.085 | +0.047 ± 0.015, -0.198 ± 0.105 | +0.037 ± 0.030, -0.272 ± 0.210 |
| 500 | uniform |  |  | +0.300 ± 0.001, -1.025 ± 0.010 | +0.047 ± 0.004, -0.168 ± 0.026 | +0.025 ± 0.013, -0.164 ± 0.088 |
| 500 | total | 0.01 | 11187 | +0.250 ± 0.001, -0.621 ± 0.005 | +0.033 ± 0.001, -0.072 ± 0.010 | +0.011 ± 0.006, -0.069 ± 0.029 |
| 500 | total | 0.15 | 12044 | +0.264 ± 0.001, -0.701 ± 0.005 | +0.037 ± 0.002, -0.097 ± 0.011 | +0.015 ± 0.007, -0.094 ± 0.039 |
| 500 | total | 0.5 | 12894 | +0.271 ± 0.001, -0.742 ± 0.006 | +0.039 ± 0.002, -0.109 ± 0.012 | +0.017 ± 0.008, -0.105 ± 0.048 |
| 500 | incremental | 0.01 | 60 | +0.298 ± 0.009, -1.204 ± 0.064 | +0.118 ± 0.015, -0.715 ± 0.105 | +0.146 ± 0.018, -1.064 ± 0.129 |
| 500 | incremental | 0.05 | 54 | +0.249 ± 0.010, -0.848 ± 0.070 | +0.110 ± 0.018, -0.659 ± 0.131 | +0.135 ± 0.022, -0.978 ± 0.156 |
| 500 | incremental | 0.15 | 69 | +0.177 ± 0.019, -0.330 ± 0.136 | +0.083 ± 0.026, -0.459 ± 0.190 | +0.078 ± 0.035, -0.569 ± 0.249 |
| 500 | incremental | 0.3 | 212 | +0.154 ± 0.012, -0.161 ± 0.089 | +0.061 ± 0.023, -0.300 ± 0.166 | +0.048 ± 0.037, -0.348 ± 0.266 |
| 500 | incremental | 0.5 | 438 | +0.142 ± 0.007, -0.072 ± 0.049 | +0.045 ± 0.016, -0.188 ± 0.115 | +0.032 ± 0.032, -0.229 ± 0.223 |

- **Finer steps make small dX worse for incremental sensitivity, as expected by the author of the method.** With 500 steps, going from dX = 0.5 to 0.01 leaves 60 active points instead of 438, and raises the H error from -0.07% to -1.20% with independent noise and from -0.23% to -1.06% with constant noise. With the original 50 steps there is no such trend.
- This is bias. Scatter does not grow steadily as dX shrinks: it is largest near dX = 0.15.
- For total sensitivity dX hardly matters at any number of steps, and small values remain slightly better.
- More steps with independent noise give more bias (uniform field, H: -0.26% at 50, -0.70% at 250, -1.03% at 500), while interpolated and constant noise do not depend on the number of steps. The number of noisy increments matters, not the number of steps.
- At 200 microstrain, 5 draws and 250 steps, incremental sensitivity shows the same trend: H errors of -23.5% at dX = 0.01, -14.5% at 0.15 and +3.0% at 0.5 with independent noise. But Y0 is then wrong by 12 to 16%, so no dX is usable.

Not shown: that the same holds when fields are updated during the fit, on real load histories with finer steps, or for large deformation.

## Tables 2 and 3 of the 2017 paper, and why the ranking of the fields differs

2026-12-23. `cargo run --release --example paper_2017 -- tables|reset 30|changes` (4.5 min, 29 min, 9 min on 4 threads). Marek, Davis and Pierron 2017, linear hardening: 150 microstrain of white noise on strain, 30 draws, incremental sensitivity, dX = 0.05, mesh 7 x 7. White noise is for comparison with the paper only.

**Result.** Table 3 comes out within 0.004 in Y0 and 0.012 in H if the stress update loses the plastic strain of a point whenever noise makes one of its steps elastic. Without that loss sensitivity-based fields still beat the uniform one, by less. In our noise study incremental fields lose because they are scaled by 30% of the internal work values; the paper used 15%.

### Specimen

```sh
uv run --project scripts/fe scripts/fe/specimen.py --shape paper-2017 --output <scratch> \
    --exact data/paper_2017_linear --points 150,150 --centroids --small-strain --clamped \
    --steps 100 --thickness 0.2 --e 199000 --nu 0.32 --y0 297.5 --h 3170 \
    --size 0.27 --size-at-cuts 0.2 --substeps 1 --threads 4
```

- CalculiX without geometric nonlinearity, 13996 CPS8R (paper: 12120 CPS8), 25 min. Strain is linear between element centroids, as with `griddata`. 17880 points.
- Inferred from the force curve, as the paper does not say: thickness 0.2 mm, and both ends held along x. Force at 0.039 and 0.060 mm is 1011.1 and 1088.4 N (paper 1011 and 1085), at 0.3 mm 1319 N. With only the bottom held along x it is 3% too low before yield.
- Mean e22 increment after yielding (steps 15 to 100): 178 microstrain (paper: 165).
- Without noise (Table 2), Y0 and H relative to the truth: uniform 0.999, 1.002 (paper 1.003, 0.994); incremental 0.998, 1.005 (paper 1.000, 1.001); total 0.999, 1.001.

### Table 3

Relative to the truth, Y0 / H. "Reset": plastic strain set to zero by an elastic step.

| Steps | Fields | Paper | Reset | Correct stress |
|---|---|---|---|---|
| 100 | uniform | 1.137 / 0 | 1.135 / 0 | 1.040 / 0.924 |
| 50 | uniform | 1.013 / 1.346 | 1.009 / 1.334 | 1.026 / 0.907 |
| 33 | uniform | 1.022 / 0.967 | 1.019 / 0.967 | 1.020 / 0.919 |
| 25 | uniform | 1.019 / 0.944 | 1.016 / 0.948 | 1.016 / 0.933 |
| 100 | incremental | 1.037 / 1.254 ± 13% | 1.034 / 1.243 ± 3% | 1.031 / 0.959 |
| 50 | incremental | 1.022 / 0.999 | 1.019 / 1.006 | 1.021 / 0.927 |
| 33 | incremental | 1.014 / 0.994 | 1.012 / 0.993 | 1.013 / 0.957 |
| 25 | incremental | 1.012 / 0.978 | 1.010 / 0.978 | 1.011 / 0.965 |
| 100 | total | | 1.139 / 0 | 1.037 / 0.938 |
| 50 | total | | 1.010 / 1.266 | 1.023 / 0.933 |
| 33 | total | | 1.016 / 0.975 | 1.017 / 0.945 |
| 25 | total | | 1.013 / 0.965 | 1.013 / 0.957 |

- Coefficients of variation not shown are at most 0.04% in Y0 (0.07% for incremental at 100 steps) and 0.54% in H. With the correct stress all fits converged, and six starts on the exact data and on two draws agree within 2e-6. With the reset 8 of 30 incremental fits at 100 steps did not settle to 0.1% and are left out.
- **The reset is inferred, not seen.** The code of 2017 is not here. `reference/matlab/vonMises.m` is correct, and has a line with the comment "Carry on PEEQ from previous time step (for elastic unloading)"; without that line it would reset. Exact data do not show the fault, since nothing unloads. With noise 13% of all point-steps at 100 load steps unload, hardening is lost each time, and H has no effect: the flat valley of Fig. 11d.
- Two other readings of the paper matter. (1) Noise on the engineering shear which Abaqus gives, so 75 microstrain on tensor shear; chosen on the uniform field alone, where 150 gives H 0.946 and 0.924 at 33 and 25 steps. (2) The "15 highest values" of 100 steps as 15% of any number of steps; always 15 values give incremental H of 0.900, 0.934 and 0.932 at 50, 33 and 25 steps.
- The reset hurts uniform and total fields most, as they use all steps after yielding. That exaggerated the advantage of incremental fields at 100 and 50 steps, and may be why the paper found that total sensitivity "failed to accurately identify the parameters".

### One change at a time, correct stress, 10 draws

Y0 / H relative to the truth. First column: the test of the paper at 50 steps. Second: our noise study, 200 microstrain, dX = 0.15, mesh 10 x 10, scaled by 30%.

| Incremental fields | Paper's test | `exact_linear` |
|---|---|---|
| (uniform field, for comparison) | 1.026 / 0.907 | 1.074 / 0.772 |
| scaled by the largest value | 1.013 / 0.990 | 1.036 / 0.958 |
| scaled by 10% | 1.018 / 0.948 | 1.048 / 0.869 |
| scaled by 15% | **1.021 / 0.927** | 1.057 / 0.807 |
| scaled by 30% | 1.029 / 0.869 | **1.077 / 0.666** |
| scaled by 100% | 1.035 / 0.825 | 1.090 / 0.576 |
| dX 0.05 | base | 1.075 / 0.683 |
| dX 0.15 | 1.021 / 0.931 | base |
| mesh 7 x 7 | base | 1.078 / 0.673 |
| mesh 10 x 10 | 1.021 / 0.928 | base |
| fields and scale computed again at every evaluation | 1.022 / 0.925 | 1.078 / 0.662 |

- **The scale decides the ranking on both specimens**; nothing else tried does. Noise level and shear noise move all fields together.
- Likely reason: incremental sensitivity to Y0 gives work in a few steps only. A mean over more steps than that is small, so the Y0 field gets a large weight, and with it the noise in all later steps. Total fields hardly react (H 0.823 to 0.848 on `exact_linear`), nor does anything without noise.
- Total fields beat the uniform one everywhere here, whatever the scale. With incremental fields the result depends on a parameter with no physical argument behind it.
- Smaller shares are better in both tests, down to the largest value alone. Both have white noise and linear hardening, so this is not yet a reason to change the default of 30%.
- Updating the fields inside the cost function (equation 8 read literally) hardly changes the result, but has a false minimum with H about 5 times too high from some starts, on exact data too.
- Excluded as cause of the 0 and 1.346 in the paper: number of steps, live fields, starts and bounds, and options 1 and 2 of `vonMises.m` for elastic unloading (tried in a separate program: uniform H of 0.86 and 0.92 at 100 and 50 steps with option 1, 0.59 and 0.84 with option 2, two draws, noise on tensor shear).

## Hill48 in the fast path

`src/fast/hill.rs` (theory in its header), with linear, Swift and Ludwik hardening. Everything here comes from `cargo run --release --example hill48 -- bench | study 30 20 | real 16` and `tests/hill_fast.rs`.

### Accuracy

Largest difference from `HillPlasticity`, whole `full_data` strain, three anisotropic sets, angles 0, 30, 45 and 90, small and large deformation:

| Hardening | Stress, MPa | Plastic strain |
|---|---|---|
| linear | 4.0e-5 | 1.4e-9 |
| Swift | 4.2e-5 | 1.6e-9 |
| Ludwik | 4.3e-5 | 1.6e-9 |

- With isotropic parameters it matches the von Mises kernel within 6.5e-7 MPa.
- The Jacobian matches central differences within 7.1e-6 of its largest value, for every parameter, hardening law and angle.
- Results are bitwise equal on 1, 2 and 4 threads. SSE2, AVX2 and AVX-512 all meet the limits above.
- Sensitivity-based fields for all five parameters (30 degrees, large deformation, total and incremental) match an independent Python version (`tests/hill_sbvf_reference.py`): nodal displacements within 1.1e-5 of the largest, scale 4.6e-9, internal work 2.7e-8.

### Timings

2026-12-23, `hill48 -- bench`, `full_data`, minimum / median in ms. Rolling direction at 30 degrees for the single steps. Another agent may have used the machine; the load average was about 2 before the run.

| Model | Threads | Stress | Work and Jacobian, small | Same, large deformation | Update of all fields, large | Identify, uniform | Identify, total | Identify, incremental |
|---|---|---|---|---|---|---|---|---|
| von Mises, linear | 1 | 3.18 / 3.29 | 6.21 / 6.34 | 6.74 / 6.85 | 27.3 / 27.4 | 25.6 / 25.8 | 139 / 140 | 154 / 154 |
| von Mises, linear | 4 | 1.37 / 1.91 | 1.74 / 1.86 | 1.94 / 2.16 | 9.29 / 9.48 | 7.74 / 8.29 | 48.6 / 49.8 | 52.4 / 52.7 |
| von Mises, linear | 8 | 1.45 / 1.53 | 1.82 / 1.93 | 2.19 / 2.3 | 11.8 / 12.1 | 7.56 / 7.93 | 56 / 56.6 | 61.5 / 62 |
| Hill48, linear | 1 | 6.35 / 6.41 | 12.5 / 12.7 | 13.8 / 13.9 | 77 / 77.2 | 190 / 191 | 1203 / 1207 | 1532 / 1536 |
| Hill48, linear | 4 | 1.95 / 2.28 | 3.78 / 3.98 | 4.24 / 4.7 | 26.7 / 27.1 | 58.8 / 59.3 | 408 / 410 | 524 / 545 |
| Hill48, linear | 8 | 2.05 / 2.21 | 3.87 / 4.06 | 4.25 / 4.44 | 29.8 / 30.2 | 60.7 / 62.9 | 457 / 457 | 577 / 578 |
| Hill48, Swift | 1 | 15.6 / 15.6 | 22.3 / 22.4 | 23.6 / 23.8 | 156 / 156 | 409 / 412 | 3179 / 3183 | 2651 / 2659 |
| Hill48, Swift | 4 | 4.85 / 5.01 | 6.94 / 7.26 | 8.97 / 9.27 | 61.2 / 62.5 | 130 / 130 | 1063 / 1073 | 1079 / 1081 |
| Hill48, Swift | 8 | 4.42 / 4.59 | 6.42 / 6.79 | 6.88 / 7.18 | 50.3 / 51.1 | 120 / 122 | 1019 / 1032 | 852 / 857 |
| Hill48, Ludwik | 1 | 17.3 / 17.5 | 24.4 / 24.6 | 25.6 / 25.8 | 168 / 169 | 452 / 452 | 3246 / 3250 | 3255 / 3258 |
| Hill48, Ludwik | 4 | 6.81 / 6.91 | 8.98 / 9.5 | 9.44 / 9.88 | 65.7 / 66.4 | 171 / 172 | 1294 / 1304 | 1303 / 1306 |
| Hill48, Ludwik | 8 | 4.98 / 5.14 | 7.12 / 7.48 | 7.57 / 7.92 | 54 / 54.6 | 133 / 135 | 1029 / 1035 | 1040 / 1043 |

- Identification is with small strain and synthetic forces of the model itself, from 7 to 33% off the truth for Hill48 and from (120, 500) for von Mises. **Von Mises uses one test, Hill48 three** (0, 45 and 90 degrees), because one test and a uniform field do not determine it: Swift then stops at the limit of 100 evaluations.
- Evaluations + updates: von Mises 4, 7 + 3, 9 + 3; Hill48 linear 5, 7 + 3, 9 + 4; Swift 6, 11 + 4, 10 + 3; Ludwik 6, 9 + 4, 9 + 4.
- Stress on 1 thread costs 2.0 times von Mises with linear hardening, 4.9 times with Swift and 5.4 times with Ludwik. The power law needs a logarithm and an exponential; a Taylor series replaces repeated ones, which took Swift from 26.7 to 15.6 ms.
- 8 threads are sometimes slower than 4 in the long runs, where the processor throttles.
- Von Mises is as fast as before. Old and new build in alternation from (120, 500), 6 runs of 6 each, minimum / median of medians in ms:

| Dataset, fields | Threads | Before | After |
|---|---|---|---|
| `full_data` small, uniform | 1 | 32.4 / 33.0 | 32.0 / 32.7 |
| | 8 | 7.87 / 8.16 | 7.85 / 8.24 |
| `full_data` large, uniform | 1 | 35.4 / 35.9 | 35.0 / 35.5 |
| | 8 | 8.68 / 9.02 | 8.60 / 9.07 |
| `full_data` large, total | 1 | 165 / 169 | 166 / 170 |
| | 8 | 50.9 / 52.1 | 51.1 / 52.6 |
| `full_data` large, incremental | 1 | 344 / 347 | 348 / 351 |
| | 8 | 107 / 109 | 106 / 109 |
| `exact_linear`, uniform | 1 | 25.1 / 25.4 | 24.7 / 25.1 |
| | 8 | 5.85 / 6.37 | 5.70 / 6.34 |

- A first version made the sensitivity-based von Mises fits 8% slower: a closure given to `bool::then` lost AVX-512, like those given to `array::map`.

### What identifies the parameters: synthetic tests

Truth Y0 = 180, H = 1500, s22 = 160, s33 = 210, s12 = 95, small strain, strain of `full_data`, stress from the scalar reference.

**How the test is made fair.** The strain comes from a von Mises specimen, so its Hill48 stress is not in equilibrium. A force which balances the uniform field would not balance any other field, and only sensitivity-based fields would be charged with that model error. So the external work of every field is set to the internal work of the true stress, which is what the principle of virtual work gives for a real specimen. The residuals are `∫ (σ(p) - σ_true) : ε* dV`. This also removes any error of the measured force, of the area and of missing edge data, so it is a best case. Force noise enters as noise times the virtual displacement of the loaded edge.

30 starts, log-spread over (60 to 500, 100 to 8000, 60 to 500, 60 to 500, 30 to 300), which are also the bounds. "Recovered" is every parameter within 1%. "Ratio" is the largest over the smallest singular value of the Jacobian for relative parameter changes. The noise columns give the largest error over the five parameters as |mean| and standard deviation, in %, from 20 draws; these fits start at the truth.

| Tests | Fields | Ratio | Recovered | Force noise 10 N | Strain noise 20e-6 | Strain noise 200e-6 |
|---|---|---|---|---|---|---|
| 0 | uniform | 1530 | 21 / 30 | 2.2, 12.8 | 3.9, 1.1 | 216 (bound) |
| 0 | total | 197 | 30 / 30 | 0.2, 0.5 | 1.0, 0.1 | 78, 1.3 |
| 0 | incremental | 39 | 30 / 30 | 0.1, 1.0 | 0.2, 0.1 | 27, 1.1 |
| 45 | uniform | 2426 | 5 / 30 | 2.5, 16.6 | 10.9, 2.0 | 433 (bound) |
| 45 | total | 147 | 30 / 30 | 0.1, 0.3 | 0.5, 0.04 | 22, 0.2 |
| 45 | incremental | 119 | 30 / 30 | 0.2, 1.4 | 0.5, 0.2 | 15, 1.3 |
| 90 | uniform | 1125 | 21 / 30 | 1.7, 8.1 | 4.4, 1.1 | 216 (bound) |
| 90 | total | 222 | 30 / 30 | 0.2, 0.7 | 0.4, 0.05 | 65, 10 |
| 90 | incremental | 48 | 29 / 30 | 0.2, 1.0 | 0.6, 0.2 | 38, 1.3 |
| 0 + 45 + 90 | uniform | 54 | 24 / 30 | 0.1, 0.5 | 0.2, 0.04 | 15, 0.4 |
| 0 + 45 + 90 | total | 30 | 30 / 30 | 0.1, 0.2 | 0.1, 0.01 | 8.3, 0.2 |
| 0 + 45 + 90 | incremental | 19 | 30 / 30 | 0.1, 0.4 | 0.2, 0.04 | 13, 0.3 |

- **Sensitivity-based fields cure the second minima in a single test.** With exact data one test is enough. The one failure, incremental at 90 degrees, ends on three bounds with a cost of 1.6, so it is recognisable.
- **At 45 degrees the uniform field has a mirror solution.** (160.1, 1188, 179.8, 210.1, 95.0) is the truth with s11 and s22 exchanged. Its residual is 0.3 N RMS, invisible in a real test. A specimen with left-right symmetry looks the same with rolling and transverse direction exchanged, and only the sign of the shear, which the uniform field ignores, tells them apart. There are two more minima at 0.9 and 1.4 N RMS.
- **Several tests alone do not cure it all.** Three tests with the uniform field have one false minimum, (201.3, 2148, 177.1, 107.0, 200.2), at 86 N RMS: 6 of 30 starts end there. It is easy to reject by its residual.
- **Against force noise** both cures work: scatter falls from 8 to 17% to at most 1.4% with sensitivity-based fields and 0.5% with three tests.
- **Strain noise is not cured.** At 200 microstrain, unsmoothed and independent in every step, every combination is biased, by 8% at best. Scatter is far smaller than the bias, so repeated tests or the spread between starts do not reveal it. At 20 microstrain the bias is at most 1% with sensitivity-based fields. The cause was studied with von Mises: the averaged stress lies inside the convex yield surface, and changes of the noise between steps make it worse (see "How noise causes bias"). Not repeated for Hill48.
- The uniform-field failures at 0 and 90 degrees mostly stop at the limit of 500 evaluations in a flat valley, not at a minimum. More evaluations might recover some.
- Up to 20 of 20 noisy fits at 200e-6 did not meet the step tolerance (total at 90 degrees); they are included.

### Real test at 45 degrees

`data/dn45`, large deformation, E = 200000, 21832 points x 37 steps, 16 starts spread over the bounds. Bounds for Ludwik: Y0 80 to 300, K 100 to 1500, n 0.1 to 0.9, s22 and s33 80 to 300, s12 45 to 180. "RMS" is the force residual of the uniform field at the fitted parameters.

| Model, fields | Y0 or K | K or e0 | n | s22 | s33 | s12 | RMS, N | Starts ending there |
|---|---|---|---|---|---|---|---|---|
| Isotropic Ludwik, reference values | 164 | 459 | 0.43 | | | | 559 | |
| Isotropic Ludwik, fitted | 171 | 473 | 0.405 | | | | 134 | |
| Hill, Ludwik, uniform | **80** | 154 | 0.537 | 144.9 | 114.9 | 144.8 | 86 | 13 / 16 |
| Hill, Ludwik, total | 172.2 | 530.0 | 0.511 | 171.5 | 185.8 | 103.6 | 144 | 16 / 16 |
| Hill, Ludwik, incremental | **80** | 160 | 0.547 | 143.7 | 125.8 | 115.9 | 124 | 2 / 16 |
| Hill, Ludwik, incremental, second | 86.1 | 328.6 | 0.137 | **80** | 83.4 | 45.8 | 289 | 12 / 16 |
| Hill, Swift, uniform | 582 | 0.008 | 0.218 | **80** | 97.2 | 158.4 | 82 | 4 / 16 |
| Hill, Swift, total | 258 | 0.016 | 0.223 | 149.0 | 163.3 | 119.0 | 142 | 1 / 16, not converged |
| Hill, Swift, total, second | 535.6 | 0.006 | 0.210 | 183.4 | 197.6 | 109.5 | 169 | 15 / 16 |
| Hill, Swift, incremental | 294 | **1e-4** | 0.087 | 137.3 | 157.5 | 95.2 | 348 | none of 16 converged |

Values in bold are on a bound.

- **Only the Ludwik fit with total fields is well posed**: same result from all 16 starts, nothing on a bound. Y0, K and the yield stresses move by at most 3.3% with mesh 6 x 6 to 14 x 14 or dX 0.05 to 0.3. It is close to isotropic in s22.
- **It agrees with the published fit** (added later the same day). The data are specimen DN-45-3 of the 2020 paper in `reference/papers`, which gives 174.3, 504.4, 0.51, 176.7, 190.5, 106.3 with total fields (Table 5). The fit above was made before the paper was at hand and differs by -1.2, +5.1, +0.2, -2.9, -2.5 and -2.5%. Both use the same data, so this checks the method and not the material; the dogbone tests give 164.0, 459, 0.43, 166.3, 201.2, 94.1.
- Incremental fields disagree completely and end on bounds with every setting tried. The paper found them worse too: once the whole region yields, they use little of the data. The Swift fit with total fields has two optima: the better one was reached once and has a different hardening curve. The force residual of the Ludwik fit is no better than that of the best isotropic model.
- At 45 degrees a single test cannot be checked against another direction, and the study above shows that strain noise biases the result without increasing the spread. A test at 0 or 90 degrees would decide more than any further fitting.
- Internal over external work is 1.04, 0.98 and 1.09 to 1.12 in the first three steps for every fit, so forces or strains there are off by several percent whatever the model.
- `dn45` is not in `src/datasets.rs`, whose table needs true parameters.

## Identification from raw displacements on the command line

2026-12-23, `cargo run --release -- <dataset> --threads 4 --repeats 20`, centred window (`full_data_displacement` with `--window matlab`), large deformation, uniform field. Minimum / median in ms, on a machine shared with another build.

| Dataset | Load | F and areas | Prepare | From (210, 1600) | From (120, 500) | From (350, 4000) |
|---|---|---|---|---|---|---|
| `full_data_displacement` | 45.7 / 48.4 | 85.5 / 95.5 | 26.0 / 41.0 | 14.0 / 20.3 | 20.8 / 31.8 | 21.2 / 35.9 |
| `image_clean` | 61.7 / 75.8 | 99.4 / 115 | 21.6 / 36.4 | 12.2 / 19.8 | 20.0 / 30.9 | 21.5 / 28.8 |

- F and areas (smoothing, derivatives and cell areas of 50 steps on a 110 x 208 grid) is the slowest step, longer than loading.
- The command line reproduces the values of `dic_study` and `tests/displacement.rs` for both windows, both formulations and all three choices of virtual fields.
- The three named datasets are trimmed as `full_data`. The next section has them untrimmed.
- These times were taken on a loaded machine, see "Faster F and areas".

## Ragged outlines: the image datasets without a trim

2026-12-23, `cargo run --release -- <dataset> --trim none`, issue 17, uniform field, large deformation. A point without a measured neighbour on either side along an axis has no derivative and no size there, so it is dropped from F, areas and coordinates. Its displacement still serves the smoothing and differences of its neighbours. So no other point changes, dropping cannot isolate further points, and values inside a trim are the same with and without it, to the last bit.

All three grids drop the same 4 of 17487 points: (0, 9), (0, 199), (109, 4) and (109, 204), row and column from 0. That is 0.157 mm³ of area times thickness, 0.023% of the specimen, and at most about 0.05 MPa in Y0. The height of the region (17.80 mm, 110 rows) does not change, because each row keeps its other points. A row or column which is dropped entirely leaves the height as well.

| Dataset | Method | E | Trimmed: Y0, H | Untrimmed |
|---|---|---|---|---|
| `full_data_displacement` | MATLAB window | 205000 | 210.53, 1527.7 | 214.16, 1428.2 |
| | Gaussian, sigma 2 | 205000 | 210.54, 1525.7 | 214.01, 1425.4 |
| | linear fit, sigma 2.7, modes | 200500 | 209.39, 1590.6 | 209.37, 1585.1 |
| `image_clean` | MATLAB window | 205000 | 210.68, 1522.0 | 214.33, 1420.0 |
| | Gaussian, sigma 2 | 205000 | 210.73, 1518.4 | 214.21, 1416.6 |
| | Gaussian, sigma 2 | 200500 | 211.43, 1484.6 | 214.99, 1379.5 |
| | linear fit, sigma 2.7, modes | 205000 | 208.81, 1617.6 | 208.73, 1614.3 |
| | linear fit, sigma 2.7, modes | 200500 | 209.47, 1585.2 | 209.45, 1579.0 |
| `image_noise1pc` | MATLAB window | 205000 | 211.36, 1515.9 | 214.82, 1423.1 |
| | Gaussian, sigma 2 | 205000 | 211.38, 1512.8 | 214.68, 1420.2 |
| | linear fit, sigma 2.7, modes | 200500 | 209.77, 1587.9 | 209.76, 1583.8 |

- **Without a trim the Gaussian window loses 100 MPa of H and gains 3.5 MPa of Y0.** The untrimmed grid adds rows 0, 108 and 109. There the window is cut across the loading direction, which biases F22, the main component. The linear fit on the same points and areas moves by at most 0.1 MPa and 6.3 MPa, so neither the areas nor the dropped points are the cause. Trim the loaded ends if the Gaussian window is used.
- Neighbours along both axes always determine a plane, so the local fit drops no further points.

## Faster F and areas

2026-12-23, issue 17, `image_clean`, 50 steps of 110 x 208 points, trimmed as `full_data`, from displacements in memory to F and areas. Old and new version in alternation in one process, 30 runs each, in memory which earlier runs had used. Minimum / median in ms.

| Method | Threads | Before | After | Largest change of F |
|---|---|---|---|---|
| Gaussian, sigma 2 (default) | 1 | 121 / 124 | 18.7 / 19.1 | 6.4e-15 |
| | 4 | 34.7 / 37.5 | **4.8 / 5.2** | |
| | 8 | 37.7 / 38.6 | 6.3 / 7.0 | |
| linear fit, sigma 2.7 | 1 | 186 / 189 | 24.4 / 25.4 | 2.7e-15 |
| | 4 | 58.7 / 61.4 | 9.1 / 9.5 | |
| | 8 | 65.9 / 68.9 | 9.6 / 10.2 | |
| linear fit, sigma 2.7, modes | 1 | 245 / 248 | 33.0 / 33.8 | 2.6e-13 |
| | 4 | 82.7 / 85.9 | **11.4 / 12.8** | |
| | 8 | 87.7 / 91.4 | 12.8 / 14.1 | |

The change of F is the largest at any point and step of the three image datasets. Y0 and H change by less than 1e-9 and 1e-7 MPa. A second pass was up to 25% slower on 8 threads, from throttling. `full_data_displacement` on 4 threads: linear fit with modes 170 / 176 before, 11.0 / 12.5 after.

On the command line (`--repeats 30`), minimum / median in ms on 1, 4 and 8 threads: Gaussian 119 / 121, 39.8 / 42.0 and 51.4 / 53.9 before, 18.4 / 18.7, 6.7 / 8.3 and 8.8 / 9.2 after; linear fit with modes 39.3 / 39.7, 16.9 / 18.1 and 19.1 / 20.4 after.

- **The 93 ms were a busy machine.** Areas take 0.7 ms, and 4 and 8 threads are equally fast. With four other processes computing, the old command line takes 96 / 98 ms on 4 threads (14.0 / 14.4 after), alone 40 / 42.
- **A plane fit needs no window by window solution at edges.** With separable weights, the slopes are combinations of three sums of u over the window, S00, S10 and S01. The combination depends on the grid only, and comes from the same sums without u. So all points, at edges too, take five passes of 19 weights per step and component. This holds for any spacing along each axis, if columns and rows are straight. Before, only complete windows on a grid regular to 1e-9 were separable, which MatchID coordinates with six digits are not.
- **A single identification pays for fresh memory.** In a process which only ran on 4 threads, the Gaussian method takes 8.9 / 9.9 ms (39.7 / 40.7 before) and the fit with modes 11.2 / 12.7 (89.8 / 93.7). If the allocator keeps freed memory, the Gaussian method returns to 4.8 / 5.1. One run of the command line takes 7.5 to 9.6 ms, and 14.5 ms with the linear fit and modes.
- The Gaussian window was already separable; the gain is from SIMD, buffers which stay in the second-level cache, and a weight sum computed once instead of at every step.
- Modes in time took 31 ms, now 4.5: products of every two steps and the projection are matrix products over blocks of 256 points.
- Aligning buffers to cache lines took the plane fit from 15 to 11 ms (50 steps, 1 thread).
- **What limits it now is memory.** F is 35 MB and the displacements are 18 MB, both beyond the 8 MB cache. On 1 thread the filters need about 4 of the 19 ms of the Gaussian method, and touching new memory for F up to 7 ms. More threads than 4 do not help. To go further, the solver would have to take F in the order of its blocks, or in single precision, instead of one array per component and step.
- Fits of order 2 and above, and grids with bent lines, still use the old way; only their modes are faster.

## Test data from CalculiX, and the linear fit on a second specimen

2026-12-23, `scripts/fe`, issue 10. CalculiX 2.23 from conda-forge, SPOOLES solver, 6 threads.

### Against Abaqus

The notched specimen behind `full_data`: mesh, grips and thickness of the Abaqus input (6488 S4R), displacement of the grips from its results, E = 200500. Differences to the nodal displacements over 6699 nodes and to `data/full_data/FGlob.csv`, `scripts/fe/compare_abaqus.py`. `Thin` is a model of 0.015 mm (0.15 for CPS4R) with the force scaled to 1.5 mm.

| Element | Thickness | Force, step 0 / 5 / 20 / 49, % | Ux, Uy RMS, step 49, 1e-3 mm | Max | Time |
|---|---|---|---|---|---|
| CPS4R, S4R | 1.5 | +0.12 / 0.48 / 0.91 / 1.04 | 1.42, 4.17 | 11.7 | 15 s, 44 s |
| CPS4R, each split in 4 | 1.5 | +0.11 / 0.45 / 0.84 / 0.93 | 1.36, 4.07 | 11.7 | 143 s |
| CPS4 | 1.5 | +0.17 / 0.43 / 0.73 / 0.90 | 1.09, 2.57 | 6.9 | 23 s |
| CPS4 | thin | +0.12 / 0.33 / 0.65 / 0.83 | 1.06, 2.64 | 7.1 | 23 s |
| CPS4R | thin | +0.09 / 0.18 / 0.37 / 0.62 | 0.51, 0.77 | 3.9 | 15 s |
| CPS8R | 1.5 | +0.11 / 0.17 / 0.14 / 0.14 | 0.19, 0.29 | 1.1 | 163 s |
| **CPS8R** | **thin** | **+0.01 / 0.04 / 0.05 / 0.06** | **0.06, 0.03** | **0.25** | **237 s** |

- Rounding of the Abaqus coordinates to six digits accounts for 0.020 and 0.024 of the RMS (step 0), so up to step 10 the last row agrees within it. The last displacement is 0.5 mm.
- **CalculiX has no true plane stress or shell element.** It makes a layer of solids whose thickness strain varies in the plane. In a sheet as thick as its strain gradients are long, that should take shear through the thickness and stiffen it, and the thin model indeed comes closer to Abaqus. Four-node elements stay 0.6 to 0.8% too stiff even so, and splitting CPS4R at the real thickness hardly helps. That part is not explained. CPS4R at 0.015 mm is useless (+14%), probably from its hourglass stiffness.
- The remaining 0.06% is not explained. This text said that CalculiX hardens in Kirchhoff stress, but it does not: see "Ludwik hardening". J - 1 = 0.4 (s11 + s22) / E is 0.06% at 300 MPa, so a shell which takes its thickness from constant volume, without J, would give this difference. That is not checked.
- The rounding also limits the "exact" displacements of the first specimen: without smoothing they have 27e-6 of noise in F, those from CalculiX 3e-6.

### Second specimen

`fe_hole_notches`: sheet 24 x 44 mm, 1.5 mm thick, hole of radius 3 mm off centre, notches of radius 2.5 and 1.5 mm on opposite edges at different heights, pulled to 0.4 mm at (step / 50)^1.5. E = 200500, nu = 0.3, Y0 = 210, H = 1600. 18544 points at 0.162 mm, 50 steps. Largest principal strain at the end: median 0.5%, 95% of points below 4.1%, maximum 11.6%. The first specimen has notches of radius 13.5 mm.

With exact strain and F (`fe_hole_notches_exact`), large deformation, the parameters return: uniform 210.06, 1605.6; total 210.10, 1604.3; incremental 210.11, 1602.9.

Stress in the exact set is extrapolated within each element from its 2 x 2 integration points. Against a stress update on the exported strain it differs by 0.005 MPa RMS in the elastic steps and by 2 to 5 MPa once points yield, with single edge points up to 235 MPa off. So take the strain or F as exact, not the stress at edges.

The mesh has 4012 elements, 0.25 mm at the cuts and 0.7 mm elsewhere, and four increments per load step: 572 s (9 to 14 minutes for other settings). Eight increments change displacements by at most 0.15 µm, the force by at most 0.007% and H without smoothing by 1 MPa. A mesh of 7166 elements, 0.15 and 0.5 mm, changes displacements by at most 0.4 µm, the force by 0.003%, H without smoothing by up to 4 MPa and nothing at sigma 2.6.

### Noise without images

`scripts/fe/noise.py` draws independent noise per pixel and fits a quadratic to it over each subset of 21 pixels, cut at the outline; a new draw for every image and one for the reference. Against pyvale on images with independent noise, first specimen, in pixels:

| | pyvale | model |
|---|---|---|
| Correlation 1, 2, 3 points apart; diagonal | 0.33, 0.02, 0.00; 0.04 | 0.33, 0.04, 0.00; 0.04 |
| Ux, Uy, one image, complete subsets | 0.0120, 0.0109 (fitted) | 0.0120, 0.0109 |
| Ux, Uy, edge points | 0.0139, 0.0152 | 0.0136, 0.0123 |

On the first specimen, exact FE displacements plus this noise, three draws, E = 200500:

| Method | Data | Uniform: Y0, H | Total | Incremental |
|---|---|---|---|---|
| Gaussian, 2 | images | 214.72, 1395 | 212.95, 1467 | 214.94, 1270 |
| | noise model | 214.41, 1408 | 212.99, 1463 | 215.20, 1274 |
| linear 2.7, modes | images | 210.00, 1562 | 209.29, 1611 | 209.86, 1561 |
| | noise model | 209.78, 1578 | 209.71, 1592 | 210.34, 1558 |

What remains (-16, +19 and +3 MPa in H of the linear fit) resembles the error of DIC without noise (clean - exact), which the model leaves out: -24, +16 and -5 MPa.

### Does the linear fit with its width rule carry over?

**Better than the Gaussian average for the uniform and total fields, but with a bias of 2 to 3% in Y0 that the first specimen did not show. For incremental fields it fails with the automatic number of modes.** The rule was used unchanged: noise 118e-6 to 119e-6 at sigma 2, so sigma 2.6 (in all five draws).

`cargo run --release --example smoothing_study -- --trim none --method LIST data/fe_hole_notches data/fe_hole_notches NOISY...`, noise from seeds 1 to 5.

Mean of five noise draws ± standard deviation of one. "Curve" is the RMS error of Y0 + H ep relative to the truth over ep = 0 to 5%, RMS over the draws.

| Method | Uniform: Y0, H, curve | Total | Incremental |
|---|---|---|---|
| Gaussian, 2 (default) | 223.2 ± 0.6, 1101 ± 32, 3.1% | 216.0 ± 0.2, 1236 ± 10, 2.3% | 210.9 ± 0.3, 1351 ± 18, 2.4% |
| Gaussian, 2, modes | 218.3 ± 0.6, 1214 ± 29, 2.3% | 209.9 ± 0.2, 1419 ± 10, 2.0% | 199.4 ± 0.6, 1943 ± 35, 2.4% |
| linear 1.75, modes | 213.7 ± 0.7, 1264 ± 38, 2.5% | 210.3 ± 0.3, 1489 ± 12, 1.1% | 204.2 ± 1.0, 1808 ± 61, 1.4% |
| linear 2, modes | 210.0 ± 0.8, 1432 ± 43, 1.8% | 208.1 ± 0.3, 1563 ± 11, 1.1% | 199.6 ± 1.0, 2034 ± 59, 2.6% |
| linear 2.25, modes | 207.4 ± 0.8, 1536 ± 45, 1.7% | 206.3 ± 0.3, 1614 ± 10, 1.4% | 196.6 ± 0.9, 2174 ± 58, 3.4% |
| **linear 2.6 (rule), modes** | **204.9 ± 0.9, 1618 ± 47, 1.9%** | **204.5 ± 0.3, 1665 ± 10, 1.7%** | **195.7 ± 2.5, 2185 ± 143, 3.6%** |
| linear 3, modes | 202.8 ± 0.8, 1664 ± 36, 2.4% | 202.7 ± 0.3, 1713 ± 9, 2.0% | 200.6 ± 0.6, 1853 ± 36, 2.2% |
| linear 4, modes | 197.9 ± 0.6, 1739 ± 26, 3.7% | 198.5 ± 0.2, 1817 ± 7, 3.0% | 196.0 ± 0.4, 2010 ± 26, 3.1% |

Exact displacements, bias from the grid and smoothing alone:

| Method | Uniform | Total | Incremental |
|---|---|---|---|
| no smoothing | 209.84, 1617 | 209.97, 1602 | 209.83, 1610 |
| Gaussian, 2 | 216.20, 1326 | 208.27, 1488 | 202.96, 1736 |
| linear, 2 | 206.12, 1632 | 206.12, 1643 | 205.58, 1678 |
| linear, 2.6 | 203.82, 1666 | 204.06, 1685 | 203.28, 1742 |
| linear, 4 | 197.75, 1743 | 198.53, 1815 | 197.27, 1936 |

- **The width of the rule is somewhat too large here.** The best is about 2 to 2.5 for the uniform field and 1.75 to 2 for total sensitivity. The minimum is flat for the uniform field (1.7 to 1.9% from 2 to 2.6), less so for total (1.1 against 1.7%). H alone is best near the width of the rule for the uniform field, Y0 alone at 1.75 to 2 for both.
- The rule limits noise only. It cannot see that this specimen has features a quarter to a ninth as large, where a plane over the same window misses more curvature: at 2.7, smoothing alone lowers Y0 by 3.1%, against 0.4% on the first specimen. The good balance of the two errors there does not carry over, as the log warned.
- A cubic fit (sigma 5, edge weight 0.1) is no cure: 212.4, 1464 for total, but 214.9 ± 2.4, 1669 ± 104 for the uniform field.

**The automatic number of modes is too small for incremental fields.** With noise it keeps 8 or 9 modes, without noise 23. H of incremental sensitivity at sigma 2.6 against the modes kept:

| Modes | 6 | 8 | 9 | 10 | 12 | 16 | 20 | all |
|---|---|---|---|---|---|---|---|---|
| exact | 2593 | 1894 | 1787 | 1736 | 1742 | 1745 | 1742 | 1742 |
| three noisy sets | 2122 | 2250 | 2176 | 1783 | 1737 | 1742 | 1744 | 1710 |

- Cutting the exact history to 8 modes already adds 150 MPa, so this is a loss of signal: modes 8 to 12 lie below the noise in amplitude, but matter to incremental fields, presumably because they carry the onset of yielding. On the first specimen, 8 modes change exact H by 4 MPa, and 6 by 102.
- With 12 modes, incremental fields give 203.3, 1737 at the width of the rule, and 206.2, 1619 at 2.25. The uniform and total fields hardly depend on the number. 12 was found knowing the truth, so it is a diagnosis and not a new default.
- Until this is settled, check incremental fields for a dependence on `--modes`. A large change is the warning, and needs no truth.

Limits: one shape, one material, one noise level; the error of DIC without noise is left out, and may be larger at these tighter edges.

## Local fit with and without modes in time, on both specimens

2026-12-23, command line, E = 200500, large deformation, Y0 / H. Mean of three noise sets from images (first specimen) and of five draws of the noise model (second). Truth 210 / 1600.

| Specimen | Method | Uniform | Total | Incremental |
|---|---|---|---|---|
| first | Gaussian, sigma 2 | 214.7 / 1395 | 213.0 / 1467 | 214.9 / 1270 |
| | linear 2.3, all modes | 212.4 / 1508 | 211.4 / 1560 | 212.3 / 1404 |
| | linear 2.65, all modes | 211.1 / 1544 | 210.3 / 1591 | 210.7 / 1494 |
| | linear 2.65, automatic modes | 210.1 / 1557 | 209.4 / 1607 | 210.2 / 1545 |
| second | Gaussian, sigma 2 | 223.2 / 1101 | 216.0 / 1236 | 210.9 / 1351 |
| | linear 2.3, all modes | 212.1 / 1446 | 210.8 / 1479 | 206.9 / 1576 |
| | linear 2.65, all modes | 207.6 / 1570 | 206.9 / 1593 | 203.2 / 1728 |
| | linear 2.65, automatic modes | 204.6 / 1625 | 204.3 / 1671 | 196.2 / 2153 |

Without modes in time, the linear fit has a smaller error in H than the Gaussian in every column, on both specimens. Automatic modes help on the first specimen and fail for incremental fields on the second. Both specimens have now been seen, so a choice made from this table needs a third one as a test.

## New defaults

2026-12-23. From raw displacements the default is now the local linear fit, sigma 2.65, all modes in time; `full_data`, `full_data_displacement`, `image_clean` and `image_noise1pc` have E = 200500. `cargo run --release -- <dataset> --fields <f> --threads 4 --repeats 20`: large deformation, dX = 0.15, mesh 10 x 10, selective updating, from (210, 1600); the other two starts agree to the digits shown. Truth 210 / 1600. Y0 / H in MPa, then SSR (uniform in N², sensitivity-based fields scaled, without unit).

| Dataset | Uniform | Total | Incremental |
|---|---|---|---|
| `full_data` (stored F) | 211.30 / 1491.6, 10876 | 210.19 / 1536.5, 6.0e-5 | 210.97 / 1471.4, 9.6e-4 |
| `full_data_displacement` | 209.45 / 1589.2, 2240 | 209.12 / 1617.9, 1.2e-5 | 209.48 / 1597.9, 1.5e-4 |
| `image_clean` | 209.55 / 1584.0, 4784 | 209.10 / 1620.1, 2.5e-5 | 209.01 / 1599.5, 5.8e-4 |
| `image_noise1pc` | 209.88 / 1587.3, 18971 | 209.10 / 1630.0, 5.4e-5 | 209.90 / 1545.9, 7.4e-4 |
| `fe_hole_notches` | 203.63 / 1668.4, 3086 | 203.90 / 1688.8, 3.6e-5 | 203.11 / 1746.7, 4.8e-4 |

- `full_data` holds a stored F, smoothed by MATLAB, so only E changed for it.
- `fe_hole_notches` has exact displacements: its -3% in Y0 is the bias of the fit at tight notches.
- The width suggested from the noise is 2.0, the least the rule gives, for all four datasets from displacements. The noise it sees is only that which changes between load steps.
- F and areas: 11 to 14 ms minimum on 4 threads, 50 steps.
- Older tables were made with other defaults. For those on raw displacements add `--method gaussian` (implied by `--window` and `--smoothing none`); where they used `--method linear` without `--modes`, add `--modes auto`; for E = 205000 on the image datasets add `--youngs-modulus 205000`. `dic_study` and `bench_fast` keep 205000.

## Spurious elastic unloading

2026-12-23. Noise can take a yielding point back inside the yield surface for a step. Options for a step which is elastic right after a plastic one, in `src/constitutive/unloading.rs` and `--unloading`; sensitivity-based fields use the same one for the reference and the perturbed stress:

- `none` (MATLAB 0, default): take the strain as measured.
- `hold` (MATLAB 1): report the stress of the previous step. The state follows the elastic step, and a second elastic step in a row is reported as it is.
- `extrapolate` (MATLAB 2): repeat the previous strain increment, once. The measured one is lost.
- `hold-until-yield` (new): as `hold`, but report the last plastic stress until the point yields again. Dropping the increments from the state as well was tried and removed: worse with strong noise and noisier between draws, and about the same with the default smoothing.

**Result: it helps a lot with strong noise, and little with the noise left after the default plane fit. It is wrong where the specimen really unloads.** For uniform and total fields, with all modes in time, `hold-until-yield` removes most of the noise bias and `hold` a third to a half; incremental fields gain less. `extrapolate` is unreliable.

### White noise on strain

`noise_study -- unloading 20 <microstrain>`, `exact_linear`, error in % for Y0, H, mean of 20 draws. Standard deviations are at most 0.09 and 0.7, for `extrapolate` 0.2 and 1.3. Without noise there is no unloading and all options agree to every digit. "Elastic": steps right after a plastic one / all after first yield, in % of the plastic point-steps, at the true parameters.

| Noise, steps | Elastic, % | Option | Uniform | Total | Incremental |
|---|---|---|---|---|---|
| 150, 50 | 5.3 / 12.4 | none | +4.3, -14.9 | +3.7, -10.8 | +4.6, -21.9 |
| | | hold | +3.1, -8.3 | +2.7, -6.1 | +3.0, -11.1 (7) |
| | | extrapolate | +5.0, -14.1 (2) | +4.8, -17.9 (5) | +3.4, -14.0 (6) |
| | | hold-until-yield | +1.3, +0.6 (1) | +1.4, +1.2 | +2.6, -7.6 |
| 150, every 2nd | 2.5 / 6.5 | none | +2.8, -10.5 | +2.2, -7.0 | +3.0, -15.0 |
| | | hold | +2.0, -5.6 | +1.7, -3.8 | +2.2, -9.5 |
| | | extrapolate | +2.3, -4.7 | +2.1, -5.5 | +2.3, -9.8 (1) |
| | | hold-until-yield | +1.3, -2.7 | +1.1, -0.6 | +2.2, -8.5 |
| 200, 50 | 8.0 / 17.3 | none | +7.4, -22.8 | +6.5, -17.2 | +7.8, -33.6 |
| | | hold | +5.5, -14.8 | +4.9, -11.6 | +5.1, -18.5 (4) |
| | | extrapolate | +9.0, -26.3 (7) | +8.7, -33.1 (4) | +6.1, -24.4 (12) |
| | | hold-until-yield | +2.6, -0.4 (1) | +2.6, +0.6 | +4.2, -11.1 (2) |
| 200, every 2nd | 3.5 / 8.7 | none | +5.0, -17.7 | +4.0, -12.1 | +5.2, -25.1 |
| | | hold | +3.6, -9.4 | +3.0, -6.5 | +3.8, -16.3 (6) |
| | | extrapolate | +4.3, -9.1 (1) | +3.7, -10.3 (1) | +4.0, -17.1 (4) |
| | | hold-until-yield | +2.3, -4.5 | +2.0, -1.1 | +3.7, -14.5 (3) |

In brackets: fits of 20 which did not converge, left out of the mean.

### Images with independent noise

`data/image_independent1..3`, E = 200500, large deformation, Y0 / H, mean of the three sets; truth 210 / 1600. "Clean" is `image_clean` with the same smoothing and no treatment: its errors are those of smoothing, so the distance to it is the effect of noise.

| Smoothing | Elastic, % | Option | Uniform | Total | Incremental |
|---|---|---|---|---|---|
| 2.65, all modes (default) | 1.2 / 2.1 | none | 211.1 / 1544 | 210.3 / 1591 | 210.7 / 1494 |
| | | hold | 210.7 / 1561 | 209.9 / 1607 | 210.4 / 1511 |
| | | extrapolate | 210.4 / 1556 | 209.3 / 1615 | 210.2 / 1492 |
| | | hold-until-yield | 210.4 / 1572 | 209.5 / 1622 | 210.3 / 1510 |
| | | *clean* | 209.5 / 1584 | 209.1 / 1620 | 209.0 / 1599 |
| 2.65, automatic modes | 0.2 / 0.5 | none | 210.1 / 1557 | 209.4 / 1607 | 210.2 / 1545 |
| | | hold | 210.1 / 1558 | 209.3 / 1609 | 209.9 / 1563 |
| | | extrapolate | 210.3 / 1570 | 209.1 / 1616 | 209.8 / 1572 |
| | | hold-until-yield | 210.2 / 1555 | 209.2 / 1615 | 209.9 / 1558 |
| | | *clean* | 209.5 / 1584 | 209.1 / 1620 | 209.1 / 1600 |
| 1.5, all modes | 5.9 / 9.6 | none | 223.4 / 1224 | 220.8 / 1336 | 225.9 / 691 * |
| | | hold | 220.0 / 1338 * | 217.9 / 1431 | 223.1 / 845 * |
| | | extrapolate | 223.7 / 1133 | 221.2 / 1208 * | 224.1 / 819 * |
| | | hold-until-yield | 216.7 / 1478 * | 215.2 / 1542 | 222.2 / 928 * |
| | | *clean* | 210.4 / 1576 | 210.1 / 1590 | 210.6 / 1393 |
| 1.5, automatic modes | 0.4 / 1.8 | none | 214.2 / 1378 | 212.1 / 1500 | 220.3 / 991 |
| | | hold | 214.1 / 1384 | 212.0 / 1504 | 219.8 / 1015 |
| | | extrapolate | 213.4 / 1423 | 211.3 / 1533 | 219.7 / 1016 * |
| | | hold-until-yield | 213.4 / 1421 | 211.3 / 1533 | 219.8 / 1016 |
| | | *clean* | 210.3 / 1574 | 210.0 / 1591 | 211.0 / 1391 |

\* At least one of the three fits did not converge.

- All three sets move the same way for `hold` and `hold-until-yield`; subtracting `image_independent_unloaded` from set 1 changes the level, not the comparison.
- With the default smoothing the gain is 1 to 2% in H. For total fields `none` is 9 MPa low, `hold` 7 high and `hold-until-yield` 22 high: the treatment removes noise bias which had partly cancelled that of smoothing. Against the clean images it is an improvement.
- A narrower fit with treatment does not beat the default width, so this does not replace smoothing.
- Modes in time already remove most of the unloading, and leave little to treat.

### Real unloading, and data without noise

Y0 / H for uniform, total and incremental fields:

| Data | none | hold | extrapolate | hold-until-yield |
|---|---|---|---|---|
| `full_data` (0.07 / 0.23% elastic) | 211.30 / 1491.6, 210.19 / 1536.5, 210.97 / 1471.4 | 211.30 / 1491.6, 210.18 / 1536.8, 211.00 / 1469.5 | 211.63 / 1489.3, 210.25 / 1535.5, 210.97 / 1469.6 | 211.51 / 1486.0, 210.14 / 1537.8, 211.00 / 1469.5 |
| `fe_hole_notches_exact` (0.07 / 0.29%) | 210.06 / 1605.6, 210.10 / 1604.3, 210.11 / 1602.9 | 210.06 / 1606.0, 210.09 / 1604.4, 210.09 / 1604.0 | 209.93 / 1617.5, 209.98 / 1613.6, 209.97 / 1612.9 | 209.97 / 1616.4, 210.03 / 1612.9, 210.02 / 1612.2 |
| `exact_linear` and five steps of elastic unloading to half the load, error in % | -0.01, -0.1; -0.01, 0.0; 0.00, 0.0 | +0.5, -6.7; +0.7, -7.1; 0.00, 0.0 | fails; fails; +2.2, -49.9 | fails; fails; 0.00, 0.0 |

The unloading in `fe_hole_notches_exact` is real: the strain is exact, and some points stop flowing as the load moves elsewhere. `hold` is wrong for one step of each such event, `hold-until-yield` for all that follow.

### Real test, `data/dn45`

`hill48 -- unloading 8`: Ludwik, total fields, eight starts. 0.6% of the plastic point-steps are followed by an elastic one, 0.8% with all later ones.

| Option | Y0 | K | n | s22 | s33 | s12 | RMS, N | Starts ending there |
|---|---|---|---|---|---|---|---|---|
| none | 172.2 | 530.0 | 0.511 | 171.5 | 185.8 | 103.6 | 143.7 | 8 / 8 |
| hold | 172.1 | 528.9 | 0.509 | 171.3 | 185.6 | 103.5 | 144.2 | 8 / 8 |
| extrapolate | 172.6 | 534.8 | 0.509 | 171.3 | 185.3 | 103.1 | 143.8 | 2 / 8 |
| hold-until-yield | 172.0 | 528.6 | 0.509 | 171.3 | 185.6 | 103.5 | 144.2 | 8 / 8 |

No change above 1%, and the residual does not favour any. The truth is unknown.

### Notes

- **The residuals jump** with the parameters for every option but `none`, as soon as a point stops yielding. Where all damped steps are refused, a fit counts as converged if the undamped step is below 1e-3 instead of 1e-6. Derivatives are exact between jumps: an elastic step leaves them unchanged, so a held stress has the present ones.
- The command line always prints the number of elastic steps at the solution. Read it as a measure of noise.
- MATLAB's option 2 does not rotate the previous stress to the current material frame, for any point. On `full_data`, where R turns by at most 0.28 degrees, that changes stress by 0.5 MPa on average and mean s22 by 0.06% at the last step. Here increments are in the material frame, so the question does not arise.
- Fast and scalar stress agree within 3.4e-5 MPa on every option, material law and backend, on every third row and column of `exact_linear` with 200 microstrain (`tests/unloading.rs`).
- Speed, 1 thread, `full_data`, large deformation, minimum in ms: evaluation 8.5 without and 9.4 with a treatment for von Mises, 33.3 and 33.3 to 33.7 for Hill48 with Ludwik; field updates within 2%. With `none`, old and new code alternated agree within 1% on the minimum of stress, evaluation and update, for both. Another job ran on the machine, so medians say little.

## Yld2000-2D in the fast path

`src/fast/yld2000.rs` (theory in its header), exponent 6 or 8, with linear, Swift and Ludwik hardening; the readable reference is `src/constitutive/yld2000.rs`. Everything here comes from `cargo run --release --example yld2000 -- bench | paper | study 20 3 | real 12` and `tests/yld2000*.rs`. DC04 is the material of the 2020 paper (Ludwik 164, 459, 0.43), BH340 that of the 2019 paper (linear 256, 855).

### Accuracy

- **Reference**: with isotropic parameters, exponents 2 and 4 match von Mises within 3e-8 MPa; exponent 6 matches an explicit integration in small steps within 2e-4 MPa after extrapolation.
- **Kernel against reference**, whole `full_data` strain, small and large deformation, 0, 30, 45 and 90 degrees, three laws, both exponents, SSE2, AVX2 and AVX-512: at most 2.1e-5 MPa for DC04 and BH340, plastic strain 1.3e-9. For a set with extreme `alphas` (0.55 to 1.45) 1.01e-4 MPa. That one comes from storing strain increments as f32: with f64 it is 2.3e-5, and tighter tolerances change nothing.
- Random paths with `alphas` from 0.5 to 1.5 and much larger steps: at most 2.6e-4 MPa.
- The Jacobian matches central differences within 1.9e-4 of its largest value, the worst being the exponent n of Swift. Results do not depend on the number of threads.
- Von Mises and Hill48 results are bitwise equal to those before Yld2000-2D was added, and their times agree within the noise of the comparison (about 3%).

### Timings

2026-12-23, `yld2000 -- bench` and `paper`, minimum / median in ms. The machine was shared, so each model was run on its own and only started when the processor was idle; load that came up during a run was not excluded. Von Mises and Hill48 reproduce the values of the Hill48 section.

`full_data` (16896 points x 50 steps), rolling direction at 30 degrees for the single steps:

| Model | Threads | Stress | Work and Jacobian, small | Same, large deformation | Update of all fields, large | Identify, uniform | Identify, total |
|---|---|---|---|---|---|---|---|
| von Mises, linear | 1 | 3.22 / 3.45 | 6.5 / 6.58 | 6.99 / 7.21 | 28.2 / 28.4 | 26.6 / 26.9 | 145 / 145 |
| von Mises, linear | 4 | 1.26 / 1.33 | 1.89 / 1.95 | 1.98 / 2.33 | 9.51 / 9.82 | 9.59 / 10.1 | 54.7 / 55.9 |
| von Mises, linear | 8 | 1.37 / 1.46 | 1.57 / 1.63 | 1.55 / 1.78 | 8.79 / 9.58 | 5.84 / 6.81 | 44.6 / 45 |
| Hill48, linear | 1 | 6.49 / 6.6 | 13 / 13.2 | 14.3 / 14.6 | 79.7 / 79.9 | 200 / 201 | 1234 / 1237 |
| Hill48, linear | 4 | 1.85 / 2.2 | 3.76 / 3.99 | 3.87 / 4.5 | 30.7 / 33.5 | 73.1 / 77.8 | 475 / 495 |
| Hill48, linear | 8 | 1.55 / 1.71 | 3.01 / 3.2 | 3.18 / 3.6 | 21.6 / 23.2 | 48.5 / 49.1 | 355 / 358 |
| Hill48, Ludwik | 1 | 17.3 / 17.4 | 24.1 / 24.2 | 25.5 / 25.7 | 169 / 170 | 444 / 446 | 3251 / 3255 |
| Hill48, Ludwik | 4 | 5.02 / 5.32 | 7.12 / 7.65 | 7.62 / 8.13 | 52.7 / 54.9 | 138 / 141 | 1315 / 1345 |
| Hill48, Ludwik | 8 | 3.4 / 3.92 | 5.74 / 5.93 | 5.72 / 6.42 | 44.5 / 45.1 | 109 / 109 | 933 / 1078 |
| Yld2000, a = 6, linear | 1 | 19.7 / 19.9 | 35.8 / 36 | 37.6 / 37.8 | 267 / 269 | 770 / 774 | 5761 / 5824 |
| Yld2000, a = 6, linear | 4 | 5.26 / 6.22 | 10.9 / 11.5 | 11.2 / 12 | 85.6 / 88.3 | 289 / 457 | 2330 / 2362 |
| Yld2000, a = 6, linear | 8 | 4.92 / 5.93 | 10.6 / 11 | 11 / 11.5 | 81.7 / 83.4 | 236 / 236 | 2224 / 2247 |
| Yld2000, a = 6, Ludwik | 1 | 26.5 / 26.7 | 41.4 / 44.4 | 46.9 / 47.2 | 367 / 368 | 10285 / 10428 | 5981 / 5986 |
| Yld2000, a = 6, Ludwik | 4 | 8.38 / 10.4 | 13.5 / 14.4 | 13.9 / 15.3 | 120 / 123 | 4133 / 4519 | 2422 / 2470 |
| Yld2000, a = 6, Ludwik | 8 | 6.58 / 7.74 | 12.9 / 13.4 | 13 / 14.1 | 111 / 112 | 3900 / 3942 | 2243 / 2261 |
| Yld2000, a = 8, Ludwik | 1 | 27.7 / 27.8 | 45.6 / 45.9 | 47.3 / 47.6 | 374 / 378 | 12518 / 12645 | 7428 / 7437 |
| Yld2000, a = 8, Ludwik | 4 | 7.67 / 8.64 | 13.9 / 14.4 | 14.4 / 15 | 122 / 123 | 4809 / 4855 | 2963 / 2989 |
| Yld2000, a = 8, Ludwik | 8 | 6.91 / 7.97 | 13.3 / 13.7 | 13.9 / 14.4 | 112 / 115 | 4719 / 4740 | 2806 / 2817 |

- **Stress on one thread takes 6.1 times as long as von Mises and 3.0 times as long as Hill48** with linear hardening, 1.5 times Hill48 with Ludwik. That is 23 ns for a point and step. Exponent 8 costs little more than 6.
- Nearly all plastic steps take three Newton iterations. Using the matrix of one iteration for the next where the step was small, and splitting first from second derivatives, saved about 10%.
- Identification is with three tests (0, 45, 90 degrees), von Mises with one. Evaluations + updates: 7 and 12 + 4 for linear, 77 and 9 + 3 for Ludwik, 91 and 10 + 4 for exponent 8. The uniform field needs so many with Ludwik because of its flat valley.

The problem of the 2019 paper: one test at 45 degrees, BH340, exact data, 27 load steps, two random starts within 50 to 200%.

| Points | Threads | Stress | Work and Jacobian | Start 1, total | Start 1, incremental | Start 2, total | Start 2, incremental |
|---|---|---|---|---|---|---|---|
| 20024 | 1 | 11.7 / 12.5 | 22.6 / 22.9 | 1205 / 1205 | 1207 / 1208 | 3395 / 3400 | 3182 / 3184 |
| 20024 | 4 | 3.17 / 3.52 | 6.39 / 6.69 | 377 / 387 | 380 / 380 | 1503 / 1575 | 1500 / 1720 |
| 20024 | 8 | 2.87 / 3.22 | 6.11 / 6.38 | 352 / 356 | 359 / 360 | 1264 / 1264 | 1239 / 1322 |
| 57392 | 1 | 34 / 34.3 | 62.2 / 62.6 | 3241 / 3249 | 2613 / 2615 | 9288 / 9302 | 7081 / 7084 |
| 57392 | 4 | 9.42 / 10.3 | 18.3 / 19.1 | 1014 / 1168 | 1006 / 1023 | 3504 / 3549 | 2669 / 2681 |
| 57392 | 8 | 8.15 / 9.76 | 17.9 / 18.3 | 948 / 1038 | 968 / 970 | 3376 / 3397 | 2563 / 2595 |

| | 2019 paper (MATLAB, C stress update by MATLAB Coder) | Here, 1 thread | Here, 8 threads |
|---|---|---|---|
| One stress reconstruction, 20024 points x 27 steps | about 10 min | 11.7 ms | 2.9 ms |
| Identification, incremental fields, Levenberg-Marquardt | 26 h | 1.2 and 3.2 s | 0.36 and 1.2 s |
| Same with SQP | 278 h; 122 h with uniform fields | not implemented | |

- That is a factor of about 50000 for the stress on one thread and 30000 to 80000 for the identification. It is not a like-for-like comparison: another processor (i5 at 3.2 GHz), a strain field resampled from `full_data` instead of the paper's specimen, exact derivatives instead of finite differences, nine free parameters instead of ten, and external work balanced for every field.
- The paper used 20024 points for Yld2000-2D. Its grid of 57392 points was for Hill48; it is here to show the scaling.
- All sensitivity-based fits returned the exact material. The uniform field did from start 1 only (365 ms on one thread).

### What identifies the parameters: synthetic tests

Made as for Hill48: strain of `full_data`, 6000 points x 50 steps, stress of the model itself, external work from that stress for every field. No noise. 20 starts, `alphas` uniform in 0.5 to 1.5 and the law within 50 to 200% of the truth. "Curve known" holds the law and frees all eight `alphas`; "curve free" frees the law and `alpha_2..alpha_8` (see below). Columns: starts which give yield stress within 1% and r-value within 0.02 at every angle, in brackets those with every parameter within 1% if different; largest over smallest singular value of the Jacobian for relative changes; median of evaluations and field updates, at most 500.

| Tests | Fields | DC04, curve known | DC04, curve free | BH340, curve known | BH340, curve free |
|---|---|---|---|---|---|
| 45 | uniform | 11, 21000, 295 | 2, 74000, 500 | 11, 22000, 162 | 4 (3), 54000, 500 |
| 45 | total | 20, 1450, 19 | 20, 940, 26 | 20, 2010, 22 | 19, 1470, 21 |
| 30 + 45 + 60 | uniform | 19, 1050, 11 | 20 (17), 2750, 142 | 20, 1280, 8 | 19 (12), 2280, 82 |
| 30 + 45 + 60 | total | 20, 183, 16 | 17, 248, 22 | 20, 250, 15 | 20 (19), 287, 16 |
| 0 + 45 + 90 | uniform | 18, 658, 9 | 16 (13), 3060, 117 | 19, 817, 9 | 19 (14), 1270, 101 |
| 0 + 45 + 90 | total | 20, 46, 17 | 20, 139, 20 | 20, 43, 14 | 20, 97, 15 |

- **Levenberg-Marquardt finds the material from almost any start with total fields**, even from one test at 45 degrees. The 2020 paper found it unable to reach a unique minimum with experimental data; with exact data the optimiser is not the obstacle.
- With the uniform field, one test fails in two ways. With the curve known, 14 of 18 failures end in false minima. With the curve free, most stop at 500 evaluations in a flat valley, with residuals down to 1e-3 N².
- The false minimum of three tests with total fields (DC04, curve free, 3 starts) has `alpha_6` on its lower bound of 0.3.
- **Least determined**: `alpha_1`, `alpha_2`, `alpha_3` and `alpha_6`, which change together. `alpha_4`, `alpha_5` and the shear parameters `alpha_7`, `alpha_8` are determined far better. Compare yield stress and r-value against angle, not `alphas`.
- **One parameter is redundant**: `c alphas` with the law `c Y(c p)` is the same material. `Yld2000Rolling` removes it by making the law the flow curve along the rolling direction (equation 29 of the 2020 paper) and computing `alpha_1` from the others. A first version with ratios to `alpha_1` crept along a curved valley.
- **A second set of parameters gives exactly the same material**: `(alpha_3, alpha_4, alpha_5, alpha_6)` and `(2 alpha_5, alpha_6 / 2, alpha_3 / 2, 2 alpha_4)`, because the criterion has only squares of its linear forms. Fits do end there, which is part of the difference between the two counts in the table. Bounds near 1 exclude it for most materials.

### Real test at 45 degrees

`data/dn45` with the flow curve held at 164, 459, 0.43 along the rolling direction, as in the paper, exponent 6, large deformation, 12 starts. Yield stress at 0.2% plastic strain in MPa and r-value at 0, 45 and 90 degrees. "RMS" is the force residual of the uniform field.

| Parameters | Yield stress | r-value | Biaxial | RMS, N |
|---|---|---|---|---|
| Dogbone and bulge tests, paper | 195.7, 203.6, 198.4 | 1.91, 1.35, 2.05 | 221.2 | 137 |
| Three notched tests, paper | 195.6, 203.5, 201.4 | 2.37, 1.86, 2.60 | 207.5 | 175 |
| Here, total, best | 195.7, 202.2, 188.3 | 1.46, 1.65, 1.48 | 210.0 | 138 |
| Here, total, next seven starts | 195.7, 202 to 202.3, 186 to 188 | 1.34 to 1.47, 1.6 to 1.7, 1.4 to 1.5 | 207 to 210 | 138 |
| Here, total, other four | 195.7, 201 to 202, 179 to 182 | 1.1 to 1.4, 2.0 to 2.3, 1.1 to 1.7 | 183 to 195 | 140 to 142 |
| Here, uniform, best | 195.7, 182, 78 | meaningless | 115 | 89 |

- **No fit is established.** None of the 12 fits with total fields converged in 500 evaluations. Along the valley `alpha_2` moves from 0.4 to 1.1 while the cost falls by 11%, and each update of the fields moves the valley. Eight starts still agree on the material within 1.5% in yield stress and 0.13 in r-value.
- The test determines the yield stress near its own angle (within 1% of the dogbone tests), not across the rolling direction (5% low), nor the r-values.
- With all eight `alphas` free between 0.5 and 1.5, the fits converge to three points, all with `alpha_6` on its bound. The uniform field gives a smaller force residual and an absurd material.
- The paper used three tests (30, 45, 60 degrees) for its result. DN-30 and DN-60 are needed to repeat it.

## Images by Riley, and camera noise

2026-12-23, issue 19, `scripts/dic`. Riley (`pyvale.render`, pyvale 2026.11.2) draws FE meshes with a speckle pattern (`speckle`, 5 pixels, grey levels 40 and 200). **It is accurate enough to identify Y0 and H from**: on the notched specimen its images give the parameters of the exact displacements within 0.1 MPa in Y0 and 0.4 MPa in H for uniform and total fields. What remains comes from the plane fit, and with tight notches from DIC.

### Known displacements

`known_displacements.py [--sweep]`: a rectangle, 2379 points, shifted along both axes or stretched. "Exact" images integrate the same pattern over every pixel directly, with 64 points per pixel and axis, so their errors are those of DIC. Bias x, y and standard deviation over the points, in pixels, for the default settings:

| Case | Riley: bias | scatter | Exact: bias | scatter |
|---|---|---|---|---|
| shift 0.1 | +0.0002, +0.0003 | 0.0013 | +0.0002, +0.0002 | 0.0015 |
| shift 0.3 | +0.0005, +0.0006 | 0.0014 | +0.0003, +0.0004 | 0.0016 |
| shift 0.5 | +0.0000, -0.0000 | 0.0013 | +0.0000, -0.0000 | 0.0015 |
| shift 0.7 | -0.0005, -0.0005 | 0.0014 | -0.0002, -0.0003 | 0.0016 |
| shift 0.9 | -0.0003, -0.0003 | 0.0013 | -0.0001, -0.0001 | 0.0014 |
| shift 1.0 | 0.0000, 0.0000 | 0.0000 | 0.0000, 0.0000 | 0.0000 |
| stretch 1% along x, -0.3% y | +0.0000, -0.0001 | 0.0017 | +0.0000, -0.0000 | 0.0019 |
| stretch 5% along x, -1.5% y | +0.0001, -0.0002 | 0.0052 | +0.0001, -0.0002 | 0.0052 |

Settings of Riley: texels of the pattern and samples per pixel, each along one side. Largest bias and RMS scatter over shifts of 0.1 to 0.9:

| Blur, pixels | Texels | Samples | Grey levels, RMS error | Riley: bias | scatter | Exact: bias | scatter |
|---|---|---|---|---|---|---|---|
| 0 | 2 | 2 | 1.91 | 0.0012 | 0.0060 | 0.0004 | 0.0048 |
| 0 | 2 | 4 | 0.42 | 0.0010 | 0.0050 | 0.0004 | 0.0048 |
| 0 | 4 | 2 | 4.89 | 0.0021 | 0.0347 | 0.0003 | 0.0052 |
| 0 | 4 | 4 | 0.54 | 0.0005 | 0.0056 | 0.0003 | 0.0052 |
| 0.5 | 1 | 4 | 0.17 | 0.0007 | 0.0015 | 0.0010 | 0.0013 |
| 0.5 | 2 | 2 | 0.71 | 0.0012 | 0.0014 | 0.0004 | 0.0016 |
| **0.5** | **2** | **4** | **0.17** | **0.0006** | **0.0013** | **0.0004** | **0.0016** |
| 0.5 | 2 | 8 | 0.04 | 0.0005 | 0.0013 | 0.0004 | 0.0016 |
| 0.5 | 3 | 2 | 1.59 | 0.0011 | 0.0157 | 0.0005 | 0.0014 |
| 0.5 | 3 | 4 | 0.17 | 0.0005 | 0.0014 | 0.0005 | 0.0014 |

- Fewer samples than texels make the result noisy, by up to 25 times. More than 4 samples gain nothing.
- Without blur the scatter triples on exact images too: sharp speckles alias in the pixels. That is a property of such a camera, not a fault of Riley.

### Notched specimen, without noise

The model, position, size (2452 x 2056), points and DIC settings of the MatchID images, 50 load steps, but another pattern. Displacements against the FE model, interpolated within its elements as Riley does, in pixels, all steps:

| Images | Component | Interior bias | RMS | Max | Edge RMS | Max |
|---|---|---|---|---|---|---|
| Riley | Ux | -0.00003 | 0.0022 | 0.036 | 0.0055 | 0.094 |
| | Uy | -0.00001 | 0.0020 | 0.035 | 0.0072 | 0.112 |
| MatchID, clean | Ux | -0.00001 | 0.0039 | 0.062 | 0.027 | 0.41 |
| | Uy | -0.00010 | 0.0037 | 0.052 | 0.024 | 0.38 |

The smooth interpolation between nodes used so far for this model (`fe_displacements.py`) differs from that within elements by 0.0019 (Ux) and 0.0041 (Uy) pixels RMS, twice the error of DIC here. The MatchID images agree better with the latter too (0.0037 against 0.0054 in Uy).

Y0 / H in MPa, E = 200500, large deformation, default plane fit, `--trim 1:108,1:206` as for the MatchID datasets. Truth 210 / 1600:

| Displacements | Uniform | Total | Incremental |
|---|---|---|---|
| FE, within elements | 209.01 / 1611.2 | 209.32 / 1609.8 | 209.33 / 1612.7 |
| FE, smooth interpolation | 209.24 / 1608.2 | 209.45 / 1605.2 | 209.43 / 1608.1 |
| **Riley and pyvale** | **209.01 / 1611.6** | **209.34 / 1609.5** | **209.37 / 1603.4** |
| `image_clean` | 209.55 / 1584.0 | 209.10 / 1620.1 | 209.01 / 1599.5 |
| `full_data_displacement` | 209.45 / 1589.2 | 209.12 / 1617.9 | 209.48 / 1597.9 |

So the 24 MPa which the clean MatchID images lose in H with the uniform field do not come from the correlation with pyvale. Their pattern, lower contrast, or the way MatchID deforms images are left as causes; this was not separated.

### Camera noise

Variance a + b x grey level, a = 0.065, b = 0.0255, **assumed** (10000 electrons at 255, 10 electrons of read noise), before rounding and clipping. On the reference image, 20 draws, measured against a + b x grey level + 1/12 from rounding: 1.168 and 1.168 at 40, 2.728 and 2.736 at 101, 4.037 and 4.034 at 152, 5.247 and 5.248 at 200; mean error at most 0.002. Black background is clipped at 0, so its mean rises by 0.025.

Noise of the displacements (set 1 minus clean, interior): 0.0088 (Ux) and 0.0089 (Uy) pixels RMS, equal parts from the reference and the deformed image. The independent noise on the MatchID images gave 0.017 and 0.015 with similar grey noise; the pattern here has more contrast (standard deviation 67 against 39 grey levels), so **do not take this as the noise of a real test**.

Three sets, each with its own reference and 10 unloaded images:

| Set | Uniform | Total | Incremental |
|---|---|---|---|
| 1 | 209.28 / 1608.9 | 209.52 / 1607.5 | 209.60 / 1591.4 |
| 2 | 209.43 / 1600.2 | 209.59 / 1604.0 | 210.10 / 1560.4 |
| 3 | 209.33 / 1602.6 | 209.56 / 1605.1 | 209.82 / 1577.6 |
| **Mean** | **209.35 / 1603.9** | **209.56 / 1605.5** | **209.84 / 1576.5** |
| 1, less unloaded | 209.34 / 1604.8 | 209.55 / 1606.4 | 209.72 / 1584.6 |
| 2, less unloaded | 209.37 / 1603.2 | 209.56 / 1605.7 | 209.81 / 1576.5 |
| 3, less unloaded | 209.33 / 1604.7 | 209.54 / 1606.2 | 209.64 / 1587.9 |
| **Mean** | **209.34 / 1604.2** | **209.55 / 1606.1** | **209.72 / 1583.0** |

- This noise lowers H by 8, 4 and 27 MPa for uniform, total and incremental fields. Uniform and total fields come closer to the truth only because the noise cancels part of the bias of the fit.
- Unloaded images hardly change the mean but narrow the spread between sets, for the uniform field from 8.7 to 1.6 MPa in H.

### Second specimen, from CalculiX

`hole-notches`, the commands of `scripts/dic/README.md`, but from an existing solution with 8 increments per load step instead of 4. 18544 points, 0.02027 mm per pixel, 1265 x 1169 pixels. Against the exact displacements, interior: 0.0018 (Ux) and 0.0017 (Uy) pixels RMS; edge points: 0.011 and 0.010, at most 0.14.

| Displacements | Uniform | Total | Incremental |
|---|---|---|---|
| Exact, default width 2.65 | 203.63 / 1669.4 | 203.91 / 1688.6 | 203.11 / 1746.7 |
| Images | 204.31 / 1633.1 | 204.10 / 1683.1 | 203.22 / 1742.0 |
| Images with noise | 205.35 / 1608.0 | 204.81 / 1663.0 | 203.49 / 1724.1 |
| Images with noise, less unloaded | 205.07 / 1615.7 | 204.71 / 1666.2 | 203.52 / 1721.8 |
| Exact, width 1.5 | 207.67 / 1614.7 | 207.58 / 1619.1 | 207.22 / 1640.3 |
| Images, width 1.5 | 210.25 / 1498.9 | 208.81 / 1585.2 | 204.22 / 1801.9 |
| Images with noise, width 1.5 | 220.36 / 1159.0 | 217.18 / 1312.5 | 212.29 / 1438.6 |

The chain works, but the -3% in Y0 of the plane fit at tight notches remains, and a narrower fit does not help: even without noise the errors of DIC then dominate. Here DIC alone moves H by -36 MPa with the uniform field, at the default width.

### Time

6 threads. Another job ran on the machine for part of the runs.

| | 2452 x 2056 | 1265 x 1169 |
|---|---|---|
| Pattern, once | 10.5 s | 3.7 s |
| Riley, per image | 2.5 s | 1.2 s |
| DIC, per load step, clean / noise | 2.3 / 2.4 s | 1.1 / 1.2 s |

The 51 images take 450 MB. In the rectangle test, a blur of 0.8 pixels takes 0.2 s per image with 4 samples, 1.1 with 6 and 17 with 8.

Commands, with the MatchID project in `<model>`:

```sh
uv run --project scripts/dic scripts/dic/images.py --matchid <model> \
    --like data/full_data_displacement --output data/riley_images --threads 6
uv run --project scripts/dic scripts/dic/correlate.py --images data/riley_images \
    --job <Job.m2inp> --like data/riley_images/exact --output data/riley_noise1 \
    --noise 0.065 0.0255 1 --unloaded 10 data/riley_noise1_unloaded --threads 6
uv run --project scripts/dic scripts/dic/compare.py data/riley_clean data/riley_images/exact
cargo run --release -- data/riley_noise1 --unloaded data/riley_noise1_unloaded \
    --thickness 1.5 --youngs-modulus 200500 --poisson-ratio 0.3 --trim 1:108,1:206
```

## Stereo DIC with pyvale

pyvale 2026.11.2, two cameras 20 degrees apart at 293 mm, 50 mm lens, no distortion, 1265 x 1169 pixels, pattern, blur, sampling and DIC settings of the 2D images. Setup and choices in `scripts/dic/README.md`.

### Known motions

`known_motions.py`: a sheet of 21.7 x 19.8 mm at 0.02 mm per pixel, 12 motions, some with thinning of 1.5 mm at constant volume. Bias ± standard deviation over the interior points (at least 2 steps from the edge), in pixels, and Green strain from a plane fit of sigma 2.65 points, in 1e-6. **Exact calibration, no noise**:

| Motion | U | V | W | E11 | E22 |
|---|---|---|---|---|---|
| x +0.006 mm (0.3 px) | +0.0002 ± 0.0009 | -0.0000 ± 0.0009 | +0.0011 ± 0.0050 | +2 ± 12 | -0 ± 6 |
| x +0.21 mm (10.5 px) | +0.0001 ± 0.0009 | +0.0000 ± 0.0009 | +0.0008 ± 0.0052 | -2 ± 12 | -0 ± 8 |
| y +0.21 mm | -0.0000 ± 0.0008 | +0.0000 ± 0.0009 | +0.0001 ± 0.0047 | +0 ± 5 | -0 ± 8 |
| z +0.05 mm | +0.0000 ± 0.0009 | +0.0000 ± 0.0009 | +0.0006 ± 0.0052 | +1 ± 13 | +0 ± 9 |
| z +0.5 mm | -0.0000 ± 0.0009 | +0.0000 ± 0.0009 | +0.0001 ± 0.0052 | -1 ± 8 | -0 ± 9 |
| z -1 mm | -0.0002 ± 0.0010 | +0.0000 ± 0.0010 | +0.0002 ± 0.0053 | +4 ± 33 | +0 ± 11 |
| tilt 1 degree about x | -0.0000 ± 0.0009 | +0.0001 ± 0.0009 | +0.0001 ± 0.0052 | +1 ± 13 | -0 ± 9 |
| tilt 1 degree about y | +0.0000 ± 0.0009 | +0.0000 ± 0.0009 | +0.0002 ± 0.0055 | -1 ± 8 | +0 ± 7 |
| stretch 5% | -0.0001 ± 0.0043 | +0.0001 ± 0.0041 | +0.0002 ± 0.0052 | -3 ± 22 | +5 ± 32 |
| stretch 10% | -0.0002 ± 0.0079 | +0.0001 ± 0.0083 | +0.0001 ± 0.0051 | +0 ± 40 | +9 ± 61 |
| neck 10% | -0.0000 ± 0.0047 | +0.0000 ± 0.0046 | +0.0001 ± 0.0051 | -1 ± 20 | -1 ± 26 |
| neck 10%, z +0.2 mm, tilt 0.5 degrees | -0.0000 ± 0.0047 | +0.0000 ± 0.0046 | +0.0002 ± 0.0051 | -1 ± 20 | -0 ± 27 |

RMS over all motions, with the limits written down before the first run. One pixel is 0.02 mm, so W is good to 0.0001 mm without and 0.0006 mm with noise:

| Calibration, images | U | V | W | E11, E22, E12, 1e-6 | Limit: U, V / W / strain | Met |
|---|---|---|---|---|---|---|
| exact, clean | 0.0033 | 0.0034 | 0.0052 | 20, 24, 13 | 0.003 / 0.012 / 50 | **no: U, V** |
| from target, clean | 0.0033 | 0.0034 | 0.0052 | 20, 24, 13 | 0.01 / 0.04 / 150 | yes |
| exact, noise | 0.0062 | 0.0064 | 0.031 | 39, 42, 27 | 0.009 / 0.045 / 150 | yes |
| from target, noise | 0.0062 | 0.0064 | 0.031 | 39, 42, 27 | 0.013 / 0.06 / 200 | yes |
| 2D, clean | 0.346 | 0.315 | - | 1150, 1150, 78 | none set | - |
| 2D, noise | 0.346 | 0.315 | - | 1150, 1150, 85 | none set | - |

- The miss comes from the stretches: DIC itself scatters more under stretch. In a smaller trial, after removing a linear trend, 2D DIC had 0.010 at 10%, the same as stereo. Without stretch U and V scatter by 0.0009, less than the 0.0013 of 2D DIC, as two cameras average.
- Edge points (the outer 2 rows), clean: 0.009 (U, V) and 0.053 (W) RMS, at most 0.11 and 0.74.

**What stereo gains**: false strain E11, E22 of 2D DIC (one perpendicular camera, clean), bias ± deviation in 1e-6, against at most 9 ± 61 with stereo:

| Motion | 2D: E11 | E22 |
|---|---|---|
| z +0.05 mm | +169 ± 28 | +169 ± 27 |
| z +0.5 mm | +1732 ± 20 | +1724 ± 33 |
| tilt 1 degree about x | -2 ± 332 | -151 ± 651 |
| tilt 1 degree about y | -147 ± 725 | +3 ± 365 |
| stretch 10%, thinning only | -109 ± 49 | -129 ± 52 |
| neck 10%, z +0.2 mm, tilt 0.5 degrees | +598 ± 358 | +730 ± 200 |

The strain at first yield is about 1000. Thinning alone costs 2D DIC little.

### Calibration

By pyvale from 24 noisy pairs of a plate of 12 x 9 dots, all used, 0.0053 pixels RMS error of reprojection. Focal lengths off by -4e-5 and +4e-5 (relative), principal point of camera 1 by -0.20 and +0.06 pixels, angle by -6e-5 degrees, baseline by -7e-6. Its share of the errors above does not show in the digits given. A real calibration has lens distortion and an imperfect plate, so **this does not say how good a real one is**.

### FE specimen, 50 load steps

`hole-notches` with thinning, a shift along z of 0.1 mm and a tilt of 0.36 degrees at the last step. 18544 points, the grid of the 2D images. Errors in pixels, all steps, edge points as in `compare.py`:

| Images | Component | Interior bias | RMS | Max | Edge RMS | Max |
|---|---|---|---|---|---|---|
| Stereo, clean | Ux | +0.00002 | 0.0015 | 0.041 | 0.0105 | 0.096 |
| | Uy | -0.00000 | 0.0014 | 0.041 | 0.0093 | 0.111 |
| | Uz | +0.00010 | 0.0057 | 0.132 | 0.0295 | 0.321 |
| Stereo, noise | Ux | -0.00007 | 0.0058 | 0.052 | 0.0120 | 0.108 |
| | Uy | +0.00005 | 0.0057 | 0.056 | 0.0114 | 0.116 |
| | Uz | +0.00004 | 0.0322 | 0.258 | 0.0453 | 0.327 |
| 2D, no motion out of plane, clean | Ux | -0.00008 | 0.0018 | 0.031 | 0.0108 | 0.113 |
| | Uy | -0.00002 | 0.0017 | 0.027 | 0.0096 | 0.139 |
| 2D, the same, noise | Ux | -0.00010 | 0.0089 | 0.101 | 0.0142 | 0.125 |
| | Uy | +0.00007 | 0.0087 | 0.068 | 0.0135 | 0.150 |

Y0 / H in MPa, E = 200500, defaults. Truth 210 / 1600, but the plane fit is biased at these notches, so compare with the exact displacements:

| Displacements | Uniform | Total |
|---|---|---|
| Exact, axes tilt with the sheet | 203.63 / 1669.4 | 203.91 / 1688.6 |
| Exact, tilt kept | 203.97 / 1731.4 | 204.44 / 1683.2 |
| **Stereo, clean**, calibration from target | **204.17 / 1624.2** | **203.95 / 1689.0** |
| Stereo, clean, exact calibration | 204.17 / 1624.2 | 203.95 / 1689.0 |
| **Stereo, noise** | **204.18 / 1633.0** | **204.07 / 1687.9** |
| Stereo, noise, less unloaded | 204.23 / 1631.2 | 204.10 / 1687.3 |
| 2D, clean | 204.31 / 1633.1 | 204.10 / 1683.1 |
| 2D, noise | 205.35 / 1608.0 | 204.81 / 1663.0 |

Two faults were found this way, which the interior errors did not show:

- **Tilt looks like strain.** Rows 1 and 2: a plane F from Ux and Uy of a tilted, thinning sheet is wrong by 1e-4, and H by 62 MPa. The displacements are now written in axes which tilt with the sheet.
- **Points on the edge.** With pyvale's points down to 0.4 of a subset on the specimen, as in 2D, and the tilt kept, the edge RMS was 0.016 and the uniform field gave 207.22 / 1566.9. Putting exact values at the edge points brought it back to 203.79 / 1735.1, close to exact with tilt. pyvale correlates the background with the specimen, and points 1 pixel from an edge are off by 0.06 pixels. 2D is spared because its grid stays 4 pixels away. Points now need 0.6. At four load steps, RMS at the vertical sides and at hole and notches, Ux: 0.4 gives 0.028 and 0.008, 0.6 gives 0.019 and 0.008, 0.95 gives 0.002 and 0.016. A step of 4 pixels does not help.

### Time

3 threads, **rough: other jobs ran on the machine**. Rendering 4.2 to 4.8 s and correlation 3.2 to 3.8 s per pair (2D DIC in `known_motions.py`: 1.7 to 2.1 s per image), images of the target 27 to 38 s, calibration 5 to 14 s, interpolation to the grid 1 s for all steps. The 51 pairs and the target take about 0.3 GB. Larger images were not tried.

```sh
uv run --project scripts/dic scripts/dic/known_motions.py --output data/known_motions
uv run --project scripts/dic scripts/dic/stereo_images.py --calculix data/hole_notches_fe \
    --roi 22 --output data/hole_notches_stereo
uv run --project scripts/dic scripts/dic/stereo_correlate.py --images data/hole_notches_stereo \
    --output data/stereo_noise1 --noise 0.065 0.0255 1 --unloaded 10 data/stereo_noise1_unloaded
cargo run --release -- data/stereo_noise1 --thickness 1.5 --youngs-modulus 200500 \
    --poisson-ratio 0.3 --fields uniform

## Ludwik hardening

2026-12-23, issue 29. Von Mises with Y = Y0 + K p^n: `src/fast/mises.rs`, `--hardening ludwik` and `scripts/fe`. Swift hardening uses the same kernel.

### Design

A von Mises kernel for any hardening law, or Hill48 with its yield stresses tied to Y0. Both give the same parameters and Jacobian (within 1e-7). `full_data`, 16896 points x 50 steps, load average 2.0 before and 2.1 after, minimum / median in ms of 100 runs (20 for the update of the total sensitivity fields):

| Kernel | Threads | Stress | Work and Jacobian, small | Same, large | Update of fields, large |
|---|---|---|---|---|---|
| Von Mises, linear | 1 | 3.03 / 3.09 | 6.00 / 6.13 | 6.32 / 6.45 | 24.2 / 25.2 |
| **Von Mises, Ludwik** | 1 | **15.4 / 15.5** | **20.1 / 20.3** | **20.7 / 20.8** | **82.5 / 83.4** |
| Von Mises, Swift | 1 | 13.7 / 13.8 | 18.0 / 18.1 | 18.5 / 18.7 | 75.4 / 76.4 |
| Hill48, Ludwik | 1 | 17.2 / 17.3 | 23.8 / 24.1 | 25.2 / 25.4 | 161 / 164 |
| Von Mises, linear | 4 | 1.26 / 1.36 | 1.67 / 2.16 | 1.92 / 2.13 | 8.2 / 9.4 |
| **Von Mises, Ludwik** | 4 | **4.54 / 4.81** | **5.88 / 6.35** | **6.24 / 6.52** | **25.8 / 27.0** |
| Von Mises, Swift | 4 | 3.85 / 4.21 | 5.12 / 5.57 | 5.45 / 5.74 | 23.0 / 24.6 |
| Hill48, Ludwik | 4 | 4.96 / 5.44 | 6.85 / 7.62 | 7.76 / 8.00 | 49.4 / 54.0 |

Whole identifications, large deformation, 10 runs, from (120, 500) for linear and (300, 1500, 0.9) for Ludwik hardening:

| Fields | Threads | Linear | Evaluations + updates | Ludwik | Evaluations + updates |
|---|---|---|---|---|---|
| Uniform | 1 | 26.3 / 26.4 | 4 + 0 | 162 / 162 | 8 + 0 |
| Total | 1 | 133 / 133 | 6 + 2 | 692 / 694 | 11 + 4 |
| Incremental | 1 | 185 / 197 | 9 + 3 | 636 / 639 | 12 + 3 |
| Uniform | 4 | 7.5 / 8.0 | 4 + 0 | 47.8 / 50.8 | 8 + 0 |
| Total | 4 | 45.6 / 51.4 | 6 + 2 | 224 / 227 | 11 + 4 |
| Incremental | 4 | 61.6 / 65.1 | 9 + 3 | 192 / 203 | 12 + 3 |

- The von Mises kernel wins by 10 to 20% per evaluation and by half in updates of the fields, where Hill48 needs three more perturbed stresses. Its parameters are Y0, K and n alone, so there are no tied derivatives.
- Ludwik takes 3.4 times as long as linear hardening per evaluation of work and Jacobian. This is the power law, not the general kernel: with linear hardening the general kernel takes 3.49 to 3.60 ms for stress against 3.03 to 3.13, and 6.97 to 7.12 for work and Jacobian against 5.99 to 6.19 (1 thread, three rounds of 60).
- So linear hardening keeps its own kernel, 14 to 18% faster and with unchanged results. Before and after this work it takes 3.06 and 3.03 ms for stress, Hill48 with Ludwik hardening 17.1 and 17.1.

### Accuracy

- Stress against the scalar reference `VMPlasticity`: at most 1.1e-5 MPa over all points and steps of `full_data`, plastic strain 3.8e-10. With random steps far larger than in a test, 1.3e-4 MPa.
- **The scalar reference was wrong for small n.** With n = 0.12 its Newton iteration cycled at first yield, where the slope of the law is infinite, and returned without converging, 2.2e-4 MPa off. It now keeps a bracket.
- Jacobian against central differences: within 1.3e-8 of the largest entry.
- Synthetic recovery: three materials (one with n = 0.12), small and large deformation, three kinds of fields, five far starts: all 90 converge to within 8.7e-7. **With strain noise, `--unloading extrapolate` does not converge** (57 to 71 evaluations, K up to 7% off).

### CalculiX

`fe_ludwik_exact`: 2428 CPS8R at full thickness, 18544 points x 50 steps, 6272 N, largest strain 12.2%; Y0 = 174, K = 504, n = 0.51. Errors in brackets. The last column is the largest error of the flow curve from p = 0.001 to 0.066, the 99% quantile at the end. All three default starts agree.

| Data | Fields | Y0 | K | n | Flow curve |
|---|---|---|---|---|---|
| Exact, large deformation | Uniform | 174.25 (+0.14%) | 515.6 (+2.3%) | 0.5162 (+1.2%) | 0.33% |
| | Total | 174.53 (+0.31%) | 520.7 (+3.3%) | 0.5198 (+1.9%) | 0.44% |
| | Incremental | 174.24 (+0.14%) | 513.2 (+1.8%) | 0.5149 (+1.0%) | 0.28% |
| Exact, small strain | Uniform | 171.84 (-1.2%) | 378.2 (-25%) | 0.4500 (-12%) | 5.6% |
| Displacements, default linear fit | Uniform | 168.45 (-3.2%) | 476.1 (-5.5%) | 0.4936 (-3.2%) | 2.5% |
| | Total | 169.50 (-2.6%) | 500.7 (-0.7%) | 0.5079 (-0.4%) | 2.3% |
| | Incremental | 167.36 (-3.8%) | 437.8 (-13%) | 0.4677 (-8.3%) | 3.3% |
| Displacements, `--smoothing 1` | Uniform | 173.44 (-0.3%) | 506.5 (+0.5%) | 0.5131 (+0.6%) | 0.46% |
| | Total | 173.94 (-0.03%) | 517.8 (+2.7%) | 0.5210 (+2.2%) | 0.54% |

- Y0 from displacements is 3% low at the default width, as with linear hardening on this specimen.
- **Stress at single points of the FE model is not plane stress.** The stress through the thickness is 2.3 MPa RMS (4.1 at the last step) and up to 52 MPa on a coarse mesh. Where it is below 0.2 MPa, the equivalent stress agrees within 0.08 MPa and the components within 0.07 MPa RMS, 0.77 at most; load steps four times finer reduce that to 0.25.
- `*PLASTIC` in CalculiX hardens in Cauchy stress, not Kirchhoff stress as written here before. See `scripts/fe/README.md`.
- Fits with the wrong law: linear hardening on these data gives 189.3 and 2535 with a residual of 28406 N², against 3.4 with Ludwik. Swift gives 257 N² and a flow curve within 2.8%. Ludwik on `full_data`, made with linear hardening, ends on its bound n = 1 with the parameters of the linear fit.

### How well one test determines Y0, K and n

At the true parameters and with exact strain. Jacobian for relative changes of the parameters; the noise is white, 10 N on each force, and its effect is the standard deviation to first order.

| Strain | Fields | Condition number | Same, unit columns | Y0-K | Y0-n | K-n | Y0, K, n with noise, % | Flow curve at p = 0.001, 0.01, 0.05, 0.1, % |
|---|---|---|---|---|---|---|---|---|
| `fe_ludwik_exact` | Uniform | 231 | 119 | 0.951 | 0.979 | 0.994 | 0.83, 7.4, 4.7 | 0.10, 0.17, 0.59, 1.31 |
| | Total | 210 | 130 | 0.950 | 0.980 | 0.993 | 0.63, 4.8, 3.2 | 0.09, 0.12, 0.35, 0.82 |
| | Incremental | 112 | 49 | 0.905 | 0.952 | 0.990 | 0.85, 7.4, 4.8 | 0.10, 0.16, 0.59, 1.32 |
| `full_data` | Uniform | 104 | 67 | 0.902 | 0.953 | 0.990 | 0.22, 1.6, 1.0 | 0.05, 0.04, 0.12, 0.27 |
| | Total | 122 | 86 | 0.914 | 0.962 | 0.989 | 0.23, 1.5, 1.0 | 0.06, 0.04, 0.11, 0.25 |
| | Incremental | 83 | 22 | 0.842 | 0.903 | 0.986 | 0.41, 4.4, 2.6 | 0.07, 0.06, 0.41, 0.84 |

- **The three are weakly determined; the flow curve is not.** 10 N, 0.16% of the largest force, moves K by 7% on `fe_ludwik_exact`, but the flow curve by 0.2% at p = 0.01. This also explains the errors of 1 to 3% in K and n above from exact data.
- With n held and Y0 and K fitted, uniform field on `fe_ludwik_exact`: n = 0.45 leaves 4.1 N RMS (K = 423, flow curve within 1.9%), n = 0.57 leaves 3.1 N (K = 610, 2.2%), n = 0.51 leaves 0.45 N. A load cell with an error of a few N cannot tell them apart.
- Total fields help on this specimen (K 4.8 against 7.4%) but not on `full_data`. Incremental fields have the best condition number, yet not the smallest errors: they pass on more force noise. **The condition number alone does not rank the fields.**
- The larger strains of `full_data` (median p of 0.026 against 0.006 at the end) determine all three about four times better. For a demonstrator, more of the specimen should yield well beyond p = 0.01.
- This says nothing about strain noise, which biases the parameters as well as scattering them.

```sh
cargo test --release --test ludwik study_identifiability -- --ignored --nocapture
cargo test --release --test ludwik study_timings -- --ignored --nocapture
cargo run --release -- fe_ludwik_exact --hardening ludwik --fields total
```

## The demonstrator, 2026-12-23

One virtual test from FE to the flow curve, made by one command and described in [`demonstrator.md`](demonstrator.md): a new specimen (two unequal elliptical notches, 12540 points x 28 steps, 6217 N), Ludwik with Y0 = 174, K = 504, n = 0.51, stereo images with the noise of the Manta camera. Specimen, tolerances and predictions were committed before the first identification.

| Largest error of the flow curve, % | Uniform | Total | Tolerance |
|---|---|---|---|
| Exact F | 0.07 | 0.12 | 0.5 |
| Exact displacements, default fit | **1.63** | 0.75 | 1.0 |
| Stereo DIC, no noise | **1.53** | 0.76 | 1.5 |
| Stereo DIC, camera noise, worst of 3 | 1.34 | 0.73 | 2.0 |

- **The error enters in the plane fit from displacements to strain**, near the outline, not in DIC and not by noise. `--smoothing 1` on exact displacements gives 0.33% (uniform) and 0.14% (total), but with noise it biases Y0 to 190 and 184 MPa.
- 21 of 24 tolerances met. The third miss is the strain itself, 716e-6 RMS against 500e-6.
- Time with 6 threads: 9.7 minutes in full (FE 3.2, images 1.3, DIC 4.3, fits 0.6, report 0.3), 2.5 with `--quick`. A second full run from an empty folder moved no flow curve by more than 0.016%. The miss of 1.53% against 1.5% is therefore marginal: it was 1.51% there.
- Two predictions of deliberate faults were wrong. Force x 1.05 raises the curve by 4.9 to 6.4%, not evenly by 5%, as E is held. The small strain formulation lowers it by 6.9% at p = 0.098, not 9.4%, and leaves almost no residual in the uniform field.
- CalculiX failed on Ludwik tables of more than 200 rows (n below about 0.48 at K = 504), and with plastic strains of 1e-23 in them the force at first yield was 1.6 times too high. `fe.py` now writes at most 200 rows and starts at 1e-12.

```sh
uv run --project scripts/demonstrator scripts/demonstrator/run.py
uv run --project scripts/demonstrator scripts/demonstrator/run.py --quick
```

## Hill48 on ten measured DC04 tests, 2026-12-23

Deep-notched tests at 30, 45 and 60 degrees to the rolling direction (issue 39), Hill48 with Ludwik hardening, E = 200000, eight starts per fit. Settings, error measures and what each source has seen were committed before the first fit: [`dc04-protocol.md`](dc04-protocol.md), with five later changes and their reasons. Unless stated: the author's prepared data and total sensitivity fields. "45" means the sound tests of that angle together (without DN-45-2, DN-30-3 and DN-60-3, which bent), "30+45" both angles.

**In short**

- **DN-45 alone reproduces the paper.** The curves agree within 2.5% RMS and the r-values within 0.15, inside the tolerances set before (3%, 0.2).
- **Two angles predict the force of the third within 2 to 5%**, the dogbone parameters only within 7 to 15%, no better than an isotropic material (7 to 9%). The fit for one of the three left-out angles, 30, did not converge.
- **No source predicts the bulge test**, which none has seen. To a strain of 0.1, notched fits are 7 to 9% off (low), dogbone parameters 10% (high). From 0.1 to 0.3 the dogbone parameters are better, 5% against 8 to 10%.
- **No sound notched fit gives the measured r-values**: 1.2 to 1.5 at 0 degrees against 1.89, and 0.9 to 1.5 at 90 against 2.08. The paper found the same. With one Hill48 set the forces, the r-values and the bulge test do not go together.
- **DN-60 alone and 45+60 fail with total fields**, and the check of the material angle did not confirm it. See below.

### Checks

| Fit of DN-45-3 | Y0 | K | n | s22 | s33 | s12 | Same minimum |
|---|---|---|---|---|---|---|---|
| `data/dn45`, 37 steps | 172.2 | 530 | 0.511 | 171.5 | 185.8 | 103.6 | 8 / 8 |
| New export, 39 steps | 172.6 | 539 | 0.517 | 172.1 | 186.5 | 103.9 | 8 / 8 |
| Paper | 174.3 | 504.4 | 0.51 | 176.7 | 190.5 | 106.3 | |

- The two exports have the same grid and forces but differ in F by up to 4.6e-3. `data/dn45` was smoothed with a Gaussian window of 12 points, which shifts F by half a grid point, the new file with the centred window of 13. Recomputing both from the raw displacements shows it. DN-45-1, DN-45-2 and DN-30-2 have the shifted window too.
- **The material angle is not confirmed by the fits.** DN-30-1, DN-45-3 and DN-60-1 together have the *largest* SSR with the right angles (60, 45, 30): 5.5e-2, against 3.1e-2 for (30, 45, 60). But the SSR of total fields cannot rank them, since exchanging rolling and transverse direction gives the same material and still moves it by 16 to 27%. With the same fixed fields for all cases (`lean`), all eight choices of sign lie within 6%. Alone, DN-60 prefers the right sign (SSR 20 to 31% lower), DN-30 the wrong one (6 to 12% lower). The material is nearly the same along and across the rolling direction, so the data hardly tell. The size of the angles is settled otherwise: the author's prepared file of each test stores it (`dataInfo.angle`: 60, 45, 30 for DN-30, 45, 60), in the convention used here. Its sign, which way the rolling direction leans in the images, rests on the author's setup.
- Force and displacement are synchronous in all ten tests. For DN-30-3 the file starts at image 20, where Table 7 says 11.

### Fits

| Tests | Y0 | K | n | s22 | s33 | s12 | Stress at 0.002, 0/45/90 | r, 0/45/90 | Same minimum |
|---|---|---|---|---|---|---|---|---|---|
| DN-30-1 | 176.6 | 551 | 0.470 | 156.6 | 171.7 | 96.7 | 206, 196, 181 | 1.54, 1.08, 0.91 | 8 / 8 |
| DN-30-2 | 163.2 | 474 | 0.391 | 148.8 | 161.0 | 90.2 | 205, 197, 185 | 1.43, 1.09, 0.95 | 8 / 8 |
| DN-30-3 (bent) | 195.2 | 594 | 0.559 | **80** | 99.5 | 94.6 | 214, 148, 85 | -2.81, 0.05, 0.35 | 2 / 8 |
| DN-45-1 | 176.5 | 491 | 0.513 | 178.3 | 191.6 | 107.0 | 197, 209, 199 | 1.30, 1.10, 1.36 | 8 / 8 |
| DN-45-2 (bent) | 165.5 | 550 | 0.559 | 170.4 | 186.3 | 107.3 | 182, 206, 188 | 1.37, 1.01, 1.58 | 8 / 8 |
| DN-45-3 | 172.6 | 539 | 0.517 | 172.1 | 186.5 | 103.9 | 194, 205, 194 | 1.35, 1.11, 1.33 | 8 / 8 |
| DN-45-4 | 180.0 | 541 | 0.534 | 179.4 | 193.9 | 109.0 | 200, 211, 199 | 1.34, 1.08, 1.32 | 8 / 8 |
| DN-60-1 | 87.6 | 168 | 0.605 | 198.7 | 110.0 | 103.9 | 91, 160, 213 | 0.39, 0.06, -3.26 | 3 / 8 |
| DN-60-1, next | 166.4 | 474 | 0.553 | 193.4 | 188.3 | 109.2 | 182, 207, 213 | 0.92, 0.99, 1.84 | |
| DN-60-2 | **80** | 139 | 0.574 | 206.4 | 97.2 | 100.1 | 84, 149, 224 | 0.31, -0.03, -2.74 | 3 / 8 |
| DN-60-2, next | 165.3 | 376 | 0.410 | 176.5 | 182.7 | 103.1 | 195, 213, 209 | 1.13, 1.07, 1.52 | |
| DN-60-3 (bent) | 91.8 | 173 | 0.662 | 215.8 | 112.9 | 105.7 | 95, 161, 228 | 0.35, 0.07, -3.29 | none converged |
| 30 | 169.2 | 507 | 0.429 | 152.2 | 166.2 | 93.4 | 205, 196, 183 | 1.50, 1.08, 0.94 | 8 / 8 |
| 45 | 171.2 | 481 | 0.496 | 173.8 | 187.8 | 105.5 | 193, 208, 196 | 1.32, 1.08, 1.42 | 8 / 8 |
| 60 | **80** | 142 | 0.591 | 200.9 | 98.9 | 101.8 | 84, 151, 217 | 0.34, -0.03, -2.69 | 8 / 8 |
| 30+45 | 173.2 | 499 | 0.467 | 169.4 | 182.3 | 101.3 | 200, 205, 196 | 1.33, 1.12, 1.21 | 8 / 8 |
| 30+60 | 171.4 | 489 | 0.478 | 176.3 | 187.6 | 104.8 | 196, 211, 202 | 1.25, 1.10, 1.42 | 8 / 8 |
| 45+60 | 146.7 | 350 | 0.465 | 162.5 | 182.4 | 108.4 | 166, 214, 185 | 1.40, 0.92, 2.52 | none converged |
| 30+45+60 | 176.0 | 486 | 0.463 | 179.8 | 187.0 | 102.3 | 203, 208, 208 | 1.16, 1.17, 1.27 | 8 / 8 |
| All ten | 180.0 | 505 | 0.480 | 183.5 | 189.8 | 103.7 | 206, 208, 210 | 1.14, 1.18, 1.24 | 8 / 8 |
| Set 1 (30-2, 45-3, 60-2) | 172.4 | 475 | 0.449 | 177.2 | 183.9 | 100.4 | 202, 206, 208 | 1.14, 1.18, 1.29 | 8 / 8 |
| Set 2 (30-1, 45-1, 60-1) | 180.3 | 500 | 0.467 | 183.3 | 188.6 | 102.3 | 208, 207, 211 | 1.11, 1.20, 1.20 | 8 / 8 |
| *Measured, dogbones* | | | | | | | 204, 221, 219 | 1.89, 1.38, 2.08 | |

Bold: on a bound. The stresses in the last row are the first readings beyond a plastic strain of 0.002.

- **DN-60 alone** ends in minima with negative r-values, which no metal has. A plausible one exists with 14 to 26% more SSR, but as fields and scales follow the parameters, the SSR does not decide between them.
- **45+60**: the eight starts stop at the limit of 500 evaluations at SSRs from 0.15 to 1.27, still changing after 19 to 49 updates of the fields. The numbers above are not a result.
- **Uniform field**: unusable for this. Of 23 fits only DN-45-1 reaches one minimum from all starts, with r-values near 0. Yet Set 2 predicts the unseen forces within 1.1 to 3.2%, with r-values of -0.2. **A small force error therefore says little about anisotropy.**

### Against the paper

| Test | Difference of Y0, K, n, s22, s33, s12, % | Tension at 0/45/90, RMS % | r here - paper, 0/45/90 | Mean difference from dogbones, % (paper's values) |
|---|---|---|---|---|
| DN-45-1, total | +0.1, -4.1, -6.7, -2.3, -2.4, -3.1 | 2.5, 1.2, 0.5 | +0.01, +0.02, -0.15 | 1.9 (2.4) |
| DN-45-3, total | -1.0, +6.8, +1.4, -2.6, -2.1, -2.3 | 1.2, 0.8, 1.1 | +0.04, 0.00, -0.07 | 1.3 (1.2) |
| DN-45-4, total | +1.3, +1.3, +4.7, +1.2, +2.0, +2.7 | 1.3, 0.2, 1.5 | +0.04, -0.02, +0.03 | 1.2 (1.3) |
| DN-45-1, by hand | +7.5, +8.8, -6.0, -4.2, +0.3, -3.2 | 11.8, 0.5, 2.7 | +0.09, +0.12, -0.61 | 4.9 (6.2) |
| DN-45-3, by hand | +4.7, +17.9, -1.3, -4.1, +3.0, -3.0 | 9.3, 2.5, 1.2 | +0.05, +0.14, +34.6 | 15.1 (17.9) |
| DN-45-4, by hand | -31.0, -42.9, +9.6, +82.7, +13.3, +3.5 | 37.9, 3.9, 94.2 | +5.60, +0.16, -11.5 | 18.4 (19.5) |

- "By hand" are the three fields of equations 26 to 28. The first two tests come close to the published sets; the third does not. Its published s22 is exactly 100.0, which looks like the bound in the author's script.
- The last column applies one definition to both sets of parameters. The paper prints 2.7, 1.4 and 1.2% for the first three, over a range of strain it does not state.
- Table 5 is the only place with Hill48 parameters from notched tests. The paper's parameters for 30 and 60 degrees are of Yld2000-2D, so those fits have nothing to be compared with.

### Predictions

Error of the force of each sound notched test, RMS in %, mean error in brackets. **Bold: the test was in the fit.** A test fitted alone leaves 1.6 to 2.4%, so about 2% is the floor.

| Parameters from | DN-30-1 | DN-30-2 | DN-45-1 | DN-45-3 | DN-45-4 | DN-60-1 | DN-60-2 |
|---|---|---|---|---|---|---|---|
| Dogbones, yield stresses | 9.7 (+8.2) | 8.9 (+8.3) | 11.6 (+9.1) | 11.0 (+9.9) | 9.2 (+6.0) | 8.8 (+7.5) | 6.6 (+5.3) |
| Dogbones, Lankford | 11.9 (+10.4) | 11.1 (+10.4) | 14.7 (+12.3) | 14.1 (+12.9) | 12.0 (+8.9) | 10.8 (+9.6) | 8.4 (+7.2) |
| Dogbone at 0, isotropic | 6.9 (-5.7) | 6.6 (-3.7) | 7.3 (-7.3) | 6.6 (-5.6) | 8.1 (-7.3) | 9.0 (-7.7) | 9.2 (-7.1) |
| 45 | 2.6 (-0.8) | 3.5 (+1.0) | **1.9** | **1.6** | **2.4** | 3.2 (-1.9) | 3.7 (-1.7) |
| 30+45, leaves out 60 | **1.9** | **3.1** | **2.1** | **1.5** | **2.7** | 4.2 (-3.0) | 4.8 (-3.0) |
| 30+60, leaves out 45 | **1.9** | **3.2** | 2.7 (+0.9) | 2.5 (+2.2) | 2.0 (-0.1) | **1.7** | **2.3** |
| 45+60, leaves out 30, not converged | 5.4 (-4.1) | 5.0 (-1.9) | **1.9** | **1.8** | **2.2** | **1.8** | **2.2** |
| 30 | **1.7** | **2.6** | 4.3 (-4.2) | 3.7 (-2.9) | 5.5 (-5.1) | 9.7 (-8.4) | 10.1 (-8.2) |
| 60 | 43.6 (-40.9) | 40.0 (-36.6) | 20.4 (-19.9) | 18.9 (-17.5) | 20.0 (-18.7) | **1.6** | **1.7** |

Dogbone and bulge tests, model minus test. Dogbone data are unseen by every notched fit; the dogbone parameters were made from them, except where marked with *.

| Parameters from | Tension 0, RMS % (mean) | 45 | 90 | r - measured, 0/45/90 | Bulge to 0.1, RMS % (mean) | Bulge 0.1 to 0.3 | rb (measured 0.77) |
|---|---|---|---|---|---|---|---|
| Dogbones, yield stresses | 0.9 (+0.4) | 1.4 (-0.4) | 1.9 (-0.6) | 0.00*, +0.40*, -0.02 | 9.7* (+8.4) | 4.9* (+4.8) | 0.92* |
| Dogbones, Lankford | 0.9 (+0.4) | 10.3* (+10.1) | 2.0* (-0.8) | +0.01, -0.03, -0.03 | 9.7* (+8.4) | 4.9* (+4.8) | 0.93* |
| Dogbone at 0, isotropic | 0.9 (+0.4) | 5.0* (-4.8) | 2.8* (-2.2) | -0.89*, -0.38*, -1.08* | 15.6* (-15.0) | 18.9* (-18.9) | 1.00* |
| 45 | 3.1 (-3.1) | 1.3 (+0.1) | 4.1 (-3.8) | -0.56, -0.30, -0.65 | 9.4 (-8.4) | 10.3 (-10.2) | 0.93 |
| 30+45 | 2.5 (+2.4) | 1.5 (-0.3) | 3.4 (-2.9) | -0.55, -0.26, -0.87 | 8.9 (-7.8) | 10.4 (-10.3) | 1.11 |
| 30+60 | 0.8 (-0.3) | 2.6 (+2.2) | 1.9 (+0.4) | -0.64, -0.28, -0.65 | 7.3 (-6.0) | 8.2 (-8.1) | 0.88 |
| 30+45+60 | 2.9 (+2.8) | 1.2 (-0.2) | 3.2 (+2.7) | -0.73, -0.21, -0.81 | 7.9 (-6.4) | 9.7 (-9.7) | 0.91 |

- **30+60 predicts the dogbone curves within 0.8, 2.6 and 1.9%**, about as well as the parameters made from them. The yield stresses of the notched tests are right; their r-values are not.
- The Lankford set shows the conflict inside the dogbone data: it has the right r-values and is 10% high at 45 degrees.
- Hill48 ties the biaxial yield stress to the r-values, so it is high with the measured ones (s33 / Y0 = 1.23) and low with those of the notched tests (1.05 to 1.10). The model is the likely limit, for #26 to test.
- The bulge curve is judged on the plastic part of the measured strain. Its thickness strain is the sum of the in-plane strains, so its elastic part is 2 (1 - nu) s / E. The files do not say which axis is the rolling direction, which matters only for rb.

### From the raw displacements

The same steps, with F by our local linear fit (`raw`):

| Tests | Stress at 0.002, 0/45/90, prepared | raw | r, prepared | raw |
|---|---|---|---|---|
| 45 | 193, 208, 196 | 195, 205, 196 | 1.32, 1.08, 1.42 | 1.37, 1.18, 1.40 |
| 30+45 | 200, 205, 196 | 198, 202, 194 | 1.33, 1.12, 1.21 | 1.40, 1.19, 1.27 |
| 30+60 | 196, 211, 202 | 193, 208, 199 | 1.25, 1.10, 1.42 | 1.32, 1.15, 1.51 |
| 30+45+60 | 203, 208, 208 | 200, 205, 204 | 1.16, 1.17, 1.27 | 1.22, 1.23, 1.35 |
| Set 1 | 202, 206, 208 | 194, 205, 201 | 1.14, 1.18, 1.29 | 1.26, 1.19, 1.45 |

- The yield stress moves by 1 to 2%, by 4% for Set 1, and r-values mostly rise, by up to 0.16. Every statement above holds on this route too, with the failures of DN-60 and 45+60. Agreement with Table 5 stays within the tolerances (2.7% and 0.12), also at the steps of Table 7 (`table7`: 2.3% and 0.11).
- The grids of these stereo tests are curved, by up to 0.09 mm along a row. `displacement::cell_areas`, and so the command line, refuses them. The example computes the areas itself.

### Fields which stay fixed (second analysis)

Decided after the failures above, so not part of the protocol's main result. Nine sensitivity fields of the isotropic material (`fixed`), computed once and never updated:

- **All 23 fits reach one minimum from all eight starts**, in about 10 evaluations, none on a bound. DN-60 alone gives stresses of 189, 214, 200 and r = 1.22, 0.98, 1.60 (DN-60-1), and 189, 213, 204 and 1.13, 1.00, 1.62 (DN-60-2).
- The left-out angle is predicted within 2.8 and 3.5% (30, from 45+60), 2.5 to 3.7% (45) and 4.4 and 5.3% (60).
- DN-45 differs more from the paper than with total fields, with Y0 lower by 3 to 8%, and DN-30 alone is worse (r at 90 degrees 0.65 to 0.85). The bulge test and the r-values stay as wrong as before.
- So the false minima come from fields and scales which follow the parameters. Whether fixed fields are as accurate where the truth is known has not been tested.

### Limits

- The errors include edge bias of the smoothing (#37), so the fits are to be repeated after it. Differences of 2 to 3% between repeats of one angle set the scale for all of this.
- Residuals of several tests have no weights, and the tests have 24 to 47 steps.
- Total fields took 22 minutes for all 23 fits with 4 threads on a shared machine, a third of it for 45+60, which does not converge. Fixed fields took 2.3 minutes. Single runs, not benchmarks.

```sh
uv run --project scripts/export_data python scripts/export_data/dc04.py data/dc04_processed data/dc04
cargo run --release --example dc04 -- export
cargo run --release --example dc04 -- angles
cargo run --release --example dc04 -- lean
cargo run --release --example dc04 -- fit prepared total      # also uniform, fixed
cargo run --release --example dc04 -- fit prepared manual DN-45-1 DN-45-3 DN-45-4
cargo run --release --example dc04 -- fit raw total
cargo run --release --example dc04 -- fit table7 total DN-45-1 DN-45-3 DN-45-4
cargo run --release --example dc04 -- report prepared         # also raw, table7: all tables

## Realistic images

2026-12-23, issue 38, `scripts/dic`: `look.py`, `image_statistics.py`, `static_noise.py`.

### Plan of the comparison, committed before DIC was run on any static image

- **Real**: 10 images of a deep-notched DC04 specimen at rest, 1 s apart, 25 June 2018, for each of the two cameras. **Virtual**: 10 images of a sheet of about the same outline (`static_noise.py --draw`).
- 2D DIC by pyvale: subset 21, points 8 pixels apart, the project's prefilter and settings, images 1 to 9 against image 0. Every displacement field loses its shift and rotation. The RMS of the rest, over all points whose subset lies on the specimen, is compared for U and for V.
- **Tolerance: realistic images give the real RMS within 20%**, in U and in V. Judged three times: a virtual set with blur, brightness and noise of camera 0, one with those of camera 1, and one with `--realistic` as it is, against the mean of both cameras.
- Reported besides, not judged: the same without the affine part, near and away from the outline, and the old images (ideal look, Manta noise 0.504, 0.0155).
- The look was matched to grey levels, gradients and spectrum of the images, and the noise to their differences. If it is changed after this comparison, this section says so and why.

### Result: DIC noise of real and virtual images

About 54500 points, 9 images each, none lost. RMS in pixels, without shift and rotation:

| | U | V | Virtual / real: U | V | Tolerance 0.8 to 1.2 |
|---|---|---|---|---|---|
| Real, camera 0 | 0.0175 | 0.0164 | | | |
| Real, camera 1 | 0.0163 | 0.0156 | | | |
| Virtual, as camera 0 | 0.0151 | 0.0149 | 0.86 | 0.91 | met |
| Virtual, as camera 1 | 0.0136 | 0.0135 | 0.83 | 0.87 | met |
| `--realistic` as it is, against the mean of both | 0.0143 | 0.0142 | 0.85 | 0.89 | met |
| **Ideal images, Manta noise**, against the mean | 0.0075 | 0.0075 | **0.44** | **0.47** | not judged |

- **The images used so far have less than half the real noise.** Realistic ones have 83 to 91% of it. All ratios are below 1, so this is a bias and not scatter. The look was not changed afterwards.
- **What is missing**, for camera 0. In real images the points move together over long distances: the part smoother than 48 pixels is 0.0045 pixels after removing the affine part, against 0.0011 in virtual ones. Warm air is a likely cause, not proven. The rest is 0.0156 against 0.0149.
- Without the affine part the ratios of all points are 0.88 and 0.94 (camera 0), 0.87 and 0.94 (camera 1). U scatters more than V in both cameras, by 7%, and not in virtual images.
- **Near edges virtual images are too good**: 14 to 40 pixels from the outline the ratios are 0.77 and 0.81 (camera 0), 0.68 and 0.72 (camera 1). There, real specimens get darker (grey level 61 against 69 inside) and lose gradient, and scatter grows to 0.0199. The virtual light is a plane and does not do that. This matters for issue 37.

### The real images in numbers

`image_statistics.py`. Virtual: `static_noise.py --draw`. The second notched specimen was not used for matching:

| | Static, camera 0 | camera 1 | `--realistic` | Ideal | Second notched, 2018 |
|---|---|---|---|---|---|
| Mean grey level | 68 | 73 | 71 | 123 | 57 |
| 5, 50, 95% / mean | 0.26, 0.84, 2.24 | 0.22, 0.82, 2.32 | 0.24, 0.83, 2.26 | 0.32, 1.07, 1.64 | 0.29, 0.87, 2.14 |
| In the middle half of the range | 41% | 39% | 41% | 19% | 43% |
| Gradient, grey levels per pixel | 18.6 | 22.5 | 20.6 | 34.7 | 14.3 |
| Gradient / mean | 0.273 | 0.310 | 0.291 | 0.283 | 0.252 |
| Correlation 0.5 at, pixels | 2.68 | 2.47 | 2.51 | 2.20 | 2.84 |
| Speckle, pixels | 4.89 | 4.89 | 4.87 | 5.00 | 4.77 |
| Light: right, down | -0.06, -0.27 | -0.05, -0.26 | -0.05, -0.26 | 0, 0 | +0.08, +0.20 |
| Fine detail / mean | 0.066 | 0.105 | 0.081 | 0.098 | 0.042 |

- **Matched** by least squares to 33 numbers of each camera (grey levels, gradients, heights of the local extremes, spectrum), blur apart for each. Grey levels agree within 0.05 of the mean. **Second specimen**: the distribution of grey levels fits, but its gradient is 14% lower and fine detail half: it is less sharp, and darker. Light falls from another side.
- **The contrast is not what was wrong.** Relative to the mean, ideal and real gradients are the same. Real images are darker, 70 against 123, and their noise is higher. The histogram without two humps comes from blur, ragged edges and uneven paint together.
- **Look at the images too.** A first model matched grey levels, gradient and spectrum with less blur and smooth edges, and looked nothing like the photographs. It was replaced before any DIC. What still differs to the eye: real bright lines are more continuous.
- **The light varies by 27% from the centre to the lower side**, not by 5 to 6%. The smaller number is what blobs of ink leave at a scale of 40 pixels.

### Camera noise, without vibration

Shift, rotation, stretch and brightness of every image are fitted and removed first:

| | A | B | At 40 | 100 | 200 | Ratio steep / flat | Neighbours |
|---|---|---|---|---|---|---|---|
| Camera 0 | 0.405 | 0.0387 | 1.95 | 4.3 | 8.1 | 1.05 | -0.001 |
| Camera 1 | 0.584 | 0.0382 | 2.1 | 4.4 | 8.2 | 1.10 | -0.009 |
| Manta curve, + 1/12 | 0.587 | 0.0155 | 1.2 | 2.1 | 3.7 | | |

- **Most of the bend, and all of the correlation of neighbours and of the difference between the cameras seen before, came from vibration.** What is left is a straight line within 5%, white, and the same for both cameras. So there is no option for a bend.
- The variance is 1.6 times that of the Manta curve at a grey level of 40 and 2.2 times at 200. Vibration is 0.021 and 0.023 pixels RMS, turn and stretch 0.006 and 0.008 at the sides of the image, brightness 0.04%.
- A includes 1/12 from rounding and what the fault of the frame grabber adds.
- Motion is mostly common to both cameras (correlation 0.75 along x, 0.87 along y), so the specimen moves more than the cameras. Their relative motion along x is 0.014 pixels.

### The demonstrator with realistic images

`run.py --realistic`, 3 noise seeds, defaults. Errors of DIC at interior points, without the plane of every step, U / V / W in pixels; flow curve error in %, worst seed:

| | Ideal | Realistic |
|---|---|---|
| DIC at rest, noise | 0.0048 / 0.0049 / 0.027 | 0.0093 / 0.0093 / 0.052 |
| DIC under load, no noise | 0.0021 / 0.0021 / 0.0054 | 0.0032 / 0.0034 / 0.0085 |
| DIC under load, noise | 0.0052 / 0.0053 / 0.027 | 0.0097 / 0.0099 / 0.053 |
| Strain 22, last step, all points, 1e-6 | 716 | 720 |
| Flow curve, uniform: no noise, noise, less unloaded | 1.53, 1.34, 1.50 | 1.60, **1.83**, 1.44 |
| Flow curve, total: the same | 0.76, 0.73, 0.74 | 0.71, **0.77**, 0.66 |
| Largest difference between seeds, uniform, total | 0.17, 0.07 | 0.78, 0.52 |
| Residual of the uniform field, N RMS, seeds 1 to 3 | 4.3, 5.1, 4.7 | 28, 18, 18 |
| Tolerances met, of 24 | 21 | 16 |

- **Worse, but smoothing still dominates.** Twice the noise of DIC adds 0.5% to the worst error of the uniform field and nothing certain to that of total fields. The spread between seeds is 5 and 7 times as large.
- New misses, with unchanged tolerances: U and V without noise 0.0034 (0.003), with noise 0.0207 (0.009) and W 0.100 (0.045), both with the vibration in them, and the spread of seeds 0.78 and 0.52% (0.5%).
- **Vibration makes the residual, noise does not.** The same three seeds without vibration (`stereo_correlate.py` without `--vibration`): residual 6.4, 7.0, 6.9 N, flow curve 1.47, 1.55, 1.01% (uniform) and 0.86, 0.75, 0.59% (total). A relative motion of the two cameras of 0.03 pixels moves the sheet by 0.0016 mm along z for the software, an even strain of 5e-6 or about 25 N in the elastic range.
- **`--vibration` overstates this**, since it shakes both cameras independently: 0.028 pixels between them along x against 0.014 measured. Left as it is, because the model was not to be changed after seeing results.
- Time, 6 threads, another job running: FE 5.0 minutes, images 2.1, DIC 8.6, fits 1.1. DIC takes 4.4 to 4.9 s per pair.

```sh
uv run --project scripts/dic scripts/dic/static_noise.py --draw <folder> --realistic --noise 0.41 0.0385 1 --vibration 0.02
uv run --project scripts/dic scripts/dic/static_noise.py <folder>/*.tiff --output virtual.json
uv run --project scripts/dic scripts/dic/static_noise.py --compare real.json virtual.json
uv run --project scripts/demonstrator scripts/demonstrator/run.py --realistic
```

## Free edges: from displacements to F

2026-12-23, issue 37, `examples/edge_study.rs`.

### Protocol, committed before the comparison

- **Development specimen**: the demonstrator (two wide elliptical notches, Ludwik). Data: exact displacements; stereo DIC of realistic images without noise; the same with noise, seeds 1 to 3.
- **Test specimen**, not used to choose or tune anything: hole and two tight notches. Data: exact displacements with linear hardening (`fe_hole_notches`) and with Ludwik (`fe_ludwik`, coarser mesh); new realistic 2D images of the first, without noise and with noise and vibration, seeds 1 to 3. One camera scatters more than two, so its noise is higher than that of the demonstrator.
- **Raised edge noise**: every noisy set once more, with the part of its error which noise makes (noisy minus noise-free DIC, less a plane for each step) multiplied by 1.4 at points within 5 grid points (40 pixels) of a free edge.
- **Measures**: largest relative error of the flow curve from a plastic strain of 0.001 to the 99% quantile at the last step, uniform and total fields, as in the demonstrator. RMS error of ln U at the last step by distance to the free edge. Incremental fields are reported, not judged.
- **Candidates must** (1) have at most half the error of the default on exact displacements, in both fields; (2) have no larger error than the default on the worst seed, in both fields, with the noise as it is and raised; (3) have a spread of seeds at most 1.5 times that of the default.
- **Choice**: of those, the smallest worst case over exact displacements, all seeds, both noises and both fields. Within 0.1% of the best, the simplest wins: an order or a width before a new term, few new constants before many.
- **Test**: the one chosen method and the default on the test specimen, once. It is recommended as default only if it meets (1) with "smaller" instead of "half", and (2). Other methods may be shown there afterwards, marked as such, and do not change the choice.

### Choice, committed before the test

On the demonstrator, by the rule above: **a quadratic of width 2.65, with 1.5 times that width at points which lack a neighbour along an axis**. Worst case 0.76%, against 1.98% for the default. Widths of 3 to 4 at the edge, reached over 0 to 12 points, all give 0.8 to 1.0%, so this is the one with fewest constants and not a sharp optimum. The test specimen has not been looked at.

### Result

**On exact displacements the error falls by 87 / 70% on the demonstrator and by 39 / 37% on the test specimen (uniform / total), but by the rule above the new fit is not recommended as the default**: on the test specimen with realistic noise its worst error of total fields is 1.81 and 1.88%, against 1.78 and 1.71%. It is there as `--method quadratic`; the default is unchanged, bit for bit.

Largest error of the flow curve in %, uniform / total. "Raised": noise near free edges times 1.4. The seeds are of realistic images.

| Specimen | Data | Default (plane 2.65) | `--method quadratic` | Default, exact F within 8 points of free edges |
|---|---|---|---|---|
| Demonstrator (development) | exact displacements | 1.62 / 0.74 | **0.20 / 0.22** | 0.19 / 0.09 |
| | no noise | 1.60 / 0.71 | 0.18 / 0.24 | 0.20 / 0.08 |
| | seeds 1, 2, 3 | 1.14, 1.83, 1.06 / 0.62, 0.77, 0.57 | 0.59, 0.45, 0.48 / 0.19, 0.30, 0.24 | 0.17, 0.20, 0.46 / 0.16, 0.12, 0.26 |
| | seeds, raised | 0.99, 1.98, 1.03 / 0.68, 0.76, 0.54 | 0.63, 0.76, 0.47 / 0.27, 0.33, 0.13 | 0.18, 0.20, 0.46 / 0.16, 0.12, 0.26 |
| Hole and notches (test) | exact displacements | 2.98 / 2.84 | **1.82 / 1.80** | 1.11 / 0.50 |
| | exact, Ludwik | 2.48 / 2.32 | 1.56 / 1.48 | 0.75 / 0.46 |
| | no noise | 2.73 / 2.74 | 1.37 / 1.61 | 1.22 / 0.47 |
| | seeds 1, 2, 3 | 2.50, 1.74, 2.25 / 1.69, 1.57, 1.78 | 1.66, 1.50, 1.86 / 1.76, 1.67, **1.81** | 1.88, 1.40, 2.25 / 0.38, 0.40, 0.33 |
| | seeds, raised | 3.01, 1.82, 2.20 / 1.58, 1.46, 1.71 | 2.54, 1.85, 2.13 / 1.88, 1.70, 1.85 | 1.91, 1.41, 2.21 / 0.38, 0.41, 0.33 |

Largest distance between the curves of the seeds, as they are, then raised: demonstrator 0.77 / 0.52 and 0.99 / 0.50 (default), 0.88 / 0.50 and 1.22 / 0.46 (quadratic); test 0.76 / 0.22 and 1.19 / 0.25, then 0.36 / 0.18 and 0.69 / 0.23.

| Condition on the test specimen | Uniform | Total |
|---|---|---|
| Smaller error on exact displacements | met | met |
| Not worse on the worst seed | met (1.86 against 2.50) | **missed** by 0.03 |
| The same, raised | met (2.54 against 3.01) | **missed** by 0.17 |

- **Why total fields do not gain there**: the noise of these images moves the default from -2.7 to about -1.7%, so two errors cancel. The quadratic starts at -1.6% and stays there. Which one is nearer to the truth then depends on the amount of noise.
- **Incremental fields** gain on the demonstrator (-1.29 to -0.55% exact, worst seed 1.86 to 1.08%) and on exact displacements of the test specimen (-3.19 to -2.23%), and lose with its images: -3.25 to -2.92% without noise, but worst seed 3.49 to 3.87%, raised 3.65 to 4.90%.
- One uniform fit of the test specimen (quadratic, seed 3) does not converge to 1e-6 with Y0 = 210, H = 1600 as start in the study, though the command line does from its three starts; the number above is from a tolerance of 1e-4.

RMS error of ln U at the last step in 1e-6, by distance to the free edge in grid points (0.16 mm). The seeds, noise as it is, change these by less than 10%:

| | Up to 1.5 | to 2.5 | to 4.5 | to 8.5 | more |
|---|---|---|---|---|---|
| Demonstrator, exact: default | 3035 | 2194 | 1269 | 483 | 139 |
| quadratic | 1927 | 732 | 504 | 357 | 140 |
| Test, exact: default | 6299 | 3895 | 2016 | 889 | 440 |
| quadratic | **6724** | 2321 | 1280 | 881 | 440 |

- **At the outermost points of tight notches the wide window is no better than the plane.** The gain comes from the next rows. A quadratic without the wider window has less error there, but noise then decides, see below.

### More data, looked at after the test

Signed largest error in %, uniform / total / incremental, command line:

| Data | Default | `--method quadratic` |
|---|---|---|
| Demonstrator, ideal images: no noise | -1.53 / -0.76 / -1.35 | -0.06 / -0.29 / -0.47 |
| seed 1 | -1.34 / -0.71 / -1.06 | +0.56 / -0.19 / -0.19 |
| seed 2 | -1.19 / -0.73 / -1.11 | +0.43 / -0.29 / -0.28 |
| seed 3 | -1.23 / -0.68 / -1.27 | +0.43 / -0.22 / -0.50 |
| Realistic, less unloaded: seed 1 | -1.09 / -0.59 / -0.87 | +0.34 / +0.18 / -0.55 |
| seed 2 | -1.35 / -0.58 / -1.10 | +0.12 / +0.17 / -0.39 |
| seed 3 | -1.44 / -0.66 / -0.86 | -0.33 / -0.11 / -0.57 |
| Test specimen, ideal images: no noise | -2.67 / -2.75 / -3.14 | -1.48 / -1.52 / -3.57 |
| noise | -2.19 / -2.42 / -3.02 | -1.49 / -0.91 / -3.30 |
| noise, less unloaded | -2.32 / -2.47 / -3.00 | -1.48 / -0.99 / -3.31 |

In all ten, uniform and total fields are better with the quadratic. So it loses only where noise is strong and not reduced by unloaded images. That those would turn the result of the test specimen is likely, but was not run.

### Other candidates

Worst seed, uniform / total, on the demonstrator as they are and raised, then on the test specimen (shown after the choice, and no part of it):

| Fit | Exact | Seeds | Raised | Test: exact | Seeds | Raised |
|---|---|---|---|---|---|---|
| Plane, 2.65 (default) | 1.62 / 0.74 | 1.83 / 0.77 | 1.98 / 0.76 | 2.98 / 2.84 | 2.50 / 1.78 | 3.01 / 1.71 |
| Plane, 2 | 1.00 / 0.46 | 0.82 / 0.66 | 0.87 / 0.53 | 1.82 / 1.81 | 5.83 / 3.48 | 6.39 / 3.55 |
| Plane, 1.5 at the edge to 2.65 at 8 points | 0.82 / 0.41 | 0.88 / 0.44 | 1.04 / 0.46 | 1.57 / 1.62 | 4.65 / 2.87 | 5.80 / 3.07 |
| Quadratic, 2.65 | 0.21 / 0.18 | 1.13 / 0.32 | 1.21 / 0.28 | 1.44 / 1.45 | 3.93 / 2.57 | 4.95 / 2.70 |
| **Quadratic, 2.65, outermost points 4** | 0.20 / 0.22 | 0.59 / 0.30 | 0.76 / 0.33 | 1.82 / 1.80 | 1.86 / 1.81 | 2.54 / 1.88 |
| Quadratic, 3.5 at the edge to 2.65 at 3 points | 0.22 / 0.22 | 0.53 / 0.31 | 0.83 / 0.38 | 1.91 / 1.89 | 1.70 / 1.72 | 2.22 / 1.79 |
| Quadratic, width for an even sum of weights | 0.22 / 0.27 | 0.87 / 0.42 | 0.76 / 0.45 | | | |
| Quadratic, held back towards the plane (ridge 3) | 0.75 / 0.35 | 0.79 / 0.41 | 1.02 / 0.40 | 1.86 / 1.86 | 3.24 / 2.19 | 4.25 / 2.35 |
| Quadratic minus plane in 4 modes in time | 0.21 / 0.17 | 0.75 / 0.27 | 0.91 / 0.32 | 1.42 / 1.42 | 2.12 / 1.34 | 2.89 / 1.45 |
| Quadratic, no shear at the free edge | 0.19 / 0.17 | 1.16 / 0.32 | 1.22 / 0.27 | 1.05 / 1.20 | 3.90 / 2.33 | 4.80 / 2.41 |
| Cubic, 5 | 0.59 / 0.23 | 0.84 / 0.36 | 0.97 / 0.36 | | | |

- **A width which looks good on one specimen fails on the other**: width 2 halves the worst error of the default with uniform fields on the demonstrator and more than doubles it on the test specimen, whose noise is higher (one camera; F changes between steps by 63e-6 against 47e-6).
- **The best on the test specimen for total fields keeps 4 modes in time of the correction only.** It missed the limit on the spread of seeds on the demonstrator (1.81 against 1.49% raised) and was not chosen. A combination with the wide window is worth a try on a third specimen; both have been seen now.
- **The free surface** as "no shear along the edge", which holds for isotropic materials only, helps exact data and hardly the noise. The full condition (uniaxial stress) was not tried, nor were regularisation by equilibrium, correction of DIC at cut subsets, or other virtual fields.
- **Why a quadratic**: this is known for local polynomials (Ruppert and Wand 1994, Annals of Statistics 22, 1346; cited from memory, the paper was not read again). For a first derivative an even order has the same order of bias at an edge as inside, an odd order loses one.

### Limits

- One test specimen, three seeds, one pattern of speckles. The differences which decide, 0.03 and 0.17%, are smaller than the spread of the seeds, so for total fields with strong noise the two fits are equal and not ranked.
- Images of the demonstrator are stereo, those of the test specimen 2D. "Raised" scales the noise of points which DIC gives, and is no model of why real edges are worse.

### Time

F and areas, 4 threads, 30 runs, other jobs on the machine (load 11 on 8 threads). Minimum / median in ms:

| | Default | `--method quadratic` |
|---|---|---|
| Demonstrator, 12540 points x 28 steps | 13 / 17 | 247 / 280 |
| `image_clean`, 50 steps | 31 / 43 | 177 / 193 |

A least squares problem is solved at every point whose window is cut. Not optimised.

```sh
uv run --project scripts/dic scripts/dic/images.py --realistic --calculix data/hole_notches_fe --roi 22 --output data/edge_test_images
uv run --project scripts/dic scripts/dic/correlate.py --images data/edge_test_images --job data/edge_test_images --like data/edge_test_images/exact --output data/edge_test_clean
uv run --project scripts/dic scripts/dic/correlate.py --images data/edge_test_images --job data/edge_test_images --like data/edge_test_images/exact --output data/edge_test_noise1 --noise 0.41 0.0385 1 --vibration 0.02    # and seeds 2, 3
cargo run --release --example edge_study -- demonstrator --method exact,p:1:2.65,edges:2.65,x:p:1:2.65
cargo run --release --example edge_study -- hole --method exact,p:1:2.65,edges:2.65,x:p:1:2.65
cargo run --release --example edge_study -- hole-ludwik --method exact,p:1:2.65,edges:2.65,x:p:1:2.65
```

## DC04 again: the edge fit, and fixed fields with a known material

2026-12-23, issue 41. Data, load steps, starts, bounds and error measures are those of [`dc04-protocol.md`](dc04-protocol.md).

### The quadratic at free edges on the real tests

Route `quadratic` is `raw` with the fit of `--method quadratic` (plane → quadratic in each cell). Force errors are those of the sound tests which are not in the fit, mean by angle, each with its own F.

| Tests, fields | Stress at 0.002, 0/45/90, MPa | r, 0/45/90 | Force of unseen tests, RMS % | Dogbones 0/45/90, RMS % | Bulge to 0.1, 0.1 to 0.3, RMS % |
|---|---|---|---|---|---|
| 30, total | 203 → 205, 193 → 192, 180 → 181 | 1.56 → 1.57, 1.14 → 1.15, 0.96 → 0.93 | 45: 4.9 → 5.3, 60: 10.0 → 10.6 | 6.8 → 7.7, 4.7 → 5.1, 8.9 → 9.1 | 11.6 → 11.8, 14.2 → 14.4 |
| 45, total | 195 → 195, 205 → 206, 196 → 196 | 1.37 → 1.39, 1.18 → 1.18, 1.40 → 1.41 | 30: 3.0 → 2.9, 60: 3.6 → 3.6 | 1.7 → 2.0, 1.9 → 1.8, 3.9 → 4.4 | 8.3 → 8.4, 9.2 → 9.1 |
| 60, total | 84 → 84, 146 → 147, 225 → 224 | 0.31 → 0.31, -0.00 → -0.01, -2.76 → -2.71 | 30: 43.9 → 43.9, 45: 21.6 → 21.6 | 63.1 → 63.4, 34.9 → 35.0, 8.7 → 7.8 | 61.4 → 61.6, 64.3 → 64.3 |
| 30+45, total | 198 → 198, 202 → 203, 194 → 193 | 1.40 → 1.42, 1.19 → 1.18, 1.27 → 1.28 | 60: 4.3 → 4.5 | 1.5 → 1.3, 2.0 → 1.9, 4.1 → 4.4 | 8.2 → 8.2, 9.7 → 9.6 |
| 30+60, total | 193 → 193, 208 → 208, 199 → 199 | 1.32 → 1.32, 1.15 → 1.16, 1.51 → 1.52 | 45: 2.5 → 2.5 | 1.8 → 1.8, 2.1 → 2.1, 2.2 → 2.2 | 6.8 → 6.6, 7.6 → 7.1 |
| 45+60, total (not converged) | 169 → 172, 210 → 210, 186 → 189 | 1.43 → 1.40, 1.02 → 1.04, 2.39 → 2.32 | 30: 4.8 → 4.7 | 16.9 → 15.6, 1.2 → 1.2, 10.0 → 8.7 | 10.9 → 10.4, 12.7 → 11.8 |
| 30+45+60, total | 200 → 200, 205 → 205, 204 → 205 | 1.22 → 1.23, 1.23 → 1.23, 1.35 → 1.36 | - | 1.7 → 1.6, 1.7 → 1.6, 2.2 → 2.2 | 7.4 → 7.3, 9.2 → 9.0 |
| 30, fixed | 212 → 211, 173 → 172, 173 → 172 | 1.52 → 1.57, 1.35 → 1.35, 0.71 → 0.72 | 45: 9.5 → 9.7, 60: 16.3 → 16.6 | 18.1 → 17.7, 12.1 → 12.1, 9.6 → 10.1 | 13.0 → 12.9, 10.8 → 11.0 |
| 45, fixed | 183 → 185, 203 → 204, 184 → 185 | 1.45 → 1.48, 1.06 → 1.06, 1.49 → 1.48 | 30: 2.7 → 2.6, 60: 4.5 → 4.5 | 4.7 → 4.5, 2.2 → 2.2, 6.8 → 7.1 | 8.9 → 8.8, 10.9 → 10.8 |
| 60, fixed | 182 → 183, 208 → 208, 197 → 197 | 1.20 → 1.21, 1.02 → 1.03, 1.73 → 1.74 | 30: 4.0 → 3.9, 45: 2.5 → 2.5 | 6.6 → 6.4, 4.5 → 4.5, 3.2 → 3.2 | 7.5 → 7.3, 5.1 → 4.8 |
| 30+45, fixed | 187 → 188, 200 → 200, 183 → 182 | 1.50 → 1.53, 1.10 → 1.11, 1.37 → 1.35 | 60: 5.3 → 5.6 | 2.1 → 1.8, 2.5 → 2.4, 6.7 → 7.1 | 8.0 → 8.0, 8.8 → 8.8 |
| 30+60, fixed | 185 → 185, 204 → 205, 187 → 186 | 1.46 → 1.48, 1.08 → 1.08, 1.51 → 1.52 | 45: 3.6 → 3.7 | 3.0 → 3.0, 6.6 → 6.7, 4.8 → 5.1 | 4.2 → 4.0, 4.1 → 4.2 |
| 45+60, fixed | 182 → 183, 205 → 206, 190 → 191 | 1.34 → 1.34, 1.05 → 1.06, 1.63 → 1.63 | 30: 3.0 → 3.0 | 6.0 → 6.0, 2.7 → 2.6, 4.6 → 4.3 | 8.5 → 8.4, 9.8 → 9.6 |
| 30+45+60, fixed | 190 → 192, 200 → 200, 191 → 192 | 1.36 → 1.36, 1.17 → 1.19, 1.40 → 1.38 | - | 1.4 → 1.4, 2.2 → 2.1, 3.3 → 3.1 | 6.9 → 6.7, 7.7 → 7.5 |

- **The edge fit hardly matters here.** In converged fits yield stresses move by at most 1.0% and r-values by at most 0.05, less than the 2 to 3% between repeats of one angle.
- **Predictions of unseen data get neither better nor worse as a whole.** Forces: with total fields worse from 30 (by 0.4 and 0.6 points), within 0.12 points otherwise; with fixed fields between 0.14 points better and 0.30 worse. With both sets of parameters on the same F (plane), the change is -0.22 to +0.35 points; the rest is the change of F in the predicted test. Dogbone curves move by up to 0.9 points either way, the bulge test by up to 0.5, mostly down.
- The failures stay: 60 alone ends at negative r-values with total fields, 45+60 converges from no start. A fit with less edge bias does not remove them.
- **Points near free edges**: 1.6 to 1.7% have a missing neighbour (diagonals included), 5% lie within 3 points and 12 to 13% within 8, the half width of the window. Where the window is cut, at loaded edges too, F changes by 476 to 1094e-6 RMS at the last step; elsewhere it is the same.
- There is no truth here, so this does not say which fit is right, only that the choice does not decide these results.
- 45+60 with total fields is the best of eight fits stopped at the limit: its numbers are not a result.

```sh
cargo run --release --example dc04 -- fit raw fixed 30 45 60 30+45 30+60 45+60 30+45+60          # 1 minute, 6 threads
cargo run --release --example dc04 -- fit quadratic fixed 30 45 60 30+45 30+60 45+60 30+45+60    # 1 minute
cargo run --release --example dc04 -- fit quadratic total 30 45 60 30+45 30+60 45+60 30+45+60    # 8 minutes
cargo run --release --example dc04 -- edges                                                      # this table
```

### Fixed against total fields with a known material

Design and rule, committed before the first fit: [`dc04-fixed-fields.md`](dc04-fixed-fields.md); nothing was changed afterwards. Two Hill48 materials with Ludwik hardening (`notched` with r = 1.22, 1.23, 1.35, `dogbone` with 1.89, 1.38, 2.08) on the strain of DN-30-1, DN-45-3 and DN-60-1, eight starts per fit.

**In short**

- **With the exact model nothing fails.** All 116 fits, total and fixed, exact and with noise, reach one true minimum from all eight starts. DN-60 alone and 45+60 are no exception (nor DN-60-2 with exact strain).
- **So the failure of the real DN-60 with total fields does not come from the test, the fields or noise of this size.** Something in the real data does not fit the model: the material is not this Hill48, or the test is disturbed (bending, noise which is the same in all images).
- **A wrong sign of the angle does not reproduce it either.**
- **Fixed fields are accurate, but scatter more on single tests**, by 1.6 times in stress and 1.8 in r.

With exact strain, both kinds of fields return the truth to 0.00% and 0.000 in all 16 cases each. With noise (F: 60 to 61e-6 RMS between steps, as measured; three seeds), mean of the seeds and worst seed in brackets, of the largest error over 0 to 90 degrees:

| Tests | Fields | `notched`: stress, % | r | `dogbone`: stress, % | r | Starts at the true minimum |
|---|---|---|---|---|---|---|
| 30 | total | 0.18 (0.20) | 0.008 (0.009) | 0.24 (0.26) | 0.019 (0.021) | 8 / 8, all seeds |
| | fixed | 0.35 (0.43) | 0.017 (0.026) | 0.30 (0.38) | 0.023 (0.029) | 8 / 8 |
| 45 | total | 0.26 (0.29) | 0.010 (0.011) | 0.21 (0.24) | 0.013 (0.014) | 8 / 8 |
| | fixed | 0.21 (0.26) | 0.008 (0.010) | 0.19 (0.23) | 0.012 (0.015) | 8 / 8 |
| 60 | total | 0.14 (0.18) | 0.007 (0.010) | 0.10 (0.13) | 0.007 (0.011) | 8 / 8 |
| | fixed | 0.44 (0.74) | 0.024 (0.039) | 0.35 (0.59) | 0.028 (0.049) | 8 / 8 |
| 30+45 | total | 0.20 (0.23) | 0.009 (0.010) | 0.19 (0.22) | 0.012 (0.013) | 8 / 8 |
| | fixed | 0.21 (0.24) | 0.010 (0.014) | 0.21 (0.27) | 0.016 (0.024) | 8 / 8 |
| 30+60 | total | 0.11 (0.11) | 0.003 (0.004) | 0.08 (0.09) | 0.002 (0.004) | 8 / 8 |
| | fixed | 0.15 (0.20) | 0.006 (0.010) | 0.14 (0.18) | 0.008 (0.013) | 8 / 8 |
| 45+60 | total | 0.23 (0.28) | 0.010 (0.012) | 0.19 (0.26) | 0.011 (0.015) | 8 / 8 |
| | fixed | 0.17 (0.21) | 0.007 (0.010) | 0.18 (0.23) | 0.013 (0.018) | 8 / 8 |
| 30+45+60 | total | 0.18 (0.20) | 0.008 (0.009) | 0.17 (0.19) | 0.010 (0.011) | 8 / 8 |
| | fixed | 0.23 (0.29) | 0.010 (0.012) | 0.24 (0.32) | 0.015 (0.019) | 8 / 8 |

By the rule (limit 1.5 times the mean error of total fields; both kinds work everywhere):

| | Mean stress error, total → fixed, % | Mean r error | Ratios | Result |
|---|---|---|---|---|
| Single tests | 0.188 → 0.306 | 0.0106 → 0.0187 | 1.63, 1.76 | total stay; fixed as a check |
| Pairs | 0.167 → 0.177 | 0.0077 → 0.0101 | 1.06, 1.31 | fixed may replace total |
| All three | 0.178 → 0.233 | 0.0093 → 0.0122 | 1.31, 1.31 | fixed may replace total |

**Wrong sign.** The material of DN-60 leans the other way than the fit assumes. Exact strain; seed 101 changes stress errors by at most 0.2 points and r errors by at most 0.03. All starts converge to one minimum, none on a bound, with positive r-values at 0, 45 and 90 degrees:

| Tests | Fields | `notched`: stress error, % | r, 0/45/90 | `dogbone`: stress error, % | r, 0/45/90 |
|---|---|---|---|---|---|
| 60 | total | 4.4 | 1.30, 1.29, 1.22 | 17.7 | 1.56, 1.78, 1.40 |
| | fixed | 4.1 | 1.41, 1.25, 1.24 | 11.3 | 2.78, 1.44, 1.56 |
| 45+60 | total | 1.4 | 1.21, 1.26, 1.30 | 11.5 | 1.74, 1.60, 1.58 |
| | fixed | 2.1 | 1.22, 1.28, 1.28 | 6.5 | 1.86, 1.54, 1.77 |
| 30+45+60 | total | 0.3 | 1.22, 1.24, 1.34 | 2.4 | 1.87, 1.46, 1.94 |
| | fixed | 0.5 | 1.21, 1.24, 1.33 | 2.0 | 1.85, 1.43, 1.97 |

The real DN-60 with total fields ends at r = 0.35, 0.00, -2.68 with Y0 on its bound, and 45+60 does not converge. Nothing here looks like that. This does not show that the assumed sign is right: a wrong one would give plausible, wrong parameters without a warning.

**What it means for the real tests**

- Total and fixed fields differ here by a few tenths of a percent, but on the real tests by 5% at 0 degrees for 30+45+60 and by up to 11% for 30 alone (stress at 0.002, `raw`). Noise does not explain that. **The distance between the two kinds of fields is a check of the model**: they agree if the model holds, and weigh its error differently if not.
- So the accuracy shown here does not carry over to the real tests. Fixed fields give DN-60 one plausible minimum, but not a verified one.

**Limits.** The borrowed strain is not in equilibrium with the material, so its sensitivities are not those of a real test of it. No smoothing bias, no noise of the force, no noise common to all images or correlated between DIC points. Three seeds. No material other than Hill48 was tried, so which error of the model or test makes DN-60 fail is open.

```sh
cargo run --release --example dc04 -- truth exact    # 2.4 minutes with 6 threads
cargo run --release --example dc04 -- truth noise    # 6.9 minutes
cargo run --release --example dc04 -- truth sign     # 2.4 minutes
```

## Hill48 in equilibrium: FE tests of the deep-notched specimen

2026-12-24, issue 28. The known-material checks above borrow measured strain, which is not in equilibrium with the material. Here strain, stress and force come from one FE model with a Hill48 UMAT, pulled at 0, 30, 45, 60 and 90 degrees to the rolling direction.

### Design and expectations, committed before the first identification

- **Specimen**: Fig. 2b of the 2020 paper, 45 mm wide, notches of radius 11 mm centred on the edges, so 23 mm between them; `deep-notched` in `specimen.py`. This is not `double-notch`, the specimen behind `full_data`, which has notches of 13.5 mm and 18 mm between them. The measured DN-45-3 confirms it: its grid is 23.0 mm wide at the narrowest row, 17.6 mm high, with a pitch of 0.14 mm; the same are used here. The paper gives the whole length, 135 mm, but not that of the grips: 30 mm at each end is assumed, held along X too. Thickness 1.5 mm.
- **Material**: the published fit of DN-45-3: E = 200000, nu = 0.3, Y0 = 174.3, K = 504.4, n = 0.51, s22 = 176.7, s33 = 190.5, s12 = 106.3. Plane stress does not determine s13 and s23, so they have the isotropic value Y0 / sqrt(3) = 100.6 MPa.
- **Angles**: material angle = 90 - pull, so DN-30 is 60 and DN-60 is 30.
- **Fits**: starts (8), bounds and settings of [`dc04-protocol.md`](dc04-protocol.md), F of the FE model at the grid points, no smoothing.
- **Error**: as in "Fixed against total fields with a known material": largest RMS difference of the flow curves in tension from 0.002 to 0.1, and of r, over every 5 degrees from 0 to 90. Parameters are reported but not judged.

| Check | Expected | Limit |
|---|---|---|
| Force residual of the uniform field at the truth, RMS over the largest force | 0.05% | 0.2% |
| Force through sections of the FE model against the reaction | 0.1% | 0.5% |
| Coarser mesh, 45 degrees: force | 0.1% | 0.3% |
| Exact F, total fields, one angle: stress; r | 0.3%; 0.02 | 1.0%; 0.05 |
| Exact F, total fields, several angles | 0.2%; 0.01 | 0.7%; 0.03 |
| Exact F, uniform field, several angles | 0.5%; 0.04 | 2.0%; 0.1 |
| Starts which end at the truth, total fields | 8 of 8 | reported |
| The same, uniform field, several angles | a false minimum with a large residual from some | reported |
| Uniform field, one angle | not determined | none |
| Displacements through the local fits, total fields | stress 1 to 2% low, r 0.1 | 3%; 0.2 |

Added after the results on exact F and exact displacements, before any image was made: stereo DIC with realistic noise (`--realistic`, `--noise 0.41 0.0385 SEED --vibration 0.02`), pulls at 30, 45 and 60 degrees, seeds 1 to 3, default local fit, total fields. Expected 1% in stress and 0.05 in r for one angle, less for all three; limit 3% and 0.2, as for displacements.

DN-60 alone is expected to be as good as the others. If it fails here, the method is at fault; if not, the failure of the real DN-60 comes from the material or the test.

### Result

**In short**

- **The method recovers Hill48 from a specimen in equilibrium, at every angle.** Exact data, total fields: at most 0.36% in stress and 0.017 in r for one angle, from 8 of 8 starts, with no false minimum. **DN-60 alone is as good as the others** (0.24%, 0.006), also with realistic stereo DIC (0.56 to 0.71%, 0.030 to 0.035).
- **So the failure of the real DN-60 is not explained** by equilibrium, the angle, the geometry, the fit of DIC displacements or noise of this kind. The material (not this Hill48) or that test remain. Which one was not tested.
- **Missed: 30+60 with the uniform field**, 5.6% and 0.22 against limits of 2% and 0.1. All eight starts end at the same wrong place. 45+60 and all larger groups are within.

### The UMAT and the FE model

| Check | Result | Limit |
|---|---|---|
| `umat_hill.f` against `HillPlasticity`, plane stress, 60 steps with a turning direction, 5 angles, 2 materials | 1.7e-8 MPa of up to 415 | 1e-5 |
| Tangent (6 x 6) against central differences, 5 angles, 2 materials, 40 random steps each | 2.3e-9 of the largest entry | 1e-6 |
| Element which stretches and shears while it turns by 60 degrees, 5 angles, against the update of ln U | below 0.001 MPa of 278 | 0.01 |
| Isotropic values against `*PLASTIC` with Ludwik, notched specimen, 20 steps | force 0.02%, stress 0.027 RMS, 0.28 MPa at most | 0.1%, 0.3, 5 |
| Force through 5 sections against the reaction, all angles and steps | 0.035% | 0.5% |
| Coarser mesh, 45 degrees (2044 against 5918 elements): force | 0.006% | 0.3% |
| the same: identified stress; r | 0.336 against 0.342%; 0.008 both | |
| Uniform field at the truth: RMS residual over the largest force | 0.09% (10 N) | 0.2% |
| Stress of the fast kernel from F at the grid points against FE | 0.24 to 0.28 MPa RMS, 99% below 1.1 to 1.3 MPa | |

- **Plane stress around the UMAT**, which is for solids: the strain through the thickness is iterated until that stress is below 1e-9 MPa; the other two shears are zero by symmetry.
- **The residual at the truth is the area of the region.** It is +0.10% at every angle and on both meshes. Cells which lie across the notch edge count as a whole or not at all, and here they add up to 0.14% too much. With the exact width of every row it is -0.04%, and total fields improve from 0.34 to 0.21% (45) and 0.24 to 0.12% (60).
- 5918 CPS8R, 23106 points x 50 steps. At the end: 11224, 11603, 11758, 11695, 11404 N for pulls at 0, 30, 45, 60, 90 degrees; largest strain 5.2 to 5.3% median, 11 to 12% maximum. The real DN-45-3 has 11821 N and about 5.5% median in F22.
- Time: 502 to 523 s of CalculiX for each of five models at once, 3 threads each, on a Ryzen 9 7950X, single run.

### Exact F

Truth: 174.3, 504.4, 0.51, 176.7, 190.5, 106.3; stress at 0.002 in tension at 0/45/90 degrees 195.50, 208.97, 198.34 MPa; r 1.314, 1.106, 1.402.

| Pull | Fields | Y0, K, n, s22, s33, s12 | Stress error, % | r error | Stress at 0.002, 0/45/90, MPa | r, 0/45/90 | Starts at the truth |
|---|---|---|---|---|---|---|---|
| 0 | total | 174.34, 503.88, 0.5108, 177.12, 190.82, 106.19 | 0.21 | 0.010 | 195.40, 208.74, 198.69 | 1.310, 1.114, 1.411 | 8 / 8 |
| 30 | total | 174.10, 503.23, 0.5105, 176.43, 190.42, 106.23 | 0.26 | 0.005 | 195.19, 208.75, 197.94 | 1.320, 1.107, 1.405 | 8 / 8 |
| 45 | total | 173.91, 502.22, 0.5102, 176.27, 190.37, 106.24 | 0.34 | 0.008 | 194.99, 208.80, 197.79 | 1.322, 1.105, 1.410 | 8 / 8 |
| **60** | total | 174.03, 503.06, 0.5104, 176.45, 190.42, 106.22 | **0.24** | **0.006** | 195.12, 208.76, 197.98 | 1.319, 1.107, 1.408 | 8 / 8 |
| 90 | total | 175.18, 508.32, 0.5122, 176.87, 191.27, 106.36 | 0.36 | 0.017 | 196.25, 208.96, 198.25 | 1.331, 1.117, 1.393 | 8 / 8 |
| 30+60 | total | 174.06, 503.13, 0.5105, 176.46, 190.44, 106.23 | 0.23 | 0.005 | 195.15, 208.77, 197.99 | 1.319, 1.107, 1.407 | 8 / 8 |
| 45+60 | total | 173.96, 502.57, 0.5103, 176.37, 190.40, 106.24 | 0.29 | 0.007 | 195.04, 208.79, 197.90 | 1.320, 1.106, 1.409 | 8 / 8 |
| 30+45+60 | total | 174.01, 502.82, 0.5104, 176.41, 190.42, 106.24 | 0.26 | 0.006 | 195.10, 208.78, 197.94 | 1.320, 1.106, 1.408 | 8 / 8 |
| all five | total | 174.17, 502.97, 0.5104, 176.58, 190.53, 106.21 | 0.20 | 0.004 | 195.26, 208.74, 198.10 | 1.318, 1.109, 1.406 | 8 / 8 |
| **30+60** | uniform | 166.66, 471.50, 0.5138, 169.01, 190.01, 108.93 | **5.56** | **0.220** | 186.01, 212.41, 188.77 | 1.510, 1.021, 1.622 | **0 / 8** |
| 45+60 | uniform | 175.15, 509.00, 0.5135, 177.08, 191.49, 105.59 | 0.78 | 0.039 | 196.08, 207.66, 198.37 | 1.330, 1.145, 1.401 | 8 / 8 |
| 30+45+60 | uniform | 173.76, 502.84, 0.5138, 176.15, 191.27, 105.84 | 0.73 | 0.036 | 194.40, 207.95, 197.22 | 1.347, 1.133, 1.438 | 8 / 8 |
| all five | uniform | 173.83, 503.20, 0.5139, 176.23, 191.26, 105.89 | 0.69 | 0.033 | 194.47, 208.02, 197.30 | 1.345, 1.131, 1.435 | 8 / 8 |

- **30+60 with the uniform field has a direction which hardly changes the forces**: its minimum has an SSR of 185 N² where the truth has 10320, mostly from the 0.1% of area. With the exact area the error halves to 2.5% and 0.08, still above the limit in stress. The two pulls lie symmetric about 45 degrees; a third angle removes the weakness.
- The expected false minimum of the uniform field with several angles did not appear in any of these groups.
- One angle with the uniform field does not determine the material, as expected: stress errors of the best fits 2.2 to 25%. At 45 degrees 5 of 8 starts end within 2% and 0.1, but the smallest SSR belongs to another minimum, 11% off.
- 8 starts take 1.0 to 1.1 s for one angle and 2.9 s for 30+45+60, 14 threads, single runs.

### Exact displacements through the local fits

Stress error in % / r error, total fields, 8 of 8 starts at one minimum in all cases:

| Pull | `linear` (default) | `quadratic` |
|---|---|---|
| 0 | 0.75 / 0.038 | **3.01 / 0.113** |
| 30 | 0.45 / 0.024 | 0.36 / 0.007 |
| 45 | 0.16 / 0.015 | 0.30 / 0.006 |
| 60 | 0.46 / 0.027 | 0.36 / 0.007 |
| 90 | 0.34 / 0.015 | **4.02 / 0.139** |
| 30+45+60 | 0.15 / 0.012 | 0.21 / 0.003 |
| all five | 0.13 / 0.010 | 0.18 / 0.002 |

- The default is within the limits everywhere. Its bias, 3% in Y0 at tight notches, is small here: these notches are wide.
- **`quadratic` misses the stress limit of 3% at 0 and 90 degrees alone.** Its residual at the truth is smaller than that of the plane there (6e-4 and 5e-4 against 1.2e-2 and 1.0e-2), so the data are better, but the fit still ends elsewhere: a pull along an axis of the material determines it less. The cause was not studied further.
- Uniform field, `linear`: 30+60 7.8%, 0.30; 45+60 0.80%, 0.030; 30+45+60 0.73%, 0.024; all five 0.72%, 0.024.

### Stereo DIC with realistic noise

17282 points, 50 steps, seeds 1 / 2 / 3, default local fit, total fields; all starts end at the truth within the limits (3%, 0.2):

| Pull | Stress error, % | r error | `quadratic`: stress, % | r |
|---|---|---|---|---|
| 30 | 0.88 / 0.72 / 0.72 | 0.035 / 0.030 / 0.031 | 0.33 / 0.47 / 0.46 | 0.018 / 0.021 / 0.021 |
| 45 | 0.78 / 0.40 / 0.67 | 0.037 / 0.025 / 0.035 | 0.14 / 0.44 / 0.19 | 0.004 / 0.017 / 0.007 |
| **60** | 0.56 / 0.61 / 0.71 | 0.030 / 0.031 / 0.035 | 0.70 / 0.54 / 0.46 | 0.025 / 0.018 / 0.019 |
| 30+60 | 0.26 / 0.16 / 0.21 | 0.021 / 0.017 / 0.020 | | |
| 45+60 | 0.45 / 0.23 / 0.34 | 0.028 / 0.020 / 0.024 | | |
| 30+45+60 | 0.43 / 0.27 / 0.31 | 0.027 / 0.021 / 0.023 | 0.12 / 0.11 / 0.12 | 0.002 / 0.003 / 0.003 |
| 30+45+60, uniform | 0.89 / 0.82 / 1.11 | 0.063 / 0.059 / 0.052 | | |

Three repeats of a real angle differ by 2 to 3%, several times these errors.

### Limits

- One material, one specimen, one speckle pattern. Within a seed the three pulls have the same noise, so groups gain less from averaging than three real tests would.
- The FE material is the model which is fitted: nothing here says how a wrong yield criterion, bending, or edges damaged by cutting would show.
- The length between the grips is assumed. It changes the field in the region a little, not its equilibrium.
- s13 and s23 are assumed too, and act only on the small shear which the solids of CalculiX keep.

### Commands

```sh
JOBS=16 scripts/fe/build_ccx.sh $HOME/.local/share/vfm-fe/envs/fe scripts/fe/umat_hill.f $HOME/.local/share/vfm-fe/umat_hill
export CCX_HILL=$HOME/.local/share/vfm-fe/umat_hill/ccx
CCX=$CCX_HILL scripts/fe/hill_dn.sh data/hill_dn <work> 3                                          # 9 minutes
CCX=$CCX_HILL PULLS=45 SIZES="2.0 0.7" scripts/fe/hill_dn.sh <coarse> <work of coarse> 6           # 2 minutes; then HILL_DN=<coarse>
uv run --project scripts/fe scripts/fe/section_force.py <work>/60
cargo test --release --test hill_umat -- --nocapture
CCX=<packaged ccx> uv run --project scripts/fe --with pytest pytest scripts/fe
cargo run --release --example hill_fe -- check
cargo run --release --example hill_fe -- fit total          # and fit uniform; fit total linear; fit total quadratic
uv run --project scripts/dic scripts/dic/stereo_images.py --realistic --calculix <work>/60 --roi 17.6 --margin 100 --output <images>/60
uv run --project scripts/dic scripts/dic/stereo_correlate.py --images <images>/60 --output data/hill_dn/dic1/60 --noise 0.41 0.0385 1 --vibration 0.02
HILL_DN=data/hill_dn/dic1 cargo run --release --example hill_fe -- fit total linear 30 45 60 30+60 45+60 30+45+60
```

## Hill48 fitted to a Yld2000-2D material, by angle of pull

2026-12-24, issue 44. The real DN-30, DN-45 and DN-60 give different Hill48 parameters, whereas a true Hill48 material gives the same from every angle (section above). **Question: is it because DC04 does not follow Hill48, so that each test sees another part of the yield surface?** Tested on FE data of a material which follows Yld2000-2D.

### Design and expectations, committed before the first identification

**Material**: Yld2000-2D of the 2020 paper, Table 4, first row: alphas 1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010, exponent 6, with the flow curve of its equation 25, 164 + 459 p^0.43. It comes from the dogbone tests at 0, 45 and 90 degrees and the bulge test, at a plastic work of 10 MPa, **not from a notched test**. So this material has the measured r-values (1.91, 1.35, 2.05) and equibiaxial stress. E = 200000, nu = 0.3. Specimen, mesh, pulls and load steps are those of the Hill48 data.

**Solids**: the plane stress function takes s11 - s33, s22 - s33 and s12, and the two shears through the thickness are added as in Hill48: `seq^2 = Yld(s11 - s33, s22 - s33, s12)^2 + 3 (s13^2 + s23^2)`, so both have the yield stress Y0 / sqrt(3). It is convex, of degree one, independent of pressure, and Yld2000-2D itself when s33, s13 and s23 are zero.

**Fits**: starts (8), bounds and settings of [`dc04-protocol.md`](dc04-protocol.md), exact F, no smoothing. Hill48 with total fields is the main result; the fields which stay fixed (`symmetric_fields` of `examples/dc04.rs`) are the second. Groups: each of 0, 30, 45, 60, 90; 30+45+60.

**Inside and outside.** A stress state in material axes, up to its sign and size and the sign of s12, is a point on a hemisphere: theta is 0 for equibiaxial tension, 45 for uniaxial tension, 90 degrees for pure shear, and phi is the angle from the rolling direction to the major principal stress (0 to 90; the azimuth is 2 phi). Cells of 5 x 5 degrees. The plastic work of the true material, summed over points and steps of a test, gives a density per area of the hemisphere. **Inside** are the densest cells which together hold 90% of the plastic work, **outside** those not needed for 99%, and the rest counts as neither.

**Errors of a fit** in a direction of stress: (1) RMS relative difference of the stress magnitude at equal plastic work, at 20 values evenly from that of p = 0.002 to that of p = 0.1 in the truth; (2) angle between the directions of the plastic strain rate (components 11, 22, sqrt(2) x 12). Averaged as RMS over a region by area of the hemisphere. In tension against angle, errors are defined as for Hill48 above.

**Comparison with the real tests**: r at 0, 45 and 90 degrees for 30, 45 and 60 degrees of pull, less the mean over the three pulls: nine numbers, a pattern. With `real` from issue 44 (DN-30-1 1.50, 1.10, 0.91; DN-45-3 1.34, 1.12, 1.28; DN-60-1 0.98, 1.02, 1.66; **provisional** until issue 42 is merged): size c = <model, real> / <real, real>, and cosine of the two patterns. The clearest single numbers are r0(60) - r0(30) = -0.52 and r90(60) - r90(30) = +0.75.

| Statement | For the hypothesis | Against | Else |
|---|---|---|---|
| A. The angles differ as in the real tests | cosine at least 0.8, c from 0.5 to 2, both single differences with the real sign | c below 0.25 (negative included) or cosine below 0.3 | mixed |
| B. Each fit (30, 45, 60) is good inside its own region | stress error inside at most 2% and at most half of that outside, for all three | an error inside not smaller than outside | mixed; the direction of flow is reported beside it |
| C. The three fits part outside | RMS difference between two fits outside both regions at least twice that inside both, for all pairs | not larger outside | mixed |

A decides whether the wrong criterion *can* explain the real disagreement; B and C whether it does so in the way supposed. If total and fixed fields lead to different answers in A, the answer is mixed.

**Expected**

| Check | Expected | Limit |
|---|---|---|
| UMAT against the scalar reference; tangent; isotropic (exponent 2 or 4) against von Mises | as for `umat_hill.f` | 1e-5 MPa; 1e-6; 0.1% force, 0.3 MPa RMS |
| Force residual of the uniform field at the truth, RMS over the largest force | 0.1% | 0.2% |
| **Control**, Yld2000-2D (`Yld2000Rolling`), 30+45+60, total: stress in tension, r, equibiaxial stress | 0.3%, 0.03, 2% | 1%, 0.05, 5% |
| Control, one angle: stress; r | 0.5%; 0.05 | 2%; 0.15 |
| Control, one angle, inside its region: stress | 0.3% | 0.5% |
| Control, one angle, equibiaxial stress | poorly determined | none |
| Hill48, one angle: largest stress error in tension | 3 to 5% | none |
| Hill48, r | too low at 0 and 90 by 0.3 to 0.8 | none |
| Hill48, equibiaxial stress | off by 5 to 10% | none |

- If the control misses its limits for 30+45+60, the Hill48 fits are not interpreted.
- This material is almost symmetric about 45 degrees (r 1.91 and 2.05, stress 195.7 and 198.4 MPa at 0 and 90), so the fit of 60 must be about the mirror image of that of 30: r0(60) is about r90(30). The real numbers have this symmetry too (0.98 and 0.91; 1.66 and 1.50). It leaves only sign and size of the pattern open. Guess: the real sign, half the size or more. An effect of the test which is tied to the direction of the pull would have the same symmetry, so the symmetry itself is no evidence.
- With a true Hill48 material the r-values of 30, 45 and 60 differ by at most 0.005 at any of these angles on exact data, so differences above 0.03 come from the wrong criterion.
- **Stereo DIC** with realistic noise (30, 45, 60 degrees, seeds 1 to 3) only if A is not "against" with exact data. Expected then: the same pattern within 0.1 in r.

### Result

**Update, 2026-12-24, with bending removed from the real tests (issue 42).** By the rule set before the fits, **statement A is now mixed**, no longer "for": total fields still give the real pattern (size 0.83, cosine 0.97; 0.71 to 0.72 and 0.96 with noisy stereo DIC), but fixed fields miss the limit of 0.5 in size (0.48, cosine 0.97), and different answers from the two kinds of fields count as mixed. The direction of the effect is the same everywhere; its size is short of the real one, most of all with fixed fields. The r-values with total fields agree within 0.14. Real fits with fixed fields and bending removed would be the fair partner of the fixed fields here; their r-values are not recorded. The summary below was written with the provisional values.

**In short**

- **Yes, a material like this gives the real disagreement.** Hill48 fitted to FE tests of the dogbone and bulge material gives r-values which depend on the angle of pull as in the real tests: r0(60) - r0(30) is -0.54 against -0.52, r90(60) - r90(30) +0.67 against +0.75. Pattern: size 0.91, cosine 0.98 (total fields, statement A "for"). All nine r-values agree within 0.11, although no notched test was used to make the material. The real numbers are **provisional** until issue 42 is merged.
- **B holds: each fit is good in stress inside its own region**, 0.5 to 1.7% there against 3.2 to 4.1% outside. The direction of flow is less clear: 1.6 to 4.1 degrees inside, 3.7 to 5.9 outside.
- **C is mixed, by the rule set before**: the fits differ more in stress outside both regions than inside both, by factors of 1.9, 2.0 and 2.4, and the first two (1.87, 1.96) miss the limit of 2. In the direction of flow it is the other way round (factors 0.7 to 0.8): fits disagree most in what two tests share, which lies at the edge of each region.
- **With fixed fields the pattern is half as large**: A is "for" against the provisional values (size 0.53, cosine 0.98). Against the real fits with fixed fields, bending not removed, it is mixed (0.37, 0.86).
- **It survives stereo DIC with realistic noise**: size 0.78 to 0.79, cosine 0.97 to 0.98 for three seeds.
- **What this does not show**: that DC04 follows Yld2000-2D. It shows that the wrong criterion is enough to explain the disagreement, without a fault in the tests.

### The UMAT and the FE model

| Check | Result | Limit |
|---|---|---|
| `umat_yld2000.f` against `Yld2000Plasticity`, plane stress, 60 steps which turn and end equibiaxial, 5 angles, 3 materials (DC04; extreme, exponent 8; isotropic) | 1.8e-9 MPa of up to 385 | 1e-5 |
| Tangent (6 x 6) against central differences, 5 angles, 3 materials, 40 random steps | 4.5e-10 of the largest entry | 1e-6 |
| Isotropic, exponents 2 and 4, against `umat_hill.f`, six random components with pressure | 2.5e-11 MPa | 1e-5 |
| Isotropic, exponents 2 and 4, against `*PLASTIC`, notched specimen | force 0.02%; stress 0.026 RMS, 0.28 MPa at most | 0.1%; 0.3; 5 |
| Element which stretches and shears while it turns by 60 degrees, 5 angles | below 0.001 MPa of 283 | 0.01 |
| Force through 5 sections against the reaction, all angles and steps | 0.035% | 0.5% |
| Uniform field at the truth: RMS residual over the largest force | 0.087% (10 N), all angles | 0.2% |
| Stress of the fast kernel from F against FE | 0.21 to 0.22 MPa RMS, 99% below 0.95 to 1.07 | |

- 5918 CPS8R, 23106 points x 50 steps, forces at the end 11442, 11631, 11720, 11723, 11632 N for 0, 30, 45, 60, 90 degrees; 513 to 531 s for each of five models at once, 3 threads each, single run. The mesh is that of the Hill48 data; no coarser one was run.
- **Newton with the equations of the scalar reference**: for a given multiplier the stress is the minimum of a convex function, here of t = (s11 - s33, s22 - s33, s12); the shears through the thickness follow in closed form. Where principal values of X' or X'' coincide, the derivatives have limits, which are used.

### Control: Yld2000-2D on its own data

Total fields, exact F. Truth: stress at 0.002 at 0/45/90 degrees 195.7, 204.1, 198.6, equibiaxial 223.1 MPa; r 1.907, 1.350, 2.048.

| Pull | Stress error, % | r error | Equibiaxial, % | Stress inside, % | Stress at 0.002, 0/45/90 | r, 0/45/90 | Starts at the best, converged, of 8 |
|---|---|---|---|---|---|---|---|
| 0 | 0.35 | 0.149 | 2.97 | 0.20 | 195.3, 204.7, 198.4 | 1.905, 1.367, 2.197 | **0, 0** |
| 30 | 0.19 | 0.020 | 0.45 | 0.14 | 195.5, 203.8, 198.8 | 1.928, 1.339, 2.062 | 8, 8 |
| 45 | 1.01 | 0.033 | 0.30 | 0.23 | 197.6, 203.7, 197.9 | 1.940, 1.348, 2.040 | 8, 8 |
| 60 | 1.98 | 0.062 | 0.31 | 0.19 | 199.3, 204.2, 198.3 | 1.969, 1.358, 2.003 | 8, 8 |
| 90 | 0.95 | 0.130 | 0.28 | 0.13 | 194.0, 203.2, 198.3 | 1.777, 1.346, 2.053 | **3, 3** |
| 30+45+60 | **0.32** | **0.024** | **0.19** | 0.15 | 195.2, 203.9, 198.1 | 1.931, 1.351, 2.051 | 8, 8 |

- **Within all limits**, 60 only just (1.98 of 2%), so the Hill48 fits can be interpreted.
- 0 and 90 creep along a flat valley to the limit of 500 evaluations; no start converges at 0, five do not at 90, and the best at 0 is not a result. No false minimum, nothing on a bound.
- **The equibiaxial stress comes back within 0.5% from 30, 45 or 60 alone**, although no test gets near it. That was expected to be poorly determined. The model carries it there: with exact data the shape of the surface near uniaxial tension is enough.

### Hill48, by angle

Exact F. All 8 starts of every fit end at one minimum; none on a bound, no false minimum.

| Pull | Fields | Y0, K, n, s22, s33, s12 | Stress at 0.002, 0/45/90, MPa | Equibiaxial (truth 223.1) | r, 0/45/90 | Largest error in tension: stress, %; r | Force RMS, % |
|---|---|---|---|---|---|---|---|
| *truth* | | | 195.7, 204.1, 198.6 | 223.1 | 1.91, 1.35, 2.05 | | |
| 0 | total | 163.9, 456.2, 0.425, 131.9, 148.9, 92.5 | 196.3, 187.7, 155.7 | 177.3 (-21%) | 2.00, 0.80, 0.76 | 23.5; 1.29 | 0.03 |
| 30 | total | 169.2, 481.5, 0.437, 153.5, 168.9, 96.8 | 201.0, 199.5, 181.2 | 200.7 (-10%) | 1.53, 1.02, 0.99 | 9.6; 1.05 | 0.19 |
| 45 | total | 163.3, 465.2, 0.439, 165.4, 175.0, 98.3 | 193.8, 204.1, 196.5 | 208.7 (-6%) | 1.23, 1.09, 1.31 | 0.8; 0.74 | 0.30 |
| 60 | total | 152.0, 411.8, 0.435, 170.1, 169.9, 96.8 | 179.6, 200.1, 202.5 | 202.2 (-9%) | 0.99, 1.04, 1.66 | 9.1; 0.91 | 0.15 |
| 90 | total | 139.6, 362.6, 0.429, 166.8, 158.9, 94.0 | 164.8, 192.8, 199.2 | 189.2 (-15%) | 0.87, 0.93, 1.96 | 17.4; 1.04 | 0.04 |
| 30+45+60 | total | 167.0, 475.0, 0.436, 170.1, 176.9, 97.8 | 198.5, 203.9, 202.5 | 211.2 (-5%) | 1.16, 1.14, 1.26 | 2.3; 0.79 | 0.19, 0.15, 0.18 |
| 0 | fixed | 163.7, 454.9, 0.424, 131.2, 148.2, 92.3 | 196.4, 187.4, 155.1 | 176.6 | 2.01, 0.79, 0.75 | 23.8; 1.30 | 0.03 |
| 30 | fixed | 160.9, 476.8, 0.427, 153.8, 167.3, 95.3 | 194.4, 200.5, 185.2 | 202.7 | 1.41, 1.04, 1.15 | 5.9; 0.90 | 0.47 |
| 45 | fixed | 155.9, 459.5, 0.426, 158.3, 169.0, 96.0 | 188.5, 202.8, 191.6 | 205.5 | 1.27, 1.05, 1.36 | 2.4; 0.69 | 0.51 |
| 60 | fixed | 151.3, 433.5, 0.425, 162.7, 167.7, 95.1 | 182.3, 200.6, 197.0 | 203.5 | 1.11, 1.05, 1.55 | 6.2; 0.80 | 0.42 |
| 90 | fixed | 139.6, 362.8, 0.428, 166.6, 158.9, 93.9 | 165.0, 192.9, 199.2 | 189.4 | 0.87, 0.93, 1.96 | 17.2; 1.04 | 0.03 |
| 30+45+60 | fixed | 157.7, 464.5, 0.421, 162.1, 170.0, 94.1 | 191.6, 200.8, 197.4 | 207.8 | 1.19, 1.13, 1.35 | 1.2; 0.72 | 0.99, 0.42, 0.47 |

Inside and outside the stress states of each test (definitions above):

| Fit | Share of the hemisphere inside; theta, phi of 5 to 95% of the work | Stress error inside / outside, %, total | fixed | Direction of flow inside / outside, degrees, total | fixed |
|---|---|---|---|---|---|
| 0 | 4%; 28 to 42, 2 to 22 | 0.52 / 9.97 | 0.54 / 10.15 | 2.3 / 10.6 | 2.4 / 10.7 |
| 30 | 8%; 28 to 42, 12 to 48 | 1.74 / 4.11 | 0.73 / 3.30 | 4.1 / 5.9 | 2.1 / 4.6 |
| 45 | 8%; 28 to 42, 28 to 63 | 0.48 / 3.18 | 0.76 / 3.14 | 1.6 / 3.7 | 2.3 / 3.8 |
| 60 | 8%; 28 to 42, 42 to 78 | 1.49 / 3.70 | 0.70 / 3.07 | 3.5 / 5.2 | 2.1 / 4.3 |
| 90 | 4%; 28 to 42, 68 to 88 | 0.32 / 6.93 | 0.32 / 6.86 | 1.3 / 7.6 | 1.3 / 7.5 |
| 30+45+60 | 11%; 28 to 42, 18 to 72 | 0.24 / 4.28 | 0.68 / 3.48 | 1.5 / 3.9 | 1.7 / 3.7 |

| Two fits | Stress difference inside both / outside both, %, total | fixed | Direction of flow, degrees, total | fixed |
|---|---|---|---|---|
| 30, 45 | 2.00 / 3.73 | 1.07 / 1.77 | 5.3 / 4.1 | 3.2 / 2.3 |
| 45, 60 | 1.90 / 3.72 | 1.10 / 1.85 | 4.8 / 3.7 | 3.0 / 2.1 |
| 30, 60 | 2.15 / 5.12 | 1.22 / 2.92 | 10.7 / 7.7 | 6.1 / 4.4 |

- **What a test sees**: from uniaxial tension towards plane strain, and directions within about 20 degrees of the pull. Nothing near equibiaxial tension or shear.
- **Yield stress and r are right near the pull and wrong far from it.** Pulls at 0 and 90 have the right stress and r along their own axis within 0.6 MPa and 0.1, and are 43 and 31 MPa low across it.
- **Wrong guesses**: errors in tension of 3 to 5% were expected; they are 9 to 10% for 30 and 60 and 17 to 24% for 0 and 90. r at 90 from the pull at 30, and at 0 from 60, is 0.9 to 1.1 low, not 0.3 to 0.8.
- **Fixed fields spread the error more evenly inside the region** for 30 and 60 (0.7 against 1.5 to 1.7%) and differ less between angles, but leave 1.7 to 2.8 times the force error.

### Against the real tests

| r at 0/45/90 | 30 | 45 | 60 | Size, cosine | A |
|---|---|---|---|---|---|
| **FE, total** | 1.53, 1.02, 0.99 | 1.23, 1.09, 1.31 | 0.99, 1.04, 1.66 | | |
| FE, fixed | 1.41, 1.04, 1.15 | 1.27, 1.05, 1.36 | 1.11, 1.05, 1.55 | | |
| **Real, bending removed (order 4), prepared, total: DN-30-1, DN-45-3, DN-60-1** | 1.67, 1.02, 1.00 | 1.33, 1.08, 1.44 | 0.92, 1.02, 1.65 | total 0.83, 0.97; fixed 0.48, 0.97 | for; **mixed** |
| Real, issue 44, total, provisional, replaced by the row above | 1.50, 1.10, 0.91 | 1.34, 1.12, 1.28 | 0.98, 1.02, 1.66 | total 0.91, 0.98; fixed 0.53, 0.98 | for; for |
| Real, prepared, bending not removed (DN-60-1 fixed, as total fields fail) | 1.54, 1.08, 0.91 | 1.35, 1.11, 1.33 | 1.22, 0.98, 1.60 | total 1.05, 0.95; fixed 0.61, 0.95 | for; for |
| Real, raw, all sound tests of an angle, fixed, bending not removed | 1.52, 1.35, 0.71 | 1.45, 1.06, 1.49 | 1.20, 1.02, 1.73 | total 0.60, 0.82; fixed 0.37, 0.86 | for; mixed |

| Stress at 0.002, 0/45/90, MPa | 30 | 45 | 60 | s0(60) - s0(30) | s90(60) - s90(30) |
|---|---|---|---|---|---|
| FE, total | 201.0, 199.5, 181.2 | 193.8, 204.1, 196.5 | 179.6, 200.1, 202.5 | -21 | +21 |
| FE, fixed | 194.4, 200.5, 185.2 | 188.5, 202.8, 191.6 | 182.3, 200.6, 197.0 | -12 | +12 |
| Real, bending removed, total | 202, 200, 179 | 191, 207, 195 | 187, 208, 215 | -15 | +36 |
| Real, prepared, bending not removed | 206, 196, 181 | 194, 205, 194 | 189, 214, 200 | -17 | +19 |

- The pattern of the stress agrees less well: size 0.78, cosine 0.79 for total fields. The real 60 is 14 MPa higher at 45 degrees. With bending removed: size 0.67, cosine 0.86 for total fields, 0.38 and 0.89 for fixed ones.
- The last row of the first table was added after the results, to compare fixed fields with fixed fields. It weakens the answer for them.
- **Seen afterwards, not planned.** (1) The real fit of 30+45+60 has r = 1.16, 1.17, 1.27 (prepared); here it is 1.16, 1.14, 1.26. So Hill48 on notched tests gives r near 1.2 even though the material has 1.9, 1.35 and 2.05: the r-values which "no sound notched fit gives" are no contradiction. (2) The equibiaxial stress is 5 to 7% low from 45 and from 30+45+60; the real notched fits are 6 to 8% low in the bulge test.
- **The force does not reveal the wrong criterion**: it is matched within 0.15 to 0.3% by one Hill48 set, a tenth of the 1.6 to 2.4% left in the real tests. That part comes from something else.
- **Not explained**: the failure of the real DN-60 with total fields (negative r-values) and 45+60 without convergence, when bending is not removed. Here 60 reaches one plausible minimum from all starts.

### Through the local fit, and stereo DIC with realistic noise

Default local fit, total fields; 8 of 8 starts at one minimum in all Hill48 fits. r at 0/45/90:

| Data | 30 | 45 | 60 | Size, cosine |
|---|---|---|---|---|
| Exact displacements | 1.48, 1.02, 1.02 | 1.21, 1.08, 1.29 | 1.01, 1.04, 1.61 | 0.80, 0.98 |
| Stereo DIC, seed 1 | 1.46, 1.02, 1.02 | 1.20, 1.08, 1.27 | 1.00, 1.03, 1.60 | 0.79, 0.98 |
| seed 2 | 1.47, 1.02, 1.02 | 1.21, 1.08, 1.28 | 1.01, 1.03, 1.60 | 0.79, 0.98 |
| seed 3 | 1.46, 1.02, 1.02 | 1.20, 1.08, 1.27 | 1.01, 1.04, 1.59 | 0.78, 0.97 |

- Within 0.08 of the exact F, as expected (0.1). Smoothing takes most of the change, noise at most 0.02. With fixed fields: size 0.52 to 0.53, cosine 0.98.
- **Yld2000-2D from the same DIC data** (control, seeds 1 to 3): 30+45+60 returns stress within 0.4 to 0.5%, r within 0.10 and the equibiaxial stress within 0.1%, 8 of 8 starts. **One angle alone fails**: no start converges, and the ends are up to 56% off in stress, some on bounds. The one-angle result above holds for exact data only.

### Limits

- One material, one specimen. The alphas belong to a plastic work of 10 MPa; Table 4 has others for 25 MPa, and the real anisotropy changes with strain, which neither model has.
- The model is made of dogbone and bulge data of the same steel, so agreement was possible but not built in. An effect tied to the pull direction in the real tests could still add to it: the pattern has that symmetry for any material this symmetric about 45 degrees.
- The shears through the thickness are an assumption; the thin model keeps them small.
- "Inside" depends on the cells (5 degrees) and the shares (90 and 99%), which were fixed before.

### Commands

The real values are in `REAL` of `examples/yld2000_fe.rs`; `compare` uses the stored fits.

```sh
cp -r $HOME/.local/share/vfm-fe/umat_hill $HOME/.local/share/vfm-fe/umat_yld2000
JOBS=16 scripts/fe/build_ccx.sh $HOME/.local/share/vfm-fe/envs/fe scripts/fe/umat_yld2000.f $HOME/.local/share/vfm-fe/umat_yld2000
export CCX_HILL=$HOME/.local/share/vfm-fe/umat_hill/ccx CCX_YLD2000=$HOME/.local/share/vfm-fe/umat_yld2000/ccx
MATERIAL=yld2000 CCX=$CCX_YLD2000 scripts/fe/hill_dn.sh data/yld2000_dn data/yld2000_dn/work 3    # 9 minutes
CCX=<packaged ccx> uv run --project scripts/fe --with pytest pytest scripts/fe
cargo test --release --test yld2000_umat -- --nocapture
uv run --project scripts/fe scripts/fe/section_force.py data/yld2000_dn/work/45
cargo run --release --example yld2000_fe -- check
cargo run --release --example yld2000_fe -- control            # 1.5 minutes
cargo run --release --example yld2000_fe -- fit total          # then compare total, regions total; the same with fixed
cargo run --release --example yld2000_fe -- regions yld2000
uv run --project scripts/dic scripts/dic/stereo_images.py --realistic --calculix data/yld2000_dn/work/30 --roi 17.6 --margin 100 --output data/yld2000_dn/images/30
uv run --project scripts/dic scripts/dic/stereo_correlate.py --images data/yld2000_dn/images/30 --output data/yld2000_dn/dic1/30 --noise 0.41 0.0385 1 --vibration 0.02
YLD2000_DN=data/yld2000_dn/dic1 cargo run --release --example yld2000_fe -- fit total linear 30 45 60 30+45+60    # then compare total linear
```

## The demonstrator on a Ryzen 9 7950X, 2026-12-24

16 cores, 32 threads, 62 GB, Ubuntu 24.04, Rust 1.97. The laptop times are those of "The demonstrator" above. Single runs of the whole chain, machine otherwise idle, in minutes:

| Stage | i5-1135G7, 6 threads | 7950X, 6 threads | 7950X, 16 threads |
|---|---|---|---|
| FE | 3.2 | 1.28 | 1.10 |
| Images | 1.3 | 0.48 | 0.28 |
| DIC | 4.3 | 1.60 | 0.87 |
| Fits | 0.6 | 0.28 | 0.27 |
| **Total, with build check and report** | **9.7** | **3.8** | **2.7** |

Same result: 21 of 24 tolerances met, the same three missed. `--quick` takes 1.0 minutes.

The solver alone, exact F of the demonstrator (12540 points x 28 steps), large deformation, minimum / median in ms of 30 runs (10 for total fields), loading and preparation excluded:

| Fit | 1 thread | 4 threads | 8 threads | 16 threads |
|---|---|---|---|---|
| Linear, uniform, from (120, 500), 6 evaluations | 9.65 / 9.66 | 2.57 / 2.62 | 1.38 / 1.49 | 0.95 / 1.18 |
| Ludwik, uniform, from (300, 1000, 0.6), 8 evaluations | 40.7 / 40.7 | 10.6 / 10.8 | 5.82 / 6.08 | 3.60 / 3.81 |
| Ludwik, total, from (300, 1000, 0.6), 11 + 5 updates | 199 / 201 | 53.9 / 54.4 | not run | 22.6 / 23.6 |

F and areas from the displacements of seed 1, default fit: 10.3 / 10.5 on 1 thread, 3.35 / 3.61 on 4, 2.18 / 2.54 on 8. `full_data` is not on this machine, so there is no direct comparison of the solver with the tables above.

```sh
uv run --project scripts/demonstrator scripts/demonstrator/run.py --output data/demonstrator_bench_t6
uv run --project scripts/demonstrator scripts/demonstrator/run.py --set run.threads=16 --output data/demonstrator_bench_t16
cargo run --release -- data/demonstrator_bench_t6/fe/exact --youngs-modulus 200000 --poisson-ratio 0.3 --hardening ludwik --threads 4 --repeats 30

## Bending removed

2026-12-24, issue 42. F of the measured face becomes F of the middle of the sheet by the second derivatives of one polynomial for W in each image, order 4 by default (`src/bending.rs`, "Bending" in `conventions.md`). Bending strain below is that at the surface, in 1e-6. **Epipolar error: DN-30-2 4.8 and DN-60-2 4.7 pixels, the other four below 0.8**; the calibrations were used as measured.

- **DN-60-1 recovers.** With total fields all eight starts reach one minimum with r = 0.92, 1.02, 1.65, and close to it at every order from 2 to 6 with prepared data. From raw displacements it recovers at order 4, not at order 2. As measured, the best minimum had r = 0.39, 0.06, -3.26, from three starts. The good minimum is not new: one close to it was the second best before.
- **DN-60-2 (4.7 pixels) recovers only with prepared data and order 4 or 5.** With orders 2, 3 and 6, and from raw displacements at order 4, the false minimum is still the lowest. It does not confirm DN-60-1 firmly.
- **45+60 is not rescued**: four sound tests or all six, no start converges at order 4.
- **The correction is real, its order 4 part is less certain.** The opposite sign fits worse in all six tests. But with fixed fields, order 2 fits better than order 4 in four of six.
- Flat FE sheets: total fields change by up to 0.3 points of flow curve error, with one large loss for the uniform field (below).

### W from the raw images

`scripts/dic/dc04_stereo.py`, subset 25, step 16. Every load step of the prepared files has its own image, so none is interpolated.

| Test | Epipolar error, median (range over images), pixels | Points | Load steps | Interpolated | RMS difference from the MatchID displacements, u and v, um |
|---|---|---|---|---|---|
| DN-30-1 | 0.65 (0.58 to 0.71) | 5864 | 34 | 0 | 1.7, 2.7 |
| DN-30-2 | **4.82** (4.75 to 4.87) | 5415 | 24 | 0 | 8.7, 19.8 |
| DN-45-3 | 0.72 (0.68 to 0.76) | 4716 | 39 | 0 | 3.0, 4.4 |
| DN-45-4 | 0.80 (0.72 to 0.90) | 5010 | 47 | 0 | 1.7, 2.7 |
| DN-60-1 | 0.49 (0.45 to 0.55) | 5509 | 34 | 0 | 1.6, 2.6 |
| DN-60-2 | **4.67** (4.64 to 4.75) | 5343 | 24 | 0 | 1.1, 1.3 |

- **The prepared data have Y down the image**, not up. An earlier trial assumed up, which mirrors W and reverses the twist; the correlation of the shear fields (0.99) did not show it, because the specimen is symmetric. The displacements do.
- DN-30-2 differs in rigid motion from its MatchID file, which comes from an earlier DIC run; the cause is unknown. Its mean strain in the middle agrees at the last step (0.0383 and 0.0379).

### Order of the polynomial

`dc04 -- orders`. Noise is that of the images taken before loading.

| Test | Order | Residual of W unloaded / last step, um | Noise of bending strain 11, 22, 12, RMS | Removed at the last step, RMS | Largest within 1 mm of the outline / elsewhere, all steps |
|---|---|---|---|---|---|
| DN-30-1 | 2 | 1.53 / 3.24 | 9, 13, 2 | 81, 105, 36 | 105 / 105 |
| DN-30-1 | 3 | 1.46 / 2.98 | 11, 21, 11 | 83, 120, 45 | 230 / 213 |
| DN-30-1 | 4 | 1.43 / 2.87 | 24, 31, 17 | 110, 152, 58 | 913 / 590 |
| DN-30-1 | 5 | 1.39 / 2.84 | 38, 44, 29 | 110, 158, 58 | 912 / 597 |
| DN-30-1 | 6 | 1.39 / 2.75 | 40, 55, 32 | 240, 220, 170 | 1534 / 702 |
| DN-30-2 | 2 | 1.00 / 1.89 | 2, 1, 2 | 4, 112, 44 | 112 / 112 |
| DN-30-2 | 3 | 0.99 / 1.84 | 3, 3, 2 | 17, 113, 49 | 169 / 154 |
| DN-30-2 | 4 | 0.99 / 1.67 | 7, 4, 4 | 35, 147, 52 | 663 / 444 |
| DN-30-2 | 5 | 0.99 / 1.65 | 14, 11, 8 | 54, 177, 59 | 1179 / 770 |
| DN-30-2 | 6 | 0.99 / 1.60 | 16, 18, 11 | 69, 153, 75 | 614 / 456 |
| DN-45-3 | 2 | 1.51 / 3.16 | 3, 5, 3 | 114, 68, 31 | 114 / 114 |
| DN-45-3 | 3 | 1.47 / 3.11 | 20, 14, 8 | 116, 77, 34 | 182 / 166 |
| DN-45-3 | 4 | 1.47 / 2.91 | 22, 27, 11 | 215, 131, 73 | 902 / 644 |
| DN-45-3 | 5 | 1.45 / 2.89 | 33, 38, 18 | 223, 136, 74 | 1363 / 863 |
| DN-45-3 | 6 | 1.45 / 2.83 | 39, 48, 24 | 317, 142, 167 | 1142 / 723 |
| DN-45-4 | 2 | 1.52 / 2.31 | 13, 13, 7 | 131, 100, 31 | 131 / 131 |
| DN-45-4 | 3 | 1.43 / 2.31 | 19, 37, 14 | 131, 100, 31 | 201 / 185 |
| DN-45-4 | 4 | 1.38 / 2.25 | 30, 41, 20 | 158, 107, 45 | 604 / 444 |
| DN-45-4 | 5 | 1.33 / 2.21 | 90, 53, 43 | 172, 123, 52 | 1416 / 752 |
| DN-45-4 | 6 | 1.30 / 2.16 | 108, 59, 48 | 228, 162, 108 | 2284 / 747 |
| DN-60-1 | 2 | 1.57 / 3.68 | 13, 16, 4 | 137, 63, 52 | 147 / 147 |
| DN-60-1 | 3 | 1.50 / 3.36 | 22, 22, 8 | 147, 73, 61 | 269 / 248 |
| DN-60-1 | 4 | 1.46 / 2.91 | 26, 27, 20 | 201, 157, 100 | 1030 / 741 |
| DN-60-1 | 5 | 1.44 / 2.90 | 38, 35, 30 | 200, 174, 99 | 1387 / 862 |
| DN-60-1 | 6 | 1.43 / 2.82 | 43, 50, 36 | 275, 204, 162 | 1836 / 808 |
| DN-60-2 | 2 | 1.10 / 2.19 | 4, 5, 5 | 80, 105, 68 | 105 / 105 |
| DN-60-2 | 3 | 1.09 / 2.19 | 5, 8, 6 | 80, 106, 68 | 140 / 136 |
| DN-60-2 | 4 | 1.09 / 1.79 | 8, 10, 6 | 119, 152, 89 | 717 / 547 |
| DN-60-2 | 5 | 1.09 / 1.78 | 10, 16, 8 | 120, 155, 90 | 830 / 601 |
| DN-60-2 | 6 | 1.08 / 1.67 | 20, 18, 13 | 175, 163, 130 | 1028 / 520 |

- **Four is reasonable, and stays the default.** Noise at order 4 (4 to 41) is well below what is removed (35 to 215), and the residual at the last step falls most from order 3 to 4 in five of six tests. Orders 5 and 6 add noise and larger edge values for little residual.
- **Its edge values are not verified.** The largest strain goes from 105 to 147 at order 2 to 604 to 1030 at order 4, mostly at the corners of the measured region and in the yield plateau in the three tests looked at in detail (DN-45-3, DN-60-1, DN-60-2). There the second derivative rests on the polynomial, not on data around the point.
- W at the last step leaves 1.7 to 2.9 um, 1.6 to 2 times the unloaded value, so some shape is still missed.

### Fits, total fields

Prepared data, eight starts. "Same" counts starts at the best minimum. Fields and scales follow the parameters, so SSR of total fields compares only roughly.

| Tests | Bending | Y0 | K | n | s22 | s33 | s12 | Stress at 0.002, 0/45/90 | r, 0/45/90 | On bounds | SSR | Converged | Same |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| DN-30-1 | as measured | 176.6 | 551 | 0.470 | 156.6 | 171.7 | 96.7 | 206, 196, 181 | 1.54, 1.08, 0.91 | - | 8.432e-3 | 8 / 8 | 8 / 8 |
| DN-30-1 | removed | 177.7 | 556 | 0.506 | 158.7 | 177.6 | 101.8 | 202, 200, 179 | 1.67, 1.02, 1.00 | - | 7.543e-3 | 8 / 8 | 8 / 8 |
| DN-30-1 | removed, order 2 | 182.0 | 561 | 0.491 | 161.1 | 176.8 | 99.8 | 208, 198, 183 | 1.55, 1.07, 0.91 | - | 7.394e-3 | 8 / 8 | 8 / 8 |
| DN-30-1 | removed, thinning left in W | 181.0 | 566 | 0.509 | 158.1 | 177.6 | 101.5 | 205, 199, 178 | 1.75, 1.03, 0.94 | - | 8.167e-3 | 8 / 8 | 8 / 8 |
| DN-30-1 | wrong sign | 178.7 | 574 | 0.442 | 155.0 | 164.6 | 90.4 | 216, 190, 185 | 1.36, 1.16, 0.76 | - | 2.629e-2 | 7 / 8 | 7 / 8 |
| DN-30-2 (4.8 px) | as measured | 163.2 | 474 | 0.391 | 148.8 | 161.0 | 90.2 | 205, 197, 185 | 1.43, 1.09, 0.95 | - | 1.082e-2 | 8 / 8 | 8 / 8 |
| DN-30-2 (4.8 px) | removed | 167.0 | 479 | 0.442 | 158.4 | 174.3 | 98.7 | 198, 204, 187 | 1.48, 1.06, 1.16 | - | 7.852e-3 | 8 / 8 | 8 / 8 |
| DN-30-2 (4.8 px) | removed, order 2 | 167.2 | 472 | 0.402 | 152.6 | 165.6 | 92.7 | 206, 199, 187 | 1.44, 1.10, 0.97 | - | 8.134e-3 | 8 / 8 | 8 / 8 |
| DN-30-2 (4.8 px) | removed, thinning left in W | 168.2 | 470 | 0.428 | 155.8 | 171.8 | 97.2 | 201, 202, 185 | 1.52, 1.06, 1.07 | - | 8.862e-3 | 8 / 8 | 8 / 8 |
| DN-30-2 (4.8 px) | wrong sign | 149.2 | 386 | 0.321 | 80.0 | 100.1 | 79.1 | 202, 165, 103 | -8.78, 0.30, 0.48 | s22 | 1.294e-2 | 1 / 8 | 1 / 8 |
| DN-45-3 | as measured | 172.6 | 539 | 0.517 | 172.1 | 186.5 | 103.9 | 194, 205, 194 | 1.35, 1.11, 1.33 | - | 5.566e-3 | 8 / 8 | 8 / 8 |
| DN-45-3 | removed | 173.4 | 547 | 0.550 | 176.5 | 190.9 | 107.3 | 191, 207, 195 | 1.33, 1.08, 1.44 | - | 7.217e-3 | 8 / 8 | 8 / 8 |
| DN-45-3 | removed, order 2 | 175.3 | 545 | 0.533 | 175.1 | 189.8 | 106.0 | 195, 207, 195 | 1.35, 1.10, 1.34 | - | 4.746e-3 | 8 / 8 | 8 / 8 |
| DN-45-3 | removed, thinning left in W | 176.6 | 563 | 0.569 | 177.2 | 193.9 | 109.5 | 193, 209, 194 | 1.39, 1.07, 1.41 | - | 6.458e-3 | 8 / 8 | 8 / 8 |
| DN-45-3 | wrong sign | 171.0 | 526 | 0.494 | 166.2 | 182.8 | 101.8 | 195, 204, 190 | 1.45, 1.11, 1.27 | - | 9.647e-3 | 8 / 8 | 8 / 8 |
| DN-45-4 | as measured | 180.0 | 541 | 0.534 | 179.4 | 193.9 | 109.0 | 200, 211, 199 | 1.34, 1.08, 1.32 | - | 9.586e-3 | 8 / 8 | 8 / 8 |
| DN-45-4 | removed | 184.3 | 563 | 0.568 | 184.8 | 199.2 | 112.5 | 201, 214, 201 | 1.32, 1.07, 1.34 | - | 8.542e-3 | 8 / 8 | 8 / 8 |
| DN-45-4 | removed, order 2 | 186.3 | 581 | 0.578 | 185.2 | 200.4 | 112.9 | 202, 214, 201 | 1.35, 1.08, 1.31 | - | 7.828e-3 | 8 / 8 | 8 / 8 |
| DN-45-4 | removed, thinning left in W | 182.4 | 556 | 0.582 | 182.5 | 200.6 | 114.5 | 197, 216, 197 | 1.42, 1.04, 1.42 | - | 7.856e-3 | 8 / 8 | 8 / 8 |
| DN-45-4 | wrong sign | 80.0 | 154 | 0.564 | 138.8 | 130.8 | 118.3 | 85, 191, 150 | 0.92, 0.11, -3.27 | Y0 | 1.301e-2 | 8 / 8 | 3 / 8 |
| DN-60-1 | as measured | 87.6 | 168 | 0.605 | 198.7 | 110.0 | 103.9 | 91, 160, 213 | 0.39, 0.06, -3.26 | - | 4.238e-3 | 7 / 8 | 3 / 8 |
| DN-60-1 | removed | 172.9 | 522 | 0.575 | 196.7 | 191.9 | 109.9 | 187, 208, 215 | 0.92, 1.02, 1.65 | - | 3.436e-3 | 8 / 8 | 8 / 8 |
| DN-60-1 | removed, order 2 | 169.5 | 493 | 0.577 | 196.4 | 191.6 | 111.3 | 183, 209, 214 | 0.93, 0.98, 1.82 | - | 3.554e-3 | 8 / 8 | 8 / 8 |
| DN-60-1 | removed, thinning left in W | 164.3 | 475 | 0.591 | 196.0 | 190.0 | 112.2 | 176, 209, 212 | 0.91, 0.93, 2.12 | - | 3.478e-3 | 8 / 8 | 8 / 8 |
| DN-60-1 | wrong sign | 172.7 | 497 | 0.528 | 184.4 | 192.6 | 109.6 | 191, 212, 205 | 1.16, 1.04, 1.58 | - | 1.443e-2 | 7 / 8 | 7 / 8 |
| DN-60-2 (4.7 px) | as measured | 80.0 | 139 | 0.574 | 206.4 | 97.2 | 100.1 | 84, 149, 224 | 0.31, -0.03, -2.74 | Y0 | 6.375e-3 | 8 / 8 | 3 / 8 |
| DN-60-2 (4.7 px) | removed | 167.2 | 416 | 0.486 | 192.3 | 185.6 | 105.5 | 187, 207, 217 | 0.90, 1.05, 1.67 | - | 2.996e-3 | 8 / 8 | 8 / 8 |
| DN-60-2 (4.7 px) | removed, order 2 | 91.3 | 170 | 0.586 | 199.6 | 114.9 | 104.7 | 96, 165, 215 | 0.41, 0.10, -3.62 | - | 4.643e-3 | 8 / 8 | 2 / 8 |
| DN-60-2 (4.7 px) | removed, thinning left in W | 89.7 | 156 | 0.555 | 194.0 | 114.4 | 104.2 | 95, 166, 210 | 0.43, 0.10, -3.48 | - | 2.689e-3 | 8 / 8 | 2 / 8 |
| DN-60-2 (4.7 px) | wrong sign | 80.0 | 140 | 0.533 | 208.2 | 95.2 | 97.3 | 85, 148, 230 | 0.28, -0.02, -3.01 | Y0 | 2.591e-2 | 2 / 8 | 2 / 8 |
| 45+60, four sound | as measured | 152.9 | 432 | 0.531 | 167.2 | 186.9 | 110.3 | 169, 212, 185 | 1.40, 0.94, 2.31 | - | 6.729e-2 | 0 / 8 | 0 / 8 |
| 45+60, four sound | removed | 142.1 | 349 | 0.525 | 162.4 | 185.9 | 113.9 | 156, 216, 179 | 1.45, 0.83, 3.37 | - | 4.789e-2 | 0 / 8 | 0 / 8 |
| 45+60, four sound | removed, order 2 | 161.6 | 474 | 0.572 | 177.8 | 193.2 | 113.5 | 175, 214, 194 | 1.29, 0.95, 2.14 | - | 2.914e-2 | 0 / 8 | 0 / 8 |
| 45+60, four sound | wrong sign | 141.4 | 379 | 0.414 | 149.5 | 168.7 | 99.5 | 170, 209, 181 | 1.48, 0.94, 2.00 | - | 7.353e-1 | 0 / 8 | 0 / 8 |
| 30+45+60, four sound | as measured | 180.4 | 559 | 0.522 | 183.7 | 192.2 | 105.7 | 202, 208, 206 | 1.18, 1.16, 1.28 | - | 7.102e-2 | 8 / 8 | 8 / 8 |
| 30+45+60, four sound | removed | 185.7 | 589 | 0.553 | 188.9 | 197.0 | 108.3 | 205, 210, 208 | 1.17, 1.15, 1.26 | - | 6.513e-2 | 8 / 8 | 8 / 8 |
| 30+45+60, four sound | removed, order 2 | 185.7 | 583 | 0.550 | 188.7 | 197.3 | 108.5 | 205, 210, 208 | 1.18, 1.15, 1.27 | - | 6.716e-2 | 8 / 8 | 8 / 8 |
| 30+45+60, four sound | wrong sign | 173.6 | 528 | 0.492 | 176.9 | 186.5 | 102.7 | 198, 206, 202 | 1.22, 1.15, 1.32 | - | 1.149e-1 | 8 / 8 | 8 / 8 |
| 45+60, all six (4.8, 4.7 px) | as measured | 103.8 | 309 | 0.247 | 110.6 | 123.1 | 72.9 | 171, 210, 183 | 1.41, 0.93, 1.98 | - | 2.701e-1 | 0 / 8 | 0 / 8 |
| 45+60, all six (4.8, 4.7 px) | removed | 147.2 | 374 | 0.535 | 166.8 | 187.8 | 113.8 | 161, 215, 183 | 1.39, 0.86, 2.96 | - | 5.549e-2 | 0 / 8 | 0 / 8 |
| 45+60, all six (4.8, 4.7 px) | removed, order 2 | 146.4 | 376 | 0.516 | 163.3 | 186.0 | 112.2 | 162, 215, 181 | 1.45, 0.87, 2.80 | - | 1.201e-1 | 8 / 8 | 8 / 8 |
| 30+45+60, all six (4.8, 4.7 px) | as measured | 176.8 | 516 | 0.488 | 180.9 | 188.9 | 103.8 | 202, 208, 207 | 1.17, 1.15, 1.30 | - | 1.164e-1 | 8 / 8 | 8 / 8 |
| 30+45+60, all six (4.8, 4.7 px) | removed | 182.5 | 543 | 0.516 | 186.4 | 193.9 | 106.5 | 204, 209, 209 | 1.16, 1.16, 1.27 | - | 9.720e-2 | 8 / 8 | 8 / 8 |
| 30+45+60, all six (4.8, 4.7 px) | removed, order 2 | 181.9 | 533 | 0.511 | 185.8 | 193.8 | 106.5 | 204, 210, 209 | 1.17, 1.15, 1.28 | - | 1.074e-1 | 8 / 8 | 8 / 8 |

- 45+60 with order 2 and all six tests converges, to r = 1.45, 0.87, 2.80, unlike any single test. Its SSR is twice that of the unconverged fits at order 4.
- **The wrong sign can look right, too**: DN-60-1 then has one minimum with r = 1.16, 1.04, 1.58, but 4 times the SSR. A plausible minimum does not show that a correction is right.
- **The tests still disagree about r**: 30 degrees gives 1.67, 1.02, 1.00 and 60 degrees 0.92, 1.02, 1.65 (dogbones 1.89, 1.38, 2.08). Each has its high value at the end nearest its own direction. Bending does not explain the misfit of Hill48.
- W without the correction for thinning (`+4thin`): changes Y0 by up to 9 MPa, and DN-60-2 falls back to the false minimum.

DN-60 by order and route, lowest minimum:

| | DN-60-1: r, 0/45/90 | Same | DN-60-2 (4.7 pixels): r, 0/45/90 | Same |
|---|---|---|---|---|
| prepared, as measured | 0.39, 0.06, -3.26 | 3 / 8 | 0.31, -0.03, -2.74 | 3 / 8 |
| prepared, order 2 | 0.93, 0.98, 1.82 | 8 / 8 | 0.41, 0.10, -3.62 | 2 / 8 |
| prepared, order 3 | 0.93, 0.98, 1.81 | 8 / 8 | 0.41, 0.11, -3.67 | 2 / 8 |
| prepared, order 4 | 0.92, 1.02, 1.65 | 8 / 8 | 0.90, 1.05, 1.67 | 8 / 8 |
| prepared, order 5 | 0.90, 1.02, 1.68 | 8 / 8 | 0.89, 1.04, 1.68 | 8 / 8 |
| prepared, order 6 | 0.83, 0.97, 1.76 | 8 / 8 | 0.37, 0.13, -4.38 | 2 / 8 |
| raw, as measured | 0.35, -0.00, -2.68 | 3 / 8 | 0.28, 0.00, -2.95 | 3 / 8 |
| raw, order 2 | 0.45, 0.31, -7.11 | 2 / 8 | 0.34, -0.01, -2.70 | 1 / 8 |
| raw, order 4 | 0.90, 1.09, 1.78 | 8 / 8 | 0.41, 0.35, -10.08 | 2 / 8 |

### Fixed fields: a fairer comparison of the fit

Fields of an isotropic material, not updated. All 36 fits have one minimum from eight starts. SSR in 1e-2:

| Test | As measured | Order 2 | Order 3 | Order 4 | Order 4, thinning left in W | Order 4, wrong sign |
|---|---|---|---|---|---|---|
| DN-30-1 | 12.65 | 10.40 | 10.33 | 11.79 | 13.64 | 26.68 |
| DN-30-2 (4.8 px) | 12.86 | 8.29 | 8.30 | 6.17 | 6.00 | 21.15 |
| DN-45-3 | 10.82 | 6.38 | 6.40 | 9.40 | 8.31 | 23.11 |
| DN-45-4 | 9.24 | 9.43 | 9.62 | 12.47 | 11.45 | 22.42 |
| DN-60-1 | 10.23 | 7.24 | 7.28 | 9.69 | 13.26 | 22.09 |
| DN-60-2 (4.7 px) | 9.52 | 5.85 | 5.85 | 5.04 | 4.01 | 15.63 |

- **DN-45-3**: with total fields its SSR rises at order 4 (5.57e-3 to 7.22e-3) and falls at order 2 (4.75e-3). With fixed fields order 4 lowers it by 13%, so part of the rise is the change of fields and scales. The rest is the difference between orders: order 2 lowers it by 41%. What order 4 adds is up to 911 near the corners, against 114, so the likely cause is its edge values; this was not tested separately.
- **DN-45-4 is the one test which order 4 makes worse here**, by 35%; order 2 leaves it equal.
- **Leaving the thinning in W fits better in four of six tests** (all but DN-30-1 and DN-60-1). The correction follows from the kinematics and `tests/bending.rs` needs it, so it stays; the fits do not confirm it.
- The wrong sign more than doubles the SSR in four tests and adds 64% in DN-30-2 and DN-60-2.

### Flat sheets

Largest error of the flow curve in %, bending kept → removed. Any change is a loss or luck, since these sheets do not bend.

| Dataset | Uniform | Total | Incremental | Largest false bending strain |
|---|---|---|---|---|
| `hole_notches_stereo/exact` | 2.79 → 2.68 | 2.59 → 2.52 | 3.07 → 3.05 | 85 |
| `stereo_clean` | 2.74 → 2.66 | 2.82 → 2.81 | 3.17 → 3.19 | 23 |
| `stereo_clean_exact` | 1.56 → 4.58 | 2.32 → 2.06 | 2.43 → 1.86 | 119 |
| `stereo_clean_target` | 2.74 → 2.66 | 2.82 → 2.81 | 3.17 → 3.19 | 23 |
| `stereo_noise1` | 2.74 → 2.82 | 2.76 → 2.81 | 3.19 → 3.33 | 27 |
| `demonstrator/images/exact_level` | 1.49 → 1.56 | 0.73 → 0.75 | 1.16 → 1.20 | 23 |
| `demonstrator/dic/clean` | 1.41 → 1.42 | 0.74 → 0.76 | 1.21 → 1.20 | 47 |
| `demonstrator/dic/noise1` | 1.27 → 1.09 | 0.69 → 0.61 | 0.99 → 0.75 | 62 |
| `demonstrator/dic/noise2` | 1.15 → 1.20 | 0.72 → 0.71 | 1.04 → 1.23 | 64 |
| `demonstrator/dic/noise3` | 1.19 → 1.06 | 0.68 → 0.66 | 1.17 → 0.79 | 71 |
| `demonstrator_realistic/images/exact_level` | 1.49 → 1.56 | 0.73 → 0.75 | 1.16 → 1.20 | 23 |
| `demonstrator_realistic/dic/clean` | 1.46 → 1.58 | 0.70 → 0.75 | 1.24 → 1.10 | 30 |
| `demonstrator_realistic/dic/noise1` | 1.10 → 1.19 | 0.60 → 0.74 | 0.75 → 0.79 | 75 |
| `demonstrator_realistic/dic/noise2` | 1.59 → 1.94 | 0.73 → 1.02 | 1.61 → 1.06 | 85 |
| `demonstrator_realistic/dic/noise3` | 1.05 → 1.01 | 0.57 → 0.55 | 0.82 → 0.83 | 65 |

- **One clear loss**: `stereo_clean_exact`, uniform field, from 1.6 to 4.6% (Y0 = 207.2, H = 1567 to 210.9, 1352). Its axes do not tilt with the sheet.
- With noise, removal multiplies the SSR of the uniform field by up to 14 and moves single parameters more than the curve: `demonstrator/dic/noise3` total, Y0 173.9 to 175.2, n 0.515 to 0.524.
- **The thinning now comes from planes of sigma 1.** The first version used 2.65, as for F. Its errors of J at notches gave a false bending strain of 163 on the demonstrator with exact displacements, now 23. This was changed after seeing these sheets. It is not a gain everywhere: `stereo_clean_exact` was 85 and 3.5% (uniform), now 119 and 4.6%. On the real tests it hardly matters: DN-60-1 went from 173.3, 525, 0.577 to 172.9, 522, 0.575.
- `docs/demonstrator.md` was made with bending kept and has not been made again.

### Time

"F and areas" with linear fits, minimum / median of 30 runs, ms, on a machine shared with another job:

| Dataset | Threads | Kept | Removed |
|---|---|---|---|
| `stereo_noise1`, 50 steps | 1 | 34.6 / 36.8 | 135.0 / 138.1 |
| | 4 | 14.3 / 15.0 | 66.4 / 73.8 |
| `demonstrator/dic/noise1`, 28 steps | 1 | 17.0 / 17.7 | 55.7 / 59.5 |
| | 4 | 7.0 / 7.7 | 33.2 / 34.9 |

It is done once per dataset. It has not been optimised.

### Limits

- J is that of the face, with its bending strain in it, and slopes times gradients of thickness are neglected: up to 3% of the correction in `tests/bending.rs`.
- Six tests, of which two have a poor calibration. The three tests which the paper left out as bent have no raw images here.
- F comes from the author's files, W from another DIC run on the same images.

```sh
scripts/dic/.venv/bin/python scripts/dic/dc04_stereo.py --help     # W, about 21 minutes with 2 threads
cargo run --release --example dc04 -- orders
cargo run --release --example dc04 -- fit prepared+4 total DN-60-1 DN-60-2
cargo run --release --example dc04 -- fit prepared+4 fixed DN-45-3
cargo run --release --example dc04 -- bending prepared             # table of stored fits
cargo run --release -- stereo_noise1 --thickness 1.5 --youngs-modulus 200500 --poisson-ratio 0.3 --bending keep
```

## Rust 1.100.1 in place of 1.91.1, 2026-12-24

Issue 35. Both toolchains built into their own target folders and run in alternation on an otherwise idle machine, the order reversed in every second round: `vfm_rust <dataset> --fields <uniform|total> --threads <1|8>`, default formulation. A time below is the sum over the three starting points of the minimum (of the median) of one run; the minimum is over rounds, the median is that of the rounds. All in ms.

```sh
CARGO_TARGET_DIR=<old> cargo +1.91.1 build --release
CARGO_TARGET_DIR=<new> cargo +1.100.1 build --release
<old or new>/release/vfm_rust full_data --fields total --threads 1 --repeats 20
```

The compiler alone (same source and `Cargo.lock`, 6 rounds of 20 repeats), minimum / median:

| Dataset, fields | Threads | 1.91.1 | 1.100.1 |
|---|---|---|---|
| `exact_linear`, uniform | 1 | 58.2 / 68.8 | 58.9 / 68.4 |
| `exact_linear`, uniform | 8 | 14.3 / 16.3 | 14.3 / 16.4 |
| `exact_linear`, total | 1 | 275.8 / 327.3 | 281.1 / 330.6 |
| `exact_linear`, total | 8 | 88.6 / 98.0 | 91.0 / 97.2 |
| `full_data`, uniform | 1 | 91.0 / 106.5 | 90.1 / 106.2 |
| `full_data`, uniform | 8 | 22.9 / 28.2 | 22.1 / 27.8 |
| `full_data`, total | 1 | 483.5 / 492.6 | 500.5 / 512.1 |
| `full_data`, total | 8 | 155.5 / 198.0 | 159.3 / 199.1 |

After the lint fixes and `cargo update` (5 rounds of 10 repeats), with the spread of the minimum over the rounds and the median over rounds of new / old within a round:

| Dataset, fields | Threads | Before: 1.91.1 | After: 1.100.1 | New / old in a round |
|---|---|---|---|---|
| `exact_linear`, uniform | 1 | 57.7 to 63.5 | 58.4 to 62.4 | +1.2% |
| `exact_linear`, uniform | 8 | 15.6 to 16.4 | 15.1 to 16.4 | -1.5% |
| `exact_linear`, total | 1 | 276.0 to 295.7 | 282.5 to 300.0 | +0.3% |
| `exact_linear`, total | 8 | 92.7 to 96.9 | 93.9 to 97.8 | +0.9% |
| `full_data`, uniform | 1 | 89.5 to 95.8 | 90.6 to 95.1 | +1.2% |
| `full_data`, uniform | 8 | 23.6 to 26.7 | 23.1 to 24.2 | -3.0% |
| `full_data`, total | 1 | 482.4 to 522.7 | 508.0 to 531.4 | +3.4% |
| `full_data`, total | 8 | 162.2 to 189.0 | 161.9 to 196.5 | +2.1% |

- **One case is slower: total fields on `full_data` on 1 thread, by 3.4%** (in all 6 rounds of the first comparison and all 5 of the second). On 8 threads the difference is inside the spread, and so is everything else.
- It is the compiler: the first table has one source and one set of packages. By parts (a temporary copy of `bench_fast`, 1 thread, 3 rounds, minimum), only the update of the sensitivity fields in large deformation differs, 27.6 with 1.91.1 and 28.6 with 1.100.1; stress, evaluation, virtual mesh and the small-strain update are equal. That is less than the whole difference, about 3 ms per update in the identification. Why the new code is slower is not known: `perf` is not permitted on this machine.
- **Results.** The compiler changes nothing: every value in `fits.csv` is the same to the last bit, and the lint fixes (`as_chunks`, `step_by`, `chunks`) change nothing either. nalgebra 0.34.2 changes the last digits with sensitivity fields: at most 2e-11 in Y0, 1e-10 in H and 1.5e-7 in SSR, relative. Uniform fields are the same to the last bit, and the printed values and the regression values of `AGENTS.md` are unchanged.
- **Packages.** `csv` was not used and is removed. Updated: nalgebra 0.34.1 to 0.34.2, matrixmultiply 0.3.10 to 0.3.11, libm 0.2.15 to 0.2.16, and autocfg, bytemuck, cfg-if, num-bigint, num-integer, proc-macro2, quote, semver, syn, typenum, unicode-ident. ndarray stays at 0.15 and nalgebra at 0.34.
- 194 tests pass with each toolchain (7 ignored, of which the two comparisons with the scalar reference on whole datasets were run and pass with 1.100.1). The minimum stays 1.89; `as_chunks` needs 1.88.

## How many load steps are enough

2026-12-24, issue 45, synthetic part. The solver takes the strain path as straight within a load step. How many steps does an identification need, which ones matter, and what tells that a test has too few? The real DC04 tests are not part of this.

### Protocol, committed before the first fit

**Data.** New FE runs with many load steps, one increment each, by `scripts/fe/specimen.py`; coarser tests are made by leaving out load steps, always keeping the last one. The force of a kept step stays as it is.

| Case | Material | All steps | Used for |
|---|---|---|---|
| `demo` | the demonstrator: Ludwik 174, 504, 0.51 | 224 | setting the rule |
| `hill30`, `hill45`, `hill60` | specimen and Hill48 of `hill_dn` | 200 | setting the rule |
| `hole` | `hole-notches`, tight notches, Ludwik 300, 600, 0.2 | 192 | **judging it** |
| `yld2000_dn` 30, 45, 60, fitted with Yld2000-2D | as above | 50 | **judging it** |

With noise: the stereo DIC of the demonstrator (28 steps, seeds 1 to 3) and of `hill_dn` (50 steps, seeds 1 to 3) through the default local fit, and `noise.py` on the exact displacements of `demo` with all 224 steps (seeds 1 to 3), as no images exist for those.

**Which steps are kept.** Step i of N lies at the pull (i / N)^r of the last one, rounded to a step which exists: `ramp`, r = 1.5, as in the FE models so far; `even`, r = 1, as images at a constant rate at constant speed; `early`, r = 3, many steps near yield. A second set with i - 1/2 in place of i shows how much the place of the steps matters at the same N. From measured data every k-th step is kept, counted back from the last, and for k = 2 the other half too, with the last.

**Step error** is the change against the fit with all steps of the same data and fields, so the errors which all share (area of the region, grid, smoothing, noise of the same images) drop out. The error against the truth is reported beside it. Von Mises: largest relative difference of the flow curves from a plastic strain of 0.001 to that which 99% of the points stay below. Hill48 and Yld2000-2D: largest RMS difference of the curves in tension from 0.002 to 0.1, and of r, over every 5 degrees.

**Enough** means a step error of at most **0.5%** in stress and 0.05 in r: the spread allowed between noise seeds in the demonstrator, a fourth of the 2 to 3% between repeats of a real test. A fit which does not converge counts as an error above the limit.

**What the step error is made of.** A test with fewer steps also has fewer residuals, and other scales. The same residuals (steps, virtual fields, scales of the coarse test) are therefore fitted once more with the stress integrated through *all* steps. Its difference from the coarse fit is the **path error**, its difference from the fit with all steps the **choice of residuals**. The stress update alone is compared at the true parameters at the steps which are kept.

**Which steps matter.** The history is cut where half of the points have passed a plastic strain of 0.2%. One part is replaced by 1, 2, 4 or 8 steps while the other keeps all. "Near yield" is the answer if, with 2 and 4 steps, the error from the early part is at least twice that from the late one in both cases (`demo`, `hill45`) with total fields; "over the strain" if it is the reverse; else mixed. Then 12 steps are divided between the parts, 2 + 10 to 10 + 2.

**Candidates for the rule.** Strain sizes are von Mises equivalents of ln U increments, percentiles are over points, and for several tests the worst counts.

| | Measure | Needs |
|---|---|---|
| N | number of steps (too few below a threshold) | nothing |
| A | largest strain increment: 95th percentile of each step, largest step | strain |
| B | the same for the plastic part, over the yield strain Y0 / E | a fit |
| C | 95th percentile of the strain increment in which a point first yields, over Y0 / E | a fit |
| D | turning: distance of a state from the straight line between its neighbours in time, 95th percentile, largest step, over Y0 / E | strain, Y0 |
| E | stress at the fitted parameters with every second step against all, at the shared steps: RMS over points and steps, % of the RMS equivalent stress | a fit |
| F | the same for the force of the uniform field: largest difference, % of the largest force | a fit |
| G | change of the result if every second step is left out, the larger of both halves | two more fits |

**How the rule is set and judged.** Uniform and total fields, exact F. On `demo` and Hill48 (45 alone with total fields; 30+45+60 with both) the threshold of a measure is 0.8 times its smallest value among the tests with a step error above 0.5%. The best measure is the one which then flags the fewest tests with an error below 0.25%; among equals, the one which needs least. It passes if, on `hole` and `yld2000_dn`, **no test with an error above 0.5% is missed and at most 20% of those below 0.25% are flagged**. All candidates are shown on both sets, but the choice is made on the first. Incremental fields are judged with the same threshold and reported separately. With noise, the full DIC data (28 and 50 steps) must not be flagged.

**Expected**

- Path error falls with N faster than 1 / N, and 28 (`demo`) or 36 even steps (Hill48, as many as the real DC04 tests have) are enough: below 0.1 and 0.2%.
- Total fields react less than the uniform one, incremental ones most.
- The steps near first yield matter most.
- With noise, fewer steps change the result by less than 0.5% down to about 14 steps, and incremental fields may even gain.
- E or G makes the best rule; A alone does not carry over between materials; D is lost in noise.

**Added after the noise runs on `demo`, before those on `hole`.** With independent noise in every image (68e-6 RMS in F between steps), `demo` with 224 steps is worse than with 28: more steps is not always better. There the best number has a median strain increment (median strain at the end over the number of steps) of about ten times that noise. Prediction for `hole` with the same noise, median strain 0.57%: best between 6 and 16 steps with total fields, and all 192 steps worse than 12 by more than 0.5%.

