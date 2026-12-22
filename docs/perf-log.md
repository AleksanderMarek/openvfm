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

- Noise causes bias far more than scatter. Ten times the noise gives 40 to 170 times the bias, for the uniform field too. A likely cause is that noise between load steps acts as real strain increments and accumulates plastic strain (200 microstrain is 41 MPa of elastic stress); this was not tested.
- With dX = 0.15 at 200 microstrain, total sensitivity has less bias and scatter than the uniform field, and incremental sensitivity more, above all in H.
- A smaller dX does activate fewer points for Y0 with incremental sensitivity (814 to 349 per step), though not steadily, but it did **not** make the fits more sensitive to noise: scatter is smallest at the smallest dX. For H the sensitivity is almost proportional to dX, so the active points do not change.
- A possible reason: one elastic load step here adds about 46 MPa, more than the window dX Y0 of 31.5 MPa at dX = 0.15, so most points cross the window within a step or two whatever dX is. With finer load steps dX should matter more. Not tested.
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
