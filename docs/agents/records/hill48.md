# Hill48 in the fast path

2026-12-23. `src/fast/hill.rs` (theory in its header), with linear, Swift and Ludwik hardening. Everything here comes from `cargo run --release --example hill48 -- bench | study 30 20 | real 16` and `tests/hill_fast.rs`.

## Accuracy

- **Largest stress difference from `HillPlasticity`: 4.3e-5 MPa** (linear 4.0, Swift 4.2, Ludwik 4.3e-5), plastic strain 1.6e-9, whole `full_data` strain, three anisotropic sets, angles 0, 30, 45 and 90, small and large deformation.
- With isotropic parameters it matches the von Mises kernel within 6.5e-7 MPa.
- The Jacobian matches central differences within 7.1e-6 of its largest value, for every parameter, hardening law and angle.
- Results are bitwise equal on 1, 2 and 4 threads. SSE2, AVX2 and AVX-512 all meet the limits above.
- Sensitivity-based fields for all five parameters (30 degrees, large deformation, total and incremental) match an independent Python version (`tests/hill_sbvf_reference.py`): nodal displacements within 1.1e-5 of the largest, scale 4.6e-9, internal work 2.7e-8.

## Timings

`hill48 -- bench`, `full_data`, minimum / median in ms, load average about 2. Rolling direction at 30 degrees for the single steps.

| Model | Threads | Stress | Work and Jacobian, small | Same, large deformation | Update of all fields, large | Identify, uniform | Identify, total | Identify, incremental |
|---|---|---|---|---|---|---|---|---|
| von Mises, linear | 1 | 3.18 / 3.29 | 6.21 / 6.34 | 6.74 / 6.85 | 27.3 / 27.4 | 25.6 / 25.8 | 139 / 140 | 154 / 154 |
| von Mises, linear | 4 | 1.37 / 1.91 | 1.74 / 1.86 | 1.94 / 2.16 | 9.29 / 9.48 | 7.74 / 8.29 | 48.6 / 49.8 | 52.4 / 52.7 |
| Hill48, linear | 1 | 6.35 / 6.41 | 12.5 / 12.7 | 13.8 / 13.9 | 77 / 77.2 | 190 / 191 | 1203 / 1207 | 1532 / 1536 |
| Hill48, linear | 4 | 1.95 / 2.28 | 3.78 / 3.98 | 4.24 / 4.7 | 26.7 / 27.1 | 58.8 / 59.3 | 408 / 410 | 524 / 545 |
| Hill48, Swift | 1 | 15.6 / 15.6 | 22.3 / 22.4 | 23.6 / 23.8 | 156 / 156 | 409 / 412 | 3179 / 3183 | 2651 / 2659 |
| Hill48, Swift | 4 | 4.85 / 5.01 | 6.94 / 7.26 | 8.97 / 9.27 | 61.2 / 62.5 | 130 / 130 | 1063 / 1073 | 1079 / 1081 |
| Hill48, Ludwik | 1 | 17.3 / 17.5 | 24.4 / 24.6 | 25.6 / 25.8 | 168 / 169 | 452 / 452 | 3246 / 3250 | 3255 / 3258 |
| Hill48, Ludwik | 4 | 6.81 / 6.91 | 8.98 / 9.5 | 9.44 / 9.88 | 65.7 / 66.4 | 171 / 172 | 1294 / 1304 | 1303 / 1306 |

- Identification is with small strain and synthetic forces of the model itself, from 7 to 33% off the truth for Hill48 and from (120, 500) for von Mises. **Von Mises uses one test, Hill48 three** (0, 45 and 90 degrees), because one test and a uniform field do not determine it.
- Stress on 1 thread costs 2.0 times von Mises with linear hardening, 4.9 times with Swift and 5.4 times with Ludwik. The power law needs a logarithm and an exponential; a Taylor series replaces repeated ones, which took Swift from 26.7 to 15.6 ms.
- 8 threads gain up to 22% over 4 for a fit and are sometimes slower, where the processor throttles.

Whole identifications with von Mises and linear hardening from (120, 500), 6 runs of 6, minimum / median of medians in ms:

| Dataset, fields | Threads | Time |
| --- | --- | --- |
| `full_data` small, uniform | 1 | 32.0 / 32.7 |
|  | 8 | 7.85 / 8.24 |
| `full_data` large, uniform | 1 | 35.0 / 35.5 |
|  | 8 | 8.60 / 9.07 |
| `full_data` large, total | 1 | 166 / 170 |
|  | 8 | 51.1 / 52.6 |
| `full_data` large, incremental | 1 | 348 / 351 |
|  | 8 | 106 / 109 |
| `exact_linear`, uniform | 1 | 24.7 / 25.1 |
|  | 8 | 5.70 / 6.34 |

## What identifies the parameters: synthetic tests

Truth Y0 = 180, H = 1500, s22 = 160, s33 = 210, s12 = 95, small strain, strain of `full_data`, stress from the scalar reference.

**The external work of every field is set to the internal work of the true stress.** The strain comes from a von Mises specimen, so its Hill48 stress is not in equilibrium, and a force which balances the uniform field would charge only the sensitivity-based fields with that error. This also removes any error of force, area and missing edge data, so it is a best case. (A specimen in equilibrium, by FE: [`anisotropy_fe`](../../../studies/anisotropy_fe/log.md).)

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

- **Sensitivity-based fields cure the second minima in a single test.** The one failure, incremental at 90 degrees, ends on three bounds, so it is recognisable.
- **At 45 degrees the uniform field has a mirror solution.** (160.1, 1188, 179.8, 210.1, 95.0) is the truth with s11 and s22 exchanged. Its residual is 0.3 N RMS, invisible in a real test. A specimen with left-right symmetry looks the same with rolling and transverse direction exchanged, and only the sign of the shear, which the uniform field ignores, tells them apart. There are two more minima at 0.9 and 1.4 N RMS.
- **Several tests alone do not cure it all.** Three tests with the uniform field have one false minimum, (201.3, 2148, 177.1, 107.0, 200.2), at 86 N RMS: 6 of 30 starts end there. It is easy to reject by its residual.
- **Against force noise** both cures work: scatter falls from 8 to 17% to at most 1.4% with sensitivity-based fields and 0.5% with three tests.
- **Strain noise is not cured.** At 200 microstrain, unsmoothed and independent in every step, every combination is biased, by 8% at best, and scatter is far smaller than the bias. At 20 microstrain the bias is at most 1% with sensitivity-based fields. The cause was studied [with von Mises](noise-bias.md), not repeated for Hill48.
- **One test with the uniform field determines about three combinations of the five parameters** (linear hardening, strain of `full_data`, every 4th row and column): three singular values of the Jacobian are above 1000 N at every angle, where 10 N of force noise, 0.1% of the largest force, changes a combination by 1%. The largest is more than 500 times the smallest. With three tests together all five are above 1000 N.
- **Even three free parameters have a second minimum in one test.** With s22 = 160 and s33 = 210 held, the start (120, 500, 70) for Y0, H and s12 ends at Y0 = 148 in place of 180, with 4.6 N RMS. Both points were checked by `tests/published/hill.rs`, last in commit `aa64480`.
- The uniform-field failures at 0 and 90 degrees mostly stop at the limit of 500 evaluations in a flat valley, not at a minimum.

## Real test at 45 degrees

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

- **Only the Ludwik fit with total fields is well posed**: same result from all 16 starts, nothing on a bound. It moves by at most 3.3% with mesh 6 x 6 to 14 x 14 or dX 0.05 to 0.3.
- **It agrees with the published fit** of this specimen, DN-45-3 of the 2020 paper: 174.3, 504.4, 0.51, 176.7, 190.5, 106.3 with total fields (Table 5). The fit was made before the paper was at hand and differs by -1.2, +5.1, +0.2, -2.9, -2.5 and -2.5%. Both use the same data, so this checks the method and not the material; the dogbone tests give 164.0, 459, 0.43, 166.3, 201.2, 94.1.
- **Incremental fields fail**, on bounds with every setting tried. The paper found them worse too: once the whole region yields, they use little of the data. The Swift fit with total fields has two optima.
- The force residual of the Ludwik fit is no better than that of the best isotropic model.
- Internal over external work is 1.04, 0.98 and 1.09 to 1.12 in the first three steps for every fit, so forces or strains there are off by several percent whatever the model.
- The other real tests are in the study [`dc04`](../../../studies/dc04/log.md).
