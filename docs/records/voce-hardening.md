# Voce hardening in the fast path (issue 43)

`Y = Yinf - (Yinf - Y0) exp(-C p)` as `VoceParams`, for von Mises, Hill48 and Yld2000-2D, and as `--hardening voce`. Measured on 2026-12-24 with Rust 1.100.1 on the i5-1135G7. What is allowed, units, starts and bounds are in [`conventions.md`](../conventions.md#parameters).

- **Fastest of the curved laws**, but slower than linear hardening.
- **Only for data with curvature.** On `full_data`, made with linear hardening, Yinf goes to its bound.
- **The optimiser takes bent steps for this law**, in the initial slope `(Yinf - Y0) C` and C. With straight steps it crept along a hyperbola.

## Accuracy

On data made in code, over three instruction sets:

| | von Mises | Hill48 | Yld2000-2D |
|---|---|---|---|
| Stress against the scalar reference, MPa: load, unload, reload, reverse, saturate | 2.5e-5 | 2.7e-5 | 5.7e-5 |
| The same, random steps from 1e-7 to 0.1, C from 1e-3 to 1e5 | 2.6e-4 | 2.6e-4 | 3.2e-4 |
| Exact Jacobian against central differences, of the largest value | 6e-9 | 1e-8 | 6e-5 |

Deliberate faults, since removed: without the factor p in the derivative with respect to C 8 tests fail, with a wrong sign in that of Yinf 7, and without the exponential in the slope at the end of a step 2. One term less in the series of the yield stress makes none fail, as it changes stress by 4e-10 of Yinf - Y0 at most.

    cargo test --release --test voce -- --nocapture

## Recovery

Exact forces of the scalar reference. For von Mises, three materials x small and large deformation x uniform, total and incremental fields x five starts:

| | Recovered | Evaluations, mean and largest |
|---|---|---|
| Straight steps | 83 of 90 | not recorded, limit 100 reached |
| Bent steps | 89 of 90 | 13, 30 |

The one left is a false minimum of the uniform field for C = 60, from a start with almost no hardening (60, 70, 1); C is on its upper bound, so it shows. Hill48 (three tests, uniform and total fields) and Yld2000-2D (three tests, total fields) return the material from all three starts, Hill48 within 1e-5 and Yld2000-2D within 2e-4.

`full_data` with `--hardening voce`, uniform field: before, two of three starts stopped at 100 evaluations without convergence. Now all three end at Y0 = 211.283, Yinf = 10000 (bound), C = 0.1527 in 12 to 14 evaluations, SSR 10973.5 N² against 10876.5 N² with linear hardening.

`fe_ludwik_exact`, made with Ludwik hardening, gives Y0 = 182.48, Yinf = 279.9, C = 53.8 with SSR 937 N² from every start, against 3.4 N² with the right law.

## What the data determine

Standard deviations for 10 N of noise in every force, uniform field, truth (180, 380, 12):

| Largest strain x C | Y0, % | Yinf, % | C, % | Correlation of Yinf and C |
|---|---|---|---|---|
| 0.12 | 0.68 | 895 | 1761 | -1.000 |
| 0.36 | 0.34 | 58 | 121 | -1.000 |
| 1.4 | 0.21 | 2.7 | 7.2 | -0.984 |
| 6 | 0.16 | 0.35 | 1.3 | -0.888 |

## Time

`full_data`, large deformation, 16896 points x 50 steps, minimum / median of 50 runs in ms, loading not included. The laws are not fits, but similar flow curves.

| Threads | Criterion | Law | Stress | Work and Jacobian |
|---|---|---|---|---|
| 1 | von Mises | linear | 3.02 / 3.29 | 6.59 / 6.97 |
| 1 | von Mises | Swift | 13.80 / 14.02 | 18.42 / 18.93 |
| 1 | von Mises | Ludwik | 15.50 / 15.98 | 20.82 / 21.41 |
| 1 | von Mises | **Voce** | 11.50 / 11.81 | 16.39 / 16.88 |
| 1 | Hill48 | linear | 5.55 / 5.95 | 13.28 / 13.53 |
| 1 | Hill48 | Swift | 15.39 / 15.76 | 23.58 / 24.45 |
| 1 | Hill48 | Ludwik | 17.46 / 17.95 | 26.08 / 26.88 |
| 1 | Hill48 | **Voce** | 13.22 / 13.61 | 22.01 / 22.42 |
| 1 | Yld2000-2D | linear | 19.09 / 19.49 | 36.64 / 37.21 |
| 1 | Yld2000-2D | Swift | 25.34 / 26.18 | 44.80 / 45.69 |
| 1 | Yld2000-2D | Ludwik | 27.11 / 27.61 | 46.68 / 47.45 |
| 1 | Yld2000-2D | **Voce** | 22.81 / 23.35 | 42.02 / 42.75 |
| 4 | von Mises | linear | 1.28 / 1.42 | 1.98 / 2.17 |
| 4 | von Mises | Swift | 4.05 / 4.57 | 5.73 / 6.22 |
| 4 | von Mises | Ludwik | 4.75 / 5.09 | 6.39 / 6.88 |
| 4 | von Mises | **Voce** | 3.39 / 3.73 | 5.11 / 5.41 |
| 4 | Hill48 | linear | 1.80 / 1.94 | 3.78 / 4.25 |
| 4 | Hill48 | Swift | 4.58 / 5.01 | 7.37 / 7.96 |
| 4 | Hill48 | Ludwik | 5.51 / 5.83 | 7.98 / 8.64 |
| 4 | Hill48 | **Voce** | 4.16 / 4.37 | 6.86 / 7.24 |
| 4 | Yld2000-2D | linear | 5.50 / 6.39 | 11.10 / 12.14 |
| 4 | Yld2000-2D | Swift | 7.95 / 8.64 | 13.71 / 14.96 |
| 4 | Yld2000-2D | Ludwik | 8.17 / 9.02 | 15.03 / 15.69 |
| 4 | Yld2000-2D | **Voce** | 7.28 / 7.97 | 13.01 / 14.14 |

    VFM_TIMING_DATASET=full_data cargo test --release --test voce study_timings -- --ignored --nocapture

Without the variable it uses a made-up field of about the same size. The other laws are as fast as before this change (`4119735`): in turn on one thread, medians of work and Jacobian differ by less than 5%, in either direction, for von Mises with all laws and Hill48 with Ludwik (`--test ludwik study_timings`), and by about 1% for Yld2000-2D with linear hardening (`--example yld2000 -- bench 1`).
