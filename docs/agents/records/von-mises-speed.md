# Speed of von Mises with linear hardening

i5-1135G7, 4 cores / 8 threads, AVX-512, `data/full_data` (16896 points x 50 steps). Minimum / median in ms of repeated release runs unless stated; loading and packing excluded. The present times of every material are in [`speed.md`](../../speed.md).

| Date | Version | Stress reconstruction | Identification (Y0, H) | Result |
|---|---|---|---|---|
| 2026-12-22 | Original | 165 ms (single run) | 9.86 s (single run) | Y0 = 208.54, H = 1476.55, SSR 197802: wrong, Jacobian step below f64 resolution |
| 2026-12-22 | Fixed optimiser, same scalar stress code | 159 ms (mean of 16) | 2.59 s min, 2.63 s median (5 runs) | Y0 = 211.44, H = 1244.03, SSR 13480; 16 stress evaluations |
| 2026-12-22 | `src/fast`, 1 thread, AVX-512 | 3.08 ms min, 3.22 ms median | 18.4 ms min, 18.7 ms median | Same parameters; 3 evaluations of forces and Jacobian |
| 2026-12-22 | `src/fast`, 4 threads (stress) / 8 threads (identification) | 1.24 ms min, 1.46 ms median | 4.58 ms min, 4.80 ms median | Same parameters |

From (210, 1600), small strain. `cargo run --release --example bench_fast -- quick`. With E = 205000 the uniform field gives Y0 = 209.974, H = 1598.58, SSR 4.52 N² on `exact_linear` and 210.671, 1280.67, 11722.09 N² on `full_data`. The scalar reference takes 3.22 s on `exact_linear` and 4.28 s on `full_data` with large deformation from (120, 500), single runs.

## Findings from the fast CPU version

- On one thread, a new form of the return mapping gave a factor of 6.5, AVX-512 another 6.5, contiguous memory 1.14, and no dynamic dispatch 1.02. The Newton solve was the bottleneck, not the memory layout.
- Largest stress difference from the scalar reference: 1.8e-5 MPa, mostly from strain increments stored as f32. Arithmetic is f64.
- **All arithmetic in f32 was dropped**: 1.4 to 1.7 times faster with 1.9e-4 MPa error, but the fit failed its convergence test from (120, 500). f32 early and f64 to finish is untested.
- **A closure given to `array::map` or `bool::then` in SIMD code is compiled without AVX-512.** The first update of the sensitivity fields took 140 ms because of it, later 28.8. A first version of the Hill48 code also made von Mises fits with sensitivity-based fields 8% slower in this way (from the full record of Hill48 in `69bb5ac`, added on 2026-12-25).
- **Sustained load throttles the laptop**: the same run then takes 10 to 15 ms instead of 7 to 8. Compare versions in alternation, with pauses.

## Identification with the uniform field

2026-12-22, E = 205000, `cargo run --release -- <dataset> --threads <n> --repeats 30`, `--formulation` small or large.

| Dataset, formulation | Threads | Prepare | From (210, 1600) | From (120, 500) | From (350, 4000) |
| --- | --- | --- | --- | --- | --- |
| `full_data`, large | 1 | 27.5 / 28.2 | 20.8 / 21.3 | 35.5 / 35.9 | 34.9 / 35.2 |
| `full_data`, large | 4 | 11.8 / 15.8 | 5.47 / 6.61 | 10.7 / 11.0 | 10.4 / 10.8 |
| `full_data`, large | 8 | 11.0 / 16.5 | 4.49 / 5.50 | 9.07 / 9.33 | 8.85 / 9.08 |
| `full_data`, small | 1 | 6.03 / 6.16 | 19.3 / 19.8 | 33.1 / 33.4 | 32.5 / 32.7 |
| `full_data`, small | 4 | 3.06 / 3.20 | 5.84 / 5.98 | 9.86 / 9.99 | 9.53 / 9.79 |
| `full_data`, small | 8 | 2.86 / 2.92 | 4.17 / 5.00 | 8.32 / 8.76 | 7.85 / 8.19 |
| `exact_linear`, small | 1 | 5.01 / 5.06 | 9.46 / 9.91 | 25.2 / 25.3 | 24.5 / 24.7 |
| `exact_linear`, small | 4 | 2.32 / 2.48 | 2.69 / 3.02 | 7.48 / 7.74 | 7.25 / 7.68 |
| `exact_linear`, small | 8 | 2.37 / 2.52 | 2.12 / 2.57 | 6.21 / 6.52 | 6.11 / 6.36 |

- Evaluations from the three starts: 2, 5, 5 for `exact_linear` and 3, 5, 5 for `full_data` with small strain. (210, 1600) is the true parameter set, so the other two are the fair benchmark.
- Weights which vary in time cost 2 to 4% per evaluation, the factor J another 4 to 7%.

## Identification with sensitivity-based fields

2026-12-22, E = 205000, mesh 10 x 10, dX = 0.15, small strain, from (120, 500), `--fields <f> --update <u> --repeats 12`. Work is evaluations + updates of the fields.

| Dataset, fields, update | From (120, 500), 1 thread | 4 threads | 8 threads | Work |
| --- | --- | --- | --- | --- |
| `exact_linear`, total, every | 121 / 122 | 41.0 / 43.8 | 38.2 / 38.8 | 9 + 4 |
| `exact_linear`, total, selective | 101 / 102 | 33.4 / 36.2 | 32.5 / 33.5 | 8 + 3 |
| `exact_linear`, incremental, every | 181 / 182 | 63.4 / 70.2 | 59.7 / 62.4 | 13 + 6 |
| `exact_linear`, incremental, selective | 116 / 117 | 39.2 / 41.3 | 35.6 / 37.3 | 9 + 3 |
| `full_data`, total, every | 130 / 131 | 42.2 / 51.1 | 40.2 / 41.2 | 7 + 3 |
| `full_data`, total, selective | 134 / 134 | 45.7 / 46.0 | 41.7 / 42.6 | 8 + 3 |
| `full_data`, incremental, every | 366 / 367 | 125 / 130 | 118 / 119 | 21 + 10 |
| `full_data`, incremental, selective | 246 / 247 | 82.9 / 84.9 | 78.0 / 79.3 | 15 + 6 |

- With large deformation from (120, 500), selective updates: 8 + 3 (total) and 17 + 7 (incremental). An unloaded machine took 166 / 170 and 348 / 351 on 1 thread, 51.1 / 52.6 and 106 / 109 on 8 ([Hill48](hill48.md#timings)).
- **MATLAB in 2020** took 2 min 54 s (total) and 5 min 35 s (incremental) with small strain, 3 min 28 s and 6 min 07 s with large deformation, on another machine and from other starts.
- An update is three stress passes, one small dense product and the packing of weights. The virtual mesh with its factorised projection takes 7 to 8 ms once per dataset.

## Rust 1.100.1 in place of 1.91.1

2026-12-24, issue 35. Both toolchains in alternation on an idle machine, same source and packages, 6 rounds of 20 repeats, `vfm_rust <dataset> --fields <f> --threads <1|8>`. Sum over the three starts.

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

- **One case is slower: total fields on `full_data` on 1 thread, by 3.4%**, in all 11 rounds of two comparisons. The rest is within the spread. Of the parts, only the update of the fields with large deformation differs (27.6 against 28.6 ms). Why is not known: `perf` is not permitted on this machine.
- The compiler changes no result to the last bit. nalgebra 0.34.2 changes at most 1e-10 in H, relative, with sensitivity-based fields.
- The oldest compiler which works is 1.89.
