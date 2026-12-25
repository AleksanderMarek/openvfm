## Linear or quadratic strain fit near edges: the default stays linear

2026-12-24, issue 57, on the laptop. Should F from Ux, Uy come from `--method quadratic` by default? **Decision of the user, 2026-12-25: no, `--method linear` stays.** Quadratic near edges gains at tight notches but loses on the first specimen with noise, and with incremental fields on images. The fit for an experiment is chosen on [simulated data of it](../../data-preparation.md#choosing-the-strain-fit). Sigma 2.65, all rows, all modes and order 3 of the polynomial for W in every case.

### Comparison

**Uniform and total fields gain at tight notches. Incremental fields lose with most images, and the first specimen loses with noise.** Large deformation, von Mises, three starts, which agree within 0.1% in Y0. Truth: Y0 = 210, H = 1600, for `fe_ludwik` 174, 504, 0.51. All 168 fits converged from all three starts.

Largest error of the flow curve in %, from a plastic strain of 0.001 to its 99% quantile at the end (0.047 on the first specimen, 0.065 on the second), linear → quadratic. **Bold: worse.** Several seeds: the worst for each fit.

| Data | Uniform | Total | Incremental |
|---|---|---|---|
| **First specimen** | | | |
| `full_data_displacement` | 0.37 → 0.36 | 0.41 → 0.27 | **0.25 → 0.73** |
| `image_clean` | 0.42 → 0.24 | 0.42 → 0.21 | **0.47 → 2.63** |
| `image_noise1pc` | **0.25 → 0.30** | 0.41 → 0.21 | **0.92 → 3.43** |
| `image_independent1` to `3` | **0.68 → 1.47** | **0.15 → 0.85** | **1.68 → 4.96** |
| the same, less unloaded | **0.65 → 1.34** | **0.19 → 0.75** | **1.94 → 5.47** |
| `riley_clean` | 0.49 → 0.31 | 0.35 → 0.15 | **0.31 → 0.38** |
| `riley_noise1` to `3` | **0.30 → 0.34** | **0.21 → 0.24** | **0.64 → 0.89** |
| the same, less unloaded | **0.29 → 0.37** | 0.22 → 0.17 | **0.47 → 0.71** |
| **Second specimen, tight notches** | | | |
| `fe_hole_notches`, exact displacements | 2.98 → 1.82 | 2.84 → 1.80 | 3.19 → 2.23 |
| `fe_ludwik`, exact displacements | 2.48 → 1.55 | 2.32 → 1.48 | 3.25 → 2.12 |
| `stereo_clean` | 2.73 → 1.68 | 2.83 → 2.00 | 3.22 → 2.18 |
| `stereo_noise1` | 2.68 → 1.44 | 2.77 → 1.85 | 3.25 → 2.26 |
| the same, less unloaded | 2.68 → 1.28 | 2.76 → 1.82 | 3.38 → 2.24 |
| `hole_notches_clean` | 2.67 → 1.47 | 2.75 → 1.52 | **3.14 → 3.57** |
| `hole_notches_noise1` | 2.19 → 1.47 | 2.42 → 0.91 | **3.02 → 3.30** |
| the same, less unloaded | 2.32 → 1.46 | 2.47 → 0.99 | **3.00 → 3.31** |
| `edge_test_clean`, realistic images | 2.73 → 1.37 | 2.74 → 1.61 | 3.24 → 2.91 |
| `edge_test_noise1` to `3` | 2.49 → 1.83 | 1.78 → 1.78 | **3.48 → 3.87** |

Parameters of the named datasets, Y0 / H (Ludwik: Y0 / K / n):

| Dataset | Fit | Uniform | Total | Incremental |
|---|---|---|---|---|
| `full_data_displacement` | linear | 209.45 / 1589.2 | 209.12 / 1617.9 | 209.48 / 1597.9 |
| | quadratic | 210.12 / 1575.2 | 209.42 / 1616.0 | 210.32 / 1548.7 |
| `image_clean` | linear | 209.55 / 1584.0 | 209.10 / 1620.1 | 209.01 / 1599.5 |
| | quadratic | 210.15 / 1582.2 | 209.55 / 1611.3 | 209.44 / 1451.5 |
| `image_noise1pc` | linear | 209.88 / 1587.3 | 209.10 / 1630.0 | 209.90 / 1545.9 |
| | quadratic | 210.64 / 1588.2 | 209.67 / 1619.6 | 210.11 / 1388.0 |
| `fe_hole_notches` | linear | 203.63 / 1668.4 | 203.90 / 1688.8 | 203.11 / 1746.7 |
| | quadratic | 206.11 / 1638.5 | 206.14 / 1647.2 | 205.18 / 1704.2 |
| `fe_ludwik` | linear | 168.4 / 476 / 0.494 | 169.5 / 501 / 0.508 | 167.4 / 438 / 0.468 |
| | quadratic | 170.8 / 486 / 0.501 | 171.1 / 499 / 0.508 | 169.3 / 457 / 0.479 |

- **The linear values are those of the [defaults](smoothing-and-local-fits.md#new-defaults)**.
- **The loss on the first specimen was not known when a change of the default was first decided**: `image_independent*` and `riley_*` had not been fitted with quadratics before. With the first, H of incremental fields falls to 1222 to 1337 (linear 1452 to 1536).
- **Why is not established.** The noise of F rises by 20 to 55% there (below), all of it near edges, and the sum of squared residuals of the uniform field by 1.7 to 5 times on the named sets of this specimen. But `image_clean` and `full_data_displacement` have no added noise, and lose with incremental fields too, so errors of DIC at the outline are a likely part.
- **Rows at the loaded ends hold a part of it**: on `image_independent1`, all rows against `--ends 8`, total fields give H = 1508 and 1597, uniform 1472 and 1566, incremental 1217 and 1342, without the trim of the command below. With it, 1546 and 1596, 1491 and 1573, 1255 and 1341. One set, looked at afterwards.
- Hill48 was not fitted again. From [the record on edges](edges-by-kind.md): one pull at 0 or 90 degrees gives 4.9 to 5.0% in stress against 4.4% with linear, exact displacements.

### The suggested width

The program prints it for the linear fit only. The rule (noise of F at 6.5% of the yield strain) was tried with the quadratic one: the noise is the mean over all points, so the larger noise near edges raises it: `image_independent1` 74e-6 → 91e-6 and 2.8 → 3.0, `edge_test_noise1` 63e-6 → 78e-6 and 2.6 → 2.8, `image_clean` 17e-6 → 26e-6 and 2.0 for both. The 6.5% were set with the linear fit. The rule sees neither the error from smoothing nor noise common to all steps.

### Time

F and areas, 4 threads, 30 runs, minimum / median in ms, other jobs on the machine (load 7): `image_clean` 11.3 / 11.7 (linear), 71 / 72 (quadratic); `fe_hole_notches` 10.6 / 10.9 and 211 / 218. So with the quadratic fit this step takes longer than most identifications.

### Commands

```sh
cargo run --release -- image_clean --fields incremental --method quadratic # 209.44, 1451.5
cargo run --release -- image_clean --fields incremental --method linear    # 209.01, 1599.5
cargo run --release -- data/image_independent1 --thickness 1.5 --youngs-modulus 200500 --poisson-ratio 0.3 --trim 1:108,1:206 --fields total --method quadratic    # and 2, 3; --unloaded data/image_independent_unloaded; without the trim for the other sets
```
