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
