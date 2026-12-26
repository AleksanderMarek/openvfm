# Bias from smoothing, and local fits

2026-12-23, `cargo run --release --example smoothing_study -- EXACT CLEAN NOISY...`, issue 16. Large deformation, E = 200500, dX = 0.15. `Exact` is the FE displacements on the DIC points, `clean` the noise-free images, `noisy` the mean of three sets of images with independent noise (`correlate.py --noise 0.95 0.039`, seeds 1 to 3). Truth is 210, 1600. The default at the time was the Gaussian of sigma 2.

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

## The bias comes from the edges

- **Nearly all of it arises where the window is cut by an edge.** With the Gaussian average only at the 13602 points with complete windows and a linear fit elsewhere, exact displacements give H = 1605; the other way round 1501, as with the Gaussian everywhere. Inside, a linear fit and the derivative of a Gaussian average are the same filter.
- The average of a one-sided window belongs to a point further inside, so the difference of two of them underestimates the gradient, even in a homogeneous field. A linear fit is exact there.
- Against exact F, the RMS error of its components at sigma 2 falls from 516e-6 to 90e-6, and within two points of an edge from 1688e-6 to 273e-6. The default at sigma 2 has 144e-6 of noise, so its error was mostly bias.

## Width and order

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

## Modes in time

`src/strain/modes.rs` keeps the strongest singular vectors in time of F - I, those above sqrt(2) times the median singular value: for linear fits 7 to 11 of 50 with independent noise, 13 to 19 without. Automatic choice refuses fewer than 20 steps.

- Noise from step to step falls from 65e-6 to 24e-6 at sigma 2.7. Noise of the reference image is the same in all steps and remains: 76e-6 of 94e-6. For `image_noise1pc`, whose noise hardly changes between steps, it does nothing.
- **Averaging neighbouring steps was dropped**: with a line over sigma = 1 step, incremental H is 1894 on exact displacements (linear fit, sigma 3), against 1612 without and with modes.
- On the second specimen the automatic number is [too small for incremental fields](calculix-second-specimen.md#does-the-linear-fit-with-its-width-rule-carry-over), so the filter is off by default.

## Images before loading remove the noise of the reference

Subtracting the mean displacement of n images taken before loading (`Displacements::subtract_unloaded`), first noisy set, linear fit with modes:

| Sigma | n | Noise | Uniform | Total | Incremental |
|---|---|---|---|---|---|
| 2 | 0 | 131 | 211.75, 1490 | 210.46, 1567 | 214.12, 1324 |
| 2 | 5 | 79 | 210.91, 1534 | 209.97, 1589 | 210.54, 1522 |
| 2 | 10 | 70 | 210.72, 1542 | 209.95, 1589 | 210.16, 1543 |
| 2 | 50 | 63 | 210.53, 1551 | 209.90, 1592 | 209.90, 1558 |
| 2.7 | 0 | 76 | 210.24, 1548 | 209.32, 1610 | 210.41, 1531 |
| 2.7 | 10 | 41 | 209.91, 1563 | 209.22, 1613 | 209.07, 1608 |

## What remains

At sigma 2.7 with modes, change of Y0 and H from each source, in MPa:

| Source | Uniform | Total | Incremental |
|---|---|---|---|
| smoothing (exact, against no smoothing) | -0.9, +13 | -0.7, +15 | -0.7, +21 |
| DIC without noise (clean - exact) | +0.3, -24 | -0.4, +16 | -0.4, -5 |
| noise (noisy - clean) | +0.5, -23 | +0.3, -11 | +0.9, -43 |

## Tried and dropped

- **Smoothing the smoothed field again** (2 S - S²). Of the Gaussian average, sigma 3: exact 211.10, 1514 and first noisy set 213.15, 1447 (uniform) at 105e-6 of noise; the edge error remains. Of the linear fit, sigma 4: exact 210.59, 1568, noisy 211.40, 1530 at 70e-6, no better than one linear fit of sigma 3 (78e-6: 210.41, 1553). It multiplies the noise by about 1.5 at the same width.
- **Extrapolating the parameters** to zero noise and width, by a fit of a + b n² + c sigma² over five widths: 210.36, 1567 (uniform), 209.27, 1622 (total), 209.41, 1559 (incremental). The model fits within 0.02 and 1.3 MPa, but removes neither the DIC error nor the noise of the reference.

## New defaults

2026-12-23, on both specimens. From raw displacements the default became the local linear fit, sigma 2.65, **all** modes in time. E = 200500, large deformation, Y0 / H. Mean of three noise sets from images (first specimen) and of five draws of the noise model ([second](calculix-second-specimen.md)). Truth 210 / 1600:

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

Without modes in time, the linear fit has a smaller error in H than the Gaussian in every column. Both specimens have now been seen, so a choice made from this table needs a third one as a test.

**With these defaults**, `cargo run --release -- <dataset> --fields <f>`, from (210, 1600); the other two starts agree. Y0 / H in MPa, then SSR (uniform in N², sensitivity-based fields scaled, without unit). No test checks these rows any more (#68).

| Dataset | Uniform | Total | Incremental |
|---|---|---|---|
| `full_data` (stored F) | 211.30 / 1491.6, 10876 | 210.19 / 1536.5, 6.0e-5 | 210.97 / 1471.4, 9.6e-4 |
| `full_data_displacement` | 209.45 / 1589.2, 2240 | 209.12 / 1617.9, 1.2e-5 | 209.48 / 1597.9, 1.5e-4 |
| `image_clean` | 209.55 / 1584.0, 4784 | 209.10 / 1620.1, 2.5e-5 | 209.01 / 1599.5, 5.8e-4 |
| `image_noise1pc` | 209.88 / 1587.3, 18971 | 209.10 / 1630.0, 5.4e-5 | 209.90 / 1545.9, 7.4e-4 |
| `fe_hole_notches` | 203.63 / 1668.4, 3086 | 203.90 / 1688.8, 3.6e-5 | 203.11 / 1746.7, 4.8e-4 |

- `full_data` holds a stored F, smoothed by MATLAB, so only E changed for it.
- `fe_hole_notches` has exact displacements: its -3% in Y0 is the bias of the fit at tight notches.
- The width suggested from the noise is 2.0, the least the rule gives, for all four datasets from displacements.
- To repeat a table made with the older defaults add `--method gaussian`; for `--method linear` without `--modes` add `--modes auto`; for E = 205000 add `--youngs-modulus 205000`. `dic_study` and `bench_fast` keep 205000.
