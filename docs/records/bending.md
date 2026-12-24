## Bending removed

2026-12-24, issue 42. F of the measured face becomes F of the middle of the sheet by the second derivatives of one polynomial for W in each image (`src/strain/bending.rs`, "Bending" in `conventions.md`). The default order was 4 when the measurements below were made; it is 3 since [the decision of 2026-12-24](#order-3-by-default-2026-12-24). Bending strain below is that at the surface, in 1e-6. **Epipolar error: DN-30-2 4.8 and DN-60-2 4.7 pixels, the other four below 0.8**; the calibrations were used as measured.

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

- **Four is reasonable, and stayed the default** until [order 3 took its place](#order-3-by-default-2026-12-24). Noise at order 4 (4 to 41) is well below what is removed (35 to 215), and the residual at the last step falls most from order 3 to 4 in five of six tests. Orders 5 and 6 add noise and larger edge values for little residual.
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

### Order 3 by default, 2026-12-24

The user's decision (issue 56): 2, 3 and 4 are all reasonable, and where 4 is too high for the test at hand, 2 or 3 it is. The orchestrator chose 3 (`Bending::DEFAULT_ORDER`). The measurements and conclusions above stay as they were; `studies/dc04` names its order (`+4`) and does not change.

Reasons:

- **Flat sheet of the demonstrator**, uniform field, noise seed 3 (table below): SSR 630 N² with bending kept, 1308, 1291 and 9005 with orders 2, 3 and 4.
- **Real tests with fixed fields** (above): orders 2 and 3 fit the same within 2%, and better than 4 in four of six tests.
- Order 3 follows W slightly better than order 2 in four of the six tests, and equally in the other two. Its largest strain within 1 mm of the outline is 140 to 269e-6, against 604 to 1030e-6 with order 4.

What it may cost:

- **Order 3 removes less.** At the last step it leaves 2.19 to 3.36 um of W, against 1.67 to 2.91 with order 4, and removes much less strain in some tests (DN-45-3: 116, 77, 34 against 215, 131, 73e-6, components 11, 22, 12). If what order 4 adds is real, the default now misses it.
- **DN-60-2** (epipolar error 4.7 pixels) reached the good minimum with total fields only with orders 4 and 5.
- **DN-60-1 from raw displacements** reached it with order 4 and not with order 2. **Order 3 was not tried** there. Done since: it does not reach it either, see [the log of the study](../../studies/dc04/log.md#order-of-the-bending-polynomial-on-the-real-tests).

#### The demonstrator by order

Data of a full run of the demonstrator: truth Y0 = 174, K = 504, n = 0.51, a sheet which does not bend. Each cell is Y0, K, n; SSR (uniform in N², total and incremental in their own scaled units, which compare only roughly); **largest error of the flow curve in %**, for plastic strain from 0.001 to 0.0982. All starts of every fit agree. The last column is the largest (false) bending strain at the surface, 1e-6.

| Data | Order | Uniform | Total | Incremental | Removed |
|---|---|---|---|---|---|
| `dic/clean` | kept | 172.7, 483, 0.502; 141; **1.53** | 173.5, 498, 0.511; 7.55e-5; **0.76** | 172.6, 481, 0.498; 1.19e-4; **1.35** |  |
| `dic/clean` | 2 | 172.7, 482, 0.501; 182; **1.57** | 173.5, 498, 0.511; 7.66e-5; **0.77** | 172.4, 478, 0.496; 1.19e-4; **1.43** | 1 |
| `dic/clean` | 3 | 172.7, 482, 0.502; 182; **1.57** | 173.5, 498, 0.511; 7.68e-5; **0.77** | 172.5, 478, 0.496; 1.20e-4; **1.42** | 13 |
| `dic/clean` | 4 | 172.2, 480, 0.498; 444; **1.56** | 173.3, 497, 0.509; 7.68e-5; **0.79** | 172.5, 481, 0.498; 1.29e-4; **1.34** | 47 |
| `dic/noise1` | kept | 174.1, 490, 0.510; 512; **1.34** | 173.8, 500, 0.512; 7.23e-5; **0.71** | 173.5, 491, 0.507; 1.52e-4; **1.06** |  |
| `dic/noise1` | 2 | 174.2, 491, 0.512; 734; **1.35** | 173.9, 500, 0.513; 7.44e-5; **0.70** | 173.6, 493, 0.509; 1.61e-4; **1.01** | 2 |
| `dic/noise1` | 3 | 174.2, 490, 0.511; 717; **1.36** | 173.9, 500, 0.513; 7.47e-5; **0.70** | 173.6, 493, 0.509; 1.62e-4; **1.02** | 17 |
| `dic/noise1` | 4 | 174.0, 495, 0.513; 2888; **1.13** | 173.9, 503, 0.514; 8.78e-5; **0.61** | 173.9, 501, 0.514; 2.46e-4; **0.76** | 62 |
| `dic/noise2` | kept | 173.9, 494, 0.512; 719; **1.19** | 173.9, 500, 0.513; 7.82e-5; **0.73** | 173.5, 490, 0.507; 1.25e-4; **1.11** |  |
| `dic/noise2` | 2 | 173.9, 494, 0.513; 776; **1.20** | 173.9, 500, 0.513; 7.96e-5; **0.73** | 173.3, 487, 0.504; 1.28e-4; **1.22** | 2 |
| `dic/noise2` | 3 | 173.9, 494, 0.512; 775; **1.22** | 173.9, 500, 0.513; 7.99e-5; **0.73** | 173.4, 488, 0.505; 1.29e-4; **1.19** | 17 |
| `dic/noise2` | 4 | 172.7, 489, 0.505; 2006; **1.28** | 173.5, 499, 0.511; 9.48e-5; **0.73** | 172.4, 481, 0.498; 2.13e-4; **1.36** | 64 |
| `dic/noise3` | kept | 174.0, 495, 0.514; 630; **1.23** | 173.9, 503, 0.515; 8.09e-5; **0.68** | 173.2, 486, 0.504; 1.32e-4; **1.27** |  |
| `dic/noise3` | 2 | 174.6, 501, 0.520; 1308; **1.11** | 174.1, 504, 0.517; 8.22e-5; **0.67** | 173.9, 496, 0.512; 1.27e-4; **0.97** | 2 |
| `dic/noise3` | 3 | 174.6, 501, 0.519; 1291; **1.12** | 174.2, 505, 0.517; 8.25e-5; **0.67** | 174.0, 497, 0.513; 1.29e-4; **0.96** | 16 |
| `dic/noise3` | 4 | 178.3, 540, 0.555; 9005; **1.06** | 175.2, 510, 0.523; 8.98e-5; **0.66** | 176.5, 532, 0.541; 1.44e-4; **0.79** | 71 |
| `images/exact_level` | kept | 172.2, 480, 0.499; 120; **1.63** | 173.5, 499, 0.511; 7.32e-5; **0.75** | 172.6, 483, 0.499; 1.31e-4; **1.29** |  |
| `images/exact_level` | 2 | 172.2, 480, 0.499; 121; **1.64** | 173.5, 499, 0.511; 7.41e-5; **0.75** | 172.6, 483, 0.499; 1.32e-4; **1.29** | 1 |
| `images/exact_level` | 3 | 172.2, 480, 0.499; 121; **1.64** | 173.5, 499, 0.511; 7.41e-5; **0.75** | 172.6, 483, 0.499; 1.32e-4; **1.29** | 2 |
| `images/exact_level` | 4 | 172.2, 479, 0.498; 132; **1.70** | 173.5, 499, 0.511; 7.61e-5; **0.76** | 172.6, 482, 0.499; 1.34e-4; **1.33** | 23 |

- **Orders 2 and 3 are all but the same** here: the flow curve differs by at most 0.03 points.
- **With noise, order 4 stands apart.** It multiplies the SSR of the uniform field by up to 14 against bending kept, and on seed 3 moves it from Y0 = 174.0, K = 495 to 178.3, 540.
- **The flow curve error does not rank the orders.** Order 4 is below order 3 on seeds 1 and 3 (by up to 0.26 points) and above it on seed 2 and on exact displacements. On a flat sheet every change from "kept" is a loss or luck: at most 0.31 points with order 3 and 0.48 with order 4.

```sh
for b in keep remove:2 remove:3 remove:4; do
  for f in uniform total incremental; do
    cargo run --release -- DATA --hardening ludwik --thickness 1.5 \
        --youngs-modulus 200000 --poisson-ratio 0.3 --bending $b --fields $f
  done
done    # DATA: data/demonstrator/dic/{clean,noise1,noise2,noise3} and images/exact_level
```
