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
