# Displacements from the images

2026-12-22, `scripts/dic`: pyvale 2026.11.2 with the settings of the MatchID job (subset 21, step 8, quadratic, bicubic spline, Gaussian prefilter of 5 pixels, for which pyvale's sigma of 1 was assumed). ZNSSD stands in for MatchID's ANSSD; both ignore brightness and contrast.

- The 50 load steps are images 2 to 51, correlated with image 0. Image 1 is the undeformed model. One pixel is 0.020225 mm; `Y` and `Uy` point **down** the image.
- `scripts/dic/fe_displacements.py` gives the displacements of the FE model behind the images, on the same points.

Differences on the clean images in pixels, all 50 steps. Edge points miss at least one of eight neighbours.

| Pair | Component | Interior bias | RMS | Max | Edge RMS | Max |
|---|---|---|---|---|---|---|
| pyvale - MatchID | Ux | -0.00001 | 0.0036 | 0.064 | 0.024 | 0.32 |
| | Uy | 0.00000 | 0.0033 | 0.038 | 0.021 | 0.29 |
| pyvale - FE | Ux | -0.00002 | 0.0043 | 0.062 | 0.027 | 0.41 |
| | Uy | -0.00004 | 0.0054 | 0.055 | 0.024 | 0.38 |
| MatchID - FE | Ux | 0.00000 | 0.0054 | 0.072 | 0.015 | 0.32 |
| | Uy | -0.00004 | 0.0064 | 0.064 | 0.016 | 0.33 |

pyvale is a little closer to the FE model inside, MatchID on the 710 edge points. With the MATLAB smoothing and E = 205000, the uniform field in large deformation gives Y0 = 210.68, H = 1522.0 from pyvale and 210.53, 1527.7 from MatchID.

## The FE model behind the images has E = 200500

The 2020 reports used 205000. Uniform field, large deformation, on the FE displacements without smoothing:

| E | 199500 | 200000 | 200500 | 201000 | 202000 | 205000 |
|---|---|---|---|---|---|---|
| Y0 | 210.26 | 210.17 | **210.07** | 209.98 | 209.81 | 209.30 |
| H | 1587.4 | 1591.8 | **1596.2** | 1600.6 | 1609.1 | 1633.7 |
| SSR, N² | 2071 | 568 | **65** | 554 | 4477 | 38967 |

At the integration points of the Abaqus mesh, without the DIC grid, E = 200500 gives 209.90 / 1597.7 and 73 N², and 205000 gives 208.94 / 1644.2 and 39600 N². E = 200500 is also the value in the Abaqus input. Tables with E = 205000, kept to compare with the reports, contain this error, which partly cancels that of smoothing.

## Smoothing alone biases H

`fe` has no measurement noise. Uniform field, large deformation, Gaussian average in a centred window:

| Sigma, points | fe, E = 200500: Y0, H | fe, E = 205000 | pyvale, clean, E = 205000 |
|---|---|---|---|
| none | 210.07, 1596.2 | 209.30, 1633.7 | 222.50, 1194.2 |
| 1 | 209.92, 1574.8 | 209.12, 1613.1 | 210.86, 1554.0 |
| 2 | 211.15, 1501.8 | 210.38, 1538.7 | 210.73, 1518.4 |
| 3 | 212.73, 1411.9 | 212.00, 1446.8 | 212.04, 1442.9 |
| 4 | 214.13, 1323.8 | 213.44, 1357.0 | 213.25, 1364.3 |

At a sigma of 2, the default of that time, most of the missing H is the effect of smoothing and not of noise. It comes from the edges, see [local fits](smoothing-and-local-fits.md#the-bias-comes-from-the-edges).

## Noise of the images

**The noise of `noise1pc` is the same pattern in every image, fixed to the pixels.** Its standard deviation is 1.9 to 2.0 grey levels. The noise of images 2, 3, 10, 30 and 51 correlates with that of image 1 at 0.86 at the same pixel, and at 0.03 or less along the material once this has moved 2 pixels. The source of the pattern is not recorded. So the noise of the displacements hardly changes from one step to the next (correlation up to 0.97).

`Independent` is noise with the same dependence on brightness, drawn anew for every image, the reference included (`correlate.py --noise 0.95 0.039 1` on the clean images). RMS in microstrain for e11, e22, e12, and the part which is independent from step to step:

| Sigma, points | `noise1pc` | step to step | independent | step to step |
|---|---|---|---|---|
| none | 1480, 1421, 1024 | 404, 382, 273 | 1618, 1448, 1057 | 1143, 1021, 752 |
| 2 | 148, 201, 111 | 37, 38, 26 | 152, 136, 100 | 106, 96, 71 |
| 3 | 81, 155, 65 | 18, 20, 12 | 71, 64, 46 | 49, 44, 33 |
| 6 | 50, 122, 41 | 5, 10, 4 | 19, 17, 12 | 13, 11, 9 |

The smooth part of the `noise1pc` pattern is why its strain noise stops falling with wider windows.

## Identification from the images

`cargo run --release --example dic_study`. E = 205000, dX = 0.15, Gaussian average, Y0 and H, one realisation of each kind of noise. At sigma 2:

| Images | Uniform, large | Uniform, small | Total, small | Incremental, small |
|---|---|---|---|---|
| clean | 210.73, 1518 | 210.80, 1274 | 209.85, 1300 | 207.72, 1385 |
| `noise1pc` | 211.38, 1513 | 211.45, 1269 | 209.96, 1311 | 209.25, 1309 |
| independent | 214.52, 1406 | 214.57, 1165 | 212.75, 1230 | 213.11, 1132 |

- **How the noise changes between steps matters more than its size.** With the MATLAB smoothing, noise moves the uniform fit from (210.68, 1522.0) to (211.36, 1515.9) for `noise1pc`, but to (214.54, 1407.0) for independent noise of the same strain amplitude. `noise1pc` therefore understates the effect of camera noise.
- Without smoothing no fit is usable: H is 1194 on clean images, 625 with `noise1pc`, and independent noise does not converge (uniform field).
- From sigma 3 on, either noise changes H by at most 4%, while smoothing has already removed 10 to 25% of it with the uniform field.
- Total sensitivity changes least with smoothing. Small strain biases H by about 240 MPa on this dataset whatever the noise.
