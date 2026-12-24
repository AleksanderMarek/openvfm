## Stereo DIC with pyvale

pyvale 2026.11.2, two cameras 20 degrees apart at 293 mm, 50 mm lens, no distortion, 1265 x 1169 pixels, pattern, blur, sampling and DIC settings of the 2D images. Setup and choices in `scripts/dic/README.md`.

### Known motions

`known_motions.py`: a sheet of 21.7 x 19.8 mm at 0.02 mm per pixel, 12 motions, some with thinning of 1.5 mm at constant volume. Bias ± standard deviation over the interior points (at least 2 steps from the edge), in pixels, and Green strain from a plane fit of sigma 2.65 points, in 1e-6. **Exact calibration, no noise**:

| Motion | U | V | W | E11 | E22 |
|---|---|---|---|---|---|
| x +0.006 mm (0.3 px) | +0.0002 ± 0.0009 | -0.0000 ± 0.0009 | +0.0011 ± 0.0050 | +2 ± 12 | -0 ± 6 |
| x +0.21 mm (10.5 px) | +0.0001 ± 0.0009 | +0.0000 ± 0.0009 | +0.0008 ± 0.0052 | -2 ± 12 | -0 ± 8 |
| y +0.21 mm | -0.0000 ± 0.0008 | +0.0000 ± 0.0009 | +0.0001 ± 0.0047 | +0 ± 5 | -0 ± 8 |
| z +0.05 mm | +0.0000 ± 0.0009 | +0.0000 ± 0.0009 | +0.0006 ± 0.0052 | +1 ± 13 | +0 ± 9 |
| z +0.5 mm | -0.0000 ± 0.0009 | +0.0000 ± 0.0009 | +0.0001 ± 0.0052 | -1 ± 8 | -0 ± 9 |
| z -1 mm | -0.0002 ± 0.0010 | +0.0000 ± 0.0010 | +0.0002 ± 0.0053 | +4 ± 33 | +0 ± 11 |
| tilt 1 degree about x | -0.0000 ± 0.0009 | +0.0001 ± 0.0009 | +0.0001 ± 0.0052 | +1 ± 13 | -0 ± 9 |
| tilt 1 degree about y | +0.0000 ± 0.0009 | +0.0000 ± 0.0009 | +0.0002 ± 0.0055 | -1 ± 8 | +0 ± 7 |
| stretch 5% | -0.0001 ± 0.0043 | +0.0001 ± 0.0041 | +0.0002 ± 0.0052 | -3 ± 22 | +5 ± 32 |
| stretch 10% | -0.0002 ± 0.0079 | +0.0001 ± 0.0083 | +0.0001 ± 0.0051 | +0 ± 40 | +9 ± 61 |
| neck 10% | -0.0000 ± 0.0047 | +0.0000 ± 0.0046 | +0.0001 ± 0.0051 | -1 ± 20 | -1 ± 26 |
| neck 10%, z +0.2 mm, tilt 0.5 degrees | -0.0000 ± 0.0047 | +0.0000 ± 0.0046 | +0.0002 ± 0.0051 | -1 ± 20 | -0 ± 27 |

RMS over all motions, with the limits written down before the first run. One pixel is 0.02 mm, so W is good to 0.0001 mm without and 0.0006 mm with noise:

| Calibration, images | U | V | W | E11, E22, E12, 1e-6 | Limit: U, V / W / strain | Met |
|---|---|---|---|---|---|---|
| exact, clean | 0.0033 | 0.0034 | 0.0052 | 20, 24, 13 | 0.003 / 0.012 / 50 | **no: U, V** |
| from target, clean | 0.0033 | 0.0034 | 0.0052 | 20, 24, 13 | 0.01 / 0.04 / 150 | yes |
| exact, noise | 0.0062 | 0.0064 | 0.031 | 39, 42, 27 | 0.009 / 0.045 / 150 | yes |
| from target, noise | 0.0062 | 0.0064 | 0.031 | 39, 42, 27 | 0.013 / 0.06 / 200 | yes |
| 2D, clean | 0.346 | 0.315 | - | 1150, 1150, 78 | none set | - |
| 2D, noise | 0.346 | 0.315 | - | 1150, 1150, 85 | none set | - |

- The miss comes from the stretches: DIC itself scatters more under stretch. In a smaller trial, after removing a linear trend, 2D DIC had 0.010 at 10%, the same as stereo. Without stretch U and V scatter by 0.0009, less than the 0.0013 of 2D DIC, as two cameras average.
- Edge points (the outer 2 rows), clean: 0.009 (U, V) and 0.053 (W) RMS, at most 0.11 and 0.74.

**What stereo gains**: false strain E11, E22 of 2D DIC (one perpendicular camera, clean), bias ± deviation in 1e-6, against at most 9 ± 61 with stereo:

| Motion | 2D: E11 | E22 |
|---|---|---|
| z +0.05 mm | +169 ± 28 | +169 ± 27 |
| z +0.5 mm | +1732 ± 20 | +1724 ± 33 |
| tilt 1 degree about x | -2 ± 332 | -151 ± 651 |
| tilt 1 degree about y | -147 ± 725 | +3 ± 365 |
| stretch 10%, thinning only | -109 ± 49 | -129 ± 52 |
| neck 10%, z +0.2 mm, tilt 0.5 degrees | +598 ± 358 | +730 ± 200 |

The strain at first yield is about 1000. Thinning alone costs 2D DIC little.

### Calibration

By pyvale from 24 noisy pairs of a plate of 12 x 9 dots, all used, 0.0053 pixels RMS error of reprojection. Focal lengths off by -4e-5 and +4e-5 (relative), principal point of camera 1 by -0.20 and +0.06 pixels, angle by -6e-5 degrees, baseline by -7e-6. Its share of the errors above does not show in the digits given. A real calibration has lens distortion and an imperfect plate, so **this does not say how good a real one is**.

### FE specimen, 50 load steps

`hole-notches` with thinning, a shift along z of 0.1 mm and a tilt of 0.36 degrees at the last step. 18544 points, the grid of the 2D images. Errors in pixels, all steps, edge points as in `compare.py`:

| Images | Component | Interior bias | RMS | Max | Edge RMS | Max |
|---|---|---|---|---|---|---|
| Stereo, clean | Ux | +0.00002 | 0.0015 | 0.041 | 0.0105 | 0.096 |
| | Uy | -0.00000 | 0.0014 | 0.041 | 0.0093 | 0.111 |
| | Uz | +0.00010 | 0.0057 | 0.132 | 0.0295 | 0.321 |
| Stereo, noise | Ux | -0.00007 | 0.0058 | 0.052 | 0.0120 | 0.108 |
| | Uy | +0.00005 | 0.0057 | 0.056 | 0.0114 | 0.116 |
| | Uz | +0.00004 | 0.0322 | 0.258 | 0.0453 | 0.327 |
| 2D, no motion out of plane, clean | Ux | -0.00008 | 0.0018 | 0.031 | 0.0108 | 0.113 |
| | Uy | -0.00002 | 0.0017 | 0.027 | 0.0096 | 0.139 |
| 2D, the same, noise | Ux | -0.00010 | 0.0089 | 0.101 | 0.0142 | 0.125 |
| | Uy | +0.00007 | 0.0087 | 0.068 | 0.0135 | 0.150 |

Y0 / H in MPa, E = 200500, defaults. Truth 210 / 1600, but the plane fit is biased at these notches, so compare with the exact displacements:

| Displacements | Uniform | Total |
|---|---|---|
| Exact, axes tilt with the sheet | 203.63 / 1669.4 | 203.91 / 1688.6 |
| Exact, tilt kept | 203.97 / 1731.4 | 204.44 / 1683.2 |
| **Stereo, clean**, calibration from target | **204.17 / 1624.2** | **203.95 / 1689.0** |
| Stereo, clean, exact calibration | 204.17 / 1624.2 | 203.95 / 1689.0 |
| **Stereo, noise** | **204.18 / 1633.0** | **204.07 / 1687.9** |
| Stereo, noise, less unloaded | 204.23 / 1631.2 | 204.10 / 1687.3 |
| 2D, clean | 204.31 / 1633.1 | 204.10 / 1683.1 |
| 2D, noise | 205.35 / 1608.0 | 204.81 / 1663.0 |

Two faults were found this way, which the interior errors did not show:

- **Tilt looks like strain.** Rows 1 and 2: a plane F from Ux and Uy of a tilted, thinning sheet is wrong by 1e-4, and H by 62 MPa. The displacements are now written in axes which tilt with the sheet.
- **Points on the edge.** With pyvale's points down to 0.4 of a subset on the specimen, as in 2D, and the tilt kept, the edge RMS was 0.016 and the uniform field gave 207.22 / 1566.9. Putting exact values at the edge points brought it back to 203.79 / 1735.1, close to exact with tilt. pyvale correlates the background with the specimen, and points 1 pixel from an edge are off by 0.06 pixels. 2D is spared because its grid stays 4 pixels away. Points now need 0.6. At four load steps, RMS at the vertical sides and at hole and notches, Ux: 0.4 gives 0.028 and 0.008, 0.6 gives 0.019 and 0.008, 0.95 gives 0.002 and 0.016. A step of 4 pixels does not help.

### Time

3 threads, **rough: other jobs ran on the machine**. Rendering 4.2 to 4.8 s and correlation 3.2 to 3.8 s per pair (2D DIC in `known_motions.py`: 1.7 to 2.1 s per image), images of the target 27 to 38 s, calibration 5 to 14 s, interpolation to the grid 1 s for all steps. The 51 pairs and the target take about 0.3 GB. Larger images were not tried.

```sh
uv run --project scripts/dic scripts/dic/known_motions.py --output data/known_motions
uv run --project scripts/dic scripts/dic/stereo_images.py --calculix data/hole_notches_fe \
    --roi 22 --output data/hole_notches_stereo
uv run --project scripts/dic scripts/dic/stereo_correlate.py --images data/hole_notches_stereo \
    --output data/stereo_noise1 --noise 0.065 0.0255 1 --unloaded 10 data/stereo_noise1_unloaded
cargo run --release -- data/stereo_noise1 --thickness 1.5 --youngs-modulus 200500 \
    --poisson-ratio 0.3 --fields uniform
