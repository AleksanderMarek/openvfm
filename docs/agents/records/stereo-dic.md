# Stereo DIC with pyvale

2026-12-23. pyvale 2026.11.2, two cameras 20 degrees apart at 293 mm, 50 mm lens, no distortion, 1265 x 1169 pixels, pattern, blur, sampling and DIC settings of the 2D images. Setup and choices in `scripts/dic/README.md`.

## Known motions

`known_motions.py`: a sheet of 21.7 x 19.8 mm at 0.02 mm per pixel, 12 motions: shifts, tilts of 1 degree, stretches of 5 and 10%, necks, some with thinning. RMS over all motions at interior points in pixels, and Green strain from a plane fit of sigma 2.65 points in 1e-6. The limits were written down before the first run:

| Calibration, images | U | V | W | E11, E22, E12, 1e-6 | Limit: U, V / W / strain | Met |
|---|---|---|---|---|---|---|
| exact, clean | 0.0033 | 0.0034 | 0.0052 | 20, 24, 13 | 0.003 / 0.012 / 50 | **no: U, V** |
| from target, clean | 0.0033 | 0.0034 | 0.0052 | 20, 24, 13 | 0.01 / 0.04 / 150 | yes |
| exact, noise | 0.0062 | 0.0064 | 0.031 | 39, 42, 27 | 0.009 / 0.045 / 150 | yes |
| from target, noise | 0.0062 | 0.0064 | 0.031 | 39, 42, 27 | 0.013 / 0.06 / 200 | yes |
| 2D, clean | 0.346 | 0.315 | - | 1150, 1150, 78 | none set | - |
| 2D, noise | 0.346 | 0.315 | - | 1150, 1150, 85 | none set | - |

- **The miss comes from the stretches**: DIC itself scatters more under stretch. Without stretch U and V scatter by 0.0009, less than the 0.0013 of 2D DIC, as two cameras average.
- The bias of strain is at most 9e-6 for every motion, its scatter at most 61e-6 (10% stretch). One pixel is 0.02 mm, so W is good to 0.0001 mm without and 0.0006 mm with noise.
- Edge points (the outer 2 rows), clean: 0.009 (U, V) and 0.053 (W) RMS, at most 0.11 and 0.74.

**What stereo gains**: false strain E11, E22 of 2D DIC (one perpendicular camera, clean), bias ± deviation in 1e-6:

| Motion | 2D: E11 | E22 |
|---|---|---|
| z +0.05 mm | +169 ± 28 | +169 ± 27 |
| z +0.5 mm | +1732 ± 20 | +1724 ± 33 |
| tilt 1 degree about x | -2 ± 332 | -151 ± 651 |
| tilt 1 degree about y | -147 ± 725 | +3 ± 365 |
| stretch 10%, thinning only | -109 ± 49 | -129 ± 52 |
| neck 10%, z +0.2 mm, tilt 0.5 degrees | +598 ± 358 | +730 ± 200 |

The strain at first yield is about 1000. Thinning alone costs 2D DIC little.

## Calibration

By pyvale from 24 noisy pairs of a plate of 12 x 9 dots, 0.0053 pixels RMS error of reprojection. Focal lengths are off by 4e-5 (relative), the principal point by up to 0.20 pixels, the angle by 6e-5 degrees. Its share of the errors above does not show in the digits given. A real calibration has lens distortion and an imperfect plate, so **this does not say how good a real one is**.

## FE specimen, 50 load steps

`hole-notches` with thinning, a shift along z of 0.1 mm and a tilt of 0.36 degrees at the last step. 18544 points, the grid of the 2D images. Interior RMS of Ux, Uy, Uz in pixels: 0.0015, 0.0014, 0.0057 clean, 0.0058, 0.0057, 0.0322 with noise; 2D without motion out of plane 0.0018, 0.0017 and 0.0089, 0.0087. At edges 0.0105, 0.0093, 0.0295 clean.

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

**Two rules came from faults which the interior errors did not show:**

- **Displacements are written in axes which tilt with the sheet.** A plane F from Ux and Uy of a tilted, thinning sheet is wrong by 1e-4, and H by 62 MPa (rows 1 and 2).
- **Points need at least 0.6 of their subset on the specimen.** pyvale correlates the background with it. With 0.4, as in 2D, and the tilt kept, the uniform field gave 207.22 / 1566.9; exact values at the edge points brought it back to 203.79 / 1735.1. 0.95 is better at the vertical sides (0.002 instead of 0.019 pixels) and worse at hole and notches (0.016 instead of 0.008). A step of 4 pixels does not help.

## Time

3 threads, rough: rendering 4.2 to 4.8 s and correlation 3.2 to 3.8 s per pair, images of the target 27 to 38 s, calibration 5 to 14 s.

```sh
uv run --project scripts/dic scripts/dic/known_motions.py --output data/known_motions
uv run --project scripts/dic scripts/dic/stereo_images.py --calculix data/hole_notches_fe \
    --roi 22 --output data/hole_notches_stereo
uv run --project scripts/dic scripts/dic/stereo_correlate.py --images data/hole_notches_stereo \
    --output data/stereo_noise1 --noise 0.065 0.0255 1 --unloaded 10 data/stereo_noise1_unloaded
cargo run --release -- data/stereo_noise1 --thickness 1.5 --youngs-modulus 200500 \
    --poisson-ratio 0.3 --fields uniform
```
