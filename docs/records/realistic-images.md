## Realistic images

2026-12-23, issue 38, `scripts/dic`: `look.py`, `image_statistics.py`, `static_noise.py`.

### Plan of the comparison, committed before DIC was run on any static image

- **Real**: 10 images of a deep-notched DC04 specimen at rest, 1 s apart, 25 June 2018, for each of the two cameras. **Virtual**: 10 images of a sheet of about the same outline (`static_noise.py --draw`).
- 2D DIC by pyvale: subset 21, points 8 pixels apart, the project's prefilter and settings, images 1 to 9 against image 0. Every displacement field loses its shift and rotation. The RMS of the rest, over all points whose subset lies on the specimen, is compared for U and for V.
- **Tolerance: realistic images give the real RMS within 20%**, in U and in V. Judged three times: a virtual set with blur, brightness and noise of camera 0, one with those of camera 1, and one with `--realistic` as it is, against the mean of both cameras.
- Reported besides, not judged: the same without the affine part, near and away from the outline, and the old images (ideal look, Manta noise 0.504, 0.0155).
- The look was matched to grey levels, gradients and spectrum of the images, and the noise to their differences. If it is changed after this comparison, this section says so and why.

### Result: DIC noise of real and virtual images

About 54500 points, 9 images each, none lost. RMS in pixels, without shift and rotation:

| | U | V | Virtual / real: U | V | Tolerance 0.8 to 1.2 |
|---|---|---|---|---|---|
| Real, camera 0 | 0.0175 | 0.0164 | | | |
| Real, camera 1 | 0.0163 | 0.0156 | | | |
| Virtual, as camera 0 | 0.0151 | 0.0149 | 0.86 | 0.91 | met |
| Virtual, as camera 1 | 0.0136 | 0.0135 | 0.83 | 0.87 | met |
| `--realistic` as it is, against the mean of both | 0.0143 | 0.0142 | 0.85 | 0.89 | met |
| **Ideal images, Manta noise**, against the mean | 0.0075 | 0.0075 | **0.44** | **0.47** | not judged |

- **The images used so far have less than half the real noise.** Realistic ones have 83 to 91% of it. All ratios are below 1, so this is a bias and not scatter. The look was not changed afterwards.
- **What is missing**, for camera 0. In real images the points move together over long distances: the part smoother than 48 pixels is 0.0045 pixels after removing the affine part, against 0.0011 in virtual ones. Warm air is a likely cause, not proven. The rest is 0.0156 against 0.0149.
- Without the affine part the ratios of all points are 0.88 and 0.94 (camera 0), 0.87 and 0.94 (camera 1). U scatters more than V in both cameras, by 7%, and not in virtual images.
- **Near edges virtual images are too good**: 14 to 40 pixels from the outline the ratios are 0.77 and 0.81 (camera 0), 0.68 and 0.72 (camera 1). There, real specimens get darker (grey level 61 against 69 inside) and lose gradient, and scatter grows to 0.0199. The virtual light is a plane and does not do that. This matters for issue 37.

### The real images in numbers

`image_statistics.py`. Virtual: `static_noise.py --draw`. The second notched specimen was not used for matching:

| | Static, camera 0 | camera 1 | `--realistic` | Ideal | Second notched, 2018 |
|---|---|---|---|---|---|
| Mean grey level | 68 | 73 | 71 | 123 | 57 |
| 5, 50, 95% / mean | 0.26, 0.84, 2.24 | 0.22, 0.82, 2.32 | 0.24, 0.83, 2.26 | 0.32, 1.07, 1.64 | 0.29, 0.87, 2.14 |
| In the middle half of the range | 41% | 39% | 41% | 19% | 43% |
| Gradient, grey levels per pixel | 18.6 | 22.5 | 20.6 | 34.7 | 14.3 |
| Gradient / mean | 0.273 | 0.310 | 0.291 | 0.283 | 0.252 |
| Correlation 0.5 at, pixels | 2.68 | 2.47 | 2.51 | 2.20 | 2.84 |
| Speckle, pixels | 4.89 | 4.89 | 4.87 | 5.00 | 4.77 |
| Light: right, down | -0.06, -0.27 | -0.05, -0.26 | -0.05, -0.26 | 0, 0 | +0.08, +0.20 |
| Fine detail / mean | 0.066 | 0.105 | 0.081 | 0.098 | 0.042 |

- **Matched** by least squares to 33 numbers of each camera (grey levels, gradients, heights of the local extremes, spectrum), blur apart for each. Grey levels agree within 0.05 of the mean. **Second specimen**: the distribution of grey levels fits, but its gradient is 14% lower and fine detail half: it is less sharp, and darker. Light falls from another side.
- **The contrast is not what was wrong.** Relative to the mean, ideal and real gradients are the same. Real images are darker, 70 against 123, and their noise is higher. The histogram without two humps comes from blur, ragged edges and uneven paint together.
- **Look at the images too.** A first model matched grey levels, gradient and spectrum with less blur and smooth edges, and looked nothing like the photographs. It was replaced before any DIC. What still differs to the eye: real bright lines are more continuous.
- **The light varies by 27% from the centre to the lower side**, not by 5 to 6%. The smaller number is what blobs of ink leave at a scale of 40 pixels.

### Camera noise, without vibration

Shift, rotation, stretch and brightness of every image are fitted and removed first:

| | A | B | At 40 | 100 | 200 | Ratio steep / flat | Neighbours |
|---|---|---|---|---|---|---|---|
| Camera 0 | 0.405 | 0.0387 | 1.95 | 4.3 | 8.1 | 1.05 | -0.001 |
| Camera 1 | 0.584 | 0.0382 | 2.1 | 4.4 | 8.2 | 1.10 | -0.009 |
| Manta curve, + 1/12 | 0.587 | 0.0155 | 1.2 | 2.1 | 3.7 | | |

- **Most of the bend, and all of the correlation of neighbours and of the difference between the cameras seen before, came from vibration.** What is left is a straight line within 5%, white, and the same for both cameras. So there is no option for a bend.
- The variance is 1.6 times that of the Manta curve at a grey level of 40 and 2.2 times at 200. Vibration is 0.021 and 0.023 pixels RMS, turn and stretch 0.006 and 0.008 at the sides of the image, brightness 0.04%.
- A includes 1/12 from rounding and what the fault of the frame grabber adds.
- Motion is mostly common to both cameras (correlation 0.75 along x, 0.87 along y), so the specimen moves more than the cameras. Their relative motion along x is 0.014 pixels.

### The demonstrator with realistic images

`run.py --realistic`, 3 noise seeds, defaults. Errors of DIC at interior points, without the plane of every step, U / V / W in pixels; flow curve error in %, worst seed:

| | Ideal | Realistic |
|---|---|---|
| DIC at rest, noise | 0.0048 / 0.0049 / 0.027 | 0.0093 / 0.0093 / 0.052 |
| DIC under load, no noise | 0.0021 / 0.0021 / 0.0054 | 0.0032 / 0.0034 / 0.0085 |
| DIC under load, noise | 0.0052 / 0.0053 / 0.027 | 0.0097 / 0.0099 / 0.053 |
| Strain 22, last step, all points, 1e-6 | 716 | 720 |
| Flow curve, uniform: no noise, noise, less unloaded | 1.53, 1.34, 1.50 | 1.60, **1.83**, 1.44 |
| Flow curve, total: the same | 0.76, 0.73, 0.74 | 0.71, **0.77**, 0.66 |
| Largest difference between seeds, uniform, total | 0.17, 0.07 | 0.78, 0.52 |
| Residual of the uniform field, N RMS, seeds 1 to 3 | 4.3, 5.1, 4.7 | 28, 18, 18 |
| Tolerances met, of 24 | 21 | 16 |

- **Worse, but smoothing still dominates.** Twice the noise of DIC adds 0.5% to the worst error of the uniform field and nothing certain to that of total fields. The spread between seeds is 5 and 7 times as large.
- New misses, with unchanged tolerances: U and V without noise 0.0034 (0.003), with noise 0.0207 (0.009) and W 0.100 (0.045), both with the vibration in them, and the spread of seeds 0.78 and 0.52% (0.5%).
- **Vibration makes the residual, noise does not.** The same three seeds without vibration (`stereo_correlate.py` without `--vibration`): residual 6.4, 7.0, 6.9 N, flow curve 1.47, 1.55, 1.01% (uniform) and 0.86, 0.75, 0.59% (total). A relative motion of the two cameras of 0.03 pixels moves the sheet by 0.0016 mm along z for the software, an even strain of 5e-6 or about 25 N in the elastic range.
- **`--vibration` overstates this**, since it shakes both cameras independently: 0.028 pixels between them along x against 0.014 measured. Left as it is, because the model was not to be changed after seeing results.
- Time, 6 threads, another job running: FE 5.0 minutes, images 2.1, DIC 8.6, fits 1.1. DIC takes 4.4 to 4.9 s per pair.

```sh
uv run --project scripts/dic scripts/dic/static_noise.py --draw <folder> --realistic --noise 0.41 0.0385 1 --vibration 0.02
uv run --project scripts/dic scripts/dic/static_noise.py <folder>/*.tiff --output virtual.json
uv run --project scripts/dic scripts/dic/static_noise.py --compare real.json virtual.json
uv run --project scripts/demonstrator scripts/demonstrator/run.py --realistic
```
