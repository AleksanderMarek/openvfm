# Realistic images

2026-12-23, issue 38, `scripts/dic`: `look.py`, `image_statistics.py`, `static_noise.py`.

## Plan and outcome

Written and committed before DIC was run on any static image:

- **Real**: 10 images of a deep-notched DC04 specimen at rest, 1 s apart, 25 June 2018, for each of two cameras. **Virtual**: 10 images of a sheet of about the same outline (`static_noise.py --draw`), its look matched to grey levels, gradients and spectrum of the photographs.
- 2D DIC by pyvale, subset 21, points 8 pixels apart, images 1 to 9 against image 0, shift and rotation removed.
- **Tolerance: realistic images give the real RMS within 20%**, in U and in V, judged three times. **Met in all six numbers.** The look was not changed afterwards.

RMS in pixels, about 54500 points:

| | U | V | Virtual / real: U | V | Tolerance 0.8 to 1.2 |
|---|---|---|---|---|---|
| Real, camera 0 | 0.0175 | 0.0164 | | | |
| Real, camera 1 | 0.0163 | 0.0156 | | | |
| Virtual, as camera 0 | 0.0151 | 0.0149 | 0.86 | 0.91 | met |
| Virtual, as camera 1 | 0.0136 | 0.0135 | 0.83 | 0.87 | met |
| `--realistic` as it is, against the mean of both | 0.0143 | 0.0142 | 0.85 | 0.89 | met |
| **Ideal images, Manta noise**, against the mean | 0.0075 | 0.0075 | **0.44** | **0.47** | not judged |

- **Ideal images have less than half the real noise**, realistic ones 83 to 91% of it. All ratios are below 1, so this is a bias and not scatter.
- **What is missing**, for camera 0: real points move together over long distances. The part smoother than 48 pixels is 0.0045 pixels, against 0.0011 in virtual images. Warm air is a likely cause, not proven.
- **Near edges virtual images are too good**: 14 to 40 pixels from the outline the ratios are 0.77 and 0.81 (camera 0), 0.68 and 0.72 (camera 1). There real specimens get darker (grey level 61 against 69 inside), and the virtual light does not do that.

## The real images in numbers

`image_statistics.py`. The second notched specimen was not used for matching:

| | Static, camera 0 | camera 1 | `--realistic` | Ideal | Second notched, 2018 |
|---|---|---|---|---|---|
| Mean grey level | 68 | 73 | 71 | 123 | 57 |
| Gradient, grey levels per pixel | 18.6 | 22.5 | 20.6 | 34.7 | 14.3 |
| Gradient / mean | 0.273 | 0.310 | 0.291 | 0.283 | 0.252 |
| Correlation 0.5 at, pixels | 2.68 | 2.47 | 2.51 | 2.20 | 2.84 |
| Speckle, pixels | 4.89 | 4.89 | 4.87 | 5.00 | 4.77 |
| Light: right, down | -0.06, -0.27 | -0.05, -0.26 | -0.05, -0.26 | 0, 0 | +0.08, +0.20 |
| Fine detail / mean | 0.066 | 0.105 | 0.081 | 0.098 | 0.042 |

- **The contrast is not what was wrong.** Relative to the mean, ideal and real gradients are the same. Real images are darker, 70 against 123, and their noise is higher.
- **Look at the images too.** A first model matched grey levels, gradient and spectrum with less blur and smooth edges, and looked nothing like the photographs. It was replaced before any DIC.
- The second specimen is less sharp: its gradient is 14% lower and fine detail half.
- The light varies by 27% from the centre to the lower side.

## Camera noise, without vibration

Variance A + B x grey level. Shift, rotation, stretch and brightness of every image are fitted and removed first:

|  | A | B | At 40 | 100 | 200 |
| --- | --- | --- | --- | --- | --- |
| Camera 0 | 0.405 | 0.0387 | 1.95 | 4.3 | 8.1 |
| Camera 1 | 0.584 | 0.0382 | 2.1 | 4.4 | 8.2 |
| Manta curve, + 1/12 | 0.587 | 0.0155 | 1.2 | 2.1 | 3.7 |

- **What is left is a straight line within 5%, white, and the same for both cameras.** The bend, the correlation of neighbours and the difference between the cameras seen before came from vibration. A includes 1/12 from rounding.
- The variance is 1.6 times that of the Manta curve at a grey level of 40 and 2.2 times at 200. Vibration is 0.021 and 0.023 pixels RMS, brightness changes by 0.04%.
- Motion is mostly common to both cameras (correlation 0.75 along x, 0.87 along y). Their relative motion along x is 0.014 pixels.

## The demonstrator with realistic images

`run.py --realistic`, 3 noise seeds. On the specimen of that time, 24 mm wide ([record](demonstrator.md#the-demonstrator-2026-12-23)). The last numbers: flow curve 1.80% (uniform) and 0.79% (total) for the worst seed, spread between seeds 0.70 and 0.50%. The first run, of 2026-12-23 with bending kept, gave 1.83 and 0.77%, spread 0.78 and 0.52%, against 1.34 and 0.73%, 0.17 and 0.07% with ideal images.

- **Worse, but smoothing still dominates.** Twice the noise of DIC adds 0.5% to the worst error of the uniform field and nothing certain to that of total fields.
- **New misses, with unchanged tolerances**: U and V without noise 0.0034 (0.003), with noise 0.0207 (0.009) and W 0.100 (0.045), both with the vibration in them.
- **Vibration makes the residual, noise does not.** The same seeds without vibration, first run: residual 6.4, 7.0, 6.9 N instead of 28, 18, 18; flow curve 1.47, 1.55, 1.01% (uniform) and 0.86, 0.75, 0.59% (total).
- **`--vibration` overstates this**, since it shakes both cameras independently: 0.028 pixels between them along x against 0.014 measured. Left as it is, because the model was not to be changed after seeing results.

```sh
uv run --project scripts/dic scripts/dic/static_noise.py --draw <folder> --realistic --noise 0.41 0.0385 1 --vibration 0.02
uv run --project scripts/dic scripts/dic/static_noise.py <folder>/*.tiff --output virtual.json
uv run --project scripts/dic scripts/dic/static_noise.py --compare real.json virtual.json
git checkout aa64480    # the last commit whose run.py has this specimen and --realistic
uv run --project scripts/demonstrator scripts/demonstrator/run.py --realistic
```
