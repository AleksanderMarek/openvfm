# Yld2000-2D with twice the camera noise

2026-12-26. The author's question: how well are the three Yld2000-2D tests of the public dataset identified if the noise of the displacements is 0.02 pixels instead of 0.01?

**Outcome.** The material is found almost as well as before: the RMS error over all angles is 0.30% in yield stress and 0.033 in r, against 0.21% and 0.032. The strain fit makes r at 0 degrees low, the simulated vibration of the cameras makes the equibiaxial stress low and causes most of the scatter, and neither depends on the camera noise.

Images, patterns, calibration poses and vibration are those of dataset 1.0. Camera noise has 4 A and 4 B (1.64, 0.154), also in the images of the calibration plate. Linear fit of sigma 2.65 points (24 pixels, 0.48 mm; points 9 pixels or 0.182 mm apart), total SBVFs, Ludwik, 6 default starts, three tests together. Truth: 195.75, 204.14, 198.58 MPa at 0, 45, 90 degrees, equibiaxial 223.12, r 1.907, 1.350, 2.048.

## Noise

RMS, ranges over tests, seed sets and components of F.

| | No noise | Published | Doubled |
|---|---|---|---|
| U, V at rest, best plane removed, pixels | | 0.009, 0.009 | 0.018, 0.018 |
| U, V loaded, the same | 0.005, 0.006 | 0.010, 0.011 | 0.019, 0.019 |
| W at rest, pixels | | 0.052 | 0.102 |
| F inside, 1e-6 | 18 to 21 | 46 to 53 | 86 to 94 |
| F within 8 points of notches and sides, 1e-6 | 30 to 93 | 63 to 119 | 116 to 168 |
| Elastic right after a plastic step | 0.0% | 0.34 to 0.37% | 0.87 to 0.92% |

- F is compared with exact displacements after the same fit, single load steps, all 50.
- **The noise is paired**: with the same seed the change of the grey levels correlates by 0.98 between the levels. Its size is 1.93 times, not 2, because of rounding. Vibration is identical.
- **Noise on the calibration plate** hardly matters: with the exact calibration, the RMS errors of the trial (45 degrees, three load steps) changed by at most 0.0002 pixels. Its effect on the parameters was not tested apart.

## Errors of five seed sets

Mean [range]. Largest and RMS over 0 to 90 degrees; the largest has its sign. "No vibration" has the doubled camera noise.

| | Published | Doubled | Doubled, no vibration |
|---|---|---|---|
| Yield stress, largest, % | -0.10 [-0.56, 0.52] | 0.12 [-0.47, 0.82] | 0.54 [0.36, 0.75] |
| Yield stress, RMS, % | 0.21 [0.08, 0.35] | 0.30 [0.20, 0.49] | 0.37 [0.26, 0.48] |
| r, largest | -0.066 [-0.077, -0.053] | -0.027 [-0.074, 0.069] | -0.048 [-0.068, -0.029] |
| r, RMS | 0.032 [0.023, 0.040] | 0.033 [0.015, 0.051] | 0.024 [0.017, 0.032] |
| Equibiaxial stress, % | -0.51 [-0.75, -0.14] | -0.56 [-1.13, -0.04] | 0.21 [-0.03, 0.37] |
| Flow curve, RMS, % | 0.17 [0.04, 0.34] | 0.29 [0.17, 0.53] | 0.23 [0.11, 0.37] |
| Force residual, uniform field, % | 0.27 to 0.81 | 0.29 to 0.81 | 0.11 to 0.17 |
| Scaled SSR of the best fit | 0.075 to 0.127 | 0.093 to 0.187 | 0.012 to 0.014 |
| Evaluations | 15 to 36 | 17 to 52 | 12 to 24 |

All 6 starts of all 15 fits converged to one material. The flow curve is the one along the rolling direction, p = 0.001 to 0.18.

| Seed set | Published: Y max %, Y RMS %, r max, r RMS, equibiaxial %, curve % | Doubled |
|---|---|---|
| 1 (2, 3, 4) | -0.43, 0.29, -0.067, 0.031, -0.75, 0.04 | -0.47, 0.23, -0.057, 0.038, -1.13, 0.26 |
| 2 (12, 13, 14) | 0.52, 0.23, -0.077, 0.035, -0.14, 0.27 | 0.82, 0.49, -0.074, 0.035, -0.04, 0.31 |
| 3 (22, 23, 24) | -0.56, 0.35, -0.065, 0.029, -0.70, 0.34 | -0.44, 0.20, -0.040, 0.025, -0.74, 0.53 |
| 4 (32, 33, 34) | 0.17, 0.08, -0.053, 0.023, -0.22, 0.06 | 0.37, 0.32, -0.031, 0.015, -0.07, 0.17 |
| 5 (42, 43, 44) | -0.21, 0.10, -0.066, 0.040, -0.73, 0.14 | 0.35, 0.25, 0.069, 0.051, -0.82, 0.19 |

## Where the error comes from

| Input | Y at 0, 45, 90, MPa | Equibiaxial | r at 0, 45, 90 |
|---|---|---|---|
| Exact F | 196.04, 204.13, 198.70 | 223.18 | 1.901, 1.350, 2.044 |
| Exact displacements | 196.31, 203.81, 198.70 | 223.37 | 1.848, 1.337, 2.023 |
| DIC, no noise, no vibration | 196.33, 203.84, 198.68 | 223.37 | 1.841, 1.338, 2.018 |
| Published noise, mean of 5 | 195.98, 203.90, 198.12 | 221.99 | 1.842, 1.367, 2.048 |
| Doubled noise, mean of 5 | 196.30, 204.57, 198.46 | 221.87 | 1.856, 1.378, 2.067 |

- **Strain fit**: r at 0 degrees is low by 0.06, a bias, in all sets and at both levels.
- **Vibration**, doubled minus the same without it, mean and standard deviation of 5 pairs: equibiaxial -0.77 (0.33)%, yield stress at 90 degrees -0.38 (0.22)%, r at 45 degrees +0.034 (0.014). Equibiaxial stress is lower in all five. The scatter of yield stress at 0, 45, 90 degrees is 0.37, 0.16, 0.38% with it and 0.17, 0.04, 0.17% without. For r at 0 degrees it changes nothing (0.016, 0.015).
- **Camera noise**, doubled minus published: yield stress +0.17, +0.33, +0.17% at 0, 45, 90 degrees, r +0.014, +0.010, +0.019, almost always the same sign: a bias, upwards. It partly cancels that of vibration, so the RMS of yield stress is lower with vibration than without.
- Errors of the two levels correlate by 0.93 to 0.99 between seed sets: the same vibration.
- `--vibration` moves the cameras independently, about twice the relative motion of the photographs ([realistic-images.md](realistic-images.md)).

**Exact displacements on another grid give another r.** [sensitivity-fields.md](sensitivity-fields.md) has 1.825 at 0 degrees, from FE displacements on the grid of the FE export. That grid (0.1837 mm, 25952 points) gives 1.823 here, and the points of the DIC (0.1822 mm, 26347 points) 1.848. Tilt explains only 0.007. The rest was not taken apart; the position of the outermost points is the suspect. Compare noisy data with exact displacements at the same points.

## Follow-ups

| Mean of 5 | Y RMS, % | r RMS | r at 0 | Equibiaxial, % | Curve RMS, % |
|---|---|---|---|---|---|
| Doubled, sigma 2.65 | 0.30 | 0.033 | -0.051 | -0.56 | 0.29 |
| Doubled, sigma 4 | 0.29 | 0.083 | -0.159 | 0.04 | 0.52 |
| Doubled, `--unloading hold` | 0.28 | 0.032 | -0.052 | -0.53 | 0.30 |
| Exact displacements, sigma 2.65 | 0.14 | 0.032 | -0.059 | 0.12 | 0.26 |
| Exact displacements, sigma 4 | 0.33 | 0.090 | -0.149 | 0.54 | 0.79 |

- **Sigma 4 does not help.** It halves the noise of F (38 to 46e-6 inside), but the noise was not the limit. The good equibiaxial stress is two errors which cancel: +0.54% from smoothing.
- **`hold` changes almost nothing**, and fewer starts converge: 4 and 3 of 6 in sets 1 and 5 with doubled noise.

## Limits

- One specimen, one material which follows the model exactly, no bending.
- The seed sets share speckle patterns and calibration poses, so an error of the pattern would look like a bias.
- Five sets give a range, not a significance. The runs without vibration exist for the doubled noise only.
- Noise of pixels is white here. Changes of light, heat haze or a fading pattern are not in it.

## Expectations and what happened

- **Too pessimistic**: yield stress at 90 degrees (expected 1.3 to 2.8% low, found 0.06% on average, 0.47% in the worst set), equibiaxial stress (2 to 4% low, found 0.56, worst 1.13), points elastic after a plastic step (2 to 5%, found 0.9%), flow curve (0.5 to 1.5%, found 0.17 to 0.53). I took the difference between set 1 and exact displacements for an effect of camera noise. It was vibration.
- **About right**: noise of F (86 to 94 and 116 to 168), r at 0 degrees (1.83 to 1.88), scatter up to 1.5 times (1.2 to 1.6), all starts converge, sigma 4.
- **Wrong**: `hold` removes no bias worth naming. The residual reaches 0.81%, but it does so with the published noise too.
- **Without vibration**, as expected: equibiaxial stress within 0.3% of the fit without noise, scatter less than half, except for r at 0 degrees.

### As committed before the first fit at the new noise

Known at this time: the published fit (reproduced, all printed digits), the fits from exact F and exact displacements in [sensitivity-fields.md](sensitivity-fields.md), and a trial of three load steps at 45 degrees: 0.0182, 0.0182, 0.102 pixels (U, V, W, image pairs at rest, best plane removed) against 0.0092, 0.0092, 0.052 with the published noise. Loaded images: 0.019 and 0.020 against 0.011 and 0.012.

Five seed sets are planned: seeds 2, 3, 4 at 30, 45, 60 degrees, and 10 more for each next set. The largest and RMS errors are over 0 to 90 degrees.

| Quantity | Expected with doubled noise | Why |
|---|---|---|
| Noise of F inside, 1e-6 | 90 to 100 (published 47 to 50) | the fit is linear in the displacements |
| Noise of F near edges, 1e-6 | 135 to 190 (69 to 96) | the same |
| r at 0 degrees | 1.75 to 1.90 (1.84) | the strain fit makes it low, and noise hardly changed it |
| Yield stress at 90 degrees | 1.3 to 2.8% low (0.4%) | set 1 was 0.8% lower than exact displacements; a bias from noise grows with the noise to a power between 1 and 2 |
| Equibiaxial stress | 2 to 4% low (0.75%) | the same: 1.1% lower in set 1 |
| Flow curve, RMS | 0.5 to 1.5% | the same |
| Points elastic right after a plastic step | 2 to 5% (0.35%) | noise of the strain increment against its size |
| Residual of the uniform field | 0.3 to 0.45% (0.28 to 0.35) | mostly vibration, which stays |
| Scatter between seed sets | up to 1.5 times the published one | mostly vibration, which stays |
| Starts | all converge to one material, up to twice the evaluations | |
| Sigma 4 instead of 2.65 | r at 0 degrees twice as wrong, 0.15 to 0.2 low; equibiaxial stress better | errors of smoothing grow with sigma squared |
| `--unloading hold` | removes about half of the bias from noise | [elastic-unloading.md](elastic-unloading.md) |

**Added after the fits with both noises, before these runs**: the same five sets with doubled noise and no vibration. The doubled noise had changed the errors much less than expected, also the equibiaxial stress, so vibration, equal at both levels, is suspected. If it is the cause, the scatter falls to less than half and the equibiaxial stress comes within about 0.3% of the fit without noise.

## Run it

`data/public_dataset_work/whole` holds the images of `make_dataset.py`. The figure is `data/doubled_noise/doubled-noise.png`.

```sh
S="uv run --project scripts/stress_states scripts/dataset/noise_levels.py"
$S trial; $S dic --sets 1 2 3 4 5; $S fit --sigmas 4 --hold; $S report --noise
```
