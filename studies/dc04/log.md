# Log: the measured DC04 tests

> For agents. People: see [the page on this study](README.md).

Condensed on 2026-12-25 to the evidence for the present conclusions. The full text, with all tables of fits, is in commit `91db666`: `git show 91db666:studies/dc04/log.md`. Rules set before the fits, with later changes: [`protocol.md`](protocol.md), and [`fixed-fields.md`](fixed-fields.md) for the known material.

**Words.** *Total*: total SBVFs, fields and scales follow the parameters. *Fixed*: nine sensitivity fields of the isotropic material, computed once, never updated. *Planes*: the linear strain fit, sigma 2.65; *quadratic*: `--method quadratic`; *8 rows*: 8 rows removed at each loaded end after the fit of F. *Prepared*: F of the author's files (Gaussian of sigma 2, differences, trimmed); *raw*: our planes on the DIC displacements. "45" means the sound tests of that angle together, "30+45" both angles. Sound tests: all but DN-45-2, DN-30-3, DN-60-3, which bent and which the paper left out. Triples are values at 0/45/90 degrees to the rolling direction, stress in MPa at a plastic strain of 0.002. "8 / 8": starts of eight which end at the best minimum. **"Fails"**: an r-value below 0, a parameter on a bound, or no convergence. Material angle in the code is 90 minus the angle in the name: DN-30 has 60, DN-60 has 30.

**Data**: `data/dc04`, `data/dc04_w` (W, six tests), `data/dc04_double`. **DN-30-2 and DN-60-2 have an epipolar error of 4.8 and 4.7 pixels**, with the calibration used as measured. Hill48 with Ludwik hardening, E = 200000, nu = 0.3.

## Yld2000-2D and Hill48 on the notched tests, 2026-12-26

Issue 72. Own stereo DIC from the raw images, bending removed (order 3), linear strain fit, SBVFs. Settings, groups, expectations and later changes: last part of [`protocol.md`](protocol.md). *Half*: the parameters move half of the way at each update of the fields. *Second solution*: see below. `all`: the seven sound tests; `set1`, `set2`: no common test; `good`: epipolar error below 1 pixel.

**In short**

- **Yld2000-2D finds the peak of the stress at 45 degrees and higher r-values than Hill48**: r 2.00, 1.93, 2.53 against 1.22, 1.25, 1.32; dogbone 1.89, 1.38, 2.08.
- **r at 45 degrees is too high in all solutions with three angles**: 1.84 to 1.98 with SBVFs and the sign of the lean which we found, 2.3 to 2.6 with frozen ones, 2.1 to 2.5 with the law held, 2.2 with the other sign at 60.
- **r at 0 and 90 is not determined.** Three sets satisfy "fields and minimum agree": r at 0 is 2.0 to 2.4, at 90 1.8 to 2.5.
- **It predicts worse than Hill48**: the angle left out 4.4 to 8.0% against 2.1 to 5.1%, bulge -8.7% (second solutions -15 to -17%) against -5.2%.
- **The high r is in the strain beside the notches**, without a model. Cause unknown.

```sh
uv run --project scripts/dic scripts/dic/dc04_displacements.py measure --images data/dc04_images --output data/dc04_dic
uv run --project scripts/dic python studies/dc04/lean.py
studies/dc04/yld2000.sh                                      # all fits and second solutions
uv run --project scripts/dic python studies/dc04/report.py   # all tables
uv run --project scripts/dic python studies/dc04/notch_ratio.py
cargo run --release --example dc04_yld2000 -- weigh real all SET1 SET2 SET3
```

### Input

| | 30-1 | 30-2 | 30-3 | 45-1 | 45-2 | 45-3 | 45-4 | 60-1 | 60-2 | 60-3 |
|---|---|---|---|---|---|---|---|---|---|---|
| Epipolar error, pixels, calibration as measured | 0.67 | 4.89 | 0.91 | 3.98 | 3.72 | 0.73 | 0.71 | 0.49 | 4.76 | 0.97 |
| Lean | + | + | - | + assumed | + assumed | + by day | - | + by repeats | + by repeats | - by repeats |

30-3, 45-2 and 60-3 bent and are in no fit. The three tests with - are those of 25 June 2018.

**Against MatchID** (inside, away from edges): displacements differ by 0.17 to 0.50 um RMS, F11 and F22 by 31 to 173e-6; within 8 points of a free edge by 0.1 to 1.5e-3, the largest for 45-1.

### Fits of all angles together

Stress at 0.002, MPa. Errors against dogbone and bulge tests; bulge to a strain of 0.1, mean. Dogbone: 203.2, 219.5, 218.4 at 0.002 from a fit of each curve.

| Fit | Stress | Stress error, % | r | r error | Bulge, % | Converged, same, of 8 |
|---|---|---|---|---|---|---|
| Hill48 `all`, half and total | 202.5, 205.4, 206.0 | 2.7 | 1.22, 1.25, 1.32 | 0.59 | -5.2 | 8, 8 |
| Hill48 `set1` | 200.5, 204.2, 204.2 | 2.6 | 1.22, 1.23, 1.32 | 0.59 | -5.2 | 8, 8 |
| Hill48 `set2` | 206.4, 205.0, 209.5 | 3.7 | 1.19, 1.29, 1.27 | 0.62 | -4.9 | 8, 8 |
| Hill48 `all`, frozen | 188.1, 200.3, 189.6 | 2.9 | 1.38, 1.15, 1.43 | 0.50 | -5.7 | 8, 8 |
| **Yld2000-2D `all`, half** | 194.1, 206.7, 200.3 | 2.3 | 2.00, 1.93, 2.53 | 0.42 | -8.7 | 8, 7 |
| `set1` | 194.6, 206.0, 199.2 | 2.0 | 1.84, 1.94, 2.45 | 0.39 | -8.7 | 7, 7 |
| `set2` | 193.1, 206.7, 200.8 | 2.7 | 2.08, 1.94, 2.60 | 0.46 | -8.8 | 8, 8 |
| `good` | 192.1, 206.1, 200.7 | 2.5 | 2.19, 1.84, 2.74 | 0.50 | -7.6 | 7, 7 |
| 45-1 turned / 45-3 turned | 193.8, 206.8, 200.0 / 194.0, 206.8, 200.1 | 2.4 | 2.00, 1.93, 2.55 / 2.00, 1.92, 2.52 | 0.42 | -8.8 | 8, 8 |
| 60-1 and 60-2 turned | 195.5, 205.5, 199.3 | 2.3 | 1.90, 2.20, 1.39 | 0.61 | -14.2 | 7, 7 |
| `all`, frozen | 191.4, 202.4, 199.7 | 3.2 | 2.71, 2.43, 2.82 | 0.88 | -15.0 | 8, 8 |
| Law held at the dogbone, `all` | 195.7, 201.0, 193.1 | 2.8 | 1.80, 2.52, 2.79 | 0.77 | -15.2 | 8, 8 |
| Second solution, alpha 3 at 0.3, `all` | 186.5, 208.2, 199.2 | 4.6 | 2.38, 1.92, 2.06 | 0.42 | -15.3 | one start |
| Second solution, no limit, `all` | 188.5, 208.1, 195.7 | 4.6 | 1.99, 1.94, 1.83 | 0.36 | -16.9 | one start |
| MatchID, five tests | 186.0, 206.7, 198.5 | 4.7 | 2.39, 1.98, 2.09 | 0.45 | -16.1 | 6, 1 |
| ours, same tests, bending kept | 191.8, 204.9, 200.0 | 2.6 | 2.13, 1.94, 2.69 | 0.50 | -8.9 | 8, 7 |

By the words of the protocol, the main solution *gives both* (stress error 2.3 against 2.7, r error lower by 0.17 with a scatter of 0.07 between `set1` and `set2`). The second solutions do not: their stress error is larger. Force of `all` differs by less than 0.5 points between the models, so it does not tell them apart.

**Which DIC** decides which solution has the smallest SSR of a group: MatchID gives the one at the limit of alpha 3, from one start of six. The other five end inside. r at 45 does not depend on it.

### Prediction

RMS of the force, %, of the sound tests at the angle left out.

| | 45+60 to 30 | 30+60 to 45 | 30+45 to 60 |
|---|---|---|---|
| Hill48 | 5.1, 4.3 | 3.5, 2.1, 3.7 | 3.6, 3.4 |
| Yld2000-2D | 8.0, 7.6 | 5.2, 4.4, 4.5 | 5.8, 5.7 |
| Yld2000-2D, simulated | 5.5 | 1.9 | 2.7 |

Yld2000-2D from dogbone and bulge tests: 1.6 to 4.4%. Hill48 from the dogbones: 9 to 14%.

### Why the usual updates do not converge

With total SBVFs, `all`, `set1`, `set2` and `good` converge from no start in 500 evaluations. `cycle SET yld GROUP 1.0` holds the fields and fits: each fit ends in a few steps, but the update moves the minimum. `all` ends in a cycle of two minima which repeats exactly: SSR 0.2985, r 2.00, 1.78, 2.60 and SSR 0.8443, r 1.96, 2.13, 2.58. `set1` leaves the common point again after coming within 1.4%. So the point exists and the full step is too long. With half a step the same fits converge. Where both converge they agree within 0.05%.

`good` with full steps in `cycle` came to the solution at the limit of alpha 3, not to the main one: near the main one a full step can lead away.

### The second solution

Found by the MatchID displacements, then started on purpose (protocol, change 5). SSRs of different fields cannot be compared, so `weigh` uses common fields. Real `all`; sets 1 main, 2 at the limit, 3 without limit:

| Fields | Set 1 | Set 2 | Set 3 |
|---|---|---|---|
| SBVFs of set 1 | **0.471** | 0.561 | 0.599 |
| SBVFs of set 2 | 0.457 | 0.445 | **0.440** |
| SBVFs of set 3 | 0.433 | 0.419 | **0.405** |
| Frozen | 1.260 | **0.964** | 1.093 |

`good`, `set1` and `set2` show the same: with its own fields each side wins, by up to 40%, and frozen fields prefer set 2. **The tests do not decide.** On simulated data, the same start returns to the truth with the limit of 0.3 (three seeds) and, without it, for two of three seeds. Seed 1 ends at r 1.71, 1.51, 1.54, and there both kinds of fields prefer the set near the truth (0.0217 against 0.0373, frozen 0.121 against 0.338). So common fields reject the wrong set on simulated data, and on the real tests they do not.

### Simulated control

Yld2000-2D known: stress 195.7, 204.1, 198.6, r 1.91, 1.35, 2.05, biaxial 1.130. Three seeds of noise, 30+45+60.

| | Stress error, % | r | Bulge, % |
|---|---|---|---|
| Yld2000-2D | 0.3 | 1.81, 1.33 to 1.34, 2.00 to 2.04 | 0.0 to 0.1 |
| Hill48 | 1.9 to 2.1 | 1.13 to 1.14, 1.12, 1.23 | -6.0 |

Two angles do not determine Yld2000-2D (seed 1): r 1.61, 1.59, 1.50 from 30+45; 1.66, 1.55, 1.81 from 30+60; 1.17, 1.48, 1.88 from 45+60.

### r beside the notch

Plastic width strain over thickness strain within 1 mm of the notch, read with the simulated tests: shown = 0.342 + 0.517 r, rest up to 0.020 for six known values.

| | 30-1 | 30-2 | 30-3 | 45-1 | 45-2 | 45-3 | 45-4 | 60-1 | 60-2 | 60-3 |
|---|---|---|---|---|---|---|---|---|---|---|
| Our DIC | 1.77 | 1.72 | 1.61 | 1.84 | 1.68 | 1.90 | 1.55 | 1.89 | 1.66 | 1.61 |
| MatchID | 1.77 | | | 1.74 | | 1.89 | 1.47 | 1.88 | | |

Known set of the dogbone and bulge tests: 1.47, 1.35, 1.51 at 30, 45, 60. The excess does not depend on the strain between 2 and 12%. The known values lie between 1.11 and 1.51, so the real ones are read beyond that range.

### Against the expectations

Met: Hill48 r near 1.2 and stress within 3%; force alike in both models; the control; one angle is not enough. **Not met**: the bulge stress of Yld2000-2D is further from the test than that of Hill48. r at 0 and 90 rose by more than half of the gap in the main solution, but at 90 it passed the target, and the second solutions show that it is not determined.

### Limits

- One steel; two or three sound tests of an angle; three of seven with an epipolar error of 4 to 5 pixels.
- The lean at 60 degrees comes from repeats and the day of the test. r at 90 depends on it: 2.53 or 1.39.
- Second solutions were searched from one start only. There may be more.
- `half` is code of the study, not of `src/`.
- Not run: see protocol, change 6.

## Hill48 on ten measured DC04 tests, 2026-12-23

Issue 39. Prepared data, total fields, bending as measured, unless stated. Settings, error measures and what each source has seen were committed before the first fit.

**In short**

- **DN-45 alone reproduces the paper.** Curves within 2.5% RMS and r within 0.15, inside the tolerances set before (3%, 0.2).
- **Two angles predict the force of the third within 2 to 5%**, the dogbone parameters only within 7 to 15%, no better than an isotropic material (7 to 9%). The fit for one of the three left-out angles, 30, did not converge.
- **No source predicts the bulge test**, which none has seen. To a strain of 0.1, notched fits are 7 to 9% off (low), dogbone parameters 10% (high). From 0.1 to 0.3 the dogbone parameters are better, 5% against 8 to 10%.
- **No sound notched fit gives the measured r-values**: 1.2 to 1.5 at 0 degrees against 1.89, and 0.9 to 1.5 at 90 against 2.08. The paper found the same. With one Hill48 set the forces, the r-values and the bulge test do not go together.
- **DN-60 alone and 45+60 fail with total fields**, and the check of the material angle did not confirm it.

### Checks

- **New export of DN-45-3 against `data/dn45`**: Y0 172.6 and 172.2, K 539 and 530, n 0.517 and 0.511; F differs by up to 4.6e-3, because `data/dn45` was smoothed with a Gaussian window of 12 points, which shifts F by half a grid point, the new file with the centred window of 13. DN-45-1, DN-45-2 and DN-30-2 have the shifted window too.
- **Missed: the fits do not confirm the material angle.** Expected: the right angles give the smallest SSR. DN-30-1, DN-45-3 and DN-60-1 together have the *largest* with (60, 45, 30): 5.5e-2, against 3.1e-2 for (30, 45, 60). The measure was wrong: exchanging rolling and transverse direction gives the same material and still moves the SSR of total fields by 16 to 27%. With the same fixed fields for all cases (`lean`), all eight choices of sign lie within 6%. Alone, DN-60 prefers the right sign (SSR 20 to 31% lower), DN-30 the wrong one (6 to 12% lower).
- **What settles the angle**: its size is stored in the author's file of each test (`dataInfo.angle`), in the convention used here. Its sign, which way the rolling direction leans in the images, rests on the author's setup.
- Force and displacement are synchronous in all ten tests. For DN-30-3 the file starts at image 20, where Table 7 says 11.

### Fits

| Tests | Stress | r | Same minimum |
|---|---|---|---|
| DN-30-1 | 206, 196, 181 | 1.54, 1.08, 0.91 | 8 / 8 |
| DN-30-2 (4.8 px) | 205, 197, 185 | 1.43, 1.09, 0.95 | 8 / 8 |
| DN-45-1 | 197, 209, 199 | 1.30, 1.10, 1.36 | 8 / 8 |
| DN-45-3 | 194, 205, 194 | 1.35, 1.11, 1.33 | 8 / 8 |
| DN-45-4 | 200, 211, 199 | 1.34, 1.08, 1.32 | 8 / 8 |
| DN-60-1, **fails** | 91, 160, 213 | 0.39, 0.06, -3.26 | 3 / 8 |
| DN-60-1, next minimum | 182, 207, 213 | 0.92, 0.99, 1.84 | |
| DN-60-2 (4.7 px), **fails** | 84, 149, 224 | 0.31, -0.03, -2.74 | 3 / 8 |
| DN-60-2 (4.7 px), next minimum | 195, 213, 209 | 1.13, 1.07, 1.52 | |
| 30 | 205, 196, 183 | 1.50, 1.08, 0.94 | 8 / 8 |
| 45 | 193, 208, 196 | 1.32, 1.08, 1.42 | 8 / 8 |
| 60, **fails** | 84, 151, 217 | 0.34, -0.03, -2.69 | 8 / 8 |
| 30+45 | 200, 205, 196 | 1.33, 1.12, 1.21 | 8 / 8 |
| 30+60 | 196, 211, 202 | 1.25, 1.10, 1.42 | 8 / 8 |
| 45+60, **fails** | | | none converged |
| 30+45+60 | 203, 208, 208 | 1.16, 1.17, 1.27 | 8 / 8 |
| *Measured, dogbones* | 204, 221, 219 | 1.89, 1.38, 2.08 | |

- **DN-60 alone** ends in minima with negative r-values, which no metal has. A plausible one exists with 14 to 26% more SSR, but as fields and scales follow the parameters, the SSR does not decide between them.
- **45+60**: the eight starts stop at the limit of 500 evaluations at SSRs from 0.15 to 1.27, still changing.
- **Bent tests, alone**: DN-45-2 is like its repeats (r = 1.37, 1.01, 1.58); DN-30-3 and DN-60-3 fail. All ten tests together, and one test per angle (Sets 1 and 2 of the paper), agree with 30+45+60 within 5 MPa and 0.07 in r.
- **Uniform field**: unusable for this. Of 23 fits only DN-45-1 reaches one minimum from all starts, with r-values near 0. Yet Set 2 (DN-30-1, DN-45-1, DN-60-1) predicts the unseen forces within 1.1 to 3.2%, with r-values of -0.2. **A small force error therefore says little about anisotropy.**

### Against the paper

| Test | Difference of Y0, K, n, s22, s33, s12, % | Tension at 0/45/90, RMS % | r here - paper, 0/45/90 | Mean difference from dogbones, % (paper's values) |
|---|---|---|---|---|
| DN-45-1 | +0.1, -4.1, -6.7, -2.3, -2.4, -3.1 | 2.5, 1.2, 0.5 | +0.01, +0.02, -0.15 | 1.9 (2.4) |
| DN-45-3 | -1.0, +6.8, +1.4, -2.6, -2.1, -2.3 | 1.2, 0.8, 1.1 | +0.04, 0.00, -0.07 | 1.3 (1.2) |
| DN-45-4 | +1.3, +1.3, +4.7, +1.2, +2.0, +2.7 | 1.3, 0.2, 1.5 | +0.04, -0.02, +0.03 | 1.2 (1.3) |

- **The three fields chosen by hand** (equations 26 to 28) come close to the published sets for DN-45-1 and DN-45-3 (curves up to 12% off), but not for DN-45-4 (up to 94%), whose published s22 is exactly 100.0, which looks like the bound in the author's script.
- The last column applies one definition to both sets. The paper prints 2.7, 1.4 and 1.2%, over a range of strain it does not state.
- Table 5 is the only place with Hill48 parameters from notched tests. The paper's parameters for 30 and 60 degrees are of Yld2000-2D, so those fits have nothing to be compared with.

### Predictions

Error of the force of each sound notched test, RMS in %, mean error in brackets. **Bold: the test was in the fit.** A test fitted alone leaves 1.6 to 2.4%, so about 2% is the floor.

| Parameters from | DN-30-1 | DN-30-2 | DN-45-1 | DN-45-3 | DN-45-4 | DN-60-1 | DN-60-2 |
|---|---|---|---|---|---|---|---|
| Dogbones, yield stresses | 9.7 (+8.2) | 8.9 (+8.3) | 11.6 (+9.1) | 11.0 (+9.9) | 9.2 (+6.0) | 8.8 (+7.5) | 6.6 (+5.3) |
| Dogbones, Lankford | 11.9 (+10.4) | 11.1 (+10.4) | 14.7 (+12.3) | 14.1 (+12.9) | 12.0 (+8.9) | 10.8 (+9.6) | 8.4 (+7.2) |
| Dogbone at 0, isotropic | 6.9 (-5.7) | 6.6 (-3.7) | 7.3 (-7.3) | 6.6 (-5.6) | 8.1 (-7.3) | 9.0 (-7.7) | 9.2 (-7.1) |
| 45 | 2.6 (-0.8) | 3.5 (+1.0) | **1.9** | **1.6** | **2.4** | 3.2 (-1.9) | 3.7 (-1.7) |
| 30+45, leaves out 60 | **1.9** | **3.1** | **2.1** | **1.5** | **2.7** | 4.2 (-3.0) | 4.8 (-3.0) |
| 30+60, leaves out 45 | **1.9** | **3.2** | 2.7 (+0.9) | 2.5 (+2.2) | 2.0 (-0.1) | **1.7** | **2.3** |
| 45+60, leaves out 30, not converged | 5.4 (-4.1) | 5.0 (-1.9) | **1.9** | **1.8** | **2.2** | **1.8** | **2.2** |
| 30 | **1.7** | **2.6** | 4.3 (-4.2) | 3.7 (-2.9) | 5.5 (-5.1) | 9.7 (-8.4) | 10.1 (-8.2) |

Dogbone and bulge tests, model minus test. Unseen by every notched fit; the dogbone parameters were made from the dogbones, except where marked with *.

| Parameters from | Tension 0, RMS % (mean) | 45 | 90 | r - measured, 0/45/90 | Bulge to 0.1, RMS % (mean) | Bulge 0.1 to 0.3 | rb (measured 0.77) |
|---|---|---|---|---|---|---|---|
| Dogbones, yield stresses | 0.9 (+0.4) | 1.4 (-0.4) | 1.9 (-0.6) | 0.00*, +0.40*, -0.02 | 9.7* (+8.4) | 4.9* (+4.8) | 0.92* |
| Dogbones, Lankford | 0.9 (+0.4) | 10.3* (+10.1) | 2.0* (-0.8) | +0.01, -0.03, -0.03 | 9.7* (+8.4) | 4.9* (+4.8) | 0.93* |
| Dogbone at 0, isotropic | 0.9 (+0.4) | 5.0* (-4.8) | 2.8* (-2.2) | -0.89*, -0.38*, -1.08* | 15.6* (-15.0) | 18.9* (-18.9) | 1.00* |
| 45 | 3.1 (-3.1) | 1.3 (+0.1) | 4.1 (-3.8) | -0.56, -0.30, -0.65 | 9.4 (-8.4) | 10.3 (-10.2) | 0.93 |
| 30+45 | 2.5 (+2.4) | 1.5 (-0.3) | 3.4 (-2.9) | -0.55, -0.26, -0.87 | 8.9 (-7.8) | 10.4 (-10.3) | 1.11 |
| 30+60 | 0.8 (-0.3) | 2.6 (+2.2) | 1.9 (+0.4) | -0.64, -0.28, -0.65 | 7.3 (-6.0) | 8.2 (-8.1) | 0.88 |
| 30+45+60 | 2.9 (+2.8) | 1.2 (-0.2) | 3.2 (+2.7) | -0.73, -0.21, -0.81 | 7.9 (-6.4) | 9.7 (-9.7) | 0.91 |

- **30+60 predicts the dogbone curves within 0.8, 2.6 and 1.9%**, about as well as the parameters made from them. The yield stresses of the notched tests are right; their r-values are not.
- The Lankford set shows the conflict inside the dogbone data: it has the right r-values and is 10% high at 45 degrees.
- Hill48 ties the biaxial yield stress to the r-values, so it is high with the measured ones (s33 / Y0 = 1.23) and low with those of the notched tests (1.05 to 1.10). The model is the likely limit.
- The files do not say which axis of the bulge test is the rolling direction, which matters only for rb.

### From the raw displacements

With `raw` instead of `prepared` the yield stress moves by 1 to 2%, by 4% for Set 1, and r mostly rises, by up to 0.16. Every statement above holds, the failures of DN-60 and 45+60 included. Agreement with Table 5 stays within the tolerances (2.7% and 0.12), also at the steps of Table 7 (`table7`: 2.3% and 0.11). The grids of these stereo tests are curved, by up to 0.09 mm along a row; `displacement::cell_areas` refuses them, so the example computes the areas itself.

### Fields which stay fixed (second analysis)

Decided after the failures above, so not part of the main result.

- **All 23 fits reach one minimum from all eight starts**, none on a bound. DN-60 alone gives stresses of 189, 214, 200 and r = 1.22, 0.98, 1.60 (DN-60-1), and 189, 213, 204 and 1.13, 1.00, 1.62 (DN-60-2).
- The left-out angle is predicted within 2.8 and 3.5% (30, from 45+60), 2.5 to 3.7% (45) and 4.4 and 5.3% (60).
- DN-45 differs more from the paper than with total fields, with Y0 lower by 3 to 8%, and DN-30 alone is worse (r at 90 degrees 0.65 to 0.85). The bulge test and the r-values stay as wrong as before.

### Limits

- Differences of 2 to 3% between repeats of one angle set the scale for all of this. Residuals of several tests have no weights, and the tests have 24 to 47 steps.
- Total fields took 22 minutes for all 23 fits with 4 threads, fixed fields 2.3 minutes. Single runs.

```sh
uv run --project scripts/export_data python scripts/export_data/dc04.py data/dc04_processed data/dc04
cargo run --release --example dc04 -- export
cargo run --release --example dc04 -- angles
cargo run --release --example dc04 -- lean
cargo run --release --example dc04 -- fit prepared total      # also uniform, fixed
cargo run --release --example dc04 -- fit prepared manual DN-45-1 DN-45-3 DN-45-4
cargo run --release --example dc04 -- fit raw total
cargo run --release --example dc04 -- fit table7 total DN-45-1 DN-45-3 DN-45-4
cargo run --release --example dc04 -- report prepared         # also raw, table7: all tables
```

## DC04 again: the edge fit, and fixed fields with a known material

2026-12-23, issue 41.

### The quadratic at free edges on the real tests

`quadratic` against `raw`, all rows, total and fixed fields, three angles alone, in pairs and together:

- **The edge fit hardly matters here.** In converged fits yield stresses move by at most 1.0% and r by at most 0.05, less than the 2 to 3% between repeats.
- **Predictions of unseen data get neither better nor worse as a whole.** Forces: with total fields worse from 30 (by 0.4 and 0.6 points), within 0.12 points otherwise; with fixed fields between 0.14 points better and 0.30 worse. Dogbone curves move by up to 0.9 points either way, the bulge test by up to 0.5, mostly down.
- The failures stay: 60 alone ends at negative r-values with total fields, 45+60 converges from no start.
- 1.6 to 1.7% of the points have a missing neighbour, 12 to 13% lie within 8 points of a free edge. Where the window is cut, F changes by 476 to 1094e-6 RMS at the last step.
- No truth: this does not say which fit is right, only that the choice does not decide these results.

```sh
cargo run --release --example dc04 -- fit raw fixed 30 45 60 30+45 30+60 45+60 30+45+60          # 1 minute, 6 threads
cargo run --release --example dc04 -- fit quadratic total 30 45 60 30+45 30+60 45+60 30+45+60    # 8 minutes; also fixed
cargo run --release --example dc04 -- edges
```

### Fixed against total fields with a known material

Design and rule, committed before the first fit and not changed: [`fixed-fields.md`](fixed-fields.md). Two Hill48 materials (`notched` with r = 1.22, 1.23, 1.35, `dogbone` with 1.89, 1.38, 2.08) on the strain of DN-30-1, DN-45-3 and DN-60-1.

- **With the exact model nothing fails.** All 116 fits, total and fixed, exact and with noise, reach one true minimum from all eight starts, DN-60 alone and 45+60 included. With exact strain both kinds return the truth to 0.00% and 0.000.
- **So the failure of the real DN-60 with total fields does not come from the test, the fields or noise of this size.** Something in the real data does not fit the model: the material is not this Hill48, or the test is disturbed (bending, noise which is the same in all images).
- **Fixed fields are accurate, but scatter more on single tests.**

With noise (F: 60 to 61e-6 RMS between steps, as measured; three seeds), by the rule (limit 1.5 times the mean error of total fields):

| | Mean stress error, total → fixed, % | Mean r error | Ratios | Result |
|---|---|---|---|---|
| Single tests | 0.188 → 0.306 | 0.0106 → 0.0187 | 1.63, 1.76 | total stay; fixed as a check |
| Pairs | 0.167 → 0.177 | 0.0077 → 0.0101 | 1.06, 1.31 | fixed may replace total |
| All three | 0.178 → 0.233 | 0.0093 → 0.0122 | 1.31, 1.31 | fixed may replace total |

The worst single seed is 0.29% (total) and 0.74% (fixed, DN-60).

**Wrong sign of the angle** (DN-60 leans the other way than assumed) does not reproduce the failure either: every fit has one minimum with positive r-values, none on a bound. DN-60 alone is then 4.4% (`notched`) and 17.7% (`dogbone`) off in stress with total fields, 4.1 and 11.3% with fixed ones; 30+45+60 0.3 to 2.4%. So a wrong sign would give plausible, wrong parameters without a warning.

**For the real tests**: the two kinds differ here by a few tenths of a percent, but on the real tests by 5% at 0 degrees for 30+45+60 and by up to 11% for 30 alone (`raw`). Noise does not explain that. **The distance between the two kinds of fields is a check of the model.** The accuracy shown here does not carry over: fixed fields give the real DN-60 one plausible minimum, not a verified one.

**Limits.** The borrowed strain is not in equilibrium with the material (repeated in equilibrium, with the same answer for DN-60: [log of the simulated tests](../anisotropy_fe/log.md#hill48-in-equilibrium-fe-tests-of-the-deep-notched-specimen)). No smoothing bias, no noise of the force, none common to all images.

```sh
cargo run --release --example dc04 -- truth exact    # 2.4 minutes with 6 threads; also noise (6.9), sign (2.4)
```

## Bending removed

Issue 42, 2026-12-24, prepared data: [`bending.md`](../../docs/agents/records/bending.md). In short: the opposite sign fits worse in all six tests, so the correction is real. DN-60-1 alone then reaches one plausible minimum with total fields at every order from 2 to 6, DN-60-2 with orders 4 and 5 only. 45+60 is not rescued, and the angles still disagree (order 4: r = 1.67, 1.02, 1.00 from DN-30-1, 0.92, 1.02, 1.65 from DN-60-1). From raw displacements see [below](#order-of-the-bending-polynomial-on-the-real-tests).

## Edges on the real tests

2026-12-24, issue 37. Question: do real data support `--method quadratic --ends 8` with total fields as the default? Criteria: second part of [`protocol.md`](protocol.md), committed before the first fit. F from raw displacements; rows are removed after the fit of F and after bending.

**Not supported.** It fails three of the criteria:

- **Images of the first specimen**: worse than the default on one of three sets, 0.61 against 0.55% ([table](../../docs/agents/records/edges-by-kind.md#images-of-the-first-specimen-with-known-parameters)).
- **Sound fits are lost.** As measured, DN-30-2 and DN-45-4 end at false minima once rows are removed (1 and 2 of 8 starts, but with the smallest SSR); with bending removed, so do the DN-60 tests together. Planes lose the same ones, so it is the rows, not the quadratic.
- **Repeats do not agree better.** DN-45-1 and -3 go from 2.04 to 4.19% apart; with bending removed the mean over 30 and 45 degrees rises from 1.57 to 1.91% in stress and from 0.088 to 0.109 in r.
- Passed: the force of unseen tests stays within 0.1 points (single angles sound with both).

**Fits with planes and all rows**, the default strain fit (stress; r; starts of 8 at the best minimum). Order 3 is the default for bending.

| Tests, total fields | Bending as measured | Bending removed, order 3 |
|---|---|---|
| DN-30-1 | 203.2, 194.1, 181.7; 1.58, 1.16, 0.99; 8 | 205.5, 196.5, 183.6; 1.59, 1.16, 0.99; 8 |
| DN-30-2 (4.8 px) | 205.5, 193.7, 183.7; 1.45, 1.13, 0.92; 8 | 206.8, 195.3, 185.1; 1.46, 1.13, 0.93; 8 |
| DN-45-1 | 197.6, 206.9, 198.5; 1.36, 1.19, 1.39; 8 | no W |
| DN-45-3 | 194.2, 201.3, 193.1; 1.39, 1.21, 1.36; 8 | 193.9, 203.1, 194.0; 1.39, 1.19, 1.40; 8 |
| DN-45-4 | 197.5, 206.7, 197.3; 1.36, 1.16, 1.36; 8 | 199.4, 209.8, 199.2; 1.38, 1.15, 1.37; 8 |
| DN-60-1 | 83.5, 149.9, 213.7; 0.35, -0.00, -2.68; 3 **fails** | 107.9, 171.2, 219.1; 0.44, 0.27, -5.90; 2 **fails** |
| DN-60-2 (4.7 px) | 85.0, 145.2, 233.3; 0.28, 0.00, -2.95; 3 **fails** | 84.0, 150.5, 216.4; 0.34, -0.01, -2.69; 1 **fails** |
| 30 | 203.1, 193.0, 180.5; 1.56, 1.14, 0.96; 8 | 204.8, 195.0, 182.0; 1.57, 1.14, 0.96; 8 |
| 45 (removed: -3, -4) | 195.0, 204.7, 196.0; 1.37, 1.18, 1.40; 8 | 195.2, 206.6, 196.0; 1.39, 1.16, 1.41; 8 |
| 60 | 83.9, 146.5, 224.7; 0.31, -0.00, -2.76; 8 **fails** | 177.2, 203.8, 213.3; 0.89, 1.02, 2.05; 6 |
| all angles (seven; removed: six) | 199.9, 204.6, 204.5; 1.22, 1.23, 1.35; 8 | 201.2, 206.8, 205.7; 1.23, 1.22, 1.35; 8 |

| Tests, fixed fields | Bending as measured | Bending removed, order 3 |
|---|---|---|
| DN-30-1 | 205.7, 177.3, 176.1; 1.51, 1.33, 0.82; 8 | 198.3, 187.0, 178.7; 1.55, 1.23, 1.00; 8 |
| DN-30-2 (4.8 px) | 223.1, 171.7, 178.9; 1.34, 1.39, 0.61; 8 | 218.0, 178.6, 184.1; 1.34, 1.37, 0.72; 8 |
| DN-45-1 | 188.8, 205.6, 189.3; 1.44, 1.09, 1.45; 8 | no W |
| DN-45-3 | 176.2, 198.1, 177.3; 1.50, 1.04, 1.54; 8 | 180.3, 200.0, 183.2; 1.43, 1.08, 1.54; 8 |
| DN-45-4 | 184.5, 203.8, 186.1; 1.43, 1.06, 1.49; 8 | 183.3, 203.6, 184.6; 1.45, 1.05, 1.50; 8 |
| DN-60-1 | 181.7, 208.0, 195.1; 1.25, 1.03, 1.74; 8 | 184.7, 209.1, 197.7; 1.23, 1.04, 1.69; 8 |
| DN-60-2 (4.7 px) | 183.7, 208.5, 200.7; 1.13, 1.01, 1.68; 0 **fails** | 185.0, 211.0, 201.5; 1.15, 1.00, 1.70; 8 |
| 30 | 212.1, 172.6, 173.2; 1.52, 1.35, 0.71; 8 | 206.6, 180.5, 176.9; 1.53, 1.29, 0.83; 8 |
| 45 (removed: -3, -4) | 183.3, 202.6, 184.4; 1.45, 1.06, 1.49; 8 | 182.5, 202.1, 183.7; 1.46, 1.06, 1.50; 8 |
| 60 | 181.8, 207.5, 196.9; 1.20, 1.02, 1.73; 8 | 184.6, 209.5, 199.2; 1.20, 1.03, 1.70; 8 |
| all angles (seven; removed: six) | 190.1, 200.5, 191.4; 1.36, 1.17, 1.40; 8 | 191.0, 201.4, 191.2; 1.38, 1.16, 1.39; 8 |

Distance between repeats with planes, all rows, stress in % / r:

| Repeats | Total, as measured | Total, removed | Fixed, as measured | Fixed, removed |
|---|---|---|---|---|
| DN-30-1, DN-30-2 | 1.47 / 0.135 | 1.54 / 0.133 | 7.35 / 0.208 | 9.05 / 0.282 |
| DN-45-1, DN-45-3 | 2.04 / 0.035 | | 2.59 / 0.090 | |
| DN-45-1, DN-45-4 | 2.25 / 0.037 | | 2.03 / 0.034 | |
| DN-45-3, DN-45-4 | 1.51 / 0.045 | 1.61 / 0.042 | 2.12 / 0.070 | 0.90 / 0.043 |
| DN-60-1, DN-60-2 | one fails | both fail | one fails | 1.56 / 0.080 |

- **Removing rows moves some tests more than repeats differ**: DN-45-3 by 3.1 to 3.5% with total and 3.8 to 4.6% with fixed fields. The quadratic alone moves nothing by more than 1.3%. On synthetic tests of this kind rows hardly matter, so the ends of the real tests differ from the model in something. What it is was not looked for.
- **What decides with total fields is which minimum has the smaller SSR**, and small changes flip it. In the lost fits the good minimum is still there with planes, as the next one (DN-45-4: SSR 0.0117 against 0.0083). As fields and scales follow the parameters, these SSRs do not rank them.
- **Quadratics with all rows** and bending removed bring back DN-60-1 (8 of 8; r = 0.89, 1.03, 2.07) and DN-60-2 (7 of 8; 0.97, 1.07, 1.78), but not both together. Not one of the questions, and seen afterwards.
- Fixed fields converge to one minimum in every case but `raw` DN-60-2, where no start converges.

## Order of the bending polynomial on the real tests

2026-12-24, issue 37, raw displacements, 8 rows removed. Question: are orders 2, 3 and 4 equal within the scatter of repeats?

- **Orders 2 and 3 are the same**: at most 0.16% and 0.005, against a scatter of repeats of 1.4 to 8.5%. With all rows at most 0.52% and 0.032 (DN-60 together, total fields).
- **Order 4 is another result**: up to 3.2% with total and 8.0% with fixed fields, beyond the scatter of repeats at 30 degrees (total), and at 60 degrees and DN-45-3 (fixed). With all tests together it is within 1.1%.
- **So by the rule set beforehand order 2 is not proposed**, since it does not equal order 4 everywhere. Between 2 and 3 nothing speaks for either, and the default of 3 can stay.
- **Which of 3 and 4 is right stays open.** With fixed fields orders 2 and 3 fit better in five of six tests (planes; SSR lower by 8 to 22%, DN-60-2 equal). Order 4 predicts the unseen forces better from DN-30 (7.2 against 10.0%) and worse from DN-60 (6.1 against 3.9%).
- Removed rows take 17 to 24% off the largest bending strain of order 4 within 1 mm of the outline (604 to 1030e-6 with all rows, 501 to 816e-6 without), not half as expected.

**DN-60-1 with total fields, raw displacements** (starts at the best minimum):

| Order | Planes | Planes, 8 rows | Quadratic | Quadratic, 8 rows |
|---|---|---|---|---|
| 2 | fails (2 / 8) | r = 0.88, 1.01, 2.15 (5 / 8) | 0.89, 1.03, 2.08 (7 / 8) | fails (1 / 8) |
| **3** | **fails (2 / 8)** | fails (1 / 8) | 0.89, 1.03, 2.07 (8 / 8) | fails (2 / 8) |
| 4 | 0.90, 1.09, 1.78 (8 / 8) | 0.88, 1.04, 1.98 (8 / 8) | 0.86, 1.07, 1.89 (8 / 8) | 0.85, 1.03, 2.07 (8 / 8) |

- **`fit raw+3 total DN-60-1`, with the default strain fit and order, does not recover**: Y0 = 102.9, r = 0.44, 0.27, -5.90. The good minimum is the next one (SSR 0.0045 against 0.0038). Only order 4 finds it with every method. DN-60-2 recovers with no order once rows are removed.
- With fixed fields every order gives DN-60-1 one plausible minimum.

## Load steps of the real tests

2026-12-24, issue 45. Question: are the 34 to 39 steps (24 for DN-30-2 and DN-60-2, up to 47) enough? Planes, all rows, bending as measured and removed with order 3. **Path error**: the same residuals with the stress integrated through the doubled steps. Range over the sound fits, stress in %, largest r in brackets:

| | Every second step left out | One more image between any two | Path error |
|---|---|---|---|
| Total | 0.15 to 1.30 (0.053); DN-45-4 and 60 turn false | 0.11 to 1.04 (0.045); DN-30-2, 30 and 60 turn false | 0.20 to 0.59 (0.027) |
| Fixed | 0.14 to 1.16 (0.029) | 0.19 to 1.45 (0.040) | 0.19 to 1.48 (0.040) |

- **The rule is not met**: 5 of 38 sound fits pass (0.35%, 0.035). Halves move the others by up to 1.3% and 0.053, and turn DN-45-4 and the DN-60 tests together into false minima. All tests have more than 10 steps.
- **The path error is larger than expected** (below 0.1%): 0.2 to 0.6% with total fields and up to 1.5% with fixed ones, against 0.02% for as many steps on a synthetic test. 13 of 38 fits are below the limits.
- **The looser criterion fails as well**, path error and change by doubling below half of the scatter of repeats: at 45 degrees in r (DN-45-4: 0.038 to 0.045 by doubling), and because doubling turns DN-30-2 and both DN-30 tests together into false minima.
- **So it is not shown that 34 to 39 steps are enough within 0.35%.** Doubling moves sound fits by 0.1 to 1.5%, mostly less than repeats differ (1.5 to 2.3% with total fields), and does not bring repeats closer. Nothing here shows that more steps would be better either.
- **Much of it depends on the single image**: with images one or two later between the steps the path error is of the same size but often not the same (DN-60-1, fixed: 0.23 and 2.44%). Yet both choices raise the stress at 0.002 at 45 degrees, in 33 of 36 fits, by up to 1.6%. Noise added along the path would do that, and so would a path which is not straight. They were not separated.

## Limits of the last three sections

- No truth. Two or three repeats an angle, and at 30 and 60 degrees one of the two has the poor calibration. Hill48 is known not to describe all angles.
- "Fails" is a judgement by plausible r-values. A sound fit is not a verified one.

```sh
uv run --project scripts/export_data python scripts/export_data/dc04.py --double data/dc04_processed data/dc04_double DN-30-1 DN-30-2 DN-45-1 DN-45-3 DN-45-4 DN-60-1 DN-60-2
cargo run --release --example dc04 -- fit quadratic:ends8 total DN-30-1 DN-30-2 DN-45-1 DN-45-3 DN-45-4 DN-60-1 DN-60-2 30 45 60 30+45+60
cargo run --release --example dc04 -- fit raw+3:ends8 fixed DN-30-1 DN-30-2 DN-45-3 DN-45-4 DN-60-1 DN-60-2 30 45w 60 30+45+60good 30+45+60w    # also +2, +4, quadratic, total
cargo run --release --example dc04 -- fit raw:even total ...                  # also raw:odd, raw:double, raw+3:...
cargo run --release --example dc04 -- compare raw raw:ends8 quadratic quadratic:ends8    # tables of stored fits; the first is the reference
cargo run --release --example dc04 -- path raw total                          # needs the stored fits of raw
cargo run --release --example dc04 -- orders 8
```
