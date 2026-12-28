# Log: the measured DC04 tests

> For agents. People: see [the page on this study](README.md).

**r read beside the notch is evidence only**: the author decided on 2026-12-27 to leave it out of README, slides and video, since DIC cannot resolve strain there. Judge on the whole field.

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

## Forward check of r at 45 degrees, 2026-12-26

Issue 73, inside the branch of 72. The sheet between two cuts at y = ±15 mm, moved as measured (Ux, Uy, Uz, slopes), free elsewhere; photographs deformed by the model, same DIC and strain fit as the test. Rules, regions, stop rule and later changes: last part of [`protocol.md`](protocol.md). Predicted less measured, microstrain, 11 (width) / 22 / 12, last load step.

**In short**

- **The control separates the two r-values**: the wrong set misses the width strain in the middle by 13 times as much as the true one, near the notches by about 40 times.
- **On the real tests no set comes near the noise, and the measured width strain lies between the dogbone set (r 1.35) and the notched fit (r 1.93)**: place 0.38 (middle) and 0.52 (near) for DN-45-3, 0.32 and 0.29 for DN-45-4, where 0 is the dogbone set and 1 the notched fit.
- **DN-45-4 is nearer to the dogbone set, DN-45-3 does not decide.** Neither test reaches the notched fit.
- The force does not separate the sets.

```sh
studies/dc04/forward.sh          # flat, control, real; or one of them
uv run --project scripts/dic --with gmsh python studies/dc04/forward.py run DN-45-3:dogbone:turned
uv run --project scripts/dic --with gmsh python studies/dc04/forward.py report
```

Time, desktop (Ryzen 9 7950X): FE of a forward run 14 to 22 minutes with 4 threads and seven at once, 7 minutes for 968 elements alone. Extra measures and trials below: scripts in `data/dc04_forward/scripts` (local).

### Flat test, and the mesh

1.5 mm of pull at 45 degrees. Last step, RMS, middle of the sheet.

| | Force, % | Middle | Near the notches |
|---|---|---|---|
| Solids less plane stress (CPS8R), dogbone set | 0.01 | 50 / 182 / 27 | 371 / 214 / 56 |
| The same, Hill48 | 0.00 | 29 / 142 / 22 | 148 / 185 / 47 |
| Elements 1.4 and 0.45 mm less 0.9 and 0.28 mm, dogbone set | 0.00 | 21 / 41 / 14 | 46 / 48 / 25 |

`S8R` of CalculiX did not get through the last load step with the measured motion: residual forces of 0.1 N at nodes beside the cuts which iterations did not remove, increments down to 0.001 of a load step. One layer of `C3D20R`, written directly, did.

### Cuts and images

- Polynomials on the cuts miss Ux, Uy by 0.24 um RMS and Uz by 2.0 um (DN-45-3); noise of the fitted values 0.02 and 0.12 um, so nothing is smoothed in time.
- **DIC of the deformed photographs returns the FE strain** with 61 / 55 / 36 RMS in the middle and 99 / 63 / 47 near the notches at the last step, mean at most 22. Noise of an unloaded pair: 59 / 50 / 36 and 120 / 62 / 47 (DN-45-4: 80 / 65 / 48 and 118 / 81 / 63).
- **Bending of the simulated tests**: one grip 0.3 mm out of line. Half of the thickness times the curvature along the pull at load steps 15, 21, 27, 33, 39: 264, 342, 350, 475, 801; DN-45-3 264, 356, 331, 374, 631; DN-45-4 100, 113, 150, 285 and 644 at the last. Most of it at the end is thinning: without the offset 76, 144, 243, 452, 796.
- Elongation between the cuts from DIC is 0.7 um of 1.37 mm too large, half from Uy and half from the slope of Uz. It explains the mean of +154 in strain 22 below, the same for all sets.

### Control

| Simulated test | Set | Middle, RMS | Middle, mean | Near, RMS | Near, mean | Force, RMS % |
|---|---|---|---|---|---|---|
| dogbone set | dogbone, exact cuts | 53 / 53 / 34 | -10 / -7 / 2 | 126 / 70 / 55 | -19 / -10 / -3 | 0.0 |
| | dogbone | **99** / 176 / 38 | -82 / 154 / 4 | 157 / 159 / 65 | -80 / 86 / -22 | 1.6 |
| | identified from noisy tests | 99 / 99 / 64 | 60 / 59 / 25 | 349 / 138 / 280 | 262 / -10 / -92 | 1.6 |
| | notched | **1289** / 906 / 241 | 36 / -418 / 50 | 6467 / 1809 / 1970 | -5916 / 977 / 262 | 2.0 |
| | Hill48 | 3151 / 567 / 499 | -3110 / -427 / -26 | 1588 / 2248 / 1265 | 1026 / -1106 / 8 | 1.9 |
| notched set | notched | **103** / 177 / 39 | -88 / 154 / 5 | 161 / 155 / 67 | -79 / 84 / -26 | 1.7 |
| | dogbone | **1238** / 845 / 257 | -116 / 406 / -41 | 6272 / 1824 / 2005 | 5747 / -979 / -297 | 2.0 |

Stop rule: 13 and 12 times, 2 needed. Place of the measured width strain, middle and near: 0.00, -0.02 and 1.00, 0.98.

**The reading beside the notch holds for r = 1.93 with a small error**: shown 1.401, which the line 0.342 + 0.517 r reads as 2.05. So readings of the seven tests above 1.5 are too high by up to about 0.1.

### Real tests

**DN-45-3**, load step 39, force 11821 N. Measured beside the notch: 1.323.

| Set | Middle: RMS 11 / 22 / 12 | Mean 11 / 22 / 12 | Near the notches: RMS 11 / 22 / 12 | Mean 11 / 22 / 12 | Force, RMS % (mean) | Beside the notch |
|---|---|---|---|---|---|---|
| dogbone and bulge, r 1.35 | 1535 / 1071 / 624 | 1278 / 596 / 445 | 3873 / 953 / 1139 | 3397 / -73 / 243 | 1.5 (+0.7) | 1.044 |
| notched fit, r 1.93 | 1685 / 737 / 647 | 1436 / -121 / 494 | 3652 / 2002 / 1992 | -2982 / 814 / 563 | 2.3 (+1.8) | 1.406 |
| second-limit | 3124 / 1667 / 932 | 2820 / -1258 / 618 | 3464 / 2942 / 3677 | -2621 / 661 / 2252 | 2.3 (+1.7) | 1.382 |
| second-free | 3189 / 2103 / 1116 | 2786 / -1554 / 854 | 3753 / 3118 / 3915 | -2073 / 677 / 2386 | 2.3 (+1.7) | 1.394 |
| hill | 2148 / 781 / 567 | -1953 / -280 / 413 | 5331 / 2767 / 2255 | 4691 / -1486 / 325 | 2.0 (+1.4) | 1.033 |

**DN-45-4**, load step 47, force 11941 N. Measured beside the notch: 1.144.

| Set | Middle: RMS 11 / 22 / 12 | Mean 11 / 22 / 12 | Near the notches: RMS 11 / 22 / 12 | Mean 11 / 22 / 12 | Force, RMS % (mean) | Beside the notch |
|---|---|---|---|---|---|---|
| dogbone and bulge, r 1.35 | 1080 / 1420 / 370 | 790 / 1039 / 88 | 2553 / 1642 / 1223 | 2117 / 157 / -460 | 2.9 (-1.5) | 1.042 |
| notched fit, r 1.93 | 1396 / 813 / 420 | 933 / 238 / 42 | 5295 / 2845 / 2107 | -4474 / 1027 / -790 | 2.8 (-0.3) | 1.404 |
| second-limit | 2816 / 1395 / 672 | 2356 / -951 / -82 | 4984 / 3685 / 3946 | -4152 / 879 / -2558 | 2.9 (-0.3) | 1.381 |
| second-free | 2904 / 1742 / 772 | 2305 / -1240 / -331 | 5064 / 3792 / 4175 | -3594 / 889 / -2688 | 2.9 (-0.3) | 1.393 |
| hill | 2684 / 779 / 519 | -2546 / 32 / 140 | 4127 / 3384 / 2429 | 3508 / -1394 / -436 | 2.8 (-0.6) | 1.031 |

Width strain, place between the dogbone set (0) and the notched set (1), at load steps 15, 20, 25, 30, 35, 39: DN-45-3 middle 0.55, 0.57, 0.55, 0.35, 0.36, 0.38; near 0.43, 0.63, 0.65, 0.62, 0.57, 0.52. DN-45-4 at 30, 35, 40, 45, 47: middle 0.45, 0.29, 0.28, 0.30, 0.32; near 0.28, 0.38, 0.35, 0.30, 0.29. Earlier steps have too little strain. Beside the notch: 0.77 and 0.28. **As an r-value**, if r alone made the difference: 1.57 to 1.65 (beside the notch 1.80) for DN-45-3, 1.52 to 1.54 for DN-45-4. The sets differ in more than r, so this is no measurement of r.

- **An error which both sets share**: predicted contraction too small between the centre and the notches, mean +790 to +1440 in the middle region. In the centre the dogbone set is right in both tests, at the notch edge the real strain lies between. Cause unknown; candidates: the yield surface near plane strain, the hardening law, the shape before loading (absent in both). None was tested.
- Mean width strain over the whole ligament, last step: DN-45-3 measured -2.87%, dogbone -2.66, notched -2.84. DN-45-4 -2.89, -2.77, -2.96.
- **Local scatter of the real strain** (less a Gaussian of 8 points): 425 and 423 RMS in the middle, 51 in the simulated test. So about 400 of the remaining difference is a pattern which no homogeneous model has.
- FE lengths are the measured ones (44.71 and 44.88 mm wide); the force is scaled to 45 mm, as the solver assumes.
- **Lean of DN-45-3 turned to the other side** (protocol, change 5): place 0.36 and 0.50, width strain near the notches 4004 and 3987 instead of 3873 and 3652. The result does not depend on it.
- **The second solutions of the notched fit miss the width strain in the middle by 1.9 to 2.1 times as much as the main one**, in both tests (3124, 3189 against 1685; 2816, 2904 against 1396), with too little contraction. Fields of the fits did not decide between the three sets; this speaks for the main one, at 45 degrees only.

### Dogbones: facts from the files of the author

Checked by the coordinator. r is from DIC: mean strain of the gauge region, slope of width over length plastic strain from 8 to 12%. Calculated again from the displacements of 2018 for ten dogbones: 0 degrees 1.92, 1.92, 1.92; 45 degrees 1.31, 1.32, 1.53, 1.36; 90 degrees 2.06, 2.14, 2.15. Nearly constant from 2 to 12%. Strain rate by the times of the images: dogbones 2e-4 /s below about 3%, then 9e-4; notch edge mostly 1e-4 to 1e-3, centre up to 1.1e-3. **So rate, strain level and a strain gauge are unlikely causes.**

### Against the expectations

Met: force of shell and plane stress; width strain of the true material below 150; the two r-values differ by about 1000 in the middle and several times that near the notches; no set reaches the noise of the real tests; force of the sets within 3%. **Not met**: solids against plane stress in 22 is 142 to 182, not below 100; exact and DIC cuts differ by 161 in the mean of 22, not below 100; **Hill48 is further from the dogbone set in the middle than the notched fit is** (3151 against 1289) although its r at 45 is similar, so the width strain in the middle depends on more than r at 45. The two tests do not prefer opposite sets: one is between, one nearer to the dogbone set.

### Limits

- Two tests of one angle. DN-45-1 (calibration 4 pixels, lean unknown), 30 and 60 degrees were not run.
- The shape before loading, 0.013 to 0.016 mm RMS, is not in the model.
- Why SBVFs give 1.93 from tests whose strain lies below it is open: on simulated tests the same fits give the true r.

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

## Constraint by the bulge test, and difference maps (2026-12-27)

As in the paper of 2020: `alpha 3` and `alpha 6` are solved so that Yld2000-2D has the equibiaxial stress ratio 1.130 and strain ratio 0.77 exactly (`Bulged` in `yld2000.rs`). `bulgelaw`: the law is also held at the dogbone curve at 0 degrees, as in the paper. SBVFs with half updates; every fit: 8 of 8 starts, the same end. Difference: equation 30 of the paper against the dogbone and bulge set at 4.4% plastic strain, azimuth and elevation 0 to 90 degrees.

```sh
target/release/examples/dc04_yld2000 check-bulge real set1
target/release/examples/dc04_yld2000 fit real bulgelaw half set1 set2 all    # and bulge; sim1 30+45+60
uv run --project scripts/overview python studies/dc04/polar.py
```

| Fit | r at 0, 45, 90 | Difference, mean / largest, % | SSR, own fields |
|---|---|---|---|
| set 1 | 1.84, 1.94, 2.45 | 2.7 / 7.3 | 0.168 |
| set 1, bulge | 2.00, 1.78, 2.42 | | 0.181 |
| set 1, law held | 1.74, 2.16, 2.81 | | 0.320 |
| **set 1, bulge and law held** | 1.78, 1.63, 2.00 | 0.7 / 1.4 | 0.483 |
| **set 2, bulge and law held** | 1.88, 1.68, 2.04 | 1.2 / 1.9 | 0.722 |
| all, bulge and law held | 1.86, 1.64, 2.04 | | 1.450 |
| simulated (truth 1.91, 1.35, 2.05), bulge and law held | 1.84, 1.32, 2.01 | | 0.214 |
| paper, set 1 | 2.37, 1.86, 2.60 | 1.8 / 6.2 | |
| paper, set 1 and bulge | 1.99, 1.50, 1.96 | 0.3 / 1.4 | |
| paper, set 2 and bulge | 1.83, 1.49, 1.81 | 0.4 / 1.0 | |

- Without the bulge test, the paper and this program agree: r at 45 is 1.86 and 1.94, the equibiaxial stress 6.2 and 6.7% too low.
- With it, r at 45 falls to 1.63 and 1.68. The paper has 1.50 and 1.49, the dogbones 1.38. The next section explains the difference from the paper; the one from the dogbones stays open.
- The flow curve at 0 degrees and the bulge point are inputs here, so agreement there is no result.
- Started from the paper's parameters of set 1, set 1 and bulge, or the reference, the fits without bulge test end where the other starts end.

**Bending of one layer of solids** (`data/dc04_forward/scripts/layers.py`, DN-45-3, dogbone set, coarse mesh, last load step): three layers less one 36, 39, 29 microstrain RMS in 11, 22, 12, the force within 0.001%. Without any bending: 165, 81, 72.

## Strain calculation as in the paper (2026-12-27)

Why does the paper have r at 45 of 1.50 and not 1.63? One change at a time, all with bulge test and law held (`bulgelaw half`), every fit 8 of 8 starts at the same end. Set 3 is DN-30-2, DN-45-4 and DN-60-1, for which the author's strain of 2018 still exists.

```sh
uv run --project scripts/dic python studies/dc04/like_paper.py DN-30-2 DN-45-3 DN-60-2    # and the others
target/release/examples/dc04_yld2000 fit dc04_like/gauss bulgelaw half DN-30-2+DN-45-3+DN-60-2
DC04_SIGMA=2 target/release/examples/dc04_yld2000 fit real bulgelaw half set1 set2
DC04_SOURCE=data/yld2000_dn/dic1 DC04_LIKE=data/dc04_like_sim1 uv run --project scripts/dic python studies/dc04/like_paper.py 30 45 60
target/release/examples/dc04_yld2000 fit dc04_like_sim1/gauss bulgelaw half 30+45+60
```

r at 0, 45, 90:

| Input | Set 1 | Set 2 | Set 3 | Simulated (truth 1.91, 1.35, 2.05) |
|---|---|---|---|---|
| own DIC, plane fit, sigma 2.65 | 1.78, 1.63, 2.00 | 1.88, 1.68, 2.04 | 1.91, 1.59, 2.11 | 1.84, 1.32, 2.01 |
| the same, sigma 2 | 1.81, 1.64, 2.01 | 1.89, 1.70, 2.04 | | 1.88, 1.33, 2.05 |
| the same, bending kept | | 1.90, 1.68, 2.06 | | |
| MatchID displacements, plane fit | | 2.01, 1.63, 2.18 | | |
| load steps of the author's fit | | | 1.88, 1.61, 2.08 | |
| **own DIC, strain as in the paper** | 1.63, 1.52, 1.79 | 1.78, 1.54, 1.91 | 1.79, 1.47, 1.99 | 1.72, 1.22, 1.91 |
| the author's strain of 2018 | | | 2.09, 1.47, 2.16 | |
| the paper | 1.99, 1.50, 1.96 | 1.83, 1.49, 1.81 | | |

"Strain as in the paper": Gaussian of sigma 2 on 13 x 13 points, normalised at edges, then central differences, and extrapolation at the edge. No smoothing in time.

- The strain calculation lowers r at 45 by 0.11 to 0.14 in the real tests, to within 0.05 of the paper. The DIC program, the subset, the load steps, the width of the filter and the bending change it by 0.05 or less.
- It is the edge. More than 7 points inside, the two strains differ by about 0.2 to 0.3 thousandths RMS; in the outer row of DN-45-3 by 23 thousandths in the 11 component, of a mean of 26. A normalised Gaussian is a mean, which pulls the displacement at an edge inwards; a plane fit follows the slope.
- In the simulated tests the same change moves r at 45 from 1.32 to 1.22, away from the true 1.35. So the paper's lower value is, at least in part, an error of the edges, and the plane fit stays.
- r at 0 and 90 does not agree with the paper equally well (set 1: 1.63 and 1.79 against 1.99 and 1.96).
- Still open: 1.63 to 1.68 against 1.38 of the dogbones.

## Forward check of set 1 with the bulge test (2026-12-27)

The set `bulge` (set 1, bulge test and law held, r 1.78, 1.63, 2.00) through the same forward run as the others: `forward.py run DN-45-3:bulge` and `DN-45-4:bulge`, needs matplotlib. FE 13 and 14 minutes, two at once with 14 threads each, desktop (Ryzen 9 7950X). Whole field, 17 282 points, last load step, prediction less measurement, RMS in microstrain; "all" is the root of 11² + 22² + 2 · 12² (`data/dc04_forward/scripts/whole.py`, local).

| Set | DN-45-3: 11, 22, 12 | all | force, % | DN-45-4: 11, 22, 12 | all | force, % |
|---|---|---|---|---|---|---|
| dogbone and bulge | 1725, 918, 1037 | 2443 | 1.5 | 1262, 1219, 871 | 2143 | 2.9 |
| **set 1 and bulge** | 751, 976, 870 | 1741 | 2.2 | 963, 1344, 728 | 1947 | 2.8 |
| notched, no bulge | 1646, 1015, 1015 | 2408 | 2.3 | 1984, 1279, 896 | 2680 | 2.8 |
| Hill48 | 2265, 1382, 927 | 2960 | 2.0 | 2277, 1566, 953 | 3075 | 2.8 |

- Set 1 with bulge is the best in both tests, over all components and in the width strain. DN-45-4 was not in its fit; there it is 9% better than the dogbone set over all components and 24% in the width strain.
- It is not the best everywhere: the axial strain (22) of the dogbone set is 6 and 9% closer, and its force in DN-45-3 too.
- The measured width strain lies between the dogbone and the notched set, so r at 45 near 1.6 describes these two tests better than 1.38 or 1.9. The sets differ in other parameters too, so this is not a measurement of r alone.
- No set reaches what the right material gives in a simulated test (103 in 11, 190 over all). Something is still missing in the model or the measurement.
- Both tests are at 45 degrees; 30 and 60 are not checked.

**Is it the constraint or the set of tests?** The notched set above is a fit to all seven tests. The free fit of set 1 (`notched-set1`), with the same tests as `bulge`, gives almost the same as the notched set: 1704, 1008, 1027, all 2456 in DN-45-3; 2016, 1240, 878, all 2672 in DN-45-4. So the gain comes from the bulge test and the held law together. Which of the two gives it is not separated.

**What the constraints cost.** `weigh real set1`, all sets on the virtual fields of the free fit: free 0.168, bulge point 0.186, law held 0.299, both 0.255, dogbone set 1.02. (Both is lower than law alone because each fit was made on its own fields.) The weakest direction of the free fit (`trace`) is mostly alpha 3 against alpha 6, which are what the bulge point fixes.

## Differential hardening: a surface which changes with plastic work (2026-12-27)

Question of the author: can a yield surface which changes shape with plastic work explain what the fits with a fixed Yld2000-2D surface show on the real notched tests? Rules and expectations, committed before the fits: last part of [`protocol.md`](protocol.md). Program: `hardening.py`, `hardening.sh`. Material in FE: `scripts/fe/umat_evolving.f`, `evolving.py`.

**In short**

- **By the rules set beforehand the answer is mixed.** Differential hardening of the measured size does bias the fits, in the direction of the real ones: r at 45 rises above every value the material has, the equibiaxial stress falls, and holding the bulge point brings r at 45 down again. A fixed truth does none of this.
- **It does not fit in size.** The free fit goes much further than the real one (r at 45 2.97 against 1.94). With bulge point and law held it goes less far (1.49 against 1.63): 0.29 of the real excess.
- **The strain itself speaks against it as the only cause.** Without any fit, r read beside the notch at 45 degrees is 1.40 in the simulated test, 1.55 to 1.90 in the real ones. The dogbone and bulge set misses the width strain of `full` by 474 microstrain, that of the real tests by 1725 and 1262.

```sh
studies/dc04/hardening.sh fe exact dic measured forward table    # all stages; needs the UMAT, see its head
target/release/examples/dc04_yld2000 fit dc04_hardening/full_exact yldlaw half 30+45+60
target/release/examples/dc04_yld2000 weigh dc04_hardening/full_exact 30+45+60 SET1 SET2 ...
```

### The truths

Mean of three dogbones at an angle and of two bulge tests at equal plastic work, smoothed by a parabola in ln W. The range of the specimens is a mean over the levels.

| Plastic work, MPa | 5.0 | 9.8 | 19.4 | 38.2 | 60.0 | Range of specimens | `fixed` |
|---|---|---|---|---|---|---|---|
| p | 0.022 | 0.040 | 0.072 | 0.129 | 0.187 | | |
| s45/s0 | 1.047 | 1.044 | 1.040 | 1.036 | 1.032 | 0.012 | 1.040 |
| s90/s0 | 1.026 | 1.019 | 1.013 | 1.007 | 1.003 | 0.003 | 1.014 |
| sb/s0 | 1.110 | 1.149 | 1.189 | 1.228 | 1.253 | 0.010 | 1.130 |
| r0 | 1.99 | 1.95 | 1.87 | 1.74 | 1.62 | 0.15 | 1.91 |
| r45 | 1.43 | 1.42 | 1.37 | 1.29 | 1.22 | 0.14 | 1.35 |
| r90 | 2.10 | 2.11 | 2.06 | 1.97 | 1.88 | 0.22 | 2.05 |
| rb | 0.96 | 0.84 | 0.76 | 0.73 | 0.72 | 0.09 | 0.77 |

- **Not only the biaxial stress changes**: all r-values fall by 0.2 to 0.4, and rb falls from 0.96 to 0.72. The two bulge tests agree on the fall of rb, not on its size.
- **Equal p is equal work**: seq has degree one and the flow is associated, so s : dep = seq dp = Y(p) dp for any stress state, also while the alphas change. The one-element tests confirm it.
- Every surface is convex (Yld2000-2D is for any alphas; least curvature 0.029 of the largest), and no direction of stress softens (least hardening 0.90 of that at 0 degrees).
- **Range**: at the last step p in the measured region is 0.027 to 0.096 (5 to 95% of the area), at most 0.127, or 37 MPa. Nothing leaves the measured range at the top. At the bottom a third of the plastic work is done below 5 MPa, where the shape of `full` stands still; the median is 7.6 MPa. Hence the fourth truth `early`, which follows the change from 2 MPa (sb/s0 1.06); added after the first results, protocol, change 1.

### Checks

| Check | Largest error |
|---|---|
| Constant alphas against `umat_yld2000.f`: 60 random increments, all components | below 1e-6 MPa |
| The same, whole notched tests at 30, 45, 60 on the same mesh, against data/yld2000_dn | 0.07 MPa in stress, 0.019% in force; the alphas of `fixed` are scaled by 0.017% |
| Tangent against differences | 5.5e-10 relative |
| UMAT against the Python update, plane stress, random path | 2.0e-9 MPa |
| One element in tension at 0, 45, 90, made-up strong evolution, against curves integrated from the ratios | below 0.005% in stress, 21, 41, 31 microstrain in width |
| One element with the strains of equibiaxial tension, from the ratio and rb which went in | 0.07% in stress, no shear |
| Notched tests, FE against Python with the strain of the FE, all integration points of the region and all steps | 0.10 MPa RMS, 2.7 MPa at most; where the stress through the thickness is below 0.5 MPa (99%) 0.09 RMS, 1.7 at most |
| Forward run with the truth itself | 1 microstrain, force 0.00% |

### Fits

30+45+60, half updates. Converged of 8 starts; all converged ones are the same. s0 is the stress at p = 0.002, truth 195.7. SSRs have their own fields, so compare them down a column of the same model only.

| Fit | Input | s45/s0, s90/s0 | sb/s0 | r at 0, 45, 90 | s0 | SSR | Converged |
|---|---|---|---|---|---|---|---|
| **truth `fixed`** | | 1.040, 1.014 | 1.130 | 1.91, 1.35, 2.05 | 195.7 | | |
| `yld` | exact F | 1.042, 1.014 | 1.131 | 1.93, 1.35, 2.05 | 195.2 | 0.00016 | 8 |
| `bulge` | exact F | 1.040, 1.013 | held | 1.92, 1.35, 2.05 | 195.5 | 0.00018 | 8 |
| `yldlaw` | exact F | 1.039, 1.012 | 1.129 | 1.92, 1.35, 2.05 | held | 0.00024 | 8 |
| `bulgelaw` | exact F | 1.039, 1.012 | held | 1.92, 1.35, 2.05 | held | 0.00025 | 8 |
| `yld` | DIC | 1.035, 1.011 | 1.125 | 1.81, 1.34, 2.02 | 196.7 | 0.115 | 8 |
| `bulge` | DIC | 1.046, 1.018 | held | 1.87, 1.34, 2.04 | 194.7 | 0.175 | 8 |
| `yldlaw` | DIC | 1.040, 1.015 | 1.127 | 1.83, 1.34, 2.04 | held | 0.131 | 8 |
| `bulgelaw` | DIC | 1.040, 1.016 | held | 1.84, 1.32, 2.01 | held | 0.215 | 8 |
| **truth `biaxial`, mean over work** | | 1.040, 1.014 | 1.139 | 1.91, 1.35, 2.05 | 195.7 | | |
| `yld` | exact F | 1.056, 0.999 | 1.013 | 1.67, 2.22, 2.58 | 190.6 | 0.071 | **0** |
| `bulge` | exact F | 1.122, 1.044 | held | 2.14, 1.64, 2.74 | 184.0 | 0.279 | 8 |
| `yldlaw` | exact F | 1.019, 0.989 | 0.914 | 1.70, 3.36, 2.76 | held | 0.166 | 8 |
| `bulgelaw` | exact F | 1.043, 1.021 | held | 1.94, 1.42, 2.22 | held | 1.004 | 8 |
| **truth `full`, mean over work** | | 1.045, 1.021 | 1.139 | 1.95, 1.42, 2.10 | 195.7 | | |
| `yld` | exact F | 1.106, 1.042 | **0.969** | 1.49, **2.97**, 2.98 | 182.3 | 0.127 | 8, alpha 6 on its bound |
| `bulge` | exact F | 1.129, 1.056 | held | 2.23, **1.71**, 2.77 | 183.9 | 0.254 | 6 |
| `yldlaw` | exact F | 1.025, 0.981 | 0.909 | 1.71, 3.47, 3.14 | held | 0.160 | 7 |
| `bulgelaw` | exact F | 1.051, 1.038 | held | 1.99, **1.49**, 2.33 | held | 1.382 | 8 |
| `yld` | DIC | 1.090, 1.039 | 0.962 | 1.43, 2.84, 2.76 | 185.2 | 0.200 | 8, alpha 6 on its bound |
| `bulge` | DIC | 1.130, 1.060 | held | 2.15, 1.67, 2.71 | 184.4 | 0.328 | 8 |
| `yldlaw` | DIC | 1.014, 0.982 | 0.842 | 1.66, 5.45, 3.51 | held | 0.242 | 8, alpha 8 on its bound |
| `bulgelaw` | DIC | 1.052, 1.042 | held | 1.91, **1.46**, 2.28 | held | 1.607 | 8 |
| **truth `early`, mean over work** | | 1.047, 1.025 | 1.130 | 1.94, 1.41, 2.09 | 195.7 | | |
| `bulge` | exact F | | held | 2.22, 1.65, 2.61 | 182.9 | 0.185 | **0** |
| `yldlaw` | exact F | 1.021, 0.975 | 0.861 | 1.73, 4.53, 3.57 | held | 0.206 | 8 |
| `bulgelaw` | exact F | 1.089, 1.070 | held | 1.72, 1.64, 2.55 | held | 8.492 | **0** |
| *real set 1* `yld` | DIC | | 1.08 | 1.84, 1.94, 2.45 | 194.6 | 0.168 | 7 |
| *real set 1* `bulge` | DIC | | held | 2.00, 1.78, 2.42 | | 0.181 | 8 |
| *real set 1* `yldlaw` | DIC | | | 1.74, 2.16, 2.81 | held | 0.320 | |
| *real set 1* `bulgelaw` | DIC | | held | 1.78, 1.63, 2.00 | held | 0.483 | 8 |

Hill48, r at 0, 45, 90, sb/s0, SSR: `fixed` exact 1.16, 1.14, 1.26, 1.059, 0.018 and DIC 1.13, 1.12, 1.23, 1.053, 0.019; `biaxial` exact 1.18, 1.15, 1.28, 1.066, 0.054; `full` exact 1.21, 1.17, 1.28, 1.066, 0.051 and DIC 1.19, 1.15, 1.25, 1.060, 0.052; `early` exact 1.21, 1.14, 1.29, 1.067, 0.111. Real set 1: 1.22, 1.23, 1.32, SSR 0.053. All 8 of 8.

DIC: the images, speckles, noise and settings of `sim1`, one seed, made again for `fixed` with the same result.

- **DIC and strain fit change little** (r at 45 by 0.03 with the bulge point held, 0.13 in `yld`). The model is the cause.
- **The biaxial stress alone does most of it**: `biaxial` has a constant r of 1.35 and its fits give 1.64 and 1.42. The falling r-values, which would pull r down, do not cancel it.
- **The optimiser is right by its own measure.** On `full`, with common fields, the set with the mean properties of the truth has a larger SSR than the wrong set of `yld` with each of five kinds of fields: 1.64 against 0.75 (fields of the truth), 0.76 against 0.13 (fields of `yld`), 0.55 against 0.28, 1.60 against 1.06, frozen 1.09 against 0.61. On `fixed` it is the reverse, 0.008 against 1.84. A fit started at the mean of the truth also leaves it for the same end. So a wrong shape compensates in these tests for a change which the model does not have.
- Frozen fields go the same way: `full` 3.17, 2.89, 5.08, sb/s0 0.946; `fixed` 1.92, 1.34, 2.06.
- **Seen afterwards**: the free laws change as in the real tests. `bulge` on `full` has s0 of 184 and n = 0.49 (real 187 and 0.54; `fixed` 195 and 0.44).

### Against the rules

| | Found | Answer |
|---|---|---|
| r at 45, share of the real excess, exact F | `yld` 2.8, `bulgelaw` 0.29 | mixed |
| sb/s0 of `yld` below the mean of the truth | 0.969 against 1.139 | for |
| 11 of `bulgelaw` under the motion of `full`, up to 14 mm | 331 microstrain | mixed |

**My own expectation was wrong**: that the fit gives a mean of the changing surface, with r at 45 of 1.25 to 1.45 and sb/s0 near 1.15. A share of 2.8 meets "at least 0.5", but it is not agreement either. The rule did not foresee it.

### Forward runs

Fixed sets under the motion of `full` at 45 degrees, last load step, RMS in microstrain, predicted less true. The real tests were compared on 17 282 points, which is the region of 17.6 mm (up to 8.8 mm from the middle), not 14 mm as in the rule. So the right half is like the real numbers.

| Set | to 14 mm: 11, 22, 12, all | to 8.8 mm: 11, 22, 12, all | Force, % |
|---|---|---|---|
| `full` itself | 0, 1, 1, 2 | 0, 1, 1, 2 | 0.00 |
| dogbone and bulge (`fixed`) | 342, 164, 195, 469 | 474, 197, 267, 638 | 0.74 |
| `bulgelaw` of `full` | 331, 287, 213, 531 | **458, 381, 288, 721** | 0.87 |
| `yld` of `full` | 3995, 2193, 1309, 4920 | 5560, 2894, 1784, 6756 | 0.19 |
| *real DN-45-3*, dogbone and bulge | | 1725, 918, 1037, 2443 | 1.5 |
| *real DN-45-3*, set 1 with bulge | | 751, 976, 870, 1741 | 2.2 |
| *real DN-45-3*, free fit of all tests | | 1646, 1015, 1015, 2408 | 2.3 |

- For the set with bulge point and law held, the width strain has the size of the real one, half to two thirds: 458 against 751 and 963.
- **The order of the sets is not the real one.** In the real tests the fitted set is much better than the dogbone set in 11 (751 against 1725). Here they are equal. And `yld` of `full` is far worse than anything in the real tests.
- `yld` has the best force of the fixed sets here and by far the worst strain: neither SSR nor force warns of it.
- The error maps are smooth, largest beside the notches and in the middle.

**r beside the notch**, by `notch_ratio.py`, simulated DIC at 30, 45, 60: `fixed` 1.48, 1.32, 1.53; `full` 1.57, 1.40, 1.60. Real sound tests at 45: 1.84, 1.90, 1.55; at 30 1.77 and 1.72; at 60 1.89 and 1.66. This needs no constitutive fit. The change from `fixed` to `full` is that of r itself at low work.

### Limits

- The mean dogbone and bulge data define `full`; r of single dogbones differs by 0.14 at 45 degrees.
- Isotropic elasticity, no kinematic hardening, no rate effect, exponent 6 at all levels.
- `early` shows that the result with the constraint depends on the first 5 MPa: r at 45 of 1.64, near the real 1.63, but not converged and with an SSR of 8.5, against 0.48 in the real tests. No forward run and no DIC of it. Its fit `yld` had no end after 25 minutes and was stopped.
- One seed of noise, one specimen shape; forward at 45 degrees only, plane stress, no strain fit on either side.
- The force and the number of load steps of the real tests (about 32, 39, 32) differ from the simulated ones (50 each), so SSRs of real and simulated tests agree in order of size at best.

### Open

What else raises the width strain of the real notched tests beside the notch. A second cause, in the sheet or in the measurement, is needed for the step from 1.40 to between 1.55 and 1.90.

**Proposal for stage 2** (not started): make `fixed` and `full` of the shapes of `studies/specimens` (hourglass, D, perforated cross) and fit each alone and with the notched tests, exact F only. A shape exposes the mismatch if `yld` on `full` stays near the mean of the truth, or if notched and new shape together leave a residual far above that of `fixed`. Rank the shapes by the spread of work between plane strain and equibiaxial tension at equal p. Run the cruciform first, since it reaches equibiaxial tension.

## What the fit weighs (2026-12-27)

Question of the author: do the sensitivity-based fields make the fit look mostly at the notches, so at high plastic work? `weights.py` gives each point and load step its weight: the change of the residual with a parameter through this point, with the field of the same parameter, as a share of the sum; then the mean of the ten parameters. Internal and external work agree within 2% RMS for nine of the ten fields in DN-45-3 (α7: 11%).

| | DN-30-2 | DN-45-3 | DN-60-2 |
|---|---|---|---|
| Points which end above 20 MPa, share of points | 29% | 24% | 26% |
| the same points, share of the weight | 39% | 34% | 36% |
| Weight from moments below 5 MPa | 38% | 49% | 39% |
| Weight from moments above 20 MPa | 6% | 5% | 6% |

- The notches count more than the average point, about twice at most in DN-45-3. Only α7 lives there: 58 to 61% of its weight is in points which end above 20 MPa.
- In time it is the other way round: most of the weight is at low plastic work, because each load step counts about the same and every point passes low work first.
- The weights follow from the choice of load steps and the scaling of the fields. A fit without the early steps gives another r at 45 degrees: last section.
- In exact FE fields of six shapes pulled at 45 degrees (deep-notched, hourglass, spline notch, D, perforated cross, compliant), none has more than 0.05% of its area with a mean of s11 and s22 above 0.9 of the yield stress and more than 10 MPa of plastic work.

## Shapes with shear at 45 degrees instead of the notched test (2026-12-27)

Question of the author: how much can the model patch from a distribution between shear and tension or plane strain, so that no biaxial test is needed? Rules and expectations, committed before the fits: last part of [`protocol.md`](protocol.md). Program: `shear_shapes.py`, `shear_shapes.sh`. Truths and `yld`, `bulge`, `bulgelaw` as in "Differential hardening".

**In short**

- **If the surface does not change with plastic work, yes**: every set and every single test gives the equibiaxial stress within 1% and r at 45 within 0.02 from exact F, the notched tests too. Shear is not needed for it.
- **If it changes as measured on DC04 (`full`), no.** With the perforated cross at 45, r at 45 is 1.87 instead of 2.97 (truth 1.42) and sb/s0 1.089 instead of 0.969 (truth 1.137). By the rule set beforehand this helps, also with the cross cut off early. But the equibiaxial stress is still 43 MPa too low at 20 MPa of plastic work.
- **Shear is not the main reason for the gain.** Leaving out the notched test at 45 gives half of it, and stopping the three notched tests 12 or 13 load steps earlier gives about as much as the cross. What counts is how much of the change of the surface the tests contain.
- **With measured strain** no starting point converges for the notched tests with the cross. The hourglass keeps its gain in r at 45, but not half of that in the equibiaxial stress.

```sh
studies/dc04/shear_shapes.sh fe fits                             # after `hardening.sh fe`; JOBS, THREADS, MODELS, GROUPS_
SHAPE=perforated-cross studies/dc04/shear_shapes.sh cut images dic
uv run --project scripts/fe python studies/dc04/shear_shapes.py cut 30 45-perforated-cross    # 30-low; also 45 and 60
ROUTE=noisy1 studies/dc04/shear_shapes.sh fits table             # `linear`: links <truth>_linear to <truth>
```

### What the tests contain

At 45 degrees, truth `full`, all points of the region. State is the mean of the two normal stresses over the flow stress.

| | Notched | Hourglass | D | Perforated cross | Cross, cut | Notched `low` |
|---|---|---|---|---|---|---|
| Load steps | 50 | 50 | 50 | 50 | 27 | 37 |
| Largest p | 0.125 | 0.251 | 0.255 | 0.269 | 0.124 | 0.082 |
| Plastic work done below 5 MPa, % | 33 | 30 | 40 | 54 | 87 | 54 |
| above 20 MPa | 6 | 21 | 10 | 5 | 0.3 | 0.1 |
| above 60 MPa, where `full` stands still | 0 | 0.7 | 0.2 | 0.1 | 0 | 0 |
| Work in compression, state below -0.1, % | 0 | 0 | 0.7 | 5.7 | 5.5 | 0 |
| near shear, -0.1 to 0.25 | 0 | 0.3 | 4 | 13 | 13 | 0 |
| near tension, 0.25 to 0.75 | 69 | 94 | 90 | 74 | 74 | 67 |
| 0.75 to 0.95 | 31 | 5 | 6 | 5 | 4 | 33 |
| above 0.95 | 0 | 0.8 | 0 | 3.4 | 2.9 | 0 |

- **The hourglass has almost no shear**, so it does not test the question of the author; the cross does, the D a little.
- At most 0.5% of the area ends above 60 MPa. The limit of the measured surface does not matter here.
- The cross does work above 0.95, but none of it at p above 0.04.
- FE against the separate integration: 0.11 to 0.16 MPa RMS where the stress through the thickness is below 0.5 MPa (62 to 87% of the points), limit of the older study 0.6. Over all points 0.58 (D), 0.60 (hourglass), 1.74 MPa (cross), the known effect of CPS8R.

### Exact F, free fit (`yld`)

Truth `full`: 5, 10, 20, 40 MPa: r at 45 1.43, 1.42, 1.37, 1.29; sb/s0 1.110, 1.150, 1.190, 1.230; r at 0 1.99, 1.95, 1.86, 1.73; at 90 2.10, 2.10, 2.06, 1.96; s45/s0 1.047, 1.044, 1.040, 1.035; rb 0.96, 0.84, 0.76, 0.73. Mean over the work of a set: r at 45 1.40 to 1.42, sb/s0 in the table. E: RMS over the four states at 10 and 20 MPa. *Closed*: share of the error of the reference which is gone, r at 45 and sb/s0.

| Set | r at 0, 45, 90 | s45/s0 | sb/s0; truth | rb | E, MPa | Shear, tension, plane strain, equibiaxial at 10 MPa | at 20 MPa | Closed | Converged | SSR |
|---|---|---|---|---|---|---|---|---|---|---|
| **notched 30+45+60** | 1.49, 2.97, 2.98 | 1.106 | 0.969; 1.139 | 1.35 | 50.2 | -10, -2, -48, -68 | -12, -1, -72, -89 | | 8, on a bound | 0.127 |
| notched 30+60 | 1.80, 2.28, 2.14 | 1.167 | 1.068; 1.139 | 0.99 | 35.9 | -4, 7, -30, -48 | -4, 9, -50, -66 | 0.44, 0.58 | 8 | 0.022 |
| **30+60 + cross** | 1.70, 1.87, 2.12 | 1.077 | 1.089; 1.137 | 1.03 | 21.6 | -4, 1, -14, -25 | -6, 1, -32, -43 | **0.71, 0.72** | 8 | 0.216 |
| 30+60 + cross, cut | 1.66, 1.96, 2.18 | 1.086 | 1.082 | 1.07 | 23.1 | -4, 2, -17, -29 | -5, 3, -33, -45 | 0.65, 0.68 | 8 | 0.086 |
| 30+60 + hourglass | 1.70, 1.95, 1.94 | 1.037 | 1.054; 1.143 | 1.06 | 20.6 | -5, -1, -15, -26 | -6, 2, -29, -40 | 0.65, 0.48 | 8 | 0.208 |
| 30+60 + hourglass, cut | 1.76, 1.90, 2.00 | 1.036 | 1.059 | 1.07 | 19.7 | -5, -1, -14, -24 | -5, 2, -27, -39 | 0.69, 0.54 | 8 | 0.260 |
| 30+60 + D | 8.39, 1.32, 21.2 | 1.180 | 1.131; 1.139 | 1.15 | 30.9 | -1, 0, -31, -42 | 0, 6, -44, -55 | not determined | **1** | 0.343 |
| notched 45 alone | 1.27, 3.33, 1.97 | 1.220 | 0.976; 1.140 | 0.83 | 65.5 | -10, 0, -68, -88 | -12, 1, -96, -112 | -0.23, 0.04 | 6, on a bound | 0.001 |
| cross alone | 2.07, 1.40, 2.10 | 1.047 | 1.109; 1.130 | 1.56 | 17.5 | -2, -3, -11, -15 | -5, -6, -29, -35 | 0.99, 0.88 | 8 | 0.004 |
| cross alone, cut | 1.97, 1.44, 2.10 | 1.044 | 1.110 | 0.94 | 12.6 | -1, 0, -8, -11 | -2, 0, -20, -26 | 0.99, 0.98 | 8 | 0.0001 |
| hourglass alone | 1.90, 1.44, 2.02 | 1.034 | 1.101; 1.153 | 0.86 | 12.3 | 0, 2, -6, -9 | -2, 0, -20, -26 | 0.97, 0.70 | **0** | 0.003 |
| hourglass alone, cut | 1.98, 1.42, 2.11 | 1.046 | 1.113 | 0.97 | 13.2 | -1, 0, -8, -11 | -3, -1, -21, -27 | 1.00, 0.94 | 8 | 0.0004 |
| D alone | 1.66, 1.50, 2.25 | 1.166 | 1.054; 1.139 | 2.11 | 44.9 | -4, -1, -44, -59 | -6, -1, -66, -80 | not determined | **1** | 0.008 |
| *control:* notched `low`, 30+45+60 | 2.01, 1.80, 2.53 | 1.050 | 1.060; 1.123 | 1.16 | 20.5 | -4, 0, -16, -26 | -4, 4, -28, -40 | 0.76, 0.63 | 6 | 0.055 |
| *control:* notched `low` 30+60, whole cross | 1.80, 1.73, 2.07 | 1.069 | 1.093; 1.125 | 1.02 | 21.4 | -4, -1, -15, -24 | -7, -3, -32, -42 | 0.80, 0.81 | 8 | 0.180 |
| *control:* notched `low`, 45 alone | 1.21, 3.62, 1.70 | 1.184 | 0.951 | 0.94 | 65.2 | -11, -1, -68, -88 | -13, 0, -95, -111 | -0.41, -0.01 | 8, on a bound | 0.0004 |

Truth `fixed` (r 1.91, 1.35, 2.05; sb/s0 1.130): all sets give r at 0 of 1.89 to 1.94, at 45 1.35 to 1.36, at 90 2.04 to 2.06, sb/s0 1.129 to 1.133, notched 45 alone 1.123; E at most 1.8 MPa; 8 of 8 converged each. SSR 8e-6 to 2e-3. So every shape can be judged.

With knowledge from outside, `full`, r at 45 and E: `bulge` 1.71 and 22.0 (reference), 1.97 and 38.0 (30+60, 4 starts), 1.78 (cross), 1.72 (hourglass), 1.39 and 9.3 (D, but r at 0 and 90 of 2.8). `bulgelaw` 1.49, 1.41, 1.49, 1.53, 1.40, E 8.4 to 8.8 in every set. **With bulge point and law held, the shape at 45 hardly matters**, and E is less than half of that of any free fit with notched tests.

### What makes the difference

The clue: the cross alone returns r at 45 1.40 and sb/s0 1.109, the values of `full` at 5 MPa, and does more than half of its work below 5 MPa, where the surface of `full` stands still. Two controls, set down before they were run (protocol, change 1).

- **Notched tests stopped where 54% of their work is below 5 MPa, as in the cross**: r at 45 falls from 2.97 to 1.80, sb/s0 rises from 0.969 to 1.060. That is as good as the cross in the set, without any new stress state.
- **A single test needs the states as well**: notched 45 alone stays wrong with little work (3.62), cross and hourglass alone are near the truth. The hourglass is, too, with 0.3% of its work near shear. So it is not shear in particular.
- **Truth `early`**, whose surface changes from 2 MPa: every set gets worse, the shapes alone too. Same points in the same shapes, only the truth differs:

| Set, exact F | r at 45: `full`; `early` | sb/s0: `full`; `early`; mean truth of `early` | E: `full`; `early` | Converged on `early`, same end |
|---|---|---|---|---|
| notched 30+60 | 2.28; 3.23 | 1.068; 0.996; 1.130 | 35.9; 59.5 | 8, 8, on a bound |
| 30+60 + cross | 1.87; 2.15 | 1.089; 1.045; 1.126 | 21.6; 30.5 | 7, 7 |
| 30+60 + hourglass | 1.95; 2.27 | 1.054; 0.991; 1.134 | 20.6; 29.8 | 8, 4 |
| cross alone | 1.40; 1.40 | 1.109; **1.025**; 1.111 | 17.5; 33.9 | 8, 8 |
| hourglass alone | 1.44; 1.32 | 1.101; 1.063; 1.143 | 12.3; 26.7 | 8, 5 |

So the good equibiaxial stress of the cross alone on `full` came from the part of the test in which the surface did not change. Its r at 45 stays right. The cross still does better than leaving the test out, on both truths. The notched reference has no end on `early` (known before), and `bulgelaw` on `early` was stopped except for the hourglass alone (r at 45 1.26).

### Measured strain

Free fit. Exact displacements with the default local fit, then stereo DIC with camera noise 1.64, 0.154 and vibration 0.02: 0.018 pixels in U and V at rest (three image pairs, best plane removed), 99 to 123 microstrain in 11 and 22, 73 to 89 in 12, single step, sigma 2.65 points, pitch 0.147 mm (cross), 0.160 (hourglass) or 0.162 (notched). Each value is three seeds, lowest to highest.

| Truth, set | Exact displacements: r at 0, 45, 90; sb/s0; converged | DIC: r at 0 | r at 45 | r at 90 | sb/s0 | Closed | Converged |
|---|---|---|---|---|---|---|---|
| `fixed`, 30+45+60 | 1.85, 1.32, 2.00; 1.131; 8 | 1.84 to 1.86 | 1.35 | 2.06 to 2.08 | 1.121 to 1.124 | | 8 |
| 30+60 | 1.85, 1.33, 2.00; 1.131; 8 | 1.69 to 1.76 | 1.51 to 1.55 | 1.83 to 1.89 | 1.129 to 1.135 | | 8 |
| 30+60 + cross | 1.72, 1.39, 1.75; 1.127; 8 | 1.69 to 1.71 | 1.42 to 1.43 | 1.74 to 1.75 | 1.116 to 1.122 | | 8 |
| 30+60 + hourglass | 1.94, 1.36, 1.99; 1.113; 8 | 1.95 to 1.97 | 1.38 to 1.39 | 2.01 to 2.04 | 1.105 to 1.107 | | 8 |
| cross alone | 1.80, 1.49, 1.96; 1.168; 8 | 1.75 to 1.84 | 1.51 to 1.54 | 1.95 to 2.00 | 1.162 to 1.170 | | 8 |
| `full`, 30+45+60 | 1.45, 2.86, 2.83; 0.967; 8, bound | 1.45 | 2.90 to 2.97 | 2.86 to 2.87 | 0.957 to 0.965 | | 8, bound |
| 30+60 | 1.72, 2.26, 2.07; 1.067; 8 | 1.74 to 1.76 | 2.40 to 2.41 | 2.04 to 2.05 | 1.052 | 0.34 to 0.37, 0.50 to 0.52 | 8 |
| 30+60 + cross | 2.30, 1.84, 1.60; 1.041; **0** | 1.77 to 1.91 | 1.60 to 1.85 | 1.54 to 1.83 | 1.083 to 1.117 | 0.71 to 0.88, 0.69 to 0.89 | **0** |
| 30+60 + hourglass | 1.79, 1.94, 1.98; 1.041; 8 | 1.82 to 1.85 | 1.95 to 1.99 | 1.96 to 2.00 | 1.030 to 1.036 | 0.62 to 0.66, 0.37 to 0.41 | 8 |
| cross alone | 1.93, 1.54, 2.02; 1.153; 8 | 1.90 to 1.98 | 1.56 to 1.59 | 2.04 to 2.07 | 1.146 to 1.154 | 0.89 to 0.91, 0.86 to 0.91 | 8 |

- **Cross with notched tests**: the numbers look good but are the ends of fits which did not converge, so they show nothing. On `fixed`, which it should get right, r at 0 and 90 is 0.2 and 0.3 too low. The older finding holds: the local fit undoes the gain at tight radii.
- **Cross alone** looks right in the ratios, but on `fixed` it is wrong by 0.16 to 0.19 in r at 45 and by 3% in equibiaxial stress in the same direction, and with exact displacements its yield stress at 0 degrees is 7% low (183 for 196 MPa). On `full` this bias adds to sb/s0 and so hides a part of the error.
- **Hourglass with notched tests** is stable, and what it gains in r at 45 stays.
- The strain fit, not the noise, decides: exact displacements and DIC differ by at most 0.05 in r at 45 for notched tests with the hourglass, 0.11 for the reference; on 30+60 by 0.15, or 0.22 on `fixed`.
- 30+60 without a third test: on `fixed` noise moves r at 45 by 0.2 and s45/s0 by 0.07. So leaving out the 45 degree test is no remedy.

### Against the rules

| Rule | Found |
|---|---|
| Control on `fixed`, every set | met |
| 30+60 + cross | **helps**; also cut |
| 30+60 + hourglass | helps in part (0.65 and 0.48); cut: helps (0.69 and 0.54) |
| 30+60 + D | not determined |
| Survives the strain fit, half of a gap | hourglass: r at 45 yes, equibiaxial stress no; cross: not determined |

The rule had no comparison with 30+60 alone or at equal work, so "helps" is less than it sounds.

| Expected | Found |
|---|---|
| 30+60 alone worse than with the notched test at 45 | **better**: 2.28 against 2.97 |
| 30+60 + cross: r at 45 2.0, sb/s0 1.05 | 1.87 and 1.089, a little better |
| D gains the least | it does not converge |
| Cross alone 1.6 and 1.10 | 1.40 and 1.109 |
| SSR higher with a shape | yes, 0.21 against 0.13 |
| Cut set has a lower sb/s0 | cross yes (by 0.007), hourglass no |
| Strain fit takes most of the gain of the cross | in stress on `fixed` yes; the set does not converge |
| Notched `low` better, not as good as the cross alone | yes |
| Shapes alone worse on `early` than on `full` | in equibiaxial stress and E yes, in r at 45 no |

### Limits

- `full` and `early` are two guesses for the first 5 MPa, and the results depend on them.
- E measures the four states at 10 and 20 MPa. A set which sees little work above 20 MPa is wrong there also because its law is extrapolated.
- Plane stress; in a sheet of 1.5 mm the radii of 0.4 to 1 mm of the cross are below the thickness.
- Test at 45 degrees only. Notched tests use the low region of 17.6 mm, the shapes the region of `studies/specimens`.
- Truths share seeds, so `fixed` and `full` have the same noise. Three seeds are a range.

## Notched tests without their late, or without their early load steps (2026-12-27)

Question and expectations: last part of `protocol.md`. Commands: docstring of `trim.py`; `trim.py table` prints every fit, `trim.py plot` draws r at 45. `trimNN`: the test stops where NN% of its plastic work was done below 5 MPa. `from5`, `from10`: only load steps count from the one where the median plastic work reaches 5 or 10 MPa; stress is integrated from the first one (`leave_out_early` in `yld2000.rs`). `from0` repeats the usual fit exactly, for real set 2 and `full`.

r at 45 (starts of 8 which converged). Below 4 the fit is not determined.

| Model `yld` | whole | trim45 | trim54 | trim70 | from5 | from10 |
|---|---|---|---|---|---|---|
| real set 1 | 1.94 (7) | 2.47 (0) | 2.77 (0) | 1.98 (0) | 1.69 (8) | **1.60 (8)** |
| real set 2 | 1.94 (8) | 2.02 (8) | 2.04 (8) | 2.00 (8) | 1.86 (0) | **1.74 (8)** |
| `full`, exact | 2.97 (8) | 2.36 (0) | 1.80 (6) | 1.65 (8) | 2.21 (0) | 1.67 (7) |
| `full`, noise, 3 seeds | 2.97, 2.90, 2.95 (8) | 2.94, 2.65, 2.96 (0, 0, 8) | 1.82, 2.08, 1.83 (2, 0, 5) | 1.65, 1.71, 1.67 (8) | 2.24, 2.37, 2.39 (0) | 2.04, 1.91, 2.30 (0, 0, 1) |
| `early`, exact | no end | 5.03 (1) | 4.88 (1) | 3.66 (7) | 2.29 (0) | 1.67 (8) |
| `fixed`, exact | 1.35 (8) | 1.35 (8) | 1.35 (8) | 1.36 (8) | 1.35 (8) | 1.36 (8) |
| `fixed`, noise, 3 seeds | 1.35 (8) | 1.35, 1.36, 1.35 (8) | 1.35, 1.36, 1.35 (8) | 1.34, 1.38, 1.37 (8, 6, 8) | 1.35, 1.35, 1.33 (3, 4, 4) | 1.39, 1.34, 1.34 (0, 3, 3) |

| sb/s0, `yld` | whole | from5 | from10 |
|---|---|---|---|
| real set 1 / set 2 | 1.080 / 1.097 | 1.143 / 1.100 | 1.155 / 1.113 |
| `full`, exact | 0.969 | 1.016 | 1.095 |
| `early`, exact | | 1.011 | 1.095 |
| `fixed`, exact | 1.131 | 1.131 | 1.130 |

| r at 45, `bulgelaw` | whole | trim54 | trim70 | from5 | from10 |
|---|---|---|---|---|---|
| real set 1 / set 2 | 1.63 / 1.68 | 1.62 / 1.67 | 1.60 / 1.65 | 1.63 / 1.67 | 1.62 / 1.63 |
| `full` / `early`, exact | 1.49 / 1.64 (0) | 1.40 / 1.52 | 1.36 / 1.37 | 1.50 / 1.50 | 1.52 / 1.53 |
| `fixed`, exact | 1.35 | 1.35 | 1.35 | 1.35 | 1.35 |

- **Late steps cut**: r at 45 of the real tests does not fall. Set 1 has no end, set 2 rises by 0.1. It falls in `full`, whose surface stands still below 5 MPa, but in `early` it is still 4.9 at 54%, so no fall does not rule out a changing surface.
- **Early steps without weight**: r at 45 falls and sb/s0 rises in both real sets, and with exact F also in `full` and `early`, to the same 1.67 and 1.095. This no longer depends on what the surface does below 5 MPa. `fixed` stays.
- With noise `full` falls too, to 1.9 to 2.3, but with 0, 0 and 1 of 8 starts converged. The real fits converge better than the simulated ones; the reason is not known.
- `from10` does not give the truth (1.37 at 20 MPa): the fixed surface reads 1.67 free, 1.52 with bulge point and law held. So a part of the gap of the real 1.62 to the dogbones may be the same bias.
- **Not proven**: errors of calibration and bending also act most on the small early strains, and no simulated test has them.
- Five `from10` and `from5` fits needed more than 25 minutes and were repeated with a longer limit; none of them converged from 4 starts.

| Expected | Found |
|---|---|
| Cut: `full` to 1.80, `early` less | 1.80; `early` 4.88 |
| Cut: `fixed` within 0.05, with noise 0.15 | 0.01 and 0.03 |
| Cut: real `yld` to about 1.7 | **no**: not determined, and 2.04 |
| Cut: real `bulgelaw` less than 0.1 | 0.01 |
| Early out: `fixed` right, more scatter with noise | yes; r at 45 within 0.05, fewer starts converge |
| Early out: `full` falls, real falls | yes with exact F, not determined with noise; real yes |

## Cost against r at 45 degrees and the biaxial stress ratio (2026-12-27)

Question, method and expectations: last part of `protocol.md`. `dc04_yld2000 curve` makes the curves, `curve.py table` and `plot` read them. All ten SBVFs with their scales are frozen for a whole curve, at the free fit or at a fit with the property held at another value. Ratios are SSR over the lowest one of the same curve.

| r at 45, fields of the free / of the held fit | Lowest at | SSR ratio at 1.38 | at 1.6 | at 2.5 |
|---|---|---|---|---|
| real set 1 | 1.94 / 2.32 | 1.48 / 1.40 | 1.12 / 1.14 | 1.10 / 1.00 |
| real set 2 | 1.94 / 1.99 | 1.45 / 1.54 | 1.11 / 1.14 | 1.10 / 1.06 |
| `full`, noise, 3 seeds | 2.90 to 2.97 / 2.36 to 2.78 | 1.69 to 1.75 / 2.1 to 3.5 | | |
| `fixed`, noise, 3 seeds | 1.35 / 1.35 to 1.36 | 1.01 / 1.00 | 1.3 / 1.2 to 1.3 | 2.8 to 3.3 / 2.6 to 3.0 |

| sb/s0, fields of the free / of the held fit | Lowest at | SSR ratio at 1.13 |
|---|---|---|
| real set 1 | 1.080 / 1.081 | 1.06 / 1.05 |
| real set 2 | 1.097 / 1.091 | 1.02 / 1.03 |
| `full`, noise, 3 seeds | 0.96 / 0.97 | 1.53 to 1.56 / 2.0 |
| `fixed`, noise, 3 seeds | 1.12 / 1.11 to 1.12 | 1.00 / 1.01 |

- **The real tests set a lower limit for r at 45, not a value.** 1.38 costs 40 to 54% more, but from 1.7 to 2.5 the cost changes by at most 10%. So 1.94 is not precise, and the contradiction with the dogbones is real for a fixed surface.
- **A fixed surface gives another shape**: lowest at 1.35 with both fields, and it rises on both sides. `full` has the shape of the real tests: steep below, flat above.
- **The fields do not pull the answer to their own material.** Frozen at 1.38, they put the lowest cost of the real tests higher (2.32, 1.99); frozen at 1.94, that of `fixed` stays at 1.35.
- **The real tests hardly object to the bulge value of sb/s0** (2 to 6%). `full` does (53 to 100%). In this the two differ, so `full` is not a copy of DC04.
- Not clean: the held fit of `full` for r at 45 did not converge, so its second fields are of a material between r = 1.40 and 1.47. With `fixed`, sb/s0 up to 1.04 could not be reached. In `full` one alpha is at its limit on most of the curve. A part of the points (up to a third) stopped before the tolerance of the optimiser; both ways to a value were compared and the lower kept.
- No forward run was made for the points of the curve.

| Expected | Found |
|---|---|
| `fixed` lowest at 1.35, both fields | yes, within 0.01 |
| `full` near 3, lower with the other fields | yes |
| Real r at 45 well determined, 1.8 to 1.95 with both fields | **no**: only from below; 2.32 and 1.99 with the other fields |
| sb/s0 flatter than r at 45 | yes in the real tests |
