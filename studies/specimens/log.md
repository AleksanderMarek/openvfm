# Log: other specimens with a Yld2000-2D material

> For agents. People: see [the page on this study](README.md).

Condensed on 2026-12-25 to the evidence for the present conclusions. The full text, with the sizing runs and the smoke test, is in commit `91db666`: `git show 91db666:studies/specimens/log.md`.

2026-12-24, issue #54: does one test of another shape determine the yield surface of a DC04-like Yld2000-2D material better than one deep-notched test, or as well as three? Shapes, regions and pulls: [specimen-shapes.md](specimen-shapes.md). Material, fits and measures: "Hill48 fitted to a Yld2000-2D material" in [`../anisotropy_fe/log.md`](../anisotropy_fe/log.md#hill48-fitted-to-a-yld2000-2d-material-by-angle-of-pull). Data: `data/shapes` on the workstation, fits in `data/shapes/fits` and `fits_two`; the CalculiX results (`job.dat`, `job.frd`) were deleted, so section forces need a run of `job.inp` again.

**Words.** Errors come in threes: largest of the stress in tension over all angles, 0.002 to 0.1, %; largest of r; equibiaxial stress, %. With noise the median of three repeats and their range. Total SBVFs, linear strain fit (default), 8 starts. "8 rows removed": at each loaded end, after the fit of F. "Deep-notched" is `deep-notched-tall`. `!`: in this fit, or in a repeat, no start met the convergence criterion of the solver.

## Decisions of the user, 2026-12-24

- Regions, fields of view and `compliant` approved; 9 pixels between points for all. Pull of the hourglass 1.75 mm. Deep-notched with the tall region only. A noise seed for every pull (100 x repeat + pull), since one seed gives equal noise to all pulls of a shape, which then does not average out.
- Stress check: 0.6 MPa RMS at **yielded integration points with less than 0.5 MPa through the thickness**. The value on the grid is reported only.
- **No pass or fail limits on parameters from smoothed or noisy data.** Rules 1 to 6 of the issue are not verdicts; the answer is in words, "these data cannot tell" included.
- After the results: removing rows is decided for each experiment, by simulation, and no default changes. **The spline notch is not pursued.**

## Results, 2026-12-24

**Answer.** No single test of another shape replaces three deep-notched ones once strain comes from displacements, with or without noise: the spline notch, the most repeatable, has 2.7 times their stress error. Whether one test of another shape is better than one deep-notched test, these data cannot tell. The spline notch and, in stress and r, the hourglass are better with 8 rows removed; without that, deep-notched is as good or better.

- **With exact F every shape determines the surface**: three angles within 0.25% in stress and 0.011 in r, one angle within 0.5% except deep-notched (2.0%) and the spline notch (1.2%), which see the fewest stress states. So strain states do matter, but only while strain is exact.
- **The local fit undoes it.** On exact displacements the shapes with tight radii are off by 1.2 to 8.4% in stress at three angles, deep-notched by 0.6%. This is bias, not scatter: noise changes it little, and three angles do not average it out.
- **Deep-notched 30+45+60 stays best in stress and equibiaxial stress.** In r the spline notch is better, 0.023 against 0.079 at three angles.
- **Spline notch, one noisy test**: the small scatter says that bias, not noise, sets its error; that its stress error is small may be luck of the bias. On exact displacements it has a second minimum with r 0.26 off, where five of eight starts end.
- **Hourglass, one noisy test**: 4.5% in equibiaxial stress, the measure it was chosen for. More angles do not help.

### Main table

Exact F and exact displacements with 8 rows removed.

| Tests | Shape | Exact F | Exact displacements | Noisy, 8 rows removed | Noisy, all rows |
|---|---|---|---|---|---|
| 45 | deep-notched | 2.00; 0.034; 0.30 ! | 2.41; 0.151; 0.31 ! | 4.16 (2.81 to 4.25); 0.209 (0.190 to 0.217); 0.82 (0.19 to 1.11) ! | 1.54 (0.94 to 2.71); 0.097 (0.096 to 0.136); 0.47 (0.13 to 0.96) ! |
| 45 | hourglass | 0.40; 0.013; 0.35 | 3.03; 0.079; 4.04 ! | 2.67 (2.54 to 2.91); 0.096 (0.095 to 0.109); 4.48 (3.49 to 4.86) ! | 2.73 (2.58 to 2.81); 0.100 (0.097 to 0.132); 4.30 (3.13 to 4.55) ! |
| 45 | spline notch | 1.20; 0.056; 0.11 ! | 1.76; 0.116; 0.99 | 1.62 (1.60 to 1.63); 0.027 (0.015 to 0.066); 0.35 (0.25 to 0.69) ! | 1.66 (1.65 to 1.68); 0.091 (0.084 to 0.106); 1.13 (0.61 to 1.71) ! |
| 45 | D | 0.50; 0.016; 0.42 | 5.08; 0.205; 3.41 | 18.63 (9.98 to 20.66); 2.157 (0.107 to 3.125); 25.62 (14.26 to 29.85) ! | 1.02 (1.00 to 4.55); 0.226 (0.136 to 0.251); 3.96 (1.71 to 9.96) ! |
| 45 | perforated cross | 0.05; 0.008; 0.14 | 4.33; 0.170; 2.10 | 5.20 (4.87 to 5.54); 0.168 (0.163 to 0.207); 1.77 (1.72 to 2.03) | 4.43 (4.43 to 4.51); 0.150 (0.142 to 0.169); 1.91 (1.87 to 2.33) |
| 45 | compliant | 0.40; 0.009; 0.38 | 5.70; 1.147; 9.22 | 3.69 (3.34 to 4.31); 1.442 (1.359 to 1.452); 12.49 (11.19 to 12.92) | 10.57 (9.71 to 11.23); 0.618 (0.458 to 0.705); 13.05 (10.80 to 13.34) ! |
| 30+45+60 | deep-notched | 0.10; 0.006; 0.02 | 0.59; 0.093; 0.25 | 0.60 (0.42 to 0.74); 0.079 (0.076 to 0.088); 0.14 (0.10 to 0.36) | 0.32 (0.26 to 0.49); 0.071 (0.054 to 0.073); 0.12 (0.12 to 0.29) |
| 30+45+60 | hourglass | 0.13; 0.003; 0.08 | 3.34; 0.069; 4.70 | 3.16 (3.16 to 3.54); 0.090 (0.084 to 0.096); 5.12 (4.79 to 5.16) | 3.05 (3.01 to 3.15); 0.085 (0.079 to 0.093); 4.97 (4.60 to 5.06) |
| 30+45+60 | spline notch | 0.22; 0.008; 0.21 | 2.15; 0.018; 1.11 | 1.64 (1.64 to 1.67); 0.023 (0.023 to 0.031); 0.52 (0.38 to 0.94) | 1.63 (1.57 to 1.67); 0.038 (0.030 to 0.039); 0.91 (0.35 to 1.31) |
| 30+45+60 | D | 0.10; 0.011; 0.12 | 1.15; 0.079; 0.47 | 0.98 (0.91 to 1.00); 0.091 (0.090 to 0.093); 9.54 (9.52 to 9.99) | 1.58 (1.47 to 1.64); 0.161 (0.156 to 0.166); 7.70 (7.60 to 8.07) |
| 30+45+60 | perforated cross | 0.14; 0.008; 0.20 | 6.25; 0.235; 1.17 | 6.66 (6.36 to 6.76); 0.291 (0.268 to 0.304); 1.18 (0.99 to 1.18) | 6.39 (5.80 to 6.58); 0.233 (0.220 to 0.243); 1.68 (1.16 to 1.92) |
| 30+45+60 | compliant | 0.25; 0.006; 0.38 | 8.44; 2.724; 37.14 | 7.94 (7.47 to 8.01); 2.810 (2.296 to 3.100); 37.13 (35.61 to 37.23) | 7.30 (7.19 to 7.97); 1.529 (1.345 to 3.444); 31.46 (28.97 to 38.14) ! |

- **Deep-notched gets worse with 8 rows removed.** Probably those rows, which hold the whole width beyond the notch, have little bias and carry signal; not tested. The gain in [`edges-by-kind.md`](../../docs/agents/records/edges-by-kind.md) was for a region which ends inside the notch.
- Hourglass, spline notch and perforated cross change by at most 0.8% in stress, less than their error. One noisy test of the D or of `compliant` ends elsewhere altogether: several minima, not an effect of the rows. So the 1.02% of the D is not a success: r is 0.23 off, equibiaxial stress 4%, and in at least one repeat no start converged.

### Two tests instead of three

Question of the user, after the results above. **Neither 30+60 of another shape nor two shapes at 45 beats deep-notched.**

- **Best pair: deep-notched 30+60**, 0.60% in stress with noise, against 0.98% for the next best, the D at 30+60, whose equibiaxial error is 1.7 to 9%. Three deep-notched angles are better still, 0.32%; with 8 rows removed two and three angles are equal.
- **30+60 of another shape has the errors of its 30+45+60**: the bias at tight radii does not depend on the angle.
- **Two shapes at 45**: the best in stress is deep-notched with the hourglass, 1.26%, but 2.0% in equibiaxial stress. About as good as deep-notched 45+90, and twice the stress error of deep-notched 30+60. No start of that pair converged. Pairs without deep-notched stay at 1.5 to 2.6%.
- **Hourglass 30+60 with 8 rows removed and noise** is a false minimum in all three repeats: the smallest residual is reached by one start of eight.

| Tests | Shape | Exact displacements, all rows | Noisy, all rows | Noisy, 8 rows removed |
|---|---|---|---|---|
| 30+60 | deep-notched | 0.54; 0.086; 0.34 | 0.60 (0.56 to 0.80); 0.072 (0.065 to 0.076); 0.60 (0.56 to 0.64) | 0.56 (0.49 to 0.67); 0.083 (0.083 to 0.094); 0.63 (0.45 to 0.64) |
| 30+60 | hourglass | 3.50; 0.075; 5.26 | 3.21 (3.15 to 3.28); 0.095 (0.090 to 0.121); 5.30 (5.22 to 5.71) | 7.92 (7.80 to 7.97); 4.224 (4.209 to 4.325); 39.84 (39.82 to 39.85) |
| 30+60 | spline notch | 1.91; 0.037; 1.16 | 1.73 (1.58 to 2.21); 0.064 (0.056 to 0.082); 0.86 (0.63 to 1.73) | 1.64 (1.60 to 1.96); 0.033 (0.020 to 0.061); 0.95 (0.79 to 1.77) |
| 30+60 | D | 1.05; 0.034; 0.50 | 0.98 (0.93 to 1.29); 0.144 (0.112 to 0.162); 2.90 (1.70 to 8.98) | 1.18 (1.04 to 1.30); 0.145 (0.102 to 0.192); 4.01 (2.26 to 5.96) ! |
| 30+60 | perforated cross | 4.17; 0.137; 0.69 | 4.27 (3.65 to 4.50); 0.132 (0.129 to 0.133); 1.02 (0.44 to 1.27) | 5.05 (4.48 to 5.05); 0.221 (0.176 to 0.234); 0.86 (0.62 to 0.91) |
| 30+60 | compliant | 10.43; 2.648; 40.16 ! | 10.02 (9.28 to 10.38); 3.954 (3.506 to 4.070); 39.86 (38.70 to 40.37) ! | 8.11 (8.03 to 8.36); 1.910 (1.824 to 2.222); 35.13 (34.56 to 35.21) |
| 45+90 | deep-notched | 0.80; 0.156; 0.10 | 1.13 (0.49 to 1.33); 0.126 (0.121 to 0.163); 0.36 (0.25 to 0.65) | 2.43 (2.32 to 3.02); 0.250 (0.198 to 0.255); 0.74 (0.67 to 1.15) |
| 45+d-specimen:45 | deep-notched | 3.46; 0.045; 0.99 | 2.41 (2.25 to 2.46); 0.064 (0.049 to 0.084); 0.36 (0.17 to 0.48) | 2.94 (2.84 to 3.00); 0.078 (0.048 to 0.082); 0.33 (0.19 to 0.68) |
| 45+hourglass:45 | deep-notched | 1.25; 0.064; 2.09 ! | 1.26 (1.21 to 1.27); 0.062 (0.053 to 0.067); 1.99 (1.32 to 2.16) ! | 1.74 (1.10 to 2.32); 0.063 (0.053 to 0.070); 1.82 (1.63 to 1.87) ! |
| 45+spline-notch:45 | deep-notched | 3.00; 0.131; 0.34 ! | 2.42 (1.41 to 3.49); 0.062 (0.056 to 0.078); 0.49 (0.41 to 0.84) ! | 3.42 (2.17 to 3.93); 0.085 (0.073 to 0.122); 0.48 (0.23 to 0.85) ! |
| 45+d-specimen:45 | hourglass | 2.08; 0.090; 2.75 | 2.47 (2.46 to 2.64); 0.143 (0.130 to 0.180); 3.78 (3.68 to 3.80) ! | 2.49 (2.21 to 2.52); 0.130 (0.129 to 0.134); 3.47 (3.25 to 3.63) ! |
| 45+spline-notch:45 | hourglass | 1.99; 0.044; 2.55 ! | 1.79 (1.59 to 2.15); 0.067 (0.046 to 0.072); 3.18 (1.66 to 3.83) ! | 1.61 (1.43 to 1.77); 0.073 (0.045 to 0.074); 2.12 (1.05 to 2.96) ! |
| 45+d-specimen:45 | spline notch | 1.61; 0.051; 0.90 | 1.70 (1.50 to 1.89); 0.130 (0.123 to 0.192); 1.41 (0.99 to 1.92) | 1.51 (1.43 to 1.66); 0.070 (0.054 to 0.140); 0.65 (0.44 to 1.03) |
| 45+compliant:45 | deep-notched |  |  | 10.65 (10.38 to 10.77); 0.998 (0.894 to 1.017); 1.58 (1.50 to 1.96) ! |
| 45+perforated-cross:45 | deep-notched |  |  | 8.92 (8.89 to 9.14); 0.233 (0.216 to 0.249); 5.69 (5.68 to 5.69) |

Exact F was not run for these, except with 8 rows removed for the pairs with deep-notched: 0.02 to 0.48% in stress.

### Checks on FE: none failed

Six shapes at five angles; ranges over the angles.

| | Deep-notched | Hourglass | Spline notch | D | Perforated cross | Compliant | Limit |
|---|---|---|---|---|---|---|---|
| Force through five sections, largest error of all steps, % | 0.04 | 0.23 to 0.31 | 0.06 to 0.08 | 0.05 to 0.06 | 0.06 to 0.09 | 0.08 to 0.11 | 0.5 |
| Uniform field at the truth, RMS residual over the force, % | 0.02 | 0.04 to 0.05 | 0.01 | 0.02 | 0.04 | 0.06 | 0.2 |
| **Stress, yielded integration points below 0.5 MPa through the thickness, RMS, MPa** | 0.21 to 0.22 | 0.28 to 0.29 | 0.21 | 0.21 to 0.22 | 0.27 | 0.34 | 0.6 |
| Stress on the grid, RMS, MPa, reported only | 0.3 | 2.4 to 2.7 | 1.3 to 1.4 | 1.3 to 1.4 | 3.4 to 3.9 | 2.4 to 2.5 | none |
| Force in the last step, 3.1% more pull, % | +0.33 | +0.5 | +0.4 | +0.6 | +0.5 | +0.7 | rises |
| Largest strain at a grid point, % | 20 to 21 | 24 to 26 | 25 to 27 | 24 to 25 | 22 to 23 | 20 to 21 | 35 |

- **Why the grid value is no measure of the stress update.** (1) `specimen.py` interpolates stress linearly between integration points. Where bending makes the stress change sign within one element, the true stress jumps from yield to yield and the line does not: in the hourglass, 50 of the 4175 points which look elastic hold 98% of their squared error. (2) CPS8R holds plane stress on average only ([`scripts/fe/README.md`](../../scripts/fe/README.md)). Half the element sizes bring the hourglass from 2.36 to 0.87 MPa on the grid; more load steps gain little.
- *Yielded* means that the equivalent stress has passed Y0 at this step or before (`checks.sh`).
- **Half the element sizes**, hourglass, 45: force 0.003% at most, exact fit **0.60% instead of 0.40%**. So differences of 0.2% between exact fits of one test come from the mesh, twice what was expected, and the exact columns rank nothing below that.
- **The sizing runs** (45, 25 steps) had 22 to 30% largest strain and a force which still rises. The grips of `compliant` yield from a pull of about 1.1 mm; at 3.6 mm they have 1.7% strain and do 20% of the plastic work.

### Where the bias comes from

Exploratory, decided after the results above. 30+45+60, 8 rows removed; `quadratic` is `--method quadratic`:

| | Exact displacements, default | `quadratic` | Noisy, `quadratic` |
|---|---|---|---|
| deep-notched | 0.59; 0.093; 0.25 | 0.40; 0.050; 0.20 | 0.46 (0.29 to 0.54); 0.048 (0.041 to 0.055); 0.13 (0.05 to 0.31) |
| hourglass | 3.34; 0.069; 4.70 | 2.37; 0.055; 3.44 | 2.40 (2.29 to 2.46); 0.075 (0.071 to 0.076); 3.79 (3.60 to 3.96) |
| spline notch | 2.15; 0.018; 1.11 | 1.26; 0.025; 1.22 | 0.75 (0.72 to 0.85); 0.043 (0.009 to 0.047); 0.34 (0.33 to 0.96) |
| D | 1.15; 0.079; 0.47 | 1.57; 0.111; 1.52 | 1.24 (0.79 to 2.98); 0.126 (0.105 to 0.183); 0.97 (0.44 to 3.72) |
| perforated cross | 6.25; 0.235; 1.17 | 4.06; 0.030; 1.89 | 4.33 (4.17 to 4.47); 0.069 (0.063 to 0.114); 1.97 (1.87 to 2.20) |
| compliant | 8.44; 2.724; 37.14 | 10.61; 14.064; 27.91 | 8.87 (8.78 to 8.89); 13.064 (12.418 to 13.246); 26.61 (26.14 to 27.18) |

- **It is the strain near edges, not the areas of the points**: with exact areas the hourglass has 3.64% and the spline notch 1.99%.
- Quadratics take a quarter to a half off the stress error of hourglass, spline notch and perforated cross, and a quarter off deep-notched. They do not help the D or `compliant`, and bring no shape to deep-notched.
- **Not missing states**: for hourglass, spline notch and perforated cross the stress error inside the states which the test sees is about as large as outside (30+45+60, noisy: 2.40 and 2.83; 1.27 and 1.10; 3.78 and 4.03%), although they cover 22, 16 and 67% of the hemisphere against 12% for deep-notched (0.15 and 0.33%).

### Convergence, and what the residual cannot do

- **One noisy test**: only the perforated cross converges from all starts in all repeats. Deep-notched converges from one start in one repeat, the spline notch and the hourglass never.
- **For deep-notched and the spline notch that is formal**: all 8 starts stop at the same end, with parameters equal within 0.5%, and 3000 evaluations instead of 500 leave them there (checked for deep-notched). This differs from stereo DIC on the low region (`anisotropy_fe`), where the ends were far apart.
- **For the hourglass, the D and `compliant` it is real**: starts end in different places, for the D some on the bounds of a3 or a6 with an equibiaxial error of 10 to 30%.
- **The residual does not tell which end is right**, as with total fields it depends on the parameters at which fields and scales were computed last. In 30+45+60 of the D, repeat 1, five starts stop at one good set (stress 1.03%, equibiaxial 2.2%) with residuals of 0.17 and 0.52, and the table has the only start which converged, on a bound, with 0.084 and an equibiaxial error of 10%. The choice of converged first, then the smallest residual, is that of the protocol and was kept.
- `compliant` from displacements ends on bounds. A likely cause is the fit across its slots, see "Gallery"; whether the fits recover without that was not tried (#61).

### Gallery

[gallery.md](gallery.md), by `gallery.py` with the general tool `scripts/stress_states`. Stereo images with `--realistic`, noise 0.41 0.0385, vibration 0.02, one seed, 45 degrees.

- **DIC is about equally good on all shapes**: 0.010 to 0.011 pixels RMS inside and 0.013 to 0.017 at edges, less the mean of each image.
- **The strain fit, not DIC, moves stress states far.** With exact displacements 5% of the points are off by more than 2% (deep-notched) to 50% (`compliant`) of the flow stress; DIC adds little to that.
- **The largest strain is cut** by 5% (deep-notched), 18 to 25% (hourglass, D, spline notch) and 39% (perforated cross), equally with exact displacements.
- **In `compliant` the window of the local fit reaches across the slanted slots**: 8 points to each side, slots 7 to 11 points wide. It makes strips of false strain, up to 0.21 plastic strain where FE has 0.007. Without the points beyond the slot the fit gives 0.008. The strips do 6% of all plastic work after DIC and 30% of that in compression. A property of `src/strain/local_fit.rs`, for any specimen with slots (#61).
- **Most points are nearest to uniaxial tension, but the other states are not always few** (points above 0.002 plastic strain at the last step, FE, exact stress). Uniaxial tension: deep-notched 79.0%, hourglass 82.0, spline notch 81.9, D 79.8, perforated cross 74.6, `compliant` 71.6. Shear, compression and equibiaxial together: 0, 5.0, 0.4, 9.2, 18.1, 25.0%. After DIC, which the third panel of the figures shows (the choice of the author): uniaxial tension 79.3, 84.2, 81.4, 79.6, 72.8, 69.1%; the other three together 0, 4.2, 1.8, 9.7, 19.4, 28.6%. Half and 90% of the points after DIC lie in 17 and 42, 15 and 102, 29 and 93, 24 and 96, 29 and 181, 49 and 198 hexagons of 0.1 flow stress (same order). Points, not plastic work: on one regular grid, so share of the yielding area. Colours are classes with limits at 0.1, 0.5, 1, 2 and 4% (the choice of the author: discrete, readable). Rejected: a continuous linear scale to 6%, on which hexagons below 0.5% looked alike although they hold 2 to 46% of the points of a shape (FE).

### Expectations against results

Written before the first fit. Limits applied to the checks on FE only.

| Expected | Found |
|---|---|
| Half the elements: force 0.1%, exact fit below 0.1% | force 0.003%; exact fit **0.2%** |
| Exact F, 45: deep-notched 0.5 to 1%, all below 2% and 0.15 | deep-notched **2.0%**, without convergence; the others 0.05 to 1.2% |
| Exact F, 45: hourglass and cross below 0.2% in equibiaxial stress | cross 0.14%, hourglass **0.35%** |
| Exact F, 30+45+60: 0.2% | 0.10 to 0.25% |
| Exact displacements, 45: deep-notched 1 to 3%, others 2 to 5%, D the least | 2.4%; 1.8 to 5.7%; **D among the worst** (5.1%), spline notch the least |
| Exact displacements, 30+45+60: deep-notched 0.3 to 0.5%, others 1 to 3% | 0.59%; spline, D and hourglass 1.2 to 3.3%, **cross 6.3%, `compliant` 8.4%** |
| Noisy, 45: deep-notched off by more than 5%, few or no starts converge | **4.2%**; one start in one repeat |
| the same for at least four of the five | stress above 5%: **D and cross only** |
| Noisy, 30+45+60: scatter 0.1% and 0.02, bias larger | scatter 0.03 to 0.6%, below 0.04 in r except `compliant`; bias larger, yes |
| Pairs: hourglass gives a smaller equibiaxial error than 45+90 | **no, larger**: 1.82 against 0.74% |
| Pairs: stress and r no better than 45+90 | stress about equal; **r better** with hourglass, D and spline notch: 0.06 to 0.09 against 0.25 |
| Removed rows: deep-notched 0.1%, most for the D | three angles 0.17 to 0.28% for deep-notched, **2.6% for one test**; the D most, by changing minimum |
| No single test replaces three with noise; exact F does not tell the shapes apart | yes; at three angles yes, but with one test deep-notched and the spline notch are behind |
| Two tests: deep-notched 30+60 best; the best pair of shapes at 45 has the spline notch | yes; **the hourglass** |

### Limits

- One material, one noise level, three repeats. Three values give a range, not a significance.
- The noise is that of DIC without images: no error of the correlation itself, and at edges only the smaller subset. Real edges are worse, which hurts the shapes with tight radii more.
- The pitch follows the picture: 0.12 mm for the spline notch, 0.41 mm for the D. The comparison is of specimens as one camera sees them, not of shapes at one resolution.
- Plane stress. For radii of 0.5 to 1.6 mm in a sheet of 1.5 mm that is not credible, nor is buckling checked.
- The perforated cross and `compliant` were paired at 45 with deep-notched only, and only with 8 rows removed.

## How to run

Shell scripts of this folder; each skips what exists, so a second call resumes. They need `data/shapes`.

```sh
export CCX=$HOME/.local/share/vfm-fe/umat_yld2000/ccx
JOBS=6 THREADS=2 studies/specimens/run_fe.sh data/shapes 45
JOBS=14 THREADS=1 studies/specimens/run_fe.sh data/shapes 30 60 0 90
studies/specimens/checks.sh data/shapes 0 30 45 60 90
JOBS=6 studies/specimens/fits.sh noise data/shapes                       # seeds 100 x repeat + pull
for what in exact linear noisy pairs rows quadratic; do JOBS=2 THREADS=4 studies/specimens/fits.sh $what data/shapes; done
python3 studies/specimens/tables.py data/shapes/fits --short             # and --short 0, --seeds, or nothing for all
# half the element sizes
MATERIAL=yld2000 SHAPE=hourglass PULLS=45 SIZES="0.3 0.0625" scripts/fe/hill_dn.sh data/shapes/hourglass_half data/shapes/hourglass_half/work 3
studies/specimens/checks.sh data/shapes 45 -- hourglass_half
YLD2000_DN=data/shapes/hourglass_half cargo run --release --example yld2000_fe -- control exact ends=8 45
# two tests instead of three: one file each in fits_two, as those of fits.sh
YLD2000_DN=data/shapes/hourglass_noise1 cargo run --release --example yld2000_fe -- control linear ends=0 45+spline-notch_noise1:45
python3 studies/specimens/tables.py data/shapes/fits_two --seeds
# sizes, regions and drawings
MATERIAL=yld2000 PULLS=45 STEPS=25 SHAPE=hourglass PULL=2.0 SIZES="0.6 0.125" scripts/fe/hill_dn.sh data/shapes/sizing/hourglass data/shapes/sizing/hourglass/work 2
uv run --project scripts/fe --with matplotlib scripts/fe/regions.py data/shapes/sizing [--draw studies/specimens/figures]
uv run --project scripts/fe --with matplotlib scripts/fe/draw_shapes.py studies/specimens/figures
uv run --project scripts/stress_states --with gmsh --with scipy studies/specimens/gallery.py data/shapes --threads 14
```

- `regions yld2000 exact` needs stored fits of all five angles and of 30+45+60, so run `control exact` without groups first.
- Heights for `section_force.py` on the hourglass: avoid 2.5 and 12 mm, the horizontal edges of the holes.
- **Times**, Ryzen 9 7950X, shared, single runs: CalculiX for the 30 models 21.5 core hours, 23 to 59 minutes for one model on one thread; the 174 fits 3.7 hours one after another; images and DIC of one shape 3.5 to 5 minutes.
