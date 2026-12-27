# Protocol: Hill48 on the measured DC04 tests

Written on 2026-12-23 for issue 39, before the first fit of any deep-notched test other than DN-45-3. Changes after that are listed at the end with their reasons. Results are in `studies/dc04/log.md`; the code is `studies/dc04/dc04.rs`.

## What was known when this was written

- The fits of `data/dn45` (DN-45-3) in `docs/agents/records/hill48.md`, all published values of the 2020 paper, and the author's notes and reports of 2018 with parameters of other fits. The settings below are those already used for DN-45-3, not chosen from these numbers.
- The dogbone and bulge curves were looked at, to find units and errors in the files.
- Found in the files: the material angles stored with the tests are 45, 60 and 30 degrees for DN-45, DN-30 and DN-60, which is 90 degrees minus the angle in the name. Thickness is 1.5 mm everywhere (nominal, as in the paper). Force is in N, positive in tension, and equals the load cell file. Force and displacement are synchronous within one image in all ten tests.
- The author's prepared files are not uniform: temporal smoothing was on for DN-45-1, -2, -3 and DN-30-2 only, with windows of 20, 20, 11 and 20 images, and DN-30-2 comes from an earlier DIC run. The Gaussian window has 12 points in DN-45-1, DN-45-2 and DN-30-2, which shifts F by half a grid point, and 13 (centred) in the others; DN-60-2 matches neither well. Load steps equal Table 7 of the paper for DN-45-3, DN-45-4, DN-30-1 and DN-60-1 only.

## Data

| Route | Deformation gradient | Load steps |
|---|---|---|
| `prepared`, the main result | the author's: Gaussian of sigma 2, differences, trimmed | those of the author's files |
| `raw` | DIC displacements, local linear fit of sigma 2.65, no filter in time, no trim | the same |
| `table7` | as `raw` | Table 7 of the paper |

All steps and all points of a file are used. Nothing is removed for being a bad fit.

The paper left out DN-45-2, DN-30-3 and DN-60-3 because they bent out of plane. They are fitted alone, but combined fits use the seven other tests; the same combinations with all tests are reported beside them.

## Fits

- Hill48, Ludwik hardening, E = 200000 MPa, nu = 0.3, large deformation, elastic steps as measured.
- Total sensitivity fields with the defaults (mesh 10 x 10, perturbation 15%, scale 30%) are the main result, the uniform field a comparison. Residuals of several tests are added without weights, so a test with more load steps counts more.
- Bounds: Y0 80 to 300, K 100 to 1500, n 0.1 to 0.9, s22 and s33 80 to 300, s12 45 to 180.
- Eight starts, spread evenly in the logarithm over the bounds, the same for all fits. At most 500 evaluations. The result is the converged fit with the smallest SSR. Starts count as the same minimum if they converged and all six parameters agree within 1%.
- Groups: each test; the tests of one angle; pairs of angles (each leaves one angle out); all angles; and Sets 1 and 2 of the paper, with one test per angle.

## Checks before the results count

1. The new export of DN-45-3 gives the same F as `data/dn45` at common load steps, and a fit which agrees or differs for a known reason. (Done before this was committed: F differs by up to 4.6e-3, because `data/dn45` was smoothed with the shifted window and the new file with the centred one. The new file also has two more load steps.)
2. DN-30-1, DN-45-3 and DN-60-1 together, with the right and with wrong material angles. Expected: the right angles give the smallest SSR and force error.

## Error measures

- **Curves**: true stress against axial plastic strain in tension at 0, 45 and 90 degrees, at 50 strains from 0.002 to 0.1; RMS and mean of the relative difference. Stress follows from the parameters by equal plastic work. Measured curves are the mean of three specimens.
- **r-values** at 0, 45 and 90 degrees; measured as the slope through the origin from 8 to 12% plastic strain, as in the paper.
- **Force** of a notched test: RMS of (reconstructed - measured) over the RMS of the measured force, all load steps, and the mean difference. The uniform virtual field gives this, so it says little about anisotropy; the isotropic material is in the table to show how little.
- **Bulge**: membrane stress against the plastic part of the thickness strain, mean of two tests, from 0.01 to 0.1, and from 0.1 to 0.3, where every hardening law here extrapolates. The strain ratio rb, against 0.77 as published. The model's rb takes xx in the file as the rolling direction, which the files do not say.
- **Agreement with the paper**, for a test in Table 5: curves in the three directions within 3% RMS, and r-values within 0.2.
- The paper's mean difference between two sets of parameters: mean absolute difference of the yield stress over 0 to 90 degrees and equivalent plastic strain 0 to 0.1. The paper does not state its range; its values are 2.7, 1.4 and 1.2% where this definition gives 2.3, 1.2 and 1.3%.

## What each source of parameters has seen

| Source | Seen | Unseen |
|---|---|---|
| Fits of notched tests | the notched tests in the fit | all other notched tests; all dogbone and bulge data |
| Paper, dogbones, yield stresses | flow curve at 0; mean stress ratios at 45 and 90; r at 90 | r at 0 and 45; all notched tests; bulge |
| Paper, dogbones, Lankford | flow curve at 0; r at 0, 45 and 90 | stress at 45 and 90; all notched tests; bulge |
| Dogbone at 0, isotropic | flow curve at 0 | everything else |

So only the bulge test is unseen by all of them. The tests of one angle are repeats, so a left-out test of a fitted angle is a weaker check than a left-out angle.

## Changes

1. **Check 2 failed as written, and its measure was wrong.** The right angles gave the largest SSR of the four orientations (5.5e-2 against 3.1e-2 to 4.6e-2), with force errors equal within 0.4 points. Two of these cases are the same material written twice: exchanging the names of rolling and transverse direction adds 90 degrees, so (60, 45, 30) and (-30, -45, -60) must fit equally well, and so must (30, 45, 60) and (-60, -45, -30). Their SSRs still differ, by 16 and 27%, because sensitivity fields and their scales depend on the parameters. So the SSR of total fields does not rank orientations, and what can be tested at all is only which way the rolling direction leans. Added: `dc04 -- lean`, which fits every choice of signs with the same fixed virtual fields. The angles, fits and other measures stay as they are, whatever it shows.
2. **Cell areas of the raw route.** The rows of the stereo grids are curved, by up to 0.09 mm from a straight line, which `displacement::cell_areas` refuses. The example computes them as parallelograms between the neighbours of each point. The local fits need no straight grid. No result of this route existed before the change; those of the prepared route were known.
3. **Fields chosen by hand.** The uniform field alone does not compare with the second half of Table 5, which used three fields (equations 26 to 28, not scaled). Added as `manual` for the three tests of that table, after the results of the other fields were known.
4. Route `table7` was run for the single tests, the angles alone, 30+45 and 30+60, then stopped to save time: Table 5 needs only the single tests.
5. **Fields which stay fixed.** With total fields, DN-60 alone ends in minima with negative r-values, and 45 and 60 degrees together do not converge from any start, so one of the three left-out angles has no usable fit. Added as `fixed`, for all groups: the fields of `lean`, computed once for the isotropic material. This was decided after seeing the results of total fields, so it is a second analysis, not the main result.
6. **Bending removed.** Routes `prepared+4` and `raw+4` take bending and twist out of F with W from new stereo DIC of the raw images (issue 42), with orders 2 to 6, the opposite sign and W without the thinning as controls. This was decided after seeing that DN-60 alone fails, and by the author, who suspected bending. It covers the six tests of which the raw images are here. DN-30-2 and DN-60-2 were added when the author judged their epipolar error of 4.8 and 4.7 pixels usable; groups are reported with and without them. After the first fits, the planes which give the thinning were narrowed from 2.65 to 1 grid points because of false bending on flat FE sheets; both sets of numbers are in `docs/agents/records/bending.md`. Plain routes and their results stay as they are.

# Protocol: edges, order of the bending polynomial and load steps on the real tests

Written on 2026-12-24 for the real parts of issues 37 and 45, before the first of these fits. Changes after that are listed at the end of this part, with reasons. Data, model, starts, bounds, groups and error measures are those above unless stated.

**Known when this was written**: all of `log.md`, among it `raw` and `quadratic` without removed rows; `prepared` with orders 2 to 6; `raw+2` and `raw+4` for DN-60 alone; the synthetic records in `docs/agents/records/edges-by-kind.md` and `docs/agents/records/load-steps.md`. The proposal `quadratic --ends 8` was itself seen after a decision, so it is tested here, not assumed.

## Questions

1. **Edges.** Do real data support `--method quadratic --ends 8` with total fields as the default?
2. **Bending.** Are orders 2, 3 and 4 equal within the scatter of repeats? If so, the lowest is proposed.
3. **Load steps.** Are the 34 to 39 steps (24 to 47 over all tests) enough?

## Data

- **Images with known parameters**: `full_data_displacement`, `image_clean`, `image_noise1pc`, by the command line with `--trim none`: `linear` and `quadratic`, `--ends` 0 and 8, uniform and total fields. Truth Y0 = 210, H = 1600. Error: the largest of the flow curve in %, plastic strain 0.001 to 0.1. These displacements are smoothed images of one specimen, and `full_data` has been used to tune before.
- **DC04, sound tests**: DN-30-1, -2, DN-45-1, -3, -4, DN-60-1, -2, F from the raw displacements. Rows are removed after the fit and after bending, 8 at each loaded end. Bending is removed on the six tests with W. **DN-30-2 and DN-60-2 have an epipolar error of 4.8 and 4.7 pixels**; the calibration stays as measured, and this is stated beside their results.
- **Load steps**: the steps of the author's files (`all`), both halves (`even`, `odd`; `halves` in `src/strain/load_steps.rs`), and twice as many (`double`): one more image midway between neighbours, from the author's displacement files, which hold every image. F and the bending polynomials are those of all steps; steps are left out afterwards, so the pairing with W cannot shift.
- Groups: each test; 30; 45; 60; 30+45+60. With W: 30, 45 (DN-45-3 and -4), 60, 30+45+60 (all six) and the four tests with a good calibration. Pairs of angles are left out, since 45+60 converges from no start.
- Total and fixed fields. The uniform field does not determine Hill48.

## Measures

- **Distance of two fits**: largest RMS relative difference of the curves in tension (0.002 to 0.1), and largest difference of r, both over every 5 degrees from 0 to 90. This is the measure of the rule for load steps.
- **Scatter of repeats**: this distance between single tests of one angle, fitted the same way. One pair at 30 and at 60 degrees (each with a poorly calibrated test), three at 45.
- **Sound fit**: the best end converged, all r at 0, 45 and 90 degrees are positive, no parameter is on a bound. Others are reported as failed and not used for distances.
- **Unseen force**: error of the uniform force of the sound tests not in the fit, each with its own F.

## Judging

1. **Edges.** The proposal is *supported* if, with total fields, compared with `linear` and 0 rows,
   - on all three image datasets the flow curve error is no larger (to 0.01 points), and
   - on DC04, as measured and with bending of order 3, (a) no sound fit is lost, (b) the mean scatter of repeats over the pairs sound with both is no larger by more than 0.1 points and 0.01 in r, and (c) the mean unseen force error over the single angles is no larger by more than 0.1 points.

   If one fails it is *not supported*. If DC04 changes by less than these margins both ways, real tests do not object, but do not confirm either; without a truth they can hardly do more.
2. **Bending.** Judged with 8 rows removed, for planes and quadratics, total and fixed fields. Two orders are *equal* for a group if both are sound and their distance is no larger than the scatter of repeats at that angle with order 3 (for all angles together: the smallest of the three angles). Order 2 is proposed if it equals 3 and 4 everywhere, or if where it does not the others fail too. If a lower order loses a sound fit which a higher one has, they are not equal. The fit of `raw+3 total DN-60-1` is reported by name. The SSR with fixed fields and the largest bending strain left within 1 mm of the outline are shown beside, not judged.
3. **Load steps.** By the rule: at least 10 steps, and neither half moves the result by more than 0.35% in stress or 0.035 in r. This was made on a model which holds. Here a half also has other residuals of a model which does not, so a change above the limit does not show that the steps are too few. Therefore also:
   - **Path error**: the same residuals (steps, virtual fields, scales) fitted once with the stress integrated through the steps used and once through the doubled ones. This is the error the steps make.
   - The steps are *enough* if the path error is below 0.35% and 0.035 in every sound fit, and *enough for these tests* if it and the change by doubling stay below half of the scatter of repeats. A failed rule is reported as such.

## Expectations

- Edges: changes below 1% in stress and 0.05 in r as before; `quadratic --ends 8` better on the image datasets. DN-60 as measured keeps failing with total fields.
- Bending: orders 2 and 3 equal; order 4 differs in DN-45-3 and DN-60. After rows are removed the largest strain of order 4 near the outline falls to about half. DN-60-1 with order 3 may go either way.
- Load steps: path error below 0.1% with total fields. The halves change by 0.3 to 1%, above the rule in some tests, for the reason above.

## Limits set beforehand

No truth on DC04; two or three repeats an angle, and two of six tests with a poor calibration; one model, which is known not to describe all angles; the scatter contains the differences of the specimens. A small residual or a good force is no evidence of identified parameters.

## Changes to this part

1. **Load steps left out in memory**, after F and bending (`:even`, `:odd`), and not by `load_steps thin`, which copies `steps.csv` as it is, so the numbers of the load steps would no longer fit those of `data/dc04_w`. Decided before the first of these fits.
2. **Path error with other images between the load steps** (one or two later): added after the path errors came out larger than expected, to see whether they depend on the image. It judges nothing.
3. The scatter at 45 degrees is the mean over its pairs. The protocol did not say so; it is set by what the edges question already used.

# Protocol: Yld2000-2D and Hill48 on the real tests, from our own DIC

Written on 2026-12-26 for issue 72, before the first fit of this part and before the lean of the rolling direction was looked at. Changes after that are listed at the end of this part, with reasons.

**Known when this was written**: everything in `log.md` and in `studies/anisotropy_fe/log.md`, so also how Hill48 behaves on both sides and that Yld2000-2D comes back from simulated stereo DIC of 30+45+60 (stress 0.4 to 0.5%, r 0.10) but not from one angle. The paper's Yld2000-2D fits (Table 6). Of the new DIC only pictures, epipolar errors and noise were seen, no parameters.

## Questions

1. Does Yld2000-2D, fitted to the notched tests, give the yield stress **and** the r-value of the dogbone tests against angle, where one Hill48 set does not?
2. Does it predict tests which it has not seen better than Hill48: the left-out angle, and the bulge test?
3. Do the differences between the two models on the real tests have the size which they have on a simulated material which is Yld2000-2D?

## Data

**The main input is our own stereo DIC of the raw images**, `scripts/dic/dc04_displacements.py`. The author decided this on 2026-12-26: nobody can say how the old MatchID displacement files (`.mat`) were processed. No fit had run with those files. They are a cross-check only.

| | Choice | Reason |
|---|---|---|
| Subset, step | 21, 8 pixels, quadratic shape function | equal to the simulated stereo DIC (0.42 and 0.16 mm; the paper has 21 and 7) |
| Grid | the regular grid of the simulated tests, 0.162 mm, 17.6 mm high, notches of the drawing | both sides get the same points and the same section |
| Axes | x through the centres of the two notches in the reference image, y down the image | nothing comes from files processed before |
| Calibration | that of the job files, never changed; the epipolar error is stated for each test | rule of the author |
| Image and force | the same row of `Image.csv` | checked against eight `.mat` files: equal to the last digit |
| Load steps | Table 7 of the paper, image = k + offset - 2 | set by the author in 2020, not from results |
| Strain | linear strain fit, sigma 2.65, all rows; bending removed with order 3 | the defaults of the program |

Points which would need an extrapolation beyond 2.5 steps at an edge are left out and counted. Simulated partner: `data/yld2000_dn/dic1` to `dic3` with the same strain fit and the same removal of bending. The finite element models are not run again. `data/hill_dn` serves for the lean only.

**Tests**: the seven sound ones are fitted. DN-30-3, DN-45-2 and DN-60-3 bent; they are only predicted.

## Which way the rolling direction leans

Nobody knows it. The material angle is 90 minus the pull angle, or the negative of that, seen in the images. It is decided for each test alone, from the strain field and before any fit.

- A mirror at the pull axis changes the lean and nothing else. A turn by 180 degrees changes nothing. So the lean shows only in the part `P` of the logarithmic strain which survives the turn and changes sign in the mirror: `P = (1 + turn)(1 - mirror) / 4`, for e11, e22 and e12 (the mirror also changes the sign of e12). In-plane bending of one sense is not in `P`. A sideways offset of the grips is, with another pattern.
- The same `P` comes from the simulated tests at the same angle (mean of three noise seeds), interpolated to the same median axial strain, for the Yld2000-2D and for the Hill48 material. Slope `s = <P real, P sim> / <P sim, P sim>`: 1 is the lean of the simulation, -1 its mirror image, 0 no signal. Cosine `c` of the two patterns.
- **Clear**: over all load steps with a median axial strain of at least 1%, `s` has one sign, the same for both simulated materials, and the median of `|c|` is at least 0.5 for both. Otherwise **unclear**.
- An unclear test at 30 or 60 degrees is fitted with both signs, and the change is reported. At 45 degrees little signal and little harm are expected; an unclear test there takes the lean of the clear tests, and one group is run with the other sign to show the harm. The sign is never chosen by a residual or by better parameters.

## Fits

- **Models**: Hill48 (6 parameters) and Yld2000-2D with exponent 6 (`Yld2000Rolling`, 10 parameters), both with Ludwik hardening, E = 200000 MPa, nu = 0.3, large deformation.
- **Virtual fields**: total SBVFs with the defaults are the main result. Frozen SBVFs (the nine of `fixed` above, equal for both models) are the check.
- **Starts**: eight for each model, the same for all groups. Hill48: bounds and starts of the first part. Yld2000-2D: `alphas` 0.5 to 1.5 and the law within 50 to 200% of the dogbone curve at 0 degrees, bounds 0.3 to 3 for `alphas`, Y0 50 to 500, K 100 to 1500, n 0.1 to 1, as in `yld2000_fe`. At most 500 evaluations.
- The result is the converged fit with the smallest SSR. Two ends are the same if the curves in tension agree within 0.1% and r within 0.01, since equal materials can have different `alphas`.
- **Second analysis, planned**: Yld2000-2D with its law held at the dogbone curve at 0 degrees, as in the paper. Then the yield stress at 0 degrees is an input and no result.

| Group | Tests | Purpose |
|---|---|---|
| **all** | the seven sound tests | main result |
| set 1; set 2 | 30-2, 45-3, 60-2; 30-1, 45-1, 60-1 | no common test: **scatter of repeats** |
| good | sound tests with an epipolar error below 1 pixel, see change 1 | effect of the poor calibrations |
| 30+45, 30+60, 45+60 | sound tests | predict the angle left out |
| 30, 45, 60 | sound tests | what one angle gives |

Simulated: 30+45+60, the three pairs and the three single angles, each with three seeds.

## Error measures

As in the first part: curves in tension at 0, 45 and 90 degrees (RMS over plastic strain 0.002 to 0.1), r at 0, 45 and 90 against the dogbone tests (scatter of three specimens in the paper: 0.08, 0.09, 0.13), membrane stress of the bulge test to 0.1 and from 0.1 to 0.3, strain ratio rb, force with the uniform virtual field. Added: yield stress at 0.002 and r at every 5 degrees; `r error` is the RMS over the three angles, `stress error` the RMS of the three curve errors. In the simulated tests the truth takes the place of the dogbone tests.

**What the answers mean.** Yld2000-2D *gives both* if its stress error is no larger than that of Hill48 by more than the scatter of repeats, and its r error is smaller by more than the scatter. It *predicts better* if the force error of the left-out angles is smaller by more than the scatter between the tests of one angle. These words order the numbers; there is no limit on accuracy.

## Expectations

- Hill48 on `all`: r near 1.2 at 0, 45 and 90 degrees, as before, and stress within 3%.
- Yld2000-2D on `all`: r at 0 and 90 rises towards the dogbone tests by at least half of the gap, stress within 3%, and the equibiaxial stress nearer to the bulge test than that of Hill48. The scatter of the equibiaxial stress is larger than that of the uniaxial ones.
- The force will not tell the two models apart: less than 0.5 points.
- One angle alone does not determine Yld2000-2D; not all starts converge. Pairs may go either way.
- On the simulated side Hill48 with noise gives what `anisotropy_fe` has, r near 1.2 from 30+45+60, and Yld2000-2D the truth within 0.5% and 0.1.
- The lean is clear at 30 and 60 degrees and unclear at 45.

## Checks before the results count

1. pyvale against MatchID on the same points, for one test at each angle at least: displacements and F, inside and at edges. The fits of the sound tests which have a `.mat` file are repeated with the MatchID displacements, bending as measured on both sides, since those files have no W. If a conclusion depends on the DIC, it goes to the top.
2. The simulated control: Yld2000-2D from 30+45+60 as expected above.
3. If fits do not converge: trace them, look at the singular values of the Jacobian, and switch one suspected cause off at a time (updates of the fields, number of parameters, start).

## Limits set beforehand

One steel, two or three repeats of an angle, two of them with an epipolar error near 5 pixels (see change 1 for a third). The dogbone and bulge tests are the reference, not the truth: their anisotropy changes with strain and neither model follows that. The simulated material is made from the same dogbone and bulge tests. One stereo pair saw one face, so bending is an estimate.

## Changes to this part

1. 2026-12-26, before the lean and before any fit: **DN-45-1 also has a poor calibration**, epipolar error 4.0 pixels, which nobody knew because its images had not been correlated by us before (DN-45-2, bent: 3.7). The group `good` is therefore DN-30-1, DN-45-3, DN-45-4 and DN-60-1, the sound tests below 1 pixel.
2. 2026-12-26, after the lean and before any fit: **the tests do not all lean the same way**, which the rule for unclear tests at 45 degrees did not foresee. Clear: DN-30-1 and DN-30-2 (+), DN-30-3 and DN-45-4 (-). By the rule DN-60-1, DN-60-2 (both +) and DN-60-3 (-) are unclear, because the Hill48 simulation has another pattern at 60 degrees, but the repeats show that DN-60-3 is the mirror image of the other two (cosine -0.80 and -0.71, and +0.74 between those two; the same at 30 degrees: -0.87, -0.90, +0.97). DN-30-3, DN-45-4 and DN-60-3 are the three tests of one day, 25 June 2018. So an unclear test takes the lean of the tests of its day: DN-45-3 is + like DN-30-1 and DN-60-1, tested with it. DN-45-1 (and DN-45-2) has no such partner; it takes +, the lean of five of the other six sound tests, and nothing else supports this. Fits with the other sign: `all` with DN-45-1 turned, with DN-45-3 turned, and with DN-60-1 and DN-60-2 turned.
3. 2026-12-26, after the first real Yld2000-2D fits with total SBVFs: **`half` added.** The groups with tests at 30, 45 and 60 degrees did not converge from any start (500 evaluations), on simulated data they did. `cycle` showed the cause: with the fields held, every fit converges in a few steps, but each update of the fields moves the minimum, and on the real tests the minima end in a cycle: each second update gives the same minimum again, on two sides of the point where fields and minimum agree. `half` computes the fields at `p`, fits to the minimum `q`, and moves `p` by half of the way to `q`, until `q = p` within 1e-4. A fit with the usual updates which converges ends at the same condition, so this changes the way and not the result; that is checked where both converge. `half` is run for every model, group and set. Where `total` does not converge, `half` takes its place as the result, and both are reported.
4. 2026-12-26, after the real `half` fits, for time only: on simulated data `half` runs for 30+45+60 and for any group in which `total` does not converge, not for every group. Where both converge (seven Hill48 groups of the simulated tests, every real Hill48 group, 30+45, 30+60 and 45+60 with Yld2000-2D on the real tests) the parameters are equal within 0.006%, within 0.05% for Hill48 on the real tests at 60 degrees alone and Yld2000-2D on those at 30.
5. 2026-12-26, after the fits of change 3: **a second solution was looked for, because the MatchID displacements ended there.** It has `alpha_3` at the lower limit of 0.3 of this protocol, or near 0 if the limit is taken away (`DC04_LOWEST=-0.5`), and it is also a point where fields and minimum agree. No start of `all` found it. The rule "converged fit with the smallest SSR" cannot decide between the two: each SSR belongs to its own fields, and the perturbation of a parameter is a share of its value, so the field of `alpha_3` fades as `alpha_3` goes to 0. So `weigh` evaluates both with common fields. The main result stays the solution which the starts found, and the second one is reported beside it wherever r is given.
6. 2026-12-26, for time only: fits which could not change a statement were left out. With the law held: only `all`, `set1`, `set2` and `good`; half for `set2` was stopped after 28 minutes without an end. Frozen: `all`, `set1`, `set2`, `good`, one group with the other sign, and 30+45+60 of the simulated tests. Total: not run for `keep` and `matchid`.

# Forward check of the r-value at 45 degrees, 2026-12-26

Written before any forward run. Issues 72 and 73. **Question**: the dogbones say r = 1.38 at 45 degrees, the notched fit 1.93. Which one agrees with the strain of a notched test when the test is run forward? Neither is assumed right.

## The forward run

- **Model**: the sheet between two cuts at y = -15 and +15 mm, where it has its full width (the notches end at 11 mm). Eight-node shells, `S8R`, 1.5 mm thick, flat before loading: the initial shape of the real sheet, 0.013 to 0.016 mm RMS, is **not** in the model. The notches have the measured centres and radii.
- **On both cuts**: Ux, Uy, Uz and the rotation about x, at each node and load step. All other edges are free. Values come from one polynomial for each component, cut and load step, fitted to the DIC points within 1.5 mm of the cut: order 5 along x, order 2 along y. This is the smoothing along the cut. In time nothing is smoothed if the unloaded images show that the noise of the fitted values is below 0.1 um in the plane.
- **From the face to the middle**: `u_mid = u_face + (h / 2) grad w`, and w plus half of the thinning, as in `src/strain/bending.rs`. The way back is the same with the opposite sign.
- **DIC of the whole visible sheet**, up to 17 mm from the middle, settings and calibration as before.
- **Full levelling**: images of the test before loading are deformed with the motion of the face of the model, seen through the calibration of the test, and correlated against the same reference image with the same settings; then the same grid, levelling and strain fit (planes, sigma 2.65). The deformed images come from *other* unloaded pairs than the reference, so they have the noise of the cameras. Bending stays in the strain on both sides.
- **Load steps compared**: every fifth and the last. The FE runs through all.
- **No material parameter is changed.** Lean of the rolling direction as found before: DN-45-3 +, DN-45-4 -.

| Set | r at 45 degrees |
|---|---|
| dogbone and bulge, Table 4 of the paper | 1.35 |
| notched fit, main solution | 1.93 |
| notched fit, second solution with alpha 3 at 0.3 | 1.92 |
| notched fit, second solution without a limit | 1.94 |
| Hill48, notched fit | 1.25 |

## Measures

Logarithmic strain, predicted less measured, in microstrain: **width strain (11) first**, then 22 and 12. RMS and mean over

- **middle**: |y| at most 5 mm and at least 3 mm from the notches,
- **near the notches**: |y| at most 5 mm and at most 2 mm from them.

Also: width over thickness strain within 1 mm of the notch at half height (`notch_ratio.py`), and the force, RMS and mean in %. **Noise level**: the same RMS between unloaded images.

## Stages

1. A flat test with shells and with plane stress elements, both UMATs, and two meshes.
2. **Control at 45 degrees.** Simulated tests of the whole sheet, 75 mm between the grips, with a bending of the size of the real one, through the cameras and speckles of DN-45-3: one with the dogbone and bulge set, one with the main notched set. Forward runs of the first: true material with exact and with DIC values on the cuts; then, with DIC values, the notched set, Hill48, and the Yld2000-2D set identified from the noisy simulated tests (`sim1`, 30+45+60). Of the second: true material and the dogbone and bulge set, with DIC values. The second also shows whether the reading beside the notch holds for r = 1.93, which lies outside the six known values.
3. DN-45-3, then DN-45-4, all five sets.

**Stop rule.** Stop after stage 2 if the wrong set (1.93 for 1.35, and the reverse) has an RMS difference of the width strain in the middle, last load step, of less than **twice** that of the true material with DIC values on the cuts.

## Expectations

- Shell and plane stress: force within 1%, strain in the middle within 100 microstrain.
- True material: below 150 microstrain RMS in the middle, near the noise; exact and DIC values on the cuts differ by less than 100.
- The two r-values differ by about 1000 microstrain in the middle and several times that beside the notches, where the width strain follows r almost directly. So the control separates them.
- Hill48 differs from the dogbone set by less in width strain at 45 degrees than the notched set does, because its r at 45 is similar.
- Real tests: no set comes down to the noise. The best one is open. DN-45-3 and DN-45-4 may prefer different sets, since they read 1.90 and 1.55 beside the notch.
- The force separates the sets by less than 3%.

## Changes to this part

1. Before any forward run: **order 12 along x and 3 along y for Ux and Uy** on the cuts instead of 5 and 2. Order 5 missed Uy of DN-45-3 by 8 um RMS at the last load step, with a pattern; order 12 misses it by 0.5 um. For Uz it stays 5 and 2.
2. Before any result was compared: **one more measure**, the place of the measured strain between the predictions of the dogbone set (0) and the notched set (1), by least squares over a region. The control must give 0 and 1.
3. Before any result was compared: the motion of the cuts passes through the load steps without corners (a cubic which does not overshoot), in 12 increments each. With corners CalculiX cut each load step several times. Trials on a coarse mesh (800 elements) for this had only their force looked at: within 2% for the last load steps.
4. Before any result was compared: **solids `C3D20R`, one layer, written directly instead of `S8R`**. CalculiX turns `S8R` into the same solids, but its equations between the nodes left residual forces beside the cuts which no iteration removed, so runs with the real motion stood still at the last load step. The motion of the middle and the slopes are given to the nodes of both faces: normals stay straight and normal on the cuts, the thickness is free. Elements of 1.4 mm, 0.45 mm at the notches.
5. **After** the results of DN-45-3 and of two sets of DN-45-4: DN-45-3 once more with the rolling direction leaning to the other side, dogbone and notched set, because its sign rests on the day of the test. The main result keeps the sign found before.

# Differential hardening, 2026-12-27

Written before the first fit. The three truths were made, and the FE runs had started; no fit and no strain of them had been looked at. **Question of the author**: the measured yield surface changes shape with plastic work (differential work hardening). Can that explain what fits with a *fixed* Yld2000-2D surface show on the real notched tests?

| | r at 45 | equibiaxial stress over that at 0 | strain ratio rb |
|---|---|---|---|
| dogbones and bulge test, 5 to 60 MPa of plastic work | 1.43 to 1.22 | 1.11 to 1.25 | 0.96 to 0.72 |
| real set 1, free fit (`yld`) | 1.94 | 1.08 | |
| real set 1, bulge point 1.130 and 0.77 and the law at 0 degrees held (`bulgelaw`) | 1.63 | held | held |
| fixed truth 1.35, simulated with noise, `yld`; `bulgelaw` | 1.33; 1.32 | 1.13 | |

## Truths

`studies/dc04/hardening.py truths`. Stress ratios at equal plastic work and slopes of the transverse strain at 12 levels from 5 to 60 MPa (p 0.022 to 0.187), mean of the specimens, then a parabola in the logarithm of the work, then eight alphas at each level. Constant outside. Flow curve at 0 degrees 164 + 459 p^0.43, exponent 6, E = 200000, nu = 0.3.

- `fixed`: the set of the paper at 10 MPa, as in data/yld2000_dn. The control.
- `biaxial`: only the equibiaxial stress ratio follows the measurement; the other seven properties are those of `fixed`.
- `full`: all stress ratios, all r-values and rb follow the measurement.

The deep-notched specimen of data/yld2000_dn: the same three meshes, pulls (30, 45, 60 degrees) and 50 load steps.

## Fits

30+45+60 together, exact F: `yld`, `bulge`, `yldlaw`, `bulgelaw` and `hill`, all `half`, eight starts, bounds as before. `bulge` holds 1.130 and 0.77 as in the real fits, though the truth changes. As measured: the same images, noise and strain fit as `sim1`, for `full` and `fixed` at least. SSRs of different sets only with common fields (`weigh`).

**The truth has no single r at 45.** A fit is compared with the mean over the plastic work of the three tests (each increment of work counts at its own level), and with the range over the levels in which 90% of the work is done.

## The measure

*Share* = (r at 45 of the fit of `full`, less that of the same fit of `fixed`, less the difference of the two truths at the mean level) / (r at 45 of the same real fit, less 1.38 of the dogbones, less the error of the same fit of `fixed`). So 1 means that differential hardening produces the whole excess, 0 nothing. It is taken for `yld` (real excess 0.56) and `bulgelaw` (0.25), from exact F; the measured route is reported beside it.

| | For the hypothesis | Against | Else |
|---|---|---|---|
| r at 45 | share at least 0.5 in both `yld` and `bulgelaw` | below 0.2 in both | mixed |
| Equibiaxial stress of `yld` | below the mean of the truth by at least 0.025 (half of the real 0.05) | not below it by 0.01 | mixed |
| Whole field: fitted fixed set (`bulgelaw`) under the motion of `full`, RMS of 11 at the last step | at least 400 microstrain, about half of the real 751 and 963 | below 200 | mixed |

The hypothesis explains the real tests only if all three are *for*. It is rejected as the main cause if r at 45 is *against*, whatever the others say.

## Expectations

If the hypothesis is right:

- r at 45 of `full` ends **above every value the material has** (above 1.43), because the fit trades it for the biaxial strength which it cannot let grow, and the constraint of the bulge test lowers it again, as in the real tests.
- The free fit puts the equibiaxial stress too **low**, near 1.10 or less.
- The SSR of `full` with exact F is many times that of `fixed`, and holding bulge point and law raises it further, by more than in `fixed`.
- `biaxial` shows most of the effect, since the biaxial ratio changes most.

What I think is more likely, before any fit: a fixed surface fitted to a changing one gives a mean of it. So r at 45 stays within 1.25 to 1.45, and the equibiaxial stress near the value at the mean level of work, about 1.15, which is *above* 1.13 and not below. The r-values of the material fall with work, which alone pulls the fitted r at 45 down, not up. The SSR rises clearly. The strain error is a few hundred microstrain.

Checks which must hold first: `fixed` with exact F returns its truth within 0.05 in every r and 0.5% in stress; the forward run with the truth itself gives the strain of the truth within 20 microstrain.

## The forward run

The elements of the truth's own mesh whose nodes are all within 15 mm of the middle, with the motion of `full` at 45 degrees on every node of the two cut edges, free elsewhere, plane stress. Sets: `full` itself (control), the fits `yld` and `bulgelaw` of `full`, and the reference set `fixed`. Exact logarithmic strain on a grid of 0.14 mm, all points up to 14 mm from the middle, last load step; also for the 17.6 mm of the measured region. The real numbers contain DIC noise, bending and the strain fit, about 100 microstrain in 11.

## Changes to this part

1. 2026-12-27, after the fits with exact F and the first forward runs of the three truths, before any run of this one: **a fourth truth, `early`**, is `full` with the measured change followed from 2 MPa instead of 5. Reason: half of the plastic work of the notched tests is done below 7.5 MPa, a third below 5 MPa, where the shape of `full` stands still while the measured equibiaxial ratio still rises from 1.06 to 1.11. The bulge test is less certain there. The rules above stay with `full`; `early` shows how much this choice matters.

# Shapes with shear instead of the notched test at 45 degrees, 2026-12-27

Written before the first fit of this part, while the FE runs were going. **Question of the author**: notched tests cover only tension to about 0.8 (mean of s11 and s22 over the flow stress). How much can the model patch from shear to tension or plane strain, without a biaxial test? So: if the test at 45 degrees is a shape which also has shear, does a fixed Yld2000-2D surface then give the equibiaxial stress and r at 45 by itself?

**Known already**: the fits of 30+45+60 (`yld` on `full`: r at 45 2.97, sb/s0 0.969; on `fixed` right). For a material which is the model, each shape alone gives the surface with exact F within 0.5% in stress (`studies/specimens/log.md`). So `fixed` is a control here, and `full` is the question.

## Data

Truths `fixed` and `full`, as above. At 45 degrees: perforated cross, D and hourglass, with mesh, pull and 50 load steps of `data/shapes` (largest strain about 25%), through the UMAT of the notched tests. Exact F at all points of the region, no rows removed.

Sets: 30+45+60 (reference; it must repeat the log), 30+60, 30+60 with each shape at 45, each shape alone, notched 45 alone. **Cut set**: the best shape once more, ending at the load step where its largest plastic strain at an integration point is nearest to that of notched 45. "Best" is the 30+60+shape with the smallest E below, for `yld` on `full`.

Models `yld`, `bulge`, `bulgelaw`, half updates, eight starts.

## Measures

1. r at 45 and sb/s0 of the fit, less the mean of the truth over the plastic work of *that* set. Beside it the truth at 5, 10, 20 and 40 MPa.
2. *Gap closed* = 1 - |error of the set| / |error of 30+45+60|, for `yld` on `full`, for each of the two.
3. E: RMS error of the flow stress in MPa at equal plastic work, 10 and 20 MPa, over shear, tension at 45, plane strain and equibiaxial tension: eight numbers. All four lie on one line of the surface, s11 = s22 in material axes with shear s12. In each the direction of stress is held, that of plane strain is the direction where the *truth* at that work has no width strain. The error is that of the larger principal stress.

A set is **not determined** if fewer than 4 of 8 starts converge to the best end, or if an alpha is on its bound. Its numbers are reported, but it cannot count as help. (The reference itself has alpha 6 on its bound.)

## Rules, `yld` on `full` with exact F

| | |
|---|---|
| **It helps** | 30+60+shape closes at least half of both gaps, E is below that of the reference, and the set is determined |
| **It helps in part** | the same for one of the two, and the other does not get worse |
| **It does not help** | neither |
| **It harms** | an error of either grows by more than a quarter of the reference error, or E grows |

- The answer to the author is "yes" only if the *cut* set also helps: otherwise the gain may be one of more strain.
- Control: on `fixed` every set gives r at 45 within 0.05 and sb/s0 within 1%. If a determined set does not, the shape cannot be judged on `full`.
- **Measured strain** is done only if a set closes at least half of one gap, determined or not. Then: does the set still close half of that gap from exact displacements with the default strain fit, and from stereo DIC near 0.02 pixels? No limits on noisy results, sizes only.
- A shape alone is reported and does not decide.

## Expectations

- **Partly.** Shear fixes the other end of the line, but the strain in these shapes is spread over more work, so the change of the surface is seen more, not less. For 30+60+cross I expect r at 45 near 2.0 and sb/s0 near 1.05: about half of each gap. D and hourglass less, the D least since only 3% of its work is shear or compression.
- 30+60 alone is worse than the reference and may not be determined.
- Cross alone: nearer to the mean of the truth than with 30+60, r at 45 about 1.6, sb/s0 about 1.10, because it sees all states itself and cannot trade them.
- SSR on `full` is higher with a shape than without: more states contradict one fixed surface.
- The cut set gives sb/s0 lower than the whole one, since the truth at lower work is lower.
- After the strain fit the cross loses most of the gain (its stress error on a right model grew from 0.05% to 4 to 6%).

## Changes to this part

1. After all fits with exact F, before any run of these two controls. **A clue in the results**: the shapes do 54% (cross), 40% (D) and 30% (hourglass) of their plastic work below 5 MPa, the notched tests 33%, and there the surface of `full` stands still by construction. The cross alone returns sb/s0 1.109 and r at 45 1.40, the values of the truth at 5 MPa. So it may look right because it sees little of the change, not because of its stress states. Two controls, rules unchanged:
   - **Notched tests cut** where the share of their work below 5 MPa is that of the cross, as `30-low` and so on. If the cut 30+45+60 is as good as the cross alone, low work is the reason and not the states. Expected: better than the whole notched tests, but not as good as the cross.
   - **Truth `early`**, whose surface changes from 2 MPa, for cross and hourglass, alone and with notched 30+60, `yld` and `bulgelaw`. Expected: the shapes alone get worse than on `full`.
2. The rule for the cut set names the set with the smallest E, the hourglass (20.6 against 21.6 MPa). The cross was cut too, since it is the only one which meets the rule "it helps".

# Notched tests stopped earlier, 2026-12-27

Written before the first fit of this part. **Question**: if the change of the surface with plastic work biases r at 45 in the real tests, a fit to the first load steps only should bias it less. No new FE and no new DIC: the history is cut, the fit is run again.

- **Where to stop**: at the load step where 45, 54 or 70% of the plastic work of the test was done below 5 MPa (about 33% in a whole test). 54% is the share of the control in the part before.
- **Real tests**: set 1 (DN-30-2, 45-3, 60-2) and set 2 (DN-30-1, 45-1, 60-1). Plastic work from the strain of the test and the set with bulge test and law held.
- **Simulated tests**, pulls 30, 45 and 60: `full`, `early` and `fixed` with exact F; `full` and `fixed` with noise near 0.02 pixels, three seeds. `fixed` shows what the shorter history does by itself. `early` has no part below 5 MPa in which the surface stands still.
- Models `yld` and `bulgelaw`, half updates, eight starts. Fewer than 4 of 8 starts at the best end: not determined.

**Reading**: the change of r at 45 from the whole test to 54%, less the change of `fixed` with noise. A fall towards the dogbones (1.38) in both real sets, larger than the scatter of `fixed` between seeds, supports the changing surface. It does not prove it: errors of calibration and bending which grow with the load would do the same. No fall does not rule it out, if `early` does not fall either.

**Expected**: `full` 2.97 to 1.80 (known), `early` falls less, `fixed` stays within 0.05 with exact F and within 0.15 with noise. Real, `yld`: from 1.94 and 1.86 to about 1.7. `bulgelaw`: less than 0.1.

## Change 1: early load steps without weight

Before any fit with it, after most fits of the part above. The author's objection: the fit gives late load steps little weight (moments below 5 MPa carry 38 to 49%, above 20 MPa 5 to 6%), so cutting them may change little. The opposite test: **the early load steps leave the cost function**, and the stress is still integrated from the first one. Their virtual fields are set to zero after every update; the scale of a field stays, since it comes from the largest 30% of its internal work.

- First load step which counts: the one where the median plastic work of the points reaches 5 or 10 MPa. As a check of the code also step 0, which must repeat the usual fit.
- Same tests, models, starts and reading as above.
- **Expected**: `fixed` with exact F stays right; with noise its scatter grows, since fewer load steps are left. `full`: r at 45 falls from 2.97 too, because one surface now has a smaller range of plastic work to describe, and towards the lower truth at high work (1.37 at 20 MPa). If the changing surface is also the cause in the real tests, their r at 45 falls from 1.94.

# Cost against r at 45 degrees, 2026-12-27

Written before the first curve. **Question**: do the notched tests ask for r at 45 of 1.94, or do they hardly determine it? The same for the biaxial stress ratio sb/s0.

- **Curve**: the property is held at each value of a grid, the other nine parameters are fitted, and the lowest SSR is kept. Every value is reached from both sides.
- **Fields**: SBVFs change with the parameters, so costs of fits with their own fields cannot be compared. All ten SBVFs of the free model, with their scales, are frozen for a whole curve. The field which reacts most to the held property stays in the cost.
- **Frozen at two materials**: the free fit, and the fit with the property held at another value: 1.38 and 1.13 (dogbones, bulge test) for the real tests and `full`; 1.94 and 1.08 for `fixed`, so its second fields are those of a wrong material.
- **Tests**: real sets 1 and 2; `fixed` and `full`, exact F and three seeds of noise near 0.02 pixels. Notched tests at 30, 45 and 60 degrees. Law free, all load steps.

**Reading**:

- The rise of SSR above the lowest one, from r of the lowest cost to 1.38. In `fixed` with noise the same distance from its lowest cost shows what a rise means when only noise is present. SSRs of real tests also hold model error, so no confidence interval is made from them.
- Flat in the real tests: 1.94 means little. Steep: the tests contradict 1.38 for a fixed surface, and model or measurement is wrong. The curve cannot tell which of the two.
- If the lowest cost moves with the fields towards the value at which they were frozen, the fields steer the answer.

**Expected**: `fixed` lowest at 1.35 with both fields, within 0.02 for exact F and 0.1 with noise. `full`: steep, lowest near 3 with its own fields and lower with those frozen at 1.38. Real: r at 45 well determined, lowest at 1.8 to 1.95 with both. sb/s0 much flatter than r at 45, since the notched tests do not reach biaxial tension.
