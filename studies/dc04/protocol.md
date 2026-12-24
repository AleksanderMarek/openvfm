# Protocol: Hill48 on the measured DC04 tests

Written on 2026-12-23 for issue 39, before the first fit of any deep-notched test other than DN-45-3. Changes after that are listed at the end with their reasons. Results are in `studies/dc04/log.md`; the code is `studies/dc04/dc04.rs`.

## What was known when this was written

- The fits of `data/dn45` (DN-45-3) in `docs/records/hill48.md`, all published values of the 2020 paper, and the author's notes and reports of 2018 with parameters of other fits. The settings below are those already used for DN-45-3, not chosen from these numbers.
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
6. **Bending removed.** Routes `prepared+4` and `raw+4` take bending and twist out of F with W from new stereo DIC of the raw images (issue 42), with orders 2 to 6, the opposite sign and W without the thinning as controls. This was decided after seeing that DN-60 alone fails, and by the user, who suspected bending. It covers the six tests of which the raw images are here. DN-30-2 and DN-60-2 were added when the user judged their epipolar error of 4.8 and 4.7 pixels usable; groups are reported with and without them. After the first fits, the planes which give the thinning were narrowed from 2.65 to 1 grid points because of false bending on flat FE sheets; both sets of numbers are in `docs/records/bending.md`. Plain routes and their results stay as they are.
