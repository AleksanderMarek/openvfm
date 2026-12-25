# Design: fixed against total sensitivity fields with a known material

> For agents. People: see [the page on this study](README.md).

Written on 2026-12-23 for the second part of issue 41, before the first of these fits. Changes after that are listed at the end. Results are in [`log.md`](log.md#fixed-against-total-fields-with-a-known-material); the code is `studies/dc04/dc04.rs`, `truth`.

**Question.** On the measured DC04 tests, sensitivity fields of an isotropic material which are never updated (`fixed`) removed the false minima of total fields. That was seen after the failure. Are they as accurate where the truth is known, and does DN-60 alone fail with total fields when the model is exact?

## Material

Hill48 with Ludwik hardening, E = 200000 MPa, nu = 0.3. s22, s33 and s12 follow from the r-values.

| Name | Y0, K, n | r at 0, 45, 90 degrees | From |
|---|---|---|---|
| `notched` | 171.8, 476, 0.455 | 1.22, 1.23, 1.35 | the fit of 30+45+60, `raw`, total fields |
| `dogbone` | 164, 459, 0.43 | 1.89, 1.38, 2.08 | the dogbone tests |

## Strain and noise

- F of DN-30-1, DN-45-3 and DN-60-1 from the DIC displacements (plane fit of width 2.65, prepared load steps), reduced to the modes in time which stand out from noise. It counts as exact. The true stress follows from it, and gives the external work of every virtual field (`Problem::set_balanced_stress`). DN-60-2 is added with exact strain, alone.
- Noise: white noise of the displacements, put through the same local fit, so that F has the correlation and the larger noise at edges which the fit makes. Its size is set for each test so that the RMS noise of F which changes between steps equals that of the real test. Three seeds, different noise in each test. No noise of the force.
- Virtual fields and scales come from the noisy strain, as in a real test.

**What this cannot show.** The strain is not in equilibrium with the known material. Real strain would localise differently, so sensitivities differ. The noise-free part has no smoothing bias. Noise which is the same in all images, or correlated between DIC points, is missing. The model is exact, so nothing is said about materials which are not Hill48.

## Fits

DN-30, 45 and 60 alone, in pairs and together; total and fixed fields; settings, bounds and the eight starts of `studies/dc04/protocol.md`, for exact and noisy data alike.

Sign of the angle: DN-60 alone, 45+60 and 30+45+60, where the material of DN-60 leans the other way than the fit assumes. Exact, and one seed. It reproduces the failure of the real DN-60 if total fields end at negative r-values or on a bound, and fixed fields at plausible ones.

## Measures

- **Stress error**: RMS relative difference of the curves in tension, plastic strain 0.002 to 0.1; the largest over 0, 5, ..., 90 degrees.
- **r error**: largest absolute difference over the same angles. Means at 0, 45 and 90 degrees are shown beside both.
- **True**: within 0.1% and 0.01 with exact strain, within 3% and 0.2 with noise (the tolerances of the protocol).
- **Starts** which end at the best minimum, at a true one, and which converge. A **false minimum** is a converged end which is not true; those within 1% of each other are one.
- **DN-60 fails** if its best fit has a negative r-value or lies on a bound.

## Rule

Judged for single tests, pairs and all three separately. A kind of field **works** for a group if, for both materials,

1. with exact strain, the best of the eight starts is true, and
2. with noise, the best fit of every seed is true.

Then, for the group:

- Only one kind works: use it.
- Both work: fixed fields may replace total ones if neither the mean stress error nor the mean r error over materials and seeds is more than 1.5 times that of total fields. Otherwise total fields stay, with fixed ones as a check for false minima.
- Neither works: no recommendation, however good single cases look.
