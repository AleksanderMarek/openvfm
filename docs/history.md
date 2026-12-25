# How the project got here

The story from the first Rust version (2026-12-22) to the present state (2026-12-24), by theme. Faults which were found and repaired are told only where they teach something. Numbers with their conditions are in the [records](records/README.md), conclusions in the [lessons](lessons/README.md).

**The full original texts** of all records, with the tables left out since, are in commit `69bb5ac` (2026-12-24): `git show 69bb5ac:docs/records/bending.md`.

## In short

- **Speed is solved for now.** An identification with von Mises on 16896 points and 50 steps went from 9.9 s to about 5 ms with the uniform field (small strain, from a start close to the solution).
- **Accuracy of the solver is not the limit.** With exact F the flow curve is right within about 0.1%.
- **The step from displacements to strain is the limit**, near free edges: 1.6% with the uniform field and 0.8% with total fields on the demonstrator, about 3% at tight notches.
- **On real DC04 the model is the likely limit**: tests at different angles give different Hill48 parameters, as they would if the material followed Yld2000-2D.

## 1. A fast solver which is also right

The first Rust version was slow and wrong. It returned H = 1477 on `full_data`, because the optimiser's step for its derivatives was below the resolution of the numbers. Once repaired, the same stress code gave the reference: 211.44, 1244.0 (E = 200000, small strain).

The fast version followed on the same day. A new form of the return mapping gave a factor of 6.5 and SIMD another 6.5; the memory layout, the first suspect, gave 1.14. Single precision was tried and dropped: 1.4 to 1.7 times faster, but the fit no longer converged from a far start. ([record](records/von-mises-speed.md))

Large deformation became data preparation: strain increments in the material frame, and weights mapped once. The stress update is the same as for small strain. This removed most of the low bias in H on `full_data` (1281 to 1525 with E = 205000).

Sensitivity-based fields agree with an independent Python version, and with the MATLAB reports within 0.5 MPa in H for total fields. For incremental ones the difference is up to 1.8 MPa. With large deformation, most of that comes from MATLAB, which most likely pairs the transposed stress with the virtual gradient. Its effect is 0.15% of H here and would grow with shear. ([record](records/sensitivity-fields.md#transposed-stress-in-matlab))

Hill48, Ludwik, Swift, Yld2000-2D and Voce came next, each with a readable scalar reference. The [present times](speed.md) are the result.

## 2. Which E made the data

The 2020 reports used 205000 for the image dataset. The DIC data could not tell whether that is right: the residual was lowest near 202000, and H came closest to the truth with the wrong 205000. The FE displacements behind the images did: **E = 200500**, with 65 N² against 39000 N². A wrong E is absorbed by the hardening, most of all with incremental fields. ([record](records/displacements-from-images.md#the-fe-model-behind-the-images-has-e--200500))

**User's decision**: E and nu are identified separately, from elastic images or unloading, never in the plastic loop.

## 3. From displacements to strain

This is the longest part of the story, and it is not finished.

1. **Gaussian smoothing, as in MATLAB, loses 100 MPa of H without any noise.** Nearly all of it arises where an edge cuts the window. Fitting planes instead of averaging repairs most of that. ([record](records/smoothing-and-local-fits.md))
2. **Planes became the default**, sigma 2.65 points, all modes in time, chosen on one specimen.
3. **A second specimen with tight notches** showed the limit: Y0 is 3% low even with exact displacements. The rule for the width looks at noise only and cannot see this. ([record](records/calculix-second-specimen.md))
4. **Filtering in time** helped on the first specimen and broke incremental fields on the second (H +37%). It is off by default.
5. **Quadratics near edges** cut the error on exact displacements from 1.62 / 0.74 to 0.20 / 0.22% on the demonstrator. They missed the rule set beforehand with noise at tight notches, for total fields, by 0.03 points and by 0.17 with raised noise. There the errors of the plane and of noise partly cancel. ([record](records/free-edges.md))
6. **Telling edges apart** found the culprit for anisotropic materials: the four corners where a notch meets a loaded end, 2% of the points. With quadratics, removing rows at the ends cures it on exact displacements. No candidate met the rule, and the real tests did not support it. ([record](records/edges-by-kind.md))

**Where it stands**: the default is the plane. The user decided for quadratics near edges on 2026-12-24 (issue 57). The full comparison then came out less favourable (`image_clean`, incremental fields: H from 1599 to 1451; first specimen with new noise, total fields: 0.15 to 0.85%), so **it is paused and waits for the user**. The user's principle holds in either case: the fit for an experiment is chosen on simulated data of that experiment.

**Do not try again without a new idea**:

| Tried | Why not |
|---|---|
| Removing the two outer rings of points | Flow curve 3.6 to 4.4% off on the demonstrator, worse than any smoothing (issue 37) |
| Averaging neighbouring load steps | Incremental H 1894 instead of 1612 |
| Cubic fits with a wide window | H 1669 ± 104 at tight notches (uniform) |
| Planes of width 2 | With noise and the uniform field, half the worst error on the demonstrator and more than twice it at tight notches |
| Orders 5 and 6 for bending | More noise and larger values at edges for little residual |
| A DIC step of 4 pixels at edges | No gain |

## 4. Noise

Noise biases the parameters far more than it scatters them, so repeating a test does not show it. The reason is geometry: stress averaged over a convex surface lies inside it. How noise changes between load steps matters more than its size, which is why `image_noise1pc`, with one pattern fixed to the pixels, looked harmless. ([record](records/noise-bias.md))

- **Unloaded images** remove the noise of the reference. About 10 are now standard.
- **Holding the stress through false elastic steps** gains 1 to 2% in H with the default fit, and is wrong for tests which really unload. The user keeps it off. ([record](records/elastic-unloading.md))
- **User's decision**: studies put noise on the grey levels, depending on grey level and new in every image, and send it through the whole chain. White noise on strain is only for comparison with papers.

The 2017 paper ranked incremental fields first and our study ranked them last. The scale of the residuals explains the ranking: 15% in the paper, 30% here. The paper's H at high noise comes out only if a point loses its plastic strain at a false elastic step, a likely fault of that code. ([study](../studies/paper_2017/log.md))

## 5. Our own data, from FE to images

The project began with two datasets from MATLAB and could not make its own. Now it can:

- **CalculiX** matches Abaqus within 0.06% in force, but only with eight-node elements in a thin model. Mesh, element and increments move the flow curve by at most 0.1%. ([records](records/fe-convergence.md))
- **pyvale** renders the images and correlates them, in 2D and stereo. The images add no measurable error. pyvale is a core dependency ([ADR 0001](adr/0001-pyvale-for-images-and-dic.md)); patterns come from the user's `speckle`.
- **Stereo** gave two rules, both from faults which the errors inside the specimen did not show: use axes which tilt with the sheet, and leave out points with less than 0.6 of their subset on the specimen. ([record](records/stereo-dic.md))
- **Ideal images were too good**: 45% of the real scatter of static photographs. Matched to photographs of 2018, virtual images have 83 to 91% of it, but less near edges. ([record](records/realistic-images.md))

**The demonstrator** joins all this in one command, for trust: truth, tolerances and predictions were committed before the first fit. The [document](demonstrator.md) shows that preprocessing is the largest error. Its history needs a plain statement:

- The first run met 21 of 24 tolerances, 16 with realistic images. One miss was the flow curve from exact displacements, 1.63% against 1%.
- On 2026-12-24 **the user removed the limits on flow curves from displacements and DIC, and on the spread between seeds**, with the results known: data are noisy, and a limit makes sense only on F directly from FE.
- The present 11 of 12 (8 of 12 realistic) therefore does not mean that the chain improved. The curves are as before: 1.36 / 0.74% for the worst seed, against 1.34 / 0.73%.

## 6. Bending

The solver needs the strain of the middle of the sheet, and DIC sees one face. Second derivatives of W give the difference. The correction is real: the opposite sign fits worse in all six DC04 tests. How strong it should be near the outline is not verified. ([record](records/bending.md))

It began with a polynomial of order 4. On the flat sheet of the demonstrator that raised the residual up to 14 times, so **the user chose a lower order; it is 3**. The price: with total fields, some DN-60 fits reach the good minimum only with order 4 or 5.

## 7. Anisotropy and the real tests

**With one uniform field Hill48 is not determined.** At 45 degrees a mirror solution leaves 0.3 N. Total fields find the material from all 30 starts on exact data. ([record](records/hill48.md))

**DN-45-3 reproduces the paper** within 5.1% in every parameter. The other angles do not agree with it, and DN-60 with total fields ended at an absurd minimum. The explanations were tested one after the other:

| Suspect | Test | Outcome |
|---|---|---|
| Method, geometry, angle, noise | FE specimen of a true Hill48 material | Recovered at every angle within 0.4% on exact data, DN-60 too: not the cause |
| Bending | W from the raw images | DN-60 recovers with prepared data, one of its two tests only at order 4 or 5; the angles still disagree |
| Wrong yield criterion | Hill48 fitted to FE of a Yld2000-2D material | The same pattern of r-values: enough to explain it, with total fields. Mixed with fixed fields |
| Preprocessing at edges | Quadratics and removed rows on the real tests | Does not help |
| Too few load steps | Half of the steps | Not shown: noise and a wrong model raise the same alarm |

So the wrong criterion is the best explanation, and not a proven one. The log of the [study](../studies/dc04/log.md) has the details, that of the [FE tests](../studies/anisotropy_fe/log.md) the counter-check.

**Yld2000-2D** is recovered from one exact test at 45 degrees with total fields, but the fit of the real one is not established. ([record](records/yld2000.md))

## 8. Load steps

No limit on the strain increment tells whether a test has enough steps. The first rule, a threshold set on one group of tests, failed on another with 25 and 83% false alarms. The second repeats the fit with half of the steps, and passed on new data, though it warns for good DIC data of Hill48 with the uniform field, which it should not. It is not valid for incremental fields, and on the real tests nearly every fit fails it (5 of 38 pass). **The user keeps `--check-steps` off**, as guidance. ([record](records/load-steps.md))

## Decisions by the user

Those above, and:

- **Trust first**: the demonstrator (issue 29) before identifiability (26). The user deferred 26 and wants to start it differently: do not start it.
- **Total fields** are preferred to incremental ones.
- **Never adjust a measured calibration.** Report the error, or call the data unusable.
- **No limits on parameters or flow curves from noisy data**; report sizes and scatter.
- **Few and small software tests** in the core, and no scheduled runs. Data for unit tests stay tiny, full datasets stay local (33, 34).
- **Deep-notched specimens** for now. Tests at several angles are made synthetically (28). DN-30 is material angle 60 in the code, DN-60 is 30.
- **No work** on the VFM module of pyvale, nor in the `speckle` repository.
- **GPU (9) is postponed**; kernels which adapt to the field (30) wait for 27; the open data of NUMISHEET (49) are parked.
- **The platform is private for now**; issue 24 has the checklist for a release.

## Still open

- **Strain at free edges**, the largest error: how to choose the fit (27, 57, 60). A rule which sees the strain gradient is missing.
- **Narrow slots**: the window of the local fit takes points from the other side (61).
- **Bending near the outline**: order 3 or 4, not established.
- **Incremental fields** depend on `--modes` in a way that is found only by trying.
- **Noise bias** is explained for von Mises and only observed for Hill48.
- **Virtual images near edges** have only 68 to 81% of the real noise.
- **The clean MatchID images** lose 24 MPa in H with the uniform field, unexplained.
- **NaN after step 0** is treated in three ways: the fast path drops the point, scalar Hill48 and Yld2000-2D stop there, scalar von Mises checks step 0 only.
- **Not known from the user**: whether they remember the 2017 stress update losing plastic strain.
