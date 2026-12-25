# Preparing measured data

This page tells how to turn DIC data into input for the solver, and how to judge the result. In most of our tests, this preparation caused a larger error than the solver. The [lessons](lessons/README.md) give the reasons for each instruction. The [conventions](conventions.md) define axes, units and signs, and the [glossary](../GLOSSARY.md) explains the words.

The work has this order:

1. [Check the measured data](#1-check-the-measured-data).
2. [Determine the elastic parameters](#2-determine-the-elastic-parameters).
3. [Calculate the strain](#3-calculate-the-strain).
4. [Choose the number of load steps](#4-choose-the-number-of-load-steps).
5. [Judge the result](#5-judge-the-result).

Two kinds of virtual fields appear on this page. The uniform virtual field counts every point in proportion to its volume. Sensitivity-based virtual fields (SBVFs) give more weight to points whose stress reacts to the material parameters. Incremental SBVFs are a variant which uses only the change of this reaction in each load step.

## 1. Check the measured data

1. **Use two cameras if you can.** With one camera, a specimen which moves towards it seems to stretch. A movement of 0.5 mm looked like a strain of 0.17% in our simulated test. [Two cameras](lessons/stereo-dic.md) avoid this.
2. **Use the calibration of the cameras as it was measured.** Never change it, or another measured value, to make the data look better. State its error. If the error is too large, call the data unusable.
3. **Report the settings of DIC** as the [iDICs Good Practices Guide](literature/idics-2025-good-practices-guide.md) asks: subset, step size, strain window, size of the virtual strain gauge, and the strain noise from static images.
4. **Check the axes and signs.** The load acts along y. A symmetric specimen can hide a mirrored axis. Compare the displacements with a known result, point by point.
5. **Check the material angle.** It runs from the x axis to the rolling direction. It is therefore not the angle between the load and the rolling direction.
6. **Write the displacements in axes which tilt with the sheet.** In axes fixed in space, a tilt looks like strain. A tilt of 0.4 degrees moved the hardening modulus H by about 60 MPa with the uniform virtual field.
7. **Take about ten images before loading.** They show the noise of your measurement. The program can subtract their average (`--unloaded DIR`), which removes most of the [noise of the reference image](lessons/noise-bias.md#what-helps).
8. **Look for jumps in the force.** They can come from a change of the loading speed. Our material models do not include the speed, so this cannot be corrected. Report it.

## 2. Determine the elastic parameters

Determine the Young's modulus and Poisson's ratio first, from elastic images or from elastic unloading. They are fixed inputs of the plastic identification.

A wrong Young's modulus still gives a plausible result, because the [hardening changes instead](lessons/youngs-modulus.md). On one of our datasets, an error of 2.2% changed H by 0.7% with SBVFs and by 2.2% with the uniform virtual field. With incremental SBVFs, the change was 9%.

## 3. Calculate the strain

The solver needs strain, but DIC measures displacements. The program calculates the strain with the linear strain fit: it fits a plane to the displacements around each point, and the slope of the plane gives the strain.

1. **Keep every point across the specimen.** The virtual work of a section needs all of its points. Points at notches carry a part of the load. Removing one ring of points along the edges caused a larger error than any smoothing method.
2. **Start with the default.** It is the linear strain fit with sigma = 2.65 and all rows. Sigma is the width of the weights in the fit, in points. This corresponds to a strain window of about 11 x 11 points with equal weights.
3. **Test the strain fit on simulated data of your experiment**, [as described below](#choosing-the-strain-fit). The default is only a general choice, because the largest error arises [near the edges](open-problems/strain-near-edges.md) and depends on the specimen.
4. **Compare results with and without the rows at the loaded ends**, if you change the default. `--ends N` removes N rows at each end after the fit. Every remaining section still carries the full force.
    - With the quadratic strain fit, try N = 8. The [corners](lessons/strain-fit.md#rows-removed-at-the-loaded-ends) between a notch and a loaded end are its worst points.
    - With the uniform virtual field and noise, keep all rows.
    - On our real tests, removed rows moved some results by 3 to 5%, and some identifications with SBVFs then ended at wrong solutions.
5. **Leave smoothing in time off** (`--modes`), unless noise is a problem. It [can help](lessons/smoothing-in-time.md), but it can also spoil a result with incremental SBVFs.
6. **Let the program remove bending**, if the displacement out of the plane was measured. This is the default. On six real tests, bending added up to about 0.02% of strain on average, and more near corners. [The size of the correction near the edges](lessons/bending.md) is not verified. On a flat sheet the correction can add a small error.

### Choosing the strain fit

Two settings matter most: the method and sigma. The default method is `linear`. The method `quadratic` fits a curved surface instead of a plane where an edge cuts the window. A smaller sigma follows the strain better but lets more noise through.

**A smaller sigma is not a safe cure for tight notches.** On a specimen with tight notches, it reduced the error of the flow curve from 3.0% to 1.8% without noise. With realistic noise, it increased the error from 2.5% to 5.8%. Both results are for the uniform virtual field. The program suggests a sigma, but it considers only the noise and not the shape of the specimen.

Choose the settings in these steps:

1. Simulate your experiment: the shape of the specimen, a similar material and the noise of your camera. Use several noise patterns.
2. Write the true parameters into `data/my_test/dataset.toml`.
3. Identify the parameters with each method and each sigma, once from exact displacements and once from each noise pattern.
4. Compare the errors of the flow curve. Use the error without noise and the worst error with noise. A good result with one noise pattern proves nothing, because the errors of smoothing and noise can cancel.

These commands do the simulation, the DIC and the identifications. The first one needs CalculiX, whose path must be in the variable `CCX`:

```sh
uv run --project scripts/fe scripts/fe/specimen.py --width 24 --height 36 --roi 18 --cut=-12,2.5,5.5,7 --cut=12,-2.5,4.5,6 \
    --pull 0.8 --hardening ludwik --output data/my_test/exact --work data/my_test_work     # needs CCX
uv run --project scripts/dic scripts/dic/images.py --realistic --calculix data/my_test_work --roi 18 --output data/my_test_images
uv run --project scripts/dic scripts/dic/correlate.py --images data/my_test_images --job data/my_test_images \
    --like data/my_test_images/exact --output data/my_test/noise1 --noise 0.41 0.0385 1 --vibration 0.02    # and seeds 2, 3
for set in exact noise1 noise2 noise3; do for method in linear quadratic; do for sigma in 2 2.65 3.5; do
    echo "$set $method $sigma"
    cargo run --release --quiet -- data/my_test/$set --hardening ludwik --fields total --method $method --smoothing $sigma | grep "^300, 1000"
done; done; done
```

```toml
# data/my_test/dataset.toml
youngs_modulus = 200000
poisson_ratio = 0.3
thickness = 1.5
truth = { hardening = "ludwik", y0 = 174, k = 504, n = 0.51 }
```

**What to expect from the quadratic strain fit** ([record](agents/records/linear-or-quadratic.md)). It is better at tight notches: without noise, the error of the flow curve fell from about 3% to 1.8%. The linear strain fit was better in these cases:

- **Incremental SBVFs with most images**, on two specimens. On images of our first specimen without noise, the quadratic strain fit gave an H which was 9% too low, while the linear one gave the correct value. With new noise in every image, H was up to 24% too low, against 9% with the linear strain fit.
- **The first specimen with new noise in every image.** With SBVFs, the worst error of the flow curve was 0.15% with the linear strain fit and 0.85% with the quadratic one. With the uniform virtual field, it was 0.7% and 1.5%.
- **The anisotropic Hill48 model with one test along or across the rolling direction.** Without noise, the error of the stress was 4.4% with the linear strain fit and about 5% with the quadratic one.

## 4. Choose the number of load steps

The number of load steps is a compromise between two errors:

- **Too few load steps** cause an error because the solver assumes that the strain changes along a straight line within a load step. With perfect data, more load steps are therefore better.
- **Too many load steps** make the noise more important. The solver works with the strain increment, which is the change of the strain from one load step to the next. The increment is the signal. With twice as many load steps it is half as large, but the noise of each image stays the same. The signal-to-noise ratio of each increment therefore halves.

For measured data, choose the load steps in this way:

1. **Spread the load steps over the whole test.** Do not concentrate them near the start of yielding.
2. **Start with 20 to 50 load steps, and never use fewer than 10.** With SBVFs, 14 were accurate within 0.24% in our simulations. With the uniform virtual field, an anisotropic material can need more than 50.
3. **Repeat the identification with half of the load steps** (`--check-steps`). The program does this for both halves and always keeps the last step. If the stress changes by more than 0.35%, or an r-value by more than 0.035, the result depends on the load steps.

[Read the result as guidance](lessons/load-steps.md), not as a test which is passed or failed. Noise and a wrong material model also change it, and most of our real tests exceeded the limits. The check is not valid for incremental SBVFs.

If the camera recorded many more images than this, do not use all of them only because they exist. Keep the images, but leave some out of the identification and compare the results. Low noise allows more load steps, and strong noise calls for fewer. The [lesson on load steps](lessons/load-steps.md#more-load-steps-also-mean-more-noise) shows how large both errors were in our simulations. We have no formula for the best number.

## 5. Judge the result

1. **Compare [flow curves](lessons/flow-curve.md), yield stress and r-values**, over the strain which was measured. Do not compare single parameters, because several of them can change together without much effect.
2. **Do not take a small residual as a proof of the material model.** A wrong yield criterion can reproduce the force of its own test within 0.3%. Predict the force of a test which was not used for the identification.
3. **Compare different virtual fields.** Use SBVFs, and frozen SBVFs, which are calculated once and do not change during the identification (at present only in the program of the DC04 study). If the results differ by more than the noise explains, suspect the material model or the data.
