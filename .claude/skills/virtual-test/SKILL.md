---
name: virtual-test
description: Plan a virtual mechanical test as an experimenter plans a real one. Use before you make an FE model, speckle images, synthetic noise or a dataset, or reuse an older one in a new study.
---

# Plan a virtual test

A virtual test answers a question about real tests only if a careful experimenter could have made it. For each choice below, ask what would happen in the laboratory. Facts about our tools and noise values: skill `datasets`, `SIMULATE.md`. Commands: `scripts/dic/README.md`, `scripts/fe/README.md`; a complete example: `scripts/dataset/settings.toml`.

## 1. Find the choices which are already made

A reused file brings its old choices with it. The first draft of the public dataset copied a low measured region from an old data file, although the tall region had been decided a day earlier in another issue. It had to be made again.

List what you reuse: specimen, region, seeds, noise, strain fit. For each, search for a later decision (`gh issue list --state all --search "<word>"` with comments, `docs/history.md`, `docs/agents/formulation.md`, the log of the study). The newest decision by the author wins over the text of a ticket.

## 2. Specimen and measured region

- **Include the whole notch**, and place the upper and lower cut where the sheet has its full width and little happens. A cut through the notches makes corners, where the strain fit is worst. In the public dataset the whole notch halved the error of the r-value at 0 degrees, from 0.15 to 0.08.
- **Measure beyond the region you identify from**, by the reach of the strain fit: `ceil(3 sigma)` rows, 8 for the default. The strain of the end rows then has data on both sides (error 54 instead of 1002 microstrain). The effect on the flow curve is small, about 0.04 points.
- **A loaded end is not a free edge.** Virtual work allows you to remove rows at a loaded end, since every section carries the full force. It is not always better: with noise and the uniform virtual field, compare both. Points at notches and free sides must stay, since they carry a part of the internal work.
- **Set the field of view from the last load step.** The sheet stretches and moves out of the picture. A larger view costs resolution: state millimetres per pixel.
- **Prefer a specimen people know** to a new one, unless its shape is the question.

## 3. Cameras and noise

- **Noise belongs on the grey levels**, new in every image, and then through DIC. The strain fields of two noise seeds are different fields, so statistics need DIC again for each. One pattern repeated in all images hardly harms, and so flatters every method.
- **Each test is a separate experiment**: its own speckle pattern, calibration and noise seed, written into the settings. Tests at three angles which shared them had errors correlated by 0.99, so fitting them together averaged out little.
- **Use the realistic look** (`--realistic`). Ideal speckles give less than half of the real DIC noise.
- **Use camera noise near 0.02 pixels, or about 200 microstrain of strain noise** (the author's rule for new studies). Measure both on an unloaded pair and report them; exact F stays the first step, to see the model alone. The realistic look with the noise of the public dataset gives 0.01 pixels and about 50 microstrain, the level of a really good experiment or better. The author's experience of good real tests is 0.015 pixels and 100 to 400 microstrain, depending on the smoothing. If the question is whether a method is robust, also run a level at the upper end of the real range. Raise the noise of the images until DIC gives 0.015 pixels or more (`--noise A B` is a variance: four times A and B doubles the noise of the grey levels), and use the strain window which the gradients of the specimen need. Do not force 400 microstrain by camera noise alone: with the smoothing of the public dataset, 0.015 pixels would give only about 75 (scaled, not measured). Measure the strain noise which results, and state it with its smoothing.
- **Ask how the parts are mounted.** Two cameras on one stiff bar move together, which is harmless. `--vibration` moves them against each other, which gives a false even strain and overstates the scatter between repeats. With three Yld2000-2D tests this caused more of the scatter than the camera noise, even with twice the camera noise (`docs/agents/records/doubled-noise.md`). Run one level without it before you blame the noise.
- **Never change a measured value**, such as a calibration, to improve the data.

## 4. Load steps

The strain increment is the signal. More steps help exact data and make noisy data worse. Follow [Choose the number of load steps](../../../docs/data-preparation.md#4-choose-the-number-of-load-steps).

## 5. Try it small, and look

Before the long run, make three load steps: first, middle, last. Open the images of both cameras with the region drawn on them, and a map of the strain. Check that every point is found, that the last step is still in view, and that the region is where step 2 wants it. Show the author the drawing of a new shape or region before the long runs.

## 6. Controls

- **Exact F returns the truth** with the same command and settings, before any noise is added.
- **A deliberate fault moves the result** as predicted, for example a force which is 5% too high.
- **Force and stress are in equilibrium.** Interpolated load steps or a borrowed strain field are not: incremental SBVFs were then wrong by up to 23% without any noise. Use `Problem::set_balanced_stress`.
- Expectations are written down and committed before the first fit. Limits are for exact F only.

## Done when

The settings file names every choice above with its reason, the small run has been looked at, and the controls pass. When the results are there, use the skill `judge-results`.
