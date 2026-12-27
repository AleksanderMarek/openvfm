---
name: judge-results
description: Judge results before they are believed, and take a study apart into its factors. Use before the first fit of a study, when an identification, DIC run, study or timing has produced numbers, when a result changed or surprises, and before you report a conclusion, publish a number or change a default.
---

# Judge a result before you report it

The usual fault here is not wrong arithmetic. It is a correct table with a clue in it which nobody followed: a value low in every repeat, a fit five times slower with another seed. **Follow the clue before you report**, or make it the first line of the report. "Cause not tested" at the end of a list is not enough.

## 1. Size: is the number plausible?

Say what you expected and why, then compare. Too good is as suspicious as too bad. For steel:

| Quantity | Real tests | Our simulated data |
|---|---|---|
| DIC noise of a point, in the plane | 0.01 pixels in a really good experiment, more often 0.015 (author's experience). 0.01 is typical in the iDICs guide (Tip 5.8). Our static photographs of 2018, 2D DIC: 0.016 to 0.018 | 0.010 to 0.011 pixels: public dataset, `von_mises/noisy`, stereo, linear trend in space removed. Static images, 2D DIC, the fair partner of the photographs: 0.014 |
| The same, out of the plane | 0.03 pixels typical (iDICs guide) | 0.052 pixels: static realistic images of the first demonstrator |
| Strain noise | 100 microstrain is the low end, 100 to 400 the normal range in a good experiment (author's experience, from memory) | 47 to 50 microstrain inside, 69 to 96 within 8 points of notches and sides: public dataset, for the smoothing below |
| Strain at first yield | about 1000 microstrain (DC04, 204 / 200000) | 870 microstrain (174 / 200000) |
| RMS error of the flow curve, von Mises | unknown | public dataset: 0.03% from exact F, 0.4 to 0.5% from exact displacements |
| Change of the flow curve by another FE mesh | | up to about 0.1% (largest error, exact F, specimen with tight notches) |

**The 47 to 50 microstrain** are the RMS error of each component of F in single load steps, over 50 steps, against exact displacements after the same linear strain fit. They contain noise but no error of smoothing. The fit had a sigma of 2.65 points, which is 24 pixels or 0.48 mm. The change between two load steps has nearly the same noise, 44 to 46.

**This is less noise than a good real test has.** The value is right for that dataset and is no scale for real data. A method which works there may not be robust enough for a real test: say so, or try it with more noise (`virtual-test`, step 3).

**State a strain noise only with its smoothing**: sigma and point spacing, or the gauge size, and whether it is for a single step or a change between steps. Sharp gradients need smaller windows, which smooth less and leave more noise, so noise and gradients cannot be judged apart. The command line prints "noise of F which changes between steps", which is not the noise of a single step and does not see that of the reference image.

**Quote a number only for the data and the processing it was measured on.** A noise of 26 microstrain was once given for the public dataset. It came from an older dataset and was the change between load steps. Measured on the right data, the change was 46 and the single step 50. If you cannot name the run behind a number, measure it.

**Choose the quantity which the test determines.** An error of 0.4% in `n` was an RMS error of 0.02% in the flow curve. For anisotropic models use yield stress and r-value against angle.

## 2. Look at the pictures

Open them yourself, before the statistics convince you: the first and last image with the measured region drawn on it, and a map of the strain or of its error. Tables hid each of these, and one look showed them:

- The measured region cut through the notches. The table only had an r-value which was low.
- False strain in strips beside narrow slots: 0.21 where the FE model has 0.007.
- Virtual speckles which matched the photographs in grey level, gradient and spectrum, and looked nothing like them.

Look for errors along edges, at corners and at the loaded ends, for stripes, for a histogram with two separate peaks, and for a pattern which stays the same in all load steps.

## 3. Take the study apart

When a result does not fit, or a conclusion rests on it, work through this loop. In a study, do points 1 and 2 before the first fit.

1. **List every factor which could cause it**: input data, processing, model, virtual fields, optimiser, and what the test can see at all. Include what everyone takes for granted.
2. **Mark each one tested, assumed or inherited.** Trace the inherited ones to their source: who made the file, with which settings and version, and does it agree with the raw data or the paper? A study of real tests was fitted for a long time before anybody asked how its old displacement files had been processed. A loss blamed on a correction was an old local dataset with faulty edge points.
3. **Estimate how far each factor can move the result.** Start with those which are large and cheap to test. Try the existing settings before you write code: one divisor of the update rule reduced 382 evaluations to 72, after new solver code had been proposed.
4. **Isolate one factor**, and write the expected effect down first. Switch the suspected cause off, or replace one stage by exact data (exact F, exact displacements, DIC without noise, DIC with noise). Test it also in a simulation with a known truth, if there is one. Several convincing explanations failed this.
5. **Keep a table in the log**: factor, effect, status (cause, part of the cause, ruled out, not tested). "Explains 0.1 of the 0.5" is a result.
6. **Go back to the assumptions** when the effects do not add up to the gap, or when a new result contradicts an old one. The model or the question may be wrong.

**Both sides of a comparison may differ in one thing only.** Check data, region, strain fit, order of the bending correction, virtual fields, seeds, version of the program and date of the dataset. Otherwise run the missing partner, or name the difference before the number.

- Simulated tests with frozen SBVFs against real ones with normal SBVFs gave a ratio of 0.48. With the same fields on both sides it was 0.83 (normal) and 0.56 or 0.43 (frozen, by choice of tests).
- Exact displacements at the points of the FE export gave r = 1.823, at the points of the DIC 1.848.
- "Finer mesh" also meant "another mesh", because gmsh does not repeat one.

**Read the pattern to find the factor.**

- *The same sign in every repeat* is a bias, not scatter. An r-value low with three sets of seeds was the strain fit and the cropped region, not noise.
- *Scatter larger than expected* has a source common to all points. Noise of pixels averages out over 26000 points; a movement of the cameras does not.
- *Only the seed changed, and the effort or the result jumped*: the first case may have been the lucky one. Try more seeds, then trace the iterations.

## 4. Say what the result cannot show

None of these proves correct parameters: a small residual, agreement of all starting points, a plausible minimum, one good noise seed, or a value close to the truth. Errors of smoothing and noise cancel, so give the error without noise beside the worst seed. The reasons and the better checks are in [Judge the result](../../../docs/data-preparation.md#5-judge-the-result).

A method tuned on one specimen is judged on another.

## Done when

Each number in your headline has: an expectation, the run it comes from, a picture you opened, and a partner which differs in one thing. Each surprise has a tested cause, or stands at the top as unexplained. Each factor of a study is in its table with a status. To write the explanation for a person, follow the skill `technical-docs`.
