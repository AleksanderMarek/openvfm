---
name: judge-results
description: Judge results before they are believed. Use when an identification, DIC run, study or timing has produced numbers, when a result changed or surprises, and before you report a conclusion, publish a number or change a default.
---

# Judge a result before you report it

The usual fault here is not wrong arithmetic. It is a correct table with a clue in it which nobody followed: a value low in every repeat, a fit five times slower with another seed. **Follow the clue before you report**, or make it the first line of the report. "Cause not tested" at the end of a list is not enough.

## 1. Size: is the number plausible?

Say what you expected and why, then compare. Too good is as suspicious as too bad. Rough scales, for steel and the default strain fit:

| Quantity | Scale |
|---|---|
| Strain at first yield | 870 microstrain (174 / 200000) |
| DIC noise of one point, realistic images | 0.01 pixels |
| Noise of F after the strain fit, public dataset | 50 microstrain inside, 70 to 100 near edges |
| Flow curve, RMS error, exact F / exact displacements, public dataset | 0.03 / 0.4 to 0.5% |
| Difference which another FE mesh can cause | 0.1% |

**Quote a number only for the data and the processing it was measured on.** A noise of 26 microstrain was once given for the public dataset. It came from an older dataset and was the change between load steps. Measured on the right data, it was 50. If you cannot name the run behind a number, measure it.

**Choose the quantity which the test determines.** An error of 0.4% in `n` was an RMS error of 0.02% in the flow curve. For anisotropic models use yield stress and r-value against angle.

## 2. Look at the pictures

Open them yourself, before the statistics convince you: the first and last image with the measured region drawn on it, and a map of the strain or of its error. Tables hid each of these, and one look showed them:

- The measured region cut through the notches. The table only had an r-value which was low.
- False strain in strips beside narrow slots: 0.21 where the FE model has 0.007.
- Virtual speckles which matched the photographs in grey level, gradient and spectrum, and looked nothing like them.

Look for errors along edges, at corners and at the loaded ends, for stripes, for a histogram with two separate peaks, and for a pattern which stays the same in all load steps.

## 3. Compare like with like

List every difference between the two sides: data, region, strain fit, order of the bending correction, virtual fields, seeds, version of the program, date of the dataset. Only the one under study may remain. Otherwise run the missing partner, or name the difference before the number.

- Simulated tests with frozen SBVFs were compared with real ones with normal SBVFs: ratio 0.48. With the same fields on both sides it was 0.83 (normal) and 0.56 or 0.43 (frozen, by choice of tests).
- A loss blamed on the bending correction was an old local dataset with faulty edge points. Run the unchanged method on the same files first.
- "Finer mesh" also meant "another mesh", because gmsh does not repeat one.

## 4. Explain what does not fit

- **The same sign in every repeat is a bias, not scatter.** Find the stage: replace the input by exact data, one stage at a time (exact F, exact displacements, DIC without noise, DIC with noise). An r-value low with three sets of seeds was the strain fit and the cropped region, not noise.
- **Scatter larger than expected has a source common to all points.** Noise of pixels averages out over 26000 points; a movement of the cameras does not.
- **Only the seed changed, and the effort or the result jumped**: the first case may have been the lucky one. Try more seeds, then trace the iterations.
- **Test your explanation** by switching its cause off. Several convincing ones were wrong, for example that corners at the cut caused the low r-value.
- **Try the existing settings before you write code.** One divisor of the update rule reduced 382 evaluations to 72; new solver code had been proposed.

## 5. Say what the result cannot show

None of these proves correct parameters: a small residual, agreement of all starting points, a plausible minimum, one good noise seed, or a value close to the truth. Errors of smoothing and noise cancel, so give the error without noise beside the worst seed. The reasons and the better checks are in [Judge the result](../../../docs/data-preparation.md#5-judge-the-result).

A method tuned on one specimen is judged on another.

## Done when

Each number in your headline has: an expectation, the run it comes from, a picture you opened, and a partner which differs in one thing. Each surprise has a tested cause, or stands at the top as unexplained. To write the explanation for a person, follow the skill `technical-docs`.
