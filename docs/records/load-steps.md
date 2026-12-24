## How many load steps are enough

2026-12-24, issue 45, synthetic part. The solver takes the strain path as straight within a load step. How many steps does an identification need, which ones matter, and what tells that a test has too few? The real DC04 tests are in [the log of that study](../../studies/dc04/log.md#load-steps-of-the-real-tests).

### Protocol, committed before the first fit

**Data.** New FE runs with many load steps, one increment each, by `scripts/fe/specimen.py`; coarser tests are made by leaving out load steps, always keeping the last one. The force of a kept step stays as it is.

| Case | Material | All steps | Used for |
|---|---|---|---|
| `demo` | the demonstrator: Ludwik 174, 504, 0.51 | 224 | setting the rule |
| `hill30`, `hill45`, `hill60` | specimen and Hill48 of `hill_dn` | 200 | setting the rule |
| `hole` | `hole-notches`, tight notches, Ludwik 300, 600, 0.2 | 192 | **judging it** |
| `yld2000_dn` 30, 45, 60, fitted with Yld2000-2D | as above | 50 | **judging it** |

With noise: the stereo DIC of the demonstrator (28 steps, seeds 1 to 3) and of `hill_dn` (50 steps, seeds 1 to 3) through the default local fit, and `noise.py` on the exact displacements of `demo` with all 224 steps (seeds 1 to 3), as no images exist for those.

**Which steps are kept.** Step i of N lies at the pull (i / N)^r of the last one, rounded to a step which exists: `ramp`, r = 1.5, as in the FE models so far; `even`, r = 1, as images at a constant rate at constant speed; `early`, r = 3, many steps near yield. A second set with i - 1/2 in place of i shows how much the place of the steps matters at the same N. From measured data every k-th step is kept, counted back from the last, and for k = 2 the other half too, with the last.

**Step error** is the change against the fit with all steps of the same data and fields, so the errors which all share (area of the region, grid, smoothing, noise of the same images) drop out. The error against the truth is reported beside it. Von Mises: largest relative difference of the flow curves from a plastic strain of 0.001 to that which 99% of the points stay below. Hill48 and Yld2000-2D: largest RMS difference of the curves in tension from 0.002 to 0.1, and of r, over every 5 degrees.

**Enough** means a step error of at most **0.5%** in stress and 0.05 in r: the spread allowed between noise seeds in the demonstrator, a fourth of the 2 to 3% between repeats of a real test. A fit which does not converge counts as an error above the limit.

**What the step error is made of.** A test with fewer steps also has fewer residuals, and other scales. The same residuals (steps, virtual fields, scales of the coarse test) are therefore fitted once more with the stress integrated through *all* steps. Its difference from the coarse fit is the **path error**, its difference from the fit with all steps the **choice of residuals**. The stress update alone is compared at the true parameters at the steps which are kept.

**Which steps matter.** The history is cut where half of the points have passed a plastic strain of 0.2%. One part is replaced by 1, 2, 4 or 8 steps while the other keeps all. "Near yield" is the answer if, with 2 and 4 steps, the error from the early part is at least twice that from the late one in both cases (`demo`, `hill45`) with total fields; "over the strain" if it is the reverse; else mixed. Then 12 steps are divided between the parts, 2 + 10 to 10 + 2.

**Candidates for the rule.** Strain sizes are von Mises equivalents of ln U increments, percentiles are over points, and for several tests the worst counts.

| | Measure | Needs |
|---|---|---|
| N | number of steps (too few below a threshold) | nothing |
| A | largest strain increment: 95th percentile of each step, largest step | strain |
| B | the same for the plastic part, over the yield strain Y0 / E | a fit |
| C | 95th percentile of the strain increment in which a point first yields, over Y0 / E | a fit |
| D | turning: distance of a state from the straight line between its neighbours in time, 95th percentile, largest step, over Y0 / E | strain, Y0 |
| E | stress at the fitted parameters with every second step against all, at the shared steps: RMS over points and steps, % of the RMS equivalent stress | a fit |
| F | the same for the force of the uniform field: largest difference, % of the largest force | a fit |
| G | change of the result if every second step is left out, the larger of both halves | two more fits |

**How the rule is set and judged.** Uniform and total fields, exact F. On `demo` and Hill48 (45 alone with total fields; 30+45+60 with both) the threshold of a measure is 0.8 times its smallest value among the tests with a step error above 0.5%. The best measure is the one which then flags the fewest tests with an error below 0.25%; among equals, the one which needs least. It passes if, on `hole` and `yld2000_dn`, **no test with an error above 0.5% is missed and at most 20% of those below 0.25% are flagged**. All candidates are shown on both sets, but the choice is made on the first. Incremental fields are judged with the same threshold and reported separately. With noise, the full DIC data (28 and 50 steps) must not be flagged.

**Expected**

- Path error falls with N faster than 1 / N, and 28 (`demo`) or 36 even steps (Hill48, as many as the real DC04 tests have) are enough: below 0.1 and 0.2%.
- Total fields react less than the uniform one, incremental ones most.
- The steps near first yield matter most.
- With noise, fewer steps change the result by less than 0.5% down to about 14 steps, and incremental fields may even gain.
- E or G makes the best rule; A alone does not carry over between materials; D is lost in noise.

**Added after the noise runs on `demo`, before those on `hole`.** With independent noise in every image (68e-6 RMS in F between steps), `demo` with 224 steps is worse than with 28: more steps is not always better. There the best number has a median strain increment (median strain at the end over the number of steps) of about ten times that noise. Prediction for `hole` with the same noise, median strain 0.57%: best between 6 and 16 steps with total fields, and all 192 steps worse than 12 by more than 0.5%.

**Added after the rule was judged, which failed (see Result): a second rule, and its test on data not looked at so far.** On all data above, the change G is an estimate of the step error itself (median ratio 0.5 to 1 with uniform and total fields). So its threshold needs no fitting: **warn if there are fewer than 10 steps, or if leaving out every second step changes the result by more than 0.35% in stress or 0.035 in r**, 0.7 times the limit. New data: `double`, the FE specimen `double-notch` with Ludwik hardening 250, 400, 0.35, all 192 steps; and `hill-axes`, pulls at 0, 45 and 90 degrees of `hill_dn` together, all 50 steps. Uniform and total fields. It passes by the same standard: no test with an error above 0.5% missed, at most 20% of those below 0.25% flagged; counted for tests with at least 10 steps, since the others are always flagged.

### Result

**In short**

- **Total fields need few steps**: with exact F and steps spread over the test (`ramp`, `even`) the step error is at most 0.08% with 14 steps and 0.10% with 10 for Hill48, and 0.19 and 0.20% on `demo`. Yld2000-2D needs more: 0.24 and 0.44%. The 34 to 39 steps of the real tests would cost 0.02% on this Hill48 material.
- **The uniform field with Hill48 needs far more**: three pulls together are 0.6 to 0.8% off with 36 steps, 0.3 to 0.4% with 50 to 56.
- **The size of the steps does not tell whether there are too few.** The same steps change the reconstructed force by about 0.1% (three Hill48 tests, 14 steps), and the result by 0.08% with total and 2.5% with uniform fields, which determine the material less well. So **the first rule failed**: no measure of step size separates good from bad tests. The rule which works repeats the fit with every second step.
- **Spread the steps over the test.** Many steps near yield and few later is the worst choice.
- **With noise, more steps can be worse.** With independent noise in every image, 224 steps are worse than 28 on `demo`.

### Step error with exact F

Stress, %, against the fit with all steps; the larger of the two places of the steps:

| Case | Fields | even 36 | 28 | 14 | 10 | 7 | 5 | ramp 36 | 28 | 14 | 10 | 7 | 5 | early 14 | 10 | 7 | 5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `demo` | uniform | 0.05 | 0.08 | 0.15 | 0.33 | 0.42 | 0.73 | 0.08 | 0.11 | 0.24 | 0.35 | 0.49 | 0.65 | 0.38 | 0.53 | 0.74 | 0.91 |
| `demo` | total | 0.07 | 0.10 | 0.19 | 0.20 | 0.32 | 0.56 | 0.05 | 0.06 | 0.12 | 0.18 | 0.26 | 0.36 | 0.17 | 0.24 | 0.35 | 0.44 |
| `demo` | incremental | 0.44 | 0.73 | 0.85 | 0.93 | 1.10 | 1.38 | 0.21 | 0.25 | 0.37 | 0.64 | 0.78 | 0.98 | 0.34 | 0.47 | 0.58 | 0.72 |
| `hill45` | total | 0.02 | 0.03 | 0.07 | 0.08 | 0.12 | 0.18 | 0.03 | 0.04 | 0.07 | 0.08 | 0.12 | 0.17 | 0.13 | 0.16 | 0.21 | 0.27 |
| `hill45` | incremental | 0.25 | 0.25 | 0.95 | 1.12 | 0.58 | 0.23 | 0.17 | 0.18 | 0.16 | 0.23 | 1.36 | 0.40 | 0.22 | 0.23 | 0.25 | 0.77 |
| **`hill`, 30+45+60** | **uniform** | **0.77** | **0.79** | **2.55** | **4.41** | **5.04** | **3.79** | **0.60** | **0.83** | **1.86** | **2.49** | **4.39** | **9.21** | **1.83** | **2.74** | **3.96** | **7.79** |
| `hill`, 30+45+60 | total | 0.02 | 0.04 | 0.08 | 0.09 | 0.14 | 0.21 | 0.02 | 0.03 | 0.06 | 0.08 | 0.12 | 0.17 | 0.08 | 0.11 | 0.15 | 0.23 |
| `hole` | uniform | 0.02 | 0.03 | 0.07 | 0.09 | 0.10 | 0.13 | 0.02 | 0.03 | 0.06 | 0.08 | 0.10 | 0.14 | 0.07 | 0.10 | 0.12 | 0.16 |
| `hole` | total | 0.01 | 0.01 | 0.01 | 0.02 | 0.02 | 0.04 | 0.01 | 0.01 | 0.01 | 0.01 | 0.01 | 0.04 | 0.01 | 0.02 | 0.03 | 0.08 |
| `hole` | incremental | 0.02 | 0.02 | 0.05 | 0.26 | 0.53 | 0.86 | 0.02 | 0.02 | 0.08 | 0.10 | 0.27 | 0.29 | 0.08 | 0.22 | 0.24 | 0.39 |

For Hill48 the stress is always nearer to its limit (0.5%) than r is (0.05), so r is not shown.

- **`yld2000_dn` is not in the table**, as it has 50 steps only: with 10 steps 0.19 (`even`), 0.44 (`ramp`) and 0.78 (`early`), r included; one of its fits did not converge.
- **The error falls like 1 / N, not faster**: 0.24, 0.11 and 0.05% with 14, 28 and 56 steps (`demo`, uniform, `ramp`). So twice as many steps halve it.
- **It is path error.** With the same residuals and the whole path, uniform and total fields return the fit of all steps within 0.02% on `demo` (one exception, 0.05), 0.02% on `hole` and 0.002% for the three pulls with total fields. The choice of the residuals matters for incremental fields (up to 0.4%, half of the error or more) and for Hill48 with the uniform field (up to 1.3%).
- **The stress update alone**, at the true parameters: 0.5 to 0.8 MPa RMS with 28 steps, 0.7 to 1.6 with 14, 1.1 to 2.9 with 7. It is largest on `hole`, whose parameters are the least affected.
- Incremental fields are the most sensitive on `demo` and `hill45`, and erratic: 0.23% with 5 steps, 1.12 with 10.

### Which steps matter

Step error, %, when one part of the history (up to a median plastic strain of 0.2%, 71 to 80% of the largest force) has few steps and the other all:

| | early part 1 | 2 | 4 | 8 | late part 1 | 2 | 4 | 8 |
|---|---|---|---|---|---|---|---|---|
| `demo`, uniform | 0.39 | 0.19 | 0.10 | 0.04 | 0.66 | 0.45 | 0.28 | 0.16 |
| `demo`, total | 0.28 | 0.18 | 0.09 | 0.03 | 0.10 | 0.05 | 0.08 | 0.07 |
| `demo`, incremental | 0.26 | 1.18 | 0.79 | 0.30 | 2.62 | 0.17 | 0.26 | 0.17 |
| `hill45`, total | 0.02 | 0.02 | 0.01 | 0.01 | 3.56 | 1.80 | 0.85 | 0.39 |
| `hill45`, incremental | 0.68 | 0.41 | 0.29 | 0.11 | 0.74 | 0.63 | 0.67 | 0.20 |

| 12 steps, early + late | 2 + 10 | 4 + 8 | 6 + 6 | 8 + 4 | 10 + 2 |
|---|---|---|---|---|---|
| `demo`, uniform | 0.28 | 0.27 | 0.30 | 0.40 | 0.55 |
| `demo`, total | 0.16 | 0.13 | 0.15 | 0.20 | 0.19 |
| `hill45`, total | 0.07 | 0.11 | 0.23 | 0.46 | 1.33 |

**By the rule set before, the answer is mixed**: on `hill45` the late part matters 80 times more, on `demo` with total fields neither is twice the other with both 2 and 4 steps. In practice 2 to 4 of 12 steps near yield are enough and the rest belongs after it, which steps at a constant rate give by themselves. Few late steps are worse for total fields if the early part has many (0.85% with 35 + 4 steps on `hill45`) than if both have few (0.14 to 0.18% with 5 steps in all).

### The first rule

Thresholds from `demo` and Hill48. "Missed" are tests with an error above 0.5%, "false alarms" those below 0.25%:

| Measure | Threshold | Set on: missed, false alarms | `hole` | `yld2000` | incremental |
|---|---|---|---|---|---|
| N, number of steps | 45 | 0 of 46, 117 of 174 | none, 74 of 92 | 0 of 7, 11 of 12 | 0 of 30, 58 of 92 |
| A, strain increment, % | 0.275 | 0 of 46, 121 of 174 | none, 62 of 92 | 0 of 7, 11 of 12 | 0 of 30, 54 of 92 |
| B, plastic increment / yield strain | 3.13 | 0 of 46, 120 of 174 | none, 46 of 92 | 0 of 7, 12 of 12 | 0 of 30, 45 of 92 |
| C, increment at first yield / yield strain | 0.92 | 0 of 46, 144 of 174 | none, 36 of 92 | 0 of 7, 11 of 12 | 0 of 30, 51 of 92 |
| D, turning / yield strain | 0.080 | 0 of 46, 135 of 174 | none, 40 of 92 | 0 of 7, 11 of 12 | 0 of 30, 48 of 92 |
| E, stress, every 2nd step, % | 0.150 | 0 of 46, 118 of 174 | none, 66 of 92 | 0 of 7, 11 of 12 | 0 of 30, 54 of 92 |
| F, force, every 2nd step, % | 0.043 | 0 of 46, 85 of 174 | none, 19 of 92 | 0 of 7, 11 of 12 | 4 of 30, 28 of 92 |
| **G, result, every 2nd step, %** | 0.102 | 0 of 46, **69 of 174** | none, **23 of 92** | 0 of 7, **10 of 12** | 0 of 30, 67 of 92 |

- **G was chosen and failed**: 25 and 83% false alarms against a limit of 20%. The others are worse on the data they were set on.
- `hole` has no test above the limit even with 5 steps, so it could not show whether a rule misses any.
- G failed by the way its threshold was set. In a few tests with 5 or 7 steps both halves agree by chance, and one of these set the threshold.
- With noise, D, E and F are flagged for every set of DIC data, or nearly so: they measure noise.

### The second rule

Warn below 10 steps, or if leaving out every second step changes the result by more than 0.35% in stress or 0.035 in r. Tests with at least 10 steps:

| Data | Missed | False alarms | Error / change G: median, largest |
|---|---|---|---|
| `demo` uniform; total | 0 of 2; none | 2 of 30; 1 of 37 | 0.78, 1.45; 0.85, 1.48 |
| `hill45` total | none | 0 of 37 | 0.79, 1.54 |
| `hill` uniform; total | 0 of 25; none | 0 of 4; 0 of 37 | 0.51, 0.75; 0.75, 1.25 |
| `hole` uniform; total | none | 0 of 33; 0 of 33 | 0.97, 1.43; 0.67, 1.93 |
| `yld2000` total | 0 of 1 | 1 of 10 | 0.69, 2.04 |
| **new: `double`** uniform; total | none | 0 of 33; 0 of 33 | 0.76, 1.44; 0.81, 1.39 |
| **new: `hill-axes`** uniform; total | **0 of 10**; none | **2 of 2**; 0 of 13 | 0.50, 1.11; 0.58, 0.79 |
| incremental: `demo`; `hill45`; `hole` | **4 of 8; 1 of 4**; none | 3 of 15; 8 of 31; 5 of 32 | 1.18, 5.89; 0.83, 2.65; 0.41, 1.07 |

- **It passes on the new data**: none of 10 missed, 2 of 81 false alarms. Both of these are Hill48 with the uniform field, where the fit with 10 and 20 steps is right by chance and that with half of them is 1.7 and 4.2% off.
- **All 10 tests which it had to find belong to one kind of fit**, Hill48 with the uniform field. `double` has none.
- **G is about the error itself**: the error is 0.5 to 1 times G in the median and at most twice as large. This follows from an error which falls like 1 / N.
- **It is not valid for incremental fields**, where it misses 5 of 12.
- **On the full DIC data** it is silent for `demo` (28 steps, G 0.05 to 0.25%) and `hill_dn` with total fields (50 steps, 0.02 to 0.31%), and warns for all three seeds of Hill48 with the uniform field (2.9 to 4.0%), whose errors against the truth are 0.8 to 1.1%. The condition set before, no warning on DIC data, is therefore **missed for these**. The warning is right in one sense: half of the data gives another material.

### With noise

**Stereo DIC**, largest change of three seeds against all steps, stress in %:

| | All | about 25 / 14 | 17 / 10 | 13 / 7 | 10 / 6 |
|---|---|---|---|---|---|
| `demo`, 28 steps, uniform | 0 | 0.25 | 0.50 | 0.47 | 0.46 |
| `demo`, total | 0 | 0.10 | 0.18 | 0.20 | 0.31 |
| `demo`, incremental | 0 | 0.34 | 0.23 | 2.27 | 1.92 |
| `hill45`, 50 steps, total | 0 | 0.31 | 0.24 | 0.42 | 0.64 |
| `hill45`, incremental | 0 | 5.6 | 4.1 | 4.2 | 6.8 |
| `hill`, total | 0 | 0.06 | 0.11 | 0.11 | 0.16 |
| `hill`, uniform | 0 | 4.0 | 22 | 2.4 | 25 |

The first number of each heading is for Hill48, the second for `demo`. For comparison, all steps are 0.7% (`demo`, total), 1.2 to 1.3% (uniform), 0.4 to 0.8% (`hill45`, total) and 0.3 to 0.4% (`hill`, total) from the truth.

**Many steps with independent noise in every image** (`noise.py`, 68e-6 RMS in F between steps; the stereo DIC has 26e-6). What noise adds to the fit of the exact displacements at the same steps, so without the error of smoothing, seeds 1 to 3 in %:

| `demo`, steps | Uniform | Total | Incremental | Total, from the truth |
|---|---|---|---|---|
| 224 | 2.1, 2.8, 3.2 | 2.0, 2.3, 2.3 | 7.2, 3.2, 6.8 | 1.5, 1.8, 1.8 |
| 112 | 1.1, 1.9, 2.3 | 1.0, 1.5, 1.4 | 4.3, 2.7, 5.0 | 0.7, 1.1, 1.0 |
| 56 | 0.5, 1.3, 2.0 | 0.5, 1.0, 0.9 | 1.2, 1.1, 1.5 | 0.8, 0.6, 0.7 |
| 28 | 0.5, 1.4, 1.7 | 0.2, 0.7, 0.6 | 0.4, 0.6, 0.7 | 0.8, 0.6, 0.8 |
| 14 | 0.8, 1.1, 1.6 | 0.1, 0.6, 0.4 | 0.3, 0.6, 0.7 | 0.8, 0.7, 1.0 |

- **Noise is integrated along the path**: between 56 and 224 steps with the same images, its error with total fields grows 2.4 to 4 times. The bias of the smoothing has the opposite sign and hides part of it.
- **`hole` agrees for the noise alone** (total: 1.1 to 1.3% with 192 steps, 0.3 to 0.4 with 20), **but the prediction made for it was wrong**. From the truth, all 192 steps are best (1.4 to 1.5%) and 12 to 20 worse (2.1 to 2.4%), because smoothing at its tight notches is 2.6% off in the other direction. Errors which cancel are no reason to take many steps. No limit on the number of steps is proposed from this.
- The second rule warns for all of these sets with 192 or 224 steps too, since leaving steps out changes the result by 0.4 to 1.0% (uniform, total). So a warning can also mean that there are many noisy steps.

### Against the expectations

| Expected | Found |
|---|---|
| Path error falls faster than 1 / N | **no**, like 1 / N |
| `demo`, 28 steps: below 0.1% | uniform 0.07 to 0.11, total 0.05 to 0.10: at the limit |
| Hill48, 36 even steps: below 0.2% | total 0.02; **uniform 0.57 to 0.77** |
| Total less than uniform, incremental most | mostly, not on `double` and not on `demo` with 20 or more even steps, where both are small; **the uniform field with Hill48 is the worst** |
| Steps near first yield matter most | **no**, mixed |
| With noise, 14 steps change less than 0.5% | uniform and total on `demo`, and total for Hill48; not uniform for Hill48 |
| E or G is the best rule, A does not carry over, D is lost in noise | G; yes; yes, and E is lost in noise too |

### Limits

- Synthetic tests with monotonic loading. Paths which turn more, or unload, need more steps.
- Left out here: the real DC04 tests (done since, see above), `yld2000_dn` with noise, incremental fields for several tests together. The finer noisy sets have noise without images.
- All references have a finite number of steps, 50 for `yld2000_dn` and `hill-axes`, whose step errors are therefore a little too small.
- `hill45` with incremental fields: with 8 early steps some starts led to parameters where the stress update does not converge. Such starts are left out.
- Runs on a Ryzen 9 7950X shared with other work, at most 6 threads. No timings were taken; the rule costs two more fits with half the steps, from the parameters found.

### The check of the command line

2026-12-24. `--check-steps` against `load_steps thin` followed by the command line on the thinned folder, `--hardening ludwik`, large deformation. The half fits start from the fit of all steps; the range compared ends at the 99th percentile of the plastic strain at that fit, not at the truth, which real data do not have.

| Data | Fields | Change, even / odd (25 / 26 of 50 steps), % | Against `thin` |
|---|---|---|---|
| `fe_ludwik_exact` | uniform | 0.017 / 0.010 | K within 0.001 MPa |
| `fe_ludwik_exact` | total | 0.006 / 0.010 | K within 0.001 MPa |
| `fe_ludwik_exact` | incremental | 0.033 / 0.097 | same digits |
| `fe_ludwik` | uniform | 0.098 / 0.048 | same digits |
| `fe_ludwik`, `--formulation small` | uniform | 0.090 / 0.086 | K within 0.001 MPa |

**With `--modes N` the two differ**: `thin` copies displacements, so the filter in time sees half of the steps, while `--check-steps` filters all of them and leaves steps out afterwards. On `fe_ludwik` with `--modes 6`, `thin` then the command line gives K = 490.4 / 473.5 for even / odd, the check 487.5 / 461.0 (changes 0.059 / 0.516%, the second above the guidance). The check is meant to hold smoothing and filter fixed and vary the path alone.

### Commands

```sh
export CCX=$HOME/.local/share/vfm-fe/envs/fe/bin/ccx D=data/load_steps
fe() { name=$1; shift; uv run --project scripts/fe scripts/fe/specimen.py --hardening ludwik --e 200000 --nu 0.3 --ramp 1.5 --substeps 1 \
    --threads 3 --output $D/$name --exact $D/${name}_exact --work $D/work/$name "$@"; }
fe demo --y0 174 --k 504 --n 0.51 --width 24 --height 36 --thickness 1.5 --roi 18 --pull 0.8 \
    --cut=-12,2.5,5.5,7 --cut=12,-2.5,4.5,6 --steps 224 --size 0.85 --size-at-cuts 0.45
fe hole --shape hole-notches --y0 300 --k 600 --n 0.2 --pull 0.4 --steps 192 --size 1.0 --size-at-cuts 0.35
fe double --shape double-notch --y0 250 --k 400 --n 0.35 --pull 0.8 --steps 192 --size 1.0 --size-at-cuts 0.4
export CCX=$HOME/.local/share/vfm-fe/umat_hill/ccx
for a in 30 45 60; do fe hill$a --shape deep-notched --clamped --y0 174.3 --k 504.4 --n 0.51 --hill 176.7,190.5,106.3 \
    --angle $((90 - a)) --size 1.0 --size-at-cuts 0.3 --pull 1.5 --steps 200 --pitch 0.14; done
for s in 1 2 3; do for c in demo hole; do
    uv run --project scripts/fe scripts/fe/noise.py --input $D/$c --output $D/${c}_noise$s --seed $s; done; done

run="cargo run --release --example load_steps --"
export RAYON_NUM_THREADS=6
$run steps demo; $run steps hole; $run steps hill45 total incremental; $run steps hill uniform total; $run steps yld2000 total
$run steps double uniform total; $run steps hill-axes uniform total
$run parts demo; $run parts hill45 total incremental
$run noise demo; $run noise demo-fine; $run noise hole-fine uniform total; $run noise hill45 total incremental; $run noise hill uniform total
$run bias demo; $run bias hole
$run rule                                          # from the stored rows of the others
$run thin data/dc04/DN-45-3 <folder>/DN-45-3 even  # half of the load steps, for other programs
```

`demo` is the noisy stereo DIC of the demonstrator in `data/demonstrator_bench_t6` for `noise`, and the new FE run otherwise.
