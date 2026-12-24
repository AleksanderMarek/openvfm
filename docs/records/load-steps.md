## How many load steps are enough

2026-12-24, issue 45, synthetic part. The solver takes the strain path as straight within a load step. How many steps does an identification need, which ones matter, and what tells that a test has too few? The real DC04 tests are not part of this.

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

