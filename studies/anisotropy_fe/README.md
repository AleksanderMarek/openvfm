# Can a wrong material model explain why the real tests disagree?

This study uses simulated tests, for which we know the true material. It answers two questions which the [real tests of DC04 steel](../dc04/README.md) left open. The [log](log.md) has all numbers and commands. It is written for agents.

## In short

- **The method works at every angle.** We tested this with a material which follows Hill48. With exact data, one notched test at any angle is enough to find it. With realistic noise, one test at 30, 45 or 60 degrees is still enough.
- **A wrong model makes the angles disagree.** We also tested a material which follows another model. Hill48 then gives different parameters at each angle, as in the real tests.
- **The effect is large enough to matter.** In our simulated tests, the wrong model causes about 40 to 80% of the disagreement of the real tests. The rest is not explained.

## Why we needed simulated tests

The sheet has different properties in different directions, and the Hill48 model describes this with a few parameters. We identified these parameters from real notched specimens, which were cut at 30, 45 and 60 degrees to the rolling direction. Each angle gave a different result, although the steel was the same. Some fits at 60 degrees even gave impossible values.

In a real test we do not know the true parameters. We therefore cannot tell whether the method, the measurement or the material model is wrong. In a finite element (FE) simulation we choose the material ourselves, so every difference from the chosen material is an error.

## First question: does the method work at every angle?

We simulated the notched specimen of the real tests with a material which follows Hill48 exactly. The sheet was pulled at five angles between 0 and 90 degrees. We then identified the parameters with sensitivity-based virtual fields (SBVFs), which give most weight to the points whose stress reacts to a parameter.

With the exact deformation from the FE model, every angle gave the correct material. The largest error of the yield stress was below 0.4%, in any direction of the sheet. We also simulated camera images with realistic noise for 30, 45 and 60 degrees. The errors then stayed below 0.9%. Repeated real tests differ by 2 to 3%, so this is accurate enough. Only a single test along or across the rolling direction fails when the data contain noise. Our real tests have other angles.

The test at 60 degrees was as good as the others. The method and the specimen are therefore not the reason for the failures of the real tests at 60 degrees.

One combination failed. The uniform virtual field, in which every point counts in proportion to its volume, needs several tests. With 30 and 60 degrees together, it gave a wrong material: the error was 5.6%, and we had allowed 2%. A third angle solved the problem.

## Second question: what does a wrong model do?

Next, we simulated a material which does **not** follow Hill48. It follows Yld2000-2D, a model with more parameters. The parameters come from the paper of 2020, which found them for DC04 from simple tensile tests and a bulge test. In a bulge test, pressure stretches the sheet in all directions at once. No notched test was used, so the simulated material could not be adapted to our question.

We then fitted Hill48 to these simulated tests, as we had done for the real ones. The r-value shows best what happens. It is the plastic strain across the width divided by the plastic strain through the thickness.

| Hill48 fitted to a test at | r in the rolling direction, simulated | r in the rolling direction, real |
|---|---|---|
| 30 degrees | 1.53 | 1.67 |
| 45 degrees | 1.23 | 1.33 |
| 60 degrees | 0.99 | 0.92 |

The true value of the simulated material is 1.91. None of these three fits finds it. The result becomes smaller as the angle increases, in the same way as in the real tests. The r-values in the other directions also follow the real ones.

The reason is that each test sees only a part of the possible stress states. In our specimen, these states lie between simple tension and stretching without a change of width, in directions close to the pull. Hill48 adapts to this part, and there the stress is correct within 2%. Outside this part the error is about 3 to 4%.

**The measured force does not reveal the wrong model.** With SBVFs, each fit reproduces the force of its own test within 0.3%. A good agreement with the force is therefore no proof of good parameters.

We also fitted Yld2000-2D, the correct model, to the same tests. With exact data, one test at 30, 45 or 60 degrees was enough. With realistic noise a single test was not enough, but the three angles together gave the correct material within about 0.5% in stress.

## How much of the real disagreement does this explain?

DC04 does not follow Yld2000-2D exactly, and no real material follows a model exactly. We therefore do not ask whether the simulated material is DC04. We ask whether a wrong model of a realistic kind can cause a disagreement **as large as** the real one.

To answer this, we compared how the r-values change with the angle of the test. If Hill48 were correct, they would not change at all. The table shows the change from the test at 30 degrees to the test at 60 degrees. Both columns use SBVFs.

| Identified r-value | Change in the simulated tests | Change in the real tests |
|---|---|---|
| in the rolling direction | -0.54 | -0.75 |
| at 45 degrees | +0.02 | 0.00 |
| across the rolling direction | +0.67 | +0.65 |

We then summarised all nine r-values, three from each of the three tests, in one ratio: the simulated change divided by the real change. A ratio of 1 means that the wrong model causes the whole disagreement. A ratio of 0 means that it causes none.

We calculated the ratio for two kinds of virtual fields, always with the same kind on both sides. Normal SBVFs are calculated again when the parameters change during the identification. Frozen SBVFs are calculated once, for a material without anisotropy, and then stay the same.

| Virtual fields in the simulated and the real tests | Simulated change / real change |
|---|---|
| Normal SBVFs, one real test for each angle | 0.83 |
| Frozen SBVFs, one real test for each angle | 0.56 |
| Frozen SBVFs, all good real tests for each angle | 0.43 |

**A wrong yield criterion alone produces the same pattern as in the real tests, and about 40 to 80% of its size.** It is therefore large enough to be a main cause. The rest is not explained.

These ratios are rough. The simulated tests in the table use the exact deformation from the FE model, while the real ones use DIC. With simulated DIC and noise, the ratio for normal SBVFs is about 0.72 instead of 0.83. The real tests with normal and with frozen SBVFs were also prepared in different ways: the bending was removed with a polynomial of order 4 for the first and order 3 for the second. We calculated the two ratios for frozen SBVFs after all results were known.

## What about bending of the sheet?

The real sheets bent slightly out of plane. DIC sees only one face of the sheet, and bending stretches or compresses this face. The solver needs the strain in the middle of the sheet. We therefore calculated the bending strain from the displacement out of the plane, and [removed it](../../docs/lessons/bending.md). It was about 0.004 to 0.02% of strain on average. This is small compared with the plastic strain, but not compared with the strain at first yield, which is about 0.1%.

The simulated sheets stay flat. They must therefore be compared with real tests from which the bending was removed, as in the tables above.

Bending could itself be a reason why the angles disagree. To check this, we compared the real tests before and after the correction, with frozen SBVFs in both cases:

| Change from the test at 30 degrees to the test at 60 degrees | Bending left in | Bending removed |
|---|---|---|
| r in the rolling direction | -0.26 | -0.32 |
| r across the rolling direction | +0.92 | +0.69 |

One difference became smaller, and the other became slightly larger. The angles still disagree clearly, so bending is not the main cause.

## What is not proven

- **The study does not show that DC04 follows Yld2000-2D.** It shows only how large the effect of a wrong model can be.
- **The failures of the real tests at 60 degrees did not appear.** The simulated tests at 60 degrees always gave one reasonable result. Something else must contribute to these failures.
- **Hill48 leaves a larger force error in the real tests**, about 2% instead of 0.3%. The wrong model does not explain this part.
- **We tried one material and one specimen shape.** Another material would give another size of the effect.
