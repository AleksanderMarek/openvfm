# Can a wrong material model explain why the real tests disagree?

This study uses simulated tests, for which we know the true material. It answers two questions which the [real tests of DC04 steel](../dc04/README.md) left open. The [log](log.md) has all numbers and commands. It is written for agents.

## In short

- **The method works at every angle.** We tested this with a material which follows Hill48. With exact data, one notched test at any angle is enough to find it. With realistic noise, one test at 30, 45 or 60 degrees is still enough.
- **A wrong model makes the angles disagree.** We also tested a material which follows another model. Hill48 then gives different parameters at each angle, as in the real tests.
- **The size of this effect is not settled.** With one type of virtual fields it is close to the real one. With another type it is only half as large.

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

## What is not proven

**We had written down a rule before the fits.** One condition concerned the simulated differences between the angles. They had to reach at least half of the real size, for both types of virtual fields. With SBVFs they have 83% of the real size. The second type is called fixed virtual fields. We calculate them once, for a material without anisotropy, and do not update them. With these, the differences have only 48% of the real size. By our rule, the answer is therefore mixed.

An earlier comparison used provisional results of the real tests, and both types met the rule. The final results of the real tests changed this. We did not change the rule.

There are further limits:

- **The study does not show that DC04 follows Yld2000-2D.** It shows only that a wrong model is enough to cause such differences.
- **The failures of the real tests at 60 degrees did not appear.** The simulated tests at 60 degrees always gave one reasonable result. Something else must contribute to these failures.
- **Hill48 leaves a larger force error in the real tests**, about 2% instead of 0.3%. The wrong model does not explain this part.
- **We tried one material and one specimen shape.**

## What is still open

The comparison for the fixed virtual fields is not quite fair. The simulated results come from fixed virtual fields, but the real results come from SBVFs. A fair comparison needs real results from fixed virtual fields, with the bending of the sheet removed. Such results now exist for one way of processing the data, but we have not compared them by the rule.
