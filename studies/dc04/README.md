# Does Hill48 describe the real tests of DC04 steel?

DC04 is a steel for sheet metal forming. This page tells what we learned from ten real tests of this steel, which the author measured for the paper of 2020. The [log](log.md) has all numbers and commands. It is written for agents.

## In short

- **Our solver reproduces the paper.** For the tests at 45 degrees, our flow curves agree with the published ones within 3%.
- **One set of Hill48 parameters does not describe everything.** It can match the forces of the tests. It cannot match the measured change of width and thickness at the same time.
- **Tests at different angles give different parameters**, although the steel is the same.
- **The most likely reason is the Hill48 model itself.** This is not proven.

## The question

The properties of a rolled sheet depend on the direction in which it is pulled. We call this anisotropy. The Hill48 model describes it with a few additional parameters. Two measured quantities show the anisotropy:

- **The yield stress** in each direction.
- **The r-value**, which is the plastic strain across the width divided by the plastic strain through the thickness. If r is large, the sheet becomes narrower rather than thinner.

The usual way to find these parameters needs several simple tensile tests. The virtual fields method (VFM) uses specimens with notches instead. Such a specimen contains many different stress states, so fewer tests should be enough. This is useful only if the parameters are also valid for tests which were not used to find them.

We therefore asked: does Hill48 describe these tests, and does it predict tests which it has not seen?

## What we did

The specimens have two deep notches. They were cut at 30, 45 and 60 degrees to the rolling direction of the sheet. Their names are DN-30, DN-45 and DN-60, and a last number counts the repeats. In the code, the material angle is measured from the axis across the specimen. DN-30 therefore has the material angle 60 there, and DN-60 has 30. Three of the ten specimens bent during the test. The paper left them out, and so do our combined fits.

Before the first new fit, we wrote down the settings and the measures of the error. We then identified the parameters with sensitivity-based virtual fields (SBVFs). These virtual fields give most weight to the points whose stress reacts to a parameter. Each identification started from eight different sets of parameters, because a reliable result should not depend on the start.

Finally, we used the parameters to predict other tests: notched specimens at another angle, simple tensile tests, and a bulge test. In a bulge test, pressure stretches the sheet in all directions at once.

## What we found

**The forces are predicted well.** Parameters from two angles predict the force at the third angle within 2 to 5%. The value of 5% comes from the pair of 45 and 60 degrees, whose fit did not converge, so it is not a firm result. Parameters from the simple tensile tests are only within 7 to 15%. However, a good force proves little. One set of parameters predicted the forces within about 3%, although its r-values were negative, which is impossible for a metal.

**The r-values are wrong.** In the rolling direction, the measured r-value is 1.89. No good fit of the notched tests gives more than 1.7.

**The bulge test is not predicted.** We compared the stress up to a plastic strain of 10%. The notched tests give a stress which is 7 to 9% too low. The simple tensile tests give a stress which is about 10% too high.

**Each angle gives a different material.** The table shows the r-values from one test at each angle, after a correction for bending with a polynomial of order 4. The default order is now 3. If Hill48 were right, the first three rows would be equal.

| Parameters from | r at 0 degrees | r at 45 degrees | r at 90 degrees |
|---|---|---|---|
| Test at 30 degrees | 1.67 | 1.02 | 1.00 |
| Test at 45 degrees | 1.33 | 1.08 | 1.44 |
| Test at 60 degrees | 0.92 | 1.02 | 1.65 |
| Measured in tensile tests | 1.89 | 1.38 | 2.08 |

**The tests at 60 degrees are difficult.** With SBVFs, the fit often ends at negative r-values. A reasonable solution exists as well, but its remaining error is larger, so the program does not choose it.

## The search for the cause

We looked for the reason why the angles disagree and why the tests at 60 degrees fail.

| Possible cause | What we did | What we found |
|---|---|---|
| The method, or the angle of 60 degrees | We identified a known Hill48 material on the strain of the real tests, with noise. | All fits found the correct material, also at 60 degrees. This is not the cause. |
| The virtual fields | Normal SBVFs are calculated again when the parameters change during the identification. We calculated them only once instead, for a material without anisotropy, and then kept them unchanged. We call them frozen SBVFs. | With the bending removed, every fit reaches one reasonable result. The angles still disagree. |
| Bending of the sheet | We calculated the bending from the displacement out of the plane and removed it. | One test at 60 degrees improved, but this depends on the settings. The angles still disagree. |
| Strain errors at the edges | We used another strain fit near the edges, and we left out rows at both loaded ends. | The strain fit changed little. Without the rows, some good fits were lost. |
| Too few images | We left out every second load step, and we also added images. | Good results changed by up to 1.5%, and a few were lost. We could not show that images are missing, nor that there are enough. |

One explanation is left which fits most observations: DC04 does not follow Hill48. Each specimen sees only a part of the possible stress states. A wrong model then adapts to that part and is wrong elsewhere. A [study with simulated tests](../anisotropy_fe/README.md) shows that this produces differences of the same kind.

## What is not proven

- **We did not show that the model is the cause.** In [simulated tests](../anisotropy_fe/README.md#how-much-of-the-real-disagreement-does-this-explain), a wrong model causes the same pattern of differences between the angles, but only about 40 to 80% of their size. The rest is not explained.
- **The failures at 60 degrees are not explained.** They did not occur in our simulated tests at 60 degrees.
- **We do not know the true parameters.** We can compare tests with each other, but we cannot say which result is right.
- **The evidence is small.** There are two or three good tests for each angle. For DN-30-2 and DN-60-2 the calibration of the two cameras is poor. We used it as it was measured and did not adjust it.
- **The loading speed increased in steps** during the tests, which caused small jumps of the force. The author knows and accepts this limit.

## What is still open

- **How much bending should be removed?** The bending is calculated from a polynomial. Orders 2 and 3 give the same parameters, but order 4 changes the stress by up to 3% with SBVFs. Order 3 is the default, and we do not know which order is right.
- **What happens at the loaded ends?** If we leave out rows there, one test changes by more than repeated tests differ. In simulated tests this hardly matters. We did not look for the reason.
- **Would a better model work?** The Yld2000-2D model has more parameters. We tried it on one real test at 45 degrees, and the fit did not converge.
- **Which tests determine which parameters?** The author wants to start this general question in a different way ([issue 26](https://github.com/AleksanderMarek/vfm_rust/issues/26)).
