# Do Hill48 and Yld2000-2D describe the real tests of DC04 steel?

DC04 is a steel for sheet metal forming. This page tells what we learned from ten real tests of this steel, which the author measured for the paper of 2020. The [log](log.md) has all numbers and commands. It is written for agents.

## In short

- **Yld2000-2D comes closer to the steel than Hill48.** Fitted to the same notched tests, it finds the peak of the stress near 45 degrees. Hill48 misses it, and its r-value is almost the same in all directions.
- **The r-value of Yld2000-2D at 45 degrees is too high**: 1.9 instead of 1.4 in the tensile tests.
- **The r-values at 0 and 90 degrees are not determined.** Several solutions fit our tests at 30, 45 and 60 degrees, and they differ there by 0.4 to 0.7.
- **The strain of two notched tests lies between both r-values at 45 degrees.** We simulated these tests with each set of parameters. One test is clearly closer to the tensile tests, and the other is in the middle. The value of 1.9 from our fit lies above both.
- **Yld2000-2D needs all three angles.** From two angles, it predicts the third one worse than Hill48.
- **Both models give a stress in the bulge test which is too low.**

The first part of this page is about Yld2000-2D and Hill48 together. The [second part](#earlier-work-hill48-alone) is about our earlier work with Hill48 alone.

## The question

The properties of a rolled sheet depend on the direction in which it is pulled. We call this anisotropy. The Hill48 model describes it with a few additional parameters. Two measured quantities show the anisotropy:

- **The yield stress** in each direction.
- **The r-value**, which is the plastic strain across the width divided by the plastic strain through the thickness. If r is large, the sheet becomes narrower rather than thinner.

The usual way to find these parameters needs several simple tensile tests. The virtual fields method (VFM) uses specimens with notches instead. Such a specimen contains many different stress states, so fewer tests should be enough. This is useful only if the parameters are also valid for tests which were not used to find them.

We therefore asked: does a model describe these tests, and does it predict tests which it has not seen? We asked this for two models. Hill48 has three parameters for the anisotropy, and they fix the r-values and the yield stresses together. Yld2000-2D has eight, so it can describe the two separately.

## What we did with both models

**The tests.** The specimens have two deep notches. They were pulled at 30, 45 and 60 degrees to the rolling direction of the sheet. Their names are DN-30, DN-45 and DN-60, and a last number counts the repeats. Three of the ten specimens bent during the test. We fitted only the other seven.

**The strain.** We calculated the displacements again from the raw photographs, with stereo DIC. Nobody could say how the older displacement files had been processed. The calibration of the cameras is poor for three of the seven tests. We state this and did not change it.

**The rolling direction.** Nobody knew to which side it leans in the photographs. This matters, because a wrong side changes the material angle. We found the side from the strain field before the first fit. In three tests of one day, the direction leans to the other side. In DN-45-1 we could not see it. This does little harm: with the other side for this test, the r-values change by about 0.02.

**The fits.** We identified both models with sensitivity-based virtual fields (SBVFs). These virtual fields give most weight to the points whose stress reacts to a parameter. Each identification started from eight different sets of parameters.

**The control.** We did the same with simulated tests of a steel which follows Yld2000-2D exactly. There we know the true answer.

## What we found with both models

The table compares the fits to all seven tests with separate tensile tests, which no fit has used. The stress is given at a plastic strain of 5%.

| | r at 0, 45, 90 degrees | Stress at 0, 45, 90 degrees, MPa |
|---|---|---|
| Tensile tests | 1.89, 1.38, 2.08 | 290, 306, 297 |
| Yld2000-2D | 2.00, 1.93, 2.53 | 281, 302, 292 |
| Hill48 | 1.22, 1.25, 1.32 | 297, 302, 303 |

**Yld2000-2D gives the correct shape of the stress curve.** The stress is highest near 45 degrees, as in the tensile tests. With Hill48, the curves of stress and r-value are nearly flat.

**The r-value at 45 degrees is much too high.** It is 1.93 instead of 1.38. When we split the tests into two sets without a common test, both give 1.94. The paper of 2020 had a similar value, 1.86, from its own analysis of the notched tests.

**The r-values at 0 and 90 degrees depend on the solution.** The value of 2.00 at 0 degrees looks correct, but it is not a firm result. We found two more sets of parameters for the same tests. None of our eight starting points ended there. We noticed them only because the older displacements lead to one of them. One set has r-values of 2.4 at 0 and 2.1 at 90 degrees, the other 2.0 and 1.8. The fits do not decide between the three sets. The simulations [below](#which-r-value-agrees-with-the-notched-tests) speak against the two additional sets, because their error in the middle of the specimen is about twice as large. At 45 degrees all three give 1.9.

**The method alone does not cause the high r-value.** On the simulated steel, the same method gives the true r-values within 0.11 and the true stress within 0.5%. Hill48 fails there in the same way as in the real tests, with an r-value near 1.2.

**The strain itself shows the high r-value.** At the edge of a notch the sheet is pulled almost in one direction only. The change of width and thickness at this place therefore shows the r-value directly, and no material model is needed. We used simulated tests with known r-values to read it. The seven tests give 1.76 on average, from 1.55 to 1.90. The model of the tensile and bulge tests has 1.35 to 1.51 at the same three angles. The displacements of another DIC program give nearly the same values, and the difference does not depend on the size of the strain. Later we simulated a steel with an r-value of 1.93. The reading was 2.05, so high readings are about 0.1 too high.

**Two angles are not enough for Yld2000-2D.** We fitted the tests of two angles and predicted the force at the third. The error is 4 to 8% with Yld2000-2D and 2 to 5% with Hill48. The simulated tests show that more parameters are the reason: there, too, Yld2000-2D finds the material from three angles and not from two.

**The bulge test is not predicted.** The stress is 5% too low with Hill48 and 9% too low with Yld2000-2D. With its two other solutions, it is about 17% too low. In the other direction the prediction works: Yld2000-2D with the parameters of the tensile and bulge tests gives the forces of the notched tests within 2 to 4%. Hill48 from the tensile tests is 9 to 14% away.

## Which r-value agrees with the notched tests?

The tensile tests say 1.38 at 45 degrees, and our fit of the notched tests says 1.93. To compare them, we turned the question around. We gave a finite element model the parameters, simulated the notched test, and compared the strain with the measured one. This uses no virtual fields and no fit.

**The model** is the part of the sheet between two lines above and below the notches. On these lines, it moves exactly as the real sheet moved, also out of the plane. We then deformed the first photographs of the test with the calculated motion and measured them with the same DIC. So both sides have the same noise and the same smoothing.

**The control.** First we did this with two simulated tests of a known steel, one with each set of parameters. The correct set misses the strain across the width by 0.01% in the middle of the specimen. The wrong set misses it by 0.13% there, and by more than 0.6% near the notches. The method can therefore tell the two r-values apart.

**The real tests.** The table shows the error of the strain across the width at the last load step, in % strain.

| | DN-45-3, middle | DN-45-3, near the notches | DN-45-4, middle | DN-45-4, near the notches |
|---|---|---|---|---|
| Tensile and bulge tests, r = 1.35 | 0.15 | 0.39 | 0.11 | 0.26 |
| Our fit of the notched tests, r = 1.93 | 0.17 | 0.37 | 0.14 | 0.53 |

- **No set agrees with the measured strain.** The errors are more than ten times larger than those of the correct set in the control.
- **The measured strain lies between the two predictions.** If the first set is 0 and the second is 1, DN-45-4 is at 0.3 and DN-45-3 is between 0.4 and 0.5. It stays between them at all load steps with enough strain.
- **The rolling direction does not matter here.** We turned it to the other side for DN-45-3, and the result stayed the same.
- **The force does not help.** Both sets predict it within 3%.

If the r-value alone made the difference, these positions would mean r-values of about 1.5 and 1.6. The four tensile specimens at 45 degrees gave 1.31 to 1.53. This is only a rough translation, because the two sets also differ in other parameters.

## What went wrong at first

An SBVF depends on the parameters which we look for, so the program calculates it again during the fit. With Yld2000-2D and the real tests, no fit ended. Each new calculation moved the solution further than the last one, and the fits went back and forth around one point. We then moved only half of the way at each update. With this change nearly all fits end at the same solution. It does not change the answer: where the usual fits end, both ways give the same parameters.

## Earlier work: Hill48 alone

This part uses the older displacement files of the tests, not our own DIC. In the code, the material angle is measured from the axis across the specimen. DN-30 therefore has the material angle 60 there, and DN-60 has 30.

Before the first new fit, we wrote down the settings and the measures of the error. We then identified the parameters with SBVFs from eight starting points.

We used the parameters to predict other tests: notched specimens at another angle, simple tensile tests, and a bulge test. In a bulge test, pressure stretches the sheet in all directions at once.

### What we found with Hill48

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

### The search for the cause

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

- **We do not know the correct r-value at 45 degrees.** The two notched tests which we simulated do not agree with each other. The model also has an error which both sets of parameters share: the real sheet becomes narrower than predicted between the middle and the notches. We do not know the reason.
- **The r-values at 0 and 90 degrees are not determined**, although one solution agrees with the tensile test at 0 degrees. A test at 0 or 90 degrees would help, but there are none with notches.
- **We did not show that Yld2000-2D is the correct model.** It is closer than Hill48, but it does not predict the bulge test.
- **Hill48 is not good enough for this steel, but we cannot give the exact share of the model in the errors.** In [simulated tests](../anisotropy_fe/README.md#how-much-of-the-real-disagreement-does-this-explain), a wrong model causes differences of the same kind as in the real tests.
- **The evidence is small.** There are two or three good tests for each angle. Three of the seven have a poor calibration of the cameras.
- **The lean of the rolling direction matters at 60 degrees.** We decided it from the strain field. If the two tests at 60 degrees leaned the other way, r at 90 degrees would be 1.4 and not 2.5. For DN-45-1 we do not know the lean, but it hardly matters there.
- **The loading speed increased in steps** during the tests, which caused small jumps of the force. The author knows and accepts this limit.

## What is still open

- **Why does the fit of the notched tests give a higher r-value than their strain shows?** The simulated tests did not show this problem. Three explanations for the difference to the tensile tests are unlikely now:
  - *The way of measuring.* The r-value of the tensile tests also comes from DIC, from the mean strain of the measured length.
  - *The strain.* Their r-value is nearly constant from 2 to 12% strain.
  - *The speed.* The strain rates were similar: up to 0.0009 per second in the tensile tests, and mostly 0.0001 to 0.001 in the notched ones.
- **Do the tests at 30 and 60 degrees show the same?** We have not simulated them with the measured motion yet.
- **Should the program move only half of the way by default?** It helped here, but it needs more time. This is a decision of the author.
- **How much bending should be removed?** The bending is calculated from a polynomial. Orders 2 and 3 give the same parameters, but order 4 changes the stress by up to 3% with SBVFs. Order 3 is the default, and we do not know which order is right.
- **What happens at the loaded ends?** If we leave out rows there, one test changes by more than repeated tests differ. In simulated tests this hardly matters. We did not look for the reason.
- **Which tests determine which parameters?** The author wants to start this general question in a different way ([issue 26](https://github.com/AleksanderMarek/openvfm/issues/26)).
