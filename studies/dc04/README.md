# Can notched tests determine the anisotropy of DC04 steel?

DC04 is a steel for sheet metal forming. This page tells what we learned from ten real tests of this steel, which the author measured for the paper of 2020. The [log](log.md) has all numbers and commands. It is written for agents.

## In short

- **Notched tests alone do not determine the Yld2000-2D model.** The fit gives an r-value of 1.94 at 45 degrees, while tensile tests give 1.38. Its stress in biaxial tension is about 4% too low. The force does not show this, because it fits well.
- **One biaxial point and the flow curve at 0 degrees help.** With both held, the r-value at 45 degrees is 1.63. This fit also predicts the strain across the width of two notched tests best. One of these tests was not in the fit.
- **The yield surface of DC04 changes its shape during plastic deformation**, mostly in biaxial tension. Our model has a fixed shape. In a simulation, this difference gives the same pattern of errors as in the real tests, but not the same size. It is a part of the explanation, not all of it.
- **The early load steps raise the r-value.** Without them in the fit, the r-value at 45 degrees falls from 1.94 to 1.60 and 1.74 in our two sets of tests. This agrees with a changing surface, but does not prove it.
- **The trends count more than the exact numbers.** The tests are few and not perfect, and the numbers depend on how the data are processed.

## The question

The properties of a rolled sheet depend on the direction in which it is pulled. We call this anisotropy. Two measured quantities show it:

- **The yield stress** in each direction.
- **The r-value**, which is the plastic strain across the width divided by the plastic strain through the thickness. If r is large, the sheet becomes narrower rather than thinner.

A material model describes both with a yield surface. This surface tells at which combinations of stress the sheet yields, and its slope gives the r-value. We used two models. Hill48 has three parameters for the anisotropy, and they fix the r-values and the yield stresses together. Yld2000-2D has eight, so it can describe the two separately.

The usual way to find these parameters needs several simple tests. The virtual fields method (VFM) uses specimens with notches instead. Such a specimen contains many different stress states, so fewer tests should be enough. This is useful only if the parameters are also valid for tests which were not used to find them. We therefore asked whether notched tests determine the parameters, and what is missing if they do not.

## The data

**Notched tests.** The specimens have two deep notches. They were pulled at 30, 45 and 60 degrees to the rolling direction of the sheet. Their names are DN-30, DN-45 and DN-60, and a last number counts the repeats. Three of the ten specimens bent during the test. We fitted only the other seven.

**Strain.** We calculated the displacements from the raw photographs with stereo DIC. The calibration of the cameras is poor for three of the seven tests. We state this and did not change it.

**Rolling direction.** Nobody knew to which side it leans in the photographs. We found the side from the strain field before the first fit. In DN-45-1 we could not see it, but this test changes the r-values by only about 0.02 if it leans the other way.

**Tensile and bulge tests.** Tensile tests at 0, 45 and 90 degrees give the yield stress and the r-value in these directions. In a bulge test, pressure stretches the sheet in all directions at once. This gives the stress in biaxial tension.

**Fits.** We identified the models with sensitivity-based virtual fields (SBVFs), which give most weight to the points whose stress reacts to a parameter. Each identification started from eight different sets of parameters.

## What notched tests give alone

We fitted both models to three notched tests, one at each angle. A second set of three other tests shows the scatter. The stress in the table is given at a plastic strain of 5%.

| | r at 0, 45, 90 degrees | Stress at 0, 45, 90 degrees, MPa |
|---|---|---|
| Tensile tests | 1.89, 1.38, 2.08 | 290, 306, 297 |
| Yld2000-2D, notched tests only | 1.84, 1.94, 2.45 | 284, 303, 292 |
| Yld2000-2D, with bulge test and flow curve at 0 degrees | 1.78, 1.63, 2.00 | 291, 306, 298 |
| Hill48, notched tests only | 1.22, 1.23, 1.32 | 297, 303, 303 |

**Hill48 misses the anisotropy.** Its r-value is almost the same in all directions, and so is its stress. Yld2000-2D finds the peak of the stress near 45 degrees, as in the tensile tests.

**The r-value of Yld2000-2D at 45 degrees is too high.** The second set of tests also gives 1.94, so this is not scatter. The paper of 2020 had a similar value, 1.86, from its own analysis of the notched tests.

**The stress in biaxial tension is too low.** The bulge test gives 1.13 times the stress of the tensile test at 0 degrees, and the fit gives 1.08. This is about 4% less. The predicted curve of the bulge test is about 9% too low, because the stress at 0 degrees is too low as well.

**The r-values at 0 and 90 degrees are not determined.** When we fitted all seven tests together, we found two more sets of parameters. They differ from the first one by up to 0.7 in the r-value at 90 degrees. The fits do not decide between the three. All of them give 1.9 at 45 degrees.

**The method alone does not cause this.** We did the same with simulated tests of a steel which follows Yld2000-2D exactly. The r-values were then correct within 0.1, and the stress within 0.5%.

**More parameters need more tests.** We fitted the tests of two angles and predicted the force at the third. The error is 4 to 8% with Yld2000-2D and 2 to 5% with Hill48. The simulated tests show the same: Yld2000-2D needs three angles.

## What one biaxial point changes

As in the paper of 2020, we then held two things which other tests had measured. The first is the biaxial point of the bulge test. The second is the flow curve of the tensile test at 0 degrees. The notched tests determine the rest.

The r-value at 45 degrees falls to 1.63, and to 1.68 with the second set of tests. At 90 degrees it falls from 2.45 to 2.00, close to the 2.08 of the tensile tests. At 0 degrees it changes little. The bulge stress and the curve at 0 degrees also agree, but this is no result, because we put them in.

**Does this fit describe the notched tests better?** To find out, we turned the question around. We gave the parameters to a finite element model and moved its two ends as the real sheet had moved. We then deformed the first photographs with the calculated motion and measured them with the same DIC. So the predicted and the measured strain have the same noise and the same smoothing. This check uses no virtual fields.

The table shows the error of the strain across the width at the last load step. It is the root mean square over the whole measured field, in microstrain.

| Parameters from | DN-45-3, in the fit | DN-45-4, not in the fit |
|---|---|---|
| Tensile and bulge tests | 1725 | 1262 |
| Notched tests only | 1704 | 2016 |
| Notched tests, with bulge test and flow curve at 0 degrees | **751** | **963** |

- **The combined fit is the best in both tests**, also when all strain components are taken together.
- **It is not the best in everything.** The tensile and bulge tests predict the strain along the pull 6 to 9% better.
- **No set is good enough.** In a simulated test, the correct material gives an error of about 100 microstrain.
- **The force does not help.** All sets predict it within 3%.
- **We do not know which of the two inputs helps most.** In this check, both were always held together.

**The paper of 2020 has a lower value, 1.50.** The reason is mostly the strain calculation at the edges of the specimen. When we calculate the strain as in the paper, our value falls from 1.63 to 1.52. In a simulated test with a true value of 1.35, this calculation gives 1.22, and ours gives 1.32. We therefore kept ours.

## Why the notched tests mislead

**The yield surface changes its shape.** We compared the tensile and bulge tests at equal plastic work. At the start, the biaxial stress is about 1.12 times the stress at 0 degrees. At a plastic work of 60 MPa, it is 1.25 times. The r-values fall by 0.2 to 0.4 over the same range. This is called differential hardening. Yld2000-2D with constant parameters cannot describe it.

**We simulated a steel which does this.** We used the changes measured in DC04, simulated the three notched tests with camera images, and fitted the model with its fixed shape. For comparison, we did the same with a steel whose surface does not change. The table shows the r-value at 45 degrees.

| | Simulated, fixed surface | Simulated, changing surface | Real tests |
|---|---|---|---|
| True value, or tensile tests | 1.35 | 1.22 to 1.43 | 1.38 |
| Notched tests only | 1.33 | 2.84 | 1.94 |
| With bulge test | 1.34 | 1.67 | 1.78 |
| With bulge test and flow curve at 0 degrees | 1.32 | 1.46 | 1.63 |

If the surface is fixed, each fit finds the correct value. If it changes, the pattern is that of the real tests. The r-value is too high, the biaxial stress is too low, and the bulge test brings both closer to the truth. **The size is different.** Without the bulge test, the error is much larger in the simulation than in the real tests. With both inputs held, it is smaller. So something else must contribute in the real tests, and we do not know what.

**The notched tests see only a part of the yield surface.** In the simulation, the wrong surface agrees with the true one within 2% for the stress states of the test at 45 degrees. That is why the force fits. But the two surfaces have different slopes there, and the slope gives the r-value. In biaxial tension, which the notched tests do not reach, the fitted surface is 21 to 26% too low.

**We then asked which part of the test causes the error.** Every point of the specimen passes low plastic work first, so the early load steps have much weight in the fit. If the surface changes, one fixed surface cannot describe the early and the late part together. A fit without the early part should then give a lower r-value. If the surface is fixed, nothing should change.

We calculated the stress from the first load step, as before. But only the load steps after a plastic work of 10 MPa, reached by half of the points, counted in the fit. The table shows the r-value at 45 degrees from notched tests only.

| | All load steps count | Only the late load steps count |
|---|---|---|
| Simulated, fixed surface, true value 1.35 | 1.35 | 1.34 to 1.39 |
| Simulated, changing surface, exact strain | 2.97 | 1.67 |
| Simulated, changing surface, with noise | 2.90 to 2.97 | 1.9 to 2.3, not reliable |
| Real tests, first and second set | 1.94, 1.94 | 1.60, 1.74 |

**The real tests behave like the changing surface.** The biaxial stress also moves in the right direction. In the first set, it rises from 1.08 to 1.16 times the stress at 0 degrees, and the bulge test gives 1.13. Two things weaken this result. With noise, almost none of the simulated fits converged, while all fits to the real tests did. And errors of the calibration or bending of the sheet could also disturb the small strains at the start. We did not simulate these errors.

**Leaving out the early part is no remedy.** In the simulation, the r-value stays too high, because the surface also changes later. We also tried the opposite and stopped the tests earlier. This did not lower the r-value of the real tests.

## Limits

- **The tests are from an older campaign.** The calibration is poor in three of the seven sound tests. Some sheets bent out of the plane, and the depth of field was limited. We remove the calculated bending from the strain.
- **The numbers depend on the processing.** The strain calculation at the edges alone moves the r-value at 45 degrees by 0.1.
- **The evidence is small.** We have one steel, one shape of specimen and two or three good tests at each angle. The strain check used two tests, both at 45 degrees. The first simulation of the changing surface used one pattern of noise, the later ones three.
- **The start of yielding matters.** About a third of the plastic work in the simulated tests is done where the tensile and bulge curves are too noisy to show the shape of the surface. Another assumption for this part changed the result, and most of those fits did not converge.
- **The lean of the rolling direction matters at 60 degrees.** If the two tests at 60 degrees leaned the other way, a fit to the notched tests alone would give 1.4 at 90 degrees and not 2.5.
- **The loading speed increased in steps** during the tests, which caused small jumps of the force. The author knows and accepts this limit.

## What is still open

- **What else raises the r-value at 45 degrees?** The changing surface explains only a part.
- **Which input helps most**, the biaxial point or the flow curve at 0 degrees?
- **Would a model with a changing surface be better?** We have not tried one.
- **Which tests would add the missing part?** Tests which reach biaxial tension at large strain are the natural candidates. In a simulation, we replaced the notched test at 45 degrees by a shape with more shear. An hourglass shape lowered the r-value from 2.97 to 1.95, but it corrected the biaxial stress less well. The [study of specimen shapes](../specimens/README.md) looks at other shapes. The general question which tests determine which parameters is [issue 26](https://github.com/AleksanderMarek/openvfm/issues/26).

## What went wrong at first

An SBVF depends on the parameters which we look for, so the program calculates it again during the fit. With Yld2000-2D and the real tests, no fit to several angles ended. Each new calculation moved the solution further than the last one, and the fits went back and forth around one point. We then moved only half of the way at each update. With this change nearly all fits end at the same solution. It does not change the answer: where the usual fits end, both ways give the same parameters. Whether the program should do this by default is a decision of the author, because it needs more time.

## Earlier work: Hill48 alone

Before Yld2000-2D, we fitted only Hill48, with the older displacement files of the same tests.

**The forces are predicted well.** Parameters from two angles predict the force at the third angle within 2 to 5%. Parameters from the tensile tests are only within 7 to 15%. However, a good force proves little. One set of parameters predicted the forces within about 3%, although its r-values were negative, which is impossible for a metal.

**The rest is wrong.** In the rolling direction, no good fit gives an r-value above 1.7, while the tensile tests give 1.89. The stress in the bulge test is 7 to 9% too low.

**Each angle gives a different material.** The table shows the r-values from one test at each angle, after a correction for bending with a polynomial of order 4. The default order is now 3. If Hill48 were right, the first three rows would be equal.

| Parameters from | r at 0 degrees | r at 45 degrees | r at 90 degrees |
|---|---|---|---|
| Test at 30 degrees | 1.67 | 1.02 | 1.00 |
| Test at 45 degrees | 1.33 | 1.08 | 1.44 |
| Test at 60 degrees | 0.92 | 1.02 | 1.65 |
| Measured in tensile tests | 1.89 | 1.38 | 2.08 |

We looked for the cause in the method, the virtual fields, the bending of the sheet, the strain at the edges and the number of images. None of them explains the disagreement ([log](log.md#dc04-again-the-edge-fit-and-fixed-fields-with-a-known-material)). One explanation is left which fits most observations: DC04 does not follow Hill48. Each specimen sees only a part of the possible stress states, and a wrong model adapts to that part. A [study with simulated tests](../anisotropy_fe/README.md) shows that this produces differences of the same kind.
