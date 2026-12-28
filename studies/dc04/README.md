# DC04 steel: identification of Yld2000-2D from notched tests

DC04 is a steel for sheet metal forming. This page describes what we think at the end of the study, what supports it, and how far we are from the truth. It does not follow the order of the work. The [log](log.md) does, with all numbers and commands, and is written for agents.

## In short

We had two aims.

1. **Can the virtual fields method (VFM) find the real properties of the steel from notched tests? Partly.** Yld2000-2D describes the steel better than Hill48. Three notched tests alone still give a wrong yield surface. With one bulge test and one tensile test added, the stresses agree within about 1%, and two of three r-values within about 0.1. The r-value at 45 degrees stays too high: 1.63 instead of 1.38.
2. **Can the same tests show that a material model is not good enough? Yes, but not through the force.** All models fit the force about equally well. A wrong model shows itself in other ways: its parameters change with the tests or the load steps which we use, and it predicts a wrong strain field.

**The probable main reason for the remaining error** is **distortional hardening**: the yield surface of DC04 changes its shape during plastic deformation. Our models assume isotropic hardening, in which the surface grows but keeps its shape. We have good evidence for this, but no proof, and it does not explain everything.

## Tests, models and reference data

The properties of a rolled sheet depend on the direction of the pull. Two measured quantities show this: the **yield stress** in each direction, and the **r-value**. The r-value is the plastic strain across the width divided by the plastic strain through the thickness.

A material model describes both with a yield surface. This surface tells at which combinations of stress the sheet yields, and its slope gives the r-value. We compared two models. **Hill48** has three parameters for the anisotropy, so its yield stresses and r-values are tied together. **Yld2000-2D** has eight and can describe the two separately.

We used the real tests of the author's paper of 2020. The specimens have two deep notches and were pulled at 30, 45 and 60 degrees to the rolling direction. We measured the displacements again from the original photographs, and identified the models with sensitivity-based virtual fields (SBVFs). Each fit uses three tests, one at each angle. A second set of three other tests shows the scatter.

For the truth we have separate tensile tests at 0, 45 and 90 degrees, and bulge tests. In a bulge test, pressure stretches the sheet in all directions at once, which gives the stress in biaxial tension. We also simulated the notched tests with steels which we chose ourselves, so that we know the right answer.

## Accuracy of the identified models

![r-value and stress against the angle, for three fits and the tensile tests](figures/models.png)

*The first set of notched tests. Small circles are single tensile tests, diamonds their mean. The blue fit was given the stress at 0 degrees and the biaxial point of the bulge test.*

| | Hill48, notched tests | Yld2000-2D, notched tests | Yld2000-2D, with bulge test and 0 degree curve | Tensile and bulge tests |
|---|---|---|---|---|
| r at 0 degrees | 1.22 | 1.84 | 1.78 | 1.89 |
| **r at 45 degrees** | 1.23 | **1.94** | **1.63** | **1.38** |
| r at 90 degrees | 1.32 | 2.45 | 2.00 | 2.08 |
| Stress at 0, 45, 90 degrees, MPa | 297, 303, 303 | 284, 303, 292 | 291 (given), 306, 298 | 290, 306, 297 |
| Biaxial stress / stress at 0 degrees | 1.07 | 1.08 | 1.13 (given) | 1.13 |
| Error of the force, notched tests | 1.4 to 3.9% | 1.5 to 3.7% | 2.2 and 2.8% (FE, two tests) | |

**Hill48 misses the anisotropy.** Its r-values are almost the same in all directions. At 45 degrees it seems closer to the truth than Yld2000-2D, but only because it is too low everywhere.

**Yld2000-2D from notched tests alone gets the shape of the stress right**, and its level within about 2%. The r-value at 45 degrees is far too high. The paper of 2020 found almost the same value, 1.86.

**The bulge test and the curve at 0 degrees correct most of this.** The paper reached 1.50 at 45 degrees in this way, and we reach 1.63. Most of this difference comes from the strain calculation at the edges of the specimen. With the calculation of the paper we get 1.52. In a simulated test, however, that calculation gives an r-value which is too low, so we kept ours.

**A check without virtual fields gives the same order.** We gave each set of parameters to a finite element (FE) model, moved its ends as in the real test, and compared the predicted strain with the measured one. The table shows the error over the whole field and all strain components, in microstrain.

| Parameters from | DN-45-3 | DN-45-4 |
|---|---|---|
| Hill48, notched tests | 2960 | 3075 |
| Yld2000-2D, notched tests | 2456 | 2672 |
| Yld2000-2D, tensile and bulge tests only | 2443 | 2143 |
| **Yld2000-2D, notched tests with bulge test and 0 degree curve** | **1741** | **1947** |
| *The correct material, in a simulated test* | *190* | |

DN-45-4 was not used in any of the fits except that of Hill48, so it is a fair test for Yld2000-2D. Two conclusions follow. The combined fit is the best description which we have of these notched tests, better than the tensile and bulge tests alone. And it is still far from the correct material, so **something is missing in the model or in the measurement**.

## How well the notched tests determine r at 45 degrees

**The notched tests say that it is high, but not how high.** We held the r-value at different values, fitted all other parameters, and looked at the cost, which measures how well the model satisfies equilibrium. The virtual fields were the same for a whole curve, because costs with different fields cannot be compared.

![Cost against the r-value at 45 degrees and the biaxial stress](figures/cost.png)

*Cost divided by the lowest cost of the curve. The dotted lines show the tensile and bulge tests, or the true value for isotropic hardening. "SBVFs from the free fit" were calculated with the parameters of the usual fit. "SBVFs from the constrained fit" were calculated with the parameters of a fit in which the r-value, or the biaxial stress, was held at another value.*

- **Between 1.7 and 2.5 the cost changes by at most 10%.** The value 1.94 is therefore loose.
- **The value of the tensile tests, 1.38, costs 40 to 54% more.** With isotropic hardening, the notched tests and the tensile tests contradict each other.
- **The bulge value costs only 2 to 6% more.** The notched tests hardly object to the correct biaxial stress, but they do not ask for it either. This is why one bulge test helps so much.

## Detecting an insufficient model

**The force cannot.** Hill48 and Yld2000-2D fit it equally well, although their r-values differ by up to 1.1. Other checks do show the problem:

| Check | Hill48 | Yld2000-2D |
|---|---|---|
| Do different tests give the same material? | **No.** A test at 30 degrees gives r = 1.62 at 0 degrees, a test at 45 degrees gives 1.38. The tests at 60 degrees give impossible, negative values. | Two sets of three tests agree at 45 degrees (1.94 and 1.94). A single angle is not enough for this model. |
| Do different load steps give the same material? | Not tried | **No.** Without the load steps before 10 MPa of plastic work, r at 45 degrees falls from 1.94 to 1.60 and 1.74. |
| Is the strain field predicted? | **No**, worst of all | **No**, better but far from the noise |
| Does it agree with a test of another kind? | **No**, neither r-values nor bulge test | **No**, r at 45 degrees and bulge test |

These checks say that something is wrong. They do not say whether it is the model or the measurement. For Hill48 we are confident that it is the model: a [simulated steel which follows Yld2000-2D](../anisotropy_fe/README.md) causes the same differences between the angles, at 40 to 80% of their size.

## Distortional hardening as the probable cause

**Three notched tests are enough if the model is right.** We simulated a steel which follows Yld2000-2D exactly, with realistic noise. The three tests then gave r = 1.35 at 45 degrees, which is the true value, and the biaxial stress within 1%. So neither the method nor the choice of tests is wrong in itself.

**The trouble begins when the model is wrong.** Notched tests contain mostly states between simple tension and stretching without a change of width. The fit bends the surface so that it agrees there, and nothing holds it elsewhere. In our simulation, a surface which was more than 20% wrong in biaxial tension still agreed within 2% with the truth where the test at 45 degrees lies. But its slope was wrong there, and the slope gives the r-value. The bulge test holds the surface where the notched tests do not reach.

**We think that the model is wrong because it has no distortional hardening.** The name differential hardening is also in use. The tensile and bulge tests show it directly. As the plastic work grows from 5 to 60 MPa, the biaxial stress rises from 1.12 to 1.25 times the stress at 0 degrees, and the r-value at 45 degrees falls from about 1.4 to 1.2. Isotropic hardening cannot follow this.

![r-value at 45 degrees with all load steps and with the late ones only](figures/early-steps.png)

*Notched tests only. The early load steps leave the fit, but the stress is still calculated from the first one.*

| Supports it | Speaks against it, or weakens it |
|---|---|
| The change is measured in separate tests. | Below 5 MPa of plastic work, the curves are too noisy to show it. About a third of the work is done there. |
| A simulated steel with distortional hardening gives the pattern of the real tests: r at 45 degrees too high, biaxial stress too low, both better with the bulge test. | The size is different. Notched tests alone give 2.8 to 3.0 in the simulation and 1.94 in reality. With both other tests it is 1.46 against 1.63. |
| Without the early load steps, r falls in the simulated steel with distortional hardening and in both real sets. With isotropic hardening it does not move. | With noise, most of these simulated fits did not converge. All real ones did. |
| The cost curve of the real tests has the same shape as in the simulated steel with distortional hardening: steep below, flat above. | In the simulation the bulge value costs 50 to 100% more, in the real tests 2 to 6%. |

## Confidence in the conclusions

| Statement | Confidence | Because |
|---|---|---|
| Hill48 does not describe DC04 | high | every check fails, and a simulation reproduces the pattern |
| Notched tests alone give a too high r at 45 degrees and a too low biaxial stress | high | two independent sets of tests, and the paper of 2020 |
| A biaxial point and the 0 degree curve improve the result | high | r-values, and the strain of a test which was not in the fit |
| Distortional hardening causes a part of the error | fairly high | the table above |
| It is the main cause | moderate | the size does not agree |
| The true r at 45 degrees for the notched tests is 1.38 | open | r changes during the test, and the measured strain fits a value near 1.6 better |

**What we cannot separate** is how much of the last 0.25 in the r-value comes from the model and how much from the measurement. The tests are from an older campaign. Three of the seven which we could use have a poor camera calibration, some sheets bent out of the plane, and the strain calculation at the edges alone moves the r-value by about 0.1. We did not simulate a poor calibration or its effect on the early load steps. The trends therefore count more than the exact numbers.

**The evidence is also narrow**: one steel, one shape of specimen, and an FE check of two tests at 45 degrees only.

## Recommendations

- **Add a biaxial point** to notched tests before trusting a model with as many parameters as Yld2000-2D.
- **Do not judge a model by the force.** Fit parts of the data, different tests and different load steps, and compare the parameters. Then predict the strain field with FE.
- **A shape with more shear at 45 degrees is no replacement for the bulge test.** In a simulation it brought r at 45 degrees from 2.97 to 1.95, but corrected the biaxial stress less well.

## Open questions

- **Does a model with distortional hardening remove the error?** This would be the decisive test. We would take the change of the biaxial stress from the bulge test and fit the rest. The r-value should then fall towards 1.4, and it should no longer depend on the load steps. We have not started it.
- **Which of the two added tests helps most?** In the FE check they were always used together.
- **Which tests determine which parameters?** This general question is [issue 26](https://github.com/AleksanderMarek/openvfm/issues/26). The [study of specimen shapes](../specimens/README.md) looks at other shapes.
