# Calculating strain from displacements makes the largest error

**In short.** We followed one virtual test from the FE model to the flow curve and measured the error after each step. The step from displacements to strain adds the most: 1.6% in the flow curve with the uniform virtual field. The solver, the DIC and the camera noise add much less.

## The question

A flow curve from DIC data can be wrong for many reasons. The cameras are noisy, DIC is not exact, strain must be calculated from displacements, and the solver makes its own error. To improve the result, we must know which of these matters most.

## What we did

We built a virtual test whose true flow curve is known, the [demonstrator](../demonstrator.md):

1. An FE model gives the deformation of a steel sheet with two wide notches.
2. A renderer draws images of the deformed sheet, as two cameras would see it.
3. DIC measures the displacements from these images.
4. The linear strain fit calculates the strain. It fits a plane to the displacements around each point, and the slope of the plane gives the strain.
5. The solver identifies the flow curve from the strain and the force.

We then started the identification at different places in this chain. If we start with exact data from the FE model, all errors of the earlier steps are absent.

## What we found

We drew two kinds of images. Ideal images have even light and sharp speckles. Realistic images are matched to photographs of a real test.

The table shows the largest error of the flow curve. The two columns are two choices of virtual fields. The uniform virtual field counts every point in proportion to its volume. Sensitivity-based virtual fields (SBVFs) give more weight to points whose stress reacts to the parameters.

| The identification starts from | Uniform virtual field | SBVFs |
|---|---|---|
| Exact deformation from the FE model | 0.07% | 0.12% |
| Exact displacements from the FE model | 1.63% | 0.75% |
| DIC on ideal images, no noise | 1.56% | 0.77% |
| DIC on ideal images with camera noise, worst of 3 noise patterns | 1.36% | 0.74% |
| DIC on realistic images with camera noise, worst of 3 noise patterns | 1.80% | 0.79% |

- **The solver is accurate.** With exact deformation, the error is about 0.1%.
- **The strain fit makes the largest error.** The displacements in the second row are exact, so the whole increase comes from calculating the strain.
- **DIC adds nothing which we can measure**, and camera noise adds little. With ideal images the noise even seems to help. This is luck: its error has the opposite sign and hides a part of the error of the strain fit.
- **Realistic noise makes repeated tests differ more.** With the uniform virtual field, the results of three noise patterns lie within 0.70% of each other, against 0.26% with ideal images.

## What follows

- To improve the result, improve the strain near the edges first. What we know about this is on the page [Strain near edges](../open-problems/strain-near-edges.md).
- Do not simply reduce the smoothing. A much narrower strain fit is better on exact displacements. With noise it is useless: the yield stress becomes 190 MPa instead of 174 MPa.
- **Do not trust a small residual.** We once fitted these data with the small strain formulation, which is wrong for them. At the largest strains the flow curve was then 6.9% too low, but the residual of the uniform virtual field hardly changed.

## Limits

- This is one specimen with wide notches and one hardening law. With tighter notches the strain fit makes a larger error, see [Choosing the strain fit](strain-fit.md).
- Three noise patterns are few.
- The demonstrator meets 11 of its 12 limits with ideal images and 8 of 12 with realistic ones. In the first run it met 21 of 24 and 16 of 24. The author removed the limits for flow curves from displacements and DIC after the results were known, and two of the three limits missed with ideal images were among them. So the higher share is not an improvement. The other limits were set before the first run and have not changed.

**Records**: [demonstrator](../agents/records/demonstrator.md), [realistic images](../agents/records/realistic-images.md#the-demonstrator-with-realistic-images)
