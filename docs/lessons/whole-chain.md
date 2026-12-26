# Calculating strain from displacements makes the largest error

**In short.** We followed virtual tests from the FE model to the flow curve and measured the error after each step. On both specimens which we used, the step from displacements to strain adds the most. The solver and the DIC add much less. Repeated tests differ mostly because the cameras shake, and not because their pixels are noisy.

## The question

A flow curve from DIC data can be wrong for many reasons. The cameras are noisy, DIC is not exact, strain must be calculated from displacements, and the solver makes its own error. To improve the result, we must know which of these matters most.

## What we did

We used simulated tests whose true flow curve is known. The page [One test through the whole chain](../demonstrator.md) shows one of them in detail:

1. An FE model gives the deformation of a steel sheet with two wide notches.
2. A renderer draws images of the deformed sheet, as two cameras would see it. The images are matched to photographs of a real test.
3. DIC measures the displacements from these images.
4. The linear strain fit calculates the strain. It fits a plane to the displacements around each point, and the slope of the plane gives the strain.
5. The solver identifies the flow curve from the strain and the force.

We then started the identification at different places in this chain. If we start with exact data from the FE model, all errors of the earlier steps are absent.

We did this for two specimens of the same material. The first demonstrator is a sheet 24 mm wide with two unequal notches. The specimen of the public dataset is 45 mm wide and has two round notches of radius 11 mm.

## What we found

The two columns of each table are two choices of virtual fields. The uniform virtual field counts every point in proportion to its volume. Sensitivity-based virtual fields (SBVFs) give more weight to points whose stress reacts to the parameters.

**The specimen of the public dataset**, RMS error of the flow curve:

| The identification starts from | Uniform virtual field | SBVFs |
|---|---|---|
| Exact deformation from the FE model | 0.03% | 0.02% |
| Exact displacements from the FE model | 0.53% | 0.37% |
| DIC on images without noise | 0.52% | 0.37% |
| DIC on images with noise, 5 noise patterns | 0.39 to 0.65% | 0.27 to 0.39% |

**The first demonstrator**, largest error of the flow curve. The largest error is always larger than the RMS error, so do not compare the two tables with each other:

| The identification starts from | Uniform virtual field | SBVFs |
|---|---|---|
| Exact deformation from the FE model | 0.07% | 0.12% |
| Exact displacements from the FE model | 1.63% | 0.75% |
| DIC on images with noise, worst of 3 noise patterns | 1.80% | 0.79% |

- **The solver is accurate.** With exact deformation, its error is about 0.1% or less.
- **The strain fit makes the largest error.** The displacements in the second row are exact, so the whole increase comes from calculating the strain.
- **DIC without noise adds almost nothing.**
- **Noise moves single results in both directions.** It can hide a part of the error of the strain fit. This is luck, and it does not mean that noisy data are better.
- **With SBVFs, repeated tests agree better.** On the specimen of the public dataset, the two most different flow curves are 0.21% apart with SBVFs, and 0.78% with the uniform virtual field.

**Why do repeated tests differ?** Our virtual cameras shake: each image moves by about 0.02 pixels at random. This makes the whole sheet seem a little larger or smaller, which is a false strain of about 7 microstrain at all points. The noise of the pixels, in contrast, is new at every point and averages out. We repeated the run of the public specimen without shaking, but with the same noise:

| | With shaking | Without shaking |
|---|---|---|
| Largest difference between two flow curves, uniform virtual field | 0.78% | 0.11% |
| Largest difference between two flow curves, SBVFs | 0.21% | 0.01% |
| Residual of the uniform virtual field | 28 to 40 N | 5 N |

The mean error of the flow curve hardly changed. It is about 0.5% with the uniform virtual field and 0.34% with SBVFs in both runs. Our two cameras shake against each other about twice as much as the real ones did ([lesson on drawn images](synthetic-images.md)), so real tests may repeat better in this respect.

## What follows

- To improve the result, improve the strain near the edges first. What we know about this is on the page [Strain near edges](../open-problems/strain-near-edges.md).
- Do not simply reduce the smoothing. A much narrower strain fit is better on exact displacements. With noise it is worse: on both specimens, the yield stress came out 16 to 20 MPa too high.
- Mount the two cameras so that they cannot move against each other. This helps repeated tests to agree, but it does not remove the error of the strain fit.
- **Do not trust a small residual.** We fitted these data with the small strain formulation, which is wrong for them. On the specimen of the public dataset, the flow curve was then 13% too low at the largest strains, but the residual of the uniform virtual field hardly changed.

## Limits

- Both specimens have wide notches, and both have the same hardening law. With tighter notches the strain fit makes a larger error, see [Choosing the strain fit](strain-fit.md).
- The noise patterns of one specimen share the same speckles.
- Before the runs, we wrote down what we expected. On the specimen of the public dataset, one of 12 expectations for measured data was wrong: we had expected any two repetitions to agree within 0.4%. We had not thought of the shaking cameras.

**Records**: [both specimens](../agents/records/demonstrator.md), [realistic images](../agents/records/realistic-images.md#the-demonstrator-with-realistic-images)
