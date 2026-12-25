# The uniform virtual field does not determine Hill48 from one test, but SBVFs can

**In short.** The Hill48 model describes a sheet whose yield stress depends on the direction. With the uniform virtual field, one test fits several sets of its parameters equally well. Sensitivity-based virtual fields (SBVFs) find the correct set, if the material really follows the model and the strain is accurate.

## The question

Hill48 needs a hardening law and three more parameters for the dependence on direction. A notched specimen contains many stress states, so one test may be enough to find all of them. We asked whether this is true, and which virtual fields are needed.

## What we did

We calculated the exact stress of a Hill48 material for the strain of a notched specimen. We assumed that the material was pulled at 0, 45 or 90 degrees to the rolling direction. Then we started the identification from 30 different points and counted how often it found the true parameters. The uniform virtual field counts every point in proportion to its volume. SBVFs give more weight to points whose stress reacts to the parameters.

## What we found

| Tests | Uniform virtual field | SBVFs |
|---|---|---|
| One test at 45 degrees | 5 of 30 starts correct | 30 of 30 |
| Three tests at 0, 45 and 90 degrees together | 24 of 30 | 30 of 30 |

**With one test, the uniform virtual field cannot distinguish some materials.** At 45 degrees, there is a wrong solution in which the yield stresses along and across the rolling direction are exchanged. Its residual is only 0.3 N, which is invisible in a real test. The uniform virtual field does not use the shear stress, and only the sign of the shear distinguishes the two.

**With three tests, one wrong solution remained.** Its residual was 86 N, so it is easy to recognise.

**Noise of the force does little harm** with SBVFs or with three tests. The scatter of the parameters was then at most 1.4%.

**Noise of the strain shifts the parameters in all cases.** With strong noise and no smoothing, the shift was 8% at best. With weak noise it was at most 1% with SBVFs. The lesson on [noise](noise-bias.md) explains the reason.

**A test along an axis of the material is not enough with realistic noise.** We simulated specimens pulled at 0 or at 90 degrees. With SBVFs, the stress was wrong by 5 to 25% for every strain fit, and all noise patterns gave an error in the same direction. The two tests together were accurate within 0.8%.

## A real test

We identified DC04 steel from one real test at 45 degrees. Only SBVFs with Ludwik hardening gave the same result from all 16 starting points. The parameters agree with the published ones within about 5%. Both identifications used the same measured data, so this confirms the method and not the material.

Other choices failed. Incremental SBVFs, which use only the change of the sensitivity in each load step, ended at the limits of the allowed parameters. With Swift hardening, there were two solutions.

The other real tests give different parameters at different angles. The [study of DC04](../../studies/dc04/README.md) describes this.

## What follows

- Use SBVFs for Hill48, or several tests at different angles.
- Combine at least two directions if one of them is along or across the rolling direction.
- Start from several points, and compare the residuals of the solutions.
- A small residual does not prove that the parameters are correct.

## Limits

The simulated tests in the table are a best case. The strain was exact, the hardening was linear, and we made force and stress agree perfectly.

**Records**: [Hill48](../agents/records/hill48.md), [one direction with noise](../agents/records/edges-by-kind.md#with-noise-one-pull-along-an-axis-of-the-material-fails-with-every-method)
