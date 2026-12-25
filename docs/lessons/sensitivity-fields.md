# Sensitivity-based virtual fields are the most robust choice, if they use the total sensitivity

**In short.** With exact strain, all kinds of virtual fields give the correct parameters. With noise they differ. Sensitivity-based virtual fields (SBVFs) which use the total sensitivity usually have the smallest error. SBVFs which use the incremental sensitivity react most to noise and to wrong settings.

## The question

The VFM compares the virtual work of the calculated stress with that of the measured force. The virtual fields decide how much each point counts in this comparison. We compared three choices:

- **The uniform virtual field** counts every point in proportion to its volume.
- **Total SBVFs** give more weight to a point if its stress changes strongly when a material parameter changes. There is one virtual field for each parameter.
- **Incremental SBVFs** use only the part of this change which is new in the present load step. For the yield stress, they concentrate on the points which are just starting to yield.

## What we found

**Without noise the choice does not matter.** On our first specimen, all three return the true parameters within 0.1%.

**With strong noise the total SBVFs are best.** We added random noise of 200 microstrain to the strain, new in every load step. The hardening modulus H was then too low in all cases:

| Virtual fields | Error of H |
|---|---|
| Total SBVFs | -17% |
| Uniform virtual field | -23% |
| Incremental SBVFs | -33% |

**With realistic images the order is similar.** In our virtual test from images to the flow curve, the largest error was 0.8% with total SBVFs and 1.8% with the uniform virtual field.

**Incremental SBVFs need care.** They react most to a wrong Young's modulus and to smoothing in time.

## Agreement with the MATLAB code

We repeated an identification of the 2020 MATLAB reports. H agrees within 0.5 MPa for total SBVFs and within 2 MPa for incremental SBVFs, with H near 1600 MPa. The result does not depend on the starting point.

A small difference remains, and we probably know its origin. The internal virtual work multiplies the components of the stress with those of the virtual displacement gradient. In large deformation, the stress used here has two different shear components. The MATLAB code seems to exchange them. A copy of the MATLAB method with this exchange comes closer to the reports than one without it. The effect is 0.15% of H here. It would grow with shear and rotation. The uniform virtual field contains no shear, so it is not affected.

## When to update the virtual fields

SBVFs depend on the material parameters, so the program calculates them again during the fit. Each update changes the function which the optimiser minimises, and its minimum moves.

With Yld2000-2D and noisy strain, the minimum moved back and forth. One combination of parameters, mainly `alpha_2`, `alpha_3` and `alpha_6`, has little effect on the residuals. The minimum moves easily along it. In one case, each move was still 92% as long as the one before, so the fit needed 97 updates.

The rule of the MATLAB reports made this worse. It lets the optimiser settle almost completely before each later update, so every update causes the full move. We now update earlier: the limit for an update is divided by 1.5 after each update, not by 3.1. On the case above, a fit needs about 70 evaluations of the model instead of about 360. The parameters are the same. Von Mises and Hill48 need as many evaluations as before.

We do not know why the noise of some tests makes the moves so persistent.

## Limits

- We tested von Mises materials on two notched specimens and one with a hole.
- **Total SBVFs do not remove the error of the strain fit.** At tight notches, the yield stress is about 3% too low with total SBVFs and with the uniform virtual field alike.
- **They are not better in every case.** We estimated how strongly noise on the measured force scatters the Ludwik parameter K. Total SBVFs reduced the scatter on one specimen and made no difference on another.
- The scaling of the residuals decides whether incremental SBVFs are better than the uniform virtual field. The study of the [2017 paper](../../studies/paper_2017/README.md) explains this.

**Records**: [SBVFs and MATLAB](../agents/records/sensitivity-fields.md), [noise](../agents/records/noise-bias.md), [realistic images](../agents/records/realistic-images.md#the-demonstrator-with-realistic-images), [both specimens](../agents/records/smoothing-and-local-fits.md#new-defaults), [Ludwik](../agents/records/ludwik-hardening.md#how-well-one-test-determines-y0-k-and-n), [update rule](../agents/records/sensitivity-fields.md#divisor-of-the-selective-rule)
