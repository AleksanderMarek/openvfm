# The perturbation dX matters for incremental SBVFs, but hardly for total SBVFs

**In short.** Sensitivity-based virtual fields (SBVFs) need a setting dX, the relative change of a parameter which is used to calculate the sensitivity. For total SBVFs, the default choice, its size hardly matters. For incremental SBVFs, a small dX makes the result worse if the load steps are fine.

## What dX does

SBVFs give more weight to points whose stress reacts to a parameter. To find these points, the program calculates the stress twice: with the present parameters, and with one parameter lowered by the fraction dX. The difference between the two is the sensitivity. The default is dX = 0.15, as in the MATLAB code, so the yield stress is lowered by 15%.

Total SBVFs use this difference itself. It stays large after a point has yielded, so many points count.

Incremental SBVFs use only the change of the difference within one load step. For the yield stress, this change is large only while the stress of a point rises from the lowered yield stress to the present one. A small dX makes this range narrow. In each load step, only a few points are then inside it, and we call them active. If few points carry the result, noise can influence it more.

## What we did

We took the exact strain of our first specimen, a notched sheet, and added noise. We identified the parameters with different values of dX between 0.01 and 0.5. We repeated this with finer load steps, up to 500 instead of the original 50.

## What we found

- **Total SBVFs**: the error of the hardening modulus H changed little. With strong noise it was -16% for the smallest dX and -19% for the largest.
- **Incremental SBVFs with 50 load steps**: we found no clear trend.
- **Incremental SBVFs with 500 load steps**: a small dX was harmful. With dX = 0.01, only 60 of 13670 points were active, and H was 1.2% too low. With dX = 0.5, 438 points were active, and the error was below 0.1%. The noise in this comparison was weak.

The errors are shifts in one direction, not scatter. Repeating the test does not reveal them.

A possible reason for the role of the load steps is their size. With 50 steps, the stress of an elastic point rises by about 46 MPa in one step. The range which dX = 0.15 opens is only about 32 MPa wide. Most points therefore cross it within one or two steps, whatever dX is.

## What follows

Keep the default of 0.15 for total SBVFs. For incremental SBVFs with many fine load steps, repeat the identification with a larger dX and compare. Our measurements do not show that 0.15 is the best value.

With strong noise and fine load steps, no dX gives a usable result for incremental SBVFs: the yield stress is then wrong by 12 to 16%.

## Limits

We used one specimen and small strain. The virtual fields were not updated during the identification with finer steps, and these steps were interpolated between the 50 original ones. We do not know whether the result also holds for a real test with fine load steps or for large deformation.

**Records**: [size of the perturbation](../agents/records/sensitivity-fields.md#size-of-the-perturbation-dx), [finer load steps](../agents/records/noise-bias.md#finer-load-steps-and-the-size-of-dx)
