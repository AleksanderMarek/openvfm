# Smoothing in time can help or do harm, so it is switched off

**In short.** The program can remove noise which changes from one load step to the next. On our first specimen this improved the result. On the second one it spoiled the result of one kind of virtual fields completely. It is therefore off by default. If you switch it on, repeat the identification with a weaker setting and compare.

## What the option does

The deformation of a test changes smoothly in time, but the noise is new in every image. The option `--modes` uses this difference, after the strain has been calculated:

1. The program collects the deformation of all points in all load steps in one matrix.
2. It splits this matrix into patterns, called modes, by a singular value decomposition. Each mode is one history in time which is shared by the whole specimen.
3. It keeps the strongest modes and drops the others. The deformation of the test is mostly in the strong modes, while the noise is spread over all of them.

With `--modes auto`, the program decides how many modes stand out from the noise. This choice needs at least 20 load steps.

## What we found

The virtual fields decide whether the option does harm. Incremental SBVFs are sensitivity-based virtual fields which use only the change of the sensitivity in each load step. They are sensitive to the exact moment when a point starts to yield.

- **First specimen, wide notches.** With incremental SBVFs, the hardening modulus H improved from 1494 to 1545 MPa. The true value is 1600 MPa.
- **Second specimen, a hole and tight notches.** With incremental SBVFs, H went from 1728 to 2153 MPa, so the error became four times as large. The automatic choice kept 8 or 9 modes. Modes 8 to 12 are weaker than the noise, but they contain information which these virtual fields need, probably the onset of yielding.
- **The uniform virtual field and total SBVFs**, the default kind, depend much less on the number of modes. Even so, the automatic choice made them somewhat worse on the second specimen.

Averaging over neighbouring load steps is no alternative. With incremental SBVFs, it gave H = 1894 MPa even without noise.

## What follows

- Leave the option off unless noise is a problem.
- If you use `--modes auto`, repeat the identification with `--modes 12` and with more modes. A large change is a warning. You do not need the true parameters to see it.
- The option cannot remove the noise of the reference image, because this noise is the same in every load step. Use [images before loading](noise-bias.md#what-helps) for that.

## Limits

We know the results of both specimens, so a better automatic choice must be tested on a third one. We found the number 12 by comparing with the true parameters. It is not a general recommendation.

**Records**: [modes in time](../agents/records/smoothing-and-local-fits.md#modes-in-time), [second specimen](../agents/records/calculix-second-specimen.md#does-the-linear-fit-with-its-width-rule-carry-over), [both specimens](../agents/records/smoothing-and-local-fits.md#new-defaults), [averaging over time](../agents/records/noise-bias.md)
