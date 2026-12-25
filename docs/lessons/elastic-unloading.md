# False elastic steps: holding the stress helps with strong noise, but is wrong if the test really unloads

**In short.** Noise can make a yielding point look elastic for one load step. The program can hold the stress constant in such a step. This removes much of the error from strong noise. It gives wrong results if the specimen really unloads, so it is off by default.

## The question

In a test with rising load, a point which has started to yield normally continues to yield. Noise can reduce its measured strain in one load step. The solver then calculates elastic unloading, and the stress falls below the yield surface although this did not happen in the test. We asked whether a special treatment of such steps improves the result.

## The options

The option `--unloading` decides what happens when a point was plastic in the last load step and is elastic in the present one:

| Option | What the program does |
|---|---|
| `none`, the default | It uses the measured strain as it is. |
| `hold` | It reports the stress of the previous load step. A second elastic step in a row is reported as calculated. |
| `hold-until-yield` | It reports the stress of the last plastic step until the point yields again. |
| `extrapolate` | It replaces the measured strain increment by the previous one, for one load step. |

## What we found

**With strong noise the gain is large.** We added noise of 200 microstrain to exact strain and identified the hardening modulus H with the uniform virtual field. The error of H was -23% without treatment, -15% with `hold` and -0.4% with `hold-until-yield`. Sensitivity-based virtual fields (SBVFs) gave a similar picture. If they use the incremental sensitivity, a larger error remains.

**After the default smoothing the gain is small.** The strain fit removes most of the noise, so few false elastic steps are left. H then rises by 1 to 2%. With SBVFs, the result can even move past the true value. The errors from noise and from smoothing had partly cancelled, and the option removes only one of them.

**If the test really unloads, the options do harm.** We added five load steps of real unloading to a test. Without treatment the result stayed correct. With `hold`, H was about 7% too low. With `hold-until-yield` and `extrapolate`, the identification failed with the uniform virtual field and with SBVFs.

**The option `extrapolate` is unreliable.** With Ludwik hardening and noise it does not converge.

**On a real test nothing changed.** For one DC04 test, no option moved a parameter by more than 1%.

## What follows

- Leave the option at `none`, unless the noise is strong and the load only rises.
- Remember that single points can unload although the total load rises, because other parts of the specimen take over. In our second specimen this happened even without noise. The options changed H by at most 12 MPa there.
- The program prints how many elastic steps follow a plastic one. Read this number as a measure of the noise.
- With every option except `none`, the residual can jump when a parameter changes slightly. The optimiser then has more difficulty.

**Records**: [false elastic unloading](../agents/records/elastic-unloading.md), [Ludwik hardening](../agents/records/ludwik-hardening.md#accuracy)
