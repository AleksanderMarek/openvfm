# Holding the stress through false elastic steps helps with strong noise, and is wrong where the test really unloads

**Lesson.** Noise can take a yielding point back inside the yield surface for a step. With white noise of 200 microstrain, `--unloading hold-until-yield` takes the error of H from -22.8 to -0.4% (uniform) and -17.2 to +0.6% (total). After the default smoothing little is left to gain: 1 to 2% in H. The default is `none`.

**The options**

- `hold` removes a third to a half of the noise bias for uniform and total fields, `hold-until-yield` most of it. Incremental fields gain less.
- `extrapolate` is unreliable, and with Ludwik hardening and noise it does not converge.

**When not to use it**

- **Real unloading.** With five steps of unloading to half the load, `hold` gives H -6.7% (uniform) and -7.1% (total), and `hold-until-yield` fails for both. Without treatment the error is at most 0.1%.
- Single points can unload while the load rises, as other parts take over. This happens in the second specimen with exact strain. There the options move H by at most 12 MPa.
- With the default smoothing, noise bias had partly cancelled that of smoothing. Removing it takes total H from 9 MPa too low to 7 (`hold`) or 22 (`hold-until-yield`) too high. Against images without noise it is still an improvement.
- Residuals jump with the parameters for every option but `none`.

**On the real test** `dn45` no option changed a parameter by more than 1%. The truth is unknown.

**Useful either way**: the command line prints the number of elastic steps at the solution. Read it as a measure of noise.

**Records**: [spurious elastic unloading](../agents/records/elastic-unloading.md), [Ludwik](../agents/records/ludwik-hardening.md#accuracy)
