# Strain noise biases the parameters, and repeating the test does not show it

**Lesson.** Noise shifts the parameters far more than it scatters them. At 200 microstrain, new in every step, the uniform field gives Y0 +7.4% and H -22.8%, with a scatter of 0.03 and 0.2%. Ten times the noise gives 40 to 170 times the bias. So reduce noise before the fit: more draws, tests or starts do not reveal the error.

**Why.** The model stress becomes too low. Noise turns the stress around the yield surface or takes it inside, and the average of points on a convex surface lies inside it. False plastic strain does accumulate, but its hardening is small and acts the other way.

**Noise which changes between steps is worse** than noise which is the same in all steps, because plastic flow turns a single deflection back. With total fields, H is wrong by -17.2 and -6.8%. For incremental fields the two are equally bad (-33.6 and -33.2%).

**More load steps with independent noise give more bias**: -0.26% in H at 50 steps, -0.70% at 250 and -1.03% at 500 (uniform field, 20 microstrain). The number of noisy increments matters, not the number of steps.

**What helps**

- **Images before loading.** They remove the noise of the reference image, which is in all steps. Ten of them cut the noise of F from 131 to 70e-6 at sigma 2, and H rose from 1490 to 1542 (uniform) and 1324 to 1543 (incremental), with the filter in time on. With weaker noise they hardly changed the mean, but narrowed the spread of H between three sets from 8.7 to 1.6 MPa (uniform).
- [Smoothing](smoothing-edges.md), whose own bias has the opposite sign.
- [Treating false elastic unloading](elastic-unloading.md), with strong noise.

**When it holds**: von Mises with linear hardening. For Hill48 the bias was seen (8% at best at 200 microstrain, unsmoothed), but the cause was not studied again.

**Records**: [how noise causes bias](../agents/records/noise-bias.md), [perturbation study](../agents/records/sensitivity-fields.md#size-of-the-perturbation-dx), [images before loading](../agents/records/smoothing-and-local-fits.md#images-before-loading-remove-the-noise-of-the-reference), [camera noise](../agents/records/riley-images.md#camera-noise), [Hill48](../agents/records/hill48.md#what-identifies-the-parameters-synthetic-tests)
