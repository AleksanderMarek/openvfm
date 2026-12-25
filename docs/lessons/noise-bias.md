# Noise in the strain shifts the parameters, and repeating the test does not show it

**In short.** Noise makes the identified yield stress too high and the hardening modulus too low. This shift is much larger than the scatter between repeated tests. Reduce the noise before the identification, because more tests or more starting points do not reveal the error.

## The question

One might expect that noise only scatters the results around the true values. The average of several tests would then be correct. We asked whether this is true.

## What we did

We took the exact strain of a notched specimen of a von Mises material and added random noise. We identified the yield stress Y0 and the hardening modulus H, and repeated this with 20 different noise patterns. We used two kinds of noise:

- **Noise which is new in every load step**, as from the electronics of a camera.
- **Noise which is the same in every load step**, as from the reference image. DIC compares every image with this one, so its noise enters all results.

## What we found

**The results shift, but hardly scatter.** With noise of 200 microstrain, new in every load step, and the uniform virtual field, H was 23% too low. The scatter between the 20 patterns was only 0.2%.

**The reason is the curved yield surface.** The stress of a yielding point lies on the yield surface. Noise in the strain moves it along the surface or inside it. The surface is curved outwards, so the average of such stresses lies inside it. The calculated stress is therefore too low on average, and the parameters compensate for this. Noise also creates some false plastic strain, but its effect is small and has the opposite direction.

**New noise in every load step is usually worse.** If the noise stays the same, it moves the stress only once, and the plastic flow then brings the stress back. We compared the two with sensitivity-based virtual fields (SBVFs), which give more weight to points whose stress reacts to the parameters. The error of H was -17% with new noise and -7% with constant noise. Incremental SBVFs, which use only the change of the sensitivity in each load step, are an exception. For them both kinds are equally bad, with -33%.

**More noisy images give a larger shift.** With ten times as many load steps, each with its own noise, the error of H grew from about 0.3% to 1.0%. The noise was weak in this case.

## What helps

- **Take images before loading.** The average of about ten images of the unloaded specimen shows the noise of the reference image. Subtract it from all displacements (`--unloaded`). We tried this on simulated images with new noise in every image, together with smoothing in time. The noise of the deformation gradient fell by about half. H rose from 1490 to 1542 MPa with the uniform virtual field, where 1600 MPa is true. With weaker noise the average result hardly changed, but repeated tests agreed better.
- **Smooth the displacements.** The error of the [strain fit](smoothing-edges.md) has the opposite sign, so the two partly cancel. A good result can therefore be luck.
- **Treat false elastic unloading**, if the noise is strong. The lesson [False elastic steps](elastic-unloading.md) explains this option and its danger.

## Limits

We explained the cause for von Mises with linear hardening. For the anisotropic Hill48 model we saw the same kind of shift, but we did not study its cause again.

**Records**: [how noise causes the shift](../agents/records/noise-bias.md), [images before loading](../agents/records/smoothing-and-local-fits.md#images-before-loading-remove-the-noise-of-the-reference), [weaker noise](../agents/records/riley-images.md#camera-noise), [Hill48](../agents/records/hill48.md#what-identifies-the-parameters-synthetic-tests)
