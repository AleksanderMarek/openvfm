# Rendered images are accurate enough; it is their noise which must be realistic

**Lesson.** Images drawn by pyvale's Riley, taken through DIC, give the parameters of the exact displacements within 0.1 MPa in Y0 and 0.4 MPa in H, for uniform and total fields on the notched specimen. But ideal images with the measured noise of the camera give only 44 to 47% of the scatter of real DIC. Images with realistic contrast, blur and noise give 83 to 91%. Judge methods against noise on these.

**Settings of the renderer**: blur of 0.5 pixels, 2 texels and 4 samples per pixel. Fewer samples than texels make the displacements up to 25 times noisier. Without blur, scatter triples even on exact images.

**What realistic images still miss**

- **Near edges they are too good**: 68 to 81% of the real scatter. Real specimens get darker there.
- Real points move together over long distances. Warm air is a likely cause, not proven.
- `--vibration` overstates vibration: it moves the two cameras against each other by 0.028 pixels, and 0.014 were measured. Vibration raises the residual, noise does not.

**Noise must be new in every image.** The noise of `image_noise1pc` is one pattern fixed to the pixels. With the MATLAB smoothing it moves H from 1522 to 1516, and independent noise of the same strain amplitude moves it to 1407 (uniform).

**When it holds**

- At tight notches DIC itself is a source of error: without noise it moves H by -36 MPa with the uniform field, at the default width.
- The clean MatchID images lose 24 MPa of H which pyvale does not lose on images by Riley. Pattern, contrast or the way MatchID deforms images are possible causes. They were not separated.
- "Realistic" was matched to two cameras and one specimen of 2018. A second specimen has the same distribution of grey levels, but is less sharp.

**Records**: [images by Riley](../agents/records/riley-images.md), [realistic images](../agents/records/realistic-images.md), [displacements from the images](../agents/records/displacements-from-images.md)
