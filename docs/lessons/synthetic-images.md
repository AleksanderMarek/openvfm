# Drawn images are accurate enough, but their noise must be realistic

**In short.** We draw images of a deformed specimen by computer, so that we can test the whole chain with known parameters. The drawing itself adds no measurable error to the parameters. Ideal images with even light and sharp speckles, however, have less than half of the DIC noise of real photographs. Use the realistic images to judge a method against noise.

## The question

A virtual test is useful only if its images are good enough in two ways. The displacements in the images must be correct. The noise must also be similar to that of a real test. We checked both.

## Are the displacements correct?

The renderer Riley, a part of the project pyvale, draws the FE mesh of a specimen with a speckle pattern. We measured the displacements in these images by DIC and identified the parameters. We compared them with the parameters from the exact displacements of the FE model.

On a notched specimen without noise, the yield stress agreed within 0.1 MPa and the hardening modulus H within 0.4 MPa. This holds for the uniform virtual field and for sensitivity-based virtual fields (SBVFs) in their default form.

At tight notches, DIC itself makes an error. On the second specimen, which has a hole and two tight notches, H was 36 MPa lower than with exact displacements for the uniform virtual field.

## Is the noise realistic?

We compared the images with photographs of a DC04 specimen at rest, taken in 2018 with two cameras. Nothing moved, so all displacements which DIC found were noise.

- **Ideal images**, with even light, sharp speckles and the measured noise of the camera, gave only 44 to 47% of the real noise.
- **Realistic images** gave 83 to 91%. We had matched their brightness, blur and camera noise to the photographs, and added a small vibration. The option is `--realistic`.

Realistic images are still too good in some respects:

- **Near the edges** they reach only 68 to 81% of the real noise. Real specimens become darker there, and our light does not.
- **Real noise is partly shared by distant points.** Warm air between the camera and the specimen is a likely cause, but this is not proven.
- **The vibration is too strong in one respect.** It moves the two cameras against each other twice as much as we measured. Vibration raises the residual of the identification and makes [repeated tests differ](whole-chain.md#what-we-found), while camera noise hardly does.

## Noise must be new in every image

The dataset `image_noise1pc` has the same noise pattern in all images. The noise of the displacements then hardly changes between load steps and does little harm: H fell from 1522 to 1516 MPa. Noise of the same strength, but new in every image, reduced H to 1407 MPa. Do not use this dataset to judge the effect of camera noise. Both values are for the uniform virtual field and the older Gaussian smoothing.

## What follows

- Use realistic images with new noise in every image to judge a method.
- Do not expect real tests to be as good as the virtual ones near the edges.
- Keep the settings of the renderer: a blur of 0.5 pixels, 2 points of the pattern and 4 samples for each pixel along each side. With fewer samples than pattern points, the displacements became up to 25 times noisier. Without blur, the scatter tripled even in perfectly drawn images.

## Limits

- The realistic look was matched to one specimen and two cameras. Photographs of another specimen are less sharp.
- An older set of images without noise, made with the program MatchID, gives an H which is 24 MPa lower than that from exact displacements. Our own images do not show this error. The cause can be the speckle pattern, its contrast or the way in which MatchID deforms the images. We have not separated these.

**Records**: [images by Riley](../agents/records/riley-images.md), [realistic images](../agents/records/realistic-images.md), [MatchID images](../agents/records/displacements-from-images.md)
