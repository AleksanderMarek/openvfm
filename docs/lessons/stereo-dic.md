# Two cameras avoid false strain, if the axes follow the sheet and the edge points are chosen with care

**In short.** With one camera, a specimen which moves towards the camera seems to stretch. Two cameras (stereo DIC) avoid this error. They need two precautions: the displacements must be written in axes which tilt with the sheet, and points with too little of the specimen in their subset must be left out.

## The question

An object which comes closer looks larger. DIC with one camera cannot distinguish this from strain. We asked how large the error is, and whether two cameras introduce new errors of their own.

## What we did

We drew images of a flat sheet for one and for two virtual cameras. We moved the sheet in known ways: shifts, tilts, stretching and local thinning. The two cameras stood 20 degrees apart and were calibrated from drawn images of a calibration plate. Then we repeated a complete identification on a specimen with a hole and two notches, with a small tilt and a shift towards the cameras.

## What we found

**One camera measures false strain.** A movement of 0.5 mm towards the camera looked like a strain of 0.17%. Steel starts to yield at about 0.1%.

**Two cameras remove this error.** The average error of the strain was below 0.001% for every movement. In the plane of the sheet, two cameras are as accurate as one. The displacement out of the plane is several times noisier than the others.

Two faults appeared only in the complete identification, not in the comparison of displacements inside the specimen:

- **A tilt looks like strain.** The specimen tilted by 0.36 degrees and became thinner. In axes which stay fixed in space, the hardening modulus H changed by 62 MPa with the uniform virtual field, even with exact displacements. With sensitivity-based virtual fields (SBVFs), it changed by 5 MPa. Our scripts therefore write the displacements in axes which tilt with the sheet.
- **Points at the edge can follow the background.** A subset is the square of pixels which DIC compares between two images. At the edge, a part of it shows the background, and pyvale includes this part. When we accepted points with only 40% of their subset on the specimen, H was about 160 MPa lower than with exact displacements for the uniform virtual field. Our scripts now require 60%.

## What follows

- Use two cameras, also for flat specimens.
- Write the displacements in axes which tilt with the sheet.
- Leave out points with less than 60% of their subset on the specimen.

Thinning alone does little harm with one camera. At a stretch of 10%, the false strain was about 0.01%.

## Limits

- The virtual lenses have no distortion, and the calibration plate is perfect. The calibration is therefore better than a real one. **Our results do not show how good a real calibration is.**
- We had set limits for the errors before the first run. One was missed: the displacements in the plane scattered by 0.0034 pixels instead of at most 0.003. The cause is DIC itself, which becomes less accurate when the sheet is stretched.

**Records**: [stereo DIC](../agents/records/stereo-dic.md)
