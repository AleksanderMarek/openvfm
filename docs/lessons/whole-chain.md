# In the whole chain, the step from displacements to strain makes the largest error

**Lesson.** In the demonstrator, one virtual test from FE to the flow curve, exact F gives the curve within 0.07% (uniform) and 0.12% (total). Exact displacements with the default plane fit give 1.63 and 0.75%. DIC adds nothing to that, and camera noise little: 1.83 and 0.77% for the worst of three seeds with realistic images. So neither the solver nor the camera limits this result.

| Largest error of the flow curve, % | Uniform | Total |
|---|---|---|
| Exact F | 0.07 | 0.12 |
| Exact displacements, default fit | 1.63 | 0.75 |
| Stereo DIC, ideal images, no noise | 1.53 | 0.76 |
| Stereo DIC, ideal images, worst of 3 seeds | 1.34 | 0.73 |
| Stereo DIC, realistic images, worst of 3 seeds | 1.83 | 0.77 |

**When it holds**

- One specimen with wide notches, Ludwik hardening, bending kept in. Tighter notches make the same step worse, see [width](fit-width.md).
- A narrower fit (`--smoothing 1`) is better on exact displacements and useless with noise: Y0 goes to 190 and 184 MPa instead of 174.
- 21 of 24 tolerances were met with ideal images and 16 with realistic ones. The tolerances were set beforehand and not loosened.
- Realistic noise raises the spread between seeds from 0.17 to 0.78% (uniform) and 0.07 to 0.52% (total). Three seeds are few.
- **A small residual does not show that the model is right.** The small strain formulation lowers the curve by 6.9% and leaves almost no residual in the uniform field.

**Time**: DIC takes the most, 4.3 of 9.7 minutes on the laptop. The whole chain takes 2.7 minutes on a Ryzen 9 7950X with 16 threads.

**Records**: [demonstrator](../records/demonstrator.md), [with realistic images](../records/realistic-images.md#the-demonstrator-with-realistic-images). The document: [`demonstrator.md`](../demonstrator.md)
