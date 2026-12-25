# In the whole chain, the step from displacements to strain makes the largest error

**Lesson.** In the demonstrator, one virtual test from FE to the flow curve, exact F gives the curve within 0.07% (uniform) and 0.12% (total). Exact displacements with the default plane fit give 1.63 and 0.75%. DIC adds nothing to that, and camera noise little: 1.80 and 0.79% for the worst of three seeds with realistic images. So neither the solver nor the camera limits this result.

| Largest error of the flow curve, % | Uniform | Total |
|---|---|---|
| Exact F | 0.07 | 0.12 |
| Exact displacements, default fit | 1.63 | 0.75 |
| Stereo DIC, ideal images, no noise | 1.56 | 0.77 |
| Stereo DIC, ideal images, worst of 3 seeds | 1.36 | 0.74 |
| Stereo DIC, realistic images, worst of 3 seeds | 1.80 | 0.79 |

**When it holds**

- One specimen with wide notches, Ludwik hardening, bending of order 3 removed. Tighter notches make the same step worse, see [width](fit-width.md).
- A narrower fit (`--smoothing 1`) is better on exact displacements and useless with noise: Y0 goes to 190 and 184 MPa instead of 174.
- 11 of 12 tolerances are met with ideal images and 8 of 12 with realistic ones. In the first run it was 21 and 16 of 24. In between the user removed the limits on flow curves from displacements and DIC and on the spread between seeds, with the results known; one of the misses was among them. The other tolerances were set beforehand and not loosened.
- Realistic noise raises the spread between seeds from 0.26 to 0.70% (uniform) and 0.10 to 0.50% (total). Three seeds are few.
- **A small residual does not show that the model is right.** The small strain formulation lowers the curve by 6.9% and leaves almost no residual in the uniform field.

**Time**: about 16 minutes on the laptop. In the first run DIC took the most, 4.3 of 9.7. The whole chain takes 2.7 minutes on a Ryzen 9 7950X with 16 threads.

**Records**: [demonstrator](../agents/records/demonstrator.md), [with realistic images](../agents/records/realistic-images.md#the-demonstrator-with-realistic-images). The document: [`demonstrator.md`](../demonstrator.md)
