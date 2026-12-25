# Smoothing goes wrong where an edge cuts the window; fit planes instead of averaging

**Lesson.** Nearly all of the bias from smoothing arises at edges. On exact displacements a Gaussian average of sigma 2 lowers H from 1596 to 1502 (truth 1600). With the Gaussian at complete windows only and planes elsewhere, H is 1605. Local planes are the default: with noise, all modes in time and sigma 2.65 they gave a smaller error of H than the Gaussian for every kind of field, on both specimens.

**Why.** The average over a one-sided window belongs to a point further inside, so the difference of two of them underestimates the gradient, even in a homogeneous field. A plane is exact there. Inside, both are the same filter. At sigma 2 the error of F within two points of an edge falls from 1688e-6 to 273e-6 RMS.

**Loaded ends.** The Gaussian needs them trimmed: untrimmed, it loses 100 MPa of H and gains 3.5 MPa of Y0 on the image datasets. With planes the change is at most 6.3 and 0.1 MPa.

**When it holds**

- Two specimens, von Mises. On the second, incremental fields have a larger error of Y0 with planes (203.2) than with the Gaussian (210.9), although H is better.
- A plane is still biased where strain is curved near an edge: about -3% in Y0 at tight notches. See [width](fit-width.md) and [quadratic fit](quadratic-at-edges.md).
- Cubic fits follow F more closely, but give no better parameters at equal noise.
- Smoothing the smoothed field again, and extrapolating the parameters to zero noise and width, were tried and dropped.

**Records**: [bias from smoothing, and local fits](../agents/records/smoothing-and-local-fits.md), [ragged outlines](../agents/records/raw-displacements.md#ragged-outlines-the-image-datasets-without-a-trim), [both specimens](../agents/records/smoothing-and-local-fits.md#new-defaults)
