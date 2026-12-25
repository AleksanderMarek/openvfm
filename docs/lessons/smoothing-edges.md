# Do not average displacements near an edge: fit a plane instead

**In short.** Measured displacements must be smoothed before strain is calculated. A Gaussian average makes the strain too small at the edges of the specimen, and the hardening modulus H becomes about 6% too low, even without noise. The linear strain fit avoids most of this error. It is the default.

## The question

Strain is the gradient of the displacements, and a gradient amplifies noise. The displacements must therefore be smoothed. We asked how much error the smoothing itself causes, and where in the specimen it arises.

## What we did

We compared two methods on the first specimen, a sheet with two wide notches. Its true hardening modulus is 1600 MPa.

- **Gaussian average and differences**, the method of the MATLAB code. It has two steps. First, each displacement is replaced by a weighted average of its neighbours. Then the gradient is calculated as the difference of the averaged displacements of neighbouring points.
- **Linear strain fit.** It has one step. A plane is fitted to the displacements around each point, with the same kind of weights. The slope of the plane is the gradient.

We used exact displacements from the FE model, so that all errors came from the method and not from noise.

## What we found

With the Gaussian average, H was 1502 MPa. With the linear strain fit it was close to 1609 MPa.

**Nearly all of the error arises at the edges.** To show this, we used the Gaussian average only at points which are surrounded by measured points on all sides, and the linear strain fit near the edges. H was then 1605 MPa. Inside the specimen the two methods give the same gradient.

The reason is the missing half of the neighbours. At an edge, the average contains only points on the inner side, so it represents the displacement of a point further inside the specimen. The differences between such averages are too small, even if the strain is uniform. A plane does not have this problem: it gives the exact slope as long as the strain is uniform around the point.

**The linear strain fit was also better with noise.** The error of H was smaller for every kind of virtual field, on this specimen and on a second one with a hole and two tight notches.

## What follows

- Use the linear strain fit, which is the default.
- If you use the Gaussian average, leave out the rows at the two loaded ends of the measured region. With these rows, H fell by another 100 MPa on our image data. With the linear strain fit the same rows changed H by at most 6 MPa.

## When it does not hold

- **The strain must be nearly uniform around the point.** At tight notches it is not. The yield stress is then about 3% too low with the linear strain fit. The lesson [Choosing the strain fit](strain-fit.md) describes what helps.
- **One case favours the Gaussian average**: incremental SBVFs, the virtual fields which use only the change of the sensitivity in each load step. On the second specimen with noise, their yield stress was 203 MPa with the linear strain fit and 211 MPa with the Gaussian average. The true value is 210 MPa. H was nevertheless better with the linear strain fit.
- Both specimens are of a von Mises material.

## What we tried and dropped

- **Polynomials of the third order** follow the strain more closely. With equal noise, they did not give better parameters.
- **Smoothing the smoothed displacements again**, to correct for the first smoothing, was no better than one linear strain fit.
- **Extrapolation of the parameters** to zero noise and zero width of the window did not remove the errors of DIC.

**Records**: [error from smoothing](../agents/records/smoothing-and-local-fits.md), [rows at the loaded ends](../agents/records/raw-displacements.md#ragged-outlines-the-image-datasets-without-a-trim), [both specimens](../agents/records/smoothing-and-local-fits.md#new-defaults)
