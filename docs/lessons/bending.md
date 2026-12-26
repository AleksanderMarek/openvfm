# Remove the strain caused by bending, but do not trust its size near the edges

**In short.** If the displacement out of the plane was measured, the program removes the strain which comes from bending of the sheet. Six real tests confirm that this correction is needed and has the right direction. Its size close to the edges of the specimen is not verified.

## The question

DIC measures the displacements of one face of the sheet. The solver needs the average strain over the thickness. In a flat sheet the two are equal. If the sheet bends, one face is stretched more than the other, and the measured strain is wrong for our purpose.

## What the program does

With two cameras, we also measure W, the displacement out of the plane. The program uses it in these steps, for each image:

1. It corrects W for thinning. A sheet which becomes thinner also moves its face away from the cameras, and this is not bending. The program calculates the local thinning from a strain fit with a narrow window.
2. It fits one polynomial in X and Y to W over the whole specimen.
3. The second derivatives of the polynomial are the curvature of the sheet.
4. The curvature times half of the thickness is the strain caused by bending. The program removes it from the measured deformation.

This is the default when W is available. `--bending keep` switches it off.

## What we found on real tests

We used six tests on DC04 steel.

**The correction is real.** With the opposite sign, the fit of the force became worse in all six tests. The strain which was removed was also clearly larger than the noise.

**The order of the polynomial is a compromise.** A low order misses part of the shape. A high order turns noise into false bending.

- **Orders 2 and 3** give practically the same material parameters.
- **Order 4** changes the parameters by up to 3% with sensitivity-based virtual fields (SBVFs), and by up to 8% with frozen SBVFs, which are calculated once and do not change during the identification. We do not know which result is right. Near the corners of the specimen, the largest strain which order 4 removes is three to five times that of order 3. There, the result depends on the polynomial and not on data around the point.
- **Orders 5 and 6** add noise and follow the shape only slightly better.

The author chose order 3. This choice has a price: with SBVFs, one real test (DN-60-2) gives a plausible result only with order 4 or 5. For another one (DN-60-1), it depends on the order, on the strain fit and on how the data were prepared.

## What we found on flat sheets

On a flat sheet the correction should change nothing. We tested this on simulated sheets.

- **With SBVFs**, the error of the flow curve changed by at most 0.3 percentage points.
- **With the uniform virtual field**, the change was also small, with one exception: on one dataset the error rose from 1.6% to 4.6%. This is probably an old dataset with faulty points at the edges, so we do not consider it typical.
- **The fit of the force can suffer.** On one noisy dataset, the sum of squared residuals became 14 times as large with order 4, and twice as large with order 3.

Most of these tests used order 4, the default at that time. On the [first demonstrator](README.md#words-which-appear-on-many-pages) we repeated them with order 3, and the flow curve again changed by about 0.3 points at most.

## What follows

- Leave the correction on for data from two cameras.
- **A plausible result does not prove a correction.** With the wrong sign, one test still gave reasonable parameters. Only its residual showed the mistake: the sum of squares was 4 times as large.
- For a test which bends strongly, compare order 3 with order 4 (`--bending remove:4`). If the parameters differ, report both.

## Limits

- Two of the six tests have a poor calibration of the cameras, which we use as it was measured.
- The correction for thinning follows from the geometry, so we keep it. The tests do not confirm it: four of six fit better without it.

What the correction changed for the DC04 results is in the [study](../../studies/dc04/README.md).

**Records**: [bending](../agents/records/bending.md), [order 3 as the default](../agents/records/bending.md#order-3-by-default-2026-12-24), [order on the real tests](../../studies/dc04/log.md#order-of-the-bending-polynomial-on-the-real-tests), [faulty edge points](../agents/records/stereo-dic.md#fe-specimen-50-load-steps)
