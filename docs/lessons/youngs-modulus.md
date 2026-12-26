# A wrong Young's modulus changes the hardening, and DIC data do not reveal it

**In short.** If the Young's modulus is wrong, the identification still gives a plausible result, because the hardening parameters compensate for the mistake. Determine the elastic parameters separately, before the plastic identification.

## The question

Our main dataset comes from simulated images. The reports of 2020 used a Young's modulus of 205000 MPa for it. We were not sure that this was correct, and asked how much it matters.

## What we did

We identified the yield stress and the hardening modulus H with several values of the Young's modulus, first from the DIC data. Later we repeated it with the exact displacements of the FE model behind the images.

## What we found

**A small error matters.** The two candidates, 200500 and 205000 MPa, differ by 2.2%. How far this moves H depends on the virtual fields:

| Virtual fields | Change of H |
|---|---|
| SBVFs, which give more weight to points whose stress reacts to the parameters | 11 MPa |
| Uniform virtual field, which counts every point in proportion to its volume | 33 MPa |
| Incremental SBVFs, which use only the change of the sensitivity in each load step | 136 MPa |

H itself is about 1500 to 1600 MPa in these identifications.

**The DIC data do not show which value is right.** The residual was smallest for values between about 201400 and 202800 MPa, so it pointed to neither candidate. The wrong value even gave an H closer to the truth. Probably two errors cancelled each other.

**The displacements of the FE model gave the answer.** With 200500 MPa, the sum of squared residuals was 65 N². With 205000 MPa it was about 39000 N². The input file of the FE model confirms 200500 MPa.

## What follows

- Identify the Young's modulus and Poisson's ratio from elastic images or from elastic unloading. The author decided that they are never part of the plastic identification.
- An error of about 1% in the strain, the area or the force acts like an error of the Young's modulus. Check these quantities, too.
- **An error of the force does not simply scale the flow curve.** In a simulated test, a force which was 5% too high raised the flow curve by 5% over most of its length, but by up to 6.4% near first yield. The fixed Young's modulus prevents an even change.

## Limits

This is one dataset and one material. Some older tables in the records still use 205000 MPa, so that they can be compared with the reports of 2020. They contain this error.

**Records**: [which value fits the data](../agents/records/sensitivity-fields.md#which-e-fits-full_data), [the FE model has 200500](../agents/records/displacements-from-images.md#the-fe-model-behind-the-images-has-e--200500), [error of the force](../agents/records/demonstrator.md)
