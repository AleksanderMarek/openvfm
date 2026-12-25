# With exact strain, the solver returns the correct parameters

**In short.** We gave the solver exact strain from FE models with linear hardening. It returned the yield stress and the hardening modulus within 0.4% of the true values. A larger error therefore comes from the data or from the material model, not from the stress calculation. Do not use the stress of an FE model at the edges to check the solver.

## Why we checked it

The solver is fast because it uses special equations and processor instructions. Such code can be wrong in ways which are hard to see. We therefore checked it in two ways: against known parameters, and against a second program.

## Check against known parameters

We took the strain and the force from FE models with known parameters and identified the parameters again.

- **First specimen**, with wide notches: the yield stress Y0 and the hardening modulus H were correct within 0.1%, for all three kinds of virtual fields.
- **Second specimen**, with a hole and two tight notches: the largest error was 0.4%, in H.

With a power law for hardening, single parameters are less certain, but the flow curve is still accurate. The lesson [One test determines the flow curve](flow-curve.md) explains this.

## Check against a second program

For von Mises and Hill48 there is a slow version which is easy to read, and for Yld2000-2D a slow version of the stress calculation. We compared the stress of the fast and the slow version at every point and in every load step of a full dataset. The largest difference was about 0.0001 MPa, for a Yld2000-2D material with extreme parameters. For all other materials it was below 0.00005 MPa.

The slow version can be wrong, too. For Ludwik hardening with a small exponent n, its repeated correction did not converge at first yield, and the program did not notice. The fast version was correct. We have repaired the slow one.

## Do not check against FE stress at the edges

The stress which an FE program exports at the edge of a specimen is often inaccurate, even if the strain is good. The stress is calculated inside the elements and then extended to the edge.

- **On the first specimen**, all differences above 5 MPa come from 30 of 13670 points. They lie in the outermost cells of the notches, and the largest difference is 87 MPa. There, the strain and the stress of the FE model do not agree with each other. We do not know the cause.
- **On the second specimen**, single points at the edge differ by up to 235 MPa.
- **A CalculiX model is not exactly in plane stress.** On a coarse mesh, the stress through the thickness is about 2 MPa on average and reaches 52 MPa at single points.

Use the strain or the deformation gradient of the FE model as the exact value, not its stress.

**Records**: [solver accuracy](../agents/records/solver-accuracy.md), [parameters found](../agents/records/sensitivity-fields.md), [von Mises](../agents/records/von-mises-speed.md#findings-from-the-fast-cpu-version), [Ludwik](../agents/records/ludwik-hardening.md#accuracy), [Hill48](../agents/records/hill48.md#accuracy), [Yld2000-2D](../agents/records/yld2000.md#accuracy), [second specimen](../agents/records/calculix-second-specimen.md#second-specimen)
