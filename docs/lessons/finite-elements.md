# CalculiX agrees with Abaqus only with eight-node elements in a very thin model

**In short.** We use the free FE program CalculiX to make test data with known parameters. It gives the same force as Abaqus within 0.06%, if the model has eight-node elements and is much thinner than the real sheet. The choice of the mesh then hardly affects the flow curve.

## The question

To test the solver, we need FE data which we can trust. Our first dataset came from Abaqus with shell elements in plane stress. CalculiX has no true plane stress or shell element. It replaces each of them by a layer of solid elements. We asked which model comes closest to Abaqus, and how much the remaining error matters.

## CalculiX against Abaqus

We calculated the same notched specimen with both programs and compared the force and the displacements.

- **Eight-node elements in a very thin model agree best.** The model is a hundred times thinner than the sheet, and we scale its force back to the real thickness. The element is called `CPS8R`.
- **At the real thickness** the force is up to 0.17% too high. The layer of solid elements makes the sheet slightly too stiff.
- **Four-node elements are up to 1% too stiff** after yielding, and a finer mesh hardly helps. We do not know why most of this error remains in the thin model.

We also do not know the cause of the last 0.06%.

## Is the mesh fine enough?

We changed the model of the second specimen, which has a hole and two tight notches. For each change we identified the flow curve from the exact deformation and compared it with that of the standard model. The virtual fields were the uniform virtual field and sensitivity-based virtual fields (SBVFs). The table gives the larger of the two changes.

| Change of the model | Largest change of the flow curve |
|---|---|
| 12 increments in each load step instead of 4 | 0.007% |
| Another mesh with the same element sizes | 0.04% |
| Larger or smaller elements, down to half the size | 0.07% |
| The element with full integration, `CPS8` | 0.09% |

For comparison, calculating the strain from exact displacements with the default strain fit causes an error of about 3% on this specimen. The FE model is therefore not what limits an identification.

## What follows

- **Do not interpret differences below about 0.1%** between two methods which were compared on one such FE model.
- **Keep the mesh** if you study another setting. The mesh generator gmsh makes a slightly different mesh each time, even with the same sizes.
- **Do not judge a mesh by its force.** The force changed by at most 0.014%. The strain within 1 mm of the edge changed much more.
- **Exact data have limits, too.** The coordinates of the first specimen were rounded to six digits, which gives about 27 microstrain of noise. For the CalculiX data the value is 3 microstrain. The stress at the edges is not exact at all, see [the lesson on accuracy](solver-accuracy.md).

For models with a table of the flow curve, `fe.py` in `scripts/fe` avoids two faults which we met. CalculiX failed with more than 200 rows, and tiny plastic strains in the table made the force at first yield too high.

CalculiX uses the true (Cauchy) stress in this table, as our solver does.

## Limits

The comparison with Abaqus used one specimen with linear hardening. The study of the mesh used one other shape, also with linear hardening, and only three meshes to estimate the scatter.

**Records**: [the mesh at tight notches](../agents/records/fe-convergence.md), [CalculiX and Abaqus](../agents/records/calculix-second-specimen.md#against-abaqus), [Ludwik hardening](../agents/records/ludwik-hardening.md#calculix), [the demonstrator](../agents/records/demonstrator.md)
