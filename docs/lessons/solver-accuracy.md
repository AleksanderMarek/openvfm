# With exact strain the solver returns the parameters within 0.4%; do not check it against FE stress at edges

**Lesson.** On `exact_linear` (truth 210, 1600) the uniform field gives 209.974 and 1598.58, total fields 209.990 and 1599.96, incremental fields 210.007 and 1599.65. On the second specimen (exact F) the largest error is 0.4%, in H. The fast kernels agree with the readable reference within about 1e-4 MPa on the strain of `full_data`. So larger errors come from the data, not from the stress update. FE stress at edge points is a poor reference: take the strain or F of the FE model as exact, not its stress.

**Largest difference from the reference, whole datasets**

| Material | MPa |
|---|---|
| Von Mises, linear | 1.8e-5 |
| Von Mises, Ludwik | 1.1e-5 |
| Hill48 | 4.3e-5 |
| Yld2000-2D, DC04 and BH340 | 2.1e-5 |
| Yld2000-2D, extreme `alphas` | 1.0e-4 |

Most of it comes from storing strain increments as f32, where this was examined (von Mises, Yld2000-2D). With random steps far larger than in a test it grows to 1.3e-4 (Ludwik) and 2.6e-4 MPa (Yld2000-2D).

**FE stress**

- On `exact_linear`, all differences above 5 MPa come from 30 of 13670 points, in the outermost cells of the notches, with up to 87.4 MPa. There the strain and the stress of the FE model disagree with each other. The cause is not established.
- On the second specimen, single edge points are up to 235 MPa off.
- A CalculiX model is not in plane stress at each point: on a coarse mesh the stress through the thickness is 2.3 MPa RMS and up to 52 MPa.

**The reference can be wrong, too.** For n = 0.12 its Newton iteration cycled at first yield and returned without converging, 2.2e-4 MPa off. It now keeps a bracket.

**Records**: [solver accuracy](../agents/records/solver-accuracy.md), [fields](../agents/records/sensitivity-fields.md), [von Mises](../agents/records/von-mises-speed.md#findings-from-the-fast-cpu-version), [Ludwik](../agents/records/ludwik-hardening.md#accuracy), [Hill48](../agents/records/hill48.md#accuracy), [Yld2000-2D](../agents/records/yld2000.md#accuracy), [second specimen](../agents/records/calculix-second-specimen.md#second-specimen)
