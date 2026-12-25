# CalculiX matches Abaqus only with eight-node elements in a thin model

**Lesson.** CalculiX has no true plane stress or shell element: it makes a layer of solids. `CPS8R` in a model a hundredth as thick, with the force scaled back, agrees with Abaqus S4R within 0.06% in force and 0.06e-3 mm RMS in displacement. At the real thickness it is up to 0.17% too stiff. Four-node elements are up to 1% too stiff after yield, and a finer mesh hardly helps them.

**When it holds**

- One notched specimen, von Mises with linear hardening, displacements up to 0.5 mm.
- Why four-node elements stay 0.6 to 0.8% too stiff in a thin model is not explained. Neither is the last 0.06%. `CPS4R` at 0.015 mm is useless (+14%).
- `*PLASTIC` hardens in Cauchy stress. An older part of the record says Kirchhoff and is corrected there.
- Ludwik tables of more than 200 rows made CalculiX fail, and plastic strains of 1e-23 in them raised the force at first yield 1.6 times. `fe.py` now avoids both.

**The FE model is not what limits an identification.** At tight notches (0.7 mm elements, 0.25 mm at the cuts), change of the flow curve in %, uniform / total:

| Change | Size |
|---|---|
| 12 increments per load step instead of 4 | 0.007 / 0.005 |
| Another mesh of the same sizes | up to 0.039 / 0.019 |
| Other element sizes, down to half | up to 0.057 / 0.073 |
| `CPS8` instead of `CPS8R` | 0.070 / 0.094 |
| For comparison: error of the default fit from exact displacements to strain | 2.98 / 2.84 |

- **Do not read differences below about 0.1% between two methods** from one FE model of this kind.
- **gmsh does not repeat a mesh** from the same sizes. To see the effect of another setting, keep the mesh (`convergence.py same-mesh`).
- **Force does not show it**: it changes by at most 0.014%, while strain within 1 mm of the outline differs by 234e-6 RMS from that with elements half the size.
- One shape and one material; scatter from three meshes.

**"Exact" data have limits.** Coordinates rounded to six digits leave 27e-6 of noise in F for the first specimen, 3e-6 for those from CalculiX. Stress at edge points is not exact at all, see [accuracy](solver-accuracy.md).

**Records**: [convergence at tight notches](../agents/records/fe-convergence.md), [CalculiX against Abaqus](../agents/records/calculix-second-specimen.md#against-abaqus), [Ludwik](../agents/records/ludwik-hardening.md#calculix), [demonstrator](../agents/records/demonstrator.md)
