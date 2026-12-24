# CalculiX matches Abaqus only with eight-node elements in a thin model

**Lesson.** CalculiX has no true plane stress or shell element: it makes a layer of solids. `CPS8R` in a model a hundredth as thick, with the force scaled back, agrees with Abaqus S4R within 0.06% in force and 0.06e-3 mm RMS in displacement. At the real thickness it is up to 0.17% too stiff. Four-node elements are up to 1% too stiff after yield, and a finer mesh hardly helps them.

**When it holds**

- One notched specimen, von Mises with linear hardening, displacements up to 0.5 mm.
- Why four-node elements stay 0.6 to 0.8% too stiff in a thin model is not explained. Neither is the last 0.06%. `CPS4R` at 0.015 mm is useless (+14%).
- `*PLASTIC` hardens in Cauchy stress. An older part of the record says Kirchhoff and is corrected there.
- Ludwik tables of more than 200 rows made CalculiX fail, and plastic strains of 1e-23 in them raised the force at first yield 1.6 times. `fe.py` now avoids both.

**Checks on the second specimen**: eight increments per load step instead of four move H by 1 MPa without smoothing, a finer mesh by up to 4 MPa.

**"Exact" data have limits.** Coordinates rounded to six digits leave 27e-6 of noise in F for the first specimen, 3e-6 for those from CalculiX. Stress at edge points is not exact at all, see [accuracy](solver-accuracy.md).

**Records**: [CalculiX against Abaqus](../records/calculix-second-specimen.md#against-abaqus), [Ludwik](../records/ludwik-hardening.md#calculix), [demonstrator](../records/demonstrator.md)
