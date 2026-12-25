# Total sensitivity fields are the most robust choice; incremental ones need care

**Lesson.** With exact strain all three kinds of fields return the truth within 0.1% on `exact_linear`. With white noise of 200 microstrain, H is wrong by -17% with total fields, -23% with the uniform field and -33% with incremental ones. In the demonstrator with realistic images, the worst flow curve is 0.77% off with total fields and 1.83% with the uniform field. Incremental fields react most to a wrong E, to smoothing in time and to the number of modes kept.

**Agreement with MATLAB** (2020 reports, `full_data`, E = 205000, large deformation)

| Fields | Here: Y0, H | MATLAB |
|---|---|---|
| total | 209.888, 1547.76 | 209.90, 1547.32 |
| incremental | 208.453, 1607.12 | 208.49, 1605.34 |

- With small strain, every fit from 35 starts reached one result, for both update rules. With large deformation, five starts did.
- **MATLAB pairs the transposed stress** with the virtual gradient. This is not in equilibrium when P is not symmetric. With this and four smaller differences built in, a copy is within 0.5 MPa of the reports in H, so the reports most likely contain it. The effect is 0.15% of H here and would grow with shear and rotation. The uniform field is not affected.

**When it holds**

- Von Mises, two notched specimens and one with a hole. At tight notches the bias of the plane fit is about the same for total and uniform fields (Y0 -2.9 and -3.0% on exact displacements).
- Total fields are not better in every case. For Ludwik with force noise they help on one specimen (K scatters by 4.8 against 7.4%) and not on `full_data` (1.5 against 1.6%).
- The scale of the residuals decides whether incremental fields beat the uniform one: see the study [`paper_2017`](../../studies/paper_2017/log.md).

**Records**: [sensitivity-based fields](../agents/records/sensitivity-fields.md), [noise](../agents/records/noise-bias.md), [realistic images](../agents/records/realistic-images.md#the-demonstrator-with-realistic-images), [new defaults](../agents/records/smoothing-and-local-fits.md#new-defaults), [Ludwik](../agents/records/ludwik-hardening.md#how-well-one-test-determines-y0-k-and-n)
