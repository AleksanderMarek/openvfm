# A small perturbation dX harms incremental fields once load steps are fine; total fields hardly react

**Lesson.** For total fields dX hardly matters: from 0.01 to 0.5 the bias of H at 200 microstrain goes from -16.1 to -18.8%, and small values are slightly better. For incremental fields a small dX is harmful once the load steps are fine. With 500 steps, going from dX = 0.5 to 0.01 leaves 60 active points instead of 438, and the error of H grows from -0.07 to -1.20% (20 microstrain, independent noise). With the original 50 steps there is no such trend.

**When it holds**

- **The effect is bias, not scatter.** Scatter does not grow steadily as dX shrinks. It is largest near dX = 0.15.
- A possible reason for the role of the steps: one elastic step of `exact_linear` adds about 46 MPa, more than the window dX Y0 of 31.5 MPa at dX = 0.15. Most points then cross the window within a step or two, whatever dX is.
- At 200 microstrain and 250 steps the trend in H is the same, but Y0 is wrong by 12 to 16%, so no dX is usable.
- The default stays at 0.15, as in MATLAB. The records do not single it out as the best value.

**Not known**: whether this holds when fields are updated during the fit, on real load histories with finer steps, or for large deformation. The finer steps here were interpolated from 50, on one specimen, `exact_linear`.

**Records**: [size of the perturbation](../agents/records/sensitivity-fields.md#size-of-the-perturbation-dx), [finer load steps](../agents/records/noise-bias.md#finer-load-steps-and-the-size-of-dx)
