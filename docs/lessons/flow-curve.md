# One test determines the flow curve, not Y0, K and n

**Lesson.** With Ludwik hardening, K and n correlate by 0.99. Noise of 10 N on the force, 0.16% of the largest, moves K by 7% on `fe_ludwik_exact`, but the flow curve by only 0.2% at a plastic strain of 0.01. Compare flow curves over the strains which were reached, not parameters.

**When it holds**

- Exact data already show it: K is off by 1.8 to 3.3% and the flow curve by at most 0.44%.
- A wrong n hides in the residual. With n held at 0.45 instead of 0.51 the uniform field leaves 4.1 N RMS and a flow curve within 1.9%. A load cell with an error of a few N cannot tell them apart.
- **More strain helps.** `full_data`, with a median plastic strain of 0.026 against 0.006 at the end, determines all three about four times better.
- The condition number alone does not rank the virtual fields: incremental ones have the best and not the smallest errors.
- The wrong law can be seen with exact data: linear hardening on these data leaves 28406 N², against 3.4 with Ludwik. With realistic images it is harder to notice, see the [demonstrator](../demonstrator.md#10-realistic-images).

**Limits**: the errors above are for noise on the force, to first order. Strain noise also biases the parameters, see [noise](noise-bias.md).

**Records**: [Ludwik hardening](../agents/records/ludwik-hardening.md)
