# One test determines the flow curve, but not each of its parameters

**In short.** The Ludwik hardening law has three parameters, and different combinations of them give almost the same flow curve. Compare flow curves over the strain which was reached in the test. Do not compare single parameters.

## The question

The Ludwik law describes the yield stress as Y0 + K p^n, where p is the plastic strain. We asked how well one notched test determines Y0, K and n.

## What we did

We used an exact simulated test, where strain and force have no noise. We calculated how much each parameter would change if every measured force had a random error of 10 N, which is 0.16% of the largest force. We also held n at a wrong value and fitted the other two parameters.

## What we found

- **K is uncertain, but the flow curve is not.** With the uniform virtual field, the error of the force scatters K by 7%. The flow curve changes by only 0.2% at a plastic strain of 0.01. The reason is that K and n change together: a higher K with a higher n gives nearly the same curve.
- **Exact data show the same.** Small errors of the FE data move K by 2 to 3%, while the flow curve is wrong by at most 0.44%.
- **The residual does not reveal a wrong n.** We set n to 0.45 instead of 0.51. The flow curve changed by at most 1.9%, and the residual was about 4 N. A real load cell often has a larger error.
- **Larger strain helps.** On another specimen half of the points reached a plastic strain of 0.026, instead of 0.006. All three parameters were then about four times more certain.

**A wrong hardening law can be seen, if the data are good.** Our data were made with Ludwik hardening. With linear hardening, the sum of squared residuals was 28406 N², against 3.4 N² with the Ludwik law. With noisy images the difference is smaller but still clear: in [one test through the whole chain](../demonstrator.md#9-wrong-inputs), the residual with linear hardening is about five times as large.

## What follows

- Compare two results by their flow curves, over the strain which the test reached.
- Do not quote K or n alone, and do not extend the flow curve far beyond the measured strain. The curves separate there.
- To determine the parameters better, reach larger strain in the test.

## Limits

These numbers describe small random errors of the force. Noise in the strain also [shifts the parameters](noise-bias.md), and this is a different effect.

The common measure for such problems, the condition number of the least squares problem, did not predict which virtual fields give the smallest error.

**Records**: [Ludwik hardening](../agents/records/ludwik-hardening.md)
