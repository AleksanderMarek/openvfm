# One uniform field does not determine Hill48; sensitivity-based fields do, if the model holds

**Lesson.** On synthetic data from one test at 45 degrees, the uniform field recovers the material from 5 of 30 starts, total fields from all 30. Three tests at 0, 45 and 90 degrees with the uniform field recover it from 24, and with total fields from 30. Neither removes the bias from strain noise: at 200 microstrain it is 8% at best.

**When it holds**

- Linear hardening, exact strain, and external work balanced for every field: a best case.
- **At 45 degrees the uniform field has a mirror solution**, with the yield stresses along and across exchanged. Its residual is 0.3 N RMS, invisible in a real test.
- The false minimum of three tests with the uniform field leaves 86 N RMS and is easy to reject.
- Force noise is cured by both ways: scatter falls from 8 to 17% to at most 1.4% with sensitivity-based fields, and to 0.5% with three tests.
- At 20 microstrain the bias is at most 1% with sensitivity-based fields.

**On one real test** (`data/dn45`), only total fields with Ludwik hardening were well posed: one result from all 16 starts, within 5.1% of the published fit, which used the same data. So this checks the method, not the material. Incremental fields ended on bounds, and the Swift fit had two optima. For other real tests see the study [`dc04`](../../studies/dc04/log.md).

**Records**: [Hill48](../agents/records/hill48.md)
