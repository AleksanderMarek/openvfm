# The corners where a notch meets a loaded end do the harm; remove rows there, with quadratics at all edges

**Lesson.** The measured region ends at two cuts through the material and at the free edges. Removing 8 rows at each cut after the fit (`--ends 8`, the half width of the window at the default sigma) loses no internal work and takes away the corners, where the quadratic of `--method quadratic` is worst. No method was better than the default everywhere, so **the default stays**: planes, all rows.

**With total fields, `--method quadratic --ends 8` was no worse than the default in every judged case of four specimens**, for example 2.05 against 2.48% in the flow curve for the worst seed at a very tight notch. This was seen after the decision, and **measured tests do not support it**: with noise it is worse than the default on one of three image sets (0.61 against 0.55%), and on the real DC04 tests removed rows turned good fits of total fields into false minima ([log](../../studies/dc04/log.md#edges-on-the-real-tests)). Without removed rows `quadratic` was the best on all three image sets.

**When it holds**

- **Not for the uniform field with noise.** On the specimen with a hole and two notches removed rows raised its worst error from 2.0 to 4.5%. On exact displacements they change next to nothing.
- **Planes at straight sides** (`--method by-edge`) are no gain. In narrow specimens strain changes there too: 0.4 points more error for the uniform field on exact displacements.
- **A small residual did not show the error of the corners.** Their strain is near yield, so an error of 3e-4 becomes 20 MPa, but it cancels in the sum across the sheet.
- **One pull along an axis of an anisotropic material is not enough with noise**, whatever the fit: 5 to 25% in stress, all seeds to the same side. Together, the pulls at 0 and 90 degrees give below 0.8%.
- **True areas of the cells cut by the outline** remove most of the error left with exact F (0.3 to 0.1%), and none with fitted F.

**Limits**: apart from the DC04 tests, synthetic data, three seeds, one speckle pattern, clean outlines. The kinds are told apart from the pattern of points, and a ragged side counts as a notch.

**Records**: [kinds of edges](../agents/records/edges-by-kind.md), [free edges](../agents/records/free-edges.md)
