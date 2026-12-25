# Quadratics near edges remove much of the bias, but do not win with strong noise at tight notches

**Lesson.** `--method quadratic` fits quadratics of width 2.65, 1.5 times wider at the outermost points. On exact displacements the largest error of the flow curve falls from 1.62 / 0.74 to 0.20 / 0.22% on the demonstrator and from 2.98 / 2.84 to 1.82 / 1.80% at tight notches (uniform / total). **It failed the rule set beforehand**, never worse than the default with noise: 1.81 against 1.78% for total fields at tight notches, and 1.88 against 1.71% with raised edge noise. So the plane remains the default.

**When it holds**

- For the uniform field the worst seed was better in every comparison (1.86 against 2.50% at tight notches).
- The deciding differences, 0.03 and 0.17%, are smaller than the spread of the seeds. For total fields with strong noise the two fits are equal and not ranked.
- **Why total fields do not gain there**: noise moves the default from -2.7 to about -1.7%, so two errors cancel. The quadratic starts at -1.6% and stays.
- Incremental fields get worse with noise at tight notches: worst seed 3.87 against 3.49%.
- With weaker noise, or with unloaded images subtracted, uniform and total fields were better with the quadratic in all ten sets. These were looked at after the test. That unloaded images would also turn the result which failed is likely, but was not run.
- At the outermost points of tight notches the strain is no better than with planes. The gain comes from the next rows.

- **Remove rows at the loaded ends with it** (`--ends 8`). Where a notch meets a loaded end the window is cut on two sides and the quadratic extrapolates in both directions. These corners, 2% of the points, moved the stress of an anisotropic material by 3 to 4% on exact displacements, and 0.2% are left without them. See [kinds of edges](edges-by-kind.md).

**Limits**: one specimen for development and one for the test, three seeds, one speckle pattern. A third, with a tighter notch, is in the lesson on kinds of edges.

**Not tried**: the full condition of a free surface, equilibrium as regularisation, a correction of DIC at cut subsets, virtual fields which weight edges less.

**Records**: [free edges](../agents/records/free-edges.md), [linear or quadratic](../agents/records/linear-or-quadratic.md): 28 sets compared, where the first specimen loses with noise
