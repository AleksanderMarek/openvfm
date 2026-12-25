# Studies

Questions about one material, specimen or paper, answered with the solver. They test the solver on hard cases and teach how to prepare data; the solver does not depend on them. The commands need local data, see [`AGENTS.md`](AGENTS.md).

| Study | Question | Answer so far | Command |
|---|---|---|---|
| [`dc04`](dc04/log.md) | Does Hill48 describe ten measured notched tests of DC04 steel, and predict tests it has not seen? | Notched tests predict each other within 2 to 5%, but no set matches the r-values and the bulge test. Rules: [`protocol.md`](dc04/protocol.md), [`fixed-fields.md`](dc04/fixed-fields.md). With bending removed, DN-60 alone finds a reasonable minimum, firmly for DN-60-1 only, and 45+60 is not rescued: [`bending.md`](../docs/agents/records/bending.md). Rows removed at the ends do not help, bending of order 2 and 3 is the same, and it is not shown that the load steps are enough | `--example dc04` |
| [`anisotropy_fe`](anisotropy_fe/log.md) | Does the method recover Hill48 from tests at any angle? Can a wrong yield criterion explain why the real angles disagree? | Yes. Partly: right direction, but by the rule set beforehand the answer is mixed | `--example hill_fe`, `--example yld2000_fe` |
| [`paper_2017`](paper_2017/log.md) | Why do Tables 2 and 3 of the 2017 paper rank the virtual fields differently? | Scale of the residuals, and a likely fault of the 2017 code at high noise | `--example paper_2017` |
| [`specimens`](specimens) | Which [uniaxial](specimens/specimen-geometries.md) and [biaxial](specimens/biaxial-tests.md) tests say most about anisotropy? | On virtual tests of [six shapes](specimens/specimen-shapes.md), no single test replaces three deep-notched ones once strain comes from displacements: the local fit biases strain at tight radii. Whether another shape beats one deep-notched test is open. Pictures: [gallery](specimens/gallery.md). See its [log](specimens/log.md) | `run_fe.sh`, `checks.sh`, `fits.sh`, `tables.py`, `gallery.py` in `studies/specimens` |

The studies of methods in `examples/` (noise, smoothing, edges, perturbation) belong to the core: they decide its defaults.
