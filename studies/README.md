# Studies

A study answers a question about one material, one specimen or one paper. The solver is a general tool and does not depend on the studies. They test it on difficult cases and teach us how to prepare data.

Each study has a page for people and a log for agents. The log contains the measurements, with commands and dates.

| Study | Question | Answer so far |
|---|---|---|
| [Real tests of DC04 steel](dc04/README.md) ([log](dc04/log.md)) | Does the Hill48 model describe ten real tests, and does it predict tests which it has not seen? | It predicts the forces, but not all measured properties at the same time. Tests at different angles give different parameters. |
| [Simulated tests with a known material](anisotropy_fe/README.md) ([log](anisotropy_fe/log.md)) | Does the method work at every angle? Can a wrong material model explain why the real tests disagree? | The method works. A wrong model causes such differences, but it is not proven that it explains them completely. |
| [Other specimen shapes](specimens/README.md) ([log](specimens/log.md)) | Can one specimen of a more complex shape replace three notched ones? | No, if the strain comes from measured displacements. The strain calculation is inaccurate near small radii. |
| [The 2017 paper](paper_2017/README.md) ([log](paper_2017/log.md)) | Why does the paper rank the virtual fields differently than our solver? | The two used a different scale in the cost function. The program of 2017 probably also had a fault at high noise. |

The pictures of all specimen shapes are in the [gallery](specimens/gallery.md).

## For agents

- Read [`AGENTS.md`](AGENTS.md) before you work on a study. The commands need local data, which it describes.
- Programs: `cargo run --release --example` with `dc04`, `hill_fe`, `yld2000_fe` or `paper_2017`; scripts in [`specimens`](specimens).
- Rules which were set before the DC04 fits: [`protocol.md`](dc04/protocol.md) and [`fixed-fields.md`](dc04/fixed-fields.md).
- Studies of methods in `examples/` (noise, smoothing, edges, perturbation) belong to the core, because they decide its defaults.
