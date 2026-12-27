# Studies

A study answers a question about one material, one specimen or one paper. The solver is a general tool and does not depend on the studies. They test it on difficult cases and teach us how to prepare data.

Each study has a page for people and a log for agents. The log contains the measurements, with commands and dates.

| Study | Question | Answer so far |
|---|---|---|
| [Real tests of DC04 steel](dc04/README.md) ([log](dc04/log.md)) | Can tests on notched specimens find the real anisotropy of this steel, and can they show that a model is not good enough? | In part, and yes. Yld2000-2D is better than Hill48, but needs a bulge test and a tensile test beside the notched ones, and its r-value at 45 degrees stays too high. The force does not show a wrong model, but other checks do. The probable main reason is that the yield surface of the steel changes its shape. |
| [Simulated tests with a known material](anisotropy_fe/README.md) ([log](anisotropy_fe/log.md)) | Does the method work at every angle? Can a wrong material model explain why the real tests disagree? | The method works. A wrong model causes the same pattern of differences and about 40 to 80% of their size. |
| [Other specimen shapes](specimens/README.md) ([log](specimens/log.md)) | Can one specimen of a more complex shape replace three notched ones? | No, if the strain comes from measured displacements. The strain calculation is inaccurate near small radii. |
| [The 2017 paper](paper_2017/README.md) ([log](paper_2017/log.md)) | Why does the paper rank the virtual fields differently than our solver? | The two used a different scale in the cost function. The program of 2017 probably also had a fault at high noise. |

The pictures of all specimen shapes are in the [gallery](specimens/gallery.md).

## For agents

- Read [`AGENTS.md`](AGENTS.md) before you work on a study. The commands need local data, which it describes.
- Programs: `cargo run --release --example` with `dc04`, `dc04_yld2000`, `hill_fe`, `yld2000_fe` or `paper_2017`; scripts in [`specimens`](specimens).
- Rules which were set before the DC04 fits: [`protocol.md`](dc04/protocol.md) and [`fixed-fields.md`](dc04/fixed-fields.md).
- Studies of methods in `examples/` (noise, smoothing, edges, perturbation) belong to the core, because they decide its defaults.
