# Log: other specimens with a Yld2000-2D material

Issue #54: does one test of another shape determine the yield surface of a DC04-like Yld2000-2D material better than one deep-notched test, or as well as three? **The issue is the specification**: commands, checks with limits, and six rules fixed before the run. Shapes: [specimen-shapes.md](specimen-shapes.md). Measures: "Hill48 fitted to a Yld2000-2D material" in [`../anisotropy_fe/log.md`](../anisotropy_fe/log.md).

## State, 2026-12-24: paused, no answer yet

**No long run and no fit was made, and no expectations are written here yet.** They must be committed in this file before the first fit.

### Done

- `perforated_cross()` with the CAD values; `compliant()` with drawing, region, pitch and mesh. **The user must approve [the drawing of `compliant`](figures/compliant.png)** before its long runs.
- `mesh.py`: elements are at most a quarter of the length of a part of an outline. Without that `compliant` had almost flat elements (scaled Jacobian 0.04, now 0.58). The mesh of the D changes from 6862 to 6904 elements, those of the spline notch and the hourglass do not change.
- Smoke test, hourglass at 45 degrees, 0.5 mm in 10 steps, 2308 elements: passed, 63 s in all with 4 threads on a shared machine.

| Smoke test, coarse, so no limit applies | |
|---|---|
| Force through sections at -14, -6, 2.5, 9 mm against the reaction, largest of all steps | 0.14% |
| the same at 12 mm, the horizontal edge of a hole, to be avoided | 0.68% |
| Uniform field at the truth, RMS residual over the largest force | 0.13% |
| Kernel stress from F against FE, RMS; 99% below | 1.93 MPa; 6.3 MPa |

The stress error is above the limit of 0.6 MPa for the real runs. The coarse mesh may be the cause; that is not shown. Look at it first on the fine mesh.

- A smoke run of `compliant` (1.0 mm in 10 steps) was stopped unfinished by the pause; nothing is known from it.

### Noticed in the commands of the issue

- `regions yld2000 exact` needs stored fits of all five angles and of 30+45+60, so run `control exact` without groups first.
- `noise.py` with one `--seed` gives the pulls of one shape the same noise, as their grids are equal. In 30+45+60 it then does not average out, and deep-notched 45+90 has equal noise in both tests where 45 + another shape has not, which favours the other shape in rule 4. To decide before the noisy fits: another seed for each pull, or the seeds of the issue with this as a stated limit.
- Heights for `section_force.py` on the hourglass: avoid 2.5 and 12 mm.

### Next

1. Approval of the drawing of `compliant`.
2. Expectations into this file, committed.
3. The runs, about 1.5 to 2.5 hours by the estimate of the issue, and the table of checks:

```sh
export CCX=$HOME/.local/share/vfm-fe/umat_yld2000/ccx MATERIAL=yld2000
for shape in hourglass spline-notch d-specimen perforated-cross; do
    SHAPE=$shape scripts/fe/hill_dn.sh data/shapes/$shape data/shapes/$shape/work 3
done
PULL=2.7 scripts/fe/hill_dn.sh data/shapes/deep-notched data/shapes/deep-notched/work 3
uv run --project scripts/fe scripts/fe/section_force.py data/shapes/hourglass/work/45 -14 -6 4 9 14
YLD2000_DN=data/shapes/hourglass cargo run --release --example yld2000_fe -- check
```

4. `studies/anisotropy_fe/yld2000_fe.rs`: a member of a group names its folder, with a test. Not begun.
5. Exact fits, regions, noise with seeds 1 to 3 for every shape and both baselines (`data/yld2000_dn` and the one pulled 2.7 mm), answers to the rules. Then half the element sizes for the best shape.
6. Smoke run of `compliant`:

```sh
SHAPE=compliant PULLS=45 STEPS=10 PULL=1.0 scripts/fe/hill_dn.sh data/shapes/smoke-compliant data/shapes/smoke-compliant/work 5
```

The gallery is a later part. It needs `<shape>/45`, `<shape>/45_exact` and `<shape>/work/45` of every shape.

### Commands of what is done

```sh
SHAPE=hourglass PULLS=45 STEPS=10 PULL=0.5 SIZES="1.6 0.5" scripts/fe/hill_dn.sh data/shapes/smoke data/shapes/smoke/work 4
uv run --project scripts/fe scripts/fe/section_force.py data/shapes/smoke/work/45 -14 -6 2.5 9 12
YLD2000_DN=data/shapes/smoke cargo run --release --example yld2000_fe -- check
uv run --project scripts/fe --with matplotlib scripts/fe/draw_shapes.py studies/specimens/figures
uv run --project scripts/fe --with pytest pytest scripts/fe
```
