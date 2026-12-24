# Log: other specimens with a Yld2000-2D material

Issue #54: does one test of another shape determine the yield surface of a DC04-like Yld2000-2D material better than one deep-notched test, or as well as three? **The issue is the specification**: commands, checks with limits, and six rules fixed before the run. Shapes: [specimen-shapes.md](specimen-shapes.md). Measures: "Hill48 fitted to a Yld2000-2D material" in [`../anisotropy_fe/log.md`](../anisotropy_fe/log.md).

## Regions and fields of view, 2026-12-24: paused, work in progress

Only regions, fields of view and drawings; production runs, fits and the gallery wait for the user's approval. **`shapes.py`, `hill_dn.sh`, `noise.py`, `specimen-shapes.md` and all drawings still have the old regions.** Where the section below disagrees with this one, this one holds.

### Done

- `mesh.py`: `Mesh.RecombineMinimumQuality` = 0.2, outlines only, in place of the limit on elements per part. Elements: spline notch 13016, D 6862 (as approved), hourglass 9452, perforated cross 13376, `compliant` 13128 (scaled Jacobian at least 0.37). `compliant` had no flat element at any of seven sizes tried.
- `test_outline.py`: joints and radii pinned to the CAD.
- `scripts/fe/regions.py`: strain, force, plastic work by height and displacement of the ends of a region, from finished runs. **Written, never run.**

### FE runs, started and not checked

Yld2000-2D, 45 degrees, 25 steps, 2 threads each, in `data/shapes/sizing/<shape>` of the worktree `agent-a6d980e83c7c41048`, log beside it in `<shape>.out`. They were left to finish by themselves. A run is complete if `work/45/ccx.log` ends with "Job finished" and `45_exact` exists. **Copy them to `data/shapes/sizing` of the main checkout before the worktree is removed.**

| Shape | Pull, mm | Elements far from and at the radii, mm |
|---|---|---|
| spline-notch | 1.1 | 0.9, 0.225 |
| d-specimen | 5.0 | 1.5, 0.45 |
| hourglass | 2.0 | 0.6, 0.125 (as for production, so use it for the kernel stress against FE) |
| perforated-cross | 1.6 | 0.75, 0.15 |
| compliant | 3.6 | 1.0, 0.2 |
| deep-notched | 2.7 | 1.0, 0.3 |

### Rule proposed for the height, not in the code

The region reaches 16 rows beyond the outermost edge of interest: 8 to be removed, and 8 which stay, half a window of the local fit. Pitch: 9 pixels of 2448 x 2048, with the region filling 90% of the picture at every load step. Both are solved together. **The numbers below use guessed displacements of the ends**, to be replaced by those from FE.

| Shape | Edge of interest, mm from the middle | Guessed stretch, mm | Height, mm | Pitch, mm | Now |
|---|---|---|---|---|---|
| deep-notched | 11 (notch) | 2.6 | 27.9 | 0.184 | 17.6; 0.14 |
| hourglass | 12 (holes) | 1.9 | 29.2 | 0.163 | 30; 0.16 |
| perforated-cross | 12.03 (outer notch) | 1.5 | 28.7 | 0.146 | 26; 0.13 |
| compliant | 36.3 (slots) | 3.3 | 84.0 | 0.357 | 76; 0.32 |

- By this rule the hourglass has enough height already.
- The taller cross ends inside the lower edge of the large holes (from 13.73 mm); the 8 removed rows contain that part. With 8 rows in place of 16 it is 26.2 mm.
- Deep-notched gets wider too: the full 45 mm, not 31.8.

### Next

1. When the runs are complete:

```sh
uv run --project scripts/fe scripts/fe/regions.py data/shapes/sizing deep-notched=11 hourglass=12 perforated-cross=12.03 compliant=36.3 spline-notch d-specimen
YLD2000_DN=data/shapes/sizing/hourglass cargo run --release --example yld2000_fe -- check
```

2. Check with them: the rule against the plastic work by height, largest strain 20 to 26%, whether the force still rises, whether the grips of `compliant` yield, and whether the pictures of the spline notch and the D hold their regions at the last step.
3. Rule and displacements into `shapes.py`. A second shape `deep-notched-tall` beside `deep-notched`, as a `Sheet` with elements of 1.0 and 0.3 mm so that the mesh stays the same, with exact areas. `data/yld2000_dn` stays reproducible; at a pull of 1.5 mm its `work` can be exported on the taller grid with `specimen.py --reuse`.
4. `noise.py`: mm per pixel from the pitch in `model.json`. A seed for each pull, for example `--seed $((100 * seed + pull))`, so that no two pulls of a shape share one.
5. Drawings with region and field of view, at the start and at the last step, for the user to approve; then the table in `specimen-shapes.md`, `scripts/fe/README.md` (it still describes the limit on elements per part) and tests.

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
