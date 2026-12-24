# Log: other specimens with a Yld2000-2D material

Issue #54: does one test of another shape determine the yield surface of a DC04-like Yld2000-2D material better than one deep-notched test, or as well as three? The issue is the specification, except where the user decided otherwise since, see below. Shapes: [specimen-shapes.md](specimen-shapes.md). Measures: "Hill48 fitted to a Yld2000-2D material" in [`../anisotropy_fe/log.md`](../anisotropy_fe/log.md).

## State, 2026-12-24: production

**Resume here.** Regions, fields of view, `compliant` and the changes below are approved. FE goes to `data/shapes/<shape>` of the main checkout, with `studies/specimens/run_fe.sh`, which skips what is finished.

| Step | State |
|---|---|
| Expectations | below, committed before the first fit; not to be changed |
| FE at 45 degrees, all shapes | done, all checks passed |
| FE at 30, 60, 0 and 90 | running, `run_a.out` and `run_b.out` in `data/shapes` |
| Hourglass with half the element sizes, 45 degrees | running, `data/shapes/hourglass_half` |
| `yld2000_fe`: removed rows, groups across folders, stress check | done, stored fits of `data/yld2000_dn` come back unchanged |
| Checks of the other angles, noise, fits | `checks.sh`, `fits.sh`, `tables.py` here, tried on `data/yld2000_dn`; not started |

### Decisions of the user, 2026-12-24

- Regions, fields of view and `compliant` approved; 9 pixels between points for all. Pull of the hourglass 1.75 mm, not 2.0.
- Stress check: 0.6 MPa RMS at **yielded integration points with less than 0.5 MPa through the thickness**. The value on the grid is reported only.
- Deep-notched with the tall region only. A noise seed for every pull.
- **No pass or fail limits on parameters from smoothed or noisy data.** Rules 1 to 6 of the issue are not verdicts. Errors and their scatter over seeds stand beside those of deep-notched, and the answer is in words, "these data cannot tell" included.

### Expectations, written before the first fit

Known when this was written: the sizing runs, the fits of `data/yld2000_dn` in the log of `anisotropy_fe` (low region, 1.5 mm of pull), and the failed trial with one seed on a von Mises hourglass. No fit of any of the present data.

Measures: largest error of the stress in tension over all angles, 0.002 to 0.1 (%); largest error of r; error of the equibiaxial stress (%).

| Checks on FE | Expected | Limit |
|---|---|---|
| Force through five sections against the reaction, all steps | 0.05 to 0.25% | 0.5% |
| Uniform field at the truth, RMS residual over the largest force | 0.02 to 0.1% | 0.2% |
| Stress at yielded integration points with less than 0.5 MPa through the thickness, RMS | 0.35 MPa | 0.6 MPa |
| Stress on the grid, RMS | 0.5 MPa deep-notched, 2 to 5 MPa the others | none |
| Force in the last step (3.1% more pull) | rises by 0.3 to 0.7% | rises |
| Largest strain | 22 to 28% | 35% |
| Half the element sizes: force; stress of the exact fit | 0.1%; changes by less than 0.1% | 0.3%; none |

| Fits, expected sizes | Deep-notched | The others |
|---|---|---|
| Exact F, 45 alone | 0.5 to 1%; 0.03; 0.3% | all below 2% and 0.15; hourglass and perforated cross best in equibiaxial stress, below 0.2% |
| Exact F, 30+45+60 | 0.2%; 0.02; 0.1% | the same within 0.2% |
| Exact displacements, 45 alone | 1 to 3%; 0.1; 1% | 2 to 5%, as more of their points lie near edges with small radii; D the least |
| Exact displacements, 30+45+60 | 0.3 to 0.5%; 0.05 to 0.1; 0.2% | 1 to 3%; 0.1 to 0.3; 1% |
| Noisy, 45 alone | few or no starts converge, stress off by more than 5% | the same for at least four of the five |
| Noisy, 30+45+60 | as exact displacements, scatter over seeds 0.1% and 0.02 | as exact displacements; bias larger than scatter |
| Pairs at 45 with deep-notched, noisy, against deep-notched 45+90 | 45+90: 1%; 0.1; 0.5% | the hourglass gives a smaller equibiaxial error, no other shape clearly; stress and r no better than 45+90, which sees another angle |

- **By shape.** Spline notch and D add mostly shear and tension, gain little, and lose at edges (spline notch) or by a pitch of 0.41 mm (D). The hourglass is the likeliest gain, in equibiaxial stress. The perforated cross has the largest biaxial area, but at 1% strain and with a third of its points at edges. `compliant` has many states from tension to shear and no biaxial tension; half of its points stay nearly elastic, so its one test may see many angles but with little signal.
- **Removed rows** change deep-notched little (0.1% in stress); most the D, whose peak of strain is near the ends of the region.
- **The answer we expect**: no single test of any shape replaces three deep-notched ones once there is noise, because one angle of pull leaves the other directions to the model. With exact F all shapes do it, so exact F does not tell them apart.

### How to run

```sh
export CCX=$HOME/.local/share/vfm-fe/umat_yld2000/ccx
JOBS=6 THREADS=2 studies/specimens/run_fe.sh data/shapes 45
JOBS=14 THREADS=1 studies/specimens/run_fe.sh data/shapes 30 60 0 90
```

## Before the production runs, 2026-12-24: regions and drawings

No production run and no fit was made then. What this section says replaces the regions, seeds, baselines and limits of the issue and of the older section below.

### Decisions of the user

- Taller regions, less zoom, and a picture which holds the region at the last load step.
- Deep-notched with the tall region only, `deep-notched-tall`, as in the user's papers. No second baseline with the low region; `data/yld2000_dn` and its command stay as they are, for #44.
- A noise seed of its own for every pull.
- **No pass or fail limits on parameters from smoothed or noisy data.** Rules 1 to 6 of the issue are not applied as limits: fits from displacements and with noise are reported as sizes of error and scatter over seeds, next to those of deep-notched. Limits stay where FE is used directly: force through sections, uniform field at the truth, stress from exact F.

### Rule for the regions

- **Height**: 16 rows beyond the outermost edge of interest (end of a notch, hole or slot) at each loaded end. Eight are removed after the fit (`--ends 8`), eight stay. Eight rows are half the window of the local fit, so the points at that edge keep a whole window.
- **Pitch**: 9 pixels of 2448 x 2048, subset 21, with the region, stretched by the movement of its upper end, filling 90% of the picture. The camera does not move, and looks at the middle of what the region covers during the test. Height and pitch are solved together (`region_for`, `picture` in `scripts/fe/shapes.py`).
- The table of old and new regions is in [specimen-shapes.md](specimen-shapes.md).

### FE runs for the sizes

Yld2000-2D, 45 degrees, 25 load steps, ramp 1.5, clamped, 2 threads each, six at once beside other work. In `data/shapes/sizing` of the main checkout, 1.8 GB. `scripts/fe/regions.py` reads them.

| | Spline notch | D | Hourglass | Perforated cross | Compliant | Deep-notched |
|---|---|---|---|---|---|---|
| Elements | 7044 | 3598 | 9452 (as for production) | 9268 | 9870 | 5918 (as for production) |
| Pull, mm | 1.1 | 5.0 | 2.0 | 1.6 | 3.6 | 2.7 |
| Movement of the lower and upper end of the region, mm | 0.03, 1.07 | 0.00, 5.00 | 0.00, 2.00 | 0.14, 1.46 | 0.34, 3.26 | 0.11, 2.59 |
| Largest major strain | 26.8% | 25.5% | **29.6%** | 27.2% | 22.1% | 21.6% |
| Force in the last step, for 6.3% more pull | +0.85% | +1.10% | +0.93% | +1.04% | +1.48% | +0.67% |
| Plastic work inside the region; after 8 rows are removed | 99%; 99% | 98%; 95% | 99%; 99% | 78%; 73% | 73%; 68% | 82%; 79% |
| Force through five sections, largest error of all steps | 0.06% | 0.10% | 0.23% | 0.22% | 0.10% | 0.04% |
| Uniform field at the truth, RMS residual over the largest force | 0.012% | 0.026% | 0.072% | 0.052% | 0.081% | 0.036% |
| CalculiX, s | 674 | 610 | 1287 | 1078 | 975 | 814 |

- **The grips of `compliant` yield**: from a pull of about 1.1 mm. At 3.6 mm the straight part (22.5 mm wide, 251 MPa over its section) has 1.7% strain, and 20% of all plastic work is done beyond 48 mm from the middle. Another 10% strain sits at the R6.75 between grip and lobe, beyond the region. With 3.0 mm the largest strain is 19%.
- The hourglass has 26% at 1.76 mm.

### Stress from exact F against FE: why the smoke test missed 0.6 MPa

Not the coarse mesh: with the production mesh of the hourglass the error is 2.5 MPa RMS, larger than the 1.93 of the smoke test. **Two properties of the FE stress explain it, not the stress update.**

| RMS, MPa | Spline notch | D | Hourglass | Perforated cross | Compliant | Deep-notched |
|---|---|---|---|---|---|---|
| On the grid, as `check` does | 1.82 | 2.37 | 2.52 | 4.82 | 2.71 | 0.45 |
| At the integration points | 0.67 | 1.00 | 0.73 | 2.08 | 1.40 | 0.30 |
| Stress through the thickness there | 0.85 | 1.39 | 0.82 | 2.79 | 1.86 | 0.15 |
| Yielded integration points where that stays below 0.5 MPa | | | 0.35 | 0.32 | 0.33 | |

Rows 2 and 3 are over the old regions of the cross and the deep-notched specimen.

1. Between integration points `specimen.py` interpolates stress linearly. Where bending makes the stress change sign within one element, the true stress jumps from yield to yield and the line between does not. In the hourglass, 50 of the 4175 points which look elastic hold 98% of their squared error, all of them in such elements; the median is 0.17 MPa.
2. CPS8R holds plane stress on average only (`scripts/fe/README.md`). Where the stress through the thickness is small, the update agrees within 0.35 MPa RMS.

With every second load step the error at the integration points of the hourglass grows from 0.73 to 0.93 MPa only, so 50 steps will not cure it. **So the limit of 0.6 MPa on the grid will be missed in production by all shapes except the deep-notched one.** It is not changed here; proposal for the user: apply it at yielded integration points with less than 0.5 MPa through the thickness, and report the grid value.

### Next, after the user's approval

1. Expectations into this file, committed before the first fit.
2. The runs, five angles each, then the checks on FE:

```sh
export CCX=$HOME/.local/share/vfm-fe/umat_yld2000/ccx MATERIAL=yld2000
for shape in deep-notched-tall hourglass spline-notch d-specimen perforated-cross compliant; do
    SHAPE=$shape scripts/fe/hill_dn.sh data/shapes/$shape data/shapes/$shape/work 3
done
for shape in deep-notched-tall:"-12.5 -5 0 5 12.5" hourglass:"-14 -6 4 9 14" spline-notch:"-12 -4 0 4 12" \
        d-specimen:"-45 -20 0 20 45" perforated-cross:"-13 -9 -3 5 12" compliant:"-40 -20 0 20 40"; do
    uv run --project scripts/fe scripts/fe/section_force.py data/shapes/${shape%%:*}/work/45 $(echo ${shape#*:})
    YLD2000_DN=data/shapes/${shape%%:*} cargo run --release --example yld2000_fe -- check
done
```

These are for `sh` or `bash`. The time is not measured: the six runs above took 10 to 21 minutes each at one angle, half the load steps, 2 threads and mostly coarser meshes, so expect clearly more than the 1.5 to 2.5 hours of the issue.

3. Noise. The seed is 100 x repeat + pull, so 130, 145, 160, 230, ..., 360: no two pulls of a shape share one. `grid` takes the pixel size from the pitch of the data.

```sh
for shape in deep-notched-tall hourglass spline-notch d-specimen perforated-cross compliant; do
    for repeat in 1 2 3; do for pull in 30 45 60; do
        uv run --project scripts/fe scripts/fe/noise.py --input data/shapes/$shape/$pull \
            --output data/shapes/${shape}_noise$repeat/$pull --step 9 --mm-per-pixel grid \
            --seed $((100 * repeat + pull))
    done; done
done
```

Deep-notched at 90 degrees, for the pairs, gets seeds 190, 290 and 390 in the same way.

4. `studies/anisotropy_fe/yld2000_fe.rs` before the fits: a member of a group names its folder, and **the route `linear` cannot remove rows yet**, for which the regions were made taller (`without_ends` in `src/displacement.rs` does it for the command line).
5. Fits, sizes of error and scatter; then half the element sizes for one shape. The gallery is later.

### Commands of this section

```sh
export CCX=$HOME/.local/share/vfm-fe/umat_yld2000/ccx MATERIAL=yld2000 PULLS=45 STEPS=25
O=data/shapes/sizing
SHAPE=hourglass PULL=2.0 SIZES="0.6 0.125" scripts/fe/hill_dn.sh $O/hourglass $O/hourglass/work 2
# likewise spline-notch 1.1 "0.9 0.225", d-specimen 5.0 "1.5 0.45", perforated-cross 1.6 "0.75 0.15",
# compliant 3.6 "1.0 0.2", deep-notched-tall 2.7 "1.0 0.3"
uv run --project scripts/fe --with matplotlib scripts/fe/regions.py $O [--draw studies/specimens/figures]
uv run --project scripts/fe --with matplotlib scripts/fe/draw_shapes.py studies/specimens/figures
```

## Before that, 2026-12-24: shapes and smoke test

### Done

- `perforated_cross()` with the CAD values; `compliant()` with drawing, region, pitch and mesh.
- `mesh.py`: `Mesh.RecombineMinimumQuality` = 0.2 of gmsh, for outlines only. Without it `compliant` has almost flat elements (scaled Jacobian 0.04, now 0.37; none in seven sizes tried). The meshes of the other shapes do not change (D 6862 elements), nor do those of sheets.
- Smoke test, hourglass at 45 degrees, 0.5 mm in 10 steps, 2308 elements: passed, 63 s in all with 4 threads on a shared machine.

| Smoke test, coarse, so no limit applies | |
|---|---|
| Force through sections at -14, -6, 2.5, 9 mm against the reaction, largest of all steps | 0.14% |
| the same at 12 mm, the horizontal edge of a hole, to be avoided | 0.68% |
| Uniform field at the truth, RMS residual over the largest force | 0.13% |
| Kernel stress from F against FE, RMS; 99% below | 1.93 MPa; 6.3 MPa |

The stress error is above the limit of 0.6 MPa for the real runs. It is explained above.

- A smoke run of `compliant` (1.0 mm in 10 steps) was stopped unfinished by the pause; nothing is known from it.

### Noticed in the commands of the issue

- `regions yld2000 exact` needs stored fits of all five angles and of 30+45+60, so run `control exact` without groups first.
- `noise.py` with one `--seed` gives the pulls of one shape the same noise, as their grids are equal. In 30+45+60 it then does not average out, and deep-notched 45+90 has equal noise in both tests where 45 + another shape has not, which favours the other shape in rule 4. So every pull gets its own seed.
- Heights for `section_force.py` on the hourglass: avoid 2.5 and 12 mm.

### Commands of what is done

```sh
SHAPE=hourglass PULLS=45 STEPS=10 PULL=0.5 SIZES="1.6 0.5" scripts/fe/hill_dn.sh data/shapes/smoke data/shapes/smoke/work 4
uv run --project scripts/fe scripts/fe/section_force.py data/shapes/smoke/work/45 -14 -6 2.5 9 12
YLD2000_DN=data/shapes/smoke cargo run --release --example yld2000_fe -- check
uv run --project scripts/fe --with matplotlib scripts/fe/draw_shapes.py studies/specimens/figures
uv run --project scripts/fe --with pytest pytest scripts/fe
```
