# Is the FE model of a specimen with tight notches fine enough?

> **UNFINISHED, paused on 2026-12-24.** The six planned variants are done, and the limit of 0.05 is missed. Four runs which say why are missing, so there is no conclusion yet. See [State](#state) at the end.

2026-12-24, issue 36. The same question was answered for the demonstrator specimen, whose notches are wide (radii of 8 to 9 mm at the root): mesh, integration and increments moved the fits by at most 0.01 points. Here it is `hole-notches`, the specimen of `fe_hole_notches`: a hole of radius 3 mm, notches of 2.5 and 1.5 mm.

## Protocol, written before the runs

**Standard model**: that of `data/fe_hole_notches`, 0.7 mm and 0.25 mm at the cuts, `CPS8R`, 4 increments per load step, 50 load steps, 0.4 mm at (step / 50)^1.5, linear hardening with E = 200500, nu = 0.3, Y0 = 210, H = 1600.

| Variant | Changed |
|---|---|
| Coarse | 1.0 and 0.35 mm, the mesh of `fe_ludwik` |
| Fine | 0.5 and 0.15 mm, as in [`calculix-second-specimen.md`](calculix-second-specimen.md) |
| Half | 0.35 and 0.125 mm, elements half the size: the reference for strain |
| Full integration | `CPS8` |
| 12 increments | per load step, instead of 4 |

**Limit: no variant moves the flow curve by more than 0.05 points of %**, neither with the uniform field nor with total sensitivity fields. The limit was proposed in the issue and **is not confirmed by the user**, who was away.

- Fits are from exact F, large deformation, with the defaults of the command line, on the points which lie in all meshes.
- "Moves" is the largest relative difference between the flow curve of the variant and that of the standard model, from a plastic strain of 0.001 to the one which 99% of the points stay below at the end (of the standard model). It is at least as large as the change of the flow curve error, so it is the stricter reading of the limit.
- The coarse mesh is judged too. If only it misses, the standard mesh is still fine enough: a coarser mesh which fails says where the limit is, finer ones say whether the standard is converged.
- Force (all load steps) and strain 22 (last load step, RMS and largest) are reported without a limit: over all points, inside, and within 1 mm of the outline.
- Strain is compared at the same material points, those of the grid of 0.162 mm. The difference to the finest mesh is divided in two. **Interpolation**: the strain of the coarser elements if their nodes had the displacements of the finest model, less the strain of the finest. **Nodes**: the rest, from displacements which differ.
- Structured rings of elements around the notches are considered only if the standard mesh misses the limit, and then only proposed.

Expected from the older record: a finer mesh moves H without smoothing by up to 4 MPa and 8 increments by 1 MPa, which is about 0.05% and 0.01% of the curve at a plastic strain of 0.04. So the mesh may come close to the limit.

```sh
export CCX=<path to ccx>
uv run --project scripts/fe scripts/fe/convergence.py run data/fe_convergence/hole_notches
cargo build --release
uv run --project scripts/fe scripts/fe/convergence.py compare data/fe_convergence/hole_notches
```

### Added after the first results, before the runs it describes

**gmsh does not make the same mesh twice**: three runs with the sizes of the standard model gave 3996, 4012 and 3988 elements. So the variants "full integration" and "12 increments" changed the mesh as well, and the first table cannot say which change moved the fit. Four more runs, on saved meshes: full integration and 12 increments on the mesh of the standard model, and the standard model on the two other meshes. The last two show how far a new mesh of the same sizes moves the fit. The limit and the way of judging stay the same.

```sh
uv run --project scripts/fe scripts/fe/convergence.py same-mesh data/fe_convergence/hole_notches
```

The runs with this command were started and stopped before any of them finished.

## Results of the first six runs

Ryzen 9 7950X shared with other work, so times are rough. 18544 points in all meshes, 2623 of them within 1 mm of the outline. Flow curves from p = 0.001 to 0.0645. "Error" is the largest error of the flow curve against the truth, "moved" the largest difference from the curve of the standard model, both in % and signed.

| Model | Elements | Time, s (threads) | Force, last / largest, % | Strain 22 to standard, RMS / max, 1e-6 | Uniform: Y0, H, error, moved | Total: Y0, H, error, moved | Limit |
|---|---|---|---|---|---|---|---|
| Standard, 4 increments | 3996 | 476 (1) | | | 210.072, 1604.02, +0.106 | 210.084, 1604.92, +0.128 | |
| Coarse | 2428 | 266 (1) | -0.0016 / 0.0063 | 167 / 4285 | 210.189, 1600.73, +0.090, +0.054 | 210.203, 1603.77, +0.142, +0.056 | **missed** |
| Fine | 7166 | 953 (1) | -0.0009 / 0.0033 | 109 / 4822 | 209.965, 1608.46, +0.163, +0.057 | 209.992, 1606.20, +0.125, -0.043 | **missed** |
| Half | 11760 | 1368 (2) | -0.0015 / 0.0034 | 109 / 4492 | 209.948, 1607.19, +0.131, -0.057 | 210.001, 1602.65, +0.055, -0.073 | **missed** |
| Full integration, another mesh | 3988 | 1209 (1) | +0.0039 / 0.0141 | 114 / 4809 | 209.928, 1606.48, +0.111, -0.067 | 209.997, 1600.74, +0.014, -0.114 | **missed** |
| 12 increments, another mesh | 4012 | 1209 (1) | -0.0007 / 0.0084 | 56 / 1701 | 210.055, 1606.11, +0.143, +0.038 | 210.102, 1603.94, +0.114, -0.014 | within |

Strain 22 at the last step against the finest mesh (half), RMS / largest in 1e-6:

| Model | Inside | of it interpolation | of it nodes | Within 1 mm | of it interpolation | of it nodes |
|---|---|---|---|---|---|---|
| Standard | 69 / 1031 | 55 / 1035 | 46 / 635 | 234 / 4492 | 156 / 2035 | 179 / 2774 |
| Coarse | 103 / 1009 | 78 / 984 | 69 / 850 | 345 / 3295 | 227 / 2093 | 288 / 3405 |
| Fine | 44 / 781 | 38 / 628 | 25 / 287 | 100 / 1213 | 79 / 852 | 66 / 706 |
| Full integration, another mesh | 85 / 836 | 52 / 635 | 68 / 646 | 230 / 1774 | 158 / 2035 | 168 / 1998 |
| 12 increments, another mesh | 68 / 790 | 54 / 1086 | 46 / 459 | 229 / 2791 | 157 / 2035 | 181 / 2057 |

- **The limit is missed**, also by the change of the error alone: with elements half the size it falls by 0.07 points for total fields, with full integration by 0.11.
- The curve does not settle steadily as the mesh gets finer, while strain does. Whether the moves are scatter from one mesh to the next is not known; the missing runs are there to show it.
- Force changes by at most 0.014% and shows none of this.
- Against the finest mesh, interpolation within elements and displacements of the nodes contribute about equally to the difference in strain.

## State

**Paused a second time on 2026-12-24, after 14:17.** The branch `worktree-agent-ac3db2bdd36c7d394` contains the earlier work merged with master. Two jobs were started there and left to finish by themselves; **nobody has looked at their results, nor checked that they finished**:

- The four runs on the same mesh, in `data/fe_convergence/hole_notches/work/{same_full,same_increments,remeshed_1,remeshed_2}`. A run is complete if its folder has a `specimen.log`, which is written last.
- The full demonstrator, in `data/fe_convergence/demonstrator_full`. It is complete if `stamps/` has `fe`, `images`, `dic` and `vfm` and `report/` has the document.

Both folders are in `data/` **of the worktree** `.claude/worktrees/agent-ac3db2bdd36c7d394`, on a copy of the first six runs. git ignores them, so copy them to `data/fe_convergence` of the main checkout before the worktree is removed. `convergence_first_six.json` there keeps the values of the first table, as `compare` overwrites `convergence.json`.

After the merge, `ruff check` and the Python tests of `test_convergence.py`, `test_specimen.py` and the demonstrator pass. `cargo test --release` was started, its result not read (`target/test.log`).

**Finished before**: the six runs above, in `data/fe_convergence/hole_notches`, with their fits and `convergence.json`; the small run of the demonstrator, in `data/fe_convergence/demonstrator_quick`. There strain 22 of the two meshes differs by 234e-6 RMS inside (500 allowed) and 459e-6 within 1 mm of the outline (1000 allowed).

**Missing**

- `compare` with the four runs on the same mesh, and its table here.
- Reading the full run of the demonstrator: whether its tolerances of 100e-6 and 200e-6 are met is not known.
- The conclusion here, the lesson in `docs/lessons/finite-elements.md`, and, if the limit stays missed, a proposal for structured rings around the notches.
- `docs/demonstrator.md` must be made again on the user's laptop, with `--repeat` and `--realistic` too: new tolerances change the settings, and recorded runs with other settings are not shown.

Next commands, from the root of the worktree. `compare` needs all four runs complete. `same-mesh` solves all four again, so use it only if one is missing; the demonstrator skips stages which are complete.

```sh
export CCX=<path to ccx>
cargo build --release
# only if a run is missing:
# uv run --project scripts/fe scripts/fe/convergence.py same-mesh data/fe_convergence/hole_notches
uv run --project scripts/fe scripts/fe/convergence.py compare data/fe_convergence/hole_notches
uv run --project scripts/demonstrator scripts/demonstrator/run.py --set run.threads=5 --output data/fe_convergence/demonstrator_full
```
