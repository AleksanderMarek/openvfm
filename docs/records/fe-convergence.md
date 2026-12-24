# Is the FE model of a specimen with tight notches fine enough?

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
