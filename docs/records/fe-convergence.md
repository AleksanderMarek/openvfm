# Is the FE model of a specimen with tight notches fine enough?

> **Yes, for identification.** Another mesh size, element or number of increments moves the flow curve by at most 0.09% (0.11% together with a new mesh), while the default fit from exact displacements to strain is wrong by 2.98 / 2.84% (uniform / total) on this specimen. See [Conclusion](#conclusion).
>
> **The limit of 0.05 below no longer applies.** An agent proposed it; the user dropped it on 2026-12-24, after the first six runs had missed it: limits on recovered parameters make sense only in smoke tests with F directly from FE. The protocol and the verdicts of the first table are kept as history.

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

## Results of the four runs on the same meshes

2026-12-24, same machine and points. `compare` returned the first six fits unchanged to the last digit. "Error" and "moved" as in the first table.

| Model | Elements | Time, s, 1 thread | Force against standard, last / largest, % | Uniform: Y0, H, error, moved | Total: Y0, H, error, moved |
|---|---|---|---|---|---|
| `CPS8`, mesh of the standard | 3996 | 1247 | +0.0042 / 0.0142 | 209.928, 1606.90, +0.119, -0.067 | 209.989, 1601.97, +0.037, -0.091 |
| 12 increments, mesh of the standard | 3996 | 1215 | -0.0006 / 0.0093 | 210.065, 1604.48, +0.113, +0.007 | 210.090, 1604.59, +0.123, -0.005 |
| Standard, second mesh | 4012 | 528 | -0.0001 / 0.0008 | 210.062, 1605.64, +0.136, +0.030 | 210.096, 1604.26, +0.119, -0.010 |
| Standard, third mesh | 3988 | 516 | -0.0002 / 0.0008 | 210.080, 1603.48, +0.097, -0.009 | 210.099, 1603.74, +0.109, -0.019 |

With the first six runs, each change of the model can be read twice, on two meshes, and the scatter from three:

| Effect | Mesh | Curve moved, uniform / total, % | Strain 22, RMS inside / within 1 mm, 1e-6 |
|---|---|---|---|
| `CPS8` instead of `CPS8R` | first | -0.067 / -0.091 | 70 / 210 |
| | third | -0.070 / -0.094 | 68 / 204 |
| 12 increments instead of 4 | first | +0.007 / -0.005 | 3 / 6 |
| | second | +0.007 / -0.005 | 3 / 6 |
| Another mesh of the same sizes | first to second | +0.030 / -0.010 | 35 / 119 |
| | first to third | -0.009 / -0.019 | 34 / 116 |
| | second to third | -0.039 / -0.010 | 27 / 71 |
| Coarse mesh | new | +0.054 / +0.056 | |
| Fine mesh | new | +0.057 / -0.043 | |
| Elements half the size | new | -0.057 / -0.073 | 69 / 234 |

## The demonstrator in full

`run.py --set run.threads=5 --output data/fe_convergence/demonstrator_full`, 6.0 minutes. Strain 22 of its two meshes at the last step differs by **77e-6 RMS inside and 134e-6 within 1 mm of the outline** (largest 781e-6 and 859e-6). The tolerances of 100e-6 and 200e-6, set before the run, were met. They were removed afterwards with the limit above: the demonstrator reports these numbers and does not judge them.

## Conclusion

Flow curve, %, uniform / total, hole and tight notches:

| Source | Size |
|---|---|
| 12 increments instead of 4 | 0.007 / 0.005 |
| Another mesh of the same sizes, largest of three pairs | 0.039 / 0.019 |
| Coarser, finer or half-size elements, largest | 0.057 / 0.073 |
| Full integration | 0.070 / 0.094 |
| Error against the truth with exact F, all ten models | 0.09 to 0.16 / 0.01 to 0.14 |
| Error from exact displacements, `--method quadratic` | 1.82 / 1.80 |
| Error from exact displacements, default fit | 2.98 / 2.84 |
| Error from noisy images, default fit, worst seed | 2.50 / 1.78 |

The last three are from [`free-edges.md`](free-edges.md), earlier runs on the same specimen.

**Shown**

- The standard model is fine enough to study how displacements become strain: those errors are about 20 to 40 times the largest effect of the FE model.
- Four increments per step are enough. The effect is the same on two meshes and below the scatter between meshes.
- `CPS8` moves the curve by the same amount on two meshes, 2 to 5 times the scatter. So this is an effect of the element, not of the new mesh as suspected after the first table.
- Mesh size acts more than scatter for total fields with half-size elements (0.073 against 0.019). For the uniform field the two are of similar size (0.057 against 0.039).
- Differences below about 0.1% between two methods, judged on one FE model of this kind, can come from the FE model.

**Supposed, not shown**

- Half-size `CPS8R` moves total fields the same way as `CPS8`, towards the truth. This fits an error of `CPS8R` at this size which a finer mesh removes, but `CPS8` was not run on a finer mesh.
- With the uniform field about 0.1% of error remains with finer elements, more increments and full integration alike. Its cause was not looked for.

**Limits**: one shape, one material with linear hardening. Scatter comes from three meshes, all of the standard sizes, and the coarse, fine and half-size models have one mesh each.

The numbers give no reason for structured rings of elements around the notches.

## Data and what is left

Results are in `data/fe_convergence` (not in git): `hole_notches`, with `convergence_all_ten.json` for all ten models and `convergence.json` for the first six, and `demonstrator_full`, whose `report_with_tolerances` is the report before the tolerances were removed.

`docs/demonstrator.md` does not have the table of strain yet; it appears when the document is made again on the user's laptop. Its settings and recorded runs stay valid, as no setting changed.
