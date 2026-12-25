# Is the FE model of a specimen with tight notches fine enough?

2026-12-24, issue 36, specimen `hole-notches` (hole of radius 3 mm, notches of 2.5 and 1.5 mm).

> **Yes, for identification.** Another mesh size, element or number of increments moves the flow curve by at most 0.09% (0.11% together with a new mesh), while the default fit from exact displacements to strain is wrong by 2.98 / 2.84% (uniform / total) on this specimen.

## Criterion and outcome

- **Limit, written before the runs: no variant moves the flow curve by more than 0.05 points of %**, with the uniform field or with total fields. An agent proposed it; the user had not confirmed it.
- **It was missed** by the coarse, the fine and the half-size mesh and by full integration. Only the variants with 12 increments met it.
- **The user then dropped it** (2026-12-24): limits on recovered parameters make sense only in smoke tests with F directly from FE.
- gmsh does not make the same mesh twice from the same sizes (3996, 4012 and 3988 elements), so the first runs mixed two changes. Four more on saved meshes were added before they were run.

## Method

**Standard model**: that of `data/fe_hole_notches`, elements of 0.7 mm and 0.25 mm at the cuts, `CPS8R`, 4 increments per load step, 50 load steps, E = 200500, nu = 0.3, Y0 = 210, H = 1600. Coarse: 1.0 and 0.35 mm. Fine: 0.5 and 0.15. Half: 0.35 and 0.125. Fits from exact F, large deformation, on the 18544 points which lie in all meshes. "Error" is the largest error of the flow curve against the truth from p = 0.001 to 0.0645, "moved" the largest difference from the curve of the standard model, both in %.

```sh
export CCX=<path to ccx>
uv run --project scripts/fe scripts/fe/convergence.py run data/fe_convergence/hole_notches
cargo build --release
uv run --project scripts/fe scripts/fe/convergence.py compare data/fe_convergence/hole_notches
uv run --project scripts/fe scripts/fe/convergence.py same-mesh data/fe_convergence/hole_notches
```

## Results

| Model | Elements | Uniform: Y0, H, error, moved | Total: Y0, H, error, moved |
|---|---|---|---|
| Standard | 3996 | 210.072, 1604.02, +0.106 | 210.084, 1604.92, +0.128 |
| Coarse | 2428 | 210.189, 1600.73, +0.090, +0.054 | 210.203, 1603.77, +0.142, +0.056 |
| Fine | 7166 | 209.965, 1608.46, +0.163, +0.057 | 209.992, 1606.20, +0.125, -0.043 |
| Half | 11760 | 209.948, 1607.19, +0.131, -0.057 | 210.001, 1602.65, +0.055, -0.073 |
| `CPS8`, mesh of the standard | 3996 | 209.928, 1606.90, +0.119, -0.067 | 209.989, 1601.97, +0.037, -0.091 |
| 12 increments, mesh of the standard | 3996 | 210.065, 1604.48, +0.113, +0.007 | 210.090, 1604.59, +0.123, -0.005 |

Strain 22 at the last step against the finest mesh (half), RMS / largest in 1e-6, inside and within 1 mm of the outline:

| Model | Inside | Within 1 mm |
| --- | --- | --- |
| Standard | 69 / 1031 | 234 / 4492 |
| Coarse | 103 / 1009 | 345 / 3295 |
| Fine | 44 / 781 | 100 / 1213 |

Interpolation within elements and displacements of the nodes contribute about equally to this. Force changes by at most 0.014% and shows none of it.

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

- The standard model is fine enough to study how displacements become strain: those errors are about 20 to 40 times the largest effect of the FE model. Four increments per step are enough.
- `CPS8` moves the curve by the same amount on two meshes, 2 to 5 times the scatter between meshes, so it is an effect of the element. Half-size elements act more than scatter for total fields only.
- Differences below about 0.1% between two methods, judged on one FE model of this kind, can come from the FE model.
- With the uniform field about 0.1% of error remains with finer elements, more increments and full integration alike. Its cause was not looked for.
- **The demonstrator specimen**, whose notches are wide: mesh, integration and increments moved the fits by at most 0.01 points. Strain 22 of its two meshes differs by 77e-6 RMS inside and 134e-6 within 1 mm of the outline.

**Limits**: one shape, one material with linear hardening. Scatter comes from three meshes, all of the standard sizes, and the coarse, fine and half-size models have one mesh each.

The numbers give no reason for structured rings of elements around the notches. Results are in `data/fe_convergence` (not in git), `convergence_all_ten.json` for all ten models.
