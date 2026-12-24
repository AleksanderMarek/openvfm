## Test data from CalculiX, and the linear fit on a second specimen

2026-12-23, `scripts/fe`, issue 10. CalculiX 2.23 from conda-forge, SPOOLES solver, 6 threads.

### Against Abaqus

The notched specimen behind `full_data`: mesh, grips and thickness of the Abaqus input (6488 S4R), displacement of the grips from its results, E = 200500. Differences to the nodal displacements over 6699 nodes and to `data/full_data/FGlob.csv`, `scripts/fe/compare_abaqus.py`. `Thin` is a model of 0.015 mm (0.15 for CPS4R) with the force scaled to 1.5 mm.

| Element | Thickness | Force, step 0 / 5 / 20 / 49, % | Ux, Uy RMS, step 49, 1e-3 mm | Max | Time |
|---|---|---|---|---|---|
| CPS4R, S4R | 1.5 | +0.12 / 0.48 / 0.91 / 1.04 | 1.42, 4.17 | 11.7 | 15 s, 44 s |
| CPS4R, each split in 4 | 1.5 | +0.11 / 0.45 / 0.84 / 0.93 | 1.36, 4.07 | 11.7 | 143 s |
| CPS4 | 1.5 | +0.17 / 0.43 / 0.73 / 0.90 | 1.09, 2.57 | 6.9 | 23 s |
| CPS4 | thin | +0.12 / 0.33 / 0.65 / 0.83 | 1.06, 2.64 | 7.1 | 23 s |
| CPS4R | thin | +0.09 / 0.18 / 0.37 / 0.62 | 0.51, 0.77 | 3.9 | 15 s |
| CPS8R | 1.5 | +0.11 / 0.17 / 0.14 / 0.14 | 0.19, 0.29 | 1.1 | 163 s |
| **CPS8R** | **thin** | **+0.01 / 0.04 / 0.05 / 0.06** | **0.06, 0.03** | **0.25** | **237 s** |

- Rounding of the Abaqus coordinates to six digits accounts for 0.020 and 0.024 of the RMS (step 0), so up to step 10 the last row agrees within it. The last displacement is 0.5 mm.
- **CalculiX has no true plane stress or shell element.** It makes a layer of solids whose thickness strain varies in the plane. In a sheet as thick as its strain gradients are long, that should take shear through the thickness and stiffen it, and the thin model indeed comes closer to Abaqus. Four-node elements stay 0.6 to 0.8% too stiff even so, and splitting CPS4R at the real thickness hardly helps. That part is not explained. CPS4R at 0.015 mm is useless (+14%), probably from its hourglass stiffness.
- The remaining 0.06% is not explained. This text said that CalculiX hardens in Kirchhoff stress, but it does not: see "Ludwik hardening". J - 1 = 0.4 (s11 + s22) / E is 0.06% at 300 MPa, so a shell which takes its thickness from constant volume, without J, would give this difference. That is not checked.
- The rounding also limits the "exact" displacements of the first specimen: without smoothing they have 27e-6 of noise in F, those from CalculiX 3e-6.

### Second specimen

`fe_hole_notches`: sheet 24 x 44 mm, 1.5 mm thick, hole of radius 3 mm off centre, notches of radius 2.5 and 1.5 mm on opposite edges at different heights, pulled to 0.4 mm at (step / 50)^1.5. E = 200500, nu = 0.3, Y0 = 210, H = 1600. 18544 points at 0.162 mm, 50 steps. Largest principal strain at the end: median 0.5%, 95% of points below 4.1%, maximum 11.6%. The first specimen has notches of radius 13.5 mm.

With exact strain and F (`fe_hole_notches_exact`), large deformation, the parameters return: uniform 210.06, 1605.6; total 210.10, 1604.3; incremental 210.11, 1602.9.

Stress in the exact set is extrapolated within each element from its 2 x 2 integration points. Against a stress update on the exported strain it differs by 0.005 MPa RMS in the elastic steps and by 2 to 5 MPa once points yield, with single edge points up to 235 MPa off. So take the strain or F as exact, not the stress at edges.

The mesh has 4012 elements, 0.25 mm at the cuts and 0.7 mm elsewhere, and four increments per load step: 572 s (9 to 14 minutes for other settings). Eight increments change displacements by at most 0.15 µm, the force by at most 0.007% and H without smoothing by 1 MPa. A mesh of 7166 elements, 0.15 and 0.5 mm, changes displacements by at most 0.4 µm, the force by 0.003%, H without smoothing by up to 4 MPa and nothing at sigma 2.6.

### Noise without images

`scripts/fe/noise.py` draws independent noise per pixel and fits a quadratic to it over each subset of 21 pixels, cut at the outline; a new draw for every image and one for the reference. Against pyvale on images with independent noise, first specimen, in pixels:

| | pyvale | model |
|---|---|---|
| Correlation 1, 2, 3 points apart; diagonal | 0.33, 0.02, 0.00; 0.04 | 0.33, 0.04, 0.00; 0.04 |
| Ux, Uy, one image, complete subsets | 0.0120, 0.0109 (fitted) | 0.0120, 0.0109 |
| Ux, Uy, edge points | 0.0139, 0.0152 | 0.0136, 0.0123 |

On the first specimen, exact FE displacements plus this noise, three draws, E = 200500:

| Method | Data | Uniform: Y0, H | Total | Incremental |
|---|---|---|---|---|
| Gaussian, 2 | images | 214.72, 1395 | 212.95, 1467 | 214.94, 1270 |
| | noise model | 214.41, 1408 | 212.99, 1463 | 215.20, 1274 |
| linear 2.7, modes | images | 210.00, 1562 | 209.29, 1611 | 209.86, 1561 |
| | noise model | 209.78, 1578 | 209.71, 1592 | 210.34, 1558 |

What remains (-16, +19 and +3 MPa in H of the linear fit) resembles the error of DIC without noise (clean - exact), which the model leaves out: -24, +16 and -5 MPa.

### Does the linear fit with its width rule carry over?

**Better than the Gaussian average for the uniform and total fields, but with a bias of 2 to 3% in Y0 that the first specimen did not show. For incremental fields it fails with the automatic number of modes.** The rule was used unchanged: noise 118e-6 to 119e-6 at sigma 2, so sigma 2.6 (in all five draws).

`cargo run --release --example smoothing_study -- --trim none --method LIST data/fe_hole_notches data/fe_hole_notches NOISY...`, noise from seeds 1 to 5.

Mean of five noise draws ± standard deviation of one. "Curve" is the RMS error of Y0 + H ep relative to the truth over ep = 0 to 5%, RMS over the draws.

| Method | Uniform: Y0, H, curve | Total | Incremental |
|---|---|---|---|
| Gaussian, 2 (default) | 223.2 ± 0.6, 1101 ± 32, 3.1% | 216.0 ± 0.2, 1236 ± 10, 2.3% | 210.9 ± 0.3, 1351 ± 18, 2.4% |
| Gaussian, 2, modes | 218.3 ± 0.6, 1214 ± 29, 2.3% | 209.9 ± 0.2, 1419 ± 10, 2.0% | 199.4 ± 0.6, 1943 ± 35, 2.4% |
| linear 1.75, modes | 213.7 ± 0.7, 1264 ± 38, 2.5% | 210.3 ± 0.3, 1489 ± 12, 1.1% | 204.2 ± 1.0, 1808 ± 61, 1.4% |
| linear 2, modes | 210.0 ± 0.8, 1432 ± 43, 1.8% | 208.1 ± 0.3, 1563 ± 11, 1.1% | 199.6 ± 1.0, 2034 ± 59, 2.6% |
| linear 2.25, modes | 207.4 ± 0.8, 1536 ± 45, 1.7% | 206.3 ± 0.3, 1614 ± 10, 1.4% | 196.6 ± 0.9, 2174 ± 58, 3.4% |
| **linear 2.6 (rule), modes** | **204.9 ± 0.9, 1618 ± 47, 1.9%** | **204.5 ± 0.3, 1665 ± 10, 1.7%** | **195.7 ± 2.5, 2185 ± 143, 3.6%** |
| linear 3, modes | 202.8 ± 0.8, 1664 ± 36, 2.4% | 202.7 ± 0.3, 1713 ± 9, 2.0% | 200.6 ± 0.6, 1853 ± 36, 2.2% |
| linear 4, modes | 197.9 ± 0.6, 1739 ± 26, 3.7% | 198.5 ± 0.2, 1817 ± 7, 3.0% | 196.0 ± 0.4, 2010 ± 26, 3.1% |

Exact displacements, bias from the grid and smoothing alone:

| Method | Uniform | Total | Incremental |
|---|---|---|---|
| no smoothing | 209.84, 1617 | 209.97, 1602 | 209.83, 1610 |
| Gaussian, 2 | 216.20, 1326 | 208.27, 1488 | 202.96, 1736 |
| linear, 2 | 206.12, 1632 | 206.12, 1643 | 205.58, 1678 |
| linear, 2.6 | 203.82, 1666 | 204.06, 1685 | 203.28, 1742 |
| linear, 4 | 197.75, 1743 | 198.53, 1815 | 197.27, 1936 |

- **The width of the rule is somewhat too large here.** The best is about 2 to 2.5 for the uniform field and 1.75 to 2 for total sensitivity. The minimum is flat for the uniform field (1.7 to 1.9% from 2 to 2.6), less so for total (1.1 against 1.7%). H alone is best near the width of the rule for the uniform field, Y0 alone at 1.75 to 2 for both.
- The rule limits noise only. It cannot see that this specimen has features a quarter to a ninth as large, where a plane over the same window misses more curvature: at 2.7, smoothing alone lowers Y0 by 3.1%, against 0.4% on the first specimen. The good balance of the two errors there does not carry over, as the log warned.
- A cubic fit (sigma 5, edge weight 0.1) is no cure: 212.4, 1464 for total, but 214.9 ± 2.4, 1669 ± 104 for the uniform field.

**The automatic number of modes is too small for incremental fields.** With noise it keeps 8 or 9 modes, without noise 23. H of incremental sensitivity at sigma 2.6 against the modes kept:

| Modes | 6 | 8 | 9 | 10 | 12 | 16 | 20 | all |
|---|---|---|---|---|---|---|---|---|
| exact | 2593 | 1894 | 1787 | 1736 | 1742 | 1745 | 1742 | 1742 |
| three noisy sets | 2122 | 2250 | 2176 | 1783 | 1737 | 1742 | 1744 | 1710 |

- Cutting the exact history to 8 modes already adds 150 MPa, so this is a loss of signal: modes 8 to 12 lie below the noise in amplitude, but matter to incremental fields, presumably because they carry the onset of yielding. On the first specimen, 8 modes change exact H by 4 MPa, and 6 by 102.
- With 12 modes, incremental fields give 203.3, 1737 at the width of the rule, and 206.2, 1619 at 2.25. The uniform and total fields hardly depend on the number. 12 was found knowing the truth, so it is a diagnosis and not a new default.
- Until this is settled, check incremental fields for a dependence on `--modes`. A large change is the warning, and needs no truth.

Limits: one shape, one material, one noise level; the error of DIC without noise is left out, and may be larger at these tighter edges.
