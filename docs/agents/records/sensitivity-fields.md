# Sensitivity-based virtual fields

Parameters found, 2026-12-22, E = 205000, small strain. Every fit from 35 starts (Y0 from 20 to 1000, H from 1 to 50000) converged to these values, for both update rules.

| Dataset | Fields | Y0 | H | MATLAB Y0 | MATLAB H |
|---|---|---|---|---|---|
| `full_data` | uniform | 210.671 | 1280.67 | 206.18 | 1283.62 |
| `full_data` | total | 209.844 | 1301.19 | 209.84 | 1301.37 |
| `full_data` | incremental | 208.301 | 1369.27 | 208.33 | 1367.88 |
| `exact_linear` (truth 210, 1600) | uniform | 209.974 | 1598.58 | | |
| `exact_linear` | total | 209.990 | 1599.96 | | |
| `exact_linear` | incremental | 210.007 | 1599.65 | | |

- **MATLAB computes the residual scale again at every evaluation**; here it is held with the fields. MATLAB's way moves the incremental fit from 1369.57 to 1368.25.
- On `full_data` every other node line of the virtual mesh falls half-way between two cell corners, and rounding decides. The other choice changes H by 0.2 to 0.3 MPa.
- Nodal displacements agree with the independent Python version within 1e-5 of the largest.

## Size of the perturbation dX

`cargo run --release --example perturbation_study -- 40 <output.csv> <microstrain>`, 2026-12-22, `exact_linear`, selective updates, from (120, 500), 40 draws of white noise on each strain component, point and load step. Active: mean number of the 13670 points per step whose sensitivity exceeds 10% of the largest. Error: bias ± standard deviation in % of the truth, from noise of 20 and 200 microstrain.

| Fields | dX | Active, Y0 / H | Exact: Y0, H error % | 20 microstrain: Y0 | H | 200 microstrain: Y0 | H |
|---|---|---|---|---|---|---|---|
| uniform |  |  | -0.0123, -0.089 | +0.052 ± 0.0031 | -0.35 ± 0.024 | +7.43 ± 0.035 | -22.8 ± 0.27 |
| total | 0.01 | 11288 / 7862 | +0.0019, -0.035 | +0.045 ± 0.0014 | -0.13 ± 0.011 | +6.29 ± 0.025 | -16.1 ± 0.18 |
| total | 0.15 | 12151 / 7862 | -0.0046, -0.003 | +0.045 ± 0.0016 | -0.13 ± 0.012 | +6.48 ± 0.026 | -17.2 ± 0.18 |
| total | 0.5 | 13034 / 7863 | -0.0125, +0.040 | +0.041 ± 0.0019 | -0.11 ± 0.013 | +6.76 ± 0.028 | -18.8 ± 0.19 |
| incremental | 0.01 | 349 / 10172 | +0.0036, -0.024 | +0.101 ± 0.0110 | -0.54 ± 0.079 | +7.37 ± 0.088 | -30.8 ± 0.61 |
| incremental | 0.15 | 502 / 10172 | +0.0032, -0.022 | +0.141 ± 0.0180 | -0.82 ± 0.129 | +7.74 ± 0.100 | -33.3 ± 0.69 |
| incremental | 0.5 | 814 / 10171 | -0.0016, +0.013 | +0.075 ± 0.0152 | -0.35 ± 0.109 | +7.51 ± 0.115 | -31.8 ± 0.79 |

- Without noise every error is below 0.09%.
- **Noise causes bias far more than scatter**: ten times the noise gives 40 to 170 times the bias. Why: [noise](noise-bias.md#where-the-bias-comes-from).
- dX = 0.05 and 0.3 lie between their neighbours for total fields. For incremental ones scatter is largest at 0.15, and a smaller dX did **not** make the fits more sensitive to noise.
- A possible reason: one elastic load step adds about 46 MPa, more than the window dX Y0 of 31.5 MPa at dX = 0.15, so most points cross the window within a step or two whatever dX is. With [finer load steps](noise-bias.md#finer-load-steps-and-the-size-of-dx) dX matters more.
- At 200 microstrain, 12 of 360 incremental fits reach a step tolerance of 1e-4 but not 1e-6; they are included.

## Sensitivity-based virtual fields with large deformation

`full_data`, E = 205000. Every fit from five starts converged to these values within 0.002 MPa, for both update rules. An independent Python identification gives 209.888 / 1547.76 and 208.453 / 1607.11.

| Fields | Y0 | H | MATLAB Y0 | MATLAB H |
|---|---|---|---|---|
| total | 209.888 | 1547.76 | 209.90 | 1547.32 |
| incremental | 208.453 | 1607.12 | 208.49 | 1605.34 |

### Transposed stress in MATLAB

First Piola-Kirchhoff work is `P_ij G_ij` with `P = J σ F^-T` and `G_ij = du_i/dX_j`. `stressPullback.m` computes `J F^-1 σ`, the transpose of P, and `generateVirtualMesh.m` pairs its component 12 with `du_1/dX_2`. So MATLAB sums `P21 G12 + P12 G21`, both in the work and in the projection of the sensitivity. This is not in equilibrium with the force when P is not symmetric. The uniform field has only `G22` and is not affected.

A Python copy of the MATLAB scheme, with its differences from this code switched on one at a time (total, then incremental):

| Scheme | Y0 | H | Y0 | H |
|---|---|---|---|---|
| this code | 209.888 | 1547.76 | 208.453 | 1607.11 |
| + stress turned with the rotation of the next step | 209.914 | 1546.60 | 208.459 | 1607.24 |
| + stress of elastic points left in the material frame | 209.889 | 1547.70 | 208.458 | 1606.84 |
| + J = det(F_2D) (1 + eps33) | 209.875 | 1550.10 | 208.449 | 1608.88 |
| + transposed P | 209.887 | 1545.91 | 208.460 | 1604.66 |
| + scale computed at every evaluation | 209.888 | 1547.79 | 208.478 | 1605.76 |
| all of them | 209.901 | 1547.02 | 208.493 | 1604.91 |
| all but the transposed P | 209.902 | 1548.91 | 208.485 | 1607.40 |
| reports | 209.90 | 1547.32 | 208.49 | 1605.34 |

- With everything on, the copy is within 0.5 MPa of the reports in H; without the transposition 1.6 and 2.1 MPa away. **So the reports most likely contain it.** Its effect is 0.15% of H here and would grow with shear and rotation.

### Which E fits `full_data`

**Settled: 200500**, by the FE displacements behind the images ([record](displacements-from-images.md#the-fe-model-behind-the-images-has-e--200500)). The DIC data alone did not show it, which is why this stays:

| Fields | E | Y0 | H | Residual over external work, field of Y0 / of H |
|---|---|---|---|---|
| uniform | 200500 | 211.299 | 1491.64 | 1.65e-3 |
| uniform | 205000 | 210.600 | 1524.92 | 1.61e-3 |
| total | 200500 | 210.186 | 1536.45 | 0.71e-3 / 1.34e-3 |
| total | 205000 | 209.888 | 1547.76 | 1.02e-3 / 1.23e-3 |
| incremental | 200500 | 210.965 | 1471.36 | 1.75e-3 / 4.02e-3 |
| incremental | 205000 | 208.453 | 1607.12 | 8.70e-3 / 0.97e-3 |

- The sum of squared residuals is lowest near E = 202800 (uniform), 201800 (total) and 201400 (incremental), while H is closer to 1600 with the wrong 205000 for all fields.
- An error of about 1% in strain, area or force shifts the balance of the elastic steps like an error in E.
- Incremental fields are by far the most sensitive to E: 4500 MPa moves H by 136 MPa, against 11 for total and 33 for uniform.

## Divisor of the selective rule

2026-12-25, draft of the public dataset (#66): `data/public_dataset/yld2000`, Yld2000-2D (Ludwik 164, 459, 0.43) pulled at 30, 45 and 60 degrees, stereo DIC with realistic noise, F by the linear strain fit, 17274 points x 50 steps each. The three tests fitted together, total fields, `cargo run --release -- data/public_dataset/yld2000 --yield yld2000 --hardening ludwik --fields total --update selective:0.1,DIV`. The default was 3.1 and is now 1.5.

Evaluations (updates) from one start, (300, 1000, 0.6, 1, ...). "Seeds" are those of pattern and noise at 30, 45, 60 degrees; the study data share the pattern and the noise between the angles.

| Data | `every` | 0.1,1.5 | 0.1,3.1 |
|---|---|---|---|
| Seeds 2, 3, 5 (the dataset) | 69 (34) | 72 (35) | 382 (97) |
| Seeds 1, 1, 1 | 37 (18) | 38 (18) | 63 (22) |
| `data/yld2000_dn/dic2` | 75 (37) | 74 (36) | 310 (83) |
| `data/yld2000_dn/dic3` | 39 (19) | 36 (17) | 48 (19) |
| Hill48 on seeds 2, 3, 5 | 15 (7) | 13 (5) | 13 (5) |
| Von Mises, noisy, total | 11 (5) | 11 (5) | 11 (5) |
| Von Mises, noisy, incremental | 23 (11) | 38 (10) | 37 (9) |

On the dataset, divisors 10 and 1000, and 0.001,3.1, need 409 to 417; 0.1,1 needs 72.

12 starts (6 defaults, 6 random and admissible), all converged to one material with both rules, tables of yield stress and r equal to every printed digit:

| Data | 0.1,1.5: median (range) | 0.1,3.1: median (range) |
|---|---|---|
| Seeds 2, 3, 5 | 73 (66 to 89) | 362 (92 to 397) |
| Seeds 11, 12, 13 | 65 (62 to 92) | 124 (58 to 161) |

Time of the 6 default starts on a 32-thread machine, one run: 71 s with 3.1, 22 s with 1.5. Small strain (von Mises total and incremental, Hill48 total) and incremental Hill48: same parameters, at most 2 evaluations apart.

- **Cause**: successive updates move the parameters in opposite directions (cosine -1.000), each 0.92 times the one before with seeds 2, 3, 5 and 0.65 with 1, 1, 1. No step of the optimiser was refused. Replacing only the test at 60 degrees gives 0.87 and 64 updates, only 30 or 45 degrees 24 and 25.
- **91% of the swing (squared) lies along the weakest singular direction** of the Jacobian scaled by the parameters, mainly alpha_3 against alpha_6 and alpha_2; its singular value is 1/257 of the largest. With seeds 1, 1, 1 it is 1/268, so the flat direction does not explain the difference between seeds. That is open.
- **Tried in a scratch copy, not in the code**: fields at `A + w (B - A)`, A the last field point and B the present parameters, w from the secant of the last two moves. 26 evaluations on seeds 2, 3, 5, 22 on 1, 1, 1, 26 and 18 on `dic2` and `dic3`, same material. One start, Yld2000-2D total only.
- The published checks on `full_data` and `exact_linear` were not run: no such data on this machine.

## Final data of the public dataset

2026-12-25, `data/public_dataset_v1`, made by `scripts/dataset/make_dataset.py` at commit 404ebe6 (DIC on one thread, seeds 2, 3, 5), Ryzen 9 7950X. Command as above with the default divisor 1.5.

- 12 of 12 starts (as above) at one material, 66 to 89 evaluations. Yield stress at p = 0.002 at 0, 45, 90 degrees 197.04, 204.20, 199.25, equibiaxial 222.91 MPa (true 195.7, 204.1, 198.6, 223.1); r 1.791, 1.346, 2.038 (true 1.907, 1.350, 2.048).
- One start, 32 threads, idle, 7 repeats: 3.696 / 3.705 s; load 26 / 27 ms, prepare 23 / 39 ms, virtual mesh 11 / 11 ms. Six default starts, one run: 3.45 to 3.91 s each, 22.4 s.
- 45 degrees alone: 1 of 6 starts converges, with a6 on a bound. Hill48 on the three: r 1.137, 1.122, 1.230, force within 0.28 to 0.44%.
- Von Mises, largest error of Y0, K, n: exact 0.17% uniform, 0.23% total; noisy 1.82% and 0.88%.
- **Repeats**: images and DIC made again from the dataset alone (`make_images.py <dataset>/settings.toml --dic`, no CalculiX) give identical files Ux, Uy, Uz, X, Y for all four tests. Same computer; another processor was not tried. Build 536 s, repeat 421 s.
- r at 0 degrees is low with four sets of seeds (1.79 to 1.81), so probably a bias. Cause not tested.
