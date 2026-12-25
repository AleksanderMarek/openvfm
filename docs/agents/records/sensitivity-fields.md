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
