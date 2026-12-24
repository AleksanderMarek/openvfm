## Sensitivity-based virtual fields

Parameters found, E = 205000, small strain. Every fit from 35 starts (Y0 from 20 to 1000, H from 1 to 50000) converged to the values given, for both update rules.

| Dataset | Fields | Y0 | H | MATLAB Y0 | MATLAB H |
|---|---|---|---|---|---|
| `full_data` | uniform | 210.671 | 1280.67 | 206.18 | 1283.62 |
| `full_data` | total | 209.844 | 1301.19 | 209.84 | 1301.37 |
| `full_data` | incremental | 208.301 | 1369.27 | 208.33 | 1367.88 |
| `exact_linear` (truth 210, 1600) | uniform | 209.974 | 1598.58 | | |
| `exact_linear` | total | 209.990 | 1599.96 | | |
| `exact_linear` | incremental | 210.007 | 1599.65 | | |

- MATLAB computes the residual scale again at every evaluation of the cost function; here it is held with the fields. With MATLAB's way the incremental fit moves from 1369.57 to 1368.25 (measured on a mesh with some node lines one data cell away, see next point).
- On `full_data` a tenth of the grid width is 20.5 columns, so every other node line falls half-way between two cell corners and the rounding of the coordinates decides. The code takes the first corner. The other choice changes H by 0.2 to 0.3 MPa.
- Nodal displacements agree with the independent Python version within 1e-5 of the largest, on both datasets.

### Size of the perturbation dX

`cargo run --release --example perturbation_study -- 40 <output.csv> <microstrain>`, 2026-12-22, `exact_linear`, selective updating, from (120, 500). 40 draws of independent Gaussian noise on each strain component, point and load step. Active: mean number of points per load step, of 13670, whose sensitivity exceeds 10% of the map's largest value. Noise columns: bias ± standard deviation, in % of the truth.

| Fields | dX | Active, Y0 / H | Exact: Y0, H error % | 20 microstrain: Y0 | H | 200 microstrain: Y0 | H |
|---|---|---|---|---|---|---|---|
| uniform |  |  | -0.0123, -0.089 | +0.052 ± 0.0031 | -0.35 ± 0.024 | +7.43 ± 0.035 | -22.8 ± 0.27 |
| total | 0.01 | 11288 / 7862 | +0.0019, -0.035 | +0.045 ± 0.0014 | -0.13 ± 0.011 | +6.29 ± 0.025 | -16.1 ± 0.18 |
| total | 0.05 | 11611 / 7862 | +0.0006, -0.029 | +0.046 ± 0.0015 | -0.14 ± 0.011 | +6.35 ± 0.026 | -16.5 ± 0.18 |
| total | 0.15 | 12151 / 7862 | -0.0046, -0.003 | +0.045 ± 0.0016 | -0.13 ± 0.012 | +6.48 ± 0.026 | -17.2 ± 0.18 |
| total | 0.3 | 12619 / 7863 | -0.0097, +0.024 | +0.042 ± 0.0018 | -0.12 ± 0.013 | +6.63 ± 0.027 | -18.0 ± 0.19 |
| total | 0.5 | 13034 / 7863 | -0.0125, +0.040 | +0.041 ± 0.0019 | -0.11 ± 0.013 | +6.76 ± 0.028 | -18.8 ± 0.19 |
| incremental | 0.01 | 349 / 10172 | +0.0036, -0.024 | +0.101 ± 0.0110 | -0.54 ± 0.079 | +7.37 ± 0.088 | -30.8 ± 0.61 |
| incremental | 0.05 | 621 / 10172 | +0.0027, -0.018 | +0.131 ± 0.0144 | -0.75 ± 0.104 | +7.50 ± 0.090 | -31.7 ± 0.63 |
| incremental | 0.15 | 502 / 10172 | +0.0032, -0.022 | +0.141 ± 0.0180 | -0.82 ± 0.129 | +7.74 ± 0.100 | -33.3 ± 0.69 |
| incremental | 0.3 | 533 / 10171 | -0.0010, +0.009 | +0.099 ± 0.0172 | -0.52 ± 0.123 | +7.83 ± 0.105 | -34.0 ± 0.73 |
| incremental | 0.5 | 814 / 10171 | -0.0016, +0.013 | +0.075 ± 0.0152 | -0.35 ± 0.109 | +7.51 ± 0.115 | -31.8 ± 0.79 |

- Noise causes bias far more than scatter. Ten times the noise gives 40 to 170 times the bias, for the uniform field too. A likely cause is that noise between load steps acts as real strain increments and accumulates plastic strain (200 microstrain is 41 MPa of elastic stress). Tested below, under "How noise causes bias".
- With dX = 0.15 at 200 microstrain, total sensitivity has less bias and scatter than the uniform field, and incremental sensitivity more, above all in H.
- A smaller dX does activate fewer points for Y0 with incremental sensitivity (814 to 349 per step), though not steadily, but it did **not** make the fits more sensitive to noise: scatter is smallest at the smallest dX. For H the sensitivity is almost proportional to dX, so the active points do not change.
- A possible reason: one elastic load step here adds about 46 MPa, more than the window dX Y0 of 31.5 MPa at dX = 0.15, so most points cross the window within a step or two whatever dX is. With finer load steps dX should matter more, which it does: see "How noise causes bias".
- At 200 microstrain, 12 of the 360 incremental fits do not reach the step tolerance of 1e-6; all reach 1e-4 and are included. In the two such fits examined, the identification alternates between two parameter sets about 1e-5 apart.

## Sensitivity-based virtual fields with large deformation

`full_data`, E = 205000. Every fit from five starts, (210, 1600), (120, 500), (350, 4000), (260.98, 9502.22) and (162.06, 4387.44), converged to the values given within 0.002 MPa, for both update rules.

| Fields | Y0 | H | MATLAB Y0 | MATLAB H |
|---|---|---|---|---|
| total | 209.888 | 1547.76 | 209.90 | 1547.32 |
| incremental | 208.453 | 1607.12 | 208.49 | 1605.34 |

An independent Python identification gives 209.888 / 1547.76 and 208.453 / 1607.11.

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

- With everything on, the copy is within 0.5 MPa of the reports in H. Without the transposition it is 1.6 and 2.1 MPa away, so the reports most likely contain it. Its effect is 0.15% of H here; with larger shear or rotation it would grow.
- Elastic points: `vonMises.m` stores their stress before turning it to global axes.

### Which E fits `full_data`

Settled since: the FE displacements behind the images show E = 200500, see "The FE model behind the images has E = 200500".

| Fields | E | Y0 | H | Residual over external work, field of Y0 / of H |
|---|---|---|---|---|
| uniform | 200500 | 211.299 | 1491.64 | 1.65e-3 |
| uniform | 205000 | 210.600 | 1524.92 | 1.61e-3 |
| total | 200500 | 210.186 | 1536.45 | 0.71e-3 / 1.34e-3 |
| total | 205000 | 209.888 | 1547.76 | 1.02e-3 / 1.23e-3 |
| incremental | 200500 | 210.965 | 1471.36 | 1.75e-3 / 4.02e-3 |
| incremental | 205000 | 208.453 | 1607.12 | 8.70e-3 / 0.97e-3 |

Internal over external work at the fitted parameters. Sensitivity is zero in step 0. "Weight" is the external work of the step over the largest one.

| Step | Uniform, 200500 / 205000 | Total, Y0 field (weight at 205000) | Incremental, Y0 field (weight at 205000) |
|---|---|---|---|
| 0 | 0.9892 / 1.0114 | | |
| 1 | 0.9905 / 1.0125 | 0.9934 / 1.0122 (0.01) | 0.9940 / 1.0113 (0.05) |
| 2 | 0.9904 / 1.0089 | 0.9977 / 1.0129 (0.31) | 0.9992 / 1.0118 (0.98) |
| 3 | 0.9959 / 1.0004 | 0.9976 / 1.0014 (0.68) | 0.9981 / 0.9962 (1.00) |

- Over a scan from 196000 to 207500 the sum of squared residuals is lowest near E = 202800 (uniform), 201800 (total) and 201400 (incremental), from parabolas through three points. Of the two candidates, the sensitivity-based residuals fit 200500 better, incremental 6 times in the sum of squares; the uniform field does not separate them.
- The parameters say otherwise: H is closer to 1600 with 205000 for all fields. Y0 is closer with 205000 for uniform and total, and with 200500 for incremental.
- An error of about 1% in strain, area or force shifts the balance of the elastic steps like an error in E, and the strain comes from DIC, so this does not show which E made the data.
- Incremental fields are by far the most sensitive to E: 4500 MPa moves H by 136 MPa, against 11 for total and 33 for uniform. At 202500 they give 209.97 / 1524.8. The good H at 205000 may therefore be two errors which cancel.
