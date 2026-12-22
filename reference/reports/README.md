# MATLAB identification reports, 13 November 2020

Original reports for the dataset now in `data/full_data`; only the directory in each `File name` line was removed. Truth: Y0 = 210 MPa, H = 1600 MPa. All use E = 205000 MPa, nu = 0.3. `nlgeom: 1` means large deformation. In `sensmap`, 1 selects total and 0 incremental stress sensitivity.

| Report | Virtual fields | nlgeom | Y0 (MPa) | H (MPa) | Time |
|---|---|---|---|---|---|
| 15_48_57 | sensitivity, total | 0 | 209.84 | 1301.37 | 2 min 54 s |
| 16_10_37 | sensitivity, incremental | 0 | 208.33 | 1367.88 | 5 min 35 s |
| 16_19_34 | manual, uniform | 0 | 206.18 | 1283.62 | 2 min 15 s |
| 16_28_34 | manual, uniform | 1 | 206.12 | 1524.75 | 4 min 09 s |
| 16_35_27 | manual, uniform | 1 | 221.62 | 949.08 | 4 min 24 s |
| 16_52_59 | sensitivity, total | 1 | 209.90 | 1547.32 | 3 min 28 s |
| 16_59_30 | sensitivity, incremental | 1 | 208.49 | 1605.34 | 6 min 07 s |

16_28_34 and 16_35_27 list identical settings but found different parameters; the cause is unknown.
