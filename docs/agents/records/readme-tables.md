# Tables which the README had

> For agents. People: see the [README](../../../README.md) and [Speed of the solver](../../speed.md).

Moved from the root README on 2026-12-25, text unchanged.

## Times against MATLAB

Von Mises with linear hardening, large deformation, 16,896 points x 50 load steps (`full_data`):

| Virtual fields | MATLAB, 2020 | Here, 8 threads | Ratio |
|---|---|---|---|
| Uniform | 4 min 09 s | 9 ms | about 27,000 |
| Sensitivity-based, total | 3 min 28 s | 51 ms | about 4,000 |
| Sensitivity-based, incremental | 6 min 07 s | 107 ms | about 3,400 |

These are the fastest of repeated runs on a laptop processor (i5-1135G7, 4 cores), without reading files (about 80 ms) and preparing the data (about 11 ms); sensitivity-based fields need another 7 to 8 ms for the virtual mesh. MATLAB ran on another computer and from other starting points, so the ratios are approximate.

Yld2000-2D at the size of the 2019 paper (20,024 points x 27 steps, one 45 degree test, exact data):

| | MATLAB with compiled C, 2019 | Here, 8 threads |
|---|---|---|
| One stress reconstruction | about 10 min | 2.9 ms |
| Identification, incremental fields, Levenberg-Marquardt | 26 h | 0.4 and 1.2 s, from two starts |

The strain field here is another one of the same size, so this too is approximate.

## Accuracy

The true values are Y0 = 210 MPa and H = 1600 MPa. Errors with the default settings, in %:

| Dataset | What it holds | Uniform, Y0 / H | Total, Y0 / H |
|---|---|---|---|
| `exact_linear` | exact strain from FE | 0.0 / -0.1 | 0.0 / 0.0 |
| `full_data_displacement` | DIC displacements from synthetic images (MatchID) | -0.3 / -0.7 | -0.4 / +1.1 |
| `image_noise1pc` | the same images with noise, by pyvale | -0.1 / -0.8 | -0.4 / +1.9 |
| `fe_hole_notches` | exact FE displacements, hole and tight notches | -3.0 / +4.3 | -2.9 / +5.6 |

The last row shows a known limit: the fit that turns displacements into strain is too wide for tight notches.

