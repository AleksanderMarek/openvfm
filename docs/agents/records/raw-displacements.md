# From raw displacements to F and areas

2026-12-23, issue 17. "MATLAB window" below is `--window off-centre` since 2026-12-25 (before: `--window matlab`). The command line reproduces the values of `dic_study` and `tests/displacement.rs` for both windows, both formulations and all three kinds of fields.

## Ragged outlines: the image datasets without a trim

A point without a measured neighbour on either side along an axis has no derivative and no size there, so it is dropped from F, areas and coordinates. Its displacement still serves the smoothing and differences of its neighbours. So no other point changes, and values inside a trim are the same with and without it, to the last bit. All three image grids drop the same 4 of 17487 points, 0.023% of the specimen and at most about 0.05 MPa in Y0.

`cargo run --release -- <dataset> --trim none`, uniform field, large deformation:

| Dataset | Method | E | Trimmed: Y0, H | Untrimmed |
|---|---|---|---|---|
| `full_data_displacement` | MATLAB window | 205000 | 210.53, 1527.7 | 214.16, 1428.2 |
| | Gaussian, sigma 2 | 205000 | 210.54, 1525.7 | 214.01, 1425.4 |
| | linear fit, sigma 2.7, modes | 200500 | 209.39, 1590.6 | 209.37, 1585.1 |
| `image_clean` | MATLAB window | 205000 | 210.68, 1522.0 | 214.33, 1420.0 |
| | Gaussian, sigma 2 | 205000 | 210.73, 1518.4 | 214.21, 1416.6 |
| | Gaussian, sigma 2 | 200500 | 211.43, 1484.6 | 214.99, 1379.5 |
| | linear fit, sigma 2.7, modes | 205000 | 208.81, 1617.6 | 208.73, 1614.3 |
| | linear fit, sigma 2.7, modes | 200500 | 209.47, 1585.2 | 209.45, 1579.0 |
| `image_noise1pc` | MATLAB window | 205000 | 211.36, 1515.9 | 214.82, 1423.1 |
| | Gaussian, sigma 2 | 205000 | 211.38, 1512.8 | 214.68, 1420.2 |
| | linear fit, sigma 2.7, modes | 200500 | 209.77, 1587.9 | 209.76, 1583.8 |

- **Without a trim the Gaussian window loses 100 MPa of H and gains 3.5 MPa of Y0.** The untrimmed grid adds rows 0, 108 and 109. There the window is cut across the loading direction, which biases F22, the main component. The linear fit on the same points and areas moves by at most 0.1 MPa and 6.3 MPa, so neither the areas nor the dropped points are the cause. Trim the loaded ends if the Gaussian window is used.
- Neighbours along both axes always determine a plane, so the local fit drops no further points.

## Faster F and areas

`image_clean`, 50 steps of 110 x 208 points, from displacements in memory to F and areas. Old and new version in alternation in one process, 30 runs each. Minimum / median in ms.

| Method | Threads | Before | After | Largest change of F |
|---|---|---|---|---|
| Gaussian, sigma 2 (default) | 1 | 121 / 124 | 18.7 / 19.1 | 6.4e-15 |
| | 4 | 34.7 / 37.5 | **4.8 / 5.2** | |
| | 8 | 37.7 / 38.6 | 6.3 / 7.0 | |
| linear fit, sigma 2.7 | 1 | 186 / 189 | 24.4 / 25.4 | 2.7e-15 |
| | 4 | 58.7 / 61.4 | 9.1 / 9.5 | |
| | 8 | 65.9 / 68.9 | 9.6 / 10.2 | |
| linear fit, sigma 2.7, modes | 1 | 245 / 248 | 33.0 / 33.8 | 2.6e-13 |
| | 4 | 82.7 / 85.9 | **11.4 / 12.8** | |
| | 8 | 87.7 / 91.4 | 12.8 / 14.1 | |

- Y0 and H change by less than 1e-9 and 1e-7 MPa.
- **A plane fit needs no window by window solution at edges.** With separable weights, the slopes are combinations of three sums of u over the window, S00, S10 and S01. The combination depends on the grid only, and comes from the same sums without u. So all points, at edges too, take five passes of 19 weights per step and component. This holds for any spacing along each axis, if columns and rows are straight. Before, only complete windows on a grid regular to 1e-9 were separable, which MatchID coordinates with six digits are not.
- For the Gaussian the gain is from SIMD, buffers which stay in the second-level cache, and a weight sum computed once.
- **A single identification pays for fresh memory**: 8.9 / 9.9 ms with the Gaussian on 4 threads instead of 4.8.
- **What limits it now is memory.** F is 35 MB and the displacements are 18 MB, both beyond the 8 MB cache. On 1 thread the filters need about 4 of the 19 ms of the Gaussian method, and touching new memory for F up to 7 ms. More threads than 4 do not help. To go further, the solver would have to take F in the order of its blocks, or in single precision, instead of one array per component and step.
- Fits of order 2 and above, and grids with bent lines, still use the old way.
