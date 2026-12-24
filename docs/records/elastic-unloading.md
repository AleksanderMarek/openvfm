## Spurious elastic unloading

2026-12-23. Noise can take a yielding point back inside the yield surface for a step. Options for a step which is elastic right after a plastic one, in `src/constitutive/unloading.rs` and `--unloading`; sensitivity-based fields use the same one for the reference and the perturbed stress:

- `none` (MATLAB 0, default): take the strain as measured.
- `hold` (MATLAB 1): report the stress of the previous step. The state follows the elastic step, and a second elastic step in a row is reported as it is.
- `extrapolate` (MATLAB 2): repeat the previous strain increment, once. The measured one is lost.
- `hold-until-yield` (new): as `hold`, but report the last plastic stress until the point yields again. Dropping the increments from the state as well was tried and removed: worse with strong noise and noisier between draws, and about the same with the default smoothing.

**Result: it helps a lot with strong noise, and little with the noise left after the default plane fit. It is wrong where the specimen really unloads.** For uniform and total fields, with all modes in time, `hold-until-yield` removes most of the noise bias and `hold` a third to a half; incremental fields gain less. `extrapolate` is unreliable.

### White noise on strain

`noise_study -- unloading 20 <microstrain>`, `exact_linear`, error in % for Y0, H, mean of 20 draws. Standard deviations are at most 0.09 and 0.7, for `extrapolate` 0.2 and 1.3. Without noise there is no unloading and all options agree to every digit. "Elastic": steps right after a plastic one / all after first yield, in % of the plastic point-steps, at the true parameters.

| Noise, steps | Elastic, % | Option | Uniform | Total | Incremental |
|---|---|---|---|---|---|
| 150, 50 | 5.3 / 12.4 | none | +4.3, -14.9 | +3.7, -10.8 | +4.6, -21.9 |
| | | hold | +3.1, -8.3 | +2.7, -6.1 | +3.0, -11.1 (7) |
| | | extrapolate | +5.0, -14.1 (2) | +4.8, -17.9 (5) | +3.4, -14.0 (6) |
| | | hold-until-yield | +1.3, +0.6 (1) | +1.4, +1.2 | +2.6, -7.6 |
| 150, every 2nd | 2.5 / 6.5 | none | +2.8, -10.5 | +2.2, -7.0 | +3.0, -15.0 |
| | | hold | +2.0, -5.6 | +1.7, -3.8 | +2.2, -9.5 |
| | | extrapolate | +2.3, -4.7 | +2.1, -5.5 | +2.3, -9.8 (1) |
| | | hold-until-yield | +1.3, -2.7 | +1.1, -0.6 | +2.2, -8.5 |
| 200, 50 | 8.0 / 17.3 | none | +7.4, -22.8 | +6.5, -17.2 | +7.8, -33.6 |
| | | hold | +5.5, -14.8 | +4.9, -11.6 | +5.1, -18.5 (4) |
| | | extrapolate | +9.0, -26.3 (7) | +8.7, -33.1 (4) | +6.1, -24.4 (12) |
| | | hold-until-yield | +2.6, -0.4 (1) | +2.6, +0.6 | +4.2, -11.1 (2) |
| 200, every 2nd | 3.5 / 8.7 | none | +5.0, -17.7 | +4.0, -12.1 | +5.2, -25.1 |
| | | hold | +3.6, -9.4 | +3.0, -6.5 | +3.8, -16.3 (6) |
| | | extrapolate | +4.3, -9.1 (1) | +3.7, -10.3 (1) | +4.0, -17.1 (4) |
| | | hold-until-yield | +2.3, -4.5 | +2.0, -1.1 | +3.7, -14.5 (3) |

In brackets: fits of 20 which did not converge, left out of the mean.

### Images with independent noise

`data/image_independent1..3`, E = 200500, large deformation, Y0 / H, mean of the three sets; truth 210 / 1600. "Clean" is `image_clean` with the same smoothing and no treatment: its errors are those of smoothing, so the distance to it is the effect of noise.

| Smoothing | Elastic, % | Option | Uniform | Total | Incremental |
|---|---|---|---|---|---|
| 2.65, all modes (default) | 1.2 / 2.1 | none | 211.1 / 1544 | 210.3 / 1591 | 210.7 / 1494 |
| | | hold | 210.7 / 1561 | 209.9 / 1607 | 210.4 / 1511 |
| | | extrapolate | 210.4 / 1556 | 209.3 / 1615 | 210.2 / 1492 |
| | | hold-until-yield | 210.4 / 1572 | 209.5 / 1622 | 210.3 / 1510 |
| | | *clean* | 209.5 / 1584 | 209.1 / 1620 | 209.0 / 1599 |
| 2.65, automatic modes | 0.2 / 0.5 | none | 210.1 / 1557 | 209.4 / 1607 | 210.2 / 1545 |
| | | hold | 210.1 / 1558 | 209.3 / 1609 | 209.9 / 1563 |
| | | extrapolate | 210.3 / 1570 | 209.1 / 1616 | 209.8 / 1572 |
| | | hold-until-yield | 210.2 / 1555 | 209.2 / 1615 | 209.9 / 1558 |
| | | *clean* | 209.5 / 1584 | 209.1 / 1620 | 209.1 / 1600 |
| 1.5, all modes | 5.9 / 9.6 | none | 223.4 / 1224 | 220.8 / 1336 | 225.9 / 691 * |
| | | hold | 220.0 / 1338 * | 217.9 / 1431 | 223.1 / 845 * |
| | | extrapolate | 223.7 / 1133 | 221.2 / 1208 * | 224.1 / 819 * |
| | | hold-until-yield | 216.7 / 1478 * | 215.2 / 1542 | 222.2 / 928 * |
| | | *clean* | 210.4 / 1576 | 210.1 / 1590 | 210.6 / 1393 |
| 1.5, automatic modes | 0.4 / 1.8 | none | 214.2 / 1378 | 212.1 / 1500 | 220.3 / 991 |
| | | hold | 214.1 / 1384 | 212.0 / 1504 | 219.8 / 1015 |
| | | extrapolate | 213.4 / 1423 | 211.3 / 1533 | 219.7 / 1016 * |
| | | hold-until-yield | 213.4 / 1421 | 211.3 / 1533 | 219.8 / 1016 |
| | | *clean* | 210.3 / 1574 | 210.0 / 1591 | 211.0 / 1391 |

\* At least one of the three fits did not converge.

- All three sets move the same way for `hold` and `hold-until-yield`; subtracting `image_independent_unloaded` from set 1 changes the level, not the comparison.
- With the default smoothing the gain is 1 to 2% in H. For total fields `none` is 9 MPa low, `hold` 7 high and `hold-until-yield` 22 high: the treatment removes noise bias which had partly cancelled that of smoothing. Against the clean images it is an improvement.
- A narrower fit with treatment does not beat the default width, so this does not replace smoothing.
- Modes in time already remove most of the unloading, and leave little to treat.

### Real unloading, and data without noise

Y0 / H for uniform, total and incremental fields:

| Data | none | hold | extrapolate | hold-until-yield |
|---|---|---|---|---|
| `full_data` (0.07 / 0.23% elastic) | 211.30 / 1491.6, 210.19 / 1536.5, 210.97 / 1471.4 | 211.30 / 1491.6, 210.18 / 1536.8, 211.00 / 1469.5 | 211.63 / 1489.3, 210.25 / 1535.5, 210.97 / 1469.6 | 211.51 / 1486.0, 210.14 / 1537.8, 211.00 / 1469.5 |
| `fe_hole_notches_exact` (0.07 / 0.29%) | 210.06 / 1605.6, 210.10 / 1604.3, 210.11 / 1602.9 | 210.06 / 1606.0, 210.09 / 1604.4, 210.09 / 1604.0 | 209.93 / 1617.5, 209.98 / 1613.6, 209.97 / 1612.9 | 209.97 / 1616.4, 210.03 / 1612.9, 210.02 / 1612.2 |
| `exact_linear` and five steps of elastic unloading to half the load, error in % | -0.01, -0.1; -0.01, 0.0; 0.00, 0.0 | +0.5, -6.7; +0.7, -7.1; 0.00, 0.0 | fails; fails; +2.2, -49.9 | fails; fails; 0.00, 0.0 |

The unloading in `fe_hole_notches_exact` is real: the strain is exact, and some points stop flowing as the load moves elsewhere. `hold` is wrong for one step of each such event, `hold-until-yield` for all that follow.

### Real test, `data/dn45`

`hill48 -- unloading 8`: Ludwik, total fields, eight starts. 0.6% of the plastic point-steps are followed by an elastic one, 0.8% with all later ones.

| Option | Y0 | K | n | s22 | s33 | s12 | RMS, N | Starts ending there |
|---|---|---|---|---|---|---|---|---|
| none | 172.2 | 530.0 | 0.511 | 171.5 | 185.8 | 103.6 | 143.7 | 8 / 8 |
| hold | 172.1 | 528.9 | 0.509 | 171.3 | 185.6 | 103.5 | 144.2 | 8 / 8 |
| extrapolate | 172.6 | 534.8 | 0.509 | 171.3 | 185.3 | 103.1 | 143.8 | 2 / 8 |
| hold-until-yield | 172.0 | 528.6 | 0.509 | 171.3 | 185.6 | 103.5 | 144.2 | 8 / 8 |

No change above 1%, and the residual does not favour any. The truth is unknown.

### Notes

- **The residuals jump** with the parameters for every option but `none`, as soon as a point stops yielding. Where all damped steps are refused, a fit counts as converged if the undamped step is below 1e-3 instead of 1e-6. Derivatives are exact between jumps: an elastic step leaves them unchanged, so a held stress has the present ones.
- The command line always prints the number of elastic steps at the solution. Read it as a measure of noise.
- MATLAB's option 2 does not rotate the previous stress to the current material frame, for any point. On `full_data`, where R turns by at most 0.28 degrees, that changes stress by 0.5 MPa on average and mean s22 by 0.06% at the last step. Here increments are in the material frame, so the question does not arise.
- Fast and scalar stress agree within 3.4e-5 MPa on every option, material law and backend, on every third row and column of `exact_linear` with 200 microstrain (`tests/unloading.rs`).
- Speed, 1 thread, `full_data`, large deformation, minimum in ms: evaluation 8.5 without and 9.4 with a treatment for von Mises, 33.3 and 33.3 to 33.7 for Hill48 with Ludwik; field updates within 2%. With `none`, old and new code alternated agree within 1% on the minimum of stress, evaluation and update, for both. Another job ran on the machine, so medians say little.
