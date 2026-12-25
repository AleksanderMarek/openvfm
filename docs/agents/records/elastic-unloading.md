# Spurious elastic unloading

2026-12-23. Noise can take a yielding point back inside the yield surface for a step. Options for a step which is elastic right after a plastic one, in `src/constitutive/unloading.rs` and `--unloading`:

- `none` (MATLAB 0, default): take the strain as measured.
- `hold` (MATLAB 1): report the stress of the previous step. The state follows the elastic step, and a second elastic step in a row is reported as it is.
- `extrapolate` (MATLAB 2): repeat the previous strain increment, once. The measured one is lost.
- `hold-until-yield` (new): as `hold`, but report the last plastic stress until the point yields again. Dropping the increments from the state as well was tried and removed: worse with strong noise and noisier between draws, and about the same with the default smoothing.

**Result: it helps a lot with strong noise, and little with the noise left after the default plane fit. It is wrong where the specimen really unloads.** The default stays `none`.

## White noise on strain

`noise_study -- unloading 20 <microstrain>`, `exact_linear`, 200 microstrain, 50 steps, error in % for Y0, H, mean of 20 draws. Of the plastic point-steps, 8.0% are followed by an elastic one. In brackets: fits of 20 which did not converge, left out of the mean.

| Option | Uniform | Total | Incremental |
|---|---|---|---|
| none | +7.4, -22.8 | +6.5, -17.2 | +7.8, -33.6 |
| hold | +5.5, -14.8 | +4.9, -11.6 | +5.1, -18.5 (4) |
| extrapolate | +9.0, -26.3 (7) | +8.7, -33.1 (4) | +6.1, -24.4 (12) |
| hold-until-yield | +2.6, -0.4 (1) | +2.6, +0.6 | +4.2, -11.1 (2) |

The ranking is the same at 150 microstrain and with every second step, except that `extrapolate` is then sometimes as good as `hold`. Without noise all options agree to every digit.

## Images with independent noise

`data/image_independent1..3`, E = 200500, large deformation, Y0 / H, mean of the three sets; truth 210 / 1600. "Clean" is `image_clean` with the same smoothing and no treatment, so the distance to it is the effect of noise. Default smoothing (2.65, all modes), 1.2% elastic right after a plastic step:

| Option | Uniform | Total | Incremental |
|---|---|---|---|
| none | 211.1 / 1544 | 210.3 / 1591 | 210.7 / 1494 |
| hold | 210.7 / 1561 | 209.9 / 1607 | 210.4 / 1511 |
| extrapolate | 210.4 / 1556 | 209.3 / 1615 | 210.2 / 1492 |
| hold-until-yield | 210.4 / 1572 | 209.5 / 1622 | 210.3 / 1510 |
| *clean* | 209.5 / 1584 | 209.1 / 1620 | 209.0 / 1599 |

- With the default smoothing the gain is 1 to 2% in H. For total fields `none` is 9 MPa low, `hold` 7 high and `hold-until-yield` 22 high: the treatment removes noise bias which had partly cancelled that of smoothing. Against the clean images it is an improvement.
- **A narrower fit with treatment does not beat the default width**: at 1.5 the best are 216.7 / 1478 (uniform) and 215.2 / 1542 (total), and several fits do not converge.
- Modes in time already remove most of the unloading (0.2% left), and leave little to treat.

## Real unloading, and data without noise

- **`exact_linear` and five steps of elastic unloading to half the load**, error in % (uniform; total; incremental): `none` -0.01, -0.1; -0.01, 0.0; 0.00, 0.0. `hold` +0.5, -6.7; +0.7, -7.1; 0.00, 0.0. `extrapolate` and `hold-until-yield` fail with uniform and total fields, and with incremental ones `extrapolate` is 50% off in H.
- `full_data`: no option moves Y0 by more than 0.33 or H by more than 6 MPa.
- `fe_hole_notches_exact`: H rises by up to 12 MPa (`extrapolate`) and 11 (`hold-until-yield`). Its unloading is real: the strain is exact, and some points stop flowing as the load moves elsewhere.

## Real test, `data/dn45`

`hill48 -- unloading 8`: Ludwik, total fields, eight starts, 0.6% of the plastic point-steps followed by an elastic one. No option changes a parameter by more than 1%, and the residual (143.7 to 144.2 N) does not favour any. With `extrapolate` only 2 of 8 starts end at the best minimum, with the others all 8. The truth is unknown.

## Notes

- **The residuals jump** with the parameters for every option but `none`, as soon as a point stops yielding. Where all damped steps are refused, a fit counts as converged if the undamped step is below 1e-3 instead of 1e-6.
- MATLAB's option 2 does not rotate the previous stress to the current material frame. On `full_data`, where R turns by at most 0.28 degrees, that changes stress by 0.5 MPa on average.
- Fast and scalar stress agree within 3.4e-5 MPa on every option, material law and backend (`tests/unloading.rs`).
- An evaluation takes 9.4 instead of 8.5 ms with a treatment (von Mises, 1 thread, `full_data`); with `none` nothing became slower.
