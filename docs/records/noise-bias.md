## How noise causes bias

2026-12-22, `exact_linear`, small strain, `cargo run --release --example noise_study -- <part> <draws> <microstrain>`.

### Noise with and without changes between steps

200 microstrain, 20 draws. Error ± standard deviation in % of the truth, for Y0, H. Plastic strain is the mean at the last step.

| History | Noise | Plastic strain, % | Uniform | Total | Incremental |
|---|---|---|---|---|---|
| 50 steps | none | 2.3444 | -0.01, -0.09 | 0.00, 0.00 | 0.00, -0.02 |
| | independent | 2.3969 | +7.43 ± 0.03, -22.8 ± 0.2 | +6.48 ± 0.02, -17.2 ± 0.2 | +7.78 ± 0.07, -33.6 ± 0.4 |
| | constant | 2.3467 | +2.27 ± 0.10, -15.1 ± 0.6 | +1.14 ± 0.05, -6.8 ± 0.2 | +4.62 ± 0.12, -33.2 ± 0.8 |
| smoothed over time, sigma 1 step | none | 2.3444 | 0.00, -0.19 | -0.08, +0.46 | -2.94, +21.3 |
| | independent | 2.3557 | +1.21 ± 0.03, -3.6 ± 0.2 | +0.84 ± 0.01, -1.5 ± 0.1 | -0.58 ± 0.07, +7.5 ± 0.5 |
| sigma 2 steps | none | 2.3447 | +0.12, -1.13 | -0.20, +1.21 | -6.22, +45.0 |
| | independent | 2.3487 | +0.46 ± 0.03, -1.7 ± 0.2 | +0.04 ± 0.01, +1.1 ± 0.1 | -4.72 ± 0.10, +35.1 ± 0.7 |
| every 2nd step | none | 2.3443 | +0.04, -0.34 | +0.05, -0.27 | +0.04, -0.22 |
| | independent | 2.3768 | +4.95 ± 0.04, -17.7 ± 0.3 | +4.01 ± 0.02, -12.1 ± 0.1 | +5.15 ± 0.07, -25.1 ± 0.5 |
| every 5th step | none | 2.3441 | +0.17, -0.84 | +0.17, -0.86 | +0.26, -1.50 |
| | independent | 2.3574 | +3.68 ± 0.06, -17.5 ± 0.5 | +2.47 ± 0.03, -9.8 ± 0.2 | +3.47 ± 0.06, -19.6 ± 0.4 |
| every 10th step | none | 2.3439 | +0.30, -1.18 | +0.31, -1.41 | +0.48, -2.67 |
| | independent | 2.3494 | +2.14 ± 0.07, -9.6 ± 0.5 | +1.50 ± 0.03, -6.4 ± 0.2 | +2.74 ± 0.14, -15.6 ± 0.8 |

Temporal smoothing fits a line around each step with Gaussian weights. It is the strongest remedy tried for the uniform field and total sensitivity, and harmful for incremental sensitivity, whose maps it blurs even without noise.

### Where the bias comes from

Errors in % at the true parameters, 200 microstrain, 20 draws. `Averaged stress` is the von Mises stress of the stress tensor averaged over the draws.

| Load step | Noise | Internal work | Mises, noisy stress | Mises, averaged stress | H times false plastic strain |
|---|---|---|---|---|---|
| 4 | independent | -6.68 | -2.74 | -7.07 | +0.07 |
| | constant | -4.60 | -0.92 | -4.78 | +0.05 |
| 10 | independent | -6.52 | -3.61 | -7.25 | +0.11 |
| | constant | -1.32 | -0.08 | -1.52 | +0.03 |
| 20 | independent | -4.89 | -2.55 | -5.64 | +0.18 |
| | constant | -0.44 | -0.04 | -0.64 | +0.02 |
| 49 | independent | -3.35 | -1.20 | -3.76 | +0.34 |
| | constant | -0.07 | +0.01 | -0.16 | +0.02 |

- **The hypothesis holds in part.** False plastic strain does accumulate, but its hardening is small and *raises* the stress, which would lower the identified parameters. The model stress is too *low*.
- The deficit in work follows that of the averaged stress. Noise turns the stress around the yield surface, or takes it inside, and the average of points on a convex surface lies inside it.
- Constant noise turns the stress once, and plastic flow turns it back: the deficit is gone by the end. It is largest just after yielding, which still gives large errors, above all in H. Noise that changes between steps renews the deflection.
- With 20 microstrain, constant noise gives H errors like independent noise (-0.32% and -0.35%) and a Y0 error less than half as large (+0.02% and +0.05%).

### Finer load steps and the size of dX

Load steps split by linear interpolation of the strain, 20 microstrain, 10 draws, error in % for Y0, H. Virtual fields and external work come from the true parameters, so without noise every fit returns them to 1e-4 % and all errors are from noise. (With one force for all fields, the incremental fits on interpolated strain were wrong by up to -3.1% and +23% without any noise, since interpolated states are not in equilibrium.) Active: points per step whose Y0 sensitivity exceeds 10% of the largest. Interpolated noise is drawn at the 50 original steps.

| Steps | Fields | dX | Active | Independent | Interpolated | Constant |
|---|---|---|---|---|---|---|
| 50 | uniform |  |  | +0.065 ± 0.004, -0.256 ± 0.026 | as independent | +0.030 ± 0.013, -0.199 ± 0.088 |
| 50 | total | 0.01 | 11288 | +0.043 ± 0.001, -0.092 ± 0.009 | as independent | +0.013 ± 0.006, -0.078 ± 0.030 |
| 50 | total | 0.15 | 12151 | +0.050 ± 0.001, -0.131 ± 0.010 | as independent | +0.018 ± 0.007, -0.110 ± 0.040 |
| 50 | total | 0.5 | 13034 | +0.053 ± 0.002, -0.149 ± 0.011 | as independent | +0.021 ± 0.008, -0.124 ± 0.048 |
| 50 | incremental | 0.01 | 349 | +0.097 ± 0.009, -0.510 ± 0.065 | as independent | +0.084 ± 0.015, -0.602 ± 0.101 |
| 50 | incremental | 0.05 | 621 | +0.127 ± 0.010, -0.727 ± 0.073 | as independent | +0.115 ± 0.020, -0.822 ± 0.140 |
| 50 | incremental | 0.15 | 502 | +0.136 ± 0.011, -0.790 ± 0.077 | as independent | +0.123 ± 0.027, -0.884 ± 0.191 |
| 50 | incremental | 0.3 | 533 | +0.105 ± 0.012, -0.568 ± 0.087 | as independent | +0.083 ± 0.032, -0.597 ± 0.225 |
| 50 | incremental | 0.5 | 814 | +0.081 ± 0.012, -0.398 ± 0.086 | as independent | +0.058 ± 0.031, -0.417 ± 0.217 |
| 250 | uniform |  |  | +0.163 ± 0.002, -0.698 ± 0.014 | +0.047 ± 0.004, -0.171 ± 0.026 | +0.025 ± 0.013, -0.165 ± 0.088 |
| 250 | total | 0.01 | 11199 | +0.128 ± 0.001, -0.381 ± 0.004 | +0.033 ± 0.001, -0.070 ± 0.010 | +0.011 ± 0.006, -0.069 ± 0.029 |
| 250 | total | 0.15 | 12056 | +0.138 ± 0.001, -0.437 ± 0.005 | +0.037 ± 0.001, -0.096 ± 0.011 | +0.016 ± 0.007, -0.094 ± 0.039 |
| 250 | total | 0.5 | 12908 | +0.142 ± 0.001, -0.461 ± 0.006 | +0.039 ± 0.002, -0.109 ± 0.012 | +0.017 ± 0.008, -0.105 ± 0.048 |
| 250 | incremental | 0.01 | 98 | +0.177 ± 0.012, -0.844 ± 0.085 | +0.090 ± 0.011, -0.510 ± 0.082 | +0.114 ± 0.016, -0.827 ± 0.110 |
| 250 | incremental | 0.05 | 94 | +0.166 ± 0.016, -0.765 ± 0.119 | +0.095 ± 0.015, -0.550 ± 0.108 | +0.120 ± 0.019, -0.867 ± 0.136 |
| 250 | incremental | 0.15 | 151 | +0.123 ± 0.025, -0.450 ± 0.179 | +0.077 ± 0.022, -0.416 ± 0.158 | +0.083 ± 0.029, -0.599 ± 0.205 |
| 250 | incremental | 0.3 | 275 | +0.106 ± 0.018, -0.329 ± 0.129 | +0.061 ± 0.020, -0.300 ± 0.145 | +0.055 ± 0.033, -0.401 ± 0.231 |
| 250 | incremental | 0.5 | 518 | +0.095 ± 0.012, -0.254 ± 0.085 | +0.047 ± 0.015, -0.198 ± 0.105 | +0.037 ± 0.030, -0.272 ± 0.210 |
| 500 | uniform |  |  | +0.300 ± 0.001, -1.025 ± 0.010 | +0.047 ± 0.004, -0.168 ± 0.026 | +0.025 ± 0.013, -0.164 ± 0.088 |
| 500 | total | 0.01 | 11187 | +0.250 ± 0.001, -0.621 ± 0.005 | +0.033 ± 0.001, -0.072 ± 0.010 | +0.011 ± 0.006, -0.069 ± 0.029 |
| 500 | total | 0.15 | 12044 | +0.264 ± 0.001, -0.701 ± 0.005 | +0.037 ± 0.002, -0.097 ± 0.011 | +0.015 ± 0.007, -0.094 ± 0.039 |
| 500 | total | 0.5 | 12894 | +0.271 ± 0.001, -0.742 ± 0.006 | +0.039 ± 0.002, -0.109 ± 0.012 | +0.017 ± 0.008, -0.105 ± 0.048 |
| 500 | incremental | 0.01 | 60 | +0.298 ± 0.009, -1.204 ± 0.064 | +0.118 ± 0.015, -0.715 ± 0.105 | +0.146 ± 0.018, -1.064 ± 0.129 |
| 500 | incremental | 0.05 | 54 | +0.249 ± 0.010, -0.848 ± 0.070 | +0.110 ± 0.018, -0.659 ± 0.131 | +0.135 ± 0.022, -0.978 ± 0.156 |
| 500 | incremental | 0.15 | 69 | +0.177 ± 0.019, -0.330 ± 0.136 | +0.083 ± 0.026, -0.459 ± 0.190 | +0.078 ± 0.035, -0.569 ± 0.249 |
| 500 | incremental | 0.3 | 212 | +0.154 ± 0.012, -0.161 ± 0.089 | +0.061 ± 0.023, -0.300 ± 0.166 | +0.048 ± 0.037, -0.348 ± 0.266 |
| 500 | incremental | 0.5 | 438 | +0.142 ± 0.007, -0.072 ± 0.049 | +0.045 ± 0.016, -0.188 ± 0.115 | +0.032 ± 0.032, -0.229 ± 0.223 |

- **Finer steps make small dX worse for incremental sensitivity, as expected by the author of the method.** With 500 steps, going from dX = 0.5 to 0.01 leaves 60 active points instead of 438, and raises the H error from -0.07% to -1.20% with independent noise and from -0.23% to -1.06% with constant noise. With the original 50 steps there is no such trend.
- This is bias. Scatter does not grow steadily as dX shrinks: it is largest near dX = 0.15.
- For total sensitivity dX hardly matters at any number of steps, and small values remain slightly better.
- More steps with independent noise give more bias (uniform field, H: -0.26% at 50, -0.70% at 250, -1.03% at 500), while interpolated and constant noise do not depend on the number of steps. The number of noisy increments matters, not the number of steps.
- At 200 microstrain, 5 draws and 250 steps, incremental sensitivity shows the same trend: H errors of -23.5% at dX = 0.01, -14.5% at 0.15 and +3.0% at 0.5 with independent noise. But Y0 is then wrong by 12 to 16%, so no dX is usable.

Not shown: that the same holds when fields are updated during the fit, on real load histories with finer steps, or for large deformation.
