# Log: Tables 2 and 3 of the 2017 paper

Moved here on 2026-12-24 from a common log, text unchanged. "Above" and "below" may mean a section now in [`docs/agents/records`](../../docs/agents/records/README.md), since condensed, or in another study.

## Tables 2 and 3 of the 2017 paper, and why the ranking of the fields differs

2026-12-23. `cargo run --release --example paper_2017 -- tables|reset 30|changes` (4.5 min, 29 min, 9 min on 4 threads). Marek, Davis and Pierron 2017, linear hardening: 150 microstrain of white noise on strain, 30 draws, incremental sensitivity, dX = 0.05, mesh 7 x 7. White noise is for comparison with the paper only.

**Result.** Table 3 comes out within 0.004 in Y0 and 0.012 in H if the stress update loses the plastic strain of a point whenever noise makes one of its steps elastic. Without that loss sensitivity-based fields still beat the uniform one, by less. In our noise study incremental fields lose because they are scaled by 30% of the internal work values; the paper used 15%.

### Specimen

```sh
uv run --project scripts/fe scripts/fe/specimen.py --shape paper-2017 --output <scratch> \
    --exact data/paper_2017_linear --points 150,150 --centroids --small-strain --clamped \
    --steps 100 --thickness 0.2 --e 199000 --nu 0.32 --y0 297.5 --h 3170 \
    --size 0.27 --size-at-cuts 0.2 --substeps 1 --threads 4
```

- CalculiX without geometric nonlinearity, 13996 CPS8R (paper: 12120 CPS8), 25 min. Strain is linear between element centroids, as with `griddata`. 17880 points.
- Inferred from the force curve, as the paper does not say: thickness 0.2 mm, and both ends held along x. Force at 0.039 and 0.060 mm is 1011.1 and 1088.4 N (paper 1011 and 1085), at 0.3 mm 1319 N. With only the bottom held along x it is 3% too low before yield.
- Mean e22 increment after yielding (steps 15 to 100): 178 microstrain (paper: 165).
- Without noise (Table 2), Y0 and H relative to the truth: uniform 0.999, 1.002 (paper 1.003, 0.994); incremental 0.998, 1.005 (paper 1.000, 1.001); total 0.999, 1.001.

### Table 3

Relative to the truth, Y0 / H. "Reset": plastic strain set to zero by an elastic step.

| Steps | Fields | Paper | Reset | Correct stress |
|---|---|---|---|---|
| 100 | uniform | 1.137 / 0 | 1.135 / 0 | 1.040 / 0.924 |
| 50 | uniform | 1.013 / 1.346 | 1.009 / 1.334 | 1.026 / 0.907 |
| 33 | uniform | 1.022 / 0.967 | 1.019 / 0.967 | 1.020 / 0.919 |
| 25 | uniform | 1.019 / 0.944 | 1.016 / 0.948 | 1.016 / 0.933 |
| 100 | incremental | 1.037 / 1.254 ± 13% | 1.034 / 1.243 ± 3% | 1.031 / 0.959 |
| 50 | incremental | 1.022 / 0.999 | 1.019 / 1.006 | 1.021 / 0.927 |
| 33 | incremental | 1.014 / 0.994 | 1.012 / 0.993 | 1.013 / 0.957 |
| 25 | incremental | 1.012 / 0.978 | 1.010 / 0.978 | 1.011 / 0.965 |
| 100 | total | | 1.139 / 0 | 1.037 / 0.938 |
| 50 | total | | 1.010 / 1.266 | 1.023 / 0.933 |
| 33 | total | | 1.016 / 0.975 | 1.017 / 0.945 |
| 25 | total | | 1.013 / 0.965 | 1.013 / 0.957 |

- Coefficients of variation not shown are at most 0.04% in Y0 (0.07% for incremental at 100 steps) and 0.54% in H. With the correct stress all fits converged, and six starts on the exact data and on two draws agree within 2e-6. With the reset 8 of 30 incremental fits at 100 steps did not settle to 0.1% and are left out.
- **The reset is inferred, not seen.** The code of 2017 is not here. `reference/matlab/vonMises.m` is correct, and has a line with the comment "Carry on PEEQ from previous time step (for elastic unloading)"; without that line it would reset. Exact data do not show the fault, since nothing unloads. With noise 13% of all point-steps at 100 load steps unload, hardening is lost each time, and H has no effect: the flat valley of Fig. 11d.
- Two other readings of the paper matter. (1) Noise on the engineering shear which Abaqus gives, so 75 microstrain on tensor shear; chosen on the uniform field alone, where 150 gives H 0.946 and 0.924 at 33 and 25 steps. (2) The "15 highest values" of 100 steps as 15% of any number of steps; always 15 values give incremental H of 0.900, 0.934 and 0.932 at 50, 33 and 25 steps.
- The reset hurts uniform and total fields most, as they use all steps after yielding. That exaggerated the advantage of incremental fields at 100 and 50 steps, and may be why the paper found that total sensitivity "failed to accurately identify the parameters".

### One change at a time, correct stress, 10 draws

Y0 / H relative to the truth. First column: the test of the paper at 50 steps. Second: our noise study, 200 microstrain, dX = 0.15, mesh 10 x 10, scaled by 30%.

| Incremental fields | Paper's test | `exact_linear` |
|---|---|---|
| (uniform field, for comparison) | 1.026 / 0.907 | 1.074 / 0.772 |
| scaled by the largest value | 1.013 / 0.990 | 1.036 / 0.958 |
| scaled by 10% | 1.018 / 0.948 | 1.048 / 0.869 |
| scaled by 15% | **1.021 / 0.927** | 1.057 / 0.807 |
| scaled by 30% | 1.029 / 0.869 | **1.077 / 0.666** |
| scaled by 100% | 1.035 / 0.825 | 1.090 / 0.576 |
| dX 0.05 | base | 1.075 / 0.683 |
| dX 0.15 | 1.021 / 0.931 | base |
| mesh 7 x 7 | base | 1.078 / 0.673 |
| mesh 10 x 10 | 1.021 / 0.928 | base |
| fields and scale computed again at every evaluation | 1.022 / 0.925 | 1.078 / 0.662 |

- **The scale decides the ranking on both specimens**; nothing else tried does. Noise level and shear noise move all fields together.
- Likely reason: incremental sensitivity to Y0 gives work in a few steps only. A mean over more steps than that is small, so the Y0 field gets a large weight, and with it the noise in all later steps. Total fields hardly react (H 0.823 to 0.848 on `exact_linear`), nor does anything without noise.
- Total fields beat the uniform one everywhere here, whatever the scale. With incremental fields the result depends on a parameter with no physical argument behind it.
- Smaller shares are better in both tests, down to the largest value alone. Both have white noise and linear hardening, so this is not yet a reason to change the default of 30%.
- Updating the fields inside the cost function (equation 8 read literally) hardly changes the result, but has a false minimum with H about 5 times too high from some starts, on exact data too.
- Excluded as cause of the 0 and 1.346 in the paper: number of steps, live fields, starts and bounds, and options 1 and 2 of `vonMises.m` for elastic unloading (tried in a separate program: uniform H of 0.86 and 0.92 at 100 and 50 steps with option 1, 0.59 and 0.84 with option 2, two draws, noise on tensor shear).
