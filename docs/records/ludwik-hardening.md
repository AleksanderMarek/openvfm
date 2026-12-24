## Ludwik hardening

2026-12-23, issue 29. Von Mises with Y = Y0 + K p^n: `src/fast/mises.rs`, `--hardening ludwik` and `scripts/fe`. Swift hardening uses the same kernel.

### Design

A von Mises kernel for any hardening law, or Hill48 with its yield stresses tied to Y0. Both give the same parameters and Jacobian (within 1e-7). `full_data`, 16896 points x 50 steps, load average 2.0 before and 2.1 after, minimum / median in ms of 100 runs (20 for the update of the total sensitivity fields):

| Kernel | Threads | Stress | Work and Jacobian, small | Same, large | Update of fields, large |
|---|---|---|---|---|---|
| Von Mises, linear | 1 | 3.03 / 3.09 | 6.00 / 6.13 | 6.32 / 6.45 | 24.2 / 25.2 |
| **Von Mises, Ludwik** | 1 | **15.4 / 15.5** | **20.1 / 20.3** | **20.7 / 20.8** | **82.5 / 83.4** |
| Von Mises, Swift | 1 | 13.7 / 13.8 | 18.0 / 18.1 | 18.5 / 18.7 | 75.4 / 76.4 |
| Hill48, Ludwik | 1 | 17.2 / 17.3 | 23.8 / 24.1 | 25.2 / 25.4 | 161 / 164 |
| Von Mises, linear | 4 | 1.26 / 1.36 | 1.67 / 2.16 | 1.92 / 2.13 | 8.2 / 9.4 |
| **Von Mises, Ludwik** | 4 | **4.54 / 4.81** | **5.88 / 6.35** | **6.24 / 6.52** | **25.8 / 27.0** |
| Von Mises, Swift | 4 | 3.85 / 4.21 | 5.12 / 5.57 | 5.45 / 5.74 | 23.0 / 24.6 |
| Hill48, Ludwik | 4 | 4.96 / 5.44 | 6.85 / 7.62 | 7.76 / 8.00 | 49.4 / 54.0 |

Whole identifications, large deformation, 10 runs, from (120, 500) for linear and (300, 1500, 0.9) for Ludwik hardening:

| Fields | Threads | Linear | Evaluations + updates | Ludwik | Evaluations + updates |
|---|---|---|---|---|---|
| Uniform | 1 | 26.3 / 26.4 | 4 + 0 | 162 / 162 | 8 + 0 |
| Total | 1 | 133 / 133 | 6 + 2 | 692 / 694 | 11 + 4 |
| Incremental | 1 | 185 / 197 | 9 + 3 | 636 / 639 | 12 + 3 |
| Uniform | 4 | 7.5 / 8.0 | 4 + 0 | 47.8 / 50.8 | 8 + 0 |
| Total | 4 | 45.6 / 51.4 | 6 + 2 | 224 / 227 | 11 + 4 |
| Incremental | 4 | 61.6 / 65.1 | 9 + 3 | 192 / 203 | 12 + 3 |

- The von Mises kernel wins by 10 to 20% per evaluation and by half in updates of the fields, where Hill48 needs three more perturbed stresses. Its parameters are Y0, K and n alone, so there are no tied derivatives.
- Ludwik takes 3.4 times as long as linear hardening per evaluation of work and Jacobian. This is the power law, not the general kernel: with linear hardening the general kernel takes 3.49 to 3.60 ms for stress against 3.03 to 3.13, and 6.97 to 7.12 for work and Jacobian against 5.99 to 6.19 (1 thread, three rounds of 60).
- So linear hardening keeps its own kernel, 14 to 18% faster and with unchanged results. Before and after this work it takes 3.06 and 3.03 ms for stress, Hill48 with Ludwik hardening 17.1 and 17.1.

### Accuracy

- Stress against the scalar reference `VMPlasticity`: at most 1.1e-5 MPa over all points and steps of `full_data`, plastic strain 3.8e-10. With random steps far larger than in a test, 1.3e-4 MPa.
- **The scalar reference was wrong for small n.** With n = 0.12 its Newton iteration cycled at first yield, where the slope of the law is infinite, and returned without converging, 2.2e-4 MPa off. It now keeps a bracket.
- Jacobian against central differences: within 1.3e-8 of the largest entry.
- Synthetic recovery: three materials (one with n = 0.12), small and large deformation, three kinds of fields, five far starts: all 90 converge to within 8.7e-7. **With strain noise, `--unloading extrapolate` does not converge** (57 to 71 evaluations, K up to 7% off).

### CalculiX

`fe_ludwik_exact`: 2428 CPS8R at full thickness, 18544 points x 50 steps, 6272 N, largest strain 12.2%; Y0 = 174, K = 504, n = 0.51. Errors in brackets. The last column is the largest error of the flow curve from p = 0.001 to 0.066, the 99% quantile at the end. All three default starts agree.

| Data | Fields | Y0 | K | n | Flow curve |
|---|---|---|---|---|---|
| Exact, large deformation | Uniform | 174.25 (+0.14%) | 515.6 (+2.3%) | 0.5162 (+1.2%) | 0.33% |
| | Total | 174.53 (+0.31%) | 520.7 (+3.3%) | 0.5198 (+1.9%) | 0.44% |
| | Incremental | 174.24 (+0.14%) | 513.2 (+1.8%) | 0.5149 (+1.0%) | 0.28% |
| Exact, small strain | Uniform | 171.84 (-1.2%) | 378.2 (-25%) | 0.4500 (-12%) | 5.6% |
| Displacements, default linear fit | Uniform | 168.45 (-3.2%) | 476.1 (-5.5%) | 0.4936 (-3.2%) | 2.5% |
| | Total | 169.50 (-2.6%) | 500.7 (-0.7%) | 0.5079 (-0.4%) | 2.3% |
| | Incremental | 167.36 (-3.8%) | 437.8 (-13%) | 0.4677 (-8.3%) | 3.3% |
| Displacements, `--smoothing 1` | Uniform | 173.44 (-0.3%) | 506.5 (+0.5%) | 0.5131 (+0.6%) | 0.46% |
| | Total | 173.94 (-0.03%) | 517.8 (+2.7%) | 0.5210 (+2.2%) | 0.54% |

- Y0 from displacements is 3% low at the default width, as with linear hardening on this specimen.
- **Stress at single points of the FE model is not plane stress.** The stress through the thickness is 2.3 MPa RMS (4.1 at the last step) and up to 52 MPa on a coarse mesh. Where it is below 0.2 MPa, the equivalent stress agrees within 0.08 MPa and the components within 0.07 MPa RMS, 0.77 at most; load steps four times finer reduce that to 0.25.
- `*PLASTIC` in CalculiX hardens in Cauchy stress, not Kirchhoff stress as written here before. See `scripts/fe/README.md`.
- Fits with the wrong law: linear hardening on these data gives 189.3 and 2535 with a residual of 28406 N², against 3.4 with Ludwik. Swift gives 257 N² and a flow curve within 2.8%. Ludwik on `full_data`, made with linear hardening, ends on its bound n = 1 with the parameters of the linear fit.

### How well one test determines Y0, K and n

At the true parameters and with exact strain. Jacobian for relative changes of the parameters; the noise is white, 10 N on each force, and its effect is the standard deviation to first order.

| Strain | Fields | Condition number | Same, unit columns | Y0-K | Y0-n | K-n | Y0, K, n with noise, % | Flow curve at p = 0.001, 0.01, 0.05, 0.1, % |
|---|---|---|---|---|---|---|---|---|
| `fe_ludwik_exact` | Uniform | 231 | 119 | 0.951 | 0.979 | 0.994 | 0.83, 7.4, 4.7 | 0.10, 0.17, 0.59, 1.31 |
| | Total | 210 | 130 | 0.950 | 0.980 | 0.993 | 0.63, 4.8, 3.2 | 0.09, 0.12, 0.35, 0.82 |
| | Incremental | 112 | 49 | 0.905 | 0.952 | 0.990 | 0.85, 7.4, 4.8 | 0.10, 0.16, 0.59, 1.32 |
| `full_data` | Uniform | 104 | 67 | 0.902 | 0.953 | 0.990 | 0.22, 1.6, 1.0 | 0.05, 0.04, 0.12, 0.27 |
| | Total | 122 | 86 | 0.914 | 0.962 | 0.989 | 0.23, 1.5, 1.0 | 0.06, 0.04, 0.11, 0.25 |
| | Incremental | 83 | 22 | 0.842 | 0.903 | 0.986 | 0.41, 4.4, 2.6 | 0.07, 0.06, 0.41, 0.84 |

- **The three are weakly determined; the flow curve is not.** 10 N, 0.16% of the largest force, moves K by 7% on `fe_ludwik_exact`, but the flow curve by 0.2% at p = 0.01. This also explains the errors of 1 to 3% in K and n above from exact data.
- With n held and Y0 and K fitted, uniform field on `fe_ludwik_exact`: n = 0.45 leaves 4.1 N RMS (K = 423, flow curve within 1.9%), n = 0.57 leaves 3.1 N (K = 610, 2.2%), n = 0.51 leaves 0.45 N. A load cell with an error of a few N cannot tell them apart.
- Total fields help on this specimen (K 4.8 against 7.4%) but not on `full_data`. Incremental fields have the best condition number, yet not the smallest errors: they pass on more force noise. **The condition number alone does not rank the fields.**
- The larger strains of `full_data` (median p of 0.026 against 0.006 at the end) determine all three about four times better. For a demonstrator, more of the specimen should yield well beyond p = 0.01.
- This says nothing about strain noise, which biases the parameters as well as scattering them.

```sh
cargo test --release --test ludwik study_identifiability -- --ignored --nocapture
cargo test --release --test ludwik study_timings -- --ignored --nocapture
cargo run --release -- fe_ludwik_exact --hardening ludwik --fields total
```
