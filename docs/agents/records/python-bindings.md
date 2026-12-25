# The package for Python

2026-12-24, issue 32. PyO3 0.30.1, rust-numpy 0.30.0, maturin 1.17, NumPy 2.5.5. rust-numpy 0.30 accepts ndarray 0.15 to 0.17, so ndarray stays at 0.15.6.

## The same parameters as the command line

`uv run --project python python/against_command_line.py`, i5-1135G7, 4 threads, no dataset missing.

| Data | Compared | Result |
|---|---|---|
| `exact_linear`, `full_data`, `full_data_displacement`, `image_clean`, `image_noise1pc`, `fe_hole_notches`, `fe_hole_notches_exact`, `fe_ludwik`, `fe_ludwik_exact`; uniform and total fields, three starts each | parameters, SSR and evaluations in `fits.csv` | all 54 fits identical to the last bit |
| `dn45`, Hill48 with Ludwik hardening; uniform, total and incremental fields, first start | `examples/hill48.rs -- real 1`, as printed | same digits |
| stereo DIC, `data/fe_convergence/demonstrator_full/dic/noise1`, uniform and total fields, three starts each | the same, and F, areas and stress at every point | identical to the last bit |
| `hill_dn`, pulls 45 and 30+45+60, total and uniform fields, best of 8 starts | `hill_fe -- fit`, as printed | same digits |
| `yld2000_dn`, pulls 45 and 30+45+60, total fields, best of 8 starts | `yld2000_fe -- control`, stored values | 9.5e-7 relative at 45, identical at 30+45+60 |

- The last three were compared on the workstation. The stereo data were run five ways: the defaults; quadratic with `--ends 8 --modes auto --bending remove:4`; Gaussian; by-edge of width 2.2 with bending kept; the MATLAB window with a trim and small strain.
- `fe_ludwik` and `fe_ludwik_exact` are also identical with each of AVX-512, AVX2 and portable forced by `VFM_BACKEND`.
- The starts for Yld2000-2D were computed again in Python, which may explain 9.5e-7; the tolerance of the fit is 1e-6.

## Time added

`--times full_data_displacement`, laptop, 4 threads, five runs of the command line and of Python in turn, 20 repeats in each, first start, load average 3 to 4 from other work. Minimum / median in ms.

| Step | Command line | Python |
|---|---|---|
| F and areas, from arrays in memory | 9.91 / 12.13 | 8.40 / 10.80 |
| prepare | 14.56 / 25.79 | 6.92 / 8.79 |
| fit, uniform | 59.96 / 67.31 | 61.08 / 67.01 |
| fit, total | 138.53 / 158.67 | 149.22 / 171.68 |
| F to NumPy | | 2.55 / 3.10 |
| prepare from F in NumPy instead | | 9.44 / 11.54 |
| stress to NumPy, with its computation | | 6.70 / 15.01 |

- The fit with total fields includes the virtual mesh in Python only (9.09 / 9.36 ms in a separate run). That leaves about 5 ms, or 9%. The uniform fit takes 1.0 ms longer. Neither was looked into; displacements to uniform parameters is no slower in total, as preparing is faster.
- On the workstation, with other work on 25 to 30 threads, the bindings added no time above the noise.
- One evaluation with residuals and Jacobian takes 3.4 / 3.7 ms (`fe_ludwik`, workstation).

## The wheel, and panics

- One file for x86-64 Linux (glibc 2.35) and Python 3.12 and later: 5.7 MB, 19 MB unpacked, with all three kernels, one picked at run time. A build takes 2.2 to 2.7 minutes, and so does every change of the solver: it compiles 24 combinations of criterion, exponent and hardening law.
- A panic in Rust would reach Python as `PanicException`, which `except Exception` does not catch. The package turns it into a `RuntimeError`.
