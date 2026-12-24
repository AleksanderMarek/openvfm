# The package for Python

2026-12-24, issue 32. PyO3 0.30.1, rust-numpy 0.30.0, maturin 1.17, NumPy 2.5.5, on the 32-thread workstation. rust-numpy 0.30 accepts ndarray 0.15 to 0.17, so ndarray stays at 0.15.6.

## The same parameters as the command line

| Data | Compared | Result |
|---|---|---|
| `fe_ludwik`, `fe_ludwik_exact`, uniform and total fields, three starts each | parameters, SSR and evaluations in `fits.csv` | identical to the last bit, with each of AVX-512, AVX2 and portable forced by `VFM_BACKEND` |
| stereo DIC, `data/fe_convergence/demonstrator_full/dic/noise1`, uniform and total fields, three starts each | the same, and F, areas and stress at every point | identical to the last bit |
| `hill_dn`, pulls 45 and 30+45+60, total and uniform fields, best of 8 starts | `hill_fe -- fit`, as printed | same digits |
| `yld2000_dn`, pulls 45 and 30+45+60, total fields, best of 8 starts | `yld2000_fe -- control`, stored values | 9.5e-7 relative at 45, identical at 30+45+60 |

- The stereo data were run five ways: the defaults; quadratic with `--ends 8 --modes auto --bending remove:4`; Gaussian; by-edge of width 2.2 with bending kept; and the MATLAB window with a trim and small strain.
- The starts for Yld2000-2D were computed again in Python, which may explain the difference of 9.5e-7; the tolerance of the fit is 1e-6.
- The datasets which were not on the workstation were compared on the laptop, below.

### On the laptop, all datasets

2026-12-24, i5-1135G7, 4 threads, Python 3.14.2: `uv run --project python python/against_command_line.py`, no dataset missing.

| Data | Compared | Result |
|---|---|---|
| `exact_linear`, `full_data`, `full_data_displacement`, `image_clean`, `image_noise1pc`, `fe_hole_notches`, `fe_hole_notches_exact`, `fe_ludwik`, `fe_ludwik_exact`; uniform and total fields, three starts each | parameters, SSR and evaluations in `fits.csv` | all 54 fits identical to the last bit |
| `dn45`, Hill48 with Ludwik hardening; uniform, total and incremental fields, first start | `examples/hill48.rs -- real 1`, as printed | same digits |

## Time added

`uv run --project python python python/against_command_line.py --times fe_ludwik`, 4 threads, five runs of the command line and of Python in turn, 20 repeats in each, first start. **Rough: other work kept 25 to 30 threads busy.** Minimum / median in ms.

| Step | Command line | Python |
|---|---|---|
| F and areas, from arrays in memory | 9.91 / 12.13 | 8.40 / 10.80 |
| prepare | 14.56 / 25.79 | 6.92 / 8.79 |
| fit, uniform | 59.96 / 67.31 | 61.08 / 67.01 |
| fit, total | 138.53 / 158.67 | 149.22 / 171.68 |
| F to NumPy | | 2.55 / 3.10 |
| prepare from F in NumPy instead | | 9.44 / 11.54 |
| stress to NumPy, with its computation | | 6.70 / 15.01 |

- **The bindings add no time which shows above the noise of this machine.** Copying the displacements in is part of the 8.40 ms; a copy of both arrays in NumPy alone takes 2.0 ms. Taking F out and preparing from it costs about 5 ms more than staying inside.
- A fit with total fields includes the virtual mesh here, which the command line lists apart (5.6 to 6.1 ms). A second fit of the same problem keeps it: 143.6 / 153.2 ms, against 143.8 / 161.8 and 148.2 / 155.7 for the command line just before.
- One evaluation with residuals and Jacobian takes 3.4 / 3.7 ms. A call which only reports wrong parameters takes 3 / 9 µs, the cost of the way to the threads and back.
- The command line may prepare more slowly because its memory is fresh; this was not looked into.

### On the laptop

`--times full_data_displacement`, 4 threads, otherwise as above; load average 3 to 4 from this and other work. Minimum / median in ms.

| Step | Command line | Python |
|---|---|---|
| F and areas, from arrays in memory | 12.18 / 14.91 | 11.41 / 13.81 |
| prepare | 13.52 / 18.96 | 7.91 / 9.41 |
| fit, uniform | 6.29 / 7.25 | 7.26 / 8.97 |
| fit, total | 44.37 / 50.76 | 58.25 / 66.84 |
| F to NumPy | | 4.37 / 5.25 |
| prepare from F in NumPy instead | | 12.04 / 13.89 |
| stress to NumPy, with its computation | | 7.23 / 8.73 |

- The fit with total fields includes the virtual mesh in Python only. The command line lists it apart: 9.09 / 9.36 ms in a separate run. That leaves about 5 ms, or 9%, by the minimum.
- The uniform fit takes 1.0 ms longer from Python by the minimum. The causes of these two differences were not looked into; displacements to uniform parameters is no slower in total, as preparing is faster.

## The wheel

One file for x86-64 Linux (glibc 2.35, that of the building machine) and Python 3.12 and later: 5.7 MB, 19 MB unpacked. It has all three kernels and picks one at run time. A build takes 2.2 to 2.7 minutes, and so does every change of the solver: the interface compiles the kernels for all 24 combinations of criterion, exponent and hardening law.

## Panics

A panic in Rust reaches Python through PyO3 as `PanicException`, which `except Exception` does not catch. The package turns it into a `RuntimeError` with its message; tried with `VFM_BACKEND=foo`. Rust still prints the message to standard error.
