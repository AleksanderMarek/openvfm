## Rust 1.100.1 in place of 1.91.1, 2026-12-24

Issue 35. Both toolchains built into their own target folders and run in alternation on an otherwise idle machine, the order reversed in every second round: `vfm_rust <dataset> --fields <uniform|total> --threads <1|8>`, default formulation. A time below is the sum over the three starting points of the minimum (of the median) of one run; the minimum is over rounds, the median is that of the rounds. All in ms.

```sh
CARGO_TARGET_DIR=<old> cargo +1.91.1 build --release
CARGO_TARGET_DIR=<new> cargo +1.100.1 build --release
<old or new>/release/vfm_rust full_data --fields total --threads 1 --repeats 20
```

The compiler alone (same source and `Cargo.lock`, 6 rounds of 20 repeats), minimum / median:

| Dataset, fields | Threads | 1.91.1 | 1.100.1 |
|---|---|---|---|
| `exact_linear`, uniform | 1 | 58.2 / 68.8 | 58.9 / 68.4 |
| `exact_linear`, uniform | 8 | 14.3 / 16.3 | 14.3 / 16.4 |
| `exact_linear`, total | 1 | 275.8 / 327.3 | 281.1 / 330.6 |
| `exact_linear`, total | 8 | 88.6 / 98.0 | 91.0 / 97.2 |
| `full_data`, uniform | 1 | 91.0 / 106.5 | 90.1 / 106.2 |
| `full_data`, uniform | 8 | 22.9 / 28.2 | 22.1 / 27.8 |
| `full_data`, total | 1 | 483.5 / 492.6 | 500.5 / 512.1 |
| `full_data`, total | 8 | 155.5 / 198.0 | 159.3 / 199.1 |

After the lint fixes and `cargo update` (5 rounds of 10 repeats), with the spread of the minimum over the rounds and the median over rounds of new / old within a round:

| Dataset, fields | Threads | Before: 1.91.1 | After: 1.100.1 | New / old in a round |
|---|---|---|---|---|
| `exact_linear`, uniform | 1 | 57.7 to 63.5 | 58.4 to 62.4 | +1.2% |
| `exact_linear`, uniform | 8 | 15.6 to 16.4 | 15.1 to 16.4 | -1.5% |
| `exact_linear`, total | 1 | 276.0 to 295.7 | 282.5 to 300.0 | +0.3% |
| `exact_linear`, total | 8 | 92.7 to 96.9 | 93.9 to 97.8 | +0.9% |
| `full_data`, uniform | 1 | 89.5 to 95.8 | 90.6 to 95.1 | +1.2% |
| `full_data`, uniform | 8 | 23.6 to 26.7 | 23.1 to 24.2 | -3.0% |
| `full_data`, total | 1 | 482.4 to 522.7 | 508.0 to 531.4 | +3.4% |
| `full_data`, total | 8 | 162.2 to 189.0 | 161.9 to 196.5 | +2.1% |

- **One case is slower: total fields on `full_data` on 1 thread, by 3.4%** (in all 6 rounds of the first comparison and all 5 of the second). On 8 threads the difference is inside the spread, and so is everything else.
- It is the compiler: the first table has one source and one set of packages. By parts (a temporary copy of `bench_fast`, 1 thread, 3 rounds, minimum), only the update of the sensitivity fields in large deformation differs, 27.6 with 1.91.1 and 28.6 with 1.100.1; stress, evaluation, virtual mesh and the small-strain update are equal. That is less than the whole difference, about 3 ms per update in the identification. Why the new code is slower is not known: `perf` is not permitted on this machine.
- **Results.** The compiler changes nothing: every value in `fits.csv` is the same to the last bit, and the lint fixes (`as_chunks`, `step_by`, `chunks`) change nothing either. nalgebra 0.34.2 changes the last digits with sensitivity fields: at most 2e-11 in Y0, 1e-10 in H and 1.5e-7 in SSR, relative. Uniform fields are the same to the last bit, and the printed values and the regression values of `AGENTS.md` are unchanged.
- **Packages.** `csv` was not used and is removed. Updated: nalgebra 0.34.1 to 0.34.2, matrixmultiply 0.3.10 to 0.3.11, libm 0.2.15 to 0.2.16, and autocfg, bytemuck, cfg-if, num-bigint, num-integer, proc-macro2, quote, semver, syn, typenum, unicode-ident. ndarray stays at 0.15 and nalgebra at 0.34.
- 194 tests pass with each toolchain (7 ignored, of which the two comparisons with the scalar reference on whole datasets were run and pass with 1.100.1). The minimum stays 1.89; `as_chunks` needs 1.88.
