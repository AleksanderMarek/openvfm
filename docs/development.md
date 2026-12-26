# Development

How to test a change of the code, and what GitHub checks. The structure of the program is in [Architecture](architecture.md).

## Tests

```sh
cargo test --release
```

The tests use two sources of data: the public dataset, which everybody can download, and small specimens which are made in code. No test needs any other data.

### The public dataset

The [public dataset](../scripts/dataset/dataset.md) holds simulated tension tests of steel sheets, whose material parameters we know. The download is about 200 MB. The first command downloads it into `data/`, and the second one runs the checks of [`tests/public.rs`](../tests/public.rs):

```sh
python3 scripts/dataset/download.py
VFM_REQUIRE_DATA=1 cargo test --release --test public
```

There are three kinds of checks:

- **Comparison with something independent.** The fast code must agree with a slow and simple version of the same equations, with the stress of the FE model, and with a Python version of the sensitivity-based virtual fields.
- **Exact strain against the true parameters.** The strain comes from the FE model, without measurement errors. With the uniform virtual field, the program must find the true flow curve within 0.2%. A comment in the code gives the reason for each limit.
- **Noisy data against our published numbers.** The strain comes from simulated images with noise, so the result has an error for which we set no limit. The program must give the same numbers as those which we published. This shows that the program works as it did, and not that the result is accurate.

Without the dataset, `cargo test` skips these checks. It counts them as passed, but it prints the name of each skipped check. The variable `VFM_REQUIRE_DATA=1` makes a missing dataset an error.

### Specimens made in code

All other tests need no download. Most of them use a small notched specimen, which a formula in `tests/common/mod.rs` describes. This specimen yields, unloads, shears and turns. Some tests compare with results which independent Python and Fortran programs wrote into small files in `tests/fixtures`.

## Measured values

Each check of `tests/public.rs` has a limit. A limit catches only a large change: an error can double and stay below its limit. CI therefore also reports the values which the checks measured, such as the errors of the flow curve and the stresses of the Yld2000-2D material.

**On GitHub**, open a run of the workflow "CI" under Actions. Its summary page has a table below the list of jobs. Each row has the value of this run, the value of the last successful run on `master`, and the limit of the check. The last column marks what is different:

| Mark | Meaning |
|---|---|
| changed | The value moved by more than 1% of what the check allows. A fitted parameter has no limit, and is marked from a change of 0.001%. |
| new, gone | Only one of the two runs has the value. |
| outside the limit | The check fails. |

A mark does not fail the run. To find the push which changed a value, go back through the runs on `master` until the mark appears.

The same values are in the artifact `measured`, at the bottom of the summary page: a CSV file, and a second one with the commit, the version of Rust and the kernel. GitHub deletes an artifact after some time, usually 90 days. The table then has nothing to compare with, and says so.

**On your own computer**, the variable `VFM_MEASURED` names the file for the values. A [script](../.github/scripts/measured_table.py) makes the table, from one file or from two to compare:

```sh
VFM_BACKEND=avx2 VFM_MEASURED=before.csv VFM_REQUIRE_DATA=1 cargo test --release --test public
# change the code
VFM_BACKEND=avx2 VFM_MEASURED=after.csv VFM_REQUIRE_DATA=1 cargo test --release --test public
python3 .github/scripts/measured_table.py after.csv before.csv
```

CI uses the AVX2 kernel for these values, so that runs on different machines can be compared. `VFM_BACKEND=avx2` gives your own values the same kernel.

## CI

GitHub Actions runs these on every push and pull request, one job each ([`ci.yml`](../.github/workflows/ci.yml)). Run them from the root before pushing:

```sh
cargo fmt --check
cargo clippy --all-targets -- -D warnings
cargo test --release --no-fail-fast
cargo +1.89 check --all-targets                      # the oldest Rust which is supported
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps
uv run --project scripts/fe --with pytest pytest -rs scripts/fe    # without CCX
uvx ruff@0.17.8 check
python3 -m unittest discover -s .github/scripts      # the script of the table
VFM_REQUIRE_DATA=1 cargo test --release --test public    # needs the public dataset
```

If you change documentation, check the links as well. This is not a part of CI:

```sh
python3 scripts/docs/check_links.py
```

CI uses Rust 1.100.1. One job downloads the public dataset, runs its checks and makes the table of the [measured values](#measured-values). It keeps the dataset in the cache of GitHub, so that each version is downloaded only rarely. The other jobs have no data, so their `cargo test` reports these checks as skipped, with a count.

The job for the tests runs `cargo test` once with each kernel which the processor of its machine has, and says which; not every machine has AVX-512.

Compiling takes most of this time, so CI compiles only what it runs. It leaves the example programs out of the tests, because `cargo clippy` already checks that they compile. It also skips the tests if a push changes only Markdown files, the licence or files in `docs/`, `scripts/` and `reference/`, which cannot affect them. The checks on the public dataset follow the same rule, and also run if the script which downloads the dataset changed.

To test another kernel on your own computer:

```sh
VFM_BACKEND=portable cargo test --release            # or avx2, avx512
```

The tests which run CalculiX and those of `scripts/dic` and `python` run only by hand: "CalculiX, DIC and Python" under Actions, "Run workflow" ([`manual.yml`](../.github/workflows/manual.yml)). CI sets no limits on speed.
