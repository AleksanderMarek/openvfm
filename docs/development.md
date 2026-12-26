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
```

If you change documentation, check the links as well. This is not a part of CI:

```sh
python3 scripts/docs/check_links.py
```

CI uses Rust 1.100.1 and no data, so the checks on the public dataset are reported as skipped, with a count. It runs `cargo test` once with each kernel which the processor of its machine has, and says which; not every machine has AVX-512.

Compiling takes most of this time, so CI compiles only what it runs. It leaves the example programs out of the tests, because `cargo clippy` already checks that they compile. It also skips the tests if a push changes only Markdown files, the licence or files in `docs/`, `scripts/` and `reference/`, which cannot affect them.

To test another kernel on your own computer:

```sh
VFM_BACKEND=portable cargo test --release            # or avx2, avx512
```

The tests which run CalculiX, those of `scripts/dic` and `python`, and the checks on the public dataset run only by hand: "CalculiX, DIC, Python and public dataset" under Actions, "Run workflow" ([`manual.yml`](../.github/workflows/manual.yml)). CI sets no limits on speed.
