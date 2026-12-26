# Development

How to test a change of the code, and what GitHub checks. The structure of the program is in [Architecture](architecture.md).

## Tests

```sh
cargo test --release
```

Most tests need no data. They use a small notched specimen made from a formula in `tests/common/mod.rs`, which yields, unloads, shears and turns, and small fixtures from independent Python and Fortran versions in `tests/fixtures`.

`tests/published` holds the checks of published numbers, which need the datasets (see [Data](setup.md#data)). Those whose dataset is missing are skipped, with a count and the names of the missing datasets. To make missing data an error instead:

```sh
VFM_REQUIRE_DATA=1 cargo test --release
```

`tests/public.rs` does the same with the [public dataset](../scripts/dataset/dataset.md), which everybody can download:

```sh
python3 scripts/dataset/download.py
VFM_REQUIRE_DATA=1 cargo test --release --test public
```

With exact strain, the program must find the true flow curve within 0.2%. With noisy data, it must give the numbers which we published. The second check shows that the program works as it did, and not that the result is accurate.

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

CI uses Rust 1.100.1 and no data, so the checks of published numbers are reported as skipped, with a count. It runs `cargo test` once with each kernel which the processor of its machine has, and says which; not every machine has AVX-512. To do the same:

```sh
VFM_BACKEND=portable cargo test --release            # or avx2, avx512
```

The tests which run CalculiX, those of `scripts/dic` and `python`, and the checks on the public dataset run only by hand: "CalculiX, DIC, Python and public dataset" under Actions, "Run workflow" ([`manual.yml`](../.github/workflows/manual.yml)). CI sets no limits on speed.
