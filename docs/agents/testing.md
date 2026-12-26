# Software tests

> For agents. People: see [the page on development](../development.md).

The conditions which a speedup must meet are in `AGENTS.md`, "Correctness gate". "The user" is the author of the project.

- **The core keeps few software tests** (the user's rule): small ones for reading data and settings, and one short fit for each yield criterion on the made-up specimen. No matrix of models and options. Full-scale checks of a model belong to `studies/`.
- **Tests use the public dataset or data made in code, nothing else** (the user's rule). For most tests use `common::Specimen` (`tests/common/mod.rs`), a notched specimen made from a formula, or a small fixture. All of `tests/fixtures` stays below 300 KB, and expected values come from an independent version, never from the Rust output. No comparison with MATLAB or the 2020 reports: known ground truth instead.
- **Checks on the public dataset** go in `tests/public.rs`, through its `checks!` list, which skips and counts them without data. Exact strain has a limit against the truth, with its reason in a comment; noisy data are compared only with our published numbers. `VFM_REQUIRE_DATA=1` makes missing data an error: use it, or a skip can pass for a success. `docs/yld2000-demonstration.md` is the page of the dataset, `scripts/dataset/demonstration.py` draws the figure. The dataset has its own version; never change a published one. Every measured value goes through `record`, before the assertion, under a name which appears once: with `VFM_MEASURED=<file>` they are written as CSV, and the job `public` of CI shows what changed since `master`.
