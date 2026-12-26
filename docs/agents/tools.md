# Tools and references

> For agents. People: see [how to use the program](../usage.md).

## Tools

- `cargo run --release --example view -- <dataset>` writes an HTML page of full-field maps to `target/view/` (options as for identification, see `examples/view.rs`). `src/io/report.rs` collects and stores the values, `examples/view/template.html` draws them.
- **From Python**: `python/` is the package `openvfm` (PyO3, NumPy arrays, no files), a crate which `cargo build` and `cargo test` in the root leave out. Use it for studies with many fits. `python/README.md` has an example, `python/against_command_line.py` checks on the public dataset that it gives the parameters of the command line; when the library changes, run both that and its tests.
- `scripts/stress_states/stress_states.py DATA --criterion ... --parameters ... --output FILE` draws the points of a test on the yield surface, as Fig. 26a of the 2020 paper, and gives the share of plastic work by kind of stress. For displacements or `F/`, measured ones included; stress comes from the solver at the given parameters.

## Reference material

- `reference/papers` lists the papers behind the method (the PDFs are not in git, local copies may be there), with the published DC04 parameters in its `README.md`.
- `reference/matlab` holds the original algorithms (without the Yld2000-2D routine, see its `README.md`): von Mises and Hill48 stress updates, deformation gradient, virtual mesh, sensitivity-based virtual fields, cost function.
