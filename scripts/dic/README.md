# Displacements from images

2D DIC with [pyvale](https://github.com/Computer-Aided-Validation-Laboratory/pyvale) 2026.11.2 (MIT licence, C++ core), driven by the settings of a MatchID job file. Every script explains its options with `--help`; run them with `uv run --project scripts/dic scripts/dic/<script>`.

- `correlate.py`: images to `Ux/`, `Uy/` in the layout of `data/full_data_displacement`. `--noise` adds independent noise to the images first.
- `fe_displacements.py`: the exact displacements of the FE model which deformed the images, on the same points.
- `compare.py`: difference of two sets, in pixels.

`docs/perf-log.md` has the comparison with MatchID and the FE model. pyvale brings about 2.7 GB of dependencies.
