# Export of MATLAB files

Both scripts write the CSV layout read by the Rust code (described in [`INPUT.md`](../../.claude/skills/datasets/INPUT.md)). The files they read are local only.

| Script | Reads | Writes |
|---|---|---|
| `export_data.py INPUT.mat OUTPUT` | the FE and image datasets, or one file of raw displacements | one dataset |
| `dc04.py SOURCE OUTPUT [NAMES...]` | the author's ten measured deep-notched DC04 tests, dogbone tests and bulge tests | `DN-30-1` to `DN-60-3`, each also as `_displacement`, and `reference/` |

```sh
uv run --project scripts/export_data python scripts/export_data/dc04.py data/dc04_processed data/dc04
uv run --project scripts/export_data --with pytest pytest scripts/export_data
```

What `dc04.py` takes care of:

- Names are those of the paper, by the angle between pull and rolling direction. The material angle of the code is 90 degrees minus that.
- Load steps are numbered from 1 as in Table 7 of the paper. `steps.csv` says which steps the prepared data and Table 7 have, as they agree for four tests only.
- The transverse plastic strain of the dogbones has its elastic part subtracted with the wrong sign in `QS_data_DC04.mat`. The export corrects it, which gives the published r-values.
- It stops if angle, thickness, direction of the axes or force are not as expected.
