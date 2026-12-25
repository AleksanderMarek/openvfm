# Images by Riley, and camera noise

2026-12-23, issue 19, `scripts/dic`. Riley (`pyvale.render`, pyvale 2026.11.2) draws FE meshes with a speckle pattern (`speckle`, 5 pixels, grey levels 40 and 200). **It is accurate enough to identify Y0 and H from**: on the notched specimen its images give the parameters of the exact displacements within 0.1 MPa in Y0 and 0.4 MPa in H for uniform and total fields. What remains comes from the plane fit, and with tight notches from DIC.

## Known displacements

`known_displacements.py [--sweep]`: a rectangle, 2379 points, shifted along both axes or stretched. "Exact" images integrate the same pattern over every pixel directly, so their errors are those of DIC. With the default settings the bias of Riley is at most 0.0006 pixels and its scatter 0.0013 to 0.0014 for shifts (exact: 0.0004 and 0.0014 to 0.0016), 0.0052 for both at 5% stretch.

Settings of Riley: texels of the pattern and samples per pixel, each along one side. Largest bias and RMS scatter over shifts of 0.1 to 0.9:

| Blur, pixels | Texels | Samples | Grey levels, RMS error | Riley: bias | scatter | Exact: bias | scatter |
|---|---|---|---|---|---|---|---|
| 0 | 2 | 4 | 0.42 | 0.0010 | 0.0050 | 0.0004 | 0.0048 |
| 0 | 4 | 2 | 4.89 | 0.0021 | 0.0347 | 0.0003 | 0.0052 |
| 0.5 | 2 | 2 | 0.71 | 0.0012 | 0.0014 | 0.0004 | 0.0016 |
| **0.5** | **2** | **4** | **0.17** | **0.0006** | **0.0013** | **0.0004** | **0.0016** |
| 0.5 | 3 | 2 | 1.59 | 0.0011 | 0.0157 | 0.0005 | 0.0014 |
| 0.5 | 3 | 4 | 0.17 | 0.0005 | 0.0014 | 0.0005 | 0.0014 |

- Fewer samples than texels make the result noisy, by up to 25 times. More than 4 samples gain nothing.
- Without blur the scatter triples on exact images too: sharp speckles alias in the pixels. That is a property of such a camera, not a fault of Riley.

## Notched specimen, without noise

The model, position, size (2452 x 2056), points and DIC settings of the MatchID images, 50 load steps, but another pattern. Against the FE model the interior RMS is 0.0022 (Ux) and 0.0020 (Uy) pixels, at edges 0.0055 and 0.0072; for the clean MatchID images 0.0039 and 0.0037, at edges 0.027 and 0.024. Displacements of the FE model are interpolated within its elements here; the smooth interpolation of `fe_displacements.py` differs by up to 0.0041 pixels RMS, twice the error of DIC.

Y0 / H in MPa, E = 200500, large deformation, default plane fit, `--trim 1:108,1:206` as for the MatchID datasets. Truth 210 / 1600:

| Displacements | Uniform | Total | Incremental |
|---|---|---|---|
| FE, within elements | 209.01 / 1611.2 | 209.32 / 1609.8 | 209.33 / 1612.7 |
| FE, smooth interpolation | 209.24 / 1608.2 | 209.45 / 1605.2 | 209.43 / 1608.1 |
| **Riley and pyvale** | **209.01 / 1611.6** | **209.34 / 1609.5** | **209.37 / 1603.4** |
| `image_clean` | 209.55 / 1584.0 | 209.10 / 1620.1 | 209.01 / 1599.5 |
| `full_data_displacement` | 209.45 / 1589.2 | 209.12 / 1617.9 | 209.48 / 1597.9 |

**Not explained**: the clean MatchID images lose 24 MPa in H with the uniform field, and it is not the correlation with pyvale. Their pattern, lower contrast, or the way MatchID deforms images are left as causes.

## Camera noise

Variance a + b x grey level, a = 0.065, b = 0.0255, **assumed**, before rounding and clipping; `camera.py` reproduces it within 0.3% (20 draws). Displacements then scatter by 0.0088 (Ux) and 0.0089 (Uy) pixels RMS, equal parts from the reference and the deformed image. The measured noise of real cameras is [larger](realistic-images.md#camera-noise-without-vibration), so **do not take this as the noise of a real test**.

Three sets, each with its own reference and 10 unloaded images, Y0 / H:

| Set | Uniform | Total | Incremental |
|---|---|---|---|
| 1 | 209.28 / 1608.9 | 209.52 / 1607.5 | 209.60 / 1591.4 |
| 2 | 209.43 / 1600.2 | 209.59 / 1604.0 | 210.10 / 1560.4 |
| 3 | 209.33 / 1602.6 | 209.56 / 1605.1 | 209.82 / 1577.6 |
| **Mean** | **209.35 / 1603.9** | **209.56 / 1605.5** | **209.84 / 1576.5** |
| 1, less unloaded | 209.34 / 1604.8 | 209.55 / 1606.4 | 209.72 / 1584.6 |
| 2, less unloaded | 209.37 / 1603.2 | 209.56 / 1605.7 | 209.81 / 1576.5 |
| 3, less unloaded | 209.33 / 1604.7 | 209.54 / 1606.2 | 209.64 / 1587.9 |
| **Mean** | **209.34 / 1604.2** | **209.55 / 1606.1** | **209.72 / 1583.0** |

- This noise lowers H by 8, 4 and 27 MPa for uniform, total and incremental fields. Uniform and total fields come closer to the truth only because the noise cancels part of the bias of the fit.
- Unloaded images hardly change the mean but narrow the spread between sets, for the uniform field from 8.7 to 1.6 MPa in H.

## Second specimen, from CalculiX

`hole-notches`, 18544 points, 0.02027 mm per pixel. Against the exact displacements, interior: 0.0018 (Ux) and 0.0017 (Uy) pixels RMS; edge points: 0.011 and 0.010, at most 0.14.

| Displacements | Uniform | Total | Incremental |
|---|---|---|---|
| Exact, default width 2.65 | 203.63 / 1669.4 | 203.91 / 1688.6 | 203.11 / 1746.7 |
| Images | 204.31 / 1633.1 | 204.10 / 1683.1 | 203.22 / 1742.0 |
| Images with noise | 205.35 / 1608.0 | 204.81 / 1663.0 | 203.49 / 1724.1 |
| Images with noise, less unloaded | 205.07 / 1615.7 | 204.71 / 1666.2 | 203.52 / 1721.8 |
| Exact, width 1.5 | 207.67 / 1614.7 | 207.58 / 1619.1 | 207.22 / 1640.3 |
| Images, width 1.5 | 210.25 / 1498.9 | 208.81 / 1585.2 | 204.22 / 1801.9 |
| Images with noise, width 1.5 | 220.36 / 1159.0 | 217.18 / 1312.5 | 212.29 / 1438.6 |

The chain works, but the -3% in Y0 of the plane fit at tight notches remains, and a narrower fit does not help: even without noise the errors of DIC then dominate. Here DIC alone moves H by -36 MPa with the uniform field, at the default width.

## Time

6 threads, another job running for part of it: Riley 2.5 s per image of 2452 x 2056 pixels and 1.2 s of 1265 x 1169, DIC 2.3 and 1.1 s per load step, the pattern 10.5 and 3.7 s once. 51 large images take 450 MB.

Commands, with the MatchID project in `<model>`:

```sh
uv run --project scripts/dic scripts/dic/images.py --matchid <model> \
    --like data/full_data_displacement --output data/riley_images --threads 6
uv run --project scripts/dic scripts/dic/correlate.py --images data/riley_images \
    --job <Job.m2inp> --like data/riley_images/exact --output data/riley_noise1 \
    --noise 0.065 0.0255 1 --unloaded 10 data/riley_noise1_unloaded --threads 6
uv run --project scripts/dic scripts/dic/compare.py data/riley_clean data/riley_images/exact
cargo run --release -- data/riley_noise1 --unloaded data/riley_noise1_unloaded \
    --thickness 1.5 --youngs-modulus 200500 --poisson-ratio 0.3 --trim 1:108,1:206
```
