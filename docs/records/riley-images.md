## Images by Riley, and camera noise

2026-12-23, issue 19, `scripts/dic`. Riley (`pyvale.render`, pyvale 2026.11.2) draws FE meshes with a speckle pattern (`speckle`, 5 pixels, grey levels 40 and 200). **It is accurate enough to identify Y0 and H from**: on the notched specimen its images give the parameters of the exact displacements within 0.1 MPa in Y0 and 0.4 MPa in H for uniform and total fields. What remains comes from the plane fit, and with tight notches from DIC.

### Known displacements

`known_displacements.py [--sweep]`: a rectangle, 2379 points, shifted along both axes or stretched. "Exact" images integrate the same pattern over every pixel directly, with 64 points per pixel and axis, so their errors are those of DIC. Bias x, y and standard deviation over the points, in pixels, for the default settings:

| Case | Riley: bias | scatter | Exact: bias | scatter |
|---|---|---|---|---|
| shift 0.1 | +0.0002, +0.0003 | 0.0013 | +0.0002, +0.0002 | 0.0015 |
| shift 0.3 | +0.0005, +0.0006 | 0.0014 | +0.0003, +0.0004 | 0.0016 |
| shift 0.5 | +0.0000, -0.0000 | 0.0013 | +0.0000, -0.0000 | 0.0015 |
| shift 0.7 | -0.0005, -0.0005 | 0.0014 | -0.0002, -0.0003 | 0.0016 |
| shift 0.9 | -0.0003, -0.0003 | 0.0013 | -0.0001, -0.0001 | 0.0014 |
| shift 1.0 | 0.0000, 0.0000 | 0.0000 | 0.0000, 0.0000 | 0.0000 |
| stretch 1% along x, -0.3% y | +0.0000, -0.0001 | 0.0017 | +0.0000, -0.0000 | 0.0019 |
| stretch 5% along x, -1.5% y | +0.0001, -0.0002 | 0.0052 | +0.0001, -0.0002 | 0.0052 |

Settings of Riley: texels of the pattern and samples per pixel, each along one side. Largest bias and RMS scatter over shifts of 0.1 to 0.9:

| Blur, pixels | Texels | Samples | Grey levels, RMS error | Riley: bias | scatter | Exact: bias | scatter |
|---|---|---|---|---|---|---|---|
| 0 | 2 | 2 | 1.91 | 0.0012 | 0.0060 | 0.0004 | 0.0048 |
| 0 | 2 | 4 | 0.42 | 0.0010 | 0.0050 | 0.0004 | 0.0048 |
| 0 | 4 | 2 | 4.89 | 0.0021 | 0.0347 | 0.0003 | 0.0052 |
| 0 | 4 | 4 | 0.54 | 0.0005 | 0.0056 | 0.0003 | 0.0052 |
| 0.5 | 1 | 4 | 0.17 | 0.0007 | 0.0015 | 0.0010 | 0.0013 |
| 0.5 | 2 | 2 | 0.71 | 0.0012 | 0.0014 | 0.0004 | 0.0016 |
| **0.5** | **2** | **4** | **0.17** | **0.0006** | **0.0013** | **0.0004** | **0.0016** |
| 0.5 | 2 | 8 | 0.04 | 0.0005 | 0.0013 | 0.0004 | 0.0016 |
| 0.5 | 3 | 2 | 1.59 | 0.0011 | 0.0157 | 0.0005 | 0.0014 |
| 0.5 | 3 | 4 | 0.17 | 0.0005 | 0.0014 | 0.0005 | 0.0014 |

- Fewer samples than texels make the result noisy, by up to 25 times. More than 4 samples gain nothing.
- Without blur the scatter triples on exact images too: sharp speckles alias in the pixels. That is a property of such a camera, not a fault of Riley.

### Notched specimen, without noise

The model, position, size (2452 x 2056), points and DIC settings of the MatchID images, 50 load steps, but another pattern. Displacements against the FE model, interpolated within its elements as Riley does, in pixels, all steps:

| Images | Component | Interior bias | RMS | Max | Edge RMS | Max |
|---|---|---|---|---|---|---|
| Riley | Ux | -0.00003 | 0.0022 | 0.036 | 0.0055 | 0.094 |
| | Uy | -0.00001 | 0.0020 | 0.035 | 0.0072 | 0.112 |
| MatchID, clean | Ux | -0.00001 | 0.0039 | 0.062 | 0.027 | 0.41 |
| | Uy | -0.00010 | 0.0037 | 0.052 | 0.024 | 0.38 |

The smooth interpolation between nodes used so far for this model (`fe_displacements.py`) differs from that within elements by 0.0019 (Ux) and 0.0041 (Uy) pixels RMS, twice the error of DIC here. The MatchID images agree better with the latter too (0.0037 against 0.0054 in Uy).

Y0 / H in MPa, E = 200500, large deformation, default plane fit, `--trim 1:108,1:206` as for the MatchID datasets. Truth 210 / 1600:

| Displacements | Uniform | Total | Incremental |
|---|---|---|---|
| FE, within elements | 209.01 / 1611.2 | 209.32 / 1609.8 | 209.33 / 1612.7 |
| FE, smooth interpolation | 209.24 / 1608.2 | 209.45 / 1605.2 | 209.43 / 1608.1 |
| **Riley and pyvale** | **209.01 / 1611.6** | **209.34 / 1609.5** | **209.37 / 1603.4** |
| `image_clean` | 209.55 / 1584.0 | 209.10 / 1620.1 | 209.01 / 1599.5 |
| `full_data_displacement` | 209.45 / 1589.2 | 209.12 / 1617.9 | 209.48 / 1597.9 |

So the 24 MPa which the clean MatchID images lose in H with the uniform field do not come from the correlation with pyvale. Their pattern, lower contrast, or the way MatchID deforms images are left as causes; this was not separated.

### Camera noise

Variance a + b x grey level, a = 0.065, b = 0.0255, **assumed** (10000 electrons at 255, 10 electrons of read noise), before rounding and clipping. On the reference image, 20 draws, measured against a + b x grey level + 1/12 from rounding: 1.168 and 1.168 at 40, 2.728 and 2.736 at 101, 4.037 and 4.034 at 152, 5.247 and 5.248 at 200; mean error at most 0.002. Black background is clipped at 0, so its mean rises by 0.025.

Noise of the displacements (set 1 minus clean, interior): 0.0088 (Ux) and 0.0089 (Uy) pixels RMS, equal parts from the reference and the deformed image. The independent noise on the MatchID images gave 0.017 and 0.015 with similar grey noise; the pattern here has more contrast (standard deviation 67 against 39 grey levels), so **do not take this as the noise of a real test**.

Three sets, each with its own reference and 10 unloaded images:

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

### Second specimen, from CalculiX

`hole-notches`, the commands of `scripts/dic/README.md`, but from an existing solution with 8 increments per load step instead of 4. 18544 points, 0.02027 mm per pixel, 1265 x 1169 pixels. Against the exact displacements, interior: 0.0018 (Ux) and 0.0017 (Uy) pixels RMS; edge points: 0.011 and 0.010, at most 0.14.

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

### Time

6 threads. Another job ran on the machine for part of the runs.

| | 2452 x 2056 | 1265 x 1169 |
|---|---|---|
| Pattern, once | 10.5 s | 3.7 s |
| Riley, per image | 2.5 s | 1.2 s |
| DIC, per load step, clean / noise | 2.3 / 2.4 s | 1.1 / 1.2 s |

The 51 images take 450 MB. In the rectangle test, a blur of 0.8 pixels takes 0.2 s per image with 4 samples, 1.1 with 6 and 17 with 8.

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
