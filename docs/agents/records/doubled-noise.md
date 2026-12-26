# Yld2000-2D with twice the camera noise

2026-12-26. The author's question: how well are the three Yld2000-2D tests of the public dataset identified if the noise of the displacements is 0.02 pixels instead of 0.01?

## Expectations, before the first fit at the new noise

Known at this time: the published fit (reproduced, all printed digits), the fits from exact F and exact displacements in [sensitivity-fields.md](sensitivity-fields.md), and a trial of three load steps at 45 degrees: 0.0182, 0.0182, 0.102 pixels (U, V, W, image pairs at rest, best plane removed) against 0.0092, 0.0092, 0.052 with the published noise. Loaded images: 0.019 and 0.020 against 0.011 and 0.012.

Five seed sets are planned: seeds 2, 3, 4 at 30, 45, 60 degrees, and 10 more for each next set. The largest and RMS errors are over 0 to 90 degrees.

| Quantity | Expected with doubled noise | Why |
|---|---|---|
| Noise of F inside, 1e-6 | 90 to 100 (published 47 to 50) | the fit is linear in the displacements |
| Noise of F near edges, 1e-6 | 135 to 190 (69 to 96) | the same |
| r at 0 degrees | 1.75 to 1.90 (1.84) | the strain fit makes it low, and noise hardly changed it |
| Yield stress at 90 degrees | 1.3 to 2.8% low (0.4%) | set 1 was 0.8% lower than exact displacements; a bias from noise grows with the noise to a power between 1 and 2 |
| Equibiaxial stress | 2 to 4% low (0.75%) | the same: 1.1% lower in set 1 |
| Flow curve, RMS | 0.5 to 1.5% | the same |
| Points elastic right after a plastic step | 2 to 5% (0.35%) | noise of the strain increment against its size |
| Residual of the uniform field | 0.3 to 0.45% (0.28 to 0.35) | mostly vibration, which stays |
| Scatter between seed sets | up to 1.5 times the published one | mostly vibration, which stays |
| Starts | all converge to one material, up to twice the evaluations | |
| Sigma 4 instead of 2.65 | r at 0 degrees twice as wrong, 0.15 to 0.2 low; equibiaxial stress better | errors of smoothing grow with sigma squared |
| `--unloading hold` | removes about half of the bias from noise | [elastic-unloading.md](elastic-unloading.md) |

**Added after the fits with both noises, before these runs**: the same five sets with doubled noise and no vibration. The doubled noise had changed the errors much less than expected, also the equibiaxial stress, so vibration, equal at both levels, is suspected. If it is the cause, the scatter falls to less than half and the equibiaxial stress comes within about 0.3% of the fit without noise.
