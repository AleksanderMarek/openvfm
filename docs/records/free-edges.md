## Free edges: from displacements to F

2026-12-23, issue 37, `examples/edge_study.rs`.

### Protocol, committed before the comparison

- **Development specimen**: the demonstrator (two wide elliptical notches, Ludwik). Data: exact displacements; stereo DIC of realistic images without noise; the same with noise, seeds 1 to 3.
- **Test specimen**, not used to choose or tune anything: hole and two tight notches. Data: exact displacements with linear hardening (`fe_hole_notches`) and with Ludwik (`fe_ludwik`, coarser mesh); new realistic 2D images of the first, without noise and with noise and vibration, seeds 1 to 3. One camera scatters more than two, so its noise is higher than that of the demonstrator.
- **Raised edge noise**: every noisy set once more, with the part of its error which noise makes (noisy minus noise-free DIC, less a plane for each step) multiplied by 1.4 at points within 5 grid points (40 pixels) of a free edge.
- **Measures**: largest relative error of the flow curve from a plastic strain of 0.001 to the 99% quantile at the last step, uniform and total fields, as in the demonstrator. RMS error of ln U at the last step by distance to the free edge. Incremental fields are reported, not judged.
- **Candidates must** (1) have at most half the error of the default on exact displacements, in both fields; (2) have no larger error than the default on the worst seed, in both fields, with the noise as it is and raised; (3) have a spread of seeds at most 1.5 times that of the default.
- **Choice**: of those, the smallest worst case over exact displacements, all seeds, both noises and both fields. Within 0.1% of the best, the simplest wins: an order or a width before a new term, few new constants before many.
- **Test**: the one chosen method and the default on the test specimen, once. It is recommended as default only if it meets (1) with "smaller" instead of "half", and (2). Other methods may be shown there afterwards, marked as such, and do not change the choice.

### Choice, committed before the test

On the demonstrator, by the rule above: **a quadratic of width 2.65, with 1.5 times that width at points which lack a neighbour along an axis**. Worst case 0.76%, against 1.98% for the default. Widths of 3 to 4 at the edge, reached over 0 to 12 points, all give 0.8 to 1.0%, so this is the one with fewest constants and not a sharp optimum. The test specimen has not been looked at.

### Result

**On exact displacements the error falls by 87 / 70% on the demonstrator and by 39 / 37% on the test specimen (uniform / total), but by the rule above the new fit is not recommended as the default**: on the test specimen with realistic noise its worst error of total fields is 1.81 and 1.88%, against 1.78 and 1.71%. It is there as `--method quadratic`; the default is unchanged, bit for bit.

Largest error of the flow curve in %, uniform / total. "Raised": noise near free edges times 1.4. The seeds are of realistic images.

| Specimen | Data | Default (plane 2.65) | `--method quadratic` | Default, exact F within 8 points of free edges |
|---|---|---|---|---|
| Demonstrator (development) | exact displacements | 1.62 / 0.74 | **0.20 / 0.22** | 0.19 / 0.09 |
| | no noise | 1.60 / 0.71 | 0.18 / 0.24 | 0.20 / 0.08 |
| | seeds 1, 2, 3 | 1.14, 1.83, 1.06 / 0.62, 0.77, 0.57 | 0.59, 0.45, 0.48 / 0.19, 0.30, 0.24 | 0.17, 0.20, 0.46 / 0.16, 0.12, 0.26 |
| | seeds, raised | 0.99, 1.98, 1.03 / 0.68, 0.76, 0.54 | 0.63, 0.76, 0.47 / 0.27, 0.33, 0.13 | 0.18, 0.20, 0.46 / 0.16, 0.12, 0.26 |
| Hole and notches (test) | exact displacements | 2.98 / 2.84 | **1.82 / 1.80** | 1.11 / 0.50 |
| | exact, Ludwik | 2.48 / 2.32 | 1.56 / 1.48 | 0.75 / 0.46 |
| | no noise | 2.73 / 2.74 | 1.37 / 1.61 | 1.22 / 0.47 |
| | seeds 1, 2, 3 | 2.50, 1.74, 2.25 / 1.69, 1.57, 1.78 | 1.66, 1.50, 1.86 / 1.76, 1.67, **1.81** | 1.88, 1.40, 2.25 / 0.38, 0.40, 0.33 |
| | seeds, raised | 3.01, 1.82, 2.20 / 1.58, 1.46, 1.71 | 2.54, 1.85, 2.13 / 1.88, 1.70, 1.85 | 1.91, 1.41, 2.21 / 0.38, 0.41, 0.33 |

Largest distance between the curves of the seeds, as they are, then raised: demonstrator 0.77 / 0.52 and 0.99 / 0.50 (default), 0.88 / 0.50 and 1.22 / 0.46 (quadratic); test 0.76 / 0.22 and 1.19 / 0.25, then 0.36 / 0.18 and 0.69 / 0.23.

| Condition on the test specimen | Uniform | Total |
|---|---|---|
| Smaller error on exact displacements | met | met |
| Not worse on the worst seed | met (1.86 against 2.50) | **missed** by 0.03 |
| The same, raised | met (2.54 against 3.01) | **missed** by 0.17 |

- **Why total fields do not gain there**: the noise of these images moves the default from -2.7 to about -1.7%, so two errors cancel. The quadratic starts at -1.6% and stays there. Which one is nearer to the truth then depends on the amount of noise.
- **Incremental fields** gain on the demonstrator (-1.29 to -0.55% exact, worst seed 1.86 to 1.08%) and on exact displacements of the test specimen (-3.19 to -2.23%), and lose with its images: -3.25 to -2.92% without noise, but worst seed 3.49 to 3.87%, raised 3.65 to 4.90%.
- One uniform fit of the test specimen (quadratic, seed 3) does not converge to 1e-6 with Y0 = 210, H = 1600 as start in the study, though the command line does from its three starts; the number above is from a tolerance of 1e-4.

RMS error of ln U at the last step in 1e-6, by distance to the free edge in grid points (0.16 mm). The seeds, noise as it is, change these by less than 10%:

| | Up to 1.5 | to 2.5 | to 4.5 | to 8.5 | more |
|---|---|---|---|---|---|
| Demonstrator, exact: default | 3035 | 2194 | 1269 | 483 | 139 |
| quadratic | 1927 | 732 | 504 | 357 | 140 |
| Test, exact: default | 6299 | 3895 | 2016 | 889 | 440 |
| quadratic | **6724** | 2321 | 1280 | 881 | 440 |

- **At the outermost points of tight notches the wide window is no better than the plane.** The gain comes from the next rows. A quadratic without the wider window has less error there, but noise then decides, see below.

### More data, looked at after the test

Signed largest error in %, uniform / total / incremental, command line:

| Data | Default | `--method quadratic` |
|---|---|---|
| Demonstrator, ideal images: no noise | -1.53 / -0.76 / -1.35 | -0.06 / -0.29 / -0.47 |
| seed 1 | -1.34 / -0.71 / -1.06 | +0.56 / -0.19 / -0.19 |
| seed 2 | -1.19 / -0.73 / -1.11 | +0.43 / -0.29 / -0.28 |
| seed 3 | -1.23 / -0.68 / -1.27 | +0.43 / -0.22 / -0.50 |
| Realistic, less unloaded: seed 1 | -1.09 / -0.59 / -0.87 | +0.34 / +0.18 / -0.55 |
| seed 2 | -1.35 / -0.58 / -1.10 | +0.12 / +0.17 / -0.39 |
| seed 3 | -1.44 / -0.66 / -0.86 | -0.33 / -0.11 / -0.57 |
| Test specimen, ideal images: no noise | -2.67 / -2.75 / -3.14 | -1.48 / -1.52 / -3.57 |
| noise | -2.19 / -2.42 / -3.02 | -1.49 / -0.91 / -3.30 |
| noise, less unloaded | -2.32 / -2.47 / -3.00 | -1.48 / -0.99 / -3.31 |

In all ten, uniform and total fields are better with the quadratic. So it loses only where noise is strong and not reduced by unloaded images. That those would turn the result of the test specimen is likely, but was not run.

### Other candidates

Worst seed, uniform / total, on the demonstrator as they are and raised, then on the test specimen (shown after the choice, and no part of it):

| Fit | Exact | Seeds | Raised | Test: exact | Seeds | Raised |
|---|---|---|---|---|---|---|
| Plane, 2.65 (default) | 1.62 / 0.74 | 1.83 / 0.77 | 1.98 / 0.76 | 2.98 / 2.84 | 2.50 / 1.78 | 3.01 / 1.71 |
| Plane, 2 | 1.00 / 0.46 | 0.82 / 0.66 | 0.87 / 0.53 | 1.82 / 1.81 | 5.83 / 3.48 | 6.39 / 3.55 |
| Plane, 1.5 at the edge to 2.65 at 8 points | 0.82 / 0.41 | 0.88 / 0.44 | 1.04 / 0.46 | 1.57 / 1.62 | 4.65 / 2.87 | 5.80 / 3.07 |
| Quadratic, 2.65 | 0.21 / 0.18 | 1.13 / 0.32 | 1.21 / 0.28 | 1.44 / 1.45 | 3.93 / 2.57 | 4.95 / 2.70 |
| **Quadratic, 2.65, outermost points 4** | 0.20 / 0.22 | 0.59 / 0.30 | 0.76 / 0.33 | 1.82 / 1.80 | 1.86 / 1.81 | 2.54 / 1.88 |
| Quadratic, 3.5 at the edge to 2.65 at 3 points | 0.22 / 0.22 | 0.53 / 0.31 | 0.83 / 0.38 | 1.91 / 1.89 | 1.70 / 1.72 | 2.22 / 1.79 |
| Quadratic, width for an even sum of weights | 0.22 / 0.27 | 0.87 / 0.42 | 0.76 / 0.45 | | | |
| Quadratic, held back towards the plane (ridge 3) | 0.75 / 0.35 | 0.79 / 0.41 | 1.02 / 0.40 | 1.86 / 1.86 | 3.24 / 2.19 | 4.25 / 2.35 |
| Quadratic minus plane in 4 modes in time | 0.21 / 0.17 | 0.75 / 0.27 | 0.91 / 0.32 | 1.42 / 1.42 | 2.12 / 1.34 | 2.89 / 1.45 |
| Quadratic, no shear at the free edge | 0.19 / 0.17 | 1.16 / 0.32 | 1.22 / 0.27 | 1.05 / 1.20 | 3.90 / 2.33 | 4.80 / 2.41 |
| Cubic, 5 | 0.59 / 0.23 | 0.84 / 0.36 | 0.97 / 0.36 | | | |

- **A width which looks good on one specimen fails on the other**: width 2 halves the worst error of the default with uniform fields on the demonstrator and more than doubles it on the test specimen, whose noise is higher (one camera; F changes between steps by 63e-6 against 47e-6).
- **The best on the test specimen for total fields keeps 4 modes in time of the correction only.** It missed the limit on the spread of seeds on the demonstrator (1.81 against 1.49% raised) and was not chosen. A combination with the wide window is worth a try on a third specimen; both have been seen now.
- **The free surface** as "no shear along the edge", which holds for isotropic materials only, helps exact data and hardly the noise. The full condition (uniaxial stress) was not tried, nor were regularisation by equilibrium, correction of DIC at cut subsets, or other virtual fields.
- **Why a quadratic**: this is known for local polynomials (Ruppert and Wand 1994, Annals of Statistics 22, 1346; cited from memory, the paper was not read again). For a first derivative an even order has the same order of bias at an edge as inside, an odd order loses one.

### Limits

- One test specimen, three seeds, one pattern of speckles. The differences which decide, 0.03 and 0.17%, are smaller than the spread of the seeds, so for total fields with strong noise the two fits are equal and not ranked.
- Images of the demonstrator are stereo, those of the test specimen 2D. "Raised" scales the noise of points which DIC gives, and is no model of why real edges are worse.

### Time

F and areas, 4 threads, 30 runs, other jobs on the machine (load 11 on 8 threads). Minimum / median in ms:

| | Default | `--method quadratic` |
|---|---|---|
| Demonstrator, 12540 points x 28 steps | 13 / 17 | 247 / 280 |
| `image_clean`, 50 steps | 31 / 43 | 177 / 193 |

A least squares problem is solved at every point whose window is cut. Not optimised.

```sh
uv run --project scripts/dic scripts/dic/images.py --realistic --calculix data/hole_notches_fe --roi 22 --output data/edge_test_images
uv run --project scripts/dic scripts/dic/correlate.py --images data/edge_test_images --job data/edge_test_images --like data/edge_test_images/exact --output data/edge_test_clean
uv run --project scripts/dic scripts/dic/correlate.py --images data/edge_test_images --job data/edge_test_images --like data/edge_test_images/exact --output data/edge_test_noise1 --noise 0.41 0.0385 1 --vibration 0.02    # and seeds 2, 3
cargo run --release --example edge_study -- demonstrator --method exact,p:1:2.65,edges:2.65,x:p:1:2.65
cargo run --release --example edge_study -- hole --method exact,p:1:2.65,edges:2.65,x:p:1:2.65
cargo run --release --example edge_study -- hole-ludwik --method exact,p:1:2.65,edges:2.65,x:p:1:2.65
```
