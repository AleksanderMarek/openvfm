# Free edges: from displacements to F

2026-12-23, issue 37, `examples/edge_study.rs`. How `--method quadratic` was chosen, and why it is not the default.

## Protocol and outcome

Written and committed before the comparison:

- **Development specimen**: the demonstrator (two wide notches, Ludwik), stereo. **Test specimen**, not used to choose anything: hole and two tight notches, 2D images. Data: exact displacements; realistic images without noise and with noise, seeds 1 to 3; the same with the noise within 5 grid points of a free edge **raised** by 1.4.
- **Measure**: largest relative error of the flow curve from p = 0.001 to the 99% quantile at the last step, uniform and total fields. Incremental fields are reported, not judged.
- **Candidates must** (1) have at most half the error of the default on exact displacements, in both fields; (2) have no larger error than the default on the worst seed, in both fields, as it is and raised; (3) have a spread of seeds at most 1.5 times that of the default. Of those, the smallest worst case wins.
- **Test**: the chosen one and the default, once. It becomes the default only if it meets (1) with "smaller" instead of "half", and (2).

**Choice on the demonstrator**: a quadratic of width 2.65, with 1.5 times that width at points which lack a neighbour along an axis. Worst case 0.76%, against 1.98% for the default. Widths of 3 to 4 at the edge all give 0.8 to 1.0%, so this is not a sharp optimum.

**Outcome on the test specimen**: smaller error on exact displacements, met; not worse on the worst seed, met for the uniform field and **missed for total fields by 0.03 points, and by 0.17 raised**. So the default is unchanged.

## Result

Largest error of the flow curve in %, uniform / total:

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

- **Why total fields do not gain there**: the noise of these images moves the default from -2.7 to about -1.7%, so two errors cancel. The quadratic starts at -1.6% and stays there. Which one is nearer to the truth then depends on the amount of noise.
- **Incremental fields** gain on the demonstrator (-1.29 to -0.55% exact, worst seed 1.86 to 1.08%) and on exact displacements of the test specimen (-3.19 to -2.23%), and lose with its images: -3.25 to -2.92% without noise, but worst seed 3.49 to 3.87%, raised 3.65 to 4.90%.

RMS error of ln U at the last step in 1e-6, by distance to the free edge in grid points (0.16 mm). The seeds change these by less than 10%:

| | Up to 1.5 | to 2.5 | to 4.5 | to 8.5 | more |
|---|---|---|---|---|---|
| Demonstrator, exact: default | 3035 | 2194 | 1269 | 483 | 139 |
| quadratic | 1927 | 732 | 504 | 357 | 140 |
| Test, exact: default | 6299 | 3895 | 2016 | 889 | 440 |
| quadratic | **6724** | 2321 | 1280 | 881 | 440 |

- **At the outermost points of tight notches the wide window is no better than the plane.** The gain comes from the next rows.

**More data, looked at after the test**: ideal images of both specimens, with and without noise, and realistic ones less the unloaded images, ten sets in all. Uniform and total fields are better with the quadratic in all ten, for example -1.34 / -0.71 to +0.56 / -0.19% (demonstrator, ideal, seed 1) and -2.32 / -2.47 to -1.48 / -0.99% (test specimen, less unloaded). So it loses only where noise is strong and not reduced by unloaded images. That those would turn the result of the test specimen is likely, but was not run.

## Other candidates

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

- **A width which looks good on one specimen fails on the other**: width 2 halves the worst error of the default with uniform fields on the demonstrator and more than doubles it on the test specimen, whose noise is higher (F changes between steps by 63e-6 against 47e-6).
- **The best on the test specimen for total fields keeps 4 modes in time of the correction only.** It missed the limit on the spread of seeds on the demonstrator and was not chosen. A combination with the wide window is worth a try on a third specimen.
- **The free surface** as "no shear along the edge", which holds for isotropic materials only, helps exact data and hardly the noise. The full condition (uniaxial stress) was not tried, nor were regularisation by equilibrium, correction of DIC at cut subsets, or other virtual fields.
- **Why a quadratic**: this is known for local polynomials (Ruppert and Wand 1994, Annals of Statistics 22, 1346; cited from memory, the paper was not read again). For a first derivative an even order has the same order of bias at an edge as inside, an odd order loses one.

## Removing points at free edges

2026-12-23, demonstrator, from the text of issue 37 (first evidence, before the protocol; added here on 2026-12-25). Largest error of the flow curve in %, uniform / total: with exact F, dropping one ring of points at the outline gives +2.28 / +2.63. With the default fit, dropping two rings gives +3.62 / +4.28 from exact displacements and +3.93 / +4.37 from noise seed 1, against -1.62 / -0.75 and -1.34 / -0.71 with all points. Their part of the internal work is missing, so points at edges stay.

## Limits

- One test specimen, three seeds, one pattern of speckles. The differences which decide, 0.03 and 0.17%, are smaller than the spread of the seeds, so for total fields with strong noise the two fits are equal and not ranked.
- Images of the demonstrator are stereo, those of the test specimen 2D. "Raised" scales the noise of points which DIC gives, and is no model of why real edges are worse.

## Time

F and areas, 4 threads, 30 runs, other jobs on the machine. Minimum / median in ms: `image_clean` 31 / 43 with the default and 177 / 193 with `--method quadratic`, the demonstrator 13 / 17 and 247 / 280. A least squares problem is solved at every point whose window is cut. Not optimised.

```sh
uv run --project scripts/dic scripts/dic/images.py --realistic --calculix data/hole_notches_fe --roi 22 --output data/edge_test_images
uv run --project scripts/dic scripts/dic/correlate.py --images data/edge_test_images --job data/edge_test_images --like data/edge_test_images/exact --output data/edge_test_clean
uv run --project scripts/dic scripts/dic/correlate.py --images data/edge_test_images --job data/edge_test_images --like data/edge_test_images/exact --output data/edge_test_noise1 --noise 0.41 0.0385 1 --vibration 0.02    # and seeds 2, 3
cargo run --release --example edge_study -- demonstrator --method exact,p:1:2.65,edges:2.65,x:p:1:2.65
cargo run --release --example edge_study -- hole --method exact,p:1:2.65,edges:2.65,x:p:1:2.65
cargo run --release --example edge_study -- hole-ludwik --method exact,p:1:2.65,edges:2.65,x:p:1:2.65
```
