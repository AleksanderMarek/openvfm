# Gallery of tests

Six specimens, each pulled once at 45 degrees to the rolling direction: which stress states does the test reach, and what is left of them after DIC? Material: Yld2000-2D with the DC04-like parameters of [log.md](log.md), sheet of 1.5 mm. Everything is simulated: FE, then stereo images with realistic speckles, light, noise and vibration, then DIC. Made by [`gallery.py`](gallery.py).

![Plastic strain and stress states of all six, after DIC](figures/gallery/overview.png)

*Top: equivalent plastic strain at the last step, from DIC, one colour scale for all. Below: stress of the same points on the yield surface. The pull is vertical, and the rolling direction points to the upper right. The largest value of `compliant` is false, see there.*

**What the fits say** ([log.md](log.md), "Results"). No single test of another shape replaces three deep-notched ones once strain comes from displacements. With noise, and 8 rows removed at each loaded end, three deep-notched tests (30, 45 and 60 degrees) give the yield stress in tension within 0.60% at the worst angle (0.42 to 0.74 over three repeats). One test of the best other shape, the spline notch, gives 1.62% (1.60 to 1.63), and one deep-notched test 4.16% (2.81 to 4.25). Without removed rows those two are equal. With exact strain, one test of any shape is within 2.0%, and three within 0.25%. So **a wide spread of stress states, as in the pictures below, does not make a test better by itself**: the fit of strain is biased at tight radii, and in `compliant` it reaches across the slots.

| Plastic work, FE / DIC, % | equibiaxial tension | plane strain | uniaxial tension | shear | compression | Largest plastic strain, FE / DIC |
|---|---|---|---|---|---|---|
| Deep-notched | 0 / 0 | 36.3 / 36.3 | 63.7 / 63.7 | 0 / 0 | 0 / 0 | 0.220 / 0.210 |
| Hourglass | 0.2 / 0.2 | 9.0 / 8.7 | 90.5 / 90.8 | 0.3 / 0.3 | 0 / 0 | 0.258 / 0.211 |
| Spline notch | 0 / 0 | 17.3 / 16.4 | 82.4 / 83.3 | 0.3 / 0.3 | 0 / 0 | 0.268 / 0.200 |
| D specimen | 0 / 0 | 7.2 / 7.3 | 89.9 / 89.1 | 2.3 / 2.9 | 0.7 / 0.7 | 0.249 / 0.198 |
| Perforated cross | 1.9 / 2.0 | 7.6 / 10.2 | 73.1 / 72.2 | 13.0 / 11.7 | 4.3 / 4.0 | 0.236 / 0.144 |
| Compliant | 0 / 0 | 5.8 / 7.4 | 71.6 / 65.6 | 10.5 / 7.1 | 12.2 / 19.9 | 0.252 / 0.228 |

*Each stress belongs to the nearest of five kinds, by the ratio of its principal stresses s2 / s1: equibiaxial tension 1, plane strain 0.5, uniaxial tension 0, shear -1, uniaxial compression and beyond. The borders are at 0.72, 0.24, -0.41 and -2.41. Shares are of the plastic work of the whole test, over all points and steps of the region. In this material plane strain lies at s2 / s1 of about 0.62.*

## How to read the stress plots

- They follow Fig. 26a of the 2020 paper: s22 against s11 in material axes, 1 the rolling direction. The black outline is the yield surface without shear stress; each grey one inside has 5% more shear stress, as a share of the yield stress in pure shear.
- **Stress is divided by the flow stress at the plastic strain of the point**, so all points lie on one surface whatever their hardening. The paper shows points at 3% plastic strain instead.
- Points above 0.002 plastic strain at the last step, coloured by it; those with the most lie on top. Colour by shear stress was tried too, but it repeats what the outlines say.
- **The third panel counts the points of the middle one**, after DIC, because points in a scatter plot hide each other. It cuts the plane into regular hexagons, 0.1 of the flow stress wide. The colour of a hexagon is its share of all points of the middle panel. White means no point. The colours are classes with limits at 0.1, 0.5, 1, 2 and 4%, the same for all six specimens. The classes are narrow at the bottom, because most hexagons hold few points.
- **It counts points, not plastic work.** The points form a regular grid, so their share is the share of the area of the region which is above 0.002 plastic strain. A point with little plastic strain counts as much as one with much.
- **One hexagon is not one kind of stress.** Uniaxial tension at different angles to the rolling direction falls in different hexagons: along it near (1, 0), across it near (0, 1), and at 45 degrees near (0.5, 0.5), with shear stress. Equibiaxial tension and plane strain can lie near (0.5, 0.5) or above too. So the question "how many points are in uniaxial tension" is answered by the table of kinds under each specimen, and not by one hexagon.
- **A projection hides the shear stress of a point.** A point in the middle is not inside the surface: it has much shear stress. For exact data the outline on which a point lies tells it.
- **From FE**: Cauchy stress of the FE model, turned into material axes. Points just outside the surface come from interpolation between integration points where bending changes the sign of the stress within an element, not from the material. At most 0.8% of the points of a shape are more than 2% outside; 5 of all six lie beyond the axes.
- **After DIC**: stress which the solver computes from DIC strain **with the true parameters**, so the difference to FE comes from strain alone. The solver keeps stress on or inside the surface, so **wrong strain moves a point along the surface, never off it**. Points inside have unloaded.
- No rows are removed at the loaded ends, and no other point is left out.

## Deep-notched

![Deep-notched, drawing](figures/deep-notched-tall.png)

45 x 75 mm between the held ends, smallest radius 11 mm. Region 45.0 x 27.9 mm, 20.4 µm per pixel, 0.184 mm between points.

![Deep-notched, plastic strain](figures/gallery/deep-notched-tall-map.png)

![Deep-notched, stress states](figures/gallery/deep-notched-tall-states.png)

| Nearest to | Plastic work, FE, % | Plastic work, DIC, % | Points, FE, % | Points, DIC, % |
|---|---|---|---|---|
| equibiaxial tension | 0 | 0 | 0 | 0 |
| plane strain | 36.3 | 36.3 | 21.0 | 20.7 |
| uniaxial tension | 63.7 | 63.7 | 79.0 | 79.3 |
| shear | 0 | 0 | 0 | 0 |
| compression | 0 | 0 | 0 | 0 |

After DIC, 17 hexagons hold half of the points, and 42 hexagons hold 90% of them.

**Few stress states, but DIC keeps them.** Only uniaxial tension and plane strain; no shear, no biaxial tension. The cloud after DIC has the place and shape of that from FE, with a ragged rim of points with little strain. The gradients are wide compared with the window of the strain fit, so even the largest strain is only 5% low.

## Hourglass

![Hourglass, drawing](figures/hourglass.png)

40 x 70 mm between the held ends, smallest radius 1.0 mm. Region 40.0 x 30 mm, 17.8 µm per pixel, 0.160 mm between points.

![Hourglass, plastic strain](figures/gallery/hourglass-map.png)

![Hourglass, stress states](figures/gallery/hourglass-states.png)

| Nearest to | Plastic work, FE, % | Plastic work, DIC, % | Points, FE, % | Points, DIC, % |
|---|---|---|---|---|
| equibiaxial tension | 0.2 | 0.2 | 1.4 | 1.3 |
| plane strain | 9.0 | 8.7 | 12.9 | 11.6 |
| uniaxial tension | 90.5 | 90.8 | 82.0 | 84.2 |
| shear | 0.3 | 0.3 | 3.7 | 2.9 |
| compression | 0 | 0 | 0 | 0 |

After DIC, 15 hexagons hold half of the points, and 102 hexagons hold 90% of them.

**The two dark patches are the arms**, which run at 35 degrees to the pull and so are pulled near the rolling and the transverse direction. The bridge between the holes does reach equibiaxial tension, for which the shape was chosen, but at about 0.7% plastic strain with 0.2% of the plastic work and about 1.4% of the points. DIC keeps the picture; the strain at the neck (R3) is 18% low, and the shear side at small strain is smeared.

## Spline notch

![Spline notch, drawing](figures/spline-notch.png)

30 x 138 mm between the held ends, smallest radius 1.4 mm. Region 22.0 x 30 mm, 13.4 µm per pixel, 0.120 mm between points.

![Spline notch, plastic strain](figures/gallery/spline-notch-map.png)

![Spline notch, stress states](figures/gallery/spline-notch-states.png)

| Nearest to | Plastic work, FE, % | Plastic work, DIC, % | Points, FE, % | Points, DIC, % |
|---|---|---|---|---|
| equibiaxial tension | 0 | 0 | 0 | 0 |
| plane strain | 17.3 | 16.4 | 17.7 | 16.9 |
| uniaxial tension | 82.4 | 83.3 | 81.9 | 81.4 |
| shear | 0.3 | 0.3 | 0.3 | 1.8 |
| compression | 0 | 0 | 0.1 | 0 |

After DIC, 29 hexagons hold half of the points, and 93 hexagons hold 90% of them.

**The centre strains most of the material, the lobes have the peaks.** The peaks at R1.6 are 25% low after DIC (0.200 against 0.268), the centre is right. So the darkest points of FE are missing on the right, and those near them moved. Much of the region deforms little: the yellow points are from there. The small clumps in compression, far from the rest of the FE plot, hold about 0.1% of the points. Two points in the thin tips between notch and edge are lost.

## D specimen

![D specimen, drawing](figures/d-specimen.png)

82.6 x 110.1 mm between the held ends, smallest radius 2.54 mm. Region 82.6 x 100 mm, 45.6 µm per pixel, 0.411 mm between points.

![D specimen, plastic strain](figures/gallery/d-specimen-map.png)

![D specimen, stress states](figures/gallery/d-specimen-states.png)

| Nearest to | Plastic work, FE, % | Plastic work, DIC, % | Points, FE, % | Points, DIC, % |
|---|---|---|---|---|
| equibiaxial tension | 0 | 0 | 0 | 0 |
| plane strain | 7.2 | 7.3 | 11.0 | 10.7 |
| uniaxial tension | 89.9 | 89.1 | 79.8 | 79.6 |
| shear | 2.3 | 2.9 | 5.7 | 6.1 |
| compression | 0.7 | 0.7 | 3.5 | 3.6 |

After DIC, 24 hexagons hold half of the points, and 96 hexagons hold 90% of them.

**Shear and compression are reached, but at little strain**: together they hold about 10% of the points after DIC but do only 4% of the plastic work. The streak at the lower left of the FE plot is the outer rim on the right, compressed along the pull by bending, at about 0.5% plastic strain. DIC scatters it into a cloud. The thin arm is in plain uniaxial tension, with about 10% strain, and has 12 points across. The peaks at the R6.35 notches are 20% low.

## Perforated cross

![Perforated cross, drawing](figures/perforated-cross.png)

30 x 70 mm between the held ends, smallest radius 0.5 mm. Region 30.0 x 28.7 mm, 16.3 µm per pixel, 0.147 mm between points.

![Perforated cross, plastic strain](figures/gallery/perforated-cross-map.png)

![Perforated cross, stress states](figures/gallery/perforated-cross-states.png)

| Nearest to | Plastic work, FE, % | Plastic work, DIC, % | Points, FE, % | Points, DIC, % |
|---|---|---|---|---|
| equibiaxial tension | 1.9 | 2.0 | 4.8 | 4.6 |
| plane strain | 7.6 | 10.2 | 7.3 | 7.8 |
| uniaxial tension | 73.1 | 72.2 | 74.6 | 72.8 |
| shear | 13.0 | 11.7 | 6.8 | 8.0 |
| compression | 4.3 | 4.0 | 6.4 | 6.8 |

After DIC, 29 hexagons hold half of the points, and 181 hexagons hold 90% of them.

**The widest spread, and most of what is wrong after DIC.** All kinds of stress do some work, shear 13% and equibiaxial tension 2%, the latter at about 1.2% plastic strain in the middle. Even so, 73% of the points after DIC are nearest to uniaxial tension, and 75% of those from FE. The trouble is that the strain sits at radii of 0.5 to 1.5 mm, 3 to 10 points: the largest, at the outer ends of the slots, falls from 0.236 to 0.144, the dark points between the two lobes vanish, and points move into lines which FE does not have. The same happens with exact displacements, so it is the strain fit and not DIC.

## Compliant

![Compliant, drawing](figures/compliant.png)

65.7 x 140 mm between the held ends, smallest radius 0.9 mm. Region 65.7 x 84 mm, 39.7 µm per pixel, 0.357 mm between points.

![Compliant, plastic strain](figures/gallery/compliant-map.png)

![Compliant, stress states](figures/gallery/compliant-states.png)

| Nearest to | Plastic work, FE, % | Plastic work, DIC, % | Points, FE, % | Points, DIC, % |
|---|---|---|---|---|
| equibiaxial tension | 0 | 0 | 0 | 0.1 |
| plane strain | 5.8 | 7.4 | 3.4 | 2.3 |
| uniaxial tension | 71.6 | 65.6 | 71.6 | 69.1 |
| shear | 10.5 | 7.1 | 16.3 | 13.5 |
| compression | 12.2 | 19.9 | 8.7 | 15.0 |

After DIC, 49 hexagons hold half of the points, and 198 hexagons hold 90% of them.

**After DIC, part of the picture is false.** FE has tension, shear and compression, and no biaxial tension. Shear and compression are not just a few points here: in FE, 16% of the points are nearest to shear and 9% to compression. After DIC the compression at the lower left has grown from 12 to 20% of the plastic work, and from 9 to 15% of the points, so the third panel shows too much of it. Its dark points, the largest value of 0.228 included, are the thin green strips along the outer side of the slanted slots, which FE does not have; the true peak at the end of the central hole falls from 0.252 to 0.127. **The strain fit makes them**: its window reaches 8 points to each side, the slots are 7 to 11 points wide, and so it mixes the displacements of both sides. With exact displacements the strips have up to 0.21 plastic strain, where FE has 0.007; without the points beyond the slot the fit gives 0.008. DIC itself is as good here as elsewhere.

## Can the DIC be trusted?

| Pixels | Inside | Edge | Largest | Partial subset, % of points | Points lost |
|---|---|---|---|---|---|
| Deep-notched | 0.011 | 0.013 | 0.13 | 0.2 | 0 of 25952 |
| Hourglass | 0.010 | 0.014 | 0.19 | 0.7 | 0 of 27112 |
| Spline notch | 0.010 | 0.014 | 0.17 | 0.3 | 2 of 37242 |
| D specimen | 0.010 | 0.015 | 0.21 | 0.8 | 0 of 25701 |
| Perforated cross | 0.010 | 0.017 | 0.36 | 0.6 | 0 of 32684 |
| Compliant | 0.010 | 0.015 | 0.20 | 1.3 | 0 of 27884 |

*RMS error of U and V over all 50 steps against the exact displacements of the same FE model, less the mean of each image, which is mostly vibration. Edge points have a neighbour outside the specimen. Partial subset: points with less than 0.6 of their subset on the specimen; DIC leaves them out, and their displacement comes from the points around them. Lost: farther than 1.25 steps from any point which DIC found, at the ends of narrow slots or in thin tips.*

| Median; 95%, % of the flow stress | Strain fit | DIC |
|---|---|---|
| Deep-notched | 0.2; 2.1 | 1.4; 5.2 |
| Hourglass | 1.5; 10.7 | 2.9; 11.9 |
| Spline notch | 0.5; 4.2 | 2.4; 8.0 |
| D specimen | 0.6; 8.3 | 2.4; 10.9 |
| Perforated cross | 1.8; 25.4 | 3.8; 25.7 |
| Compliant | 5.7; 50.1 | 6.8; 51.7 |

*Distance between the stress of a point and that of FE, over the flow stress, at the points of the plots (sqrt(d11² + d22² + 2 d12²)). "Strain fit" uses exact displacements with the same local fit of strain, so it has the bias of the fit but no error of DIC.*

- **Images**: two cameras of 2448 x 2048 pixels, 20 degrees apart, look of real photographs (`--realistic`), noise with variance 0.41 + 0.0385 x grey level, vibration of 0.02 pixels, one seed. The camera does not move, and its picture holds the region at every step. A calibration plate as large as the scale asks for.
- **DIC**: subset 21, 9 pixels between points, all 50 load steps. Strain by the default local fit (planes, sigma 2.65 points), bending removed with order 3.
- **Not in the pictures**: buckling, stress through the thickness at radii below the sheet thickness, other seeds.

```sh
uv run --project scripts/stress_states --with gmsh --with scipy \
    studies/specimens/gallery.py data/shapes --threads 14
```

FE at 45 degrees with `job.dat` must be in `data/shapes/gallery_fe/<shape>`, exact fields in `data/shapes/<shape>`. Images and DIC go to `data/shapes/gallery/<shape>` and are kept. A new shape needs an entry in `SPECIMENS`.
