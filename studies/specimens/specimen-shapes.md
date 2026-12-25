# Specimens for FE: outlines, regions, meshes

2026-12-24, issue #46. The author of this project approved the outlines of the first four on 2026-12-24. Since then the compliant specimen was added, and regions were made taller (issue #54). The author of this project approved the regions, the fields of view and the compliant specimen on 2026-12-24, with a pull of 1.75 mm for the hourglass. Runs: [log.md](log.md). What each shape shows, in pictures: [gallery.md](gallery.md). Why the first four is in [specimen-geometries.md](specimen-geometries.md); the code is `scripts/fe/shapes.py`, where every dimension has its source.

![All shapes at one scale](figures/overview.png)

| | Spline notch | D | Hourglass | Perforated cross | Compliant | *Deep-notched* (`deep-notched-tall`) |
|---|---|---|---|---|---|---|
| Source | [Zhang 2022](https://doi.org/10.1016/j.ijsolstr.2022.111543), Fig. 3a | [Jones 2024](https://doi.org/10.1038/s41597-024-03949-y), [data, CC0](https://doi.org/10.25452/figshare.plus.25483534) | [Nishiwaki 2025](https://doi.org/10.1088/1742-6596/3104/1/012032), Fig. 2 | [Maček 2020](https://doi.org/10.3390/met10040542), Fig. 2 | [Barroqueiro 2020](https://doi.org/10.1016/j.ijmecsci.2020.105764), Fig. 11, scaled by 0.45 | 2020 paper |
| Certainty | points printed, curve between them assumed: 0.07 mm mean, 0.2 mm at 95% | coordinates published | main dimensions printed, rest measured: 0.05 mm | main dimensions printed, rest measured: 0.05 mm, small fillets 0.1 mm | CAD of the author of this project | printed |
| Model, mm (width x between held ends) | 30 x 138 | 82.6 x 110.1 | 40 x 70 | 30 x 70 | 65.7 x 140 | 45 x 75 |
| Smallest radius, mm | 1.4 (tongue), 1.6 (lobes) | 2.54 | 1.0 (outer hole corners), 2, 3 | 0.41 (corners of the large holes), 0.48, 0.55, 0.85, 1 | 0.9 (slanted slots), 2.25, 2.7 | 11 |
| Thickness in the source, mm | 1.2 | 1.5 | 1.0 | 0.68 | at least 4 at full size, so 1.8 here, against buckling | 1.5 |
| Share of points within 1.3 mm of an edge | 22% | 11% | 32% | 34% | 21% | 12% |
| Elements (CPS8R) | 13016 | 6862 | 9452 | 13568 | 13128 | 5918 |
| Element sides in 90° of the smallest radius | 13 | 13 | 13 | 8 | 13 | 58 |
| Smallest scaled Jacobian | 0.39 | 0.47 | 0.61 | 0.44 | 0.37 | 0.50 |
| Pull, mm | 1.1 | 5.0 | 1.75 | 1.6 | 3.6 | 2.7 |

## Regions and fields of view

| | Spline notch | D | Hourglass | Perforated cross | Compliant | Deep-notched |
|---|---|---|---|---|---|---|
| Old region, mm (across x along the pull) | 22 x 30 | 82.6 x 100 | 40 x 30 | 30 x 26 | 65.7 x 76 | 31.8 x 17.6 |
| **New region, mm** | same | same | same | **30 x 28.7** | **65.7 x 84.0** | **45 x 27.9** |
| Edge of interest, mm from the middle | 6.3 | 45.7 | 12.0 | 12.03 | 36.3 | 11.0 |
| Region left after 8 rows are removed, mm from the middle | 14.0 | 46.7 | 13.7 | 13.2 | 39.1 | 12.5 |
| Movement of the upper end at the last step, mm | 1.07 | 5.00 | 1.75 | 1.46 | 3.26 | 2.59 |
| **Field of view, mm** (across x along) | 27.3 x 32.6 | 93.3 x 111.5 | 43.5 x 36.4 | 33.5 x 40.0 | 81.2 x 97.1 | 50.0 x 41.9 |
| µm per pixel, old | 13.3 | 45.6 | 17.8 | 14.4 | 35.6 | 15.6 |
| **µm per pixel, new** | 13.3 | 45.6 | 17.8 | 16.3 | 39.7 | 20.4 |
| Pitch, mm, old; new | 0.12; 0.12 | 0.41; 0.41 | 0.16; 0.16 | 0.13; 0.147 | 0.32; 0.357 | 0.14; 0.184 |
| **Resolution lost** (pitch) | 0 | 0 | 0 | 13% | 12% | 31% |
| Camera which would keep the old pitch, megapixels, now 5.0 | | | | 6.4 | 6.2 | 8.7 |
| Points, old; new | 37242 | 25701 | 27112 | 37296; 32684 | 32169; 27884 | 23106; 25952 |

- **Assumed**: 2448 x 2048 pixels, the long side along or across the pull; points every 9 pixels, subset 21; a camera which does not move and looks at the middle of all that the region covers during the test. The region fills at most 90% of the picture at every load step. The first three shapes keep their pitch, which was set with the region at the start; they fill 95, 94 and 92% at most, with at least 0.8, 3.3 and 1.8 mm to spare.
- **Height by one rule**: 16 rows beyond the edge of interest at each end, 8 to be removed (`--ends 8`) and 8 which stay. The hourglass has 18 rows already, so it does not change. At the same pitch the 90% would allow 30.8 mm.
- In the D, the 8 rows removed still hold up to 15% strain at the R6.35 notches; the peak of 25% is inside what stays.
- Movements are from FE with Yld2000-2D at 45 degrees and the pull above, see [log.md](log.md).
- `deep-notched` in `scripts/fe/specimen.py` keeps the low region of the measured DC04 tests, for `data/yld2000_dn` and `data/hill_dn`.

**Deep-notched in our papers**

| | Region, mm |
|---|---|
| 2020, correlated by DIC (solid box in Fig. 13a) | 45 x 28 |
| 2020, used in identification (dashed box) | 32 x 17 |
| 2019, simulated (Fig. 2; 362 x 202 points) | 38 x 21 |
| Here, new; after 8 rows are removed | 45 x 27.9; 45 x 25 |

Measured in the figures against the width of 45 mm, within about 0.5 mm. **The new region is the correlated box of 2020, and taller than the regions which were identified from**: those end inside the notches. The picture of Fig. 13a is about 49 mm wide, 20 µm per pixel, as here; Table 9 of the paper prints 16 µm and 30 x 18 mm, but the points of DN-45-3 are 0.14 mm apart, which is 7 pixels of 20 µm. So **the zoom is that of the real tests**, and the larger pitch comes from 9 pixels between points instead of 7.

## To check before a real specimen is cut

1. **Do the outlines look right**, mainly the notch curve of the first and the holes of the last?
2. **Thickness.** In our 1.5 mm sheet, radii of 0.4 to 1.4 mm are below the thickness, so plane stress is not credible there. Scaled variants restore the ratio of the source: `spline-notch-x1.25`, `hourglass-x1.5`, `perforated-cross-x2.2` (66 x 154 mm, as wide as a large grip). **They need no FE run of their own**: in plane stress a scaled shape has the same strains at a scaled pull. The size decides about real tests, DIC and edges only. Recommendation: run the original size, cut the scaled one.
3. **The perforated cross** has the largest equibiaxial area, but the strain there is small and the bridges buckle in the source. Recommendation: run it last, or not at all.
4. **Grips** are assumed where the source is silent, see below.

## Deep-notched

![Deep-notched, tall region](figures/deep-notched-tall.png)
![Field of view](figures/deep-notched-tall-view.png)

- The region holds the whole notch and 3 mm of full width at each end. The material goes on yielding beyond it: 82% of the plastic work is inside.

## Spline notch

![Spline notch](figures/spline-notch.png)

- Printed: 138 long, heads 30 x 30, middle 22 wide, R4, and four points of the notch: 2.87, 7.23, 7.23 and 4.81 mm from the middle of the edge, at 90, 60, 30 and 0 degrees.
- **Assumed**: the spline. Papers say "cubic splines"; we take one natural cubic over chord length. Of four kinds tried it fits the curve drawn in the figure best. The scales of the axes of that figure differ by 9%, which we removed.
- The radii are 1.6 and 1.4 mm. The rough numbers in `specimen-geometries.md` (2.4 and below 1 mm) are superseded.
- Held at the ends of the heads, as in the FE model of the source. Real grips cover the heads.
- Four pieces of rows have no point: the tips between notch and edge, thinner than the pitch. They carry no load, and their area goes to the next point.

## D specimen

![D specimen](figures/d-specimen.png)

- The published points lie on two ellipses, circles of R2.54 and R6.35 and straight lines, all within 0.001 mm. The model uses those curves.
- **Assumed**: the model goes on for 3 mm into the grips. The R6.35 notch ends at the grip line at 9 degrees, which would leave a sliver.
- Not symmetric left to right: the grips also carry a moment and a side force, which do no work in the virtual fields used here.

## Hourglass

![Hourglass](figures/hourglass.png)
![Field of view](figures/hourglass-view.png)

- Printed: 40 wide, R3, 55 ± 11 degrees, axis of the arm through (5, 0), holes 9.5 high and 5 apart. **The width at the neck is not printed**; 18.3 mm is measured, as are the size of the holes and their radii 2 and 1.
- 70 mm between grips and grips of 40 mm come from the picture of the FE model in the source, within 2 mm.

## Perforated cross

![Perforated cross](figures/perforated-cross.png)
![Field of view](figures/perforated-cross-view.png)

- From Fig. 2 of the paper, which is open access: the printed dimensions, and arcs which we fitted to the printed curves for the rest. We expect errors of 0.05 mm in positions, and 0.1 mm in the small fillets (0.41 to 0.55 mm).
- **The results of the study were made with a slightly different outline**, from drawings which the authors gave us. The two outlines differ by 0.016 mm on average and by 0.087 mm at most, but some fillets differ more in radius: 0.41 against 0.5 mm in the large holes, and 0.85 against 1 mm at the tip of the small holes. A new run will therefore not give exactly the same numbers. We did not repeat the runs.
- **Assumed**: held at the ends of the drawing, 70 mm apart. The source says only that the clamped part is that of a standard tensile specimen. The large holes end 7 mm from there, so the grips matter; ask or test before a real one is cut.
- The region ends just inside the lower part of the large holes (from 13.7 mm), but the 8 rows to be removed contain that part: what stays ends at 13.2 mm, between small and large holes. Its rows are whole sections: four branches, the small holes, both outer bridges.
- To hold the large holes as well, the region would be about 65 of the 70 mm, at 0.27 mm.

## Compliant

![Compliant](figures/compliant.png)
![Field of view](figures/compliant-view.png)

- Topology-optimised, from our CAD: the shape of the paper at a scale of 0.45 with longer grips. Coordinates in issue #54. Five holes: one in the middle, four slanted slots.
- **Assumed**: held at the ends, 140 mm apart, so the grips deform freely. The pin holes (12 mm wide, 58 mm from the middle) are left out, as in our Abaqus model.
- The region ends 5.7 mm beyond the tips of the slanted slots, 2.8 mm after 8 rows are removed; its rows are whole sections. With the old height of 76 mm the removal would have cut into the tips.
- **Pull** 3.6 mm: largest strain 22% with Yld2000-2D, 19% at 3.0 mm (20% in our Abaqus run with linear hardening).
- **The grips yield**: they are 22.5 mm wide, against 33.9 mm of material in the narrowest row of the old region. At 3.6 mm they have 1.7% strain and a fifth of the plastic work is done there. This does not hurt the virtual work in the region, but real grips which cover the heads would need less pull.
- Buckling: the source needs 1.8 mm at this scale, for titanium; our sheet has 1.5 mm. Plane stress FE does not show it.

## Whole sections and areas

Virtual work needs all material in every row. Each region spans the full width, and every piece of every row has points (exception above). Cells at an edge now count with the part inside the outline; a cell with its centre outside gives its part to the nearest point.

## Short check in CalculiX

Made with the outline of the perforated cross measured in the figure, and without the compliant specimen.

Von Mises with Ludwik hardening, coarse meshes (2200 to 5000 elements), 15 steps, ends held along x too. It shows balance and where strain begins, not accuracy.

![Strain and kind of stress](figures/states.png)

| | Spline notch | D | Hourglass | Perforated cross |
|---|---|---|---|---|
| Uniform field against the reaction, exact areas, largest of three steps | 0.01% | 0.01% | 0.06% | 0.03% |
| the same, whole cells | 0.02% | 0.35% | 0.11% | 0.07% |
| Force through nine sections, largest error | 0.12% | 0.10% | 0.50% | 0.15% |
| Largest strain | in the lobes | at the R6.35 notches, not in the arm | at the neck, just off the middle; at the first step at the R1 of the holes | beside R1 at the outer bridges, or at the end of the slots on a coarser mesh |
| Largest and median strain | 23%, 0.25% at 1.0 mm | 11%, 0.75% at 2.0 mm | 11%, 0.21% at 0.75 mm | 10%, 0.43% at 0.6 mm |
| Equibiaxial (triaxiality above 0.62), of yielding points | none | none | 2% | 8% |

- **The biaxial states come at small strain**: in the hourglass 1.0% when the neck has 26% (2 mm), 1.5% at 3 mm and 39% (its source: 2% at 3.5 mm); in the cross 1.2% when the largest is 20% (1.6 mm).
- **The spline notch wastes its region**: at 1 mm half of the points are below 0.25% strain. `--roi 16` would keep what deforms and allow a finer pitch.
- **The D peaks near the upper and lower end of its region.** A test on 0.8 mm DP600 failed in the thin arm ([11] in `specimen-geometries.md`). We did not look into the difference.
- **At the pulls first proposed** (hourglass 2.0 mm) the largest strain is 23% (D), 26% (hourglass) and 20% (cross), by longer runs on coarser meshes; the spline notch has 23% at 1.0 mm and was not run further. The force still rises in all of them. With Yld2000-2D at 45 degrees see [log.md](log.md): 22 to 30%, and the force still rises.

## Not done

Solids for the tight radii, buckling.
