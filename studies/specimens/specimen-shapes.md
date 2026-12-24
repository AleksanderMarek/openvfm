# Specimens for FE: outlines, regions, meshes

2026-12-24, issue #46. The user approved the first four drawings on 2026-12-24. **The compliant specimen was added later (issue #54) and still waits for approval**; the perforated cross has its CAD values since. Runs: [log.md](log.md). Why the first four is in [specimen-geometries.md](specimen-geometries.md); the code is `scripts/fe/shapes.py`, where every dimension has its source.

![All shapes at one scale](figures/overview.png)

| | Spline notch | D | Hourglass | Perforated cross | Compliant | *Deep-notched* |
|---|---|---|---|---|---|---|
| Source | [Zhang 2022](https://doi.org/10.1016/j.ijsolstr.2022.111543), Fig. 3a | [Jones 2024](https://doi.org/10.1038/s41597-024-03949-y), [data, CC0](https://doi.org/10.25452/figshare.plus.25483534) | [Nishiwaki 2025](https://doi.org/10.1088/1742-6596/3104/1/012032), Fig. 2 | [Maček 2020](https://doi.org/10.3390/met10040542), Fig. 2 | [Barroqueiro 2020](https://doi.org/10.1016/j.ijmecsci.2020.105764), Fig. 11, scaled by 0.45 | 2020 paper |
| Certainty | points printed, curve between them assumed: 0.07 mm mean, 0.2 mm at 95% | coordinates published | main dimensions printed, rest measured: 0.05 mm | CAD of the authors | CAD of the user | printed |
| Model, mm (width x between held ends) | 30 x 138 | 82.6 x 110.1 | 40 x 70 | 30 x 70 | 65.7 x 140 | 45 x 75 |
| Smallest radius, mm | 1.4 (tongue), 1.6 (lobes) | 2.54 | 1.0 (outer hole corners), 2, 3 | 0.5 (corners of the holes), 1 | 0.9 (slanted slots), 2.25, 2.7 | 11 |
| Thickness in the source, mm | 1.2 | 1.5 | 1.0 | 0.68 | at least 4 at full size, so 1.8 here, against buckling | 1.5 |
| Region, mm; pitch | 22 x 30; 0.12 | 82.6 x 100; 0.41 | 40 x 30; 0.16 | 30 x 26; 0.13 | 65.7 x 76; 0.32 | 31.8 x 17.6; 0.14 |
| Points | 37242 | 25701 | 27112 | 37296 | 32169 | 23106 |
| Share within 1.3 mm of an edge | 22% | 11% | 32% | 32% | 22% | 12% |
| Elements (CPS8R) | 13016 | 6904 | 9452 | 13384 | 14300 | 5918 |
| Element sides in 90° of the smallest radius | 13 | 13 | 13 | 8 | 13 | 58 |
| Smallest scaled Jacobian | 0.39 | 0.60 | 0.61 | 0.53 | 0.58 | 0.50 |
| Pull proposed, mm | 1.1 | 5.0 | 2.0 | 1.6 | 3.0 | 1.5 |

The pitch is 9 pixels of a 2448 x 2048 camera whose picture the region fills to 90%. So the D gets three times the pitch of the others, and its thin arm is only 12 points wide.

## To decide or check

1. **Do the outlines look right**, mainly the notch curve of the first and the holes of the last?
2. **Thickness.** In our 1.5 mm sheet, radii of 0.4 to 1.4 mm are below the thickness, so plane stress is not credible there. Scaled variants restore the ratio of the source: `spline-notch-x1.25`, `hourglass-x1.5`, `perforated-cross-x2.2` (66 x 154 mm, as wide as a large grip). **They need no FE run of their own**: in plane stress a scaled shape has the same strains at a scaled pull. The size decides about real tests, DIC and edges only. Recommendation: run the original size, cut the scaled one.
3. **The perforated cross** has the largest equibiaxial area, but the strain there is small and the bridges buckle in the source. Recommendation: run it last, or not at all.
4. **Grips** are assumed where the source is silent, see below.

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

- Printed: 40 wide, R3, 55 ± 11 degrees, axis of the arm through (5, 0), holes 9.5 high and 5 apart. **The width at the neck is not printed**; 18.3 mm is measured, as are the size of the holes and their radii 2 and 1.
- 70 mm between grips and grips of 40 mm come from the picture of the FE model in the source, within 2 mm.

## Perforated cross

![Perforated cross](figures/perforated-cross.png)

- From the CAD of the authors (quarter model, January 2020), which is not in this repository; the coordinates are in issue #54. The outline measured in the figure before was at most 0.087 mm off, 0.016 mm on average.
- Smallest radius 0.5 mm, not 0.41 as measured; the tip of the small hole is R1, not 0.85; an arc of R60 joins R8 and R1.
- **Assumed**: held at the ends of the drawing, 70 mm apart. The CAD ends there too, and the source says only that the clamped part is that of a standard tensile specimen. The large holes end 7 mm from there, so the grips matter; ask or test before a real one is cut.
- The region ends below the large holes. Its rows are whole sections: four branches, the small holes, both outer bridges.

## Compliant

![Compliant](figures/compliant.png)

- Topology-optimised, from the user's CAD: the shape of the paper at a scale of 0.45 with longer grips. Coordinates in issue #54. Five holes: one in the middle, four slanted slots.
- **Assumed**: held at the ends, 140 mm apart, so the grips deform freely. The pin holes (12 mm wide, 58 mm from the middle) are left out, as in the user's Abaqus model.
- The region ends 1.7 mm beyond the tips of the slanted slots; its rows are whole sections.
- **Pull**: 3.0 mm gives a largest strain of 20% in the user's Abaqus run with linear hardening. Not checked with Yld2000-2D.
- **To look at**: the grips are 22.5 mm wide, less than the 33.9 mm of material in the narrowest row of the region, so they may yield too.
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
- **At the proposed pulls** the largest strain is 23% (D), 26% (hourglass) and 20% (cross), by longer runs on coarser meshes; the spline notch has 23% at 1.0 mm and was not run further. The force still rises in all of them. Von Mises has no r-value, so with Yld2000-2D this must be checked again.

## Not done

Long runs with Yld2000-2D (state in [log.md](log.md)), solids for the tight radii, buckling, images.
