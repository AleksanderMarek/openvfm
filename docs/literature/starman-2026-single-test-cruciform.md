# A cruciform of ligaments for Yld2000-2D in one test

Starman, Maček, Halilovič, Lava, Pierron, Coppieters, 2026. *Towards Single-Test Anisotropy Calibration: Sensitivity, Identifiability and Validation of YLD2000-2d.* Read in full.

## What they did

- Designed a cruciform with a square hole. The arms are tensile strips along RD and TD, and the four sides of the ring are tensile strips at 45° (Fig. 1). The joints are biaxial.
- Made the inner strips √2/2 as wide as the outer ones, so that all yield together.
- FEMU on a virtual test with synthetic images. FE fields pass through the same strain reconstruction as DIC.
- Compared two sets of unknowns: the eight `alphas`, and yield stresses with r-values.

## Main results

- Physical unknowns converge in 3 to 5 iterations. `alphas` fail or end in a local minimum.
- Table 1, for FE meshes of 0.3, 0.5 and 0.7 mm: yield stresses within about 0.3%. The worst are r0 (1.711 becomes 1.664), the exponent (6.555 becomes 6.393) and r_b (1.161 becomes 1.182), all with the coarsest mesh.
- r_b and the exponent are weakly determined, because the joints yield late and little.
- A test on AISI 304 is shown. Identification from it is future work.

## What it means for us

- Design by force balance and low gradients is better argued than design by spread of strain, and suits DIC.
- It packs three tensile directions into one test. We already have several directions from notched tests, so for us the joints are the new part, and they are the weak part.
- Candidate B of the [study on biaxial tests](../../studies/specimens/biaxial-tests.md).

## Where we differ or disagree

- "Single test" rests on virtual data with the right model. Y0 is fixed, and identification of the hardening is not reported.
- The paper prints no dimensions, so any copy of it is our own design.

## Open questions

- Would physical unknowns help our fits of `data/dn45`, which do not converge?
- What does the real test give? Two preprints of 2026 may answer (not reached, see the study).

## Reference

Key Engineering Materials 1049 (2026) 107-114. [doi:10.4028/p-jz5rxd](https://doi.org/10.4028/p-jz5rxd). CC BY, copy in the repository of the University of Ljubljana.
