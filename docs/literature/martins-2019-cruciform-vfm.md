# VFM on three cruciforms: Hill48, then Yld2000-2D

Martins, Andrade-Campos, Thuillier, 2019. *Calibration of anisotropic plasticity models using a biaxial test and the virtual fields method.* Read in full, with figures. Numbers marked *ours* were computed from the printed parameters.

## What they did

**Virtual data only, and exact.** Displacements at the FE nodes go straight into VFM. DIC settings and noise are "out of the scope" (p. 22). Plane stress, large strain, RD along x, both arms pulled alike. One quarter is modelled; the thickness is not given.

**Three shapes, full thickness** (Fig. 2). All have arms 30 mm wide and a region which ends 30 mm from the centre.

| | Cr1, after Zhang et al. 2014 | Cr2 | **Cr3** |
|---|---|---|---|
| Notches at the corners | R5, centres at (17, 17) mm | as Cr1 | **R7, centres at the corner of the arms, (15, 15) mm** |
| Fillet to the arm | R5 | R5 | R2.5 |
| Hole | none | R5 at the centre | none |
| Narrowest section of an arm (*ours*) | 24 mm | 24 mm | 16 mm |
| Largest plastic strain at 2 mm pull (Fig. 3, p. 29) | 0.31 | 0.29 | 0.24 |

**Materials.** A mild steel, Hill48 with Swift: 160 MPa, K 565, n 0.26, r 1.68 / 1.89 / 2.25 (Table 1). AA6016-T4, Yld2000-2D with Swift: r 0.94 / 0.39 / 0.64 (Table 2). The mild steel again with Yld2000-2D (Table 7).

**Virtual fields**, set by hand, three in all (eqs. 15 to 17, p. 24), on the quarter of width W and height H:

1. `ux = X / W`, `uy = 0`, which takes Fx;
2. `ux = 0`, `uy = Y / H`, which takes Fy;
3. `ux = uy = sin(pi X / W) sin(pi Y / H)`, zero on all cuts, so without external work. It alone brings in shear.

The region is cut across the arms, and only the resultant on each cut is used. All residuals are divided by the largest internal work. Levenberg-Marquardt with finite differences, two starts.

## Main results

**Hill48, six parameters** (Table 4). Hardening is within 1% for all shapes. The shapes differ in N, the shear parameter:

| | Error in N, two starts | Yield stress at 45° (*ours*) | r at 45°, truth 1.89 (*ours*) | Equibiaxial stress (*ours*) |
|---|---|---|---|---|
| Cr1 | 25.3, 26.3% | -9.4% | 2.50 | -0.4% |
| Cr2 | 5.7, 4.7% | -2.0% | 1.97 | -0.8% |
| **Cr3** | 1.2, 0.9% | -0.4% | 1.91 | -0.1% |

**Cr3 wins**, because it has more points between uniaxial tension and shear (Fig. 4f, p. 28; p. 30). Along RD and TD all three are good (Fig. 8). The hole helps, but larger notches help more.

**Yld2000-2D and Swift, eleven parameters, Cr3 only**

| | Largest errors of the parameters | Yield stress against angle (*ours*) | r against angle (*ours*) | Equibiaxial stress, r_b (*ours*) |
|---|---|---|---|---|
| AA6016-T4 (Table 6, Fig. 15) | α7 13.7%, n 10.8%, α2 4.7%, α8 4.2% | -5.4% at 45° | **0.84 instead of 0.39 at 45°** | -0.3%, +0.03 |
| Mild steel (Table 7, Fig. 16) | n 2.0%, α8 1.3% | -0.2% | 1.84 instead of 1.89 at 45° | +0.1%, +0.01 |

- **The aluminium fails by localisation.** Strain gathers in the narrow arms almost from first yield (Fig. 10), much of the rest stays elastic, and the states near shear are lost (p. 32 to 34).
- The forces fit well all the same (Fig. 13b).
- The pull was cut from 2 to 1 mm for the aluminium. A solid model showed that stress through the thickness rises suddenly after the maximum force, so plane stress ends there (p. 32).
- **Without a constraint on Yld2000-2D there are many solutions** (p. 33). They tie the yield stress along RD to the hardening law by a penalty.
- In every case **equibiaxial tension occurs at low strain only** (p. 29).

## What it means for us

- **What a cruciform lacks is shear, not equibiaxial tension.** With RD along the arms, tension at 45° is the weak direction. Even the worst fit has the equibiaxial stress within 0.8%.
- **Cr3 enters our shortlist** in the [study on biaxial tests](../../studies/specimens/biaxial-tests.md), with all in-plane dimensions from the paper.
- **It is not shown to beat notched tests.** On a similar steel, exact data and total fields, our single notched tests at 30, 45 and 60° have r-errors of 0.02 to 0.06, and all three together 0.024 (`studies/anisotropy_fe/log.md`). Cr3 has 0.05. Fields and FE differ, so this compares only the order of size.
- Stop the pull at the maximum force, and check localisation for each material.
- Their constraint is what `Yld2000Rolling` does exactly.
- A good fit of the force again hides a wrong r-value.

## Where we differ or disagree

- **Shape and virtual fields are mixed up.** One fixed field carries all the shear information. Errors of 25% on exact data show a weak direction in this cost function, not necessarily in the test. Sensitivity-based fields might reduce the gap between the shapes, or change the order (our inference).
- They blame the wrong r-values on "the intrinsic nature of the VFM" (p. 35). We recover r within 0.024 by VFM, so we blame states and fields.
- Fields 1 and 2 move the other cut sideways, by an amount which varies across it. That is exact only if this cut carries no shear. It holds in their FE if the ends may contract freely, as Fig. 3 suggests. It does not hold for a cut through a longer arm.
- The printed n for the aluminium, 0.260 against 0.239, is an error of 8.8%, not 10.77%. For the flow curve it hardly matters: 0.7% at a strain of 0.1 and 2.4% at 0.5 (*ours*).

## What they do not show

- Any effect of noise, DIC or free edges, although Cr3 has its largest strain at the notch edge.
- Any real test, any wrong model, or a comparison with a uniaxial test.
- Yld2000-2D with Cr1 or Cr2, or RD at an angle to the arms.

## Open questions

- Does Cr3 still win with sensitivity-based fields, and after DIC?
- What does cutting the sheet at 45° to the arms do to r at 45°?

## Reference

International Journal of Solids and Structures 172-173 (2019) 21-37. [doi:10.1016/j.ijsolstr.2019.05.019](https://doi.org/10.1016/j.ijsolstr.2019.05.019). Elsevier, all rights reserved, so the PDF is not in the repository.
