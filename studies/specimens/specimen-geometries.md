# Which specimen for anisotropy, on a uniaxial machine?

Literature study for issue #40, 2026-12-23. No simulation was done. Statements without a mark are from the cited source, with the place; *Inference* marks our own conclusions. Sources and how far each was read are at the end.

## Short answer

- **No published uniaxial specimen is shown to beat the deep-notched one for Yld2000-2D by parameter error, with DIC errors included.** Most papers compare shapes by the spread of strain or stress states. The two studies which went further favour the notched shape: smallest error in equilibrium after DIC and smoothing [1], and best prediction of a deep drawing test [2, 3].
- **The one study which ranks the notched shape last identified no parameters.** Gonçalves et al. rank five shapes by a product of nine indicators: topology-optimised first, notched last. In the same paper the notched shape has the smallest DIC error (0.74%, others 1.6 to 2.0%) and is one of two below the collinearity limit for the yield criterion [18].
- **Direction matters more than fine shape.** One shape cut at seven angles gives almost the same spread (0.145 to 0.156), yet errors in Hill48 of 0.39% at 45° and 2.14% along the rolling direction [4, Tables 7 and 9]. With Yld2000-2D: 2.4% at 45°, 38.7% at 90° [4, Table 11].
- **What the notched shape lacks is equibiaxial tension** [5, Conclusions]. Two uniaxial designs reach it, but at small plastic strain and with narrow arms [6, 7]. They complement notched tests and do not replace them.
- **Recommendation** (*inference*): keep the deep-notched specimen at several angles as the baseline. Simulate three challengers: the spline notch at 45° [4], the D specimen [8] and the hourglass [7]. Rank by the error of the yield surface, noise and bias included, as #26 proposes. Do not rank by a spread indicator.

## Comparison

All are pulled by one machine. "Edge" is the share of area near a free edge, **our own estimate**, explained below.

| Specimen | Design and measure | States and directions | Largest strain | Tested? DIC | Edge | Practical problems | Dimensions |
|---|---|---|---|---|---|---|---|
| **Deep-notched**, 45 mm wide, R11 [5] | By hand | Mostly uniaxial tension [11, for a 40 mm version]; nothing near equibiaxial [5] | 98% of data below 10% (choice of last step) | Yes, DC04, 1.5 mm, 30, 45, 60°. Stereo 5 MP, 16 µm/px, noise 100 µε smoothed (Table 9) | 12% | Biaxial response not determined | [5, Fig. 2] |
| **Spline notch** ("Test C"), 22 mm wide [4, 9, 10] | Shape optimisation of the spread of strain I_T | Mostly between pure shear and uniaxial tension [4] | About 0.2 | Yes, 1.2 mm steel, 45 and 90°. 53 µm/px, noise 0.41% of grey range [9, Table A2] | 22% | Little data near equibiaxial, and the locus is wrong there [9, 10] | [9, Fig. 3] |
| **D**, 73 mm wide [8, 11] | By hand, iterated | Uniaxial tension and pure shear [11], some compression [1] | Not found as one number | Yes: 304L, 1.5 mm, three directions [8]; DP600, 0.8 mm, 45° [11] | 11 to 24% | High strain at edges and in a thin arm, where DIC may miss it; fails in that arm; two runs differed [11] | Drawings and outline coordinates, CC0 [8] |
| **Hourglass**, 40 mm wide, R3 [7] | By hand: arms at 55° balance to equibiaxial at the joints | Uniaxial, plane strain and equibiaxial | About 0.02 at the equibiaxial points | Yes, two steels, 1 mm, one direction, 3 repeats. 6 MP | 33 to 37% | An oblique arm necks at 3.5 mm (2.5 mm for the stronger steel), then the centre stops deforming | [7, Fig. 2] |
| **Perforated cross**, 30 x 70 mm, R1 [6] | By hand: biaxial centre, away from edges | Biaxial over the middle | Small; blamed for part of the error in Y_b | Yes, 304, 0.68 mm. Three cameras, 25 x 21 mm, noise 500 µε | 13 to 25% | Bridges buckle; outer bridges only 2 mm wide | [6, Fig. 2] |
| **Topology-optimised**, 93 mm wide [11, 12] | Topology optimisation of spread | Widest of its group: tension, shear, compression | Very local peaks | Yes, three steels, 0.8 to 1.5 mm, 45° | not estimated | **Buckles**, needs DIC on both sides; peaks too local for DIC | [11, Fig. 1] |
| **Interior spline notch** [13] | Optimisation of I_T | Uniaxial tension, shear, uniaxial compression | not noted | **Virtual only** | not estimated | Up to 14.5% difference of strain between FE and DIC, near the notch tip; only hardening was identified | In the paper |
| **Σ**, 40 mm wide [1] | By hand | Reaches compression locally | 0.15 (choice) | Original test not accessible; virtual in [1] | not estimated | Larger error in equilibrium than the notched shape after DIC [1, Fig. 15] | [1, Fig. 3] |

Cruciform specimens with ligaments [14, 15] are the best argued designs for Yld2000-2D, but need a biaxial machine. Two of their ideas carry over: low strain gradients at known stress states, and yield stresses and r-values as the unknowns. With these the fit converged in 3 to 5 iterations; with `alphas` it failed or stopped in a local minimum [14, exact virtual data].

**The edge estimate** (*inference*, from outlines rebuilt from the drawings; for D the published coordinates). Lower or single number: within 1.3 mm of a free edge, as in #37. Our demonstrator gives 17% this way, as counted there. The other number uses a band of 64 pixels, which is 1.3 mm at the demonstrator's scale, with the specimen filling a 5 MP image. A large specimen loses: the D has 11% within 1.3 mm, but 24% within the 3.0 mm which 64 pixels then cover. A small one gains: the spline notch falls from 22 to 15%. For the hourglass and the cross the numbers depend on the region chosen, and their outlines are approximate.

## Do the measures predict parameter error?

**Spread of states (I_T, KPI, rotation angle): a weak guide.**

- For: over three shapes, Hill48 error falls as I_T rises: 3.68, 3.13, 2.49% [4, Tables 4 and 6]. Three points, one material.
- Against: it hardly sees direction [4, Table 7]. The authors say that a larger I_T does not guarantee identifiability.
- Against: after synthetic DIC the ranking changes. The optimised shape has the highest I_T (0.329, notched 0.186) and the highest error in equilibrium from images without noise (2.41 against 0.046). With noise and smoothing the notched shape is still first (0.055) and the optimised second (0.46); with noise and no smoothing the D is just ahead of it (1.03 against 1.27) [1, Figs. 10 and 15]. The authors prefer the D as a compromise [1, sec. 4]. Noise itself raises I_T, by 33% for the notched shape [1, sec. 3.3].
- Against, on a real part: the D ranks above the notched shape by the indicator [11, 12], but its parameters predict a maximum punch force of 34.5 kN, the notched ones 40.9, measured 40.8. Even isotropic von Mises gives 37.7. The D also gives the ears of the cup the wrong sign at 45° [3].
- Authors often rank their own shape first by the quantity it was designed for. Gonçalves et al. say so of theirs [12]. The strain hull indicator of 2026 also puts its authors' shape first [16, abstract only].

**Collinearity index γ_K and eigenvalue ratio I_K: useful as a warning, not for fine ranking.** They flagged the D (γ_K = 94.8 for anisotropy, limit 20) and passed the notched shape (17.0) [3, Table 4], and flagged Yld2000-2D at 90° (83.7) but hardly at 45° (24.0) [4, Table 11]. Among good candidates γ_K ranks worse than I_T: summed squared rank differences 60, against 38 for I_T, 40 for I_K and 32 for the determinant measure ρ_K [4, Table 10]. ρ_K has no absolute limit. None of them contains noise or bias, and all depend on how the parameters are scaled.

**Covariance (Fisher information)** adds the noise. Bertin et al. used it for Hill48 from one test [17]. It assumes the model is right and the error random; it cannot see smoothing bias.

**What we should use** (*inference*), for #26:

1. Covariance from the Jacobian and the measured camera noise, mapped to yield stress and r-value against direction, plus equibiaxial yield stress. This is the rigidity map of #26. It does not depend on the choice of `alphas`.
2. Bias of the same quantities from the virtual chain: exact fields, then exact displacements, then DIC.
3. The score is the largest combined error over the surface, at an equal number of tests. γ_K is a cheap first filter; I_T is reported only to compare with papers.

**Limits of this evidence.** The cup study is one steel, nearly isotropic (mean r 0.999, Δr 0.085), from the group which also proposed the indicators. In it α7 and α8 come out as 0.800 and 1.195 (notched) and 1.199 and 0.851 (D) [2, Table 3]. *Inference*: some of these look like bounds at 0.8 and 1.2, so neither fit may be fully determined. The error in equilibrium in [1] is measured at the true parameters with three manual virtual fields: it shows bias, not parameter error, and sensitivity-based fields may rank differently.

## Shortlist

**Baseline: deep-notched at 45°, and sets 30+45+60 and 0+45+90.** Condition number for Yld2000-2D with total fields: 1450, 183 and 46 (#26).

| | Candidate | Why | Expected risk (*inference*) |
|---|---|---|---|
| 1 | **Spline notch at 45°** | Smallest published Yld2000-2D error for one uniaxial test: 2.4% from numerical fields [4], but **10.0% once DIC is simulated** [19, Table 2]; 8.6% on a real test with the exponent fixed [9, Table 6], 10.6% in a later fit [19, Table 4]. Near our size, so fine pixels. Tests the shape alone against the baseline | Nearly twice the baseline's edge share, with the strain peaks there. Equibiaxial still missing. Tight radii: about 1.6 mm in the lobes and 1.4 mm at the tongue between them, in our [later outline](specimen-shapes.md), so plane stress is doubtful at 1.5 mm |
| 2 | **D specimen**, 45° first | Different states: shear and compression. Same thickness as ours, exact outline, and real images in three directions free to use [8] | R2.5 slot is tight for 1.5 mm sheet. 3 mm edge band in one field of view. Peaks in the thin arm. 304L depends on rate and temperature, so the real data test DIC and edges, not DC04 parameters |
| 3 | **Hourglass**, added to a notched test | The only connected shape here with equibiaxial, plane strain and uniaxial tension in the middle. Its locus agreed with cruciform tests, given tensile data in three directions [7, sec. 6] | About 2% strain where it matters, a third of the area near edges. The middle arm is 5 mm wide. R3 at 1.5 mm is not clearly plane stress: consider scaling by 1.5 |
| 4 | **Perforated cross**, reserve for 3 | Best biaxial region: broad, uniform, away from edges. Y_b within 4% and r_b equal to the bulge test [6] | Made for FEMU at 12 points. VFM needs the force through the section, so also the 2 mm bridges, which are all edge. R1 breaks plane stress in 1.5 mm sheet |

**Not taken**: the topology-optimised shape (buckles, against plane stress and one-sided DIC), and the interior notch (virtual only, no anisotropy result).

## What to simulate first

The truth should be Yld2000-2D near DC04, not Hill48, since Hill48 is too easy to separate the shapes. This needs the UMAT planned as a later step in #28.

1. **Exact fields, no DIC.** Baseline at 45°, candidates 1 and 2 at 45°, and the pair deep-notched 45° + hourglass against the pair deep-notched 45° + 90°. Compute the rigidity map with the same noise and number of points. Drop shapes which do not beat the baseline.
2. **Exact displacements** through the default smoothing for the survivors. This shows edge bias, before any images are made.
3. **Stereo DIC with three noise seeds** for the best one and the baseline.
4. **A solid model with several elements through the thickness** for any tight radius, to check plane stress.

**What would change our mind.** The limits are proposals, to be fixed before the first run:

- *Change shape* if one test of a new shape at 45° has a largest surface error, noise and bias together, below that of three deep-notched tests, or half that of one.
- *Add a biaxial specimen* if deep-notched + hourglass halves the error of the equibiaxial yield stress against two or three notched tests, after step 2.
- *Keep the shape and stop* if the gain in step 1 is lost to bias in step 2. The next gain is then in the edges (#37), not the shape.

## The case against any change

- Several angles already improve the condition number 8 to 30 times (#26). No paper found shows a shape doing that.
- Ten deep-notched DC04 tests at 30, 45 and 60° exist (#39); a new shape needs new tests.
- Our largest known bias is at free edges, and most richer shapes have more edge or need coarser pixels.
- Against real steel, model error can dominate: with the spline notch, Hill48 was 16 to 23% off and Yld2000-2D 8.6 to 15.9% [10].
- **What it does not answer**: three notched angles still left the equibiaxial part open and needed a bulge test [5]. If that part matters for the use, more angles will not supply it. A bulge test may be simpler than a new uniaxial specimen.

## Sources

Read in full or nearly so, unless noted. DOIs were checked against Crossref.

1. Thoby et al. 2022, [10.1016/j.commatsci.2022.111260](https://doi.org/10.1016/j.commatsci.2022.111260), [postprint](https://hal.science/hal-03636642). [Note](../../docs/literature/thoby-2022-robustness-of-specimen-criteria.md).
2. Germain et al. 2025, ESAFORM, [10.21741/9781644903599-169](https://doi.org/10.21741/9781644903599-169).
3. Germain et al. 2025, IDDRG, [10.1051/matecconf/202540801075](https://doi.org/10.1051/matecconf/202540801075). [Note on 2 and 3](../../docs/literature/germain-2025-heterogeneous-tests-forming-validation.md).
4. Zhang et al. 2022, [10.1016/j.ijmecsci.2021.106891](https://doi.org/10.1016/j.ijmecsci.2021.106891). Results and conclusions.
5. Marek et al. 2020, [in this repository](../../reference/papers/marek-2020-experimental-validation.pdf). Relevant parts.
6. Maček et al. 2020, [10.3390/met10040542](https://doi.org/10.3390/met10040542).
7. Nishiwaki, Tsutamori, Hu 2025, [10.1088/1742-6596/3104/1/012032](https://doi.org/10.1088/1742-6596/3104/1/012032).
8. Jones et al. 2024, [10.1038/s41597-024-03949-y](https://doi.org/10.1038/s41597-024-03949-y); data, drawings and outlines, CC0, 287 GB in all: [10.25452/figshare.plus.25483534](https://doi.org/10.25452/figshare.plus.25483534).
9. Zhang et al. 2022, [10.1016/j.ijsolstr.2022.111543](https://doi.org/10.1016/j.ijsolstr.2022.111543). Sections 4.2 to 5. [Note](../../docs/literature/zhang-2022-identifiability-yld2000.md).
10. Zhang et al. 2022, [10.4028/p-m5q583](https://doi.org/10.4028/p-m5q583).
11. Gonçalves et al. 2025, [10.1007/s11340-025-01168-z](https://doi.org/10.1007/s11340-025-01168-z).
12. Gonçalves et al. 2023, [10.21741/9781644902479-123](https://doi.org/10.21741/9781644902479-123).
13. Conde et al. 2023, [10.1016/j.finel.2022.103866](https://doi.org/10.1016/j.finel.2022.103866). In part.
14. Starman et al. 2026, [10.4028/p-jz5rxd](https://doi.org/10.4028/p-jz5rxd). In part.
15. Starman et al. 2024, [10.21741/9781644903131-195](https://doi.org/10.21741/9781644903131-195).
16. Emami, Khan, Gross 2026, [10.1016/j.ijmecsci.2026.111271](https://doi.org/10.1016/j.ijmecsci.2026.111271). **Abstract only.**
17. Bertin, Hild, Roux 2017, [10.1016/j.crme.2017.04.001](https://doi.org/10.1016/j.crme.2017.04.001). Mostly.

18. Gonçalves et al. 2024, [10.1016/j.ijmecsci.2023.108821](https://doi.org/10.1016/j.ijmecsci.2023.108821). Results and conclusions. [Note](../../docs/literature/goncalves-2024-key-performance-indicators.md).
19. Zhang et al. 2023, [10.1016/j.ijsolstr.2023.112534](https://doi.org/10.1016/j.ijsolstr.2023.112534). Results and conclusions. [Note](../../docs/literature/zhang-2023-multiple-experiments.md).

Sources 18 and 19 were added after the first version. They weaken candidate 1 and leave the recommendation as it was.

**Not reached, though relevant**: Jones et al. 2018, the origin of the D and a covariance study with VFM ([10.1016/j.commatsci.2018.05.037](https://doi.org/10.1016/j.commatsci.2018.05.037)); Kim et al. 2014, the Σ ([10.1007/s11340-014-9879-x](https://doi.org/10.1007/s11340-014-9879-x)). The first could still change the ranking here.
