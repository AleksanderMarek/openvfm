# Heterogeneous tests judged by a forming test

Germain, Gonçalves, Barret, Andrade-Campos, Thuillier, 2025. Two conference papers on one study: *Virtual forming based on model calibration from heterogeneous tests* (**A**, ESAFORM) and *Material Parameter Identification Based on Heterogeneous Testing: Validation in case of a forming process* (**B**, IDDRG, without Barret). Both read in full.

## What they did

- Identified Yld2000-2D (exponent 6) with Swift-Voce hardening for DP600 steel, 0.8 mm, from **one** test at 45°: once from the Notched specimen, once from the D specimen. Method: FEMU.
- A third set, "Iso", is von Mises with hardening from uniaxial and biaxial tension.
- Predicted the drawing of a cylindrical cup with each set (A), then drew cups and measured force, ears and height (B).

## Main results

| | Notched | D | Iso | Measured |
|---|---|---|---|---|
| Largest punch force, friction 0.07, kN (B, sec. 3.1) | 40.9 | 34.5 | 37.7 | 40.8 ± 0.09 |
| Same, friction 0.1 | 42.8 | 36.0 | 39.3 | |
| Cup height, mm (B, sec. 3.2) | 18.9 | 20.9 | 19.2 | 19.9 |
| γ_K for anisotropy, good below 20 (B, Table 4) | 17.0 | **94.8** | | |
| I_K for anisotropy, good below 2, moderate to 3 (B, Table 4) | 3.19 | **4.56** | | |

- **The D predicts the force worse than isotropic von Mises**, and its ears have the wrong sign at 45° to the rolling direction. The Notched set gives the ears rather well (B, sec. 3.2).
- Yet the D has the higher richness indicator, and its strain states overlap best with those of the cup (A, discussion of Fig. 6).
- The authors relate the poor result of the D to identifiability (B, sec. 3).
- The two yield surfaces agree near equibiaxial tension and differ most in shear (A, Fig. 4).

## What it means for us

- The only real test found of whether a spread indicator predicts the use of the parameters. It does not here; identifiability measures do.
- **Validate on a test the fit has not seen**, as done for the DC04 tests (#39). For us the bulge test and dogbones play the part of the cup.
- *Inference*: states like those of the application are not enough if the parameters cannot be told apart.

## Where we differ or disagree

- *Inference*: α7 and α8 are 0.800 and 1.195 (Notched), 1.199 and 0.851 (D) (A, Table 3). These look like bounds at 0.8 and 1.2, which neither paper mentions. Then the D result shows a failed fit, not the best that the specimen can give, and the Notched fit is not beyond doubt.
- *Inference*: they fit a hardening law and all eight `alphas`, which are redundant by one. We use `Yld2000Rolling` for this reason.
- The steel is nearly isotropic: mean r 0.999, Δr 0.085 (B, sec. 2). A strongly anisotropic steel might rank the shapes differently.
- The best friction coefficient is not known independently. The order of the predictions is the same at both values, but the agreement of 40.9 with 40.8 kN is partly luck. The Iso set has the best cup height of the three with D and Notched about equally wrong.

## Open questions

- Would the D do as well as the Notched with more starting points, or with seven parameters?
- The full identifiability study is in Gonçalves et al. 2024, [doi:10.1016/j.ijmecsci.2023.108821](https://doi.org/10.1016/j.ijmecsci.2023.108821), which we could not open.

## Reference

- **A**: Materials Research Proceedings 54 (2025) 1568-1576. [doi:10.21741/9781644903599-169](https://doi.org/10.21741/9781644903599-169), [hal-05062344](https://hal.science/hal-05062344), CC BY.
- **B**: MATEC Web of Conferences 408 (2025) 01075. [doi:10.1051/matecconf/202540801075](https://doi.org/10.1051/matecconf/202540801075), [hal-05102080](https://hal.science/hal-05102080), CC BY.
