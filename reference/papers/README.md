# Papers

Unchanged copies. The three papers by Marek et al. are publisher versions, open access under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The paper by Kumar et al. is the arXiv version, under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). Notes on papers are in [`docs/literature`](../../docs/literature/README.md).

| File | Reference | Read it for |
|---|---|---|
| `marek-2017-sensitivity-based-virtual-fields.pdf` | A. Marek, F. M. Davis, F. Pierron. Sensitivity-based virtual fields for the non-linear virtual fields method. *Computational Mechanics* 60, 409-431 (2017). [doi:10.1007/s00466-017-1411-6](https://doi.org/10.1007/s00466-017-1411-6) | The method, for small strain |
| `marek-2019-large-deformation-anisotropic-plasticity.pdf` | A. Marek, F. M. Davis, M. Rossi, F. Pierron. Extension of the sensitivity-based virtual fields to large deformation anisotropic plasticity. *International Journal of Material Forming* 12, 457-476 (2019). [doi:10.1007/s12289-018-1428-1](https://doi.org/10.1007/s12289-018-1428-1) | First Piola-Kirchhoff work, Hill48 and Yld2000-2D, effect of smoothing |
| `marek-2020-experimental-validation.pdf` | A. Marek, F. M. Davis, J.-H. Kim, F. Pierron. Experimental validation of the sensitivity-based virtual fields for identification of anisotropic plasticity models. *Experimental Mechanics* 60, 639-664 (2020). [doi:10.1007/s11340-019-00575-3](https://doi.org/10.1007/s11340-019-00575-3) | The DC04 tests, one of which (DN-45-3) is `data/dn45` |
| `kumar-2025-femu-vfm-exact-sensitivities.pdf` | S. Kumar, D. T. Seidl, B. N. Granzow, J. Yang, J. N. Fuhg. A comparative study of calibration techniques for finite strain elastoplasticity: Numerically-exact sensitivities for FEMU and VFM. [arXiv:2503.19782v1](https://arxiv.org/abs/2503.19782) (2025) | Exact derivatives, FEMU against VFM; see the [note](../../docs/literature/kumar-2025-femu-vfm-exact-sensitivities.md) |
| `goncalves-2024-key-performance-indicators.pdf` | M. Gonçalves, M. G. Oliveira, S. Thuillier, A. Andrade-Campos. Key performance indicators for heterogeneous mechanical tests. *International Journal of Mechanical Sciences* 264, 108821 (2024), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [doi:10.1016/j.ijmecsci.2023.108821](https://doi.org/10.1016/j.ijmecsci.2023.108821) | Ranking of specimens; see the [note](../../docs/literature/goncalves-2024-key-performance-indicators.md) |

## Published values for DC04 (2020 paper)

Ludwik hardening, `Y = Y0 + K p^n`; stresses in MPa. E = 200 GPa and nu = 0.3 were assumed.

| Source | Y0 = s11 | K | n | s22 | s33 | s12 |
|---|---|---|---|---|---|---|
| Dogbone tests, yield stresses (Tables 2 and 3) | 164.0 | 459 | 0.43 | 166.3 | 201.2 | 94.1 |
| Dogbone tests, Lankford coefficients (Table 3) | 164.0 | 459 | 0.43 | 166.1 | 201.2 | 104.6 |
| DN-45-1, total sensitivity (Table 5) | 176.4 | 511.7 | 0.55 | 182.4 | 196.3 | 110.4 |
| DN-45-3, total sensitivity (Table 5) | 174.3 | 504.4 | 0.51 | 176.7 | 190.5 | 106.3 |
| DN-45-4, total sensitivity (Table 5) | 177.7 | 534.0 | 0.51 | 177.3 | 190.0 | 106.2 |

Deep-notched tests were made at 30, 45 and 60 degrees, dogbone tests at 0, 45 and 90.
