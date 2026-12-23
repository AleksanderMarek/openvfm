# Literature

What papers mean for this project: results we can use, and what they would change here. One note per paper, about a page. To add one, create `<first author>-<year>-<topic>.md` with the headings of the [first note](kumar-2025-femu-vfm-exact-sensitivities.md): What they did, Main results, What it means for us, Where we differ or disagree, Open questions, Reference. Give the section, table or figure for everything the paper states, mark our own inference as such, and add a row below. Put the PDF in [`reference/papers`](../../reference/papers/README.md) only if its licence allows redistribution; otherwise link to it.

| Paper | Year | About | The one thing to take from it | Note |
|---|---|---|---|---|
| Kumar, Seidl, Granzow, Yang, Fuhg, [FEMU and VFM with exact sensitivities](../../reference/papers/kumar-2025-femu-vfm-exact-sensitivities.pdf) | 2025 | FEMU against VFM on synthetic data, finite strain von Mises, exact gradients for both | Our forward derivatives are the right choice; what limits VFM is strain noise, not the gradient | [note](kumar-2025-femu-vfm-exact-sensitivities.md) |
| Marek, Davis, Pierron, [Sensitivity-based virtual fields](../../reference/papers/marek-2017-sensitivity-based-virtual-fields.pdf) | 2017 | The method, for small strain | Virtual fields built from the stress sensitivity put weight where each parameter acts | none yet |
| Marek, Davis, Rossi, Pierron, [Large deformation anisotropic plasticity](../../reference/papers/marek-2019-large-deformation-anisotropic-plasticity.pdf) | 2019 | The method for large deformation, with Hill48 and Yld2000-2D | First Piola-Kirchhoff work with sensitivity-based fields | none yet |
| Marek, Davis, Kim, Pierron, [Experimental validation](../../reference/papers/marek-2020-experimental-validation.pdf) | 2020 | Tests on DC04 steel | Published parameters for `data/dn45` (specimen DN-45-3) | none yet |
