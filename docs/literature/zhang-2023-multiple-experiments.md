# One uniaxial and one biaxial full-field test together

Zhang, Yamanaka, Cooreman, Kuwabara, Coppieters, 2023. *Inverse identification of plastic anisotropy through multiple non-conventional mechanical experiments.* Read: sections 2, 4.3, 5.1, 5.2, conclusions and tables 1 to 4.

## What they did

- Test A: the spline notch, 22 mm wide, loaded at 45° (DD). Test B: a perforated cruciform on a biaxial machine.
- FEMU of the eight `alphas` and M of Yld2000-2D from one load step, on synthetic DIC and then on real tests.
- Several ways to weigh the two tests: equal contribution of each, removing points of B with the same strain state as A, and weights by how rare a strain state is.

## Main results

Mean error of the parameters:

| Data | A alone | B alone | A + B, equal | A + B, best weights |
|---|---|---|---|---|
| Synthetic DIC (Tables 2 and 3) | **10.0%** | 3.7% | 4.9% | 4.7% |
| Real tests (Table 4) | 10.6% | 7.1% | not given | 12.2% |

- A alone lacks plane strain and equibiaxial tension, and its locus is wrong there (sec. 4.3).
- Weights matter: removing overlapping points alone gave 14.8%, weighing strain states alone 9.8%, both together 4.7% (Table 3).
- On real tests the reference parameters fit worse than the identified ones (residual 55.8 against 23.8 for A), so the reference is not the truth there. The authors name the model as the main error: Yld2000-2D cannot follow the change of the work contours with strain.

## What it means for us

- **The spline notch at 45° gives 10% with synthetic DIC**, against 2.4% from numerical fields in the companion paper. Shape rankings from exact fields do not carry over.
- **The equibiaxial part needs a biaxial state from somewhere.** They needed a biaxial machine. We have a measured bulge test of DC04.
- When tests are combined, how they are weighed can matter as much as which they are. Our joint fits of #39 have no weights.

## Where we differ or disagree

- The mean error of the `alphas` ranks B alone before A + B, while the authors judge the yield locus of A + B better. That is one more reason to judge by yield stress and r-value, not by `alphas`.
- One load step only; we use all.

## Open questions

- Do weights by strain state help sensitivity-based fields, which already weigh points by information?

## Reference

International Journal of Solids and Structures 285 (2023) 112534. [doi:10.1016/j.ijsolstr.2023.112534](https://doi.org/10.1016/j.ijsolstr.2023.112534). Elsevier user licence, so the PDF is not in the repository.
