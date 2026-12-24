# Which Yld2000-2D parameters can one test identify?

Zhang, Van Bael, Andrade-Campos, Coppieters, 2022. *Parameter identifiability analysis: Mitigating the non-uniqueness issue in the inverse identification of an anisotropic yield function.* Read: sections 4.2 to 5 and the appendix tables. The companion paper on the shape, Zhang et al. 2022 (IJMS), was read for its results and conclusions.

## What they did

- One uniaxial specimen, 22 mm wide, with a spline notch optimised for spread of strain (Fig. 3). Low carbon steel, 1.2 mm.
- FEMU for the eight `alphas` and the exponent M of Yld2000-2D, on virtual data from synthetic images, then on real tests at 90° (TD) and 45° (R45).
- Before fitting, computed the collinearity index γ_K for every subset of the parameters, and fitted only subsets with a low γ_K, holding the rest.

## Main results

- **Holding one parameter can matter more than anything else.** With the measured force as the load, R45, virtual: 8 free parameters give a mean error of 8.0% (γ_K = 45.8), 7 give 0.34% (γ_K = 5.8) (Table 5).
- **Real tests are much worse than virtual ones.** M held: mean error 8.6% at 45° (γ_K = 7.2) and 15.9% at 90° (γ_K = 42.3) (Table 6). At 45° α6 alone is 37% off. The authors say that the quality predicted by virtual tests cannot be reached in the real one, and name DIC, the material model and the boundary conditions.
- Different parameter sets can give practically the same strain field. The locus is wrong near equibiaxial tension, where the test has no data (sec. 4.2.3).
- Companion paper: at a fixed shape, turning the material from 90° to 45° lowers the error of Yld2000-2D from 38.7 to 2.4% (its Table 11). The spread indicator hardly changes with direction (its Table 7).

## What it means for us

- 45° first, for every new shape.
- A good γ_K is necessary, not sufficient: 7.2 went with an error of 8.6%.
- The authors plan yield stresses and r-values as unknowns instead of `alphas`. Starman et al. 2026 ([doi:10.4028/p-jz5rxd](https://doi.org/10.4028/p-jz5rxd)) did this and converged in 3 to 5 iterations where the `alphas` failed. *Inference*: worth trying for `data/dn45`, whose fit does not converge.
- The shape is a candidate in [specimen-geometries](../../studies/specimens/specimen-geometries.md).

## Where we differ or disagree

- Their score is the mean error of the `alphas`. Some of these change together, so we compare yield stress and r-value against direction instead. *Inference*: part of their 8.6% may be harmless.
- They get rid of a parameter by holding it at its reference value, which is unknown in practice. *Inference*: the 0.34% is therefore optimistic. `Yld2000Rolling` removes the one exact redundancy without such knowledge.
- γ_K contains no noise and no bias. The covariance does, at least for noise.

## Open questions

- What would sensitivity-based virtual fields give on this shape? They used FEMU only.
- How much of the real error is due to the model? Their Hill48 fit of the same tests is 16 to 23% off ([doi:10.4028/p-m5q583](https://doi.org/10.4028/p-m5q583)).

## Reference

International Journal of Solids and Structures 243 (2022) 111543. [doi:10.1016/j.ijsolstr.2022.111543](https://doi.org/10.1016/j.ijsolstr.2022.111543), CC BY-NC-ND; also [zenodo 6949328](https://zenodo.org/records/6949328). Companion: International Journal of Mechanical Sciences 214 (2022) 106891, [doi:10.1016/j.ijmecsci.2021.106891](https://doi.org/10.1016/j.ijmecsci.2021.106891); also on zenodo (10562507).
