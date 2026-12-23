# Ranking heterogeneous tests by indicators

Gonçalves, Oliveira, Thuillier, Andrade-Campos, 2024. *Key performance indicators for heterogeneous mechanical tests.* Read: section 4, conclusions and appendix tables.

## What they did

- Five uniaxial specimens at 45° to the rolling direction, simulated only: Notched, ShapeOpt (interior spline notches), Sigma, D and TopOpt (their own, by topology optimisation). DP600, 0.8 mm, Yld2000-2D with Swift hardening; Yld2004-18p for TopOpt, which leaves plane stress.
- Nine quantities for each: spread of strain and stress (I_t, I_b, S_LT, S_R), collinearity γ_K and identifiability I_K for hardening and for the yield criterion, and the mean difference of strain between FE and synthetic DIC. The ranking is their product (Eq. 21).

## Main results

- Overall: TopOpt 0.278, D 0.063, Sigma 0.049, ShapeOpt 0.0051, **Notched 0.0049, last** (Fig. 18).
- **Smallest DIC error: Notched, 0.74%.** Sigma 1.98, D 1.61, ShapeOpt 2.03, TopOpt 1.93% (Table 3). The errors are largest at strong gradients near free edges.
- **Collinearity: only Notched and TopOpt stay below the limit of 20 for the yield criterion** (Fig. 16, sec. 4.1.6).
- I_K: no test identifies the yield criterion well; TopOpt moderately, the other four not (Fig. 17).

## What it means for us

- It does not show that another shape gives better parameters: **no parameters were identified.**
- The same quantities favour the notched shape where they concern measurement and collinearity, and put it last where they concern spread.

## Where we differ or disagree

- **As printed, Eq. 21 multiplies by the DIC error, so a larger error raises the score.** The text mentions no inversion. *Inference*, from Table 3: dividing by it instead would lift Notched above ShapeOpt, but not above the others; the order of the first three stays.
- A product of indicators has no unit of parameter error, and three of them measure nearly the same spread.
- TopOpt is ranked first by the group which designed it, partly with the indicator it was designed for (they say so for I_b, sec. 4.1.3).

## Open questions

- Would the ranking survive a fit? Germain et al. 2025, from the same groups, fitted Notched and D and found the opposite order on a real part ([note](germain-2025-heterogeneous-tests-forming-validation.md)).

## Reference

International Journal of Mechanical Sciences 264 (2024) 108821. [doi:10.1016/j.ijmecsci.2023.108821](https://doi.org/10.1016/j.ijmecsci.2023.108821), CC BY 4.0. [Copy](../../reference/papers/goncalves-2024-key-performance-indicators.pdf).
