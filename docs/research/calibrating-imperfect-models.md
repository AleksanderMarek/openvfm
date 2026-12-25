> Background for the epic on material identifiability, given by the author on 2026-12-23. Written by Claude from a conversation with the author, and kept as received. The epic lists the points to check before relying on it.

# Calibrating imperfect constitutive models on heterogeneous tests

Dec 23, 2026 · @Aleksander Marek

## The theorem behind the intuition

Calibrating a misspecified model on heterogeneous tests is not a heuristic preference — it is the only coherent position, because the estimator’s limit depends on the experimental design.

Under model misspecification the least-squares / ML estimator does not converge to “the true parameters” — there are none. It converges to the **pseudo-true parameter** (White 1982, QMLE):

```latex
\boldsymbol\theta^* = \arg\min_{\boldsymbol\theta} \int \ell(\boldsymbol\sigma; \boldsymbol\theta)\, d\mu(\boldsymbol\sigma)
```

where `μ` is the measure over stress space induced by the experimental design. The critical property:

- Correctly specified model: `θ* = θ_true`, **independently of μ**.
- Misspecified model: `θ*` is a **functional of μ**.

This reframes the whole debate. The question “which test should I calibrate on?” is meaningless for a correct model and unavoidable for a wrong one. Every argument the sheet-metal community has had about Hill48-r versus Hill48-σ is a symptom of this and nothing else.

## Spreading the error is the weaker half of the argument

The stronger half is epistemic: a heterogeneous fit converts unknown extrapolation error into measured interpolation error.

Fit Hill48 to `r0`, `r45`, `r90` and `σ0` and the system is exactly determined — zero residual by construction. The model error has not gone anywhere; it has been made **structurally invisible**. Inadequacy cannot be detected, cannot be bounded, and the error in biaxial or plane-strain prediction is pure unmeasured extrapolation.

Fit the same model to a heterogeneous field spanning those states and the system is over-determined, producing a **residual field**. The error is now bounded by something observable, over the region actually sampled. That trade is worth considerably more than the modest bias reduction from spreading alone.

The literature half-knows this: it is routinely noted that components experience multi-axial stress states during forming, that no yield criterion predicts anisotropy accurately across all loading paths, and that judging a criterion only by its in-plane yield-locus error can mislead. The standard response, though, is to add parameters to the model rather than to change the calibration measure.

## The honest objection: whose measure?

A heterogeneous specimen imposes a weighting on stress space, but that weighting is the **area fraction of material at each stress state** — an artifact of specimen geometry, not of the application.

The proposal as stated replaces a known-bad measure (three delta functions on the uniaxial ray) with an unknown-arbitrary one (whatever the cruciform happens to produce). If the target process is 80% plane strain, a specimen that is mostly uniaxial-with-some-shear spreads error **away** from where accuracy is needed. Spreading is only right when the application is spread.

This is also why stress-state entropy is the wrong design objective here. Maximum entropy targets uniform coverage, which is the right prior only for a general-purpose material card. For process-specific calibration the objective inverts:

```latex
\min_{\xi}\; D_{\mathrm{KL}}\big(\mu_{\text{specimen}}(\xi)\,\big\|\,\mu_{\text{process}}\big)
```

rather than maximising the entropy of the specimen measure.

So the sharpened version of the idea is not “heterogeneous is better” but **calibrate under the deployment distribution** — empirical risk minimisation under the target measure, with importance weighting as the covariate-shift correction.

The practical appeal: this needs no new specimen. Run the FEM of the target process once, extract the process measure over triaxiality and Lode angle (or over yield-locus position), then weight the existing cost functional by the density ratio. For VFM this is natural — weighting virtual fields to emphasise a target region of stress space is a modest extension of the sensitivity-based construction, not a new method.

## Better than spreading: resolve the error

Stop letting the parameters absorb model error at all. Add an explicit discrepancy term (Kennedy–O’Hagan style):

```latex
\boldsymbol\sigma_{\text{obs}} = \boldsymbol\sigma_{\text{model}}(\boldsymbol\theta) + \delta(\text{stress state}) + \varepsilon
```

and let the heterogeneous data map the discrepancy as a **field over stress space**. That gives three usable outputs instead of one:

- Parameters not contaminated by misfit.
- An empirical model-error map showing where Hill48 fails and by how much.
- An honest error bar to carry into process prediction.

Spreading smears this information; a discrepancy field preserves it. It also supplies a principled stopping rule for model complexity. If the discrepancy is structured and large in the region the process lives in, a better yield function is needed. If it is small and unstructured there, Hill48 is adequate for that process even though it is “wrong”.

## First experiment: a specification test

The design-dependence of the pseudo-true parameter is directly measurable, which turns it into a formal specification test — a Hausman test in all but name.

Calibrate the same model on two designs, A and B, with different stress-state measures. Under correct specification both estimators are consistent for the same parameter vector; under misspecification they converge to different pseudo-true values. Form:

```latex
T = (\hat{\boldsymbol\theta}_A - \hat{\boldsymbol\theta}_B)^{\mathsf{T}}\,\big[\mathrm{Cov}(\hat{\boldsymbol\theta}_A - \hat{\boldsymbol\theta}_B)\big]^{-1}\,(\hat{\boldsymbol\theta}_A - \hat{\boldsymbol\theta}_B)
```

asymptotically chi-squared under the null of correct specification. The covariance must use the correlated-noise covariance matrix, or the test rejects everything trivially.

Why it is worth running:

- It converts “the model is wrong” from a shrug into a number with a distribution.
- The eigendecomposition of the difference identifies **which parameter directions** carry the inconsistency.
- It is cheap — most groups already hold multiple calibration datasets.
- It supplies a metric the field currently lacks: nobody reports calibration-design dispersion, and it is likely large enough to be embarrassing for most published material cards.

## Costs to price in

Four costs, the last one specific to Hill48.

| Cost | What happens | Mitigation |
| --- | --- | --- |
| Transferability dies | No more “the Hill48 parameters of DC04” — only “calibrated for deep-drawing-like states”. That transferability was always fictional, but materials-database culture assumes it and reviewers will push back. | State the calibration measure alongside the parameters |
| Bias–variance, not free lunch | Heterogeneous residuals mix model error with DIC noise, FEM discretisation, boundary-condition error, friction and out-of-plane effects. Homogeneous tests give a clean measurement of the wrong quantity; heterogeneous gives a noisy measurement of the right one. | Quantify with the virtual-experiment pipeline — the winner is not obvious a priori for weakly-sensitive parameters |
| Conditioning degrades | With homogeneous tests each test constrains a different parameter nearly exactly, so inconsistency between them is invisible. With a rich test the parameters **compete** to absorb the same misfit: correlations rise, the FIM conditions worse, and the optimiser must resolve a conflict with no good resolution. A richer test with a wrong model can be harder to fit stably than a poor test. | The discrepancy term is partly a fix for exactly this |
| Entangled error sources | Heterogeneous tests are inherently non-proportional, and Hill48 with isotropic hardening cannot represent path dependence at all. The error being spread is yield-surface-shape error plus hardening-anisotropy error plus distortional-hardening error, entangled. | Argues for the discrepancy field: check whether the discrepancy correlates with path non-proportionality rather than with locus position |

## Sources

- [Modeling of Eyld2000-2d Anisotropic Yield Criterion Considering Strength Differential Effect and Analysis of Optimal Calibration Strategy](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10573253/) — Materials, 2023
- [Reshaping anisotropic behavior in metallic sheets under complex stress states](https://eldorado.tu-dortmund.de/server/api/core/bitstreams/3895a311-27dc-4e8d-a26e-4c6a7984af02/content) — TU Dortmund
- [A new anisotropic-asymmetric yield criterion covering wider stress states in sheet metal forming](https://www.sciencedirect.com/science/article/abs/pii/S0749641923001390) — Int J Plasticity, 2023

White (1982) on quasi-maximum-likelihood under misspecification, and Kennedy & O’Hagan (2001) on model discrepancy, are cited from standing knowledge rather than from a page opened here.
