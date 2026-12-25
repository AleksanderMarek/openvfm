# FEMU against VFM with exact sensitivities (Kumar et al., 2025)

Places in brackets refer to the arXiv version. **[code]** marks what we read in the authors' repository, not in the paper. *Inference* marks our own conclusions.

## What they did

- **Model**: finite strain von Mises plasticity, F = Fe Fp, plane stress, Voce hardening `Y + S (1 - exp(-D p))`. Truth: E = 200 GPa, nu = 0.3, Y = 330 MPa, S = 1000 MPa, D = 10 (4.1, Appendix A).
- **Data**: synthetic only. A 0.84 x 1 mm plate with two offset notches of radius 0.16 mm, stretched by 7% in 8 uneven load steps (4.1, Fig. 3). About 4600 linear triangles **[code]**. The same FE model makes the data and serves FEMU, except in the tests of mesh and thickness.
- **Noise**: white, on displacements (0.01 pixel, 6.1e-6 mm) and force (0.25 N of about 500 N), at 0 to 5 times these levels (4.4, eq. 38). On their mesh, 1x is about 440 microstrain per component (*inference*, computed from the published mesh). The filter is moving least squares.
- **VFM**: one manual virtual field, `v_x = cos(pi (y - 1/2))`, `v_y = y²` (4.1).
- **Optimiser and software**: L-BFGS-B from SciPy (4.1; the logs of the timing test show an L-BFGS inside calibr8 instead **[code]**). FE and VFM in calibr8 (C++), with automatic differentiation.

## Main results

| Question | FEMU | VFM | Place |
|---|---|---|---|
| No noise, largest error, 3 or 5 parameters | 0 | 0.001%, 0.03% | Table 1 |
| Time, 3 / 5 parameters, min: finite differences | 21.1 / 60.1 | 1.38 / 5.03 | Fig. 5 |
| adjoint | 6.33 / 10.9 | 0.98 / 3.00 | Fig. 5 |
| forward | not run | 0.90 / 2.82 | Fig. 5 |
| 10 random starts, no noise | all reach the truth | all reach the truth | Table 2 |
| Noise 1x, unfiltered: Y, S, D error | -0.03, -0.05, -0.07% | +6.1, +21.6, -28% | Table 3 |
| Noise 1x, filtered | +0.04, +0.05, -0.3% | +0.8, +1.6, -2.9% | Table 3 |
| Power law fitted with Voce: force error, N² | 0.48 | 4.8 | Table 4 |
| Mesh 3x coarser than the data: Y, S, D error | +0.5, -0.4, -1.5% | -0.2, -1.1, +2.4% | Table 5 |
| Thickness 0.06 mm, plane stress assumed | +0.03, +0.3, -0.4% | 0.0, -0.8, +0.7% | Table 6 |
| Thickness 0.20 mm, plane stress assumed | +0.2, +1.0, -0.3% | -1.9, -5.9, +11% | Table 6 |

- At 2x and 5x without a filter, S in VFM ends on its bound of 2000 MPa (Table 3).
- Replacing `v_y = y²` by `v_y = y` hardly changes the errors: S = 1200 against 1216 MPa at 1x (Table 7).

## What it means for us

Ranked by value.

1. **Keep forward derivatives. Adjoint would not pay for any material we plan.**
   - *Paper*: forward cost grows with the number of parameters, adjoint cost does not, but adjoint needs the whole state history. A crossover exists; no number is given (3.2.2). Up to 5 parameters forward is faster, by 6 to 8% (Fig. 5).
   - *Inference*: an adjoint gives the gradient of one scalar. Levenberg-Marquardt needs the derivative of every residual, so one backward pass per load step and field. With 50 steps that is about 1275 steps per point, against 50 per parameter: equal near 25 parameters for one field. With one field per parameter, both grow alike and adjoint never wins.
   - *Inference*: adjoint with L-BFGS drops the Jacobian but needs more evaluations: 21 gradients for their 3 parameters and 58 to 60 for 5, to a tighter tolerance **[code]**, against 5 or 6 evaluations here. We pay about 1.2 ms per parameter on 1 thread (`docs/agents/records/hill48.md`, "Timings"). If a backward pass costs one or two stress passes and L-BFGS needs five times the evaluations, it breaks even at roughly 50 to 100 parameters. A rough estimate, relevant only for something like a neural network as hardening law.
   - **No change** to the solver. In JAX, use `jacfwd`, not `grad`.
2. **Work on strain noise, not on smoother virtual fields.**
   - *Paper*: VFM errors come from displacement noise; the filter cuts the error in S from 22 to 1.6%, while changing the manual field does nothing (Tables 3 and 7).
   - *Inference*: this is the bias we measured: yield stress too high, initial hardening too low (theirs S D is 13% low at 1x). It arises in the stress update, before any virtual field acts. Sensitivity-based fields reduce it here but do not remove it (H -17 instead of -23% at 200 microstrain).
   - **Suggestion**: keep the priority on issue 27 (how to choose the filter in space and time). Their moving least squares is of third order **[code]**, ours a local plane; we already compared orders (`docs/agents/records/smoothing-and-local-fits.md`, "Width and order"), so there is nothing new to try.
3. **E and nu can be identified together with the plastic parameters, but we do not.**
   - *Paper*: from noiseless data VFM recovers all five to 0.03% (Table 1). It never tries this with noise.
   - *Inference*: E matters here. 205000 instead of 200500 MPa moves H by 46 MPa on the FE displacements of `full_data`. In a joint fit E could absorb other errors: in `dn45` the first three steps disagree with the force by 2 to 12%.
   - **No change** (the user's decision): E and nu are identified separately, from elastic-only images or elastic unloading, and stay fixed in the optimisation loop.
4. **Their use of automatic differentiation is the recipe for the JAX route.**
   - *Paper*: write the constitutive equations as a residual `C(state, previous state, strain, parameters) = 0`, differentiate it with respect to each argument, then solve one small linear system per point and step (3.2.1, eqs. 27 and 28).
   - *Inference*: the Newton iterations are never differentiated, so the derivatives do not depend on how it converges.
   - **Suggestion**: use this form for new materials in JAX and check the hand-written kernels against it, Yld2000-2D first. A new material is then one residual function.
5. **Mind the thickness for new specimens.**
   - *Paper*: with plane stress assumed, VFM is within 2% up to 0.06 mm thickness, up to 2.2% off at 0.1 mm, and 2 to 11% at 0.2 mm (Table 6).
   - *Inference*: relative to the notch radius these are 0.4, 0.6 and 1.25. Our deep-notched shape has 1.5 / 13.5 = 0.11, which is safe. The `hole-notches` shape has 0.5 to 1.0; its data are plane stress by construction, but a real 1.5 mm specimen would carry an error of a few percent.
   - **Suggestion**: for the third specimen keep radii above about 4 mm, or check with a 3D model in `scripts/fe`.
6. **FEMU: no change as a method, but useful as a check.** Run the FE model once with the identified parameters and compare displacements and force, as in their Table 4. `scripts/fe` does this for von Mises and, with the UMAT `umat_hill.f`, for Hill48.

## Where we differ or disagree

- **Sensitivities: the same idea.** Both carry derivatives forward with the history term `dC/d(previous state)` and both work with first Piola-Kirchhoff stress. They solve for six unknowns per point, with F33 from the plane stress condition (Appendix A); we solve one scalar equation in plane stress variables, with derivatives by hand, and use ln U with a factor J. Neither includes a derivative of the virtual fields: theirs do not depend on the parameters, ours are held fixed.
- **Virtual fields**: sensitivity-based fields are cited (end of section 2, all three papers of 2017 to 2020) but not tested. So the study compares FEMU with VFM using one manual field, not with the best available VFM. *Inference*: better fields would narrow the gap under noise, not close it; see point 2.
- **FEMU gets exact boundary conditions in the noise test.** Section 2 says boundary values come from the measured displacements. In the published input files for the noise tests (E3), and for E1, E2, E4 and E5, they are the exact expressions 0 and 0.01 t; only the thickness test (E6) reads them from data **[code]**. *Inference*: FEMU's small errors under noise are a best case, since its model, mesh and boundary conditions are all exact.
- **One noise pattern.** The means in Table 3 are over ten starting points with one fixed random seed **[code]**. The ten VFM fits at 1x agree to 0.001 MPa in Y **[code]**, so they say nothing about scatter between noise patterns.
- **Weights in time.** The cost is weighted by the step size (eq. 22), so the last three of eight steps carry 86% of it and the first three, around first yield, 3% (*inference* from the step list). That may contribute to the poor Y and D under noise. We weight all steps equally.
- **Model error** is judged by the displacement and force errors FEMU minimises (Table 4), which favours FEMU. In Y, VFM is closer to the truth in both cases (342.8 against 353.8, and 336.9 against 343.3; truth 330). Over the whole curve FEMU is better, above all at large strain (Fig. 11).
- **Speed.** The hardware is not stated. *Inference* from the logs: 30 to 70 microseconds per point and step for forward VFM, against 0.007 to 0.026 here on one thread. So their factor of 4 to 7 between FEMU and VFM does not carry over to our code.
- **Optimiser.** Only L-BFGS is used, and no anisotropic material, so the paper does not help with the multiple minima of Hill48 and Yld2000-2D.

## Open questions

- How well does FEMU do with noisy boundary values? Not in the paper; their code could answer it.
- Would sensitivity-based fields change the ranking under noise? Not in the paper.
- Real data: not in the paper, which names this as a limit (section 5).
- We read the arXiv version. The journal version may differ and was not accessible.

**Code and data**: [github.com/sanjais37/calibr8](https://github.com/sanjais37/calibr8) (read at `5cd1f78`), MIT licence, a fork of [sandialabs/calibr8](https://github.com/sandialabs/calibr8). It has meshes, inputs and logs, but we found no displacement or force data: these come from running it, which needs a Trilinos build. We did not build it. Remaking their specimen with `scripts/fe` would need Voce hardening there and here. The current upstream code also has plane stress Hill48 and a 3D Barlat model with two linear transformations, but no Yld2000-2D by name; the Hill48 one could serve as an independent check.

## Reference

S. Kumar, D. T. Seidl, B. N. Granzow, J. Yang, J. N. Fuhg. *A comparative study of calibration techniques for finite strain elastoplasticity: Numerically-exact sensitivities for FEMU and VFM.*

- Read: [arXiv:2503.19782v1](https://arxiv.org/abs/2503.19782), 25 March 2025, [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/), [local copy](../../reference/papers/kumar-2025-femu-vfm-exact-sensitivities.pdf).
- Published: *Computer Methods in Applied Mechanics and Engineering* 444, 118159 (2025), [doi:10.1016/j.cma.2025.118159](https://doi.org/10.1016/j.cma.2025.118159), under Elsevier's terms.
