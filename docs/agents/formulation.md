# Decisions on the formulation

> For agents. People: see [the conventions](../conventions.md) and [the lessons](../lessons/README.md).

What was decided about the method and its defaults, with the evidence. Read the group which your work touches. "The user" is the author of the project: **a default which is the user's decision stays until they change it.** Datasets named here are in the skill `datasets`.

- [Large deformation and elastic parameters](#large-deformation-and-elastic-parameters)
- [Strain from displacements](#strain-from-displacements)
- [Bending](#bending)
- [Load steps and unloading](#load-steps-and-unloading)
- [Virtual fields](#virtual-fields)
- [Materials on the command line, and von Mises](#materials-on-the-command-line-and-von-mises)
- [Hill48](#hill48)
- [Yld2000-2D](#yld2000-2d)

## Large deformation and elastic parameters

- **Large deformation is data preparation.** The solver receives strain increments in the material frame, and virtual work weights which are mapped through F and R once, so the stress update is the same as for small strain. `src/reference/kinematics.rs` is the readable reference, `src/fast/prepare.rs` the fast version; `Problem::small_strain` and `Problem::large_deformation` choose between the formulations.
- **E and nu are fixed inputs to the plastic identification.** In practice they are identified separately, from elastic-only images or elastic unloading, not in the optimisation loop (the user's decision).

## Strain from displacements

- **Smoothing bias comes from edges.** A Gaussian average is biased wherever an edge cuts its window, so the command line fits planes by default (`local_fit::fitted_fields`, `LocalFit::linear(2.65)`, `Modes::All`); `specimen_fields` with `Smoothing` is the Gaussian. The filter in time (`--modes auto`) helps on the first specimen (independent image noise, sigma 2.7: H 1562 uniform, 1611 total, 1561 incremental, against 1395, 1467, 1270 with the Gaussian) but stays off, as it breaks incremental fields on the second. The Gaussian needs a trim of the loaded ends: untrimmed, `image_clean` loses 100 MPa of H, with the linear fit 6. `src/strain/local_fit.rs` has the rule for `sigma`, `src/strain/filter.rs` the fast filters behind both. `cargo run --release --example smoothing_study` compares methods; judge them on exact displacements too, since smoothing and noise bias cancel.
- **The local linear fit and its width are calibrated on one specimen.** On the second it still beats the Gaussian for uniform and total fields, but tight notches still bias Y0 by about -3% at the default width, even with exact displacements, and the automatic number of modes is too small for incremental fields (H +37%). See `docs/lessons/strain-fit.md` and `docs/lessons/smoothing-in-time.md`; with `--modes auto`, check incremental results against `--modes 12` and more.
- **`--method quadratic`** (`fitted_fields_at_edges`): local quadratics near edges, 1.5 times wider at outermost points. Largest flow curve error on exact displacements, uniform / total: 0.20 / 0.22% against 1.62 / 0.74% on the first demonstrator, 1.82 / 1.80% against 2.98 / 2.84% at tight notches. Not the default: with noise at tight notches total fields are equal (1.81 against 1.78%) and incremental ones worse. The default is the user's decision; see "Free edges" in `docs/agents/records/free-edges.md`.
- **Corners where a notch meets a loaded end do the harm at edges.** `--ends N` removes N rows at each loaded end after the fit, `--method by-edge` fits quadratics at notches and planes elsewhere (no better than quadratics everywhere). `--method quadratic --ends 8` with total fields was no worse than the default in every judged synthetic case, but this was seen after the decision, and real tests do not support it (0.61 against 0.55% on `image_noise1pc`; on DC04 removed rows turn good fits into false minima); with the uniform field and noise removed rows can double the error. The default is unchanged. See `docs/lessons/strain-fit.md`.

## Bending

- **Bending is removed by default** where there is a `Uz/` (`src/strain/bending.rs`, `--bending remove|remove:N|keep`): one polynomial in X and Y for W of each image, of order `Bending::DEFAULT_ORDER` = 3 (the user's choice; 2 to 4 are reasonable), do not replace it by local fits. It matters on real tests (35 to 215e-6 RMS of strain at the surface with order 4, less with 3) and costs a little on flat ones. See "Bending" in `docs/conventions.md` and "Bending removed" in `docs/agents/records/bending.md`. `studies/dc04/dc04.rs` keeps it in unless the route says `+4`.

## Load steps and unloading

- **Load steps**: refit with every second step left out; a change above 0.35% in stress or 0.035 in r, or fewer than 10 steps, means the result cannot be trusted. Not valid for incremental fields. The real DC04 tests fail it almost everywhere (5 of 38 fits pass), and twice the steps do not make repeats agree better: noise and a wrong model raise it as well. `--check-steps` of the command line does this (off by default, the user's decision; the numbers are guidance, not pass or fail; `src/strain/load_steps.rs`), `examples/load_steps.rs` is the study behind it. See `docs/lessons/load-steps.md`.
- **Spurious elastic unloading** (`Unloading`, `--unloading none|hold|extrapolate|hold-until-yield`, default none): what to do where noise makes a yielding point elastic for a step. Holding the stress removes much of the bias from strong noise and gains 1 to 2% in H with the default smoothing. It is wrong for tests which really unload, and makes residuals jump. See `docs/lessons/elastic-unloading.md`; the default is the user's decision.

## Virtual fields

- **Virtual fields** are `VirtualGradient`s. `Problem::set_virtual_fields` replaces them without preparing the strain again.
- **Sensitivity-based virtual fields** (`SensitivityFields`, `Problem::identify_with_sensitivity`; `--fields total|incremental`). Fields and residual scales ARE recomputed during the identification: first at the start point, then, by default (`UpdateRule::SELECTIVE`), at the accepted parameters once the next step would change every parameter by less than 10%, a threshold divided by 1.5 at each update (`--update every`: after every accepted step). Between updates they are held, and the Jacobian treats them as constant. Only the `fixed` fields of `studies/dc04` are never updated. `src/vfs/mesh.rs` has the virtual mesh and projection, `src/fast/sensitivity.rs` the rest. `tests/sbvf_reference.py` is an independent Python version and writes the test fixtures. Large deformation projects all four components of P, small strain matches engineering shear, so the fields differ even at small strain. Recorded, no longer checked by tests, at E = 205000 (`--youngs-modulus 205000` for `full_data`): `full_data` with large deformation, total 209.888 / 1547.76, incremental 208.453 / 1607.12 (MATLAB: 209.90 / 1547.32 and 208.49 / 1605.34); `full_data` with small strain, total 209.844 / 1301.19, incremental 208.301 / 1369.27 (MATLAB: 209.84 / 1301.37 and 208.33 / 1367.88); `exact_linear` 209.990 / 1599.96 and 210.007 / 1599.65.
- **The stress sensitivity perturbation is a tuning parameter** (`dX`, 15% in MATLAB), kept as a finite perturbation. Its size sets how many points near the yield transition are activated in the virtual fields, especially with incremental sensitivity: too small leaves few points and residuals sensitive to noise, too large blurs where the information is encoded. The optimiser's Jacobian is separate and uses exact derivatives.
- **The scale of the residuals is a tuning parameter for incremental fields** (`scaling_fraction`, 30% as in the 2020 reports, 15% in the 2017 paper). With white noise it decides whether they beat the uniform field; total fields hardly react. See "Tables 2 and 3 of the 2017 paper" in `studies/paper_2017/log.md`, which also has the likely fault behind the paper's H at high noise.
- **Synthetic tests on a borrowed strain field** use `Problem::set_balanced_stress`, because a force that balances the uniform field does not balance the others.

## Materials on the command line, and von Mises

- **`--yield mises|hill48|yld2000`** on the command line, with every hardening law (`src/cli/materials.rs`; the default is von Mises). Hill48 and Yld2000-2D start from six points and report stress and r against angle before the parameters. Checked with the FE tests of `studies/anisotropy_fe` at 30, 45 and 60 degrees: the same parameters as its programs.
- **Von Mises in the fast path** is `FastModel<P>` with `P` one of `LinearHardeningParams` (own kernel, `src/fast/kernel.rs`), `LudwikParams`, `SwiftParams` (`src/fast/mises.rs`); `--hardening linear|ludwik|swift|voce`, default linear, with `--start`, `--lower` and `--upper` in the order of the parameters. Not Hill48 with tied yield stresses, which gives the same results more slowly (`docs/agents/records/ludwik-hardening.md`).
- **Voce** (`VoceParams`, Y0, Yinf, C) works with all three yield criteria. It needs Yinf >= Y0 and C > 0; while C p stays below 0.4 only (Yinf - Y0) C is determined, so use it where the flow curve bends. See `docs/agents/records/voce-hardening.md`.
- **One test determines the flow curve, not Y0, K and n**: K and n correlate by 0.99. Compare flow curves over the strains reached, not parameters.

## Hill48

- **Hill48 in the fast path** is `FastHill<L>` with parameters `HillParams<L>`, `L` one of `LinearHardeningParams`, `SwiftParams`, `LudwikParams`. `Problem::with_material_angle` turns strain and weights once, so the kernel never rotates. Give `identify_tests` and `identify_tests_with_sensitivity` bounds.
- **The scalar reference of Hill48** is `src/constitutive/hill_plasticity.rs`.
- **One uniform field does not determine Hill48.** Sensitivity-based fields do, from almost any start. That needs a model which holds: on the real DN-60 tests total fields end at false minima. Fields of an isotropic material which stay fixed (`studies/dc04/dc04.rs`) are as good for several tests together and scatter 1.6 times more on one; if the two kinds disagree by more than noise, suspect the model or the test ("DC04 again" in `studies/dc04/log.md`). Tests at several angles with the uniform field do too, apart from one false minimum with a large residual. Neither removes the bias from strain noise.
- **One Hill48 test with the uniform field determines about three parameter combinations**, of five (linear) or six (Swift), and has several minima. Do not read a small residual as identified parameters; the numbers are in `docs/agents/records/hill48.md`.

## Yld2000-2D

- **Yld2000-2D in the fast path** is `Yld2000Params<L, A>` (law and `alpha_1..alpha_8`, `A` 6 or 8) and `Yld2000Rolling<L, A>` (law and `alpha_2..alpha_8`). A hardening law and all eight `alphas` are redundant by one: use `Yld2000Rolling`, whose law is the flow curve along the rolling direction, or hold the law with equal bounds. Written from the published equations. The user's MATLAB routine was based on a source by someone else with unknown licence: it is no longer in the repository, so do not bring it back from the history.
- **Judge Yld2000-2D by yield stress and r-value against angle, not by `alphas`**, some of which change together. A second set, `(2 a5, a6 / 2, a3 / 2, 2 a4)` in place of `(a3, a4, a5, a6)`, is exactly the same material. With exact data, total fields recover the material from one test at 45 degrees; the fit of `data/dn45` does not converge and is not established.
