# Conventions and assumptions

What you need to know to read the data, the equations and the results correctly. Each section ends with where the entry can be checked; `C` stands for `tests/conventions.rs`, which asserts the numbers of the worked examples. "MATLAB" is the original in `reference/matlab`.

[Units](#units) · [Axes, grids and load steps](#axes-grids-and-load-steps) · [Components and shear](#components-and-shear) · [Strain measures](#strain-measures) · [Bending](#bending) · [Frames](#frames) · [Stress and virtual work](#stress-and-virtual-work) · [Virtual fields](#virtual-fields) · [Residuals and SSR](#residuals-and-ssr) · [Material angle](#material-angle) · [Parameters](#parameters) · [Assumptions](#assumptions)

## Units

| Quantity | Unit |
|---|---|
| Coordinates, displacements, thickness | mm |
| `area` = cell area x thickness | mm³ |
| Force | N, total over the section, positive in tension |
| Stress, E, yield stresses, hardening moduli | MPa = N/mm² |
| Strain, plastic strain, `F` | none, not % or microstrain |
| Gradient of the uniform virtual field | 1/mm, so its virtual displacement 1 has no unit and work is in N |
| Material angle | degrees |

`area` holds the thickness already, so nothing multiplies by it again. It is the area of the undeformed sheet, in both formulations.

*Checked by `C::residual_is_internal_minus_external_work_in_newtons`, and by the area tests in `tests/displacement.rs`.*

## Axes, grids and load steps

- **1 is x, 2 is y.** x runs along a row of the grid, so with the column number; y runs along a column. Tension is along y, "vertical". The grid must be aligned with the axes.
- **Arrays are `[row, column]` = `[y, x]`**, in files (one line per row) and in memory.
- **The y direction is that of `Y.csv`**, whatever a picture shows. Rows may go up or down in y:

  | Datasets | y along the rows |
  |---|---|
  | `exact_linear`, `full_data`, `dn45`, the image datasets | decreases |
  | `fe_hole_notches`, `paper_2017_linear` | increases |

  `Uy`, `F12`, `F21`, all shear components and the material angle follow this y. If y is counted down the image, a positive shear or angle looks mirrored on the image. In `full_data_displacement`, y is the pixel row of the image times mm per pixel, so there it does. *MATLAB* handles only y decreasing along the rows in `deformationGradient.m`: its test of the direction (`if mean(diffY)`) is true for both.
- **Load steps are numbered from 0, and step 0 is already loaded.** The unloaded state is not in the data. Strain is zero there, so the first increment is the whole strain of step 0. MATLAB counts from 1.
- **Not measured** is an empty cell or NaN. In raw displacements the points with `X` and `Y` count, and such a point without displacement is an error. Elsewhere the fast path uses a point only if its strain, or `F`, is finite at every load step, and gives zero stress for the others.
- **`area.csv` does not mark the specimen**: in `exact_linear`, `full_data` and `dn45` it is filled over the whole grid.
- **Height of the region**: from outer edge to outer edge of the cells, `max(Y) - min(Y)` plus one pitch. `exact_linear`: 20.2 + 0.2 = 20.4 mm.

*Checked by `C::step_0_is_the_first_loaded_state`, `C::a_point_missing_at_any_step_is_left_out`; both directions of y in `tests/displacement.rs` and `src/vfs/mesh.rs`. The table was read from the files.*

## Components and shear

| | Order | Shear |
|---|---|---|
| Strain, stress in memory (`Tensor2D`) | 11, 22, 12 | tensor shear |
| `F`, virtual gradients, first Piola-Kirchhoff stress | 11, 12, 21, 22 | both components, no symmetry assumed |
| `VirtualField`, a symmetric virtual strain | 11, 22, 12 | tensor shear |

Stored strain `c12` is **tensor shear**, half the engineering shear, as in MATLAB. Abaqus gives engineering shear (`E12`, `LE12`), so halve it on the way in. Engineering shear `2 c12` appears only inside the solver: in Hooke's law, in the packed strain `(e11 + e22, e22 - e11, 2 e12)`, in the flow directions of Hill48 and Yld2000-2D, and in the projection on the virtual mesh for small strain.

**Example.** E = 200000 MPa, nu = 0.3, elastic, `c12` = 0.001, other strains zero:

- s12 = E / (1 + nu) x 0.001 = 153.846 MPa. If 0.001 were engineering shear, it would be 76.923.
- Work per mm³ with `G12` = 0.01, `G21` = 0.03: s12 (G12 + G21) = 6.154. The same as 2 s12 W12 with the virtual tensor shear W12 = 0.02.

*Checked by `C::strain_c12_is_tensor_shear`, `C::shear_work_counts_both_components`. That the strain in the public dataset is tensor shear: `stored_strain_is_ln_v_of_f` in `tests/public.rs`.*

## Strain measures

`F = I + du/dX`, so `F12 = du_x/dY`. `F = R U = V R`.

| Formulation | Strain | From |
|---|---|---|
| Large deformation, the default from displacements and from `F` | ln U, material frame | `F` |
| Small strain, from raw displacements | ln V, fixed axes | `F` |
| Small strain, from `F` (`--from F`, or a folder with `F/` and neither displacements nor `strain/`) | ln V, fixed axes | `F` |
| Small strain, from `strain/` (`--from strain`, or a folder with `strain/` and no displacements) | `strain/` as stored: ln V in `full_data` | the file |

ln U and ln V have the same principal values and differ by the rotation R. Increments are differences of total strain between load steps. *MATLAB* turns the increment of ln V to the material frame with the current rotation. This is the same only while R does not change: if it does, MATLAB's stress depends on the rotation, and the one here does not.

*Checked by `C::large_deformation_strain_is_ln_u_and_small_strain_ln_v`, `C::small_strain_from_displacements_is_ln_v`, `matlab_stress_changes_with_rotation_and_ours_does_not` in `tests/hill_plasticity.rs`.*

## Bending

- **W, in `Uz/`, is positive towards the cameras**, relative to the unloaded shape, in axes which tilt with the sheet. The cameras see the face on that side.
- **F in the middle of the sheet = F of the measured face + (h / 2) x second derivatives of W** with respect to undeformed X and Y, for all four components. The twist `w,12` goes to both `F12` and `F21`. This follows from `u_face = u_mid - (h / 2) grad w`. The strain of bending at the measured face is therefore `-(h / 2) w,ij`: a sheet whose middle comes towards the cameras is stretched there.
- **Second derivatives** are those of one polynomial in X and Y, order `Bending::DEFAULT_ORDER` (3) by default, fitted to W of the whole specimen in each image. A rigid shift or tilt has none.
- **Thinning is not bending.** The face recedes by `(t / 2) (1 - 1 / J)`, with J the in-plane determinant of `F`. This is added to W before the fit.
- J for the thinning comes from planes of sigma 1 grid point, however F is computed: wider ones, and the Gaussian, have errors at notches which look like bending.
- `t` is the thickness before loading, `h = t / J` the current one. The correction neglects terms of the order of the strain times itself, and takes elastic thinning as volume preserving, too.
- **On by default** wherever there is a `Uz/`; `--bending keep` leaves F of the face. Data without `Uz/`, and prepared data, are taken as they are.

**Example.** t = 1.5 mm, `w,22` = +0.001 / mm (the middle further from the cameras than the ends), `w,12` = 0.0002 / mm, not strained in its middle. The face has `F22` = 1 - 0.00075 and `F12` = `F21` = -0.00015; the correction returns the identity.

**DC04 data.** `data/dc04` and `data/dc04_w` have X to the right and **Y down the image**: their first row has the largest Y. Mirroring Y reverses the sign of the twist and of the shear together. Found by comparing displacements with those of MatchID, which agree within 0.003 mm.

*Checked by `C::w_is_positive_towards_the_cameras_and_bending_is_removed`; bent, twisted, stretched and thinning sheets in `tests/bending.rs`.*

## Frames

| Frame | Axes | What lives there |
|---|---|---|
| Specimen | fixed x, y | `X`, `F`, virtual gradients, force |
| Material frame | x, y turned with the material by R | ln U, stress update, stress returned for large deformation |
| Material axes | the material frame, turned further by the [material angle](#material-angle) | Hill48 and Yld2000-2D |

- `R = [[cos, -sin], [sin, cos]]` turns from x towards y.
- **For large deformation, returned stress is Cauchy stress s in the material frame**, called "specimen axes" in the code. The components in fixed axes are those of `R s R^T`. *MATLAB* returns them in fixed axes, as FE programs do for solid and plane elements; Abaqus shells use axes which turn with the material, like here. For small strain the frames are one.
- The rotation goes into the virtual field: `W = sym(R^T G F^-1 R)`. So the stress update knows no rotation, and `J s : W = P : G`.

**Example.** 200 MPa of tension along y, then a turn by 30 degrees from x towards y. E = 200000 MPa, nu = 0.3, elastic. `F = R diag(exp(-0.0003), exp(0.001))`.

| | 11 | 22 | 12 | 21 |
|---|---|---|---|---|
| ln U | -0.0003 | 0.001 | 0 | |
| ln V | 0.000025 | 0.000675 | -0.000563 | |
| Stress s, material frame (returned) | 0 | 200 | 0 | |
| Cauchy stress, fixed axes, `R s R^T` | 50 | 150 | -86.603 | |
| `P = J sigma F^-T` | 0 | 173.101 | -99.940 | 0 |

`P` is not symmetric. MATLAB uses its transpose, with 0 for 12 and -99.940 for 21.

*Checked by `C::large_deformation_strain_is_ln_u_and_small_strain_ln_v`, `C::stress_is_in_the_material_frame_and_work_is_first_piola_kirchhoff`, `superimposed_rotation_changes_neither_stress_nor_work` in `tests/large_deformation.rs`.*

## Stress and virtual work

- Stress is **Cauchy stress**, and so are yield stresses and hardening. The same holds for `*PLASTIC` in CalculiX, see `scripts/fe/README.md`.
- **Large deformation**: internal work is `sum(P_ij G_ij area)`, with `P = J sigma F^-T` and `G_ij = du_i/dX_j`. So `P12` goes with `du_x/dY` and `P21` with `du_y/dX`: the first index is the direction of the force, the second the normal of the undeformed section. Some books call the transpose the first Piola-Kirchhoff stress, or nominal stress.
- **Small strain**: `sum((s11 G11 + s22 G22 + s12 (G12 + G21)) area)`, without J.
- `J = exp((1 - 2 nu) / E (s11 + s22))`, the elastic volume change. It multiplies the work, not the stress returned. *MATLAB*: `det(F_2D) (1 + eps33)`.
- *MATLAB* computes `J F^-1 sigma`, the transpose of P, but pairs its 12 component with `du_1/dX_2`. So sensitivity-based fields get slightly wrong shear work there. The uniform field has only `G22` and is not affected. `docs/agents/records/sensitivity-fields.md` has the size of the effect.

*Checked by the example above, one component of `G` at a time; `work_and_stress_match_the_scalar_reference` in `tests/large_deformation.rs`.*

## Virtual fields

- A virtual field is a **displacement gradient** with respect to undeformed coordinates, not symmetric in general, plus the virtual displacement of the loaded edge along the pull. It is constant or varies with the load step.
- **Uniform field**: `G22 = 1 / height`, virtual displacement 1. *MATLAB* uses the half height and a displacement of 2, so twice the field and twice the residual.
- **Sensitivity-based fields** (one per parameter, in the order of the parameters) follow `S = sigma(p) - sigma(p with p_i (1 - dX))`: a lower parameter is subtracted from the reference. Incremental fields are zero at step 0.
- **Loaded edge**: the outer edge of the first row, moving as one along y and fixed in x. The outer edge of the last row is fixed. The virtual displacement is positive away from the last row, so force and displacement are both positive in tension, whichever way y runs. Which end the machine really moved does not matter in equilibrium.

*Checked by `C::residual_is_internal_minus_external_work_in_newtons`, `C::only_the_ssr_of_unscaled_fields_has_a_unit`, and the tests in `src/vfs/mesh.rs` and `src/fast/sensitivity.rs`.*

## Residuals and SSR

- **Residual = internal minus external virtual work**, one per field and load step. Positive means that the model is too strong, or the force too small. MATLAB uses the same sign in the cost function, but plots external minus internal.
- **SSR** is the plain sum of squared residuals over fields, steps and tests: no factor 1/2, no mean, no weights by test.
- **Uniform field, or your own**: not scaled. With a virtual displacement without unit, residuals are in N and SSR in N².
- **Sensitivity-based fields**: each field is scaled by one over the mean of its largest internal work values (`scaling_fraction`). Residuals and SSR then **have no unit**. Compare such an SSR only with one from the same fields and scale.
- The cost values in `reference/reports` are scaled too, also for the uniform field, so they do not compare with N². Those near 10, of the uniform field, include a constant 10 which MATLAB adds to the cost (`correctionFactor`).

**Example.** 200 MPa on a section of 3 x 1.5 mm is 900 N. With 890 N measured, the residual is +10 N and adds 100 N². A sheet of twice the thickness, with twice the force, has 4 times the SSR in N², and the same scaled SSR.

*Checked by `C::residual_is_internal_minus_external_work_in_newtons`, `C::only_the_ssr_of_unscaled_fields_has_a_unit`.*

## Material angle

**From the horizontal axis x to the rolling direction, positive towards y** (counter-clockwise if y points up). In degrees. The same as `ang` in MATLAB and the angle in the 2019 paper.

**In data: `material_angle` in `dataset.toml`**, or `--material-angle` for one mechanical test, is this angle. It must be between -180 and 180. Hill48 and Yld2000-2D stop without it; it is never taken as 0. The program prints it with the angle of the pull.

The pull is along y, so the angle between pull and rolling direction is **90 degrees minus the material angle**:

| Material angle | Pull along | Yield stress of the example |
|---|---|---|
| 0 | transverse direction | 160 = s22 |
| 30 | 60 degrees from rolling | 167.09 |
| 45 | 45 degrees from rolling | 173.11 |
| 60 | 30 degrees from rolling | 177.56 |
| 90 | rolling direction | 180 = Y0 |

**Example** for the last column: Hill48, Y0 = 180, s22 = 160, s33 = 210, s12 = 95 MPa.

- `Yld2000::yield_stress_ratio` and `lankford` take the other angle, from the rolling direction to the pull, as sheet metal tables do.
- **Check the meaning of specimen names.** "DN-30" in the 2020 paper is an "angle to the RD". If that is the angle of the pull, DN-30 needs material angle 60 and DN-60 needs 30. For DN-45 it makes no difference.
- **Two angles, do not mix them** (confirmed by the author). The number in a DN name is the angle between the **pull (y)** and the rolling direction. The **material angle, which is what the program takes**, is the angle from the **horizontal (x)** to material direction 1, the rolling direction. It is 90 minus the DN number: pass 60 for DN-30, 45 for DN-45, 30 for DN-60. The author's Abaqus models take the same angle as the program. To which side the rolling direction leans in the DC04 images is not known for certain. All specimens were probably speckled on the numbered face, so it should be the same for all tests of one angle; turning a specimen upside down does not change it.
- A mirrored grid turns 30 into -30. In plain tension along y that changes nothing; in a notched specimen, where the strain has shear, it does.

*Checked by `C::material_angle_runs_from_x_to_the_rolling_direction`, `C::material_angle_is_positive_from_x_towards_y`, `C::yield_stress_against_angle_counts_from_the_rolling_direction`; against the MATLAB algorithm in `tests/hill_plasticity.rs`.*

## Parameters

E and nu are never among the identified parameters. The order:

| Material | Parameters |
|---|---|
| Von Mises | those of the hardening law |
| Hill48 | those of the hardening law, then s22, s33, s12 |
| Yld2000-2D, `Yld2000Params` | those of the law, then `alpha_1..alpha_8` |
| Yld2000-2D, `Yld2000Rolling`, `--yield yld2000` | those of the law, then `alpha_2..alpha_8` |

| Hardening | `Y(p)` | Order |
|---|---|---|
| Linear | Y0 + H p | Y0, H |
| Swift | K (e0 + p)^n | K, e0, n |
| Ludwik | Y0 + K p^n | Y0, K, n |
| Voce | Yinf - (Yinf - Y0) exp(-C p) | Y0, Yinf, C |

**Voce.** Y0 and Yinf are in MPa, Y0 the initial yield stress and Yinf the one it saturates at. C has no unit: at p = 1 / C, 63% of the rise from Y0 to Yinf is reached.

- **Allowed**: Y0 > 0, Yinf >= Y0, C > 0. Yinf = Y0 is perfect plasticity, in which C has no effect. Softening (Yinf < Y0) and C <= 0 are errors: the return mapping of the fast path needs a law which is concave and nowhere decreasing. The scalar models do not check.
- **Which parameters the data determine** depends on C p. Below about 0.4 it is the initial slope (Yinf - Y0) C only: Yinf and C change together along a hyperbola, and for data without curvature Yinf ends on its upper bound. Compare flow curves, or use linear hardening.
- **On the command line**, the default starts are 200,400,10, 300,350,50 and 100,1000,3, and the bounds 10,10,0.01 and 2000,10000,1000. A fit which starts almost without hardening can end at a false minimum with C on its upper bound.
- **Sensitivity-based fields** lower every parameter by dX. If that puts Yinf below Y0, which happens for Yinf < Y0 / (1 - dX), Yinf goes up by dX instead. Sign and size of the change drop out of the scaled residuals.

*MATLAB's* Voce law takes the increase Yinf - Y0 instead of Yinf, and in `vonMises.m` a linear term as well.

- **Hill48 yield stresses**: s22 is tension along the transverse direction, s33 through the thickness (equal to equibiaxial tension), s12 shear in the rolling-transverse axes. Von Mises: s22 = s33 = Y0, s12 = Y0 / sqrt(3).
- **s11, tension along the rolling direction, is `Y(0)`**, because the flow curve is that of the rolling direction. MATLAB's separate s11 with Swift hardening adds a parameter but no freedom; `HillPlasticity::from_matlab_swift` converts. MATLAB also lists s11 first and the hardening parameters last.
- **Plastic strain p is equivalent plastic strain**, defined by equal plastic work, `s : dep = Y dp`. In an anisotropic material it equals the axial plastic strain in tension along the rolling direction, not along others.
- For `Yld2000Params` the scale of the `alphas` belongs to the hardening law, see [Formulation decisions](agents/formulation.md).

**Example.** The Hill48 material above with H = 1500, pulled along the transverse direction to p = 0.01: Y = 195, stress = 195 x 160 / 180 = 173.33 MPa, axial plastic strain = 0.01 x 180 / 160 = 0.01125.

*Checked by `C::parameters_have_a_fixed_order`, `C::plastic_strain_is_work_conjugate_to_the_flow_curve`, `C::voce_hardening_saturates_at_its_second_parameter`; Voce in `tests/voce.rs`; yield stresses and conversion from MATLAB in `tests/hill_plasticity.rs`.*

## Assumptions

What the solver takes for granted. No test can show that a specimen meets these; the last column says what to watch.

| Assumption | Where | Watch for |
|---|---|---|
| Plane stress, everything constant through the thickness | all material models, work | bending without `Uz/` (with it, see [Bending](#bending)), thick sheets, tight notches |
| Isotropic linear elasticity between Hencky strain and Cauchy stress | all, also with Hill48 and Yld2000-2D | |
| E and nu known, identified separately from elastic images or unloading | input | an error in E moves Y0 and H ([Young's modulus](lessons/youngs-modulus.md)) |
| Associated flow, isotropic hardening | all | reversed loading (Bauschinger effect) |
| No effect of rate or temperature | all | time does not enter at all |
| Unloaded, unstrained state before step 0, no residual stress | first increment | preload in the reference image |
| Strain path straight within a load step, backward Euler | stress update | few, large steps |
| Plastic flow keeps the volume, so J is elastic only | large deformation | damage, voids |
| Material turns with R of the polar decomposition | large deformation | large shear |
| Every elastic step is real | `Unloading::Elastic`, the default | noise |
| No real unloading | the options `hold`, `extrapolate`, `hold-until-yield` | tests with unloading steps |
| Quasi-static, no body forces | external work is force times displacement only | impact |
| Free sides, holes and notches; the force passes through every section across y | external work | |
| At the loaded edge, only the resultant along y counts | the virtual displacement there is uniform in y and zero in x | the distribution of the traction and any side force do no work, so neither needs to be known |
| The points stand for the whole region | sum over cells | missing or dropped points at edges, and cells which overlap the outline |

*Checked: the default of `Unloading` by `C::elastic_steps_are_taken_as_measured_by_default`, the options by `tests/unloading.rs`; associated flow by `tests/yld2000.rs` and the Lankford test in `tests/hill_plasticity.rs`; independence of the traction's distribution follows from the boundary conditions tested in `src/vfs/mesh.rs`. The rest was read from the code.*
