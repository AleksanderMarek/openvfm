# Log: Hill48 on FE tests with a known material

> For agents. People: see [the page on this study](README.md).

Condensed on 2026-12-25 to the evidence for the present conclusions. The full text is in commit `a907c47`: `git show a907c47:studies/anisotropy_fe/log.md`.

**Words.** *Total*: total SBVFs, fields and scales follow the parameters. *Fixed*: sensitivity fields of an isotropic material, computed once, never updated. A number such as 30 is the pull in degrees to the rolling direction; the material angle in the code is 90 - pull. Triples are values in tension at 0/45/90 degrees, stress in MPa at a plastic strain of 0.002. Starts (8), bounds and settings are those of the DC04 [`protocol.md`](../dc04/protocol.md). "Stress error": largest RMS difference of the flow curves in tension from 0.002 to 0.1, over every 5 degrees from 0 to 90; "r error": largest difference over the same angles.

## Hill48 in equilibrium: FE tests of the deep-notched specimen

2026-12-24, issue 28, `data/hill_dn`. Strain, stress and force come from one FE model with a Hill48 UMAT, unlike the known-material check on measured strain in the [DC04 log](../dc04/log.md#fixed-against-total-fields-with-a-known-material). Limits were committed before the first identification.

**In short**

- **The method recovers Hill48 from a specimen in equilibrium, at every angle.** Exact data, total fields: at most 0.36% in stress and 0.017 in r for one angle, from 8 of 8 starts, with no false minimum. **DN-60 alone is as good as the others** (0.24%, 0.006), also with realistic stereo DIC (0.56 to 0.71%, 0.030 to 0.035).
- **So the failure of the real DN-60 is not explained** by equilibrium, the angle, the geometry, the fit of DIC displacements or noise of this kind. The material (not this Hill48) or that test remain.
- **Missed: 30+60 with the uniform field**, 5.6% and 0.22 against limits of 2% and 0.1. All eight starts end at the same wrong place. 45+60 and all larger groups are within.
- **Missed: `quadratic` on exact displacements at 0 and 90 alone**, 3.0 and 4.0% against 3%.

### Set up

- **Specimen**: Fig. 2b of the 2020 paper, 45 mm wide, notches of radius 11 mm centred on the edges, so 23 mm between them; `deep-notched` in `specimen.py`, not `double-notch` (behind `full_data`). Region 17.6 mm high, pitch 0.14 mm, as measured on DN-45-3. Whole length 135 mm; the paper does not give the grips: 30 mm at each end is assumed, held along X too. Thickness 1.5 mm.
- **Material**: the published fit of DN-45-3: E = 200000, nu = 0.3, Y0 = 174.3, K = 504.4, n = 0.51, s22 = 176.7, s33 = 190.5, s12 = 106.3; stress 195.50, 208.97, 198.34, r 1.314, 1.106, 1.402. Plane stress does not determine s13 and s23: isotropic value, 100.6 MPa.
- 5918 CPS8R, 23106 points x 50 steps. Forces at the end 11224, 11603, 11758, 11695, 11404 N for 0, 30, 45, 60, 90; largest strain 5.2 to 5.3% median, 11 to 12% maximum. The real DN-45-3 has 11821 N and about 5.5% median.

| Check of UMAT and FE | Result | Limit |
|---|---|---|
| `umat_hill.f` against `HillPlasticity`, plane stress, turning direction | 1.7e-8 MPa of up to 415 | 1e-5 |
| Tangent (6 x 6) against central differences | 2.3e-9 of the largest entry | 1e-6 |
| Element which stretches and shears while it turns by 60 degrees | below 0.001 MPa of 278 | 0.01 |
| Isotropic values against `*PLASTIC`, notched specimen | force 0.02%, stress 0.027 RMS, 0.28 MPa at most | 0.1%, 0.3, 5 |
| Force through 5 sections against the reaction, all angles and steps | 0.035% | 0.5% |
| Coarser mesh, 45 (2044 elements): force | 0.006% | 0.3% |
| Uniform field at the truth: RMS residual over the largest force | 0.09% (10 N) | 0.2% |
| Stress of the fast kernel from F at the grid points against FE | 0.24 to 0.28 MPa RMS | |

- **Plane stress around the UMAT**, which is for solids: the strain through the thickness is iterated until that stress is below 1e-9 MPa.
- **The residual at the truth is the area of the region.** Cells across the notch edge count as a whole or not at all, and add up to 0.14% too much. With the exact width of every row, total fields improve from 0.34 to 0.21% (45) and 0.24 to 0.12% (60).

### Exact F

Limits: one angle 1.0%, 0.05; several angles 0.7%, 0.03; uniform field, several angles 2.0%, 0.1.

| Pull | Fields | Stress error, % | r error | Starts at the truth |
|---|---|---|---|---|
| 0 | total | 0.21 | 0.010 | 8 / 8 |
| 30 | total | 0.26 | 0.005 | 8 / 8 |
| 45 | total | 0.34 | 0.008 | 8 / 8 |
| **60** | total | **0.24** | **0.006** | 8 / 8 |
| 90 | total | 0.36 | 0.017 | 8 / 8 |
| 30+60 | total | 0.23 | 0.005 | 8 / 8 |
| 45+60 | total | 0.29 | 0.007 | 8 / 8 |
| 30+45+60 | total | 0.26 | 0.006 | 8 / 8 |
| all five | total | 0.20 | 0.004 | 8 / 8 |
| **30+60** | uniform | **5.56** | **0.220** | **0 / 8** |
| 45+60 | uniform | 0.78 | 0.039 | 8 / 8 |
| 30+45+60 | uniform | 0.73 | 0.036 | 8 / 8 |
| all five | uniform | 0.69 | 0.033 | 8 / 8 |

- **30+60 with the uniform field has a direction which hardly changes the forces**: its minimum has an SSR of 185 N² where the truth has 10320, mostly from the 0.1% of area. With the exact area the error halves to 2.5% and 0.08, still above the limit in stress. The two pulls lie symmetric about 45 degrees; a third angle removes the weakness.
- The expected false minimum of the uniform field with several angles did not appear in any of these groups.
- One angle with the uniform field does not determine the material, as expected: stress errors of the best fits 2.2 to 25%.

### Displacements, and stereo DIC with realistic noise

Stress error in % / r error, total fields, default local fit, limits 3% and 0.2. DIC: `--realistic`, `--noise 0.41 0.0385 SEED --vibration 0.02`, 17282 points, range of seeds 1 to 3. All starts end at one minimum.

| Pull | Exact displacements | the same, `quadratic` | Stereo DIC | the same, `quadratic` |
|---|---|---|---|---|
| 0 | 0.75 / 0.038 | **3.01 / 0.113** | | |
| 30 | 0.45 / 0.024 | 0.36 / 0.007 | 0.72 to 0.88 / 0.030 to 0.035 | 0.33 to 0.47 / 0.018 to 0.021 |
| 45 | 0.16 / 0.015 | 0.30 / 0.006 | 0.40 to 0.78 / 0.025 to 0.037 | 0.14 to 0.44 / 0.004 to 0.017 |
| **60** | 0.46 / 0.027 | 0.36 / 0.007 | 0.56 to 0.71 / 0.030 to 0.035 | 0.46 to 0.70 / 0.018 to 0.025 |
| 90 | 0.34 / 0.015 | **4.02 / 0.139** | | |
| 30+60 | | | 0.16 to 0.26 / 0.017 to 0.021 | |
| 45+60 | | | 0.23 to 0.45 / 0.020 to 0.028 | |
| 30+45+60 | 0.15 / 0.012 | 0.21 / 0.003 | 0.27 to 0.43 / 0.021 to 0.027 | 0.11 to 0.12 / 0.002 to 0.003 |
| all five | 0.13 / 0.010 | 0.18 / 0.002 | | |

- Three repeats of a real angle differ by 2 to 3%, several times these errors.
- **`quadratic` at 0 and 90 alone** fails by the four corners where a notch meets a loaded end: exact F there alone gives 0.14 and 0.12%, and so nearly does removing 2 rows at each loaded end (0.16 and 0.38%). With realistic noise a single pull at 0 or 90 fails with every fit. See [`edges-by-kind.md`](../../docs/agents/records/edges-by-kind.md) (#37).
- Uniform field: exact displacements 30+60 7.8%, 0.30, larger groups 0.72 to 0.80%, 0.024 to 0.030; DIC 30+45+60 0.82 to 1.11%, 0.052 to 0.063.

### Limits

- One material, one specimen, one speckle pattern. Within a seed the three pulls have the same noise, so groups gain less from averaging than three real tests would.
- The FE material is the model which is fitted: nothing here says how a wrong yield criterion, bending, or edges damaged by cutting would show.
- The length between the grips, s13 and s23 are assumed.

```sh
JOBS=16 scripts/fe/build_ccx.sh $HOME/.local/share/vfm-fe/envs/fe scripts/fe/umat_hill.f $HOME/.local/share/vfm-fe/umat_hill
export CCX_HILL=$HOME/.local/share/vfm-fe/umat_hill/ccx
CCX=$CCX_HILL scripts/fe/hill_dn.sh data/hill_dn <work> 3                                          # 9 minutes
CCX=$CCX_HILL PULLS=45 SIZES="2.0 0.7" scripts/fe/hill_dn.sh <coarse> <work of coarse> 6           # 2 minutes; then HILL_DN=<coarse>
uv run --project scripts/fe scripts/fe/section_force.py <work>/60
cargo test --release --test hill_umat -- --nocapture
CCX=<packaged ccx> uv run --project scripts/fe --with pytest pytest scripts/fe
cargo run --release --example hill_fe -- check
cargo run --release --example hill_fe -- fit total          # and fit uniform; fit total linear; fit total quadratic
uv run --project scripts/dic scripts/dic/stereo_images.py --realistic --calculix <work>/60 --roi 17.6 --margin 100 --output <images>/60
uv run --project scripts/dic scripts/dic/stereo_correlate.py --images <images>/60 --output data/hill_dn/dic1/60 --noise 0.41 0.0385 1 --vibration 0.02
HILL_DN=data/hill_dn/dic1 cargo run --release --example hill_fe -- fit total linear 30 45 60 30+60 45+60 30+45+60
```

## Hill48 fitted to a Yld2000-2D material, by angle of pull

2026-12-24, issue 44, `data/yld2000_dn`. The real DN-30, DN-45 and DN-60 give different Hill48 parameters, whereas a true Hill48 material gives the same from every angle. **Question: is it because DC04 does not follow Hill48, so that each test sees another part of the yield surface?** Definitions and rules below were committed before the first identification.

**In short**

- **A wrong yield criterion alone gives the disagreement of the real tests in direction; whether in full size is open.** By the rule set before the fits, **statement A is mixed**: with total fields the FE fits give the real pattern (size 0.83, cosine 0.97; r within 0.14), with fixed fields only half of it (0.48, 0.97; limit 0.5), and different answers from the two kinds count as mixed.
- **B holds: each fit is good in stress inside its own region**, 0.5 to 1.7% there against 3.2 to 4.1% outside. The direction of flow is less clear: 1.6 to 4.1 degrees inside, 3.7 to 5.9 outside.
- **C is mixed**: the fits differ more in stress outside both regions than inside both, by factors of 1.9, 2.0 and 2.4, and the first two (1.87, 1.96) miss the limit of 2. In the direction of flow it is the other way round (0.7 to 0.8): fits disagree most in what two tests share, which lies at the edge of each region.
- **It survives stereo DIC with realistic noise**: size 0.71 to 0.72, cosine 0.96 for three seeds, total fields.
- **What this does not show**: that DC04 follows Yld2000-2D. **Not explained**: the failure of the real DN-60 with total fields, and 45+60 without convergence. Here 60 reaches one plausible minimum from all starts.

### Set up and rules

**Material**: Yld2000-2D of the 2020 paper, Table 4, first row: alphas 1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010, exponent 6, with the flow curve of its equation 25, 164 + 459 p^0.43. It comes from the dogbone tests and the bulge test, at a plastic work of 10 MPa, **not from a notched test**. Truth: stress 195.7, 204.1, 198.6, equibiaxial 223.1 MPa; r 1.907, 1.350, 2.048. E = 200000, nu = 0.3. Specimen, mesh, pulls and load steps are those of the Hill48 data.

**Solids**: the plane stress function takes s11 - s33, s22 - s33 and s12, and the two shears through the thickness are added as in Hill48: `seq^2 = Yld(s11 - s33, s22 - s33, s12)^2 + 3 (s13^2 + s23^2)`.

**Inside and outside.** A stress state in material axes, up to its sign and size and the sign of s12, is a point on a hemisphere: theta is 0 for equibiaxial tension, 45 for uniaxial tension, 90 degrees for pure shear, and phi is the angle from the rolling direction to the major principal stress. Cells of 5 x 5 degrees. **Inside** are the densest cells which together hold 90% of the plastic work, **outside** those not needed for 99%.

**Errors in a direction of stress**: (1) RMS relative difference of the stress magnitude at equal plastic work, at 20 values from p = 0.002 to 0.1; (2) angle between the directions of the plastic strain rate. Averaged as RMS over a region by area of the hemisphere.

**Pattern**: r at 0, 45 and 90 for the pulls 30, 45 and 60, less the mean over the three pulls: nine numbers. Size c = <model, real> / <real, real>, and the cosine of the two patterns.

| Statement | For the hypothesis | Against | Else |
|---|---|---|---|
| A. The angles differ as in the real tests | cosine at least 0.8, c from 0.5 to 2, r0(60) - r0(30) and r90(60) - r90(30) with the real sign | c below 0.25 or cosine below 0.3 | mixed; also if total and fixed fields differ |
| B. Each fit (30, 45, 60) is good inside its own region | stress error inside at most 2% and at most half of that outside, for all three | an error inside not smaller than outside | mixed |
| C. The three fits part outside | RMS difference between two fits outside both regions at least twice that inside both, for all pairs | not larger outside | mixed |

This material is almost symmetric about 45 degrees, so the fit of 60 must be about the mirror image of that of 30. The real numbers have this symmetry too. An effect of the test which is tied to the direction of the pull would have the same symmetry, so the symmetry itself is no evidence.

**Checks of UMAT and FE, all within the limits**: `umat_yld2000.f` against `Yld2000Plasticity` 1.8e-9 MPa; tangent 4.5e-10; isotropic with exponents 2 and 4 against `umat_hill.f` 2.5e-11 MPa and against `*PLASTIC` 0.02% in force; section forces 0.035% (0.5%); uniform field at the truth 0.087% (0.2%); fast kernel against FE 0.21 to 0.22 MPa RMS. No coarser mesh was run.

### Control: Yld2000-2D on its own data

Total fields, exact F. Limits: 30+45+60 1%, 0.05, equibiaxial 5%; one angle 2%, 0.15, inside its region 0.5%. If 30+45+60 had missed them, the Hill48 fits would not have been interpreted.

| Pull | Stress error, % | r error | Equibiaxial, % | Stress inside, % | Starts at the best, converged, of 8 |
|---|---|---|---|---|---|
| 0 | 0.35 | 0.149 | 2.97 | 0.20 | **0, 0** |
| 30 | 0.19 | 0.020 | 0.45 | 0.14 | 8, 8 |
| 45 | 1.01 | 0.033 | 0.30 | 0.23 | 8, 8 |
| 60 | 1.98 | 0.062 | 0.31 | 0.19 | 8, 8 |
| 90 | 0.95 | 0.130 | 0.28 | 0.13 | **3, 3** |
| 30+45+60 | **0.32** | **0.024** | **0.19** | 0.15 | 8, 8 |

- 0 and 90 creep along a flat valley to the limit of 500 evaluations; the best at 0 is not a result.
- **The equibiaxial stress comes back within 0.5% from 30, 45 or 60 alone**, although no test gets near it. That was expected to be poorly determined. The model carries it there.
- **From stereo DIC** (seeds 1 to 3): 30+45+60 returns stress within 0.4 to 0.5%, r within 0.10 and the equibiaxial stress within 0.1%, 8 of 8 starts. **One angle alone fails**: no start converges, and the ends are up to 56% off in stress, some on bounds.

### Hill48, by angle

Exact F. All 8 starts of every fit end at one minimum; none on a bound.

| Pull | Fields | Stress | Equibiaxial (truth 223.1) | r | Largest error in tension: stress, %; r | Force RMS, % |
|---|---|---|---|---|---|---|
| *truth* | | 195.7, 204.1, 198.6 | 223.1 | 1.91, 1.35, 2.05 | | |
| 0 | total | 196.3, 187.7, 155.7 | 177.3 (-21%) | 2.00, 0.80, 0.76 | 23.5; 1.29 | 0.03 |
| 30 | total | 201.0, 199.5, 181.2 | 200.7 (-10%) | 1.53, 1.02, 0.99 | 9.6; 1.05 | 0.19 |
| 45 | total | 193.8, 204.1, 196.5 | 208.7 (-6%) | 1.23, 1.09, 1.31 | 0.8; 0.74 | 0.30 |
| 60 | total | 179.6, 200.1, 202.5 | 202.2 (-9%) | 0.99, 1.04, 1.66 | 9.1; 0.91 | 0.15 |
| 90 | total | 164.8, 192.8, 199.2 | 189.2 (-15%) | 0.87, 0.93, 1.96 | 17.4; 1.04 | 0.04 |
| 30+45+60 | total | 198.5, 203.9, 202.5 | 211.2 (-5%) | 1.16, 1.14, 1.26 | 2.3; 0.79 | 0.15 to 0.19 |
| 30 | fixed | 194.4, 200.5, 185.2 | 202.7 | 1.41, 1.04, 1.15 | 5.9; 0.90 | 0.47 |
| 45 | fixed | 188.5, 202.8, 191.6 | 205.5 | 1.27, 1.05, 1.36 | 2.4; 0.69 | 0.51 |
| 60 | fixed | 182.3, 200.6, 197.0 | 203.5 | 1.11, 1.05, 1.55 | 6.2; 0.80 | 0.42 |
| 30+45+60 | fixed | 191.6, 200.8, 197.4 | 207.8 | 1.19, 1.13, 1.35 | 1.2; 0.72 | 0.42 to 0.99 |

Fixed fields at 0 and 90 are as total ones.

| Fit | Share of the hemisphere inside; phi of 5 to 95% of the work | Stress error inside / outside, %, total | fixed | Direction of flow inside / outside, degrees, total | fixed |
|---|---|---|---|---|---|
| 0 | 4%; 2 to 22 | 0.52 / 9.97 | 0.54 / 10.15 | 2.3 / 10.6 | 2.4 / 10.7 |
| 30 | 8%; 12 to 48 | 1.74 / 4.11 | 0.73 / 3.30 | 4.1 / 5.9 | 2.1 / 4.6 |
| 45 | 8%; 28 to 63 | 0.48 / 3.18 | 0.76 / 3.14 | 1.6 / 3.7 | 2.3 / 3.8 |
| 60 | 8%; 42 to 78 | 1.49 / 3.70 | 0.70 / 3.07 | 3.5 / 5.2 | 2.1 / 4.3 |
| 90 | 4%; 68 to 88 | 0.32 / 6.93 | 0.32 / 6.86 | 1.3 / 7.6 | 1.3 / 7.5 |
| 30+45+60 | 11%; 18 to 72 | 0.24 / 4.28 | 0.68 / 3.48 | 1.5 / 3.9 | 1.7 / 3.7 |

| Two fits | Stress difference inside both / outside both, %, total | fixed | Direction of flow, degrees, total | fixed |
|---|---|---|---|---|
| 30, 45 | 2.00 / 3.73 | 1.07 / 1.77 | 5.3 / 4.1 | 3.2 / 2.3 |
| 45, 60 | 1.90 / 3.72 | 1.10 / 1.85 | 4.8 / 3.7 | 3.0 / 2.1 |
| 30, 60 | 2.15 / 5.12 | 1.22 / 2.92 | 10.7 / 7.7 | 6.1 / 4.4 |

- **What a test sees**: theta 28 to 42, from uniaxial tension towards plane strain, and directions within about 20 degrees of the pull. Nothing near equibiaxial tension or shear.
- **Yield stress and r are right near the pull and wrong far from it.** Pulls at 0 and 90 have the right stress and r along their own axis within 0.6 MPa and 0.1, and are 43 and 31 MPa low across it.
- **Wrong guesses**: errors in tension of 3 to 5% were expected; they are 9 to 10% for 30 and 60 and 17 to 24% for 0 and 90. r at 90 from the pull at 30, and at 0 from 60, is 0.9 to 1.1 low, not 0.3 to 0.8.
- **The force does not reveal the wrong criterion**: it is matched within 0.15 to 0.3% by one Hill48 set, a tenth of the 1.6 to 2.4% left in the real tests. That part comes from something else.

### Against the real tests

| r at 0/45/90 | 30 | 45 | 60 | FE total: size, cosine | FE fixed: size, cosine |
|---|---|---|---|---|---|
| **FE, total** | 1.53, 1.02, 0.99 | 1.23, 1.09, 1.31 | 0.99, 1.04, 1.66 | | |
| FE, fixed | 1.41, 1.04, 1.15 | 1.27, 1.05, 1.36 | 1.11, 1.05, 1.55 | | |
| **Real, bending removed (order 4), prepared, total: DN-30-1, DN-45-3, DN-60-1** | 1.67, 1.02, 1.00 | 1.33, 1.08, 1.44 | 0.92, 1.02, 1.65 | 0.83, 0.97: for | 0.48, 0.97: **mixed** |
| Real, prepared, bending as measured (DN-60-1 fixed, as total fields fail) | 1.54, 1.08, 0.91 | 1.35, 1.11, 1.33 | 1.22, 0.98, 1.60 | 1.05, 0.95: for | 0.61, 0.95: for |
| Real, raw, all sound tests of an angle, fixed, bending as measured | 1.52, 1.35, 0.71 | 1.45, 1.06, 1.49 | 1.20, 1.02, 1.73 | 0.60, 0.82: for | 0.37, 0.86: mixed |

- **The first comparison used provisional real values** (bending removed by a first version of issue 42) and gave "for" with both kinds of fields. The final values, first real row, changed the answer to mixed; the rule was not changed.
- The last row was added after the results, to compare fixed fields with fixed fields. It weakens the answer for them.
- **Fixed against fixed, bending removed (order 3, raw displacements, planes, all rows)**, calculated on 2026-12-25 from the r-values in the [DC04 log](../dc04/log.md#edges-on-the-real-tests), after all results: DN-30-1, DN-45-3, DN-60-1 size 0.56, cosine 0.91; all sound tests of each angle 0.43, 0.88. The 0.48 above sets fixed fields of the FE against total fields of the real tests, which is not like with like. The rule and its result, mixed, are unchanged. The page for people gives the range 0.43 to 0.83 as the result, since the question is how large the effect of a wrong model can be, not whether DC04 is this material (the user, 2026-12-25).
- **The pattern of the stress agrees less well**: with bending removed size 0.67, cosine 0.86 for total fields, 0.38 and 0.89 for fixed ones. The real stresses are 202, 200, 179 (30), 191, 207, 195 (45) and 187, 208, 215 (60).
- **Seen afterwards, not planned.** (1) The real fit of 30+45+60 has r = 1.16, 1.17, 1.27 (prepared); here it is 1.16, 1.14, 1.26. So Hill48 on notched tests gives r near 1.2 even though the material has 1.9, 1.35 and 2.05: the r-values which no sound notched fit gives are no contradiction. (2) The equibiaxial stress is 5 to 7% low from 45 and from 30+45+60; the real notched fits are 6 to 8% low in the bulge test.

**Through the local fit and stereo DIC**, total fields, 8 of 8 starts: r is within 0.08 of the exact F, as expected (0.1); smoothing takes most of the change, noise at most 0.02.

### Limits

- One material, one specimen. The alphas belong to a plastic work of 10 MPa; Table 4 has others for 25 MPa, and the real anisotropy changes with strain, which neither model has.
- The model is made of dogbone and bulge data of the same steel, so agreement was possible but not built in. An effect tied to the pull direction in the real tests could still add to it.
- The shears through the thickness are an assumption; the thin model keeps them small.

### Commands

The real values are in `REAL` of `studies/anisotropy_fe/yld2000_fe.rs`; `compare` uses the stored fits.

```sh
cp -r $HOME/.local/share/vfm-fe/umat_hill $HOME/.local/share/vfm-fe/umat_yld2000
JOBS=16 scripts/fe/build_ccx.sh $HOME/.local/share/vfm-fe/envs/fe scripts/fe/umat_yld2000.f $HOME/.local/share/vfm-fe/umat_yld2000
export CCX_HILL=$HOME/.local/share/vfm-fe/umat_hill/ccx CCX_YLD2000=$HOME/.local/share/vfm-fe/umat_yld2000/ccx
MATERIAL=yld2000 CCX=$CCX_YLD2000 scripts/fe/hill_dn.sh data/yld2000_dn data/yld2000_dn/work 3    # 9 minutes
CCX=<packaged ccx> uv run --project scripts/fe --with pytest pytest scripts/fe
cargo test --release --test yld2000_umat -- --nocapture
uv run --project scripts/fe scripts/fe/section_force.py data/yld2000_dn/work/45
cargo run --release --example yld2000_fe -- check
cargo run --release --example yld2000_fe -- control            # 1.5 minutes
cargo run --release --example yld2000_fe -- fit total          # then compare total, regions total; the same with fixed
cargo run --release --example yld2000_fe -- regions yld2000
uv run --project scripts/dic scripts/dic/stereo_images.py --realistic --calculix data/yld2000_dn/work/30 --roi 17.6 --margin 100 --output data/yld2000_dn/images/30
uv run --project scripts/dic scripts/dic/stereo_correlate.py --images data/yld2000_dn/images/30 --output data/yld2000_dn/dic1/30 --noise 0.41 0.0385 1 --vibration 0.02
YLD2000_DN=data/yld2000_dn/dic1 cargo run --release --example yld2000_fe -- fit total linear 30 45 60 30+45+60    # then compare total linear
```
