# Log: Hill48 on FE tests with a known material

Moved here on 2026-12-24 from a common log, text unchanged. "Above" and "below" may mean a section now in [`docs/agents/records`](../../docs/agents/records/README.md), since condensed, or in another study.

## Hill48 in equilibrium: FE tests of the deep-notched specimen

2026-12-24, issue 28. The known-material checks above borrow measured strain, which is not in equilibrium with the material. Here strain, stress and force come from one FE model with a Hill48 UMAT, pulled at 0, 30, 45, 60 and 90 degrees to the rolling direction.

### Design and expectations, committed before the first identification

- **Specimen**: Fig. 2b of the 2020 paper, 45 mm wide, notches of radius 11 mm centred on the edges, so 23 mm between them; `deep-notched` in `specimen.py`. This is not `double-notch`, the specimen behind `full_data`, which has notches of 13.5 mm and 18 mm between them. The measured DN-45-3 confirms it: its grid is 23.0 mm wide at the narrowest row, 17.6 mm high, with a pitch of 0.14 mm; the same are used here. The paper gives the whole length, 135 mm, but not that of the grips: 30 mm at each end is assumed, held along X too. Thickness 1.5 mm.
- **Material**: the published fit of DN-45-3: E = 200000, nu = 0.3, Y0 = 174.3, K = 504.4, n = 0.51, s22 = 176.7, s33 = 190.5, s12 = 106.3. Plane stress does not determine s13 and s23, so they have the isotropic value Y0 / sqrt(3) = 100.6 MPa.
- **Angles**: material angle = 90 - pull, so DN-30 is 60 and DN-60 is 30.
- **Fits**: starts (8), bounds and settings of [`protocol.md`](../dc04/protocol.md), F of the FE model at the grid points, no smoothing.
- **Error**: as in "Fixed against total fields with a known material": largest RMS difference of the flow curves in tension from 0.002 to 0.1, and of r, over every 5 degrees from 0 to 90. Parameters are reported but not judged.

| Check | Expected | Limit |
|---|---|---|
| Force residual of the uniform field at the truth, RMS over the largest force | 0.05% | 0.2% |
| Force through sections of the FE model against the reaction | 0.1% | 0.5% |
| Coarser mesh, 45 degrees: force | 0.1% | 0.3% |
| Exact F, total fields, one angle: stress; r | 0.3%; 0.02 | 1.0%; 0.05 |
| Exact F, total fields, several angles | 0.2%; 0.01 | 0.7%; 0.03 |
| Exact F, uniform field, several angles | 0.5%; 0.04 | 2.0%; 0.1 |
| Starts which end at the truth, total fields | 8 of 8 | reported |
| The same, uniform field, several angles | a false minimum with a large residual from some | reported |
| Uniform field, one angle | not determined | none |
| Displacements through the local fits, total fields | stress 1 to 2% low, r 0.1 | 3%; 0.2 |

Added after the results on exact F and exact displacements, before any image was made: stereo DIC with realistic noise (`--realistic`, `--noise 0.41 0.0385 SEED --vibration 0.02`), pulls at 30, 45 and 60 degrees, seeds 1 to 3, default local fit, total fields. Expected 1% in stress and 0.05 in r for one angle, less for all three; limit 3% and 0.2, as for displacements.

DN-60 alone is expected to be as good as the others. If it fails here, the method is at fault; if not, the failure of the real DN-60 comes from the material or the test.

### Result

**In short**

- **The method recovers Hill48 from a specimen in equilibrium, at every angle.** Exact data, total fields: at most 0.36% in stress and 0.017 in r for one angle, from 8 of 8 starts, with no false minimum. **DN-60 alone is as good as the others** (0.24%, 0.006), also with realistic stereo DIC (0.56 to 0.71%, 0.030 to 0.035).
- **So the failure of the real DN-60 is not explained** by equilibrium, the angle, the geometry, the fit of DIC displacements or noise of this kind. The material (not this Hill48) or that test remain. Which one was not tested.
- **Missed: 30+60 with the uniform field**, 5.6% and 0.22 against limits of 2% and 0.1. All eight starts end at the same wrong place. 45+60 and all larger groups are within.

### The UMAT and the FE model

| Check | Result | Limit |
|---|---|---|
| `umat_hill.f` against `HillPlasticity`, plane stress, 60 steps with a turning direction, 5 angles, 2 materials | 1.7e-8 MPa of up to 415 | 1e-5 |
| Tangent (6 x 6) against central differences, 5 angles, 2 materials, 40 random steps each | 2.3e-9 of the largest entry | 1e-6 |
| Element which stretches and shears while it turns by 60 degrees, 5 angles, against the update of ln U | below 0.001 MPa of 278 | 0.01 |
| Isotropic values against `*PLASTIC` with Ludwik, notched specimen, 20 steps | force 0.02%, stress 0.027 RMS, 0.28 MPa at most | 0.1%, 0.3, 5 |
| Force through 5 sections against the reaction, all angles and steps | 0.035% | 0.5% |
| Coarser mesh, 45 degrees (2044 against 5918 elements): force | 0.006% | 0.3% |
| the same: identified stress; r | 0.336 against 0.342%; 0.008 both | |
| Uniform field at the truth: RMS residual over the largest force | 0.09% (10 N) | 0.2% |
| Stress of the fast kernel from F at the grid points against FE | 0.24 to 0.28 MPa RMS, 99% below 1.1 to 1.3 MPa | |

- **Plane stress around the UMAT**, which is for solids: the strain through the thickness is iterated until that stress is below 1e-9 MPa; the other two shears are zero by symmetry.
- **The residual at the truth is the area of the region.** It is +0.10% at every angle and on both meshes. Cells which lie across the notch edge count as a whole or not at all, and here they add up to 0.14% too much. With the exact width of every row it is -0.04%, and total fields improve from 0.34 to 0.21% (45) and 0.24 to 0.12% (60).
- 5918 CPS8R, 23106 points x 50 steps. At the end: 11224, 11603, 11758, 11695, 11404 N for pulls at 0, 30, 45, 60, 90 degrees; largest strain 5.2 to 5.3% median, 11 to 12% maximum. The real DN-45-3 has 11821 N and about 5.5% median in F22.
- Time: 502 to 523 s of CalculiX for each of five models at once, 3 threads each, on a Ryzen 9 7950X, single run.

### Exact F

Truth: 174.3, 504.4, 0.51, 176.7, 190.5, 106.3; stress at 0.002 in tension at 0/45/90 degrees 195.50, 208.97, 198.34 MPa; r 1.314, 1.106, 1.402.

| Pull | Fields | Y0, K, n, s22, s33, s12 | Stress error, % | r error | Stress at 0.002, 0/45/90, MPa | r, 0/45/90 | Starts at the truth |
|---|---|---|---|---|---|---|---|
| 0 | total | 174.34, 503.88, 0.5108, 177.12, 190.82, 106.19 | 0.21 | 0.010 | 195.40, 208.74, 198.69 | 1.310, 1.114, 1.411 | 8 / 8 |
| 30 | total | 174.10, 503.23, 0.5105, 176.43, 190.42, 106.23 | 0.26 | 0.005 | 195.19, 208.75, 197.94 | 1.320, 1.107, 1.405 | 8 / 8 |
| 45 | total | 173.91, 502.22, 0.5102, 176.27, 190.37, 106.24 | 0.34 | 0.008 | 194.99, 208.80, 197.79 | 1.322, 1.105, 1.410 | 8 / 8 |
| **60** | total | 174.03, 503.06, 0.5104, 176.45, 190.42, 106.22 | **0.24** | **0.006** | 195.12, 208.76, 197.98 | 1.319, 1.107, 1.408 | 8 / 8 |
| 90 | total | 175.18, 508.32, 0.5122, 176.87, 191.27, 106.36 | 0.36 | 0.017 | 196.25, 208.96, 198.25 | 1.331, 1.117, 1.393 | 8 / 8 |
| 30+60 | total | 174.06, 503.13, 0.5105, 176.46, 190.44, 106.23 | 0.23 | 0.005 | 195.15, 208.77, 197.99 | 1.319, 1.107, 1.407 | 8 / 8 |
| 45+60 | total | 173.96, 502.57, 0.5103, 176.37, 190.40, 106.24 | 0.29 | 0.007 | 195.04, 208.79, 197.90 | 1.320, 1.106, 1.409 | 8 / 8 |
| 30+45+60 | total | 174.01, 502.82, 0.5104, 176.41, 190.42, 106.24 | 0.26 | 0.006 | 195.10, 208.78, 197.94 | 1.320, 1.106, 1.408 | 8 / 8 |
| all five | total | 174.17, 502.97, 0.5104, 176.58, 190.53, 106.21 | 0.20 | 0.004 | 195.26, 208.74, 198.10 | 1.318, 1.109, 1.406 | 8 / 8 |
| **30+60** | uniform | 166.66, 471.50, 0.5138, 169.01, 190.01, 108.93 | **5.56** | **0.220** | 186.01, 212.41, 188.77 | 1.510, 1.021, 1.622 | **0 / 8** |
| 45+60 | uniform | 175.15, 509.00, 0.5135, 177.08, 191.49, 105.59 | 0.78 | 0.039 | 196.08, 207.66, 198.37 | 1.330, 1.145, 1.401 | 8 / 8 |
| 30+45+60 | uniform | 173.76, 502.84, 0.5138, 176.15, 191.27, 105.84 | 0.73 | 0.036 | 194.40, 207.95, 197.22 | 1.347, 1.133, 1.438 | 8 / 8 |
| all five | uniform | 173.83, 503.20, 0.5139, 176.23, 191.26, 105.89 | 0.69 | 0.033 | 194.47, 208.02, 197.30 | 1.345, 1.131, 1.435 | 8 / 8 |

- **30+60 with the uniform field has a direction which hardly changes the forces**: its minimum has an SSR of 185 N² where the truth has 10320, mostly from the 0.1% of area. With the exact area the error halves to 2.5% and 0.08, still above the limit in stress. The two pulls lie symmetric about 45 degrees; a third angle removes the weakness.
- The expected false minimum of the uniform field with several angles did not appear in any of these groups.
- One angle with the uniform field does not determine the material, as expected: stress errors of the best fits 2.2 to 25%. At 45 degrees 5 of 8 starts end within 2% and 0.1, but the smallest SSR belongs to another minimum, 11% off.
- 8 starts take 1.0 to 1.1 s for one angle and 2.9 s for 30+45+60, 14 threads, single runs.

### Exact displacements through the local fits

Stress error in % / r error, total fields, 8 of 8 starts at one minimum in all cases:

| Pull | `linear` (default) | `quadratic` |
|---|---|---|
| 0 | 0.75 / 0.038 | **3.01 / 0.113** |
| 30 | 0.45 / 0.024 | 0.36 / 0.007 |
| 45 | 0.16 / 0.015 | 0.30 / 0.006 |
| 60 | 0.46 / 0.027 | 0.36 / 0.007 |
| 90 | 0.34 / 0.015 | **4.02 / 0.139** |
| 30+45+60 | 0.15 / 0.012 | 0.21 / 0.003 |
| all five | 0.13 / 0.010 | 0.18 / 0.002 |

- The default is within the limits everywhere. Its bias, 3% in Y0 at tight notches, is small here: these notches are wide.
- **`quadratic` misses the stress limit of 3% at 0 and 90 degrees alone.** Its residual at the truth is smaller than that of the plane there (6e-4 and 5e-4 against 1.2e-2 and 1.0e-2), so the data are better, but the fit still ends elsewhere: a pull along an axis of the material determines it less. The cause was not studied further.
  - *Added later on 2026-12-24 (#37)*: the cause is the four corners where a notch meets a loaded end. Exact F there alone gives 0.14 and 0.12% (0 and 90 degrees), and so nearly does removing 2 rows at each loaded end (0.16 and 0.38%). With realistic noise a single pull at 0 or 90 still fails with every fit. See `docs/agents/records/edges-by-kind.md`.
- Uniform field, `linear`: 30+60 7.8%, 0.30; 45+60 0.80%, 0.030; 30+45+60 0.73%, 0.024; all five 0.72%, 0.024.

### Stereo DIC with realistic noise

17282 points, 50 steps, seeds 1 / 2 / 3, default local fit, total fields; all starts end at the truth within the limits (3%, 0.2):

| Pull | Stress error, % | r error | `quadratic`: stress, % | r |
|---|---|---|---|---|
| 30 | 0.88 / 0.72 / 0.72 | 0.035 / 0.030 / 0.031 | 0.33 / 0.47 / 0.46 | 0.018 / 0.021 / 0.021 |
| 45 | 0.78 / 0.40 / 0.67 | 0.037 / 0.025 / 0.035 | 0.14 / 0.44 / 0.19 | 0.004 / 0.017 / 0.007 |
| **60** | 0.56 / 0.61 / 0.71 | 0.030 / 0.031 / 0.035 | 0.70 / 0.54 / 0.46 | 0.025 / 0.018 / 0.019 |
| 30+60 | 0.26 / 0.16 / 0.21 | 0.021 / 0.017 / 0.020 | | |
| 45+60 | 0.45 / 0.23 / 0.34 | 0.028 / 0.020 / 0.024 | | |
| 30+45+60 | 0.43 / 0.27 / 0.31 | 0.027 / 0.021 / 0.023 | 0.12 / 0.11 / 0.12 | 0.002 / 0.003 / 0.003 |
| 30+45+60, uniform | 0.89 / 0.82 / 1.11 | 0.063 / 0.059 / 0.052 | | |

Three repeats of a real angle differ by 2 to 3%, several times these errors.

### Limits

- One material, one specimen, one speckle pattern. Within a seed the three pulls have the same noise, so groups gain less from averaging than three real tests would.
- The FE material is the model which is fitted: nothing here says how a wrong yield criterion, bending, or edges damaged by cutting would show.
- The length between the grips is assumed. It changes the field in the region a little, not its equilibrium.
- s13 and s23 are assumed too, and act only on the small shear which the solids of CalculiX keep.

### Commands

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

2026-12-24, issue 44. The real DN-30, DN-45 and DN-60 give different Hill48 parameters, whereas a true Hill48 material gives the same from every angle (section above). **Question: is it because DC04 does not follow Hill48, so that each test sees another part of the yield surface?** Tested on FE data of a material which follows Yld2000-2D.

### Design and expectations, committed before the first identification

**Material**: Yld2000-2D of the 2020 paper, Table 4, first row: alphas 1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010, exponent 6, with the flow curve of its equation 25, 164 + 459 p^0.43. It comes from the dogbone tests at 0, 45 and 90 degrees and the bulge test, at a plastic work of 10 MPa, **not from a notched test**. So this material has the measured r-values (1.91, 1.35, 2.05) and equibiaxial stress. E = 200000, nu = 0.3. Specimen, mesh, pulls and load steps are those of the Hill48 data.

**Solids**: the plane stress function takes s11 - s33, s22 - s33 and s12, and the two shears through the thickness are added as in Hill48: `seq^2 = Yld(s11 - s33, s22 - s33, s12)^2 + 3 (s13^2 + s23^2)`, so both have the yield stress Y0 / sqrt(3). It is convex, of degree one, independent of pressure, and Yld2000-2D itself when s33, s13 and s23 are zero.

**Fits**: starts (8), bounds and settings of [`protocol.md`](../dc04/protocol.md), exact F, no smoothing. Hill48 with total fields is the main result; the fields which stay fixed (`symmetric_fields` of `studies/dc04/dc04.rs`) are the second. Groups: each of 0, 30, 45, 60, 90; 30+45+60.

**Inside and outside.** A stress state in material axes, up to its sign and size and the sign of s12, is a point on a hemisphere: theta is 0 for equibiaxial tension, 45 for uniaxial tension, 90 degrees for pure shear, and phi is the angle from the rolling direction to the major principal stress (0 to 90; the azimuth is 2 phi). Cells of 5 x 5 degrees. The plastic work of the true material, summed over points and steps of a test, gives a density per area of the hemisphere. **Inside** are the densest cells which together hold 90% of the plastic work, **outside** those not needed for 99%, and the rest counts as neither.

**Errors of a fit** in a direction of stress: (1) RMS relative difference of the stress magnitude at equal plastic work, at 20 values evenly from that of p = 0.002 to that of p = 0.1 in the truth; (2) angle between the directions of the plastic strain rate (components 11, 22, sqrt(2) x 12). Averaged as RMS over a region by area of the hemisphere. In tension against angle, errors are defined as for Hill48 above.

**Comparison with the real tests**: r at 0, 45 and 90 degrees for 30, 45 and 60 degrees of pull, less the mean over the three pulls: nine numbers, a pattern. With `real` from issue 44 (DN-30-1 1.50, 1.10, 0.91; DN-45-3 1.34, 1.12, 1.28; DN-60-1 0.98, 1.02, 1.66; **provisional** until issue 42 is merged): size c = <model, real> / <real, real>, and cosine of the two patterns. The clearest single numbers are r0(60) - r0(30) = -0.52 and r90(60) - r90(30) = +0.75.

| Statement | For the hypothesis | Against | Else |
|---|---|---|---|
| A. The angles differ as in the real tests | cosine at least 0.8, c from 0.5 to 2, both single differences with the real sign | c below 0.25 (negative included) or cosine below 0.3 | mixed |
| B. Each fit (30, 45, 60) is good inside its own region | stress error inside at most 2% and at most half of that outside, for all three | an error inside not smaller than outside | mixed; the direction of flow is reported beside it |
| C. The three fits part outside | RMS difference between two fits outside both regions at least twice that inside both, for all pairs | not larger outside | mixed |

A decides whether the wrong criterion *can* explain the real disagreement; B and C whether it does so in the way supposed. If total and fixed fields lead to different answers in A, the answer is mixed.

**Expected**

| Check | Expected | Limit |
|---|---|---|
| UMAT against the scalar reference; tangent; isotropic (exponent 2 or 4) against von Mises | as for `umat_hill.f` | 1e-5 MPa; 1e-6; 0.1% force, 0.3 MPa RMS |
| Force residual of the uniform field at the truth, RMS over the largest force | 0.1% | 0.2% |
| **Control**, Yld2000-2D (`Yld2000Rolling`), 30+45+60, total: stress in tension, r, equibiaxial stress | 0.3%, 0.03, 2% | 1%, 0.05, 5% |
| Control, one angle: stress; r | 0.5%; 0.05 | 2%; 0.15 |
| Control, one angle, inside its region: stress | 0.3% | 0.5% |
| Control, one angle, equibiaxial stress | poorly determined | none |
| Hill48, one angle: largest stress error in tension | 3 to 5% | none |
| Hill48, r | too low at 0 and 90 by 0.3 to 0.8 | none |
| Hill48, equibiaxial stress | off by 5 to 10% | none |

- If the control misses its limits for 30+45+60, the Hill48 fits are not interpreted.
- This material is almost symmetric about 45 degrees (r 1.91 and 2.05, stress 195.7 and 198.4 MPa at 0 and 90), so the fit of 60 must be about the mirror image of that of 30: r0(60) is about r90(30). The real numbers have this symmetry too (0.98 and 0.91; 1.66 and 1.50). It leaves only sign and size of the pattern open. Guess: the real sign, half the size or more. An effect of the test which is tied to the direction of the pull would have the same symmetry, so the symmetry itself is no evidence.
- With a true Hill48 material the r-values of 30, 45 and 60 differ by at most 0.005 at any of these angles on exact data, so differences above 0.03 come from the wrong criterion.
- **Stereo DIC** with realistic noise (30, 45, 60 degrees, seeds 1 to 3) only if A is not "against" with exact data. Expected then: the same pattern within 0.1 in r.

### Result

**Update, 2026-12-24, with bending removed from the real tests (issue 42).** By the rule set before the fits, **statement A is now mixed**, no longer "for": total fields still give the real pattern (size 0.83, cosine 0.97; 0.71 to 0.72 and 0.96 with noisy stereo DIC), but fixed fields miss the limit of 0.5 in size (0.48, cosine 0.97), and different answers from the two kinds of fields count as mixed. The direction of the effect is the same everywhere; its size is short of the real one, most of all with fixed fields. The r-values with total fields agree within 0.14. Real fits with fixed fields and bending removed would be the fair partner of the fixed fields here; their r-values are not recorded. The summary below was written with the provisional values.

**In short**

- **Yes, a material like this gives the real disagreement.** Hill48 fitted to FE tests of the dogbone and bulge material gives r-values which depend on the angle of pull as in the real tests: r0(60) - r0(30) is -0.54 against -0.52, r90(60) - r90(30) +0.67 against +0.75. Pattern: size 0.91, cosine 0.98 (total fields, statement A "for"). All nine r-values agree within 0.11, although no notched test was used to make the material. The real numbers are **provisional** until issue 42 is merged.
- **B holds: each fit is good in stress inside its own region**, 0.5 to 1.7% there against 3.2 to 4.1% outside. The direction of flow is less clear: 1.6 to 4.1 degrees inside, 3.7 to 5.9 outside.
- **C is mixed, by the rule set before**: the fits differ more in stress outside both regions than inside both, by factors of 1.9, 2.0 and 2.4, and the first two (1.87, 1.96) miss the limit of 2. In the direction of flow it is the other way round (factors 0.7 to 0.8): fits disagree most in what two tests share, which lies at the edge of each region.
- **With fixed fields the pattern is half as large**: A is "for" against the provisional values (size 0.53, cosine 0.98). Against the real fits with fixed fields, bending not removed, it is mixed (0.37, 0.86).
- **It survives stereo DIC with realistic noise**: size 0.78 to 0.79, cosine 0.97 to 0.98 for three seeds.
- **What this does not show**: that DC04 follows Yld2000-2D. It shows that the wrong criterion is enough to explain the disagreement, without a fault in the tests.

### The UMAT and the FE model

| Check | Result | Limit |
|---|---|---|
| `umat_yld2000.f` against `Yld2000Plasticity`, plane stress, 60 steps which turn and end equibiaxial, 5 angles, 3 materials (DC04; extreme, exponent 8; isotropic) | 1.8e-9 MPa of up to 385 | 1e-5 |
| Tangent (6 x 6) against central differences, 5 angles, 3 materials, 40 random steps | 4.5e-10 of the largest entry | 1e-6 |
| Isotropic, exponents 2 and 4, against `umat_hill.f`, six random components with pressure | 2.5e-11 MPa | 1e-5 |
| Isotropic, exponents 2 and 4, against `*PLASTIC`, notched specimen | force 0.02%; stress 0.026 RMS, 0.28 MPa at most | 0.1%; 0.3; 5 |
| Element which stretches and shears while it turns by 60 degrees, 5 angles | below 0.001 MPa of 283 | 0.01 |
| Force through 5 sections against the reaction, all angles and steps | 0.035% | 0.5% |
| Uniform field at the truth: RMS residual over the largest force | 0.087% (10 N), all angles | 0.2% |
| Stress of the fast kernel from F against FE | 0.21 to 0.22 MPa RMS, 99% below 0.95 to 1.07 | |

- 5918 CPS8R, 23106 points x 50 steps, forces at the end 11442, 11631, 11720, 11723, 11632 N for 0, 30, 45, 60, 90 degrees; 513 to 531 s for each of five models at once, 3 threads each, single run. The mesh is that of the Hill48 data; no coarser one was run.
- **Newton with the equations of the scalar reference**: for a given multiplier the stress is the minimum of a convex function, here of t = (s11 - s33, s22 - s33, s12); the shears through the thickness follow in closed form. Where principal values of X' or X'' coincide, the derivatives have limits, which are used.

### Control: Yld2000-2D on its own data

Total fields, exact F. Truth: stress at 0.002 at 0/45/90 degrees 195.7, 204.1, 198.6, equibiaxial 223.1 MPa; r 1.907, 1.350, 2.048.

| Pull | Stress error, % | r error | Equibiaxial, % | Stress inside, % | Stress at 0.002, 0/45/90 | r, 0/45/90 | Starts at the best, converged, of 8 |
|---|---|---|---|---|---|---|---|
| 0 | 0.35 | 0.149 | 2.97 | 0.20 | 195.3, 204.7, 198.4 | 1.905, 1.367, 2.197 | **0, 0** |
| 30 | 0.19 | 0.020 | 0.45 | 0.14 | 195.5, 203.8, 198.8 | 1.928, 1.339, 2.062 | 8, 8 |
| 45 | 1.01 | 0.033 | 0.30 | 0.23 | 197.6, 203.7, 197.9 | 1.940, 1.348, 2.040 | 8, 8 |
| 60 | 1.98 | 0.062 | 0.31 | 0.19 | 199.3, 204.2, 198.3 | 1.969, 1.358, 2.003 | 8, 8 |
| 90 | 0.95 | 0.130 | 0.28 | 0.13 | 194.0, 203.2, 198.3 | 1.777, 1.346, 2.053 | **3, 3** |
| 30+45+60 | **0.32** | **0.024** | **0.19** | 0.15 | 195.2, 203.9, 198.1 | 1.931, 1.351, 2.051 | 8, 8 |

- **Within all limits**, 60 only just (1.98 of 2%), so the Hill48 fits can be interpreted.
- 0 and 90 creep along a flat valley to the limit of 500 evaluations; no start converges at 0, five do not at 90, and the best at 0 is not a result. No false minimum, nothing on a bound.
- **The equibiaxial stress comes back within 0.5% from 30, 45 or 60 alone**, although no test gets near it. That was expected to be poorly determined. The model carries it there: with exact data the shape of the surface near uniaxial tension is enough.

### Hill48, by angle

Exact F. All 8 starts of every fit end at one minimum; none on a bound, no false minimum.

| Pull | Fields | Y0, K, n, s22, s33, s12 | Stress at 0.002, 0/45/90, MPa | Equibiaxial (truth 223.1) | r, 0/45/90 | Largest error in tension: stress, %; r | Force RMS, % |
|---|---|---|---|---|---|---|---|
| *truth* | | | 195.7, 204.1, 198.6 | 223.1 | 1.91, 1.35, 2.05 | | |
| 0 | total | 163.9, 456.2, 0.425, 131.9, 148.9, 92.5 | 196.3, 187.7, 155.7 | 177.3 (-21%) | 2.00, 0.80, 0.76 | 23.5; 1.29 | 0.03 |
| 30 | total | 169.2, 481.5, 0.437, 153.5, 168.9, 96.8 | 201.0, 199.5, 181.2 | 200.7 (-10%) | 1.53, 1.02, 0.99 | 9.6; 1.05 | 0.19 |
| 45 | total | 163.3, 465.2, 0.439, 165.4, 175.0, 98.3 | 193.8, 204.1, 196.5 | 208.7 (-6%) | 1.23, 1.09, 1.31 | 0.8; 0.74 | 0.30 |
| 60 | total | 152.0, 411.8, 0.435, 170.1, 169.9, 96.8 | 179.6, 200.1, 202.5 | 202.2 (-9%) | 0.99, 1.04, 1.66 | 9.1; 0.91 | 0.15 |
| 90 | total | 139.6, 362.6, 0.429, 166.8, 158.9, 94.0 | 164.8, 192.8, 199.2 | 189.2 (-15%) | 0.87, 0.93, 1.96 | 17.4; 1.04 | 0.04 |
| 30+45+60 | total | 167.0, 475.0, 0.436, 170.1, 176.9, 97.8 | 198.5, 203.9, 202.5 | 211.2 (-5%) | 1.16, 1.14, 1.26 | 2.3; 0.79 | 0.19, 0.15, 0.18 |
| 0 | fixed | 163.7, 454.9, 0.424, 131.2, 148.2, 92.3 | 196.4, 187.4, 155.1 | 176.6 | 2.01, 0.79, 0.75 | 23.8; 1.30 | 0.03 |
| 30 | fixed | 160.9, 476.8, 0.427, 153.8, 167.3, 95.3 | 194.4, 200.5, 185.2 | 202.7 | 1.41, 1.04, 1.15 | 5.9; 0.90 | 0.47 |
| 45 | fixed | 155.9, 459.5, 0.426, 158.3, 169.0, 96.0 | 188.5, 202.8, 191.6 | 205.5 | 1.27, 1.05, 1.36 | 2.4; 0.69 | 0.51 |
| 60 | fixed | 151.3, 433.5, 0.425, 162.7, 167.7, 95.1 | 182.3, 200.6, 197.0 | 203.5 | 1.11, 1.05, 1.55 | 6.2; 0.80 | 0.42 |
| 90 | fixed | 139.6, 362.8, 0.428, 166.6, 158.9, 93.9 | 165.0, 192.9, 199.2 | 189.4 | 0.87, 0.93, 1.96 | 17.2; 1.04 | 0.03 |
| 30+45+60 | fixed | 157.7, 464.5, 0.421, 162.1, 170.0, 94.1 | 191.6, 200.8, 197.4 | 207.8 | 1.19, 1.13, 1.35 | 1.2; 0.72 | 0.99, 0.42, 0.47 |

Inside and outside the stress states of each test (definitions above):

| Fit | Share of the hemisphere inside; theta, phi of 5 to 95% of the work | Stress error inside / outside, %, total | fixed | Direction of flow inside / outside, degrees, total | fixed |
|---|---|---|---|---|---|
| 0 | 4%; 28 to 42, 2 to 22 | 0.52 / 9.97 | 0.54 / 10.15 | 2.3 / 10.6 | 2.4 / 10.7 |
| 30 | 8%; 28 to 42, 12 to 48 | 1.74 / 4.11 | 0.73 / 3.30 | 4.1 / 5.9 | 2.1 / 4.6 |
| 45 | 8%; 28 to 42, 28 to 63 | 0.48 / 3.18 | 0.76 / 3.14 | 1.6 / 3.7 | 2.3 / 3.8 |
| 60 | 8%; 28 to 42, 42 to 78 | 1.49 / 3.70 | 0.70 / 3.07 | 3.5 / 5.2 | 2.1 / 4.3 |
| 90 | 4%; 28 to 42, 68 to 88 | 0.32 / 6.93 | 0.32 / 6.86 | 1.3 / 7.6 | 1.3 / 7.5 |
| 30+45+60 | 11%; 28 to 42, 18 to 72 | 0.24 / 4.28 | 0.68 / 3.48 | 1.5 / 3.9 | 1.7 / 3.7 |

| Two fits | Stress difference inside both / outside both, %, total | fixed | Direction of flow, degrees, total | fixed |
|---|---|---|---|---|
| 30, 45 | 2.00 / 3.73 | 1.07 / 1.77 | 5.3 / 4.1 | 3.2 / 2.3 |
| 45, 60 | 1.90 / 3.72 | 1.10 / 1.85 | 4.8 / 3.7 | 3.0 / 2.1 |
| 30, 60 | 2.15 / 5.12 | 1.22 / 2.92 | 10.7 / 7.7 | 6.1 / 4.4 |

- **What a test sees**: from uniaxial tension towards plane strain, and directions within about 20 degrees of the pull. Nothing near equibiaxial tension or shear.
- **Yield stress and r are right near the pull and wrong far from it.** Pulls at 0 and 90 have the right stress and r along their own axis within 0.6 MPa and 0.1, and are 43 and 31 MPa low across it.
- **Wrong guesses**: errors in tension of 3 to 5% were expected; they are 9 to 10% for 30 and 60 and 17 to 24% for 0 and 90. r at 90 from the pull at 30, and at 0 from 60, is 0.9 to 1.1 low, not 0.3 to 0.8.
- **Fixed fields spread the error more evenly inside the region** for 30 and 60 (0.7 against 1.5 to 1.7%) and differ less between angles, but leave 1.7 to 2.8 times the force error.

### Against the real tests

| r at 0/45/90 | 30 | 45 | 60 | Size, cosine | A |
|---|---|---|---|---|---|
| **FE, total** | 1.53, 1.02, 0.99 | 1.23, 1.09, 1.31 | 0.99, 1.04, 1.66 | | |
| FE, fixed | 1.41, 1.04, 1.15 | 1.27, 1.05, 1.36 | 1.11, 1.05, 1.55 | | |
| **Real, bending removed (order 4), prepared, total: DN-30-1, DN-45-3, DN-60-1** | 1.67, 1.02, 1.00 | 1.33, 1.08, 1.44 | 0.92, 1.02, 1.65 | total 0.83, 0.97; fixed 0.48, 0.97 | for; **mixed** |
| Real, issue 44, total, provisional, replaced by the row above | 1.50, 1.10, 0.91 | 1.34, 1.12, 1.28 | 0.98, 1.02, 1.66 | total 0.91, 0.98; fixed 0.53, 0.98 | for; for |
| Real, prepared, bending not removed (DN-60-1 fixed, as total fields fail) | 1.54, 1.08, 0.91 | 1.35, 1.11, 1.33 | 1.22, 0.98, 1.60 | total 1.05, 0.95; fixed 0.61, 0.95 | for; for |
| Real, raw, all sound tests of an angle, fixed, bending not removed | 1.52, 1.35, 0.71 | 1.45, 1.06, 1.49 | 1.20, 1.02, 1.73 | total 0.60, 0.82; fixed 0.37, 0.86 | for; mixed |

| Stress at 0.002, 0/45/90, MPa | 30 | 45 | 60 | s0(60) - s0(30) | s90(60) - s90(30) |
|---|---|---|---|---|---|
| FE, total | 201.0, 199.5, 181.2 | 193.8, 204.1, 196.5 | 179.6, 200.1, 202.5 | -21 | +21 |
| FE, fixed | 194.4, 200.5, 185.2 | 188.5, 202.8, 191.6 | 182.3, 200.6, 197.0 | -12 | +12 |
| Real, bending removed, total | 202, 200, 179 | 191, 207, 195 | 187, 208, 215 | -15 | +36 |
| Real, prepared, bending not removed | 206, 196, 181 | 194, 205, 194 | 189, 214, 200 | -17 | +19 |

- The pattern of the stress agrees less well: size 0.78, cosine 0.79 for total fields. The real 60 is 14 MPa higher at 45 degrees. With bending removed: size 0.67, cosine 0.86 for total fields, 0.38 and 0.89 for fixed ones.
- The last row of the first table was added after the results, to compare fixed fields with fixed fields. It weakens the answer for them.
- **Seen afterwards, not planned.** (1) The real fit of 30+45+60 has r = 1.16, 1.17, 1.27 (prepared); here it is 1.16, 1.14, 1.26. So Hill48 on notched tests gives r near 1.2 even though the material has 1.9, 1.35 and 2.05: the r-values which "no sound notched fit gives" are no contradiction. (2) The equibiaxial stress is 5 to 7% low from 45 and from 30+45+60; the real notched fits are 6 to 8% low in the bulge test.
- **The force does not reveal the wrong criterion**: it is matched within 0.15 to 0.3% by one Hill48 set, a tenth of the 1.6 to 2.4% left in the real tests. That part comes from something else.
- **Not explained**: the failure of the real DN-60 with total fields (negative r-values) and 45+60 without convergence, when bending is not removed. Here 60 reaches one plausible minimum from all starts.

### Through the local fit, and stereo DIC with realistic noise

Default local fit, total fields; 8 of 8 starts at one minimum in all Hill48 fits. r at 0/45/90:

| Data | 30 | 45 | 60 | Size, cosine |
|---|---|---|---|---|
| Exact displacements | 1.48, 1.02, 1.02 | 1.21, 1.08, 1.29 | 1.01, 1.04, 1.61 | 0.80, 0.98 |
| Stereo DIC, seed 1 | 1.46, 1.02, 1.02 | 1.20, 1.08, 1.27 | 1.00, 1.03, 1.60 | 0.79, 0.98 |
| seed 2 | 1.47, 1.02, 1.02 | 1.21, 1.08, 1.28 | 1.01, 1.03, 1.60 | 0.79, 0.98 |
| seed 3 | 1.46, 1.02, 1.02 | 1.20, 1.08, 1.27 | 1.01, 1.04, 1.59 | 0.78, 0.97 |

- Within 0.08 of the exact F, as expected (0.1). Smoothing takes most of the change, noise at most 0.02. With fixed fields: size 0.52 to 0.53, cosine 0.98.
- **Yld2000-2D from the same DIC data** (control, seeds 1 to 3): 30+45+60 returns stress within 0.4 to 0.5%, r within 0.10 and the equibiaxial stress within 0.1%, 8 of 8 starts. **One angle alone fails**: no start converges, and the ends are up to 56% off in stress, some on bounds. The one-angle result above holds for exact data only.

### Limits

- One material, one specimen. The alphas belong to a plastic work of 10 MPa; Table 4 has others for 25 MPa, and the real anisotropy changes with strain, which neither model has.
- The model is made of dogbone and bulge data of the same steel, so agreement was possible but not built in. An effect tied to the pull direction in the real tests could still add to it: the pattern has that symmetry for any material this symmetric about 45 degrees.
- The shears through the thickness are an assumption; the thin model keeps them small.
- "Inside" depends on the cells (5 degrees) and the shares (90 and 99%), which were fixed before.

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
