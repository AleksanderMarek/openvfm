# Log: the measured DC04 tests

Moved from `docs/perf-log.md` on 2026-12-24, text unchanged. "Above" and "below" may mean a section of that file, now in [`docs/records`](../../docs/records/README.md), or of another study.

## Hill48 on ten measured DC04 tests, 2026-12-23

Deep-notched tests at 30, 45 and 60 degrees to the rolling direction (issue 39), Hill48 with Ludwik hardening, E = 200000, eight starts per fit. Settings, error measures and what each source has seen were committed before the first fit: [`protocol.md`](protocol.md), with five later changes and their reasons. Unless stated: the author's prepared data and total sensitivity fields. "45" means the sound tests of that angle together (without DN-45-2, DN-30-3 and DN-60-3, which bent), "30+45" both angles.

**In short**

- **DN-45 alone reproduces the paper.** The curves agree within 2.5% RMS and the r-values within 0.15, inside the tolerances set before (3%, 0.2).
- **Two angles predict the force of the third within 2 to 5%**, the dogbone parameters only within 7 to 15%, no better than an isotropic material (7 to 9%). The fit for one of the three left-out angles, 30, did not converge.
- **No source predicts the bulge test**, which none has seen. To a strain of 0.1, notched fits are 7 to 9% off (low), dogbone parameters 10% (high). From 0.1 to 0.3 the dogbone parameters are better, 5% against 8 to 10%.
- **No sound notched fit gives the measured r-values**: 1.2 to 1.5 at 0 degrees against 1.89, and 0.9 to 1.5 at 90 against 2.08. The paper found the same. With one Hill48 set the forces, the r-values and the bulge test do not go together.
- **DN-60 alone and 45+60 fail with total fields**, and the check of the material angle did not confirm it. See below.

### Checks

| Fit of DN-45-3 | Y0 | K | n | s22 | s33 | s12 | Same minimum |
|---|---|---|---|---|---|---|---|
| `data/dn45`, 37 steps | 172.2 | 530 | 0.511 | 171.5 | 185.8 | 103.6 | 8 / 8 |
| New export, 39 steps | 172.6 | 539 | 0.517 | 172.1 | 186.5 | 103.9 | 8 / 8 |
| Paper | 174.3 | 504.4 | 0.51 | 176.7 | 190.5 | 106.3 | |

- The two exports have the same grid and forces but differ in F by up to 4.6e-3. `data/dn45` was smoothed with a Gaussian window of 12 points, which shifts F by half a grid point, the new file with the centred window of 13. Recomputing both from the raw displacements shows it. DN-45-1, DN-45-2 and DN-30-2 have the shifted window too.
- **The material angle is not confirmed by the fits.** DN-30-1, DN-45-3 and DN-60-1 together have the *largest* SSR with the right angles (60, 45, 30): 5.5e-2, against 3.1e-2 for (30, 45, 60). But the SSR of total fields cannot rank them, since exchanging rolling and transverse direction gives the same material and still moves it by 16 to 27%. With the same fixed fields for all cases (`lean`), all eight choices of sign lie within 6%. Alone, DN-60 prefers the right sign (SSR 20 to 31% lower), DN-30 the wrong one (6 to 12% lower). The material is nearly the same along and across the rolling direction, so the data hardly tell. The size of the angles is settled otherwise: the author's prepared file of each test stores it (`dataInfo.angle`: 60, 45, 30 for DN-30, 45, 60), in the convention used here. Its sign, which way the rolling direction leans in the images, rests on the author's setup.
- Force and displacement are synchronous in all ten tests. For DN-30-3 the file starts at image 20, where Table 7 says 11.

### Fits

| Tests | Y0 | K | n | s22 | s33 | s12 | Stress at 0.002, 0/45/90 | r, 0/45/90 | Same minimum |
|---|---|---|---|---|---|---|---|---|---|
| DN-30-1 | 176.6 | 551 | 0.470 | 156.6 | 171.7 | 96.7 | 206, 196, 181 | 1.54, 1.08, 0.91 | 8 / 8 |
| DN-30-2 | 163.2 | 474 | 0.391 | 148.8 | 161.0 | 90.2 | 205, 197, 185 | 1.43, 1.09, 0.95 | 8 / 8 |
| DN-30-3 (bent) | 195.2 | 594 | 0.559 | **80** | 99.5 | 94.6 | 214, 148, 85 | -2.81, 0.05, 0.35 | 2 / 8 |
| DN-45-1 | 176.5 | 491 | 0.513 | 178.3 | 191.6 | 107.0 | 197, 209, 199 | 1.30, 1.10, 1.36 | 8 / 8 |
| DN-45-2 (bent) | 165.5 | 550 | 0.559 | 170.4 | 186.3 | 107.3 | 182, 206, 188 | 1.37, 1.01, 1.58 | 8 / 8 |
| DN-45-3 | 172.6 | 539 | 0.517 | 172.1 | 186.5 | 103.9 | 194, 205, 194 | 1.35, 1.11, 1.33 | 8 / 8 |
| DN-45-4 | 180.0 | 541 | 0.534 | 179.4 | 193.9 | 109.0 | 200, 211, 199 | 1.34, 1.08, 1.32 | 8 / 8 |
| DN-60-1 | 87.6 | 168 | 0.605 | 198.7 | 110.0 | 103.9 | 91, 160, 213 | 0.39, 0.06, -3.26 | 3 / 8 |
| DN-60-1, next | 166.4 | 474 | 0.553 | 193.4 | 188.3 | 109.2 | 182, 207, 213 | 0.92, 0.99, 1.84 | |
| DN-60-2 | **80** | 139 | 0.574 | 206.4 | 97.2 | 100.1 | 84, 149, 224 | 0.31, -0.03, -2.74 | 3 / 8 |
| DN-60-2, next | 165.3 | 376 | 0.410 | 176.5 | 182.7 | 103.1 | 195, 213, 209 | 1.13, 1.07, 1.52 | |
| DN-60-3 (bent) | 91.8 | 173 | 0.662 | 215.8 | 112.9 | 105.7 | 95, 161, 228 | 0.35, 0.07, -3.29 | none converged |
| 30 | 169.2 | 507 | 0.429 | 152.2 | 166.2 | 93.4 | 205, 196, 183 | 1.50, 1.08, 0.94 | 8 / 8 |
| 45 | 171.2 | 481 | 0.496 | 173.8 | 187.8 | 105.5 | 193, 208, 196 | 1.32, 1.08, 1.42 | 8 / 8 |
| 60 | **80** | 142 | 0.591 | 200.9 | 98.9 | 101.8 | 84, 151, 217 | 0.34, -0.03, -2.69 | 8 / 8 |
| 30+45 | 173.2 | 499 | 0.467 | 169.4 | 182.3 | 101.3 | 200, 205, 196 | 1.33, 1.12, 1.21 | 8 / 8 |
| 30+60 | 171.4 | 489 | 0.478 | 176.3 | 187.6 | 104.8 | 196, 211, 202 | 1.25, 1.10, 1.42 | 8 / 8 |
| 45+60 | 146.7 | 350 | 0.465 | 162.5 | 182.4 | 108.4 | 166, 214, 185 | 1.40, 0.92, 2.52 | none converged |
| 30+45+60 | 176.0 | 486 | 0.463 | 179.8 | 187.0 | 102.3 | 203, 208, 208 | 1.16, 1.17, 1.27 | 8 / 8 |
| All ten | 180.0 | 505 | 0.480 | 183.5 | 189.8 | 103.7 | 206, 208, 210 | 1.14, 1.18, 1.24 | 8 / 8 |
| Set 1 (30-2, 45-3, 60-2) | 172.4 | 475 | 0.449 | 177.2 | 183.9 | 100.4 | 202, 206, 208 | 1.14, 1.18, 1.29 | 8 / 8 |
| Set 2 (30-1, 45-1, 60-1) | 180.3 | 500 | 0.467 | 183.3 | 188.6 | 102.3 | 208, 207, 211 | 1.11, 1.20, 1.20 | 8 / 8 |
| *Measured, dogbones* | | | | | | | 204, 221, 219 | 1.89, 1.38, 2.08 | |

Bold: on a bound. The stresses in the last row are the first readings beyond a plastic strain of 0.002.

- **DN-60 alone** ends in minima with negative r-values, which no metal has. A plausible one exists with 14 to 26% more SSR, but as fields and scales follow the parameters, the SSR does not decide between them.
- **45+60**: the eight starts stop at the limit of 500 evaluations at SSRs from 0.15 to 1.27, still changing after 19 to 49 updates of the fields. The numbers above are not a result.
- **Uniform field**: unusable for this. Of 23 fits only DN-45-1 reaches one minimum from all starts, with r-values near 0. Yet Set 2 predicts the unseen forces within 1.1 to 3.2%, with r-values of -0.2. **A small force error therefore says little about anisotropy.**

### Against the paper

| Test | Difference of Y0, K, n, s22, s33, s12, % | Tension at 0/45/90, RMS % | r here - paper, 0/45/90 | Mean difference from dogbones, % (paper's values) |
|---|---|---|---|---|
| DN-45-1, total | +0.1, -4.1, -6.7, -2.3, -2.4, -3.1 | 2.5, 1.2, 0.5 | +0.01, +0.02, -0.15 | 1.9 (2.4) |
| DN-45-3, total | -1.0, +6.8, +1.4, -2.6, -2.1, -2.3 | 1.2, 0.8, 1.1 | +0.04, 0.00, -0.07 | 1.3 (1.2) |
| DN-45-4, total | +1.3, +1.3, +4.7, +1.2, +2.0, +2.7 | 1.3, 0.2, 1.5 | +0.04, -0.02, +0.03 | 1.2 (1.3) |
| DN-45-1, by hand | +7.5, +8.8, -6.0, -4.2, +0.3, -3.2 | 11.8, 0.5, 2.7 | +0.09, +0.12, -0.61 | 4.9 (6.2) |
| DN-45-3, by hand | +4.7, +17.9, -1.3, -4.1, +3.0, -3.0 | 9.3, 2.5, 1.2 | +0.05, +0.14, +34.6 | 15.1 (17.9) |
| DN-45-4, by hand | -31.0, -42.9, +9.6, +82.7, +13.3, +3.5 | 37.9, 3.9, 94.2 | +5.60, +0.16, -11.5 | 18.4 (19.5) |

- "By hand" are the three fields of equations 26 to 28. The first two tests come close to the published sets; the third does not. Its published s22 is exactly 100.0, which looks like the bound in the author's script.
- The last column applies one definition to both sets of parameters. The paper prints 2.7, 1.4 and 1.2% for the first three, over a range of strain it does not state.
- Table 5 is the only place with Hill48 parameters from notched tests. The paper's parameters for 30 and 60 degrees are of Yld2000-2D, so those fits have nothing to be compared with.

### Predictions

Error of the force of each sound notched test, RMS in %, mean error in brackets. **Bold: the test was in the fit.** A test fitted alone leaves 1.6 to 2.4%, so about 2% is the floor.

| Parameters from | DN-30-1 | DN-30-2 | DN-45-1 | DN-45-3 | DN-45-4 | DN-60-1 | DN-60-2 |
|---|---|---|---|---|---|---|---|
| Dogbones, yield stresses | 9.7 (+8.2) | 8.9 (+8.3) | 11.6 (+9.1) | 11.0 (+9.9) | 9.2 (+6.0) | 8.8 (+7.5) | 6.6 (+5.3) |
| Dogbones, Lankford | 11.9 (+10.4) | 11.1 (+10.4) | 14.7 (+12.3) | 14.1 (+12.9) | 12.0 (+8.9) | 10.8 (+9.6) | 8.4 (+7.2) |
| Dogbone at 0, isotropic | 6.9 (-5.7) | 6.6 (-3.7) | 7.3 (-7.3) | 6.6 (-5.6) | 8.1 (-7.3) | 9.0 (-7.7) | 9.2 (-7.1) |
| 45 | 2.6 (-0.8) | 3.5 (+1.0) | **1.9** | **1.6** | **2.4** | 3.2 (-1.9) | 3.7 (-1.7) |
| 30+45, leaves out 60 | **1.9** | **3.1** | **2.1** | **1.5** | **2.7** | 4.2 (-3.0) | 4.8 (-3.0) |
| 30+60, leaves out 45 | **1.9** | **3.2** | 2.7 (+0.9) | 2.5 (+2.2) | 2.0 (-0.1) | **1.7** | **2.3** |
| 45+60, leaves out 30, not converged | 5.4 (-4.1) | 5.0 (-1.9) | **1.9** | **1.8** | **2.2** | **1.8** | **2.2** |
| 30 | **1.7** | **2.6** | 4.3 (-4.2) | 3.7 (-2.9) | 5.5 (-5.1) | 9.7 (-8.4) | 10.1 (-8.2) |
| 60 | 43.6 (-40.9) | 40.0 (-36.6) | 20.4 (-19.9) | 18.9 (-17.5) | 20.0 (-18.7) | **1.6** | **1.7** |

Dogbone and bulge tests, model minus test. Dogbone data are unseen by every notched fit; the dogbone parameters were made from them, except where marked with *.

| Parameters from | Tension 0, RMS % (mean) | 45 | 90 | r - measured, 0/45/90 | Bulge to 0.1, RMS % (mean) | Bulge 0.1 to 0.3 | rb (measured 0.77) |
|---|---|---|---|---|---|---|---|
| Dogbones, yield stresses | 0.9 (+0.4) | 1.4 (-0.4) | 1.9 (-0.6) | 0.00*, +0.40*, -0.02 | 9.7* (+8.4) | 4.9* (+4.8) | 0.92* |
| Dogbones, Lankford | 0.9 (+0.4) | 10.3* (+10.1) | 2.0* (-0.8) | +0.01, -0.03, -0.03 | 9.7* (+8.4) | 4.9* (+4.8) | 0.93* |
| Dogbone at 0, isotropic | 0.9 (+0.4) | 5.0* (-4.8) | 2.8* (-2.2) | -0.89*, -0.38*, -1.08* | 15.6* (-15.0) | 18.9* (-18.9) | 1.00* |
| 45 | 3.1 (-3.1) | 1.3 (+0.1) | 4.1 (-3.8) | -0.56, -0.30, -0.65 | 9.4 (-8.4) | 10.3 (-10.2) | 0.93 |
| 30+45 | 2.5 (+2.4) | 1.5 (-0.3) | 3.4 (-2.9) | -0.55, -0.26, -0.87 | 8.9 (-7.8) | 10.4 (-10.3) | 1.11 |
| 30+60 | 0.8 (-0.3) | 2.6 (+2.2) | 1.9 (+0.4) | -0.64, -0.28, -0.65 | 7.3 (-6.0) | 8.2 (-8.1) | 0.88 |
| 30+45+60 | 2.9 (+2.8) | 1.2 (-0.2) | 3.2 (+2.7) | -0.73, -0.21, -0.81 | 7.9 (-6.4) | 9.7 (-9.7) | 0.91 |

- **30+60 predicts the dogbone curves within 0.8, 2.6 and 1.9%**, about as well as the parameters made from them. The yield stresses of the notched tests are right; their r-values are not.
- The Lankford set shows the conflict inside the dogbone data: it has the right r-values and is 10% high at 45 degrees.
- Hill48 ties the biaxial yield stress to the r-values, so it is high with the measured ones (s33 / Y0 = 1.23) and low with those of the notched tests (1.05 to 1.10). The model is the likely limit, for #26 to test.
- The bulge curve is judged on the plastic part of the measured strain. Its thickness strain is the sum of the in-plane strains, so its elastic part is 2 (1 - nu) s / E. The files do not say which axis is the rolling direction, which matters only for rb.

### From the raw displacements

The same steps, with F by our local linear fit (`raw`):

| Tests | Stress at 0.002, 0/45/90, prepared | raw | r, prepared | raw |
|---|---|---|---|---|
| 45 | 193, 208, 196 | 195, 205, 196 | 1.32, 1.08, 1.42 | 1.37, 1.18, 1.40 |
| 30+45 | 200, 205, 196 | 198, 202, 194 | 1.33, 1.12, 1.21 | 1.40, 1.19, 1.27 |
| 30+60 | 196, 211, 202 | 193, 208, 199 | 1.25, 1.10, 1.42 | 1.32, 1.15, 1.51 |
| 30+45+60 | 203, 208, 208 | 200, 205, 204 | 1.16, 1.17, 1.27 | 1.22, 1.23, 1.35 |
| Set 1 | 202, 206, 208 | 194, 205, 201 | 1.14, 1.18, 1.29 | 1.26, 1.19, 1.45 |

- The yield stress moves by 1 to 2%, by 4% for Set 1, and r-values mostly rise, by up to 0.16. Every statement above holds on this route too, with the failures of DN-60 and 45+60. Agreement with Table 5 stays within the tolerances (2.7% and 0.12), also at the steps of Table 7 (`table7`: 2.3% and 0.11).
- The grids of these stereo tests are curved, by up to 0.09 mm along a row. `displacement::cell_areas`, and so the command line, refuses them. The example computes the areas itself.

### Fields which stay fixed (second analysis)

Decided after the failures above, so not part of the protocol's main result. Nine sensitivity fields of the isotropic material (`fixed`), computed once and never updated:

- **All 23 fits reach one minimum from all eight starts**, in about 10 evaluations, none on a bound. DN-60 alone gives stresses of 189, 214, 200 and r = 1.22, 0.98, 1.60 (DN-60-1), and 189, 213, 204 and 1.13, 1.00, 1.62 (DN-60-2).
- The left-out angle is predicted within 2.8 and 3.5% (30, from 45+60), 2.5 to 3.7% (45) and 4.4 and 5.3% (60).
- DN-45 differs more from the paper than with total fields, with Y0 lower by 3 to 8%, and DN-30 alone is worse (r at 90 degrees 0.65 to 0.85). The bulge test and the r-values stay as wrong as before.
- So the false minima come from fields and scales which follow the parameters. Whether fixed fields are as accurate where the truth is known has not been tested.

### Limits

- The errors include edge bias of the smoothing (#37), so the fits are to be repeated after it. Differences of 2 to 3% between repeats of one angle set the scale for all of this.
- Residuals of several tests have no weights, and the tests have 24 to 47 steps.
- Total fields took 22 minutes for all 23 fits with 4 threads on a shared machine, a third of it for 45+60, which does not converge. Fixed fields took 2.3 minutes. Single runs, not benchmarks.

```sh
uv run --project scripts/export_data python scripts/export_data/dc04.py data/dc04_processed data/dc04
cargo run --release --example dc04 -- export
cargo run --release --example dc04 -- angles
cargo run --release --example dc04 -- lean
cargo run --release --example dc04 -- fit prepared total      # also uniform, fixed
cargo run --release --example dc04 -- fit prepared manual DN-45-1 DN-45-3 DN-45-4
cargo run --release --example dc04 -- fit raw total
cargo run --release --example dc04 -- fit table7 total DN-45-1 DN-45-3 DN-45-4
cargo run --release --example dc04 -- report prepared         # also raw, table7: all tables

## DC04 again: the edge fit, and fixed fields with a known material

2026-12-23, issue 41. Data, load steps, starts, bounds and error measures are those of [`protocol.md`](protocol.md).

### The quadratic at free edges on the real tests

Route `quadratic` is `raw` with the fit of `--method quadratic` (plane → quadratic in each cell). Force errors are those of the sound tests which are not in the fit, mean by angle, each with its own F.

| Tests, fields | Stress at 0.002, 0/45/90, MPa | r, 0/45/90 | Force of unseen tests, RMS % | Dogbones 0/45/90, RMS % | Bulge to 0.1, 0.1 to 0.3, RMS % |
|---|---|---|---|---|---|
| 30, total | 203 → 205, 193 → 192, 180 → 181 | 1.56 → 1.57, 1.14 → 1.15, 0.96 → 0.93 | 45: 4.9 → 5.3, 60: 10.0 → 10.6 | 6.8 → 7.7, 4.7 → 5.1, 8.9 → 9.1 | 11.6 → 11.8, 14.2 → 14.4 |
| 45, total | 195 → 195, 205 → 206, 196 → 196 | 1.37 → 1.39, 1.18 → 1.18, 1.40 → 1.41 | 30: 3.0 → 2.9, 60: 3.6 → 3.6 | 1.7 → 2.0, 1.9 → 1.8, 3.9 → 4.4 | 8.3 → 8.4, 9.2 → 9.1 |
| 60, total | 84 → 84, 146 → 147, 225 → 224 | 0.31 → 0.31, -0.00 → -0.01, -2.76 → -2.71 | 30: 43.9 → 43.9, 45: 21.6 → 21.6 | 63.1 → 63.4, 34.9 → 35.0, 8.7 → 7.8 | 61.4 → 61.6, 64.3 → 64.3 |
| 30+45, total | 198 → 198, 202 → 203, 194 → 193 | 1.40 → 1.42, 1.19 → 1.18, 1.27 → 1.28 | 60: 4.3 → 4.5 | 1.5 → 1.3, 2.0 → 1.9, 4.1 → 4.4 | 8.2 → 8.2, 9.7 → 9.6 |
| 30+60, total | 193 → 193, 208 → 208, 199 → 199 | 1.32 → 1.32, 1.15 → 1.16, 1.51 → 1.52 | 45: 2.5 → 2.5 | 1.8 → 1.8, 2.1 → 2.1, 2.2 → 2.2 | 6.8 → 6.6, 7.6 → 7.1 |
| 45+60, total (not converged) | 169 → 172, 210 → 210, 186 → 189 | 1.43 → 1.40, 1.02 → 1.04, 2.39 → 2.32 | 30: 4.8 → 4.7 | 16.9 → 15.6, 1.2 → 1.2, 10.0 → 8.7 | 10.9 → 10.4, 12.7 → 11.8 |
| 30+45+60, total | 200 → 200, 205 → 205, 204 → 205 | 1.22 → 1.23, 1.23 → 1.23, 1.35 → 1.36 | - | 1.7 → 1.6, 1.7 → 1.6, 2.2 → 2.2 | 7.4 → 7.3, 9.2 → 9.0 |
| 30, fixed | 212 → 211, 173 → 172, 173 → 172 | 1.52 → 1.57, 1.35 → 1.35, 0.71 → 0.72 | 45: 9.5 → 9.7, 60: 16.3 → 16.6 | 18.1 → 17.7, 12.1 → 12.1, 9.6 → 10.1 | 13.0 → 12.9, 10.8 → 11.0 |
| 45, fixed | 183 → 185, 203 → 204, 184 → 185 | 1.45 → 1.48, 1.06 → 1.06, 1.49 → 1.48 | 30: 2.7 → 2.6, 60: 4.5 → 4.5 | 4.7 → 4.5, 2.2 → 2.2, 6.8 → 7.1 | 8.9 → 8.8, 10.9 → 10.8 |
| 60, fixed | 182 → 183, 208 → 208, 197 → 197 | 1.20 → 1.21, 1.02 → 1.03, 1.73 → 1.74 | 30: 4.0 → 3.9, 45: 2.5 → 2.5 | 6.6 → 6.4, 4.5 → 4.5, 3.2 → 3.2 | 7.5 → 7.3, 5.1 → 4.8 |
| 30+45, fixed | 187 → 188, 200 → 200, 183 → 182 | 1.50 → 1.53, 1.10 → 1.11, 1.37 → 1.35 | 60: 5.3 → 5.6 | 2.1 → 1.8, 2.5 → 2.4, 6.7 → 7.1 | 8.0 → 8.0, 8.8 → 8.8 |
| 30+60, fixed | 185 → 185, 204 → 205, 187 → 186 | 1.46 → 1.48, 1.08 → 1.08, 1.51 → 1.52 | 45: 3.6 → 3.7 | 3.0 → 3.0, 6.6 → 6.7, 4.8 → 5.1 | 4.2 → 4.0, 4.1 → 4.2 |
| 45+60, fixed | 182 → 183, 205 → 206, 190 → 191 | 1.34 → 1.34, 1.05 → 1.06, 1.63 → 1.63 | 30: 3.0 → 3.0 | 6.0 → 6.0, 2.7 → 2.6, 4.6 → 4.3 | 8.5 → 8.4, 9.8 → 9.6 |
| 30+45+60, fixed | 190 → 192, 200 → 200, 191 → 192 | 1.36 → 1.36, 1.17 → 1.19, 1.40 → 1.38 | - | 1.4 → 1.4, 2.2 → 2.1, 3.3 → 3.1 | 6.9 → 6.7, 7.7 → 7.5 |

- **The edge fit hardly matters here.** In converged fits yield stresses move by at most 1.0% and r-values by at most 0.05, less than the 2 to 3% between repeats of one angle.
- **Predictions of unseen data get neither better nor worse as a whole.** Forces: with total fields worse from 30 (by 0.4 and 0.6 points), within 0.12 points otherwise; with fixed fields between 0.14 points better and 0.30 worse. With both sets of parameters on the same F (plane), the change is -0.22 to +0.35 points; the rest is the change of F in the predicted test. Dogbone curves move by up to 0.9 points either way, the bulge test by up to 0.5, mostly down.
- The failures stay: 60 alone ends at negative r-values with total fields, 45+60 converges from no start. A fit with less edge bias does not remove them.
- **Points near free edges**: 1.6 to 1.7% have a missing neighbour (diagonals included), 5% lie within 3 points and 12 to 13% within 8, the half width of the window. Where the window is cut, at loaded edges too, F changes by 476 to 1094e-6 RMS at the last step; elsewhere it is the same.
- There is no truth here, so this does not say which fit is right, only that the choice does not decide these results.
- 45+60 with total fields is the best of eight fits stopped at the limit: its numbers are not a result.

```sh
cargo run --release --example dc04 -- fit raw fixed 30 45 60 30+45 30+60 45+60 30+45+60          # 1 minute, 6 threads
cargo run --release --example dc04 -- fit quadratic fixed 30 45 60 30+45 30+60 45+60 30+45+60    # 1 minute
cargo run --release --example dc04 -- fit quadratic total 30 45 60 30+45 30+60 45+60 30+45+60    # 8 minutes
cargo run --release --example dc04 -- edges                                                      # this table
```

### Fixed against total fields with a known material

Design and rule, committed before the first fit: [`fixed-fields.md`](fixed-fields.md); nothing was changed afterwards. Two Hill48 materials with Ludwik hardening (`notched` with r = 1.22, 1.23, 1.35, `dogbone` with 1.89, 1.38, 2.08) on the strain of DN-30-1, DN-45-3 and DN-60-1, eight starts per fit.

**In short**

- **With the exact model nothing fails.** All 116 fits, total and fixed, exact and with noise, reach one true minimum from all eight starts. DN-60 alone and 45+60 are no exception (nor DN-60-2 with exact strain).
- **So the failure of the real DN-60 with total fields does not come from the test, the fields or noise of this size.** Something in the real data does not fit the model: the material is not this Hill48, or the test is disturbed (bending, noise which is the same in all images).
- **A wrong sign of the angle does not reproduce it either.**
- **Fixed fields are accurate, but scatter more on single tests**, by 1.6 times in stress and 1.8 in r.

With exact strain, both kinds of fields return the truth to 0.00% and 0.000 in all 16 cases each. With noise (F: 60 to 61e-6 RMS between steps, as measured; three seeds), mean of the seeds and worst seed in brackets, of the largest error over 0 to 90 degrees:

| Tests | Fields | `notched`: stress, % | r | `dogbone`: stress, % | r | Starts at the true minimum |
|---|---|---|---|---|---|---|
| 30 | total | 0.18 (0.20) | 0.008 (0.009) | 0.24 (0.26) | 0.019 (0.021) | 8 / 8, all seeds |
| | fixed | 0.35 (0.43) | 0.017 (0.026) | 0.30 (0.38) | 0.023 (0.029) | 8 / 8 |
| 45 | total | 0.26 (0.29) | 0.010 (0.011) | 0.21 (0.24) | 0.013 (0.014) | 8 / 8 |
| | fixed | 0.21 (0.26) | 0.008 (0.010) | 0.19 (0.23) | 0.012 (0.015) | 8 / 8 |
| 60 | total | 0.14 (0.18) | 0.007 (0.010) | 0.10 (0.13) | 0.007 (0.011) | 8 / 8 |
| | fixed | 0.44 (0.74) | 0.024 (0.039) | 0.35 (0.59) | 0.028 (0.049) | 8 / 8 |
| 30+45 | total | 0.20 (0.23) | 0.009 (0.010) | 0.19 (0.22) | 0.012 (0.013) | 8 / 8 |
| | fixed | 0.21 (0.24) | 0.010 (0.014) | 0.21 (0.27) | 0.016 (0.024) | 8 / 8 |
| 30+60 | total | 0.11 (0.11) | 0.003 (0.004) | 0.08 (0.09) | 0.002 (0.004) | 8 / 8 |
| | fixed | 0.15 (0.20) | 0.006 (0.010) | 0.14 (0.18) | 0.008 (0.013) | 8 / 8 |
| 45+60 | total | 0.23 (0.28) | 0.010 (0.012) | 0.19 (0.26) | 0.011 (0.015) | 8 / 8 |
| | fixed | 0.17 (0.21) | 0.007 (0.010) | 0.18 (0.23) | 0.013 (0.018) | 8 / 8 |
| 30+45+60 | total | 0.18 (0.20) | 0.008 (0.009) | 0.17 (0.19) | 0.010 (0.011) | 8 / 8 |
| | fixed | 0.23 (0.29) | 0.010 (0.012) | 0.24 (0.32) | 0.015 (0.019) | 8 / 8 |

By the rule (limit 1.5 times the mean error of total fields; both kinds work everywhere):

| | Mean stress error, total → fixed, % | Mean r error | Ratios | Result |
|---|---|---|---|---|
| Single tests | 0.188 → 0.306 | 0.0106 → 0.0187 | 1.63, 1.76 | total stay; fixed as a check |
| Pairs | 0.167 → 0.177 | 0.0077 → 0.0101 | 1.06, 1.31 | fixed may replace total |
| All three | 0.178 → 0.233 | 0.0093 → 0.0122 | 1.31, 1.31 | fixed may replace total |

**Wrong sign.** The material of DN-60 leans the other way than the fit assumes. Exact strain; seed 101 changes stress errors by at most 0.2 points and r errors by at most 0.03. All starts converge to one minimum, none on a bound, with positive r-values at 0, 45 and 90 degrees:

| Tests | Fields | `notched`: stress error, % | r, 0/45/90 | `dogbone`: stress error, % | r, 0/45/90 |
|---|---|---|---|---|---|
| 60 | total | 4.4 | 1.30, 1.29, 1.22 | 17.7 | 1.56, 1.78, 1.40 |
| | fixed | 4.1 | 1.41, 1.25, 1.24 | 11.3 | 2.78, 1.44, 1.56 |
| 45+60 | total | 1.4 | 1.21, 1.26, 1.30 | 11.5 | 1.74, 1.60, 1.58 |
| | fixed | 2.1 | 1.22, 1.28, 1.28 | 6.5 | 1.86, 1.54, 1.77 |
| 30+45+60 | total | 0.3 | 1.22, 1.24, 1.34 | 2.4 | 1.87, 1.46, 1.94 |
| | fixed | 0.5 | 1.21, 1.24, 1.33 | 2.0 | 1.85, 1.43, 1.97 |

The real DN-60 with total fields ends at r = 0.35, 0.00, -2.68 with Y0 on its bound, and 45+60 does not converge. Nothing here looks like that. This does not show that the assumed sign is right: a wrong one would give plausible, wrong parameters without a warning.

**What it means for the real tests**

- Total and fixed fields differ here by a few tenths of a percent, but on the real tests by 5% at 0 degrees for 30+45+60 and by up to 11% for 30 alone (stress at 0.002, `raw`). Noise does not explain that. **The distance between the two kinds of fields is a check of the model**: they agree if the model holds, and weigh its error differently if not.
- So the accuracy shown here does not carry over to the real tests. Fixed fields give DN-60 one plausible minimum, but not a verified one.

**Limits.** The borrowed strain is not in equilibrium with the material, so its sensitivities are not those of a real test of it. No smoothing bias, no noise of the force, no noise common to all images or correlated between DIC points. Three seeds. No material other than Hill48 was tried, so which error of the model or test makes DN-60 fail is open.

```sh
cargo run --release --example dc04 -- truth exact    # 2.4 minutes with 6 threads
cargo run --release --example dc04 -- truth noise    # 6.9 minutes
cargo run --release --example dc04 -- truth sign     # 2.4 minutes
```
