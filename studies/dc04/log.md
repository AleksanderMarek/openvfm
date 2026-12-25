# Log: the measured DC04 tests

Moved here on 2026-12-24 from a common log, text unchanged. "Above" and "below" may mean a section now in [`docs/agents/records`](../../docs/agents/records/README.md), since condensed, or in another study.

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
```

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

## Edges on the real tests

2026-12-24, issue 37. Questions, criteria and limits: second part of [`protocol.md`](protocol.md), committed before the first fit. F from the raw displacements; rows are removed after the fit of F and after bending. **DN-30-2 and DN-60-2 have an epipolar error of 4.8 and 4.7 pixels**, with the calibration used as measured.

**The real tests do not support `--method quadratic --ends 8` with total fields as the default.** It fails three of the criteria:

- **Images of the first specimen**: worse than the default on one of three sets, 0.61 against 0.55% ([table](../../docs/agents/records/edges-by-kind.md#images-of-the-first-specimen-with-known-parameters)).
- **Sound fits are lost.** As measured, DN-30-2 and DN-45-4 end at false minima once rows are removed (1 and 2 of 8 starts, but with the smallest SSR); with bending removed, so do the DN-60 tests together. Planes lose the same ones, so it is the rows, not the quadratic.
- **Repeats do not agree better.** DN-45-1 and -3 go from 2.04 to 4.19% apart; with bending removed the mean over 30 and 45 degrees rises from 1.57 to 1.91% in stress and from 0.088 to 0.109 in r.
- Passed: the force of unseen tests stays within 0.1 points (single angles sound with both).

Stress at 0.002 in MPa and r, each at 0/45/90 degrees, and starts of 8 at the best minimum. "Fails": an r-value below 0, a parameter on a bound, or not converged. Bending as measured:

| Tests | Planes | Planes, 8 rows | Quadratic | Quadratic, 8 rows |
|---|---|---|---|---|
| DN-30-1, total | 203.2, 194.1, 181.7; 1.58, 1.16, 0.99; 8 | 202.5, 194.1, 181.1; 1.60, 1.16, 1.00; 8 | 204.9, 193.5, 181.2; 1.60, 1.17, 0.96; 8 | 203.3, 193.6, 180.8; 1.61, 1.17, 0.98; 8 |
| DN-30-2 (4.8 px), total | 205.5, 193.7, 183.7; 1.45, 1.13, 0.92; 8 | 214.7, 151.2, 92.1; -4.73, 0.14, 0.35; 1 **fails** | 207.8, 193.2, 184.3; 1.44, 1.14, 0.90; 8 | 216.9, 149.8, 91.4; -4.57, 0.13, 0.34; 1 **fails** |
| DN-45-1, total | 197.6, 206.9, 198.5; 1.36, 1.19, 1.39; 8 | 198.9, 206.3, 199.4; 1.35, 1.21, 1.37; 8 | 197.5, 208.0, 197.8; 1.40, 1.18, 1.41; 8 | 199.2, 206.7, 199.1; 1.37, 1.21, 1.37; 8 |
| DN-45-3, total | 194.2, 201.3, 193.1; 1.39, 1.21, 1.36; 8 | 200.1, 199.9, 196.5; 1.35, 1.26, 1.25; 8 | 194.2, 202.1, 193.1; 1.41, 1.20, 1.37; 8 | 200.0, 200.0, 196.1; 1.37, 1.27, 1.26; 8 |
| DN-45-4, total | 197.5, 206.7, 197.3; 1.36, 1.16, 1.36; 8 | 84.8, 196.0, 137.4; 1.14, 0.21, -3.85; 3 **fails** | 196.9, 208.0, 196.7; 1.39, 1.15, 1.39; 8 | 84.8, 196.7, 136.3; 1.16, 0.22, -3.90; 2 **fails** |
| DN-60-1, total | 83.5, 149.9, 213.7; 0.35, -0.00, -2.68; 3 **fails** | 83.7, 151.0, 212.3; 0.36, -0.00, -2.70; 4 **fails** | 83.4, 150.0, 213.3; 0.35, -0.00, -2.65; 3 **fails** | 83.6, 151.0, 211.9; 0.36, -0.01, -2.68; 8 **fails** |
| DN-60-2 (4.7 px), total | 85.0, 145.2, 233.3; 0.28, 0.00, -2.95; 3 **fails** | 85.2, 145.5, 235.1; 0.27, -0.01, -3.01; 3 **fails** | 84.3, 145.0, 232.4; 0.28, -0.01, -2.84; 3 **fails** | 84.8, 145.2, 234.4; 0.27, -0.01, -2.94; 8 **fails** |
| 30, total | 203.1, 193.0, 180.5; 1.56, 1.14, 0.96; 8 | 202.5, 192.9, 179.8; 1.58, 1.14, 0.97; 8 | 205.1, 192.5, 180.6; 1.57, 1.15, 0.93; 8 | 203.8, 192.4, 180.0; 1.59, 1.15, 0.95; 8 |
| 45, total | 195.0, 204.7, 196.0; 1.37, 1.18, 1.40; 8 | 198.4, 204.0, 198.3; 1.34, 1.22, 1.34; 8 | 195.1, 205.7, 195.7; 1.39, 1.18, 1.41; 8 | 198.6, 204.2, 198.0; 1.35, 1.22, 1.33; 8 |
| 60, total | 83.9, 146.5, 224.7; 0.31, -0.00, -2.76; 8 **fails** | 84.1, 147.1, 225.2; 0.30, -0.01, -2.80; 8 **fails** | 83.6, 146.9, 223.5; 0.31, -0.01, -2.71; 8 **fails** | 83.9, 147.2, 224.3; 0.31, -0.01, -2.76; 8 **fails** |
| all angles, seven tests, total | 199.9, 204.6, 204.5; 1.22, 1.23, 1.35; 8 | 201.6, 203.6, 206.1; 1.20, 1.26, 1.32; 8 | 200.4, 205.3, 205.0; 1.23, 1.23, 1.36; 8 | 201.8, 203.7, 206.4; 1.20, 1.27, 1.32; 8 |
| DN-30-1, fixed | 205.7, 177.3, 176.1; 1.51, 1.33, 0.82; 8 | 203.6, 177.7, 177.1; 1.49, 1.34, 0.86; 8 | 205.3, 176.9, 175.2; 1.55, 1.34, 0.83; 8 | 202.4, 177.4, 176.6; 1.50, 1.35, 0.88; 8 |
| DN-30-2 (4.8 px), fixed | 223.1, 171.7, 178.9; 1.34, 1.39, 0.61; 8 | 220.9, 171.4, 179.1; 1.35, 1.42, 0.64; 8 | 221.1, 173.3, 179.6; 1.37, 1.39, 0.65; 8 | 220.0, 171.8, 179.5; 1.37, 1.43, 0.66; 8 |
| DN-45-1, fixed | 188.8, 205.6, 189.3; 1.44, 1.09, 1.45; 8 | 189.7, 203.0, 190.5; 1.40, 1.13, 1.43; 8 | 189.5, 206.5, 188.9; 1.47, 1.08, 1.45; 8 | 191.0, 203.1, 190.5; 1.42, 1.14, 1.40; 8 |
| DN-45-3, fixed | 176.2, 198.1, 177.3; 1.50, 1.04, 1.54; 8 | 184.1, 194.2, 182.9; 1.42, 1.17, 1.38; 8 | 178.0, 199.1, 177.5; 1.53, 1.05, 1.51; 8 | 184.0, 194.3, 181.4; 1.47, 1.16, 1.38; 8 |
| DN-45-4, fixed | 184.5, 203.8, 186.1; 1.43, 1.06, 1.49; 8 | 189.2, 203.3, 190.4; 1.39, 1.12, 1.42; 8 | 185.9, 205.4, 186.9; 1.45, 1.06, 1.49; 8 | 189.3, 204.0, 190.4; 1.40, 1.11, 1.44; 8 |
| DN-60-1, fixed | 181.7, 208.0, 195.1; 1.25, 1.03, 1.74; 8 | 180.7, 203.1, 196.4; 1.17, 1.07, 1.71; 8 | 182.4, 208.4, 195.7; 1.25, 1.04, 1.74; 8 | 181.0, 203.2, 196.2; 1.18, 1.07, 1.71; 8 |
| DN-60-2 (4.7 px), fixed | 183.7, 208.5, 200.7; 1.13, 1.01, 1.68; 0 **fails** | 182.5, 202.1, 204.8; 1.01, 1.07, 1.66; 8 | 184.0, 210.1, 199.3; 1.18, 1.00, 1.70; 8 | 182.6, 203.8, 201.8; 1.08, 1.06, 1.68; 8 |
| 30, fixed | 212.1, 172.6, 173.2; 1.52, 1.35, 0.71; 8 | 209.8, 173.7, 175.2; 1.49, 1.36, 0.75; 8 | 211.4, 172.4, 172.2; 1.57, 1.35, 0.72; 8 | 208.5, 173.7, 175.1; 1.50, 1.37, 0.77; 8 |
| 45, fixed | 183.3, 202.6, 184.4; 1.45, 1.06, 1.49; 8 | 187.8, 200.2, 188.0; 1.40, 1.14, 1.41; 8 | 184.6, 203.7, 184.7; 1.48, 1.06, 1.48; 8 | 188.3, 200.6, 187.6; 1.42, 1.14, 1.40; 8 |
| 60, fixed | 181.8, 207.5, 196.9; 1.20, 1.02, 1.73; 8 | 181.2, 202.2, 199.4; 1.11, 1.07, 1.69; 8 | 182.6, 208.2, 197.3; 1.21, 1.03, 1.74; 8 | 181.5, 202.9, 198.4; 1.14, 1.08, 1.70; 8 |
| all angles, seven tests, fixed | 190.1, 200.5, 191.4; 1.36, 1.17, 1.40; 8 | 192.0, 197.7, 193.5; 1.31, 1.22, 1.36; 8 | 191.8, 200.5, 192.4; 1.36, 1.19, 1.38; 8 | 192.7, 197.3, 193.8; 1.31, 1.24, 1.35; 8 |

Bending removed with order 3:

| Tests | Planes | Planes, 8 rows | Quadratic | Quadratic, 8 rows |
|---|---|---|---|---|
| DN-30-1, total | 205.5, 196.5, 183.6; 1.59, 1.16, 0.99; 8 | 204.3, 196.4, 182.9; 1.61, 1.16, 1.00; 8 | 207.0, 196.0, 183.1; 1.61, 1.16, 0.96; 8 | 204.9, 196.0, 182.6; 1.62, 1.16, 0.99; 8 |
| DN-30-2 (4.8 px), total | 206.8, 195.3, 185.1; 1.46, 1.13, 0.93; 8 | 205.5, 195.0, 183.9; 1.49, 1.13, 0.95; 8 | 209.1, 194.8, 185.9; 1.45, 1.15, 0.91; 8 | 207.2, 194.3, 184.1; 1.49, 1.15, 0.92; 8 |
| DN-45-3, total | 193.9, 203.1, 194.0; 1.39, 1.19, 1.40; 8 | 199.8, 201.4, 197.3; 1.35, 1.25, 1.28; 8 | 194.0, 203.9, 194.0; 1.41, 1.19, 1.41; 8 | 199.7, 201.4, 196.9; 1.37, 1.26, 1.28; 8 |
| DN-45-4, total | 199.4, 209.8, 199.2; 1.38, 1.15, 1.37; 8 | 202.0, 209.5, 201.1; 1.36, 1.18, 1.33; 8 | 198.7, 211.1, 198.6; 1.40, 1.14, 1.40; 8 | 201.3, 209.9, 200.7; 1.37, 1.17, 1.35; 8 |
| DN-60-1, total | 107.9, 171.2, 219.1; 0.44, 0.27, -5.90; 2 **fails** | 101.7, 168.2, 215.3; 0.43, 0.20, -4.51; 1 **fails** | 177.8, 204.0, 214.6; 0.89, 1.03, 2.07; 8 | 107.5, 171.9, 217.6; 0.45, 0.26, -5.80; 2 **fails** |
| DN-60-2 (4.7 px), total | 84.0, 150.5, 216.4; 0.34, -0.01, -2.69; 1 **fails** | 84.2, 150.6, 218.2; 0.33, -0.01, -2.74; 1 **fails** | 185.7, 207.1, 213.3; 0.97, 1.07, 1.78; 7 | 84.0, 150.6, 217.2; 0.34, -0.01, -2.70; 8 **fails** |
| 30, total | 204.8, 195.0, 182.0; 1.57, 1.14, 0.96; 8 | 203.6, 195.0, 181.3; 1.59, 1.14, 0.98; 8 | 206.6, 194.6, 182.1; 1.58, 1.15, 0.94; 8 | 204.8, 194.5, 181.5; 1.60, 1.15, 0.96; 8 |
| 45 (-3, -4), total | 195.2, 206.6, 196.0; 1.39, 1.16, 1.41; 8 | 199.3, 205.6, 198.5; 1.36, 1.20, 1.34; 8 | 194.9, 207.5, 195.6; 1.41, 1.16, 1.43; 8 | 198.8, 205.8, 198.1; 1.37, 1.20, 1.35; 8 |
| 60, total | 177.2, 203.8, 213.3; 0.89, 1.02, 2.05; 6 | 83.5, 151.7, 211.8; 0.36, -0.01, -2.66; 8 **fails** | 87.2, 155.1, 213.4; 0.37, 0.03, -2.85; 3 **fails** | 83.4, 151.9, 210.8; 0.36, -0.01, -2.64; 7 **fails** |
| all angles, four tests, total | 203.7, 206.2, 206.9; 1.22, 1.24, 1.30; 8 | 205.1, 205.2, 208.3; 1.20, 1.27, 1.28; 8 | 204.3, 206.8, 207.4; 1.23, 1.24, 1.31; 8 | 205.2, 205.2, 208.5; 1.20, 1.28, 1.28; 8 |
| all angles, six tests, total | 201.2, 206.8, 205.7; 1.23, 1.22, 1.35; 8 | 202.6, 205.7, 207.1; 1.21, 1.24, 1.32; 8 | 202.0, 207.3, 206.4; 1.23, 1.22, 1.35; 8 | 203.0, 205.7, 207.5; 1.21, 1.25, 1.33; 8 |
| DN-30-1, fixed | 198.3, 187.0, 178.7; 1.55, 1.23, 1.00; 8 | 198.6, 186.0, 179.9; 1.51, 1.26, 1.00; 8 | 197.3, 186.9, 177.6; 1.58, 1.24, 1.02; 8 | 196.7, 186.1, 179.1; 1.52, 1.26, 1.03; 8 |
| DN-30-2 (4.8 px), fixed | 218.0, 178.6, 184.1; 1.34, 1.37, 0.72; 8 | 217.2, 177.4, 185.0; 1.33, 1.41, 0.73; 8 | 216.0, 180.3, 184.8; 1.36, 1.36, 0.76; 8 | 216.0, 178.0, 184.9; 1.34, 1.41, 0.75; 8 |
| DN-45-3, fixed | 180.3, 200.0, 183.2; 1.43, 1.08, 1.54; 8 | 186.5, 196.5, 187.3; 1.38, 1.18, 1.40; 8 | 181.8, 201.0, 183.5; 1.45, 1.08, 1.52; 8 | 186.3, 196.5, 185.8; 1.41, 1.17, 1.40; 8 |
| DN-45-4, fixed | 183.3, 203.6, 184.6; 1.45, 1.05, 1.50; 8 | 187.5, 204.1, 188.6; 1.41, 1.09, 1.45; 8 | 184.4, 205.2, 185.3; 1.47, 1.04, 1.50; 8 | 187.3, 204.9, 188.6; 1.42, 1.08, 1.47; 8 |
| DN-60-1, fixed | 184.7, 209.1, 197.7; 1.23, 1.04, 1.69; 8 | 182.8, 204.9, 198.7; 1.16, 1.07, 1.69; 8 | 185.0, 209.3, 197.9; 1.24, 1.05, 1.70; 8 | 182.9, 204.9, 198.4; 1.17, 1.07, 1.69; 8 |
| DN-60-2 (4.7 px), fixed | 185.0, 211.0, 201.5; 1.15, 1.00, 1.70; 8 | 183.0, 204.7, 206.0; 1.02, 1.05, 1.71; 8 | 185.1, 212.5, 200.0; 1.21, 1.00, 1.72; 8 | 183.0, 206.1, 203.3; 1.08, 1.04, 1.72; 8 |
| 30, fixed | 206.6, 180.5, 176.9; 1.53, 1.29, 0.83; 8 | 206.1, 180.6, 179.3; 1.48, 1.32, 0.85; 8 | 205.5, 180.5, 176.0; 1.57, 1.29, 0.84; 8 | 204.3, 180.9, 178.9; 1.50, 1.32, 0.88; 8 |
| 45 (-3, -4), fixed | 182.5, 202.1, 183.7; 1.46, 1.06, 1.50; 8 | 187.6, 200.6, 187.8; 1.41, 1.13, 1.41; 8 | 183.6, 203.3, 184.2; 1.47, 1.06, 1.50; 8 | 187.5, 201.0, 187.0; 1.43, 1.13, 1.42; 8 |
| 60, fixed | 184.6, 209.5, 199.2; 1.20, 1.03, 1.70; 8 | 183.0, 204.5, 201.6; 1.10, 1.07, 1.70; 8 | 185.0, 210.2, 199.2; 1.22, 1.03, 1.72; 8 | 183.2, 205.2, 200.6; 1.13, 1.07, 1.70; 8 |
| all angles, four tests, fixed | 191.3, 198.8, 190.4; 1.39, 1.20, 1.36; 8 | 193.5, 197.3, 193.3; 1.33, 1.24, 1.33; 8 | 193.0, 198.6, 191.3; 1.39, 1.22, 1.34; 8 | 193.5, 197.0, 192.9; 1.35, 1.25, 1.33; 8 |
| all angles, six tests, fixed | 191.0, 201.4, 191.2; 1.38, 1.16, 1.39; 8 | 193.1, 199.2, 193.9; 1.33, 1.22, 1.35; 8 | 192.5, 201.3, 192.1; 1.39, 1.19, 1.38; 8 | 193.1, 198.9, 193.6; 1.34, 1.23, 1.35; 8 |

Distance between repeats, stress in % / r. As measured, then with bending removed ("-": one of them fails):

| Repeats | Planes | 8 rows | Quadratic | 8 rows |
|---|---|---|---|---|
| DN-30-1, DN-30-2, total | 1.47 / 0.135 | - | 1.84 / 0.158 | - |
| DN-45-1, DN-45-3, total | 2.04 / 0.035 | 4.22 / 0.118 | 2.22 / 0.038 | 4.19 / 0.113 |
| DN-45-1, DN-45-4, total | 2.25 / 0.037 | - | 2.25 / 0.031 | - |
| DN-45-3, DN-45-4, total | 1.51 / 0.045 | - | 1.58 / 0.052 | - |
| DN-30-1, DN-30-2, fixed | 7.35 / 0.208 | 7.41 / 0.220 | 6.45 / 0.183 | 7.25 / 0.220 |
| DN-45-1, DN-45-3, fixed | 2.59 / 0.090 | 2.44 / 0.042 | 2.52 / 0.065 | 2.06 / 0.048 |
| DN-45-1, DN-45-4, fixed | 2.03 / 0.034 | 1.73 / 0.020 | 1.93 / 0.042 | 1.90 / 0.034 |
| DN-45-3, DN-45-4, fixed | 2.12 / 0.070 | 1.56 / 0.056 | 2.18 / 0.083 | 1.70 / 0.068 |
| DN-60-1, DN-60-2, fixed | - | 3.82 / 0.158 | 2.07 / 0.073 | 2.57 / 0.100 |

| Repeats | Planes | 8 rows | Quadratic | 8 rows |
|---|---|---|---|---|
| DN-30-1, DN-30-2, total | 1.54 / 0.133 | 1.36 / 0.117 | 2.04 / 0.162 | 1.59 / 0.132 |
| DN-45-3, DN-45-4, total | 1.61 / 0.042 | 2.12 / 0.077 | 1.69 / 0.050 | 2.23 / 0.086 |
| DN-60-1, DN-60-2, total | - | - | 4.17 / 0.299 | - |
| DN-30-1, DN-30-2, fixed | 9.05 / 0.282 | 8.51 / 0.268 | 8.33 / 0.259 | 8.52 / 0.279 |
| DN-45-3, DN-45-4, fixed | 0.90 / 0.043 | 1.97 / 0.091 | 0.85 / 0.035 | 2.21 / 0.091 |
| DN-60-1, DN-60-2, fixed | 1.56 / 0.080 | 3.05 / 0.141 | 1.36 / 0.053 | 2.01 / 0.092 |

- **Removing rows moves some tests more than repeats differ**: DN-45-3 by 3.1 to 3.5% with total and 3.8 to 4.6% with fixed fields. The quadratic alone moves nothing by more than 1.3%. On synthetic tests of this kind rows hardly matter, so the ends of the real tests differ from the model in something. What it is was not looked for.
- **What decides with total fields is which minimum has the smaller SSR**, and small changes flip it. In the lost fits the good minimum is still there with planes, as the next one (DN-45-4: 177.6, 524, 0.507, SSR 0.0117 against 0.0083). As fields and scales follow the parameters, these SSRs do not rank them.
- **Quadratics with all rows** and bending removed bring back DN-60-1 (8 of 8) and DN-60-2 (7 of 8), but not both together. Not one of the questions, and seen afterwards.
- Fixed fields converge to one minimum in every case but `raw` DN-60-2, where no start converges.

## Order of the bending polynomial on the real tests

2026-12-24, issue 37, with 8 rows removed. Distance from order 3, stress in % / r ("-": one of the two fails):

| Tests | Planes: 2 | 4 | Quadratic: 2 | 4 |
|---|---|---|---|---|
| DN-30-1, total | 0.08 / 0.004 | 2.55 / 0.079 | 0.07 / 0.003 | 2.39 / 0.072 |
| DN-30-2 (4.8 px), total | 0.13 / 0.004 | 3.22 / 0.107 | 0.13 / 0.003 | 3.07 / 0.094 |
| DN-45-3, total | 0.03 / 0.001 | 2.13 / 0.081 | 0.01 / 0.000 | 1.75 / 0.067 |
| DN-45-4, total | 0.05 / 0.002 | 0.51 / 0.019 | 0.05 / 0.002 | 0.44 / 0.017 |
| DN-60-1, total | - | - | - | - |
| DN-60-2 (4.7 px), total | - | - | - | - |
| 30, total | 0.04 / 0.002 | 3.01 / 0.095 | 0.04 / 0.001 | 2.86 / 0.085 |
| 45 (-3, -4), total | 0.05 / 0.002 | 1.54 / 0.060 | 0.03 / 0.001 | 1.24 / 0.049 |
| 60, total | - | - | - | - |
| all angles, four tests, total | 0.03 / 0.001 | 0.14 / 0.008 | 0.03 / 0.001 | 0.19 / 0.009 |
| all angles, six tests, total | 0.01 / 0.000 | 0.17 / 0.008 | 0.01 / 0.000 | 0.21 / 0.009 |
| DN-30-1, fixed | 0.15 / 0.005 | 6.15 / 0.257 | 0.08 / 0.003 | 6.22 / 0.272 |
| DN-30-2 (4.8 px), fixed | 0.16 / 0.004 | 8.02 / 0.208 | 0.14 / 0.004 | - |
| DN-45-3, fixed | 0.03 / 0.001 | 2.50 / 0.117 | 0.02 / 0.001 | 2.49 / 0.122 |
| DN-45-4, fixed | 0.12 / 0.004 | 0.65 / 0.040 | 0.13 / 0.004 | 0.82 / 0.047 |
| DN-60-1, fixed | 0.06 / 0.002 | 4.09 / 0.159 | 0.05 / 0.003 | 4.44 / 0.176 |
| DN-60-2 (4.7 px), fixed | 0.02 / 0.001 | 6.77 / 0.237 | 0.02 / 0.001 | 7.50 / 0.269 |
| 30, fixed | 0.06 / 0.002 | 6.64 / 0.214 | 0.04 / 0.001 | 6.80 / 0.229 |
| 45 (-3, -4), fixed | 0.04 / 0.001 | 1.52 / 0.071 | 0.06 / 0.002 | 1.51 / 0.076 |
| 60, fixed | 0.04 / 0.002 | 5.43 / 0.197 | 0.04 / 0.002 | 5.90 / 0.220 |
| all angles, four tests, fixed | 0.07 / 0.002 | 1.02 / 0.036 | 0.08 / 0.003 | 0.97 / 0.035 |
| all angles, six tests, fixed | 0.06 / 0.002 | 0.99 / 0.038 | 0.07 / 0.002 | 0.94 / 0.037 |

- **Orders 2 and 3 are the same**: at most 0.16% and 0.005, against a scatter of repeats of 1.4 to 8.5%. With all rows at most 0.52% and 0.032 (DN-60 together, total fields).
- **Order 4 is another result**: up to 3.2% with total and 8.0% with fixed fields, beyond the scatter of repeats at 30 degrees (total), and at 60 degrees and DN-45-3 (fixed). With all tests together it is within 1.1%.
- **So by the rule set beforehand order 2 is not proposed**, since it does not equal order 4 everywhere. Between 2 and 3 nothing speaks for either, and the default of 3 can stay.
- **Which of 3 and 4 is right stays open.** With fixed fields orders 2 and 3 fit better in five of six tests (planes, SSR below). Order 4 predicts the unseen forces better from DN-30 (7.2 against 10.0%) and worse from DN-60 (6.1 against 3.9%).

| Test | Order 2 | 3 | 4 |
|---|---|---|---|
| DN-30-1 | 1.599e-1 | 1.593e-1 | 1.874e-1 |
| DN-30-2 (4.8 px) | 7.569e-2 | 7.771e-2 | 8.485e-2 |
| DN-45-3 | 1.699e-1 | 1.701e-1 | 2.165e-1 |
| DN-45-4 | 1.658e-1 | 1.687e-1 | 1.826e-1 |
| DN-60-1 | 1.219e-1 | 1.222e-1 | 1.401e-1 |
| DN-60-2 (4.7 px) | 9.161e-2 | 9.227e-2 | 9.194e-2 |

**DN-60-1 with total fields, raw displacements** (starts at the best minimum):

| Order | Planes | Planes, 8 rows | Quadratic | Quadratic, 8 rows |
|---|---|---|---|---|
| 2 | fails (2 / 8) | r = 0.88, 1.01, 2.15 (5 / 8) | 0.89, 1.03, 2.08 (7 / 8) | fails (1 / 8) |
| **3** | **fails (2 / 8)** | fails (1 / 8) | 0.89, 1.03, 2.07 (8 / 8) | fails (2 / 8) |
| 4 | 0.90, 1.09, 1.78 (8 / 8) | 0.88, 1.04, 1.98 (8 / 8) | 0.86, 1.07, 1.89 (8 / 8) | 0.85, 1.03, 2.07 (8 / 8) |

- **`fit raw+3 total DN-60-1` does not recover**: Y0 = 102.9, r = 0.44, 0.27, -5.90. The good minimum is the next one (165.1, 470, 0.562; SSR 0.0045 against 0.0038). Only order 4 finds it with every method. DN-60-2 recovers with no order once rows are removed.
- With fixed fields every order gives DN-60-1 one plausible minimum.

Largest bending strain at the surface within 1 mm of the outline, 1e-6, all rows → 8 rows removed (`orders`, `orders 8`):

| Order | DN-30-1 | DN-30-2 (4.8 px) | DN-45-3 | DN-45-4 | DN-60-1 | DN-60-2 (4.7 px) |
|---|---|---|---|---|---|---|
| 2 | 105 → 105 | 112 → 112 | 114 → 114 | 131 → 131 | 147 → 147 | 105 → 105 |
| 3 | 230 → 215 | 169 → 159 | 182 → 174 | 201 → 191 | 269 → 257 | 140 → 136 |
| 4 | 913 → 695 | 663 → 507 | 902 → 726 | 604 → 501 | 1030 → 816 | 717 → 591 |

Removed rows take away 17 to 24% of the edge values of order 4, not half as expected.

## Load steps of the real tests

2026-12-24, issue 45. Planes, all rows. Change of the result, stress in % / r, when every second step is left out, and with one more image between any two steps (`data/dc04_double`). **Path error**: the same residuals with the stress integrated through the doubled steps. The last column takes another image, one or two later, between the steps. "Fails" as above; the tests have 24 (DN-30-2, DN-60-2) to 47 steps.

| Tests | Even half | Odd half | Doubled | Path error | Path error, other images |
|---|---|---|---|---|---|
| DN-30-1, total | 0.20 / 0.009 | 0.46 / 0.016 | 0.33 / 0.005 | 0.36 / 0.025 | 0.25 / 0.013 |
| DN-30-2 (4.8 px), total | 0.46 / 0.009 | 0.75 / 0.027 | fails | 0.44 / 0.010 | 0.57 / 0.011 |
| DN-45-1, total | 1.30 / 0.053 | 0.19 / 0.007 | 0.80 / 0.037 | 0.27 / 0.008 | 0.74 / 0.026 |
| DN-45-3, total | 0.39 / 0.010 | 0.43 / 0.015 | 0.20 / 0.008 | 0.35 / 0.017 | 0.46 / 0.016 |
| DN-45-4, total | fails | 0.17 / 0.008 | 0.88 / 0.038 | 0.54 / 0.022 | 0.70 / 0.038 |
| DN-60-1, total (all steps fail) | fails | fails | fails | - | - |
| DN-60-2 (4.7 px), total (all steps fail) | fails | fails | fails | - | - |
| 30, total | 0.15 / 0.005 | 0.49 / 0.018 | fails | 0.20 / 0.017 | 0.23 / 0.010 |
| 45, total | 0.38 / 0.016 | 0.19 / 0.009 | 0.31 / 0.017 | 0.32 / 0.012 | 0.52 / 0.022 |
| 60, total (all steps fail) | fails | fails | fails | - | - |
| all angles, seven tests, total | 0.61 / 0.023 | 0.76 / 0.028 | 0.14 / 0.007 | 0.30 / 0.009 | 0.19 / 0.006 |
| DN-30-1, fixed | 0.43 / 0.015 | 0.41 / 0.009 | 1.45 / 0.040 | 1.14 / 0.025 | 0.62 / 0.020 |
| DN-30-2 (4.8 px), fixed | 0.96 / 0.018 | 0.77 / 0.008 | 0.43 / 0.012 | 0.46 / 0.013 | 0.71 / 0.015 |
| DN-45-1, fixed | 0.61 / 0.027 | 0.37 / 0.011 | 0.82 / 0.040 | 0.21 / 0.003 | 0.54 / 0.019 |
| DN-45-3, fixed | 0.60 / 0.019 | 0.32 / 0.012 | 0.24 / 0.003 | 0.40 / 0.020 | 0.64 / 0.020 |
| DN-45-4, fixed | 0.40 / 0.014 | 0.26 / 0.006 | 0.53 / 0.027 | 0.92 / 0.035 | 1.07 / 0.053 |
| DN-60-1, fixed | 0.38 / 0.010 | 0.59 / 0.015 | 0.39 / 0.016 | 0.23 / 0.001 | 2.44 / 0.104 |
| DN-60-2 (4.7 px), fixed (all steps fail) | sound | sound | sound | - | - |
| 30, fixed | 0.33 / 0.015 | 0.71 / 0.014 | 1.21 / 0.030 | 1.09 / 0.032 | 0.41 / 0.010 |
| 45, fixed | 0.23 / 0.009 | 0.14 / 0.006 | 0.40 / 0.023 | 0.28 / 0.010 | 0.28 / 0.007 |
| 60, fixed | 0.54 / 0.020 | 0.67 / 0.017 | 0.29 / 0.016 | 0.20 / 0.003 | 1.50 / 0.065 |
| all angles, seven tests, fixed | 0.37 / 0.015 | 0.31 / 0.007 | 0.31 / 0.013 | 0.56 / 0.020 | 0.46 / 0.018 |

| Tests | Even half | Odd half | Doubled | Path error |
|---|---|---|---|---|
| DN-30-1, total | 0.28 / 0.010 | 0.34 / 0.013 | 0.27 / 0.005 | 0.37 / 0.025 |
| DN-30-2 (4.8 px), total | 0.36 / 0.005 | 0.75 / 0.024 | 0.18 / 0.005 | 0.39 / 0.010 |
| DN-45-3, total | 0.65 / 0.021 | 0.67 / 0.024 | 0.21 / 0.010 | 0.59 / 0.027 |
| DN-45-4, total | 0.65 / 0.023 | 0.23 / 0.010 | 1.04 / 0.045 | 0.54 / 0.022 |
| DN-60-1, total (all steps fail) | fails | fails | sound | - |
| DN-60-2 (4.7 px), total (all steps fail) | fails | fails | fails | - |
| 30, total | 0.25 / 0.008 | 0.39 / 0.016 | 0.21 / 0.004 | 0.23 / 0.018 |
| 45 (-3, -4), total | 0.31 / 0.013 | 0.63 / 0.031 | 0.45 / 0.023 | 0.37 / 0.017 |
| 60, total | fails | fails | fails | 0.47 / 0.024 |
| all angles, four tests, total | 0.39 / 0.015 | 0.25 / 0.013 | 0.12 / 0.003 | 0.35 / 0.010 |
| all angles, six tests, total | 0.56 / 0.021 | 0.53 / 0.022 | 0.11 / 0.004 | 0.28 / 0.007 |
| DN-30-1, fixed | 0.77 / 0.028 | 0.68 / 0.025 | 0.99 / 0.035 | 1.47 / 0.040 |
| DN-30-2 (4.8 px), fixed | 0.84 / 0.015 | 0.69 / 0.008 | 0.42 / 0.012 | 0.19 / 0.006 |
| DN-45-3, fixed | 0.53 / 0.016 | 0.33 / 0.011 | 0.19 / 0.003 | 0.45 / 0.022 |
| DN-45-4, fixed | 0.44 / 0.016 | 0.37 / 0.013 | 0.66 / 0.030 | 1.01 / 0.039 |
| DN-60-1, fixed | 0.34 / 0.012 | 0.61 / 0.017 | 0.45 / 0.014 | 0.22 / 0.003 |
| DN-60-2 (4.7 px), fixed | 1.16 / 0.028 | 0.79 / 0.017 | 0.72 / 0.025 | 0.39 / 0.024 |
| 30, fixed | 0.60 / 0.021 | 1.01 / 0.029 | 1.08 / 0.030 | 1.48 / 0.035 |
| 45 (-3, -4), fixed | 0.14 / 0.011 | 0.31 / 0.018 | 0.29 / 0.017 | 0.57 / 0.018 |
| 60, fixed | 0.39 / 0.018 | 0.58 / 0.014 | 0.38 / 0.017 | 0.19 / 0.003 |
| all angles, four tests, fixed | 0.30 / 0.011 | 0.29 / 0.008 | 0.19 / 0.011 | 0.60 / 0.020 |
| all angles, six tests, fixed | 0.34 / 0.014 | 0.31 / 0.003 | 0.20 / 0.010 | 0.50 / 0.016 |


- **The rule is not met**: 5 of 38 sound fits pass (0.35%, 0.035). Halves move the others by up to 1.3% and 0.053, and turn DN-45-4 and the DN-60 tests together into false minima. All tests have more than 10 steps.
- **The path error is larger than expected**: 0.2 to 0.6% with total fields and up to 1.5% with fixed ones, against 0.02% for as many steps on a synthetic test. 13 of 38 fits are below the limits (before rounding).
- **The looser criterion fails as well**, path error and change by doubling below half of the scatter of repeats: at 45 degrees in r (DN-45-4: 0.038 to 0.045 by doubling), and because doubling turns DN-30-2 and both DN-30 tests together into false minima.
- **So it is not shown that 34 to 39 steps are enough within 0.35%.** Doubling moves sound fits by 0.1 to 1.5%, mostly less than repeats differ (1.5 to 2.3% with total fields), and does not bring repeats closer. Nothing here shows that more steps would be better either.
- **Much of it depends on the single image**: with other images between the steps the path error is of the same size but often not the same (DN-60-1, fixed: 0.23 and 2.44%). Yet both choices raise the stress at 0.002 at 45 degrees, in 33 of 36 fits, by up to 1.6%. Noise added along the path would do that, and so would a path which is not straight. They were not separated.

## Limits of these three sections

- No truth. Two or three repeats an angle, and at 30 and 60 degrees one of the two has the poor calibration. Hill48 is known not to describe all angles.
- "Fails" is a judgement by plausible r-values. A sound fit is not a verified one.
- Starts which did not converge: `raw` DN-60-2 and `quadratic+4:ends8` DN-30-2 with fixed fields (none of 8), and one to three of 8 in several DN-60 fits with total fields.

### Checks

- Version before the change and new one give the same files to the last bit: `raw fixed` 45 and DN-45-3, `quadratic fixed` 60, `raw total` DN-45-3, `raw+4 total` DN-60-1, `prepared total` DN-45-3.
- Unit tests of the example: rows and load steps are left out after bending, with height, force and pairing right; the shorter region carries the same force.

```sh
uv run --project scripts/export_data python scripts/export_data/dc04.py --double data/dc04_processed data/dc04_double DN-30-1 DN-30-2 DN-45-1 DN-45-3 DN-45-4 DN-60-1 DN-60-2
cargo run --release --example dc04 -- fit quadratic:ends8 total DN-30-1 DN-30-2 DN-45-1 DN-45-3 DN-45-4 DN-60-1 DN-60-2 30 45 60 30+45+60
cargo run --release --example dc04 -- fit raw+3:ends8 fixed DN-30-1 DN-30-2 DN-45-3 DN-45-4 DN-60-1 DN-60-2 30 45w 60 30+45+60good 30+45+60w    # also +2, +4, quadratic, total
cargo run --release --example dc04 -- fit raw:even total ...                  # also raw:odd, raw:double, raw+3:...
cargo run --release --example dc04 -- compare raw raw:ends8 quadratic quadratic:ends8    # tables of stored fits; the first is the reference
cargo run --release --example dc04 -- path raw total                          # needs the stored fits of raw
cargo run --release --example dc04 -- orders 8
```
