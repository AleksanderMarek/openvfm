# Bending removed

2026-12-24, issue 42. F of the measured face becomes F of the middle of the sheet by the second derivatives of one polynomial for W in each image (`src/strain/bending.rs`, "Bending" in [`conventions.md`](../../conventions.md#bending)). Strain is that at the surface, in 1e-6. Six real DC04 tests with W from the raw images (`scripts/dic/dc04_stereo.py`, subset 25, step 16), calibrations used as measured: **epipolar error 4.8 pixels for DN-30-2 and 4.7 for DN-60-2**, 0.49 to 0.80 for the other four.

**The default is order 3** ([below](#order-3-by-default-2026-12-24)). The fits of the real tests were made with order 4, the default until then.

- **The correction is real.** The opposite sign fits worse in all six tests. What order 4 adds to order 2 is less certain: with fixed fields order 2 fits better in four of six.
- **DN-60-1 recovers**: with prepared data and total fields all eight starts reach one minimum with r = 0.92, 1.02, 1.65, instead of r = 0.39, 0.06, -3.26 from three starts.
- **DN-60-2 recovers only with prepared data and order 4 or 5**, so it does not confirm DN-60-1 firmly. **45+60 is not rescued.**
- On flat FE sheets total fields change by up to 0.3 points of flow curve error, with one large loss for the uniform field.

## Order of the polynomial

`dc04 -- orders`. Noise is that of the images taken before loading.

| Test | Order | Residual of W unloaded / last step, um | Noise of bending strain 11, 22, 12, RMS | Removed at the last step, RMS | Largest within 1 mm of the outline / elsewhere, all steps |
|---|---|---|---|---|---|
| DN-30-1 | 2 | 1.53 / 3.24 | 9, 13, 2 | 81, 105, 36 | 105 / 105 |
| DN-30-1 | 3 | 1.46 / 2.98 | 11, 21, 11 | 83, 120, 45 | 230 / 213 |
| DN-30-1 | 4 | 1.43 / 2.87 | 24, 31, 17 | 110, 152, 58 | 913 / 590 |
| DN-30-2 | 2 | 1.00 / 1.89 | 2, 1, 2 | 4, 112, 44 | 112 / 112 |
| DN-30-2 | 3 | 0.99 / 1.84 | 3, 3, 2 | 17, 113, 49 | 169 / 154 |
| DN-30-2 | 4 | 0.99 / 1.67 | 7, 4, 4 | 35, 147, 52 | 663 / 444 |
| DN-45-3 | 2 | 1.51 / 3.16 | 3, 5, 3 | 114, 68, 31 | 114 / 114 |
| DN-45-3 | 3 | 1.47 / 3.11 | 20, 14, 8 | 116, 77, 34 | 182 / 166 |
| DN-45-3 | 4 | 1.47 / 2.91 | 22, 27, 11 | 215, 131, 73 | 902 / 644 |
| DN-45-4 | 2 | 1.52 / 2.31 | 13, 13, 7 | 131, 100, 31 | 131 / 131 |
| DN-45-4 | 3 | 1.43 / 2.31 | 19, 37, 14 | 131, 100, 31 | 201 / 185 |
| DN-45-4 | 4 | 1.38 / 2.25 | 30, 41, 20 | 158, 107, 45 | 604 / 444 |
| DN-60-1 | 2 | 1.57 / 3.68 | 13, 16, 4 | 137, 63, 52 | 147 / 147 |
| DN-60-1 | 3 | 1.50 / 3.36 | 22, 22, 8 | 147, 73, 61 | 269 / 248 |
| DN-60-1 | 4 | 1.46 / 2.91 | 26, 27, 20 | 201, 157, 100 | 1030 / 741 |
| DN-60-2 | 2 | 1.10 / 2.19 | 4, 5, 5 | 80, 105, 68 | 105 / 105 |
| DN-60-2 | 3 | 1.09 / 2.19 | 5, 8, 6 | 80, 106, 68 | 140 / 136 |
| DN-60-2 | 4 | 1.09 / 1.79 | 8, 10, 6 | 119, 152, 89 | 717 / 547 |

- Noise is well below what is removed. From order 3 to 4 the residual falls most in five of six tests. **Orders 5 and 6 were rejected**: more noise and larger edge values (up to 2284) for little residual.
- **The edge values of order 4 are not verified.** They lie mostly at the corners of the measured region, where the second derivative rests on the polynomial and not on data around the point.
- W at the last step leaves 1.6 to 2 times the unloaded value at order 4, so some shape is still missed.
- The prepared data have Y **down** the image. Assuming up mirrors W and reverses the twist, and the correlation of the shear fields (0.99) does not show it, because the specimen is symmetric. The displacements do.

## Fits, total fields

Prepared data, eight starts, order 4. "Same" counts starts at the best minimum. Fields and scales follow the parameters, so SSR of total fields compares only roughly.

| Tests | Bending | Y0 | K | n | s22 | s33 | s12 | Stress at 0.002, 0/45/90 | r, 0/45/90 | SSR | Same |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DN-30-1 | as measured | 176.6 | 551 | 0.470 | 156.6 | 171.7 | 96.7 | 206, 196, 181 | 1.54, 1.08, 0.91 | 8.432e-3 | 8 / 8 |
| DN-30-1 | removed | 177.7 | 556 | 0.506 | 158.7 | 177.6 | 101.8 | 202, 200, 179 | 1.67, 1.02, 1.00 | 7.543e-3 | 8 / 8 |
| DN-30-2 (4.8 px) | as measured | 163.2 | 474 | 0.391 | 148.8 | 161.0 | 90.2 | 205, 197, 185 | 1.43, 1.09, 0.95 | 1.082e-2 | 8 / 8 |
| DN-30-2 (4.8 px) | removed | 167.0 | 479 | 0.442 | 158.4 | 174.3 | 98.7 | 198, 204, 187 | 1.48, 1.06, 1.16 | 7.852e-3 | 8 / 8 |
| DN-45-3 | as measured | 172.6 | 539 | 0.517 | 172.1 | 186.5 | 103.9 | 194, 205, 194 | 1.35, 1.11, 1.33 | 5.566e-3 | 8 / 8 |
| DN-45-3 | removed | 173.4 | 547 | 0.550 | 176.5 | 190.9 | 107.3 | 191, 207, 195 | 1.33, 1.08, 1.44 | 7.217e-3 | 8 / 8 |
| DN-45-4 | as measured | 180.0 | 541 | 0.534 | 179.4 | 193.9 | 109.0 | 200, 211, 199 | 1.34, 1.08, 1.32 | 9.586e-3 | 8 / 8 |
| DN-45-4 | removed | 184.3 | 563 | 0.568 | 184.8 | 199.2 | 112.5 | 201, 214, 201 | 1.32, 1.07, 1.34 | 8.542e-3 | 8 / 8 |
| DN-60-1 | as measured | 87.6 | 168 | 0.605 | 198.7 | 110.0 | 103.9 | 91, 160, 213 | 0.39, 0.06, -3.26 | 4.238e-3 | 3 / 8 |
| DN-60-1 | removed | 172.9 | 522 | 0.575 | 196.7 | 191.9 | 109.9 | 187, 208, 215 | 0.92, 1.02, 1.65 | 3.436e-3 | 8 / 8 |
| DN-60-2 (4.7 px) | as measured | 80.0 | 139 | 0.574 | 206.4 | 97.2 | 100.1 | 84, 149, 224 | 0.31, -0.03, -2.74 | 6.375e-3 | 3 / 8 |
| DN-60-2 (4.7 px) | removed | 167.2 | 416 | 0.486 | 192.3 | 185.6 | 105.5 | 187, 207, 217 | 0.90, 1.05, 1.67 | 2.996e-3 | 8 / 8 |
| 30+45+60, four sound | as measured | 180.4 | 559 | 0.522 | 183.7 | 192.2 | 105.7 | 202, 208, 206 | 1.18, 1.16, 1.28 | 7.102e-2 | 8 / 8 |
| 30+45+60, four sound | removed | 185.7 | 589 | 0.553 | 188.9 | 197.0 | 108.3 | 205, 210, 208 | 1.17, 1.15, 1.26 | 6.513e-2 | 8 / 8 |

- **The tests still disagree about r**: 30 degrees gives 1.67, 1.02, 1.00 and 60 degrees 0.92, 1.02, 1.65 (dogbones 1.89, 1.38, 2.08). Bending does not explain the misfit of Hill48.
- **The wrong sign can look right, too**: DN-60-1 then has one minimum with r = 1.16, 1.04, 1.58, but 4 times the SSR. A plausible minimum does not show that a correction is right.
- **45+60 is no result**: with four sound tests or all six no start converges at order 4. With order 2 and all six it converges, but to r = 1.45, 0.87, 2.80, unlike any single test.

DN-60 by order and route, lowest minimum:

| | DN-60-1: r, 0/45/90 | Same | DN-60-2 (4.7 pixels): r, 0/45/90 | Same |
|---|---|---|---|---|
| prepared, as measured | 0.39, 0.06, -3.26 | 3 / 8 | 0.31, -0.03, -2.74 | 3 / 8 |
| prepared, order 2 | 0.93, 0.98, 1.82 | 8 / 8 | 0.41, 0.10, -3.62 | 2 / 8 |
| prepared, order 3 | 0.93, 0.98, 1.81 | 8 / 8 | 0.41, 0.11, -3.67 | 2 / 8 |
| prepared, order 4 | 0.92, 1.02, 1.65 | 8 / 8 | 0.90, 1.05, 1.67 | 8 / 8 |
| prepared, order 5 | 0.90, 1.02, 1.68 | 8 / 8 | 0.89, 1.04, 1.68 | 8 / 8 |
| prepared, order 6 | 0.83, 0.97, 1.76 | 8 / 8 | 0.37, 0.13, -4.38 | 2 / 8 |
| raw, as measured | 0.35, -0.00, -2.68 | 3 / 8 | 0.28, 0.00, -2.95 | 3 / 8 |
| raw, order 2 | 0.45, 0.31, -7.11 | 2 / 8 | 0.34, -0.01, -2.70 | 1 / 8 |
| raw, order 4 | 0.90, 1.09, 1.78 | 8 / 8 | 0.41, 0.35, -10.08 | 2 / 8 |

From raw displacements DN-60-1 does not recover with order 3 either, [found later](../../../studies/dc04/log.md#order-of-the-bending-polynomial-on-the-real-tests).

## Fixed fields: a fairer comparison of the fit

Fields of an isotropic material, not updated. All 36 fits have one minimum from eight starts. SSR in 1e-2:

| Test | As measured | Order 2 | Order 3 | Order 4 | Order 4, thinning left in W | Order 4, wrong sign |
|---|---|---|---|---|---|---|
| DN-30-1 | 12.65 | 10.40 | 10.33 | 11.79 | 13.64 | 26.68 |
| DN-30-2 (4.8 px) | 12.86 | 8.29 | 8.30 | 6.17 | 6.00 | 21.15 |
| DN-45-3 | 10.82 | 6.38 | 6.40 | 9.40 | 8.31 | 23.11 |
| DN-45-4 | 9.24 | 9.43 | 9.62 | 12.47 | 11.45 | 22.42 |
| DN-60-1 | 10.23 | 7.24 | 7.28 | 9.69 | 13.26 | 22.09 |
| DN-60-2 (4.7 px) | 9.52 | 5.85 | 5.85 | 5.04 | 4.01 | 15.63 |

- **Leaving the thinning in W fits better in four of six tests** (all but DN-30-1 and DN-60-1). The correction follows from the kinematics and `tests/bending.rs` needs it, so it stays; the fits do not confirm it. Without it DN-60-2 falls back to the false minimum with total fields.
- DN-45-4 is the one test which order 4 makes worse here, by 35%; order 2 leaves it equal.
- For DN-45-3 order 2 lowers the SSR by 41% and order 4 by 13%. The likely cause is the edge values of order 4; not tested separately.

## Flat sheets

Largest error of the flow curve in %, bending kept → removed with order 4. Any change is a loss or luck, since these sheets do not bend.

| Dataset | Uniform | Total | Incremental | Largest false bending strain |
|---|---|---|---|---|
| `hole_notches_stereo/exact` | 2.79 → 2.68 | 2.59 → 2.52 | 3.07 → 3.05 | 85 |
| `stereo_clean_exact` | 1.56 → 4.58 | 2.32 → 2.06 | 2.43 → 1.86 | 119 |
| `stereo_noise1` | 2.74 → 2.82 | 2.76 → 2.81 | 3.19 → 3.33 | 27 |
| `demonstrator/images/exact_level` | 1.49 → 1.56 | 0.73 → 0.75 | 1.16 → 1.20 | 23 |
| `demonstrator/dic/clean` | 1.41 → 1.42 | 0.74 → 0.76 | 1.21 → 1.20 | 47 |
| `demonstrator/dic/noise1` | 1.27 → 1.09 | 0.69 → 0.61 | 0.99 → 0.75 | 62 |
| `demonstrator/dic/noise2` | 1.15 → 1.20 | 0.72 → 0.71 | 1.04 → 1.23 | 64 |
| `demonstrator/dic/noise3` | 1.19 → 1.06 | 0.68 → 0.66 | 1.17 → 0.79 | 71 |
| `demonstrator_realistic/dic/noise2` | 1.59 → 1.94 | 0.73 → 1.02 | 1.61 → 1.06 | 85 |

- **One clear loss**: `stereo_clean_exact`, uniform field, from 1.6 to 4.6% (Y0 = 207.2, H = 1567 to 210.9, 1352). Its axes do not tilt with the sheet. The kept values are those which the [stereo record](stereo-dic.md#fe-specimen-50-load-steps) gives for points with only 0.4 of their subset on the specimen, so it is probably an old set and not typical.
- **J for the thinning comes from planes of sigma 1**, not 2.65 as for F: the errors of the wider ones at notches gave a false bending strain of 163 on the demonstrator with exact displacements, now 23. Changed after seeing these sheets.

## Time

"F and areas" with linear fits, minimum / median of 30 runs, on a machine shared with another job: 66.4 / 73.8 instead of 14.3 / 15.0 ms on 4 threads (`stereo_noise1`, 50 steps), 135.0 / 138.1 instead of 34.6 / 36.8 on 1. Once per dataset, not optimised.

## Limits

- J is that of the face, with its bending strain in it, and slopes times gradients of thickness are neglected: up to 3% of the correction in `tests/bending.rs`.
- Six tests, of which two have a poor calibration. The three tests which the paper left out as bent have no raw images here.
- F comes from the author's files, W from another DIC run on the same images.

```sh
scripts/dic/.venv/bin/python scripts/dic/dc04_stereo.py --help     # W, about 21 minutes with 2 threads
cargo run --release --example dc04 -- orders
cargo run --release --example dc04 -- fit prepared+4 total DN-60-1 DN-60-2
cargo run --release --example dc04 -- fit prepared+4 fixed DN-45-3
cargo run --release --example dc04 -- bending prepared             # table of stored fits
cargo run --release -- stereo_noise1 --thickness 1.5 --youngs-modulus 200500 --poisson-ratio 0.3 --bending keep
```

## Order 3 by default, 2026-12-24

The user's decision (issue 56): 2, 3 and 4 are all reasonable, and where 4 is too high for the test at hand, 2 or 3 it is. The orchestrator chose 3 (`Bending::DEFAULT_ORDER`). `studies/dc04` names its order (`+4`) and does not change.

- **Flat sheet of the demonstrator**, uniform field, noise seed 3: SSR 630 N² with bending kept, 1308, 1291 and 9005 with orders 2, 3 and 4.
- **Real tests with fixed fields**: orders 2 and 3 fit the same within 2%, and better than 4 in four of six tests.
- Order 3 follows W slightly better than order 2 in four of the six tests. Its largest strain within 1 mm of the outline is 140 to 269e-6, against 604 to 1030e-6 with order 4.

What it may cost: order 3 removes less (DN-45-3: 116, 77, 34 against 215, 131, 73e-6). If what order 4 adds is real, the default misses it, and the good minimum of DN-60 with total fields needs order 4 (above).

The demonstrator by order (truth 174, 504, 0.51). Each cell is Y0, K, n; SSR (uniform in N², total in its own scaled units); **largest error of the flow curve in %**, p = 0.001 to 0.0982. All starts agree. The last column is the largest false bending strain at the surface, 1e-6.

| Data | Order | Uniform | Total | Removed |
| --- | --- | --- | --- | --- |
| `dic/noise3` | kept | 174.0, 495, 0.514; 630; **1.23** | 173.9, 503, 0.515; 8.09e-5; **0.68** |  |
| `dic/noise3` | 2 | 174.6, 501, 0.520; 1308; **1.11** | 174.1, 504, 0.517; 8.22e-5; **0.67** | 2 |
| `dic/noise3` | 3 | 174.6, 501, 0.519; 1291; **1.12** | 174.2, 505, 0.517; 8.25e-5; **0.67** | 16 |
| `dic/noise3` | 4 | 178.3, 540, 0.555; 9005; **1.06** | 175.2, 510, 0.523; 8.98e-5; **0.66** | 71 |
| `images/exact_level` | kept | 172.2, 480, 0.499; 120; **1.63** | 173.5, 499, 0.511; 7.32e-5; **0.75** |  |
| `images/exact_level` | 2 | 172.2, 480, 0.499; 121; **1.64** | 173.5, 499, 0.511; 7.41e-5; **0.75** | 1 |
| `images/exact_level` | 3 | 172.2, 480, 0.499; 121; **1.64** | 173.5, 499, 0.511; 7.41e-5; **0.75** | 2 |
| `images/exact_level` | 4 | 172.2, 479, 0.498; 132; **1.70** | 173.5, 499, 0.511; 7.61e-5; **0.76** | 23 |

- **Orders 2 and 3 are all but the same** on flat sheets: the flow curve differs by at most 0.03 points.
- **With noise, order 4 stands apart.** It multiplies the SSR of the uniform field by up to 14 against bending kept, and on seed 3 moves it from Y0 = 174.0, K = 495 to 178.3, 540.
- **The flow curve error does not rank the orders**: against "kept" it changes by at most 0.31 points with order 3 and 0.48 with order 4.

```sh
for b in keep remove:2 remove:3 remove:4; do
  for f in uniform total incremental; do
    cargo run --release -- DATA --hardening ludwik --thickness 1.5 \
        --youngs-modulus 200000 --poisson-ratio 0.3 --bending $b --fields $f
  done
done    # DATA: data/demonstrator/dic/{clean,noise1,noise2,noise3} and images/exact_level
```
