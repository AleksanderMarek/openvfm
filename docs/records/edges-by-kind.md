## Each kind of edge for what it is

2026-12-24, issue 37, synthetic part. `edge_kinds` tells edges apart from the pattern of measured points alone, `--method by-edge` uses quadratics at notches and holes and planes at straight sides and loaded ends, `--ends N` removes N rows at each loaded end after the fit. The real tests are in [`studies/dc04/log.md`](../../studies/dc04/log.md).

### Protocol, committed before the comparison

Written after the cause of the misses at 0 and 90 degrees was found on the exact displacements of `data/hill_dn` (below), so those five sets are known. Nothing else was run with the new methods: not the demonstrator, not the hole specimen, no images, and the decision specimen has no identification at all.

- **Development**: the demonstrator (realistic stereo images); the hole with two notches (realistic 2D images, rendered anew, so its noise is not that of "Free edges"); the deep-notched Hill48 specimen pulled at 0 and 90 degrees (realistic stereo images, new), each angle alone. 30, 45 and 60 degrees are reported.
- **Decision**: a specimen made for this and used for nothing else: 24 x 44 mm, elliptical notch of 3.5 x 2 mm at y = 3 (radius 1.1 mm at its root, tighter than any before), round notch of 2 mm on the other side at y = -4, hole of 1.8 mm between. Von Mises with Ludwik hardening (`third`, realistic 2D images), and Hill48 pulled at 0 and 90 degrees (`third_hill`, exact displacements only).
- **Data**: exact displacements; images without noise; seeds 1 to 3 (`--noise 0.41 0.0385 SEED --vibration 0.02`); the same with the noise near free edges raised by 1.4, as in "Free edges".
- **Measures**: von Mises: largest error of the flow curve, uniform and total fields. Hill48: largest error of stress and of r over all angles, total fields. Incremental fields are reported, not judged.
- **Candidates**: the default (`linear`), `quadratic` and `by-edge`, each with 0, 2, 4 or 8 rows removed at each loaded end; and `by-edge` with planes also where a notch meets a loaded end, with 0, 2 and 4.
- **Conditions**, against the default without removed rows: (1) smaller error on exact displacements; (2) no larger error on the worst seed; (3) the same with raised noise. In both measures (uniform and total, or stress and r), on every specimen which has the data.
- **Choice on development data**: of the candidates which meet all conditions there, or of all if none does, the smallest mean over the four sets (demonstrator, hole, 0, 90 degrees) of the worst case over exact displacements, seeds and raised seeds, in % of flow curve or stress. Within 0.1 points of the best, the fewest removed rows win, then the simpler fit (`linear`, `quadratic`, `by-edge`).
- **Decision**: the chosen one and the default on the decision specimen, once. It is proposed as the default only if it meets (1) to (3) there, and on Hill48 is also within 3% and 0.2. `quadratic` is shown beside them, no part of the rule. "No larger" means as printed, to 0.01 points and 0.001 in r.
- **True areas** of cells cut by the outline need the outline, which a real test does not give for free, so they are no candidate. The chosen method and the exact F are shown with and without them.

### Choice, committed before the decision specimen

No candidate meets all conditions on the development data. Every `quadratic` and `by-edge` fails on the hole specimen with noise (uniform or total fields), every `linear` with removed rows as well. So the smallest mean of the worst cases decides: **`linear` with 8 rows removed at each loaded end**, 4.55%, against 5.28 (`quadratic`, 8 rows), 5.32 (`by-edge`, 8 rows) and 8.69 (default). The two pulls along the material axes dominate this mean: with noise their errors are 5 to 25% with every method. The decision specimen has not been identified yet.

### Result

**No new default.** The method chosen by the rule, `linear --ends 8`, is better than the default on the decision specimen in all judged numbers but one, and misses the rule twice: total fields with raised noise, 2.52 against 2.49%, and the 3% limit in stress for Hill48 at 0 and 90 degrees, 4.10 and 4.00% (default 4.43 and 4.38%).

Decision specimen, largest error in %, uniform / total; Hill48: stress / r, exact displacements:

| Data | Default | **`linear --ends 8`** (chosen) | `quadratic` (beside) |
|---|---|---|---|
| Exact displacements | 7.32 / 2.74 | 6.67 / 2.66 | 4.12 / 2.40 |
| No noise | 5.88 / 2.66 | 4.92 / 2.58 | 2.04 / 2.28 |
| Worst seed | 8.04 / 2.48 | 5.81 / 2.46 | 4.07 / 2.24 |
| Worst seed, raised | 8.67 / 2.49 | 6.53 / **2.52** | 4.73 / 2.70 |
| Hill48, 0 degrees | 4.43 / 0.150 | **4.10** / 0.120 | 4.94 / 0.199 |
| Hill48, 90 degrees | 4.38 / 0.127 | **4.00** / 0.100 | 4.98 / 0.177 |

The specimen itself is sound: exact F returns 0.47 / 0.22%, and 0.16% and 0.002 for both pulls. Incremental fields do not converge there in several sets with every method (`linear` seed 1, as it is and raised; `quadratic` four of eight).

### The misses at 0 and 90 degrees: the four corners

`quadratic` missed the 3% limit on the exact displacements of the deep-notched Hill48 specimen pulled at 0 and 90 degrees. **The cause is the four corners where a notch meets a loaded end**: 504 of 23098 points. Exact F at the points of one kind only, stress error in %:

| Exact F at | 0 degrees | 90 degrees | 45 degrees |
|---|---|---|---|
| nowhere (`quadratic`) | 3.01 | 4.02 | 0.30 |
| notches away from the ends (2356 points) | 3.12 | 3.89 | 0.42 |
| **corners** | **0.14** | **0.12** | 0.17 |
| loaded ends away from the notches (2980) | 2.95 | 3.94 | 0.31 |
| corners, F22 only | 0.52 | 1.50 | |
| corners, F12 and F21 only | 2.53 | 4.35 | |

- **At a corner the window is cut on two sides**, and the wide quadratic extrapolates in both directions. F22 is off by 330e-6 RMS there, up to 1320e-6, no more than at the notches (335 to 342e-6). But the strain there is small, near yield, so the error enters the stress almost elastically: 19 to 22 MPa RMS against 1.2 at the notches and 0.2 to 0.3 elsewhere.
- **At 0 and 90 degrees that error falls on the least determined combination of parameters.** Linearised at the truth, it moves this combination by -3.2% (0) and -7.7% (90), but by -0.5% at 45 degrees, where the stress error is as large. The combination is hardly weaker there (singular value 0.17 and 0.11 against 0.14).
- **So a smaller residual at the truth does not mean better parameters**: the errors of the corners cancel in the sums across the sheet, which is what the residual sees.
- The guess in the issue was half right: F22 is the component, but not in the rows at the ends as such. Removing two rows cures it (0.16 and 0.38%).
- The plane is better there by chance rather than by accuracy: its F22 is worse at the corners (672e-6).

### With noise, one pull along an axis of the material fails with every method

Found on the way, not asked. Total fields, realistic stereo images, seeds 1 to 3, worst stress error in % / r:

| Pull | Default | `linear --ends 8` | `quadratic` | `quadratic --ends 8` | `by-edge --ends 8` |
|---|---|---|---|---|---|
| 0 | 11.97 / 0.362 | 4.95 / 0.183 | 21.01 / 0.587 | 6.16 / 0.214 | 6.16 / 0.214 |
| 90 | 15.49 / 0.425 | 7.32 / 0.264 | 24.79 / 0.843 | 8.27 / 0.282 | 8.27 / 0.282 |
| 30 | 0.88 / 0.035 | 0.86 / 0.034 | 0.47 / 0.021 | 0.25 / 0.010 | 0.25 / 0.010 |
| 45 | 0.78 / 0.037 | 0.73 / 0.033 | 0.44 / 0.017 | 0.60 / 0.019 | 0.60 / 0.019 |
| 60 | 0.71 / 0.035 | 0.76 / 0.036 | 0.70 / 0.025 | 0.29 / 0.020 | 0.29 / 0.020 |
| **0+90 together** | 0.74 / 0.030 | 0.70 / 0.029 | 0.68 / 0.029 | 0.54 / 0.016 | 0.54 / 0.016 |
| 0+45+90 | 0.23 / 0.018 | 0.29 / 0.023 | 0.16 / 0.005 | 0.19 / 0.011 | 0.19 / 0.011 |
| 30+45+60 | 0.43 / 0.027 | 0.45 / 0.027 | 0.12 / 0.003 | 0.34 / 0.013 | 0.34 / 0.013 |

Without noise the default gives 1.6 and 1.4% at 0 and 90 degrees. All seeds err to the same side, so repeats do not show it. The DIC is as good as at the other angles (0.19 micrometres RMS). One stress state too few is not cured by a better fit; a second direction of pull cures it.

### Development data

Worst case over exact displacements, seeds and raised seeds, both measures, in %, and the conditions which fail (1 exact, 2 seeds, 3 raised):

| Candidate | Demonstrator | Hole | 0 | 90 | Mean | Fails |
|---|---|---|---|---|---|---|
| `linear` (default) | 1.98 | 3.02 | 13.28 | 16.48 | 8.69 | |
| 2 rows | 1.80 | 4.09 | 8.20 | 11.21 | 6.33 | hole 1 2 3, 0: 1, 90: 1 |
| 4 rows | 1.68 | 4.58 | 5.52 | 8.13 | 4.98 | hole 1 2 3, 0: 1, 90: 1 |
| **8 rows** | 1.48 | 4.37 | 5.05 | 7.32 | **4.55** | hole 1 2 3, 0: 1, 90: 1 |
| `quadratic` | 0.76 | 2.55 | 21.01 | 24.79 | 12.28 | hole 2 3, 0 and 90: 1 2 3 |
| 2 rows | 0.62 | 4.27 | 10.33 | 15.82 | 7.76 | hole 2 3, 90: 1 |
| 4 rows | 0.79 | 5.34 | 8.72 | 13.12 | 6.99 | hole 2 3 |
| 8 rows | 0.69 | 5.01 | 6.87 | 8.54 | 5.28 | hole 2 3 |
| `by-edge` | 1.19 | 3.98 | 21.33 | 25.16 | 12.91 | hole 2 3, 0 and 90: 1 2 3 |
| 2 rows | 0.87 | 5.02 | 10.49 | 15.95 | 8.08 | hole 2 3, 90: 1 |
| 4 rows | 0.87 | 5.46 | 8.74 | 13.14 | 7.05 | hole 2 3 |
| 8 rows | 0.73 | 5.14 | 6.87 | 8.54 | 5.32 | hole 2 3 |
| `by-edge`, planes at corners | 1.16 | 3.98 | 13.93 | 16.81 | 8.97 | hole 2 3, 0: 2 3, 90: 1 2 3 |
| 2 rows | 0.99 | 5.02 | 8.94 | 12.51 | 6.86 | hole 2 3, 90: 1 |
| 4 rows | 0.91 | 5.46 | 7.25 | 10.23 | 5.96 | hole 2 3, 90: 1 |

Uniform / total for the main ones, exact; worst seed; raised:

| | Default | `linear --ends 8` | `quadratic` | `quadratic --ends 8` | `by-edge` | `by-edge --ends 8` |
|---|---|---|---|---|---|---|
| Demonstrator | 1.63/0.75; 1.83/0.78; 1.98/0.76 | 1.31/0.66; 1.45/0.68; 1.48/0.68 | 0.20/0.22; 0.59/0.30; 0.76/0.33 | 0.40/0.22; 0.62/0.43; 0.69/0.49 | 0.68/0.43; 0.94/0.47; 1.19/0.52 | 0.66/0.30; 0.66/0.40; 0.73/0.45 |
| Hole | 2.98/2.84; 2.53/1.78; 3.02/1.71 | 2.96/2.85; 4.00/2.00; 4.37/1.99 | 1.82/1.80; 1.99/1.82; 2.55/1.87 | 1.83/1.93; 4.47/1.06; 5.01/1.09 | 2.29/2.35; 3.40/1.23; 3.98/1.18 | 2.27/2.37; 4.68/1.53; 5.14/1.49 |

- **Planes at straight sides are not harmless.** On exact displacements they cost 0.46 / 0.44 points on the hole specimen and 0.40 / 0.14 on the demonstrator (quadratics everywhere else). In narrow specimens the notch or hole is near the side, so strain does change there. With noise planes are better or worse by case.
- **Removed rows cost the uniform field accuracy with noise on the hole specimen**, 2.5 to 4.0% with planes and 2.0 to 4.5% with quadratics, while total fields gain with quadratics. On exact displacements they change at most 0.02 / 0.13 points there, so it is noise, not bias. The rows next to the ends are among the least strained; that their loss weakens the information on Y0 is likely and was not tested.

### Looked at after the decision, no part of it

On the decision specimen, exact; worst seed; raised, then Hill48 at 0 and 90 degrees:

| | Uniform / total | Hill48, stress / r |
|---|---|---|
| Default | 7.32/2.74; 8.04/2.48; 8.67/2.49 | 4.43/0.150, 4.38/0.127 |
| `quadratic --ends 2` | 3.94/2.26; 3.36/2.31; 4.31/2.74 | |
| `quadratic --ends 4` | 3.71/2.29; 2.91/2.31; 3.64/2.72 | |
| **`quadratic --ends 8`** | 3.23/2.34; 2.71/2.05; 3.67/2.41 | 3.62/0.142, 3.53/0.119 |
| `by-edge` | 5.98/2.63; 7.15/2.38; 7.76/2.64 | 4.28/0.149, 4.22/0.127 |
| `by-edge --ends 8` | 5.21/2.46; 4.76/2.26; 5.45/2.42 | 3.75/0.114, 3.63/0.092 |
| Default, exact F within 8 points of free edges | 1.21/0.65; 6.19/0.86; 6.18/0.85 | |

- **With total fields, `quadratic --ends 8` and `by-edge --ends 8` are no worse than the default in any judged case of the four specimens** (exact, worst seed, raised; flow curve, or stress and r). `quadratic --ends 8` is the better of the two in most and has nothing new but the rows. Both miss the rule through the uniform field on the hole specimen, and 3% at the tight notch. As this was seen afterwards, it is a proposal for the real tests, not a result of the protocol. At 30, 45 and 60 degrees, reported only, the one exception is the exact 45: 0.24 against 0.16%.
- The mean of worst cases rewarded the two pulls which fail with every method. A rule for total fields alone, or without them, would have chosen otherwise; it was not changed.

### True areas of cut cells

`displacement::cell_areas_within`, from the known outline. Largest error in %, whole cells → true areas:

| | Exact F | Displacements |
|---|---|---|
| Hill48 0 degrees | 0.27 → 0.07 | `quadratic` 3.01 → 4.38; `by-edge --ends 8` 0.19 → 0.45 |
| 90 degrees | 0.31 → 0.11 | 4.02 → 5.53; 0.22 → 0.30 |
| 45 degrees | 0.35 → 0.03 | 0.30 → 0.07; 0.24 → 0.27 |
| Hole, uniform / total | 0.11 / 0.13 → 0.04 / 0.03 | `quadratic` 1.82 / 1.80 → 1.83 / 1.82 |
| Decision, uniform / total | 0.47 / 0.22 → 0.38 / 0.15 | not run |

**With exact F they remove most of what is left; with fitted F they gain nothing**, as the error of F is larger and partly cancels that of the area. A real test would need the outline within 0.02 mm to gain 0.1%. So it stays a function of the library, without an option on the command line.

### Checks

- Default, `quadratic` and `gaussian` give the same files as master (e6b5c80, same compiler) to the last bit: F, stress, work and fits of the demonstrator (seed 1) and the hole specimen, total fields.
- Rust 1.97 and 1.100.1 give the same printed results for two methods at two pulls, and the same fit of the demonstrator.

### Time

F and areas, 4 threads, 30 runs, Ryzen 9 7950X, Rust 1.100.1, **other jobs on the machine (load 11 on 32 threads)**. Minimum / median in ms:

| | `linear` | `quadratic` | `by-edge` |
|---|---|---|---|
| Demonstrator with W, 28 steps | 16.6 / 18.0 | 69.8 / 75.8 | 31.1 / 32.4 |
| Decision specimen, 50 steps | 8.0 / 8.6 | 37.8 / 40.5 | 28.0 / 28.7 |

### Limits

- One decision specimen, von Mises images in 2D, one speckle pattern, three seeds; Hill48 there without images.
- The hole specimen was rendered anew: its worst seeds differ from "Free edges" by up to 0.14 points (`quadratic`, uniform 1.99 against 1.86), which is as large as the differences which decide.
- "Raised" is no model of why real edges are worse. The kinds of edges were tested on clean outlines; a ragged or tilted side counts as a notch.
- Nothing above used a real test. For those, and for order 2, 3 or 4 of the bending polynomial, see [the log of the DC04 study](../../studies/dc04/log.md).

### Images of the first specimen with known parameters

2026-12-24, on the laptop. The three sets of displacements which come from images and have a known truth (Y0 = 210, H = 1600, E = 200500), all rows (`--trim none`), large deformation. Judged by the rule set beforehand in `studies/dc04/protocol.md`: with total fields, the error of `quadratic --ends 8` no larger than that of the default on any set. Y0, H; **largest error of the flow curve in %**, plastic strain 0.001 to 0.1:

| Data | Fields | Default (`linear`) | `linear --ends 8` | `quadratic` | `quadratic --ends 8` |
|---|---|---|---|---|---|
| `full_data_displacement` | uniform | 209.4, 1584; **0.57** | 209.3, 1610; **0.32** | 210.1, 1593; **0.17** | 209.8, 1598; **0.13** |
| | total | 209.1, 1617; **0.43** | 209.4, 1610; **0.28** | 209.6, 1610; **0.19** | 209.6, 1611; **0.20** |
| `image_clean` | uniform | 209.5, 1579; **0.71** | 209.3, 1613; **0.31** | 210.1, 1603; **0.10** | 209.8, 1604; **0.10** |
| | total | 209.0, 1620; **0.45** | 209.4, 1614; **0.30** | 209.7, 1605; **0.13** | 209.5, 1615; **0.27** |
| `image_noise1pc` | uniform | 209.9, 1584; **0.46** | 209.4, 1620; **0.39** | 210.6, 1611; **0.45** | 209.8, 1615; **0.38** |
| | total | 209.0, 1630; **0.55** | 209.3, 1625; **0.47** | 209.9, 1613; **0.31** | 209.5, 1628; **0.61** |

- **`quadratic --ends 8` fails the rule**: with noise and total fields 0.61 against 0.55%. Both are largest at the end of the curve, where H is too high (by 1.7 and 1.9%). The default also has the lower Y0 (-0.46 against -0.26%), which hides some of that.
- **`quadratic` with all rows is the best with total fields on all three sets**, and removed rows help planes but cost quadratics up to 0.30 points. This specimen has no material axes and hardly shows the corners.
- With the uniform field `quadratic --ends 8` is better than the default on all three, the reverse of the hole specimen.
- One specimen and one pattern of noise, which hardly changes between load steps. All errors are below 0.8%. Every fit has one minimum from three starts.

The measured DC04 tests are in [the log of that study](../../studies/dc04/log.md).

### Commands

`CCX` is the packaged CalculiX, `CCX_HILL` that with `umat_hill.f`; D is any folder.

```sh
# FE, for each NAME: CCX=<ccx> uv run --project scripts/fe scripts/fe/specimen.py OPTIONS --ramp 1.5 --steps 50 --output D/NAME --exact D/NAME_exact --work D/work/NAME
# NAME fe_hole_notches:  --shape hole-notches --size 0.7 --size-at-cuts 0.25 --pull 0.4
# NAME third:            --width 24 --height 44 --roi 22 --cut=12,3,3.5,2 --cut=-12,-4,2,2 --cut=1,-1,1.8,1.8 --hardening ludwik --pull 0.45 --size 0.7 --size-at-cuts 0.25
# NAME third_hill0, 90:  as third, with CCX_HILL, --y0 174.3 --k 504.4 --n 0.51 --hill 176.7,190.5,106.3 --angle 90 (0 for the pull at 90)
CCX=$CCX_HILL PULLS="0 90" scripts/fe/hill_dn.sh D/hill D/work    # then D/dn0, D/dn0_exact, ... are links to D/hill/0, D/hill/0_exact, ...
uv run --project scripts/dic scripts/dic/images.py --realistic --calculix D/work/third --roi 22 --output D/images/third
uv run --project scripts/dic scripts/dic/correlate.py --images D/images/third --job D/images/third --like D/images/third/exact --output D/third_dic/clean
uv run --project scripts/dic scripts/dic/correlate.py --images D/images/third --job D/images/third --like D/images/third/exact --output D/third_dic/noise1 --noise 0.41 0.0385 1 --vibration 0.02    # and 2, 3; the hole specimen to D/edge_test_clean, D/edge_test_noise1
uv run --project scripts/dic scripts/dic/stereo_images.py --realistic --calculix D/work/0 --roi 17.6 --margin 100 --output D/images/dn0
uv run --project scripts/dic scripts/dic/stereo_correlate.py --images D/images/dn0 --output D/dn0_dic/noise1 --noise 0.41 0.0385 1 --vibration 0.02    # and clean, 2, 3
CCX=$CCX uv run --project scripts/demonstrator scripts/demonstrator/run.py --realistic --output D/demonstrator_realistic
M=p:1:2.65,p:1:2.65+t2,p:1:2.65+t4,p:1:2.65+t8,edges:2.65,edges:2.65+t2,edges:2.65+t4,edges:2.65+t8,by-edge,by-edge+t2,by-edge+t4,by-edge+t8,k:qppp,k:qppp+t2,k:qppp+t4
cargo run --release --example edge_study -- demonstrator --data D --method $M    # and hole
cargo run --release --example edge_study -- dn --data D --group 0 --group 90 --method $M
cargo run --release --example edge_study -- third --data D --method p:1:2.65,p:1:2.65+t8,edges:2.65
cargo run --release --example edge_study -- third-hill --data D --group 0 --group 90 --method p:1:2.65,p:1:2.65+t8,edges:2.65
cargo run --release --example edge_study -- dn --data D --errors --group 0 --group 90 --group 45 --method edges:2.65,k:xqqq,k:qxqq,k:qqqx    # the corners
cargo run --release -- image_noise1pc --trim none --fields total --method quadratic --ends 8    # the first specimen; see its table for the others
```
