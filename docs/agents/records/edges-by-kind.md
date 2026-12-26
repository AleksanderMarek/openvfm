# Each kind of edge for what it is

2026-12-24, issue 37, synthetic part. `edge_kinds` tells edges apart from the pattern of measured points alone, `--method by-edge` uses quadratics at notches and holes and planes at straight sides and loaded ends, `--ends N` removes N rows at each loaded end after the fit. The real tests are in [`studies/dc04/log.md`](../../../studies/dc04/log.md).

## Protocol and outcome

Written and committed before the comparison:

- **Development**: the demonstrator; the hole with two notches; the deep-notched Hill48 specimen pulled at 0 and 90 degrees, each alone. **Decision**: a specimen used for nothing else, with a notch of radius 1.1 mm at its root, tighter than any before; von Mises with Ludwik hardening (`third`) and Hill48 at 0 and 90 degrees (`third_hill`, exact displacements only).
- **Data**: exact displacements; realistic images, seeds 1 to 3; the same with noise near free edges raised by 1.4, as in [free edges](free-edges.md).
- **Candidates**: `linear` (default), `quadratic` and `by-edge`, each with 0, 2, 4 or 8 rows removed at each loaded end; `by-edge` with planes where a notch meets a loaded end, with 0, 2 and 4.
- **Conditions**, against the default without removed rows: (1) smaller error on exact displacements; (2) no larger error on the worst seed; (3) the same raised. In uniform and total fields, or in stress and r, on every specimen.
- **Choice**: of those which meet all, or of all if none does, the smallest mean of the worst cases over the four development sets. **It becomes the default only if** it meets (1) to (3) on the decision specimen, and on Hill48 is also within 3% and 0.2.

**Choice: `linear --ends 8`.** No candidate met all conditions on the development data. It has the smallest mean, 4.55%, against 5.28 (`quadratic`, 8 rows), 5.32 (`by-edge`, 8 rows) and 8.69 (default).

**Outcome: no new default.** On the decision specimen `linear --ends 8` is better than the default in all judged numbers but one, and misses the rule twice: total fields with raised noise, 2.52 against 2.49%, and the 3% limit for Hill48, 4.10 and 4.00%.

## Result

Decision specimen, largest error in %, uniform / total; Hill48: stress / r, exact displacements:

| Data | Default | **`linear --ends 8`** (chosen) | `quadratic` (beside) |
|---|---|---|---|
| Exact displacements | 7.32 / 2.74 | 6.67 / 2.66 | 4.12 / 2.40 |
| No noise | 5.88 / 2.66 | 4.92 / 2.58 | 2.04 / 2.28 |
| Worst seed | 8.04 / 2.48 | 5.81 / 2.46 | 4.07 / 2.24 |
| Worst seed, raised | 8.67 / 2.49 | 6.53 / **2.52** | 4.73 / 2.70 |
| Hill48, 0 degrees | 4.43 / 0.150 | **4.10** / 0.120 | 4.94 / 0.199 |
| Hill48, 90 degrees | 4.38 / 0.127 | **4.00** / 0.100 | 4.98 / 0.177 |

Looked at after the decision, no part of it. Exact; worst seed; raised, then Hill48 at 0 and 90 degrees:

| | Uniform / total | Hill48, stress / r |
|---|---|---|
| **`quadratic --ends 8`** | 3.23/2.34; 2.71/2.05; 3.67/2.41 | 3.62/0.142, 3.53/0.119 |
| `by-edge` | 5.98/2.63; 7.15/2.38; 7.76/2.64 | 4.28/0.149, 4.22/0.127 |
| `by-edge --ends 8` | 5.21/2.46; 4.76/2.26; 5.45/2.42 | 3.75/0.114, 3.63/0.092 |
| Default, exact F within 8 points of free edges | 1.21/0.65; 6.19/0.86; 6.18/0.85 | |

- Exact F returns 0.47 / 0.22% here, and 0.16% and 0.002 for both pulls, so the specimen itself is sound. Incremental fields do not converge in several sets with every method.
- **With total fields, `quadratic --ends 8` and `by-edge --ends 8` are no worse than the default in any judged case of the four specimens.** `quadratic --ends 8` is the better of the two in most. As this was seen afterwards, it was a proposal for the real tests, not a result of the protocol. **The real tests [do not support it](../../../studies/dc04/log.md#edges-on-the-real-tests).**
- The mean of worst cases rewarded the two pulls which fail with every method. A rule for total fields alone, or without them, would have chosen otherwise; it was not changed.

## The misses at 0 and 90 degrees: the four corners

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

## With noise, one pull along an axis of the material fails with every method

Total fields, realistic stereo images, seeds 1 to 3, worst stress error in % / r (`by-edge --ends 8` equals `quadratic --ends 8`):

| Pull | Default | `linear --ends 8` | `quadratic` | `quadratic --ends 8` |
| --- | --- | --- | --- | --- |
| 0 | 11.97 / 0.362 | 4.95 / 0.183 | 21.01 / 0.587 | 6.16 / 0.214 |
| 90 | 15.49 / 0.425 | 7.32 / 0.264 | 24.79 / 0.843 | 8.27 / 0.282 |
| 30 | 0.88 / 0.035 | 0.86 / 0.034 | 0.47 / 0.021 | 0.25 / 0.010 |
| 45 | 0.78 / 0.037 | 0.73 / 0.033 | 0.44 / 0.017 | 0.60 / 0.019 |
| 60 | 0.71 / 0.035 | 0.76 / 0.036 | 0.70 / 0.025 | 0.29 / 0.020 |
| **0+90 together** | 0.74 / 0.030 | 0.70 / 0.029 | 0.68 / 0.029 | 0.54 / 0.016 |
| 0+45+90 | 0.23 / 0.018 | 0.29 / 0.023 | 0.16 / 0.005 | 0.19 / 0.011 |
| 30+45+60 | 0.43 / 0.027 | 0.45 / 0.027 | 0.12 / 0.003 | 0.34 / 0.013 |

Without noise the default gives 1.6 and 1.4% at 0 and 90 degrees. All seeds err to the same side, so repeats do not show it. One stress state too few is not cured by a better fit; a second direction of pull cures it.

## Development data

Worst case over exact displacements, seeds and raised seeds, both measures, in %, and the conditions which fail (1 exact, 2 seeds, 3 raised):

| Candidate | Demonstrator | Hole | 0 | 90 | Mean | Fails |
|---|---|---|---|---|---|---|
| `linear` (default) | 1.98 | 3.02 | 13.28 | 16.48 | 8.69 | |
| **8 rows** | 1.48 | 4.37 | 5.05 | 7.32 | **4.55** | hole 1 2 3, 0: 1, 90: 1 |
| `quadratic` | 0.76 | 2.55 | 21.01 | 24.79 | 12.28 | hole 2 3, 0 and 90: 1 2 3 |
| `by-edge` | 1.19 | 3.98 | 21.33 | 25.16 | 12.91 | hole 2 3, 0 and 90: 1 2 3 |
| `by-edge`, planes at corners | 1.16 | 3.98 | 13.93 | 16.81 | 8.97 | hole 2 3, 0: 2 3, 90: 1 2 3 |

| Uniform / total: exact; worst seed; raised | Default | `linear --ends 8` | `quadratic` | `quadratic --ends 8` | `by-edge` | `by-edge --ends 8` |
|---|---|---|---|---|---|---|
| Demonstrator | 1.63/0.75; 1.83/0.78; 1.98/0.76 | 1.31/0.66; 1.45/0.68; 1.48/0.68 | 0.20/0.22; 0.59/0.30; 0.76/0.33 | 0.40/0.22; 0.62/0.43; 0.69/0.49 | 0.68/0.43; 0.94/0.47; 1.19/0.52 | 0.66/0.30; 0.66/0.40; 0.73/0.45 |
| Hole | 2.98/2.84; 2.53/1.78; 3.02/1.71 | 2.96/2.85; 4.00/2.00; 4.37/1.99 | 1.82/1.80; 1.99/1.82; 2.55/1.87 | 1.83/1.93; 4.47/1.06; 5.01/1.09 | 2.29/2.35; 3.40/1.23; 3.98/1.18 | 2.27/2.37; 4.68/1.53; 5.14/1.49 |

- With 8 rows removed the means are 5.28 (`quadratic`) and 5.32 (`by-edge`); both fail on the hole specimen only (2, 3).
- **Planes at straight sides are not harmless.** On exact displacements they cost 0.46 / 0.44 points on the hole specimen and 0.40 / 0.14 on the demonstrator. In narrow specimens the notch or hole is near the side, so strain changes there too.
- **Removed rows cost the uniform field accuracy with noise on the hole specimen**, 2.5 to 4.0% with planes and 2.0 to 4.5% with quadratics, while total fields gain with quadratics. On exact displacements they change at most 0.02 / 0.13 points there, so it is noise, not bias.

## True areas of cut cells

`displacement::cell_areas_within`, from the known outline. Largest error in %, whole cells → true areas:

| | Exact F | Displacements |
|---|---|---|
| Hill48 0 degrees | 0.27 → 0.07 | `quadratic` 3.01 → 4.38; `by-edge --ends 8` 0.19 → 0.45 |
| 90 degrees | 0.31 → 0.11 | 4.02 → 5.53; 0.22 → 0.30 |
| 45 degrees | 0.35 → 0.03 | 0.30 → 0.07; 0.24 → 0.27 |
| Hole, uniform / total | 0.11 / 0.13 → 0.04 / 0.03 | `quadratic` 1.82 / 1.80 → 1.83 / 1.82 |
| Decision, uniform / total | 0.47 / 0.22 → 0.38 / 0.15 | not run |

**With exact F they remove most of what is left; with fitted F they gain nothing**, as the error of F is larger and partly cancels that of the area. A real test would need the outline within 0.02 mm to gain 0.1%. So it stays a function of the library, without an option on the command line.

## Images of the first specimen with known parameters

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
- One specimen and one pattern of noise, which hardly changes between load steps. All errors are below 0.8%.

## Time

F and areas, 4 threads, 30 runs, Ryzen 9 7950X, other jobs on the machine, minimum / median in ms for `linear`, `quadratic` and `by-edge`: demonstrator with W, 28 steps, 16.6 / 18.0, 69.8 / 75.8, 31.1 / 32.4; decision specimen, 50 steps, 8.0 / 8.6, 37.8 / 40.5, 28.0 / 28.7.

## Limits

- One decision specimen, von Mises images in 2D, one speckle pattern, three seeds; Hill48 there without images.
- The hole specimen was rendered anew: its worst seeds differ from "Free edges" by up to 0.14 points (`quadratic`, uniform 1.99 against 1.86), which is as large as the differences which decide.
- "Raised" is no model of why real edges are worse. The kinds of edges were tested on clean outlines; a ragged or tilted side counts as a notch.

## Commands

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
CCX=$CCX uv run --project scripts/demonstrator scripts/demonstrator/run.py --realistic --output D/demonstrator_realistic    # at commit aa64480: later versions have another specimen
M=p:1:2.65,p:1:2.65+t2,p:1:2.65+t4,p:1:2.65+t8,edges:2.65,edges:2.65+t2,edges:2.65+t4,edges:2.65+t8,by-edge,by-edge+t2,by-edge+t4,by-edge+t8,k:qppp,k:qppp+t2,k:qppp+t4
cargo run --release --example edge_study -- demonstrator --data D --method $M    # and hole
cargo run --release --example edge_study -- dn --data D --group 0 --group 90 --method $M
cargo run --release --example edge_study -- third --data D --method p:1:2.65,p:1:2.65+t8,edges:2.65
cargo run --release --example edge_study -- third-hill --data D --group 0 --group 90 --method p:1:2.65,p:1:2.65+t8,edges:2.65
cargo run --release --example edge_study -- dn --data D --errors --group 0 --group 90 --group 45 --method edges:2.65,k:xqqq,k:qxqq,k:qqqx    # the corners
cargo run --release -- image_noise1pc --trim none --fields total --method quadratic --ends 8    # the first specimen; see its table for the others
```
