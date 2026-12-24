# Log: other specimens with a Yld2000-2D material

Issue #54: does one test of another shape determine the yield surface of a DC04-like Yld2000-2D material better than one deep-notched test, or as well as three? The issue is the specification, except where the user decided otherwise since, see below. Shapes: [specimen-shapes.md](specimen-shapes.md). Measures: "Hill48 fitted to a Yld2000-2D material" in [`../anisotropy_fe/log.md`](../anisotropy_fe/log.md).

## State, 2026-12-24: done

FE, checks, noise and fits are finished; nothing runs. Data and stored tables (31 GB with the files of CalculiX) are in `data/shapes` of the main checkout, fits in `data/shapes/fits`. The [gallery](gallery.md) shows strain and stress states of every shape at 45 degrees, from FE and after DIC on virtual images; see "Gallery" below. The sections below: decisions, expectations as committed before the first fit, how to run, results.

### Decisions of the user, 2026-12-24

- Regions, fields of view and `compliant` approved; 9 pixels between points for all. Pull of the hourglass 1.75 mm, not 2.0.
- Stress check: 0.6 MPa RMS at **yielded integration points with less than 0.5 MPa through the thickness**. The value on the grid is reported only.
- Deep-notched with the tall region only. A noise seed for every pull.
- **No pass or fail limits on parameters from smoothed or noisy data.** Rules 1 to 6 of the issue are not verdicts. Errors and their scatter over seeds stand beside those of deep-notched, and the answer is in words, "these data cannot tell" included.

### Expectations, written before the first fit

Known when this was written: the sizing runs, the fits of `data/yld2000_dn` in the log of `anisotropy_fe` (low region, 1.5 mm of pull), and the failed trial with one seed on a von Mises hourglass. No fit of any of the present data.

Measures: largest error of the stress in tension over all angles, 0.002 to 0.1 (%); largest error of r; error of the equibiaxial stress (%).

| Checks on FE | Expected | Limit |
|---|---|---|
| Force through five sections against the reaction, all steps | 0.05 to 0.25% | 0.5% |
| Uniform field at the truth, RMS residual over the largest force | 0.02 to 0.1% | 0.2% |
| Stress at yielded integration points with less than 0.5 MPa through the thickness, RMS | 0.35 MPa | 0.6 MPa |
| Stress on the grid, RMS | 0.5 MPa deep-notched, 2 to 5 MPa the others | none |
| Force in the last step (3.1% more pull) | rises by 0.3 to 0.7% | rises |
| Largest strain | 22 to 28% | 35% |
| Half the element sizes: force; stress of the exact fit | 0.1%; changes by less than 0.1% | 0.3%; none |

| Fits, expected sizes | Deep-notched | The others |
|---|---|---|
| Exact F, 45 alone | 0.5 to 1%; 0.03; 0.3% | all below 2% and 0.15; hourglass and perforated cross best in equibiaxial stress, below 0.2% |
| Exact F, 30+45+60 | 0.2%; 0.02; 0.1% | the same within 0.2% |
| Exact displacements, 45 alone | 1 to 3%; 0.1; 1% | 2 to 5%, as more of their points lie near edges with small radii; D the least |
| Exact displacements, 30+45+60 | 0.3 to 0.5%; 0.05 to 0.1; 0.2% | 1 to 3%; 0.1 to 0.3; 1% |
| Noisy, 45 alone | few or no starts converge, stress off by more than 5% | the same for at least four of the five |
| Noisy, 30+45+60 | as exact displacements, scatter over seeds 0.1% and 0.02 | as exact displacements; bias larger than scatter |
| Pairs at 45 with deep-notched, noisy, against deep-notched 45+90 | 45+90: 1%; 0.1; 0.5% | the hourglass gives a smaller equibiaxial error, no other shape clearly; stress and r no better than 45+90, which sees another angle |

- **By shape.** Spline notch and D add mostly shear and tension, gain little, and lose at edges (spline notch) or by a pitch of 0.41 mm (D). The hourglass is the likeliest gain, in equibiaxial stress. The perforated cross has the largest biaxial area, but at 1% strain and with a third of its points at edges. `compliant` has many states from tension to shear and no biaxial tension; half of its points stay nearly elastic, so its one test may see many angles but with little signal.
- **Removed rows** change deep-notched little (0.1% in stress); most the D, whose peak of strain is near the ends of the region.
- **The answer we expect**: no single test of any shape replaces three deep-notched ones once there is noise, because one angle of pull leaves the other directions to the model. With exact F all shapes do it, so exact F does not tell them apart.

### How to run

Shell scripts of this folder; each skips what exists, so a second call resumes. They need `data/shapes` of the main checkout.

```sh
export CCX=$HOME/.local/share/vfm-fe/umat_yld2000/ccx
JOBS=6 THREADS=2 studies/specimens/run_fe.sh data/shapes 45
JOBS=14 THREADS=1 studies/specimens/run_fe.sh data/shapes 30 60 0 90
studies/specimens/checks.sh data/shapes 0 30 45 60 90
JOBS=6 studies/specimens/fits.sh noise data/shapes                       # seeds 100 x repeat + pull
for what in exact linear noisy pairs rows quadratic; do JOBS=2 THREADS=4 studies/specimens/fits.sh $what data/shapes; done
python3 studies/specimens/tables.py data/shapes/fits --short             # and --short 0, --seeds, or nothing for all
# half the element sizes
MATERIAL=yld2000 SHAPE=hourglass PULLS=45 SIZES="0.3 0.0625" scripts/fe/hill_dn.sh data/shapes/hourglass_half data/shapes/hourglass_half/work 3
studies/specimens/checks.sh data/shapes 45 -- hourglass_half
YLD2000_DN=data/shapes/hourglass_half cargo run --release --example yld2000_fe -- control exact ends=8 45
# the recorded fit of the low region, unchanged
cargo run --release --example yld2000_fe -- control 45 30+45+60
```

## Results, 2026-12-24

**Answer.** No single test of another shape replaces three deep-notched ones once strain comes from displacements, with or without noise: the spline notch, the most repeatable, has 2.7 times their stress error. Whether one test of another shape is better than one deep-notched test, these data cannot tell. The spline notch and, in stress and r, the hourglass are better with 8 rows removed; without that, deep-notched is as good or better.

- **With exact F every shape determines the surface**: three angles within 0.25% in stress and 0.011 in r, one angle within 0.5% except deep-notched (2.0%) and the spline notch (1.2%), which see the fewest stress states. So strain states do matter, as intended, but only while strain is exact.
- **The local fit undoes it.** On exact displacements the shapes with tight radii are off by 1.2 to 8.4% in stress at three angles, deep-notched by 0.6%. This is bias, not scatter: noise changes it little, and three angles do not average it out.
- **Deep-notched 30+45+60 stays best in stress and equibiaxial stress**: 0.60% (0.42 to 0.74 over the three repeats) and 0.14% (0.10 to 0.36). In r the spline notch is better, 0.023 against 0.079 at three angles, and also with one test.
- **Spline notch, one noisy test**: 1.62% (1.60 to 1.63), r 0.027 (0.015 to 0.066), equibiaxial 0.35% (0.25 to 0.69). One deep-notched test: 4.16% (2.81 to 4.25), 0.209, 0.82%. Without removed rows it is 1.66% against 1.54% (0.94 to 2.71): equal in stress, and r equal too (0.091, 0.097). The small scatter of the spline notch says that bias, not noise, sets its error; that its stress error is small may be luck of the bias. On exact displacements it has a second minimum with r 0.26 off, where five of eight starts end.
- **Hourglass, one noisy test**: 2.67% (2.54 to 2.91), r 0.096, but 4.5% (3.5 to 4.9) in equibiaxial stress, the measure it was chosen for. More angles do not help.
- **These data cannot tell** whether the spline notch would keep its lead over one deep-notched test with another strain route, noise or region: removing 8 rows alone decides it.

### Main table

Errors: largest of the stress in tension over all angles, % ; largest of r ; equibiaxial stress, %. With noise the median of three repeats and their range. Total sensitivity fields, default local fit, 8 rows removed at each loaded end, 8 starts. `!`: in this fit, or in a repeat, no start met the convergence criterion of the solver (see below).

| Group | Shape | Exact F | Exact displacements | Noisy, three repeats |
|---|---|---|---|---|
| 45 | deep-notched | 2.00; 0.034; 0.30 ! | 2.41; 0.151; 0.31 ! | 4.16 (2.81 to 4.25); 0.209 (0.190 to 0.217); 0.82 (0.19 to 1.11) ! |
| 45 | hourglass | 0.40; 0.013; 0.35 | 3.03; 0.079; 4.04 ! | 2.67 (2.54 to 2.91); 0.096 (0.095 to 0.109); 4.48 (3.49 to 4.86) ! |
| 45 | spline notch | 1.20; 0.056; 0.11 ! | 1.76; 0.116; 0.99 | 1.62 (1.60 to 1.63); 0.027 (0.015 to 0.066); 0.35 (0.25 to 0.69) ! |
| 45 | D | 0.50; 0.016; 0.42 | 5.08; 0.205; 3.41 | 18.63 (9.98 to 20.66); 2.157 (0.107 to 3.125); 25.62 (14.26 to 29.85) ! |
| 45 | perforated cross | 0.05; 0.008; 0.14 | 4.33; 0.170; 2.10 | 5.20 (4.87 to 5.54); 0.168 (0.163 to 0.207); 1.77 (1.72 to 2.03) |
| 45 | compliant | 0.40; 0.009; 0.38 | 5.70; 1.147; 9.22 | 3.69 (3.34 to 4.31); 1.442 (1.359 to 1.452); 12.49 (11.19 to 12.92) |
| 30+45+60 | deep-notched | 0.10; 0.006; 0.02 | 0.59; 0.093; 0.25 | 0.60 (0.42 to 0.74); 0.079 (0.076 to 0.088); 0.14 (0.10 to 0.36) |
| 30+45+60 | hourglass | 0.13; 0.003; 0.08 | 3.34; 0.069; 4.70 | 3.16 (3.16 to 3.54); 0.090 (0.084 to 0.096); 5.12 (4.79 to 5.16) |
| 30+45+60 | spline notch | 0.22; 0.008; 0.21 | 2.15; 0.018; 1.11 | 1.64 (1.64 to 1.67); 0.023 (0.023 to 0.031); 0.52 (0.38 to 0.94) |
| 30+45+60 | D | 0.10; 0.011; 0.12 | 1.15; 0.079; 0.47 | 0.98 (0.91 to 1.00); 0.091 (0.090 to 0.093); 9.54 (9.52 to 9.99) |
| 30+45+60 | perforated cross | 0.14; 0.008; 0.20 | 6.25; 0.235; 1.17 | 6.66 (6.36 to 6.76); 0.291 (0.268 to 0.304); 1.18 (0.99 to 1.18) |
| 30+45+60 | compliant | 0.25; 0.006; 0.38 | 8.44; 2.724; 37.14 | 7.94 (7.47 to 8.01); 2.810 (2.296 to 3.100); 37.13 (35.61 to 37.23) |
| 45+90 | deep-notched | 0.47; 0.012; 0.08 | 1.91; 0.232; 0.47 | 2.43 (2.32 to 3.02); 0.250 (0.198 to 0.255); 0.74 (0.67 to 1.15) |
| 45+compliant:45 | deep-notched | 0.13; 0.006; 0.06 | 11.31; 0.934; 1.63 ! | 10.65 (10.38 to 10.77); 0.998 (0.894 to 1.017); 1.58 (1.50 to 1.96) ! |
| 45+d-specimen:45 | deep-notched | 0.23; 0.003; 0.04 | 3.81; 0.048; 1.21 | 2.94 (2.84 to 3.00); 0.078 (0.048 to 0.082); 0.33 (0.19 to 0.68) |
| 45+hourglass:45 | deep-notched | 0.22; 0.013; 0.35 | 1.18; 0.069; 2.04 ! | 1.74 (1.10 to 2.32); 0.063 (0.053 to 0.070); 1.82 (1.63 to 1.87) ! |
| 45+perforated-cross:45 | deep-notched | 0.02; 0.009; 0.08 | 8.68; 0.187; 5.68 | 8.92 (8.89 to 9.14); 0.233 (0.216 to 0.249); 5.69 (5.68 to 5.69) |
| 45+spline-notch:45 | deep-notched | 0.48; 0.069; 0.13 | 2.75; 0.139; 0.39 | 3.42 (2.17 to 3.93); 0.085 (0.073 to 0.122); 0.48 (0.23 to 0.85) ! |

### Checks on FE: none failed

All six shapes at all five angles; the ranges are over the angles.

| | Deep-notched | Hourglass | Spline notch | D | Perforated cross | Compliant | Limit |
|---|---|---|---|---|---|---|---|
| Force through five sections, largest error of all steps, % | 0.04 | 0.23 to 0.31 | 0.06 to 0.08 | 0.05 to 0.06 | 0.06 to 0.09 | 0.08 to 0.11 | 0.5 |
| Uniform field at the truth, RMS residual over the force, % | 0.02 | 0.04 to 0.05 | 0.01 | 0.02 | 0.04 | 0.06 | 0.2 |
| **Stress, yielded integration points below 0.5 MPa through the thickness, RMS, MPa** | 0.21 to 0.22 | 0.28 to 0.29 | 0.21 | 0.21 to 0.22 | 0.27 | 0.34 | 0.6 |
| share of points and steps which these are, % | 72 | 50 | 38 | 61 | 46 | 37 | |
| Stress on the grid, RMS, MPa, reported only | 0.3 | 2.4 to 2.7 | 1.3 to 1.4 | 1.3 to 1.4 | 3.4 to 3.9 | 2.4 to 2.5 | none |
| Force in the last step, 3.1% more pull, % | +0.33 | +0.5 | +0.4 | +0.6 | +0.5 | +0.7 | rises |
| Largest strain at a grid point, % | 20 to 21 | 24 to 26 | 25 to 27 | 24 to 25 | 22 to 23 | 20 to 21 | 35 |

- The stress check gives 0.46 MPa on the hourglass of the sizing runs, where the section on sizing below has 0.35 for the same definition in words; the other values there come back (0.73, 0.81). That number was computed by hand and its filter is not recorded. `checks.sh` now defines it: *yielded* means that the equivalent stress has passed Y0 at this step or before.
- **Half the element sizes**, hourglass, 45 degrees (30088 elements against 9452): force 0.003% at most, stress check 0.27 MPa, stress on the grid 0.87 instead of 2.36 MPa, exact fit **0.60% instead of 0.40%**, r 0.012 (0.013), equibiaxial 0.43% (0.35). So differences of 0.2% between exact fits of one test come from the mesh, twice what was expected, and the exact columns rank nothing below that.

### What the removed rows change

Same table without removing rows. Beyond the two cases planned, all shapes were run, because the comparison at one angle turned out to depend on it.

| Group | Shape | Exact F | Exact displacements | Noisy, three repeats |
|---|---|---|---|---|
| 45 | deep-notched | 2.45; 0.056; 0.21 | 1.29; 0.120; 0.34 ! | 1.54 (0.94 to 2.71); 0.097 (0.096 to 0.136); 0.47 (0.13 to 0.96) ! |
| 45 | hourglass | 0.25; 0.008; 0.26 | 2.93; 0.087; 3.87 ! | 2.73 (2.58 to 2.81); 0.100 (0.097 to 0.132); 4.30 (3.13 to 4.55) ! |
| 45 | spline notch | 1.33; 0.073; 0.19 | 2.04; 0.039; 0.94 | 1.66 (1.65 to 1.68); 0.091 (0.084 to 0.106); 1.13 (0.61 to 1.71) ! |
| 45 | D | 0.38; 0.013; 0.36 | 4.28; 0.173; 2.36 | 1.02 (1.00 to 4.55); 0.226 (0.136 to 0.251); 3.96 (1.71 to 9.96) ! |
| 45 | perforated cross | 0.26; 0.015; 0.23 | 4.16; 0.139; 2.27 | 4.43 (4.43 to 4.51); 0.150 (0.142 to 0.169); 1.91 (1.87 to 2.33) |
| 45 | compliant | 0.40; 0.013; 0.47 | 10.53; 0.569; 12.33 ! | 10.57 (9.71 to 11.23); 0.618 (0.458 to 0.705); 13.05 (10.80 to 13.34) ! |
| 30+45+60 | deep-notched | 0.14; 0.006; 0.03 | 0.42; 0.084; 0.25 | 0.32 (0.26 to 0.49); 0.071 (0.054 to 0.073); 0.12 (0.12 to 0.29) |
| 30+45+60 | hourglass | 0.17; 0.004; 0.33 | 3.32; 0.063; 4.65 | 3.05 (3.01 to 3.15); 0.085 (0.079 to 0.093); 4.97 (4.60 to 5.06) |
| 30+45+60 | spline notch | 0.28; 0.008; 0.21 | 2.01; 0.027; 1.08 | 1.63 (1.57 to 1.67); 0.038 (0.030 to 0.039); 0.91 (0.35 to 1.31) |
| 30+45+60 | D | 0.08; 0.008; 0.05 | 1.09; 0.078; 0.64 | 1.58 (1.47 to 1.64); 0.161 (0.156 to 0.166); 7.70 (7.60 to 8.07) |
| 30+45+60 | perforated cross | 0.16; 0.010; 0.22 | 5.97; 0.176; 1.31 | 6.39 (5.80 to 6.58); 0.233 (0.220 to 0.243); 1.68 (1.16 to 1.92) |
| 30+45+60 | compliant | 0.28; 0.013; 0.42 | 8.83; 1.799; 37.49 | 7.30 (7.19 to 7.97); 1.529 (1.345 to 3.444); 31.46 (28.97 to 38.14) ! |

- **Deep-notched gets worse with 8 rows removed**: one noisy test 4.16 against 1.54% in stress, r 0.209 against 0.097; three angles 0.60 against 0.32%. Probably those rows, which hold the whole width beyond the notch, have little bias and carry signal; this was not tested. What was gained in `docs/lessons/edges-by-kind.md` was for a region which ends inside the notch; the tall region does not have those corners.
- Hourglass, spline notch and perforated cross change by at most 0.8% in stress, less than their error; one test of the spline notch loses in r (0.027 to 0.091) and equibiaxial stress. One noisy test of the D or of `compliant` ends elsewhere altogether (18.6 against 1.0%, 3.7 against 10.6%): several minima, not an effect of the rows. So the 1.02% of the D (1.00 to 4.55) is not a success: r is 0.23 off, equibiaxial stress 4%, and in at least one repeat no start converged.

### Where the bias comes from

Exploratory, decided after the results above. 30+45+60, 8 rows removed, exact displacements:

| Stress, %; r; equibiaxial, % | Default | with the exact areas of the points | `quadratic` |
|---|---|---|---|
| Hourglass | 3.34; 0.069; 4.70 | 3.64; 0.062; 4.69 | 2.37; 0.055; 3.44 |
| Spline notch | 2.15; 0.018; 1.11 | 1.99; 0.009; 0.79 | 1.26; 0.025; 1.22 |

So it is the strain near edges, not the areas. (The middle column was a temporary change of `yld2000_fe.rs`, not kept.) Quadratics near edges for all shapes:

| 30+45+60, 8 rows removed | Exact displacements, default | `quadratic` | Noisy, default | `quadratic` |
|---|---|---|---|---|
| deep-notched | 0.59; 0.093; 0.25 | 0.40; 0.050; 0.20 | 0.60 (0.42 to 0.74); 0.079 (0.076 to 0.088); 0.14 (0.10 to 0.36) | 0.46 (0.29 to 0.54); 0.048 (0.041 to 0.055); 0.13 (0.05 to 0.31) |
| hourglass | 3.34; 0.069; 4.70 | 2.37; 0.055; 3.44 | 3.16 (3.16 to 3.54); 0.090 (0.084 to 0.096); 5.12 (4.79 to 5.16) | 2.40 (2.29 to 2.46); 0.075 (0.071 to 0.076); 3.79 (3.60 to 3.96) |
| spline notch | 2.15; 0.018; 1.11 | 1.26; 0.025; 1.22 | 1.64 (1.64 to 1.67); 0.023 (0.023 to 0.031); 0.52 (0.38 to 0.94) | 0.75 (0.72 to 0.85); 0.043 (0.009 to 0.047); 0.34 (0.33 to 0.96) |
| D | 1.15; 0.079; 0.47 | 1.57; 0.111; 1.52 | 0.98 (0.91 to 1.00); 0.091 (0.090 to 0.093); 9.54 (9.52 to 9.99) | 1.24 (0.79 to 2.98); 0.126 (0.105 to 0.183); 0.97 (0.44 to 3.72) |
| perforated cross | 6.25; 0.235; 1.17 | 4.06; 0.030; 1.89 | 6.66 (6.36 to 6.76); 0.291 (0.268 to 0.304); 1.18 (0.99 to 1.18) | 4.33 (4.17 to 4.47); 0.069 (0.063 to 0.114); 1.97 (1.87 to 2.20) |
| compliant | 8.44; 2.724; 37.14 | 10.61; 14.064; 27.91 | 7.94 (7.47 to 8.01); 2.810 (2.296 to 3.100); 37.13 (35.61 to 37.23) | 8.87 (8.78 to 8.89); 13.064 (12.418 to 13.246); 26.61 (26.14 to 27.18) |

Quadratics take a quarter to a half off the stress error of hourglass, spline notch and perforated cross, and a quarter off deep-notched. They do not help the D or `compliant`, and bring no shape to deep-notched. The spline notch comes nearest, 0.75% (0.72 to 0.85) against 0.46% (0.29 to 0.54).

### Convergence, and what the residual cannot do

Of 8 starts; `tables.py --seeds` lists every fit.

- **One noisy test**: only the perforated cross converges from all starts in all repeats. Deep-notched converges from one start in one repeat, the spline notch and the hourglass never.
- **For deep-notched and the spline notch that is formal**: all 8 starts stop at the same end, with parameters equal within 0.5%, and 3000 evaluations instead of 500 leave them there (checked for deep-notched, exact and one repeat). The fields go on asking for steps above 1e-6. This differs from stereo DIC on the low region (`anisotropy_fe`), where the ends were far apart.
- **For the hourglass, the D and `compliant` it is real**: starts end in different places. The D has ends on the bounds of a3 or a6 with an equibiaxial error of 10 to 30%.
- **The residual does not tell which end is right.** With total fields it depends on the parameters at which fields and scales were computed last. In 30+45+60 of the D, repeat 1, five starts stop at one set of parameters (stress 1.03%, r 0.021, equibiaxial 2.2%) with residuals of 0.17 and 0.52, and the table has the only start which converged, on a bound, with 0.084 and an equibiaxial error of 10%. The choice of converged before unconverged and then the smallest residual is that of the protocol and was kept.
- `compliant` from displacements ends on bounds with r off by 0.6 to 3. A likely cause was found with the gallery: the local fit reaches across the slanted slots, see "Gallery". Whether the fits recover without that was not tried.

### Inside and outside the stress states of the test

Stress error in %, as defined for #44, 8 rows removed; medians with noise.

| | Share of the hemisphere inside, 45; 30+45+60, % | 45, noisy: inside; outside | 30+45+60, noisy: inside; outside |
|---|---|---|---|
| deep-notched | 8; 12 | 1.06; 1.40 | 0.15; 0.33 |
| hourglass | 15; 22 | 2.05; 2.49 | 2.40; 2.83 |
| spline notch | 11; 16 | 1.14; 0.66 | 1.27; 1.10 |
| D | 17; 30 | 4.00; 11.28 | 0.94; 2.45 |
| perforated cross | 56; 67 | 2.83; 2.82 | 3.78; 4.03 |
| compliant | 44; 53 | 3.12; 2.86 | 8.96; 16.29 |

For hourglass, spline notch and perforated cross the error inside is about as large as outside. So they misjudge states which they do see: biased strain, not missing states.

### Gallery

[gallery.md](gallery.md), by `gallery.py` with the general tool `scripts/stress_states`. Stereo images with `--realistic`, noise 0.41 0.0385, vibration 0.02, one seed, all 50 load steps, in the approved picture of each shape; the FE at 45 degrees was run again for `job.dat` (same displacements within 2e-9 mm).

- **DIC is about equally good on all shapes**: 0.010 to 0.011 pixels RMS inside and 0.013 to 0.017 at edges, less the mean of each image. Two points of the spline notch, in its thin tips, are lost; none in the struts of `compliant`.
- **The strain fit, not DIC, moves stress states far.** With exact displacements 5% of the points are off by more than 2% (deep-notched) to 50% (`compliant`) of the flow stress; DIC adds little to that. The median is mostly noise of DIC: 1.4 to 3.8%, and 6.8% for `compliant`.
- **The largest strain is cut** by 5% (deep-notched), 18 to 25% (hourglass, D, spline notch) and 39% (perforated cross), equally with exact displacements.
- **In `compliant` the window of the local fit reaches across the slanted slots**: 8 points to each side, slots 7 to 11 points wide. So the fit mixes the displacements of both sides and makes strips of false strain, up to 0.21 plastic strain where FE has 0.007. Without the points beyond the slot the fit gives 0.008. The strips do 6% of all plastic work after DIC and 30% of that in compression. No other shape has slots narrower than the window. This is a property of `src/strain/local_fit.rs`, for any specimen with slots.
- Time: 3.5 to 5 minutes for images and DIC of one shape on 8 to 14 threads, 40 s for all figures.

```sh
uv run --project scripts/stress_states --with gmsh --with scipy studies/specimens/gallery.py data/shapes --threads 14
```

### Expectations against results

| Expected | Found |
|---|---|
| Checks pass, sizes as listed | yes; stress 0.21 to 0.34 MPa |
| Half the elements: force 0.1%, exact fit below 0.1% | force 0.003%; exact fit **0.2%** |
| Exact F, 45: deep-notched 0.5 to 1%, all below 2% and 0.15 | deep-notched **2.0%**, without convergence; the others 0.05 to 1.2% |
| Exact F, 45: hourglass and cross below 0.2% in equibiaxial stress | cross 0.14%, hourglass **0.35%** |
| Exact F, 30+45+60: 0.2% | 0.10 to 0.25% |
| Exact displacements, 45: deep-notched 1 to 3%, others 2 to 5%, D the least | 2.4%; 1.8 to 5.7%; **D among the worst** (5.1%), spline notch the least |
| Exact displacements, 30+45+60: deep-notched 0.3 to 0.5%, others 1 to 3% | 0.59%; spline, D and hourglass 1.2 to 3.3%, **cross 6.3%, `compliant` 8.4%** |
| Noisy, 45: deep-notched off by more than 5%, few or no starts converge | **4.2%**; one start in one repeat |
| the same for at least four of the five | convergence: hourglass and spline never, D in one repeat only; the cross always, `compliant` partly. Stress above 5%: **D and cross only** |
| Noisy, 30+45+60: scatter 0.1% and 0.02, bias larger | scatter 0.03 to 0.6%, below 0.04 in r except `compliant`; bias larger, yes |
| Pairs: hourglass gives a smaller equibiaxial error than 45+90 | **no, larger**: 1.82 against 0.74% |
| Pairs: stress and r no better than 45+90 | stress: hourglass 1.74 (1.10 to 2.32) against 2.43% (2.32 to 3.02), about equal at the edge; **r better** with hourglass, D and spline notch: 0.06 to 0.09 against 0.25 |
| Removed rows: deep-notched 0.1%, most for the D | three angles 0.17 to 0.28% for deep-notched, **2.6% for one test**; the D most, by changing minimum |
| No single test replaces three with noise; exact F does not tell the shapes apart | yes; at three angles yes, but with one test deep-notched and the spline notch are behind |

### Limits

- One material, one noise level, three repeats. Three values give a range, not a significance.
- The noise is that of DIC without images: no error of the correlation itself, and at edges only the smaller subset. Real edges are worse, which hurts the shapes with tight radii more.
- The pitch follows the picture: 0.12 mm for the spline notch, 0.41 mm for the D. The comparison is of specimens as one camera sees them, not of shapes at one resolution. A larger specimen of the same shape has the same points, but radii beyond the sheet thickness.
- Plane stress. For radii of 0.5 to 1.6 mm in a sheet of 1.5 mm that is not credible, nor is buckling checked.
- Pairs were run at 45 degrees only. Two tests of a pair have seeds 100 x repeat + 45 in both, but on grids of different size, so their noise differs.

### Times

Ryzen 9 7950X, shared with other work, single runs. CalculiX for the 30 models: 21.5 core hours; one model takes 23 to 59 minutes on one thread, 16 to 36 on two. Half the element sizes: 6817 s on three threads. The 174 fits took 3.7 hours one after another, less in parallel: 8 starts take 10 to 40 s for exact F where they converge, 60 to 150 s where they run to the limit, up to 6 minutes for `compliant` at three angles, on 3 to 6 threads.

## Two tests instead of three, 2026-12-24

Question of the user, after the results above: is 30+60 of one shape better than deep-notched, or are two different specimens at 45 degrees? Fits as above, on the same data: exact displacements and three noisy repeats, with 0 and with 8 rows removed.

**Expected, written before these fits.** 30+60 of deep-notched close to its 30+45+60 (stress below 1%, r about 0.1), and better than 30+60 of any other shape in stress, because the bias at tight radii does not depend on the angle. Two different shapes at 45 degrees: worse than deep-notched 30+60, because both see the sheet at one angle, and the bias of the second shape stays; the best of them with the spline notch.

**Answer.** Neither beats deep-notched. The best pair is deep-notched itself at 30+60: 0.60% (0.56 to 0.80) in stress with noise and no rows removed, against 0.98% for the next best, the D at 30+60, whose equibiaxial error is 1.7 to 9%. Its three angles are better still, 0.32% (0.26 to 0.49); with 8 rows removed two and three angles are equal (0.56 and 0.60%).

- **30+60 of another shape has the errors of its 30+45+60**: the bias at tight radii does not depend on the angle. In r the spline notch is as good as deep-notched or better (0.064 and 0.072; 0.033 and 0.083 with rows removed).
- **Two shapes at 45 degrees**: the best in stress is deep-notched with the hourglass, 1.26% (1.21 to 1.27), r 0.062, but 2.0% in equibiaxial stress. That is about as good as deep-notched 45+90 (1.13%; r 0.126; 0.36%), and twice the stress error of deep-notched 30+60. No start of that pair met the convergence criterion.
- **Pairs without deep-notched** stay at 1.5 to 2.6% (medians).
- **Hourglass 30+60 with 8 rows removed and noise** is a false minimum in all three repeats (r off by 4.2): the smallest residual is reached by one start of eight. Without removed rows, 3.2%.
- Expectations: met, except that the best pair at 45 degrees has the hourglass, not the spline notch.
- Limits as above: added noise without errors of DIC at edges, three repeats, one material. The perforated cross and `compliant` were not paired at 45 degrees.

Without removed rows:

| Group | Shape | Exact F (not run) | Exact displacements | Noisy, three repeats |
|---|---|---|---|---|
| 30+60 | deep-notched-tall |  | 0.54; 0.086; 0.34 | 0.60 (0.56 to 0.80); 0.072 (0.065 to 0.076); 0.60 (0.56 to 0.64) |
| 30+60 | hourglass |  | 3.50; 0.075; 5.26 | 3.21 (3.15 to 3.28); 0.095 (0.090 to 0.121); 5.30 (5.22 to 5.71) |
| 30+60 | spline-notch |  | 1.91; 0.037; 1.16 | 1.73 (1.58 to 2.21); 0.064 (0.056 to 0.082); 0.86 (0.63 to 1.73) |
| 30+60 | d-specimen |  | 1.05; 0.034; 0.50 | 0.98 (0.93 to 1.29); 0.144 (0.112 to 0.162); 2.90 (1.70 to 8.98) |
| 30+60 | perforated-cross |  | 4.17; 0.137; 0.69 | 4.27 (3.65 to 4.50); 0.132 (0.129 to 0.133); 1.02 (0.44 to 1.27) |
| 30+60 | compliant |  | 10.43; 2.648; 40.16 ! | 10.02 (9.28 to 10.38); 3.954 (3.506 to 4.070); 39.86 (38.70 to 40.37) ! |
| 45+90 | deep-notched-tall |  | 0.80; 0.156; 0.10 | 1.13 (0.49 to 1.33); 0.126 (0.121 to 0.163); 0.36 (0.25 to 0.65) |
| 45+d-specimen:45 | deep-notched-tall |  | 3.46; 0.045; 0.99 | 2.41 (2.25 to 2.46); 0.064 (0.049 to 0.084); 0.36 (0.17 to 0.48) |
| 45+hourglass:45 | deep-notched-tall |  | 1.25; 0.064; 2.09 ! | 1.26 (1.21 to 1.27); 0.062 (0.053 to 0.067); 1.99 (1.32 to 2.16) ! |
| 45+spline-notch:45 | deep-notched-tall |  | 3.00; 0.131; 0.34 ! | 2.42 (1.41 to 3.49); 0.062 (0.056 to 0.078); 0.49 (0.41 to 0.84) ! |
| 45+d-specimen:45 | hourglass |  | 2.08; 0.090; 2.75 | 2.47 (2.46 to 2.64); 0.143 (0.130 to 0.180); 3.78 (3.68 to 3.80) ! |
| 45+spline-notch:45 | hourglass |  | 1.99; 0.044; 2.55 ! | 1.79 (1.59 to 2.15); 0.067 (0.046 to 0.072); 3.18 (1.66 to 3.83) ! |
| 45+d-specimen:45 | spline-notch |  | 1.61; 0.051; 0.90 | 1.70 (1.50 to 1.89); 0.130 (0.123 to 0.192); 1.41 (0.99 to 1.92) |

With 8 rows removed (pairs with deep-notched are in the main table):

| Group | Shape | Exact F (not run) | Exact displacements | Noisy, three repeats |
|---|---|---|---|---|
| 30+60 | deep-notched-tall |  | 0.44; 0.094; 0.38 | 0.56 (0.49 to 0.67); 0.083 (0.083 to 0.094); 0.63 (0.45 to 0.64) |
| 30+60 | hourglass |  | 3.46; 0.093; 5.69 | 7.92 (7.80 to 7.97); 4.224 (4.209 to 4.325); 39.84 (39.82 to 39.85) |
| 30+60 | spline-notch |  | 1.87; 0.035; 1.41 | 1.64 (1.60 to 1.96); 0.033 (0.020 to 0.061); 0.95 (0.79 to 1.77) |
| 30+60 | d-specimen |  | 1.06; 0.059; 0.44 | 1.18 (1.04 to 1.30); 0.145 (0.102 to 0.192); 4.01 (2.26 to 5.96) ! |
| 30+60 | perforated-cross |  | 4.55; 0.162; 1.30 | 5.05 (4.48 to 5.05); 0.221 (0.176 to 0.234); 0.86 (0.62 to 0.91) |
| 30+60 | compliant |  | 9.08; 1.774; 35.80 | 8.11 (8.03 to 8.36); 1.910 (1.824 to 2.222); 35.13 (34.56 to 35.21) |
| 45+d-specimen:45 | hourglass |  | 2.19; 0.087; 2.78 ! | 2.49 (2.21 to 2.52); 0.130 (0.129 to 0.134); 3.47 (3.25 to 3.63) ! |
| 45+spline-notch:45 | hourglass |  | 1.79; 0.049; 2.21 | 1.61 (1.43 to 1.77); 0.073 (0.045 to 0.074); 2.12 (1.05 to 2.96) ! |
| 45+d-specimen:45 | spline-notch |  | 1.46; 0.049; 0.33 | 1.51 (1.43 to 1.66); 0.070 (0.054 to 0.140); 0.65 (0.44 to 1.03) |

88 fits, 30 minutes with 5 at a time on 4 threads each. In `data/shapes/fits_two`, one file each, made like those of `fits.sh`:

```sh
YLD2000_DN=data/shapes/hourglass_noise1 cargo run --release --example yld2000_fe -- control linear ends=0 45+spline-notch_noise1:45
python3 studies/specimens/tables.py data/shapes/fits_two --seeds
```

## Before the production runs, 2026-12-24: regions and drawings

No production run and no fit was made then. What this section says replaces the regions, seeds, baselines and limits of the issue and of the older section below.

### Decisions of the user

- Taller regions, less zoom, and a picture which holds the region at the last load step.
- Deep-notched with the tall region only, `deep-notched-tall`, as in the user's papers. No second baseline with the low region; `data/yld2000_dn` and its command stay as they are, for #44.
- A noise seed of its own for every pull.
- **No pass or fail limits on parameters from smoothed or noisy data.** Rules 1 to 6 of the issue are not applied as limits: fits from displacements and with noise are reported as sizes of error and scatter over seeds, next to those of deep-notched. Limits stay where FE is used directly: force through sections, uniform field at the truth, stress from exact F.

### Rule for the regions

- **Height**: 16 rows beyond the outermost edge of interest (end of a notch, hole or slot) at each loaded end. Eight are removed after the fit (`--ends 8`), eight stay. Eight rows are half the window of the local fit, so the points at that edge keep a whole window.
- **Pitch**: 9 pixels of 2448 x 2048, subset 21, with the region, stretched by the movement of its upper end, filling 90% of the picture. The camera does not move, and looks at the middle of what the region covers during the test. Height and pitch are solved together (`region_for`, `picture` in `scripts/fe/shapes.py`).
- The table of old and new regions is in [specimen-shapes.md](specimen-shapes.md).

### FE runs for the sizes

Yld2000-2D, 45 degrees, 25 load steps, ramp 1.5, clamped, 2 threads each, six at once beside other work. In `data/shapes/sizing` of the main checkout, 1.8 GB. `scripts/fe/regions.py` reads them.

| | Spline notch | D | Hourglass | Perforated cross | Compliant | Deep-notched |
|---|---|---|---|---|---|---|
| Elements | 7044 | 3598 | 9452 (as for production) | 9268 | 9870 | 5918 (as for production) |
| Pull, mm | 1.1 | 5.0 | 2.0 | 1.6 | 3.6 | 2.7 |
| Movement of the lower and upper end of the region, mm | 0.03, 1.07 | 0.00, 5.00 | 0.00, 2.00 | 0.14, 1.46 | 0.34, 3.26 | 0.11, 2.59 |
| Largest major strain | 26.8% | 25.5% | **29.6%** | 27.2% | 22.1% | 21.6% |
| Force in the last step, for 6.3% more pull | +0.85% | +1.10% | +0.93% | +1.04% | +1.48% | +0.67% |
| Plastic work inside the region; after 8 rows are removed | 99%; 99% | 98%; 95% | 99%; 99% | 78%; 73% | 73%; 68% | 82%; 79% |
| Force through five sections, largest error of all steps | 0.06% | 0.10% | 0.23% | 0.22% | 0.10% | 0.04% |
| Uniform field at the truth, RMS residual over the largest force | 0.012% | 0.026% | 0.072% | 0.052% | 0.081% | 0.036% |
| CalculiX, s | 674 | 610 | 1287 | 1078 | 975 | 814 |

- **The grips of `compliant` yield**: from a pull of about 1.1 mm. At 3.6 mm the straight part (22.5 mm wide, 251 MPa over its section) has 1.7% strain, and 20% of all plastic work is done beyond 48 mm from the middle. Another 10% strain sits at the R6.75 between grip and lobe, beyond the region. With 3.0 mm the largest strain is 19%.
- The hourglass has 26% at 1.76 mm.

### Stress from exact F against FE: why the smoke test missed 0.6 MPa

Not the coarse mesh: with the production mesh of the hourglass the error is 2.5 MPa RMS, larger than the 1.93 of the smoke test. **Two properties of the FE stress explain it, not the stress update.**

| RMS, MPa | Spline notch | D | Hourglass | Perforated cross | Compliant | Deep-notched |
|---|---|---|---|---|---|---|
| On the grid, as `check` does | 1.82 | 2.37 | 2.52 | 4.82 | 2.71 | 0.45 |
| At the integration points | 0.67 | 1.00 | 0.73 | 2.08 | 1.40 | 0.30 |
| Stress through the thickness there | 0.85 | 1.39 | 0.82 | 2.79 | 1.86 | 0.15 |
| Yielded integration points where that stays below 0.5 MPa | | | 0.35 | 0.32 | 0.33 | |

Rows 2 and 3 are over the old regions of the cross and the deep-notched specimen.

1. Between integration points `specimen.py` interpolates stress linearly. Where bending makes the stress change sign within one element, the true stress jumps from yield to yield and the line between does not. In the hourglass, 50 of the 4175 points which look elastic hold 98% of their squared error, all of them in such elements; the median is 0.17 MPa.
2. CPS8R holds plane stress on average only (`scripts/fe/README.md`). Where the stress through the thickness is small, the update agrees within 0.35 MPa RMS.

With every second load step the error at the integration points of the hourglass grows from 0.73 to 0.93 MPa only, so 50 steps will not cure it. **So the limit of 0.6 MPa on the grid will be missed in production by all shapes except the deep-notched one.** It is not changed here; proposal for the user: apply it at yielded integration points with less than 0.5 MPa through the thickness, and report the grid value.

### Next, after the user's approval

1. Expectations into this file, committed before the first fit.
2. The runs, five angles each, then the checks on FE:

```sh
export CCX=$HOME/.local/share/vfm-fe/umat_yld2000/ccx MATERIAL=yld2000
for shape in deep-notched-tall hourglass spline-notch d-specimen perforated-cross compliant; do
    SHAPE=$shape scripts/fe/hill_dn.sh data/shapes/$shape data/shapes/$shape/work 3
done
for shape in deep-notched-tall:"-12.5 -5 0 5 12.5" hourglass:"-14 -6 4 9 14" spline-notch:"-12 -4 0 4 12" \
        d-specimen:"-45 -20 0 20 45" perforated-cross:"-13 -9 -3 5 12" compliant:"-40 -20 0 20 40"; do
    uv run --project scripts/fe scripts/fe/section_force.py data/shapes/${shape%%:*}/work/45 $(echo ${shape#*:})
    YLD2000_DN=data/shapes/${shape%%:*} cargo run --release --example yld2000_fe -- check
done
```

These are for `sh` or `bash`. The time is not measured: the six runs above took 10 to 21 minutes each at one angle, half the load steps, 2 threads and mostly coarser meshes, so expect clearly more than the 1.5 to 2.5 hours of the issue.

3. Noise. The seed is 100 x repeat + pull, so 130, 145, 160, 230, ..., 360: no two pulls of a shape share one. `grid` takes the pixel size from the pitch of the data.

```sh
for shape in deep-notched-tall hourglass spline-notch d-specimen perforated-cross compliant; do
    for repeat in 1 2 3; do for pull in 30 45 60; do
        uv run --project scripts/fe scripts/fe/noise.py --input data/shapes/$shape/$pull \
            --output data/shapes/${shape}_noise$repeat/$pull --step 9 --mm-per-pixel grid \
            --seed $((100 * repeat + pull))
    done; done
done
```

Deep-notched at 90 degrees, for the pairs, gets seeds 190, 290 and 390 in the same way.

4. `studies/anisotropy_fe/yld2000_fe.rs` before the fits: a member of a group names its folder, and **the route `linear` cannot remove rows yet**, for which the regions were made taller (`without_ends` in `src/displacement.rs` does it for the command line).
5. Fits, sizes of error and scatter; then half the element sizes for one shape. The gallery is later.

### Commands of this section

```sh
export CCX=$HOME/.local/share/vfm-fe/umat_yld2000/ccx MATERIAL=yld2000 PULLS=45 STEPS=25
O=data/shapes/sizing
SHAPE=hourglass PULL=2.0 SIZES="0.6 0.125" scripts/fe/hill_dn.sh $O/hourglass $O/hourglass/work 2
# likewise spline-notch 1.1 "0.9 0.225", d-specimen 5.0 "1.5 0.45", perforated-cross 1.6 "0.75 0.15",
# compliant 3.6 "1.0 0.2", deep-notched-tall 2.7 "1.0 0.3"
uv run --project scripts/fe --with matplotlib scripts/fe/regions.py $O [--draw studies/specimens/figures]
uv run --project scripts/fe --with matplotlib scripts/fe/draw_shapes.py studies/specimens/figures
```

## Before that, 2026-12-24: shapes and smoke test

### Done

- `perforated_cross()` with the CAD values; `compliant()` with drawing, region, pitch and mesh.
- `mesh.py`: `Mesh.RecombineMinimumQuality` = 0.2 of gmsh, for outlines only. Without it `compliant` has almost flat elements (scaled Jacobian 0.04, now 0.37; none in seven sizes tried). The meshes of the other shapes do not change (D 6862 elements), nor do those of sheets.
- Smoke test, hourglass at 45 degrees, 0.5 mm in 10 steps, 2308 elements: passed, 63 s in all with 4 threads on a shared machine.

| Smoke test, coarse, so no limit applies | |
|---|---|
| Force through sections at -14, -6, 2.5, 9 mm against the reaction, largest of all steps | 0.14% |
| the same at 12 mm, the horizontal edge of a hole, to be avoided | 0.68% |
| Uniform field at the truth, RMS residual over the largest force | 0.13% |
| Kernel stress from F against FE, RMS; 99% below | 1.93 MPa; 6.3 MPa |

The stress error is above the limit of 0.6 MPa for the real runs. It is explained above.

- A smoke run of `compliant` (1.0 mm in 10 steps) was stopped unfinished by the pause; nothing is known from it.

### Noticed in the commands of the issue

- `regions yld2000 exact` needs stored fits of all five angles and of 30+45+60, so run `control exact` without groups first.
- `noise.py` with one `--seed` gives the pulls of one shape the same noise, as their grids are equal. In 30+45+60 it then does not average out, and deep-notched 45+90 has equal noise in both tests where 45 + another shape has not, which favours the other shape in rule 4. So every pull gets its own seed.
- Heights for `section_force.py` on the hourglass: avoid 2.5 and 12 mm.

### Commands of what is done

```sh
SHAPE=hourglass PULLS=45 STEPS=10 PULL=0.5 SIZES="1.6 0.5" scripts/fe/hill_dn.sh data/shapes/smoke data/shapes/smoke/work 4
uv run --project scripts/fe scripts/fe/section_force.py data/shapes/smoke/work/45 -14 -6 2.5 9 12
YLD2000_DN=data/shapes/smoke cargo run --release --example yld2000_fe -- check
uv run --project scripts/fe --with matplotlib scripts/fe/draw_shapes.py studies/specimens/figures
uv run --project scripts/fe --with pytest pytest scripts/fe
```
