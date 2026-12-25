<!-- Written by scripts/demonstrator/run.py from scripts/demonstrator/template.md: change the template, not this file. -->
# Can you trust this software? One virtual test, from FE to the flow curve

{{note}}
A notched steel sheet is pulled in an FE model whose flow curve we know. Two virtual cameras photograph it with the noise of a real camera, stereo DIC measures the displacements, and the solver finds the flow curve from them and the force. **From the noisy images it finds the curve within {{curve_noise_worst.total:.1f}}% with total sensitivity fields and {{curve_noise_worst.uniform:.1f}}% with the uniform field.** With exact strain the error is about {{curve.exact_total:.1f}}%, so the solver itself is not what limits the result: the step from displacements to strain is. {{met}} of {{judged}} tolerances were met. Flow curves from smoothed or measured displacements have none: such data are noisy, so their errors are numbers to read, not to pass or fail.

{{table_headline}}

**The images of this page are cleaner than real ones.** With images like real photographs the noise of DIC doubles, and the worst errors are {{real.worst.uniform:.1f}}% (uniform) and {{real.worst.total:.1f}}% (total), see [section 10](#10-realistic-images).

*The table gives the largest error of the flow curve, in %, between a plastic strain of 0.001 and {{p_top:.3f}}, the strain which 99% of the points stay below at the end. Only exact F has a limit, {{tolerances.curve_exact:g}}%, a smoke test of the solver. The tolerances of section 7 were in git before the first identification; limits on the other rows and on the spread between seeds stood there too, and were removed on 2026-12-24, with the results known.*

![Error of the flow curve at every stage](demonstrator/stages.png)

**What was missed**, with the reasons in the sections:

- Strain 22 differs from FE by {{ppm.noise:.0f}}e-6 RMS, where {{ppm.allowed:.0f}}e-6 was allowed. The difference sits within about 1 mm of the outline and comes from smoothing ([4](#4-strain)).
- Of three deliberate faults, all spoil the result as they should, but two of them not by the amount predicted ([6](#6-checks-that-must-fail)).

The same smoothing puts the uniform field at {{curve.displacements_uniform:.2f}}% with exact displacements and {{curve.clean_uniform:.2f}}% with images without noise ([5](#5-identification)).

[Run it](#run-it-yourself) · [1 Specimen and FE](#1-specimen-and-fe) · [2 Images](#2-images) · [3 Stereo DIC](#3-calibration-and-stereo-dic) · [4 Strain](#4-strain) · [5 Identification](#5-identification) · [6 Checks that must fail](#6-checks-that-must-fail) · [7 All tolerances](#7-all-tolerances) · [8 What this does not show](#8-what-this-does-not-show) · [9 Try to break it](#9-try-to-break-it) · [10 Realistic images](#10-realistic-images)

## Run it yourself

It needs no data from the author, only the [setup in the README](../README.md#prerequisites-and-setup): Rust, uv and CalculiX.

```sh
export CCX="$HOME/.local/share/vfm-fe/envs/fe/bin/ccx"
uv run --project scripts/demonstrator scripts/demonstrator/run.py            # {{minutes:.0f}} minutes
uv run --project scripts/demonstrator scripts/demonstrator/run.py --quick    # a small version, about 3 minutes
uv run --project scripts/demonstrator scripts/demonstrator/run.py --realistic    # section 10, 17 minutes
```

The command writes every number, table and figure on this page. Files go to `data/demonstrator/`. A stage is skipped if nothing changed that it depends on; `--from STAGE` and `--force` run it anyway. Minutes per stage in this run, {{settings.run.threads}} threads on a laptop (i5-1135G7): {{times}}. {{repeat_text}}

All settings are in [`scripts/demonstrator/settings.toml`](../scripts/demonstrator/settings.toml), also the true parameters. Only FE reads those; the identification gets E, nu and the thickness.

## 1 Specimen and FE

![Drawing and mesh](demonstrator/specimen.png)

**Look for**: two unequal notches at different heights, so the specimen has no symmetry and turns a little under load. In all figures y points down, as in the images, and the moving grip is at the bottom.

- **Material**: von Mises, Y = Y0 + K p^n with Y0 = {{settings.truth.y0:g}} MPa, K = {{settings.truth.k:g}} MPa, n = {{settings.truth.n:g}}, about DC04 steel. E = {{settings.elastic.youngs_modulus:g}} MPa, nu = {{settings.elastic.poisson_ratio:g}}.
- **Model**: CalculiX, large deformation, plane stress, {{elements}} elements with 8 nodes, {{steps}} load steps which are finer at the start, {{settings.fe.substeps}} increments in each.

![Force and checks of FE](demonstrator/fe.png)

**Look for**: middle and right, differences far below 1%. None of these three checks uses our solver.

| Check | Largest difference in force |
|---|---|
| Second mesh with {{elements_coarse}} elements, all load steps | {{fe_meshes:.3f}}% |
| Plain strip: FE against a hand calculation, up to 10% strain | {{fe_strip:.3f}}% |
| Force through each of the sections across y, integrated from FE stress, against the reaction | {{fe_sections:.2f}}% |

The strip drifts by a steady {{fe_strip:.3f}}%, which is the known error of CalculiX in large increments. With a tolerance of 0.05% that is met, but not by much. FE stress is not used further, because CalculiX meets plane stress on average and not at every point.

**Force says little about strain at a notch**, so the strain of the two meshes is compared as well, at the same points and at the last load step, in 1e-6:

{{table_fe_strain}}

Part of the difference is not an error of the displacements: within an element strain is nearly linear, and it jumps to the next one, so each mesh draws steep strain in its own steps. How this divides, and what it does to a fit, was measured on a specimen with tighter notches: [`fe-convergence.md`](agents/records/fe-convergence.md).

![FE strain](demonstrator/fe_strain.png)

**Look for**: large strain not only at the notches. At the end {{area_1pc:.0f}}% of the points have a plastic strain above 0.01, the median is {{p_median:.3f}} and the largest {{p_max:.3f}}. The shear changes sign across the specimen.

### Why this shape

Six shapes were compared by FE strain alone, on coarse meshes at a pull of 0.9 to 1.1 mm, before any identification. Both notches are ellipses at the sides of a sheet of 24 x 36 mm.

| Left and right notch: y, half axes, mm | Points with p > 0.01 | p, 99% | Ratio of principal strains, 2 to 98% | Largest change of strain 22 by smoothing, 1e-4 |
|---|---|---|---|---|
| **+2.5, 5.5 x 7 and -2.5, 4.5 x 6** | 71% | 0.109 | -0.49 to -0.28 | **17** |
| +3, 7 x 8 and -3, 5 x 6 (circles beyond the edge) | 62% | 0.125 | -0.52 to -0.25 | 35 |
| +2, 4.5 x 8 and -3, 4 x 7 | 84% | 0.105 | -0.50 to -0.32 | 52 |
| +4.5, 5.5 x 7 and -4.5, 5 x 6.5 | 60% | 0.115 | -0.55 to -0.26 | 40 |
| +5, 6.5 x 6 and -4.5, 5.5 x 6 | 54% | 0.129 | -0.60 to -0.20 | 41 |
| +3.5, 4 x 8 and -4, 5 x 6 | 72% | 0.122 | -0.51 to -0.27 | 51 |

- The first one was chosen because smoothing changes its strain least: the notch radii are 8 to 9 mm at the root, 20 times the smoothing width of 0.43 mm. The pull was then set to {{settings.specimen.pull:g}} mm, for strains of about 10% at most.
- **A weakness**: the stress states are not very different. The ratio of principal strains is {{ratio_low:.2f}} to {{ratio_high:.2f}}, from uniaxial tension (-0.5) about half way to plane strain (0). For von Mises that is enough, for an anisotropic material it would not be.
- The shape was not changed afterwards. **One setting was**: the first full run stopped in DIC with 4 points not found, before any fit. The lower end of the sheet moves by 39 pixels and the images had a margin of 40, so the likely reason is that points at that edge left the view. With the present margin of {{settings.images.margin}} pixels all are found. A small run (`--quick`) with the old margin had been fitted before that, so the change was made with its results known; the tolerances and the shape stayed as they were. The change does not flatter the result: with the small run of that time, a margin of 40 gave 1.1% (uniform, noise) and one of 60 gave 1.6%.

## 2 Images

![Images of both cameras](demonstrator/images.png)

**Look for**: speckles which are sharp and evenly sized, about 5 pixels, several in a subset, and grey levels away from 0 and 255.

- Two cameras, 20 degrees apart, 294 mm away, {{pixel:.4f}} mm per pixel. The sheet also moves by {{settings.images.shift:g}} mm towards them and tilts by {{settings.images.tilt.0:g}} and {{settings.images.tilt.1:g}} degrees until the last step, and its surface sinks where it thins.
- The noise is that of the user's Manta camera: variance {{settings.noise.a:g}} + {{settings.noise.b:g}} x grey level, so 1.1 grey levels in the dark speckles and 1.9 in the bright ones. It is new in every image, and drawn {{seeds_count}} times for {{seeds_count}} complete experiments.

## 3 Calibration and stereo DIC

![Displacements and their errors](demonstrator/dic.png)

**Look for**: errors without pattern in the third row. In the second, without noise, errors grow where strain is large.

The cameras are calibrated from {{settings.images.poses}} noisy images of a dot plate. Subsets have 21 pixels, points are 8 pixels or {{pitch:.3f}} mm apart. True values are the FE displacements with thinning, shift and tilt; U and V are along x and y, W is towards the cameras. Errors in pixels, all load steps:

{{table_dic}}

![Noise and edges](demonstrator/dic_error.png)

- **Noise floor**: {{settings.noise.unloaded}} image pairs before loading give {{floor.0:.4f}}, {{floor.1:.4f}} and {{floor.2:.4f}} pixels RMS for U, V and W. {{floor_shared.0:.4f}} of the {{floor.0:.4f}} is the noise of the reference image, which all steps share.
- **Edges**: DIC gives a value at all {{points}} points, but {{extrapolated}} of the {{edge_points}} at the outline have less than 60% of their subset on the specimen. There the value comes from their neighbours. The solver then drops {{dropped}} points without a neighbour along an axis.

## 4 Strain

![Strain maps](demonstrator/strain.png)

**Look for**: the same maps left and middle, and the difference on a much finer scale, ±0.2% strain. The narrow bands at the notches and at the upper and lower end are the largest errors of the whole chain. The fine stripes inside follow the elements of the mesh: FE strain jumps from one element to the next, and the measured strain does not.

{{table_strain}}

*Differences to FE at the last load step, in 1e-6.*

![Profile between the notches](demonstrator/profile.png)

**Look for**: thin on wide lines in the middle, and the measured strain too low in the last millimetre before each notch.

- **It is smoothing, not DIC.** Exact displacements give the same difference as noisy images: {{ppm.exact:.0f}}e-6 and {{ppm.noise:.0f}}e-6 RMS. A fit with a width of 1 instead of 2.65 points leaves {{ppm.narrow:.0f}}e-6.
- **At an edge the window is one-sided**, so a plane fitted there gives the strain of points further inside. Where strain rises steeply towards a notch, it comes out too low, by up to {{ppm.largest:.0f}}e-6 at a single point.
- **Away from the outline**, for the {{deep_part:.0f}}% of the points which are {{away:.1f}} mm or more inside, the difference is {{ppm.deep:.0f}}e-6. Part of that is the stripes of FE.
- **Noise hardly matters here.** What changes between load steps is {{noise_f:.0f}}e-6 RMS in F, against {{ppm.yield:.0f}}e-6 of strain at first yield.

## 5 Identification

![Flow curve](demonstrator/flow_curve.png)

**Look for**: the narrow band between the noise seeds, and errors of one sign for all of them. The curves are too low over the whole range, and repeating the test would not reveal it.

{{table_fits}}

*Only the fits to exact F have a limit. The residual is internal minus external virtual work of the uniform field at the parameters found; the force is {{force:.0f}} N at the end. All starting points agree within {{starts_agree:.3f}}%, and {{starts_failed}} starts did not converge.*

### Where the error enters

1. **The solver: about {{curve.exact_total:.1f}}%.** Exact F gives {{curve.exact_uniform:.2f}}% (uniform) and {{curve.exact_total:.2f}}% (total). For a strip calculated by hand, without any FE, the solver returns the truth within {{strip_curve:.0e}}%.
2. **From displacements to strain: most of the error.** It rises to {{curve.displacements_uniform:.2f}}% and {{curve.displacements_total:.2f}}% although the displacements are exact. With a fit of width 1 it falls back to {{curve.displacements_narrow_uniform:.2f}}% and {{curve.displacements_narrow_total:.2f}}%. That is a diagnosis and not a recipe: with noise, width 1 gives Y0 = {{fits.noise_narrow_uniform.params.0:.0f}} MPa and an error of {{curve.noise_narrow_uniform:.1f}}% (uniform, seed {{settings.noise.seeds.0}}; total {{curve.noise_narrow_total:.1f}}%). The default is a compromise. The program suggests a width of 2.0 for this noise, which gives {{curve.noise_suggested_uniform:.1f}}% and {{curve.noise_suggested_total:.1f}}%. Part of that gain is two errors which cancel: noise raises the curve near first yield and smoothing lowers it.
3. **Stereo DIC and calibration: nothing measurable.** {{curve.clean_uniform:.2f}}% and {{curve.clean_total:.2f}}%. The motion of the sheet costs nothing either, see the group "sheet moved and turned back".
4. **Camera noise: a scatter of {{spread.uniform:.2f}}% and {{spread.total:.2f}}%** between seeds. With noise the uniform field looks *better*, {{curve_noise_worst.uniform:.2f}}% at worst. That is luck and not quality: noise raises Y0 a little, which hides part of the smoothing error. Subtracting the unloaded images removes some of the noise, and the error of the uniform field goes back up.

### Judge the curve, not Y0, K and n

{{table_n}}

*Uniform field, noise seed {{settings.noise.seeds.0}}: n held at two wrong values, and Y0 and K fitted.*

- **The three parameters replace each other.** Their errors correlate by {{correlation.uniform.Y0-K:.2f}} (Y0 and K), {{correlation.uniform.Y0-n:.2f}} (Y0 and n) and {{correlation.uniform.K-n:.2f}} (K and n). A higher n with a higher K and Y0 gives almost the same curve over the strains reached.
- **So a wrong n is hard to see.** With n = 0.45 or 0.57, K moves by about 15%, but the flow curve by {{n_low_change:.1f}}% and the residual only from {{fits.first_uniform.residual:.1f}} to {{fits.n_low_uniform.residual:.1f}} and {{fits.n_high_uniform.residual:.1f}} N. An error of the load cell of 0.2% is {{load_cell:.0f}} N.
- **What follows**: do not quote K or n alone, and do not use the law far beyond the strain range of the test. There the curves separate.

### Virtual work

![Virtual work and residuals](demonstrator/work.png)

**Look for**: the residual in N next to a force of {{force:.0f}} N.

- With exact F it stays below {{fits.exact_uniform.worst:.1f}} N. With noise the RMS is {{fits.first_uniform.residual:.1f}} N, or {{residual:.2f}}% of the largest force for the worst seed.
- The first load step is off by {{residual_first:.0f}} N of {{force_first:.0f}} N. The noise of the reference image is in all steps, and weighs most while the strain is small. Subtracting the unloaded images lowers the RMS to {{fits.first_unloaded_uniform.residual:.1f}} N.
- Right: with total fields a slow drift remains. It is the same for all seeds and for exact displacements, and gone with exact F: smoothing again.
- Total fields leave a larger residual of the *uniform* field ({{fits.first_total.residual:.0f}} N against {{fits.first_uniform.residual:.0f}} N) although their curve is closer to the truth. They do not minimise it, and it is no measure of which fit is better.

A second program, `reconstruct` in [`checks.py`](../scripts/demonstrator/checks.py), computes the stress by bisection from the same F. It agrees with the solver within {{stress:.5f}} MPa at every point and step, and within {{work:.0e}}% in the internal work.

## 6 Checks that must fail

A program which always answers 174, 504 and 0.51 would pass everything above. So the same data were spoilt in three ways, with the results predicted in the settings file before the first run.

{{table_wrong}}

![Checks that must fail](demonstrator/wrong.png)

**None of the three gives the true curve, as it must be. But two of the predictions were too simple**, and stay in the table as they were written. The explanations were found afterwards:

- **Force.** The curve moves by 5% over most of its length but by {{wrong_force.1:.1f}}% near first yield. E is fixed, so the elastic steps cannot follow a force which is 5% too high, and the fit makes up for it where yielding starts. If that is right, a value of E which is also 5% too high must give exactly 5%. It does: {{wrong_force_and_e.1:.4f}}% at every strain. In the real fault the residual gives a warning: {{fits.wrong_force_uniform.residual:.0f}} N instead of {{fits.first_uniform.residual:.1f}} N.
- **Small strain.** The prediction exp(-p) - 1 holds for one uniform strain: on the strip calculated by hand, small strain gives {{strip_small:.1f}}% at the end of the range. In the specimen the curve changes by {{wrong_small_half:.1f}}% half way (predicted {{wrong_small_half_expected:.1f}}%) and by {{wrong_small:.1f}}% at the end (predicted {{wrong_small_expected:.1f}}%). Few points reach the largest strains, so they probably have little say in the fit. That was not tested.
- **The residual does not reveal small strain.** It is {{fits.wrong_small_uniform.residual:.1f}} N with the uniform field, against {{fits.first_uniform.residual:.1f}} N for the right formulation, although the curve is wrong by {{curve.wrong_small_uniform:.0f}}%. **A small residual of the uniform field proves nothing.** Total fields give a hint: {{fits.wrong_small_total.residual:.0f}} N against {{fits.first_total.residual:.0f}} N.
- **Linear hardening** leaves a residual which runs through zero twice, up to {{fits.wrong_linear_uniform.worst:.0f}} N.

## 7 All tolerances

{{met}} of {{judged}} met.

{{table_tolerances}}

Flow curves from smoothed or measured displacements, and their spread between seeds, are not here: they are reported in [section 5](#5-identification) without limits. The data are noisy, and a limit on a recovered curve or parameter makes sense only where F comes directly from FE.

## 8 What this does not show

- **A real calibration**: no lens distortion, no depth of field, a perfect plate.
- **Real images**: sections 1 to 7 have even light, sharp black and white speckles and no vibration, and less than half the DIC noise of a real test. [Section 10](#10-realistic-images) mends most of that. Still missing there: reflections, speckles that crack, blur by motion, air which moves between camera and specimen, and light which fades towards the edges of the specimen.
- **A real material**: the law which is fitted is the law which made the data. With real steel the law is wrong too, and the residual cannot show by how much the flow curve is.
- **Anisotropy, rate, kinematic hardening**: none here. The range of stress states is narrow, see section 1.
- **3D effects**: FE is plane stress. At a notch in a sheet 1.5 mm thick, stress through the thickness is not zero.
- **Errors of E, nu, thickness and force**: all are given exactly. Section 6 has one such error, of the force.
- **Other notches**: the default smoothing suits this specimen, which was chosen for that. With notch radii of 1.5 to 3 mm it makes Y0 3% low (`fe_ludwik` in [`ludwik-hardening.md`](agents/records/ludwik-hardening.md)).
- **Independence**: AI agents wrote the scripts for FE and images and the identification, so one misunderstanding could be in all of them. CalculiX and pyvale are independent codes, and the hand calculations of sections 1 and 6 are meant to close part of this gap. An assumption shared by all of them would not show.
- **More strain**: nothing is known about the flow curve beyond p = {{p_top:.2f}}.

## 9 Try to break it

`--set` changes any setting. The result goes to `data/demonstrator_changed/report/demonstrator.md` (with `--quick`: `data/demonstrator_quick_changed/`) and leaves this page alone. All rows below were tried on 2026-12-23 with `--quick`, whose mesh is coarse and whose tolerances are wider. For comparison, unchanged settings give there 1.6% (uniform) and 0.8% (total) with noise, and 0.2% with exact F. Errors are of the flow curve. That was before bending was removed by default, so a run now gives somewhat other numbers.

| Try | What should happen | What happened |
|---|---|---|
| `--set truth.y0=300 --set truth.k=900 --set truth.n=0.3` | The new curve is found. The solver never sees these values. | 1.3% and 0.8%; total fields give 298, 884, 0.296 |
| `--set truth.n=1 --set truth.k=1500` | Linear hardening: n near 1, and the check with linear hardening in section 6 no longer fails. | 2.0% and 0.7%; n = 0.95 and 0.99; the linear law leaves 1.4 times the residual of Ludwik, not 13 times |
| `--set noise.a=5 --set noise.b=0.155 --set 'noise.seeds=[1,2,3]'` | Ten times the variance: errors of DIC about three times as large, seeds farther apart. | 0.016 instead of 0.005 pixels; 1.0 to 2.1% and 0.7 to 1.1% |
| `--set 'specimen.cuts=["-12,2.5,3,1.5","12,-2.5,3,1.5"]' --set specimen.pull=0.4 --set fe.size_at_cuts=0.3` | Tight notches: the error from exact displacements grows far beyond 1%, the one from exact F does not. | 3.7% and 2.5% from exact displacements, 0.1% from exact F |
| `--set 'images.tilt=[2.0,2.0]'` | The tilt is removed, so little should change. | 1.4% and 0.8% |
| `--set elastic.youngs_modulus=70000` | FE and fit both use it, so little should change. | 1.1% and 0.6% |

To fit one of the data sets directly, or to spoil a file by hand first:

```sh
cargo run --release -- data/demonstrator/dic/noise1 --hardening ludwik --fields total \
    --thickness 1.5 --youngs-modulus 200000 --poisson-ratio 0.3
```

## 10 Realistic images

![Ideal and realistic images](demonstrator/realistic.png)

**Look for**: real grey levels have one hump, not two, and real noise is about twice as strong. Blue is measured on photographs of a speckled DC04 specimen, taken by the author's two cameras in 2018.

`run.py --realistic` repeats the whole test with such images: darker and softer, with ragged and uneven speckles, light which changes by a quarter from the middle of the image to its lower side, the noise measured on those photographs, and a vibration of 0.02 pixels. Specimen, solver settings and tolerances are the same.

**Are they realistic?** DIC was run on 10 real images of a specimen at rest, and on 10 virtual ones. The virtual images give 83 to 91% of the real scatter for two cameras and two directions; 80 to 120% was allowed, written down before. Those of sections 1 to 7 would give 43 to 48%. So realistic images are still a little too good, mostly near the outline of the specimen, where the ratio is 68 to 81%.

{{table_realistic}}

*Scatter of DIC is given without even motion, tilt and stretch of the whole sheet, because vibration moves the sheet but does not strain it. "Less unloaded" subtracts the mean of 10 unloaded images.*

- **The flow curve gets worse, but not by much**: {{real.worst.uniform:.1f}}% and {{real.worst.total:.1f}}% at worst, with twice the noise. Smoothing near the outline is still the largest error, and it is the same as before.
- **Repeated tests now differ**: by {{real.spread.uniform:.1f}}% and {{real.spread.total:.1f}}%, where it was {{spread.uniform:.1f}}% and {{spread.total:.1f}}%. Three seeds are few, so take these as a rough size.
- **{{real.met}} of {{real.judged}} tolerances are met**, not {{met}}. The new misses are the scatter of DIC, with and without noise; those tolerances were made for ideal images and stay as they were. The flow curves and their spread have none, so compare the numbers.
- **A wrong hardening law is harder to notice.** The residual of the uniform field is {{real.quiet:.0f}} to {{real.loud:.0f}} N instead of {{ideal_quiet:.0f}} to {{ideal_loud:.0f}} N, and linear hardening leaves only 2.2 times as much, not {{wrong_linear_ratio:.0f}} times.
- **That residual comes from vibration, not from noise.** Without vibration it was 6 to 7 N, and the errors of the curve about the same (1.0 to 1.5% and 0.6 to 0.9%), in a run made before bending was removed by default. If one camera moves by 0.03 pixels against the other, the sheet seems nearer by 0.0016 mm, which looks like an even strain of 5e-6, or 1 MPa in the elastic range. This run overstates it: its two cameras shake independently, while in the photographs most of the motion is common to both, and the part which matters is half as large.

