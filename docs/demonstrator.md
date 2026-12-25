<!-- Written by scripts/demonstrator/run.py from scripts/demonstrator/template.md: change the template, not this file. -->
# Can you trust this software? One virtual test, from FE to the flow curve


A notched steel sheet is pulled in an FE model whose flow curve we know. Two virtual cameras photograph it with the noise of a real camera, stereo DIC measures the displacements, and the solver finds the flow curve from them and the force. **From the noisy images it finds the curve within 0.7% with total sensitivity fields and 1.4% with the uniform field.** With exact strain the error is about 0.1%, so the solver itself is not what limits the result: the step from displacements to strain is. 11 of 12 tolerances were met. Flow curves from smoothed or measured displacements have none: such data are noisy, so their errors are numbers to read, not to pass or fail.

| Strain from | Uniform field | Total sensitivity fields |
| --- | --- | --- |
| Exact F | 0.07 | 0.12 |
| Exact displacements | 1.63 | 0.75 |
| Stereo DIC, no noise | 1.56 | 0.77 |
| Stereo DIC, camera noise, worst of 3 | 1.36 | 0.74 |

**The images of this page are cleaner than real ones.** With images like real photographs the noise of DIC doubles, and the worst errors are 1.8% (uniform) and 0.8% (total), see [section 10](#10-realistic-images).

*The table gives the largest error of the flow curve, in %, between a plastic strain of 0.001 and 0.098, the strain which 99% of the points stay below at the end. Only exact F has a limit, 0.5%, a smoke test of the solver. The tolerances of section 7 were in git before the first identification; limits on the other rows and on the spread between seeds stood there too, and were removed on 2026-12-24, with the results known.*

![Error of the flow curve at every stage](demonstrator/stages.png)

**What was missed**, with the reasons in the sections:

- Strain 22 differs from FE by 716e-6 RMS, where 500e-6 was allowed. The difference sits within about 1 mm of the outline and comes from smoothing ([4](#4-strain)).
- Of three deliberate faults, all spoil the result as they should, but two of them not by the amount predicted ([6](#6-checks-that-must-fail)).

The same smoothing puts the uniform field at 1.63% with exact displacements and 1.56% with images without noise ([5](#5-identification)).

[Run it](#run-it-yourself) · [1 Specimen and FE](#1-specimen-and-fe) · [2 Images](#2-images) · [3 Stereo DIC](#3-calibration-and-stereo-dic) · [4 Strain](#4-strain) · [5 Identification](#5-identification) · [6 Checks that must fail](#6-checks-that-must-fail) · [7 All tolerances](#7-all-tolerances) · [8 What this does not show](#8-what-this-does-not-show) · [9 Try to break it](#9-try-to-break-it) · [10 Realistic images](#10-realistic-images)

## Run it yourself

It needs no data from the author, only the [setup in the README](../README.md#prerequisites-and-setup): Rust, uv and CalculiX.

```sh
export CCX="$HOME/.local/share/vfm-fe/envs/fe/bin/ccx"
uv run --project scripts/demonstrator scripts/demonstrator/run.py            # 16 minutes
uv run --project scripts/demonstrator scripts/demonstrator/run.py --quick    # a small version, about 3 minutes
uv run --project scripts/demonstrator scripts/demonstrator/run.py --realistic    # section 10, 17 minutes
```

The command writes every number, table and figure on this page. Files go to `data/demonstrator/`. A stage is skipped if nothing changed that it depends on; `--from STAGE` and `--force` run it anyway. Minutes per stage in this run, 6 threads on a laptop (i5-1135G7): fe 6.6, images 2.0, dic 6.6, vfm 1.1. A second run of everything, from an empty folder, moved no flow curve by more than 0.011% (tolerance 0.1%: met), no parameter by more than 0.091% and the largest force by 0.00008%.

All settings are in [`scripts/demonstrator/settings.toml`](../scripts/demonstrator/settings.toml), also the true parameters. Only FE reads those; the identification gets E, nu and the thickness.

## 1 Specimen and FE

![Drawing and mesh](demonstrator/specimen.png)

**Look for**: two unequal notches at different heights, so the specimen has no symmetry and turns a little under load. In all figures y points down, as in the images, and the moving grip is at the bottom.

- **Material**: von Mises, Y = Y0 + K p^n with Y0 = 174 MPa, K = 504 MPa, n = 0.51, about DC04 steel. E = 200000 MPa, nu = 0.3.
- **Model**: CalculiX, large deformation, plane stress, 1850 elements with 8 nodes, 28 load steps which are finer at the start, 4 increments in each.

![Force and checks of FE](demonstrator/fe.png)

**Look for**: middle and right, differences far below 1%. None of these three checks uses our solver.

| Check | Largest difference in force |
|---|---|
| Second mesh with 1166 elements, all load steps | 0.002% |
| Plain strip: FE against a hand calculation, up to 10% strain | 0.037% |
| Force through each of the sections across y, integrated from FE stress, against the reaction | 0.16% |

The strip drifts by a steady 0.037%, which is the known error of CalculiX in large increments. With a tolerance of 0.05% that is met, but not by much. FE stress is not used further, because CalculiX meets plane stress on average and not at every point.

**Force says little about strain at a notch**, so the strain of the two meshes is compared as well, at the same points and at the last load step, in 1e-6:

| Region | Points | Strain 22, RMS | Largest | 11, RMS | 12, RMS |
| --- | --- | --- | --- | --- | --- |
| Inside | 10892 | 74 | 779 | 43 | 37 |
| Within 1 mm of the outline | 1648 | 144 | 754 | 120 | 100 |
| All points | 12540 | 87 | 779 | 59 | 50 |

Part of the difference is not an error of the displacements: within an element strain is nearly linear, and it jumps to the next one, so each mesh draws steep strain in its own steps. How this divides, and what it does to a fit, was measured on a specimen with tighter notches: [`fe-convergence.md`](agents/records/fe-convergence.md).

![FE strain](demonstrator/fe_strain.png)

**Look for**: large strain not only at the notches. At the end 69% of the points have a plastic strain above 0.01, the median is 0.022 and the largest 0.116. The shear changes sign across the specimen.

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

- The first one was chosen because smoothing changes its strain least: the notch radii are 8 to 9 mm at the root, 20 times the smoothing width of 0.43 mm. The pull was then set to 0.8 mm, for strains of about 10% at most.
- **A weakness**: the stress states are not very different. The ratio of principal strains is -0.49 to -0.28, from uniaxial tension (-0.5) about half way to plane strain (0). For von Mises that is enough, for an anisotropic material it would not be.
- The shape was not changed afterwards. **One setting was**: the first full run stopped in DIC with 4 points not found, before any fit. The lower end of the sheet moves by 39 pixels and the images had a margin of 40, so the likely reason is that points at that edge left the view. With the present margin of 60 pixels all are found. A small run (`--quick`) with the old margin had been fitted before that, so the change was made with its results known; the tolerances and the shape stayed as they were. The change does not flatter the result: with the small run of that time, a margin of 40 gave 1.1% (uniform, noise) and one of 60 gave 1.6%.

## 2 Images

![Images of both cameras](demonstrator/images.png)

**Look for**: speckles which are sharp and evenly sized, about 5 pixels, several in a subset, and grey levels away from 0 and 255.

- Two cameras, 20 degrees apart, 294 mm away, 0.0203 mm per pixel. The sheet also moves by 0.1 mm towards them and tilts by 0.2 and 0.3 degrees until the last step, and its surface sinks where it thins.
- The noise is that of the user's Manta camera: variance 0.504 + 0.0155 x grey level, so 1.1 grey levels in the dark speckles and 1.9 in the bright ones. It is new in every image, and drawn 3 times for 3 complete experiments.

## 3 Calibration and stereo DIC

![Displacements and their errors](demonstrator/dic.png)

**Look for**: errors without pattern in the third row. In the second, without noise, errors grow where strain is large.

The cameras are calibrated from 24 noisy images of a dot plate. Subsets have 21 pixels, points are 8 pixels or 0.162 mm apart. True values are the FE displacements with thinning, shift and tilt; U and V are along x and y, W is towards the cameras. Errors in pixels, all load steps:

| Images |  | Bias | RMS | Largest | RMS at edges | Largest at edges |
| --- | --- | --- | --- | --- | --- | --- |
| no noise | U | -0.0000 | 0.0021 | 0.038 | 0.0072 | 0.075 |
| no noise | V | +0.0000 | 0.0021 | 0.049 | 0.0050 | 0.055 |
| no noise | W | +0.0000 | 0.0054 | 0.088 | 0.0206 | 0.390 |
| noise, seed 1 | U | -0.0001 | 0.0051 | 0.047 | 0.0090 | 0.083 |
| noise, seed 1 | V | +0.0000 | 0.0053 | 0.057 | 0.0073 | 0.068 |
| noise, seed 1 | W | +0.0002 | 0.0270 | 0.241 | 0.0368 | 0.353 |
| noise, seed 2 | U | +0.0001 | 0.0052 | 0.048 | 0.0089 | 0.088 |
| noise, seed 2 | V | -0.0001 | 0.0053 | 0.075 | 0.0072 | 0.058 |
| noise, seed 2 | W | +0.0002 | 0.0268 | 0.207 | 0.0368 | 0.376 |
| noise, seed 3 | U | -0.0001 | 0.0051 | 0.052 | 0.0090 | 0.082 |
| noise, seed 3 | V | +0.0001 | 0.0053 | 0.054 | 0.0073 | 0.056 |
| noise, seed 3 | W | -0.0001 | 0.0272 | 0.183 | 0.0370 | 0.454 |

![Noise and edges](demonstrator/dic_error.png)

- **Noise floor**: 10 image pairs before loading give 0.0048, 0.0049 and 0.0271 pixels RMS for U, V and W. 0.0036 of the 0.0048 is the noise of the reference image, which all steps share.
- **Edges**: DIC gives a value at all 12540 points, but 49 of the 609 at the outline have less than 60% of their subset on the specimen. There the value comes from their neighbours. The solver then drops 1 points without a neighbour along an axis.

## 4 Strain

![Strain maps](demonstrator/strain.png)

**Look for**: the same maps left and middle, and the difference on a much finer scale, ±0.2% strain. The narrow bands at the notches and at the upper and lower end are the largest errors of the whole chain. The fine stripes inside follow the elements of the mesh: FE strain jumps from one element to the next, and the measured strain does not.

| Strain from | Component | RMS, all points | 1.3 mm from the outline | At the outline | Largest |
| --- | --- | --- | --- | --- | --- |
| exact displacements, narrower fit (sigma 1) | 22 | 161 | 43 | 667 | 3819 |
| exact displacements, narrower fit (sigma 1) | 11 | 178 | 21 | 756 | 2986 |
| exact displacements, narrower fit (sigma 1) | 12 | 149 | 18 | 643 | 3158 |
| exact displacements, default fit (sigma 2.65) | 22 | 714 | 196 | 2274 | 9622 |
| exact displacements, default fit (sigma 2.65) | 11 | 708 | 94 | 2348 | 9609 |
| exact displacements, default fit (sigma 2.65) | 12 | 624 | 76 | 2193 | 8855 |
| stereo, no noise, default fit | 22 | 714 | 197 | 2272 | 9569 |
| stereo, no noise, default fit | 11 | 698 | 95 | 2313 | 9442 |
| stereo, no noise, default fit | 12 | 626 | 77 | 2197 | 8873 |
| stereo, noise, seed 1, default fit | 22 | 716 | 199 | 2279 | 9614 |
| stereo, noise, seed 1, default fit | 11 | 699 | 99 | 2314 | 9483 |
| stereo, noise, seed 1, default fit | 12 | 625 | 79 | 2191 | 8840 |

*Differences to FE at the last load step, in 1e-6.*

![Profile between the notches](demonstrator/profile.png)

**Look for**: thin on wide lines in the middle, and the measured strain too low in the last millimetre before each notch.

- **It is smoothing, not DIC.** Exact displacements give the same difference as noisy images: 714e-6 and 716e-6 RMS. A fit with a width of 1 instead of 2.65 points leaves 161e-6.
- **At an edge the window is one-sided**, so a plane fitted there gives the strain of points further inside. Where strain rises steeply towards a notch, it comes out too low, by up to 9614e-6 at a single point.
- **Away from the outline**, for the 65% of the points which are 1.3 mm or more inside, the difference is 199e-6. Part of that is the stripes of FE.
- **Noise hardly matters here.** What changes between load steps is 26e-6 RMS in F, against 870e-6 of strain at first yield.

## 5 Identification

![Flow curve](demonstrator/flow_curve.png)

**Look for**: the narrow band between the noise seeds, and errors of one sign for all of them. The curves are too low over the whole range, and repeating the test would not reveal it.

| Data | Fields | Y0, MPa | K, MPa | n | Flow curve error, % | Tolerance, % |  | Uniform field residual, N RMS |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| **Truth** |  | **174** | **504** | **0.51** |  |  |  |  |
| Exact F | uniform | 174.14 | 503.1 | 0.5099 | 0.07 | 0.5 | met | 0.5 |
| Exact F | total | 174.32 | 505.0 | 0.5112 | 0.12 | 0.5 | met | 2.1 |
| Exact displacements | uniform | 172.16 | 479.6 | 0.4985 | 1.63 |  |  | 2.1 |
| Exact displacements | total | 173.47 | 498.7 | 0.5108 | 0.75 |  |  | 16.2 |
| Stereo DIC, no noise | uniform | 172.70 | 482.1 | 0.5017 | 1.56 |  |  | 2.6 |
| Stereo DIC, no noise | total | 173.53 | 498.2 | 0.5108 | 0.77 |  |  | 14.1 |
| Stereo DIC, noise, seed 1 | uniform | 174.18 | 490.0 | 0.5110 | 1.36 |  |  | 5.1 |
| Stereo DIC, noise, seed 1 | total | 173.89 | 500.1 | 0.5129 | 0.71 |  |  | 11.1 |
| Stereo DIC, noise, seed 2 | uniform | 173.85 | 493.6 | 0.5120 | 1.23 |  |  | 5.2 |
| Stereo DIC, noise, seed 2 | total | 173.93 | 499.7 | 0.5129 | 0.74 |  |  | 12.8 |
| Stereo DIC, noise, seed 3 | uniform | 174.56 | 501.1 | 0.5194 | 1.11 |  |  | 6.8 |
| Stereo DIC, noise, seed 3 | total | 174.15 | 504.4 | 0.5166 | 0.68 |  |  | 13.6 |
| Exact displacements, sheet moved and turned back | uniform | 172.17 | 479.5 | 0.4986 | 1.64 |  |  | 2.1 |
| Exact displacements, sheet moved and turned back | total | 173.48 | 498.8 | 0.5110 | 0.75 |  |  | 16.5 |
| Stereo DIC, noise, seed 1, less unloaded | uniform | 173.06 | 483.4 | 0.5037 | 1.54 |  |  | 3.1 |
| Stereo DIC, noise, seed 1, less unloaded | total | 173.79 | 501.2 | 0.5133 | 0.68 |  |  | 13.9 |
| Stereo DIC, noise, seed 2, less unloaded | uniform | 172.87 | 488.5 | 0.5057 | 1.33 |  |  | 4.8 |
| Stereo DIC, noise, seed 2, less unloaded | total | 173.65 | 499.4 | 0.5118 | 0.74 |  |  | 14.7 |
| Stereo DIC, noise, seed 3, less unloaded | uniform | 173.17 | 489.3 | 0.5073 | 1.34 |  |  | 4.9 |
| Stereo DIC, noise, seed 3, less unloaded | total | 173.79 | 501.2 | 0.5133 | 0.68 |  |  | 14.5 |

*Only the fits to exact F have a limit. The residual is internal minus external virtual work of the uniform field at the parameters found; the force is 6217 N at the end. All starting points agree within 0.000%, and 0 starts did not converge.*

### Where the error enters

1. **The solver: about 0.1%.** Exact F gives 0.07% (uniform) and 0.12% (total). For a strip calculated by hand, without any FE, the solver returns the truth within 5e-06%.
2. **From displacements to strain: most of the error.** It rises to 1.63% and 0.75% although the displacements are exact. With a fit of width 1 it falls back to 0.33% and 0.14%. That is a diagnosis and not a recipe: with noise, width 1 gives Y0 = 190 MPa and an error of 4.7% (uniform, seed 1; total 3.2%). The default is a compromise. The program suggests a width of 2.0 for this noise, which gives 0.6% and 0.4%. Part of that gain is two errors which cancel: noise raises the curve near first yield and smoothing lowers it.
3. **Stereo DIC and calibration: nothing measurable.** 1.56% and 0.77%. The motion of the sheet costs nothing either, see the group "sheet moved and turned back".
4. **Camera noise: a scatter of 0.26% and 0.10%** between seeds. With noise the uniform field looks *better*, 1.36% at worst. That is luck and not quality: noise raises Y0 a little, which hides part of the smoothing error. Subtracting the unloaded images removes some of the noise, and the error of the uniform field goes back up.

### Judge the curve, not Y0, K and n

|  | Y0, MPa | K, MPa | n | Residual, N RMS | Flow curve moves by, % |
| --- | --- | --- | --- | --- | --- |
| n held | 168.8 | 422 | 0.450 | 9.9 | 2.00 |
| n free | 174.2 | 490 | 0.511 | 5.1 |  |
| n held | 178.4 | 570 | 0.570 | 9.2 | 1.97 |

*Uniform field, noise seed 1: n held at two wrong values, and Y0 and K fitted.*

- **The three parameters replace each other.** Their errors correlate by 0.92 (Y0 and K), 0.97 (Y0 and n) and 0.99 (K and n). A higher n with a higher K and Y0 gives almost the same curve over the strains reached.
- **So a wrong n is hard to see.** With n = 0.45 or 0.57, K moves by about 15%, but the flow curve by 2.0% and the residual only from 5.1 to 9.9 and 9.2 N. An error of the load cell of 0.2% is 12 N.
- **What follows**: do not quote K or n alone, and do not use the law far beyond the strain range of the test. There the curves separate.

### Virtual work

![Virtual work and residuals](demonstrator/work.png)

**Look for**: the residual in N next to a force of 6217 N.

- With exact F it stays below 1.0 N. With noise the RMS is 5.1 N, or 0.11% of the largest force for the worst seed.
- The first load step is off by -18 N of 808 N. The noise of the reference image is in all steps, and weighs most while the strain is small. Subtracting the unloaded images lowers the RMS to 3.1 N.
- Right: with total fields a slow drift remains. It is the same for all seeds and for exact displacements, and gone with exact F: smoothing again.
- Total fields leave a larger residual of the *uniform* field (11 N against 5 N) although their curve is closer to the truth. They do not minimise it, and it is no measure of which fit is better.

A second program, `reconstruct` in [`checks.py`](../scripts/demonstrator/checks.py), computes the stress by bisection from the same F. It agrees with the solver within 0.00003 MPa at every point and step, and within 1e-07% in the internal work.

## 6 Checks that must fail

A program which always answers 174, 504 and 0.51 would pass everything above. So the same data were spoilt in three ways, with the results predicted in the settings file before the first run.

| What is wrong | Predicted | Found |  |
| --- | --- | --- | --- |
| Force multiplied by 1.05 | flow curve +5% ± 0.5 | +4.89 to +6.39% | **not as predicted** |
| Small strain instead of large deformation | flow curve -9.4% ± 1.5 at p = 0.098 | -6.9% | **not as predicted** |
| Linear hardening fitted | residual 0.2 to 1.5% of the largest force, and at least 5 times that of Ludwik | 0.87%, 10.6 times | as predicted |

![Checks that must fail](demonstrator/wrong.png)

**None of the three gives the true curve, as it must be. But two of the predictions were too simple**, and stay in the table as they were written. The explanations were found afterwards:

- **Force.** The curve moves by 5% over most of its length but by 6.4% near first yield. E is fixed, so the elastic steps cannot follow a force which is 5% too high, and the fit makes up for it where yielding starts. If that is right, a value of E which is also 5% too high must give exactly 5%. It does: 5.0000% at every strain. In the real fault the residual gives a warning: 37 N instead of 5.1 N.
- **Small strain.** The prediction exp(-p) - 1 holds for one uniform strain: on the strip calculated by hand, small strain gives -9.0% at the end of the range. In the specimen the curve changes by -4.1% half way (predicted -4.8%) and by -6.9% at the end (predicted -9.4%). Few points reach the largest strains, so they probably have little say in the fit. That was not tested.
- **The residual does not reveal small strain.** It is 5.7 N with the uniform field, against 5.1 N for the right formulation, although the curve is wrong by 9%. **A small residual of the uniform field proves nothing.** Total fields give a hint: 28 N against 11 N.
- **Linear hardening** leaves a residual which runs through zero twice, up to 135 N.

## 7 All tolerances

11 of 12 met.

| What | Found | Tolerance |  |
| --- | --- | --- | --- |
| FE: plain strip against hand calculation, force | 0.037 % | 0.05 % | met |
| FE: force of the two meshes | 0.002 % | 0.2 % | met |
| FE: force through every section against the reaction | 0.16 % | 0.5 % | met |
| DIC without noise: U and V, interior | 0.0021 pixels | 0.003 pixels | met |
| DIC without noise: W, interior | 0.0054 pixels | 0.012 pixels | met |
| DIC with noise: U and V, interior, worst seed | 0.0053 pixels | 0.009 pixels | met |
| DIC with noise: W, interior, worst seed | 0.0272 pixels | 0.045 pixels | met |
| Strain 22 with noise, last step, RMS | 716 x 1e-6 | 500 x 1e-6 | **missed** |
| Flow curve, Exact F, uniform | 0.07 % | 0.5 % | met |
| Flow curve, Exact F, total | 0.12 % | 0.5 % | met |
| Residual with noise, uniform field, RMS / largest force | 0.109 % | 0.5 % | met |
| Stress of the solver against a second program, largest | 0.00003 MPa | 0.05 MPa | met |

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
- **More strain**: nothing is known about the flow curve beyond p = 0.10.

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

|  | Ideal images | Realistic images |
| --- | --- | --- |
| DIC, at rest, noise, U, pixels RMS | 0.0048 | 0.0093 |
| DIC, at rest, noise, V, pixels RMS | 0.0049 | 0.0093 |
| DIC, at rest, noise, W, pixels RMS | 0.0271 | 0.0523 |
| DIC, under load, no noise, U, pixels RMS | 0.0021 | 0.0032 |
| DIC, under load, no noise, V, pixels RMS | 0.0021 | 0.0034 |
| DIC, under load, no noise, W, pixels RMS | 0.0054 | 0.0085 |
| DIC, under load, noise, worst seed, U, pixels RMS | 0.0052 | 0.0097 |
| DIC, under load, noise, worst seed, V, pixels RMS | 0.0053 | 0.0099 |
| DIC, under load, noise, worst seed, W, pixels RMS | 0.0272 | 0.0528 |
| Strain 22, all points, 1e-6 RMS | 716 | 720 |
| Strain 22, 1.3 mm from the outline, 1e-6 RMS | 199 | 199 |
| Change of F between load steps by noise, 1e-6 | 26 | 47 |
| Flow curve, uniform, no noise, % | 1.56 | 1.66 |
| **Flow curve, uniform, noise, worst seed, %** | 1.36 | 1.80 |
| Flow curve, uniform, noise, less unloaded, worst seed, % | 1.54 | 1.50 |
| Flow curves of different seeds, uniform, % | 0.26 | 0.70 |
| Flow curve, total, no noise, % | 0.77 | 0.72 |
| **Flow curve, total, noise, worst seed, %** | 0.74 | 0.79 |
| Flow curve, total, noise, less unloaded, worst seed, % | 0.74 | 0.66 |
| Flow curves of different seeds, total, % | 0.10 | 0.50 |
| Tolerances met | 11 of 12 | 8 of 12 |

*Scatter of DIC is given without even motion, tilt and stretch of the whole sheet, because vibration moves the sheet but does not strain it. "Less unloaded" subtracts the mean of 10 unloaded images.*

- **The flow curve gets worse, but not by much**: 1.8% and 0.8% at worst, with twice the noise. Smoothing near the outline is still the largest error, and it is the same as before.
- **Repeated tests now differ**: by 0.7% and 0.5%, where it was 0.3% and 0.1%. Three seeds are few, so take these as a rough size.
- **8 of 12 tolerances are met**, not 11. The new misses are the scatter of DIC, with and without noise; those tolerances were made for ideal images and stay as they were. The flow curves and their spread have none, so compare the numbers.
- **A wrong hardening law is harder to notice.** The residual of the uniform field is 17 to 28 N instead of 5 to 7 N, and linear hardening leaves only 2.2 times as much, not 11 times.
- **That residual comes from vibration, not from noise.** Without vibration it was 6 to 7 N, and the errors of the curve about the same (1.0 to 1.5% and 0.6 to 0.9%), in a run made before bending was removed by default. If one camera moves by 0.03 pixels against the other, the sheet seems nearer by 0.0016 mm, which looks like an even strain of 5e-6, or 1 MPa in the elastic range. This run overstates it: its two cameras shake independently, while in the photographs most of the motion is common to both, and the part which matters is half as large.

