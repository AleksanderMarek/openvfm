<!-- Written by scripts/demonstrator/run.py from scripts/demonstrator/template.md: change the template, not this file. -->
# One test through the whole chain, from the finite element model to the flow curve

{{note}}
The virtual fields method (VFM) finds the parameters of a material model from a test on a specimen with a non-uniform strain field. It needs two measurements: the displacements of the surface, which come from digital image correlation (DIC), and the force. This page follows one such test from the beginning to the end. It shows what each step of the chain does, what goes in, what comes out, and how large its error is.

The test is simulated, so we know the correct answer. A notched steel sheet is pulled in a finite element (FE) model. We draw images of the deformed sheet as two cameras would see it, and add the noise of a real camera. DIC measures the displacements in these images. Our program then calculates the strain and finds the flow curve, which is the yield stress as a function of the plastic strain.

The table shows the error of the flow curve. In each row, the identification starts from a later point of the chain, so more sources of error are included. The two columns are two choices of virtual fields: the uniform virtual field and sensitivity-based virtual fields (SBVFs). [Step 5](#5-identification) explains them.

{{table_stages}}

*Error of the flow curve in % (root mean square, RMS), between plastic strains of {{curve_range.0:g}} and {{curve_range.1:g}}. F is the deformation gradient, from which the strain follows. The last row is the range over {{seeds_count}} repetitions with different camera noise.*

**The flow curve from noisy images is wrong by about {{noise_curve.uniform.mean:.1f}}% with the uniform virtual field, and by about {{noise_curve.total.mean:.1f}}% with SBVFs.** Most of this error appears where the strain is calculated from the displacements. The DIC and the solver add little. Repeated tests differ, mostly because the cameras shake a little.

The steps: [1 Specimen and FE model](#1-specimen-and-fe-model) · [2 Images](#2-images) · [3 Calibration and stereo DIC](#3-calibration-and-stereo-dic) · [4 Strain](#4-strain) · [5 Identification](#5-identification) · [6 Where the error enters](#6-where-the-error-enters) · [7 The flow curve and its parameters](#7-the-flow-curve-and-its-parameters) · [8 Virtual work](#8-virtual-work) · [9 Wrong inputs](#9-wrong-inputs) · [10 What this does not show](#10-what-this-does-not-show)

## Run it yourself

You need the solver, uv and pyvale, as described in [Setup](setup.md). The first command downloads the test from our public dataset. The second one runs the chain.

```sh
python3 scripts/dataset/download.py --parts von_mises fe_models
uv run --project scripts/demonstrator scripts/demonstrator/run.py
```

The run writes this page again, with every number, table and figure. The images and the measured fields go to `data/demonstrator/`. If you start the command a second time, it skips the steps whose settings have not changed.

The whole run took {{minutes:.0f}} minutes on a desktop computer ({{computer}}):

{{table_times}}

A smaller version of the chain takes about a minute on the same computer. It uses fewer load steps and larger pixels, so its results are less accurate. It writes its own page to `data/demonstrator_quick/report/demonstrator.md`:

```sh
uv run --project scripts/demonstrator scripts/demonstrator/run.py --quick
```

You can also change the test. [Study your own question](#study-your-own-question) shows how.

## 1 Specimen and FE model

**What we do.** We need a test whose material we know exactly. An FE model gives us the displacements at every point and the force, for a material which we choose.

![Left: the sheet with its two round notches, the grips and the measured region. Right: the finite element mesh, which is finer at the notches.](demonstrator/specimen.png)

*Left: the specimen. The dashed frame is the region which DIC measures, and the solid frame is the region which the identification uses. Right: the mesh. In all figures y points down, as in the images.*

**The specimen** is a sheet with a round notch at each side. The notches make the strain non-uniform. One load step therefore contains many different strains, from nearly zero to the largest one beside the notches. This is what the VFM uses: each point of the specimen adds information about the material.

**The material** is steel with the von Mises yield criterion. Its flow curve follows the Ludwik law, Y = Y0 + K p^n, where p is the equivalent plastic strain:

| Parameter | True value |
|---|---|
| Yield stress Y0 | {{settings.truth.y0:g}} MPa |
| Hardening parameter K | {{settings.truth.k:g}} MPa |
| Hardening exponent n | {{settings.truth.n:g}} |
| Young's modulus E | {{settings.elastic.youngs_modulus:g}} MPa |
| Poisson's ratio | {{settings.elastic.poisson_ratio:g}} |

The identification receives E and Poisson's ratio, but not Y0, K and n. Those three are what it has to find.

**The model** was made with the free FE program CalculiX:

1. The script `scripts/fe/specimen.py` draws the outline and divides the sheet into {{elements}} elements with eight nodes.
2. One end of the sheet is held. The other end moves by {{settings.specimen.pull:g}} mm, and neither end can become narrower.
3. CalculiX calculates the deformation in {{increments}} increments, with large deformation and plane stress. We keep {{steps}} of them as load steps. The first load steps are smaller, so that several of them describe the beginning of yielding.
4. The script writes the displacements of all nodes and the force of the grip at each load step.

You do not need CalculiX for this page, because the dataset contains the finished model.

![Left: force against displacement of the grip. Middle: the force through each section differs from the force of the grip by less than a tenth of a percent. Right: share of the points above each plastic strain.](demonstrator/fe.png)

*Left: the force at every load step. Middle: a check of the FE model. Right: how many points reach a certain plastic strain at the end.*

**The force** rises to {{force:.0f}} N. The bend in the curve is the beginning of yielding.

**A check of the model.** Every section across the sheet must carry the full force of the grip. We calculated the force through each section from the stress of the FE model. It differs from the force of the grip by at most {{fe_sections:.2f}}%.

![Four maps of the strain at the last load step: strain along the pull, strain across the pull, shear strain, and equivalent plastic strain. The largest values are beside the notches.](demonstrator/fe_strain.png)

*Strain in the FE model at the last load step. The numbers stand for directions: 22 is along the pull, 11 is across it, and 12 is the shear.*

**The strain** is largest beside the notches, where it reaches {{strain_max:.0f}}%. Large strain is not limited to these places: {{area_5pc:.0f}}% of the points have a plastic strain above five percent. We compare flow curves up to a plastic strain of {{curve_range.1:g}}, because only one point in a hundred goes beyond it. The test says nothing about the flow curve at larger strains.

## 2 Images

**What we do.** In a laboratory, two cameras would now take pictures of the specimen. We calculate these pictures from the FE model. This step uses the project [pyvale](https://github.com/Computer-Aided-Validation-Laboratory/pyvale).

1. A speckle pattern is printed on the undeformed sheet.
2. The displacements of the FE model move and stretch the sheet with its pattern.
3. Two virtual cameras see the sheet from two directions, {{camera.angle_degrees:.0f}} degrees apart, at a distance of {{camera.distance_mm:.0f}} mm. They take {{images_count}} images: one pair before loading and one pair at each load step.
4. Each image receives new camera noise.

![Images of both cameras before loading and at the last load step, a close-up of the speckles with one subset, and the distribution of the grey levels.](demonstrator/images.png)

*Top: what the two cameras see before loading. Middle: the same at the last load step. Bottom left: speckles with one subset, the square which DIC follows. Bottom right: how often each grey level occurs on the specimen.*

**The images imitate real photographs.** The speckles are uneven, the focus is slightly soft, and the light becomes weaker towards one side. We matched these properties to photographs of a real test. The specimen is rather dark: its mean grey level is {{grey.mean:.0f}} on a scale from black at 0 to white at 255.

**The noise** also follows the real cameras. It is stronger in bright places. Its standard deviation is {{grey.noise_dark:.1f}} grey levels in the dark speckles and {{grey.noise_bright:.1f}} in the bright ones. In addition, each camera shakes: its image moves by about {{settings.noise.vibration:g}} pixels at random. We took this value from the photographs, too. Our two cameras shake independently, while two real cameras on one frame move mostly together. In this respect the virtual test is harder than a real one.

**The sheet does not stay in its plane.** It moves by {{settings.images.shift:g}} mm towards the cameras and tilts by up to {{settings.images.tilt.1:g}} degrees. A real specimen does this as well when the grips are not perfectly aligned.

**We repeat the experiment {{seeds_count}} times.** The specimen, the speckles and the motion stay the same. Only the noise and the shaking are new. We call each repetition a noise seed, because one number, the seed, starts the generator of the random noise. The differences between the seeds show how much of the result is chance.

## 3 Calibration and stereo DIC

**What we do.** DIC finds out how far each part of the surface has moved.

1. **Calibration.** The program must know where the two cameras are. It finds their positions from {{settings.images.poses}} noisy image pairs of a plate with dots.
2. **Correlation.** The first image is divided into overlapping squares of {{settings.dic.subset}} pixels, called subsets. DIC finds each subset again in the images of both cameras at every load step.
3. **Triangulation.** The position in both images gives the position in space. The difference from the first image is the displacement: U across the sheet, V along the pull, and W towards the cameras.
4. **Alignment.** The displacements are written in axes which tilt with the sheet, so that the tilt is not mistaken for a deformation.

The centres of the subsets are {{camera.step}} pixels apart. One pixel covers {{pixel:.4f}} mm, so the distance between two points is {{pitch:.2f}} mm. In total, DIC measures {{points}} points.

![First row: measured displacements U, V and W. Second row: their errors without camera noise, which grow where the strain is large. Third row: their errors with noise, which are spread over the whole specimen.](demonstrator/dic.png)

*Displacements at the last load step and their errors. We removed the part of the error which is an even motion or stretch of the whole sheet. [Step 8](#8-virtual-work) returns to that part.*

**The errors.** We know the exact displacements from the FE model, so we can subtract them. The table gives the RMS error over all load steps, in pixels. "Inside" means all points which are not on an edge.

{{table_dic}}

*A range is the range over the {{seeds_count}} noise seeds.*

- **With noise, the error of U and V is about {{dic_worst.scatter.1:.3f}} pixels, or {{dic_um:.1f}} micrometres.** The dataset describes the same error. The fields of our first noise seed are identical to the published ones, to all digits which the dataset has.
- **The error of W is about five times larger.** The two cameras see the sheet almost from the front, so they measure a motion towards them less accurately. W is not used in this identification.
- **Without noise, the error grows with the strain.** The subset must follow a deformation which is not uniform inside it, and the speckles are stretched. At the last load steps, this error is almost as large as the noise.
- **At the edges the error is about twice as large.** There, only a part of the subset lies on the specimen.

![Left: error of U, V and W at every load step. Middle: scatter of U in images before loading. Right: part of each subset which lies on the specimen, close to a notch.](demonstrator/dic_error.png)

*Left: the error at each load step, with and without noise. Middle: the scatter of U in {{settings.measure.unloaded}} image pairs of the unloaded sheet. Right: points close to the left notch, where a part of the subset is outside the specimen.*

**Before a real test**, you can measure the noise yourself. Take several image pairs of the unloaded sheet and correlate them. Every displacement which DIC finds in them is an error. Here this gives {{rest.0:.4f}} pixels for U, close to the error during the first load steps.

**At the outermost points**, DIC may have too little of the specimen in its subset. If less than {{needed:.0f}}% of the subset lies on the specimen, the value is calculated from the neighbouring points instead. This concerns {{extrapolated}} of the {{points}} points.

## 4 Strain

**What we do.** The solver needs the deformation gradient F at every point. F describes how the surroundings of a point are stretched and turned, and the strain follows from it. We calculate F from the slopes of the displacements:

1. We take the points around the point of interest. They form a square strain window of {{window}} x {{window}} points.
2. Each of them receives a weight, which becomes smaller with the distance from the centre. The weights follow a Gaussian curve with a standard deviation of {{sigma:g}} points, or {{sigma_mm:.2f}} mm.
3. We fit a plane to the displacements U and another one to V. The slopes of the two planes give F.

We call this the **linear strain fit**. It is needed because the difference between two neighbouring points is dominated by noise. The plane averages the noise over many points.

![Maps of three strain components at the last load step: measured, from the FE model, and their difference. The difference is largest in a narrow band along the notches.](demonstrator/strain.png)

*Left: the strain from noisy images. Middle: the strain of the FE model. Right: their difference, on a much finer scale.*

The table gives the error of strain 22, the strain along the pull, at the last load step. The unit is microstrain, which is one millionth of strain. For comparison, the largest strain is about {{strain_top:.0f}} microstrain.

{{table_strain}}

*RMS errors in microstrain. The last column is the largest error at a single point.*

**The error comes from smoothing, not from the measurement.** The first row starts from exact displacements of the FE model, and the third one from noisy images. Their errors are nearly the same.

![Strain on a line between the two notches at three load steps. The measured strain follows the FE model in the middle and is too small in the last millimetre before each notch.](demonstrator/profile.png)

*Strain on the straight line between the two notches. Wide lines: FE model. Thin lines: measured.*

**Why the edges are worst.** A plane has the same slope everywhere, so it assumes that the strain is uniform inside the window. Beside a notch, the strain changes quickly. In addition, the window has points on one side only, so the plane describes the material further inside. The peak of the strain at the notch therefore comes out too low. More than {{away:.1f}} mm away from the edges, the error is about {{edge_ratio:.0f}} times smaller than at the edges.

**Why we do not smooth less.** The last row of the table has a narrower strain fit, with a standard deviation of only one point. Its error is much smaller, but only because these displacements have no noise. [Step 6](#6-where-the-error-enters) shows what noise does to it.

**The noise which remains in F** is {{f_noise.deep.low:.0f}} to {{f_noise.deep.high:.0f}} microstrain away from the edges, and up to {{f_noise.near.high:.0f}} close to them. For comparison, the sheet begins to yield at about {{yield_strain:.0f}} microstrain. To find the noise alone, we compared the noisy fields with exact displacements after the same strain fit.

### Why DIC measures more rows than we use

DIC measures a height of {{height:.1f}} mm, but the identification uses only {{height_used:.1f}} mm. We leave out {{settings.measure.outside}} rows of points at each loaded end.

The measured region ends in the middle of the material, because the sheet continues towards the grips. If DIC stopped exactly where the identification stops, the strain window would be cut there as at a real edge. With the additional rows, the window is complete.

![Error of the strain in each row of points. Without additional rows the error rises steeply at both ends of the region.](demonstrator/rows.png)

*Error of the strain along the pull in each row, from exact displacements. The large errors in the middle are those beside the notches.*

In the first and last row, the error is {{end_rows.with:.0f}} microstrain with the additional rows and {{end_rows.without:.0f}} without them. The notches do not allow this trick, because there is no material beyond them.

## 5 Identification

**What we do.** The program searches for the parameters Y0, K and n for which the stress is in equilibrium with the measured force.

1. It starts with a first guess of the parameters.
2. It calculates the stress at every point and every load step from F, with the material model.
3. It checks the equilibrium with the principle of virtual work. For any virtual displacement, the work of the stress inside the sheet must be equal to the work of the force outside.
4. It changes the parameters until the differences between the two are as small as possible.

**Virtual fields** are the virtual displacements in the third point. We choose them, and they decide how much each point counts:

- **The uniform virtual field** stretches the whole sheet evenly. Every point counts in proportion to its volume. This is the simplest choice.
- **Sensitivity-based virtual fields (SBVFs)** give more weight to points whose stress reacts strongly to a parameter. The program calculates one virtual field for each parameter.

You can repeat one of these identifications with this command:

```sh
cargo run --release -- data/demonstrator/dic/{{first}} --from displacements --bending keep \
    --trim {{trim}} --hardening ludwik --fields total --thickness {{settings.specimen.thickness:g}} \
    --youngs-modulus {{settings.elastic.youngs_modulus:g}} --poisson-ratio {{settings.elastic.poisson_ratio:g}}
```

The option `--trim` leaves out the additional rows. The option `--bending keep` switches off the correction for bending, because the published fields do not contain W. This sheet does not bend, so the correction changes the error of the flow curve by less than {{bending_change:.3f}} percentage points.

{{table_fits}}

*The RMS error compares the found flow curve with the true one at evenly spaced plastic strains. The last column is the largest difference at any of these strains.*

- **With exact F the program finds the true material.** The flow curve is wrong by {{curve.exact_uniform:.2f}}% with the uniform virtual field.
- **With noisy images the flow curve is wrong by less than one percent.** The errors lie between {{noise_curve.uniform.low:.2f}}% and {{noise_curve.uniform.high:.2f}}% with the uniform virtual field, and between {{noise_curve.total.low:.2f}}% and {{noise_curve.total.high:.2f}}% with SBVFs.
- **With SBVFs the repetitions agree better.** We compared the flow curves of any two seeds with each other. The two most different flow curves are {{spread.total:.2f}}% apart. With the uniform virtual field they are {{spread.uniform:.2f}}% apart.

The result does not depend on the first guess: from every starting point the program found the same parameters. One identification takes {{time.uniform.min_ms:.0f}} ms with the uniform virtual field and {{time.total.min_ms:.0f}} ms with SBVFs. This is the time from one first guess, on the computer named above, without reading the files and calculating F.

**The published data give the same result.** We also started from the values of F in the dataset. The flow curve is wrong by {{curve.published_uniform:.2f}}% and {{curve.published_total:.2f}}%, as the description of the dataset says.

## 6 Where the error enters

**What we do.** To find the weakest step of the chain, we start the identification at four different places. If we start from exact F, all earlier steps are perfect. If we start from exact displacements, only the strain fit adds an error. The two last starts add DIC without noise and then the noise.

![Error of the flow curve for four starting places of the chain. It is small for exact F, jumps for exact displacements, and stays there for DIC with and without noise.](demonstrator/stages.png)

*Each point is one identification.*

1. **The solver adds almost nothing.** With exact F the error is {{curve.exact_uniform:.2f}}% (uniform virtual field) or {{curve.exact_total:.2f}}% (SBVFs).
2. **The strain fit adds most of the error.** With exact displacements the error rises to {{curve.displacements_uniform:.2f}}% or {{curve.displacements_total:.2f}}%. The displacements are still perfect here, so the whole increase comes from smoothing at the notches.
3. **DIC adds nothing which we can see.** Without noise, the errors are {{curve.clean_uniform:.2f}}% and {{curve.clean_total:.2f}}%.
4. **Noise and shaking move the result up or down.** The errors of the repetitions lie on both sides of the error without noise. For a single test, they can therefore hide a part of the smoothing error. This is luck, and not a better measurement.

**Would less smoothing help?** We repeated two identifications with the narrower strain fit of step 4:

| Strain fit | Exact displacements | DIC with noise, seed {{settings.measure.seeds.0}} |
|---|---|---|
| Default | {{curve.displacements_uniform:.2f}}% | {{curve.first_uniform:.2f}}% |
| Narrower | {{curve.displacements_narrow_uniform:.2f}}% | {{curve.noise_narrow_uniform:.2f}}% |

*Error of the flow curve, uniform virtual field.*

Without noise, the narrower fit is clearly better. With noise it is clearly worse, and the yield stress Y0 is {{narrow_y0:.0f}} MPa too high. The reason is that noise adds false strain, which the solver takes for plastic deformation. The default is a compromise. The best width depends on your specimen and your noise, and [Choosing the strain fit](data-preparation.md#choosing-the-strain-fit) explains how to find it. The errors at edges are an [open problem](open-problems/strain-near-edges.md) of this project.

## 7 The flow curve and its parameters

**Compare flow curves, and not Y0, K and n.** Different combinations of the three parameters describe nearly the same curve.

![Left: the found flow curves lie on the true curve. Right: differences from the true curve for each noise seed, with both kinds of virtual fields.](demonstrator/flow_curve.png)

*Left: the mean of the flow curves of all noise seeds, and the true one. Right: the difference from the true curve for each seed.*

**The parameters scatter more than the curve.** With the uniform virtual field, K differs by {{scatter_y.uniform.K:.0f}}% between the noise seeds, and n by {{scatter_y.uniform.n:.0f}}%. The flow curves differ by only {{spread.uniform:.1f}}%.

The reason is that the parameters replace each other. If K and n both become larger, the curve hardly changes in the range of the test. The correlation of two parameters describes this. It is zero if they are independent, and one if a change of the first can be fully balanced by a change of the second. Here it is {{correlation.uniform.K-n:.2f}} for K and n.

**A test with a wrong n.** We fixed n at two wrong values and let the program find only Y0 and K. The data are those of noise seed {{settings.measure.seeds.0}}, with the uniform virtual field:

{{table_n}}

*The residual is the difference between the virtual work of the stress and that of the force. The last column compares the flow curve with the one in the middle row.*

With the lower n, K changes by {{n_low_k_size:.0f}}% but the flow curve by only {{n_low_change:.1f}}%. The residual rises a little, from {{fits.first_uniform.residual:.0f}} to {{fits.n_low_uniform.residual:.0f}} N. In a real test, nobody would notice such a difference.

**What follows.** Do not quote K or n alone. Do not use the flow curve far beyond the largest strain of the test, because there the curves separate. The lesson [One test determines the flow curve](lessons/flow-curve.md) has more about this.

## 8 Virtual work

**What we do.** After the identification, we look at the balance itself. At every load step, we compare the internal virtual work, which comes from the stress, with the external virtual work, which comes from the force. Their difference is the residual. With the uniform virtual field both have the unit of a force, so the residual can be compared with the force of the test.

![Left: internal and external virtual work at every load step lie on each other. Middle: residual with the uniform virtual field for all noise seeds and for exact F. Right: residual with the three SBVFs.](demonstrator/work.png)

*Left and middle: the uniform virtual field. Right: the three SBVFs, for noise seed {{settings.measure.seeds.0}}.*

- **With exact F** the residual is at most {{fits.exact_uniform.worst:.0f}} N, for a force of up to {{force:.0f}} N.
- **With noise** its RMS is {{residual.low:.0f}} to {{residual.high:.0f}} N, which is {{residual_percent.low:.1f}} to {{residual_percent.high:.1f}}% of the largest force. It jumps from one load step to the next.

**Where do these jumps come from?** The random noise of the points cannot explain them, because it averages out over {{points_used}} points. We therefore looked for an error which is the same at all points. In each image, we fitted a plane to the error of the displacements. Its slope is a false strain of the whole sheet. Its size is about {{even.strain:.0f}} microstrain (RMS), and without noise and shaking it is only {{even.clean:.1f}}.

This is tiny, but the sheet is stiff. At load step {{even.step}} the sheet is still elastic. There the false strain of noise seed {{settings.measure.seeds.0}} corresponds to a force of {{even.force:.0f}} N. The residual at this load step is {{even.residual:.0f}} N, the largest of the whole test. In all repetitions, the false strain and the residual jump together.

**The shaking cameras cause this false strain.** When one camera moves against the other, the triangulation places the whole sheet a little nearer or farther away. The sheet then seems slightly larger or smaller, which looks like an even strain. To test this explanation, we repeated the whole run without shaking but with the same noise ([command](#study-your-own-question)). The residual became several times smaller, and the flow curves of the noise seeds almost agreed ([record](agents/records/demonstrator.md#the-same-run-without-vibration)). The scatter between our repetitions therefore comes from the shaking, and hardly from the noise of the pixels. For a real test this means that a stiff mount for the cameras is worth the effort.

**A small residual is not a proof.** It shows that the stress is in balance with the force. The next step has an example where the residual is small and the flow curve is wrong.

## 9 Wrong inputs

**What we do.** A program should not give the right answer when its input is wrong. We therefore made three mistakes on purpose. For each of them, we wrote down before the run what should happen. The data are those of noise seed {{settings.measure.seeds.0}}.

1. **A wrong force.** We multiplied every force by {{settings.wrong.force_factor:g}}, as if the load cell were badly calibrated. The flow curve should rise by about the same factor.
2. **A wrong formulation.** We used the small strain formulation, which ignores that the sheet becomes narrower and thinner. The true stress is force divided by the present section, so the flow curve should be too low at large strains.
3. **A wrong material model.** We fitted linear hardening, a straight line, to a material whose flow curve is bent. The residual should become clearly larger.

![Left: with a wrong force, the flow curve rises by about the same factor. Middle: with the small strain formulation, the flow curve falls more and more below the right one. Right: the residual of linear hardening swings slowly around zero.](demonstrator/wrong.png)

*Left and middle: change of the flow curve compared with the right input, with SBVFs. Right: residual with the uniform virtual field.*

{{table_wrong}}

- **The wrong force** raises the curve by about {{wrong_force.percent:.0f}}% over most of its length, and by {{wrong_force.early.high:.1f}}% near the beginning of yielding. Young's modulus is a fixed input, so the elastic part cannot follow the wrong force. If we multiply E by the same factor, the whole curve rises evenly.
- **The small strain formulation** makes the flow curve {{wrong_small_size:.0f}}% too low at the end. **The residual does not reveal this**: it is {{wrong_small.ratio:.2f}} times that of the right input. A wrong flow curve can balance the wrong section.
- **Linear hardening** gives a residual which is {{wrong_linear.ratio:.0f}} times larger. It also changes slowly from positive to negative and back. Such a slow change is typical of a wrong material model, while noise jumps from step to step.

## 10 What this does not show

- **A real material does not follow the model exactly.** Here we fit the same hardening law which made the data. In a real test, the law itself is an approximation.
- **The images are still better than real ones.** The noise is slightly weaker than in our photographs, most of all near the edges. The virtual lenses have no distortion, the plate for the calibration is perfect, and there are no reflections and no moving air ([how we compared them](lessons/synthetic-images.md)).
- **The sheet is flat and in plane stress.** Real sheets can bend, and beside a notch there is some stress through the thickness.
- **All other inputs are exact**: the force, the thickness, Young's modulus and Poisson's ratio. Step 9 shows how an error of the force acts.
- **This is one specimen with wide notches.** Tighter notches give larger errors in the strain fit ([lesson](lessons/strain-fit.md)).
- **The material is isotropic.** The page [An anisotropic material from three notched tests](yld2000-demonstration.md) shows a more difficult case.
- **The noise seeds share one speckle pattern and one FE model.** Repeated real tests would differ more.

## Study your own question

The run has many settings, and you can change each of them with `--set`. The result then goes to another folder, and this page stays as it is. Add `--quick` for a first try.

**Other cameras, noise or DIC settings.** These runs need only the dataset. The first one has cameras which do not shake, the second one has twice the noise, and the third one uses larger subsets:

```sh
uv run --project scripts/demonstrator scripts/demonstrator/run.py --set noise.vibration=0 --output data/no_shaking
uv run --project scripts/demonstrator scripts/demonstrator/run.py --set noise.a=1.64 --set noise.b=0.154 --output data/more_noise
uv run --project scripts/demonstrator scripts/demonstrator/run.py --set dic.subset=31 --output data/larger_subsets
```

**Another material or another specimen.** The run then makes a new FE model, so it needs CalculiX ([Setup](setup.md#calculix)). The first run changes the hardening exponent. The second one has two unequal notches at different heights. Each notch is an ellipse, given by the position of its centre and its two half axes, in mm:

```sh
export CCX="$HOME/.local/share/vfm-fe/envs/fe/bin/ccx"
uv run --project scripts/demonstrator scripts/demonstrator/run.py --set truth.n=0.3 --output data/other_material
uv run --project scripts/demonstrator scripts/demonstrator/run.py --set 'specimen.cuts=["-22.5,3,8,12", "22.5,-4,11,9"]' \
    --set specimen.pull=1.5 --output data/other_specimen
```

The page of such a run has its own numbers, tables and figures. Its sentences were written for the test on this page, so they may not fit. All settings are in [`scripts/demonstrator/settings.toml`](../scripts/demonstrator/settings.toml) and, for the images and the DIC, in [`scripts/dataset/settings.toml`](../scripts/dataset/settings.toml).

## Limits and expectations

We wrote down what we expected before the first identification, and did not change it afterwards. Some results were known at that time: those which are published with the dataset, and those of an earlier test on another specimen.

**Only exact data have limits.** With exact input, an error can only come from the program, so a limit makes sense. All {{limits_count}} limits must be met, and {{limits_met}} are:

{{table_limits}}

The plain strip is a sheet without notches. We calculated its strain and force by hand, without any FE program. The second program calculates the stress in another way and was written separately.

**Measured data have expectations.** Their results depend on the noise, so a miss is not a fault of the program. It tells us that we understood something less well than we thought. {{expected_met}} of {{expected_count}} expectations were right:

{{table_expected}}

**The expectation about repeated tests was wrong for the uniform virtual field.** We had expected any two flow curves to agree within {{settings.expected.curve_spread.1:g}}%, and the largest difference is {{spread.uniform:.2f}}%. We had thought of the noise of the pixels, which averages out, and not of the shaking cameras, which act on all points together. [Step 8](#8-virtual-work) shows how we found this. With SBVFs the expectation was right.
