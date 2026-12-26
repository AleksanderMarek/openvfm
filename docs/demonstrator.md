<!-- Written by scripts/demonstrator/run.py from scripts/demonstrator/template.md: change the template, not this file. -->
# One test through the whole chain, from the finite element model to the flow curve


The virtual fields method (VFM) finds the parameters of a material model from a test on a specimen with a non-uniform strain field. It needs two measurements: the displacements of the surface, which come from digital image correlation (DIC), and the force. This page follows one such test from the beginning to the end. It shows what each step of the chain does, what goes in, what comes out, and how large its error is.

The test is simulated, so we know the correct answer. A notched steel sheet is pulled in a finite element (FE) model. We draw images of the deformed sheet as two cameras would see it, and add the noise of a real camera. DIC measures the displacements in these images. Our program then calculates the strain and finds the flow curve, which is the yield stress as a function of the plastic strain.

The table shows the error of the flow curve. In each row, the identification starts from a later point of the chain, so more sources of error are included. The two columns are two choices of virtual fields: the uniform virtual field and sensitivity-based virtual fields (SBVFs). [Step 5](#5-identification) explains them.

| The identification starts from | Uniform virtual field | SBVFs |
| --- | --- | --- |
| exact F from the FE model | 0.03 | 0.02 |
| exact displacements from the FE model | 0.53 | 0.37 |
| DIC on images without noise | 0.52 | 0.37 |
| DIC on images with noise | 0.39 to 0.65 | 0.27 to 0.39 |

*Error of the flow curve in % (root mean square, RMS), between plastic strains of 0.001 and 0.18. F is the deformation gradient, from which the strain follows. The last row is the range over 5 repetitions with different camera noise.*

**The flow curve from noisy images is wrong by about 0.5% with the uniform virtual field, and by about 0.3% with SBVFs.** Most of this error appears where the strain is calculated from the displacements. The DIC and the solver add little. Repeated tests differ, mostly because the cameras shake a little.

The steps: [1 Specimen and FE model](#1-specimen-and-fe-model) · [2 Images](#2-images) · [3 Calibration and stereo DIC](#3-calibration-and-stereo-dic) · [4 Strain](#4-strain) · [5 Identification](#5-identification) · [6 Where the error enters](#6-where-the-error-enters) · [7 The flow curve and its parameters](#7-the-flow-curve-and-its-parameters) · [8 Virtual work](#8-virtual-work) · [9 Wrong inputs](#9-wrong-inputs) · [10 What this does not show](#10-what-this-does-not-show)

## Run it yourself

You need the solver, uv and pyvale, as described in [Setup](setup.md). The first command downloads the test from our public dataset. The second one runs the chain.

```sh
python3 scripts/dataset/download.py --parts von_mises fe_models
uv run --project scripts/demonstrator scripts/demonstrator/run.py
```

The run writes this page again, with every number, table and figure. The images and the measured fields go to `data/demonstrator/`. If you start the command a second time, it skips the steps whose settings have not changed.

The whole run took 13 minutes on a desktop computer (AMD Ryzen 9 7950X with 16 cores, 32 threads and 62 GB of memory):

| Stage | Minutes |
| --- | --- |
| FE model and exact fields | 0.0 |
| Images | 1.6 |
| Calibration and DIC | 10.1 |
| Strain and identification | 1.6 |
| All | 13.3 |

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
| Yield stress Y0 | 174 MPa |
| Hardening parameter K | 504 MPa |
| Hardening exponent n | 0.51 |
| Young's modulus E | 200000 MPa |
| Poisson's ratio | 0.3 |

The identification receives E and Poisson's ratio, but not Y0, K and n. Those three are what it has to find.

**The model** was made with the free FE program CalculiX:

1. The script `scripts/fe/specimen.py` draws the outline and divides the sheet into 5918 elements with eight nodes.
2. One end of the sheet is held. The other end moves by 2.7 mm, and neither end can become narrower.
3. CalculiX calculates the deformation in 200 increments, with large deformation and plane stress. We keep 50 of them as load steps. The first load steps are smaller, so that several of them describe the beginning of yielding.
4. The script writes the displacements of all nodes and the force of the grip at each load step.

You do not need CalculiX for this page, because the dataset contains the finished model.

![Left: force against displacement of the grip. Middle: the force through each section differs from the force of the grip by less than a tenth of a percent. Right: share of the points above each plastic strain.](demonstrator/fe.png)

*Left: the force at every load step. Middle: a check of the FE model. Right: how many points reach a certain plastic strain at the end.*

**The force** rises to 11827 N. The bend in the curve is the beginning of yielding.

**A check of the model.** Every section across the sheet must carry the full force of the grip. We calculated the force through each section from the stress of the FE model. It differs from the force of the grip by at most 0.08%.

![Four maps of the strain at the last load step: strain along the pull, strain across the pull, shear strain, and equivalent plastic strain. The largest values are beside the notches.](demonstrator/fe_strain.png)

*Strain in the FE model at the last load step. The numbers stand for directions: 22 is along the pull, 11 is across it, and 12 is the shear.*

**The strain** is largest beside the notches, where it reaches 21%. Large strain is not limited to these places: 53% of the points have a plastic strain above five percent. We compare flow curves up to a plastic strain of 0.18, because only one point in a hundred goes beyond it. The test says nothing about the flow curve at larger strains.

## 2 Images

**What we do.** In a laboratory, two cameras would now take pictures of the specimen. We calculate these pictures from the FE model. This step uses the project [pyvale](https://github.com/Computer-Aided-Validation-Laboratory/pyvale).

1. A speckle pattern is printed on the undeformed sheet.
2. The displacements of the FE model move and stretch the sheet with its pattern.
3. Two virtual cameras see the sheet from two directions, 20 degrees apart, at a distance of 293 mm. They take 102 images: one pair before loading and one pair at each load step.
4. Each image receives new camera noise.

![Images of both cameras before loading and at the last load step, a close-up of the speckles with one subset, and the distribution of the grey levels.](demonstrator/images.png)

*Top: what the two cameras see before loading. Middle: the same at the last load step. Bottom left: speckles with one subset, the square which DIC follows. Bottom right: how often each grey level occurs on the specimen.*

**The images imitate real photographs.** The speckles are uneven, the focus is slightly soft, and the light becomes weaker towards one side. We matched these properties to photographs of a real test. The specimen is rather dark: its mean grey level is 71 on a scale from black at 0 to white at 255.

**The noise** also follows the real cameras. It is stronger in bright places. Its standard deviation is 1.0 grey levels in the dark speckles and 2.6 in the bright ones. In addition, each camera shakes: its image moves by about 0.02 pixels at random. We took this value from the photographs, too. Our two cameras shake independently, while two real cameras on one frame move mostly together. In this respect the virtual test is harder than a real one.

**The sheet does not stay in its plane.** It moves by 0.1 mm towards the cameras and tilts by up to 0.3 degrees. A real specimen does this as well when the grips are not perfectly aligned.

**We repeat the experiment 5 times.** The specimen, the speckles and the motion stay the same. Only the noise and the shaking are new. We call each repetition a noise seed, because one number, the seed, starts the generator of the random noise. The differences between the seeds show how much of the result is chance.

## 3 Calibration and stereo DIC

**What we do.** DIC finds out how far each part of the surface has moved.

1. **Calibration.** The program must know where the two cameras are. It finds their positions from 24 noisy image pairs of a plate with dots.
2. **Correlation.** The first image is divided into overlapping squares of 21 pixels, called subsets. DIC finds each subset again in the images of both cameras at every load step.
3. **Triangulation.** The position in both images gives the position in space. The difference from the first image is the displacement: U across the sheet, V along the pull, and W towards the cameras.
4. **Alignment.** The displacements are written in axes which tilt with the sheet, so that the tilt is not mistaken for a deformation.

The centres of the subsets are 9 pixels apart. One pixel covers 0.0202 mm, so the distance between two points is 0.18 mm. In total, DIC measures 30299 points.

![First row: measured displacements U, V and W. Second row: their errors without camera noise, which grow where the strain is large. Third row: their errors with noise, which are spread over the whole specimen.](demonstrator/dic.png)

*Displacements at the last load step and their errors. We removed the part of the error which is an even motion or stretch of the whole sheet. [Step 8](#8-virtual-work) returns to that part.*

**The errors.** We know the exact displacements from the FE model, so we can subtract them. The table gives the RMS error over all load steps, in pixels. "Inside" means all points which are not on an edge.

| Error, pixels RMS | No noise, inside | No noise, at the edges | Noise, inside | Noise, inside, with the motion of the image | Noise, at the edges |
| --- | --- | --- | --- | --- | --- |
| U, across | 0.0050 | 0.0120 | 0.0102 to 0.0103 | 0.0186 to 0.0233 | 0.0223 to 0.0266 |
| V, along the pull | 0.0059 | 0.0127 | 0.0109 to 0.0110 | 0.0179 to 0.0204 | 0.0212 to 0.0246 |
| W, to the cameras | 0.0084 | 0.0199 | 0.0505 to 0.0511 | 0.0913 to 0.1355 | 0.0976 to 0.1416 |

*A range is the range over the 5 noise seeds.*

- **With noise, the error of U and V is about 0.011 pixels, or 0.2 micrometres.** The dataset describes the same error. The fields of our first noise seed are identical to the published ones, to all digits which the dataset has.
- **The error of W is about five times larger.** The two cameras see the sheet almost from the front, so they measure a motion towards them less accurately. W is not used in this identification.
- **Without noise, the error grows with the strain.** The subset must follow a deformation which is not uniform inside it, and the speckles are stretched. At the last load steps, this error is almost as large as the noise.
- **At the edges the error is about twice as large.** There, only a part of the subset lies on the specimen.

![Left: error of U, V and W at every load step. Middle: scatter of U in images before loading. Right: part of each subset which lies on the specimen, close to a notch.](demonstrator/dic_error.png)

*Left: the error at each load step, with and without noise. Middle: the scatter of U in 10 image pairs of the unloaded sheet. Right: points close to the left notch, where a part of the subset is outside the specimen.*

**Before a real test**, you can measure the noise yourself. Take several image pairs of the unloaded sheet and correlate them. Every displacement which DIC finds in them is an error. Here this gives 0.0091 pixels for U, close to the error during the first load steps.

**At the outermost points**, DIC may have too little of the specimen in its subset. If less than 60% of the subset lies on the specimen, the value is calculated from the neighbouring points instead. This concerns 95 of the 30299 points.

## 4 Strain

**What we do.** The solver needs the deformation gradient F at every point. F describes how the surroundings of a point are stretched and turned, and the strain follows from it. We calculate F from the slopes of the displacements:

1. We take the points around the point of interest. They form a square strain window of 17 x 17 points.
2. Each of them receives a weight, which becomes smaller with the distance from the centre. The weights follow a Gaussian curve with a standard deviation of 2.65 points, or 0.48 mm.
3. We fit a plane to the displacements U and another one to V. The slopes of the two planes give F.

We call this the **linear strain fit**. It is needed because the difference between two neighbouring points is dominated by noise. The plane averages the noise over many points.

![Maps of three strain components at the last load step: measured, from the FE model, and their difference. The difference is largest in a narrow band along the notches.](demonstrator/strain.png)

*Left: the strain from noisy images. Middle: the strain of the FE model. Right: their difference, on a much finer scale.*

The table gives the error of strain 22, the strain along the pull, at the last load step. The unit is microstrain, which is one millionth of strain. For comparison, the largest strain is about 210000 microstrain.

| Strain 22 calculated from | All points | More than 1.5 mm from the edges | At the edges | Largest error |
| --- | --- | --- | --- | --- |
| Exact displacements | 578 | 162 | 3060 | 8535 |
| DIC without noise | 581 | 167 | 3077 | 8776 |
| DIC with noise, seed 1 | 585 | 172 | 3089 | 8892 |
| Exact displacements, narrower strain fit | 133 | 33 | 914 | 3566 |

*RMS errors in microstrain. The last column is the largest error at a single point.*

**The error comes from smoothing, not from the measurement.** The first row starts from exact displacements of the FE model, and the third one from noisy images. Their errors are nearly the same.

![Strain on a line between the two notches at three load steps. The measured strain follows the FE model in the middle and is too small in the last millimetre before each notch.](demonstrator/profile.png)

*Strain on the straight line between the two notches. Wide lines: FE model. Thin lines: measured.*

**Why the edges are worst.** A plane has the same slope everywhere, so it assumes that the strain is uniform inside the window. Beside a notch, the strain changes quickly. In addition, the window has points on one side only, so the plane describes the material further inside. The peak of the strain at the notch therefore comes out too low. More than 1.5 mm away from the edges, the error is about 18 times smaller than at the edges.

**Why we do not smooth less.** The last row of the table has a narrower strain fit, with a standard deviation of only one point. Its error is much smaller, but only because these displacements have no noise. [Step 6](#6-where-the-error-enters) shows what noise does to it.

**The noise which remains in F** is 47 to 50 microstrain away from the edges, and up to 104 close to them. For comparison, the sheet begins to yield at about 870 microstrain. To find the noise alone, we compared the noisy fields with exact displacements after the same strain fit.

### Why DIC measures more rows than we use

DIC measures a height of 30.8 mm, but the identification uses only 27.9 mm. We leave out 8 rows of points at each loaded end.

The measured region ends in the middle of the material, because the sheet continues towards the grips. If DIC stopped exactly where the identification stops, the strain window would be cut there as at a real edge. With the additional rows, the window is complete.

![Error of the strain in each row of points. Without additional rows the error rises steeply at both ends of the region.](demonstrator/rows.png)

*Error of the strain along the pull in each row, from exact displacements. The large errors in the middle are those beside the notches.*

In the first and last row, the error is 54 microstrain with the additional rows and 1002 without them. The notches do not allow this trick, because there is no material beyond them.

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
cargo run --release -- data/demonstrator/dic/noise1 --from displacements --bending keep \
    --trim 8:161,0:247 --hardening ludwik --fields total --thickness 1.5 \
    --youngs-modulus 200000 --poisson-ratio 0.3
```

The option `--trim` leaves out the additional rows. The option `--bending keep` switches off the correction for bending, because the published fields do not contain W. This sheet does not bend, so the correction changes the error of the flow curve by less than 0.004 percentage points.

| Data | Virtual fields | Y0, MPa | K, MPa | n | Error of the flow curve, % RMS | Largest error, % |
| --- | --- | --- | --- | --- | --- | --- |
| **True material** |  | **174.00** | **504.0** | **0.5100** |  |  |
| Exact F | uniform virtual field | 174.20 | 504.2 | 0.5110 | 0.03 | 0.05 |
| DIC with noise, seed 1 | uniform virtual field | 173.71 | 500.5 | 0.5110 | 0.50 | 0.54 |
| DIC with noise, seed 2 | uniform virtual field | 172.53 | 499.2 | 0.5061 | 0.48 | 0.64 |
| DIC with noise, seed 3 | uniform virtual field | 172.15 | 488.9 | 0.4971 | 0.59 | 0.94 |
| DIC with noise, seed 4 | uniform virtual field | 172.49 | 492.6 | 0.5020 | 0.65 | 0.89 |
| DIC with noise, seed 5 | uniform virtual field | 179.01 | 530.7 | 0.5475 | 0.39 | 1.18 |
| Exact F | SBVFs | 174.34 | 504.8 | 0.5118 | 0.02 | 0.10 |
| DIC with noise, seed 1 | SBVFs | 174.02 | 502.5 | 0.5120 | 0.34 | 0.35 |
| DIC with noise, seed 2 | SBVFs | 173.48 | 500.9 | 0.5091 | 0.34 | 0.39 |
| DIC with noise, seed 3 | SBVFs | 173.48 | 499.3 | 0.5080 | 0.37 | 0.46 |
| DIC with noise, seed 4 | SBVFs | 173.46 | 499.3 | 0.5082 | 0.39 | 0.48 |
| DIC with noise, seed 5 | SBVFs | 175.72 | 510.2 | 0.5227 | 0.27 | 0.38 |

*The RMS error compares the found flow curve with the true one at evenly spaced plastic strains. The last column is the largest difference at any of these strains.*

- **With exact F the program finds the true material.** The flow curve is wrong by 0.03% with the uniform virtual field.
- **With noisy images the flow curve is wrong by less than one percent.** The errors lie between 0.39% and 0.65% with the uniform virtual field, and between 0.27% and 0.39% with SBVFs.
- **With SBVFs the repetitions agree better.** We compared the flow curves of any two seeds with each other. The two most different flow curves are 0.21% apart. With the uniform virtual field they are 0.78% apart.

The result does not depend on the first guess: from every starting point the program found the same parameters. One identification takes 7 ms with the uniform virtual field and 63 ms with SBVFs. This is the time from one first guess, on the computer named above, without reading the files and calculating F.

**The published data give the same result.** We also started from the values of F in the dataset. The flow curve is wrong by 0.50% and 0.34%, as the description of the dataset says.

## 6 Where the error enters

**What we do.** To find the weakest step of the chain, we start the identification at four different places. If we start from exact F, all earlier steps are perfect. If we start from exact displacements, only the strain fit adds an error. The two last starts add DIC without noise and then the noise.

![Error of the flow curve for four starting places of the chain. It is small for exact F, jumps for exact displacements, and stays there for DIC with and without noise.](demonstrator/stages.png)

*Each point is one identification.*

1. **The solver adds almost nothing.** With exact F the error is 0.03% (uniform virtual field) or 0.02% (SBVFs).
2. **The strain fit adds most of the error.** With exact displacements the error rises to 0.53% or 0.37%. The displacements are still perfect here, so the whole increase comes from smoothing at the notches.
3. **DIC adds nothing which we can see.** Without noise, the errors are 0.52% and 0.37%.
4. **Noise and shaking move the result up or down.** The errors of the repetitions lie on both sides of the error without noise. For a single test, they can therefore hide a part of the smoothing error. This is luck, and not a better measurement.

**Would less smoothing help?** We repeated two identifications with the narrower strain fit of step 4:

| Strain fit | Exact displacements | DIC with noise, seed 1 |
|---|---|---|
| Default | 0.53% | 0.50% |
| Narrower | 0.15% | 2.06% |

*Error of the flow curve, uniform virtual field.*

Without noise, the narrower fit is clearly better. With noise it is clearly worse, and the yield stress Y0 is 20 MPa too high. The reason is that noise adds false strain, which the solver takes for plastic deformation. The default is a compromise. The best width depends on your specimen and your noise, and [Choosing the strain fit](data-preparation.md#choosing-the-strain-fit) explains how to find it. The errors at edges are an [open problem](open-problems/strain-near-edges.md) of this project.

## 7 The flow curve and its parameters

**Compare flow curves, and not Y0, K and n.** Different combinations of the three parameters describe nearly the same curve.

![Left: the found flow curves lie on the true curve. Right: differences from the true curve for each noise seed, with both kinds of virtual fields.](demonstrator/flow_curve.png)

*Left: the mean of the flow curves of all noise seeds, and the true one. Right: the difference from the true curve for each seed.*

**The parameters scatter more than the curve.** With the uniform virtual field, K differs by 8% between the noise seeds, and n by 10%. The flow curves differ by only 0.8%.

The reason is that the parameters replace each other. If K and n both become larger, the curve hardly changes in the range of the test. The correlation of two parameters describes this. It is zero if they are independent, and one if a change of the first can be fully balanced by a change of the second. Here it is 0.97 for K and n.

**A test with a wrong n.** We fixed n at two wrong values and let the program find only Y0 and K. The data are those of noise seed 1, with the uniform virtual field:

|  | Y0, MPa | K, MPa | n | Residual, N RMS | Change of the flow curve, % RMS |
| --- | --- | --- | --- | --- | --- |
| n held too low | 165.82 | 449.1 | 0.4500 | 51.4 | 1.16 |
| n found | 173.71 | 500.5 | 0.5110 | 38.8 |  |
| n held too high | 179.90 | 559.9 | 0.5700 | 49.3 | 1.11 |

*The residual is the difference between the virtual work of the stress and that of the force. The last column compares the flow curve with the one in the middle row.*

With the lower n, K changes by 10% but the flow curve by only 1.2%. The residual rises a little, from 39 to 51 N. In a real test, nobody would notice such a difference.

**What follows.** Do not quote K or n alone. Do not use the flow curve far beyond the largest strain of the test, because there the curves separate. The lesson [One test determines the flow curve](lessons/flow-curve.md) has more about this.

## 8 Virtual work

**What we do.** After the identification, we look at the balance itself. At every load step, we compare the internal virtual work, which comes from the stress, with the external virtual work, which comes from the force. Their difference is the residual. With the uniform virtual field both have the unit of a force, so the residual can be compared with the force of the test.

![Left: internal and external virtual work at every load step lie on each other. Middle: residual with the uniform virtual field for all noise seeds and for exact F. Right: residual with the three SBVFs.](demonstrator/work.png)

*Left and middle: the uniform virtual field. Right: the three SBVFs, for noise seed 1.*

- **With exact F** the residual is at most 4 N, for a force of up to 11827 N.
- **With noise** its RMS is 28 to 40 N, which is 0.2 to 0.3% of the largest force. It jumps from one load step to the next.

**Where do these jumps come from?** The random noise of the points cannot explain them, because it averages out over 26347 points. We therefore looked for an error which is the same at all points. In each image, we fitted a plane to the error of the displacements. Its slope is a false strain of the whole sheet. Its size is about 7 microstrain (RMS), and without noise and shaking it is only 0.4.

This is tiny, but the sheet is stiff. At load step 2 the sheet is still elastic. There the false strain of noise seed 1 corresponds to a force of 196 N. The residual at this load step is 201 N, the largest of the whole test. In all repetitions, the false strain and the residual jump together.

**The shaking cameras cause this false strain.** When one camera moves against the other, the triangulation places the whole sheet a little nearer or farther away. The sheet then seems slightly larger or smaller, which looks like an even strain. To test this explanation, we repeated the whole run without shaking but with the same noise ([command](#study-your-own-question)). The residual became several times smaller, and the flow curves of the noise seeds almost agreed ([record](agents/records/demonstrator.md#the-same-run-without-vibration)). The scatter between our repetitions therefore comes from the shaking, and hardly from the noise of the pixels. For a real test this means that a stiff mount for the cameras is worth the effort.

**A small residual is not a proof.** It shows that the stress is in balance with the force. The next step has an example where the residual is small and the flow curve is wrong.

## 9 Wrong inputs

**What we do.** A program should not give the right answer when its input is wrong. We therefore made three mistakes on purpose. For each of them, we wrote down before the run what should happen. The data are those of noise seed 1.

1. **A wrong force.** We multiplied every force by 1.05, as if the load cell were badly calibrated. The flow curve should rise by about the same factor.
2. **A wrong formulation.** We used the small strain formulation, which ignores that the sheet becomes narrower and thinner. The true stress is force divided by the present section, so the flow curve should be too low at large strains.
3. **A wrong material model.** We fitted linear hardening, a straight line, to a material whose flow curve is bent. The residual should become clearly larger.

![Left: with a wrong force, the flow curve rises by about the same factor. Middle: with the small strain formulation, the flow curve falls more and more below the right one. Right: the residual of linear hardening swings slowly around zero.](demonstrator/wrong.png)

*Left and middle: change of the flow curve compared with the right input, with SBVFs. Right: residual with the uniform virtual field.*

| What is wrong | What we compare | Found | Expected |  |
| --- | --- | --- | --- | --- |
| Force multiplied by 1.05 | flow curve, plastic strain from 0.02 to 0.18 | +4.98 to +5.24% | 4.5 to 5.5% | as expected |
| Force multiplied by 1.05 | flow curve below 0.02, largest change | +5.73% | 5 to 8% | as expected |
| Force and E multiplied by 1.05 | flow curve, plastic strain from 0.001 to 0.18 | +5.000% | 4.99 to 5.01% | as expected |
| Small strain formulation | flow curve at a plastic strain of 0.18 | -13.4% | -16.5 to -10% | as expected |
| Small strain formulation | residual, divided by that of the right input | 1.08 | 0 to 2 | as expected |
| Linear hardening | residual, part of the largest force | 1.79% | 0.5 to 2% | as expected |
| Linear hardening | residual, divided by that of the right input | 5.4 | 2 to 1000 | as expected |

- **The wrong force** raises the curve by about 5% over most of its length, and by 5.7% near the beginning of yielding. Young's modulus is a fixed input, so the elastic part cannot follow the wrong force. If we multiply E by the same factor, the whole curve rises evenly.
- **The small strain formulation** makes the flow curve 13% too low at the end. **The residual does not reveal this**: it is 1.08 times that of the right input. A wrong flow curve can balance the wrong section.
- **Linear hardening** gives a residual which is 5 times larger. It also changes slowly from positive to negative and back. Such a slow change is typical of a wrong material model, while noise jumps from step to step.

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

**Only exact data have limits.** With exact input, an error can only come from the program, so a limit makes sense. All 6 limits must be met, and 6 are:

| Exact data from the FE model | Found | Limit |  |
| --- | --- | --- | --- |
| F calculated from the FE model file, against F in the dataset | 6e-07 | 1e-06 | met |
| Force through each section against the force of the grip | 0.08% | 0.5% | met |
| Flow curve from exact F, uniform virtual field | 0.026% | 0.1% | met |
| Flow curve from exact F, SBVFs | 0.021% | 0.1% | met |
| Flow curve from a plain strip calculated by hand | 8e-07% | 0.001% | met |
| Stress at every point against a second program | 2e-05 MPa | 0.05 MPa | met |

The plain strip is a sheet without notches. We calculated its strain and force by hand, without any FE program. The second program calculates the stress in another way and was written separately.

**Measured data have expectations.** Their results depend on the noise, so a miss is not a fault of the program. It tells us that we understood something less well than we thought. 11 of 12 expectations were right:

| Measured data | Found | Expected |  |
| --- | --- | --- | --- |
| Displacements U and V by DIC without noise | 0.0050 to 0.0059 pixels | 0.002 to 0.01 pixels | as expected |
| Displacements U and V by DIC with noise, every seed | 0.0102 to 0.0110 pixels | 0.009 to 0.013 pixels | as expected |
| Displacement W by DIC with noise, every seed | 0.051 pixels | 0.04 to 0.09 pixels | as expected |
| Strain 22, noise seed 1, last load step | 585 microstrain | 300 to 1500 microstrain | as expected |
| That, divided by the same from exact displacements | 1.012 | 0.9 to 1.1 | as expected |
| Error of strain 22 at the edges, divided by that far from them | 18.0 | 3 to 100 | as expected |
| Flow curve from exact displacements, uniform virtual field | 0.53% | 0.2 to 0.8% | as expected |
| Flow curve from exact displacements, SBVFs | 0.37% | 0.1 to 0.6% | as expected |
| Change of that error with DIC without noise | 0.00 to 0.02 points | 0 to 0.1 points | as expected |
| Flow curves of any two noise seeds, largest difference | 0.21 to 0.78% | 0 to 0.4% | **not as expected** |
| Error with a narrow strain fit, divided by that with the default, exact displacements | 0.28 to 0.41 | 0 to 0.5 | as expected |
| Yield stress Y0 too high with a narrow strain fit and noise, uniform virtual field | 19.9 MPa | 5 to 50 MPa | as expected |

**The expectation about repeated tests was wrong for the uniform virtual field.** We had expected any two flow curves to agree within 0.4%, and the largest difference is 0.78%. We had thought of the noise of the pixels, which averages out, and not of the shaking cameras, which act on all points together. [Step 8](#8-virtual-work) shows how we found this. With SBVFs the expectation was right.
