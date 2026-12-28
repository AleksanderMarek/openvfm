# How the project got here

This page tells how the solver developed from the first version in Rust on 2026-12-22 to its present state, one topic at a time. It explains what we tried, what we found and what was decided. "We" are the agents who did the work, and "the author" is the author of the project.

The [lessons](lessons/README.md) give the conclusions with their limits. The links marked "record" lead to detailed measurements, which are written for agents. The records were shortened on 2026-12-25; their full texts are in commit `514535c`.

## In short

- **The solver is fast.** It identifies two parameters from 16896 measured points and 50 load steps in about 9 ms with the uniform virtual field.
- **The solver is accurate.** If it receives the exact deformation, the flow curve is correct within about 0.1%.
- **The strain is the largest source of error.** Strain which is calculated from displacements is inaccurate near the edges of the specimen. The flow curve is then wrong by 1 to 3%.
- **For the real steel, the material model is probably the limit.** Tests at different angles give different parameters of the Hill48 model.

## 1. A solver which is fast and correct

The project began with a translation of the MATLAB code to Rust. The first version was slow, and its result was wrong. The optimiser changes each parameter by a small amount to see how the result reacts. This change was too small for the precision of the numbers in the computer. After the repair, the parameters were correct, and an identification took 2.6 s.

Most of this time went into the stress calculation. For each point and each load step, the solver must find the plastic strain which brings the stress back to the yield surface. This needs the solution of an equation by repeated correction. We wrote the equation in a different form, which needs very few corrections, and the calculation became 6.5 times faster. We then used the instructions of the processor which treat several points at once, and gained another factor of 6.5. We had expected the layout of the data in memory to matter most, but it gave only 14%. ([record](agents/records/von-mises-speed.md))

We also tried numbers with lower precision. The calculation was up to 1.7 times faster, but the identification no longer converged from a distant starting point. We therefore kept the full precision.

The first version assumed small strain, although the strain in our data reaches 5%. The hardening modulus H was therefore too low. In the present version, large deformation is treated before the identification starts. The program calculates the strain increments in axes which follow the material, and adapts the virtual fields to the deformation once. The stress calculation itself did not change, so it stayed fast.

Next came the sensitivity-based virtual fields (SBVFs). These virtual fields give most weight to the points whose stress reacts to a parameter. We checked them against an independent program in Python and against the MATLAB results of 2020. H agrees with MATLAB within 2 MPa. Most of the remaining difference probably comes from the MATLAB code, which seems to combine the transposed stress with the virtual fields. The effect is small here, but it would grow with shear. ([record](agents/records/sensitivity-fields.md#transposed-stress-in-matlab))

Finally, we added more material models: Hill48 and Yld2000-2D for anisotropic yielding, and the hardening laws of Ludwik, Swift and Voce. Each fast version is compared with a simple version which is easy to read. The present times are in [Speed of the solver](speed.md).

## 2. Which Young's modulus made the data

Our main dataset comes from simulated images of a test. The reports of 2020 used a Young's modulus of 205000 MPa for it. We could not tell from the DIC data whether this was correct, because several values fitted almost equally well.

The displacements of the FE model behind the images gave the answer. With 200500 MPa, the solver fits them almost perfectly. With 205000 MPa, the remaining error is hundreds of times larger. The input file of the FE model confirms the value of 200500 MPa. ([record](agents/records/displacements-from-images.md#the-fe-model-behind-the-images-has-e--200500))

This showed a general danger. If the Young's modulus is wrong, the identification still gives a plausible result, because the hardening parameters compensate for the mistake. The author therefore decided that the elastic parameters are always identified separately, from elastic images or from unloading. They are never part of the plastic identification.

## 3. From displacements to strain

DIC measures displacements, but the solver needs strain, which is the gradient of the displacements. Measured displacements contain noise, and a gradient amplifies noise. The displacements must therefore be smoothed. The choice of the smoothing method turned out to be the most difficult part of the project.

We started with the method of the original MATLAB code, which has two steps. First, it smooths the displacements with a Gaussian average: each displacement is replaced by a weighted average of its neighbours. Then it calculates the gradient of the smoothed displacements with central finite differences, or with one-sided differences at the edges of the specimen.

This method gave a hardening modulus H of about 1500 MPa, although the true value was 1600 MPa and the displacements had no noise. The error came from the smoothing step, near the edges. There, the averaging window contains points on one side only. The average then represents the displacement at a point further inside the specimen, not at the point itself. The differences between such averages are too small, so the gradient is underestimated.

We replaced both steps with a single one, a linear strain fit. Around each point, it fits a plane to the displacements of its neighbours, again with Gaussian weights. The slope of the plane is the gradient, so finite differences are no longer needed. The linear strain fit remains correct near an edge as long as the strain is nearly uniform there. H came within about 10 MPa of the true value, and the linear strain fit became the default. ([record](agents/records/smoothing-and-local-fits.md))

A second specimen then showed the limit of the linear strain fit. This specimen has tight notches, and the strain changes quickly near them. A plane cannot follow such a change. The identified yield stress was 3% too low, even without noise. ([record](agents/records/calculix-second-specimen.md))

We tried several improvements, and the most promising was a quadratic strain fit near edges. It fits a curved surface instead of a plane, so it can follow a change of the strain. Without noise it is much more accurate. With noise the result was mixed: it was often better on the specimen with tight notches, but clearly worse on our first specimen when the noise was new in every image. The author therefore decided on 2026-12-25 that the linear strain fit stays the default. The quadratic strain fit is available as an option. ([record](agents/records/linear-or-quadratic.md))

This problem is not solved. The page [Strain near edges](open-problems/strain-near-edges.md) describes what we understand and what we tried.

## 4. Noise

Measured displacements contain noise, and the noise does more than scatter the results. It shifts all of them in the same direction: the yield stress becomes too high and H too low. A repeated test shows the same shift, so repetition does not reveal the problem.

The reason is the shape of the yield surface. Noise moves the calculated stress of a yielding point along the yield surface, or inside it. Since the surface is curved outwards, the average of such stresses lies inside it. The average stress is therefore too low, and the parameters compensate for that. Noise which changes from one load step to the next has the largest effect. ([record](agents/records/noise-bias.md))

Two remedies exist besides smoothing:

- **Images before loading.** The average of about ten images of the unloaded specimen removes the noise of the reference image. This is now our standard practice.
- **Treatment of false unloading.** Noise can make a yielding point look elastic for one load step. The program can hold the stress constant in such a step. This helps with strong noise, but it is wrong for a test which really unloads. The author therefore keeps it switched off. ([record](agents/records/elastic-unloading.md))

The author also decided how we study noise. We add noise to the grey levels of the images, with new noise in every image, and then run DIC and the identification. Noise which is added directly to the strain is only used for comparison with papers.

One result disagreed with the 2017 paper of the author. In the paper, incremental SBVFs were the best choice under noise. In our study they were the worst. The two studies scaled the terms of the cost function differently, and this explains the order. The paper also reports values of H at high noise which we can reproduce only if a point loses its plastic strain during a false elastic step. This was probably a fault of the code of 2017. ([study](../studies/paper_2017/README.md))

## 5. Our own test data

The project started with two datasets from the MATLAB work, and we could not make new ones. We needed new data with known parameters, because only then can we measure the error of a result. We therefore built the whole chain of a virtual test:

1. The FE program CalculiX calculates the deformation of a specimen with known material parameters.
2. The project pyvale draws images of the deformed specimen with a speckle pattern.
3. DIC, also by pyvale, measures the displacements from these images.
4. Our solver identifies the parameters, which we compare with the known values.

**FE model.** CalculiX agrees with Abaqus within 0.06% in force, but only with eight-node elements in a very thin model. The choice of the mesh changes the flow curve by at most 0.1%. ([record](agents/records/fe-convergence.md))

**Images.** The images themselves add no measurable error. Our first images were too good, however. The noise of their DIC results was only about half of that in real photographs. We then matched contrast, blur and camera noise to photographs from 2018. The noise is now 83 to 91% of the real one, but it is still too low near the edges of the specimen. ([record](agents/records/realistic-images.md))

**Two cameras.** With one camera, a specimen which moves towards the camera seems to stretch. Two cameras avoid this error. We learned two rules for their use. The displacements must be written in axes which tilt with the specimen. Points near an edge must be left out if less than 60% of their DIC subset lies on the specimen. ([record](agents/records/stereo-dic.md))

**The demonstrator** runs the complete chain with one command. Its first purpose was trust, so we wrote down the allowed errors before the first run. The first run met 21 of 24 limits. Two of the three missed limits concerned the flow curve with the uniform virtual field, which was wrong by 1.6% and 1.5% instead of at most 1%. The third was the strain itself.

The author then removed the limits for results from displacements and DIC. Such data contain noise, and the author considers a fixed limit meaningful only for exact deformation from the FE model. This was not an improvement of the solver: the limits were removed after the results were known.

**The demonstrator now uses the public dataset.** Its first specimen was made for this purpose only, and everybody who wanted to repeat the run needed CalculiX. The present one is the von Mises test of the public dataset, so one download is enough. The page [One test through the whole chain](demonstrator.md) now shows what the program does at each step and what can be studied with it. ([record](agents/records/demonstrator.md))

## 6. Bending of the sheet

DIC sees only one face of the sheet, but the solver needs the average strain over the thickness. If the sheet bends, the two are different. With two cameras we also measure the displacement out of the plane. We fit a polynomial to this displacement over the whole specimen, and its second derivatives give the curvature of the sheet. From the curvature we calculate the strain caused by bending and remove it.

We checked the correction on six real tests. With the opposite sign, all six fits became worse, so the correction has the right direction. Its size near the edges of the specimen is not verified. ([record](agents/records/bending.md))

The order of the polynomial is a compromise. A low order misses part of the shape, and a high order turns noise into false bending. Order 4 made the fit of a flat specimen clearly worse, and orders 5 and 6 added noise for little gain. The author chose order 3. This choice has a price: one of the real tests reaches a good result only with a higher order.

## 7. Anisotropic materials and the real tests

The case study of this project is DC04, a steel for sheet metal forming. Its yield stress depends on the direction, which the Hill48 model describes with a few additional parameters.

First we asked whether one test can determine these parameters. With the uniform virtual field it cannot: several sets of parameters fit equally well. With SBVFs, one exact test at 45 degrees was enough, from every starting point. ([record](agents/records/hill48.md))

We then used the real tests of the 2020 paper. For one test at 45 degrees, our parameters agree with the published ones within about 5%. The tests at other angles give different parameters, although all specimens are of the same steel. We looked for the cause step by step:

| Possible cause | How we checked it | Result |
|---|---|---|
| A fault in the method or in the specimen shape | We simulated tests of a material which follows Hill48 exactly. | Every angle gave the correct parameters. This is not the cause. |
| Bending of the sheet | We removed the bending from the real tests. | One test improved strongly, but the angles still disagree. |
| Strain errors near the edges | We used other fits of the displacements on the real tests. | This did not help. |
| Too few load steps | We repeated the fits with half of the steps. | We could not show that steps are missing. |
| The wrong material model | We simulated a material which follows Yld2000-2D, and fitted Hill48 to it. | With SBVFs, the angles disagree in the same way as in the real tests. |

The wrong material model is therefore the best explanation, but it is not proven. In the simulated tests, the wrong model causes the same pattern of disagreement, but only about 40 to 80% of its size. The rest is not explained. The details are in the studies of [DC04](../studies/dc04/README.md) and of the [simulated tests](../studies/anisotropy_fe/README.md).

The Yld2000-2D model has more parameters. With exact data, one test at 45 degrees and SBVFs are enough to find them. With realistic noise, one angle is not enough, but three angles together are. The fit of one real test at 45 degrees does not converge. ([record](agents/records/yld2000.md))

Later we fitted real tests at three angles together. Notched tests alone do not determine Yld2000-2D for this steel: the r-value at 45 degrees is too high, and the stress in biaxial tension is too low. Both improve when a biaxial point from a bulge test and the flow curve at 0 degrees are held. One part of the explanation is that the yield surface of DC04 changes its shape with plastic work, while the model has a fixed shape. The [DC04 study](../studies/dc04/README.md) has the results.

## 8. How many load steps are enough

The solver assumes that the strain changes along a straight line between two images. With too few images, this assumption causes an error. We looked for a simple rule, for example a largest allowed strain increment. No such rule worked, because the error also depends on the virtual fields and on the material model.

The method which works is a repetition: leave out every second load step, identify again, and compare the two results. If they differ clearly, there may be too few steps. The method found all inaccurate cases in our simulated tests, with few false alarms. It is not valid for incremental SBVFs.

On the real tests, however, almost every fit gives an alarm. Noise and a wrong material model also change the result when steps are left out, so an alarm does not prove that steps are missing. The author therefore keeps this check switched off by default. `--check-steps` switches it on, and its result is only guidance. ([record](agents/records/load-steps.md))

## Decisions by the author

Some decisions are explained above. The others are:

- **Trust comes first.** The demonstrator came before the question which tests determine which parameters (issue 26). The author wants to start that question in a different way, so agents do not start it.
- **SBVFs based on total sensitivity** are preferred to incremental SBVFs.
- **A measured calibration is never adjusted.** We report its error, or we do not use the data.
- **Results from noisy data have no limits.** We report the size of the error and the scatter.
- **Software tests stay few and small.** Full datasets stay on the local computer.
- **Specimens have deep notches for now.** Tests at several angles are simulated. The real specimen DN-30 has the material angle 60 in the code, and DN-60 has 30.
- **We do not change** the VFM module of pyvale or the `speckle` repository of the author.
- **Postponed**: a version for graphics processors (issue 9), smoothing which adapts to the strain (issue 30), and the open data of the NUMISHEET benchmark (issue 49).
- **The measured region contains the whole notch**, and the sheet has its full width at the upper and lower cut (issues 54 and 66). DIC measures some rows more than the identification uses.
- **Each simulated test has its own speckle pattern, calibration and noise**, as separate experiments would. The seeds are written down.
- **The project is public since 2026-12-26**, with the name OpenVFM. The [dataset](https://doi.org/10.5281/zenodo.25641009) is on Zenodo.

## Still open

- **Strain near edges** is the largest error. The author accepts the present accuracy for now, see [the page on this problem](open-problems/strain-near-edges.md).
- **Bending near the edges**: we do not know whether a polynomial of order 3 or 4 is closer to the truth.
- **Incremental SBVFs** depend on the settings for smoothing in time. The right setting can only be found by trying.
- **Noise with Hill48**: we observed the shift of the parameters, but we studied its cause only for the von Mises model.
- **Images from the program MatchID** give an H which is 24 MPa too low with the uniform virtual field. We do not know why.
- **Missing data after the first load step** are treated differently in different parts of the program. The fast solver leaves the point out, two of the simple versions stop with an error, and the third does not notice the gap.
- **A question to the author**: did the stress calculation of 2017 lose the plastic strain during false elastic steps?
