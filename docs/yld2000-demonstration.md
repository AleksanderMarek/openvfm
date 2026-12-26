# An anisotropic material from three notched tests

This page shows what the program can do with a complex material model. It fits the 10 parameters of the yield criterion Yld2000-2D to three tests with realistic noise, and compares the result with the truth. You can repeat it in a few minutes.

## The question

Rolled metal sheet is anisotropic: its strength and its deformation depend on the angle between the load and the rolling direction. Two quantities describe this. The **yield stress** says when plastic deformation begins. The **r-value** compares how much a strip becomes narrower with how much it becomes thinner.

These quantities usually come from many simple tests, each at another angle. Here we ask whether three tests on notched specimens can give them all.

## What we did

The tests are simulated, because only then do we know the true material:

1. **A finite element model** pulled a sheet with two round notches at 30, 45 and 60 degrees to the rolling direction. The material followed Yld2000-2D, with parameters from the paper of 2020 on the steel DC04.
2. **Simulated cameras** took images of the deformed sheets, with the noise of a real camera. Each test has its own speckle pattern and its own noise.
3. **Digital image correlation (DIC)** measured the displacements in these images, and a linear strain fit calculated the deformation gradient F.
4. **The program** received F and the force of all three tests. It fitted them together, with sensitivity-based virtual fields (SBVFs), which give more weight to points whose stress reacts to the parameters.

The program did not know the true material. We started it from six different first guesses.

## Run it

```sh
python3 scripts/dataset/download.py
cargo run --release -- data/vfm_dataset_1.0/yld2000 --yield yld2000 --hardening ludwik --fields total
```

The first command downloads about 200 MB from [Zenodo](https://doi.org/10.5281/zenodo.25641009). The second one prints the yield stress and the r-value for every 15 degrees. Compare these and not the parameters, because different sets of parameters can describe the same material.

## What we found

![Left: map of the strain between the notches. Middle: yield stress against angle. Right: r-value against angle. The fit with Yld2000-2D follows the truth in both, and the fit with Hill48 has r-values which are far too low.](figures/yld2000-demonstration.png)

*Left: the measured strain F22 − 1 in the test at 45 degrees, at the last load step. Middle and right: the true material (black line) and the materials which the program found (points).*

**All six first guesses led to the same material.** This table compares it with the truth:

| Angle to the rolling direction | Yield stress, found | Yield stress, true | r-value, found | r-value, true |
|---|---|---|---|---|
| 0° | 195.8 MPa | 195.7 MPa | 1.84 | 1.91 |
| 45° | 203.5 MPa | 204.1 MPa | 1.37 | 1.35 |
| 90° | 197.7 MPa | 198.6 MPa | 2.04 | 2.05 |
| Equal tension in both directions | 221.4 MPa | 223.1 MPa | | |

The yield stresses are for a plastic strain of 0.2%. They are correct within 0.5% in tension and 0.8% under equal tension in both directions. No test loaded the sheet at 0 or 90 degrees, so these two rows are predictions for other tests.

**The r-value at 0 degrees is too low, and we know the main reason.** Each strain value is an average over neighbouring points, which flattens the peaks of the strain near the notches. We repeated the fit with exact values of F from the finite element model, and it gave 1.90. With exact displacements at the points of the DIC and the same strain fit, it gave 1.85. The noise is therefore not the main cause. The calculation of strain near edges is an [open problem](open-problems/strain-near-edges.md).

### Twice the noise changes little

The displacements in these tests have a noise of about 0.01 pixels, as in a very good experiment. Real tests often have more. We therefore doubled the noise of the cameras, which gave about 0.02 pixels, and repeated the images, the DIC and the fit with five sets of random noise. In all five, the yield stress was correct within 0.9% and the r-value within 0.08 at every angle. The stress under equal tension in both directions was up to 1.1% too low ([record](agents/records/doubled-noise.md)).

### One test is not enough

We also fitted the test at 45 degrees alone. All six first guesses led to the same place, but none met the criterion for convergence within 500 evaluations. The yield stress was up to 1.4% wrong, and the r-value at 0 degrees was 1.76.

### A wrong model can look right

We then fitted Hill48, a simpler and very common yield criterion, to the same three tests. The material does not follow Hill48, so no set of parameters can be correct.

All six first guesses agreed again, and the calculated force differed from the measured one by less than 1%. The r-values, however, were only 1.1 to 1.3, where the truth is 1.35 to 2.05. **Agreement between first guesses and a good fit of the force do not show that the model is correct.** To judge a model, compare its predictions with tests which were not used in the fit.

## How long it takes

One fit from one first guess takes 1.4 s on a desktop computer with 16 cores, and 16 s with a single thread ([hardware and details](speed.md#three-anisotropic-tests-with-noise)).

In 2019, a MATLAB program with SBVFs needed 278 hours for a fit of Yld2000-2D, and 26 hours with a better optimiser ([Marek et al. 2019](https://doi.org/10.1007/s12289-018-1428-1)). This is not a comparison of like with like:

| | 2019 | Here |
|---|---|---|
| Data | one test, exact values from the finite element model | three tests, with noise |
| Points × load steps | 20024 × 27 | 3 × 26347 × 50 |
| Program | MATLAB, stress calculation translated to C | Rust |
| Computer | Intel Core i5, 3.2 GHz | Ryzen 9 7950X |

The numbers show what has become practical: a fit which once needed days can now be repeated from many first guesses while you wait.

## What this does not show

- **Real tests are harder.** Here the material follows the model exactly, and the sheet is flat. No real material does this. With real tests on DC04, tests at different angles gave different parameters ([study](../studies/dc04/README.md)).
- **It is one material and one specimen.** Another choice would give other errors.

To repeat the images and the DIC with other noise, download the part `fe_models` and use the `settings.toml` of the dataset ([README of the dataset](../scripts/dataset/dataset.md)). To see how the whole chain works, from the finite element model to the result, read [One test through the whole chain](demonstrator.md). It uses the von Mises test of the same dataset.
