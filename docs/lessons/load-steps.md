# To see whether a test has enough load steps, repeat the identification with half of them

**In short.** The solver assumes that the strain changes along a straight line between two images. If there are too few load steps, this causes an error. The size of the steps does not show how large the error is. The method which works is to leave out every second load step, identify again and compare. Too many load steps are not good either, because the strain increments become small compared with the noise.

## The question

A load step is one image with its force. A test has perhaps 20 to 50 of them. We wanted a simple rule which tells before the analysis whether this is enough, for example a largest allowed strain increment.

## What we did

We simulated tests with up to 224 load steps and identified the parameters. Then we left out more and more load steps and observed how the result changed. We used exact strain, so noise played no role in this part.

## What we found

**No rule for the size of the steps works.** With sensitivity-based virtual fields (SBVFs), which give more weight to points whose stress reacts to the parameters, 14 load steps were enough. The error was at most 0.24%. The uniform virtual field, which counts every point in proportion to its volume, needed about 50 load steps with the anisotropic Hill48 model. The steps had the same size in both cases. The difference is how well the virtual fields determine the material.

**A repetition with half of the steps works.** The result changes by about as much as the error itself. In our tests, the true error was at most twice this change. We therefore use the following rule. There may be too few load steps if one of these is true:

- The test has fewer than 10 load steps.
- The stress of the flow curve changes by more than 0.35% when every second load step is left out.
- For an anisotropic material, an r-value changes by more than 0.035.

We tested the rule on simulated tests which we had not used to make it. It found all 10 results with an error above 0.5%, and gave 2 false alarms for 81 good results. All 10 were of the same kind: Hill48 with the uniform virtual field.

**The load steps should be spread over the whole test.** A few steps near the start of yielding are enough. Of 12 load steps, 2 to 4 should lie below a plastic strain of 0.2%. Many steps near yielding and few later was the worst choice. Images at a constant rate give a good distribution without further effort.

## More load steps also mean more noise

With perfect data, more load steps are better. With measured data, there is a second effect which acts in the opposite direction.

The solver calculates the stress from strain increments, the changes of the strain between two load steps. The strain increment is therefore the signal. If the same test is divided into twice as many load steps, each increment is half as large. The noise in the increment does not become smaller, because it comes from the two images and not from the time between them. The signal-to-noise ratio of each increment is therefore halved.

This noise does not average out completely. A plastic material remembers its strain path, and the noise makes this path longer than it really was. The error is therefore a bias: it moves the parameters in one direction.

The [paper of 2019](https://doi.org/10.1007/s12289-018-1428-1) passed only some of the load steps to the identification. The main reason was the calculation time, but the paper also names this second effect: larger strain increments reduce the influence of the noise.

Two simulations show the size of the effect:

- **Von Mises with linear hardening and the uniform virtual field.** We added noise of 20 microstrain, new in every load step, to a strain history without other errors. The hardening modulus H was 0.26% too low with 50 load steps, 0.70% with 250 and 1.03% with 500.
- **The [first demonstrator](README.md#words-which-appear-on-many-pages) with stronger noise and SBVFs.** Noise added an error of at most 0.7% to the flow curve with 28 load steps, and about 2% with 224.

For comparison, the error from too few load steps can be small. In a test with von Mises, Ludwik hardening and exact strain, the flow curve had an RMS error of 0.03% with 50 load steps and 0.06% with 25. For such a test, noise is the more important reason to choose.

**Only noise which changes between the images counts.** An error which is the same in all images cancels in the increment. In the first simulation, noise which stayed constant gave about the same error with 50, 250 and 500 load steps.

We do not give an upper limit. The errors of noise and smoothing partly cancel, and the balance depends on the specimen. On a second specimen with tight notches, 192 load steps were not worse than 12, although we had expected it.

## How to use it

The option `--check-steps` makes the two extra identifications, one for each half of the load steps. It prints how much the result changes, and the limits of the rule beside it. It is off by default, by decision of the author. The limits are guidance and not a test which is passed or failed.

## When it does not hold

- **Real tests give an alarm almost always.** Of 38 plausible identifications of the DC04 tests, only 5 stayed below the limits. Tests with as many load steps were accurate in our simulations. With twice as many load steps, repeated tests did not agree better. Noise and a wrong material model also change the result when steps are left out. An alarm therefore does not prove that steps are missing, but it also does not show that there are enough.
- **Incremental SBVFs**, which use only the change of the sensitivity in each load step. The rule missed 5 of 12 inaccurate results.
- **Unloading and sharp turns of the strain path** were not tested.

## What we tried and dropped

We looked for a limit on a single quantity, without a repeated identification:

- the number of load steps
- the largest strain increment, plastic increment, or increment at first yield
- the turning of the strain path
- the change of the stress or of the force when every second step is left out

To find every inaccurate test, each of these would have raised a false alarm for about half of the good tests or more.

**Records**: [how many load steps are enough](../agents/records/load-steps.md), [the real tests](../../studies/dc04/log.md#load-steps-of-the-real-tests), [finer steps and noise](../agents/records/noise-bias.md#finer-load-steps-and-the-size-of-dx)
