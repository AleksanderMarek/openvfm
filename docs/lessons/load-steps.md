# Whether a test has enough load steps shows only if the fit is repeated with half of them

**Lesson.** The solver takes the strain path as straight within a step, which costs little with total fields: 14 steps were at most 0.24% off, 28 steps 0.1%. The uniform field with Hill48 needed about 50 steps for 0.4%. The steps were the same size in both cases, and changed the force alike. What differs is how well the fields determine the material. **So no limit on the strain increment works**; leave out every second step, fit again and compare.

**The rule**, for uniform and total fields: there are too few steps if there are fewer than 10, or if the result changes by more than 0.35% in stress or 0.035 in r. The change is about the size of the error itself, because the error falls like 1 / N. The true error was at most twice as large. On data not used to make the rule it found all 10 tests which were more than 0.5% off, all of them Hill48 with the uniform field, with 2 false alarms in 81.

**In the program**: `--check-steps` of the command line (off by default) makes the two extra fits and prints the change of the flow curve for each half, with this rule beside it as guidance. It leaves steps out after F has been computed. It covers von Mises only; for Hill48 and Yld2000-2D use `examples/load_steps.rs`. With incremental fields it prints the numbers and says that they do not show that there are enough steps.

**Which steps.** Spread them over the test, as images at a constant rate do. Of 12 steps, 2 to 4 up to a plastic strain of 0.2% are enough. Many steps near yield and few later is the worst choice.

**More steps are not always better.** Noise which is new in every image is integrated along the path. With strong noise (68e-6 in F) its error with total fields was 0.2 to 0.7% with 28 steps and 2.0 to 2.3% with 224. A second specimen seemed to prefer many steps, but only because its smoothing error has the opposite sign. No upper limit follows from this. A warning by the rule can therefore also mean many noisy steps.

**When it does not hold**

- **Incremental fields**: the rule misses 5 of 12, and their results jump with the choice of steps.
- **Unloading or paths which turn sharply** were not tested. All tests load monotonically.
- **On the real DC04 tests the rule raises the alarm almost everywhere**: 5 of 38 sound fits pass with 24 to 47 steps, although as many steps cost 0.02% on a synthetic test. Halves move the result by up to 1.3%. With twice the steps it moves by 0.1 to 1.5%, mostly less than repeats differ, and repeats agree no better. The change depends on which image is taken, so it also measures noise and a model which does not hold. A flag there does not show that steps are missing, nor that there are enough.

**Tried and dropped**: number of steps alone, largest strain or plastic increment, increment at first yield, turning of the path, change of stress or force with half the steps. To miss no bad test, each of them had to flag about half of the good ones or more.

**Records**: [how many load steps are enough](../records/load-steps.md), [the real tests](../../studies/dc04/log.md#load-steps-of-the-real-tests), [finer steps and noise](../records/noise-bias.md#finer-load-steps-and-the-size-of-dx)
