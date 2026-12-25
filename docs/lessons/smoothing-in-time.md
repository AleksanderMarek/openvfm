# Filtering in time helps some fields and breaks others, so it is off by default

**Lesson.** `--modes auto` keeps the strongest modes of F in time. On the first specimen it helps incremental fields, whose H goes from 1494 to 1545 (truth 1600), and the uniform field a little. On the second it breaks incremental fields: H goes from 1728 to 2153. It keeps 8 or 9 modes there, and modes 8 to 12 lie below the noise but matter. If you use it, repeat the fit with `--modes 12` and more. A large change is the warning, and needs no truth.

**When it holds**

- The loss is one of signal: cutting the exact history of the second specimen to 8 modes already adds 150 MPa to incremental H. The likely reason is that these modes carry the onset of yielding.
- Uniform and total fields hardly depend on the number of modes. Against all modes, the automatic choice still made them worse on the second specimen (uniform Y0 207.6 to 204.6, truth 210).
- It removes only noise which changes between steps: 65e-6 falls to 24e-6 at sigma 2.7. Noise of the reference image stays. On images whose noise is the same in every step it does nothing.
- The automatic choice refuses fewer than 20 steps.
- **Averaging neighbouring steps is worse for incremental fields**, even without noise: H = 1894 against 1612 without it.

**Limits**: both specimens have been seen, so a new choice needs a third one as a test. 12 modes were found knowing the truth.

**Records**: [modes in time](../agents/records/smoothing-and-local-fits.md#modes-in-time), [second specimen](../agents/records/calculix-second-specimen.md#does-the-linear-fit-with-its-width-rule-carry-over), [both specimens](../agents/records/smoothing-and-local-fits.md#new-defaults), [smoothing over time](../agents/records/noise-bias.md)
