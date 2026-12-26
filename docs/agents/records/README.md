# Records

> For agents. People: see the [lessons](../../lessons/README.md) and the [history](../../history.md).

The evidence behind the [lessons](../../lessons/README.md): what was measured, with command, data, date and limits. How the work went is in [`history.md`](../../history.md).

- **The records were condensed on 2026-12-25**, at the user's request. Kept: numbers which support a present conclusion, criteria set beforehand with their outcome, misses, and rejected options with the reason. Left out: superseded tables, intermediate values and repaired faults. The full texts are in commit `514535c`: `git show 514535c:docs/records/<file>`.
- A record says what was true on its date.
- Studies of one material or paper have their own logs in [`studies`](../../../studies/README.md).
- **Adding one**: a new section or file, with date, command, data and limits, and a line here. Write the outcome first.
- **Once a question is settled, condense its record** to the evidence for the outcome, and name the last commit with the full text. Never drop a miss or a rejected option, and do not make a result look better. Only the story goes to `history.md`.

## Speed

- [`readme-tables.md`](readme-tables.md): Times against MATLAB, and errors with the default settings, moved from the README
- [`von-mises-speed.md`](von-mises-speed.md): Timings of von Mises with linear hardening, all kinds of fields, what made it fast, Rust 1.100.1 against 1.91.1
- [`python-bindings.md`](python-bindings.md): The package for Python: same parameters as the command line, time added

## Accuracy, fields and materials

- [`solver-accuracy.md`](solver-accuracy.md): Large deformation and stress against the reference and FE
- [`sensitivity-fields.md`](sensitivity-fields.md): Parameters found, dX, transposed stress in MATLAB, which E fits
- [`ludwik-hardening.md`](ludwik-hardening.md): Von Mises with Ludwik and Swift: speed, accuracy, what one test determines
- [`load-steps.md`](load-steps.md): Fits with fewer load steps, which steps matter, and a rule for too few
- [`voce-hardening.md`](voce-hardening.md): Voce for von Mises, Hill48 and Yld2000-2D: speed, accuracy, recovery, what one test determines
- [`hill48.md`](hill48.md): Speed, accuracy, synthetic tests, one real test
- [`yld2000.md`](yld2000.md): Speed, accuracy, synthetic tests, one real test

## From displacements to strain

- [`raw-displacements.md`](raw-displacements.md): Command line, ragged outlines, faster F and areas
- [`smoothing-and-local-fits.md`](smoothing-and-local-fits.md): Bias from edges, width, order, modes in time, unloaded images, and the results with the present defaults
- [`calculix-second-specimen.md`](calculix-second-specimen.md): CalculiX against Abaqus, a second specimen, the width rule on it
- [`fe-convergence.md`](fe-convergence.md): Mesh, integration and increments at tight notches, against the scatter between meshes and errors of preprocessing
- [`free-edges.md`](free-edges.md): Protocol and comparison of `--method quadratic`
- [`edges-by-kind.md`](edges-by-kind.md): `--method by-edge`, `--ends`, corners of notches and loaded ends, true cell areas
- [`linear-or-quadratic.md`](linear-or-quadratic.md): Linear strain fit against quadratic near edges on 28 sets, and why linear stays the default
- [`bending.md`](bending.md): Bending removed by W, on DC04 tests and flat sheets

## Noise

- [`noise-bias.md`](noise-bias.md): Where the bias from noise comes from, load steps, dX
- [`doubled-noise.md`](doubled-noise.md): Three Yld2000-2D tests with 0.02 pixels of DIC noise, against vibration and the strain fit
- [`elastic-unloading.md`](elastic-unloading.md): The options of `--unloading`

## Images and the whole chain

- [`displacements-from-images.md`](displacements-from-images.md): DIC by pyvale and MatchID, E of the FE model, noise of the images
- [`riley-images.md`](riley-images.md): Rendered images and camera noise
- [`stereo-dic.md`](stereo-dic.md): Known motions, calibration, the FE specimen
- [`realistic-images.md`](realistic-images.md): Real and virtual images, and the demonstrator with them
- [`demonstrator.md`](demonstrator.md): Runs of the whole chain, what changed between them, times on two machines
