# Records

Measurements in full: tables, commands, designs and limits written beforehand. They are evidence and are not shortened or reworded later. What follows from them is in [`docs/lessons`](../lessons/README.md).

- Each file holds one or more sections of the former `docs/perf-log.md`, text unchanged, moved on 2026-12-24. "Above", "below" and section titles in quotation marks may mean a section in another file: [`docs/perf-log.md`](../perf-log.md) says where each one is now.
- A record says what was true on its date. Later records can supersede it.
- Studies of one material or paper have their own logs in [`studies`](../../studies/README.md).
- **Adding one**: a new file or a new section, with date, command, data and limits, and a line here. Correct an old record only by a dated note.

## Speed

- [`von-mises-speed.md`](von-mises-speed.md): Timings of von Mises with linear hardening, all kinds of fields, and what made it fast
- [`rust-1.100.md`](rust-1.100.md): Old and new compiler and packages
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
- [`smoothing-and-local-fits.md`](smoothing-and-local-fits.md): Bias from edges, width, order, modes in time, unloaded images
- [`calculix-second-specimen.md`](calculix-second-specimen.md): CalculiX against Abaqus, a second specimen, the width rule on it
- [`fe-convergence.md`](fe-convergence.md): Mesh, integration and increments at tight notches, against the scatter between meshes and errors of preprocessing
- [`new-defaults.md`](new-defaults.md): Both specimens side by side, and the results with the present defaults
- [`free-edges.md`](free-edges.md): Protocol and comparison of `--method quadratic`
- [`edges-by-kind.md`](edges-by-kind.md): `--method by-edge`, `--ends`, corners of notches and loaded ends, true cell areas
- [`linear-or-quadratic.md`](linear-or-quadratic.md): Linear strain fit against quadratic near edges on 28 sets, and why linear stays the default
- [`bending.md`](bending.md): Bending removed by W, on DC04 tests and flat sheets

## Noise

- [`noise-bias.md`](noise-bias.md): Where the bias from noise comes from, load steps, dX
- [`elastic-unloading.md`](elastic-unloading.md): The options of `--unloading`

## Images and the whole chain

- [`displacements-from-images.md`](displacements-from-images.md): DIC by pyvale and MatchID, E of the FE model, noise of the images
- [`riley-images.md`](riley-images.md): Rendered images and camera noise
- [`stereo-dic.md`](stereo-dic.md): Known motions, calibration, the FE specimen
- [`realistic-images.md`](realistic-images.md): Real and virtual images, and the demonstrator with them
- [`demonstrator.md`](demonstrator.md): The whole chain on two machines
