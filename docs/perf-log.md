# Performance log: moved

The log was split on 2026-12-24. Start with [`lessons/README.md`](lessons/README.md), one line for each lesson. The present speed is in [`speed.md`](speed.md). The full sections are in [`records`](records/README.md), with their text unchanged. Add nothing here: a new measurement goes to `docs/records`, its lesson to `docs/lessons`.

| Old section | Now in |
|---|---|
| "Performance log": first table, "Per dataset, with E = 205000", "Large deformation and parallel preparation", timings of "Sensitivity-based virtual fields" with small strain and with large deformation | [`von-mises-speed.md`](records/von-mises-speed.md) |
| Findings from the fast CPU version | [`von-mises-speed.md`](records/von-mises-speed.md#findings-from-the-fast-cpu-version) |
| Large deformation against the reference | [`solver-accuracy.md`](records/solver-accuracy.md) |
| Accuracy on the exact FE dataset | [`solver-accuracy.md`](records/solver-accuracy.md#accuracy-on-the-exact-fe-dataset) |
| Sensitivity-based virtual fields | [`sensitivity-fields.md`](records/sensitivity-fields.md) |
| Sensitivity-based virtual fields with large deformation | [`sensitivity-fields.md`](records/sensitivity-fields.md#sensitivity-based-virtual-fields-with-large-deformation) |
| Displacements from the images | [`displacements-from-images.md`](records/displacements-from-images.md) |
| Bias from smoothing, and local fits | [`smoothing-and-local-fits.md`](records/smoothing-and-local-fits.md) |
| How noise causes bias | [`noise-bias.md`](records/noise-bias.md) |
| Hill48 in the fast path | [`hill48.md`](records/hill48.md) |
| Identification from raw displacements on the command line | [`raw-displacements.md`](records/raw-displacements.md) |
| Ragged outlines: the image datasets without a trim | [`raw-displacements.md`](records/raw-displacements.md#ragged-outlines-the-image-datasets-without-a-trim) |
| Faster F and areas | [`raw-displacements.md`](records/raw-displacements.md#faster-f-and-areas) |
| Test data from CalculiX, and the linear fit on a second specimen | [`calculix-second-specimen.md`](records/calculix-second-specimen.md) |
| Local fit with and without modes in time, on both specimens | [`new-defaults.md`](records/new-defaults.md) |
| New defaults | [`new-defaults.md`](records/new-defaults.md#new-defaults) |
| Spurious elastic unloading | [`elastic-unloading.md`](records/elastic-unloading.md) |
| Yld2000-2D in the fast path | [`yld2000.md`](records/yld2000.md) |
| Images by Riley, and camera noise | [`riley-images.md`](records/riley-images.md) |
| Stereo DIC with pyvale | [`stereo-dic.md`](records/stereo-dic.md) |
| Ludwik hardening | [`ludwik-hardening.md`](records/ludwik-hardening.md) |
| The demonstrator, 2026-12-23 | [`demonstrator.md`](records/demonstrator.md) |
| Realistic images | [`realistic-images.md`](records/realistic-images.md) |
| Free edges: from displacements to F | [`free-edges.md`](records/free-edges.md) |
| The demonstrator on a Ryzen 9 7950X, 2026-12-24 | [`demonstrator.md`](records/demonstrator.md#the-demonstrator-on-a-ryzen-9-7950x-2026-12-24) |
| Bending removed | [`bending.md`](records/bending.md) |
| Rust 1.100.1 in place of 1.91.1, 2026-12-24 | [`rust-1.100.md`](records/rust-1.100.md) |
| Hill48 on ten measured DC04 tests | [`studies/dc04/log.md`](../studies/dc04/log.md) |
| DC04 again: the edge fit, and fixed fields with a known material | [`studies/dc04/log.md`](../studies/dc04/log.md) |
| Hill48 in equilibrium: FE tests of the deep-notched specimen | [`studies/anisotropy_fe/log.md`](../studies/anisotropy_fe/log.md) |
| Hill48 fitted to a Yld2000-2D material, by angle of pull | [`studies/anisotropy_fe/log.md`](../studies/anisotropy_fe/log.md) |
| Tables 2 and 3 of the 2017 paper, and why the ranking of the fields differs | [`studies/paper_2017/log.md`](../studies/paper_2017/log.md) |
