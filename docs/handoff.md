# Handoff, 2026-12-23

Where the work stands, for a new session. `AGENTS.md` has the rules and facts, `docs/perf-log.md` all measurements, `docs/adr` the decisions on architecture. Update or delete this file once it is out of date.

## State

Everything is merged and pushed. Added on 2026-12-23, each with a section in the perf-log:

- Local plane fit as default from displacements to F; E = 200500 MPa for the image datasets.
- Treatment of spurious elastic unloading (`--unloading`), off by default, for all materials.
- Table 3 of the 2017 paper. It is reproduced only if an elastic step resets the plastic strain, a likely fault of the 2017 code. The scale of the residuals decides whether incremental fields beat the uniform one; total fields hardly depend on it.
- Yld2000-2D in the fast path. Total fields recover the material from exact data. The real 45 degree test does not determine it.
- Speckle images of FE models by pyvale's Riley, with camera noise, through DIC to Y0 and H (`scripts/dic`). The images add no measurable error on the notched specimen. The noise values are assumed. Images and results are in `data/riley_*` and `data/hole_notches_*`.
- `docs/literature`, with a first note on FEMU against VFM.

Known weak spots:

- On `fe_hole_notches`, Y0 is 3% low even with exact displacements: the plane fit (sigma 2.65) is too wide for tight notches. The width rule suggests 2.0 for every dataset. Issue 18.
- `cargo clippy --all-targets -- -D warnings` fails on two older lints in `src/constitutive/vm_plasticity.rs`.

## Decisions by the user

- Total fields are preferred to incremental ones.
- E and nu are identified separately, never in the plastic optimisation loop.
- pyvale is a core dependency for images and DIC (ADR 0001); patterns come from the user's `speckle`, which the user reviews on their own: do not work in that repository.
- Noise studies put noise on the grey levels of images, depending on grey level and new in every image, and go through the whole chain. White noise on strain is for comparison with papers only.
- Deep-notched specimens for now; about 10 images before loading are standard.
- The whole platform is private for now, to be released later (issue 24 has the checklist).

## Next, in suggested order

1. Identifiability of a material from a test, epic 26: literature, then stress states and normals of the present tests. Ask the user before starting.
2. `docs/conventions.md`, issue 23.
3. Architecture of the full chain with the user, issue 24. CAD kernel for specimen shapes, issue 25.
4. A safer time filter and width rule, issue 18. `riley_noise1..3` are new data to test it on.
5. Hill48 and Yld2000-2D on DN-30 and DN-60, if the user finds the data.
6. JAX for new materials, tested against Yld2000-2D (issue 7); optimisers (6); more materials (8); dashboard (11). GPU (9) is postponed.

## Waiting for the user

- The experimental data, above all DN-30 and DN-60. The Southampton copies (doi:10.5258/SOTON/D0878) are on request only.
- Keep the treatment of elastic unloading off by default? (Recommended.)
- Whether they remember the 2017 stress update losing plastic strain.
- Static images from a real camera at a few light levels, to replace the assumed noise values.
- Feedback on the map viewer: `cargo run --release --example view -- <dataset>`.

CalculiX was installed in a temporary folder and may be gone; `scripts/fe/README.md` says how to install it again.
