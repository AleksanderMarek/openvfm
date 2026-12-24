# Handoff, 2026-12-23

Where the work stands, for a new session. `AGENTS.md` has the rules and facts, `docs/lessons` what we learned, `docs/records` all measurements, `docs/adr` the decisions on architecture. Update or delete this file once it is out of date.

## State

Everything is merged and pushed. Added on 2026-12-23, each with a section in `docs/records` or `studies`:

- Local plane fit as default from displacements to F; E = 200500 MPa for the image datasets.
- Treatment of spurious elastic unloading (`--unloading`), off by default, for all materials.
- Table 3 of the 2017 paper. It is reproduced only if an elastic step resets the plastic strain, a likely fault of the 2017 code. The scale of the residuals decides whether incremental fields beat the uniform one; total fields hardly depend on it.
- Yld2000-2D in the fast path. Total fields recover the material from exact data. The real 45 degree test does not determine it.
- Speckle images of FE models by pyvale's Riley, with camera noise, through DIC to Y0 and H (`scripts/dic`). The images add no measurable error on the notched specimen. The noise values are assumed. Images and results are in `data/riley_*` and `data/hole_notches_*`.
- `docs/literature`, with a first note on FEMU against VFM.
- `docs/conventions.md`, pinned by `tests/conventions.rs` (issue 23), and setup instructions with a CalculiX installer in the README.
- Stereo DIC by pyvale, from images to Y0 and H (part of issue 29).
- Von Mises with Ludwik or Swift hardening in the solver and on the command line, Ludwik in the FE scripts (part of issue 29).
- **The demonstrator** (issue 29): `docs/demonstrator.md`, made by `scripts/demonstrator/run.py`, 10 minutes, or 2.5 with `--quick`. With camera noise the flow curve is within 0.7% (total fields) and 1.3% (uniform); 21 of 24 tolerances met. Results are in `data/demonstrator`.

Known weak spots:

- **The default plane fit is the largest error of the chain**: in the demonstrator the uniform field misses its tolerance even with exact displacements (1.63% against 1%), from strain within about 1 mm of the outline. Exact F gives 0.1%.
- A small residual of the uniform field does not show a wrong formulation: small strain leaves 5.1 N against 4.3 N, with a curve 9% off.
- On `fe_hole_notches`, Y0 is 3% low even with exact displacements: the plane fit (sigma 2.65) is too wide for tight notches. The width rule suggests 2.0 for every dataset. Issues 27 and 18.
- Without `data/`, 68 tests fail instead of being skipped. Issue 33.
- A NaN after step 0 is treated in three ways: the fast path drops the point, scalar Hill48 and Yld2000-2D stop there, scalar von Mises checks only step 0.

## Decisions by the user

- **Trust first**: the end-to-end demonstrator (issue 29) comes before identifiability (26). Von Mises with Ludwik hardening, plane stress FE, stereo DIC, camera noise of the Manta.
- Tests at several angles are made synthetically (28). DN-30 is material angle 60 in the code, DN-60 is 30.
- No scheduled test runs. Unit test data in git stay very small, full datasets stay local (33, 34).
- No work on the VFM module of pyvale.
- Total fields are preferred to incremental ones.
- E and nu are identified separately, never in the plastic optimisation loop.
- pyvale is a core dependency for images and DIC (ADR 0001); patterns come from the user's `speckle`, which the user reviews on their own: do not work in that repository.
- Noise studies put noise on the grey levels of images, depending on grey level and new in every image, and go through the whole chain. White noise on strain is for comparison with papers only.
- Deep-notched specimens for now; about 10 images before loading are standard.
- The whole platform is private for now, to be released later (issue 24 has the checklist).

## Next, in suggested order

1. The user reads the demonstrator and decides what is still missing for trust.
2. Tests on a fresh clone (33), CI (34), update of Rust to 1.100 (35).
3. Python bindings (32), which the studies below can use.
4. How to choose smoothing (27), then the width rule (18) and a kernel which adapts to the field (30).
5. Synthetic Hill48 tests at several angles (28), then identifiability (26).
6. With the user: architecture of the full chain (24). Later: JAX (7), optimisers (6), more materials (8), dashboard (11), CAD kernel (25), maps of image quality (31). GPU (9) is postponed.

## Waiting for the user

- Their judgement of `docs/demonstrator.md`.
- Measured DN-30 and DN-60, if they turn up: no longer needed to go on. The Southampton copies (doi:10.5258/SOTON/D0878) are on request only.
- Keep the treatment of elastic unloading off by default? (Recommended.)
- Whether they remember the 2017 stress update losing plastic strain.
- Feedback on the map viewer: `cargo run --release --example view -- <dataset>`.

CalculiX is in `$HOME/.local/share/vfm-fe`, by `scripts/fe/install_ccx.sh`.
