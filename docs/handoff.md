# Handoff, 2026-12-23

Where the work stands, for a new session. `AGENTS.md` has the rules and facts, `docs/perf-log.md` all measurements. Delete this file once it is out of date.

## State

Everything is merged and pushed, and nothing is running. Last changes, all on 2026-12-23:

- From displacements to F, the default is the local plane fit (sigma 2.65, no filter in time), and the image datasets use E = 200500 MPa. Results are in `docs/perf-log.md`, "New defaults", with the options that reproduce older tables.
- The Hill48 fit of `data/dn45` agrees with the published one within 5.1% (perf-log, "Real test at 45 degrees").

Known weak spots of the new default:

- On `fe_hole_notches`, Y0 is 3% low even with exact displacements: sigma 2.65 is too wide for its tight notches.
- The width rule suggests its minimum, 2.0, on all four displacement datasets, while 2.65 is used. It only sees noise which changes between load steps. Part of issue 18.
- `cargo clippy --all-targets -- -D warnings` fails on two older lints in `src/constitutive/vm_plasticity.rs`.

## Decisions by the user, 2026-12-23

- Plane fit by default, filter in time off. E = 200500 for the image data.
- Stay with deep-notched specimens for now; shape and material of a third test are open.
- About 10 images before loading are standard in the user's tests, so `--unloaded` is worth using on real data.
- P is not symmetric (2019 paper, after eq. 7). `stressPullback.m` returns its transpose, so its 12 and 21 components are paired with the wrong virtual gradients. The effect on the results is very small.

## Next, in suggested order

1. Issue 18: a safer time filter and width rule for the plane fit. Needs a specimen not used for tuning.
2. Hill48 on DN-30 and DN-60, if the user has the data: predict their forces from the 45 degree fit, as in Fig. 21 of the 2020 paper.
3. Issue 8, more materials. The paper's Yld2000-2D is the natural next one; there Levenberg-Marquardt failed to find a unique minimum in MATLAB, and SQP did.
4. Issues 6 (optimisers), 7 (JAX), 11 (dashboard), and synthetic images with the user's speckle library (Blender), which needs a clean-up first. Issue 9 (GPU) is postponed.
5. Open question: with noisy strain and von Mises, our incremental fields do worse than the uniform field (perf-log, "How noise causes bias"), while Table 3 of the 2017 paper has them better. Total fields do better than uniform here. Rebuilding the paper's test would settle it.

## Waiting for the user

- The experimental data, including DN-30 and DN-60, which the user may have on a drive. The Southampton copies (doi:10.5258/SOTON/D0878) are on request only.
- Feedback on the map viewer: `cargo run --release --example view -- <dataset>`.

CalculiX was installed in a temporary folder and may be gone; `scripts/fe/README.md` says how to install it again.
