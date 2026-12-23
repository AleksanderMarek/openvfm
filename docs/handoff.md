# Handoff, 2026-12-23

Where the work stands, for a new session. `AGENTS.md` has the rules and facts, `docs/perf-log.md` all measurements. Delete this file once it is out of date.

## In progress

A subagent is changing the defaults, on a worktree branch: from displacements to F with the local plane fit (sigma 2.65, no filter in time), and E = 200500 MPa for `full_data`, `full_data_displacement`, `image_clean` and `image_noise1pc`. To do when it reports: rerun the tests, check that explicit old options (`--method gaussian --youngs-modulus 205000`) give the old numbers, merge, push, remove the worktree. If no such merge is in `git log`, look at `git worktree list`.

## To record after that merge

**The Hill48 fit of `data/dn45` agrees with the published one.** The data are specimen DN-45-3 of the 2020 paper (`reference/papers`). Our fit was made before we had the paper. Total sensitivity, Ludwik, MPa:

| | Y0 | K | n | s22 | s33 | s12 |
|---|---|---|---|---|---|---|
| Ours | 172.2 | 530.0 | 0.511 | 171.5 | 185.8 | 103.6 |
| Paper, Table 5 | 174.3 | 504.4 | 0.51 | 176.7 | 190.5 | 106.3 |

The paper also reports that incremental fields work badly on this test and explains why: once the whole region yields, they use little of the data. So `AGENTS.md` ("no fit is established yet") and the perf-log section "Real test at 45 degrees" ("still not established") need correcting. The starting values 164, 459, 0.43 are the dogbone test at 0 degrees.

## Decisions by the user, 2026-12-23

- Plane fit by default, filter in time off. E = 200500 for the image data.
- Stay with deep-notched specimens for now; shape and material of a third test are open.
- About 10 images before loading are standard in the user's tests, so `--unloaded` is worth using on real data.
- P is not symmetric (2019 paper, after eq. 7). `stressPullback.m` returns its transpose, so its 12 and 21 components are paired with the wrong virtual gradients. The effect on the results is very small.

## Next, in suggested order

1. Issue 18: a safer time filter and width rule for the plane fit. Needs a specimen not used for tuning.
2. Hill48 on DN-30 and DN-60, if the user has the data: predict their forces from the 45 degree fit, as in Fig. 21 of the 2020 paper.
3. Issue 8, more materials. The paper's Yld2000-2D is the natural next one; there Levenberg-Marquardt failed to find a unique minimum in MATLAB, and SQP did.
4. Issues 6 (optimisers), 7 (JAX), 11 (dashboard). Issue 9 (GPU) is postponed.

## Waiting for the user

- Download the PhD datasets from the Southampton repository (doi:10.5258/SOTON/D0878 and eprints 426382); it blocks automated access.
- DN-30 and DN-60 test data, in the form of the DN-45-3 file.
- Feedback on the map viewer: `cargo run --release --example view -- <dataset>`.

CalculiX was installed in a temporary folder and may be gone; `scripts/fe/README.md` says how to install it again.
