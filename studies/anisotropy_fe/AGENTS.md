# Data of this study

Read [`studies/AGENTS.md`](../AGENTS.md) first. "The user" is the author of the project. Results are in [`log.md`](log.md).

The studies `dc04` and `specimens` use these data too.

- `data/hill_dn`: the deep-notched specimen of the 2020 paper from CalculiX with a Hill48 UMAT and Ludwik hardening (the published DN-45-3 fit), pulled at 0, 30, 45, 60 and 90 degrees to the rolling direction, by `scripts/fe/hill_dn.sh`: `<pull>` has displacements, `<pull>_exact` strain, F and stress, `dic1` to `dic3` stereo DIC with realistic noise. `cargo run --release --example hill_fe -- fit total` recovers the material at every angle, DN-60 alone included, within 0.36% in stress; 30+60 with the uniform field fails (5.6%). See "Hill48 in equilibrium" in `studies/anisotropy_fe/log.md`.
- `data/yld2000_dn`: the deep-notched DC04 specimen pulled at 0, 30, 45, 60 and 90 degrees, of a **Yld2000-2D** material with the dogbone and bulge parameters of the 2020 paper, by `MATERIAL=yld2000 scripts/fe/hill_dn.sh` (`<pull>/`, `<pull>_exact/`, stereo DIC in `dic1/` to `dic3/`). `cargo run --release --example yld2000_fe -- control | fit | regions | compare` fits it.
