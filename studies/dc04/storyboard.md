# Storyboard: DC04 with Hill48 and Yld2000-2D

Slides and video of issue 72. Both are made by `scripts/overview/` and lie in `data/studies/dc04/overview/`, not in git. Slide 4 shows unpublished photographs, so the slides are not public. The video has none.

Set 1 is DN-30-2, 45-3 and 60-2, set 2 DN-30-1, 45-1 and 60-1. "Held" is the fit with bulge point and 0 degree law, `bulgelaw`.

| Slide | Message | Figure | Source |
|---|---|---|---|
| 1 | Notched tests alone do not determine Yld2000-2D | r against angle | fits `yld` and `bulgelaw` of set 1 |
| 2 | A notched sheet is pulled, two cameras follow its surface | 3D model, to scale | `setup_model.py`; calibration of the session of DN-30-1; drawing of the paper |
| 3 | All ten tests show the same smooth strain field | strain along the pull at the last step, ten maps | `data/dc04_dic`; epipolar error in `NAME.json` |
| 4 | The forces of repeats agree, the images are sound | force against lengthening, two photographs (not public) | `FGlob.csv`, `Uy`, `unloaded_rms_um` |
| 5 | The surface of DC04 changes with plastic work, mostly in biaxial tension | stress ratios and r against work | `hardening.py`, `measured` |
| 6 | Bulge test and 0 degree curve bring r down, close to the 2020 paper | r and stress against angle, band from set 2 | the same fits; paper: `polar.py`; edges: `log.md`, "Strain calculation as in the paper" |
| 7 | With both held, the fit predicts the strain of notched tests best | maps of the error in width strain, RMS over the whole field | `forward.py`, `log.md`, "Forward check of set 1" |
| 8 | A wrong surface can fit the notched tests | contours of equal work, truth and fit | `hardening.py`, truth `full`, fit `yld`, exact F; position of DN-45-3 from its strain, with the held surface |
| 9 | A changing surface gives the pattern of the real tests, not the size | r at 45 degrees of three fits, for two simulated steels and DC04; the same with the late load steps only | `log.md`, "Differential hardening" and "Notched tests without their late, or without their early load steps"; `trim.py` |
| 10 | What we do not trust, and what is open | text in `scripts/overview/dc04_open.json` | `log.md` |

**The video of 2026-12-27**, `video-2026-12-27.mp4`, 114.8 s, tells the same story. `video.mp4` is the older one of 2026-12-26, from before the bulge test, and is out of date. Scenes fade through white. Numbers and maps come from `dc04.py story`, with the sources of the slide in the last column.

| Scene | Seconds | Made with | Slide |
|---|---|---|---|
| Question | 6 | Remotion | 1 |
| Setup, 3D model | 11, of which 4 of real camera motion | Blender, labels in Remotion | 2 |
| Strain and force of three real tests, deformation not magnified | 11 | PyVista, Remotion | 3, 4 |
| What the r-value is (sketch, magnified) | 7 | Remotion | |
| Notched tests only, then with bulge point and 0 degree curve | 13.3 | Remotion | 6; biaxial ratio of the fit from `polar.py` |
| Error of the width strain in DN-45-3 and DN-45-4, whole field | 11.5 | Matplotlib, Remotion | 7 |
| The surface changes with plastic work | 8.7 | Remotion | 5 |
| Notched tests see a part of the surface (simulated) | 11.7 | Remotion | 8 |
| Same pattern, not the same size (simulated and real) | 12.3 | Remotion | 9 |
| Only the late load steps count (simulated and real) | 11.3 | Remotion | 9 |
| What we learned, limits, open | 11 | Remotion | 10 |

Render times on the desktop (Ryzen 9 7950X, 8 threads): draft at half size 26 s, full size 37 s. The Blender frames were reused.

```sh
O=data/studies/dc04/overview; V=scripts/overview/video
blender --background --python scripts/overview/setup_model.py -- --out $O/setup --samples 256
blender --background --python scripts/overview/setup_model.py -- --out $O/close --samples 256 --close
uv run --project scripts/overview python scripts/overview/dc04.py data
uv run --project scripts/overview python scripts/overview/dc04.py slides
uv run --project scripts/overview python scripts/overview/dc04.py fields
uv run --project scripts/overview python scripts/overview/dc04.py story     # after data
blender --background --python scripts/overview/setup_model.py -- --out $V/public/setup --frames 120 --samples 64
(cd $V && npm ci && npx tsc --noEmit -p . && npx remotion render src/index.ts Overview out/video-2026-12-27.mp4 --concurrency=8)    # --scale=0.5 for a draft
```
