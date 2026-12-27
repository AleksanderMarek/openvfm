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
| 9 | A changing surface gives the pattern of the real tests, not the size | r at 45 degrees of three fits, for two simulated steels and DC04 | `log.md`, "Differential hardening" |
| 10 | What we do not trust, and what is open | text in `scripts/overview/dc04_open.json` | `log.md` |

**The video of 2026-12-26 tells the story before the bulge test and is out of date.** Its scenes:

| Scene of the video | Seconds | Made with |
|---|---|---|
| Question | 6 | Remotion |
| Setup | 11, of which 4 of real camera motion | Blender, labels in Remotion |
| Strain and force of three real tests, deformation not magnified | 11 | PyVista, Remotion |
| What the r-value is (sketch, magnified) | 7 | Remotion |
| Tensile tests, then Hill48 | 9 | Remotion |
| Yld2000-2D, its other solutions | 13 | Remotion |
| r beside the notch, without a model | 12 | Remotion |
| Unseen angle | 10 | Remotion |
| What we learned, what is open | 9 | Remotion |

```sh
O=data/studies/dc04/overview; V=scripts/overview/video
blender --background --python scripts/overview/setup_model.py -- --out $O/setup --samples 256
blender --background --python scripts/overview/setup_model.py -- --out $O/close --samples 256 --close
uv run --project scripts/overview python scripts/overview/dc04.py data
uv run --project scripts/overview python scripts/overview/dc04.py slides
uv run --project scripts/overview python scripts/overview/dc04.py fields
blender --background --python scripts/overview/setup_model.py -- --out $V/public/setup --frames 120 --samples 64
(cd $V && npm ci && npx remotion render src/index.ts Overview out/video.mp4)    # --scale=0.5 for a draft
```
