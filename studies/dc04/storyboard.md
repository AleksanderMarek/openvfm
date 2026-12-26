# Storyboard: DC04 with Hill48 and Yld2000-2D

Slides and video of issue 72. Both are made by `scripts/overview/` and lie in `data/studies/dc04/overview/`, not in git. Slide 4 shows unpublished photographs, so the slides are not public. The video has none.

All numbers of fits come from `studies/dc04/report.py`, table `real`, rows `hill half all` and `yld half all`, unless named otherwise.

| Slide | Message | Figure | Source |
|---|---|---|---|
| 1 | Yld2000-2D comes closer to DC04 than Hill48, but its r-value at 45 degrees is too high | r against angle | `report.py` |
| 2 | A notched sheet is pulled, two cameras follow its surface | 3D model, to scale | `setup_model.py`; calibration of the session of DN-30-1, 11.55 degrees and 663 mm; drawing of the paper |
| 3 | All ten tests show the same smooth strain field | strain along the pull at the last step, ten maps | `data/dc04_dic`; epipolar error in `NAME.json` |
| 4 | The forces of repeats agree, the images are sound | force against lengthening, two photographs (not public) | `FGlob.csv`, `Uy`, `unloaded_rms_um` |
| 5 | In three tests of one day, the rolling direction leans the other way | part of the strain which changes sign | `lean.py`, `protocol.md`, change 2 |
| 6 | Yld2000-2D finds the peak of the stress, but its r at 45 degrees is too high | r and stress against angle, bands from `set1` and `set2`, dashed: rows `yld second ...` | `report.py` |
| 7 | On a simulated Yld2000-2D steel, the same method finds the true curves | the same two plots | `report.py`, `sim1` to `sim3`, `30+45+60` |
| 8 | Yld2000-2D is worse than Hill48 for tests which it has not seen | force error of the left-out angle, bulge test | `report.py`, groups of two angles |
| 9 | The high r-value is already in the strain | r read beside the notch | `notch_ratio.py` |
| 10 | What we do not trust, and what is open | text in `scripts/overview/dc04_open.json` | `log.md` |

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
