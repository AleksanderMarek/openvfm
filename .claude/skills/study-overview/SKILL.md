---
name: study-overview
description: Make the slides and the short video which close a study. Use when a study has its results and before you report it as done, or when the author asks for a presentation or a video of a study.
---

# Show a study to the author

The author wants to grasp a study in a few minutes, and to **inspect the inputs with their own eyes** before they believe the results. Every study ends with two outputs from one storyboard:

| Output | Size | Purpose |
|---|---|---|
| `slides.pdf` | at most 10 slides | the author checks the study |
| `video.mp4` | 60 to 120 s, 1080p, 30 fps | a quick overview, which can be shared later |

Both go to `data/studies/<study>/overview/`, which is not in git. The storyboard is `studies/<study>/storyboard.md`, and the code is in `scripts/overview/`; both are committed. The next study reuses that code.

## 1. Storyboard

Judge the results first (skill `judge-results`). Then write one line of message, one figure and its source (command or file) for each slide, in this order:

1. **Question and answer**, in one or two sentences.
2. **Test setup, always**: the specimen with its dimensions, the pull and the rolling direction, the measured region, the loaded ends. For real tests also a picture of the test, if there is one.
3. **Key input data, always, one to three slides**: a picture or a map for every test which is used, never only a table. Show the strain at the last load step on the specimen, force against displacement with the chosen load steps, and the noise. Show data which were left out or look odd, and say why.
4. **Results, two to four slides**: measured or true values in the same plot as the identified ones, with the scatter of repeats. Include the result which speaks against the conclusion.
5. **What we do not trust, and what is open.**

Titles state the finding ("The force does not reveal the wrong model"), not the topic ("Force"). Text follows the skill `technical-docs`: a figure and at most about 30 words on a slide.

Done when every number has its source, and setup and inputs come before the first result.

## 2. Slides

Make the figures from the data with a script, at the size at which they are shown. Render every slide to an image and open it: labels readable, nothing cut off, units and angles named, the same colour for the same model or test everywhere.

## 3. Video

The video tells the same story with fewer numbers, and reuses the figures. Captions carry it, because most people watch without sound.

- **Remotion** for captions, plots and transitions, **PyVista** for fields on a specimen. Both render in minutes.
- **Blender Cycles only for a hero shot**, at most 5 s in the whole video. It is optional, and the rest of the video must work without it. Our first film needed about 1.5 s per frame on the RTX 4090.
- Make a low-quality version first and look at frames of every scene, also in the middle of transitions. Render in full after that.
- If a deformation is magnified, or a field is simulated, the picture says so.

Report the render time of each part, so that we learn what is affordable.

## What may be shown

`data/photos` and other unpublished pictures may appear in the slides, which stay on the author's computer; mark such a slide "not public". The video holds only material which may be shared. The author publishes, never an agent.

## Done when

Both files exist, you have opened every slide and frames of every scene, the numbers agree with the log of the study, and your report gives the two paths, the render times and what the author should look at first.
