# The iDICs Good Practices Guide for DIC, edition 2

International Digital Image Correlation Society; Jones and Iadicola (eds.), October 2025. *A Good Practices Guide for Digital Image Correlation, Edition 2.* Read: chapters 1 to 7 and Appendices A and C, except parts of the practical advice on mounting, lights and paint. Not read: Appendix B (optics) and D (global DIC). Pages are those printed in the guide; the PDF page is 18 higher.

In this note "the guide" is this document, and *inference* marks what we conclude ourselves. The comparison with this project is of 2026-12-24, commit 30cc8e1. Later changes are not in it.

## What it covers

- Planar specimens of 50 mm to 1 m, quasi-static tests, strain of 0.05 to 60%, machine vision cameras, 2D and stereo DIC (sec. 1.3, p. 5-6). *Our regions of about 20 mm are below that size.*
- Design of the measurement, preparation and calibration, correlation, strain, uncertainty, and what to report.
- **Not material identification**, which it names as out of scope (sec. 1.2, p. 5). It judges strain; we judge flow curves.
- It is a guide, not a standard (p. 5). Its recommendations describe the ideal (p. vii).

## What it means for us

- **Choosing the strain fit on simulated data of the experiment fits the guide.** Details [below](#choosing-the-strain-fit).
- **Our default strain gauge is 149 pixels or 3.0 mm wide**, equal to about 2.1 mm with uniform weights. That is as large as the tight notch radii (1.5 to 3 mm) where Y0 comes out 3% low.
- **We measure most of what it asks for, and report little of it in one place.** The program knows the strain window but not the subset or the pixel size, so it cannot print the gauge.
- **Two real tests fail its check of the calibration** (epipolar error 4.7 and 4.8 pixels).

## Terms

Use these in the sense of the guide (glossary, sec. 7.3, p. 100-112):

| Term | Meaning in the guide | Our words today |
|---|---|---|
| Subset, subset size (p. 110) | Part of the image which gives one data point; its length in pixels | the same |
| Step size (p. 110) | Distance between data points, in pixels | also "pitch", "spacing", "points 8 pixels apart". **"Step" alone means load step here**, so write "step size of DIC" |
| Data point (p. 101) | Where DIC reports a result | "point", "grid point" |
| Strain window, window size (p. 112) | Data points used for the strain at one point; size in data points along one side | "window", "width". `--smoothing` is the **sigma of the weights, not the size**: 2.65 means 17 points |
| Strain shape function (p. 109) | Function fitted to the displacements in the strain window; strain is its derivative | "plane", "local linear fit", "quadratic". Say **linear or quadratic strain shape function** at first use |
| Subset shape function (p. 110) | Displacement inside a subset. Not the same as the above | "quadratic" in DIC settings: always say which of the two |
| Strain weighting function (p. 112) | Weights of the data points in the strain window, uniform or Gaussian | "Gaussian weights" |
| Filter, filter window (p. 101, 112) | Smoothing of DIC results as a step of its own, in space or time | `--method gaussian` is a filter of displacements followed by differences; `--modes` filters in time |
| Virtual strain gauge, VSG (p. 111) | Region of the image which affects the strain at one point | no word for it |
| VSG size (Eqn. 7.3, p. 111) | (window size - 1) x step size + subset size, in pixels | not computed |
| Spatial resolution (p. 108) | Smallest distance between two features which can be told apart. Related to the VSG size, not equal to it (p. 82) | rarely used |
| Noise floor, or resolution of a quantity (p. 109) | Value below which a result cannot be told from noise, usually a **multiple** of the standard deviation | we give one standard deviation (RMS); say so |
| Variance error, bias (sec. 5.4.1, p. 82) | Random scatter about the truth; offset of the mean from it | "noise"; "smoothing error", "bias" |
| Matching criterion (p. 106) | What the correlation minimises, for example ZNSSD | "correlation criterion" |
| Static images (sec. 3.3.1.3, p. 66) | Images of the unloaded specimen at rest | "unloaded images", `--unloaded` |
| Pattern feature size (p. 106) | Diameter of light and dark features, in pixels | "speckle size", which we define as half the wavelength |
| Image scale (p. 105) | Pixels per mm | we give the inverse, mm per pixel |
| Field of view, stand-off distance (p. 103, 110) | Region seen; distance from lens to specimen | the same, "distance" |
| Calibration score (p. 101) | Residual of the bundle adjustment | "RMS error of reprojection" |
| Epipolar error (p. 103) | Distance of a matched point from its epipolar line, pixels | the same |

## Size of our virtual strain gauge

The default strain fit has Gaussian weights of sigma 2.65 data points, cut at `ceil(3 sigma)` = 8 points on each side (`src/strain/local_fit.rs`), so the window has **17 points**. Eqn. 7.3 counts all points, however small their weight. The guide accepts other estimates where they suit the method better (p. 97, note 2). So we give two numbers:

- **Full support**: the 17 points. This is the number to report as VSG size by Eqn. 7.3, with sigma beside it.
- **Equivalent window**: the uniformly weighted linear fit which does the same. It has 11.0 points (4.1 sigma) for equal noise of strain, and 11.6 points (4.4 sigma) for equal bias along the derivative. Without the cut and for fine points these are 4.2 and 4.5 sigma. (*Our calculation*, from the weights.) Compare this one with a window size in software with uniform weights.

"Demonstrator" on this page is the first one, a specimen 24 mm wide ([record](../agents/records/demonstrator.md)).

| Data | Subset, step size, pixels | mm per pixel | Full support, 17 points | Equivalent, 11 to 12 points |
|---|---|---|---|---|
| Demonstrator | 21, 8 | 0.02027 | **149 px, 3.02 mm** | 101 to 109 px, 2.0 to 2.2 mm |
| `image_clean`, `full_data_displacement` | 21, 8 | 0.02023 | **149 px, 3.01 mm** | 101 to 109 px, 2.0 to 2.2 mm |
| DC04, raw displacements | 21, 7 | 0.0200 | **133 px, 2.7 mm** | 91 to 98 px, 1.8 to 2.0 mm |
| DC04, DN-45-4 | 25, 7 | 0.0202 | **137 px, 2.8 mm** | 95 to 102 px, 1.9 to 2.1 mm |
| DC04, the author's prepared files | 21, 7 | 0.0200 | 119 px, 2.4 mm | not calculated |

- **DC04**: subset and step size are those of the MatchID job files and of Table 9 of the 2020 paper. One job file, of DN-30-1, has a step size of 10, which does not fit its stored coordinates; 7 does. The scale is the spacing of the stored coordinates, 0.134 to 0.143 mm, divided by 7. Table 9 gives 0.016 mm per pixel instead, a step size of 0.11 mm. **The stored files say 0.0200**, and so does our own stereo DIC, where a step size of 16 pixels gives 0.32 mm.
- **The strain window in those MatchID jobs is 15 points**, so 119 px or 2.4 mm. It was not used for identification. Compare it with our 17 if MatchID weights by a Gaussian and with our 11 to 12 if it does not; the job files do not say.
- Prepared files: 13 points of Gaussian filter plus one on each side for the central difference, so 15 points.
- `--method quadratic` widens the weights 1.5 times at the outermost points: 25 points, 213 px or 4.3 mm in the demonstrator, of which about half lies outside the specimen.
- Bending from W uses one polynomial over the whole region, so Eqn. 7.3 does not describe it.

**Strain noise with the default fit**, from the 10 static image pairs of the demonstrator (one standard deviation, 1e-6, points with a complete window, bending left in, range over three seeds):

| Images | Measure (sec. 5.4.3.2, p. 84) | Strain 11 | 22 | 12 |
|---|---|---|---|---|
| Ideal | spatial | 27 to 28 | 28 to 29 | 20 |
| | temporal | 18 to 19 | 20 | 13 to 14 |
| Realistic | spatial | 53 to 56 | 54 to 55 | 37 to 39 |
| | temporal | 38 | 36 to 37 | 26 |

The guide expects both measures to be similar (p. 84). Here the spatial one is 1.4 to 1.5 times larger, because all pairs share the noise of one reference image, which does not change in time. So **report the spatial value**, or both.

## Recommendations and what we do

"Real" means the DC04 tests of 2018. No new tests are possible, so what concerns experiments is advice for others or for virtual tests.

### Pattern and images

| Guide | This project | Status | Proposal |
|---|---|---|---|
| Features of 3 to 5 pixels (sec. 2.3.2.1, p. 38); smaller ones alias (Caution 2.21, p. 40) | 5.0 (ideal), 4.88 (realistic) as half the wavelength (`scripts/dic/README.md`); real 4.8 to 4.9 (`docs/agents/records/realistic-images.md`) | aligned, at the upper end | State the method of measuring (p. 95, note 1). The 2020 paper gives 4 pixels |
| About 50% dark and light (sec. 2.3.2.3, p. 42) | 47.6% without ink in realistic images | aligned | none |
| Contrast of at least 20%, 50% or 130 grey levels preferred, no clipping (Rec. 2.11, p. 34; Caution 2.16, p. 35) | Mean ink and paint 40 and 200 (ideal), 24 and 123 (realistic) | ideal aligned; realistic partly: 99 levels | None: the realistic values copy real photographs |
| Know the noise of the camera (Rec. 5.3, p. 83; image noise is recommended reporting, p. 96) | Measured by the author of this project for two cameras and from photographs for the pair of 2018; used in virtual images (`.claude/skills/datasets/SIMULATE.md`, `docs/agents/records/realistic-images.md`) | aligned | none |
| Filter images with care, as it can cause bias (Caution 5.2, p. 76); report it (p. 96) | Gaussian of 5 x 5 pixels, sigma 1, always on (`scripts/dic/dic.py`) | aligned; its bias was not measured apart | Name it in the report |
| Even, constant light (sec. 2.2.4.1, p. 32) | Realistic images have the uneven light of the photographs | aligned for simulation | none |

### Correlation

| Guide | This project | Status | Proposal |
|---|---|---|---|
| At least three features in a subset (sec. 5.2.7, p. 78), 21 x 21 pixels as a practical minimum (Rec. 5.1, p. 79) | 21 (25 for DN-45-4 and for W), about 4 features | aligned, at the minimum | none |
| Step size a third to half of the subset (sec. 5.2.8, p. 79) | 8 of 21 (0.38), 7 of 21 (0.33); W: 16 of 25 (0.64), below the upper limit of one subset | aligned | none |
| A criterion which ignores brightness and contrast, such as ZNSSD (Tip 5.4, p. 77) | ZNSSD | aligned | none |
| Subset shape function: low order has less noise, high order less bias (sec. 5.2.4, p. 77-78) | Quadratic | aligned | none |
| One reference image before any load (sec. 5.2.1, p. 73; Caution 5.1, p. 74) | Image 0, unloaded | aligned | none |
| Average many static images to a reference almost without noise; 30 to 50 already help much (Tip 5.1, p. 74) | `--unloaded` subtracts the mean displacement of about 10 instead | partly: same aim, optional | Compare 10 and 30 virtual static images |
| Verify a code which is not commercial on the images of the DIC Challenge (sec. 5.1, p. 73; p. 96, note 1) | pyvale compared with MatchID, FE and known motions (`docs/agents/records/displacements-from-images.md`, `docs/agents/records/stereo-dic.md`), not with the Challenge | partly | Run it on Challenge images |

### Calibration and motion

| Guide | This project | Status | Proposal |
|---|---|---|---|
| Stereo rather than 2D, even for flat specimens (Caution 2.1, p. 8) | Demonstrator and real tests are stereo; `docs/data-preparation.md` warns of 2D | aligned; `full_data`, `image_*` and `riley_*` are 2D but have no motion out of the plane | none |
| With 2D, estimate and report the false strain, about d / (d + change) - 1 (Example 2.1, p. 9-10; sec. 5.4.4, p. 86) | 0.5 mm at 293 mm gives 1.7e-3 by the formula, and 1.73e-3 measured (`docs/agents/records/stereo-dic.md`) | aligned | Give the formula to users with one camera |
| Stereo angle 15 to 35 degrees, about 15 for long lenses (Rec. 2.5, p. 11) | Virtual 20 with a 50 mm lens; real 15 with 105 mm (2020 paper) | aligned | none |
| Target about as large as the view (Rec. 3.5, p. 57), images which fill the calibration volume, turned about all axes and by 90 degrees in plane (Rec. 3.8, p. 61) | 24 poses, turned by up to 25 degrees, moved along all axes (`scripts/dic/stereo.py`); the target spans 17.6 x 12.8 mm of a view of 26 x 20 mm; no turn by 90 degrees | partly; a perfect virtual target does not need the turn | none |
| Take the score with care: fewer images can give a better one (Caution 3.11, p. 62) | We print it with the number of poses used, 0.0053 pixels in one record | aligned | none |
| **Epipolar error of the order of the calibration score; if much larger, find and remove the cause** (Tip 3.17, p. 69) | DC04: 0.49 to 0.80 pixels in four tests, **4.7 and 4.8 in DN-60-2 and DN-30-2** (`docs/agents/records/bending.md`). The calibration is never changed, the error is stated beside the results. Their calibration score was not looked up | real tests: partly, as the cause can no longer be removed. Virtual tests: **not reported** | Print it in `stereo_correlate.py`; report results with and without the two tests |
| Verify by translating a pattern (sec. 3.3.1.5, p. 67-68) | `known_motions.py`, 12 virtual motions, without lens distortion | aligned for simulation; lens distortion is missing | Add distortion to the virtual cameras |
| No relative motion of the cameras; vibration adds noise and spoils the calibration (Caution 2.7, p. 23; Caution 2.10-2.11, p. 24-25) | `--vibration`, which exaggerates relative motion (`docs/lessons/synthetic-images.md`) | partly | Make most of the motion common to both cameras |

### Strain

| Guide | This project | Status | Proposal |
|---|---|---|---|
| Predict bias before the test: pass known fields through subset, step size and window and compare with a limit (Example 2.2, p. 13-16) | The demonstrator does this with real DIC and as far as the flow curve | aligned, further than the guide | Offer it as a tool for a user's own specimen |
| **VSG study**: several sizes, a line through the steepest strain, peak strain against noise floor, all three components (sec. 5.4.6, p. 87-93; Rec. 5.4, p. 88) | Widths were compared by flow curve (`docs/lessons/strain-fit.md`, `examples/smoothing_study.rs`); two widths by strain in the demonstrator. Not as this plot, and not on DC04 | partly | One command: sigma against peak strain, noise and flow curve |
| Strain shape function and weights are free (App. C.3, p. 131); no order is preferred | Linear, Gaussian weights; `--method quadratic` near edges | aligned | Report both, though the guide's list has neither |
| No central differences across an edge, only one-sided ones (App. C.6, p. 132) | Local fits use only points on the specimen | aligned | none |
| Edges: the first point lies half a subset inside (Example 2.2, p. 14); a small step size gets closer (p. 79) | Subsets with at least 60% on the specimen, extrapolated beyond (stereo), 40% in 2D | differs: virtual work needs every point of a section | Report the share of extrapolated points |
| Filters in space or time reduce noise and can cause bias; report them (Caution 5.3, p. 81) | `--modes` off by default and printed | aligned | none |
| Name the strain tensor (sec. 5.3.3, p. 81) | F, and ln V for small strain (`docs/conventions.md`) | aligned | Print it |

### Uncertainty, acquisition and report

| Guide | This project | Status | Proposal |
|---|---|---|---|
| Noise floor from static images, processed exactly like the test (sec. 5.4.3.1, p. 84) | Displacement noise in the demonstrator; the program prints the noise of F which changes between load steps. **No strain noise from static images** | partly | Print it when `--unloaded` is given |
| State the method; real noise under load exceeds that of static images, sometimes by orders of magnitude (sec. 5.4.3.4, p. 85) | Virtual loaded images are compared with FE; real ones cannot be | aligned for simulation | Call static values a lower bound |
| Static images at the rate and over the duration of the test, or a burst at both ends (Rec. 3.11, p. 66-67) | Static images of 2018: 10, 1 s apart; for W of DC04, 4 images before loading are used | partly; cannot be repeated | Advice for users |
| Warm up the cameras (sec. 3.1.3, p. 51); avoid heat waves (sec. 2.2.5, p. 35-37) | Neither is simulated. Real images move together over long distances 4 times as much as virtual ones (0.0045 against 0.0011 pixels); warm air is a likely cause | partly: known and stated | Add a smooth, slowly changing displacement to virtual noise |
| Little motion during exposure, about 0.01 pixels at the strictest (Tip 2.10, p. 19) | Not simulated, stated in `docs/demonstrator.md` | does not apply so far | none |
| Force and images synchronous; if not, find time zero from the data (sec. 2.1.12, p. 20; Tip 3.5, p. 52-53) | DC04: within one image in all ten tests (`studies/dc04/protocol.md`). `docs/data-preparation.md` does not mention it | partly | Add the check to the data guide |
| Image rate from the wanted resolution in time, higher near yield if that matters (Example 2.3, p. 17-18) | Load steps should be spread evenly (`docs/lessons/load-steps.md`) | no conflict: take many images, choose steps afterwards | Say so in the data guide |
| **Report hardware and analysis settings** (ch. 6, Tables 6.1 and 6.2, p. 94-97) | The 2020 paper does (Tables 8 to 10). The demonstrator has the numbers scattered; the program prints fit, bending and noise | partly | The table below |

Typical noise is 0.01 pixels in the plane and 0.03 out of it (Tip 5.8, p. 83). Ours: 0.005 and 0.027 in ideal images, 0.009 and 0.052 in realistic ones, 0.016 to 0.018 in the plane in real static images. So **the ideal images are better than the guide calls typical, and the real ones worse**. The methods differ (ours removes shift and rotation), so only the size counts.

## Choosing the strain fit

Our principle: choose the fit for an experiment on simulated data of that experiment. The general default is to be a linear strain fit with quadratic near edges.

- **It fits.** Example 2.2 (p. 13-16) passes a theoretical or FE field through the DIC settings before the test and compares the bias with a limit. Sec. 5.4.5 (p. 86) asks for both noise and bias, and leaves the choice to expert judgement for each application.
- **In addition, the guide asks for a VSG study on the images of the real test** (sec. 5.4.6). It needs no known truth, and shows whether the peak strain still rises as the gauge shrinks. If so, the measured peak is a lower bound only (p. 92). A simulation cannot show whether it resembles the test. *Inference*: use both; if peak strain against gauge size differs between them, do not trust the simulated choice.
- **It also wants the noise floor of the final settings** from static images of the same test (p. 84).
- **A different fit near edges is not discussed.** It allows subset shape functions which vary over the image (p. 78) and different gauge sizes in different parts of a test (p. 93). *Inference*: nothing speaks against it, but the report must then give both gauges.
- **Judging by the flow curve is our own addition.** It can hide errors which cancel ([strain fit](../lessons/strain-fit.md)), so look at strain bias and noise apart as well, as the guide does.

## Gaps, by worth to identification

Proposals only; the author of this project decides. Effort: small is one file or option, medium a script or study with a record, large several of both.

1. **Strain fit for a user's own test** (medium to large): from FE of the specimen and the DIC settings, a table of sigma and method against peak strain, noise floor and flow curve error, with the line plot of the guide. The largest error of the chain is here, and the parts exist.
2. **Print the gauge, the strain noise and a warning** (small to medium): needs the subset size and mm per pixel beside the displacements. Then the program can say that the gauge is as large as the smallest notch radius, where Y0 came out 3% low.
3. **VSG study on DC04** (medium): peak strain against gauge size on the real images, to test whether the simulated choice carries over.
4. **Epipolar error** (small): print it for virtual tests as a reference, and always show the DC04 results without DN-30-2 and DN-60-2 too.
5. **Slow, smooth noise and lens distortion in virtual images** (medium): both are missing, and smooth errors are the ones a strain fit cannot remove.
6. **Table of DIC settings** (small): in the demonstrator, below.
7. **DIC Challenge images** (medium): evidence for others; we already compared with MatchID and FE.

## Draft report of DIC settings

For the demonstrator of 2026-12-24 with ideal images, a specimen 24 mm wide, in the order of Tables 6.1 and 6.2. Lines marked + are not in those tables. The program could print the second half if it knew the subset size, step size and scale.

| Hardware (virtual) | |
|---|---|
| Camera, image size | simulated by pyvale, 1305 x 1009 pixels of 3.45 µm |
| Lens, aperture | 50 mm, no distortion, no depth of field |
| Field of view, image scale | 26.5 x 20.5 mm, 49.3 pixels per mm |
| Stereo angle, stand-off distance | 20 degrees, 294 mm |
| Image acquisition rate, exposure | does not apply; 28 load steps, no motion blur |
| Pattern, feature size | simulated speckles, 5 pixels (0.10 mm), half the wavelength |
| + Image noise | variance 0.504 + 0.0155 x grey level, 8 bit |
| + Calibration | 24 poses, score and epipolar error: *to be printed* |

| Analysis | |
|---|---|
| DIC software | pyvale 2026.11.2 |
| Image filtering | Gaussian, 5 x 5 pixels, sigma 1 |
| Reference image | one, unloaded |
| Interpolant, matching criterion | bicubic spline, ZNSSD |
| Subset size, step size | 21 pixels (0.43 mm), 8 pixels (0.16 mm) |
| Subset shape function | quadratic |
| Strain window | 17 x 17 data points |
| + Strain shape function, weights | linear, Gaussian of sigma 2.65 points |
| Virtual strain gauge, Eqn. 7.3 | 149 pixels (3.0 mm); equal to about 105 pixels (2.1 mm) with uniform weights |
| Strain tensor | deformation gradient F |
| Filters in time, other filters | none; bending removed, polynomial of order 3 for W |
| Displacement noise, static images | 0.0048, 0.0049, 0.027 pixels for U, V, W |
| Strain noise, static images, spatial | 28, 29, 20e-6 for 11, 22, 12, one standard deviation, bending left in |
| + Bias of strain 22 against FE, last step | 199e-6 RMS 1.3 mm from the outline, up to 9.6e-3 at a notch |
| + Points extrapolated at the outline | 49 of 12540 |

## Where we differ or disagree

- **Edges.** The guide starts half a subset inside and in its example accepts one thickness of missing data (p. 13). We must keep every point of a section, although the outermost are the worst.
- **Calibration.** It advises to correct or repeat a poor calibration (p. 68-69). We cannot repeat, and our rule is never to adjust. It mentions software which corrects the calibration by minimising the epipolar error, without recommending it (footnote b, p. 23). So there is no conflict, but by its measure DN-30-2 and DN-60-2 are not verified.
- **The size of the gauge ignores the weights.** With Gaussian weights Eqn. 7.3 overstates it, here by about 40%, and it changes with where the window is cut.
- **Peak strain is not our aim.** What counts is the error of the parameters, in which noise and bias can cancel.

## Open questions

- Does peak strain against gauge size look the same on DC04 as on its virtual copy?
- Which part of the scatter of real static images is warm air or drift? Ten images in 10 s cannot separate them.
- The guide announces a separate guide on measurement uncertainty (p. 83). Is it out?

## Reference

International Digital Image Correlation Society, Jones, E.M.C. and Iadicola, M.A. (Eds.) (2025). *A Good Practices Guide for Digital Image Correlation, Edition 2.* [doi:10.32720/idics/gpg.ed2](https://doi.org/10.32720/idics/gpg.ed2). [PDF](https://idics.org/guide/GPG_Ed2_251104.pdf), [landing page](https://idics.org/guide/).

Copyright 2018, 2025 iDICs, some rights reserved: it may be distributed only unaltered and with full attribution, and brief quotations must not suggest that iDICs endorses the document which quotes it (p. iii). It is linked here, not copied.
