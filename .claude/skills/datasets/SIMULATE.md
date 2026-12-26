# Making simulated data

Plan the test first with the skill `virtual-test`. "The user" is the author of the project.

## FE model

- **CalculiX has no true plane stress element.** Only `CPS8R` in a thin model with scaled force matches Abaqus S4R (0.06% in force); four-node elements are up to 1% too stiff after yield.

## Images and DIC

- `scripts/dic/images.py` makes speckle images of either FE model with pyvale's rasteriser Riley, and `correlate.py --noise A B SEED` adds camera noise (variance A + B x grey level, assumed values) before DIC: the chain from FE to parameters without MatchID. The renderer adds no measurable error to that of DIC; commands and settings in `scripts/dic/README.md`, numbers in `docs/agents/records/riley-images.md`.
- **Stereo DIC**: `scripts/dic/stereo_images.py` and `stereo_correlate.py`, two cameras calibrated from rendered targets, `Uz/` beside `Ux/` and `Uy/`. In-plane errors are no larger than in 2D, and motion out of plane adds none, whereas a shift of 0.5 mm towards the camera gives 2D DIC a false strain of 1.7e-3. Two rules: identify in axes which tilt with the sheet (the default; compare with `exact_level/`, not `exact/`), since a tilt of 0.4 degrees moves H by 60 MPa even with exact displacements; and keep points with less than 0.6 of their subset on the specimen out, since pyvale correlates the background too.

## Noise and realistic look

- **Realistic images**: `--realistic` for `images.py` and `stereo_images.py`, matched to static photographs of 2018 (`data/photos`, private: commit numbers only, never images). Use `--noise 0.41 0.0385 SEED --vibration 0.02` with them. Virtual DIC noise is then 83 to 91% of the real one (ideal images: 45%), but only 68 to 81% near edges, where real light fades. Judge methods against noise on these, not on the ideal images. `image_statistics.py` and `static_noise.py` measure real and virtual images alike.
- **Camera noise measured by the user**: Manta A = 0.504, B = 0.0155; Blackfly A = 0.111, B = 0.0111 (variance A + B x grey level, 8 bit, fitted to the curves in the user's `eq-net` repository). For ideal images, prefer them to the assumed 0.065, 0.0255 of the older datasets. For realistic images use 0.41, 0.0385 as above: it was measured on the photographs which that look is matched to, and has 1.6 to 2.2 times the variance of the Manta curve.

## The whole chain in one command

- **The demonstrator**: `scripts/demonstrator/run.py` makes `docs/demonstrator.md` with its figures and numbers from the von Mises test of the public dataset (`scripts/dataset/download.py --parts von_mises fe_models`): images, stereo DIC with five noise seeds, strain, flow curve. It needs no CalculiX; `--new-model`, or `--set` of a material or specimen value, makes a new FE model with it. `--quick` is the smoke test of the whole chain. Change `template.md` there, not the document; every number in it is a placeholder, and a test checks this. Only exact data have limits (`[limits]` in `settings.toml`); noisy results have expectations, written before the first fit, and a miss is reported. Change neither afterwards. Noise seed 1 gives the published fields digit for digit.
