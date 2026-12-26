# Images of FE models, and displacements from images

Speckle images from FE displacements, and 2D and stereo DIC, all with [pyvale](https://github.com/Computer-Aided-Validation-Laboratory/pyvale) 2026.11.2 (MIT licence). Patterns come from [speckle](https://github.com/AleksanderMarek/speckle), pinned to a commit. Every script explains its options with `--help`; run them with `uv run --project scripts/dic scripts/dic/<script>`.

- `images.py`: speckle images of an FE model at every load step, by Riley, the rasteriser of pyvale, and the exact displacements at the points of the grid.
- `correlate.py`: images to `Ux/`, `Uy/` in the layout of `data/full_data_displacement`, with the settings of a MatchID job file. `--noise` adds camera noise to the images first, `--unloaded` gives images before loading.
- `compare.py`: difference of two sets, in pixels.
- `fe_displacements.py`: the exact displacements of the FE model which deformed the MatchID images, on the same points, with a smooth interpolation between nodes.
- `known_displacements.py`: error of renderer and DIC, apart, for shifts and stretches.
- `stereo_images.py`, `stereo_correlate.py`, `known_motions.py`: the same with two cameras, see below. `stereo.py` has the parts.
- `make_images.py`: stereo images, and DIC if asked, from one settings file and without CalculiX, see below. `fe_model.py` makes the small FE model file which it reads.
- `dc04_stereo.py`: stereo DIC of the raw images of the measured DC04 tests, for the displacement out of the plane, with the calibration as measured. `--raw data/raw_experiments --tests data/dc04 --output data/dc04_w`.
- `dc04_displacements.py`: stereo DIC of all ten DC04 tests on the regular grid of the simulated ones, from the raw images only. `dc04_against_matchid.py` compares it with the old MatchID files.
- `deform.py`: from Python only. Deforms a photograph with a motion in space, seen through the calibration of the cameras. DIC of such photographs treats an FE result like the measured one: same speckles, noise and settings. `studies/dc04/forward.py` is an example.
- `image_statistics.py`: contrast, histogram, gradient, light and pattern size of real or virtual images, and the noise of a camera from repeated images, apart from vibration.
- `static_noise.py`: scatter of DIC on images of a specimen at rest, real or virtual, and virtual images of that kind.
- `render.py`, `look.py`, `camera.py`, `dic.py`: the parts, to use from Python.
- Tests: `uv run --project scripts/dic --with pytest pytest scripts/dic`, 20 s.

`docs/agents/records/displacements-from-images.md` and `docs/agents/records/riley-images.md` have the comparisons with MatchID and the FE models. pyvale brings about 2.7 GB of dependencies.

## Making images again from a settings file

A dataset can hold DIC fields without the camera images, which are large. Anybody can make the images again with one command. No CalculiX is needed, because each test comes with an **FE model file**. This one compressed file holds what the images need: the mesh, the displacements of its nodes and the force at every load step, the outline of the sheet and its thickness.

```sh
uv run --project scripts/dic scripts/dic/make_images.py <settings.toml> --output <folder> --dic
```

The settings file names the tests and their FE model files. It also sets the look of the specimen, the size of the images, the motion of the sheet, the camera noise, the seeds and the DIC settings. [`images_example.toml`](images_example.toml) explains each setting.

For each test, the command writes these folders to `<folder>/<test>/`:

| Folder | Content |
|---|---|
| `images/` | the images as the cameras record them, with noise and vibration, 8-bit PNG, for this or other DIC software |
| `fields/` | only with `--dic`: X, Y, Ux, Uy, Uz and the force, which the Rust command line reads |
| `rendered/` | the images without noise (16-bit TIFF), the exact displacements and the exact calibration. It is large and can be deleted afterwards |

The images in `images/` are exactly those which the DIC of `--dic` correlates. Two seeds control what is random:

- `--noise-seed N` gives new noise and vibration on the same speckle pattern.
- `--pattern-seed N` gives a new speckle pattern and new poses of the calibration plate. All tests of the run take it.

Each test should have noise of its own. A test therefore may set `noise_seed` in its table; without it, the test takes `seed` of `[noise]`. The command warns if two tests of a run have the same noise seed. `--noise-seed N` replaces `seed` of `[noise]`, and each `noise_seed` of a test moves by the same amount. For example, with `seed = 1` and a test with `noise_seed = 201`, `--noise-seed 2` gives that test the seed 202. A test has the same noise whether it is made alone or with others.

`--tests 30 45` makes only the named tests. `--steps 0 27` keeps only two load steps, for a quick try. The noise of such a try differs from that of the same steps in a full run.

To make an FE model file from a working folder of CalculiX (`specimen.py --work <working folder>` in `scripts/fe`):

```sh
uv run --project scripts/dic scripts/dic/fe_model.py <working folder> <file>.npz
```

`images.py` and `stereo_images.py` also take this file, with `--calculix <file>.npz`.

**The images repeat exactly, and the fields almost.** Without noise, the images from the FE model file are the same, grey level for grey level, as those from the CalculiX working folder. The DIC of pyvale on several threads does not give the same last digits on every run. On the first demonstrator, a sheet 24 mm wide, a repeated run differed from the first fields by less than 0.00001 mm RMS. The noise moves Ux and Uy by about 0.0004 mm RMS. With `threads = 1` in `[dic]`, two runs gave identical values, and the correlation took about twice as long.

`stereo_correlate.py --save-images <folder>` stores the noisy images of any run of its own in the same way.

## From FE to parameters

```sh
export CCX=<path to ccx>    # see scripts/fe/README.md
uv run --project scripts/fe scripts/fe/specimen.py --shape hole-notches \
    --output data/fe_hole_notches --size 0.7 --size-at-cuts 0.25 --pull 0.4 --ramp 1.5 \
    --work data/hole_notches_fe --threads 6
uv run --project scripts/dic scripts/dic/images.py --calculix data/hole_notches_fe \
    --roi 22 --output data/hole_notches_images
uv run --project scripts/dic scripts/dic/correlate.py --images data/hole_notches_images \
    --job data/hole_notches_images --like data/hole_notches_images/exact \
    --output data/hole_notches_noise1 --noise 0.065 0.0255 1 \
    --unloaded 10 data/hole_notches_noise1_unloaded
cargo run --release -- data/hole_notches_noise1 --unloaded data/hole_notches_noise1_unloaded \
    --thickness 1.5 --youngs-modulus 200500 --poisson-ratio 0.3 --fields total
```

## Choices which matter

- **At least as many samples as texels** per pixel, and at least 4. Riley reads the pattern at points and filters nothing, so with 2 samples and 4 texels DIC scatters by 0.035 pixels instead of 0.0014. The defaults are 2 texels and 4 samples along each side of a pixel, which is 10 texels across a speckle of 5 pixels.
- **A little blur** (`--blur 0.5`, standard deviation in pixels, assumed). Without it, the sharp edges of the speckles alias in the pixels, as they would in a camera, and the scatter of DIC is 3 times larger. With a blur of 0.8 and more than 4 samples Riley becomes 5 to 80 times slower.
- **Images are stored without noise**, in 16 bits at 256 per grey level. `correlate.py` adds the noise, then rounds to 8 bits and clips. So one set of images serves many sets of noise.
- **Camera noise** is Gaussian with variance A + B x grey level, new in every pixel and image, from a seed. The values above are **assumed, not measured**: 10000 electrons at grey level 255 and 10 electrons of read noise, round numbers for an 8-bit machine vision camera. That is 1.0 grey levels at 40 and 2.3 at 200. Replace them once a camera has been measured.
- What is left out: lens distortion, motion out of plane (stereo has it), reflections, noise fixed to the pixels, and without `--realistic` also uneven light and print.

## Any outline, in the picture of a camera

`images.py` and `stereo_images.py` take every model of `scripts/fe`, the outlines of `outline.py` with holes and slots included. The grid spans the widest row of the material in the region, as in `specimen.py`. By default the image is as large as the grid with a margin. To place it in the picture of a real camera instead, and to change the 8 pixels between points:

```sh
... stereo_images.py --calculix <folder> --roi 100 --output <images> --realistic \
    --step 9 --scale 0.04556 --camera 2048 2448 --centre 4.7625 2.5 --target 2.28
... stereo_correlate.py --images <images> --output <set> --max-displacement 140 --leave-out 1.25 ...
```

`--centre` is the point of the undeformed specimen in the middle of the picture, mm. `--scale` changes a little so that whole cells fill the width. With the same pitch and height the grid is that of `specimen.py`, so the exact fields there belong to the same points. `shapes.py` has `picture` for the specimens of `studies/specimens`, and `studies/specimens/gallery.py` uses all this.

## Realistic images

```sh
uv run --project scripts/dic scripts/dic/stereo_images.py --realistic --calculix <folder> --roi 18 --output <images>
uv run --project scripts/dic scripts/dic/stereo_correlate.py --images <images> --output <set> \
    --noise 0.41 0.0385 1 --vibration 0.02
```

`--realistic` works for `images.py` and `stereo_images.py`, `--vibration` for `correlate.py` and `stereo_correlate.py`. Without them the images are the old ones, pixel for pixel. The values are in `REALISTIC` in `look.py`, matched to static images of two cameras (DC04 specimens, 2018, printed pattern), and every one can be changed alone:

| Option | Ideal | Realistic | Meaning |
|---|---|---|---|
| `--speckle` | 5.0 | 4.88 | half the wavelength of the pattern, pixels |
| `--levels` | 40 200 | 24 123 | grey levels of ink and paint, on average |
| `--blur` | 0.5 | 0.75 | of the lens, pixels; 0.83 and 0.66 for the two cameras |
| `--white` | - | 0.476 | share without ink; in ideal images `speckle` decides |
| `--blobs` | 0 | 0.424 | more or less ink in blobs, 61 pixels from one to the next |
| `--rough` | 0 | 0.602 | ragged edges of the ink |
| `--grain` | 0 | 0.613 | uneven brightness inside speckles, relative, at most |
| `--light` | 0 0 | -0.057 -0.265 | change of light from the centre to the right and lower side |
| `--noise A B SEED` | | 0.41 0.0385 | without the 1/12 of rounding |
| `--vibration` | 0 | 0.02 | random motion of every image, pixels |

- **The print is made in `look.py`, not by `speckle`**: `speckle` gives black and white only, and blobs and ragged edges must be added before that step. The method for the speckles is the same.
- **`--vibration` shakes the two cameras independently.** In the photographs most of the motion is common to both, so the relative motion, which looks like a change of distance, is twice too large.
- **Light belongs to the camera's view**, so the specimen moves through it. It also falls on the calibration plate.
- **Check your own photographs** with `image_statistics.py` before you trust these values for another camera, paint or printer. The printed noise line includes the 1/12 from rounding, which `--noise` does not want.

## Stereo DIC

```sh
uv run --project scripts/dic scripts/dic/stereo_images.py --calculix data/hole_notches_fe \
    --roi 22 --output data/hole_notches_stereo
uv run --project scripts/dic scripts/dic/stereo_correlate.py --images data/hole_notches_stereo \
    --output data/stereo_noise1 --noise 0.065 0.0255 1 --unloaded 10 data/stereo_noise1_unloaded
uv run --project scripts/dic scripts/dic/known_motions.py --output data/known_motions
```

- **Cameras**: two equal ones, turned by plus and minus 10 degrees about the vertical axis (`--angle 20`). A 50 mm lens and pixels of 3.45 micrometres put them 293 mm from the sheet at 0.02 mm per pixel, the scale of the 2D images. No lens distortion and no blur from depth of field.
- **The sheet** is plane in the FE model. Its surface moves back by half the thinning, at constant volume, and the whole sheet moves by `--shift` and `--tilt`, which grow with the load steps. The cameras see the front surface only.
- **Calibration** by pyvale from 24 poses of a plate of 12 x 9 dots, 1.6 mm apart, turned by up to 25 degrees. `--calibration exact` takes the true parameters instead. The dots are larger than on common plates, because pyvale wants every dot, also the white centres of the three rings, to cover 500 to 10000 pixels.
- **Axes**: pyvale gives points in the frame of the first camera. The plane through the undeformed sheet gives z, and two marks, points whose place is known on the specimen and in the first image, give the origin and the x axis. A real test needs such marks. **The undeformed sheet must be flat.**
- **Output**: x to the right and y down as in the 2D images, and `Uz/` positive towards the cameras. The Rust code takes bending out of the strain with `Uz/`, unless `--bending keep` is given. The values are interpolated from the points of pyvale to the grid of the 2D images.
- **The axes tilt with the sheet**, unless `--keep-tilt` is given. On a tilted sheet the slope of the thinning surface looks like strain in a plane F: a tilt of 0.4 degrees moves H by 60 MPa with the uniform field, even with exact displacements. `exact/` keeps the tilt, `exact_level/` does not; identify from the latter.
- **Keep the specimen in view**: the images have a margin of 40 pixels around the grid (`--margin`). If the moving end travels about as far, its points leave the images, and correlation fails there or the edge points are off by 0.1 pixels and more.
- **Edges**: pyvale correlates the whole square subset, with the background in it; its option for partial subsets and the mask only select points. The nearest points to an edge are off by up to 0.07 pixels, so those with less than 0.6 of their subset on the specimen are left out and the grid is extrapolated there. A background as bright as the specimen (`--background 120`) lowers the errors at straight edges by about a third.
- **Narrow slots**: `--leave-out 1.25` leaves out the points of the grid farther than 1.25 steps from any which DIC found. Without it they are extrapolated up to 1.5 steps, which at slot ends 5 points wide was wrong by 1 to 3 pixels.
- **A large picture**: raise `--max-displacement` (100 pixels) above the largest movement. Where the scale is far from 0.02 mm per pixel, give `--target` scale / 0.02 to `stereo_images.py`: it sizes the calibration plate, whose dots pyvale finds only between 500 and 10000 pixels.
- **Errors**: `known_motions.py` measures them, with the results in `docs/agents/records/stereo-dic.md`. In the plane they are no larger than those of 2D DIC, and motion out of plane adds none. W scatters about 6 times as much as U and V.
