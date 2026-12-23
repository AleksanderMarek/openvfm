# Images of FE models, and displacements from images

Speckle images from FE displacements, and 2D DIC, both with [pyvale](https://github.com/Computer-Aided-Validation-Laboratory/pyvale) 2026.11.2 (MIT licence). Patterns come from [speckle](https://github.com/AleksanderMarek/speckle), pinned to a commit. Every script explains its options with `--help`; run them with `uv run --project scripts/dic scripts/dic/<script>`.

- `images.py`: speckle images of an FE model at every load step, by Riley, the rasteriser of pyvale, and the exact displacements at the points of the grid.
- `correlate.py`: images to `Ux/`, `Uy/` in the layout of `data/full_data_displacement`, with the settings of a MatchID job file. `--noise` adds camera noise to the images first, `--unloaded` gives images before loading.
- `compare.py`: difference of two sets, in pixels.
- `fe_displacements.py`: the exact displacements of the FE model which deformed the MatchID images, on the same points, with a smooth interpolation between nodes.
- `known_displacements.py`: error of renderer and DIC, apart, for shifts and stretches.
- `render.py`, `camera.py`, `dic.py`: the parts, to use from Python.
- `test_images.py`: `uv run --project scripts/dic --with pytest pytest scripts/dic`, 5 s.

`docs/perf-log.md` has the comparisons with MatchID and the FE models. pyvale brings about 2.7 GB of dependencies.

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
- What is left out: lens distortion, motion out of plane, uneven light, reflections, and noise fixed to the pixels.
