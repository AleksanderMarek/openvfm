"""Makes the picture at the top of README.md: the strain field of one test, and the yield
surface which the solver fits to it.

    uv run --project scripts/readme_figure scripts/readme_figure/readme_figure.py

It reads the simulated test DATA/perforated-cross/45_exact, with DATA = data/shapes; make it
with `studies/specimens/run_fe.sh`. It writes docs/figures/readme-dark.webp and
readme-light.webp for the two themes of GitHub, with a transparent background.

Everything drawn is output of the solver for that test, and only the light is made up:

- The map is the equivalent von Mises strain at the last load step, from the exact
  deformation gradient of the FE model.
- The two arrows show the pull, which is along one axis only: the sheet is no biaxial test.
- The solid is the yield surface of Yld2000-2D, fitted with Ludwik hardening and
  sensitivity-based virtual fields to all load steps: 10 parameters. The axes are s11, s22 and
  sqrt(3) s12 in material axes, over the flow stress of the fit. The lines on it are those of
  equal s12, and lines across them.
- The bubble is the surface of the first guess, at 5% plastic strain and to the same scale.
- Each dot is the stress of one point of the map, in its colour. Points which have not
  yielded, or have unloaded, are left out. Each thread joins a point of the map to its dot; a
  random part of the points gets one.

The caption in the README says "about 0.6 s". That is one fit from one starting point,
without reading and preparing the data: min 0.560 s, median 0.567 s of 10 release runs with 8
threads on a Ryzen 9 7950X, on 2026-12-25. The script times the fit on this computer too. It
fails if the fit is not under a second, as the picture says, or if the fitted surface is not
that of the FE model. `--no-time-check` is for slower computers.

`solve.py` has the fit, and `scene.py` draws in three dimensions.
"""

import argparse
import io
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import openvfm as vfm  # noqa: E402
from PIL import Image  # noqa: E402
from scene import Camera, Scene, Solid  # noqa: E402
from solve import ROOT, THEMES, Test, Theme, read, size  # noqa: E402

SPECIMEN = "perforated-cross/45_exact"


def draw(test: Test, theme: Theme):
    """The specimen is above and seen first. The threads leave it at the back, so nothing
    hides the strain, and fall on the surface."""
    width, height = 1400, 930
    camera = Camera((0, 5.2, 15), (0, -0.2, 0), 1650, width, height, (-20, 5))
    scene = Scene(test, theme, width, height, camera)
    scene.place_sheet((0, 2.45, 0), 0.215, -58, 12)
    centre, scale, view = (-0.1, -2.2, 0.6), 1.3, (-25, 40)
    solid = Solid(test.surface, centre, scale, *view)
    part = size(test.guess) / size(test.surface)
    scene.glow((0, -4.0, 0.4), 1.9, 0.5 if theme.dark else 0.4)
    scene.shell(Solid(test.guess, centre, scale * part, *view), 0.5)
    scene.solid(solid, 6)
    scene.threads(solid, 300, 1.8, 0.8, 0.55)
    scene.sheet()
    scene.pull()
    scene.words(1190, 170, 27)
    return scene.limits()


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("data", type=Path, nargs="?", default=ROOT / "data/shapes")
    parser.add_argument("--output", type=Path, default=ROOT / "docs/figures")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--repeats", type=int, default=10, help="timed fits")
    parser.add_argument("--no-time-check", action="store_true")
    args = parser.parse_args()
    vfm.set_threads(args.threads)
    plt.rcParams["font.family"] = ["Noto Sans", "DejaVu Sans"]
    args.output.mkdir(parents=True, exist_ok=True)
    test = read(args.data / SPECIMEN, args.repeats, not args.no_time_check)
    for mode, theme in THEMES.items():
        figure = draw(test, theme)
        picture = io.BytesIO()
        figure.savefig(picture, transparent=True)
        plt.close(figure)
        path = args.output / f"readme-{mode}.webp"
        with Image.open(picture) as image:
            image.save(path, quality=92, method=6)
        print(f"  {path}: {path.stat().st_size / 1e3:.0f} kB")


if __name__ == "__main__":
    main()
