"""Speckle images of an FE model at every load step, by the rasteriser of pyvale.

The notched specimen behind `data/full_data`, placed as in the images from MatchID:

    uv run --project scripts/dic scripts/dic/images.py \\
        --matchid <image deformation folder> --like data/full_data_displacement \\
        --output data/riley_images

A model of scripts/fe, whose files `specimen.py --work <folder>` kept:

    uv run --project scripts/dic scripts/dic/images.py \\
        --calculix <folder> --roi 22 --output data/hole_notches_images

Writes `<step>.tiff`, with 00 the undeformed specimen, without noise and not yet
rounded to 8 bits: 16 bits with 256 per grey level, which `correlate.py` reads. Also
`exact/`, the displacements of the FE model at the points of the grid, interpolated
within its elements, in the layout which `correlate.py --like` needs. For CalculiX also
`mask.png` and `setup.json`, for `correlate.py --job <output>`.
"""

import argparse
import json
import shutil
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import cv2
import numpy as np

from fe_displacements import MM_PER_PIXEL, affine_to_image, nodes
from render import Pattern, render, speckle_pattern

sys.path.insert(0, str(Path(__file__).parents[1] / "fe"))
from fe import Located, Mesh, read_results, write_grid

STEP = 8  # pixels between points
MARGIN = 40  # pixels around the region of interest
BATCH = 10  # images in memory


@dataclass
class Model:
    """In pixels: whole numbers at the centres of pixels, y down."""

    mesh: Mesh
    displacements: np.ndarray  # (steps, nodes, 2)
    shape: tuple[int, int]
    mm_per_pixel: float


def from_matchid(folder: Path, steps: int, shape: tuple[int, int]) -> Model:
    affine = affine_to_image(folder)
    path = folder / "DN_vonMises_linear.mesh"
    reference = nodes(path)
    lines = path.read_text().splitlines()
    rows = lines[lines.index("*Element") + 1 :]
    labels = np.array([[int(v) for v in r.split(";")[1:]] for r in rows if r])
    elements = np.searchsorted(reference[:, 0], labels)
    if not np.array_equal(reference[elements, 0], labels):
        raise SystemExit("the elements use nodes which the mesh lacks")
    moved = []
    for t in range(steps):
        deformed = nodes(folder / f"vonMises_linear{t + 1}.csv")
        if not np.array_equal(deformed[:, 0], reference[:, 0]):
            raise SystemExit("node labels differ")
        moved.append((deformed[:, 1:] - reference[:, 1:]) @ affine[:2])
    in_image = np.c_[reference[:, 1:], np.ones(len(reference))] @ affine
    none = np.array([], int)
    return Model(
        Mesh(in_image, elements, none, none, 0), np.array(moved), shape, MM_PER_PIXEL
    )


def from_calculix(
    folder: Path, roi: float, scale: float, margin: int = MARGIN
) -> tuple[Model, np.ndarray, float]:
    """Also the forces, and the pixel row of y = 0. The scale changes a little, so that
    the points fill the width of the sheet with whole cells."""
    settings = json.loads((folder / "model.json").read_text())
    mesh = Mesh(**np.load(folder / "mesh.npz"))
    mesh.fixed = int(mesh.fixed)
    results = read_results(folder, mesh, settings["thickness"], len(settings["pull"]))
    width = settings["sheet"]["width"]
    scale = width / (STEP * round(width / (STEP * scale)))
    half = np.array([width / 2, STEP / 2 * round(roi / (STEP * scale)) * scale])
    centre = margin + half / scale
    pixels = mesh.nodes / scale + centre
    mesh = Mesh(pixels, mesh.elements, mesh.bottom, mesh.top, mesh.fixed)
    shape = tuple(int(np.ceil(2 * c)) + 1 for c in centre[::-1])
    return (
        Model(mesh, results.displacement / scale, shape, scale),
        results.force,
        centre[1],
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--matchid", type=Path, metavar="FOLDER")
    source.add_argument("--calculix", type=Path, metavar="FOLDER")
    parser.add_argument("--like", type=Path, help="points and force, for --matchid")
    parser.add_argument("--roi", type=float, help="height of the grid, mm")
    parser.add_argument(
        "--scale", type=float, default=MM_PER_PIXEL, help="mm per pixel, about"
    )
    parser.add_argument(
        "--size", type=int, nargs=2, default=(2452, 2056), help="for --matchid"
    )
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--speckle", type=float, default=5.0, help="size of speckles, pixels"
    )
    parser.add_argument(
        "--levels", type=float, nargs=2, default=(40.0, 200.0), help="black, white"
    )
    parser.add_argument("--seed", type=int, default=1, help="of the pattern")
    parser.add_argument(
        "--texels", type=int, default=2, help="of the pattern per pixel, along a side"
    )
    parser.add_argument(
        "--samples",
        type=int,
        default=4,
        help="per pixel, along a side; at least --texels",
    )
    parser.add_argument(
        "--blur",
        type=float,
        default=0.5,
        help="of the lens, standard deviation in pixels",
    )
    parser.add_argument(
        "--background", type=float, default=0.0, help="grey level around the specimen"
    )
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    if args.samples < args.texels:
        parser.error("fewer samples than texels per pixel make displacements noisy")
    args.output.mkdir(parents=True, exist_ok=True)
    exact = args.output / "exact"

    if args.matchid:
        if not args.like:
            parser.error("--matchid needs --like")
        force = np.array((args.like / "FGlob.csv").read_text().split(), float)
        model = from_matchid(args.matchid, len(force), tuple(args.size[::-1]))
        x, y = (
            np.genfromtxt(args.like / f"{n}.csv", delimiter=",") for n in ("X", "Y")
        )
        x, y = x / model.mm_per_pixel, y / model.mm_per_pixel
    else:
        if not args.roi:
            parser.error("--calculix needs --roi")
        model, force, middle = from_calculix(args.calculix, args.roi, args.scale)
        height, width = model.shape
        # The first cell begins at the edge of the sheet and of the region of interest.
        lines = [
            np.arange(MARGIN + STEP // 2, n - 1 - MARGIN, STEP) for n in (width, height)
        ]
        x, y = np.meshgrid(*(line.astype(float) for line in lines))

    def draw(displacements: np.ndarray, pattern: Pattern, blur: float) -> np.ndarray:
        return render(
            model.mesh.nodes,
            model.mesh.elements,
            displacements,
            pattern,
            model.shape,
            args.samples,
            blur,
            args.background,
            args.threads,
        )

    valid = np.isfinite(x)
    located = Located(model.mesh, np.stack([x[valid], y[valid]], 1))
    if args.matchid and not located.inside.all():
        # A few points lie up to two pixels outside, so extend the elements at the outline.
        beyond = Located(model.mesh, located.points[~located.inside], slack=0.2)
        if not beyond.inside.all():
            raise SystemExit("points of --like outside the mesh")
        located.element[~located.inside] = beyond.element
        located.at[~located.inside] = beyond.at
        located.inside[:] = True
    valid[valid] = located.inside
    u = located.displacement(model.displacements) * model.mm_per_pixel

    def write(path: Path, values: np.ndarray) -> None:
        grid = np.full(x.shape, np.nan)
        grid[valid] = values
        write_grid(path, grid)

    write(exact / "X.csv", x[valid] * model.mm_per_pixel)
    write(exact / "Y.csv", y[valid] * model.mm_per_pixel)
    for t in range(len(force)):
        write(exact / "Ux" / f"{t}.csv", u[t, :, 0])
        write(exact / "Uy" / f"{t}.csv", u[t, :, 1])
    if args.matchid:
        shutil.copy(args.like / "FGlob.csv", exact / "FGlob.csv")
    else:
        (exact / "FGlob.csv").write_text("\n".join(f"{f:.10g}" for f in force) + "\n")
        white = Pattern(np.full((2, 2), np.uint8(255)), *model.mesh.nodes.min(0), 1)
        undeformed = np.zeros((1, *model.mesh.nodes.shape))
        mask = render(
            model.mesh.nodes,
            model.mesh.elements,
            undeformed,
            white,
            model.shape,
            1,
            0.0,
        )
        cv2.imwrite(str(args.output / "mask.png"), np.uint8(255) * (mask[0] > 127))
        # Correlation starts at the point which is farthest from any edge, also of the image.
        bordered = np.pad(np.uint8(mask[0] > 127), 1)
        depth = cv2.distanceTransform(bordered, cv2.DIST_L2, 5)[1:-1, 1:-1]
        at = np.where(valid, depth[y.astype(int), x.astype(int)], 0).argmax()
        setup = {
            "mm_per_pixel": model.mm_per_pixel,
            "seed": [int(x.flat[at]), int(y.flat[at])],
            "row_of_y0": middle,
        }
        (args.output / "setup.json").write_text(json.dumps(setup, indent=1) + "\n")

    start = time.monotonic()
    pattern = speckle_pattern(
        model.mesh.nodes, args.speckle, args.texels, args.levels, args.seed
    )
    print(
        f"pattern of {pattern.texture.shape} texels, {time.monotonic() - start:.1f} s"
    )
    displacements = np.concatenate(
        [np.zeros_like(model.displacements[:1]), model.displacements]
    )
    seconds = 0.0
    for low in range(0, len(displacements), BATCH):
        start = time.monotonic()
        images = draw(displacements[low : low + BATCH], pattern, args.blur)
        seconds += time.monotonic() - start
        for t, image in enumerate(images, start=low):
            grey = np.clip(np.rint(256 * image), 0, 65535).astype(np.uint16)
            cv2.imwrite(str(args.output / f"{t:02d}.tiff"), grey)
        print(f"{low + len(images)} of {len(displacements)} images", flush=True)
    print(
        f"{valid.sum()} points, {seconds / len(displacements):.2f} s per image to render"
    )


if __name__ == "__main__":
    main()
