"""Images of an FE model by two cameras, at every load step, and of a calibration target.

    uv run --project scripts/dic scripts/dic/stereo_images.py \\
        --calculix data/hole_notches_fe --roi 22 --output data/hole_notches_stereo

The model is one of scripts/fe, whose files `specimen.py --work <folder>` kept, or the
one file which `fe_model.py` makes of them. It is
plane, so the displacement of the surface along z is made here: half the change of
thickness at constant volume, and a rigid motion which grows with the load steps
(`--shift`, `--tilt`), such as a grip causes.

Writes, as 16-bit images with 256 per grey level and without noise, `cam0_<step>.tiff` and
`cam1_<step>.tiff`, with step 00 undeformed, and `target0_<pose>.tiff`,
`target1_<pose>.tiff`. Also `exact/`, the true Ux, Uy, Uz on the grid of the specimen,
`exact_level/`, the same in axes which tilt with the sheet, as `stereo_correlate.py` writes
them, `calibration_exact.csv`, `mask.png` and `setup.json`. `stereo_correlate.py` reads them.
"""

import argparse
import sys
import time
from pathlib import Path

import cv2
import numpy as np
from scipy.spatial.transform import Rotation

from fe_displacements import MM_PER_PIXEL
from images import add_frame_options, from_calculix, read_frame_options
from look import add_options, read_options
from render import Pattern, look_pattern
from stereo import Marks, Rig, Target, calib, level, render, target_images, write_setup

sys.path.insert(0, str(Path(__file__).parents[1] / "fe"))
from fe import CORNERS, MIDDLES, Located, Mesh, shape_functions, write_grid

BATCH = 5  # load steps in memory


def thickness_ratio(mesh: Mesh, displacements: np.ndarray) -> np.ndarray:
    """Of the deformed to the undeformed sheet at the nodes, (steps, nodes), at constant
    volume: the mean over the elements around each node."""
    count = mesh.elements.shape[1]
    _, d = shape_functions(np.r_[CORNERS, MIDDLES][:count], count)
    jacobian = np.einsum("pnj,eni->epij", d, mesh.nodes[mesh.elements])
    d = np.einsum("pnk,epkj->epnj", d, np.linalg.inv(jacobian))
    gradient = np.einsum("epnj,teni->tepij", d, displacements[:, mesh.elements])
    ratio = 1 / np.linalg.det(np.eye(2) + gradient)
    total = np.zeros((len(mesh.nodes), len(displacements)))
    np.add.at(total, mesh.elements, np.moveaxis(ratio, 0, -1))
    return (total / np.bincount(mesh.elements.ravel())[:, None]).T


def surface(
    mesh: Mesh,
    displacements: np.ndarray,
    thickness: float,
    centre: np.ndarray,
    shift: float,
    tilt: np.ndarray,
) -> np.ndarray:
    """(steps, nodes, 3) in the unit of the mesh: thinning, then the rigid motion about
    `centre`, by its full size at the last step. `tilt` is about x and y, in degrees."""
    w = -thickness / 2 * (1 - thickness_ratio(mesh, displacements))
    flat = np.c_[mesh.nodes - centre, np.zeros(len(mesh.nodes))]
    moved = flat + np.concatenate([displacements, w[..., None]], 2)
    for t in range(len(moved)):
        part = (t + 1) / len(moved)
        turned = Rotation.from_euler("xy", part * np.asarray(tilt), degrees=True)
        moved[t] = turned.apply(moved[t]) + [0, 0, part * shift]
    return moved - flat


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--calculix",
        type=Path,
        required=True,
        metavar="SOURCE",
        help="working folder of CalculiX, or the file of fe_model.py",
    )
    parser.add_argument("--roi", type=float, required=True, help="height of grid, mm")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--scale", type=float, default=MM_PER_PIXEL, help="mm per pixel, about"
    )
    parser.add_argument(
        "--target",
        type=float,
        default=1.0,
        help="size of the calibration plate, 1 for dots 1.6 mm apart, which suits 0.02 mm "
        "per pixel",
    )
    parser.add_argument("--angle", type=float, default=20.0, help="between cameras")
    parser.add_argument(
        "--thickness",
        type=float,
        help="mm [default: that of the FE model file; 1.5 with a working folder]",
    )
    parser.add_argument("--shift", type=float, default=0.1, help="along z, mm")
    parser.add_argument(
        "--tilt", type=float, nargs=2, default=(0.2, 0.3), help="about x, y, degrees"
    )
    parser.add_argument(
        "--steps", type=int, nargs="+", help="load steps to keep, from 0 [default: all]"
    )
    parser.add_argument("--poses", type=int, default=24, help="of the target")
    parser.add_argument("--seed", type=int, default=1, help="of pattern and poses")
    parser.add_argument("--samples", type=int, default=4)
    parser.add_argument(
        "--background", type=float, default=0.0, help="grey level around the specimen"
    )
    parser.add_argument("--threads", type=int, default=3)
    add_frame_options(parser)
    add_options(parser)
    args = parser.parse_args()
    look = read_options(args)
    args.output.mkdir(parents=True, exist_ok=True)

    frame = read_frame_options(args)
    model, force = from_calculix(args.calculix, args.roi, args.scale, frame)
    scale, mesh = model.mm_per_pixel, model.mesh
    height, width = model.shape
    centre = np.array([width - 1, height - 1]) / 2
    rig = Rig(model.shape, scale, tuple(centre * scale), args.angle)
    thickness = args.thickness
    if thickness is None:
        thickness = model.thickness if args.calculix.is_file() else 1.5
    moved = surface(
        mesh,
        model.displacements,
        thickness / scale,
        centre,
        args.shift / scale,
        args.tilt,
    )
    if args.steps:
        moved, force = moved[args.steps], force[args.steps]

    # The points of the 2D images, see images.py.
    x, y = np.meshgrid(*model.lines)
    located = Located(mesh, np.stack([x.ravel(), y.ravel()], 1))
    valid = located.inside.reshape(x.shape)
    true = located.displacement(moved) * scale

    grids = np.full((len(moved), 3, *x.shape), np.nan)
    grids[..., valid] = np.moveaxis(true, 2, 1)
    at = [np.where(valid, v * scale, np.nan) for v in (x, y)]
    for name, values in (("exact", grids), ("exact_level", level(*at, grids))):
        folder = args.output / name
        for part in ("Ux", "Uy", "Uz"):
            (folder / part).mkdir(parents=True, exist_ok=True)
        write_grid(folder / "X.csv", at[0])
        write_grid(folder / "Y.csv", at[1])
        for t, step in enumerate(values):
            for part, grid in zip(("Ux", "Uy", "Uz"), step):
                write_grid(folder / part / f"{t}.csv", grid)
        (folder / "FGlob.csv").write_text("\n".join(f"{f:.10g}" for f in force) + "\n")

    def draw(displacements, pattern, **options):
        return render(
            rig, mesh.nodes, mesh.elements, displacements * scale, pattern, **options
        )

    still = np.zeros((1, len(mesh.nodes), 3))
    white = Pattern(np.full((2, 2), np.uint8(255)), *mesh.nodes.min(0), 1)
    mask = draw(still, white, turns=rig.turns[:1], samples=1, blur=0.0)[0, 0] > 127
    cv2.imwrite(str(args.output / "mask.png"), np.uint8(255) * mask)
    # Correlation starts at the point which is farthest from any edge.
    depth = cv2.distanceTransform(np.pad(np.uint8(mask), 1), cv2.DIST_L2, 5)[1:-1, 1:-1]
    flat = np.c_[x[valid], y[valid], np.zeros(valid.sum())] * scale
    seen = np.rint(rig.project(flat, rig.turns[0])).astype(int)
    seed = seen[depth[seen[:, 1], seen[:, 0]].argmax()]
    # Two points as far apart along x as there are, on the same row.
    row = valid.sum(1).argmax()
    ends = np.flatnonzero(valid[row])[[0, -1]]
    marks = Marks.on(rig, np.c_[x[row, ends], y[row, ends]] * scale)
    write_setup(
        args.output / "setup.json", rig, seed, marks, step=args.step, target=args.target
    )
    calib.savetxt(rig.calibration(), args.output / "calibration_exact.csv")

    def store(images: np.ndarray, name: str, first: int) -> None:
        for camera, frames in enumerate(images):
            for t, image in enumerate(frames, start=first):
                grey = np.clip(np.rint(256 * image), 0, 65535).astype(np.uint16)
                cv2.imwrite(str(args.output / f"{name}{camera}_{t:02d}.tiff"), grey)

    start = time.monotonic()
    plates = target_images(
        rig, Target.sized(args.target), args.poses, args.seed, args.threads, look.blur
    )
    store(look.lit(plates), "target", 0)
    print(f"target in {args.poses} poses, {time.monotonic() - start:.0f} s", flush=True)
    pattern = look_pattern(mesh.nodes, look, seed=args.seed)
    moved = np.concatenate([still, moved])
    seconds = 0.0
    for low in range(0, len(moved), BATCH):
        start = time.monotonic()
        images = draw(
            moved[low : low + BATCH],
            pattern,
            samples=args.samples,
            blur=look.blur,
            background=args.background,
            threads=args.threads,
        )
        seconds += time.monotonic() - start
        store(look.lit(images), "cam", low)
        print(f"{low + images.shape[1]} of {len(moved)} pairs", flush=True)
    print(f"{valid.sum()} points, {seconds / len(moved):.2f} s per pair to render")


if __name__ == "__main__":
    main()
