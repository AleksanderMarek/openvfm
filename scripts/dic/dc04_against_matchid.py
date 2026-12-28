"""MatchID displacements of the DC04 tests on the grid of `dc04_displacements.py`, and how far
the two DIC programs are apart.

    uv run --project scripts/dic scripts/dic/dc04_against_matchid.py \\
        --matchid data/dc04_source/displacement --own data/dc04_dic --output data/dc04_matchid [NAME...]

A cross-check only: nobody knows how the .mat files of 2018 were processed. Their axes are the
rows of pixels of the first camera with another origin, so they are turned and shifted onto
ours: first by the displacements of the last load step, which must agree up to a rigid motion.
Writes OUTPUT/NAME with X, Y, Ux, Uy and FGlob on the points of OWN/NAME, and prints the
difference of the displacements after a rigid motion, and of F by the same linear strain fit.
"""

import argparse
import shutil
from pathlib import Path

import numpy as np
from scipy.interpolate import CloughTocher2DInterpolator
from scipy.io import loadmat
from scipy.ndimage import binary_erosion, convolve
from scipy.optimize import least_squares

from correlate import write_grid
from stereo import Found, on_grid

NUMBERS = {30: 4, 45: 3, 60: 5}
PITCH, SIGMA = 0.1618705, 2.65


def read(file: Path) -> np.ndarray:
    return np.genfromtxt(file, delimiter=",")


def rigid(points: np.ndarray, moved: np.ndarray) -> np.ndarray:
    """`moved` less the best shift and turn of `points`."""
    a, b = points - points.mean(0), moved - moved.mean(0)
    u, _, v = np.linalg.svd(a.T @ b)
    turn = u @ np.diag([1, np.linalg.det(u @ v)]) @ v
    return b - a @ turn


def gradient(x: np.ndarray, y: np.ndarray, values: np.ndarray) -> np.ndarray:
    """Slopes along x and y by planes with Gaussian weights."""
    near = np.arange(-8, 9)
    weight = np.exp(-0.5 * (near[:, None] ** 2 + near[None] ** 2) / SIGMA**2)
    ok = np.isfinite(x)

    def total(v: np.ndarray) -> np.ndarray:
        return convolve(np.where(ok, v, 0.0), weight, mode="constant")

    one = total(np.ones_like(x))
    mx, my, m = total(x) / one, total(y) / one, total(values) / one
    xx, yy, xy = total(x * x) / one - mx**2, total(y * y) / one - my**2, total(x * y) / one - mx * my
    ux, uy = total(values * x) / one - m * mx, total(values * y) / one - m * my
    det = xx * yy - xy**2
    out = np.array([ux * yy - uy * xy, uy * xx - ux * xy]) / det
    return np.where(ok, out, np.nan)


def compare(name: str, matchid: Path, own: Path, output: Path) -> None:
    _, angle, number = name.split("-")
    data = loadmat(matchid / f"DN_{NUMBERS[int(angle)]}_{number}_displacement_data.mat")
    steps = np.genfromtxt(own / name / "steps.csv", delimiter=",", skip_header=1)[:, 0].astype(int)
    x, y = read(own / name / "X.csv"), read(own / name / "Y.csv")
    wanted = np.isfinite(x)
    places = np.c_[x[wanted], y[wanted]]
    count = len(steps)
    ours = np.array([[read(own / name / f"{u}/{t}.csv") for u in ("Ux", "Uy")] for t in range(count)])
    measured = np.isfinite(data["X"])
    points = np.c_[data["X"][measured], data["Y"][measured]]
    theirs = np.array(
        [np.c_[data["Ux"][..., k - 1][measured], data["Uy"][..., k - 1][measured]] for k in steps]
    )
    # Their y points down the image too: Uy grows with Y in tension on both sides.
    field = CloughTocher2DInterpolator(places, ours[-1][:, wanted].T)
    sample = np.random.default_rng(1).permutation(len(points))[:3000]

    def difference(p: np.ndarray) -> np.ndarray:
        c, s = np.cos(p[2]), np.sin(p[2])
        turn = np.array([[c, s], [-s, c]])
        at = points[sample] @ turn + p[:2]
        found = field(at)
        ok = np.isfinite(found).all(1)
        rest = np.zeros_like(at)
        rest[ok] = rigid(at[ok] + theirs[-1][sample][ok] @ turn, at[ok] + found[ok])
        return rest.ravel()

    middle = -(points.min(0) + points.max(0)) / 2
    fit = least_squares(difference, [*middle, 0.0], x_scale=[0.1, 0.1, 0.01], loss="soft_l1", f_scale=1e-3)
    c, s = np.cos(fit.x[2]), np.sin(fit.x[2])
    turn = np.array([[c, s], [-s, c]])
    placed = points @ turn + fit.x[:2]
    moves = theirs @ turn
    flat = np.concatenate([moves, np.zeros((*moves.shape[:2], 1))], 2)
    values = on_grid(Found(np.c_[placed, np.zeros(len(placed))], flat, 1.0), x, y, PITCH, 4.0)[:, :2]
    kept = np.isfinite(values).all((0, 1))
    target = output / name
    for u in ("Ux", "Uy"):
        (target / u).mkdir(parents=True, exist_ok=True)
    write_grid(target / "X.csv", np.where(kept, x, np.nan))
    write_grid(target / "Y.csv", np.where(kept, y, np.nan))
    for t, step in enumerate(values):
        for u, grid in zip(("Ux", "Uy"), step):
            write_grid(target / u / f"{t}.csv", grid)
    shutil.copy2(own / name / "FGlob.csv", target / "FGlob.csv")

    inside = binary_erosion(kept, np.ones((3, 3)))
    # Free edges only, not the rows at the loaded ends.
    edge = kept & ~binary_erosion(np.pad(kept, ((1, 1), (0, 0)), mode="edge"), np.ones((3, 3)))[1:-1]
    near = kept & ~binary_erosion(np.pad(kept, ((8, 8), (0, 0)), mode="edge"), np.ones((17, 17)))[8:-8]
    x0, y0 = np.where(kept, x, np.nan), np.where(kept, y, np.nan)
    sums = {k: [] for k in ("inside", "edge", "F inside", "F edge", "F bias edge")}
    for a, b in zip(ours, values):
        at = np.c_[x[kept], y[kept]]
        rest = np.full((*x.shape, 2), np.nan)
        rest[kept] = rigid(at + b[:, kept].T, at + a[:, kept].T)
        sums["inside"].append((rest[inside] ** 2).mean(0))
        sums["edge"].append((rest[edge] ** 2).mean(0))
        f = np.array([gradient(x0, y0, u - v)[i] for i, (u, v) in enumerate(zip(a, b))])
        sums["F inside"].append((f[:, kept & ~near] ** 2).mean(1))
        sums["F edge"].append((f[:, near] ** 2).mean(1))
        sums["F bias edge"].append(f[:, near].mean(1))
    um = [1e3 * np.sqrt(np.mean(sums[k], 0)) for k in ("inside", "edge")]
    f = [1e6 * np.sqrt(np.mean(sums[k], 0)) for k in ("F inside", "F edge")]
    bias = 1e6 * sums["F bias edge"][-1]
    print(
        f"| {name} | {np.degrees(fit.x[2]):+.2f} | {kept.sum()} of {wanted.sum()} | {um[0][0]:.2f}, {um[0][1]:.2f} | {um[1][0]:.2f}, {um[1][1]:.2f} "
        f"| {f[0][0]:.0f}, {f[0][1]:.0f} | {f[1][0]:.0f}, {f[1][1]:.0f} | {bias[0]:+.0f}, {bias[1]:+.0f} |",
        flush=True,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--matchid", type=Path, required=True)
    parser.add_argument("--own", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("names", nargs="*", default=["DN-30-1", "DN-45-1", "DN-45-3", "DN-45-4", "DN-60-1"])
    args = parser.parse_args()
    print(
        "| Test | Turn, degrees | Points | Ux, Uy inside, um RMS | at the free edges | F11, F22 inside, 1e-6 RMS "
        "| within 8 points of a free edge | mean there, last step |\n" + "|---" * 8 + "|"
    )
    for name in args.names:
        compare(name, args.matchid, args.own, args.output)


if __name__ == "__main__":
    main()
