"""Own DIC of the real tests, turned into strain in steps as in the paper of 2020, to see which
step moves the r-value. Writes data/dc04_like/VARIANT/TEST for `yld2000.rs`.

    uv run --project scripts/dic python studies/dc04/like_paper.py [TEST...]

- `steps`: only the load steps of the author's fits; displacements, so the strain fit is ours.
- `gauss`: Gaussian of 2 points on 13 x 13, normalised at edges, and central differences; F at
  points without two neighbours from the points around them; one row and column less.
- `both`: both changes.
"""

import os
import shutil
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator
from scipy.ndimage import convolve

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lean import read  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
THICKNESS, SIGMA = 1.5, 2.0
# DC04_SOURCE and DC04_LIKE choose other folders, such as the simulated tests.
SOURCE = ROOT / os.environ.get("DC04_SOURCE", "data/dc04_dic")
OUT = ROOT / os.environ.get("DC04_LIKE", "data/dc04_like")
# Load steps in his files; Table 7 of the paper has a few more at the end.
KEPT = {"DN-45-4": 43, "DN-30-2": 30, "DN-60-1": 32}


def smoothed(u: np.ndarray, ok: np.ndarray) -> np.ndarray:
    at = np.arange(-6, 7)
    kernel = np.exp(-(at[:, None] ** 2 + at[None] ** 2) / (2 * SIGMA**2))
    total = lambda v: convolve(np.where(ok, v, 0.0), kernel, mode="constant")
    return np.where(ok, total(u) / np.where(ok, total(np.ones_like(u)), 1), np.nan)


def differences(u: np.ndarray, pitch: float) -> tuple[np.ndarray, np.ndarray]:
    dx, dy = np.full(u.shape, np.nan), np.full(u.shape, np.nan)
    dx[:, 1:-1] = (u[:, 2:] - u[:, :-2]) / (2 * pitch)
    dy[1:-1] = (u[2:] - u[:-2]) / (2 * pitch)
    return dx, dy


def deformation(x: np.ndarray, y: np.ndarray, step: list[np.ndarray]) -> np.ndarray:
    ok = np.isfinite(x)
    pitch = float(np.nanmedian(np.diff(x, axis=1)))
    slopes = [differences(smoothed(u, ok), pitch) for u in step]
    f = np.array([slopes[0][0] + 1, slopes[0][1], slopes[1][0], slopes[1][1] + 1])
    good = ok & np.isfinite(f).all(0)
    rest = ok & ~good
    known, wanted = np.c_[x[good], y[good]], np.c_[x[rest], y[rest]]
    found = LinearNDInterpolator(known, f[:, good].T)(wanted)
    outside = ~np.isfinite(found).all(1)
    found[outside] = NearestNDInterpolator(known, f[:, good].T)(wanted[outside])
    f[:, rest] = found.T
    f[:, ~ok] = np.nan
    return f


def save(path: Path, values: np.ndarray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(path, values, delimiter=",", fmt="%.12g")


def main() -> None:
    for name in sys.argv[1:] or KEPT:
        source = SOURCE / name
        x, y, force = (read(source / f"{k}.csv") for k in ("X", "Y", "FGlob"))
        kept = KEPT.get(name, len(force))
        target = OUT / "steps" / name
        for u in ("Ux", "Uy", "Uz"):
            (target / u).mkdir(parents=True, exist_ok=True)
            for t in range(kept):
                shutil.copy2(source / u / f"{t}.csv", target / u / f"{t}.csv")
        for key, v in (("X", x), ("Y", y), ("FGlob", force[:kept])):
            save(target / f"{key}.csv", v)
        cut = np.s_[1:-1, 1:-1]
        pitch = float(np.nanmedian(np.diff(x, axis=1)))
        for t in range(len(force)):
            f = deformation(x, y, [read(source / f"{u}/{t}.csv") for u in ("Ux", "Uy")])
            for variant, count in (("gauss", len(force)), ("both", kept)):
                if t < count:
                    for c, v in zip(("c11", "c12", "c21", "c22"), f):
                        save(OUT / variant / name / "F" / c / f"{t}.csv", v[cut])
        area = np.where(np.isfinite(x), pitch**2 * THICKNESS, np.nan)
        for variant, count in (("gauss", len(force)), ("both", kept)):
            for key, v in (("X", x[cut]), ("Y", y[cut]), ("area", area[cut]), ("FGlob", force[:count])):
                save(OUT / variant / name / f"{key}.csv", v)
        print(name, len(force), "steps,", kept, "kept", flush=True)


if __name__ == "__main__":
    main()
