"""The test and its fit: what the pictures show."""

import json
import statistics
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import matplotlib
import numpy as np
import vfm_rust as vfm

ROOT = Path(__file__).resolve().parents[2]
sys.path += [str(ROOT / "scripts" / part) for part in ("stress_states", "fe")]
matplotlib.use("Agg")
import stress_states as tool  # noqa: E402
from matplotlib.colors import (  # noqa: E402
    LinearSegmentedColormap,
    PowerNorm,
)
from outline import Outline  # noqa: E402

LONGEST = 1.0  # s: the words in the picture say less, for the median time of a fit
FURTHEST = 0.01  # largest difference between the fitted and the true surface

START = [300, 1000, 0.6] + [1.0] * 7  # an isotropic material, much too strong
LOWER = [10, 10, 0.05] + [0.3] * 7
UPPER = [2000, 10_000, 1] + [3.0] * 7
UPDATE = (0.1, 1.5)  # of the virtual fields, as `--update selective:0.1,1.5`
FLOW_STRAIN = 0.05
LEAST = 0.002  # plastic strain of the points shown

SHEAR = np.sqrt(3)  # stretches the shear axis: a von Mises surface is then an ellipsoid
STRAIN = PowerNorm(0.6, 0, 0.15, clip=True)  # more colours for small strain


@dataclass(frozen=True)
class Theme:
    ink: str
    grip: str
    dark: bool
    strain: LinearSegmentedColormap


THEMES = {
    "dark": Theme(
        "#f0f6fc",
        "#3d444d",
        True,
        LinearSegmentedColormap.from_list(
            "dark", ["#2f1d69", "#74238f", "#bd3781", "#f0605a", "#fea25c", "#fdeaa5"]
        ),
    ),
    "light": Theme(
        "#1f2328",
        "#d5dae0",
        False,
        LinearSegmentedColormap.from_list(
            "light", ["#fce2b4", "#fba862", "#ee5f5e", "#b8327f", "#6a1f8a", "#2a1158"]
        ),
    ),
}


# --- The test and its fit -----------------------------------------------------------------


@dataclass
class Test:
    outline: Outline
    x: np.ndarray
    y: np.ndarray
    strain: np.ndarray  # equivalent, last step
    guess: tool.Surface  # where the optimiser starts
    surface: tool.Surface  # fitted
    shown: np.ndarray  # of the points: has yielded, and lies on the surface
    stress: np.ndarray  # (points shown, 3), axes of the solid


def equivalent_strain(f: np.ndarray) -> np.ndarray:
    """Von Mises, from the logarithmic strain, at constant volume."""
    inside = np.isfinite(f).all((-2, -1))
    c = np.swapaxes(f, -1, -2) @ f
    squares = np.linalg.eigvalsh(np.where(inside[..., None, None], c, np.eye(2)))
    a, b = np.moveaxis(np.log(squares) / 2, -1, 0)
    return np.where(inside, np.sqrt(4 / 3 * (a * a + a * b + b * b)), np.nan)


def size(surface: tool.Surface) -> float:
    return float(surface.flow_stress(np.array([FLOW_STRAIN]))[0])


def difference(fitted: tool.Surface, true: tool.Surface) -> float:
    """Largest relative one between the two surfaces, in any direction of stress."""
    a, b = np.meshgrid(np.linspace(0, 2 * np.pi, 181), np.linspace(0, np.pi / 2, 46))
    way = np.stack([np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)], -1)
    ratio = (size(fitted) / fitted.equivalent(way)) / (
        size(true) / true.equivalent(way)
    )
    return float(abs(ratio - 1).max())


def read(folder: Path, repeats: int, check_time: bool) -> Test:
    needed = ["model.json", "X.csv", "Y.csv", "area.csv", "FGlob.csv", "F/c11"]
    if missing := [n for n in needed if not (folder / n).exists()]:
        raise SystemExit(
            f"{folder} has no {', '.join(missing)}. The picture needs this simulated test: "
            "make it with studies/specimens/run_fe.sh, or give the folder with the specimens."
        )
    x, y, area = (tool.read_grid(folder / f"{n}.csv") for n in ("X", "Y", "area"))
    steps = tool.steps_in(folder / "F/c11")
    parts = [
        tool.read_steps(folder / f"F/c{ij}", steps) for ij in ("11", "12", "21", "22")
    ]
    f = np.stack(parts, -1).reshape(steps, *x.shape, 2, 2)
    force = tool.read_grid(folder / "FGlob.csv").ravel()
    model = json.loads((folder / "model.json").read_text())
    truth = model["material"]
    elasticity = {"youngs_modulus": truth["e"], "poisson_ratio": truth["nu"]}

    material = vfm.Material("yld2000-rolling", "ludwik")
    problem = vfm.Problem.large_deformation(
        f, x, y, area, force, material_angle=truth["angle"], **elasticity
    )
    problem.set_fields("total")

    def fit() -> vfm.Fit:
        return vfm.identify(
            problem,
            material,
            START,
            lower=LOWER,
            upper=UPPER,
            update=UPDATE,
        )

    def surface(values) -> tool.Surface:
        named = dict(zip(material.names, map(float, values)))
        return tool.Surface("yld2000-rolling", "ludwik", named)

    times = []
    for _ in range(repeats):
        begin = time.perf_counter()
        best = fit()
        times.append(time.perf_counter() - begin)
    points = int(np.isfinite(f[0, ..., 0, 0]).sum())
    print(f"{folder}: {points} points, {steps} load steps\n  {best}")
    print(
        f"  time of the fit: min {min(times):.3f} s, median {statistics.median(times):.3f} s "
        f"of {repeats}, {vfm.threads()} threads, {vfm.backend()}"
    )
    if not best.converged:
        raise SystemExit("the fit did not converge")
    if check_time and statistics.median(times) >= LONGEST:
        raise SystemExit("the fit is not under a second here, see --no-time-check")

    fitted = surface(best.values)
    names = ["Y0", "K", "n", *(f"a{i}" for i in range(1, 9))]
    values = [truth["y0"], truth["k"], truth["n"], *truth["alphas"]]
    true = tool.Surface("yld2000", "ludwik", dict(zip(names, values)))
    furthest = difference(fitted, true)
    print(f"  largest difference from the true yield surface: {furthest:.2%}")
    if furthest > FURTHEST:
        raise SystemExit("the fitted surface is not that of the FE model")

    guess = surface(START)
    print(f"  size of the first guess: {size(guess) / size(fitted):.3f} times the fit")

    states = tool.states_of(f, x, y, area, fitted, truth["angle"], elasticity)
    stress = states.normalised(fitted)
    yielded = states.plastic_strain[-1] > LEAST
    shown = yielded & (fitted.equivalent(stress) > 0.99)
    print(f"  {shown.sum()} points shown, {(yielded & ~shown).sum()} have unloaded")
    return Test(
        Outline.read(model["sheet"]["outline"]),
        x,
        y,
        equivalent_strain(f[-1]),
        guess,
        fitted,
        shown,
        stress[shown] * [1, 1, SHEAR],
    )


def value(surface: tool.Surface, points: np.ndarray) -> np.ndarray:
    return surface.equivalent(points / [1, 1, SHEAR])


def normals(surface: tool.Surface, points: np.ndarray) -> np.ndarray:
    h = 1e-4 * np.eye(3)
    slope = [value(surface, points + d) - value(surface, points - d) for d in h]
    found = np.stack(slope, -1)
    return found / np.linalg.norm(found, axis=-1, keepdims=True)
