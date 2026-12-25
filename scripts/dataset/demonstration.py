"""Figure of `docs/yld2000-demonstration.md`: runs the solver on the dataset and draws.

uv run --project scripts/stress_states scripts/dataset/demonstration.py
"""

import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/stress_states"))
from stress_states import _yld2000, turned  # noqa: E402

DATA = ROOT / "data/vfm_dataset_1.0/yld2000"
OUTPUT = ROOT / "docs/figures/yld2000-demonstration.png"
# As in the README of the dataset.
ALPHAS = (1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010)
Y0, K, N, P = 164.0, 459.0, 0.43, 0.002
INK, MUTED, GRID = "#191919", "#666666", "#e4e4e4"
YLD, HILL = "#257de0", "#f47230"
# Without the palest part, so that small strain stands out from the page.
BLUES = ListedColormap(matplotlib.colormaps["Blues"](np.linspace(0.3, 1, 256)))


def truth(angle: float) -> tuple[float, float]:
    """Yield stress at a plastic strain of 0.002 in tension at `angle`, and r."""
    along = turned(np.array([1.0, 0.0, 0.0]), -angle)
    f = float(_yld2000(ALPHAS, 6, *along))

    def slope(direction: np.ndarray) -> float:
        d = 1e-5 * direction
        ends = (_yld2000(ALPHAS, 6, *(along + s * d)) for s in (1, -1))
        return float(np.subtract(*ends)) / 2e-5

    width = slope(turned(np.array([0.0, 1.0, 0.0]), -angle))
    # The strain through the thickness is minus the sum of the two in the plane.
    return (Y0 + K * (P / f) ** N) / f, -width / (f + width)


def fitted(criterion: str) -> np.ndarray:
    """Angle, yield stress and r of the best fit, from the table of the program."""
    command = ["target/release/vfm_rust", DATA, "--yield", criterion]
    command += ["--hardening", "ludwik", "--fields", "total"]
    done = subprocess.run(command, cwd=ROOT, check=True, capture_output=True, text=True)
    print(done.stdout)
    table = done.stdout.split("tension, by the angle")[1].splitlines()[2:9]
    return np.array([[float(v) for v in row.split()] for row in table])[:, [0, 2, 3]]


def grid(name: str) -> np.ndarray:
    return np.genfromtxt(DATA / "45" / name, delimiter=",")


def main() -> None:
    fits = {"yld2000": fitted("yld2000"), "hill48": fitted("hill48")}
    plt.rcParams.update(
        {"font.size": 10, "text.color": INK, "axes.labelcolor": MUTED}
        | {"xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": GRID}
    )
    figure, axes = plt.subplots(
        1, 3, figsize=(12, 4.3), width_ratios=(1.25, 1, 1), layout="constrained"
    )
    field, *plots = axes
    rows = slice(8, -8)
    x, y = grid("X.csv")[rows], grid("Y.csv")[rows]
    strain = 100 * (grid("F/c22/49.csv")[rows] - 1)
    columns, lines = np.nanmean(x, 0), np.nanmean(y, 1)
    columns, lines = columns - columns.mean(), lines - lines.mean()
    image = field.pcolormesh(
        columns, lines, strain, cmap=BLUES, vmin=0, rasterized=True
    )
    # The sheet ends half a cell beyond its outermost points.
    inside = np.pad(~np.isnan(strain), 1).astype(float)
    pitch = columns[1] - columns[0]
    around = [
        np.r_[v[0] - s, v, v[-1] + s]
        for v, s in ((columns, pitch), (lines, np.diff(lines)[0]))
    ]
    field.contour(*around, inside, levels=[0.5], colors=MUTED, linewidths=0.8)
    field.set_aspect("equal")
    field.spines[:].set_visible(False)
    field.set(xlabel="x, mm", ylabel="y, mm (pull)")
    field.set_title("Measured strain along the pull, %")
    figure.colorbar(image, ax=field, location="bottom", shrink=0.7, aspect=30)

    angles = np.linspace(0, 90, 181)
    curve = np.array([truth(a) for a in angles])
    names = ("Yield stress at 0.2% plastic strain, MPa", "r-value")
    for k, (ax, name) in enumerate(zip(plots, names)):
        ax.plot(angles, curve[:, k], color=INK, lw=2, label="truth")
        for fit, color, mark, label in (
            ("yld2000", YLD, "o", "fit with Yld2000-2D"),
            ("hill48", HILL, "s", "fit with Hill48"),
        ):
            table = fits[fit]
            ax.plot(table[:, 0], table[:, k + 1], color=color, lw=1.2, ls=":")
            ax.plot(
                *(table[:, 0], table[:, k + 1], mark),
                **{"color": color, "ms": 8, "mec": "white", "mew": 1.5, "label": label},
            )
        ax.set_title(name)
        ax.set_xlabel("angle from the rolling direction, degrees")
        ax.set_xticks(range(0, 91, 15))
        ax.grid(color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0)
    plots[0].legend(frameon=False, loc="lower right")
    figure.savefig(OUTPUT, dpi=130, facecolor="white")
    for a in (0, 45, 90):
        print(a, "truth %.2f %.3f" % truth(a))


if __name__ == "__main__":
    main()
