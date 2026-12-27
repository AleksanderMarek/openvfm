"""Lowest cost against r at 45 degrees and against the biaxial stress ratio, notched tests.

    P="uv run --project scripts/fe --with matplotlib python studies/dc04/curve.py"
    $P table
    $P plot FILE.png

Reads `target/dc04_yld2000/curve-*.csv` of `dc04_yld2000 curve`, for example

    dc04_yld2000 curve real set1 r45 1.38 1.1 1.2 1.3 1.38 1.5 1.6 1.7 1.8 1.94 2.1 2.3 2.5
    dc04_yld2000 curve dc04_hardening/fixed_noisy1 30+45+60 biaxial 1.08 0.95 1 1.04 1.08 1.13 1.2

Question, reading and expectations: last part of `protocol.md`.
"""

import csv
import sys
from pathlib import Path

import numpy as np

FOLDER = Path(__file__).resolve().parents[2] / "target/dc04_yld2000"
RUNS = {
    "Real DC04 tests": [("real", "set1"), ("real", "set2")],
    "Simulated, changing surface": [(f"dc04_hardening_full_{r}", "30+45+60") for r in ("noisy1", "noisy2", "noisy3", "exact")],
    "Simulated, fixed surface": [(f"dc04_hardening_fixed_{r}", "30+45+60") for r in ("noisy1", "noisy2", "noisy3", "exact")],
}
PROPERTIES = {"r45": ("r at 45 degrees", 1.38), "biaxial": ("biaxial stress / stress at 0 degrees", 1.13)}


def curves(name: str, group: str, which: str) -> dict[str, tuple[np.ndarray, tuple[float, float]]]:
    """For the fields of the free and of the held fit: values and SSR, and the lowest point."""
    path = FOLDER / f"curve-{name}-{which}-{group}.csv"
    if not path.exists():
        return {}
    out = {}
    rows = list(csv.reader(path.read_text().splitlines()[1:]))
    for fields in ("free", "held"):
        points = [(float(r[1]), float(r[2])) for r in rows if r[0] == fields]
        out[fields] = np.array(sorted(p for p in points if np.isfinite(p[1]))).T, points[0]
    return out


def table() -> None:
    for which, (label, target) in PROPERTIES.items():
        print(f"{label}: lowest at, SSR there, SSR at {target}, ratio; SSR 0.2 (r) or 0.05 below and above the lowest")
        for title, runs in RUNS.items():
            for name, group in runs:
                for fields, ((x, y), (at, low)) in curves(name, group, which).items():
                    d = 0.2 if which == "r45" else 0.05
                    near = [np.interp(v, x, y) / low for v in (at - d, at + d)]
                    print(f"  {title:28s} {name.split('_')[-1]:7s} {group:8s} {fields}: {at:.3f} {low:.3e} "
                          f"{np.interp(target, x, y):.3e} {np.interp(target, x, y) / low:.2f}; {near[0]:.2f} {near[1]:.2f}")


def plot(target: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 3, figsize=(12, 7), sharey=True, sharex="row", layout="constrained")
    for row, (which, (label, truth)) in zip(axes, PROPERTIES.items()):
        for ax, (title, runs) in zip(row, RUNS.items()):
            ax.axvline(1.35 if which == "r45" and "fixed" in title else truth, color="#8a8a8a", lw=1.2, ls=":")
            for i, (name, group) in enumerate(r for r in runs if "exact" not in r[0]):
                for fields, ((x, y), (at, low)) in curves(name, group, which).items():
                    x, y = np.append(x, at), np.append(y, low)
                    x, y = x[np.argsort(x)], y[np.argsort(x)]
                    colour = "#257de0" if fields == "free" else "#f47230"
                    text = {"free": "fields frozen at the free fit", "held": "fields frozen at the held fit"}[fields]
                    ax.plot(x, y / low, color=colour, lw=1.8, alpha=0.85, label=None if i else text)
                    ax.plot(at, 1, "o", color=colour, ms=7, mec="white")
            ax.set(xlabel=label, yscale="log", ylim=(0.93, 8))
            ax.set_yticks([1, 2, 5], ["1", "2", "5"])
            ax.minorticks_off()
            ax.grid(axis="y", color="#e3e3e3")
            ax.spines[["top", "right"]].set_visible(False)
            if which == "r45":
                ax.set_title(title + (", noise" if "Sim" in title else ""), loc="left", fontsize=12, weight="bold")
        row[0].set_ylabel("Cost / lowest cost")
    axes[0, 0].legend(frameon=False, loc="upper right", fontsize=10)
    fig.savefig(target, dpi=130)


if __name__ == "__main__":
    match sys.argv[1:]:
        case ["table"]:
            table()
        case ["plot", target]:
            plot(Path(target))
        case _:
            raise SystemExit(__doc__)
