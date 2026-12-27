"""Notched tests stopped earlier: folders with links to the first load steps, and the table.

    P="uv run --project scripts/fe python studies/dc04/trim.py"
    $P real                 # data/dc04_like_trim45, 54, 70 from data/dc04_dic
    $P simulated FOLDER     # data/dc04_hardening/<truth>_<route>-trim45 ... from another such folder
    $P table

A test stops at the load step where 45, 54 or 70% of its plastic work was done below 5 MPa.
Then `dc04_yld2000 fit dc04_like_trim54 yld half set1`, or `dc04_hardening/full_exact-trim54
yld half 30+45+60`. Question, reading and expectations: last part of `protocol.md`.
"""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

import hardening as h
from hardening import ROOT, ev

SHARES = 45, 54, 70
LOW = 5.0
SETS = {"set1": ("DN-30-2", "DN-45-3", "DN-60-2"), "set2": ("DN-30-1", "DN-45-1", "DN-60-1")}
ROUTES = "full_exact", "early_exact", "fixed_exact", *(f"{t}_noisy{s}" for t in ("full", "fixed") for s in (1, 2, 3))


def low_share(work: np.ndarray, area: np.ndarray) -> np.ndarray:
    """Share of all plastic work up to each load step which was done below `LOW`, MPa."""
    whole = np.vstack([0 * work[:1], work])
    total = np.cumsum((np.diff(whole, axis=0) * area).sum(1))
    low = np.cumsum((np.diff(np.minimum(whole, LOW), axis=0) * area).sum(1))
    return low / np.where(total > 0, total, np.nan)


def last_steps(work: np.ndarray, area) -> dict[int, int]:
    """Number of load steps to keep for each of `SHARES`."""
    share = low_share(work, area)
    return {s: int(np.nanargmin(abs(share - s / 100))) + 1 for s in SHARES}


def link(old: Path, new: Path, steps: int) -> None:
    for path in sorted(old.rglob("*.csv")):
        if path.stem.isdigit() and int(path.stem) >= steps:
            continue
        place = new / path.relative_to(old)
        place.parent.mkdir(parents=True, exist_ok=True)
        if path.name == "FGlob.csv":
            place.write_text("\n".join(path.read_text().splitlines()[:steps]) + "\n")
        elif not place.exists():
            place.symlink_to(path.resolve())


def work_of(test: str) -> np.ndarray:
    """Plastic work (steps, points) of a measured test, MPa."""
    import polar
    import weights

    f, *_ = weights.gradients(ROOT / "data/dc04_dic" / test)
    values = [*weights.LAW, *polar.bulged("real-bulgelaw-half-set1.csv")[4:]]
    p = weights.solve(values, f, 90 - float(test[3:5]))[2]
    y0, k, n = weights.LAW
    return y0 * p + k * p ** (n + 1) / (n + 1)


def real() -> None:
    tests = [t for group in SETS.values() for t in group]
    with ProcessPoolExecutor(6) as pool:
        for test, work in zip(tests, pool.map(work_of, tests)):
            share = low_share(work, 1.0)
            for s, steps in last_steps(work, 1.0).items():
                link(ROOT / "data/dc04_dic" / test, ROOT / f"data/dc04_like_trim{s}" / test, steps)
                print(f"{test} {s}%: {steps} of {len(work)} steps, share {share[steps - 1]:.2f} "
                      f"(whole {share[-1]:.2f}), median work {np.median(work[steps - 1]):.1f} MPa, "
                      f"95% below {np.quantile(work[steps - 1], 0.95):.1f} (whole {np.median(work[-1]):.1f})")


def simulated(source: Path) -> None:
    for route in ROUTES:
        truth = route.split("_")[0]
        for pull in ("30", "45", "60"):
            d = np.load(source / f"p-{truth}-{pull}.npz")
            work = h.material(truth, 0).work(d["p"])
            for s, steps in last_steps(work, d["area"]).items():
                link(source / route / pull, h.OUT / f"{route}-trim{s}" / pull, steps)
                if route.endswith("exact"):
                    print(f"{truth} {pull} {s}%: {steps} of {len(work)} steps, "
                          f"median work {np.median(work[steps - 1]):.1f} MPa (whole {np.median(work[-1]):.1f})")


def table() -> None:
    folder = ROOT / "target/dc04_yld2000"
    rows = [("real", g) for g in SETS] + [(f"dc04_hardening/{r}", "30+45+60") for r in ROUTES]
    print("model, tests, % of work below 5 MPa | r at 0, 45, 90 | s45/s0, sb/s0 | converged, same | SSR")
    for model in ("yld", "bulgelaw"):
        for name, group in rows:
            for s in ("whole", *SHARES):
                source = name if s == "whole" else f"dc04_like_trim{s}" if name == "real" else f"{name}-trim{s}"
                path = folder / f"{source.replace('/', '_')}-{model}-half-{group}.csv"
                if not path.exists():
                    continue
                starts = list(csv.reader(path.read_text().splitlines()[1:]))
                v = ev.properties(h.fitted(path, model)[0].at(0.01))
                print(f"{model:8s} {name.split('/')[-1]:13s} {group:8s} {s!s:5s} | {v[4]:.2f} {v[5]:.2f} {v[6]:.2f} | "
                      f"{v[1]:.3f} {v[3]:.3f} | {sum(r[0] == '1' for r in starts)} "
                      f"{sum(r[1] == '1' for r in starts)} | {float(starts[0][2]):.2e}")


if __name__ == "__main__":
    match sys.argv[1:]:
        case ["real"]:
            real()
        case ["simulated", folder]:
            simulated(Path(folder).resolve())
        case ["table"]:
            table()
        case _:
            raise SystemExit(__doc__)
