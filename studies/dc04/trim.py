"""Notched tests stopped earlier, or without their early load steps in the cost: folders with
links to the load steps, and the table.

    P="uv run --project scripts/fe python studies/dc04/trim.py"
    $P real                 # data/dc04_like_trim45, 54, 70 from data/dc04_dic
    $P simulated FOLDER     # data/dc04_hardening/<truth>_<route>-trim45 ... from another such folder
    $P table

A test stops at the load step where 45, 54 or 70% of its plastic work was done below 5 MPa.
The folders `from0`, `from5` and `from10` have the whole test and `first.csv`, the first load step
which counts: the one where the median plastic work of the points reaches 5 or 10 MPa.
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
STARTS = 0, 5, 10  # MPa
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


def late_only(old: Path, folder: str, test: str, work: np.ndarray) -> list[int]:
    """`<folder>-from5/<test>` and so on; the first load step which counts in each."""
    middle = np.median(work, axis=1)
    firsts = [0 if w == 0 else int(np.argmax(middle >= w)) for w in STARTS]
    for w, first in zip(STARTS, firsts):
        new = ROOT / "data" / f"{folder}from{w}" / test
        link(old, new, len(work))
        (new / "first.csv").write_text(f"{first}\n")
    return firsts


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
            firsts = late_only(ROOT / "data/dc04_dic" / test, "dc04_like_", test, work)
            print(f"{test} counts from step {firsts} for {STARTS} MPa")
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
            firsts = late_only(source / route / pull, f"dc04_hardening/{route}-", pull, work)
            if route.endswith("exact"):
                print(f"{truth} {pull} counts from step {firsts} for {STARTS} MPa")
            for s, steps in last_steps(work, d["area"]).items():
                link(source / route / pull, h.OUT / f"{route}-trim{s}" / pull, steps)
                if route.endswith("exact"):
                    print(f"{truth} {pull} {s}%: {steps} of {len(work)} steps, "
                          f"median work {np.median(work[steps - 1]):.1f} MPa (whole {np.median(work[-1]):.1f})")


def table() -> None:
    folder = ROOT / "target/dc04_yld2000"
    rows = [("real", g) for g in SETS] + [(f"dc04_hardening/{r}", "30+45+60") for r in ROUTES]
    print("model, tests, load steps | r at 0, 45, 90 | s45/s0, sb/s0 | converged, same | SSR")
    for model in ("yld", "bulgelaw"):
        for name, group in rows:
            for s in ("whole", *(f"trim{s}" for s in SHARES), *(f"from{w}" for w in STARTS)):
                source = name if s == "whole" else f"dc04_like_{s}" if name == "real" else f"{name}-{s}"
                path = folder / f"{source.replace('/', '_')}-{model}-half-{group}.csv"
                if not path.exists():
                    continue
                starts = list(csv.reader(path.read_text().splitlines()[1:]))
                v = ev.properties(h.fitted(path, model)[0].at(0.01))
                print(f"{model:8s} {name.split('/')[-1]:13s} {group:8s} {s:6s} | {v[4]:.2f} {v[5]:.2f} {v[6]:.2f} | "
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
