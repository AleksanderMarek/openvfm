"""Which way the rolling direction leans in the real DC04 tests, from their strain fields.

    uv run --project scripts/dic python studies/dc04/lean.py [--real data/dc04_dic] [--output data/dc04_dic/lean.json]

The rule and the reasons are in `studies/dc04/protocol.md`. Real and simulated tests must have
the same regular grid. The simulated ones have the rolling direction at 90 - pull degrees from
x towards y, so a slope of 1 means this material angle and -1 its negative.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import convolve

SIGMA = 2.65


def read(file: Path) -> np.ndarray:
    return np.genfromtxt(file, delimiter=",")


def strain_of(x: np.ndarray, y: np.ndarray, displacements: np.ndarray) -> np.ndarray:
    """Logarithmic strain e11, e22, e12 (steps, 3, rows, columns) by planes with Gaussian
    weights, from Ux, Uy (steps, 2, rows, columns) on a regular grid with NaN outside."""
    ok = np.isfinite(x)
    near = np.arange(-8, 9)
    weight = np.exp(-0.5 * (near[:, None] ** 2 + near[None] ** 2) / SIGMA**2)

    def total(values: np.ndarray) -> np.ndarray:
        return convolve(np.where(ok, values, 0.0), weight, mode="constant")

    one = total(np.ones_like(x))
    mx, my = total(x) / one, total(y) / one
    xx, yy, xy = total(x * x) / one - mx**2, total(y * y) / one - my**2, total(x * y) / one - mx * my
    out = []
    for step in displacements:
        f = np.zeros((*x.shape, 2, 2))
        for i, u in enumerate(step):
            u = np.where(ok, u, 0.0)
            m = total(u) / one
            ux, uy = total(u * x) / one - m * mx, total(u * y) / one - m * my
            det = xx * yy - xy**2
            f[..., i, 0] = (ux * yy - uy * xy) / det
            f[..., i, 1] = (uy * xx - ux * xy) / det
        f += np.eye(2)
        f[~ok] = np.eye(2)
        value, vector = np.linalg.eigh(np.swapaxes(f, -1, -2) @ f)
        log = (vector * (0.5 * np.log(value))[..., None, :]) @ np.swapaxes(vector, -1, -2)
        log[~ok] = np.nan
        out.append([log[..., 0, 0], log[..., 1, 1], log[..., 0, 1]])
    return np.array(out)


def strain(folder: Path, steps: list[int] | None = None) -> np.ndarray:
    """`strain_of` a folder of displacements, on the smallest grid around the points."""
    x, y = read(folder / "X.csv"), read(folder / "Y.csv")
    keep = np.ix_(np.isfinite(x).any(1), np.isfinite(x).any(0))
    if steps is None:
        steps = range(len(list((folder / "Ux").glob("*.csv"))))
    u = [[read(folder / f"{n}/{t}.csv")[keep] for n in ("Ux", "Uy")] for t in steps]
    return strain_of(x[keep], y[keep], np.array(u))


def leaning(e: np.ndarray) -> np.ndarray:
    """The part which survives a turn by 180 degrees and changes sign in a mirror."""
    sign = np.array([1.0, 1.0, -1.0])[:, None, None]
    e = (e + e[..., ::-1, ::-1]) / 2
    return (e - sign * e[..., ::-1]) / 2


def level(e: np.ndarray) -> np.ndarray:
    return np.nanmedian(e[:, 1], axis=(1, 2))


def cosine(a: np.ndarray, b: np.ndarray) -> float:
    ok = np.isfinite(a) & np.isfinite(b)
    a, b = a[ok], b[ok]
    return float(a @ b / np.sqrt((a @ a) * (b @ b)))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--real", type=Path, default=Path("data/dc04_dic"))
    parser.add_argument("--simulated", type=Path, nargs="+", default=[Path("data/yld2000_dn"), Path("data/hill_dn")])
    parser.add_argument("--output", type=Path, default=Path("data/dc04_dic/lean.json"))
    args = parser.parse_args()
    np.seterr(divide="ignore", invalid="ignore")  # outside the specimen
    simulated, found = {}, {}
    for folder in args.simulated:
        for pull in (30, 45, 60):
            seeds = np.mean([strain(folder / f"dic{s}/{pull}") for s in (1, 2, 3)], 0)
            simulated[folder.name, pull] = level(seeds), leaning(seeds)
        size = {p: 1e6 * np.sqrt(np.nanmean(simulated[folder.name, p][1][-1] ** 2)) for p in (30, 45, 60)}
        print(f"{folder.name}: RMS of P at the last step, 1e-6: " + ", ".join(f"{p}: {v:.0f}" for p, v in size.items()))
    print("| Test | Material | Slope, median (range) over steps from 1% | Cosine, median (range) | RMS of P, 1e-6, last step | Asymmetry not in P |\n|---|---|---|---|---|---|")
    for test in sorted(p.name for p in args.real.iterdir() if (p / "Ux").exists() and "_" not in p.name):
        real = strain(args.real / test)
        levels, part = level(real), leaning(real)
        rest = (real[-1] - np.array([1, 1, -1.0])[:, None, None] * real[-1][..., ::-1]) / 2 - part[-1]
        rows = {}
        for folder in args.simulated:
            at, fields = simulated[folder.name, int(test[3:5])]
            s, c = [], []
            for value, p in zip(levels, part):
                if value < 0.01 or value > at[-1] * 1.02:
                    continue
                i = int(np.clip(np.searchsorted(at, value), 1, len(at) - 1))
                w = (value - at[i - 1]) / (at[i] - at[i - 1])
                q = (1 - w) * fields[i - 1] + w * fields[i]
                ok = np.isfinite(p) & np.isfinite(q)
                a, b = p[ok], q[ok]
                s.append(a @ b / (b @ b))
                c.append(a @ b / np.sqrt((a @ a) * (b @ b)))
            rows[folder.name] = {"slope": s, "cosine": c}
            print(f"| {test} | {folder.name} | {np.median(s):+.2f} ({min(s):+.2f} to {max(s):+.2f}) | {np.median(c):+.2f} ({min(c):+.2f} to {max(c):+.2f}) | {1e6 * np.sqrt(np.nanmean(part[-1] ** 2)):.0f} | {1e6 * np.sqrt(np.nanmean(rest**2)):.0f} |")
        every = np.concatenate([r["slope"] for r in rows.values()])
        one_sign = abs(np.sign(every).sum()) == len(every)
        strong = all(np.median(np.abs(r["cosine"])) >= 0.5 for r in rows.values())
        found[test] = {"sign": int(np.sign(np.median(every))), "clear": bool(one_sign and strong), **rows}
        print(f"  -> {test}: {'clear' if found[test]['clear'] else 'unclear'}, sign {found[test]['sign']:+d}")
    print("\nCosine of P, mean of the last six steps, between repeats of an angle. No material enters:")
    parts = {}
    for test in found:
        count = len(list((args.real / test / "Ux").glob("*.csv")))
        parts[test] = np.nanmean(leaning(strain(args.real / test, list(range(count - 6, count)))), 0)
        found[test]["part"] = np.round(np.nan_to_num(parts[test]) * 1e6).astype(int).tolist()
    for a in parts:
        for b in (b for b in parts if b > a and b[:5] == a[:5]):
            print(f"{a}, {b}: {cosine(parts[a], parts[b]):+.2f}")
    args.output.write_text(json.dumps(found, indent=1) + "\n")


if __name__ == "__main__":
    main()
