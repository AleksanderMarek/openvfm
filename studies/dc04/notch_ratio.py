"""The r-value which the strain beside the notches shows directly, without any identification.

    uv run --project scripts/dic python studies/dc04/notch_ratio.py

At the free edge of a notch, at half height, the stress is nearly uniaxial along the pull. The
plastic width strain over the plastic thickness strain is then close to the r-value at the pull
angle. The mean within 1 mm of the edge is too low, because the stress turns biaxial inside, but
by the same amount in every test with the same shape, region and strain fit. So the simulated
tests, whose r is known, show how to read the real ones. Needs data/dc04_dic, dc04_matchid,
yld2000_dn and hill_dn.
"""

import json
from pathlib import Path

import numpy as np

from lean import read, strain

E, NU = 200e3, 0.3
DOGBONES = {30: 1.47, 45: 1.35, 60: 1.51}  # Yld2000-2D of dogbones and bulge, 10 MPa
HILL = 174.3, 176.7, 190.5, 106.3  # s11, s22, s33, s12 of data/hill_dn
REAL = "30-1 30-2 30-3 45-1 45-2 45-3 45-4 60-1 60-2 60-3".split()
POOR = {"30-2", "45-1", "45-2", "60-2"}
BENT = {"30-3", "45-2", "60-3"}


def hill(angle: float) -> float:
    s11, s22, s33, s12 = (HILL[0] / s for s in HILL)
    f, g, h = (s22**2 + s33**2 - 1) / 2, (s33**2 + 1 - s22**2) / 2, (1 + s22**2 - s33**2) / 2
    n = s12**2 / 2
    s, c = np.sin(np.radians(angle)) ** 2, np.cos(np.radians(angle)) ** 2
    return (h + (2 * n - f - g - 4 * h) * s * c) / (f * s + g * c)


def beside(folder: Path, levels: tuple[float, float] = (0.05, 0.12)) -> tuple[float, float, float]:
    """r at the left and right notch, mean of the load steps with these strains; largest strain."""
    x, y = read(folder / "X.csv"), read(folder / "Y.csv")
    keep = np.ix_(np.isfinite(x).any(1), np.isfinite(x).any(0))
    return beside_in(x[keep], y[keep], strain(folder), levels)


def beside_in(
    x: np.ndarray, y: np.ndarray, strains: np.ndarray, levels: tuple[float, float] = (0.05, 0.12)
) -> tuple[float, float, float]:
    """`beside` for strains (steps, 3, rows, columns) at x, y."""
    x, y = x - (np.nanmin(x) + np.nanmax(x)) / 2, y - (np.nanmin(y) + np.nanmax(y)) / 2
    near = (np.abs(y) < 1) & (np.hypot(np.abs(x) - 22.5, y) - 11 < 1)
    out, top = [], 0.0
    for e in strains:
        both = []
        for side in (-1, 1):
            at = near & (np.sign(x) == side)
            across, along = e[0][at].mean(), e[1][at].mean()
            stress = 164 + 459 * max(along, 0) ** 0.43
            width, pull = across + NU * stress / E, along - stress / E
            both.append((along, -width / (pull + width)))
        level = np.mean([b[0] for b in both])
        top = max(top, level)
        if levels[0] <= level <= levels[1]:
            out.append([b[1] for b in both])
    return *np.mean(out, 0), top


def main() -> None:
    np.seterr(divide="ignore", invalid="ignore")
    known, shown = [], []
    print("| Simulated test | True r | Shown, mean of three seeds (range) |\n|---|---|---|")
    for folder, truth in (("yld2000_dn", DOGBONES), ("hill_dn", {p: hill(p) for p in (30, 45, 60)})):
        for pull, r in truth.items():
            seeds = [np.mean(beside(Path(f"data/{folder}/dic{s}/{pull}"))[:2]) for s in (1, 2, 3)]
            known.append(r)
            shown.append(np.mean(seeds))
            print(f"| {folder}, {pull} | {r:.2f} | {shown[-1]:.3f} ({min(seeds):.3f} to {max(seeds):.3f}) |")
    slope, start = np.polyfit(known, shown, 1)
    rest = np.array(shown) - slope * np.array(known) - start
    print(f"\nshown = {start:.3f} + {slope:.3f} r, largest rest {np.abs(rest).max():.3f}\n")
    found = {}
    print("| Real test | Left, right | Mean | r read with the line | From MatchID displacements |\n|---|---|---|---|---|")
    for name in REAL:
        left, right, _ = beside(Path(f"data/dc04_dic/DN-{name}"))
        other = Path(f"data/dc04_matchid/DN-{name}")
        second = np.mean(beside(other)[:2]) if other.exists() else np.nan
        r, r2 = ((v - start) / slope for v in ((left + right) / 2, second))
        found[name] = {"left": left, "right": right, "r": r, "matchid": None if np.isnan(r2) else r2}
        note = (", poor calibration" if name in POOR else "") + (", bent" if name in BENT else "")
        print(f"| DN-{name}{note} | {left:.2f}, {right:.2f} | {(left + right) / 2:.2f} | {r:.2f} | {'' if np.isnan(r2) else f'{r2:.2f}'} |")
    for pull in (30, 45, 60):
        sound = [v["r"] for k, v in found.items() if k.startswith(str(pull)) and k not in BENT]
        print(f"{pull} degrees, sound tests: mean {np.mean(sound):.2f}, from {min(sound):.2f} to {max(sound):.2f}; dogbones {DOGBONES[pull]:.2f}")
    bands = (0.02, 0.04), (0.04, 0.06), (0.06, 0.09), (0.08, 0.12)
    print("\nDoes it depend on the strain? Shown r between " + ", ".join(f"{100 * a:.0f} and {100 * b:.0f}%" for a, b in bands))
    for name in ["30-1", "45-3", "45-4", "60-1"]:
        print(f"DN-{name}: " + ", ".join(f"{np.mean(beside(Path(f'data/dc04_dic/DN-{name}'), b)[:2]):.2f}" for b in bands))
    for file in sorted(Path("data/dc04/reference").glob("DB-*.csv")):
        along, across, _ = np.genfromtxt(file, delimiter=",", skip_header=1).T
        r = []
        for a, b in bands:
            use = (along > a) & (along < b)
            k = (along[use] @ across[use]) / (along[use] @ along[use])
            r.append(-k / (1 + k))
        print(f"{file.stem}, slope there: " + ", ".join(f"{v:.2f}" for v in r))
    Path("data/dc04_dic/notch_ratio.json").write_text(json.dumps({"known": known, "shown": shown, "slope": slope, "start": start, "tests": found}))


if __name__ == "__main__":
    main()
