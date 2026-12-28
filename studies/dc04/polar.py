"""Difference of two yield surfaces over all plane stress states, as eq. 30 and Fig. 28 of the
2020 paper: distance from the origin at azimuth beta (s11, s22) and elevation psi (s12),
relative to the dogbone and bulge set. Surfaces in MPa at 4.4% plastic strain (10 MPa of work).

    uv run --project scripts/overview python studies/dc04/polar.py
"""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
FITS = ROOT / "target/dc04_yld2000"
STRAIN = 0.044
L = [164, 459, 0.43]


def terms(s, a):
    s11, s22, s12 = s
    a1, a2, a3, a4, a5, a6, a7, a8 = a
    x11, x22, x12 = (2 * a1 * s11 - a1 * s22) / 3, (2 * a2 * s22 - a2 * s11) / 3, a7 * s12
    y11 = ((8 * a5 - 2 * a3 - 2 * a6 + 2 * a4) * s11 + (4 * a6 - 4 * a4 - 4 * a5 + a3) * s22) / 9
    y22 = ((4 * a3 - 4 * a5 - 4 * a4 + a6) * s11 + (8 * a4 - 2 * a6 - 2 * a3 + 2 * a5) * s22) / 9
    y12 = a8 * s12
    split = lambda p, q, t: ((p + q) / 2 + (r := np.sqrt(((p - q) / 2) ** 2 + t**2)), (p + q) / 2 - r)
    (x1, x2), (y1, y2) = split(x11, x22, x12), split(y11, y22, y12)
    return abs(x1 - x2), abs(2 * y2 + y1), abs(2 * y1 + y2)


def phi(s, a, m=6):
    return (sum(t**m for t in terms(np.asarray(s, float), a)) / 2) ** (1 / m)


def eight(rest):
    b = 2 - sum(t**6 for t in terms(np.array([1.0, 0, 0]), [0.0, *rest])[1:])
    # |X1 - X2| in uniaxial tension is (2 a1 + a2) / 3.
    return [(3 * b ** (1 / 6) - rest[0]) / 2, *rest]


def surface(p, d):
    return (p[0] + p[1] * STRAIN ** p[2]) / phi(d, p[3:])


def r_value(a, deg):
    c, s, h = np.cos(np.radians(deg)), np.sin(np.radians(deg)), 1e-6
    v = np.array([c * c, s * s, c * s])
    g = [(phi(v + h * e, a) - phi(v - h * e, a)) / (2 * h) for e in np.eye(3)]
    width = g[0] * s * s + g[1] * c * c - g[2] * s * c
    return -width / (g[0] + g[1])


def stored(name, whole=True):
    v = [float(x) for x in (FITS / name).read_text().splitlines()[1].split(",")[4:]]
    return v[:3] + eight(v[3:]) if whole else v


def biaxial(a, h=1e-6):
    g = [phi(np.array([1, 1, 0]) + h * e, a) - phi(np.array([1, 1, 0]) - h * e, a) for e in np.eye(3)]
    return np.array([1 / phi([1, 1, 0], a), g[1] / g[0]])


def bulged(name):
    """A fit through the bulge test: alpha 3 and 6 follow from it, as in `yld2000.rs`."""
    *law, a2, a4, a5, a7, a8 = stored(name, whole=False)
    of = lambda v: eight([a2, v[0], a4, a5, v[1], a7, a8])
    at = np.array([a4 - 0.125, 4 * a5 - 2.812])
    for _ in range(50):
        miss = np.array([1.130, 0.77]) - biaxial(of(at))
        slope = np.array([(biaxial(of(at + 1e-5 * e)) - biaxial(of(at - 1e-5 * e))) / 2e-5 for e in np.eye(2)]).T
        step = np.linalg.solve(slope, miss)
        at = at + step * min(1, 0.1 / abs(step).max())
    assert abs(miss).max() < 1e-6
    return law + of(at)


SETS = {
    "OpenVFM, set 1": stored("real-yld-half-set1.csv"),
    "OpenVFM, set 1 + bulge": bulged("real-bulgelaw-half-set1.csv"),
    "OpenVFM, set 2 + bulge": bulged("real-bulgelaw-half-set2.csv"),
    "Paper, set 1": L + [1.120, 0.979, 0.913, 0.900, 0.930, 1.067, 1.009, 0.857],
    "Paper, set 1 + bulge": L + [1.090, 0.982, 0.752, 0.902, 0.920, 0.900, 0.977, 0.968],
    "Paper, set 2 + bulge": L + [1.104, 0.945, 0.752, 0.903, 0.922, 0.894, 0.981, 0.979],
}
REF = L + [1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010]


def main():
    beta, psi = np.meshgrid(np.arange(0, 91), np.arange(0, 91))
    b, e = np.radians(beta), np.radians(psi)
    d = np.array([np.cos(e) * np.cos(b), np.cos(e) * np.sin(b), np.sin(e)])
    ref = surface(REF, d)
    plt.rcParams["font.size"] = 11
    fig, axes = plt.subplots(2, 3, figsize=(13, 8), sharex=True, sharey=True, layout="constrained")
    print("set | mean, max |difference| % | RD, 45, TD, equibiaxial, shear % | r 0 45 90 | rb")
    for ax, (name, p) in zip(axes.flat, SETS.items()):
        diff = 100 * abs(ref - surface(p, d)) / ref
        im = ax.contourf(beta, psi, diff, np.arange(0, 12.5, 0.5), cmap="viridis", extend="max")
        ax.plot([0, 90, 45, 45], [0, 0, np.degrees(np.arctan(2**-0.5)), 0], "wo", mec="k", ms=7, clip_on=False)
        ax.set_title(f"{name}\nmean {diff.mean():.1f}%, largest {diff.max():.1f}%, r at 45° {r_value(p[3:], 45):.2f}")
    fig.supxlabel("Azimuth angle, degrees. Circles: tension at 0°, 90° and 45° (upper), equibiaxial (lower middle)")
    fig.supylabel("Elevation angle, degrees")
    for name, p in {**SETS, "Reference": REF}.items():
        diff = 100 * (ref - surface(p, d)) / ref
        at = [100 * (surface(p, np.array(v)) / surface(REF, np.array(v)) - 1) for v in ([1, 0, 0], [.5, .5, .5], [0, 1, 0], [1, 1, 0], [0, 0, 1])]
        a, h = p[3:], 1e-6
        g = [(phi(np.array([1, 1, 0]) + h * e, a) - phi(np.array([1, 1, 0]) - h * e, a)) for e in np.eye(3)]
        print(f"{name:24s} | {abs(diff).mean():.1f} {abs(diff).max():.1f} | " + " ".join(f"{v:+.1f}" for v in at) + " | " + " ".join(f"{r_value(a, t):.2f}" for t in (0, 45, 90)) + f" | {g[1] / g[0]:.2f}")
    fig.colorbar(im, ax=axes, label="Difference to the dogbone and bulge set, %")
    out = ROOT / "data/studies/dc04/overview/polar.png"
    fig.savefig(out, dpi=90)
    print(out)


if __name__ == "__main__":
    main()
