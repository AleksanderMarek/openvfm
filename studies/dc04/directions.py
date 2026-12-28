"""Apparent yield stress and r-value against angle, in the form of Fig. 24 of the 2020 paper.

    uv run --project scripts/overview python studies/dc04/directions.py
"""

import matplotlib.pyplot as plt
import numpy as np
from polar import REF, ROOT, SETS, phi, r_value, stored

AT = 0.002  # equivalent plastic strain, as in the paper
ANGLES = np.arange(0, 91, 2)


def level(law):
    return law[0] + law[1] * AT ** law[2]


def yld(p):
    t = np.radians(ANGLES)
    s = np.array([np.cos(t) ** 2, np.sin(t) ** 2, np.sin(t) * np.cos(t)])
    return level(p) / phi(s, p[3:]), [r_value(p[3:], a) for a in ANGLES]


def hill(name):
    y0, k, n, y22, y33, y12 = stored(name, whole=False)
    a, b, c = 1.0, (y0 / y22) ** 2, (y0 / y33) ** 2
    f, g, h, nn = (b + c - a) / 2, (c + a - b) / 2, (a + b - c) / 2, (y0 / y12) ** 2 / 2
    t = np.radians(ANGLES)
    s2, c2 = np.sin(t) ** 2, np.cos(t) ** 2
    size = np.sqrt(f * s2**2 + g * c2**2 + h * (c2 - s2) ** 2 + 2 * nn * s2 * c2)
    return level([y0, k, n]) / size, (h + (2 * nn - f - g - 4 * h) * s2 * c2) / (f * s2 + g * c2)


def main():
    lines = [
        ("Reference: dogbones + bulge", yld(REF), "black", "-", 2.6),
        ("Hill48, set 1", hill("real-hill-half-set1.csv"), "#e8590c", "-", 2),
        ("Yld2000-2D, set 1, no bulge", yld(SETS["OpenVFM, set 1"]), "#868e96", "-", 2),
        ("Yld2000-2D, set 1 + bulge", yld(SETS["OpenVFM, set 1 + bulge"]), "#1c7ed6", "-", 2.6),
        ("Yld2000-2D, set 2 + bulge", yld(SETS["OpenVFM, set 2 + bulge"]), "#0ca678", "-", 2.6),
        ("Paper 2020, set 1 + bulge", yld(SETS["Paper, set 1 + bulge"]), "#1c7ed6", "--", 1.6),
        ("Paper 2020, set 2 + bulge", yld(SETS["Paper, set 2 + bulge"]), "#0ca678", "--", 1.6),
    ]
    plt.rcParams.update({"font.size": 13, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(14, 6.6), layout="constrained")
    for name, curves, colour, style, width in lines:
        print(f"{name:30s}", *(np.round(np.interp([0, 45, 90], ANGLES, c), 2) for c in curves))
        for ax, curve in zip(axes, curves):
            ax.plot(ANGLES, curve, style, color=colour, lw=width, label=name)
    # Table 2 of the paper; stress by the mean ratios between 10 and 50 MPa of plastic work.
    dogbone = level(REF) * np.array([1, 1.040, 1.014])
    axes[0].plot([0, 45, 90], dogbone, "kD", ms=8, clip_on=False, label="Dogbones, measured")
    axes[1].errorbar([0, 45, 90], [1.90, 1.35, 2.05], [0.08, 0.09, 0.13], fmt="kD", ms=8, capsize=5, clip_on=False)
    axes[0].set_title("Apparent yield stress at 0.002 plastic strain, MPa", loc="left")
    axes[1].set_title("Lankford coefficient (r-value)", loc="left")
    for ax in axes:
        ax.set(xlabel="Angle to the rolling direction, degrees", xlim=(0, 90), xticks=range(0, 91, 15))
        ax.grid(alpha=0.3)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside lower center", ncols=3, frameon=False)
    out = ROOT / "data/studies/dc04/overview/directions.png"
    fig.savefig(out, dpi=110)
    print(out)


if __name__ == "__main__":
    main()
