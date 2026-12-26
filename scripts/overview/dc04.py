"""Slides, and the numbers and frames for the video, of the DC04 study with Yld2000-2D.

    uv run --project scripts/overview python scripts/overview/dc04.py data      # numbers for slides and video
    uv run --project scripts/overview python scripts/overview/dc04.py slides
    uv run --project scripts/overview python scripts/overview/dc04.py fields    # frames of the strain, PyVista

The storyboard, with the source of every number, is `studies/dc04/storyboard.md`. Needs the
stored fits (`studies/dc04/yld2000.sh`), `studies/dc04/report.py`, `lean.py`, `notch_ratio.py`
and the pictures of `setup_model.py`.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "studies/dc04"), str(ROOT / "scripts/overview")]
from lean import leaning, read, strain  # noqa: E402

OUT = ROOT / "data/studies/dc04/overview"
PUBLIC = ROOT / "scripts/overview/video/public"
DIC = ROOT / "data/dc04_dic"
TESTS = "30-1 30-2 30-3 45-1 45-2 45-3 45-4 60-1 60-2 60-3".split()
POOR, BENT = {"30-2", "45-1", "45-2", "60-2"}, {"30-3", "45-2", "60-3"}
LEAN = {t: -1 if t in {"30-3", "45-4", "60-3"} else 1 for t in TESTS}
UNKNOWN = {"45-1", "45-2"}


def on_grid(test: str) -> tuple[np.ndarray, np.ndarray, tuple]:
    folder = DIC / f"DN-{test}"
    x, y = read(folder / "X.csv"), read(folder / "Y.csv")
    keep = np.ix_(np.isfinite(x).any(1), np.isfinite(x).any(0))
    x, y = x[keep], y[keep]
    return x - (np.nanmin(x) + np.nanmax(x)) / 2, y - (np.nanmin(y) + np.nanmax(y)) / 2, keep


def pulled(test: str) -> tuple[list[float], list[float]]:
    """Lengthening of the measured region, mm, and force, kN."""
    folder = DIC / f"DN-{test}"
    _, _, keep = on_grid(test)
    force = np.loadtxt(folder / "FGlob.csv") / 1e3
    longer = []
    for k in range(len(force)):
        u = read(folder / f"Uy/{k}.csv")[keep]
        longer.append(float(np.nanmean(u[-1]) - np.nanmean(u[0])))
    return longer, force.tolist()


def data() -> None:
    report = json.loads((ROOT / "target/dc04_yld2000/report.json").read_text())
    law = lambda m, q, e: q * (m["law"][0] + m["law"][1] * (np.asarray(e) * q) ** m["law"][2])  # noqa: E731
    out = {"angles": report["angles"], "strain": report["strain"], "dogbones": report["dogbones"], "sets": {}, "tests": {}}
    at = int(np.argmin(np.abs(np.array(report["strain"]) - 0.05)))
    out["dogbones"]["at5"] = [[c[at] for c in angle] for angle in report["dogbones"]["each"]]
    out["at5"] = report["strain"][at]
    for name, block in report["sets"].items():
        out["sets"][name] = {
            key: {k: e[k] for k in ("r_all", "yield", "stress_error", "r_error", "curve_rms", "bulge_mean", "force_rms", "force_mean", "r") if k in e}
            | {"stress5": [float(law(e, q, out["at5"])) for q in e["ratio"]]}
            for key, e in block["rows"].items()
        }
    t = report["truth"]
    out["truth"] = {"r_all": t["r"], "stress5": [float(law(t, q, out["at5"])) for q in t["ratio"]]}
    for test in TESTS:
        meta = json.loads((DIC / f"DN-{test}.json").read_text())
        longer, force = pulled(test)
        out["tests"][test] = {
            "longer": longer, "force": force, "epipolar": meta["epipolar_px"], "noise": meta["unloaded_rms_um"],
            "bent": test in BENT, "poor": test in POOR, "lean": LEAN[test],
        }
    out["notch"] = json.loads((DIC / "notch_ratio.json").read_text())
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "numbers.json").write_text(json.dumps(out))
    PUBLIC.mkdir(parents=True, exist_ok=True)
    (PUBLIC / "numbers.json").write_text(json.dumps(out))


def rolling(ax, pull: float, lean: int, size: float, at=(0.0, 0.0)) -> None:
    """Rolling direction as seen in the images, y down: lean 1 is top left to bottom right."""
    from matplotlib.patheffects import withStroke

    from theme import ROLLING

    t = np.radians(pull)
    d = np.array([-lean * np.sin(t), -np.cos(t)]) * size
    ax.annotate("", at + d, at - d, arrowprops={"arrowstyle": "<|-|>", "color": ROLLING, "lw": 2.2, "mutation_scale": 13,
                "path_effects": [withStroke(linewidth=5, foreground="white")]})


def label(ax, text: str, xy, to, **style) -> None:
    ax.annotate(text, xy, to, fontsize=14, ha="center", va="center", bbox={"boxstyle": "round,pad=0.35", "fc": "white", "ec": "#9a9a9a"},
                arrowprops={"arrowstyle": "-", "color": "#333333", "lw": 1.3}, **style)


def slides() -> None:
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    from theme import ANGLE, INK, MEASURED, MODEL, NAMES, REGION, ROLLING, SOFT, Deck

    n = json.loads((OUT / "numbers.json").read_text())
    real, angles = n["sets"]["real"], np.array(n["angles"])
    best = {"hill": real["hill half all"], "yld": real["yld half all"]}
    axes3 = [0, 45, 90]
    deck = Deck(OUT, "OpenVFM, DC04 study, 2026-12-26")

    def against_angle(ax, key: str, fits: dict, repeats=None, legend=True) -> None:
        for model, fit in fits.items():
            if repeats:
                both = np.array([repeats[f"{model} half {s}"][key] for s in ("set1", "set2")])
                ax.fill_between(angles, both.min(0), both.max(0), color=MODEL[model], alpha=0.2, lw=0)
            ax.plot(angles, fit[key], color=MODEL[model], label=NAMES[model])
        ax.set_xticks(range(0, 91, 15))
        ax.set_xlabel("Angle to the rolling direction, degrees")

    others = [real[k] for k in ("yld second at the limit all", "yld second all")]

    def second(ax, key: str) -> None:
        """Other solutions of Yld2000-2D for the same seven tests, which no start found."""
        for fit in others:
            ax.plot(angles, fit[key], color=MODEL["yld"], lw=1.6, ls=(0, (4, 3)), zorder=1)

    def dogbones(ax, values) -> None:
        for a, v in zip(axes3, values):
            ax.plot([a] * len(v), v, "o", ms=6, mfc="white", mec=MEASURED, mew=1.3, zorder=5)
            ax.plot(a, np.mean(v), "D", ms=11, color=MEASURED, mec="white", zorder=6)

    # 1 Question and answer
    fig = deck.slide("Yld2000-2D comes closer than Hill48, but its r at 45 degrees is too high",
                     "Fitted to seven notched tests at 30, 45 and 60 degrees. Black: separate tensile tests, never used in a fit.")
    y = [best[m]["r"] for m in ("hill", "yld")]
    text = [
        ("Hill48", MODEL["hill"], f"Good stress. The r-value is almost the same in all\ndirections: {y[0][0]:.1f}, {y[0][1]:.1f}, {y[0][2]:.1f} at 0, 45 and 90 degrees."),
        ("Yld2000-2D", MODEL["yld"], f"Finds the peak of the stress at 45 degrees.\nr = {y[1][1]:.1f} at 45 degrees, clearly too high.\nr at 0 and 90 is not determined (dashed)."),
        ("Tensile tests", MEASURED, "r = " + ", ".join(f"{v:.1f}" for v in n["dogbones"]["r"]) + "."),
        ("Why?", SOFT, "The strain beside the notches itself shows a higher r\nthan the tensile tests. No model is involved in that."),
    ]
    for (head, color, body), top in zip(text, (0.80, 0.61, 0.40, 0.29)):
        fig.text(0.045, top, head, fontsize=21, weight="bold", color=color, va="top")
        fig.text(0.19, top - 0.003, body, fontsize=17, va="top", linespacing=1.4)
    ax = fig.add_axes([0.69, 0.22, 0.27, 0.57])
    against_angle(ax, "r_all", best)
    second(ax, "r_all")
    dogbones(ax, n["dogbones"]["r_each"])
    ax.set_title("r-value")
    ax.set_ylim(0.8, 3)
    ax.set_xticks([0, 45, 90])
    ax.text(88, 2.66, NAMES["yld"], ha="right", fontsize=14)
    ax.text(88, 1.05, NAMES["hill"], ha="right", fontsize=14)
    deck.add(fig)

    # 2 Setup
    fig = deck.slide("The test: a notched sheet is pulled, and two cameras follow its surface",
                     "Model drawn to scale from the calibration of DN-30-1: stereo angle 11.6 degrees, 663 mm to the sheet. Machine simplified.\n"
                     "Rolling direction as found in the images of DN-30-1. In other sessions: 12.7 to 16.2 degrees and 651 to 781 mm.")
    ax = fig.add_axes([0.03, 0.17, 0.62, 0.72])
    ax.axis("off")
    picture = plt.imread(OUT / "setup/setup.png")
    h, w = picture.shape[:2]
    ax.imshow(picture)
    spots = json.loads((OUT / "setup/anchors.json").read_text())["frames"][0]
    at = lambda name: (spots[name][0] * w, spots[name][1] * h)  # noqa: E731
    label(ax, "Specimen", at("specimen"), (0.50 * w, 0.09 * h))
    label(ax, "Grips pull\nup and down", at("lower_grip"), (0.13 * w, 0.33 * h))
    label(ax, "Camera across,\n11.6 degrees", at("across"), (0.37 * w, 0.83 * h))
    label(ax, "Camera straight\nat the sheet", at("straight"), (0.90 * w, 0.40 * h))
    label(ax, "Light", at("light"), (0.62 * w, 0.17 * h))
    ax = fig.add_axes([0.665, 0.17, 0.32, 0.72])
    ax.axis("off")
    ax.set_aspect("equal")
    picture = plt.imread(OUT / "close/setup.png")
    h, w = picture.shape[:2]
    spots = json.loads((OUT / "close/anchors.json").read_text())["frames"][0]
    cut = slice(int(0.22 * w), int(0.78 * w))
    ax.imshow(picture[:, cut])
    wide = cut.stop - cut.start
    mid = (spots["region"][0] * w - cut.start, spots["region"][1] * h)
    label(ax, "45 mm wide, 135 mm\nlong, 1.5 mm thick", (0.5 * wide, 0.20 * h), (0.5 * wide, 0.06 * h))
    label(ax, "Notch,\nradius 11 mm", (mid[0] + 0.125 * wide, mid[1]), (0.86 * wide, mid[1] - 0.02 * h))
    ax.annotate("Measured region,\n17.6 mm high", (mid[0] - 0.12 * wide, mid[1]), (0.175 * wide, mid[1]), fontsize=14, ha="center", va="center", color=REGION,
                bbox={"boxstyle": "round,pad=0.35", "fc": "white", "ec": REGION}, arrowprops={"arrowstyle": "-", "color": REGION})
    ax.text(0.83 * wide, spots["rolling"][1] * h, "Rolling\ndirection", fontsize=14, ha="center", va="center", color=ROLLING, bbox={"boxstyle": "round,pad=0.35", "fc": "white", "ec": ROLLING})
    deck.add(fig)

    # 3 Strain of every test
    fig = deck.slide("Input: all ten tests show the same smooth strain field at the last load step",
                     "Our own stereo DIC of the raw images. The green line is the rolling direction. Grey names: bent, only predicted.\n"
                     "Under each map: epipolar error of the calibration, in pixels. Above 3, it is poor; no calibration was changed.")
    places = {t: (int(t[-1]) - 1, {"30": 0, "45": 1, "60": 2}[t[:2]]) for t in TESTS}
    for test, (column, row) in places.items():
        ax = fig.add_axes([0.10 + 0.205 * column, 0.655 - 0.245 * row, 0.195, 0.19])
        gx, gy, _ = on_grid(test)
        k = len(n["tests"][test]["force"]) - 1
        e = strain(DIC / f"DN-{test}", [k])[0, 1]
        image = ax.imshow(e, extent=(np.nanmin(gx), np.nanmax(gx), np.nanmax(gy), np.nanmin(gy)), cmap="viridis", vmin=0, vmax=0.16)
        ax.axis("off")
        ax.set_xlim(-22, 22)
        rolling(ax, float(test[:2]), LEAN[test], 5.5)
        bad = test in POOR
        ax.set_title(f"DN-{test}" + (", bent" if test in BENT else ""), fontsize=14, color=SOFT if test in BENT else INK, pad=3, loc="center")
        ax.text(0, 10.6, f"{n['tests'][test]['epipolar']:.1f} px" + (", poor" if bad else "") + (", lean not known" if test in UNKNOWN else ""), ha="center", fontsize=12, color="#b3261e" if bad else SOFT, va="center")
    for pull, row in ((30, 0), (45, 1), (60, 2)):
        fig.text(0.045, 0.75 - 0.245 * row, f"{pull}°", fontsize=22, weight="bold", va="center")
    bar = fig.colorbar(image, cax=fig.add_axes([0.93, 0.2, 0.012, 0.6]))
    bar.set_label("Logarithmic strain along the pull")
    bar.outline.set_visible(False)
    bar.ax.yaxis.set_label_position("left")
    deck.add(fig)

    # 4 Force, noise, photographs
    noise = np.array([n["tests"][t]["noise"] for t in TESTS])
    fig = deck.slide("Input: the forces of repeated tests agree, and the images are sound",
                     f"Dots: the load steps used, 32 to 47 for each test. Noise without load: {noise[:, 0].min():.2f} to {noise[:, 0].max():.2f} µm across,\n"
                     f"{noise[:, 1].min():.2f} to {noise[:, 1].max():.2f} µm along the pull, {noise[:, 2].min():.1f} to {noise[:, 2].max():.1f} µm out of the plane. One pixel is about 20 µm.", private=True)
    ax = fig.add_axes([0.075, 0.235, 0.44, 0.61])
    for test in TESTS:
        t = n["tests"][test]
        ax.plot(t["longer"], t["force"], "-" if test not in BENT else ":", marker="o", ms=3.5, lw=1.4, color=ANGLE[int(test[:2])], alpha=0.9)
    ax.set_xlabel("Lengthening of the measured region, mm")
    ax.set_ylabel("Force, kN")
    ax.set_ylim(0)
    ax.set_xlim(-0.02)
    ax.legend([Line2D([], [], color=ANGLE[a]) for a in (30, 45, 60)] + [Line2D([], [], color=SOFT, ls=":")], ["30°", "45°", "60°", "bent"], loc="lower right", title="Pull to rolling direction")
    for k, (which, name) in enumerate(((0, "DN-45-3, before loading"), (-1, "DN-45-3, last load step"))):
        ax = fig.add_axes([0.55, 0.53 - 0.345 * k, 0.41, 0.315])
        ax.axis("off")
        photo, outline = raw("45-3", which)
        ax.imshow(photo, cmap="gray", vmin=0, vmax=np.quantile(photo, 0.995))
        ax.plot(*outline, color=REGION, lw=2.4)
        ax.set_title(name, fontsize=14, pad=4)
    deck.add(fig)

    # 5 Lean
    fig = deck.slide("Input: in three tests of one day, the rolling direction leans the other way",
                     "Shown is the part of the strain which changes sign if the rolling direction leans the other way. We decided the lean\n"
                     "before any fit. At 45 degrees the signal is weak. For DN-45-1 the lean is not known.")
    ax_places = ["30-1", "30-2", "30-3", "60-1", "60-2", "60-3"]
    for k, test in enumerate(ax_places):
        ax = fig.add_axes([0.05 + 0.155 * (k % 3) , 0.56 - 0.36 * (k // 3), 0.15, 0.22])
        ax.axis("off")
        count = len(n["tests"][test]["force"])
        part = np.nanmean(leaning(strain(DIC / f"DN-{test}", list(range(count - 6, count)))), 0)[1]
        ax.imshow(part * 1e2, cmap="RdBu_r", vmin=-0.4, vmax=0.4)
        day = LEAN[test] < 0
        ax.set_title(f"DN-{test}", fontsize=14, loc="center", color=REGION if day else INK, pad=3)
        rolling(ax, float(test[:2]), LEAN[test], 32, at=np.array([(part.shape[1] - 1) / 2, (part.shape[0] - 1) / 2]))
    fig.text(0.05, 0.835, "Measured, strain along the pull. Pink names: 25 June 2018", fontsize=14)
    for k, pull in enumerate((30, 60)):
        ax = fig.add_axes([0.60, 0.56 - 0.36 * k, 0.15, 0.22])
        ax.axis("off")
        part = np.nanmean([leaning(strain(ROOT / f"data/yld2000_dn/dic{s}/{pull}", [49]))[0] for s in (1, 2, 3)], 0)[1]
        image = ax.imshow(part * 1e2, cmap="RdBu_r", vmin=-0.4, vmax=0.4)
        ax.set_title(f"Simulated, {pull}°", fontsize=14, loc="center", pad=3)
        rolling(ax, pull, 1, 32, at=np.array([(part.shape[1] - 1) / 2, (part.shape[0] - 1) / 2]))
    bar = fig.colorbar(image, cax=fig.add_axes([0.80, 0.25, 0.012, 0.48]))
    bar.set_label("Strain, %")
    bar.outline.set_visible(False)
    deck.add(fig)

    # 6 Main result
    fig = deck.slide("Yld2000-2D finds the peak of the stress, but its r at 45 degrees is too high",
                     "Fit to all seven sound tests. Bands: two fits without a common test. Diamonds: mean of three tensile tests (circles).\n"
                     "Three solutions of Yld2000-2D fit the notched tests. They agree on r at 45 degrees and differ at 0 and 90.")
    ax = fig.add_axes([0.07, 0.24, 0.40, 0.59])
    against_angle(ax, "r_all", best, real)
    second(ax, "r_all")
    dogbones(ax, n["dogbones"]["r_each"])
    ax.set_title("r-value")
    ax.set_ylim(0.8, 3.2)
    ax.legend([Line2D([], [], color=MODEL[m]) for m in MODEL] + [Line2D([], [], color=MODEL["yld"], lw=1.6, ls=(0, (4, 3))), Line2D([], [], color=INK, marker="D", ls="", ms=9)], [*NAMES.values(), "Yld2000-2D, other solutions", "Tensile tests"], loc="upper left", fontsize=13, ncols=2, columnspacing=1.2)
    ax = fig.add_axes([0.56, 0.24, 0.40, 0.59])
    against_angle(ax, "stress5", best, real)
    second(ax, "stress5")
    dogbones(ax, n["dogbones"]["at5"])
    ax.set_title("Flow stress at 5% plastic strain, MPa")
    ax.set_ylim(265, 325)
    deck.add(fig)

    # 7 Simulated partner
    fig = deck.slide("On a simulated Yld2000-2D steel, the same method finds the true curves",
                     "Known material, same specimen, images with noise, same processing. Hill48 fails here as it does in the real tests.\n"
                     "The high r of Yld2000-2D at 45 degrees does not appear here. So the method alone does not cause it.")
    sim = {m: [n["sets"][f"sim{s}"][f"{m} half 30+45+60"] for s in (1, 2, 3)] for m in MODEL}
    for box, key, title, limits in (([0.07, 0.24, 0.40, 0.59], "r_all", "r-value", (0.8, 3)), ([0.56, 0.24, 0.40, 0.59], "stress5", "Flow stress at 5% plastic strain, MPa", (265, 325))):
        ax = fig.add_axes(box)
        for m in MODEL:
            for fit in sim[m]:
                ax.plot(angles, fit[key], color=MODEL[m], lw=1.8)
        ax.plot(angles, n["truth"][key], color=INK, ls=(0, (4, 3)), lw=2)
        ax.set_title(title)
        ax.set_ylim(*limits)
        ax.set_xticks(range(0, 91, 15))
        ax.set_xlabel("Angle to the rolling direction, degrees")
        if key == "r_all":
            ax.legend([Line2D([], [], color=MODEL[m]) for m in MODEL] + [Line2D([], [], color=INK, ls=(0, (4, 3)))], [f"{v}, three sets of noise" for v in NAMES.values()] + ["Truth"], loc="upper left", fontsize=14)
    deck.add(fig)

    # 8 Predictions
    fig = deck.slide("For tests which it has not seen, Yld2000-2D is worse than Hill48",
                     "Left: fit to two angles, force predicted at the third; each dot is one test. Right: fit to all tests.\n"
                     "The other solutions of Yld2000-2D are 17% too low in the bulge test.")
    ax = fig.add_axes([0.07, 0.24, 0.50, 0.59])
    cases = [("45+60", "30"), ("30+60", "45"), ("30+45", "60")]
    for k, (group, left) in enumerate(cases):
        for j, m in enumerate(MODEL):
            v = [e for t, e in real[f"{m} half {group}"]["force_rms"].items() if t[3:5] == left and t[3:] not in BENT]
            ax.plot(np.full(len(v), k + 0.24 * (j - 1)), v, "o", ms=10, color=MODEL[m], mec="white")
        v = [e for t, e in real["dogbones and bulge, Yld2000-2D, 10 MPa"]["force_rms"].items() if t[3:5] == left and t[3:] not in BENT]
        ax.plot(np.full(len(v), k + 0.24), v, "D", ms=8, color=INK, mec="white")
    ax.set_xticks(range(3), [f"{l}° left out" for _, l in cases])
    ax.set_ylim(0)
    ax.set_xlim(-0.5, 2.5)
    ax.grid(axis="x", visible=False)
    ax.set_title("Force error of the unseen angle, RMS in %")
    ax.legend([Line2D([], [], color=MODEL[m], marker="o", ls="", ms=10) for m in MODEL] + [Line2D([], [], color=INK, marker="D", ls="", ms=8)], [*NAMES.values(), "Yld2000-2D from tensile and bulge tests"], fontsize=13, loc="upper left")
    top = max(max(real[f"{m} half {g}"]["force_rms"].values()) for m in MODEL for g, _ in cases)
    ax.set_ylim(0, top * 1.45)
    ax = fig.add_axes([0.70, 0.24, 0.26, 0.59])
    for j, m in enumerate(MODEL):
        v = best[m]["bulge_mean"][0]
        ax.bar(j, v, 0.5, color=MODEL[m])
        ax.text(j, v - 0.35, f"{v:.1f}%", ha="center", va="top")
        both = [real[f"{m} half {s}"]["bulge_mean"][0] for s in ("set1", "set2")]
        ax.plot([j, j], both, "_", color=INK, ms=16, mew=1.8)
    ax.axhline(0, color=INK, lw=1.2)
    ax.set_xticks([0, 1], NAMES.values())
    ax.set_ylim(-12, 1)
    ax.set_xlim(-0.6, 1.6)
    ax.grid(axis="x", visible=False)
    ax.set_title("Stress in the bulge test, % off")
    deck.add(fig)

    # 9 Beside the notch
    c = n["notch"]
    mean = np.mean([c["tests"][t]["r"] for t in TESTS if t not in BENT])
    fig = deck.slide("The high r-value is already in the strain, before any model is fitted",
                     "At the edge of a notch the stress is almost uniaxial, so width and thickness strain show r directly. Simulated tests with known r\n"
                     f"give the scale. The sound tests show {mean:.2f} on average. MatchID displacements (crosses) agree. The cause is not known.")
    ax = fig.add_axes([0.08, 0.24, 0.86, 0.59])
    for t in TESTS:
        x = {"30": 0, "45": 1, "60": 2}[t[:2]] + 0.13 * (int(t[-1]) - 2.5)
        v = c["tests"][t]
        ax.plot(x, v["r"], "o", ms=13, color=ANGLE[int(t[:2])] if t not in BENT else "white", mec=ANGLE[int(t[:2])], mew=2)
        if v["matchid"]:
            ax.plot(x, v["matchid"], "x", color=INK, ms=8, mew=2)
        ax.text(x, v["r"] + 0.07, t, ha="center", fontsize=12, color=SOFT)
    pick = [int(np.argmin(np.abs(angles - a))) for a in (30, 45, 60)]
    for k, p in enumerate(pick):
        ax.plot([k - 0.36, k + 0.36], [n["truth"]["r_all"][p]] * 2, color=INK, lw=3)
        for m in MODEL:
            ax.plot([k - 0.36, k + 0.36], [best[m]["r_all"][p]] * 2, color=MODEL[m], lw=2.4, ls="--")
    ax.set_xticks(range(3), ["30°", "45°", "60°"])
    ax.set_xlim(-0.5, 3.3)
    ax.set_ylim(1, 2.4)
    ax.grid(axis="x", visible=False)
    ax.set_title("r-value in the direction of the pull")
    ax.legend([Line2D([], [], color=INK, lw=3)] + [Line2D([], [], color=MODEL[m], ls="--") for m in MODEL] + [Line2D([], [], color=SOFT, marker="o", ls="", ms=11), Line2D([], [], mec=SOFT, mfc="white", mew=2, marker="o", ls="", ms=11, color=SOFT), Line2D([], [], color=INK, marker="x", ls="", mew=2)],
              ["Tensile and bulge tests", "Fit, Hill48", "Fit, Yld2000-2D", "Strain at the notch", "the same, bent", "MatchID"], loc="center right", fontsize=13)
    deck.add(fig)

    # 10 Open
    fig = deck.slide("What we do not trust, and what is open")
    points = json.loads((ROOT / "scripts/overview/dc04_open.json").read_text())
    for k, (head, body) in enumerate(points):
        fig.text(0.045, 0.84 - 0.155 * k, head, fontsize=17, weight="bold", va="top")
        fig.text(0.045, 0.797 - 0.155 * k, body, fontsize=15, va="top", linespacing=1.35)
    deck.add(fig)
    deck.close()


def raw(test: str, which: int) -> tuple[np.ndarray, tuple]:
    """Photograph of the straight camera at a load step, and the outline of the measured region."""
    import matplotlib.pyplot as plt

    folder = ROOT / f"data/dc04_images/DN-{test}"
    meta = json.loads((DIC / f"DN-{test}.json").read_text())
    (lx, ly, _), (rx, ry, _) = meta["circles_px"]
    image = 0 if which == 0 else int(np.genfromtxt(DIC / f"DN-{test}/steps.csv", delimiter=",", skip_header=1)[which, 1])
    photo = plt.imread(folder / f"Image_{image:04d}_0.tiff")[..., 0].astype(float)
    x, y, keep = on_grid(test)
    move = np.zeros((2, *x.shape))
    if which:
        k = len(np.loadtxt(DIC / f"DN-{test}/FGlob.csv")) - 1
        move = np.array([read(DIC / f"DN-{test}/{u}/{k}.csv")[keep] for u in ("Ux", "Uy")])
    first = [int(np.flatnonzero(np.isfinite(row))[0]) for row in x]
    last = [int(np.flatnonzero(np.isfinite(row))[-1]) for row in x]
    rows = np.arange(len(x))
    ring = [(r, first[r]) for r in rows] + [(rows[-1], last[-1])] + [(r, last[r]) for r in rows[::-1]] + [(0, first[0])]
    i, j = np.array(ring).T
    c, s = (rx - lx) / np.hypot(rx - lx, ry - ly), (ry - ly) / np.hypot(rx - lx, ry - ly)
    u, v = (x + move[0])[i, j] / meta["mm_per_pixel"], (y + move[1])[i, j] / meta["mm_per_pixel"]
    return photo, ((lx + rx) / 2 + c * u - s * v, (ly + ry) / 2 + s * u + c * v)


def fields(tests=("30-1", "45-3", "60-1"), frames: int = 180) -> None:
    """Strain growing on three real specimens, deformed as measured, for the video."""
    import pyvista as pv

    folder = PUBLIC / "strain"
    folder.mkdir(parents=True, exist_ok=True)
    plot = pv.Plotter(off_screen=True, window_size=(1800, 380))
    plot.set_background("white")
    grids, moves, colours = [], [], []
    for k, test in enumerate(tests):
        gx, gy, keep = on_grid(test)
        count = len(np.loadtxt(DIC / f"DN-{test}/FGlob.csv"))
        u = np.array([[read(DIC / f"DN-{test}/{c}/{t}.csv")[keep] for c in ("Ux", "Uy")] for t in range(count)])
        u -= np.nanmean(u, axis=(2, 3), keepdims=True)
        e = strain(DIC / f"DN-{test}")[:, 1]
        ok = np.isfinite(gx)
        number = np.cumsum(ok).reshape(ok.shape) - 1
        cell = ok[:-1, :-1] & ok[1:, :-1] & ok[:-1, 1:] & ok[1:, 1:]
        i, j = np.nonzero(cell)
        quads = np.c_[np.full(len(i), 4), number[i, j], number[i, j + 1], number[i + 1, j + 1], number[i + 1, j]]
        mesh = pv.PolyData(np.c_[gx[ok] + 46 * (k - 1), -gy[ok], 0 * gx[ok]], quads.ravel())
        mesh["e"] = np.zeros(ok.sum())
        actor = plot.add_mesh(mesh, scalars="e", cmap="viridis", clim=(0, 0.16), show_scalar_bar=False, lighting=False)
        shown = actor.mapper.dataset
        grids.append((shown, np.array(shown.points)))
        first = np.zeros((1, 2, ok.sum()))
        moves.append(np.r_[first, u[:, :, ok]])
        colours.append(np.r_[np.zeros((1, ok.sum())), e[:, ok]])
    plot.camera_position = "xy"
    plot.enable_parallel_projection()
    plot.camera.focal_point = (0, 0, 0)
    plot.camera.position = (0, 0, 100)
    plot.camera.parallel_scale = 13.3
    for f in range(frames):
        for (mesh, points), move, colour in zip(grids, moves, colours):
            at = f / (frames - 1) * (len(move) - 1)
            a, b = int(at), min(int(at) + 1, len(move) - 1)
            part = at - a
            m = (1 - part) * move[a] + part * move[b]
            mesh.points = points + np.c_[m[0], -m[1], 0 * m[0]]
            mesh.point_data["e"][:] = (1 - part) * colour[a] + part * colour[b]
            mesh.GetPointData().GetScalars().Modified()
        plot.render()
        plot.screenshot(folder / f"{f:04d}.jpg")
    plot.close()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("what", choices=("data", "slides", "fields"))
    args = parser.parse_args()
    np.seterr(divide="ignore", invalid="ignore")
    {"data": data, "slides": slides, "fields": fields}[args.what]()


if __name__ == "__main__":
    main()
