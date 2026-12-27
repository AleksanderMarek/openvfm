"""Slides, and the numbers and frames for the video, of the DC04 study with Yld2000-2D.

    uv run --project scripts/overview python scripts/overview/dc04.py data      # numbers for slides and video
    uv run --project scripts/overview python scripts/overview/dc04.py slides
    uv run --project scripts/overview python scripts/overview/dc04.py fields    # frames of the strain, PyVista
    uv run --project scripts/overview python scripts/overview/dc04.py story     # numbers and maps for the video only

The storyboard, with the source of every number, is `studies/dc04/storyboard.md`. Needs the
stored fits (`studies/dc04/yld2000.sh`, `hardening.sh`), the forward runs (`forward.sh`),
`studies/dc04/report.py`, `lean.py`, `notch_ratio.py` and the pictures of `setup_model.py`.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "studies/dc04"), str(ROOT / "scripts/overview")]
from lean import read, strain  # noqa: E402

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


LAW = (164, 459, 0.43)  # flow curve at 0 degrees, held in the fits and in the simulated steels
SHOWN_SETS = ("dogbone", "notched-set1", "bulge")


def contour(law, alphas, work: float, dirs: np.ndarray) -> np.ndarray:
    """Stress in MPa at which every stress state has done the same plastic work."""
    import polar

    strains = np.r_[0, np.geomspace(1e-6, 0.5, 4000)]
    done = law[0] * strains + law[1] * strains ** (law[2] + 1) / (law[2] + 1)
    flow = law[0] + law[1] * np.interp(work, done, strains) ** law[2]
    return flow * dirs / np.array([polar.phi(v, alphas) for v in dirs.T])


def early() -> dict[str, list[float]]:
    """r at 45 degrees, notched tests only: all load steps count, or those from 10 MPa of work."""
    import trim

    runs = {"fixed": ("dc04_hardening/fixed_exact", "30+45+60"), "full": ("dc04_hardening/full_exact", "30+45+60"),
            "set1": ("real", "set1"), "set2": ("real", "set2")}
    return {k: [float(trim.result(*run, steps, "yld")[0][5]) for steps in ("whole", "from10")] for k, run in runs.items()}


def story() -> None:
    """Numbers and maps of the video, from the same fits and forward runs as slides 5 to 9."""
    import hardening
    import matplotlib.pyplot as plt
    import polar

    n = json.loads((OUT / "numbers.json").read_text())
    angles = n["angles"]
    load = lambda file, kind: polar.stored(file) if kind == "yld" else polar.bulged(file)  # noqa: E731
    r_at = lambda p, a: float(polar.r_value(p[3:], a))  # noqa: E731
    out = {"angles": angles, "dogbones": n["dogbones"]["r_each"], "tests": n["tests"], "fits": {}, "maps": {}}
    for kind in ("yld", "bulgelaw"):
        sets = [load(f"real-{kind}-half-set{k}.csv", kind) for k in (1, 2)]
        out["fits"][kind] = {"r": [[r_at(p, a) for a in angles] for p in sets], "biaxial": [float(polar.biaxial(p[3:])[0]) for p in sets]}

    mean = np.nanmean(hardening.measured(), 0)
    out["work"] = {"levels": list(hardening.LEVELS), "bulge": mean[:, 3].tolist(), "45": mean[:, 1].tolist(), "90": mean[:, 2].tolist()}

    # From shear to biaxial tension at 38 MPa of plastic work, as slide 8.
    level = 9
    line = np.linspace(0, np.pi / 2, 181)
    dirs = np.array([np.sin(line), np.sin(line), np.cos(line)])
    alphas = json.loads((ROOT / "data/dc04_hardening/truths.json").read_text())["full"]["alphas"][level]
    wrong = polar.stored("dc04_hardening_full_exact-yld-half-30+45+60.csv")
    work = hardening.LEVELS[level]
    t, w = contour(LAW, alphas, work, dirs), contour(wrong[:3], wrong[3:], work, dirs)
    one = contour(LAW, alphas, work, np.array([[1.0], [0.0], [0.0]]))[0, 0]
    seen = np.flatnonzero((t[0] > 0.56 * one) & (t[0] < 0.77 * one))
    size = np.linalg.norm(w, axis=0) / np.linalg.norm(t, axis=0) - 1
    out["surface"] = {
        "work": float(work), "truth": t[[0, 2]].tolist(), "fit": w[[0, 2]].tolist(), "seen": [int(seen[0]), int(seen[-1])],
        "largest": float(abs(size[seen]).max()), "biaxial": float(size[-1]), "r": [r_at([0, 0, 0, *alphas], 45), r_at(wrong, 45)],
    }

    # r at 45 degrees of the steel with distortional hardening over the measured range of plastic work.
    out["r45"] = [r_at([0, 0, 0, *a], 45) for a in json.loads((ROOT / "data/dc04_hardening/truths.json").read_text())["full"]["alphas"]]
    group = lambda name: {k: r_at(load(name.format(k), k), 45) for k in ("yld", "bulge", "bulgelaw")}  # noqa: E731
    out["pattern"] = {g: group(f"dc04_hardening_{g}_dic1-{{}}-half-30+45+60.csv") for g in ("fixed", "full")} | {"real": group("real-{}-half-set1.csv")}

    out["early"] = early()

    folder = PUBLIC / "maps"
    folder.mkdir(parents=True, exist_ok=True)
    for test in ("45-3", "45-4"):
        runs = {s: np.load(ROOT / f"data/dc04_forward/DN-{test}_{s}.npz") for s in SHOWN_SETS}
        true = strain(DIC / f"DN-{test}", [int(runs["bulge"]["at"][-1])])[0, 0]
        errors = {s: runs[s]["e"][-1, 0] - true for s in SHOWN_SETS}
        ok = np.isfinite(list(errors.values())).all(0)
        out["maps"][test] = {s: float(1e6 * np.sqrt(np.mean(e[ok] ** 2))) for s, e in errors.items()}
        for name, values, colours, low, high in [("measured", true, "viridis", -0.08, 0), *((s, e, "RdBu_r", -0.005, 0.005) for s, e in errors.items())]:
            picture = plt.get_cmap(colours)((values - low) / (high - low))
            picture[~np.isfinite(values)] = 0
            plt.imsave(folder / f"{test}_{name}.png", np.kron(picture, np.ones((4, 4, 1))))
    (PUBLIC / "story.json").write_text(json.dumps(out))
    print(json.dumps({k: out[k] for k in ("maps", "pattern", "early")} | {k: v for k, v in out["surface"].items() if k not in ("truth", "fit")}
                     | {k: v["biaxial"] for k, v in out["fits"].items()}, indent=1))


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

    from theme import ANGLE, BIAXIAL, FREE, INK, MEASURED, MODEL, REGION, ROLLING, SOFT, TENSION, Deck

    n = json.loads((OUT / "numbers.json").read_text())
    real, angles = n["sets"]["real"], np.array(n["angles"])
    axes3 = [0, 45, 90]
    deck = Deck(OUT, "OpenVFM, DC04 study, 2026-12-27")

    def dogbones(ax, values) -> None:
        for a, v in zip(axes3, values):
            ax.plot([a] * len(v), v, "o", ms=6, mfc="white", mec=MEASURED, mew=1.3, zorder=5)
            ax.plot(a, np.mean(v), "D", ms=11, color=MEASURED, mec="white", zorder=6)

    import polar

    # Fits to set 1: DN-30-2, 45-3, 60-2. Set 2, without a common test, gives the width of the bands.
    free = polar.stored("real-yld-half-set1.csv")
    held, held2 = polar.bulged("real-bulgelaw-half-set1.csv"), polar.bulged("real-bulgelaw-half-set2.csv")
    paper = polar.SETS["Paper, set 1 + bulge"]
    r_of = lambda p: np.array([polar.r_value(p[3:], a) for a in angles])  # noqa: E731
    r45 = lambda p: float(polar.r_value(p[3:], 45))  # noqa: E731

    def stress5(p) -> np.ndarray:
        """Stress at 5% axial plastic strain, by equal plastic work."""
        t = np.radians(angles)
        ratio = np.array([1 / polar.phi([np.cos(a) ** 2, np.sin(a) ** 2, np.sin(a) * np.cos(a)], p[3:]) for a in t])
        return ratio * (p[0] + p[1] * (n["at5"] * ratio) ** p[2])

    # 1 Question and answer
    fig = deck.slide("Notched tests alone do not determine Yld2000-2D",
                     "Notched tests DN-30-2, 45-3 and 60-2. Black: separate tensile tests, not used for r in any fit.")
    text = [
        ("Notched tests\nonly", FREE, f"r at 45 degrees is {r45(free):.2f}, the biaxial stress 4% too low.\nThe force shows no problem."),
        ("With bulge test\nand 0° curve", MODEL["yld"], f"r at 45 degrees falls to {r45(held):.2f}. The strain of a test\nwhich was not in the fit is predicted best."),
        ("Tensile and\nbulge tests", MEASURED, f"r at 45 degrees is {n['dogbones']['r'][1]:.2f}. This set predicts the strain\nof the notched tests worse."),
        ("Why?", SOFT, "Probably distortional hardening: the yield surface\nchanges its shape. In a simulation, this gives the\nsame pattern, but not the same size."),
    ]
    for (head, color, body), top in zip(text, (0.82, 0.655, 0.49, 0.35)):
        fig.text(0.045, top, head, fontsize=18, weight="bold", color=color, va="top", linespacing=1.3)
        fig.text(0.225, top - 0.002, body, fontsize=16, va="top", linespacing=1.4)
    ax = fig.add_axes([0.70, 0.22, 0.26, 0.57])
    ax.plot(angles, r_of(free), color=FREE)
    ax.plot(angles, r_of(held), color=MODEL["yld"])
    dogbones(ax, n["dogbones"]["r_each"])
    ax.set(title="r-value", ylim=(1, 3), xticks=[0, 45, 90], xlabel="Angle to the rolling direction, degrees")
    ax.text(88, 2.62, "Notched only", ha="right", fontsize=14)
    ax.text(3, 1.55, "With bulge", ha="left", fontsize=14)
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

    # 5 Tensile and bulge tests
    import hardening

    m, levels = hardening.measured(), hardening.LEVELS
    fig = deck.slide("Input: DC04 shows distortional hardening, mostly in biaxial tension",
                     "Compared at equal plastic work: three tensile tests at each angle, two bulge tests. Thin: single tests. Thick: mean.\n"
                     "r is the slope at that moment, not from the total strain. All fits assume isotropic hardening.")
    ax = fig.add_axes([0.07, 0.24, 0.37, 0.59])
    for column, name, color in ((3, "Bulge", BIAXIAL), (1, "45°", TENSION[45]), (2, "90°", TENSION[90])):
        for one in m[..., column]:
            ax.plot(levels, one, color=color, lw=1, alpha=0.5)
        mean = np.nanmean(m[..., column], 0)
        ax.plot(levels, mean, color=color, marker="o", ms=5)
        ax.text(62, mean[-1], name, va="center", fontsize=14)
    ax.axhline(1.13, color=SOFT, lw=1.4, ls=":")
    ax.text(59, 1.122, "1.130, held in the fits", ha="right", va="top", fontsize=13, color=SOFT)
    ax.set(title="Stress, relative to tension at 0°", xlabel="Plastic work, MPa", ylim=(0.98, 1.28), xlim=(0, 70))
    ax = fig.add_axes([0.56, 0.24, 0.37, 0.59])
    for k, a in enumerate(axes3):
        for one in m[..., 4 + k]:
            ax.plot(levels, one, color=TENSION[a], lw=1, alpha=0.5)
        mean = m[..., 4 + k].mean(0)
        ax.plot(levels, mean, color=TENSION[a], marker="o", ms=5)
        ax.text(62, mean[-1], f"{a}°", va="center", fontsize=14)
    ax.set(title="r-value in tension", xlabel="Plastic work, MPa", ylim=(1, 2.4), xlim=(0, 70))
    deck.add(fig)

    # 6 Fits
    fig = deck.slide("The bulge test and the 0° curve bring r down, close to the 2020 paper",
                     "Blue band: the same fit to three other tests. Diamonds: mean of three tensile tests (circles).\n"
                     "The paper has 1.50 at 45 degrees. Its strain calculation at the edges lowers r, also in a simulation with known r.")
    lines = [("Notched tests only", dict(color=FREE)), ("With bulge test and 0° curve", dict(color=MODEL["yld"])),
             ("Paper of 2020, same tests and bulge", dict(color=MODEL["yld"], lw=1.8, ls=(0, (4, 3)))), ("Hill48", dict(color=MODEL["hill"], lw=1.8))]
    hill = real["hill half set1"]
    for box, of, key, title, limits in (([0.07, 0.24, 0.40, 0.59], r_of, "r_all", "r-value", (0.9, 3.3)), ([0.56, 0.24, 0.40, 0.59], stress5, "stress5", "Flow stress at 5% plastic strain, MPa", (265, 325))):
        ax = fig.add_axes(box)
        both = np.array([of(held), of(held2)])
        ax.fill_between(angles, both.min(0), both.max(0), color=MODEL["yld"], alpha=0.2, lw=0)
        for (_, style), values in zip(lines, (of(free), of(held), of(paper), hill[key])):
            ax.plot(angles, values, **style)
        dogbones(ax, n["dogbones"]["r_each" if key == "r_all" else "at5"])
        ax.set(title=title, ylim=limits, xticks=range(0, 91, 15), xlabel="Angle to the rolling direction, degrees")
        if key == "r_all":
            ax.legend([Line2D([], [], **s) for _, s in lines] + [Line2D([], [], color=INK, marker="D", ls="", ms=9)], [t for t, _ in lines] + ["Tensile tests"], loc="upper left", fontsize=13)
    deck.add(fig)

    # 7 Forward check
    fig = deck.slide("With bulge test and 0° curve, the fit predicts the strain of notched tests best",
                     "FE with the measured motion of both ends, then the same DIC. Error of the width strain over the whole field, last load step.\n"
                     "The dogbone set is closer in the strain along the pull. With the right material, a simulated test gives 100 microstrain.")
    sets = (("dogbone", "Tensile and bulge tests"), ("notched-set1", "Notched tests only"), ("bulge", "Notched, bulge and 0° curve"))
    for row, (test, seen) in enumerate((("45-3", "in the fit"), ("45-4", "not in the fit"))):
        loaded = {s: np.load(ROOT / f"data/dc04_forward/DN-{test}_{s}.npz") for s, _ in sets}
        gx, gy, _ = on_grid(test)
        box = (np.nanmin(gx), np.nanmax(gx), np.nanmax(gy), np.nanmin(gy))
        true = strain(DIC / f"DN-{test}", [int(loaded["bulge"]["at"][-1])])[0, 0]
        errors = [1e2 * (loaded[s]["e"][-1, 0] - true) for s, _ in sets]
        ok = np.isfinite(errors).all(0)
        for column, values in enumerate([1e2 * true, *errors]):
            ax = fig.add_axes([0.045 + 0.225 * column + (0.03 if column else 0), 0.50 - 0.33 * row, 0.205, 0.27])
            ax.axis("off")
            shown = ax.imshow(values, extent=box, cmap="RdBu_r" if column else "viridis", vmin=-0.5 if column else -8, vmax=0.5 if column else 0)
            if row == 0:
                fig.text(ax.get_position().x0 + 0.1, 0.815, ("Measured width strain", *(t for _, t in sets))[column], fontsize=14, weight="bold", ha="center")
            if column:
                rms = 1e4 * np.sqrt(np.mean(values[ok] ** 2))
                ax.text(0, 11.2, f"{rms:.0f} microstrain", ha="center", fontsize=14, weight="bold" if column == 3 else "normal")
                errors_bar = shown
            else:
                ax.text(0, 11.2, f"DN-{test}, {seen}", ha="center", fontsize=14)
                strain_bar = shown
    for shown, left, title in ((strain_bar, 0.255, "%"), (errors_bar, 0.965, "%")):
        bar = fig.colorbar(shown, cax=fig.add_axes([left, 0.29, 0.008, 0.42]))
        bar.ax.set_title(title, fontsize=12, loc="center")
        bar.ax.tick_params(labelsize=11)
        bar.outline.set_visible(False)
    deck.add(fig)

    # 8 Evolving surface
    truth = json.loads((ROOT / "data/dc04_hardening/truths.json").read_text())["full"]
    wrong = polar.stored("dc04_hardening_full_exact-yld-half-30+45+60.csv")

    fig = deck.slide("A wrong surface can fit the notched tests: they see only a part of it", "Simulated steel with distortional hardening as in DC04 (black), and isotropic hardening fitted to its notched tests (red). Exact strain.\n"
                     "Where the test is, they agree within 2%, but the slope differs, and the slope gives r. In biaxial tension the fit is 21 to 26% too low.")
    ways, line = np.linspace(-np.pi / 4, 3 * np.pi / 4, 361), np.linspace(0, np.pi / 2, 181)
    places = (([0.07, 0.24, 0.36, 0.59], np.array([np.cos(ways), np.sin(ways), 0 * ways]), 1), ([0.56, 0.24, 0.40, 0.59], np.array([np.sin(line), np.sin(line), np.cos(line)]), 2))
    for box, dirs, up in places:
        ax = fig.add_axes(box)
        for level, style in ((3, dict(ls=(0, (4, 2)))), (9, {})):
            work = levels[level]
            t = contour(LAW, truth["alphas"][level], work, dirs)
            w = contour(wrong[:3], wrong[3:], work, dirs)
            ax.plot(t[0], t[up], color=INK, label=f"Truth, {work:.0f} MPa of work", **style)
            ax.plot(w[0], w[up], color=FREE, label=f"Fit, {work:.0f} MPa of work", **style)
            if up == 2:
                one = contour(LAW, truth["alphas"][level], work, np.array([[1.0], [0.0], [0.0]]))[0, 0]
                seen = (t[0] > 0.56 * one) & (t[0] < 0.77 * one)
                ax.plot(t[0, seen], t[2, seen], color=REGION, lw=11, alpha=0.35, solid_capstyle="butt", zorder=0)
                size = np.hypot(np.hypot(w[0], w[1]), w[2]) / np.hypot(np.hypot(t[0], t[1]), t[2]) - 1
                print(f"slide 8, {work:.0f} MPa: fit less truth in the tested range {100 * size[seen].min():.1f} to {100 * size[seen].max():.1f}%, biaxial {100 * size[-1]:.1f}%")
                k = int(np.argmin(abs(t[0] - t[2])))
                ax.plot(t[0, k], t[2, k], "o", color=INK, ms=8, zorder=5)
                if level == 9:
                    ax.annotate("Tension\nat 45°", (t[0, k], t[2, k]), (150, 212), fontsize=13, ha="center", arrowprops={"arrowstyle": "-", "color": SOFT})
                    ax.text(275, 172, "Here the test\nDN-45-3 is", fontsize=13, color=REGION)
        if up == 2:
            ax.set(title="From shear to biaxial tension", xlabel="Stress along and across rolling, equal, MPa", ylabel="Shear stress, MPa", xlim=(0, 460), ylim=(0, 250))
        else:
            ax.set_aspect("equal")
            ax.set(title="Without shear stress", xlabel="Stress along rolling, MPa", ylabel="Stress across rolling, MPa", xlim=(-230, 480), ylim=(-230, 480))
            ax.legend(fontsize=12, loc="lower left", handlelength=2)
    deck.add(fig)

    # 9 Same pattern
    fig = deck.slide("Distortional hardening gives the pattern of the real tests, but not the size",
                     "Left: grey is the true r, for DC04 the tensile tests. Filled: simulated images with noise. Open: exact strain.\n"
                     "Right: notched tests only, simulated with exact strain. Late: from 10 MPa of work. With noise, most of the red fits did not converge.")
    ax = fig.add_axes([0.06, 0.24, 0.56, 0.59])
    kinds = (("yld", FREE, "Notched tests only"), ("bulge", "#6a4ce2", "With bulge test"), ("bulgelaw", MODEL["yld"], "With bulge test and 0° curve"))
    load = lambda file, kind: polar.stored(file) if kind == "yld" else polar.bulged(file)  # noqa: E731
    for k, group in enumerate(("fixed", "full", "real")):
        band = {"fixed": (1.35, 1.35), "full": (1.22, 1.43), "real": (n["dogbones"]["r"][1],) * 2}[group]
        ax.fill_between([k - 0.36, k + 0.36], band[0] - 0.008, band[1] + 0.008, color="#9a9a9a", alpha=0.75, lw=0)
        for j, (kind, color, _) in enumerate(kinds):
            at = k + 0.22 * (j - 1)
            if group != "real":
                ax.plot(at, r45(load(f"dc04_hardening_{group}_exact-{kind}-half-30+45+60.csv", kind)), "o", ms=13, mfc="none", mec=color, mew=2)
                file = f"dc04_hardening_{group}_dic1-{kind}-half-30+45+60.csv"
            else:
                file = f"real-{kind}-half-set1.csv"
            value = r45(load(file, kind))
            ax.plot(at, value, "o", ms=13, color=color, mec="white")
            ax.text(at, value - 0.115, f"{value:.2f}", ha="center", va="center", fontsize=14)
    ax.set(xticks=range(3), xlim=(-0.5, 2.5), ylim=(1, 3.15), title="r-value at 45 degrees")
    ax.set_xticks(range(3), ["Simulated: isotropic\nhardening", "Simulated: distor-\ntional hardening", "Real tests,\nDC04"], color=INK)
    ax.grid(axis="x", visible=False)
    ax.legend([Line2D([], [], color=c, marker="o", ls="", ms=12) for _, c, _ in kinds], [t for *_, t in kinds], loc="upper right", fontsize=14)
    ax = fig.add_axes([0.69, 0.24, 0.28, 0.59])
    for name, color, up in (("full", FREE, 0), ("set2", INK, 0.05), ("set1", INK, -0.05), ("fixed", SOFT, 0)):
        r = early()[name]
        ax.plot([0, 1], r, "o-", color=color, ms=11, mec="white")
        ax.text(1.09, r[1] + up, f"{r[1]:.2f}", fontsize=14, va="center", color=color)
        ax.text(-0.09, r[0], f"{r[0]:.2f}" if name != "set2" else "", fontsize=14, va="center", ha="right", color=color)
    for y, text, color in ((2.62, "Distortional\nhardening", FREE), (1.6, "Real tests", INK), (1.22, "Isotropic hardening", SOFT)):
        ax.text(0.5 if color == FREE else 0.36, y, text, fontsize=14, color=color, ha="left" if color == FREE else "center", va="center")
    ax.set(xlim=(-0.45, 1.45), ylim=(1, 3.15), title="Load steps used in the fit")
    ax.set_xticks([0, 1], ["all", "late only"], color=INK)
    ax.grid(axis="x", visible=False)
    deck.add(fig)

    # 10 Open
    fig = deck.slide("What we do not trust, and what is open")
    points = json.loads((ROOT / "scripts/overview/dc04_open.json").read_text())
    for k, (head, body) in enumerate(points):
        fig.text(0.045, 0.84 - 0.155 * k, head, fontsize=17, weight="bold", va="top")
        fig.text(0.045, 0.797 - 0.155 * k, body, fontsize=15, va="top", linespacing=1.35)
    deck.add(fig)
    deck.close()


def page() -> None:
    """The figure of `studies/dc04/README.md` with r and stress against the angle, three fits of set 1."""
    import matplotlib.pyplot as plt
    import polar

    from theme import FREE, INK, MODEL

    n = json.loads((OUT / "numbers.json").read_text())
    angles, t = np.array(n["angles"]), np.radians(n["angles"])
    fits = (("Hill48, notched tests", MODEL["hill"], None),
            ("Yld2000-2D, notched tests", FREE, polar.stored("real-yld-half-set1.csv")),
            ("Yld2000-2D, notched tests, bulge test and 0° curve", MODEL["yld"], polar.bulged("real-bulgelaw-half-set1.csv")))
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.9))
    for name, color, p in fits:
        if p is None:
            r, stress = (n["sets"]["real"]["hill half set1"][k] for k in ("r_all", "stress5"))
        else:
            r = [polar.r_value(p[3:], a) for a in angles]
            ratio = np.array([1 / polar.phi([np.cos(a) ** 2, np.sin(a) ** 2, np.sin(a) * np.cos(a)], p[3:]) for a in t])
            stress = ratio * (p[0] + p[1] * (n["at5"] * ratio) ** p[2])
        left.plot(angles, r, color=color, label=name)
        right.plot(angles, stress, color=color)
    for ax, key in ((left, "r_each"), (right, "at5")):
        for a, v in zip((0, 45, 90), n["dogbones"][key]):
            ax.plot([a] * len(v), v, "o", ms=6, mfc="white", mec=INK, zorder=5)
            ax.plot(a, np.mean(v), "D", ms=10, color=INK, mec="white", zorder=6, label="Tensile tests" if ax is left and a == 0 else None)
        ax.set(xticks=range(0, 91, 15), xlabel="Angle to the rolling direction, degrees")
    left.set(title="r-value", ylim=(1, 2.75))
    right.set(title="Stress at 5% plastic strain, MPa", ylim=(270, 320))
    fig.tight_layout(rect=(0, 0.13, 1, 1))
    fig.legend(*left.get_legend_handles_labels(), loc="lower center", ncols=2, fontsize=13)
    fig.savefig(ROOT / "studies/dc04/figures/models.png", dpi=110)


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
    parser.add_argument("what", choices=("data", "slides", "fields", "story", "page"))
    args = parser.parse_args()
    np.seterr(divide="ignore", invalid="ignore")
    {"data": data, "slides": slides, "fields": fields, "story": story, "page": page}[args.what]()


if __name__ == "__main__":
    main()
