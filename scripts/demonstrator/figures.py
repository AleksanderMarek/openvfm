"""The figures of the document. Every map has the axes of the images: x to the right, y
down, so the moving grip is at the bottom."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from checks import curve_change, outline, yield_stress  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402
from PIL import Image  # noqa: E402
from scipy.interpolate import LinearNDInterpolator  # noqa: E402

# Colours which readers with a colour vision deficiency can tell apart.
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, GREY, LIGHT = "#191919", "#666666", "#e2e2e2"
SIZES = LinearSegmentedColormap.from_list(
    "sizes", ["#eaf4ff", "#b6d5f8", "#6aabf1", "#257de0", "#1757ac", "#0a2c5c"]
)
SIGNS = LinearSegmentedColormap.from_list(
    "signs", ["#0e3d7e", "#338ced", "#efefef", "#ec4647", "#8c1f20"]
)
STYLE = {
    "font.size": 9,
    "axes.titlesize": 9.5,
    "axes.titlelocation": "left",
    "axes.labelcolor": GREY,
    "axes.edgecolor": "#b5b5b5",
    "axes.linewidth": 0.8,
    "axes.grid": False,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "grid.color": LIGHT,
    "grid.linewidth": 0.7,
    "xtick.color": GREY,
    "ytick.color": GREY,
    "text.color": INK,
    "axes.titlecolor": INK,
    "lines.linewidth": 1.8,
    "lines.solid_capstyle": "round",
    "legend.frameon": False,
    "figure.constrained_layout.use": True,
    "figure.constrained_layout.h_pad": 0.09,
}
WIDTH = 9.0  # inches: 990 pixels, about the text width of a GitHub page
DPI = 110


def read_image(path: Path) -> np.ndarray:
    return np.asarray(Image.open(path)).astype(float)


def save(figure, path: Path, few_colours: bool = False) -> None:
    """`few_colours` makes files smaller, but shows in maps."""
    figure.savefig(path, dpi=DPI, facecolor="white")
    plt.close(figure)
    picture = Image.open(path).convert("RGB")
    if few_colours:
        picture = picture.quantize(256, kmeans=2, dither=Image.Dither.NONE)
    picture.save(path, optimize=True)


class Maps:
    """Draws fields on the grid, with the outline of the specimen."""

    def __init__(self, d: dict):
        specimen = d["settings"]["specimen"]
        x, y = d["x"], d["y"]
        self.pitch = d["numbers"]["pitch"]
        rows = np.nanmean(y, 1)
        self.half = specimen["width"] / 2
        self.low, self.high = rows[0] - self.pitch / 2, rows[-1] + self.pitch / 2
        self.extent = -self.half, self.half, self.high, self.low
        self.y = np.linspace(self.low, self.high, 400)
        self.edges = outline(specimen["cuts"], specimen["width"], self.y)
        self.x = x

    def draw(
        self, axes, values, limits, colours=SIZES, label=None, ticks=True, extend=None
    ):
        image = axes.imshow(
            values,
            extent=self.extent,
            cmap=colours,
            vmin=limits[0],
            vmax=limits[1],
            interpolation="nearest",
        )
        left, right = self.edges
        axes.plot(
            np.r_[left, right[::-1], left[0]],
            np.r_[self.y, self.y[::-1], self.y[0]],
            color=INK,
            lw=0.7,
        )
        axes.set_xlim(-self.half - 0.3, self.half + 0.3)
        axes.set_ylim(self.high + 0.3, self.low - 0.3)
        for side in axes.spines.values():
            side.set_visible(False)
        axes.set_xticks([-10, 0, 10])
        axes.set_yticks([-5, 0, 5])
        axes.set_xlabel("x, mm")
        if ticks:
            axes.set_ylabel("y, mm")
        else:
            axes.set_yticklabels([])
        if label is not None:
            bar = axes.figure.colorbar(
                image,
                ax=axes,
                orientation="horizontal",
                shrink=0.85,
                aspect=28,
                label=label,
                extend=extend or "neither",
            )
            bar.outline.set_visible(False)
        return image


def rounded(value: float) -> float:
    """Up to the next 1, 1.5, 2, 3, 4, 5, 6 or 8 times a power of ten."""
    power = 10.0 ** np.floor(np.log10(value))
    steps = [1, 1.5, 2, 3, 4, 5, 6, 8, 10]
    return power * next(step for step in steps if step * power >= value * (1 - 1e-9))


def lines(axes, x_label: str, y_label: str, title: str = "") -> None:
    if x_label == "load step":
        axes.xaxis.set_major_locator(MaxNLocator(6, integer=True))
    axes.grid(True)
    axes.set_axisbelow(True)
    axes.set_xlabel(x_label)
    axes.set_ylabel(y_label)
    axes.set_title(title)


# --- 1. Specimen and FE ----------------------------------------------------------------------


def specimen(d: dict, path: Path) -> None:
    s = d["settings"]["specimen"]
    w, h, roi = s["width"], s["height"], s["roi"]
    figure, (drawing, meshed) = plt.subplots(1, 2, figsize=(WIDTH, 6.6), sharey=True)
    y = np.linspace(-h / 2, h / 2, 1500)
    left, right = outline(s["cuts"], w, y)
    drawing.fill(np.r_[left, right[::-1]], np.r_[y, y[::-1]], color="#eaf4ff")
    drawing.plot(
        np.r_[left, right[::-1], left[0]], np.r_[y, y[::-1], y[0]], color=INK, lw=1
    )
    drawing.add_patch(
        Rectangle((-w / 2 - 0.3, -roi / 2), w + 0.6, roi, fill=False, ec=ORANGE, lw=1.4)
    )
    drawing.text(
        0,
        -roi / 2 - 0.4,
        f"measured region, {roi:g} mm high",
        ha="center",
        fontsize=8.5,
    )

    def arrow(a, b, text, at, **options):
        drawing.annotate(
            "", a, b, arrowprops={"arrowstyle": "<->", "color": GREY, "lw": 0.9}
        )
        drawing.text(*at, text, color=INK, fontsize=8.5, **options)

    arrow((-w / 2, -h / 2 - 1.2), (w / 2, -h / 2 - 1.2), f"{w:g}", (0, -h / 2 - 1.5), ha="center", va="bottom")  # fmt: skip
    arrow(
        (w / 2 + 2.6, -h / 2),
        (w / 2 + 2.6, h / 2),
        f"{h:g}",
        (w / 2 + 3, 9),
        va="center",
    )
    for cut in s["cuts"]:
        x0, y0, rx, ry = [float(v) for v in cut.split(",")]
        side = 1 if x0 < 0 else -1
        drawing.plot([x0, x0 + side * rx], [y0, y0], color=GREY, lw=0.8)
        drawing.plot([x0, x0], [y0 - ry, y0 + ry], color=GREY, lw=0.8)
        text = f"{rx:g} x {ry:g}\nat y = {y0:+g}"
        drawing.text(x0 + side * (rx + 0.5), y0, text, ha="left" if side > 0 else "right", va="center", fontsize=8.5)  # fmt: skip
    drawing.text(0, -h / 2 + 1.0, "held along y, one node also along x", ha="center", va="center", fontsize=8.5)  # fmt: skip
    drawing.text(0, h / 2 - 1.0, f"moved along +y by {s['pull']:g} mm, free along x", ha="center", va="center", fontsize=8.5)  # fmt: skip
    for x in np.linspace(-w / 2 + 2, w / 2 - 2, 6):
        drawing.annotate("", (x, h / 2 + 2.2), (x, h / 2 + 0.1), arrowprops={"arrowstyle": "->", "color": BLUE, "lw": 1.3})  # fmt: skip
        drawing.plot(
            [x - 0.5, x, x + 0.5],
            np.array([-0.7, -0.05, -0.7]) - h / 2,
            color=BLUE,
            lw=1.2,
        )
    drawing.set_title(
        f"Dimensions in mm, thickness {s['thickness']:g}\nnotches: ellipses, half axes along x and y"
    )

    nodes, elements = d["mesh"]["nodes"], d["mesh"]["elements"][:, :4]
    meshed.add_collection(
        PolyCollection(nodes[elements], fc="white", ec="#5f7fa6", lw=0.35)
    )
    meshed.set_title(
        f"Mesh: {len(elements)} elements CPS8R\n(8 nodes, reduced integration)"
    )
    for axes in (drawing, meshed):
        axes.set_aspect("equal")
        axes.set_xlim(-w / 2 - 1, w / 2 + 5)
        axes.set_ylim(h / 2 + 2.8, -h / 2 - 3.2)
        axes.set_xlabel("x, mm")
        for side in axes.spines.values():
            side.set_visible(False)
    meshed.set_xlim(-w / 2 - 1, w / 2 + 1)
    drawing.set_ylabel("y, mm")
    save(figure, path, few_colours=True)


def fe(d: dict, path: Path) -> None:
    figure, axes = plt.subplots(1, 3, figsize=(WIDTH, 3.2))
    pull, force = np.r_[0, d["pull"]], np.r_[0, d["force"]] / 1e3
    axes[0].plot(pull, force, "o-", color=BLUE, ms=3.5, mec="white", mew=0.4)
    lines(
        axes[0], "displacement of the grip, mm", "force, kN", "Force of every load step"
    )
    n = d["numbers"]
    steps = np.arange(1, len(d["force"]) + 1)
    axes[1].plot(steps, 100 * (d["coarse"] / d["force"] - 1), color=BLUE, label=f"{n['elements_coarse']} against {n['elements']} elements")  # fmt: skip
    strip = d["strip"]
    axes[1].plot(steps, 100 * (strip["calculix"] / strip["hand"] - 1), color=ORANGE, label="plain strip, FE against hand")  # fmt: skip
    lines(axes[1], "load step", "difference in force, %", "Two checks of FE")
    room = 1.6 * max(np.abs(axes[1].get_ylim()))
    axes[1].set_ylim(-room, room)
    axes[1].legend(fontsize=8, loc="upper right")
    heights, sections = d["sections"]
    axes[2].plot(100 * (sections / d["force"][-1] - 1), heights, color=BLUE)
    lines(
        axes[2],
        "section minus reaction, %",
        "y, mm",
        "Force through sections, last step",
    )
    axes[2].invert_yaxis()
    limit = d["settings"]["tolerances"]["fe_sections"]
    axes[2].set_xlim(-1.3 * limit, 1.3 * limit)
    for sign in (-1, 1):
        axes[2].axvline(sign * limit, color=GREY, lw=1.1, ls=(0, (6, 4)))
    axes[2].text(
        limit * 0.95,
        heights[0],
        "tolerance",
        ha="right",
        va="top",
        fontsize=8,
        color=GREY,
    )
    save(figure, path)


def fe_strain(d: dict, maps: Maps, path: Path) -> None:
    figure, axes = plt.subplots(2, 2, figsize=(WIDTH, 7.6))
    e11, e22, e12 = 100 * d["strain"][-1]
    for i, (axis, values, title, signed) in enumerate(
        (
            (axes[0, 0], e22, "Strain 22, along the pull", False),
            (axes[0, 1], e11, "Strain 11, across", False),
            (axes[1, 0], e12, "Strain 12, shear (tensor)", True),
            (axes[1, 1], 100 * d["plastic"], "Equivalent plastic strain", False),
        )
    ):
        size = rounded(float(np.nanquantile(np.abs(values), 0.999)))
        if signed:
            limits, colours = (-size, size), SIGNS
        elif np.nanmedian(values) < 0:
            limits, colours = (-size, 0), SIZES.reversed()
        else:
            limits, colours = (0, size), SIZES
        maps.draw(axis, values, limits, colours, "%", ticks=i % 2 == 0)
        axis.set_title(title)
    save(figure, path)


# --- 2. Images -------------------------------------------------------------------------------


def images(d: dict, path: Path) -> None:
    from camera import record

    folder, noise = d["out"] / "images", d["settings"]["noise"]
    last = len(d["force"])
    figure = plt.figure(figsize=(WIDTH, 9.6))
    grid = figure.add_gridspec(3, 2, height_ratios=[1, 1, 0.95])
    recorded = {}
    for row, (step, when) in enumerate(
        ((0, "before loading"), (last, "last load step"))
    ):
        for camera in (0, 1):
            grey = read_image(folder / f"cam{camera}_{step:02d}.tiff") / 256
            random = np.random.default_rng([noise["seeds"][0], camera, 0, step])
            image = record(
                grey, (noise["a"], noise["b"]), random, noise.get("vibration", 0.0)
            )
            recorded[camera, step] = image
            axes = figure.add_subplot(grid[row, camera])
            axes.imshow(
                image, cmap="gray", vmin=0, vmax=255, interpolation="antialiased"
            )
            axes.set_title(f"Camera {'AB'[camera]}, {when}")
            axes.set_xticks([0, 500, 1000])
            axes.set_yticks([0, 400, 800])
            axes.set_xlabel("pixels")
            for side in axes.spines.values():
                side.set_visible(False)
            if camera == 0:
                axes.set_ylabel("pixels")
    first = recorded[0, 0]
    axes = figure.add_subplot(grid[2, 0])
    middle, size = np.array(first.shape) // 2, 60
    part = np.s_[
        middle[0] - size : middle[0] + size, middle[1] - size : middle[1] + size
    ]
    extent = middle[1] - size, middle[1] + size, middle[0] + size, middle[0] - size
    axes.imshow(
        first[part],
        cmap="gray",
        vmin=0,
        vmax=255,
        extent=extent,
        interpolation="nearest",
    )
    corner = middle[1] - 10.5, middle[0] - 10.5
    axes.add_patch(Rectangle(corner, 21, 21, fill=False, ec=ORANGE, lw=2))
    axes.set_title("Close-up of camera A, and one subset of 21 pixels")
    axes.set_xlabel("pixels")
    axes.set_ylabel("pixels")
    axes = figure.add_subplot(grid[2, 1])
    mask = read_image(folder / "mask.png") > 127
    counts = np.bincount(first[mask].ravel(), minlength=256) / mask.sum() * 100
    axes.fill_between(np.arange(256), counts, step="mid", color=BLUE, alpha=0.12, lw=0)
    axes.step(np.arange(256), counts, where="mid", color=BLUE, lw=1.4)
    lines(axes, "grey level", "pixels, %", "Grey levels on the specimen, with noise")
    axes.set_xlim(0, 255)
    axes.set_ylim(0)
    save(figure, path, few_colours=True)


# --- 3. DIC ----------------------------------------------------------------------------------


def dic(d: dict, maps: Maps, path: Path) -> None:
    figure, axes = plt.subplots(3, 3, figsize=(WIDTH, 9.2))
    measured, level, pixel = d["measured"][-1], d["level"][-1], d["pixel"]
    clean = d["measured_clean"][-1]
    for i, name in enumerate("UVW"):
        values = 1e3 * measured[i]
        low, high = np.nanmin(values), np.nanmax(values)
        maps.draw(axes[0, i], values, (low, high), SIZES, "micrometres", ticks=i == 0)
        axes[0, i].set_title(f"{name} measured, with noise")
        size = 0.2 if name == "W" else 0.04
        for row, found, what in (
            (1, clean, "without noise"),
            (2, measured, "with noise"),
        ):
            error = (found[i] - level[i]) / pixel
            maps.draw(
                axes[row, i], error, (-size, size), SIGNS, "pixels", i == 0, "both"
            )
            axes[row, i].set_title(f"{name} error, {what}")
    save(figure, path)


def dic_error(d: dict, maps: Maps, path: Path) -> None:
    figure, axes = plt.subplots(1, 3, figsize=(WIDTH, 3.7))
    steps = np.arange(1, len(d["force"]) + 1)
    seeds = d["settings"]["noise"]["seeds"]
    for i, colour in enumerate((BLUE, ORANGE, AQUA)):
        for seed in seeds:
            axes[0].plot(
                steps, d["dic_steps"][f"noise{seed}"][:, i], color=colour, lw=1.3
            )
        axes[0].plot(
            steps, d["dic_steps"]["clean"][:, i], color=colour, lw=1.3, ls=(0, (2, 1.5))
        )
    axes[0].set_yscale("log")
    axes[0].set_ylim(1e-4, 0.1)
    handles = [plt.Line2D([], [], color=c, lw=1.8) for c in (BLUE, ORANGE, AQUA)]
    handles += [
        plt.Line2D([], [], color=GREY, lw=1.3, ls=ls) for ls in ("-", (0, (2, 1.5)))
    ]
    axes[0].legend(handles, ["U", "V", "W", "noise, each seed", "no noise"], fontsize=8, ncols=2, loc="lower right")  # fmt: skip
    lines(axes[0], "load step", "error, pixels RMS", "Interior points, all steps")
    unloaded = np.sqrt(np.mean(d["unloaded"][:, 0] ** 2, 0))
    maps.draw(axes[1], unloaded, (0, 0.012), SIZES, "pixels RMS", extend="max")
    axes[1].images[0].colorbar.set_ticks([0, 0.005, 0.01])
    axes[1].set_title(f"Noise floor of U,\n{len(d['unloaded'])} unloaded pairs")
    maps.draw(axes[2], d["share"], (0.4, 1), SIZES.reversed(), "part of the subset on the specimen", ticks=False)  # fmt: skip
    axes[2].set_title("Dark: points which lean on\nthe background or neighbours")
    save(figure, path)


# --- 4. Strain -------------------------------------------------------------------------------


def strain(d: dict, maps: Maps, path: Path) -> None:
    figure, axes = plt.subplots(3, 3, figsize=(WIDTH, 9.2))
    for row, (i, name) in enumerate(((1, "22"), (0, "11"), (2, "12"))):
        true, found = 100 * d["strain"][-1, i], 100 * d["strain_dic"][-1, i]
        size = rounded(float(np.nanquantile(np.abs(true), 0.999)))
        if name == "12":
            limits, colours = (-size, size), SIGNS
        elif name == "11":
            limits, colours = (-size, 0), SIZES.reversed()
        else:
            limits, colours = (0, size), SIZES
        for column, values in enumerate((found, true)):
            maps.draw(axes[row, column], values, limits, colours, "%", column == 0)
        axes[row, 0].set_title(f"Strain {name}, measured")
        axes[row, 1].set_title(f"Strain {name}, FE")
        maps.draw(
            axes[row, 2], found - true, (-0.2, 0.2), SIGNS, "% strain", False, "both"
        )
        axes[row, 2].set_title("Measured minus FE")
    save(figure, path)


def profile(d: dict, maps: Maps, path: Path) -> None:
    """Between the deepest points of the two notches."""
    ends = []
    for cut in d["settings"]["specimen"]["cuts"]:
        x0, y0, rx, _ = [float(v) for v in cut.split(",")]
        ends.append((x0 + rx if x0 < 0 else x0 - rx, y0))
    a, b = np.array(ends[0]), np.array(ends[-1])
    part = np.linspace(0, 1, 300)
    at = a + part[:, None] * (b - a)
    distance = part * np.linalg.norm(b - a)
    figure, axes = plt.subplots(
        2, 2, figsize=(WIDTH, 4.8), sharex=True, height_ratios=[2, 1]
    )
    steps = len(d["strain"])
    chosen = [round(steps * share) - 1 for share in (0.4, 0.7, 1)]
    ok = np.isfinite(d["x"])
    points = np.c_[d["x"][ok], d["y"][ok]]
    for column, (i, name) in enumerate(((1, "22"), (2, "12"))):
        for step, colour in zip(chosen, (AQUA, ORANGE, BLUE)):
            true, found = (
                100 * LinearNDInterpolator(points, v[step, i][ok])(at)
                for v in (d["strain"], d["strain_dic"])
            )
            axes[0, column].plot(distance, true, color=colour, lw=3.5, alpha=0.35)
            axes[0, column].plot(distance, found, color=colour, lw=1.2, label=f"load step {step + 1}")  # fmt: skip
            axes[1, column].plot(distance, found - true, color=colour, lw=1.2)
        lines(
            axes[0, column], "", "strain, %", f"Strain {name}: thin measured, wide FE"
        )
        lines(axes[1, column], "distance from the left notch, mm", "difference, %")
        axes[1, column].set_ylim(-0.25, 0.25)
    axes[0, 0].legend(fontsize=8)
    save(figure, path)


# --- 5. VFM ----------------------------------------------------------------------------------


def flow_curve(d: dict, path: Path) -> None:
    fits, seeds = d["numbers"]["fits"], d["settings"]["noise"]["seeds"]
    truth, range_ = d["truth"], d["range"]
    p = np.linspace(1e-6, range_[1], 500)
    figure, (curves, errors) = plt.subplots(1, 2, figsize=(WIDTH, 3.9))
    limit = d["settings"]["tolerances"]["curve_noise"]
    for kind, colour in (("uniform", ORANGE), ("total", BLUE)):
        found = [fits[f"noise{seed}_{kind}"]["params"] for seed in seeds]
        many = np.array([yield_stress(params, p) for params in found])
        curves.fill_between(p, many.min(0), many.max(0), color=colour, alpha=0.3, lw=0)
        curves.plot(
            p, many.mean(0), color=colour, lw=1.6, label=f"{kind} fields, noise"
        )
        change = np.array([curve_change(params, truth, range_)[1] for params in found])
        at = curve_change(found[0], truth, range_)[0]
        errors.fill_between(
            at, change.min(0), change.max(0), color=colour, alpha=0.3, lw=0
        )
        errors.plot(at, change.mean(0), color=colour, lw=1.6, label=f"{kind}, noise")
        at, change = curve_change(fits[f"exact_{kind}"]["params"], truth, range_)
        errors.plot(
            at, change, color=colour, lw=1.2, ls=(0, (2, 1.5)), label=f"{kind}, exact F"
        )
    curves.plot(
        p, yield_stress(truth, p), color=INK, lw=1.1, ls=(0, (5, 3)), label="truth"
    )
    lines(curves, "equivalent plastic strain", "yield stress, MPa", "Flow curve from stereo DIC with noise")  # fmt: skip
    curves.legend(fontsize=8)
    lines(errors, "equivalent plastic strain", "error of yield stress, %", "The same, difference from the truth")  # fmt: skip
    errors.axhline(0, color=INK, lw=0.8)
    for sign in (-1, 1):
        errors.axhline(sign * limit, color=GREY, lw=1.1, ls=(0, (6, 4)))
    errors.text(range_[1], limit, f"tolerance {limit:g}% ", ha="right", va="bottom", fontsize=8, color=GREY)  # fmt: skip
    room = max(1.35 * limit, 1.1 * np.abs(errors.get_ylim()).max())
    errors.set_ylim(-room, room)
    errors.legend(fontsize=8, ncols=2, loc="lower center")
    save(figure, path)


def stages(d: dict, path: Path) -> None:
    curve, seeds = d["numbers"]["curve"], d["settings"]["noise"]["seeds"]
    limits = d["settings"]["tolerances"]
    rows = [
        ("exact strain (F)", ["exact"], "curve_exact"),
        ("exact displacements,\nstrain by the default fit", ["displacements"], "curve_displacements"),
        ("stereo DIC, no noise", ["clean"], "curve_clean"),
        ("stereo DIC, camera noise,\nevery seed", [f"noise{k}" for k in seeds], "curve_noise"),
    ]  # fmt: skip
    figure, axes = plt.subplots(figsize=(WIDTH * 0.8, 3.2))
    for i, (_, names, limit) in enumerate(rows):
        label = "tolerance, set before the first fit" if i == 0 else None
        axes.plot(
            [limits[limit]] * 2, [i - 0.35, i + 0.35], color=GREY, lw=2, label=label
        )
        for kind, colour, up in (("uniform", ORANGE, -0.13), ("total", BLUE, 0.13)):
            values = [curve[f"{name}_{kind}"] for name in names]
            axes.plot(values, [i + up] * len(values), "o", color=colour, ms=8, mec="white", mew=1, label=f"{kind} fields" if i == 0 else None)  # fmt: skip
    axes.set_yticks(range(len(rows)), [row[0] for row in rows])
    axes.tick_params(axis="y", length=0, labelcolor=INK)
    axes.set_ylim(len(rows) - 0.4, -0.6)
    lines(axes, "largest error of the flow curve, %", "", "Where the error enters")
    axes.grid(False, axis="y")
    axes.set_xlim(0)
    axes.legend(fontsize=8, loc="upper right")
    save(figure, path)


def work(d: dict, path: Path) -> None:
    figure, axes = plt.subplots(1, 3, figsize=(WIDTH, 3.3))
    steps = np.arange(1, len(d["force"]) + 1)
    first = d["first"]
    noisy = d["work"][first]
    axes[0].plot(steps, noisy["external"][:, 0] / 1e3, color=GREY, lw=4, alpha=0.4, label="external: the force")  # fmt: skip
    axes[0].plot(steps, noisy["internal"][:, 0] / 1e3, color=BLUE, lw=1.4, label="internal: from the stress")  # fmt: skip
    lines(axes[0], "load step", "virtual work, kN", "Uniform field, with noise")
    axes[0].legend(fontsize=8, loc="lower right")
    for name, colour, label in (
        (first, BLUE, "stereo DIC, noise"),
        ("exact", ORANGE, "exact F"),
    ):
        w = d["work"][name]
        axes[1].plot(
            steps, (w["internal"] - w["external"])[:, 0], color=colour, label=label
        )
    lines(axes[1], "load step", "internal minus external, N", "Residual, uniform field")
    axes[1].axhline(0, color=INK, lw=0.8)
    low, high = axes[1].get_ylim()
    axes[1].set_ylim(low, high + 0.3 * (high - low))
    axes[1].legend(fontsize=8, loc="upper right")
    w = d["work_total"][first]
    for i, (name, colour) in enumerate(zip(("Y0", "K", "n"), (BLUE, ORANGE, AQUA))):
        axes[2].plot(steps, 100 * (w["internal"] - w["external"])[:, i], color=colour, label=f"field of {name}")  # fmt: skip
    lines(axes[2], "load step", "% of the largest internal work", "Residual, total fields, with noise")  # fmt: skip
    axes[2].axhline(0, color=INK, lw=0.8)
    low, high = axes[2].get_ylim()
    axes[2].set_ylim(low, high + 0.35 * (high - low))
    axes[2].legend(fontsize=8, loc="upper right")
    save(figure, path)


def wrong(d: dict, path: Path) -> None:
    expected = d["settings"]["predictions"]
    figure, axes = plt.subplots(1, 3, figsize=(WIDTH, 3.2))
    p, change = d["wrong"]["force"]
    axes[0].plot(p, change, color=BLUE, label="found")
    axes[0].axhline(
        expected["force_shift"], color=GREY, lw=1.1, ls=(0, (6, 4)), label="predicted"
    )
    axes[0].set_ylim(0, 1.5 * expected["force_shift"])
    lines(axes[0], "equivalent plastic strain", "change of the flow curve, %", f"Force x {expected['force_factor']:g}")  # fmt: skip
    p, change = d["wrong"]["small"]
    axes[1].plot(p, change, color=BLUE, label="found")
    axes[1].plot(p, 100 * (np.exp(-p) - 1), color=GREY, lw=1.1, ls=(0, (6, 4)), label="predicted, exp(-p) - 1")  # fmt: skip
    lines(axes[1], "equivalent plastic strain", "change of the flow curve, %", "Small strain formulation")  # fmt: skip
    steps = np.arange(1, len(d["force"]) + 1)
    for name, colour, label in (
        ("wrong_linear", ORANGE, "linear"),
        (d["first"], BLUE, "Ludwik"),
    ):
        axes[2].plot(steps, d["residuals"][name], color=colour, label=label)
    axes[2].axhline(0, color=INK, lw=0.8)
    lines(axes[2], "load step", "residual, uniform field, N", "Hardening law fitted")
    for axis in axes:
        axis.legend(fontsize=8)
    save(figure, path)


# --- 10. Realistic images ---------------------------------------------------------------------


def realistic(folders: dict[str, Path], real: dict, path: Path) -> None:
    """Close-ups and grey levels of the images in `folders`, by name, and real ones."""
    from camera import record

    with plt.rc_context(STYLE):
        figure = plt.figure(figsize=(WIDTH, 5.6))
        grid = figure.add_gridspec(2, 6, height_ratios=[1.15, 1])
        levels = figure.add_subplot(grid[1, :3])
        real_levels = np.array(real["histogram"])
        width = 256 / len(real_levels)
        at = (np.arange(len(real_levels)) + 0.5) * width
        for i, ((name, (folder, noise)), colour) in enumerate(
            zip(folders.items(), (GREY, ORANGE))
        ):
            grey = read_image(folder / "cam0_00.tiff") / 256
            random = np.random.default_rng([noise["seeds"][0], 0, 0, 0])
            image = record(
                grey, (noise["a"], noise["b"]), random, noise.get("vibration", 0.0)
            )
            row, column = np.array(image.shape) // 2
            axes = figure.add_subplot(grid[0, 3 * i : 3 * i + 3])
            axes.imshow(
                image[row - 45 : row + 45, column - 75 : column + 75],
                cmap="gray", vmin=0, vmax=255, interpolation="nearest",
            )  # fmt: skip
            axes.set_title(f"{name}, 150 x 90 pixels")
            axes.set_axis_off()
            mask = read_image(folder / "mask.png") > 127
            share = np.histogram(image[mask], len(at), (0, 256))[0] / mask.sum()
            levels.plot(at, 100 * share / width, color=colour, lw=1.6, label=name)
        levels.plot(at, real_levels / width, color=BLUE, lw=1.6, label="Real, 2018")
        lines(levels, "grey level", "pixels per level, %", "Grey levels")
        levels.set_xlim(0, 255)
        levels.set_ylim(0, 4)
        levels.legend(fontsize=8)
        axes = figure.add_subplot(grid[1, 3:])
        for noise, colour in zip((n for _, n in folders.values()), (GREY, ORANGE)):
            line = noise["a"] + noise["b"] * at + 1 / 12
            axes.plot(at, line, color=colour, lw=1.6)
        for camera, marker in zip(real["noise"], "os"):
            axes.plot(
                camera["grey"], camera["variance"], marker, color=BLUE, ms=4,
                mfc="none" if marker == "s" else BLUE,
            )  # fmt: skip
        lines(axes, "grey level", "variance", "Camera noise; dots: two real cameras")
        axes.set_xlim(0, 255)
        axes.set_ylim(0)
        save(figure, path, few_colours=True)


def draw_all(d: dict, folder: Path) -> None:
    with plt.rc_context(STYLE):
        maps = Maps(d)
        specimen(d, folder / "specimen.png")
        fe(d, folder / "fe.png")
        fe_strain(d, maps, folder / "fe_strain.png")
        images(d, folder / "images.png")
        dic(d, maps, folder / "dic.png")
        dic_error(d, maps, folder / "dic_error.png")
        strain(d, maps, folder / "strain.png")
        profile(d, maps, folder / "profile.png")
        flow_curve(d, folder / "flow_curve.png")
        stages(d, folder / "stages.png")
        work(d, folder / "work.png")
        wrong(d, folder / "wrong.png")
