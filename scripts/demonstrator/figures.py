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
    figure.savefig(
        path, dpi=DPI, facecolor="white", bbox_inches="tight", pad_inches=0.08
    )
    plt.close(figure)
    picture = Image.open(path).convert("RGB")
    if few_colours:
        picture = picture.quantize(256, kmeans=2, dither=Image.Dither.NONE)
    picture.save(path, optimize=True)


class Maps:
    """Draws fields on a grid, with the outline of the specimen."""

    def __init__(self, d: dict, x: np.ndarray, y: np.ndarray):
        specimen = d["settings"]["specimen"]
        rows, self.pitch = np.nanmean(y, 1), float(np.nanmedian(np.diff(x, axis=1)))
        self.half = specimen["width"] / 2
        self.low, self.high = rows[0] - self.pitch / 2, rows[-1] + self.pitch / 2
        self.extent = -self.half, self.half, self.high, self.low
        self.y = np.linspace(self.low, self.high, 400)
        self.edges = outline(specimen["cuts"], specimen["width"], self.y)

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
        axes.xaxis.set_major_locator(MaxNLocator(5, integer=True))
        axes.yaxis.set_major_locator(MaxNLocator(5, integer=True))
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
    """Up to the next 1, 1.5, 2, 2.5, 3, 4, 5, 6 or 8 times a power of ten."""
    power = 10.0 ** np.floor(np.log10(value))
    steps = [1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10]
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
    s, n = d["settings"]["specimen"], d["numbers"]
    w, h = s["width"], s["height"]
    figure, (drawing, meshed) = plt.subplots(1, 2, figsize=(WIDTH, 7.2), sharey=True)
    y = np.linspace(-h / 2, h / 2, 1500)
    left, right = outline(s["cuts"], w, y)
    drawing.fill(np.r_[left, right[::-1]], np.r_[y, y[::-1]], color="#eaf4ff")
    drawing.plot(
        np.r_[left, right[::-1], left[0]], np.r_[y, y[::-1], y[0]], color=INK, lw=1
    )
    for high, colour, style in (
        (n["height"], ORANGE, (0, (4, 2))),
        (n["height_used"], ORANGE, "-"),
    ):
        drawing.add_patch(
            Rectangle(
                (-w / 2 - 0.6, -high / 2),
                w + 1.2,
                high,
                fill=False,
                ec=colour,
                lw=1.4,
                ls=style,
            )  # fmt: skip
        )
    small = {"fontsize": 8.5, "ha": "center"}
    drawing.text(0, -n["height"] / 2 - 0.8, f"measured by DIC, {n['height']:.1f}", va="bottom", **small)  # fmt: skip
    drawing.text(0, -n["height_used"] / 2 + 0.9, f"identified from, {n['height_used']:.1f}", va="top", **small)  # fmt: skip

    def arrow(a, b):
        drawing.annotate(
            "", a, b, arrowprops={"arrowstyle": "<->", "color": GREY, "lw": 0.9}
        )

    arrow((-w / 2, -h / 2 - 5), (w / 2, -h / 2 - 5))
    drawing.text(0, -h / 2 - 5.4, f"{w:g}", va="bottom", **small)
    arrow((w / 2 + 4, -h / 2), (w / 2 + 4, h / 2))
    drawing.text(w / 2 + 4.8, 0, f"{h:g}", va="center", fontsize=8.5)
    for cut in s["cuts"]:
        x0, y0, rx, *more = [float(v) for v in cut.split(",")]
        ry = more[0] if more else rx
        side = 1 if x0 < 0 else -1
        turn = np.radians(35)
        tip = x0 + side * rx * np.cos(turn), y0 + ry * np.sin(turn)
        drawing.annotate("", tip, (x0, y0), arrowprops={"arrowstyle": "->", "color": GREY, "lw": 0.9})  # fmt: skip
        drawing.plot([x0], [y0], "+", color=GREY, ms=7)
        text = f"R {rx:g}" if rx == ry else f"{rx:g} x {ry:g}"
        drawing.text(x0 + side * (rx + 0.6), y0, text, ha="left" if side > 0 else "right", va="center", fontsize=8.5)  # fmt: skip
    drawing.text(0, -h / 2 + 2.2, "this end is held", va="center", **small)
    drawing.text(0, h / 2 - 2.2, f"this end moves by {s['pull']:g}", va="center", **small)  # fmt: skip
    for x in np.linspace(-w / 2 + 3, w / 2 - 3, 6):
        drawing.annotate("", (x, h / 2 + 5), (x, h / 2 + 0.2), arrowprops={"arrowstyle": "->", "color": BLUE, "lw": 1.3})  # fmt: skip
        drawing.plot(
            [x - 1, x, x + 1],
            np.array([-1.5, -0.1, -1.5]) - h / 2,
            color=BLUE,
            lw=1.2,
        )
    drawing.set_title(f"Dimensions in mm, thickness {s['thickness']:g}")

    mesh = d["mesh"]
    meshed.add_collection(
        PolyCollection(
            mesh.nodes[mesh.elements[:, :4]], fc="white", ec="#5f7fa6", lw=0.3
        )
    )
    meshed.set_title(f"Mesh: {len(mesh.elements)} elements with 8 nodes")
    for axes in (drawing, meshed):
        axes.set_aspect("equal")
        axes.set_ylim(h / 2 + 6.5, -h / 2 - 9)
        axes.set_xlabel("x, mm")
        for side in axes.spines.values():
            side.set_visible(False)
    drawing.set_xlim(-w / 2 - 2, w / 2 + 10)
    meshed.set_xlim(-w / 2 - 6, w / 2 + 6)
    drawing.set_ylabel("y, mm")
    save(figure, path, few_colours=True)


def fe(d: dict, path: Path) -> None:
    figure, axes = plt.subplots(1, 3, figsize=(WIDTH, 3.2))
    pull, force = np.r_[0, d["pull"]], np.r_[0, d["force"]] / 1e3
    axes[0].plot(pull, force, "o-", color=BLUE, ms=3.5, mec="white", mew=0.4)
    lines(
        axes[0], "displacement of the grip, mm", "force, kN", "Force of every load step"
    )
    axes[0].set_ylim(0)
    heights, sections = d["sections"]
    axes[1].plot(100 * (sections / d["force"][-1] - 1), heights, color=BLUE)
    lines(axes[1], "section minus grip, %", "y, mm", "Force through each section")
    axes[1].invert_yaxis()
    size = 1.5 * max(np.abs(axes[1].get_xlim()))
    axes[1].set_xlim(-size, size)
    axes[1].axvline(0, color=INK, lw=0.8)
    plastic = np.sort(d["plastic"][np.isfinite(d["plastic"])])[::-1]
    share = 100 * np.arange(1, len(plastic) + 1) / len(plastic)
    axes[2].plot(plastic, share, color=BLUE)
    lines(axes[2], "equivalent plastic strain", "points above it, %", "Strain reached at the end")  # fmt: skip
    axes[2].set_xlim(0)
    axes[2].set_ylim(0, 100)
    axes[2].axvline(d["range"][1], color=GREY, lw=1.1, ls=(0, (6, 4)))
    axes[2].text(d["range"][1] * 0.97, 95, "curves are\ncompared\nup to here", ha="right", va="top", fontsize=8, color=GREY)  # fmt: skip
    save(figure, path)


def limits_of(values: np.ndarray, signed: bool) -> tuple[tuple[float, float], object]:
    size = rounded(float(np.nanquantile(np.abs(values), 0.999)))
    if signed:
        return (-size, size), SIGNS
    if np.nanmedian(values) < 0:
        return (-size, 0), SIZES.reversed()
    return (0, size), SIZES


def fe_strain(d: dict, path: Path) -> None:
    maps = Maps(d, d["exact_x"], d["exact_y"])
    figure, axes = plt.subplots(2, 2, figsize=(WIDTH, 7.2))
    e11, e22, e12 = 100 * d["exact_strain"]
    for i, (axis, values, title, signed) in enumerate(
        (
            (axes[0, 0], e22, "Strain 22, along the pull", False),
            (axes[0, 1], e11, "Strain 11, across the pull", False),
            (axes[1, 0], e12, "Strain 12, shear", True),
            (axes[1, 1], 100 * d["plastic"], "Equivalent plastic strain", False),
        )
    ):
        maps.draw(axis, values, *limits_of(values, signed), "%", ticks=i % 2 == 0)
        axis.set_title(title)
    save(figure, path)


# --- 2. Images -------------------------------------------------------------------------------


def images(d: dict, path: Path) -> None:
    recorded, last = d["recorded"], len(d["force"])
    subset = d["settings"]["dic"]["subset"]
    figure = plt.figure(figsize=(WIDTH, 10))
    grid = figure.add_gridspec(3, 2, height_ratios=[1, 1, 0.95])
    for row, (step, when) in enumerate(
        ((0, "before loading"), (last, "last load step"))
    ):
        for camera in (0, 1):
            axes = figure.add_subplot(grid[row, camera])
            axes.imshow(
                recorded[camera, step],
                cmap="gray", vmin=0, vmax=255, interpolation="antialiased",
            )  # fmt: skip
            axes.set_title(f"Camera {'AB'[camera]}, {when}")
            axes.xaxis.set_major_locator(MaxNLocator(5))
            axes.yaxis.set_major_locator(MaxNLocator(4))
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
    corner = middle[1] - subset / 2, middle[0] - subset / 2
    axes.add_patch(Rectangle(corner, subset, subset, fill=False, ec=ORANGE, lw=2))
    axes.set_title(f"Close-up of camera A, one subset of {subset} pixels")
    axes.set_xlabel("pixels")
    axes.set_ylabel("pixels")
    axes = figure.add_subplot(grid[2, 1])
    mask = d["mask"]
    counts = np.bincount(first[mask].ravel(), minlength=256) / mask.sum() * 100
    axes.fill_between(np.arange(256), counts, step="mid", color=BLUE, alpha=0.12, lw=0)
    axes.step(np.arange(256), counts, where="mid", color=BLUE, lw=1.4)
    lines(axes, "grey level", "pixels, %", "Grey levels on the specimen")
    axes.set_xlim(0, 255)
    axes.set_ylim(0)
    save(figure, path, few_colours=True)


# --- 3. DIC ----------------------------------------------------------------------------------


def without_plane(values: np.ndarray, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Less the best plane: even motion, tilt and stretch."""
    ok = np.isfinite(values)
    columns = np.stack([np.ones(ok.sum()), x[ok], y[ok]], 1)
    out = values.copy()
    out[ok] -= columns @ np.linalg.lstsq(columns, values[ok], rcond=None)[0]
    return out


def dic(d: dict, maps: Maps, path: Path) -> None:
    figure, axes = plt.subplots(3, 3, figsize=(WIDTH, 8.6))
    measured, level, pixel = d["measured"], d["level"][-1], d["pixel"]
    for i, name in enumerate("UVW"):
        values = 1e3 * measured[i]
        low, high = np.nanmin(values), np.nanmax(values)
        maps.draw(axes[0, i], values, (low, high), SIZES, "micrometres", ticks=i == 0)
        axes[0, i].set_title(f"{name} measured, with noise")
        size = 0.2 if name == "W" else 0.04
        for row, found, what in (
            (1, d["measured_clean"], "without noise"),
            (2, measured, "with noise"),
        ):
            error = without_plane((found[i] - level[i]) / pixel, d["x"], d["y"])
            maps.draw(
                axes[row, i], error, (-size, size), SIGNS, "pixels", i == 0, "both"
            )
            axes[row, i].set_title(f"{name} error, {what}")
    save(figure, path)


def dic_error(d: dict, maps: Maps, path: Path) -> None:
    figure, axes = plt.subplots(1, 3, figsize=(WIDTH, 3.7), width_ratios=(1.15, 1, 1))
    steps = np.arange(1, len(d["force"]) + 1)
    seeds = d["settings"]["measure"]["seeds"]
    for i, colour in enumerate((BLUE, ORANGE, AQUA)):
        for name in (*(f"noise{seed}" for seed in seeds), "clean"):
            style = (0, (2, 1.5)) if name == "clean" else "-"
            values = np.array(d["dic_steps"][name])[:, i]
            axes[0].plot(steps, values, color=colour, lw=1.1, ls=style)
    axes[0].set_yscale("log")
    axes[0].set_ylim(3e-4, 0.4)
    handles = [plt.Line2D([], [], color=c, lw=1.8) for c in (BLUE, ORANGE, AQUA)]
    handles += [
        plt.Line2D([], [], color=GREY, lw=1.3, ls=ls) for ls in ("-", (0, (2, 1.5)))
    ]
    axes[0].legend(handles, ["U", "V", "W", "with noise", "no noise"], fontsize=8, ncols=2, loc="upper right")  # fmt: skip
    lines(axes[0], "load step", "error, pixels RMS", "Error inside, each load step")
    unloaded = np.sqrt(np.mean((d["unloaded"][:, 0] - np.nanmean(d["unloaded"][:, 0], (1, 2), keepdims=True)) ** 2, 0))  # fmt: skip
    maps.draw(axes[1], unloaded, (0, 0.025), SIZES, "pixels RMS", extend="max")
    axes[1].images[0].colorbar.set_ticks([0, 0.01, 0.02])
    axes[1].set_title(
        f"Scatter of U in {len(d['unloaded'])}\nimage pairs before loading"
    )
    maps.draw(axes[2], 100 * d["share"], (40, 100), SIZES.reversed(), "% of the subset", ticks=False)  # fmt: skip
    axes[2].set_title("Part of each subset on the\nspecimen, at the left notch")
    x0, y0, rx, *_ = map(float, d["settings"]["specimen"]["cuts"][0].split(","))
    axes[2].set_xlim(x0 + rx - 1.5, x0 + rx + 3)
    axes[2].set_ylim(y0 + 1.6, y0 - 1.6)
    axes[2].tick_params(labelleft=True)
    axes[2].yaxis.set_major_formatter("{x:g}")
    save(figure, path)


# --- 4. Strain -------------------------------------------------------------------------------


def strain(d: dict, maps: Maps, path: Path) -> None:
    figure, axes = plt.subplots(3, 3, figsize=(WIDTH, 8.2))
    for row, (i, name) in enumerate(((1, "22"), (0, "11"), (2, "12"))):
        true, found = 100 * d["strain"][-1, i], 100 * d["strain_dic"][-1, i]
        limits, colours = limits_of(true, name == "12")
        for column, values in enumerate((found, true)):
            maps.draw(axes[row, column], values, limits, colours, "%", column == 0)
        axes[row, 0].set_title(f"Strain {name}, measured")
        axes[row, 1].set_title(f"Strain {name}, FE model")
        maps.draw(
            axes[row, 2], found - true, (-0.2, 0.2), SIGNS, "% strain", False, "both"
        )
        axes[row, 2].set_title("Measured minus FE")
    save(figure, path)


def profile(d: dict, path: Path) -> None:
    """Between the deepest points of the first two notches."""
    ends = []
    for cut in d["settings"]["specimen"]["cuts"][:2]:
        x0, y0, rx, *_ = [float(v) for v in cut.split(",")]
        ends.append((x0 + rx if x0 < 0 else x0 - rx, y0))
    a, b = np.array(ends[0]), np.array(ends[-1])
    part = np.linspace(0, 1, 600)
    at = a + part[:, None] * (b - a)
    distance = part * np.linalg.norm(b - a)
    figure, axes = plt.subplots(
        2, 2, figsize=(WIDTH, 5), sharex=True, height_ratios=[2, 1]
    )
    steps = len(d["strain"])
    chosen = [round(steps * share) - 1 for share in (0.4, 0.7, 1)]
    used = d["used"]
    x, y = d["x"][used], d["y"][used]
    ok = np.isfinite(x)
    points = np.c_[x[ok], y[ok]]
    for column, (i, name) in enumerate(((1, "22"), (0, "11"))):
        for step, colour in zip(chosen, (AQUA, ORANGE, BLUE)):
            true, found = (
                100 * LinearNDInterpolator(points, v[step, i][ok])(at)
                for v in (d["strain"], d["strain_dic"])
            )
            axes[0, column].plot(distance, true, color=colour, lw=4, alpha=0.35)
            axes[0, column].plot(distance, found, color=colour, lw=1.2, label=f"load step {step + 1}")  # fmt: skip
            axes[1, column].plot(distance, found - true, color=colour, lw=1.2)
        lines(axes[0, column], "", "strain, %", f"Strain {name}: thin measured, wide FE model")  # fmt: skip
        lines(axes[1, column], "distance from the left notch, mm", "difference, %")
        axes[1, column].axhline(0, color=INK, lw=0.8)
    low = min(axis.get_ylim()[0] for axis in axes[1])
    high = max(axis.get_ylim()[1] for axis in axes[1])
    for axis in axes[1]:
        axis.set_ylim(low, high)
    axes[0, 0].legend(fontsize=8, loc="upper center")
    save(figure, path)


def rows(d: dict, path: Path) -> None:
    """What the rows outside the region are good for."""
    figure, axes = plt.subplots(figsize=(WIDTH * 0.8, 3.2))
    y, beyond, cropped = d["rows"]
    outside = d["settings"]["measure"]["outside"]
    axes.plot(y, cropped, color=ORANGE, label="DIC measures only the region")
    axes.plot(y, beyond, color=BLUE, label=f"DIC measures {outside} more rows at each end")  # fmt: skip
    lines(axes, "y of the row, mm", "error of strain 22, microstrain RMS", "Error of the strain in each row of points")  # fmt: skip
    axes.set_ylim(0, 1.3 * max(cropped.max(), beyond.max()))
    axes.legend(fontsize=8, loc="upper center", ncols=2)
    save(figure, path)


# --- 5 to 7. Identification ------------------------------------------------------------------

UNIFORM, SBVF = "uniform virtual field", "SBVFs"


def flow_curve(d: dict, path: Path) -> None:
    fits, seeds = d["numbers"]["fits"], d["settings"]["measure"]["seeds"]
    truth, range_ = d["truth"], d["range"]
    p = np.linspace(1e-6, range_[1], 500)
    figure, (curves, errors) = plt.subplots(1, 2, figsize=(WIDTH, 3.9))
    for kind, title, colour in (("uniform", UNIFORM, ORANGE), ("total", SBVF, BLUE)):
        found = [fits[f"noise{seed}_{kind}"]["params"] for seed in seeds]
        many = np.array([yield_stress(params, p) for params in found])
        curves.plot(p, many.mean(0), color=colour, lw=1.8, label=title)
        for k, params in enumerate(found):
            at, change = curve_change(params, truth, range_)
            errors.plot(at, change, color=colour, lw=1, label=None if k else f"{title}, each seed")  # fmt: skip
        at, change = curve_change(fits[f"exact_{kind}"]["params"], truth, range_)
        errors.plot(
            at,
            change,
            color=colour,
            lw=1.4,
            ls=(0, (2, 1.5)),
            label=f"{title}, exact F",
        )
    curves.plot(
        p, yield_stress(truth, p), color=INK, lw=1.2, ls=(0, (5, 3)), label="true curve"
    )
    lines(curves, "equivalent plastic strain", "yield stress, MPa", "Flow curve, mean of all noise seeds")  # fmt: skip
    curves.legend(fontsize=8)
    lines(errors, "equivalent plastic strain", "error of yield stress, %", "Difference from the true curve")  # fmt: skip
    errors.axhline(0, color=INK, lw=0.8)
    # Room below for the legend.
    low, high = errors.get_ylim()
    errors.set_ylim(low - 0.5 * (high - low), high)
    errors.legend(fontsize=8, loc="lower center")
    save(figure, path)


def stages(d: dict, path: Path) -> None:
    curve, seeds = d["numbers"]["curve"], d["settings"]["measure"]["seeds"]
    rows = [
        ("exact F", ["exact"]),
        ("exact displacements", ["displacements"]),
        ("DIC without noise", ["clean"]),
        ("DIC with noise,\neach seed", [f"noise{k}" for k in seeds]),
    ]
    figure, axes = plt.subplots(figsize=(WIDTH * 0.8, 3))
    for i, (_, names) in enumerate(rows):
        for kind, title, colour, up in (
            ("uniform", UNIFORM, ORANGE, -0.13),
            ("total", SBVF, BLUE, 0.13),
        ):
            values = [curve[f"{name}_{kind}"] for name in names]
            axes.plot(values, [i + up] * len(values), "o", color=colour, ms=8, mec="white", mew=1, label=None if i else title)  # fmt: skip
    axes.set_yticks(range(len(rows)), [row[0] for row in rows])
    axes.tick_params(axis="y", length=0, labelcolor=INK)
    axes.set_ylim(len(rows) - 0.4, -0.6)
    lines(axes, "error of the flow curve, % RMS", "", "The identification starts from")
    axes.grid(False, axis="y")
    axes.set_xlim(0)
    axes.legend(fontsize=8, loc="upper right")
    save(figure, path)


# --- 8. Virtual work -------------------------------------------------------------------------


def work(d: dict, path: Path) -> None:
    figure, axes = plt.subplots(1, 3, figsize=(WIDTH, 3.5))
    steps = np.arange(1, len(d["force"]) + 1)
    noisy = d["work"][d["first"]]
    axes[0].plot(steps, noisy["external"][:, 0] / 1e3, color=GREY, lw=4, alpha=0.4, label="external, from the force")  # fmt: skip
    axes[0].plot(steps, noisy["internal"][:, 0] / 1e3, color=BLUE, lw=1.4, label="internal, from the stress")  # fmt: skip
    lines(axes[0], "load step", "virtual work, kN", "Uniform virtual field")
    axes[0].set_ylim(0)
    axes[0].legend(fontsize=8, loc="lower right")
    for k, seed in enumerate(d["settings"]["measure"]["seeds"]):
        first = seed == d["settings"]["measure"]["seeds"][0]
        axes[1].plot(steps, d["residuals"][f"noise{seed}"], color=BLUE, lw=1.6 if first else 0.7, alpha=1 if first else 0.5, label=("noise, seed " + str(seed)) if first else ("other seeds" if k == 1 else None))  # fmt: skip
    exact = d["work"]["exact"]
    axes[1].plot(steps, (exact["internal"] - exact["external"])[:, 0], color=ORANGE, label="exact F")  # fmt: skip
    lines(axes[1], "load step", "internal minus external, N", "Residual, uniform field")
    w = d["work_total"][d["first"]]
    for i, (name, colour) in enumerate(zip(("Y0", "K", "n"), (BLUE, ORANGE, AQUA))):
        axes[2].plot(steps, 100 * (w["internal"] - w["external"])[:, i], color=colour, label=f"field of {name}")  # fmt: skip
    lines(axes[2], "load step", "% of the largest work", "Residual, SBVFs")
    for axis in axes[1:]:
        axis.axhline(0, color=INK, lw=0.8)
        low, high = axis.get_ylim()
        axis.set_ylim(low, high + 0.4 * (high - low))
        axis.legend(fontsize=8, loc="upper right")
    save(figure, path)


# --- 9. Wrong inputs -------------------------------------------------------------------------


def wrong(d: dict, path: Path) -> None:
    factor = d["settings"]["wrong"]["force_factor"]
    dashed = {"color": GREY, "lw": 1.1, "ls": (0, (6, 4))}
    figure, axes = plt.subplots(1, 3, figsize=(WIDTH, 3.3))
    p, change = d["wrong"]["force"]
    axes[0].plot(p, change, color=BLUE, label="found")
    axes[0].axhline(100 * (factor - 1), label="change of the force", **dashed)
    axes[0].set_ylim(0, 1.5 * change.max())
    lines(axes[0], "equivalent plastic strain", "change of the flow curve, %", f"Force multiplied by {factor:g}")  # fmt: skip
    p, change = d["wrong"]["small"]
    axes[1].plot(p, change, color=BLUE, label="found")
    axes[1].plot(*d["wrong"]["one"], label="if strain were uniform", **dashed)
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


def draw_all(d: dict, folder: Path) -> None:
    with plt.rc_context(STYLE):
        whole = Maps(d, d["x"], d["y"])
        used = Maps(d, d["x"][d["used"]], d["y"][d["used"]])
        specimen(d, folder / "specimen.png")
        fe(d, folder / "fe.png")
        fe_strain(d, folder / "fe_strain.png")
        images(d, folder / "images.png")
        dic(d, whole, folder / "dic.png")
        dic_error(d, whole, folder / "dic_error.png")
        strain(d, used, folder / "strain.png")
        profile(d, folder / "profile.png")
        rows(d, folder / "rows.png")
        flow_curve(d, folder / "flow_curve.png")
        stages(d, folder / "stages.png")
        work(d, folder / "work.png")
        wrong(d, folder / "wrong.png")
