"""Drawings of the shapes of `shapes.py`, to scale, and a table of their numbers.

    uv run --project scripts/fe --with matplotlib scripts/fe/draw_shapes.py studies/specimens/figures

    ... draw_shapes.py studies/specimens/figures --results FOLDER [--step N]

The first needs no CalculiX. One PNG for each shape: the whole with the main dimensions and
the field of view, the middle with the others, the region for DIC with its edges, and the
mesh at the smallest radius. `overview.png` has all at one scale. A star marks a dimension measured in a figure of the source, a dagger our
assumption; the others are printed or published there.

`--results` draws `states.png` instead: strain and kind of stress from the folders
FOLDER/<shape>_exact of `specimen.py --exact`.
"""

import argparse
import json
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fe import Located
from matplotlib.collections import PolyCollection
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as Drawn
from mesh import mesh, quality, radius_of
from outline import Line, Outline, near_edge
from shapes import OUTLINES, VIEWS, deep_notched, picture
from specimen import SHAPES, grid, row_widths, span

BLUE, ORANGE = "#257de0", "#f47230"
VIOLET = "#7d3cb5"
INK, GREY, LIGHT, HELD = "#191919", "#666666", "#e2e2e2", "#b9bec6"
EDGE = 1.3  # mm, the band of studies/specimens/specimen-geometries.md
plt.rcParams.update({"font.size": 7.5, "font.family": "sans-serif", "text.color": INK})

BASELINE = "deep-notched-tall"
THICKNESS = 1.5


def outline_of(name: str) -> Outline:
    return deep_notched() if name == BASELINE else OUTLINES[name].sheet


# Beyond the ends of the model, only drawn: name -> (length of each grip, its mark).
GRIPS = {
    BASELINE: (30, "†"),
    "spline-notch": (0, ""),
    "d-specimen": (22.4, ""),
    "hourglass": (40, "*"),
    "perforated-cross": (0, "†"),
    "compliant": (0, "†"),
}

# For the whole and for the middle: (kind, x or y of the line, from, to, text), then notes
# (x, y, dx, dy, text).
WHOLE = {
    BASELINE: ([("h", 30, -22.5, 22.5, "45"), ("v", 30, -37.5, 37.5, "75†")], []),
    "spline-notch": (
        [
            ("h", 62, -15, 15, "30"),
            ("h", 24, -11, 11, "22"),
            ("v", 25, -69, 69, "138"),
            ("v", 19, -39, 39, "78"),
        ],
        [(12.2, 36.2, -12, 0, "R4")],
    ),
    "d-specimen": (
        [("h", 66, -36.51, 36.51, "73.0"), ("v", 57, -52.07, 52.07, "104.1")],
        [],
    ),
    "hourglass": ([("h", 27, -20, 20, "40"), ("v", 26, -35, 35, "70*")], []),
    "perforated-cross": (
        [
            ("h", 32, -15, 15, "30"),
            ("v", 19, -35, 35, "70"),
            ("v", 0, 14.8, 28.1, "13.3"),
            ("h", 18.5, -6.72, 6.72, "13.4"),
            ("h", -17, -15, -6.72, "8.3"),
        ],
        [(0, 28.09, 9, 3, "R0.48*"), (6.25, 14.0, 5, -5, "R0.41*")],
    ),
    "compliant": (
        [
            ("h", 62, -11.25, 11.25, "22.5"),
            ("v", 47, -70, 70, "140"),
            ("v", -20, 47.71, 70, "22.3"),
            ("h", -54, -32.85, 32.85, "65.7"),
        ],
        [],
    ),
}
MIDDLE = {
    BASELINE: ([("h", 0, -11.5, 11.5, "23")], [(-14.72, 7.78, 5, 3, "R11")]),
    "spline-notch": (
        [
            ("h", 0, -6.19, 6.19, "12.38"),
            ("h", -3.6, -4.74, 4.74, "9.48"),
            ("v", -9.6, 0, 2.87, "2.87"),
        ],
        [
            (6.19, 0, 2.9, -0.6, "R1.4*"),
            (5.0, 4.6, 3.4, -0.6, "R1.6*"),
        ],
    ),
    "d-specimen": (
        [
            ("h", 2, -2.54, 2.29, "4.83"),
            ("h", -8, 15.56, 46.04, "30.5"),
            ("v", -30, -44.45, 44.45, "88.9"),
            ("v", 9, -25.44, 25.44, "50.9"),
        ],
        [
            (31.12, 45.6, -14, 1, "R6.35"),
            (4.96, 25.43, 5, 9, "R2.54"),
            (-3.2, 33.7, -14, -5, "R2.54"),
        ],
    ),
    "hourglass": (
        [
            ("h", 0, -9.14, 9.14, "18.3*"),
            ("v", 1.5, 2.5, 12, "9.5"),
            ("v", -4.5, -2.5, 2.5, "5"),
            ("v", -17, -11.76, 11.76, "23.5*"),
            ("h", 13.2, -7.62, 7.62, "15.2*"),
        ],
        [
            (9.4, -1.2, 5, -0.8, "R3"),
            (3.9, 3.0, -1.2, 3.2, "R2*"),
            (7.4, 11.6, -2.8, -1.6, "R1*"),
            (14.0, 5.97, 3.4, -2.4, "44°"),
            (6.0, 7.1, 4.0, 0.9, "66°"),
        ],
    ),
    "perforated-cross": (
        [
            ("h", 0, -5, 5, "10"),
            ("h", 0, -13, -5, "8"),
            ("h", 0, 13, 15, "2"),
            ("v", -9, -1.5, 1.5, "3"),
            ("v", 0, -7.4, 7.4, "14.8"),
            ("v", -1.6, 7.6, 10.8, "3.4"),
            ("h", 12.4, -4.31, 4.31, "8.6"),
        ],
        [
            (11.2, 4.7, -3.0, 0.9, "R1"),
            (14.0, 7.7, -2.6, 1.6, "R8"),
            (4.3, 10.7, 2.4, -1.2, "R0.55*"),
            (-14.2, 2.2, 3.4, 5.2, "R3.5"),
            (0.3, -7.45, 3.6, -0.4, "R0.85*"),
        ],
    ),
    "compliant": (
        [
            ("h", 0, -6.52, 6.52, "13.0"),
            ("h", 0, 6.52, 32.85, "26.3"),
            ("h", 11.9, -2.25, 2.25, "4.5"),
            ("v", -9, -16.16, 16.16, "32.3"),
            ("v", 14.5, -4.28, 4.28, "8.6"),
            ("v", -4, 4.27, 36.3, "32.0"),
            ("h", 30, -8.85, -6.09, "2.8"),
        ],
        [
            (6.7, 36.25, 7, -1.5, "R0.9"),
            (13.4, 5.05, -3.8, -2.2, "R2.7"),
            (18.7, 8.0, 4.4, 1.6, "R2.7"),
            (1.6, 15.5, 2.6, 4.5, "R2.25"),
        ],
    ),
}


def patch(outline: Outline, **style) -> PathPatch:
    points, codes = [], []
    for loop in outline.loops():
        ring = loop.polygon(0.1)
        points += [*ring, ring[0]]
        codes += [Drawn.MOVETO] + [Drawn.LINETO] * (len(ring) - 1) + [Drawn.CLOSEPOLY]
    # Holes run either way, so fill where a path is crossed an odd number of times.
    return _EvenOdd(Drawn(points, codes), **style)


class _EvenOdd(PathPatch):
    """Matplotlib fills by winding number, so holes must run against the outer loop."""

    def __init__(self, path, **style):
        parts, start = [], 0
        ends = np.flatnonzero(path.codes == Drawn.CLOSEPOLY)
        for i, end in enumerate(ends):
            ring = path.vertices[start : end + 1]
            x, y = ring.T
            positive = np.sum(x[:-1] * y[1:] - x[1:] * y[:-1]) > 0
            parts.append(ring if positive == (i == 0) else ring[::-1])
            start = end + 1
        super().__init__(Drawn(np.concatenate(parts), path.codes), **style)


def draw(ax, name: str) -> None:
    outline = outline_of(name)
    (x0, y0), (x1, y1) = outline.limits()
    if name == "d-specimen":
        x1 = 36.51
    length, _ = GRIPS[name]
    if length:
        style = {"fc": HELD, "ec": GREY, "lw": 0.5, "hatch": "////"}
        for y in (y1, y0 - length):
            ax.add_patch(Rectangle((x0, y), x1 - x0, length, **style))
    ax.add_patch(patch(outline, fc=LIGHT, ec=INK, lw=0.8))
    for y, inwards in ((y0, 1e-6), (y1, -1e-6)):
        held = outline.intervals(y + inwards)[0]
        ax.plot(held, [y, y], color=ORANGE, lw=2.2, solid_capstyle="butt")
    roi = SHAPES[name].roi
    left, right = span(outline, roi)
    style = {"fc": "none", "ec": BLUE, "lw": 1.1, "ls": "--"}
    ax.add_patch(Rectangle((left, -roi / 2), right - left, roi, **style))
    seen = picture(SHAPES[name], VIEWS[name])
    style = {"fc": "none", "ec": VIOLET, "lw": 0.9}
    ax.add_patch(Rectangle((seen.left, seen.bottom), seen.wide, seen.high, **style))


def dimension(ax, lines: list, notes: list, size: float) -> None:
    """`size` of the picture in mm: short lines get their text beside them."""
    white = {"fc": "white", "ec": "none", "pad": 0.6, "alpha": 0.85}
    for kind, at, a, b, text in lines:
        ends = ((a, at), (b, at)) if kind == "h" else ((at, a), (at, b))
        short = b - a < 0.09 * size
        arrow = {"arrowstyle": "<->", "lw": 0.6, "color": INK}
        arrow |= {"shrinkA": 0, "shrinkB": 0, "mutation_scale": 4 if short else 7}
        ax.annotate("", *ends, arrowprops=arrow)
        ax.plot(*np.transpose(ends), lw=0)  # so that the axes make room for it
        aside = 0.025 * size if short else 0
        x, y = np.mean(ends, 0) + ((0, aside) if kind == "h" else (aside, 0))
        turned = 90 if kind == "v" and not short else 0
        if text:
            place = {"ha": "center", "va": "center", "rotation": turned}
            ax.text(x, y, text, bbox=white, **place)
    arrow = {"arrowstyle": "->", "lw": 0.6, "color": INK, "shrinkA": 0, "shrinkB": 0}
    for x, y, dx, dy, text in notes:
        place = {"ha": "center", "va": "center"}
        ax.annotate(
            text, (x, y), (x + dx, y + dy), bbox=white, arrowprops=arrow, **place
        )


def points_of(name: str):
    """The grid of `specimen.py`: x, y, pitch, model and which points lie in it."""
    shape, outline = SHAPES[name], outline_of(name)
    model = mesh(shape.sheet, shape.size, shape.size_at_cuts)
    left, right = span(outline, shape.roi)
    x, y, pitch = grid(right - left, shape.roi, shape.pitch)
    x = x + (left + right) / 2
    inside = Located(model, np.stack([x.ravel(), y.ravel()], 1)).inside.reshape(x.shape)
    return x, y, pitch, model, inside


def smallest_radius(name: str) -> tuple[float, np.ndarray]:
    """And where it is."""
    found = []
    for loop in outline_of(name).loops():
        for part, curve in zip(loop.parts, loop.curves(0.02)):
            if not isinstance(part, Line):
                near = [radius_of(curve[i : i + 3]) for i in range(len(curve) - 2)]
                found.append((min(near), curve[int(np.argmin(near)) + 1]))
    return min(found, key=lambda pair: (round(pair[0], 2), -pair[1][1], -pair[1][0]))


def length_of(elements: np.ndarray, nodes: np.ndarray, at: np.ndarray) -> float:
    """Of the element side nearest to a point, mm."""
    sides = np.concatenate([elements[:, [i, (i + 1) % 4]] for i in range(4)])
    middle = nodes[sides].mean(1)
    a, b = nodes[sides[np.argmin(np.hypot(*(middle - at).T))]]
    return float(np.hypot(*(b - a)))


def sheet_of(name: str, folder: Path) -> str:
    """Draws one shape and returns its row of the table."""
    outline, shape = outline_of(name), SHAPES[name]
    x, y, pitch, model, inside = points_of(name)
    close = np.zeros(x.shape, bool)
    close[inside] = near_edge(outline, x[inside], y[inside], EDGE)
    share = close.sum() / inside.sum()
    radius, where = smallest_radius(name)
    side = length_of(model.elements, model.nodes, where)
    q = quality(model)
    missed, _ = row_widths(outline, x, y, inside).T

    (x0, y0), (x1, y1) = outline.limits()
    figure = plt.figure(figsize=(13, 6.6), dpi=100)
    cells = figure.add_gridspec(
        2, 3, width_ratios=(0.75, 1.5, 1), height_ratios=(1.25, 1)
    )
    whole = figure.add_subplot(cells[:, 0])
    draw(whole, name)
    dimension(whole, *WHOLE[name], max(x1 - x0, y1 - y0))
    whole.set_title(f"{name}, whole, mm", loc="left", fontsize=8.5)
    whole.autoscale_view()
    whole.margins(0.04)
    middle = figure.add_subplot(cells[:, 1])
    draw(middle, name)
    wide, high = x[0, -1] - x[0, 0], shape.roi
    dimension(middle, *MIDDLE[name], max(wide, high))
    middle.set(
        xlim=(x[0, 0] - 0.04 * wide, x[0, -1] + 0.04 * wide),
        ylim=(-0.54 * high, 0.54 * high),
    )
    middle.set_title("Middle, mm", loc="left", fontsize=8.5)
    region = figure.add_subplot(cells[0, 2])
    colours = np.full((*x.shape, 3), 1.0)
    colours[inside] = matplotlib.colors.to_rgb(LIGHT)
    colours[close] = matplotlib.colors.to_rgb(ORANGE)
    half = pitch / 2
    region.imshow(
        colours,
        origin="lower",
        interpolation="nearest",
        extent=(x[0, 0] - half, x[0, -1] + half, y[0, 0] - half, y[-1, 0] + half),
    )
    region.set_title(
        f"Region {x[0, -1] - x[0, 0] + pitch:.1f} x {shape.roi:g} mm, pitch {pitch:.3f} mm, "
        f"{inside.sum()} points\norange: within {EDGE} mm of a free edge, {share:.0%}",
        loc="left",
        fontsize=8,
    )
    detail = figure.add_subplot(cells[1, 2])
    elements = model.elements
    order = [0, 4, 1, 5, 2, 6, 3, 7]
    detail.add_collection(
        PolyCollection(
            model.nodes[elements[:, order]], fc="white", ec="#5f7fa6", lw=0.4
        )
    )
    reach = max(2.2 * radius, 1.6)
    detail.set(
        xlim=(where[0] - 1.4 * reach, where[0] + 1.4 * reach),
        ylim=(where[1] - reach, where[1] + reach),
        facecolor="#f6f6f6",
    )
    detail.set_title(
        f"Mesh at the smallest radius, {radius:.2f} mm: sides {side:.2f} mm\n"
        f"{len(elements)} CPS8R, scaled Jacobian at least {q.min():.2f}",
        loc="left",
        fontsize=8,
    )
    for ax in (whole, middle, region, detail):
        ax.set_aspect("equal")
        ax.tick_params(labelsize=6.5, colors=GREY, length=2)
        for spine in ax.spines.values():
            spine.set_color("#b5b5b5")
    figure.text(
        0.01,
        0.008,
        "orange lines: held ends of the model.  grey hatched: grips.  blue dashed: region for DIC.  violet: field of view.  "
        "* measured in a figure of the source.  † our assumption.",
        fontsize=7,
        color=GREY,
    )
    figure.tight_layout(rect=(0, 0.025, 1, 1), h_pad=2.5)
    figure.savefig(folder / f"{name}.png")
    plt.close(figure)
    return (
        f"| {name} | {x1 - x0:.1f} x {y1 - y0:.1f} | {radius:.2f} | {radius / THICKNESS:.1f} | "
        f"{x[0, -1] - x[0, 0] + pitch:.1f} x {shape.roi:g} | {pitch:.3f} | {inside.sum()} | "
        f"{share:.0%} | {close.sum() * pitch**2:.0f} | {len(elements)} | {q.min():.2f} | "
        f"{side:.2f}, {np.pi / 2 * radius / side:.0f} | {int(missed.sum())} |"
    )


def overview(names: list[str], folder: Path) -> None:
    figure, ax = plt.subplots(figsize=(11, 6.6), dpi=110)
    at = 0.0
    for name in names:
        outline = outline_of(name)
        (x0, _), (x1, _) = outline.limits()
        shift = matplotlib.transforms.Affine2D().translate(at - x0, 0) + ax.transData
        before = len(ax.patches), len(ax.lines)
        draw(ax, name)
        for artist in [*ax.patches[before[0] :], *ax.lines[before[1] :]]:
            artist.set_transform(shift)
        ax.text(at + (x1 - x0) / 2, -83, name, ha="center", va="top", fontsize=9)
        at += x1 - x0 + 18
    ax.plot([0, 20], [-97, -97], color=INK, lw=2, solid_capstyle="butt")
    ax.text(22, -97, "20 mm", va="center")
    ax.set(xlim=(-6, at - 8), ylim=(-101, 82), aspect="equal")
    ax.axis("off")
    ax.set_title(
        "All shapes at one scale. Orange: held ends of the model; hatched: grips; "
        "blue dashed: region for DIC; violet: field of view",
        loc="left",
        fontsize=9,
    )
    figure.tight_layout()
    figure.savefig(folder / "overview.png")
    plt.close(figure)


def states(folder: Path, results: Path, step: int) -> None:
    """Major strain, and triaxiality where the sheet has yielded, at one load step."""
    names = [n for n in WHOLE if (results / f"{n}_exact").exists()]
    figure, axes = plt.subplots(2, len(names), figsize=(12.5, 6.6), dpi=80)
    sizes = matplotlib.colors.LinearSegmentedColormap.from_list(
        "sizes", ["#eaf4ff", "#b6d5f8", "#6aabf1", BLUE, "#1757ac", "#0a2c5c"]
    )
    kinds = matplotlib.colors.LinearSegmentedColormap.from_list(
        "kinds", ["#a83c06", ORANGE, "#dedede", "#6aabf1", "#0e3d7e"]
    )
    around = matplotlib.colors.TwoSlopeNorm(1 / 3, -1 / 3, 2 / 3)
    for name, (above, below) in zip(names, axes.T):
        exact = results / f"{name}_exact"

        def read(path, of=exact):
            return np.genfromtxt(of / path, delimiter=",")

        settings = json.loads((exact / "model.json").read_text())
        n = range(len(settings["pull"]))[step]
        half = settings["pitch"] / 2
        x, y = read("X.csv"), read("Y.csv")
        extent = [np.nanmin(x), np.nanmax(x), np.nanmin(y), np.nanmax(y)]
        extent = np.array(extent) + (-half, half, -half, half)
        a, b, c = (read(f"strain/{k}/{n}.csv") for k in ("c11", "c22", "c12"))
        major = 100 * ((a + b) / 2 + np.hypot((a - b) / 2, c))
        a, b, c = (read(f"stress/{k}/{n}.csv") for k in ("c11", "c22", "c12"))
        mises = np.sqrt(a * a - a * b + b * b + 3 * c * c)
        ratio = np.where(
            mises > settings["material"]["y0"], (a + b) / 3 / mises, np.nan
        )
        style = {"origin": "lower", "extent": extent, "interpolation": "nearest"}
        one = above.imshow(major, cmap=sizes, vmin=0, vmax=5, **style)
        two = below.imshow(ratio, cmap=kinds, norm=around, **style)
        below.set_facecolor("white")
        for loop in SHAPES[name].sheet.loops():
            ring = loop.polygon(0.1)
            for ax in (above, below):
                ax.plot(*np.r_[ring, ring[:1]].T, color=GREY, lw=0.5)
        i = np.unravel_index(np.nanargmax(major), major.shape)
        above.plot(x[i], y[i], "o", mfc="none", mec=INK, ms=8, mew=1)
        above.set_title(
            f"{name}, {settings['pull'][n]:.2f} mm\nlargest strain {major[i]:.1f}% (ring)",
            loc="left",
            fontsize=8.5,
        )
        for ax in (above, below):
            ax.set(xlim=extent[:2], ylim=extent[2:], aspect="equal")
            ax.tick_params(labelsize=6.5, colors=GREY, length=2)
    figure.tight_layout(rect=(0, 0, 0.92, 1))
    bar = figure.colorbar(
        one, cax=figure.add_axes((0.93, 0.56, 0.012, 0.34)), extend="max"
    )
    bar.set_label("major strain ln V, %")
    bar = figure.colorbar(two, cax=figure.add_axes((0.93, 0.08, 0.012, 0.34)))
    bar.set_ticks(
        [-1 / 3, 0, 1 / 3, 1 / 3**0.5, 2 / 3],
        labels=["compression", "shear", "uniaxial", "plane strain", "equibiaxial"],
    )
    figure.savefig(folder / "states.png")
    plt.close(figure)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("folder", type=Path)
    parser.add_argument("--results", type=Path)
    parser.add_argument("--step", type=int, default=-1)
    args = parser.parse_args()
    folder = args.folder
    folder.mkdir(parents=True, exist_ok=True)
    if args.results:
        states(folder, args.results, args.step)
        raise SystemExit
    print(
        "| Shape | Model, mm | Smallest radius, mm | over 1.5 mm | Region, mm | Pitch, mm | "
        "Points | Within 1.3 mm of an edge | the same, mm² | Elements | Scaled Jacobian, min | "
        "Side at that radius, mm; sides in 90° | Pieces without a point |\n"
        + "|---" * 13
        + "|"
    )
    for name in WHOLE:
        print(sheet_of(name, folder))
    overview(list(WHOLE), folder)
