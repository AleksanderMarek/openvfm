"""Makes `gallery.md` and its figures: what each specimen shows in one test at 45 degrees.

    uv run --project scripts/stress_states --with gmsh --with scipy \\
        studies/specimens/gallery.py data/shapes [--shapes NAME ...] [--threads N]

For each specimen: stereo images of the FE model, DIC, stress by the solver at the true
parameters, figures. It reads DATA/gallery_fe/<shape> (the files of CalculiX at 45 degrees,
with `job.dat`), DATA/<shape>/45 (exact displacements) and DATA/<shape>/45_exact (exact F
and stress). Images and DIC go to DATA/gallery/<shape>, and what exists there is not made
again. With `--shapes` it stops before the figures.

A new specimen needs an entry in `SPECIMENS`, its outline and view in
`scripts/fe/shapes.py`, and its data. A sheet with cuts, which has no outline there, needs one
in `outline_of`.
"""

import argparse
import json
import os
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
HERE = ROOT / "studies/specimens"
FIGURES = HERE / "figures/gallery"
sys.path += [str(ROOT / "scripts" / part) for part in ("stress_states", "fe")]
import matplotlib.pyplot as plt  # noqa: E402
import stress_states as tool  # noqa: E402
from matplotlib.colors import BoundaryNorm, ListedColormap, Normalize  # noqa: E402
from outline import Outline  # noqa: E402
from PIL import Image  # noqa: E402
from shapes import CAMERA, OUTLINES, STEP, VIEWS, deep_notched, picture  # noqa: E402

PULL = 45  # degrees between pull and rolling direction
STEPS = 50
SEED = 1
SURFACE = tool.Surface(
    "yld2000",
    "ludwik",
    dict(zip(("Y0", "K", "n"), (164.0, 459.0, 0.43)))
    | dict(
        zip(
            (f"a{i}" for i in range(1, 9)),
            (1.071, 1.0, 0.774, 0.899, 0.923, 0.88, 0.975, 1.01),
        )
    ),
)
ELASTICITY = {"youngs_modulus": 200_000.0, "poisson_ratio": 0.3}
LEAST = 0.002  # plastic strain of the points in the plots
TOP = 0.25  # plastic strain at the end of the colour scale


@dataclass(frozen=True)
class Specimen:
    title: str
    size: str
    radius: str  # smallest, mm
    seen: str  # what the figures show
    marks: tuple = ()  # on the map from DIC: (x, y), (x, y) of the text, text


SPECIMENS = {
    "deep-notched-tall": Specimen(
        "Deep-notched",
        "45 x 75 mm",
        "11",
        "**Few stress states, but DIC keeps them.** Only uniaxial tension and plane strain; no shear, no biaxial tension. The cloud after DIC has the place and shape of that from FE, with a ragged rim of points with little strain. The gradients are wide compared with the window of the strain fit, so even the largest strain is only 5% low.",
    ),
    "hourglass": Specimen(
        "Hourglass",
        "40 x 70 mm",
        "1.0",
        "**The two dark patches are the arms**, which run at 35 degrees to the pull and so are pulled near the rolling and the transverse direction. The bridge between the holes does reach equibiaxial tension, for which the shape was chosen, but at about 0.7% plastic strain with 0.2% of the plastic work and about 1.4% of the points. DIC keeps the picture; the strain at the neck (R3) is 18% low, and the shear side at small strain is smeared.",
    ),
    "spline-notch": Specimen(
        "Spline notch",
        "30 x 138 mm",
        "1.4",
        "**The centre strains most of the material, the lobes have the peaks.** The peaks at R1.6 are 25% low after DIC (0.200 against 0.268), the centre is right. So the darkest points of FE are missing on the right, and those near them moved. Much of the region deforms little: the yellow points are from there. The small clumps in compression, far from the rest of the FE plot, hold about 0.1% of the points. Two points in the thin tips between notch and edge are lost.",
    ),
    "d-specimen": Specimen(
        "D specimen",
        "82.6 x 110.1 mm",
        "2.54",
        "**Shear and compression are reached, but at little strain**: together they hold about 10% of the points after DIC but do only 4% of the plastic work. The streak at the lower left of the FE plot is the outer rim on the right, compressed along the pull by bending, at about 0.5% plastic strain. DIC scatters it into a cloud. The thin arm is in plain uniaxial tension, with about 10% strain, and has 12 points across. The peaks at the R6.35 notches are 20% low.",
    ),
    "perforated-cross": Specimen(
        "Perforated cross",
        "30 x 70 mm",
        "0.5",
        "**The widest spread, and most of what is wrong after DIC.** All kinds of stress do some work, shear 13% and equibiaxial tension 2%, the latter at about 1.2% plastic strain in the middle. Even so, 73% of the points after DIC are nearest to uniaxial tension, and 75% of those from FE. The trouble is that the strain sits at radii of 0.5 to 1.5 mm, 3 to 10 points: the largest, at the outer ends of the slots, falls from 0.236 to 0.144, the dark points between the two lobes vanish, and points move into lines which FE does not have. The same happens with exact displacements, so it is the strain fit and not DIC.",
    ),
    "compliant": Specimen(
        "Compliant",
        "65.7 x 140 mm",
        "0.9",
        "**After DIC, part of the picture is false.** FE has tension, shear and compression, and no biaxial tension. Shear and compression are not just a few points here: in FE, 16% of the points are nearest to shear and 9% to compression. After DIC the compression at the lower left has grown from 12 to 20% of the plastic work, and from 9 to 15% of the points, so the third panel shows too much of it. Its dark points, the largest value of 0.228 included, are the thin green strips along the outer side of the slanted slots, which FE does not have; the true peak at the end of the central hole falls from 0.252 to 0.127. **The strain fit makes them**: its window reaches 8 points to each side, the slots are 7 to 11 points wide, and so it mixes the displacements of both sides. With exact displacements the strips have up to 0.21 plastic strain, where FE has 0.007; without the points beyond the slot the fit gives 0.008. DIC itself is as good here as elsewhere.",
        (
            ((-12.6, 14.5), (-44, 38), "false strain,\nsee text"),
            ((12.6, -14.5), (24, -38), "false strain"),
        ),
    ),
}


def outline_of(name: str) -> Outline:
    return deep_notched() if name == "deep-notched-tall" else OUTLINES[name].sheet


# --- Images and DIC ----------------------------------------------------------------------


def run(script: str, log: Path, *options) -> None:
    command = [
        "uv",
        "run",
        "--project",
        ROOT / "scripts/dic",
        ROOT / "scripts/dic" / script,
    ]
    print(f"{script} -> {log}", flush=True)
    with open(log, "w") as out:
        done = subprocess.run(
            [*map(str, command), *map(str, options)], stdout=out, stderr=out
        )
    if done.returncode:
        raise SystemExit(f"{script} failed, see {log}")


def measure(data: Path, name: str, threads: int) -> None:
    """Images and DIC, unless they exist."""
    folder = data / "gallery" / name
    if (folder / "dic/Uz" / f"{STEPS - 1}.csv").exists():
        return
    folder.mkdir(parents=True, exist_ok=True)
    shape, view = OUTLINES[name], picture(OUTLINES[name], VIEWS[name])
    sides = sorted(CAMERA, reverse=view.wide > view.high)
    if not (folder / f"images/cam1_{STEPS:02d}.tiff").exists():
        run(
            "stereo_images.py",
            folder / "images.log",
            *("--calculix", data / "gallery_fe" / name, "--roi", shape.roi),
            *("--output", folder / "images", "--realistic", "--step", STEP),
            *("--scale", view.scale, "--camera", *sides, "--centre"),
            *(view.left + view.wide / 2, view.bottom + view.high / 2),
            *("--target", view.scale / 0.02, "--threads", threads),
        )
    run(
        "stereo_correlate.py",
        folder / "dic.log",
        *("--images", folder / "images", "--output", folder / "dic"),
        *("--noise", 0.41, 0.0385, SEED, "--vibration", 0.02),
        *("--max-displacement", 140, "--leave-out", 1.25, "--threads", threads),
    )


# --- Stress states -----------------------------------------------------------------------


@dataclass
class Result:
    fe: tool.States
    fit: tool.States  # the solver's strain from exact displacements
    dic: tool.States
    scale: float  # mm per pixel
    errors: dict[str, float]


def dic_errors(folder: Path) -> tuple[dict[str, float], float]:
    """Of U and V against the FE model behind the images, both in axes which tilt with the
    sheet, less the mean of each image: it is mostly vibration, and not strain."""
    exact, dic = folder / "images/exact_level", folder / "dic"
    scale = json.loads((folder / "images/setup.json").read_text())["mm_per_pixel"]
    x = tool.read_grid(dic / "X.csv")
    error = np.stack(
        [
            tool.read_steps(dic / n, STEPS) - tool.read_steps(exact / n, STEPS)
            for n in ("Ux", "Uy")
        ]
    )
    error = (error - np.nanmean(error, (2, 3), keepdims=True)) / scale
    valid = np.isfinite(x)
    padded = np.pad(valid, 1)
    rows, columns = valid.shape
    around = [
        padded[1 + i : 1 + i + rows, 1 + j : 1 + j + columns]
        for i in (-1, 0, 1)
        for j in (-1, 0, 1)
    ]
    # As in stereo_correlate.py: edge points have a neighbour outside.
    inside = np.logical_and.reduce(around)
    found = {
        "inside": float(np.sqrt((error[..., inside] ** 2).mean())),
        "edge": float(np.sqrt((error[..., valid & ~inside] ** 2).mean())),
        "largest": float(np.nanmax(np.abs(error))),
        "lost": int(np.isfinite(tool.read_grid(exact / "X.csv")).sum() - valid.sum()),
    }
    return found, scale


def partial_subsets(name: str, states: tool.States, scale: float) -> float:
    """Share of the points of the grid with less than 0.6 of their subset on the specimen.
    Their displacement comes from the points around them."""
    outline, half, limit = outline_of(name), 10, 0.6
    x, y = np.nanmean(states.x, 0), np.nanmean(states.y, 1)
    columns = np.arange(
        np.nanmin(x) / scale - half - 1, np.nanmax(x) / scale + half + 2
    )
    rows = np.arange(np.nanmin(y) / scale - half - 1, np.nanmax(y) / scale + half + 2)
    material = np.zeros((len(rows), len(columns)))
    for k, row in enumerate(rows):
        for a, b in outline.intervals(row * scale) / scale:
            material[k] += (columns > a) & (columns < b)
    total = np.pad(material.cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    r, c = np.nonzero(np.isfinite(states.x))
    i, j = (
        np.rint(v / scale - lines[0]).astype(int)
        for v, lines in ((states.y[r, c], rows), (states.x[r, c], columns))
    )
    low, high = -half, half + 1
    covered = (
        total[i + high, j + high]
        - total[i + low, j + high]
        - total[i + high, j + low]
        + total[i + low, j + low]
    )
    return float((covered < limit * (2 * half + 1) ** 2).mean())


def evaluate(data: Path, name: str) -> Result:
    angle = 90.0 - PULL
    folder = data / "gallery" / name
    options = {"material_angle": angle, "elasticity": ELASTICITY}
    states = [
        tool.read_states(path, SURFACE, **options, fe_stress=fe)
        for path, fe in (
            (data / name / f"{PULL}_exact", True),
            (data / name / str(PULL), False),
            (folder / "dic", False),
        )
    ]
    # The images have their origin in the corner. The grids have the same points.
    if any(s.x.shape != states[0].x.shape for s in states):
        raise SystemExit(f"{name}: the grids differ")
    for s in states[1:]:
        s.x = np.where(np.isfinite(s.x), states[0].x, np.nan)
        s.y = np.where(np.isfinite(s.y), states[0].y, np.nan)
    errors, scale = dic_errors(folder)
    errors["partial"] = partial_subsets(name, states[0], scale)
    return Result(*states, scale, errors)


def moved(result: Result, states: tool.States) -> tuple[float, float]:
    """Median and 95% of the distance between the stress and that of FE, both over the
    flow stress, at the points of the plots."""
    shown = (states.plastic_strain[-1] > LEAST) & (result.fe.plastic_strain[-1] > LEAST)
    away = states.normalised(SURFACE)[shown] - result.fe.normalised(SURFACE)[shown]
    size = np.sqrt((away**2 * [1, 1, 2]).sum(-1))
    return float(np.median(size)), float(np.quantile(size, 0.95))


# --- Figures -----------------------------------------------------------------------------

INK, GREY = "#191919", "#666666"
STYLE = {
    "font.size": 9,
    "axes.titlesize": 9.5,
    "axes.titlelocation": "left",
    "axes.labelcolor": GREY,
    "axes.edgecolor": "#b5b5b5",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.color": GREY,
    "ytick.color": GREY,
    "text.color": INK,
    "figure.constrained_layout.use": True,
}
WIDTH, DPI = 9.0, 110  # 990 pixels, about the text width of a GitHub page
# Dark for much strain. The brightest part, hard to see on white, is left out.
COLOURS = ListedColormap(plt.get_cmap("viridis_r")(np.linspace(0.06, 1, 256)))
COLOURS.set_under("#e3e3e3")
NORM = Normalize(0, TOP)
MAP_NORM = Normalize(LEAST, TOP)
LABEL = "equivalent plastic strain at the last step"
# The share of points in a hexagon: another quantity, so another hue. The lightest is still
# seen on white, so that a hexagon with one point is not lost.
# Classes with round limits, in %, narrow where most hexagons are. One set for all specimens.
SHARE_LIMITS = (0, 0.1, 0.5, 1, 2, 4)
ORANGES = plt.get_cmap("Oranges")
SHARES = ListedColormap(ORANGES(np.linspace(0.1, 1, len(SHARE_LIMITS))))
SHARE_NORM = BoundaryNorm(SHARE_LIMITS, SHARES.N, extend="max")


def palette(shares: bool = False, blank: bool = False) -> Image.Image:
    """190 colours of the strain scale, that below it, and greys. With `shares`, part of
    both goes to 64 colours of the scale of the hexagons, or to black if `blank`."""
    strain, grey = (128, 63) if shares else (190, 65)
    colours = [COLOURS(v)[:3] for v in np.linspace(0, 1, strain)]
    colours += [COLOURS(-1.0)[:3]]
    if shares:
        # Those of the classes, and more for where the outlines cross them.
        ramp = [*SHARES.colors, *ORANGES(np.linspace(0.1, 1, 64 - SHARES.N))]
        colours += [(0, 0, 0) if blank else c[:3] for c in ramp]
    colours += [(v, v, v) for v in np.linspace(0, 1, grey)]
    image = Image.new("P", (1, 1))
    image.putpalette([round(255 * c) for colour in colours for c in colour])
    return image


def save(
    figure, name: str, points: bool = False, dpi: int = 140, shares: bool = False
) -> None:
    """Figures with many `points` get 256 colours, or they become large."""
    FIGURES.mkdir(parents=True, exist_ok=True)
    path = FIGURES / f"{name}.png"
    figure.savefig(path, dpi=dpi if points else DPI, facecolor="white")
    # The hexagons are in the last third. Left of it their colours are not used, or the
    # blurred edges of the points would take them.
    third = figure.axes[2].get_position().x0 if shares else 0
    plt.close(figure)
    if points:
        image = Image.open(path).convert("RGB")
        few = image.quantize(palette=palette(shares), dither=Image.Dither.NONE)
        index = np.array(few)
        if shares:
            left = image.quantize(
                palette=palette(shares, blank=True), dither=Image.Dither.NONE
            )
            edge = round(third * image.width) - 60  # room for the labels of the axis
            index[:, :edge] = np.asarray(left)[:, :edge]
        # PIL takes a light grey for white.
        index[(np.asarray(image) == 255).all(-1)] = 255
        few.putdata(index.ravel().tolist())
        few.save(path, optimize=True)


def draw_map(ax, name: str, states: tool.States, labels: bool = True):
    """On the undeformed outline; grey where the plastic strain is below `LEAST`."""
    x, y = states.x, states.y
    columns, rows = np.nanmean(x, 0), np.nanmean(y, 1)
    pitch = float(np.nanmedian(np.diff(columns)))
    # Columns without any point have no coordinate, so count from the first which has one.
    c0 = int(np.flatnonzero(np.isfinite(columns))[0])
    left = columns[c0] - (c0 + 0.5) * pitch
    r0 = int(np.flatnonzero(np.isfinite(rows))[0])
    bottom = rows[r0] - (r0 + 0.5) * pitch
    height, width = x.shape
    box = (left, left + width * pitch, bottom, bottom + height * pitch)
    drawn = ax.imshow(
        states.plastic_strain[-1],
        cmap=COLOURS,
        norm=MAP_NORM,
        extent=box,
        origin="lower",
        interpolation="nearest",
        zorder=1,
    )
    for loop in outline_of(name).loops():
        ring = loop.polygon()
        ax.plot(*np.r_[ring, ring[:1]].T, color="#555555", linewidth=0.8, zorder=2)
    # The same share of every panel stays free around the region.
    side = 1.08 * max(box[1] - box[0], box[3] - box[2]) / 2
    middle = (box[0] + box[1]) / 2, (box[2] + box[3]) / 2
    ax.set(
        xlim=(middle[0] - side, middle[0] + side),
        ylim=(middle[1] - side, middle[1] + side),
        aspect="equal",
    )
    # Above the right corner: the rolling direction.
    if labels:
        # Above the right corner: the rolling direction.
        corner = {"xycoords": "axes fraction", "textcoords": "offset points"}
        corner |= {"ha": "center", "va": "center", "annotation_clip": False}
        ax.annotate("\u2194", (1, 1), (-9, 10), **corner, rotation=45, fontsize=15)
        ax.annotate("RD", (1, 1), (-27, 9), **corner)
        ax.set(xlabel="x, mm", ylabel="y, mm (pull)")
    return drawn, side


def largest(states: tool.States) -> str:
    return f"largest {np.nanmax(states.plastic_strain[-1]):.3f}"


def draw_maps(name: str, result: Result) -> None:
    figure, axes = plt.subplots(1, 2, figsize=(WIDTH, 4.2))
    for ax, states, title in zip(
        axes, (result.fe, result.dic), ("From FE, exact strain", "From DIC")
    ):
        drawn, side = draw_map(ax, name, states)
        ax.set_title(f"{title}: {largest(states)}")
    for at, beside, text in SPECIMENS[name].marks:
        arrow = {"arrowstyle": "->", "color": INK, "lw": 0.8}
        axes[1].annotate(text, at, beside, arrowprops=arrow, zorder=4, va="center")
    bar = figure.colorbar(drawn, ax=axes, extend="both", shrink=0.85, label=LABEL)
    bar.set_ticks([LEAST, 0.05, 0.1, 0.15, 0.2, 0.25])
    save(figure, f"{name}-map")


def label_states(ax) -> None:
    ax.set(xlabel=r"$\sigma_{11}$ / flow stress", ylabel=r"$\sigma_{22}$ / flow stress")


def draw_pair(name: str, result: Result, binned: str = "dic") -> None:
    """Points from FE and after DIC, then those of `binned`, "fe" or "dic", in hexagons."""
    with plt.rc_context({"font.size": 10.5, "axes.titlesize": 10.5}):
        figure, axes = plt.subplots(1, 3, figsize=(11.0, 4.5))
        for ax, states, title in zip(
            axes, (result.fe, result.dic), ("From FE, exact stress", "After DIC")
        ):
            drawn = tool.draw_states(
                ax, states, SURFACE, NORM, COLOURS, LEAST, size=2.0
            )
            count = int((states.plastic_strain[-1] > LEAST).sum())
            ax.set_title(f"{title}: {count} points")
        states = getattr(result, binned)
        hexagons = tool.draw_frequency(
            axes[2], states, SURFACE, SHARE_NORM, SHARES, LEAST
        )
        source = {"fe": "From FE", "dic": "After DIC"}[binned]
        axes[2].set_title(f"{source}: share of points")
        for ax in axes:
            label_states(ax)
        below = {"location": "bottom", "extend": "max"}
        figure.colorbar(drawn, ax=axes[:2], shrink=0.6, aspect=35, label=LABEL, **below)
        figure.colorbar(
            hexagons,
            ax=axes[2],
            shrink=0.9,
            aspect=18,
            label="share of points in a hexagon, %",
            ticks=SHARE_LIMITS,
            format="%g",
            location="bottom",
        )
        save(figure, f"{name}-states", points=True, dpi=120, shares=True)


def draw_overview(results: dict[str, Result]) -> None:
    count = 3
    blocks = -(-len(results) // count)
    figure, axes = plt.subplots(
        2 * blocks, count, figsize=(WIDTH, 5.75 * blocks), squeeze=False
    )
    for ax in axes.flat:
        ax.set_axis_off()
    for k, (name, result) in enumerate(results.items()):
        above, below = axes[2 * (k // count) : 2 * (k // count) + 2, k % count]
        drawn, side = draw_map(above, name, result.dic, labels=False)
        above.set_title(f"{SPECIMENS[name].title}: {largest(result.dic)}")
        left, low = above.get_xlim()[0], above.get_ylim()[0]
        long = 20 if side > 30 else 10
        above.plot(
            [left, left + long], [low, low], color=INK, linewidth=2, clip_on=False
        )
        above.annotate(
            f"{long} mm", (left, low), (0, -3), textcoords="offset points", va="top"
        )
        below.set_axis_on()
        tool.draw_states(below, result.dic, SURFACE, NORM, COLOURS, LEAST, size=1.2)
        label_states(below)
    figure.colorbar(
        drawn,
        ax=axes,
        extend="both",
        shrink=0.5,
        label=LABEL,
        location="bottom",
        aspect=40,
    ).set_ticks([LEAST, 0.05, 0.1, 0.15, 0.2, 0.25])
    save(figure, "overview", points=True, dpi=120)


# --- The document ------------------------------------------------------------------------

HEAD = """# Gallery of tests

Six specimens, each pulled once at 45 degrees to the rolling direction: which stress states does the test reach, and what is left of them after DIC? Material: Yld2000-2D with the DC04-like parameters of [log.md](log.md), sheet of 1.5 mm. Everything is simulated: FE, then stereo images with realistic speckles, light, noise and vibration, then DIC. Made by [`gallery.py`](gallery.py).

![Plastic strain and stress states of all six, after DIC](figures/gallery/overview.png)

*Top: equivalent plastic strain at the last step, from DIC, one colour scale for all. Below: stress of the same points on the yield surface. The pull is vertical, and the rolling direction points to the upper right. The largest value of `compliant` is false, see there.*

**What the fits say** ([log.md](log.md), "Results"). No single test of another shape replaces three deep-notched ones once strain comes from displacements. With noise, and 8 rows removed at each loaded end, three deep-notched tests (30, 45 and 60 degrees) give the yield stress in tension within 0.60% at the worst angle (0.42 to 0.74 over three repeats). One test of the best other shape, the spline notch, gives 1.62% (1.60 to 1.63), and one deep-notched test 4.16% (2.81 to 4.25). Without removed rows those two are equal. With exact strain, one test of any shape is within 2.0%, and three within 0.25%. So **a wide spread of stress states, as in the pictures below, does not make a test better by itself**: the fit of strain is biased at tight radii, and in `compliant` it reaches across the slots.

{summary}

*Each stress belongs to the nearest of five kinds, by the ratio of its principal stresses s2 / s1: equibiaxial tension 1, plane strain 0.5, uniaxial tension 0, shear -1, uniaxial compression and beyond. The borders are at 0.72, 0.24, -0.41 and -2.41. Shares are of the plastic work of the whole test, over all points and steps of the region. In this material plane strain lies at s2 / s1 of about {plane}.*

## How to read the stress plots

- They follow Fig. 26a of the 2020 paper: s22 against s11 in material axes, 1 the rolling direction. The black outline is the yield surface without shear stress; each grey one inside has 5% more shear stress, as a share of the yield stress in pure shear.
- **Stress is divided by the flow stress at the plastic strain of the point**, so all points lie on one surface whatever their hardening. The paper shows points at 3% plastic strain instead.
- Points above {least} plastic strain at the last step, coloured by it; those with the most lie on top. Colour by shear stress was tried too, but it repeats what the outlines say.
- **The third panel counts the points of the middle one**, after DIC, because points in a scatter plot hide each other. It cuts the plane into regular hexagons, 0.1 of the flow stress wide. The colour of a hexagon is its share of all points of the middle panel. White means no point. The colours are classes with limits at {limits} and {top}%, the same for all six specimens. The classes are narrow at the bottom, because most hexagons hold few points.
- **It counts points, not plastic work.** The points form a regular grid, so their share is the share of the area of the region which is above {least} plastic strain. A point with little plastic strain counts as much as one with much.
- **One hexagon is not one kind of stress.** Uniaxial tension at different angles to the rolling direction falls in different hexagons: along it near (1, 0), across it near (0, 1), and at 45 degrees near (0.5, 0.5), with shear stress. Equibiaxial tension and plane strain can lie near (0.5, 0.5) or above too. So the question "how many points are in uniaxial tension" is answered by the table of kinds under each specimen, and not by one hexagon.
- **A projection hides the shear stress of a point.** A point in the middle is not inside the surface: it has much shear stress. For exact data the outline on which a point lies tells it.
- **From FE**: Cauchy stress of the FE model, turned into material axes. Points just outside the surface come from interpolation between integration points where bending changes the sign of the stress within an element, not from the material. At most {outside} of the points of a shape are more than 2% outside; {beyond} of all six lie beyond the axes.
- **After DIC**: stress which the solver computes from DIC strain **with the true parameters**, so the difference to FE comes from strain alone. The solver keeps stress on or inside the surface, so **wrong strain moves a point along the surface, never off it**. Points inside have unloaded.
- No rows are removed at the loaded ends, and no other point is left out.
"""

SECTION = """
## {title}

![{title}, drawing](figures/{name}.png)

{size} between the held ends, smallest radius {radius} mm. Region {region} mm, {scale:.1f} µm per pixel, {pitch:.3f} mm between points.

![{title}, plastic strain](figures/gallery/{name}-map.png)

![{title}, stress states](figures/gallery/{name}-states.png)

| Nearest to | Plastic work, FE, % | Plastic work, DIC, % | Points, FE, % | Points, DIC, % |
|---|---|---|---|---|
{shares}

After DIC, {half} hexagons hold half of the points, and {most} hexagons hold 90% of them.

{seen}
"""

TAIL = """
## Can the DIC be trusted?

{errors}

*RMS error of U and V over all 50 steps against the exact displacements of the same FE model, less the mean of each image, which is mostly vibration. Edge points have a neighbour outside the specimen. Partial subset: points with less than 0.6 of their subset on the specimen; DIC leaves them out, and their displacement comes from the points around them. Lost: farther than 1.25 steps from any point which DIC found, at the ends of narrow slots or in thin tips.*

{moves}

*Distance between the stress of a point and that of FE, over the flow stress, at the points of the plots (sqrt(d11² + d22² + 2 d12²)). "Strain fit" uses exact displacements with the same local fit of strain, so it has the bias of the fit but no error of DIC.*

- **Images**: two cameras of 2448 x 2048 pixels, 20 degrees apart, look of real photographs (`--realistic`), noise with variance 0.41 + 0.0385 x grey level, vibration of 0.02 pixels, one seed. The camera does not move, and its picture holds the region at every step. A calibration plate as large as the scale asks for.
- **DIC**: subset 21, 9 pixels between points, all 50 load steps. Strain by the default local fit (planes, sigma 2.65 points), bending removed with order 3.
- **Not in the pictures**: buckling, stress through the thickness at radii below the sheet thickness, other seeds.

```sh
{command}
```

FE at 45 degrees with `job.dat` must be in `data/shapes/gallery_fe/<shape>`, exact fields in `data/shapes/<shape>`. Images and DIC go to `data/shapes/gallery/<shape>` and are kept. A new shape needs an entry in `SPECIMENS`.
"""

COMMAND = """uv run --project scripts/stress_states --with gmsh --with scipy \\
    studies/specimens/gallery.py data/shapes --threads 14"""


def plane_strain_ratio() -> float:
    """s2 / s1 of tension along the rolling direction without strain across it: where the
    equivalent stress does not change with s2."""
    second = np.linspace(0, 1, 2001)
    first = np.ones_like(second)
    stress = np.stack([first, second, 0 * first], -1)
    return float(second[SURFACE.equivalent(stress).argmin()])


def outside(results: dict[str, Result]) -> dict[str, str]:
    """Points of FE outside the surface, and outside the axes of the plots."""
    shares, beyond = [], 0
    for r in results.values():
        stress = r.fe.normalised(SURFACE)[r.fe.plastic_strain[-1] > LEAST]
        shares.append((SURFACE.equivalent(stress) > 1.02).mean())
        beyond += int((np.abs(stress[:, :2]) > tool.LIMIT).any(1).sum())
    return {"outside": f"{100 * max(shares):.1f}%", "beyond": str(beyond)}


def binned_counts(states: tool.States) -> tuple[int, int]:
    """Smallest numbers of hexagons which hold half and 90% of the points."""
    figure, ax = plt.subplots()
    shares = tool.draw_frequency(
        ax, states, SURFACE, SHARE_NORM, SHARES, LEAST
    ).get_array()
    plt.close(figure)
    return tool.fewest(shares, 50), tool.fewest(shares, 90)


def table(rows: list[list[str]]) -> str:
    lines = ["| " + " | ".join(row) + " |" for row in rows]
    return "\n".join([lines[0], "|" + "---|" * len(rows[0]), *lines[1:]])


def percent(share: float) -> str:
    return "0" if share < 5e-4 else f"{100 * share:.1f}"


def document(results: dict[str, Result]) -> str:
    kinds = list(tool.KINDS)
    shares = {
        name: [tool.work_shares(s, SURFACE) for s in (r.fe, r.dic)]
        for name, r in results.items()
    }
    summary = [
        ["Plastic work, FE / DIC, %", *kinds, "Largest plastic strain, FE / DIC"]
    ]
    errors = [
        [
            "Pixels",
            "Inside",
            "Edge",
            "Largest",
            "Partial subset, % of points",
            "Points lost",
        ]
    ]
    moves = [["Median; 95%, % of the flow stress", "Strain fit", "DIC"]]
    for name, r in results.items():
        title, (fe, dic) = SPECIMENS[name].title, shares[name]
        top = [np.nanmax(s.plastic_strain[-1]) for s in (r.fe, r.dic)]
        summary.append(
            [
                title,
                *(f"{percent(fe[k])} / {percent(dic[k])}" for k in kinds),
                f"{top[0]:.3f} / {top[1]:.3f}",
            ]
        )
        e = r.errors
        lost = f"{e['lost']} of {int(np.isfinite(r.fe.x).sum())}"
        errors.append(
            [title]
            + [f"{e[k]:.3f}" for k in ("inside", "edge")]
            + [f"{e['largest']:.2f}", f"{100 * e['partial']:.1f}", lost]
        )
        pairs = (moved(r, s) for s in (r.fit, r.dic))
        moves.append([title, *(f"{100 * a:.1f}; {100 * b:.1f}" for a, b in pairs)])
    parts = [
        HEAD.format(
            **outside(results),
            summary=table(summary),
            least=LEAST,
            limits=", ".join(f"{v:g}" for v in SHARE_LIMITS[1:-1]),
            top=f"{SHARE_LIMITS[-1]:g}",
            plane=f"{plane_strain_ratio():.2f}",
        )
    ]
    for name, r in results.items():
        fe, dic = shares[name]
        shape, it = OUTLINES[name], SPECIMENS[name]
        points = [tool.point_shares(s, SURFACE, LEAST) for s in (r.fe, r.dic)]
        half, most = binned_counts(r.dic)
        pitch = float(np.nanmedian(np.diff(r.fe.x, axis=1)))
        parts.append(
            SECTION.format(
                name=name,
                title=it.title,
                size=it.size,
                radius=it.radius,
                region=f"{r.fe.x.shape[1] * pitch:.1f} x {shape.roi:g}",
                scale=1000 * r.scale,
                pitch=pitch,
                shares="\n".join(
                    "| "
                    + " | ".join([k, *(percent(v[k]) for v in (fe, dic, *points))])
                    + " |"
                    for k in kinds
                ),
                half=half,
                most=most,
                seen=it.seen,
            )
        )
    parts.append(TAIL.format(errors=table(errors), moves=table(moves), command=COMMAND))
    return "".join(parts)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("data", type=Path)
    parser.add_argument("--shapes", nargs="+", choices=SPECIMENS)
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args()
    data = args.data.resolve()
    os.environ.setdefault("RAYON_NUM_THREADS", str(args.threads))
    for name in args.shapes or SPECIMENS:
        measure(data, name, args.threads)
    if args.shapes:
        return
    plt.rcParams.update(STYLE)
    results = {name: evaluate(data, name) for name in SPECIMENS}
    for name, result in results.items():
        draw_maps(name, result)
        draw_pair(name, result)
    draw_overview(results)
    (HERE / "gallery.md").write_text(document(results))


if __name__ == "__main__":
    main()
