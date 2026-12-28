"""Where the points of a test lie on the yield surface, and which kinds of stress do the
plastic work.

    uv run --project scripts/stress_states scripts/stress_states/stress_states.py DATA \\
        --criterion yld2000 --hardening ludwik --material-angle 45 \\
        --parameters Y0=164 K=459 n=0.43 a1=1.071 a2=1 a3=0.774 a4=0.899 a5=0.923 a6=0.88 \\
        a7=0.975 a8=1.01 --output states.png

DATA is a folder as for the command line of the solver: measured displacements (`Ux/`,
`Uy/`, and `Uz/` if there is one), or a deformation gradient `F/` with `area.csv`. The solver
computes the stress with the given parameters. `--fe-stress` takes that of `stress/`
instead, which FE models have, in fixed axes; the plastic strain still comes from `F/`.

The plot is that of Fig. 26a in Marek et al. 2020: s22 against s11 in material axes, 1 the
rolling direction, with an outline of the yield surface for every 5% of the yield stress in
pure shear. Stress is divided by the flow stress at the plastic strain of the point, so that
all points share one surface. A projection hides the shear stress of a point. Stress from the
solver obeys the yield criterion, so its points move along the surface when strain is wrong,
and never leave it.
"""

import argparse
from dataclasses import dataclass
from pathlib import Path

import matplotlib
import numpy as np
import openvfm as vfm

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402

# Kinds of stress by the angle of the principal stresses, atan2(s2, s1) with s1 >= s2, in
# degrees. Each stress belongs to the nearest, so the borders are at s2 / s1 = 0.72, 0.24 and
# -0.41, and at -2.41 for compression. Plane strain is that of an isotropic sheet,
# s2 = s1 / 2; with r = 2 it lies at 0.67.
KINDS = {
    "equibiaxial tension": 45.0,
    "plane strain": float(np.degrees(np.arctan(0.5))),
    "uniaxial tension": 0.0,
    "shear": -45.0,
    "compression": -90.0,  # uniaxial, and all below
}


def read_grid(path: Path) -> np.ndarray:
    """Values of a CSV file, NaN where a cell is empty."""
    lines = path.read_text().splitlines()
    return np.array([[float(v) if v else np.nan for v in r.split(",")] for r in lines])


def read_steps(folder: Path, count: int) -> np.ndarray:
    return np.array([read_grid(folder / f"{t}.csv") for t in range(count)])


def steps_in(folder: Path) -> int:
    return len(list(folder.glob("*.csv")))


@dataclass(frozen=True)
class Surface:
    """A material with its parameters."""

    criterion: str
    hardening: str
    parameters: dict[str, float]
    exponent: int | None = None

    @property
    def material(self) -> vfm.Material:
        return vfm.Material(self.criterion, self.hardening, exponent=self.exponent)

    def flow_stress(self, plastic_strain: np.ndarray) -> np.ndarray:
        strain = np.asarray(plastic_strain, float)
        flow = self.material.flow_stress(self.parameters, strain.ravel())
        return flow.reshape(strain.shape)

    def equivalent(self, stress: np.ndarray) -> np.ndarray:
        """Equivalent stress of (..., 3), components 11, 22, 12 in material axes."""
        s11, s22, s12 = np.moveaxis(np.asarray(stress, float), -1, 0)
        p = self.parameters
        if self.criterion == "von-mises":
            return np.sqrt(s11**2 - s11 * s22 + s22**2 + 3 * s12**2)
        if self.criterion == "hill48":
            y0 = float(self.flow_stress(np.zeros(1))[0])
            a, b, c = ((y0 / p[n]) ** 2 for n in ("s22", "s33", "s12"))
            h = (1 + a - b) / 2
            return np.sqrt(s11**2 - 2 * h * s11 * s22 + a * s22**2 + c * s12**2)
        alphas = [p.get(f"a{i}", np.nan) for i in range(1, 9)]
        power = self.exponent or 6
        if self.criterion == "yld2000-rolling":
            alphas[0] = _rolling_alpha(alphas, power)
        return _yld2000(alphas, power, s11, s22, s12)


def _yld2000(alphas, power, s11, s22, s12) -> np.ndarray:
    """Barlat et al. 2003, from the published equations."""
    a1, a2, a3, a4, a5, a6, a7, a8 = alphas

    def principal(x, y, xy):
        middle, radius = (x + y) / 2, np.hypot((x - y) / 2, xy)
        return middle + radius, middle - radius

    one, two = principal(a1 * (2 * s11 - s22) / 3, a2 * (2 * s22 - s11) / 3, a7 * s12)
    m11, m12 = 8 * a5 - 2 * a3 - 2 * a6 + 2 * a4, 4 * a6 - 4 * a4 - 4 * a5 + a3
    m21, m22 = 4 * a3 - 4 * a5 - 4 * a4 + a6, 8 * a4 - 2 * a6 - 2 * a3 + 2 * a5
    three, four = principal(
        (m11 * s11 + m12 * s22) / 9, (m21 * s11 + m22 * s22) / 9, a8 * s12
    )
    terms = abs(one - two), abs(2 * four + three), abs(2 * three + four)
    return (sum(t**power for t in terms) / 2) ** (1 / power)


def _rolling_alpha(alphas, power) -> float:
    """a1 for which the law is the flow curve along the rolling direction."""
    low, high = 0.0, 10.0
    for _ in range(60):
        middle = (low + high) / 2
        stress = float(_yld2000([middle, *alphas[1:]], power, 1.0, 0.0, 0.0))
        low, high = (middle, high) if stress < 1 else (low, middle)
    return (low + high) / 2


def turned(stress: np.ndarray, degrees: float) -> np.ndarray:
    """Components (..., 3) in axes turned by an angle from x towards y."""
    c, s = np.cos(np.radians(degrees)), np.sin(np.radians(degrees))
    s11, s22, s12 = np.moveaxis(stress, -1, 0)
    return np.stack(
        [
            c * c * s11 + s * s * s22 + 2 * c * s * s12,
            s * s * s11 + c * c * s22 - 2 * c * s * s12,
            c * s * (s22 - s11) + (c * c - s * s) * s12,
        ],
        -1,
    )


def rotation(f: np.ndarray) -> np.ndarray:
    """Angle of R in F = R U, in degrees, from x towards y."""
    return np.degrees(
        np.arctan2(f[..., 1, 0] - f[..., 0, 1], f[..., 0, 0] + f[..., 1, 1])
    )


@dataclass
class States:
    """Stress in material axes and plastic strain of a test. Steps first, then the grid;
    NaN outside the specimen."""

    x: np.ndarray
    y: np.ndarray
    stress: np.ndarray  # (steps, rows, columns, 3), MPa
    plastic_strain: np.ndarray  # (steps, rows, columns)
    area: np.ndarray  # undeformed, times the thickness

    def normalised(self, surface: Surface, step: int = -1) -> np.ndarray:
        """Stress at one step over the flow stress at the plastic strain of the point."""
        flow = surface.flow_stress(np.nan_to_num(self.plastic_strain[step]))
        return self.stress[step] / flow[..., None]

    def work(self, surface: Surface) -> np.ndarray:
        """Plastic work of every point in every step, mJ. It is the flow stress times the
        change of equivalent plastic strain, at the mean of both ends of the step."""
        start = np.zeros_like(self.plastic_strain[:1])
        p = np.concatenate([start, np.nan_to_num(self.plastic_strain)])
        flow = surface.flow_stress(p)
        area = np.nan_to_num(self.area)
        return (flow[1:] + flow[:-1]) / 2 * np.diff(p, axis=0) * area


def plastic_history(surface: Surface, stress: np.ndarray) -> np.ndarray:
    """Equivalent plastic strain after every step, from stress (steps, ..., 3): where the
    equivalent stress is the largest so far, it is the flow stress."""
    strain = np.r_[0, np.geomspace(1e-7, 10, 20000)]
    flow = surface.flow_stress(strain)
    largest = np.maximum.accumulate(surface.equivalent(stress), axis=0)
    return np.where(np.isfinite(largest), np.interp(largest, flow, strain), np.nan)


def states_of(
    f: np.ndarray,
    x: np.ndarray,
    y: np.ndarray,
    area: np.ndarray,
    surface: Surface,
    material_angle: float,
    elasticity: dict[str, float],
    fixed_stress: np.ndarray | None = None,
) -> States:
    """Of a deformation gradient, by the solver. `material_angle`: from x to the rolling
    direction, 90 less the angle between pull and rolling direction. `fixed_stress`, Cauchy
    stress in fixed axes from FE, replaces that of the solver; the plastic strain stays."""
    problem = vfm.Problem.large_deformation(
        f, x, y, area, np.zeros(len(f)), material_angle=material_angle, **elasticity
    )
    # It turns with the material already, so the material axes are a fixed angle away.
    solved = turned(
        problem.stress(surface.parameters, surface.material), material_angle
    )
    history = plastic_history(surface, solved)
    if fixed_stress is not None:
        solved = turned(fixed_stress, material_angle + rotation(f))
    return States(x, y, solved, history, area)


def kinds(stress: np.ndarray) -> np.ndarray:
    """Index into `KINDS` of the nearest kind for each stress (..., 3)."""
    s11, s22, s12 = np.moveaxis(np.asarray(stress, float), -1, 0)
    middle, radius = (s11 + s22) / 2, np.hypot((s11 - s22) / 2, s12)
    angle = np.degrees(np.arctan2(middle - radius, middle + radius))
    # From -135, equibiaxial compression, to 45. That lies at both ends, so no jump inside.
    angle = np.where(angle > 45 + 1e-6, -135.0, angle)
    centres = np.array(list(KINDS.values()))
    return np.abs(angle[..., None] - centres).argmin(-1)


def work_shares(states: States, surface: Surface) -> dict[str, float]:
    """Share of the plastic work of the whole test done nearest to each kind of stress."""
    work, kind = states.work(surface), kinds(states.stress)
    total = work.sum()
    return {name: float(work[kind == k].sum() / total) for k, name in enumerate(KINDS)}


def point_shares(
    states: States,
    surface: Surface,
    least: float = 0.002,
    step: int = -1,
) -> dict[str, float]:
    """Share of the points with more than `least` plastic strain at one step which are
    nearest to each kind of stress at that step. Every point counts once."""
    kind = kinds(states.stress[step][states.plastic_strain[step] > least])
    return {name: float((kind == k).mean()) for k, name in enumerate(KINDS)}


def fewest(shares: np.ndarray, part: float) -> int:
    """Smallest number of the `shares` which add up to `part`."""
    total = np.cumsum(np.sort(np.ravel(shares))[::-1])
    if not total.size or total[-1] < part - 1e-9:
        raise ValueError(f"the shares do not add up to {part}")
    return int(np.searchsorted(total, part - 1e-9)) + 1


LIMIT = 1.3  # of both axes


def draw_surface(ax: plt.Axes, surface: Surface, part: float = 0.05) -> None:
    """Outlines of the yield surface at shear stress in steps of `part` of the yield
    stress in pure shear. The outermost one has none."""
    line = np.linspace(-LIMIT, LIMIT, 401)
    s11, s22 = np.meshgrid(line, line)
    pure = 1 / float(surface.equivalent(np.array([0.0, 0.0, 1.0])))
    for k in range(round(1 / part)):
        shear = np.full_like(s11, k * part * pure)
        value = surface.equivalent(np.stack([s11, s22, shear], -1))
        style = ("#191919", 1.1) if k == 0 else ("#a3a3a3", 0.45)
        ax.contour(
            s11, s22, value, [1.0], colors=style[0], linewidths=style[1], zorder=3
        )


def draw_states(
    ax: plt.Axes,
    states: States,
    surface: Surface,
    norm: Normalize,
    cmap,
    least: float = 0.002,
    colour: str = "plastic-strain",
    size: float = 3.0,
    step: int = -1,
):
    """Points with more than `least` plastic strain. Those with the most lie on top."""
    draw_surface(ax, surface)
    strain = states.plastic_strain[step]
    shown = strain > least
    points, values = states.normalised(surface, step)[shown], strain[shown]
    order = np.argsort(values)
    if colour == "shear":
        pure = 1 / float(surface.equivalent(np.array([0.0, 0.0, 1.0])))
        values = np.abs(points[:, 2]) / pure
    drawn = ax.scatter(
        *points[order, :2].T,
        c=values[order],
        s=size,
        cmap=cmap,
        norm=norm,
        linewidths=0,
        rasterized=True,
        zorder=2,
    )
    _frame(ax)
    return drawn


def draw_frequency(
    ax: plt.Axes,
    states: States,
    surface: Surface,
    norm: Normalize,
    cmap,
    least: float = 0.002,
    width: float = 0.1,
    step: int = -1,
):
    """The points of `draw_states` in regular hexagons of one `width`, coloured by the
    share of the points in each. The array of the result holds these shares, in %. Points
    outside the axes are in no hexagon but count in the total. Empty ones are not drawn."""
    draw_surface(ax, surface)
    shown = states.plastic_strain[step] > least
    points = states.normalised(surface, step)[shown][:, :2]
    inside = points[(np.abs(points) <= LIMIT).all(1)]
    # Rows of hexagons are sqrt(3) widths apart in each of the two lattices of hexbin.
    span = 2 * LIMIT
    drawn = ax.hexbin(
        *inside.T,
        gridsize=(round(span / width), round(span / (np.sqrt(3) * width))),
        extent=(-LIMIT, LIMIT, -LIMIT, LIMIT),
        mincnt=1,
        cmap=cmap,
        norm=norm,
        edgecolors="face",
        linewidths=0.2,
        zorder=2,
    )
    drawn.set_array(100 * np.asarray(drawn.get_array()) / len(points))
    _frame(ax)
    return drawn


def _frame(ax: plt.Axes) -> None:
    for draw in (ax.axhline, ax.axvline):
        draw(0, color="#c9c9c9", linewidth=0.7, zorder=0)
    ticks = [-1, -0.5, 0, 0.5, 1]
    ax.set(xlim=(-LIMIT, LIMIT), ylim=(-LIMIT, LIMIT), xticks=ticks, yticks=ticks)
    ax.set_aspect("equal")


def read_states(
    folder: Path,
    surface: Surface,
    material_angle: float,
    elasticity: dict[str, float],
    thickness: float = 1.5,
    fe_stress: bool = False,
    **options,
) -> States:
    """`options` go to `openvfm.deformation` for displacements."""
    x, y = (read_grid(folder / f"{n}.csv") for n in ("X", "Y"))
    if (folder / "F").is_dir():
        count = steps_in(folder / "F/c11")
        f = np.stack(
            [read_steps(folder / f"F/c{ij}", count) for ij in ("11", "12", "21", "22")],
            -1,
        ).reshape(count, *x.shape, 2, 2)
        area = read_grid(folder / "area.csv")
    else:
        count = steps_in(folder / "Ux")
        ux, uy = (read_steps(folder / n, count) for n in ("Ux", "Uy"))
        if (folder / "Uz").is_dir():
            options["uz"] = read_steps(folder / "Uz", count)
        fields = vfm.deformation(x, y, ux, uy, thickness=thickness, **options)
        f, x, y, area = fields.f, fields.x, fields.y, fields.area
    stress = None
    if fe_stress:
        parts = [
            read_steps(folder / f"stress/c{ij}", count) for ij in ("11", "22", "12")
        ]
        stress = np.stack(parts, -1)
    return states_of(f, x, y, area, surface, material_angle, elasticity, stress)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("data", type=Path)
    parser.add_argument("--output", type=Path, required=True, help="PNG, PDF or SVG")
    parser.add_argument("--criterion", default="von-mises")
    parser.add_argument("--hardening", default="linear")
    parser.add_argument("--exponent", type=int, help="of Yld2000-2D, 6 or 8")
    parser.add_argument("--parameters", nargs="+", required=True, metavar="NAME=VALUE")
    parser.add_argument(
        "--material-angle",
        type=float,
        default=0.0,
        help="degrees from x to the rolling direction; 90 less the angle between pull and "
        "rolling direction",
    )
    parser.add_argument("--youngs-modulus", type=float, default=200_000)
    parser.add_argument("--poisson-ratio", type=float, default=0.3)
    parser.add_argument("--thickness", type=float, default=1.5, help="mm")
    parser.add_argument(
        "--ends", type=int, default=0, help="rows to remove at each end"
    )
    parser.add_argument("--fe-stress", action="store_true")
    parser.add_argument(
        "--least", type=float, default=0.002, help="plastic strain of points shown"
    )
    parser.add_argument(
        "--colour", choices=("plastic-strain", "shear"), default="plastic-strain"
    )
    args = parser.parse_args()
    parameters = {k: float(v) for k, v in (p.split("=") for p in args.parameters)}
    surface = Surface(args.criterion, args.hardening, parameters, args.exponent)
    if missing := set(surface.material.names) ^ set(parameters):
        parser.error(f"parameters missing or unknown: {', '.join(sorted(missing))}")
    if args.ends and (args.data / "F").is_dir():
        parser.error("--ends is for displacements")
    elasticity = {
        "youngs_modulus": args.youngs_modulus,
        "poisson_ratio": args.poisson_ratio,
    }
    options = {"ends": args.ends} if args.ends else {}
    states = read_states(
        args.data,
        surface,
        args.material_angle,
        elasticity,
        args.thickness,
        args.fe_stress,
        **options,
    )
    figure, ax = plt.subplots(figsize=(5.4, 4.6), layout="constrained")
    top = 1.0 if args.colour == "shear" else float(np.nanmax(states.plastic_strain[-1]))
    drawn = draw_states(
        ax, states, surface, Normalize(0, top), "viridis_r", args.least, args.colour
    )
    label = {
        "shear": "|s12| / yield stress in pure shear",
        "plastic-strain": "equivalent plastic strain",
    }
    figure.colorbar(drawn, ax=ax, label=label[args.colour], shrink=0.8)
    ax.set(xlabel="s11 / flow stress", ylabel="s22 / flow stress")
    figure.savefig(args.output, dpi=160)
    print(
        f"{int((states.plastic_strain[-1] > args.least).sum())} of "
        f"{int(np.isfinite(states.x).sum())} points above {args.least} plastic strain, "
        f"largest {np.nanmax(states.plastic_strain[-1]):.3f}"
    )
    print("| nearest to | share of plastic work |\n|---|---|")
    for name, share in work_shares(states, surface).items():
        print(f"| {name} | {share:.1%} |")


if __name__ == "__main__":
    main()
