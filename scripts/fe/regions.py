"""Where a specimen deforms and how far its region moves, from finished FE runs.

    uv run --project scripts/fe --with matplotlib scripts/fe/regions.py data/shapes/sizing \\
        [SHAPE ...] [--draw studies/specimens/figures]

Reads <folder>/<shape>/work/45 of `hill_dn.sh`, at its load steps, for the shapes of `VIEWS`
in `shapes.py`; the movements there come from here. `--draw` makes <shape>-view.png: what the
camera sees at the start and at the last load step.
"""

import argparse
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from fe import Located, Mesh, read_results
from mesh import Sheet
from shapes import REMOVED, VIEWS, picture
from specimen import SHAPES, polar, span

SAMPLE = 0.15  # mm, between the points on which work and strain are taken


@dataclass
class Run:
    """All of a specimen at its load steps, on points `SAMPLE` apart."""

    mesh: Mesh
    settings: dict
    displacement: np.ndarray  # (steps, nodes, 2)
    force: np.ndarray
    x: np.ndarray  # (points,)
    y: np.ndarray
    strain: np.ndarray  # ln V, (steps, points, 2, 2)
    stress: np.ndarray  # Cauchy, (steps, points, 3): s11, s22, s12

    @staticmethod
    def read(work: Path) -> "Run":
        settings = json.loads((work / "model.json").read_text())
        mesh = Mesh(**np.load(work / "mesh.npz"))
        results = read_results(work, mesh, settings["thickness"], len(settings["pull"]))
        low, high = mesh.nodes.min(0), mesh.nodes.max(0)
        axes = [np.arange(a + SAMPLE / 2, b, SAMPLE) for a, b in zip(low, high)]
        x, y = (a.ravel() for a in np.meshgrid(*axes))
        located = Located(mesh, np.stack([x, y], 1))
        gradient = located.gradient(results.displacement)
        return Run(
            mesh,
            settings,
            results.displacement,
            results.force,
            x[located.inside],
            y[located.inside],
            polar(np.eye(2) + gradient),
            located.from_integration_points(results.stress),
        )

    def major(self) -> np.ndarray:
        return np.linalg.eigvalsh(self.strain[-1])[:, 1]

    def plastic_work(self) -> np.ndarray:
        """Per volume at each point, MPa: that of the stress less the elastic energy. Good
        to a few percent, as ln V does not turn with the material."""
        s = np.concatenate([np.zeros_like(self.stress[:1]), self.stress])
        e = np.stack(
            [
                self.strain[..., 0, 0],
                self.strain[..., 1, 1],
                2 * self.strain[..., 0, 1],
            ],
            -1,
        )
        e = np.concatenate([np.zeros_like(e[:1]), e])
        total = ((s[1:] + s[:-1]) / 2 * np.diff(e, axis=0)).sum((0, 2))
        a, b, c = np.moveaxis(self.stress[-1], -1, 0)
        young, nu = self.settings["material"]["e"], self.settings["material"]["nu"]
        elastic = (a * a + b * b - 2 * nu * a * b + 2 * (1 + nu) * c * c) / (2 * young)
        return np.maximum(total - elastic, 0)

    def moved(self, points: np.ndarray) -> np.ndarray:
        """Displacements (n, 2) at the last step, for the points in material."""
        return Located(self.mesh, points).displacement(self.displacement[-1])

    def ends(self, half: float) -> tuple[float, float]:
        """Lowest and highest displacement along y of the lower and the upper end of a
        region: how far it reaches beyond where it was."""
        x = np.arange(self.mesh.nodes[:, 0].min(), self.mesh.nodes[:, 0].max(), 0.05)
        low, high = (self.moved(np.c_[x, np.full(len(x), y)]) for y in (-half, half))
        return float(low[:, 1].min()), float(high[:, 1].max())

    def across(self, half: float) -> tuple[float, float]:
        """Leftmost and rightmost place of the material of a region at any load step."""
        held = np.abs(self.mesh.nodes[:, 1]) <= half
        x = self.mesh.nodes[held, 0] + self.displacement[:, held, 0]
        return float(x.min()), float(x.max())


def report(name: str, run: Run) -> None:
    shape, view = SHAPES[name], VIEWS[name]
    force, pull = run.force, run.settings["pull"]
    major, work = run.major(), run.plastic_work()
    peak = int(np.argmax(major))
    print(
        f"\n{name}: {len(run.mesh.elements)} elements, {len(pull)} steps, {pull[-1]} mm\n"
        f"  force {force[-1]:.0f} N, last step {force[-1] / force[-2] - 1:+.2%} for "
        f"{pull[-1] / pull[-2] - 1:+.1%} of pull\n"
        f"  largest major strain {major[peak]:.1%} at ({run.x[peak]:.1f}, {run.y[peak]:.1f})"
    )
    heights, half = np.abs(run.y), shape.roi / 2
    kept = half - REMOVED * shape.pitch
    for what, height in (("edge", view.edge), ("kept", kept), ("region", half)):
        inside = heights <= height
        print(
            f"  {what:6} |y| < {height:5.2f}: {work[inside].sum() / work.sum():6.1%} of the "
            f"plastic work, largest strain beyond {major[~inside].max(initial=0):.1%}"
        )
    low, high = run.ends(half)
    left, right = run.across(half)
    seen = picture(shape, view)
    room = (
        left - seen.left,
        seen.left + seen.wide - right,
        -half + min(low, 0) - seen.bottom,
        seen.bottom + seen.high - half - high,
    )
    print(
        f"  ends move by {low:.2f} and {high:.2f} mm (`VIEWS`: {view.stretch}); picture "
        f"{seen.wide:.1f} x {seen.high:.1f} mm, {1000 * seen.scale:.1f} um per pixel, room "
        f"left, right, below, above: {', '.join(f'{r:.1f}' for r in room)} mm"
    )


BLUE, VIOLET, INK, GREY, LIGHT = "#257de0", "#7d3cb5", "#191919", "#666666", "#e2e2e2"
STRAINS = ["#eaf4ff", "#b6d5f8", "#6aabf1", BLUE, "#1757ac", "#0a2c5c"]


def draw(name: str, run: Run, folder: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection, PolyCollection
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.patches import Rectangle

    shape, view = SHAPES[name], VIEWS[name]
    seen, half = picture(shape, view), shape.roi / 2
    kept = half - REMOVED * shape.pitch
    ring = run.mesh.elements[:, [0, 4, 1, 5, 2, 6, 3, 7]]
    centre = Located(run.mesh, run.mesh.nodes[run.mesh.elements[:, :4]].mean(1))
    strain = polar(np.eye(2) + centre.gradient(run.displacement[-1]))
    major = 100 * np.linalg.eigvalsh(strain)[:, 1]
    sides = np.sort(np.stack([ring, np.roll(ring, -1, 1)], -1).reshape(-1, 2), 1)
    sides, count = np.unique(sides, axis=0, return_counts=True)
    outline = sides[count == 1]
    left, right = run.mesh.nodes[:, 0].min(), run.mesh.nodes[:, 0].max()
    across = np.arange(left + 0.01, right, 0.02)

    tall = seen.high / seen.wide
    plt.rcParams.update({"font.size": 8, "text.color": INK})
    figure, axes = plt.subplots(
        1, 2, figsize=(11.5, 5.1 * tall + 1.5), dpi=100, layout="constrained"
    )
    texts = ("At the start", f"At the last load step, pulled by {shape.pull:g} mm")
    margin = 0.05 * seen.wide
    for ax, moved, text in zip(axes, (0, 1), texts):
        nodes = run.mesh.nodes + moved * run.displacement[-1]
        style = {"cmap": LinearSegmentedColormap.from_list("s", STRAINS)}
        style = style if moved else {"fc": LIGHT, "ec": LIGHT, "lw": 0.2}
        cells = PolyCollection(nodes[ring], **style)
        if moved:
            cells.set_array(major)
            cells.set_edgecolor("face")
            cells.set_linewidth(0.2)
            cells.set_clim(0, 10)
        ax.add_collection(cells)
        ax.add_collection(
            LineCollection(nodes[outline], colors=INK, lw=0.8, capstyle="round")
        )
        for height, line in ((half, "-"), (kept, "--")):
            for y in (-height, height):
                points = np.c_[across, np.full(len(across), y)]
                there = Located(run.mesh, points)
                if moved:
                    points[there.inside] += there.displacement(run.displacement[-1])
                points[~there.inside] = np.nan
                ax.plot(*points.T, color=BLUE, lw=1.4, ls=line)
        ax.add_patch(
            Rectangle(
                (seen.left, seen.bottom),
                seen.wide,
                seen.high,
                fc="none",
                ec=VIOLET,
                lw=1.6,
            )
        )
        ax.set(
            xlim=(seen.left - margin, seen.left + seen.wide + margin),
            ylim=(seen.bottom - margin, seen.bottom + seen.high + margin),
            aspect="equal",
            xlabel="mm",
        )
        ax.set_title(text, loc="left", fontsize=9)
        ax.tick_params(labelsize=7, colors=GREY, length=2)
        for spine in ax.spines.values():
            spine.set_color("#b5b5b5")
    bar = figure.colorbar(cells, ax=axes, extend="max", shrink=0.7, pad=0.01)
    bar.set_label("major strain ln V, %")
    wide = (
        right - left
        if isinstance(shape.sheet, Sheet)
        else np.ptp(span(shape.sheet, shape.roi))
    )
    figure.suptitle(
        f"{name}: region {wide:.1f} x {shape.roi:g} mm, field of view {seen.wide:.1f} x "
        f"{seen.high:.1f} mm, {1000 * seen.scale:.1f} µm per pixel, pitch {shape.pitch:g} mm",
        x=0.01,
        ha="left",
        fontsize=10,
    )
    figure.supxlabel(
        "violet: field of view, fixed.  blue: ends of the region.  blue dashed: after 8 rows "
        "are removed at each end.",
        x=0.01,
        ha="left",
        fontsize=8,
        color=GREY,
    )
    figure.savefig(folder / f"{name}-view.png")
    plt.close(figure)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("folder", type=Path)
    parser.add_argument("shapes", nargs="*", metavar="SHAPE")
    parser.add_argument("--draw", type=Path)
    args = parser.parse_args()
    for name in args.shapes or VIEWS:
        run = Run.read(args.folder / name / "work" / "45")
        report(name, run)
        if args.draw:
            draw(name, run, args.draw)
