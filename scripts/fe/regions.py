"""Where a specimen deforms and how far its region moves, from finished FE runs.

    uv run --project scripts/fe scripts/fe/regions.py data/shapes/sizing SHAPE=INTEREST ...

Reads <folder>/<shape>/work/45 of `hill_dn.sh`, at the last load step. INTEREST is the
height from the middle, mm, up to which work is counted; by default that of `shapes.py`.
The numbers behind the regions in `shapes.py` and
`studies/specimens/specimen-shapes.md` come from here.
"""

import argparse
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from fe import Located, Mesh, read_results
from specimen import SHAPES, polar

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


def report(name: str, run: Run, interest: float) -> None:
    force, pull = run.force, run.settings["pull"]
    major, work = run.major(), run.plastic_work()
    peak = int(np.argmax(major))
    print(
        f"\n{name}: {len(run.mesh.elements)} elements, {len(pull)} steps, {pull[-1]} mm"
    )
    print(
        f"  force {force[-1]:.0f} N, last step {force[-1] / force[-2] - 1:+.2%} for "
        f"{pull[-1] / pull[-2] - 1:+.1%} of pull; largest at step "
        f"{np.argmax(force) + 1}"
    )
    print(
        f"  largest major strain {major[peak]:.1%} at ({run.x[peak]:.1f}, {run.y[peak]:.1f}), "
        f"median {np.median(major):.2%}"
    )
    steps = [np.linalg.eigvalsh(e)[:, 1].max() for e in run.strain]
    print(
        "  by pull: "
        + ", ".join(f"{p:.2f} mm {s:.1%}" for p, s in zip(pull, steps))[-120:]
    )
    heights = np.abs(run.y)
    for half in sorted({interest, *np.arange(8, heights.max(), 4)}):
        inside = heights <= half
        print(
            f"  |y| < {half:5.2f}: {work[inside].sum() / work.sum():6.1%} of plastic work, "
            f"largest strain beyond {major[~inside].max(initial=0):.2%}, "
            f"work density there {work[~inside].mean():.3f} MPa"
        )
    for half in (interest, interest + 1, interest + 3, interest + 6):
        if half < heights.max():
            print(
                f"  ends at {half:.2f}: along y {run.ends(half)}, across {run.across(half)}"
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("folder", type=Path)
    parser.add_argument("shapes", nargs="+")
    args = parser.parse_args()
    for shape in args.shapes:
        name, _, interest = shape.partition("=")
        run = Run.read(args.folder / name / "work" / "45")
        report(name, run, float(interest or SHAPES[name].roi / 2))
