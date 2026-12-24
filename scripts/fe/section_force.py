"""Force through sections of a finished model against the reaction at its end.

    uv run --project scripts/fe scripts/fe/section_force.py WORK [Y ...]

WORK is a folder of `specimen.py --work`, run with `--exact`. Every section is a line
Y = constant (mm) of the undeformed sheet; the force is the integral of P22 = (J s F^-T)22
over it, with the stress of CalculiX.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from fe import Located, Mesh, read_results

SAMPLES = 8000


def section_forces(work: Path, heights) -> tuple[np.ndarray, np.ndarray]:
    """Reaction (steps,), and forces (heights, steps), in N."""
    settings = json.loads((work / "model.json").read_text())
    mesh = Mesh(**np.load(work / "mesh.npz"))
    results = read_results(work, mesh, settings["thickness"], len(settings["pull"]))
    e, nu = settings["material"]["e"], settings["material"]["nu"]
    left, right = mesh.nodes[:, 0].min(), mesh.nodes[:, 0].max()
    width = right - left
    x = left + (np.arange(SAMPLES) + 0.5) * width / SAMPLES
    forces = []
    for y in heights:
        located = Located(mesh, np.stack([x, np.full(SAMPLES, y)], 1))
        f = np.eye(2) + located.gradient(results.displacement)
        s = located.from_integration_points(results.stress)
        s11, s22, s12 = np.moveaxis(s, -1, 0)
        # Only elastic strain changes the volume.
        j = np.exp((1 - 2 * nu) / e * (s11 + s22))
        back = np.linalg.inv(f)
        p22 = j * (s12 * back[..., 1, 0] + s22 * back[..., 1, 1])
        forces.append(p22.sum(1) * settings["thickness"] * width / SAMPLES)
    return results.force, np.array(forces)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("work", type=Path)
    parser.add_argument("y", type=float, nargs="*", default=[-8.8, -4, 0, 4, 8.8])
    args = parser.parse_args()
    reaction, forces = section_forces(args.work, args.y)
    print(f"reaction at the end {reaction[-1]:.1f} N")
    for y, force in zip(args.y, forces):
        error = force / reaction - 1
        print(
            f"Y = {y:+5.1f} mm: {error[-1]:+.3%} at the end, {abs(error).max():.3%} at most"
        )
