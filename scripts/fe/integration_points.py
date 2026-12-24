"""F and stress at the integration points of a finished model, to compare a stress update
with CalculiX where CalculiX computes stress.

    uv run --project scripts/fe scripts/fe/integration_points.py WORK OUTPUT [--roi MM]

WORK is a folder of `specimen.py --work`, run with `--exact`. OUTPUT gets files laid out as
those of `specimen.py --exact`, but with one row for each element and one column for each of
its four integration points: X, Y, area (weight of the point times thickness), FGlob, F/,
stress/, and through/, the stress through the thickness, which plane stress would keep at 0.
Stresses are the means of the two layers of points. `--roi` keeps the elements whose centre
is within the middle MM of the height.

On the grid, stress is interpolated between these points, which is wrong where it changes
sign inside an element. `cargo run --release --example yld2000_fe -- check` reads OUTPUT if
it is <data>/<pull>_points.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from fe import Mesh, _blocks, read_results, shape_functions, write_grid

# In the order of CalculiX: along x first, then y.
POINTS = np.array([(-1, -1), (1, -1), (-1, 1), (1, 1)]) / np.sqrt(3)


def at_points(mesh: Mesh, elements, displacement):
    """Positions (e, 4, 2), areas (e, 4) and F (steps, e, 4, 2, 2)."""
    nodes = mesh.elements[elements]
    n, d = shape_functions(POINTS, nodes.shape[1])
    jacobian = np.einsum("pnj,eni->epij", d, mesh.nodes[nodes])
    d = np.einsum("pnk,epkj->epnj", d, np.linalg.inv(jacobian))
    gradient = np.einsum("epnj,teni->tepij", d, displacement[:, nodes])
    position = np.einsum("pn,eni->epi", n, mesh.nodes[nodes])
    return position, np.linalg.det(jacobian), np.eye(2) + gradient


def through_thickness(work: Path, elements: int, steps: int) -> np.ndarray:
    """(steps, elements, 4), mean over the layers."""
    out = np.full((steps, elements, 4), np.nan)
    for title, rows in _blocks(work / "job.dat"):
        if "stress" in title:
            table = np.array(" ".join(rows).split(), float).reshape(elements, -1, 4, 8)
            out[round(float(title.split()[-1])) - 1] = table[..., 4].mean(1)
    if np.isnan(out).any():
        raise SystemExit(f"{work} has no stress for some load steps")
    return out


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("work", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--roi", type=float, help="mm [default: the whole model]")
    args = parser.parse_args()

    settings = json.loads((args.work / "model.json").read_text())
    if settings["element"] != "CPS8R":
        parser.error("the model must have CPS8R elements")
    mesh = Mesh(**np.load(args.work / "mesh.npz"))
    steps, thickness = len(settings["pull"]), settings["thickness"]
    results = read_results(args.work, mesh, thickness, steps)
    centre = mesh.nodes[mesh.elements[:, :4]].mean(1)
    kept = np.flatnonzero(np.abs(centre[:, 1]) <= (args.roi or np.inf) / 2)
    position, area, f = at_points(mesh, kept, results.displacement)
    stress = results.stress[:, kept]
    through = through_thickness(args.work, len(mesh.elements), steps)[:, kept]

    write_grid(args.output / "X.csv", position[..., 0])
    write_grid(args.output / "Y.csv", position[..., 1])
    write_grid(args.output / "area.csv", area * thickness)
    force = "".join(f"{value:.10g}\n" for value in results.force)
    (args.output / "FGlob.csv").write_text(force)
    for t in range(steps):
        for i, j in np.ndindex(2, 2):
            write_grid(args.output / f"F/c{i + 1}{j + 1}/{t}.csv", f[t, ..., i, j])
        for k, name in enumerate(("c11", "c22", "c12")):
            write_grid(args.output / f"stress/{name}/{t}.csv", stress[t, ..., k])
        write_grid(args.output / f"through/{t}.csv", through[t])
    print(
        f"{len(kept)} of {len(mesh.elements)} elements, {steps} steps; stress through "
        f"the thickness {np.sqrt((through**2).mean()):.2f} MPa RMS"
    )


if __name__ == "__main__":
    main()
