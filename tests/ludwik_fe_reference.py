"""Write tests/fixtures/ludwik_fe.csv: deformation gradient and Cauchy stress at some
integration points of a CalculiX model with Ludwik hardening, at every load step.

    export CCX=<path to ccx>
    uv run --project scripts/fe scripts/fe/specimen.py --hardening ludwik \\
        --shape hole-notches --size 1.6 --size-at-cuts 0.6 --pull 0.4 --ramp 1.5 \\
        --output <folder>/displacement --exact <folder>/exact --work <folder>/work
    uv run --project scripts/fe tests/ludwik_fe_reference.py <folder>/work

There the stress is that of the FE material model for this strain; between the points it is
extrapolated, and less exact. Stress is in fixed axes.

CalculiX has no true plane stress element: its solids keep some stress through the
thickness, which vanishes on average but not at each point. So only points which have less
than `PLANE` of it at every step are used, chosen by their strain at the end.
"""

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).parent.parent
sys.path.insert(0, str(ROOT / "scripts" / "fe"))
from fe import CORNERS, Mesh, _blocks, read_results, shape_functions

POINTS = 12
PLANE = 0.2  # MPa

work = Path(sys.argv[1])
settings = json.loads((work / "model.json").read_text())
mesh = Mesh(**np.load(work / "mesh.npz"))
results = read_results(work, mesh, settings["thickness"], len(settings["pull"]))

# CalculiX orders the points along x first, then y.
at = CORNERS[[0, 1, 3, 2]] / np.sqrt(3)
_, d = shape_functions(at, mesh.elements.shape[1])
nodes = mesh.nodes[mesh.elements]
jacobian = np.einsum("pnj,eni->epij", d, nodes)
d = np.einsum("pnk,epkj->epnj", d, np.linalg.inv(jacobian))
moved = results.displacement[:, mesh.elements]
f = np.eye(2) + np.einsum("epnj,teni->tepij", d, moved)
steps = len(f)
f, stress = f.reshape(steps, -1, 4), results.stress.reshape(steps, -1, 3)

# Averaged over the two layers of integration points, as in `read_results`.
through = np.array(
    [
        np.array(" ".join(rows).split(), float)
        .reshape(len(nodes), 2, 4, 8)[..., 4]
        .mean(1)
        for title, rows in _blocks(work / "job.dat")
        if "stress" in title
    ]
).reshape(steps, -1)
print(
    f"stress through the thickness: {through.std():.2f} RMS, {abs(through).max():.1f} MPa"
)
plane = np.flatnonzero(abs(through).max(0) < PLANE)
size = np.abs(f[-1] - np.eye(2).ravel()).max(-1)
# Evenly on a logarithmic scale, from just elastic to the largest.
wanted = np.geomspace(8e-4, size[plane].max(), POINTS)
chosen = [plane[np.argmin(abs(size[plane] - target))] for target in wanted]
print(f"{len(plane)} of {len(size)} points in plane stress")
path = ROOT / "tests" / "fixtures" / "ludwik_fe.csv"
with open(path, "w") as out:
    out.write("# point,step,F11,F12,F21,F22,s11,s22,s12\n")
    for k, point in enumerate(chosen):
        for t in range(steps):
            values = [
                *(f"{v:.9g}" for v in f[t, point]),
                *(f"{v:.6g}" for v in stress[t, point]),
            ]
            out.write(f"{k},{t},{','.join(values)}\n")
print(f"{path.relative_to(ROOT)}: {POINTS} points, strain {size[chosen].round(4)}")
