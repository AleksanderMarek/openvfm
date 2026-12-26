"""A sheet between two cuts, run forward with a known motion of both cuts, such as one
measured by stereo DIC, with elements of the real thickness, which bend.

To use from Python. The free edges are left free, and the force is a result. x and y lie in
the sheet, z points to the cameras, which see the face at +z.

CalculiX turns the shell `S8R` into one layer of solids `C3D20R`. The same solids are written
here directly, and the motion of a cut is given to their nodes on both faces, so that normals
stay straight and normal there. With `S8R` and its rotations the equations between the nodes
made each iteration three times slower, and left a residual force at nodes beside the cuts
which no iteration removed: the increments shrank until the run stood still.
"""

import os
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

from fe import (
    CORNERS,
    MIDDLES,
    Hill,
    Ludwik,
    Material,
    Mesh,
    UserMaterial,
    Yld2000,
    _blocks,
    _listed,
    find_ccx,
    shape_functions,
)



def write_input(
    path: Path,
    mesh: Mesh,
    thickness: float,
    material: Material | Ludwik | Hill | Yld2000 | UserMaterial,
    held: np.ndarray,
    motion: np.ndarray,
    substeps: int,
) -> None:
    """Load step t is time t + 1, reached in at least `substeps` equal increments. The motion
    starts from zero and passes through the given values without corners, by a cubic which
    does not overshoot. CalculiX starts each increment from the last one, so where the motion
    turns a corner, plastic points diverge and the increment is cut several times."""
    name = getattr(material, "name", "SPECIMEN").upper()
    steps, count = len(motion), len(mesh.nodes)
    corners = np.unique(mesh.elements[:, :4])
    # Node n of the mesh is n + 1 on the face at -z, count more on that at +z, and for the
    # corners of elements 2 count more in the middle.
    lines = ["*NODE, NSET=NALL\n"]
    for layer, (at, z) in enumerate(((slice(None), -0.5), (slice(None), 0.5), (corners, 0.0))):
        numbers = np.arange(count)[at] + layer * count + 1
        lines += [
            f"{i}, {x:.12g}, {y:.12g}, {z * thickness:.12g}\n"
            for i, (x, y) in zip(numbers, mesh.nodes[at])
        ]
    a, b, c = (mesh.nodes[mesh.elements[:, i]] for i in (0, 1, 2))
    (p, q), (r, t) = (b - a).T, (c - a).T
    turned = p * t - q * r < 0
    order = np.where(turned[:, None], [0, 3, 2, 1, 7, 6, 5, 4], np.arange(8))
    flat = np.take_along_axis(mesh.elements, order, 1) + 1
    low, high = flat, flat + count
    solids = np.c_[low[:, :4], high[:, :4], low[:, 4:], high[:, 4:], flat[:, :4] + 2 * count]
    lines += ["*ELEMENT, TYPE=C3D20R, ELSET=EALL\n"]
    for i, e in enumerate(solids, 1):
        lines += [f"{i}, " + ", ".join(map(str, e[:15])) + ",\n" + ", ".join(map(str, e[15:])) + "\n"]
    end = np.unique(mesh.top)
    end = np.r_[end, end + count, np.intersect1d(end, corners) + 2 * count] + 1
    lines += ["*NSET, NSET=TOP\n", _listed(end), material.cards()]
    lines += [f"*SOLID SECTION, ELSET=EALL, MATERIAL={name}\n"]
    at = np.arange(steps * substeps + 1) / substeps
    given = np.concatenate([np.zeros((1, *motion.shape[1:])), motion])
    between = PchipInterpolator(np.arange(steps + 1), given)(at)
    held_at = []

    def hold(node: int, dof: int, values: np.ndarray) -> None:
        lines.append(f"*AMPLITUDE, NAME=A{node}D{dof}\n")
        lines.extend(f"{t:.9g}, {v:.12g}\n" for t, v in zip(at, values))
        held_at.append(f"*BOUNDARY, AMPLITUDE=A{node}D{dof}\n{node}, {dof}, {dof}, 1.\n")

    for k, node in enumerate(held + 1):
        for layer, z in ((0, -0.5), (1, 0.5)):
            for i in (0, 1):
                hold(node + layer * count, i + 1, between[:, k, i] - z * thickness * between[:, k, 3 + i])
        # The thickness stays free, so only the middle is held along z.
        if node - 1 in corners:
            for i in (0, 1, 2):
                hold(node + 2 * count, i + 1, between[:, k, i])
    lines += ["*TIME POINTS, NAME=OUTPUT\n", *(f"{t}.\n" for t in range(1, steps + 1))]
    size = f"{1 / substeps:.9g}"
    lines += ["*STEP, NLGEOM, INC=1000000\n*STATIC\n"]
    lines += [f"{size}, {steps}., {1e-6 * steps:.3g}, {size}\n", *held_at]
    lines += ["*NODE PRINT, NSET=NALL, TIME POINTS=OUTPUT\nU\n"]
    lines += ["*NODE PRINT, NSET=TOP, TOTALS=ONLY, TIME POINTS=OUTPUT\nRF\n*END STEP\n"]
    path.write_text("".join(lines))


@dataclass
class Bent:
    face: np.ndarray  # (steps, nodes, 3), mm, of the face at +z, which the cameras see
    middle: np.ndarray  # the same, mean of both faces
    force: np.ndarray  # (steps,), N, along y on `top`
    seconds: float
    increments: int


def solve(
    mesh: Mesh,
    thickness: float,
    material: Material | Ludwik | Hill | Yld2000 | UserMaterial,
    held: np.ndarray,
    motion: np.ndarray,
    folder: Path,
    substeps: int = 12,
    threads: int = 4,
    ccx: str | None = None,
) -> Bent:
    """`motion` (steps, held nodes, 5) is that of the middle of the sheet: ux, uy, uz in mm,
    and the slopes of uz along x and y. `mesh` has eight-node elements."""
    folder.mkdir(parents=True, exist_ok=True)
    write_input(folder / "job.inp", mesh, thickness, material, held, motion, substeps)
    start = time.perf_counter()
    env = os.environ | {"OMP_NUM_THREADS": str(threads), "OPENBLAS_NUM_THREADS": "1"}
    with open(folder / "ccx.log", "w") as log:
        code = subprocess.run(
            [ccx or find_ccx(), "-i", "job"], cwd=folder, env=env, stdout=log
        ).returncode
    seconds = time.perf_counter() - start
    text = (folder / "ccx.log").read_text()
    if code or "*ERROR" in text or "Job finished" not in text:
        raise RuntimeError(f"CalculiX failed, see {folder / 'ccx.log'}")
    if getattr(material, "SIGN", "") not in text:
        raise RuntimeError(f"CalculiX has no {material.SIGN.split()[-1]}.f")
    count = len(mesh.nodes)
    faces = np.full((len(motion), 2 * count, 3), np.nan)
    force = np.full(len(motion), np.nan)
    for title, rows in _blocks(folder / "job.dat"):
        step = round(float(title.split()[-1])) - 1
        table = np.array(" ".join(rows).split(), float)
        if "displacements" in title:
            table = table.reshape(-1, 4)
            table = table[table[:, 0] <= 2 * count]
            faces[step, table[:, 0].astype(int) - 1] = table[:, 1:]
        elif "force" in title:
            force[step] = table[1]
    if not (np.isfinite(faces).all() and np.isfinite(force).all()):
        raise RuntimeError(f"{folder / 'job.dat'} lacks nodes or load steps")
    for name in ("job.dat", "job.frd", "job.12d", "job.inp"):
        (folder / name).unlink(missing_ok=True)
    increments = len((folder / "job.sta").read_text().splitlines()) - 2
    back, front = faces[:, :count], faces[:, count:]
    return Bent(front, (back + front) / 2, force, seconds, increments)


def nodal_gradient(mesh: Mesh, displacement: np.ndarray) -> np.ndarray:
    """`du_i / dX_j` at the nodes, (steps, nodes, components, 2): the mean over the elements
    around each node."""
    count = mesh.elements.shape[1]
    _, d = shape_functions(np.r_[CORNERS, MIDDLES][:count], count)
    jacobian = np.einsum("pnj,eni->epij", d, mesh.nodes[mesh.elements])
    d = np.einsum("pnk,epkj->epnj", d, np.linalg.inv(jacobian))
    around = np.bincount(mesh.elements.ravel())[:, None, None]
    out = []
    for step in displacement:
        total = np.zeros((len(mesh.nodes), step.shape[1], 2))
        np.add.at(total, mesh.elements, np.einsum("epnj,eni->epij", d, step[mesh.elements]))
        out.append(total / around)
    return np.array(out)


def offset(gradient: np.ndarray, thickness: float) -> np.ndarray:
    """What the motion of the middle has more than that of the face towards +z, (..., 3), from
    the gradient (..., 3, 2) of either. Normals stay normal, and the sheet thins at constant
    volume, as in `src/strain/bending.rs`."""
    ratio = 1 / np.linalg.det(np.eye(2) + gradient[..., :2, :])
    slope = gradient[..., 2, :]
    along = 0.5 * thickness * ratio[..., None] * slope
    return np.concatenate([along, 0.5 * thickness * (1 - ratio[..., None])], -1)
