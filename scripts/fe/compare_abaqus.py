"""Run a specimen from Abaqus in CalculiX and compare displacements and force.

    CCX=<path to ccx> uv run --project scripts/fe scripts/fe/compare_abaqus.py \\
        --input <job.inp> --deformed '<folder>/name{}.csv' --force <FGlob.csv> \\
        --work <folder>

Made for the notched specimen behind `data/full_data`. The mesh and the node sets come
from the input file, the displacement of the grips from the deformed coordinates, and
the material from the options. `--deformed` files list `label; x; y` for frame {}, from
1, one per load step. Abaqus wrote six digits, so a displacement is known to
0.00005 mm where a coordinate exceeds 10 mm.
"""

import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np
from fe import ELEMENTS, Material, Mesh, solve


def section(lines: list[str], start: int) -> list[str]:
    end = next(i for i in range(start + 1, len(lines)) if lines[i].startswith("*"))
    return lines[start + 1 : end]


def read_abaqus(
    path: Path, bottom: str, top: str, fixed: str
) -> tuple[Mesh, np.ndarray]:
    """The first part of the file, and the labels of its nodes."""
    lines = path.read_text().splitlines()
    first = {}
    for i, line in enumerate(lines):
        key = line.lower().replace(" ", "")
        for name in ("*node", "*element,"):
            if key.startswith(name) and not key.startswith("*nodeoutput"):
                first.setdefault(name, i)
    table = np.array(
        [line.split(",")[:3] for line in section(lines, first["*node"])], float
    )
    labels = table[:, 0].astype(int)
    place = {label: i for i, label in enumerate(labels)}
    elements = [line.split(",")[1:] for line in section(lines, first["*element,"])]
    elements = np.array([[place[int(n)] for n in e] for e in elements])

    def node_set(name):
        start = next(
            i
            for i, line in enumerate(lines)
            if line.lower().startswith(f"*nset, nset={name},".lower())
        )
        members = " ".join(section(lines, start)).replace(",", " ").split()
        return np.array([place[int(n)] for n in members])

    return Mesh(
        table[:, 1:], elements, node_set(bottom), node_set(top), node_set(fixed)[0]
    ), labels


def deformed(path: str, labels: np.ndarray) -> np.ndarray:
    rows = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith("*Element"):
            break
        if line and not line.startswith("*"):
            label, x, y = line.split(";")[:3]
            rows[int(label)] = float(x), float(y)
    return np.array([rows[label] for label in labels])


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--deformed", required=True)
    parser.add_argument("--force", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument(
        "--bottom", default="_PickedSet52", help="node set held along Y"
    )
    parser.add_argument("--top", default="_PickedSet51", help="node set moved along Y")
    parser.add_argument("--fixed", default="_PickedSet45", help="node set held along X")
    parser.add_argument(
        "--element", default="CPS4R", choices=sum(ELEMENTS.values(), ())
    )
    parser.add_argument(
        "--refine", type=int, default=0, help="times to split each element in four"
    )
    parser.add_argument("--thickness", type=float, default=1.5)
    parser.add_argument("--model-thickness", type=float, help="see solve in fe.py")
    parser.add_argument("--youngs-modulus", type=float, default=Material.e)
    parser.add_argument("--substeps", type=int, default=1)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument(
        "--save", type=Path, help="write the differences of all nodes here (.npz)"
    )
    args = parser.parse_args()

    original, labels = read_abaqus(args.input, args.bottom, args.top, args.fixed)
    force = np.array(args.force.read_text().split(), float)
    expected = (
        np.stack(
            [deformed(args.deformed.format(t + 1), labels) for t in range(len(force))]
        )
        - original.nodes
    )
    mesh = original
    for _ in range(args.refine):
        mesh = mesh.refined()
    if args.element in ELEMENTS[8]:
        mesh = mesh.quadratic()
    # Rounding of the reports averages out over the nodes of a grip.
    pull = expected[:, original.top, 1].mean(1) - expected[:, original.bottom, 1].mean(
        1
    )
    pull = pull.round(5)
    results = solve(
        mesh,
        args.element,
        args.thickness,
        replace(Material(), e=args.youngs_modulus),
        pull,
        args.work,
        substeps=args.substeps,
        threads=args.threads,
        model_thickness=args.model_thickness,
    )
    # Refining and adding nodes keeps the first ones.
    difference = results.displacement[:, : len(labels)] - expected
    print(
        f"{args.element}, {len(mesh.elements)} elements, {len(mesh.nodes)} nodes, "
        f"{results.seconds:.0f} s on {args.threads} threads"
    )
    print(
        "step  pull/mm  Ux rms  max  Uy rms  max (1e-3 mm)  force/N  Abaqus  ratio - 1 (%)"
    )
    for t, (d, own, other) in enumerate(zip(difference, results.force, force)):
        rms, high = 1e3 * np.sqrt((d**2).mean(0)), 1e3 * np.abs(d).max(0)
        print(
            f"{t:4}  {pull[t]:.4f}  {rms[0]:.3f} {high[0]:.3f}  {rms[1]:.3f} {high[1]:.3f}  "
            f"{own:9.2f} {other:9.2f}  {100 * (own / other - 1):+.3f}"
        )
    if args.save:
        np.savez(
            args.save, nodes=original.nodes, difference=difference, force=results.force
        )


if __name__ == "__main__":
    main()
