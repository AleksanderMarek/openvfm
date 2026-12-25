"""Is an FE model fine enough? One specimen with several meshes, elements and increments.

    CCX=<path to ccx> uv run --project scripts/fe scripts/fe/convergence.py run <folder>
    uv run --project scripts/fe scripts/fe/convergence.py same-mesh <folder>
    uv run --project scripts/fe scripts/fe/convergence.py compare <folder>

`run` solves the hole-notches specimen in every variant, at most five threads at once, and
keeps the files of CalculiX in `<folder>/work`. `same-mesh` solves on meshes of these runs
again, to tell a change of elements or increments from a new mesh. `compare` puts all of
them on the same points, fits each from its exact F with the solver (`cargo build --release`
first), and prints the tables of docs/agents/records/fe-convergence.md. It judges nothing: compare
an effect with the differences between meshes of the same sizes.

Everything is taken from nodal displacements, so elements with any number of integration
points can be compared. The difference in strain between two meshes has two parts:
- **interpolation**: the strain of the coarser mesh if its nodes had the displacements of the
  finest model, less the strain of the finest. An element cannot show more than that.
- **nodes**: the rest, from displacements of the nodes which differ.
"""

import argparse
import csv
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from pathlib import Path

import numpy as np
from boundary import to_outline
from fe import Located, Material, Mesh, read_results, solve, write_grid
from specimen import SHAPES, grid, polar

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BINARY = ROOT / "target/release/vfm_rust"

# The recorded command of data/fe_hole_notches, and what each variant changes.
SHAPE = "hole-notches"
COMMON = {"shape": SHAPE, "pull": 0.4, "ramp": 1.5}
STANDARD = {"size": 0.7, "size-at-cuts": 0.25, "substeps": 4, "element": "CPS8R"}
FINEST = "half"
# Name, title, changes, threads. The slowest come first.
VARIANTS = (
    ("half", "Elements half the size", {"size": 0.35, "size-at-cuts": 0.125}, 2),
    ("increments", "12 increments per step", {"substeps": 12}, 1),
    ("fine", "0.5 and 0.15 mm", {"size": 0.5, "size-at-cuts": 0.15}, 1),
    ("full", "CPS8, full integration", {"element": "CPS8"}, 1),
    ("standard", "Standard: 0.7 and 0.25 mm, 4 increments", {}, 1),
    ("coarse", "1.0 and 0.35 mm", {"size": 1.0, "size-at-cuts": 0.35}, 1),
)
# gmsh does not make the same mesh twice from the same sizes, so these take the mesh of
# another variant: name, title, whose mesh, element, increments per load step.
SAME_MESH = (
    ("same_full", "CPS8, mesh of the standard", "standard", "CPS8", 4),
    ("same_increments", "12 increments, mesh of the standard", "standard", "CPS8R", 12),
    ("remeshed_1", "Standard, meshed again", "increments", "CPS8R", 4),
    ("remeshed_2", "Standard, meshed a third time", "full", "CPS8R", 4),
)
FIRST = "standard", "coarse", "fine", "half", "full", "increments"
ORDER = *FIRST, *(v[0] for v in SAME_MESH)
E, NU, TRUTH = 200500.0, 0.3, (210.0, 1600.0)
LOWEST = 1e-3  # plastic strain at which flow curves are first compared
NEAR = 1.0  # mm from the outline
FIELDS = "uniform", "total"
# On one mesh, title, from, to: what a change of the model does without a new mesh.
PAIRS = (
    ("CPS8 instead of CPS8R", "standard", "same_full"),
    ("CPS8 instead of CPS8R", "remeshed_2", "full"),
    ("12 increments instead of 4", "standard", "same_increments"),
    ("12 increments instead of 4", "remeshed_1", "increments"),
)
# Meshes of the same sizes with the same settings: their differences are scatter.
REPEATS = "standard", "remeshed_1", "remeshed_2"


# --- Strain ------------------------------------------------------------------------------


def strain_of(gradient: np.ndarray) -> np.ndarray:
    """ln V as (..., components 11, 22, 12)."""
    log = polar(np.eye(2) + gradient)
    return np.stack([log[..., 0, 0], log[..., 1, 1], log[..., 0, 1]], -1)


def parts(
    mesh: Mesh, nodal: np.ndarray, finest: Mesh, nodal_finest: np.ndarray, points
) -> tuple[np.ndarray, np.ndarray]:
    """Of the difference in strain to the finest model at `points`, which must lie in both:
    from interpolation and from the nodes, each (points, 3). They add up to all of it."""
    # Middle nodes on curved sides can lie outside the other mesh by a hair.
    nodes = Located(finest, mesh.nodes, slack=0.02)
    here, there = Located(mesh, points), Located(finest, points)
    if not (nodes.inside.all() and here.inside.all() and there.inside.all()):
        raise ValueError("points or nodes outside one of the meshes")
    given = strain_of(here.gradient(nodes.displacement(nodal_finest)))
    return (
        given - strain_of(there.gradient(nodal_finest)),
        strain_of(here.gradient(nodal)) - given,
    )


# --- Flow curves -------------------------------------------------------------------------


def curve_change(params, reference, top: float) -> float:
    """Of Y0 + H p, the relative difference in % which is largest in size, with its sign.
    The ratio of two straight lines is monotonic, so it is at an end of the range."""
    p = np.array([LOWEST, top])
    change = 100 * ((params[0] + params[1] * p) / (reference[0] + reference[1] * p) - 1)
    return float(change[np.abs(change).argmax()])


def plastic_strain_reached(stress: np.ndarray, params) -> float:
    """What 99% of the points stay below, from stress (s11, s22, s12; points) at the end."""
    a, b, t = stress
    q = np.sqrt(a**2 - a * b + b**2 + 3 * t**2)
    return float(np.quantile(np.maximum(q - params[0], 0) / params[1], 0.99))


def fit(source: Path, out: Path, kind: str) -> tuple[list[float], float]:
    """Y0 and H, and the sum of squared residuals, from the first start. All must agree."""
    command = [BINARY, source, "--youngs-modulus", E, "--poisson-ratio", NU]
    command += ["--fields", kind, "--repeats", 1, "--threads", 4, "--write", out]
    subprocess.run([str(c) for c in command], check=True, stdout=subprocess.DEVNULL)
    with open(out / "fits.csv") as file:
        rows = list(csv.DictReader(file))
    if any(row["converged"] != "true" for row in rows):
        raise SystemExit(f"a start did not converge, see {out}")
    values = np.array([[float(row[name]) for name in ("Y0", "H")] for row in rows])
    if np.abs(values / values[0] - 1).max() > 1e-4:
        raise SystemExit(f"the starts end at different parameters, see {out}")
    return values[0].tolist(), float(rows[0]["SSR"])


# --- Commands ----------------------------------------------------------------------------


def run(folder: Path, only: list[str]) -> None:
    def make(variant) -> None:
        name, _, changes, threads = variant
        options = COMMON | STANDARD | changes | {"threads": threads}
        work = folder / "work" / name
        work.mkdir(parents=True, exist_ok=True)
        command = [sys.executable, HERE / "specimen.py"]
        command += [f"--{k}={v}" for k, v in options.items()]
        command += ["--work", work, "--output", folder / "displacements" / name]
        with open(work / "specimen.log", "w") as log:
            subprocess.run([str(c) for c in command], check=True, stdout=log)
        print(f"{name}: {(work / 'specimen.log').read_text()}", flush=True)

    chosen = [v for v in VARIANTS if not only or v[0] in only]
    # Two threads for the first and one for each of three others make five.
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(make, chosen))


def same_mesh(folder: Path) -> None:
    def work_on(variant) -> None:
        name, _, source, element, substeps = variant
        source, work = folder / "work" / source, folder / "work" / name
        settings = json.loads((source / "model.json").read_text())
        settings |= {"element": element, "substeps": substeps}
        mesh = Mesh(**np.load(source / "mesh.npz"))
        results = solve(
            mesh,
            element,
            settings["thickness"],
            Material(E, NU, *TRUTH),
            settings["pull"],
            work,
            substeps=substeps,
            threads=1,
            keep=True,
        )
        np.savez(work / "mesh.npz", **vars(mesh))
        (work / "model.json").write_text(json.dumps(settings))
        text = f"CalculiX: {results.seconds:.0f} s on 1 threads\n"
        (work / "specimen.log").write_text(text)
        print(f"{name}: {text}", end="", flush=True)

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(work_on, SAME_MESH))


def load(folder: Path) -> dict:
    settings = json.loads((folder / "model.json").read_text())
    mesh = Mesh(**np.load(folder / "mesh.npz"))
    results = read_results(folder, mesh, settings["thickness"], len(settings["pull"]))
    increments = len((folder / "job.sta").read_text().splitlines()) - 2
    seconds = (folder / "specimen.log").read_text().split("CalculiX: ")[1].split()[0]
    return {
        "mesh": mesh,
        "nodal": results.displacement,
        "force": results.force,
        "increments": increments,
        "seconds": float(seconds),
        "thickness": settings["thickness"],
    }


def write_exact(model: dict, located: Located, x, y, cell: float, out: Path) -> None:
    """X, Y, area, force, strain and F, on the points of `located`."""

    def write(name: str, values) -> None:
        full = np.full(x.size, np.nan)
        full[located.used] = values
        write_grid(out / name, full.reshape(x.shape))

    write("X.csv", x.ravel()[located.used])
    write("Y.csv", y.ravel()[located.used])
    write("area.csv", cell * model["thickness"])
    (out / "FGlob.csv").write_text("".join(f"{f:.10g}\n" for f in model["force"]))
    f = np.eye(2) + located.gradient(model["nodal"])
    strain = strain_of(f - np.eye(2))
    for t in range(len(f)):
        for i, j in np.ndindex(2, 2):
            write(f"F/c{i + 1}{j + 1}/{t}.csv", f[t, :, i, j])
        for k, name in enumerate(("c11", "c22", "c12")):
            write(f"strain/{name}/{t}.csv", strain[t, :, k])


def size_of(error: np.ndarray, near: np.ndarray) -> dict[str, list[float]]:
    """RMS and largest of strain errors in 1e-6: everywhere, inside, near the outline."""
    return {
        name: [
            1e6 * float(np.sqrt((error[where] ** 2).mean())),
            1e6 * float(np.abs(error[where]).max()),
        ]
        for name, where in (("all", near | True), ("inside", ~near), ("near", near))
    }


def compare(folder: Path) -> dict:
    models = {
        name: load(folder / "work" / name)
        for name in ORDER
        if name in FIRST or (folder / "work" / name / "specimen.log").exists()
    }
    shape = SHAPES[SHAPE]
    x, y, pitch = grid(shape.sheet.width, shape.roi, shape.pitch)
    points = np.stack([x.ravel(), y.ravel()], 1)
    # A few points at the outline are in one mesh and not in another.
    inside = {n: Located(m["mesh"], points).inside for n, m in models.items()}
    common = np.all(list(inside.values()), axis=0)
    points = points[common]
    near = to_outline(models[FINEST]["mesh"], points) < NEAR

    found = {
        "points": int(common.sum()),
        "points of standard": int(inside["standard"].sum()),
        "near": int(near.sum()),
        "variants": {},
    }
    strain, top = {}, None
    for name, model in models.items():
        located = Located(model["mesh"], points)
        located.used = common
        write_exact(model, located, x, y, pitch**2, folder / "exact" / name)
        strain[name] = strain_of(located.gradient(model["nodal"][-1]))
        fits = {
            kind: fit(folder / "exact" / name, folder / "vfm" / name / kind, kind)
            for kind in FIELDS
        }
        if name == "standard":
            stress = [
                np.genfromtxt(
                    folder
                    / f"vfm/standard/uniform/stress/{c}/{len(model['force']) - 1}.csv",
                    delimiter=",",
                ).ravel()
                for c in ("c11", "c22", "c12")
            ]
            stress = np.array(stress)
            stress = stress[:, np.isfinite(stress).all(0)]
            top = found["top"] = plastic_strain_reached(stress, fits["uniform"][0])
            reference = fits
        force = 100 * (model["force"] / models["standard"]["force"] - 1)
        entry = {
            "elements": len(model["mesh"].elements),
            "increments": model["increments"],
            "seconds": model["seconds"],
            "force last": float(force[-1]),
            "force largest": float(np.abs(force).max()),
            "params": {k: v[0] for k, v in fits.items()},
            "ssr": {k: v[1] for k, v in fits.items()},
            "error": {k: curve_change(v[0], TRUTH, top) for k, v in fits.items()},
            "moved": {
                k: curve_change(v[0], reference[k][0], top) for k, v in fits.items()
            },
            "strain 22 to standard": size_of(
                (strain[name] - strain["standard"])[:, 1], near
            ),
        }
        if name != FINEST:
            finest = models[FINEST]
            between, nodes = parts(
                model["mesh"],
                model["nodal"][-1],
                finest["mesh"],
                finest["nodal"][-1],
                points,
            )
            entry["strain 22 to finest"] = {
                "all of it": size_of((between + nodes)[:, 1], near),
                "interpolation": size_of(between[:, 1], near),
                "nodes": size_of(nodes[:, 1], near),
            }
        found["variants"][name] = entry
    found["effects"] = [
        {
            "title": title,
            "from": a,
            "to": b,
            "moved": {
                k: curve_change(
                    found["variants"][b]["params"][k],
                    found["variants"][a]["params"][k],
                    top,
                )
                for k in FIELDS
            },
            "strain 22": size_of((strain[b] - strain[a])[:, 1], near),
        }
        for title, a, b in PAIRS
        + tuple(("Another mesh", *pair) for pair in combinations(REPEATS, 2))
        if a in models and b in models
    ]
    (folder / "convergence.json").write_text(json.dumps(found, indent=1) + "\n")
    print(tables(found))
    return found


def tables(found: dict) -> str:
    titles = {name: title for name, title, *_ in VARIANTS + SAME_MESH}
    lines = [
        f"{found['points']} points in all meshes ({found['points of standard']} in the "
        f"standard one), {found['near']} within {NEAR:g} mm of the outline; flow curves "
        f"from p = {LOWEST:g} to {found['top']:.4f}",
        "",
        "| Model | Elements | Increments | Time, s | Force, last / largest, % "
        "| Strain 22, RMS / max, 1e-6 | Uniform: Y0, H, error, moved by, % "
        "| Total: Y0, H, error, moved by, % |",
        "|" + "---|" * 8,
    ]

    def both(v: list[float]) -> str:
        return f"{v[0]:.0f} / {v[1]:.0f}"

    for name, v in found["variants"].items():
        fits = [
            f"{v['params'][k][0]:.3f}, {v['params'][k][1]:.2f}, {v['error'][k]:+.3f}, "
            f"{v['moved'][k]:+.3f}"
            for k in FIELDS
        ]
        lines.append(
            f"| {titles[name]} | {v['elements']} | {v['increments']} | {v['seconds']:.0f} "
            f"| {v['force last']:+.4f} / {v['force largest']:.4f} "
            f"| {both(v['strain 22 to standard']['all'])} | {fits[0]} | {fits[1]} |"
        )
    lines += [
        "",
        "| Effect | From | To | Curve moved, uniform / total, % "
        "| Strain 22, RMS inside / near, 1e-6 |",
        "|---|---|---|---|---|",
    ]
    for e in found["effects"]:
        a, b = (e["moved"][k] for k in FIELDS)
        sizes = [f"{e['strain 22'][region][0]:.0f}" for region in ("inside", "near")]
        lines.append(
            f"| {e['title']} | {e['from']} | {e['to']} | {a:+.3f} / {b:+.3f} "
            f"| {' / '.join(sizes)} |"
        )
    lines += [
        "",
        f"| Against: {titles[FINEST].lower()} | Region | Strain 22, RMS / max, 1e-6 "
        "| of it interpolation | of it nodes |",
        "|---|---|---|---|---|",
    ]
    for name, v in found["variants"].items():
        if name == FINEST:
            continue
        for region in ("all", "inside", "near"):
            sizes = [both(k[region]) for k in v["strain 22 to finest"].values()]
            lines.append(f"| {titles[name]} | {region} | {' | '.join(sizes)} |")
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("command", choices=("run", "same-mesh", "compare"))
    parser.add_argument("folder", type=Path)
    parser.add_argument(
        "--only", action="append", default=[], choices=FIRST, help="with run; repeat"
    )
    args = parser.parse_args()
    if args.command == "run":
        run(args.folder.resolve(), args.only)
    elif args.command == "same-mesh":
        same_mesh(args.folder.resolve())
    else:
        compare(args.folder.resolve())


if __name__ == "__main__":
    main()
