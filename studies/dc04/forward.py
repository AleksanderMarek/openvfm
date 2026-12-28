"""Forward runs of the DC04 tests at 45 degrees: which r-value agrees with the measured strain?

    uv run --project scripts/dic --with gmsh python studies/dc04/forward.py STAGE [RUN...]

Rules, regions and expectations: last part of `studies/dc04/protocol.md`. Stages, in order:

- `flat MATERIAL:ELEMENT:SIZE:SIZE...`: shells against plane stress elements, and meshes.
- `cuts TEST...`: DIC of the whole visible sheet of a real test, and the motion of both cuts.
- `truth NAME...`: simulated tests with a known material, through the cameras of DN-45-3.
- `run TEST:SET[:exact|:turned]...`: the forward run, its images, their DIC. TEST is real or
  simulated. `turned`: the rolling direction leans to the other side.
- `report`: tables and `data/dc04_forward/report.json`.
- `figure TEST[,TEST]...`: maps of the width strain, measured and predicted, and their differences.

Needs data/dc04_images, data/dc04_dic, target/dc04_yld2000 (`yld2000.sh`), and CalculiX with the
UMATs (`scripts/fe/README.md`): CCX_HILL and CCX_YLD2000, by default where that page puts them.
Everything goes to data/dc04_forward.
"""

import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "scripts/dic"), str(ROOT / "scripts/fe")]

import dc04_displacements as dc04  # noqa: E402
from deform import View, deform  # noqa: E402
from fe import Hill, Located, Mesh, Yld2000  # noqa: E402
from fe import solve as plane_solve  # noqa: E402
from shells import nodal_gradient, offset, solve  # noqa: E402
from lean import read, strain, strain_of  # noqa: E402
from notch_ratio import beside_in  # noqa: E402
from stereo import level, on_grid  # noqa: E402

IMAGES, OUT = ROOT / "data/dc04_images", ROOT / "data/dc04_forward"
FITS = ROOT / "target/dc04_yld2000"
THICKNESS, CUT, BAND, SEEN = 1.5, 15.0, 1.5, 17.0  # mm
ORDERS = ((12, 3), (12, 3), (5, 2))  # of the polynomials for Ux, Uy, Uz, along x and y
LEAN = {"DN-45-3": 1, "DN-45-4": -1}
CAMERA = "DN-45-3"  # whose photographs carry the simulated tests
SIZES = 1.4, 0.45  # of the elements, mm, far from and at the notches
SUBSTEPS = 12  # increments in a load step
FOR_TRUTH, FOR_RUNS = (1, 2, 3, 4), (5, 6, 7, 8)  # unloaded pairs which are deformed
MIDDLE, HIGH, BESIDE = 3.0, 5.0, 2.0  # regions, mm
TRUTHS = {"sim-dogbone": "dogbone", "sim-notched": "notched"}


# --- Material ---------------------------------------------------------------------------


def yld_terms(s: np.ndarray, alphas: list[float]) -> np.ndarray:
    """The three terms of Yld2000-2D, whose sixth powers add up to 2 on the yield surface, for
    stress s11, s22, s12 in material axes. The first is that of alpha 1 and 2."""
    a1, a2, a3, a4, a5, a6, a7, a8 = alphas
    x = np.array([(2 * a1 * s[0] - a1 * s[1]) / 3, (2 * a2 * s[1] - a2 * s[0]) / 3, a7 * s[2]])
    z = np.array(
        [
            (-2 * a3 + 2 * a4 + 8 * a5 - 2 * a6) * s[0] + (a3 - 4 * a4 - 4 * a5 + 4 * a6) * s[1],
            (4 * a3 - 4 * a4 - 4 * a5 + a6) * s[0] + (-2 * a3 + 8 * a4 + 2 * a5 - 2 * a6) * s[1],
            9 * a8 * s[2],
        ]
    ) / 9
    radius = lambda v: np.hypot((v[0] - v[1]) / 2, v[2])
    mean = (z[0] + z[1]) / 2
    return np.array([2 * radius(x), abs(3 * mean - radius(z)), abs(3 * mean + radius(z))])


def r_value(alphas: list[float], angle: float) -> float:
    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    pull = np.array([c * c, s * s, s * c])
    f = lambda v: (0.5 * (yld_terms(v, alphas) ** 6).sum()) ** (1 / 6)
    slope = np.array([(f(pull + d) - f(pull - d)) / 2e-6 for d in 1e-6 * np.eye(3)])
    across = slope @ [s * s, c * c, -s * c]
    return across / -(slope[0] + slope[1])


def yld(values: list[float], angle: float) -> Yld2000:
    """`values` are Y0, K, n and all eight alphas, or alpha 2 to 8 where the law is the flow
    curve along the rolling direction: that gives alpha 1."""
    law, alphas = values[:3], [max(a, 1e-9) for a in values[3:]]
    if len(alphas) == 7:
        rest = (yld_terms(np.array([1.0, 0, 0]), [1.0, *alphas])[1:] ** 6).sum()
        alphas = [(3 * (2 - rest) ** (1 / 6) - alphas[0]) / 2, *alphas]
    return Yld2000(200e3, 0.3, *law, alphas, angle)


def stored(name: str) -> list[float]:
    """Best fit of `dc04_yld2000 fit`, or the last line of a file of `cycle`."""
    path = FITS / name
    if path.suffix == ".csv":
        return [float(v) for v in path.read_text().splitlines()[1].split(",")[4:]]
    return [float(v) for v in path.read_text().split("parameters:")[1].split(",")]


def material(name: str, angle: float) -> Hill | Yld2000:
    if name == "dogbone":
        law = [164, 459, 0.43]
        return yld([*law, 1.071, 1.0, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010], angle)
    if name == "hill":
        y0, k, n, *yields = stored("real-hill-half-all.csv")
        return Hill(200e3, 0.3, y0, k, n, *yields, angle)
    if name == "bulge":  # set 1 of the notched tests, the bulge test and the law held
        from polar import bulged  # needs matplotlib

        return yld([float(v) for v in bulged("real-bulgelaw-half-set1.csv")], angle)
    file = {
        "notched": "real-yld-half-all.csv",
        "notched-set1": "real-yld-half-set1.csv",
        "second-limit": "second0.3-real-all.txt",
        "second-free": "second-0.5-real-all.txt",
        "identified": "sim1-yld-half-30+45+60.csv",
    }[name]
    return yld(stored(file), angle)


def program(found: Hill | Yld2000) -> str:
    kind = "hill" if isinstance(found, Hill) else "yld2000"
    default = Path.home() / f".local/share/vfm-fe/umat_{kind}/ccx"
    return os.environ.get(f"CCX_{kind.upper()}") or str(default)


# --- Model --------------------------------------------------------------------------------


def sheet_mesh(half: float, radii: tuple[float, float], height: float, sizes=SIZES) -> Mesh:
    """With the centres of the notches `half` mm from the middle, on the edges of the sheet."""
    from mesh import Cut, Sheet, mesh

    cuts = [Cut(-half, 0, radii[0], radii[0]), Cut(half, 0, radii[1], radii[1])]
    return mesh(Sheet(2 * half, height, cuts), *sizes)


def geometry(name: str) -> tuple[float, tuple[float, float]]:
    report = json.loads((ROOT / f"data/dc04_dic/{CAMERA if name in TRUTHS else name}.json").read_text())
    return report["width_mm"] / 2, tuple(report["radii_mm"])


def basis(x: np.ndarray, y: np.ndarray, half: float, orders: tuple[int, int]) -> tuple[np.ndarray, np.ndarray]:
    """Values (points, terms) and gradients (points, terms, 2) of products of Legendre
    polynomials; `y` is from the cut."""
    legendre = np.polynomial.legendre

    def one(v: np.ndarray, order: int, scale: float) -> tuple[np.ndarray, np.ndarray]:
        unit = np.eye(order + 1)
        value = [legendre.legval(v / scale, c) for c in unit]
        slope = [legendre.legval(v / scale, legendre.legder(c)) / scale for c in unit]
        return np.array(value).T, np.array(slope).T

    (a, da), (b, db) = one(x, orders[0], half), one(y, orders[1], BAND)
    product = lambda p, q: np.einsum("pi,pj->pij", p, q).reshape(len(x), -1)
    return product(a, b), np.stack([product(da, b), product(a, db)], -1)


def on_cuts(mesh: Mesh, points: np.ndarray, face: np.ndarray, half: float) -> tuple[np.ndarray, np.ndarray, dict]:
    """Held nodes, their motion for `shells.solve` (steps, nodes, 5) from that of the
    face at `points`, and how good the fits are."""
    held, motion, rest, noise = [], [], [], []
    for cut, nodes in ((-CUT, mesh.bottom), (CUT, mesh.top)):
        nodes = np.unique(nodes)
        near = np.abs(points[:, 1] - cut) < BAND
        steps = face[:, near]
        ok = np.isfinite(steps).all((0, 2))
        values, gradients = [], []
        for i, orders in enumerate(ORDERS):
            value, _ = basis(points[near, 0][ok], points[near, 1][ok] - cut, half, orders)
            at, slope = basis(mesh.nodes[nodes, 0], np.zeros(len(nodes)), half, orders)
            data = steps[:, ok, i].T
            fit, *_ = np.linalg.lstsq(value, data, rcond=None)
            values.append((at @ fit).T)
            gradients.append(np.einsum("nkj,kt->tnj", slope, fit))
            rest.append((i, np.sqrt(np.mean((data - value @ fit) ** 2))))
            inverse = np.linalg.inv(value.T @ value)
            noise.append((i, rest[-1][1] * np.sqrt(np.einsum("ni,ij,nj->n", at, inverse, at).mean())))
        value, gradient = np.stack(values, -1), np.stack(gradients, 2)
        held.append(nodes)
        motion.append(np.concatenate([value + offset(gradient, THICKNESS), gradient[..., 2, :]], -1))
    by = lambda found: [1e3 * np.mean([v for j, v in found if j == i]) for i in range(3)]
    return np.concatenate(held), np.concatenate(motion, 1), {"rest_um": by(rest), "noise_of_values_um": by(noise)}


# --- Cameras --------------------------------------------------------------------------------


def turns(points: np.ndarray, displacements: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Motion of the points in axes which tilt with the sheet, as `stereo.level`, and the
    turns and centres which lead back."""
    flat = points * [1, 1, 0]
    out, turned, centres = [], [], []
    for step in displacements:
        moved = flat + step
        ok = np.isfinite(moved).all(1)
        centre = moved[ok].mean(0)
        normal = np.linalg.svd(moved[ok] - centre, full_matrices=False)[2][2]
        normal *= np.sign(normal[2])
        turn = Rotation.align_vectors([[0, 0, 1]], [normal])[0]
        out.append(turn.apply(moved - centre) + centre - flat)
        turned.append(turn.as_matrix())
        centres.append(centre)
    return np.array(out), np.array(turned), np.array(centres)


def height_of(points: np.ndarray, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """z of the sheet before loading, by a polynomial of order 3."""
    terms = [(i, j) for i in range(4) for j in range(4 - i)]
    design = lambda a, b: np.stack([(a / 20) ** i * (b / 20) ** j for i, j in terms], -1)
    fit = np.linalg.lstsq(design(points[:, 0], points[:, 1]), points[:, 2], rcond=None)[0]
    return design(x, y) @ fit


def on_lines(mesh: Mesh, face: np.ndarray, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Motion (steps, nodes, 3) of the face on a regular grid, (steps, rows, columns, 3). Up
    to 0.5 mm beyond an edge it follows the gradient at the nearest node, then stays."""
    from scipy.spatial import cKDTree

    at = np.stack([v.ravel() for v in np.meshgrid(x, y)], 1)
    located = Located(mesh, at)
    out = np.empty((len(face), len(at), 3))
    out[:, located.inside] = located.displacement(face)
    beyond = ~located.inside
    distance, node = cKDTree(mesh.nodes).query(at[beyond])
    away = (at[beyond] - mesh.nodes[node]) * np.minimum(1, 0.5 / np.maximum(distance, 1e-9))[:, None]
    slope = nodal_gradient(mesh, face)[:, node]
    out[:, beyond] = face[:, node] + np.einsum("tnij,nj->tni", slope, away)
    return out.reshape(len(face), len(y), len(x), 3)


def photograph(job: tuple) -> np.ndarray:
    test, pair, camera, x, y, height, motion, view = job
    image = dc04.read_pair(IMAGES / test, pair)[camera]
    return deform(image, view, camera, x, y, height, motion)


def correlate(
    test: str, view: View, points: np.ndarray, mesh: Mesh, face: np.ndarray, pairs: tuple, high: float, threads: int
) -> tuple[dc04.Setup, dc04.Tracked]:
    """DIC of the photographs of `test`, deformed by `face` (steps, nodes, 3) on `mesh`."""
    setup = dc04.read_setup(IMAGES / test)
    reach = min(high + 1.0, np.abs(mesh.nodes[:, 1]).max())
    x = np.arange(-23.5, 23.55, 0.1)
    y = np.arange(-reach, reach + 0.05, 0.1)
    height = height_of(points, *np.meshgrid(x, y))
    motion = on_lines(mesh, face, x, y)
    jobs = [
        (test, pairs[t % len(pairs)], c, x, y, height, step, view) for c in (0, 1) for t, step in enumerate(motion)
    ]
    with ProcessPoolExecutor(threads) as pool:
        images = list(pool.map(photograph, jobs))
    images = [np.stack(images[: len(motion)]), np.stack(images[len(motion) :])]
    return setup, dc04.track(setup, images, setup.mask(high), threads, test)


def fields(found, displacements: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """x, y, level displacements and strain on the grid of the study."""
    x, y = dc04.grid()
    values = level(x, y, on_grid(found, x, y, dc04.PITCH, dc04.REACH))
    keep = np.ix_(np.isfinite(x).any(1), np.isfinite(x).any(0))
    x, y, values = x[keep], y[keep], values[(..., *keep)]
    return x, y, values, strain_of(x, y, values[:, :2])


# --- Stages -------------------------------------------------------------------------------


def save_cuts(name: str, tracked: dc04.Tracked, force: np.ndarray, extra: int, half: float) -> None:
    """`extra` unloaded pairs come first and give the noise."""
    points = tracked.found.points
    flat, turned, centres = turns(points, tracked.found.displacements)
    np.savez_compressed(
        OUT / f"{name}-cuts.npz",
        points=points,
        level=flat[extra:],
        unloaded=flat[:extra],
        turns=turned[extra:],
        centres=centres[extra:],
        origin=tracked.origin,
        axes=tracked.axes,
        force=force,
    )
    print(f"{name}: {len(points)} points, |y| up to {np.abs(points[:, 1]).max():.1f} mm", flush=True)


def cuts(name: str, threads: int) -> None:
    folder, offset_ = IMAGES / name, dc04.RAW[name][1]
    setup = dc04.read_setup(folder)
    pairs = [*dc04.UNLOADED, *(k + offset_ - 2 for k in dc04.load_steps()[name])]
    deformed = [np.stack(v) for v in zip(*(dc04.read_pair(folder, n) for n in pairs))]
    tracked = dc04.track(setup, deformed, setup.mask(SEEN), threads, name)
    force = dc04.forces(folder / "Image.csv")
    extra = len(dc04.UNLOADED)
    save_cuts(name, tracked, np.array([force[n] for n in pairs[extra:]]), extra, geometry(name)[0])


def truth(name: str, threads: int) -> None:
    """The whole sheet between the grips, 75 mm, pulled as DN-45-3 was and bent as much."""
    seen = np.load(OUT / f"{CAMERA}-cuts.npz")
    half, radii = geometry(name)
    mesh = sheet_mesh(half, radii, 75.0)
    held = np.unique(np.r_[mesh.bottom, mesh.top])
    up = mesh.nodes[held, 1] > 0
    y = seen["points"][:, 1]
    ends = [np.nanmean(seen["level"][:, np.abs(y - c) < 1, 1], 1) for c in (-CUT, CUT)]
    pull = (ends[1] - ends[0]) * 1.03  # the sheet beyond the cuts stretches a little
    motion = np.zeros((len(pull), len(held), 5))
    motion[:, up, 1] = pull[:, None]
    # Grips which are not in line, and turn: this bends the sheet.
    part = np.minimum(np.arange(1, len(pull) + 1) / 12, 1)[:, None]
    motion[:, up, 2] = GRIP[0] * part
    motion[:, up, 4] = GRIP[1] * part
    result = solve(
        mesh, THICKNESS, m := material(TRUTHS[name], 45.0), held, motion, OUT / "work" / name, SUBSTEPS, threads, program(m)
    )
    face = result.face
    print(f"{name}: {len(mesh.elements)} elements, {result.increments} increments, {result.seconds:.0f} s, {result.force[-1]:.0f} N", flush=True)
    np.savez_compressed(OUT / f"{name}-truth.npz", face=face, middle=result.middle, force=result.force, **vars(mesh))
    view = View(dc04.read_setup(IMAGES / CAMERA).calibration, seen["origin"], seen["axes"])
    _, tracked = correlate(CAMERA, view, seen["points"], mesh, face, FOR_TRUTH, SEEN, threads)
    save_cuts(name, tracked, result.force, 0, half)
    # Its strain as the study measures it: from the region between the notches alone.
    _, tracked = correlate(CAMERA, view, seen["points"], mesh, face, FOR_TRUTH, dc04.HEIGHT / 2 + 1.5, threads)
    x, y, u, e = fields(tracked.found)
    np.savez_compressed(OUT / f"{name}-measured.npz", x=x, y=y, u=u, e=e)


GRIP = 0.3, 0.0  # mm and mm/mm, which bends as DN-45-3 does, see log.md


def compared(steps: int) -> list[int]:
    return sorted({*range(4, steps, 5), steps - 1})


def run(job: str, threads: int) -> None:
    test, name, *more = job.split(":")
    seen = np.load(OUT / f"{test}-cuts.npz")
    half, radii = geometry(test)
    mesh = sheet_mesh(half, radii, 2 * CUT)
    exact = more == ["exact"]
    if exact:
        # The nodes of the truth lie elsewhere, so its values come from its elements.
        true = np.load(OUT / f"{test}-truth.npz")
        whole = Mesh(*(true[k] for k in ("nodes", "elements", "bottom", "top")), int(true["fixed"]))
        held = np.unique(np.r_[mesh.bottom, mesh.top])
        located = Located(whole, mesh.nodes[held])
        slope = located.displacement(nodal_gradient(whole, true["middle"])[..., 2, :])
        motion, quality = np.concatenate([located.displacement(true["middle"]), slope], -1), {}
    else:
        held, motion, quality = on_cuts(mesh, seen["points"], seen["level"], half)
    turned = -1 if more == ["turned"] else 1
    m = material(name, 45.0 * LEAN.get(test, 1) * turned)
    result = solve(mesh, THICKNESS, m, held, motion, OUT / "work" / job.replace(":", "_"), SUBSTEPS, threads, program(m))
    face = result.face
    at = compared(len(face))
    camera = CAMERA if test in TRUTHS else test
    # Back into the axes of the cameras, in which the sheet tilts.
    flat = np.c_[mesh.nodes, np.zeros(len(mesh.nodes))]
    if exact:  # its motion was never levelled
        tilted = face
    else:
        centres = seen["centres"][:, None]
        tilted = np.einsum("tji,tnj->tni", seen["turns"], flat + face - centres) + centres - flat
    view = View(dc04.read_setup(IMAGES / camera).calibration, seen["origin"], seen["axes"])
    _, tracked = correlate(camera, view, seen["points"], mesh, tilted[at], FOR_RUNS, dc04.HEIGHT / 2 + 1.5, threads)
    x, y, u, e = fields(tracked.found)
    np.savez_compressed(
        OUT / f"{job.replace(':', '_')}.npz", x=x, y=y, u=u, e=e, at=at, force=result.force, face=face, **vars(mesh)
    )
    said = {k: np.round(v, 3).tolist() for k, v in quality.items()}
    print(f"{job}: {len(mesh.elements)} elements, {result.increments} increments, {result.seconds:.0f} s; {said}", flush=True)


def flat(job: str, threads: int) -> None:
    """A flat test, 1.5 mm of pull at 45 degrees: MATERIAL:ELEMENT:SIZE:SIZE AT NOTCHES."""
    name, element, *sizes = job.split(":")
    half, radii = geometry(CAMERA)
    mesh = sheet_mesh(half, radii, 75.0, tuple(map(float, sizes)))
    pull, m = 1.5 * (np.arange(1, 21) / 20) ** 1.5, material(name, 45.0)
    folder = OUT / "work" / job.replace(":", "_")
    if element == "shell":
        held = np.unique(np.r_[mesh.bottom, mesh.top])
        motion = np.zeros((len(pull), len(held), 5))
        motion[:, mesh.nodes[held, 1] > 0, 1] = pull[:, None]
        result = solve(mesh, THICKNESS, m, held, motion, folder, SUBSTEPS, threads, program(m))
        moved = result.middle
    else:
        os.environ["CCX"] = program(m)
        result = plane_solve(
            mesh, element, THICKNESS, m, pull, folder, substeps=SUBSTEPS, threads=threads, clamped=True
        )
        moved = result.displacement
    x, y = dc04.grid()
    ok = np.isfinite(x)
    at = np.full((*x.shape, 2, 2), np.nan)
    located = Located(mesh, np.stack([x[ok], y[ok]], 1))
    gradient = np.full((ok.sum(), 2, 2), np.nan)
    gradient[located.inside] = located.gradient(moved[-1:, :, :2])[0]
    at[ok] = np.eye(2) + gradient
    c = np.swapaxes(at, -1, -2) @ at
    value, vector = np.linalg.eigh(np.where(np.isfinite(c), c, np.eye(2)))
    log = (vector * (0.5 * np.log(value))[..., None, :]) @ np.swapaxes(vector, -1, -2)
    log[~np.isfinite(at)] = np.nan
    e = np.array([log[..., 0, 0], log[..., 1, 1], log[..., 0, 1]])[None]
    np.savez_compressed(OUT / f"flat_{job.replace(':', '_')}.npz", x=x, y=y, e=e, force=result.force)
    print(f"{job}: {len(mesh.elements)} elements, {result.increments} increments, {result.seconds:.0f} s, {result.force[-1]:.0f} N", flush=True)


# --- Results ------------------------------------------------------------------------------


def regions(x: np.ndarray, y: np.ndarray) -> dict[str, np.ndarray]:
    from_notch = np.hypot(np.abs(x) - dc04.WIDTH / 2, y) - dc04.RADIUS
    high = np.abs(y) <= HIGH
    return {"middle": high & (from_notch >= MIDDLE), "near": high & (from_notch <= BESIDE)}


def measured(test: str, steps: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """x, y, strain at `steps`, and the force of all steps for a sheet of nominal width."""
    force = np.load(OUT / f"{test}-cuts.npz")["force"]
    if test in TRUTHS:
        stored_ = np.load(OUT / f"{test}-measured.npz")
        return stored_["x"], stored_["y"], stored_["e"][steps], force
    folder = ROOT / "data/dc04_dic" / test
    x, y = read(folder / "X.csv"), read(folder / "Y.csv")
    keep = np.ix_(np.isfinite(x).any(1), np.isfinite(x).any(0))
    return x[keep], y[keep], strain(folder, list(steps)), force


def rms(values: np.ndarray) -> float:
    return float(np.sqrt(np.nanmean(np.square(values))))


def noise(test: str) -> dict:
    folder = ROOT / f"data/dc04_dic/{test}_unloaded"
    x, y = read(folder / "X.csv"), read(folder / "Y.csv")
    keep = np.ix_(np.isfinite(x).any(1), np.isfinite(x).any(0))
    e = 1e6 * strain(folder)
    return {k: [rms(e[:, i, m]) for i in range(3)] for k, m in regions(x[keep], y[keep]).items()}


def report(_: str, threads: int) -> None:
    found: dict = {"noise": {t: noise(t) for t in LEAN}, "runs": {}, "beside": {}}
    print("Noise of one unloaded pair, microstrain, 11 / 22 / 12")
    for test, by in found["noise"].items():
        print(f"- {test}: " + "; ".join(f"{k} " + " / ".join(f"{v:.0f}" for v in w) for k, w in by.items()))
    files = sorted(OUT.glob("flat_*.npz"))
    for a in files:
        for b in files:
            if a < b and a.stem.split("_")[1] == b.stem.split("_")[1]:
                p, q = np.load(a), np.load(b)
                d = 1e6 * (q["e"][-1] - p["e"][-1])
                parts = {k: [rms(v[m]) for v in d] for k, m in regions(p["x"], p["y"]).items()}
                print(f"- {b.stem} less {a.stem}: force {100 * (q['force'][-1] / p['force'][-1] - 1):+.2f}%, " + "; ".join(f"{k} " + " / ".join(f"{v:.0f}" for v in w) for k, w in parts.items()))
    for test in (*TRUTHS, *LEAN):
        runs = {n: p for n in SETS for p in [OUT / f"{test}_{n}.npz"] if p.exists()}
        if not runs:
            continue
        loaded = {n: np.load(p) for n, p in runs.items()}
        steps = next(iter(loaded.values()))["at"]
        x, y, true, force = measured(test, steps)
        where = regions(x, y)
        scale = 1.0 if test in TRUTHS else dc04.WIDTH / (2 * geometry(test)[0])
        lines = [f"\n### {test}, load step {steps[-1] + 1}, force {force[-1]:.0f} N\n"]
        lines += ["| Set | Middle: RMS 11 / 22 / 12 | Mean 11 / 22 / 12 | Near the notches: RMS 11 / 22 / 12 | Mean 11 / 22 / 12 | Force, RMS % (mean) | Beside the notch |", "|" + "---|" * 7]
        every = measured(test, np.arange(len(force)))[2]
        shown = np.mean(beside_in(x, y, every)[:2])
        found["beside"][test] = float(shown)
        for name, z in loaded.items():
            d = 1e6 * (z["e"] - true)
            entry = {"steps": (steps + 1).tolist()}
            for k, m in where.items():
                entry[k] = {"rms": [[rms(s[i][m]) for i in range(3)] for s in d], "mean": [[float(np.nanmean(s[i][m])) for i in range(3)] for s in d]}
            off = 100 * (scale * z["force"] / force - 1)[4:]
            entry["force"] = [rms(off), float(off.mean())]
            entry["beside"] = float(np.mean(beside_in(x, y, z["e"])[:2]))
            found["runs"][f"{test}:{name}"] = entry
            cell = lambda v: " / ".join(f"{a:.0f}" for a in v)
            lines.append(f"| {name} | {cell(entry['middle']['rms'][-1])} | {cell(entry['middle']['mean'][-1])} | {cell(entry['near']['rms'][-1])} | {cell(entry['near']['mean'][-1])} | {entry['force'][0]:.1f} ({entry['force'][1]:+.1f}) | {entry['beside']:.3f} |")
        lines.append(f"\nMeasured beside the notch: {shown:.3f}")
        if {"dogbone", "notched"} <= set(loaded):
            low, high = loaded["dogbone"]["e"], loaded["notched"]["e"]
            for k, m in where.items():
                part = []
                for i in range(3):
                    way = (high - low)[:, i][:, m]
                    part.append((((true - low)[:, i][:, m] * way).sum(1) / (way**2).sum(1)).tolist())
                found["runs"][f"{test}:between"] = found["runs"].get(f"{test}:between", {}) | {k: part}
                lines.append(f"\nPlace of the measured strain between the dogbone set (0) and the notched set (1), {k}, last step, 11 / 22 / 12: " + " / ".join(f"{v[-1]:.2f}" for v in part))
        print("\n".join(lines))
    (OUT / "report.json").write_text(json.dumps(found, indent=1))


def figure(names: str, threads: int) -> None:
    """TEST,TEST: width strain at the last load step, measured and with two sets, and the
    differences. The first set is the lower r at 45 degrees."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    tests = names.split(",")
    ink, muted = "#191919", "#6b6b68"
    plt.rcParams |= {"font.size": 9, "text.color": ink, "axes.labelcolor": ink, "xtick.color": muted, "ytick.color": muted, "axes.edgecolor": "#c9c8c2"}
    size = LinearSegmentedColormap.from_list("size", ["#0d366b", "#2a78d6", "#9ec5f4", "#eef5fd"])
    apart = LinearSegmentedColormap.from_list("apart", ["#1c5cab", "#86b6ef", "#f0efec", "#ec835a", "#a32c2c"])
    pairs = (("dogbone", "Tensile and bulge set, r = 1.35", "#eb6834"), ("notched", "Notched fit, r = 1.93", "#2a78d6"))
    fig, axes = plt.subplots(2 * len(tests), 3, figsize=(10.5, 6.4 * len(tests)), layout="constrained", squeeze=False)
    for k, test in enumerate(tests):
        runs = {n: np.load(OUT / f"{test}_{n}.npz") for n, *_ in pairs}
        steps = runs["dogbone"]["at"]
        x, y, true, force = measured(test, steps)
        true = 100 * true[-1, 0]
        kind = "Measured" if test in LEAN else "Simulated test, as measured"
        low = np.nanpercentile(true, 0.5)
        top, bottom = axes[2 * k], axes[2 * k + 1]
        ys = np.nanmean(y, 1)
        row = np.argsort(np.abs(ys))[:3]
        shown = [(kind, true, ink)] + [(t, 100 * runs[n]["e"][-1, 0], c) for n, t, c in pairs]
        lines = bottom[0]
        for ax, (title, values, colour) in zip(top, shown):
            image = ax.pcolormesh(np.nanmean(x, 0), ys, values, cmap=size, vmin=low, vmax=0, shading="nearest", rasterized=True)
            ax.set(aspect="equal", title=f"{test}\n{title}" if ax is top[0] else f"\n{title}")
            ax.invert_yaxis()
            lines.plot(np.nanmean(x, 0), np.nanmean(values[row], 0), color=colour, lw=4 if colour == ink else 1.6, label=title)
        fig.colorbar(image, ax=top, label="Width strain, %", shrink=0.8)
        lines.set(title="Along the middle, y = 0", xlabel="x, mm", ylabel="Width strain, %")
        lines.grid(color="#ecebe6", lw=0.8)
        lines.set_axisbelow(True)
        lines.spines[["top", "right"]].set_visible(False)
        lines.legend(frameon=False, fontsize=7.5)
        gaps = [100 * runs[n]["e"][-1, 0] - true for n, *_ in pairs]
        most = max(np.nanpercentile(np.abs(g), 98) for g in gaps)
        for ax, gap, (_, title, _) in zip(bottom[1:], gaps, pairs):
            image = ax.pcolormesh(np.nanmean(x, 0), ys, gap, cmap=apart, vmin=-most, vmax=most, shading="nearest", rasterized=True)
            ax.set(aspect="equal", title=f"{title.split(',')[0]} less {'measured' if test in LEAN else 'simulated test'}")
            ax.invert_yaxis()
        fig.colorbar(image, ax=bottom, label="Difference, % strain", shrink=0.8)
    folder = OUT.parent / "studies/dc04/overview"
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f"forward-{'-'.join(tests)}.png"
    fig.savefig(path, dpi=150)
    print(path.relative_to(ROOT))


SETS = "dogbone", "dogbone_exact", "dogbone_turned", "notched_turned", "identified", "notched", "notched_exact", "second-limit", "second-free", "hill", "bulge", "notched-set1"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("stage", choices=("flat", "cuts", "truth", "run", "report", "figure"))
    parser.add_argument("names", nargs="*")
    parser.add_argument("--threads", type=int, default=6)
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    stage = {"flat": flat, "cuts": cuts, "truth": truth, "run": run, "report": report, "figure": figure}[args.stage]
    np.seterr(divide="ignore", invalid="ignore")  # outside the specimen
    for name in args.names or [""]:
        stage(name, args.threads)


if __name__ == "__main__":
    main()
