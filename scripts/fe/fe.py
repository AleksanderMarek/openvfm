"""Plane specimens in CalculiX: input file, run, results, and values between nodes."""

import os
import shutil
import subprocess
import time
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import ClassVar

import numpy as np
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import cKDTree

# Elements by number of nodes. CalculiX expands all of them to solids through the
# thickness: the plane stress ones with equal in-plane displacements on both sides.
ELEMENTS = {4: ("CPS4", "CPS4R", "S4", "S4R"), 8: ("CPS8", "CPS8R", "S8", "S8R")}

# Natural coordinates of corners, then of the nodes in the middle of the sides.
CORNERS = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]], float)
MIDDLES = np.array([[0, -1], [1, 0], [0, 1], [-1, 0]], float)


@dataclass
class Material:
    """Von Mises with linear isotropic hardening Y = y0 + h ep, in MPa. Hardening is in
    true stress and logarithmic plastic strain."""

    e: float = 200500.0
    nu: float = 0.3
    y0: float = 210.0
    h: float = 1600.0

    def cards(self) -> str:
        # Linear, so two points are enough. CalculiX extends the last one as constant.
        last = 2.0
        return (
            f"*MATERIAL, NAME=SPECIMEN\n*ELASTIC\n{self.e}, {self.nu}\n"
            f"*PLASTIC\n{self.y0}, 0.\n{self.y0 + self.h * last}, {last}\n"
        )


@dataclass
class Ludwik:
    """Von Mises with Ludwik hardening Y = y0 + k ep^n, stresses in MPa, 0 < n <= 1. The
    default is about DC04 steel. As in `Material`, in true stress and logarithmic plastic
    strain."""

    e: float = 200000.0
    nu: float = 0.3
    y0: float = 174.0
    k: float = 504.0
    n: float = 0.51

    # Of the table: MPa, and a strain beyond any in a test. Past it Y is constant.
    TOLERANCE: ClassVar[float] = 0.01
    LAST: ClassVar[float] = 2.0
    # CalculiX has room for 200 rows. With more it fails to converge and does not say why.
    ROWS: ClassVar[int] = 200
    # Smaller plastic strains than this, except 0, give it a wrong force at first yield.
    FIRST: ClassVar[float] = 1e-12

    def __post_init__(self):
        if not (self.y0 > 0 and self.k > 0 and 0 < self.n <= 1):
            raise ValueError("Ludwik hardening needs y0 > 0, k > 0 and 0 < n <= 1")

    def yield_stress(self, strain: np.ndarray) -> np.ndarray:
        return self.y0 + self.k * np.asarray(strain) ** self.n

    def table(self) -> np.ndarray:
        """Rows (yield stress, plastic strain), with straight lines between them at most
        `TOLERANCE` below the law, or as close as `ROWS` allow. The points are at LAST (i / count)^(2 / n), which
        gives all lines about the same error and is dense at zero, where the slope is
        infinite. Those below `FIRST` are left out, so for n below about 0.35 the first
        line is farther from the law, over a plastic strain of no importance."""
        largest = self.k * self.LAST**self.n * (1 - self.n) / (2 * self.n)
        count = max(1, int(np.ceil(np.sqrt(largest / self.TOLERANCE))))
        count = min(count, self.ROWS - 1)
        while True:
            strain = self.LAST * (np.arange(count + 1) / count) ** (2 / self.n)
            table = np.stack([self.yield_stress(strain), strain], 1)
            if self.table_error(table) <= self.TOLERANCE or len(table) == self.ROWS:
                return table[(strain == 0) | (strain >= self.FIRST)]
            count = min(count + count // 8 + 1, self.ROWS - 1)

    def table_error(self, table: np.ndarray) -> float:
        """Largest distance in MPa of the law from the lines of a table, exact. The
        law is concave, so it lies above them."""
        if self.n == 1:
            return 0.0
        (y, x), (y_next, x_next) = table[:-1].T, table[1:].T
        slope = (y_next - y) / (x_next - x)
        # Where the law is parallel to the line.
        at = (slope / (self.k * self.n)) ** (1 / (self.n - 1))
        return float((self.yield_stress(at) - y - slope * (at - x)).max())

    def cards(self) -> str:
        rows = "".join(f"{y:.12g}, {x:.10g}\n" for y, x in self.table())
        return (
            f"*MATERIAL, NAME=SPECIMEN\n*ELASTIC\n{self.e}, {self.nu}\n*PLASTIC\n{rows}"
        )


@dataclass
class UserMaterial:
    """A Fortran UMAT, compiled into CalculiX or called through an external library."""

    name: str
    constants: list[float]
    states: int

    def cards(self) -> str:
        rows = [self.constants[i : i + 8] for i in range(0, len(self.constants), 8)]
        values = ",\n".join(", ".join(repr(float(v)) for v in row) for row in rows)
        return (
            f"*MATERIAL, NAME={self.name.upper()}\n"
            f"*USER MATERIAL, CONSTANTS={len(self.constants)}\n{values}\n"
            f"*DEPVAR\n{self.states}\n"
        )


@dataclass
class Hill:
    """Hill48 with Ludwik hardening, by `umat_hill.f`: CCX must be built with it. Yield
    stresses in MPa as in `src/constitutive/hill_plasticity.rs`: y0 + k ep^n is the flow
    curve along the rolling direction. `angle` runs from x to the rolling direction,
    positive towards y, in degrees, so the pull along y is at 90 - angle from rolling."""

    e: float
    nu: float
    y0: float
    k: float
    n: float
    s22: float
    s33: float
    s12: float
    angle: float
    # Shear through the thickness. Plane stress does not depend on them; the solids of
    # CalculiX see a little. By default isotropic, y0 / sqrt(3).
    s13: float | None = None
    s23: float | None = None

    name: ClassVar[str] = "ABAQUSNL_HILL"
    # What the UMAT writes to the log.
    SIGN: ClassVar[str] = "vfm umat_hill"

    def __post_init__(self):
        self.s13 = self.s13 or self.y0 / np.sqrt(3)
        self.s23 = self.s23 or self.y0 / np.sqrt(3)
        Ludwik(self.e, self.nu, self.y0, self.k, self.n)
        if min(self.s22, self.s33, self.s12, self.s13, self.s23) <= 0:
            raise ValueError("yield stresses must be positive")
        a, b, c = 1 / self.y0, 1 / self.s22, 1 / self.s33
        if not abs(a - b) < c < a + b:
            raise ValueError("the yield surface is not closed, see hill_plasticity.rs")

    def constants(self) -> list[float]:
        yields = [self.s22, self.s33, self.s12, self.s13, self.s23]
        return [self.e, self.nu, self.y0, self.k, self.n, *yields, self.angle]

    def cards(self) -> str:
        return UserMaterial(self.name, self.constants(), 1).cards()


@dataclass
class Yld2000:
    """Yld2000-2D with Ludwik hardening, by `umat_yld2000.f`: CCX must be built with it.
    `alphas` and `exponent` as in `src/constitutive/yld2000.rs`; y0 + k ep^n is the flow
    curve of the equivalent stress. `angle`, `s13` and `s23` as in `Hill`."""

    e: float
    nu: float
    y0: float
    k: float
    n: float
    alphas: list[float]
    angle: float
    exponent: float = 6.0
    s13: float | None = None
    s23: float | None = None

    name: ClassVar[str] = "ABAQUSNL_YLD2000"
    # What the UMAT writes to the log.
    SIGN: ClassVar[str] = "vfm umat_yld2000"

    def __post_init__(self):
        self.s13 = self.s13 or self.y0 / np.sqrt(3)
        self.s23 = self.s23 or self.y0 / np.sqrt(3)
        Ludwik(self.e, self.nu, self.y0, self.k, self.n)
        if len(self.alphas) != 8 or min(self.alphas) <= 0:
            raise ValueError("Yld2000-2D needs eight positive alphas")
        if self.exponent < 2 or min(self.s13, self.s23) <= 0:
            raise ValueError("the exponent must be at least 2, yield stresses positive")

    def constants(self) -> list[float]:
        law = [self.e, self.nu, self.y0, self.k, self.n]
        return [*law, *self.alphas, self.exponent, self.s13, self.s23, self.angle]

    def cards(self) -> str:
        return UserMaterial(self.name, self.constants(), 1).cards()


@dataclass
class Mesh:
    nodes: np.ndarray  # (n, 2), mm
    elements: np.ndarray  # (m, 4 or 8), from 0, corners first
    bottom: np.ndarray  # nodes held along Y
    top: np.ndarray  # nodes moved along Y
    fixed: int  # node also held along X

    def quadratic(self) -> "Mesh":
        """Eight nodes per element, with the new ones in the middle of straight sides."""
        if self.elements.shape[1] == 8:
            return self
        sides = np.stack([self.elements, np.roll(self.elements, -1, 1)], -1)
        unique, place = np.unique(
            np.sort(sides, -1).reshape(-1, 2), axis=0, return_inverse=True
        )
        middles = len(self.nodes) + place.reshape(-1, 4)

        def with_middles(held):
            both = np.isin(unique, held).all(1)
            # A side joins two held nodes only if the whole line is held.
            return np.r_[held, len(self.nodes) + np.flatnonzero(both)]

        return Mesh(
            np.r_[self.nodes, self.nodes[unique].mean(1)],
            np.c_[self.elements, middles],
            with_middles(self.bottom),
            with_middles(self.top),
            self.fixed,
        )

    def refined(self) -> "Mesh":
        """Every four-node element split into four."""
        q = self.quadratic()
        centre = len(q.nodes) + np.arange(len(q.elements))
        a, b, c, d, ab, bc, cd, da = q.elements.T
        parts = [
            (a, ab, centre, da),
            (ab, b, bc, centre),
            (centre, bc, c, cd),
            (da, centre, cd, d),
        ]
        elements = np.concatenate([np.stack(p, 1) for p in parts])
        nodes = np.r_[q.nodes, q.nodes[q.elements[:, :4]].mean(1)]
        return Mesh(nodes, elements, q.bottom, q.top, q.fixed)


@dataclass
class Results:
    displacement: np.ndarray  # (steps, nodes, 2), mm
    force: np.ndarray  # (steps,), N, along Y on `top`
    seconds: float
    # At the integration points, averaged over the thickness: (steps, elements, points,
    # components), Cauchy stress s11, s22, s12 in MPa.
    stress: np.ndarray | None = None
    increments: int = 0
    log: list[str] = field(default_factory=list)


def _listed(values) -> str:
    values = [str(v) for v in values]
    return "".join(
        ", ".join(values[i : i + 12]) + ",\n" for i in range(0, len(values), 12)
    )


def write_input(
    path: Path,
    mesh: Mesh,
    element: str,
    thickness: float,
    material: Material | Ludwik | Hill | Yld2000 | UserMaterial,
    displacements: np.ndarray,
    stress: bool = False,
    substeps: int = 1,
    small_strain: bool = False,
    clamped: bool = False,
) -> None:
    """One step whose time runs from 0 to the number of load steps. Load step t is time
    t + 1, reached in at least `substeps` equal increments. With one `*STEP` per load
    step instead, CalculiX does not extrapolate into the first increment, which then
    often diverges."""
    if element not in ELEMENTS[mesh.elements.shape[1]]:
        raise ValueError(f"{element} does not have {mesh.elements.shape[1]} nodes")
    if stress and element.startswith("S"):
        raise ValueError("stress is read for plane stress elements only")
    name = getattr(material, "name", "SPECIMEN").upper()
    section = "SHELL" if element.startswith("S") else "SOLID"
    lines = ["*NODE, NSET=NALL\n"]
    lines += [
        f"{i}, {x:.12g}, {y:.12g}, 0.\n" for i, (x, y) in enumerate(mesh.nodes, 1)
    ]
    lines += [f"*ELEMENT, TYPE={element}, ELSET=EALL\n"]
    lines += [
        f"{i}, " + ", ".join(map(str, e)) + "\n"
        for i, e in enumerate(mesh.elements + 1, 1)
    ]
    lines += ["*NSET, NSET=BOTTOM\n", _listed(np.unique(mesh.bottom) + 1)]
    lines += ["*NSET, NSET=TOP\n", _listed(np.unique(mesh.top) + 1)]
    lines += [material.cards()]
    lines += [f"*{section} SECTION, ELSET=EALL, MATERIAL={name}\n{thickness}\n"]
    held = f"*BOUNDARY\nBOTTOM, 2, 2\n{mesh.fixed + 1}, 1, 1\n"
    if clamped:
        held = "*BOUNDARY\nBOTTOM, 1, 2\nTOP, 1, 1\n"
    if section == "SHELL":
        held += "BOTTOM, 3, 3\nTOP, 3, 3\n"
    when = "TIME POINTS=OUTPUT"
    output = f"*NODE PRINT, NSET=NALL, {when}\nU\n"
    output += f"*NODE PRINT, NSET=TOP, TOTALS=ONLY, {when}\nRF\n"
    if stress:
        output += f"*EL PRINT, ELSET=EALL, {when}\nS\n"
    count, size = len(displacements), f"{1 / substeps:.9g}"
    pull = "".join(f"{t}., {d:.12g}\n" for t, d in enumerate([0, *displacements]))
    lines += ["*AMPLITUDE, NAME=PULL\n", pull, "*TIME POINTS, NAME=OUTPUT\n"]
    lines += [f"{t}.\n" for t in range(1, count + 1)]
    # Plasticity switches NLGEOM on unless told otherwise.
    geometry = "NLGEOM=NO" if small_strain else "NLGEOM"
    lines += [f"*STEP, {geometry}, INC=1000000\n*STATIC\n"]
    lines += [f"{size}, {count}., {1e-6 * count:.3g}, {size}\n", held]
    lines += ["*BOUNDARY, AMPLITUDE=PULL\nTOP, 2, 2, 1.\n", output, "*END STEP\n"]
    path.write_text("".join(lines))


def find_ccx() -> str:
    found = os.environ.get("CCX") or shutil.which("ccx")
    if not found:
        raise SystemExit(
            "ccx not found: put it on the PATH or in CCX, see scripts/fe/README.md"
        )
    return found


def solve(
    mesh: Mesh,
    element: str,
    thickness: float,
    material: Material | Ludwik | Hill | Yld2000 | UserMaterial,
    displacements,
    folder: Path,
    stress: bool = False,
    substeps: int = 1,
    threads: int = 4,
    keep: bool = False,
    model_thickness: float | None = None,
    small_strain: bool = False,
    clamped: bool = False,
) -> Results:
    """Pull `top` along Y by `displacements`, one per load step.

    `model_thickness` is that of the solid elements, with forces scaled to `thickness`.
    By default it is a hundredth of `thickness`: CalculiX lets the strain through the
    thickness vary in the plane, and in a sheet as thick as its strain gradients are
    long, the shear this needs keeps it from plane stress.

    `small_strain` leaves out all geometric nonlinearity: strain is the symmetric
    gradient, and forces act on the undeformed sheet. `clamped` holds both ends
    along X too."""
    folder.mkdir(parents=True, exist_ok=True)
    job = folder / "job"
    displacements = np.asarray(displacements, float)
    model_thickness = model_thickness or 0.01 * thickness
    write_input(
        job.with_suffix(".inp"),
        mesh,
        element,
        model_thickness,
        material,
        displacements,
        stress,
        substeps,
        small_strain,
        clamped,
    )
    start = time.perf_counter()
    env = os.environ | {"OMP_NUM_THREADS": str(threads), "OPENBLAS_NUM_THREADS": "1"}
    with open(folder / "ccx.log", "w") as log:
        code = subprocess.run(
            [find_ccx(), "-i", "job"], cwd=folder, env=env, stdout=log
        ).returncode
    seconds = time.perf_counter() - start
    text = (folder / "ccx.log").read_text()
    if code or "*ERROR" in text or "Job finished" not in text:
        raise SystemExit(f"CalculiX failed, see {folder / 'ccx.log'}")
    if getattr(material, "SIGN", "") not in text:
        raise SystemExit(
            f"{find_ccx()} has no {material.SIGN.split()[-1]}.f, see Fortran UMATs in "
            "scripts/fe/README.md"
        )
    results = read_results(folder, mesh, thickness, len(displacements))
    if not keep:
        job.with_suffix(".dat").unlink()
        job.with_suffix(".frd").unlink(missing_ok=True)
    return replace(
        results,
        seconds=seconds,
        increments=len(job.with_suffix(".sta").read_text().splitlines()) - 2,
    )


def _blocks(path: Path):
    """Title, time and numbers of each table of a `.dat` file."""
    title, rows = None, []
    with open(path) as lines:
        for line in lines:
            if not line.strip() or "S T E P" in line or "INCREMENT" in line:
                continue
            if " for set " in line:
                if title:
                    yield title, rows
                title, rows = line, []
            else:
                rows.append(line)
    if title:
        yield title, rows


def read_results(folder: Path, mesh: Mesh, thickness: float, steps: int) -> Results:
    """What `solve` left in `folder`, with forces scaled to `thickness`."""
    path = folder / "job.dat"
    lines = (folder / "job.inp").read_text().splitlines()
    section = next(i for i, line in enumerate(lines) if "SECTION" in line)
    force_scale = thickness / float(lines[section + 1])
    displacement = np.full((steps, len(mesh.nodes), 2), np.nan)
    force = np.full(steps, np.nan)
    stress = None
    for title, rows in _blocks(path):
        step = round(float(title.split()[-1])) - 1
        table = np.array(" ".join(rows).split(), float)
        if "displacements" in title:
            table = table.reshape(-1, 4)
            if len(table) != len(mesh.nodes):
                raise SystemExit(f"{path} belongs to another mesh")
            displacement[step, table[:, 0].astype(int) - 1] = table[:, 1:3]
        elif "force" in title:
            force[step] = force_scale * table[1]
        elif "stress" in title:
            table = table.reshape(len(mesh.elements), -1, 8)
            # Tables list the points of the lower layer first, then the upper one.
            layers = table[:, :, [2, 3, 5]]
            in_plane = 4 if layers.shape[1] % 4 == 0 else layers.shape[1]
            layers = layers.reshape(len(mesh.elements), -1, in_plane, 3)
            if stress is None:
                stress = np.empty((steps, len(mesh.elements), in_plane, 3))
            stress[step] = layers.mean(1)
    if not (np.isfinite(displacement).all() and np.isfinite(force).all()):
        raise SystemExit(f"{path} lacks load steps")
    return Results(displacement, force, 0.0, stress)


def shape_functions(at: np.ndarray, count: int) -> tuple[np.ndarray, np.ndarray]:
    """Values (p, count) and derivatives (p, count, 2) at natural coordinates `at` (p, 2)."""
    x, y = at[:, :1], at[:, 1:]
    a, b = CORNERS.T
    n = (1 + a * x) * (1 + b * y) / 4
    dx, dy = a * (1 + b * y) / 4, b * (1 + a * x) / 4
    if count == 4:
        return n, np.stack([dx, dy], -1)
    s = a * x + b * y - 1
    dx, dy = dx * s + n * a, dy * s + n * b
    n = n * s
    a, b = MIDDLES.T
    along_x = a == 0
    m = np.where(along_x, (1 - x**2) * (1 + b * y), (1 - y**2) * (1 + a * x)) / 2
    mx = np.where(along_x, -2 * x * (1 + b * y), (1 - y**2) * a) / 2
    my = np.where(along_x, (1 - x**2) * b, -2 * y * (1 + a * x)) / 2
    return np.c_[n, m], np.stack([np.c_[dx, mx], np.c_[dy, my]], -1)


class Located:
    """Points in a mesh: the element and natural coordinates of each, or -1 outside."""

    def __init__(self, mesh: Mesh, points: np.ndarray, slack: float = 1e-6):
        self.mesh, self.points = mesh, points
        corners = mesh.nodes[mesh.elements[:, :4]]
        tree = cKDTree(corners.mean(1))
        self.element = np.full(len(points), -1)
        self.at = np.zeros((len(points), 2))
        nearest = min(16, len(corners))
        candidates = tree.query(points, k=nearest)[1].reshape(len(points), nearest)
        for k in range(nearest):
            open_ = np.flatnonzero(self.element < 0)
            element = candidates[open_, k]
            at = self._natural(mesh, element, points[open_])
            inside = (np.abs(at) <= 1 + slack).all(1)
            self.element[open_[inside]] = element[inside]
            self.at[open_[inside]] = at[inside]
        self.inside = self.element >= 0

    @staticmethod
    def _natural(mesh: Mesh, element, points):
        nodes = mesh.nodes[mesh.elements[element]]
        at = np.zeros((len(points), 2))
        for _ in range(20):
            n, d = shape_functions(at, nodes.shape[1])
            miss = points - np.einsum("pn,pni->pi", n, nodes)
            jacobian = np.einsum("pnj,pni->pij", d, nodes)
            singular = np.abs(np.linalg.det(jacobian)) < 1e-14
            jacobian[singular] = np.eye(2)
            step = np.linalg.solve(jacobian, miss[..., None])[..., 0]
            at = np.clip(at + step, -3, 3)
            if np.abs(step).max(initial=0) < 1e-12:
                break
        return at

    def displacement(self, nodal: np.ndarray) -> np.ndarray:
        """From (..., nodes, 2) to (..., points inside, 2)."""
        element = self.element[self.inside]
        n, _ = shape_functions(self.at[self.inside], self.mesh.elements.shape[1])
        return np.einsum(
            "pn,...pni->...pi", n, nodal[..., self.mesh.elements[element], :]
        )

    def gradient(self, nodal: np.ndarray) -> np.ndarray:
        """`du_i / dX_j` as (..., points inside, 2, 2), of the element which has the point."""
        nodes = self.mesh.elements[self.element[self.inside]]
        _, d = shape_functions(self.at[self.inside], nodes.shape[1])
        jacobian = np.einsum("pnj,pni->pij", d, self.mesh.nodes[nodes])
        d = np.einsum("pnk,pkj->pnj", d, np.linalg.inv(jacobian))
        return np.einsum("pnj,...pni->...pij", d, nodal[..., nodes, :])

    def interpolated_from_centroids(self, nodal: np.ndarray) -> np.ndarray:
        """As `gradient`, but linear between the values at the centroids of the elements,
        like `griddata` in MATLAB. This smooths over about one element."""
        elements = self.mesh.elements
        nodes = self.mesh.nodes[elements]
        n, d = shape_functions(np.zeros((1, 2)), elements.shape[1])
        jacobian = np.einsum("nj,eni->eij", d[0], nodes)
        d = np.einsum("nk,ekj->enj", d[0], np.linalg.inv(jacobian))
        values = np.einsum("enj,...eni->...eij", d, nodal[..., elements, :])
        centroids = np.einsum("n,eni->ei", n[0], nodes)
        at_first = np.moveaxis(values, -3, 0)
        between = LinearNDInterpolator(centroids, at_first)(self.points[self.inside])
        # Points outside the hull of the centroids, at the ends of the sheet.
        missing = np.flatnonzero(np.isnan(between).reshape(len(between), -1).any(1))
        between[missing] = at_first[self.element[self.inside][missing]]
        return np.moveaxis(between, 0, -3)

    def from_integration_points(self, values: np.ndarray) -> np.ndarray:
        """From (..., elements, 4, components): bilinear through the 2 x 2 points, also
        beyond them, within the element of each point."""
        # CalculiX orders the points along x first, then y.
        n, _ = shape_functions(self.at[self.inside] * np.sqrt(3), 4)
        at_points = values[..., self.element[self.inside], :, :]
        return np.einsum("pn,...pnc->...pc", n[:, [0, 1, 3, 2]], at_points)


def write_grid(path: Path, values: np.ndarray) -> None:
    """CSV with empty cells for NaN, to 1e-9 mm or relative 1e-10."""
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = (",".join("" if np.isnan(v) else f"{v:.10g}" for v in row) for row in values)
    path.write_text("\n".join(rows) + "\n")
