"""Calculations of the demonstrator which use neither the Rust code nor CalculiX: the exact
strain at given points, equilibrium of sections, a second stress update, a plain strip and
flow curves."""

import json
from pathlib import Path

import numpy as np
from fe import Located, Mesh


def read_grid(path: Path) -> np.ndarray:
    return np.genfromtxt(path, delimiter=",")


def read_series(folder: Path, names: tuple[str, ...]) -> np.ndarray:
    """(steps, components, rows, columns) of `<folder>/<name>/<step>.csv`."""
    steps = len(list((folder / names[0]).glob("*.csv")))
    return np.array(
        [[read_grid(folder / n / f"{t}.csv") for n in names] for t in range(steps)]
    )


# --- The law -----------------------------------------------------------------------------


def yield_stress(params, p):
    y0, k, n = params
    return y0 + k * np.asarray(p, float) ** n


def curve_change(params, reference, range_) -> tuple[np.ndarray, np.ndarray]:
    """Plastic strains over the range, and the relative difference in % there."""
    p = np.linspace(*range_, 400)
    return p, 100 * (yield_stress(params, p) / yield_stress(reference, p) - 1)


def curve_error(params, reference, range_) -> float:
    """RMS of the relative difference in %: the definition in the README of the dataset."""
    return float(np.sqrt(np.mean(curve_change(params, reference, range_)[1] ** 2)))


def largest(params, reference, range_) -> float:
    return float(np.abs(curve_change(params, reference, range_)[1]).max())


# --- FE ----------------------------------------------------------------------------------


class Model:
    """The FE model file: mesh, displacements of the nodes and force at every load step."""

    def __init__(self, path: Path, every: int = 1):
        with np.load(path, allow_pickle=False) as file:
            names = "nodes", "elements", "bottom", "top", "fixed"
            self.mesh = Mesh(*(file[name] for name in names))
            self.displacements = file["displacements"][every - 1 :: every]
            self.force = file["force"][every - 1 :: every]
            self.sheet = json.loads(str(file["sheet"]))

    @property
    def pull(self) -> np.ndarray:
        """Displacement of the moving grip at every load step, mm."""
        return self.displacements[:, self.mesh.top, 1].mean(1)

    def gradient(self, x: np.ndarray, y: np.ndarray, steps=slice(None)) -> np.ndarray:
        """F at points of a grid, NaN outside: (steps, 2, 2, rows, columns)."""
        valid = np.isfinite(x)
        located = Located(self.mesh, np.stack([x[valid], y[valid]], 1))
        if not located.inside.all():
            raise SystemExit("points of the grid lie outside the FE model")
        f = np.eye(2) + located.gradient(self.displacements[steps])
        out = np.full((len(f), 2, 2, *x.shape), np.nan)
        out[..., valid] = np.moveaxis(f, 1, -1)
        return out


def log_strain(f: np.ndarray) -> np.ndarray:
    """ln V, components 11, 22, 12 as (steps, 3, rows, columns), from F as (steps, 2, 2,
    rows, columns) with NaN outside the specimen."""
    valid = np.isfinite(f).all((0, 1, 2))
    turn, log = polar(np.moveaxis(f[..., valid], -1, 1))
    found = turn @ log @ np.swapaxes(turn, -1, -2)
    out = np.full((len(f), 3, *valid.shape), np.nan)
    for k, (i, j) in enumerate(((0, 0), (1, 1), (0, 1))):
        out[:, k, valid] = found[..., i, j]
    return out


def strip_data(s: dict, folder: Path) -> None:
    """The same strip as prepared strain for the solver, all by hand: homogeneous uniaxial
    tension on a grid of 12 x 12 points."""
    e, nu = s["elastic"]["youngs_modulus"], s["elastic"]["poisson_ratio"]
    params = [s["truth"][name] for name in ("y0", "k", "n")]
    # Elastic steps, then plastic strain up to 0.2.
    plastic = np.r_[0, 0, 0.2 * np.linspace(0.02, 1, 48) ** 1.5]
    stress = np.where(plastic > 0, yield_stress(params, plastic), params[0])
    stress[:2] *= 0.4, 0.8
    along, across = stress / e + plastic, -nu * stress / e - plastic / 2
    count, pitch = 12, 0.2
    x, y = np.meshgrid(*[(np.arange(count) + 0.5) * pitch] * 2)
    thickness = s["specimen"]["thickness"]

    def write(name: str, values) -> None:
        path = folder / name
        path.parent.mkdir(parents=True, exist_ok=True)
        np.savetxt(path, np.broadcast_to(values, x.shape), delimiter=",", fmt="%.17g")

    write("X.csv", x)
    write("Y.csv", y)
    write("area.csv", pitch**2 * thickness)
    force = stress * count * pitch * thickness * np.exp(2 * across)
    np.savetxt(folder / "FGlob.csv", force, fmt="%.17g")
    for t, (a, b) in enumerate(zip(along, across)):
        for name, value in (("c11", b), ("c22", a), ("c12", 0)):
            write(f"strain/{name}/{t}.csv", value)
        for name, value in (
            ("c11", np.exp(b)),
            ("c22", np.exp(a)),
            ("c12", 0),
            ("c21", 0),
        ):
            write(f"F/{name}/{t}.csv", value)


def outline(
    cuts: list[str], width: float, y: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Left and right edge of the specimen at heights `y`, for notches with axes along x
    and y at its two sides."""
    left, right = np.full(len(y), -width / 2), np.full(len(y), width / 2)
    for cut in cuts:
        values = [float(v) for v in cut.split(",")]
        x0, y0, rx, ry = values if len(values) == 4 else [*values, values[2]]
        if abs(x0) + rx <= width / 2:
            raise SystemExit(
                "the demonstrator knows notches at the sides only, no holes"
            )
        reach = rx * np.sqrt(np.clip(1 - ((y - y0) / ry) ** 2, 0, None))
        inside = np.abs(y - y0) < ry
        if x0 < 0:
            left = np.where(inside, np.maximum(left, x0 + reach), left)
        else:
            right = np.where(inside, np.minimum(right, x0 - reach), right)
    return left, right


def section_forces(
    s: dict, x: np.ndarray, y: np.ndarray, f: np.ndarray, stress: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Height and force in N of every row of the grid, from FE stress (s11, s22, s12 in
    fixed axes) and the deformation gradient (F11, F12, F21, F22) of one load step."""
    e, nu = s["elastic"]["youngs_modulus"], s["elastic"]["poisson_ratio"]
    f11, f12, f21, f22 = f
    s11, s22, s12 = stress
    volume = np.exp((1 - 2 * nu) / e * (s11 + s22))
    # P22 = J (s21 (F^-1)21 + s22 (F^-1)22), the force along y on the undeformed section.
    p22 = volume * (-s12 * f21 + s22 * f11) / (f11 * f22 - f12 * f21)
    heights = np.nanmean(y, 1)
    left, right = outline(s["specimen"]["cuts"], s["specimen"]["width"], heights)
    forces = []
    for row in range(len(heights)):
        ok = np.isfinite(p22[row])
        at = np.r_[left[row], x[row][ok], right[row]]
        # Constant from the last point to the true edge.
        values = np.r_[p22[row][ok][0], p22[row][ok], p22[row][ok][-1]]
        forces.append(np.trapezoid(values, at) * s["specimen"]["thickness"])
    return heights, np.array(forces)


# --- A second stress update --------------------------------------------------------------


def polar(f: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """R and ln U of F = R U, for arrays (..., 2, 2)."""
    values, vectors = np.linalg.eigh(np.swapaxes(f, -1, -2) @ f)
    root = np.einsum("...ik,...k,...jk->...ij", vectors, values**-0.5, vectors)
    log = np.einsum("...ik,...k,...jk->...ij", vectors, 0.5 * np.log(values), vectors)
    return f @ root, log


def reconstruct(
    s: dict, params, f: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Cauchy stress in the material frame (steps, 3, points), plastic strain (steps,
    points), and P22 (steps, points), from F (steps, points, 2, 2). Radial return in plane
    stress, solved by bisection: slow, but simple enough to check by reading."""
    e, nu = s["elastic"]["youngs_modulus"], s["elastic"]["poisson_ratio"]
    rotation, log = polar(f)
    strain = np.stack([log[..., 0, 0], log[..., 1, 1], log[..., 0, 1]], 1)
    shear = e / (2 * (1 + nu))
    stress, plastic = np.zeros((3, strain.shape[2])), np.zeros(strain.shape[2])
    before = np.zeros_like(stress)
    all_stress, all_plastic = [], []
    for now in strain:
        d11, d22, d12 = now - before
        before = now
        c = e / (1 - nu**2)
        t11 = stress[0] + c * (d11 + nu * d22)
        t22 = stress[1] + c * (d22 + nu * d11)
        t12 = stress[2] + 2 * shear * d12
        plus, minus = t11 + t22, t22 - t11

        def equivalent(x, plus=plus, minus=minus, t12=t12):
            """Von Mises stress after a return by the plastic multiplier x."""
            a = plus / (1 + e / (3 * (1 - nu)) * x)
            b, t = minus / (1 + 2 * shear * x), t12 / (1 + 2 * shear * x)
            return np.sqrt(a**2 / 4 + 0.75 * b**2 + 3 * t**2), a, b, t

        # The plastic strain grows by 2/3 x times the equivalent stress.
        low, high = np.zeros_like(plastic), np.full_like(plastic, 0.01)
        yields = equivalent(low)[0] > yield_stress(params, plastic)
        for _ in range(60):
            middle = 0.5 * (low + high)
            q = equivalent(middle)[0]
            up = q > yield_stress(params, plastic + 2 / 3 * middle * q)
            low, high = np.where(up, middle, low), np.where(up, high, middle)
        x = np.where(yields, 0.5 * (low + high), 0.0)
        q, a, b, t = equivalent(x)
        plastic = plastic + 2 / 3 * x * q
        stress = np.stack([(a - b) / 2, (a + b) / 2, t])
        all_stress.append(stress)
        all_plastic.append(plastic)
    all_stress = np.array(all_stress)

    tensor = all_stress[:, [0, 2, 2, 1]].transpose(0, 2, 1).reshape(f.shape)
    volume = np.exp((1 - 2 * nu) / e * (all_stress[:, 0] + all_stress[:, 1]))
    fixed = rotation @ tensor @ np.swapaxes(rotation, -1, -2)
    first_piola = fixed @ np.swapaxes(np.linalg.inv(f), -1, -2)
    return all_stress, np.array(all_plastic), volume * first_piola[..., 1, 1]


def on_specimen(image_mask: np.ndarray, subset: int = 21) -> np.ndarray:
    """Part of the square subset around every pixel which lies on the specimen."""
    from scipy.ndimage import uniform_filter

    return uniform_filter(image_mask.astype(float), subset, mode="constant")
