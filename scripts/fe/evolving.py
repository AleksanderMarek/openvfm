"""Yld2000-2D whose shape changes with plastic work, from Python only.

`EvolvingYld2000` is the material for `solve` in `fe.py`, by `umat_evolving.f`: CCX must be
built with it. The rest is a second, separate calculation in plane stress to check it with, and
to turn measured stress ratios and r-values into alphas: only for the exponent 6, where seq^6 is
a polynomial in stress.

Seq is homogeneous of degree one in stress and the flow is associated, so the plastic work of a
strain increment is s : dep = seq dp = Y(p) dp for any stress state and any change of the alphas.
Plastic work is therefore a function of the equivalent plastic strain p alone, and "at equal
plastic work" means "at equal p".
"""

from dataclasses import dataclass
from typing import ClassVar

import numpy as np
from fe import Ludwik, UserMaterial
from scipy.interpolate import CubicHermiteSpline, pchip_interpolate
from scipy.optimize import least_squares


@dataclass
class EvolvingYld2000:
    """`alphas` (knots, 8) at the equivalent plastic strains `strains`: between them cubic in
    ln p without overshoot, outside constant. y0 + k ep^n is the flow curve of the equivalent
    stress. `angle`, `s13` and `s23` as in `Hill` of `fe.py`."""

    e: float
    nu: float
    y0: float
    k: float
    n: float
    strains: list[float]
    alphas: list[list[float]]
    angle: float
    exponent: float = 6.0
    s13: float | None = None
    s23: float | None = None

    name: ClassVar[str] = "ABAQUSNL_EVOLVING"
    # What the UMAT writes to the log.
    SIGN: ClassVar[str] = "vfm umat_evolving"

    def __post_init__(self):
        self.s13 = self.s13 or self.y0 / np.sqrt(3)
        self.s23 = self.s23 or self.y0 / np.sqrt(3)
        Ludwik(self.e, self.nu, self.y0, self.k, self.n)
        p, a = np.array(self.strains, float), np.array(self.alphas, float)
        if len(p) < 2 or p[0] <= 0 or (np.diff(p) <= 0).any():
            raise ValueError("needs two or more rising plastic strains above 0")
        if a.shape != (len(p), 8) or a.min() <= 0:
            raise ValueError("needs eight positive alphas at each plastic strain")
        if self.exponent < 2 or min(self.s13, self.s23) <= 0:
            raise ValueError("the exponent must be at least 2, yield stresses positive")

    def slopes(self) -> np.ndarray:
        """d alpha / d ln p at the knots: monotone between them, and 0 at both ends, where
        the alphas become constant."""
        x = np.log(self.strains)
        out = pchip_interpolate(x, self.alphas, x, der=1)
        out[[0, -1]] = 0
        return out

    def constants(self) -> list[float]:
        head = [self.e, self.nu, self.y0, self.k, self.n, self.exponent]
        head += [self.s13, self.s23, self.angle, len(self.strains)]
        return [*head, *self.strains, *np.ravel(self.alphas), *np.ravel(self.slopes())]

    def cards(self) -> str:
        return UserMaterial(self.name, self.constants(), 1).cards()

    def at(self, p, derivative: int = 0) -> np.ndarray:
        """Alphas at p, (..., 8), or their derivative by p."""
        p = np.asarray(p, float)
        x = np.log(self.strains)
        inside = np.clip(p, self.strains[0], self.strains[-1])
        spline = CubicHermiteSpline(x, np.array(self.alphas), self.slopes())
        if derivative:
            return spline(np.log(inside), 1) / inside[..., None]
        return spline(np.log(inside))

    def flow_stress(self, p):
        return self.y0 + self.k * np.asarray(p) ** self.n

    def slope(self, p):
        return self.k * self.n * np.asarray(p) ** (self.n - 1)

    def work(self, p):
        """Plastic work per volume, MPa."""
        p = np.asarray(p)
        return self.y0 * p + self.k * p ** (self.n + 1) / (self.n + 1)


# ------------------------------------------------------------- the criterion, exponent 6


def _tensors(alphas, s):
    """X' and X'' as (mean, half the difference, shear)."""
    a1, a2, a3, a4, a5, a6, a7, a8 = np.moveaxis(alphas, -1, 0)
    x, y, z = np.moveaxis(s, -1, 0)
    first = a1 * (2 * x - y) / 3, a2 * (2 * y - x) / 3, a7 * z
    # Deviator (d1, d2) through the two halves of L''.
    second = (
        ((-2 * a3 + 2 * a4 + 8 * a5 - 2 * a6) * x + (a3 - 4 * a4 - 4 * a5 + 4 * a6) * y) / 9,
        ((4 * a3 - 4 * a4 - 4 * a5 + a6) * x + (-2 * a3 + 8 * a4 + 2 * a5 - 2 * a6) * y) / 9,
        a8 * z,
    )
    return first, second


def equivalent(alphas, s) -> np.ndarray:
    """Seq of stresses (..., 3): s11, s22, s12 in material axes. With mean m and radius r of
    each tensor, 2 seq^6 = (2 r')^6 + (3 m'' - r'')^6 + (3 m'' + r'')^6. All powers of r are
    even, so this is a polynomial in stress and needs no principal values."""
    return _sixth(np.asarray(alphas), np.asarray(s)) ** (1 / 6)


def _sixth(alphas, s):
    (a, b, c), (d, e, f) = _tensors(alphas, s)
    r1 = (a - b) ** 2 / 4 + c**2
    r2 = (d - e) ** 2 / 4 + f**2
    m2 = 9 * (d + e) ** 2 / 4
    return 32 * r1**3 + m2**3 + 15 * m2**2 * r2 + 15 * m2 * r2**2 + r2**3


def normal(alphas, s) -> np.ndarray:
    """Gradient of seq, by complex steps: strain rates 11, 22 and engineering 12."""
    s = np.asarray(s)
    out = np.empty(np.broadcast_shapes(s.shape, np.shape(alphas)[:-1] + (3,)))
    for i in range(3):
        step = np.zeros(3, complex)
        step[i] = 1e-30j
        out[..., i] = _sixth(np.asarray(alphas), s + step).imag / 1e-30
    return out / (6 * equivalent(alphas, s)[..., None] ** 5)


def tension(degrees) -> np.ndarray:
    a = np.radians(degrees)
    return np.stack([np.cos(a) ** 2, np.sin(a) ** 2, np.sin(a) * np.cos(a)], -1)


def stress_ratio(alphas, degrees) -> np.ndarray:
    """Yield stress in tension over the flow stress."""
    return 1 / equivalent(alphas, tension(degrees))


def r_value(alphas, degrees) -> np.ndarray:
    a, n = np.radians(degrees), normal(alphas, tension(degrees))
    s, c = np.sin(a), np.cos(a)
    width = s * s * n[..., 0] + c * c * n[..., 1] - s * c * n[..., 2]
    return -width / (n[..., 0] + n[..., 1])


def biaxial(alphas) -> tuple[np.ndarray, np.ndarray]:
    """Equibiaxial yield stress over the flow stress, and strain rate 22 over 11."""
    n = normal(alphas, np.array([1.0, 1.0, 0.0]))
    return 1 / equivalent(alphas, np.array([1.0, 1.0, 0.0])), n[..., 1] / n[..., 0]


def properties(alphas) -> np.ndarray:
    """Stress ratios at 0, 45, 90 degrees and equibiaxial, r at 0, 45, 90, strain ratio."""
    sb, rb = biaxial(alphas)
    ratios = [stress_ratio(alphas, a) for a in (0, 45, 90)]
    return np.stack([*ratios, sb, *(r_value(alphas, a) for a in (0, 45, 90)), rb], -1)


def alphas_from(target, start=(1.0,) * 8) -> np.ndarray:
    """The alphas with these `properties`."""
    fit = least_squares(
        lambda a: properties(a) - target, start, xtol=1e-15, ftol=1e-15, gtol=1e-15
    )
    if abs(fit.fun).max() > 1e-9:
        raise ValueError(f"no alphas for {target}: missed by {abs(fit.fun).max():.1e}")
    return fit.x


def least_curvature(alphas, count: int = 40) -> float:
    """Smallest eigenvalue of the second derivatives of seq^2 / 2 over directions of stress,
    over the largest one. Negative means not convex. By differences of `normal`."""
    theta, phi = np.meshgrid(
        (np.arange(count) + 0.5) / count * np.pi, np.arange(2 * count) / count * np.pi
    )
    s = np.stack(
        [np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)], -1
    ).reshape(-1, 3)
    half = lambda s: equivalent(alphas, s)[:, None] * normal(alphas, s)
    h = np.stack([(half(s + d) - half(s - d)) / 2e-5 for d in 1e-5 * np.eye(3)], -1)
    values = np.linalg.eigvalsh((h + np.swapaxes(h, 1, 2)) / 2)
    return float(values.min() / values.max())


# ------------------------------------------------------------------------ stress update


def update(material: EvolvingYld2000, stress, p, increment) -> tuple[np.ndarray, np.ndarray]:
    """Plane stress, backward Euler: stress (points, 3) and p (points,) after a strain
    increment (points, 3) with engineering shear, all in material axes. Newton on the three
    stresses and dp together, unlike the UMAT."""
    e, nu = material.e, material.nu
    c = e / (1 - nu**2) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
    inverse, shear = np.linalg.inv(c), e / (2 * (1 + nu))
    trial = stress + increment @ c
    out, after = trial.copy(), p.copy()
    f = equivalent(material.at(p), trial)
    flows = np.flatnonzero(f > material.flow_stress(p))
    if not len(flows):
        return out, after
    trial, p0 = trial[flows], p[flows]
    x = f[flows] - material.flow_stress(p0)
    dp = x / (3 * shear)
    s = trial * (material.flow_stress(p0) / f[flows])[:, None]

    def residual(s, dp):
        a = material.at(p0 + dp)
        first = (s - trial) @ inverse + dp[:, None] * normal(a, s)
        return np.c_[first, (equivalent(a, s) - material.flow_stress(p0 + dp)) / e]

    # Columns: stress in units of 1 MPa, dp in units of 1e-3.
    for _ in range(100):
        r = residual(s, dp)
        jacobian = np.empty((len(s), 4, 4))
        for i in range(3):
            step = np.zeros(3)
            step[i] = 1e-4
            jacobian[:, :, i] = (residual(s + step, dp) - residual(s - step, dp)) / 2e-4
        h = 1e-5 * dp
        jacobian[:, :, 3] = (residual(s, dp + h) - residual(s, dp - h)) / (2 * h)[:, None]
        jacobian[:, :, 3] *= 1e-3
        change = -np.linalg.solve(jacobian, r[..., None])[..., 0]
        size = np.abs(change[:, :3]).max(1)
        change *= np.minimum(1, 50 / np.maximum(size, 1e-30))[:, None]
        s = s + change[:, :3]
        dp = np.maximum(dp + 1e-3 * change[:, 3], 0.1 * dp)
        if size.max() < 1e-7:
            break
    else:
        raise RuntimeError(f"stress update: {np.sum(size >= 1e-7)} points left")
    out[flows], after[flows] = s, p0 + dp
    return out, after


def integrate(material: EvolvingYld2000, f, substeps: int = 4):
    """Cauchy stress (steps, points, 3) in x, y and p (steps, points) of deformation
    gradients (steps, points, 2, 2), F linear between load steps as in CalculiX. The material
    axes turn with R of F = R U, and the strain is ln U."""
    steps, count = f.shape[:2]
    a = np.radians(material.angle)
    c, s = np.cos(a), np.sin(a)
    axes = np.array([[c, s], [-s, c]])
    stress, p, old = np.zeros((count, 3)), np.zeros(count), np.zeros((count, 2, 2))
    before = np.broadcast_to(np.eye(2), f.shape[1:])
    stresses, strains = np.empty((steps, count, 3)), np.empty((steps, count))
    for t in range(steps):
        for k in range(1, substeps + 1):
            now = before + (f[t] - before) * k / substeps
            values, vectors = np.linalg.eigh(np.swapaxes(now, 1, 2) @ now)
            back = np.swapaxes(vectors, 1, 2)
            log_u = vectors @ (0.5 * np.log(values)[..., None] * back)
            r = now @ vectors @ (values[..., None] ** -0.5 * back)
            d = axes @ (log_u - old) @ axes.T
            increment = np.stack([d[:, 0, 0], d[:, 1, 1], 2 * d[:, 0, 1]], -1)
            stress, p = update(material, stress, p, increment)
            old = log_u
        before = f[t]
        s = stress[:, [0, 2, 2, 1]].reshape(-1, 2, 2)
        s = r @ axes.T @ s @ axes @ np.swapaxes(r, 1, 2)
        stresses[t] = np.stack([s[:, 0, 0], s[:, 1, 1], s[:, 0, 1]], -1)
        strains[t] = p
    return stresses, strains
