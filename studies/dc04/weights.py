"""How much each point and load step counts in the cost of a deep-notched DC04 test.

    cargo build --release --example dc04_yld2000
    uv run --project scripts/fe --with matplotlib studies/dc04/weights.py [TEST] [OUTPUT.npz]

A residual is a sum over the points, r = sum(P : G*) area - external work, with G* a scaled
sensitivity-based virtual field, one for each parameter. The fit moves a parameter by what it
does to the residuals, so the pull of a point is |dP : G*| area: dP is the change of its stress
with the parameter, and G* the field of the same parameter. Points which are still elastic have
none. The pulls of each parameter are divided by their sum over points and load steps, then the
ten parameters count the same. Stress and fields are those of the fit to the notched tests, the
bulge test and the flow curve at 0 degrees.
"""

import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [
    str(ROOT / p) for p in ("studies/dc04", "scripts/fe", "scripts/overview")
]

import evolving  # noqa: E402
import lean  # noqa: E402
import polar  # noqa: E402
from scipy.ndimage import convolve  # noqa: E402

LAW = (164.0, 459.0, 0.43)
NAMES = ["Y0", "K", "n", *(f"a{i}" for i in range(2, 9))]
SIDE = {"DN-45-3": 1, "DN-30-2": 1, "DN-60-2": 1}  # as `TESTS` in yld2000.rs


def gradients(folder: Path):
    """F (steps, points, 2, 2) by the plane fit of the solver, its grid and mask."""
    x, y = lean.read(folder / "X.csv"), lean.read(folder / "Y.csv")
    keep = np.ix_(np.isfinite(x).any(1), np.isfinite(x).any(0))
    whole = np.isfinite(x)
    x, y = x[keep], y[keep]
    ok, r = np.isfinite(x), np.arange(-8, 9)
    window = np.exp(-0.5 * (r[:, None] ** 2 + r**2) / 2.65**2)

    def total(v):
        return convolve(np.where(ok, v, 0.0), window, mode="constant")

    one = total(np.ones_like(x))
    mx, my = total(x) / one, total(y) / one
    xx, yy = total(x * x) / one - mx**2, total(y * y) / one - my**2
    xy = total(x * y) / one - mx * my
    det = xx * yy - xy**2
    steps = len(np.loadtxt(folder / "FGlob.csv"))
    f = np.tile(np.eye(2), (steps, ok.sum(), 1, 1))
    for t in range(steps):
        for i, c in enumerate(("Ux", "Uy")):
            u = np.where(ok, lean.read(folder / c / f"{t}.csv")[keep], 0)
            m = total(u) / one
            ux, uy = total(u * x) / one - m * mx, total(u * y) / one - m * my
            f[t, :, i, 0] += ((ux * yy - uy * xy) / det)[ok]
            f[t, :, i, 1] += ((uy * xx - ux * xy) / det)[ok]
    return f, x, y, ok, whole


def virtual_fields(test: str, alphas, steps: int, whole) -> np.ndarray:
    """(field, step, point, 2, 2)"""
    values = ",".join(f"{v:.10g}" for v in (*LAW, *alphas[1:]))
    program = ROOT / "target/release/examples/dc04_yld2000"
    with tempfile.NamedTemporaryFile() as file:
        subprocess.run([program, "fields", "real", test, values, file.name], check=True)
        g = np.fromfile(file.name, "<f4").astype(float)
    g = g.reshape(len(NAMES), steps, 4, -1)
    size = g.shape[-1]
    for mask in (whole.ravel(), whole[np.ix_(whole.any(1), whole.any(0))].ravel()):
        if len(mask) == size:
            return np.moveaxis(g[..., mask], 2, -1).reshape(len(NAMES), steps, -1, 2, 2)
    raise SystemExit(f"{size} points in the fields, {whole.size} in the data")


def solve(values, f, angle):
    """First Piola-Kirchhoff stress and Cauchy stress (steps, points, 2, 2), plastic strain."""
    y0, k, n = values[:3]
    alphas = polar.eight(list(values[3:]))
    material = evolving.EvolvingYld2000(
        e=2e5,
        nu=0.3,
        y0=y0,
        k=k,
        n=n,
        strains=[0.01, 0.1],
        alphas=[alphas] * 2,
        angle=angle,
    )
    s, p = evolving.integrate(material, f, 1)
    # Of a sheet with constant volume: P = s F2^-T, F2 the part in the plane.
    sigma = s[..., [0, 2, 2, 1]].reshape(*s.shape[:2], 2, 2)
    return sigma @ np.swapaxes(np.linalg.inv(f), -1, -2), sigma, p


def pulls(test: str) -> dict[str, np.ndarray]:
    folder = ROOT / "data/dc04_dic" / test
    f, x, y, ok, whole = gradients(folder)
    values = np.array([*LAW, *polar.bulged("real-bulgelaw-half-set1.csv")[4:]])
    angle = SIDE[test] * (90 - float(test[3:5]))
    changed = [values * np.where(np.arange(10) == i, 1.001, 1) for i in range(10)]
    with ProcessPoolExecutor(6) as pool:
        jobs = [pool.submit(solve, v, f, angle) for v in (values, *changed)]
        (first, sigma, p), *others = [job.result() for job in jobs]
    pixel = np.nanmedian(np.diff(x, axis=1)), np.nanmedian(np.diff(y, axis=0))
    area = abs(pixel[0] * pixel[1]) * 1.5
    # The solver leaves out a few points in the corners, where its plane fit has too few.
    g = np.nan_to_num(
        virtual_fields(test, polar.eight(list(values[3:])), len(f), whole)
    )
    internal = np.einsum("tpij,ftpij->ft", first, g) * area
    pull = [
        np.einsum("tpij,tpij->tp", o[0] - first, field) for o, field in zip(others, g)
    ]
    pull = np.abs(pull)
    pull /= pull.sum((1, 2), keepdims=True)
    # Check: the external work is the force times the difference of the virtual displacement
    # over the height, the integral of G22 along the columns without a notch.
    g22 = np.full((*g.shape[:2], *x.shape), np.nan)
    g22[..., ok] = g[..., 1, 1]
    lift = g22[..., ok.all(0)].sum(2).mean(-1) * pixel[1]
    force = np.loadtxt(folder / "FGlob.csv").reshape(len(f), -1)[:, -1]
    external = lift * force
    misfit = np.sqrt(((external - internal) ** 2).mean(1) / (external**2).mean(1))
    co, si = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    axes = np.array([[co, si], [-si, co]])
    y0, k, n = LAW
    m = axes @ sigma @ axes.T / (y0 + k * p**n)[..., None, None]
    work = y0 * p + k * p ** (n + 1) / (n + 1)
    return {
        "x": x, "y": y, "ok": ok, "pull": pull, "work": work, "misfit": misfit,
        "state": (m[..., 0, 0] + m[..., 1, 1]) / 2,
    }  # fmt: skip


def report(d: dict[str, np.ndarray]) -> None:
    print("internal against external work, RMS:", d["misfit"].round(3))
    weight, work, last = d["pull"].mean(0), d["work"], d["work"][-1]
    print(
        "work, MPa | points, weight by work at the end | weight by work at that moment"
    )
    for low, high in ((0, 2), (2, 5), (5, 10), (10, 20), (20, 30), (30, 50)):
        end, now = (last >= low) & (last < high), (work >= low) & (work < high)
        row = end.mean(), weight.sum(0)[end].sum(), weight[now].sum()
        print(f"{low:3}-{high:2} | " + " ".join(f"{100 * v:5.1f}%" for v in row))
    print(
        "parameter | weight of points which end above 20 MPa | of moments above 10 MPa"
    )
    for name, v in zip(NAMES, d["pull"]):
        print(
            f"{name:3} | {100 * v.sum(0)[last > 20].sum():5.1f}% {100 * v[work > 10].sum():5.1f}%"
        )


if __name__ == "__main__":
    test = sys.argv[1] if len(sys.argv) > 1 else "DN-45-3"
    data = pulls(test)
    report(data)
    if len(sys.argv) > 2:
        np.savez(sys.argv[2], **data)
