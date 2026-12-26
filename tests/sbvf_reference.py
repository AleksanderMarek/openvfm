"""Independent version of the sensitivity-based virtual fields.

Written from reference/matlab (generateVirtualMesh.m, computeStressSensitivity.m,
sensitivityVFs.m, costFunction.m), to check the Rust code. It keeps the MATLAB
operations: dense strain-displacement matrix, pinv, point-in-element search.

    uv run --with numpy python tests/sbvf_reference.py small_field \
        tests/fixtures/sbvf_small_strain.csv small
    uv run --with numpy python tests/sbvf_reference.py small_field \
        tests/fixtures/sbvf_large_deformation.csv large
    uv run --with numpy python tests/sbvf_reference.py data/vfm_dataset_1.0/von_mises/exact \
        tests/fixtures/sbvf_public_large.csv large

`small_field` is the specimen of small_field.py, which needs no data; small strain is
ln V of its deformation gradient, and hardening is linear. The last command is for the
comparison on the whole public dataset in tests/public.rs, with Ludwik hardening.

With large deformation it departs from MATLAB on purpose, as the Rust code does: the
material frame turns with R of each step, J is exp((1 - 2 nu) / E tr(stress)), and P
is J stress F^-T instead of its transpose.

Rows of the output:
    singular,<largest>,<smallest kept>,<largest dropped>,<number kept>
    nodal,<kind>,<parameter>,<step>,<u1x>,<u1y>,<u2x>,...   (MATLAB node numbers)
    work,<kind>,<parameter>,<alpha>,<internal work at each step>
    edge,<kind>,<parameter>,<mean loaded-edge displacement at each step>
    field,<row>,<column>,<step>,<F11>,<F12>,<F21>,<F22>             (small_field only)
"""

import sys
from pathlib import Path

import numpy as np

import small_field

E, NU = 205000.0, 0.3
PARAMS = np.array([210.0, 1600.0])
DX = 0.15
ELEMENTS = (10, 10)
SCALING_FRACTION = 0.3
STEPS = (12, 49)


def von_mises(strain, y0, h, n_=1.0):
    """Stress history (point, component, step) by plane-stress radial return.

    The yield stress is y0 + h p^n_.
    """
    g = E / (2 * (1 + NU))
    d = E / (1 - NU**2) * np.array([[1, NU, 0], [NU, 1, 0], [0, 0, 1 - NU]])
    n, _, nt = strain.shape
    s, p, old = np.zeros((n, 3)), np.zeros(n), np.zeros((n, 3))
    out = np.zeros_like(strain)
    for t in range(nt):
        tr = s + (strain[:, :, t] - old) @ d.T
        old = strain[:, :, t]
        a1 = (tr[:, 0] + tr[:, 1]) ** 2 / 6
        a2 = (tr[:, 1] - tr[:, 0]) ** 2 / 2 + 2 * tr[:, 2] ** 2
        c1, c2 = E / (3 * (1 - NU)), 2 * g
        xi = lambda x: a1 / (1 + c1 * x) ** 2 + a2 / (1 + c2 * x) ** 2
        flow = lambda x: np.sqrt(1.5 * xi(x)) - y0 - h * (p + x * np.sqrt(2 / 3 * xi(x))) ** n_
        plastic = flow(np.zeros(n)) > 0
        # Bisection: slow, but nothing can go wrong.
        lo, hi = np.zeros(n), np.full(n, 1.0)
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            up = flow(mid) > 0
            lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
        x = np.where(plastic, 0.5 * (lo + hi), 0.0)
        sum_, dif = (tr[:, 0] + tr[:, 1]) / (1 + c1 * x), (tr[:, 1] - tr[:, 0]) / (1 + c2 * x)
        p = p + x * np.sqrt(2 / 3 * xi(x))
        s = np.stack([(sum_ - dif) / 2, (sum_ + dif) / 2, tr[:, 2] / (1 + c2 * x)], 1)
        out[:, :, t] = s
    return out


def polar(f):
    """R and ln U of F = R U, for arrays (..., 2, 2)."""
    values, vectors = np.linalg.eigh(np.swapaxes(f, -1, -2) @ f)
    function = lambda v: np.einsum("...ik,...k,...jk->...ij", vectors, v, vectors)
    return f @ function(values**-0.5), function(0.5 * np.log(values))


def first_piola(stress, f, r):
    """[P11, P22, P12, P21] (point, component, step) from material-frame stress."""
    s = stress[:, [0, 2, 2, 1]].transpose(0, 2, 1).reshape(*f.shape)
    j = np.exp((1 - 2 * NU) / E * (stress[:, 0] + stress[:, 1]))
    p = r @ s @ np.swapaxes(r, -1, -2) @ np.swapaxes(np.linalg.inv(f), -1, -2)
    return np.stack([p[..., 0, 0], p[..., 1, 1], p[..., 0, 1], p[..., 1, 0]], 1) * j[:, None]


def cell_corners(c, axis):
    """Corner lines of the data cells; computeMeshGrids.m on a regular grid.

    Rows or columns without data are extrapolated linearly, as there.
    """
    with np.errstate(all="ignore"):
        line = np.array([np.nan if np.isnan(v).all() else np.nanmean(v)
                         for v in np.moveaxis(c, axis, 0)])
    i = np.arange(len(line))
    ok = np.isfinite(line)
    slope, origin = np.polyfit(i[ok], line[ok], 1)
    line = np.where(ok, line, origin + slope * i)
    middle = (line[1:] + line[:-1]) / 2
    pitch = np.diff(line)
    return np.concatenate([[line[0] - pitch[0] / 2], middle, [line[-1] + pitch[-1] / 2]])


def seed(corners, n):
    nodes = np.linspace(corners[0], corners[-1], n + 1)
    inner = corners[1:-1]
    for i in range(1, n):
        # The first of the nearest corners, as MATLAB's min. Half-way between two of
        # them, rounded coordinates would decide, so allow 1% of a cell.
        distance = np.abs(inner - nodes[i])
        nodes[i] = inner[np.argmax(distance <= distance.min() + 0.01 * abs(np.diff(corners).mean()))]
    return nodes


def load(folder, large):
    """X, Y, area and force, and F or strain as (component, step, row, column)."""
    read = lambda name: np.genfromtxt(folder / name, delimiter=",")
    x, y, area, force = (read(f"{n}.csv") for n in ("X", "Y", "area", "FGlob"))
    names = [f"F/{c}" for c in ("c11", "c12", "c21", "c22")] if large else \
        [f"strain/{c}" for c in ("c11", "c22", "c12")]
    grids = [[read(f"{name}/{t}.csv") for t in range(len(force))] for name in names]
    return x, y, area, force, np.stack(grids)


def spatial_log_strain(grids):
    """ln V = R ln U R^T as [11, 22, 12], from F, both (component, step, row, column)."""
    f = np.moveaxis(grids, 0, -1).reshape(*grids.shape[1:], 2, 2)
    out = np.full((3, *grids.shape[1:]), np.nan)
    valid = np.isfinite(f).all((-1, -2))
    r, log_u = polar(f[valid])
    log_v = r @ log_u @ np.swapaxes(r, -1, -2)
    out[:, valid] = log_v[:, [0, 1, 0], [0, 1, 1]].T
    return out


def main(source, output, large):
    global ELEMENTS, STEPS, E, PARAMS
    lines = []
    if source == "small_field":
        ELEMENTS, STEPS = small_field.ELEMENTS, small_field.NODAL_STEPS
        x, y, area, grids = small_field.make()
        lines += small_field.checked_rows(grids)
        force = np.zeros(small_field.STEPS)
        if not large:
            grids = spatial_log_strain(grids)
    else:
        E, PARAMS = 200000.0, np.array([174.0, 504.0, 0.51])
        x, y, area, force, grids = load(Path(source), large)
    nt = len(force)
    valid = np.isfinite(grids).all((0, 1))
    measured = np.moveaxis(grids[:, :, valid], (0, 1, 2), (1, 2, 0))
    n = measured.shape[0]
    if large:
        f = measured.transpose(0, 2, 1).reshape(n, nt, 2, 2)
        r, log_u = polar(f)
        strain = np.stack([log_u[..., 0, 0], log_u[..., 1, 1], log_u[..., 0, 1]], 1)
        stress = lambda *params: first_piola(von_mises(strain, *params), f, r)
    else:
        stress = lambda *params: von_mises(measured, *params)
    px, py, area = x[valid], y[valid], area[valid]
    # Rows: G11, G22 and G12 + G21, or G11, G22, G12 and G21.
    nc = 4 if large else 3
    shear = 3 if large else 2  # row of G21

    nx, ny = ELEMENTS
    down = np.nanmean(np.diff(y, axis=0)) < 0  # y decreases with the row
    vx, vy = seed(cell_corners(x, 1), nx), seed(cell_corners(y, 0), ny)
    node = np.arange((nx + 1) * (ny + 1)).reshape(nx + 1, ny + 1).T  # [row, column]

    # Counter-clockwise from the top left corner, as in the shape functions.
    b_glob = np.zeros((nc * n, 2 * node.size))
    for row in range(ny):
        for col in range(nx):
            top, bottom = (row, row + 1) if down else (row + 1, row)
            nodes = [node[top, col], node[bottom, col], node[bottom, col + 1], node[top, col + 1]]
            corners = np.array([[vx[col], vy[top]], [vx[col], vy[bottom]],
                                [vx[col + 1], vy[bottom]], [vx[col + 1], vy[top]]])
            inside = np.flatnonzero((px >= vx[col]) & (px <= vx[col + 1])
                                    & (py >= vy[bottom]) & (py <= vy[top]))
            for i in inside:
                xi = 2 * (px[i] - vx[col]) / (vx[col + 1] - vx[col]) - 1
                eta = 2 * (py[i] - vy[bottom]) / (vy[top] - vy[bottom]) - 1
                dn = 0.25 * np.array([[-(1 + eta), 1 - xi], [-(1 - eta), -(1 - xi)],
                                      [1 - eta, -(1 + xi)], [1 + eta, 1 + xi]])
                dn = dn @ np.linalg.inv(dn.T @ corners).T  # chain rule
                b_glob[i::n] = 0
                for k, m in enumerate(nodes):
                    b_glob[i, 2 * m] = b_glob[i + shear * n, 2 * m + 1] = dn[k, 0]
                    b_glob[i + n, 2 * m + 1] = b_glob[i + 2 * n, 2 * m] = dn[k, 1]

    # Edge 1 (first row): x fixed, y constant. Edge 3 (last row): fixed.
    master, slaves = 2 * node[0, 0] + 1, 2 * node[0, 1:] + 1
    fixed = np.concatenate([2 * node[0], 2 * node[-1], 2 * node[-1] + 1])
    b_bar = b_glob.copy()
    b_bar[:, master] += b_bar[:, slaves].sum(1)
    active = np.setdiff1d(np.arange(2 * node.size), np.concatenate([fixed, slaves]))
    u_, sv, vt = np.linalg.svd(b_bar[:, active], full_matrices=False)
    keep = sv > max(nc * n, len(active)) * np.finfo(float).eps * sv[0]
    b_inv = (vt[keep].T / sv[keep]) @ u_[:, keep].T

    lines.append(["singular", sv[0], sv[keep][-1],
                  *(sv[~keep][:1] if (~keep).any() else [0.0]), keep.sum()])
    reference = stress(*PARAMS)
    for i in range(len(PARAMS)):
        varied = PARAMS.copy()
        varied[i] *= 1 - DX
        total = reference - stress(*varied)
        incremental = np.concatenate([np.zeros((n, nc, 1)), np.diff(total, axis=2)], 2)
        for kind, sensitivity in (("total", total), ("incremental", incremental)):
            u = np.zeros((2 * node.size, nt))
            u[active] = b_inv @ sensitivity.transpose(1, 0, 2).reshape(nc * n, nt)
            u[slaves] = u[master]
            virtual = (b_glob @ u).reshape(nc, n, nt).transpose(1, 0, 2)
            work = (reference * virtual * area[:, None, None]).sum((0, 1))
            edge = (1 if down else -1) * u[2 * node[0] + 1].mean(0)
            count = max(int(SCALING_FRACTION * nt), 1)
            alpha = 1 / np.sort(np.abs(work))[::-1][:count].mean()
            for t in STEPS:
                lines.append(["nodal", kind, i, t, *u[:, t]])
            lines.append(["work", kind, i, alpha, *work])
            lines.append(["edge", kind, i, *edge])
            res = work - force * edge
            print(kind, i, "alpha", alpha, "scaled residual norm", np.linalg.norm(alpha * res))
    digits = 9 if source == "small_field" else 7  # to keep the fixture small
    text = lambda v: f"{v:.{digits}g}" if isinstance(v, float) else str(v)
    output.write_text("".join(",".join(map(text, line)) + "\n" for line in lines))


if __name__ == "__main__":
    main(sys.argv[1], Path(sys.argv[2]), {"small": False, "large": True}[sys.argv[3]])
