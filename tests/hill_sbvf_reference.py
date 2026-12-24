"""Independent sensitivity-based virtual fields for Hill48, to check the Rust code.

Large deformation, linear hardening, rolling direction at 30 degrees. The kinematics,
the mesh lines and the first Piola-Kirchhoff stress come from sbvf_reference.py, which
was written from the MATLAB code. New here: the Hill48 stress, by bisection on the
plastic multiplier in tensor components, and the projection as a sparse least-squares
problem on shape functions. On the specimen of small_field.py.

    uv run --with numpy --with scipy python tests/hill_sbvf_reference.py \
        tests/fixtures/sbvf_hill.csv

Rows of the output:
    nodal,<kind>,<parameter>,<step>,<u1x>,<u1y>,<u2x>,...   (MATLAB node numbers)
    work,<kind>,<parameter>,<alpha>,<internal work at each step>
    edge,<kind>,<parameter>,<mean loaded-edge displacement at each step>
    field,<row>,<column>,<step>,<F11>,<F12>,<F21>,<F22>
"""

import sys
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

import sbvf_reference as shared
import small_field

E, NU = 200000.0, 0.3
shared.E, shared.NU = E, NU
ANGLE = np.radians(30.0)
PARAMS = np.array([180.0, 1500.0, 160.0, 210.0, 95.0])  # Y0, H, s22, s33, s12
DX = 0.15
ELEMENTS = small_field.ELEMENTS
SCALING_FRACTION = 0.3
STEPS = (4, 9)


def hill(strain, y0, h, s22, s33, s12):
    """Stress history (point, component, step), in the axes of the strain."""
    c, s = np.cos(ANGLE), np.sin(ANGLE)
    # Stress components in material axes from those in specimen axes.
    turn = np.array([[c * c, s * s, 2 * s * c], [s * s, c * c, -2 * s * c],
                     [-s * c, s * c, c * c - s * s]])
    back = np.linalg.inv(turn)
    d = E / (1 - NU**2) * np.array([[1, NU, 0], [NU, 1, 0], [0, 0, (1 - NU) / 2]])
    r22, r12 = (y0 / s22) ** 2, (y0 / s12) ** 2
    r33 = 1 + r22 - (y0 / s33) ** 2
    m = np.array([[1, -r33 / 2, 0], [-r33 / 2, r22, 0], [0, 0, r12]])  # seq² = s' M s
    # (I + 2 l D M)^-1 from the eigenvectors of D M, which is not symmetric.
    # Its eigenvalues are real, but newer versions of numpy give them as complex numbers.
    values, vectors = np.linalg.eig(2 * d @ m)
    assert np.allclose(values.imag, 0) and np.allclose(vectors.imag, 0)
    values, vectors = values.real, vectors.real
    inverse = np.linalg.inv(vectors)
    n, _, nt = strain.shape
    stress, p, old = np.zeros((n, 3)), np.zeros(n), np.zeros((n, 3))
    out = np.zeros_like(strain)
    for t in range(nt):
        step = (strain[:, :, t] - old) @ turn.T * [1, 1, 2]
        old = strain[:, :, t]
        trial = stress + step @ d.T
        modes = trial @ inverse.T
        at = lambda l: modes / (1 + l[:, None] * values) @ vectors.T
        seq = lambda s_: np.sqrt(np.einsum("ni,ij,nj->n", s_, m, s_))
        plastic = np.flatnonzero(seq(trial) > y0 + h * p)
        modes, p_old = modes[plastic], p[plastic]
        low, high = np.zeros(len(plastic)), np.full(len(plastic), 1e-2)
        for _ in range(70):
            mid = 0.5 * (low + high)
            q = seq(at(mid))
            outside = q > y0 + h * (p_old + 2 * mid * q)
            low, high = np.where(outside, mid, low), np.where(outside, high, mid)
        l = 0.5 * (low + high)
        stress = trial
        stress[plastic] = at(l)
        p[plastic] = p_old + 2 * l * seq(stress[plastic])
        out[:, :, t] = stress @ back.T
    return out


def main(output):
    x, y, area, grids = small_field.make()
    nt = grids.shape[1]
    valid = np.isfinite(grids).all((0, 1))
    f = np.moveaxis(grids[:, :, valid], (0, 1, 2), (2, 1, 0))
    n = f.shape[0]
    f = f.reshape(n, nt, 2, 2)
    r, log_u = shared.polar(f)
    strain = np.stack([log_u[..., 0, 0], log_u[..., 1, 1], log_u[..., 0, 1]], 1)
    # P11, P12, P21, P22
    stress = lambda params: shared.first_piola(hill(strain, *params), f, r)[:, [0, 2, 3, 1]]
    px, py, area = x[valid], y[valid], area[valid]

    # Bilinear shape functions on the grid of node lines; rows run down, y decreases.
    nx, ny = ELEMENTS
    vx = shared.seed(shared.cell_corners(x, 1), nx)
    vy = shared.seed(shared.cell_corners(y, 0), ny)
    assert vy[0] > vy[-1]
    column = np.searchsorted(vx, px) - 1
    row = np.searchsorted(-vy, -py) - 1
    hx, hy = vx[column + 1] - vx[column], vy[row + 1] - vy[row]
    a, b = (px - vx[column]) / hx, (py - vy[row]) / hy
    ndofs = 2 * (nx + 1) * (ny + 1)
    entries = []  # point, component, degree of freedom, value
    for i, j, dx, dy in ((0, 0, -(1 - b), -(1 - a)), (1, 0, 1 - b, -a),
                         (0, 1, -b, 1 - a), (1, 1, b, a)):
        node = (column + i) * (ny + 1) + row + j
        for direction in range(2):
            for k, gradient in enumerate((dx / hx, dy / hy)):
                entries.append((2 * direction + k, 2 * node + direction, gradient))
    points = np.arange(n)
    rows = np.concatenate([4 * points + k for k, _, _ in entries])
    b_glob = csr_matrix((np.concatenate([v for *_, v in entries]),
                         (rows, np.concatenate([d for _, d, _ in entries]))), (4 * n, ndofs))

    # u = C free: first row fixed in x and tied in y, last row fixed.
    free = []
    first = np.zeros(ndofs)
    first[2 * (ny + 1) * np.arange(nx + 1) + 1] = 1
    free.append(first)
    for i in range(nx + 1):
        for j in range(1, ny):
            for direction in range(2):
                unit = np.zeros(ndofs)
                unit[2 * (i * (ny + 1) + j) + direction] = 1
                free.append(unit)
    c = np.array(free).T
    reduced = b_glob @ c
    solve = np.linalg.pinv(reduced.T @ reduced, rcond=1e-11, hermitian=True)

    lines = small_field.checked_rows(grids)
    reference = stress(PARAMS)
    for i in range(len(PARAMS)):
        varied = PARAMS.copy()
        varied[i] *= 1 - DX
        total = reference - stress(varied)
        incremental = np.diff(total, axis=2, prepend=total[:, :, :1])
        for kind, sensitivity in (("total", total), ("incremental", incremental)):
            u = c @ (solve @ (reduced.T @ sensitivity.reshape(4 * n, nt)))
            virtual = (b_glob @ u).reshape(n, 4, nt)
            work = (reference * virtual * area[:, None, None]).sum((0, 1))
            edge = u[1]
            count = int(SCALING_FRACTION * nt)
            alpha = 1 / np.sort(np.abs(work))[::-1][:count].mean()
            for t in STEPS:
                lines.append(["nodal", kind, i, t, *u[:, t]])
            lines.append(["work", kind, i, alpha, *work])
            lines.append(["edge", kind, i, *edge])
            print(kind, i, "alpha", alpha)
    text = lambda v: f"{v:.9g}" if isinstance(v, float) else str(v)
    output.write_text("".join(",".join(map(text, line)) + "\n" for line in lines))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
