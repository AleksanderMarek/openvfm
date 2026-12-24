"""The specimen of `tests/common/mod.rs`, made again from its formula.

`sbvf_reference.py` and `hill_sbvf_reference.py` compute their reference values on it.
They write a few values of F as well, which the Rust tests compare with their own, so the
two versions cannot drift apart.
"""

import numpy as np

HALF = (5.85, 13.2)  # mm
THICKNESS = 1.5
NOTCHES = ((-5.85, 2.2, 2.6), (5.85, -3.3, 1.9))  # centre and radius
ROWS, COLS, STEPS = 24, 13, 10  # and one more column, which is empty

ELEMENTS = (3, 5)
NODAL_STEPS = (1, 4, 9)
CHECKED = ((0, 0), (11, 6), (12, 3), (20, 12))  # row and column


def make():
    """X, Y and area on the grid, and F as (component, step, row, column)."""
    shape = (ROWS, COLS + 1)
    row, col = np.indices(shape)
    x = HALF[0] * ((2 * col + 1) / COLS - 1)
    y = -HALF[1] * ((2 * row + 1) / ROWS - 1)
    outside = col >= COLS
    for cx, cy, r in NOTCHES:
        outside |= (x - cx) ** 2 + (y - cy) ** 2 < r * r
    x[outside] = y[outside] = np.nan
    area = np.full(shape, 4 * HALF[0] * HALF[1] / (ROWS * COLS) * THICKNESS)

    xi, eta = x / HALF[0], y / HALF[1]
    steps = []
    for time in np.arange(1, STEPS + 1) / STEPS:
        load = time**2
        band = np.exp(-(((eta - 0.15 * xi) / (0.4 - 0.22 * load)) ** 2))
        e = load * (0.0004 + 0.055 * band * (1 + 0.4 * xi))
        shear = 0.4 * e * np.sin(2.5 * xi + 4 * eta)
        stretch = np.array([[1 - e * (0.3 + 0.18 * np.cos(np.pi * xi)), shear],
                            [shear, 1 + e]])
        angle = 0.12 * load * np.sin(2 * xi - 1.5 * eta) + 0.03 * time
        turn = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
        steps.append(np.einsum("ikyx,kjyx->ijyx", turn, stretch).reshape(4, *shape))
    return x, y, area, np.stack(steps, 1)


def checked_rows(f):
    """Rows `field,<row>,<column>,<step>,<F11>,<F12>,<F21>,<F22>` of a fixture."""
    return [["field", i, j, t, *(f"{v:.17g}" for v in f[:, t, i, j])]
            for i, j in CHECKED for t in (0, STEPS - 1)]
