"""The outline of a mesh, and how far points are from it."""

import numpy as np
from fe import CORNERS, MIDDLES, Mesh, shape_functions
from scipy.spatial import cKDTree


def outline_points(mesh: Mesh, per_side: int = 9) -> np.ndarray:
    """Points (n, 2) on the free sides of a mesh of eight-node elements: its outline and
    holes, without the two ends which are held and pulled."""
    corners = mesh.elements[:, :4]
    sides = np.stack([corners, np.roll(corners, -1, 1)], -1).reshape(-1, 2)
    _, first, count = np.unique(
        np.sort(sides, 1), axis=0, return_index=True, return_counts=True
    )
    free = first[count == 1]
    for end in (mesh.bottom, mesh.top):
        free = free[~np.isin(sides[free], end).all(1)]
    element, side = np.divmod(free, 4)
    t = np.linspace(-1, 1, per_side)[:, None]
    found = []
    for k in range(4):
        a, b = CORNERS[k], CORNERS[(k + 1) % 4]
        n, _ = shape_functions(MIDDLES[k] + t * (b - a) / 2, 8)
        nodes = mesh.nodes[mesh.elements[element[side == k]]]
        found.append(np.einsum("pn,eni->epi", n, nodes).reshape(-1, 2))
    return np.concatenate(found)


def to_outline(mesh: Mesh, points: np.ndarray) -> np.ndarray:
    """Distance in mm of points (n, 2) from the outline and the holes."""
    return cKDTree(outline_points(mesh)).query(points)[0]
