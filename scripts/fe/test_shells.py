"""uv run --project scripts/fe --with pytest pytest scripts/fe"""

import numpy as np
from fe import Material, Mesh
from mesh import Sheet, mesh
from shells import nodal_gradient, offset, solve
from test_fe import needs_ccx


@needs_ccx
def test_stretched_and_bent_strip(tmp_path):
    """Elastic: curvature k along y and a stretch, given by the motion of both ends. The
    stretch is small, since tension straightens a strip between its ends."""
    model = mesh(Sheet(4, 24, []), 1.0, 1.0)
    held = np.unique(np.r_[model.bottom, model.top])
    y, k, stretch = model.nodes[held, 1], 2e-4, 2e-5
    motion = np.zeros((2, len(held), 5))
    for t, part in enumerate((0.5, 1.0)):
        motion[t, :, 1] = part * stretch * y
        motion[t, :, 2] = part * 0.5 * k * y**2
        motion[t, :, 4] = part * k * y
    material = Material(e=2e5, nu=0.3, y0=1e4)
    result = solve(model, 1.5, material, held, motion, tmp_path)
    middle = np.abs(model.nodes[:, 1]) < 4
    seen = result.middle - offset(nodal_gradient(model, result.middle), 1.5)
    assert np.abs(result.face - seen)[-1, middle].max() < 0.02 * 0.75 * k * 4
    face = nodal_gradient(model, result.face)
    assert np.isclose(face[-1, middle, 1, 1].mean(), stretch - 0.75 * k, rtol=0.02)
    across = nodal_gradient(model, result.middle)[-1, middle, 0, 0].mean()
    assert np.isclose(across, -0.3 * stretch, atol=1e-6)
    longer = stretch + np.mean((k * np.linspace(-12, 12, 999)) ** 2) / 2  # the arc
    assert np.isclose(result.force[-1], 2e5 * longer * 4 * 1.5, rtol=0.02)


def test_the_face_of_a_bent_and_thinned_sheet():
    """A square bent to a slope of 0.01 with 21% more area: its face lies t / 2 above the
    middle, where t is 1 / 1.21 of the thickness."""
    nodes = np.array([[0, 0], [1, 0], [1, 1], [0, 1.0]])
    model = Mesh(nodes, np.array([[0, 1, 2, 3]]), np.array([0, 1]), np.array([3, 2]), 0)
    motion = np.c_[0.1 * nodes, 0.01 * nodes[:, 1]][None]
    half = 0.75 / 1.21
    face = -offset(nodal_gradient(model, motion), 1.5)[0]
    assert np.allclose(face, [0, -0.01 * half, half - 0.75])
