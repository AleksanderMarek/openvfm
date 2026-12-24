"""uv run --project scripts/fe --with pytest pytest scripts/fe/test_integration_points.py"""

import numpy as np
from fe import Located
from integration_points import POINTS, at_points, through_thickness
from mesh import Cut, Sheet, mesh


def test_gradient_area_and_order_of_the_points():
    sheet = mesh(Sheet(10.0, 12.0, [Cut(-5, 0, 2, 2)]), 1.5, 0.6, 2)
    x, y = sheet.nodes.T
    # Quadratic, so elements with straight sides hold it, two load steps.
    first = np.stack([1e-2 * x * y, 2e-2 * y * y - 1e-2 * x], 1)
    displacement = np.stack([first, 2 * first])
    kept = np.arange(3, len(sheet.elements), 2)
    position, area, f = at_points(sheet, kept, displacement)
    assert position.shape == (len(kept), 4, 2) and f.shape == (2, len(kept), 4, 2, 2)
    found = Located(sheet, position.reshape(-1, 2))
    assert np.allclose(np.sort(abs(found.at), 1), abs(POINTS).max(), atol=1e-6)
    gradient = found.gradient(displacement).reshape(f.shape)
    assert np.allclose(f, np.eye(2) + gradient, atol=1e-10)
    # Stress read from CalculiX is in the order of these points: along x first.
    values = np.repeat(position[None], 2, 0)
    whole = np.zeros((2, len(sheet.elements), 4, 2))
    whole[:, kept] = values
    back = found.from_integration_points(whole)
    assert np.allclose(back[0].reshape(position.shape), position, atol=1e-6)
    _, all_areas, _ = at_points(sheet, np.arange(len(sheet.elements)), displacement)
    assert np.isclose(all_areas.sum(), 120 - np.pi * 2**2 / 2, rtol=2e-3)
    assert area.sum() < all_areas.sum()


def test_stress_through_the_thickness_is_the_mean_of_two_layers(tmp_path):
    """The table of a `.dat` file: element, point, s11, s22, s33, s12, s13, s23."""
    lines = []
    for step in (1, 2):
        lines.append(
            f" stresses (elem, integ.pnt.,sxx) for set EALL and time  {step}.0000000E+00\n\n"
        )
        for element in (1, 2):
            for point in range(1, 9):
                through = 100 * step + 10 * element + (point - 1) % 4
                through += 0.5 if point > 4 else -0.5
                lines.append(f"{element} {point} 1. 2. {through} 3. 4. 5.\n")
        lines.append("\n")
    (tmp_path / "job.dat").write_text("".join(lines))
    values = through_thickness(tmp_path, 2, 2)
    assert values.shape == (2, 2, 4)
    assert np.allclose(values[1, 0], [210, 211, 212, 213])
    assert np.allclose(values[0, 1], [120, 121, 122, 123])
