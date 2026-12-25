"""uv run --project scripts/stress_states --with pytest pytest scripts/stress_states"""

import numpy as np
import pytest
import vfm_rust as vfm
from stress_states import KINDS, Surface, kinds, plastic_history, turned

YLD2000 = dict(Y0=164, K=459, n=0.43, a1=1.071, a2=1, a3=0.774, a4=0.899)
YLD2000 |= dict(a5=0.923, a6=0.88, a7=0.975, a8=1.01)
HILL = dict(Y0=180, H=1500, s22=160, s33=210, s12=95)


@pytest.mark.parametrize(
    "surface",
    [
        Surface(vfm.YieldCriterion.YLD2000, vfm.HardeningLaw.LUDWIK, YLD2000),
        Surface(vfm.YieldCriterion.HILL48, vfm.HardeningLaw.LINEAR, HILL),
    ],
)
def test_surface_agrees_with_the_solver(surface):
    """Yield in tension at some angles, and the plastic strain of a rising load."""
    angles = np.array([0.0, 20, 45, 70, 90])
    # Tension at each angle to the rolling direction, in material axes.
    unit = np.array([turned(np.array([1.0, 0, 0]), -a) for a in angles])
    ratio = surface.material.yield_stress_ratio(surface.parameters, angles)
    assert 1 / surface.equivalent(unit) == pytest.approx(ratio, rel=1e-6)
    strain = np.array([0.0, 0.01, 0.2])
    stress = surface.flow_stress(strain)[:, None, None] * ratio[:, None] * unit
    stress = np.concatenate([stress, stress[-1:] * 0.5])  # then unloading
    history = plastic_history(surface, stress)
    assert history == pytest.approx(np.tile([[0], [0.01], [0.2], [0.2]], 5), abs=1e-4)


def test_kinds_of_stress():
    """By principal stresses, whatever their axes."""
    principal = {
        "equibiaxial tension": [(1, 1), (1, 0.8)],
        "plane strain": [(1, 0.5), (0.3, 1)],
        "uniaxial tension": [(1, 0), (1, 0.2), (-0.3, 1)],
        "shear": [(1, -1), (1, -0.5), (0.5, -1)],
        "compression": [(0, -1), (-1, -1), (-1, -0.5), (0.3, -1)],
    }
    for name, stresses in principal.items():
        for a, b in stresses:
            found = kinds(turned(np.array([a, b, 0.0]), 30.0))
            assert list(KINDS)[int(found)] == name, (a, b)
