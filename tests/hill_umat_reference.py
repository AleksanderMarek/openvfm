"""Write tests/fixtures/hill_umat.csv: stress of `scripts/fe/umat_hill.f` in plane stress on
strain paths whose direction turns, at five angles of pull, for `tests/hill_umat.rs`.

    uv run --project scripts/fe tests/hill_umat_reference.py

The UMAT is for solids. Plane stress is reached around it: the strain through the thickness
is iterated until that stress is below 1e-9 MPa. Strain is tensor shear in the file.
"""

import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).parent.parent
sys.path.insert(0, str(ROOT / "scripts" / "fe"))
from fe import Hill
from umat import Umat

STEPS = 60
# Y0, K, n, s22, s33, s12: the published fit of DN-45-3, and a strongly anisotropic one.
MATERIALS = [
    (174.3, 504.4, 0.51, 176.7, 190.5, 106.3),
    (174.3, 504.4, 0.51, 140.0, 230.0, 80.0),
]

rows = ["material,angle,de11,de22,de12,s11,s22,s12,p"]
with tempfile.TemporaryDirectory() as folder:
    umat = Umat(ROOT / "scripts" / "fe" / "umat_hill.f", Path(folder))
    for index, (y0, k, n, s22, s33, s12) in enumerate(MATERIALS):
        for pull in (0, 30, 45, 60, 90):
            material = Hill(2e5, 0.3, y0, k, n, s22, s33, s12, angle=90 - pull)
            stress, state = np.zeros(3), np.zeros(1)
            for t in range(STEPS):
                # From tension along y through shear to compression, 0.1 to 2e-3 a step.
                turn = 2 * np.pi * t / STEPS
                size = 1e-4 + 1.9e-3 * (t / STEPS)
                e = size * np.array([-0.5, 1, 0]) * np.cos(turn)
                e += size * np.array([0.3, 0.2, 0.7]) * np.sin(turn)
                engineering = e * [1, 1, 2]
                stress, state, _ = umat.plane_stress(
                    material.constants(), stress, state, engineering
                )
                values = [*e, *stress, *state]
                rows.append(
                    f"{index},{90 - pull}," + ",".join(f"{v:.13g}" for v in values)
                )
(ROOT / "tests" / "fixtures" / "hill_umat.csv").write_text("\n".join(rows) + "\n")
print(f"{len(rows) - 1} steps")
