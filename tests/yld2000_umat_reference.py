"""Write tests/fixtures/yld2000_umat.csv: stress of `scripts/fe/umat_yld2000.f` in plane
stress on strain paths whose direction turns, at five angles of pull, for
`tests/yld2000_umat.rs`.

    uv run --project scripts/fe tests/yld2000_umat_reference.py

As in `tests/hill_umat_reference.py`: the UMAT is for solids, and the strain through the
thickness is iterated until that stress is below 1e-9 MPa. Strain is tensor shear in the file.
"""

import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).parent.parent
sys.path.insert(0, str(ROOT / "scripts" / "fe"))
from fe import Yld2000
from umat import Umat

STEPS = 60
# Alphas and exponent: DC04 of the 2020 paper, extreme ones, and an isotropic material,
# whose principal values coincide in equal biaxial tension.
MATERIALS = [
    ([1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010], 6),
    ([1.45, 0.60, 0.55, 1.30, 0.80, 1.40, 0.70, 1.25], 8),
    ([1.0] * 8, 6),
]

rows = ["material,angle,de11,de22,de12,s11,s22,s12,p"]
with tempfile.TemporaryDirectory() as folder:
    umat = Umat(ROOT / "scripts" / "fe" / "umat_yld2000.f", Path(folder))
    for index, (alphas, exponent) in enumerate(MATERIALS):
        for pull in (0, 30, 45, 60, 90):
            material = Yld2000(
                2e5, 0.3, 164.0, 459.0, 0.43, alphas, 90 - pull, exponent
            )
            stress, state = np.zeros(3), np.zeros(1)
            for t in range(STEPS):
                # From tension along y through shear to compression, then through equal
                # biaxial strain, 1e-4 to 2e-3 a step.
                turn = 2 * np.pi * t / STEPS
                size = 1e-4 + 1.9e-3 * (t / STEPS)
                e = size * np.array([-0.5, 1, 0]) * np.cos(turn)
                e += size * np.array([0.3, 0.2, 0.7]) * np.sin(turn)
                if t >= STEPS - 10:
                    e = np.array([2e-3, 2e-3, 0])
                stress, state, _ = umat.plane_stress(
                    material.constants(), stress, state, e * [1, 1, 2]
                )
                values = [*e, *stress, *state]
                rows.append(
                    f"{index},{90 - pull}," + ",".join(f"{v:.13g}" for v in values)
                )
(ROOT / "tests" / "fixtures" / "yld2000_umat.csv").write_text("\n".join(rows) + "\n")
print(f"{len(rows) - 1} steps")
