"""A Fortran UMAT called from Python, without CalculiX: to test it on strain paths."""

import ctypes
import os
import subprocess
from pathlib import Path

import numpy as np


def compiler() -> str:
    """FC, or gfortran of the environment by `install_ccx.sh`."""
    default = (
        Path.home() / ".local/share/vfm-fe/envs/fe/bin/x86_64-conda-linux-gnu-gfortran"
    )
    return os.environ.get("FC") or str(default)


class Umat:
    """Solids: components 11, 22, 33, 12, 13, 23, strain with engineering shear."""

    def __init__(self, source: Path, folder: Path):
        library = folder / (source.stem + ".so")
        command = [compiler(), "-O2", "-shared", "-fPIC", "-o", library, source]
        subprocess.run(command, check=True)
        self.function = ctypes.CDLL(str(library)).umat_

    def update(self, constants, stress, state, increment):
        """Stress, state and stiffness after a strain increment."""
        stress, state = np.array(stress, float), np.array(state, float)
        stiffness = np.zeros((6, 6), order="F")
        constants, increment = np.array(constants, float), np.array(increment, float)
        d = lambda a: np.asarray(a, float).ctypes.data_as(ctypes.c_void_p)
        i = lambda v: ctypes.byref(ctypes.c_int(v))
        spare = np.zeros((40, 9))
        ratio = np.ones(1)
        self.function(
            *(d(a) for a in (stress, state, stiffness)),
            *(d(a) for a in spare[:7]),  # sse to drpldt
            d(spare[7]),
            d(increment),
            *(d(a) for a in spare[8:14]),  # time to dpred
            ctypes.create_string_buffer(b"TEST".ljust(80)),
            *(i(v) for v in (3, 3, 6, len(state))),
            d(constants),
            i(len(constants)),
            d(spare[14]),
            d(spare[15]),
            d(ratio),
            *(d(a) for a in spare[16:19]),  # celent, dfgrd0, dfgrd1
            *(i(1) for _ in range(6)),
            ctypes.c_size_t(80),
        )
        if ratio[0] < 1:
            raise RuntimeError("the UMAT asks for a smaller increment")
        return stress, state, stiffness

    def plane_stress(self, constants, stress, state, increment):
        """As `update`, in plane stress: takes and gives 11, 22, 12, strain with
        engineering shear. The strain 33 is iterated until the stress 33 vanishes; strains
        13 and 23 are zero, and by symmetry so are the stresses."""
        place = [0, 1, 3]
        full, strain = np.zeros(6), np.zeros(6)
        full[place], strain[place] = stress, increment
        strain[2] = -0.5 * (increment[0] + increment[1])
        for _ in range(100):
            new, after, d = self.update(constants, full, state, strain)
            if abs(new[2]) < 1e-9:
                break
            strain[2] -= new[2] / d[2, 2]
        else:
            raise RuntimeError(f"plane stress not reached: {new[2]} MPa")
        assert np.allclose(new[4:], 0, atol=1e-12)
        reduced = d[np.ix_(place, place)]
        reduced = reduced - np.outer(d[place, 2], d[2, place]) / d[2, 2]
        return new[place], after, reduced
