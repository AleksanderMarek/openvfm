"""Virtual fields method: material parameters from full-field displacements and force.

Units are mm, N and MPa; strain has none. Arrays are [step, row, column]. 1 is x, along
a row; 2 is y, along a column and the direction of the pull. NaN is outside the
specimen. `docs/conventions.md` of the repository has the details.

deformation() -> Deformation.problem() -> identify(), or start from a deformation
gradient or strain with Problem.large_deformation() and Problem.small_strain().

A choice between fixed names is a member of an enum, as HardeningLaw.LUDWIK, or its
string, "ludwik".
"""

from ._core import (
    Deformation,
    Fit,
    Material,
    Problem,
    VfmError,
    backend,
    deformation,
    identify,
    set_threads,
    threads,
)
from ._enums import (
    BendingCorrection,
    Formulation,
    GaussianWindow,
    HardeningLaw,
    Modes,
    Smoothing,
    StrainMethod,
    Unloading,
    UpdateRule,
    VirtualFields,
    YieldCriterion,
)

__all__ = [
    "BendingCorrection",
    "Deformation",
    "Fit",
    "Formulation",
    "GaussianWindow",
    "HardeningLaw",
    "Material",
    "Modes",
    "Problem",
    "Smoothing",
    "StrainMethod",
    "Unloading",
    "UpdateRule",
    "VfmError",
    "VirtualFields",
    "YieldCriterion",
    "backend",
    "deformation",
    "identify",
    "set_threads",
    "threads",
]
