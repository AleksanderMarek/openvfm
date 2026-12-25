"""Virtual fields method: material parameters from full-field displacements and force.

Units are mm, N and MPa. Arrays are [step, row, column]; 1 is x, along a row, 2 is y, along
a column and the direction of the pull. NaN is outside the specimen. The docstrings, as
help(vfm_rust.identify), have the meaning and the units of every argument.

A choice between fixed names is a member of an enum, as HardeningLaw.LUDWIK, or its
string, "ludwik".
"""

from collections.abc import Mapping, Sequence
from typing import Literal, final

import numpy as np
from numpy.typing import ArrayLike, NDArray

from ._enums import BendingCorrection as BendingCorrection
from ._enums import Formulation as Formulation
from ._enums import GaussianWindow as GaussianWindow
from ._enums import HardeningLaw as HardeningLaw
from ._enums import Modes as Modes
from ._enums import Smoothing as Smoothing
from ._enums import StrainMethod as StrainMethod
from ._enums import Unloading as Unloading
from ._enums import UpdateRule as UpdateRule
from ._enums import VirtualFields as VirtualFields
from ._enums import YieldCriterion as YieldCriterion

type _Array = NDArray[np.float64]
type _Parameters = Mapping[str, float] | ArrayLike
"""By name, or values in the order of Material.names."""

type _Unloading = Unloading | Literal["none", "hold", "extrapolate", "hold-until-yield"]

class VfmError(ValueError):
    """The solver could not use its input: data, parameters or options."""

@final
class Material:
    """A yield criterion with a hardening law, without values of its parameters."""

    def __new__(
        cls,
        criterion: YieldCriterion | Literal["von-mises", "hill48", "yld2000", "yld2000-rolling"] = YieldCriterion.VON_MISES,
        hardening: HardeningLaw | Literal["linear", "ludwik", "swift", "voce"] = HardeningLaw.LINEAR,
        *,
        exponent: Literal[6, 8] | None = None,
    ) -> Material: ...
    @property
    def names(self) -> list[str]: ...
    @property
    def criterion(self) -> YieldCriterion: ...
    @property
    def hardening(self) -> HardeningLaw: ...
    def flow_stress(self, parameters: _Parameters, plastic_strain: ArrayLike) -> _Array: ...
    def yield_stress_ratio(self, parameters: _Parameters, angle: ArrayLike) -> _Array: ...
    def lankford(self, parameters: _Parameters, angle: ArrayLike) -> _Array: ...

def deformation(
    x: ArrayLike,
    y: ArrayLike,
    ux: ArrayLike,
    uy: ArrayLike,
    *,
    thickness: float,
    uz: ArrayLike | None = None,
    method: StrainMethod | Literal["linear", "quadratic", "by-edge", "gaussian"] | None = None,
    smoothing: Smoothing | Literal["none"] | float | None = None,
    window: GaussianWindow | Literal["centred", "matlab"] | None = None,
    modes: Modes | Literal["all", "auto"] | int = Modes.ALL,
    bending_correction: BendingCorrection | Literal["none"] | int = 3,
    trim: tuple[slice, slice] | None = None,
    ends: int = 0,
    unloaded: tuple[ArrayLike, ArrayLike] | tuple[ArrayLike, ArrayLike, ArrayLike] | None = None,
) -> Deformation: ...

@final
class Deformation:
    """The deformation gradient of a test and the areas of its points."""

    @property
    def f(self) -> _Array: ...
    @property
    def x(self) -> _Array: ...
    @property
    def y(self) -> _Array: ...
    @property
    def area(self) -> _Array: ...
    @property
    def noise(self) -> float | None: ...
    @property
    def modes_kept(self) -> int | None: ...
    @property
    def dropped(self) -> list[tuple[int, int]]: ...
    @property
    def bending(self) -> float | None: ...
    def suggested_smoothing(self, yield_strain: float) -> float | None: ...
    def problem(
        self,
        force: ArrayLike,
        *,
        youngs_modulus: float,
        poisson_ratio: float,
        material_angle: float = 0.0,
        formulation: Formulation | Literal["large", "small"] = Formulation.LARGE_DEFORMATION,
        unloading: _Unloading = Unloading.NONE,
    ) -> Problem: ...

@final
class Problem:
    """One mechanical test, prepared for identification."""

    @staticmethod
    def large_deformation(
        f: ArrayLike,
        x: ArrayLike,
        y: ArrayLike,
        area: ArrayLike,
        force: ArrayLike,
        *,
        youngs_modulus: float,
        poisson_ratio: float,
        material_angle: float = 0.0,
        unloading: _Unloading = Unloading.NONE,
    ) -> Problem: ...
    @staticmethod
    def small_strain(
        strain: ArrayLike,
        x: ArrayLike,
        y: ArrayLike,
        area: ArrayLike,
        force: ArrayLike,
        *,
        youngs_modulus: float,
        poisson_ratio: float,
        material_angle: float = 0.0,
        unloading: _Unloading = Unloading.NONE,
    ) -> Problem: ...
    def set_fields(
        self,
        fields: VirtualFields | Literal["uniform", "total", "incremental"] | Sequence[tuple[ArrayLike, ArrayLike]],
        *,
        mesh: tuple[int, int] | None = None,
        dx: float | None = None,
        scale_fraction: float | None = None,
    ) -> None: ...
    def update_fields(self, parameters: _Parameters, material: Material) -> None: ...
    def sensitivity_fields(self) -> list[tuple[_Array, _Array]]: ...
    def residuals(self, parameters: _Parameters, material: Material) -> _Array: ...
    def jacobian(self, parameters: _Parameters, material: Material) -> _Array: ...
    def stress(self, parameters: _Parameters, material: Material) -> _Array: ...
    def plastic_strain(self, parameters: _Parameters, material: Material) -> _Array: ...
    @property
    def steps(self) -> int: ...
    @property
    def points(self) -> int: ...
    @property
    def height(self) -> float: ...

@final
class Fit:
    """The result of identify()."""

    @property
    def parameters(self) -> dict[str, float]: ...
    @property
    def values(self) -> _Array: ...
    @property
    def material(self) -> Material: ...
    @property
    def ssr(self) -> float: ...
    @property
    def converged(self) -> bool: ...
    @property
    def evaluations(self) -> int: ...
    @property
    def field_updates(self) -> int: ...
    @property
    def on_bounds(self) -> list[str]: ...

def identify(
    problems: Problem | Sequence[Problem],
    material: Material,
    start: _Parameters,
    *,
    lower: _Parameters | None = None,
    upper: _Parameters | None = None,
    update: UpdateRule | Literal["selective", "every"] | tuple[float, float] | None = None,
    max_evaluations: int = 100,
    step_tolerance: float = 1e-6,
) -> Fit: ...
def set_threads(count: int | None = None) -> None: ...
def threads() -> int: ...
def backend() -> Literal["avx512", "avx2", "portable"]: ...
