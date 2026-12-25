"""Virtual fields method: material parameters from full-field displacements and force.

Units are mm, N and MPa. Arrays are [step, row, column]; 1 is x, along a row, 2 is y, along
a column and the direction of the pull. NaN is outside the specimen. The docstrings, as
help(vfm_rust.identify), have the meaning and the units of every argument.

A choice between fixed names is an enum, as HardeningLaw.LUDWIK; a string is a TypeError.
"""

from collections.abc import Mapping, Sequence
from enum import Enum
from typing import Literal, final

import numpy as np
from numpy.typing import ArrayLike, NDArray

type _Array = NDArray[np.float64]
type _Parameters = Mapping[str, float] | ArrayLike
"""By name, or values in the order of Material.names."""

class VfmError(ValueError):
    """The solver could not use its input: data, parameters or options."""

# The enums below are also those of the module, which runs these classes when it is
# imported (src/choice.rs). Each member needs a docstring right after it.

class YieldCriterion(Enum):
    """The yield criterion of a Material: when a point yields under a stress (s11, s22,
    s12). Y is the flow stress of the HardeningLaw, and 1 is the rolling direction."""

    VON_MISES = "von-mises"
    """Isotropic: sqrt(s11^2 - s11 s22 + s22^2 + 3 s12^2) = Y. No parameters of its own."""
    HILL48 = "hill48"
    """Anisotropic, quadratic: sqrt(s11^2 - 2h s11 s22 + a s22^2 + c s12^2) = Y, with
    a = (Y0/s22)^2, c = (Y0/s12)^2 and h = (1 + a - (Y0/s33)^2) / 2. After the parameters
    of the law come the yield stresses in MPa s22 (transverse direction), s33 (through the
    thickness, or equibiaxial) and s12 (shear)."""
    YLD2000 = "yld2000"
    """Yld2000-2D of Barlat et al. 2003: |X'1 - X'2|^a + |2 X''2 + X''1|^a +
    |2 X''1 + X''2|^a = 2 Y^a, where X' and X'' are principal values of two linear
    transformations of the stress with the coefficients a1 to a8, and a is the exponent.
    It has one parameter too many for an identification, unless bounds hold one."""
    YLD2000_ROLLING = "yld2000-rolling"
    """Yld2000-2D with the alphas a2 to a8; a1 follows from them, so that the hardening
    law is the flow curve along the rolling direction. Use it to identify."""

class HardeningLaw(Enum):
    """The flow curve of a Material: the flow stress Y in MPa against the equivalent plastic
    strain p. Its parameters come first in Material.names."""

    LINEAR = "linear"
    """Y = Y0 + H p."""
    LUDWIK = "ludwik"
    """Y = Y0 + K p^n."""
    SWIFT = "swift"
    """Y = K (e0 + p)^n."""
    VOCE = "voce"
    """Y = Yinf - (Yinf - Y0) exp(-C p), which saturates at Yinf."""

class StrainMethod(Enum):
    """How deformation() gets the deformation gradient F from the displacements."""

    LINEAR_FIT = "linear"
    """The linear strain fit, the default: a plane is fitted to the displacements around
    each point, with Gaussian weights of width `smoothing`, and its slopes give F."""
    QUADRATIC_FIT_NEAR_EDGES = "quadratic"
    """A curved surface (terms up to X^2, XY, Y^2) is fitted where an edge cuts the window,
    a plane elsewhere. Less bias and more noise near edges."""
    QUADRATIC_FIT_AT_NOTCHES = "by-edge"
    """The curved surface near notches and holes only, a plane elsewhere."""
    GAUSSIAN_AVERAGE = "gaussian"
    """A Gaussian average smooths the displacements, then finite differences give F. It is
    the default if `window` is given or `smoothing` is "none"."""

class GaussianWindow(Enum):
    """The window of StrainMethod.GAUSSIAN_AVERAGE."""

    CENTRED = "centred"
    """Centred on the point, 2 ceil(3 sigma) + 1 points wide. Each difference is divided by
    the distance along its own axis. The default."""
    MATLAB = "matlab"
    """As the MATLAB original, for comparison with its results: floor(6 sigma) points, which
    shifts results by half a point if that is even, and one grid pitch for both axes."""

class Formulation(Enum):
    """Which strain a test is prepared with."""

    LARGE_DEFORMATION = "large"
    """The strain increments and the virtual work follow from F, with the rotation R of
    F = R U. The default."""
    SMALL_STRAIN = "small"
    """The strain ln V, with virtual work of small deformation."""

class VirtualFields(Enum):
    """The virtual fields of a Problem: they decide how much each point counts in the check
    of equilibrium. Your own fields are a list instead, see Problem.set_fields()."""

    UNIFORM = "uniform"
    """One field of uniform tension: every point counts in proportion to its volume. A
    Problem starts with it."""
    TOTAL_SBVF = "total"
    """Total sensitivity-based virtual fields, the usual choice of them: one field for each
    parameter, in which a point counts more if its stress reacts strongly to a change of
    that parameter."""
    INCREMENTAL_SBVF = "incremental"
    """Incremental sensitivity-based virtual fields: as TOTAL_SBVF, with the change of that
    reaction within one load step, which is largest where a point starts to yield."""

class Unloading(Enum):
    """What to do where noise makes a yielding point elastic for one load step. All but
    NONE are wrong for a test which really unloads."""

    NONE = "none"
    """Take the measured strain as it is. The default."""
    HOLD = "hold"
    """Report the stress of the previous step for one elastic step."""
    EXTRAPOLATE = "extrapolate"
    """Repeat the previous strain increment instead of the measured one."""
    HOLD_UNTIL_YIELD = "hold-until-yield"
    """Report the stress of the last plastic step until the point yields again."""

class UpdateRule(Enum):
    """When identify() computes sensitivity-based virtual fields again. Between updates it
    holds them."""

    SELECTIVE = "selective"
    """Once the next step would change every parameter by less than 10%, a limit which each
    update divides by 3.1. The default."""
    EVERY_STEP = "every"
    """After every accepted step of the optimiser."""

@final
class Material:
    """A yield criterion with a hardening law, without values of its parameters."""

    def __new__(
        cls,
        criterion: YieldCriterion = YieldCriterion.VON_MISES,
        hardening: HardeningLaw = HardeningLaw.LINEAR,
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
    method: StrainMethod | None = None,
    smoothing: float | Literal["none"] | None = None,
    window: GaussianWindow | None = None,
    modes: int | Literal["all", "auto"] | None = None,
    bending: int | Literal["remove", "keep"] | None = None,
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
        formulation: Formulation = Formulation.LARGE_DEFORMATION,
        unloading: Unloading = Unloading.NONE,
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
        unloading: Unloading = Unloading.NONE,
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
        unloading: Unloading = Unloading.NONE,
    ) -> Problem: ...
    def set_fields(
        self,
        fields: VirtualFields | Sequence[tuple[ArrayLike, ArrayLike]],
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
    update: UpdateRule | tuple[float, float] | None = None,
    max_evaluations: int = 100,
    step_tolerance: float = 1e-6,
) -> Fit: ...
def set_threads(count: int | None = None) -> None: ...
def threads() -> int: ...
def backend() -> Literal["avx512", "avx2", "portable"]: ...
