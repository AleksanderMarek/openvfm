"""The choices between fixed names, as vfm_rust exports them.

A member is also the string of its value, and the arguments take either. The solver is
told which value of Rust each member stands for by its name, see python/src/choice.rs.
The string below a member is its docstring, which editors and the API page show.
"""

from enum import StrEnum


class YieldCriterion(StrEnum):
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


class HardeningLaw(StrEnum):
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


class StrainMethod(StrEnum):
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
    the default if `window` is given or `smoothing` is Smoothing.NONE."""


class GaussianWindow(StrEnum):
    """The window of StrainMethod.GAUSSIAN_AVERAGE."""

    CENTRED = "centred"
    """Centred on the point, 2 ceil(3 sigma) + 1 points wide. Each difference is divided by
    the distance along its own axis. The default."""
    MATLAB = "matlab"
    """As the MATLAB original, for comparison with its results: floor(6 sigma) points, which
    shifts results by half a point if that is even, and one grid pitch for both axes."""


class Formulation(StrEnum):
    """Which strain a test is prepared with."""

    LARGE_DEFORMATION = "large"
    """The strain increments and the virtual work follow from F, with the rotation R of
    F = R U. The default."""
    SMALL_STRAIN = "small"
    """The strain ln V, with virtual work of small deformation."""


class VirtualFields(StrEnum):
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


class Unloading(StrEnum):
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


class UpdateRule(StrEnum):
    """When identify() computes sensitivity-based virtual fields again. Between updates it
    holds them."""

    SELECTIVE = "selective"
    """Once the next step would change every parameter by less than 10%, a limit which each
    update divides by 3.1. The default."""
    EVERY_STEP = "every"
    """After every accepted step of the optimiser."""


class Smoothing(StrEnum):
    """What `smoothing` of deformation() takes besides a width."""

    NONE = "none"
    """No smoothing: differences of the measured displacements. It implies
    StrainMethod.GAUSSIAN_AVERAGE, as a fit needs a width."""


class Modes(StrEnum):
    """What `modes` of deformation() takes besides a number: which modes in time of F to
    keep. Fewer modes mean less noise."""

    ALL = "all"
    """Keep the history as it is. The default."""
    AUTOMATIC = "auto"
    """Keep the modes which stand out from the noise. Needs at least 20 load steps."""


class BendingCorrection(StrEnum):
    """What `bending_correction` of deformation() takes besides the order of the polynomial
    for uz."""

    NONE = "none"
    """Keep the strain of bending: identify from the strain of the measured face."""
