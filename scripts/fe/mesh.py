"""Meshes of rectangular sheets with elliptical cuts, and of other outlines."""

from dataclasses import dataclass, replace

import gmsh
import numpy as np
from fe import Mesh
from outline import Line, Outline


@dataclass
class Cut:
    """An ellipse removed from the sheet: a hole inside it, a notch at its edge."""

    x: float
    y: float
    rx: float
    ry: float
    angle: float = 0.0  # of rx from the x axis, degrees

    @staticmethod
    def parse(text: str) -> "Cut":
        """`X,Y,R`, `X,Y,RX,RY` or `X,Y,RX,RY,ANGLE`."""
        values = [float(v) for v in text.split(",")]
        if not 3 <= len(values) <= 5:
            raise ValueError("a cut is X,Y,R, X,Y,RX,RY or X,Y,RX,RY,ANGLE")
        return Cut(*values) if len(values) > 3 else Cut(*values, values[2])


@dataclass
class Sheet:
    """Centred at the origin and pulled along y at its two ends."""

    width: float
    height: float
    cuts: list[Cut]

    def intervals(self, y: float) -> np.ndarray:
        """Where the line at height `y` runs in material: (n, 2), from left to right."""
        found = [(-self.width / 2, self.width / 2)]
        for cut in self.cuts:
            # Points (x, y) with a x^2 + 2 b x + c < 0 are inside, x from the centre.
            t, dy = np.radians(cut.angle), y - cut.y
            u, v = np.cos(t) / cut.rx, np.sin(t) / cut.rx
            p, q = -np.sin(t) / cut.ry, np.cos(t) / cut.ry
            a, b = u * u + p * p, (u * v + p * q) * dy
            root = b * b - a * ((v * v + q * q) * dy * dy - 1)
            if root <= 0:
                continue
            low, high = (cut.x + (-b + s * np.sqrt(root)) / a for s in (-1, 1))
            pieces = [(x0, min(x1, low)) for x0, x1 in found]
            pieces += [(max(x0, high), x1) for x0, x1 in found]
            found = [(x0, x1) for x0, x1 in pieces if x1 > x0]
        return np.array(sorted(found)).reshape(-1, 2)


@dataclass
class Shape:
    """What `specimen.py` offers by name. Its options replace all but the sheet."""

    sheet: Sheet | Outline
    roi: float  # height of the grid, about y = 0
    pull: float  # last displacement, mm
    pitch: float = 0.1618  # of the grid, mm, about
    size: float = 0.6  # of elements, mm
    size_at_cuts: float = 0.2

    def scaled(self, by: float) -> "Shape":
        lengths = {k: by * v for k, v in vars(self).items() if k != "sheet"}
        return replace(self, sheet=self.sheet.scaled(by), **lengths)


def _plate(sheet: Sheet) -> list[tuple[int, int]]:
    occ = gmsh.model.occ
    w, h = sheet.width, sheet.height
    plate = [(2, occ.addRectangle(-w / 2, -h / 2, 0, w, h))]
    tools = []
    for cut in sheet.cuts:
        swap = cut.ry > cut.rx  # gmsh wants the longer radius first
        radii = (cut.ry, cut.rx) if swap else (cut.rx, cut.ry)
        tool = (2, occ.addDisk(cut.x, cut.y, 0, *radii))
        angle = np.radians(cut.angle + (90 if swap else 0))
        occ.rotate([tool], cut.x, cut.y, 0, 0, 0, 1, angle)
        tools.append(tool)
    if tools:
        plate, _ = occ.cut(plate, tools)
    if len(plate) != 1:
        raise ValueError("the cuts divide the sheet")
    return plate


def _drawn(outline: Outline) -> list[tuple[int, float, float]]:
    """Draws an outline. Tags of its parts, each with its smallest radius and length."""
    occ = gmsh.model.occ
    wires, drawn = [], []
    for loop in outline.loops():
        curves = loop.curves()
        corners = [occ.addPoint(*curve[0], 0) for curve in curves]
        tags = []
        for part, curve, a, b in zip(
            loop.parts, curves, corners, [*corners[1:], corners[0]]
        ):
            length = float(np.hypot(*np.diff(curve, axis=0).T).sum())
            if isinstance(part, Line):
                tags.append(occ.addLine(a, b))
                drawn.append((tags[-1], np.inf, length))
                continue
            between = [occ.addPoint(*p, 0) for p in curve[1:-1]]
            tags.append(occ.addSpline([a, *between, b]))
            drawn.append((tags[-1], radius_of(curve), length))
        wires.append(occ.addCurveLoop(tags))
    occ.addPlaneSurface(wires)
    return drawn


def radius_of(curve: np.ndarray) -> float:
    """The smallest along points (n, 2) of a smooth curve, from circles through three."""
    a, b, c = curve[:-2], curve[1:-1], curve[2:]
    p, q, r = b - a, c - b, c - a
    twice_area = np.abs(p[:, 0] * q[:, 1] - p[:, 1] * q[:, 0])
    sides = np.hypot(*p.T) * np.hypot(*q.T) * np.hypot(*r.T)
    return float((sides / np.maximum(2 * twice_area, 1e-12)).min())


def _graded_at_cuts(size: float, size_at_cuts: float) -> None:
    curved = [
        t for d, t in gmsh.model.getEntities(1) if gmsh.model.getType(d, t) != "Line"
    ]
    field = gmsh.model.mesh.field
    field.add("Distance", 1)
    field.setNumbers(1, "CurvesList", curved)
    field.setNumber(1, "Sampling", 200)
    field.add("Threshold", 2)
    # Halving every element afterwards makes them all quadrilaterals.
    for name, value in {
        "InField": 1,
        "SizeMin": 2 * size_at_cuts,
        "SizeMax": 2 * size,
        "DistMin": 2 * size_at_cuts,
        "DistMax": 10 * size,
    }.items():
        field.setNumber(2, name, value)
    field.setAsBackgroundMesh(2)


def _graded(parts: list[tuple[int, float, float]], size: float, smallest: float):
    field, near = gmsh.model.mesh.field, []
    for tag, radius, length in parts:
        here = min(size, max(smallest, radius / ON_RADIUS), length / ON_PART)
        if np.isinf(radius) and here == size:
            continue  # a straight part of enough length
        distance, threshold = field.add("Distance"), field.add("Threshold")
        field.setNumbers(distance, "CurvesList", [tag])
        field.setNumber(distance, "Sampling", 200)
        # Halving every element afterwards makes them all quadrilaterals.
        for name, value in {
            "InField": distance,
            "SizeMin": 2 * here,
            "SizeMax": 2 * size,
            "DistMin": 2 * here,
            "DistMax": 2 * here + 6 * (size - here) + 1e-3,
        }.items():
            field.setNumber(threshold, name, value)
        near.append(threshold)
    least = field.add("Min")
    field.setNumbers(least, "FieldsList", near)
    field.setAsBackgroundMesh(least)


ON_RADIUS = 8  # elements in the length of a radius, where `size_at_cuts` allows
ON_PART = 4  # and along a part, else short ones between long ones get flat elements


def mesh(
    sheet: Sheet | Outline, size: float, size_at_cuts: float, order: int = 2
) -> Mesh:
    """Quadrilaterals with 8 nodes (or 4 for order 1), their sides following the cuts.
    They have `size_at_cuts` at all cuts of a sheet. In an outline they have an eighth of
    the radius at each curve, but at least `size_at_cuts` and at most `size`, and at most a
    quarter of the length of the part."""
    gmsh.initialize(interruptible=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        if isinstance(sheet, Outline):
            curves = _drawn(sheet)
            gmsh.model.occ.synchronize()
            _graded(curves, size, size_at_cuts)
        else:
            _plate(sheet)
            gmsh.model.occ.synchronize()
            _graded_at_cuts(size, size_at_cuts)
        for name, value in {
            "MeshSizeExtendFromBoundary": 0,
            "MeshSizeFromPoints": 0,
            "Algorithm": 8,
            "RecombineAll": 1,
            "SubdivisionAlgorithm": 1,
            "SecondOrderIncomplete": 1,
        }.items():
            gmsh.option.setNumber(f"Mesh.{name}", value)
        if isinstance(sheet, Outline):
            # The frontal one for quadrilaterals leaves almost flat corners at tight radii.
            gmsh.option.setNumber("Mesh.Algorithm", 6)
        gmsh.model.mesh.generate(2)
        gmsh.model.mesh.setOrder(order)

        tags, coordinates, _ = gmsh.model.mesh.getNodes()
        kind = {1: 3, 2: 16}[order]
        types, _, node_tags = gmsh.model.mesh.getElements(2)
        if list(types) != [kind]:
            raise ValueError("gmsh made other elements than quadrilaterals")
    finally:
        gmsh.finalize()

    elements = np.searchsorted(np.sort(tags), node_tags[0]).reshape(-1, 4 * order)
    nodes = coordinates.reshape(-1, 3)[np.argsort(tags), :2]
    used, elements = np.unique(elements, return_inverse=True)
    nodes, elements = nodes[used], elements.reshape(-1, 4 * order)
    a, b, c, d = (nodes[elements[:, i]] for i in range(4))
    p, q = c - a, d - b
    clockwise = p[:, 0] * q[:, 1] - p[:, 1] * q[:, 0] < 0
    turned = [0, 3, 2, 1, 7, 6, 5, 4][: 4 * order]
    elements[clockwise] = elements[clockwise][:, turned]
    h = sheet.height
    ends = (-h / 2, h / 2)
    if isinstance(sheet, Outline):
        ends = sheet.limits()[:, 1]
    held = [np.flatnonzero(np.abs(nodes[:, 1] - y) < 1e-6 * h) for y in ends]
    fixed = held[0][np.argmin(nodes[held[0], 0])]
    return Mesh(nodes, elements, *held, fixed)


def quality(model: Mesh) -> np.ndarray:
    """Scaled Jacobian of each element, from its corners: the smallest sine of an angle,
    1 for a rectangle, 0 or less for one which folds."""
    corners = model.nodes[model.elements[:, :4]]
    ahead = np.roll(corners, -1, 1) - corners
    behind = np.roll(corners, 1, 1) - corners
    cross = ahead[..., 0] * behind[..., 1] - ahead[..., 1] * behind[..., 0]
    lengths = np.hypot(*np.moveaxis(ahead, -1, 0)) * np.hypot(
        *np.moveaxis(behind, -1, 0)
    )
    return (cross / lengths).min(1)
