"""Meshes of rectangular sheets with elliptical cuts."""

from dataclasses import dataclass

import gmsh
import numpy as np
from fe import Mesh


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


def mesh(sheet: Sheet, size: float, size_at_cuts: float, order: int = 2) -> Mesh:
    """Quadrilaterals with 8 nodes (or 4 for order 1), their sides following the cuts."""
    gmsh.initialize(interruptible=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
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
        occ.synchronize()

        curved = [
            t
            for d, t in gmsh.model.getEntities(1)
            if gmsh.model.getType(d, t) != "Line"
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
        for name, value in {
            "MeshSizeExtendFromBoundary": 0,
            "MeshSizeFromPoints": 0,
            "Algorithm": 8,
            "RecombineAll": 1,
            "SubdivisionAlgorithm": 1,
            "SecondOrderIncomplete": 1,
        }.items():
            gmsh.option.setNumber(f"Mesh.{name}", value)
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
    held = [np.flatnonzero(np.abs(nodes[:, 1] - y) < 1e-6 * h) for y in (-h / 2, h / 2)]
    fixed = held[0][np.argmin(nodes[held[0], 0])]
    return Mesh(nodes, elements, *held, fixed)
