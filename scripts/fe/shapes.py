"""Specimens other than notched sheets, for a machine which pulls along y.

Every dimension has its source here: [P] printed in the source, [C] published
coordinates, [D] CAD of the author of this project, [F] measured by us in a figure of the
source, with the error we expect, [A] our assumption. `studies/specimens/specimen-shapes.md` has drawings and comments. The
measurements were made on 2026-12-24 in the figures of the open access PDFs, scaled by
the printed dimensions.
"""

from dataclasses import dataclass

import numpy as np
from mesh import Cut, Shape, Sheet
from outline import Arc, Line, Loop, Outline, Spline, closed, mirrored, rounded


def deep_notched() -> Outline:
    """The baseline, `deep-notched` of `specimen.py`, as an outline. For drawings and
    comparison: the FE model of issues 28 and 44 is made from the sheet with two cuts."""
    quarter = [Line((22.5, 11)), Arc((11.5, 0), (22.5, 0))]
    return Outline(closed(mirrored(*mirrored((22.5, 37.5), quarter, 1), 0)))


def spline_notch() -> Outline:
    """Test C of Zhang et al. 2022, doi 10.1016/j.ijsolstr.2022.111543, Fig. 3a; the same
    lengths in Table 4 of doi 10.1016/j.ijmecsci.2021.106891.

    [P] whole length 138, heads 30 wide, middle 22 wide, R4 at the heads; heads 30 long
    (Fig. 1a of the second). The notch is a cubic spline through points at 90, 60, 30 and
    0 degrees from the pull axis to the horizontal, at 2.87, 7.23, 7.23 and 4.81 mm from
    the middle of the edge.
    [A] The spline: natural ends, over chord length, one curve for the whole notch. The
    papers say "cubic splines" only. The curve drawn in Fig. 3a differs from it by 0.07 mm
    on average, 95% below 0.20 mm; that is our error estimate between the points."""
    angles = np.radians([90, 60, 30, 0, -30, -60, -90])
    lengths = np.array([2.87, 7.23, 7.23, 4.81, 7.23, 7.23, 2.87])
    x, y = 11 - lengths * np.cos(angles), lengths * np.sin(angles)
    notch = [(float(a), float(b)) for a, b in zip(x, y)]
    right = [Line((15, 39)), Arc((11, 35), (15, 35)), Line(notch[0]), Spline(notch[1:])]
    right += [Line((11, -35)), Arc((15, -39), (15, -35)), Line((15, -69))]
    return Outline(closed(mirrored((15, 69), right, 0)))


D_CENTRE = 36.5125  # middle of the heads from the left edge of the specimen


def d_specimen() -> Outline:
    """D specimen of Jones et al. 2024, doi 10.1038/s41597-024-03949-y; coordinates and
    drawing (Fig. S-1) in the data set, CC0, doi 10.25452/figshare.plus.25483534.

    [C] everything between the grips. The published points lie on ellipses, lines and
    circles which are used here, with the joints from the coordinates.
    [P] the grips begin 52.07 mm from the middle ("approximate location").
    [A] The model goes on for 3 mm into the grips. The notch at the head ends just at the
    grips, almost parallel to them, which would leave a sliver of 9 degrees."""
    held = 52.07 + 3

    def ellipse(a, b, start, end):
        """Points from (x, y) to (x, y), without the first."""
        t = [np.arctan2(y / b, x / a) for x, y in (start, end)]
        t = np.linspace(*t, 61)[1:]
        return Spline([(float(a * np.cos(s)), float(b * np.sin(s))) for s in t])

    notch, fillet, slot = (68.8152, 42.0884), (32.8825, 34.4653), (43.4842, 24.4512)
    arm = 33.9725  # left edge of the thin arm; the right one widens it a little
    upper = [
        ellipse(82.55, 76.2, (82.55, 0), notch),
        Arc((73.025, 52.07), (73.9738, 45.7913)),
        Line((73.025, held)),
        Line((0, held)),
        Line((0, 44.45)),
        ellipse(52.07, 44.45, (0, 44.45), fillet),
        Arc((arm, 32.3798), (31.4325, 32.3798)),
        Line((arm, 0)),
    ]
    hole = [
        ellipse(52.07, 44.45, (52.07, 0), slot),
        Arc((38.9333, 22.9144), (41.4732, 22.8995)),
        Line((38.7985, 0)),
    ]
    loops = [
        closed(mirrored(p[0], p[1], 1))
        for p in (((82.55, 0), upper), ((52.07, 0), hole))
    ]
    outer, inner = (loop.moved(1, -D_CENTRE) for loop in loops)
    return Outline(outer, [inner])


def hourglass() -> Outline:
    """Hourglass of Nishiwaki, Tsutamori and Hu 2025, doi 10.1088/1742-6596/3104/1/012032,
    Fig. 2.

    [P] width 40; R3 at the neck; arms at 55 degrees through (5, 0), with edges 11 degrees
    to either side; holes 9.5 high, 5 apart.
    [F] The outer edge meets y = 0 at x = 7.82, so the neck is at 9.14 and the edge of the
    sheet begins at y = 11.76 (measured: 11.77). The sides of the hole meet y = 0 at 2.84.
    Radii in the holes 2.0 (near the middle) and 1.0. Error 0.05 mm for lengths, 0.1 mm for
    the two radii. Both edges at 44 and 66 degrees were confirmed within 0.1 degrees.
    [F] 70 mm between the grips, from the FE model in Fig. 3, within 2 mm: the drawing is
    broken off there."""
    outer, side = 7.82, 2.84
    shoulder = (20 - outer) * np.tan(np.radians(44))
    right = [
        (20, -35, 0),
        (20, -shoulder, 0),
        (outer, 0, 3),
        (20, shoulder, 0),
        (20, 35, 0),
    ]
    left = [(-x, y, r) for x, y, r in reversed(right)]

    def at(y):
        return side + y / np.tan(np.radians(66))

    hole = rounded(
        [(at(2.5), 2.5, 2), (at(12), 12, 1), (-at(12), 12, 1), (-at(2.5), 2.5, 2)]
    )
    return Outline(rounded(right + left), [hole, hole.moved(-1)])


def touching(c1, r1, c2, r2, near) -> np.ndarray:
    """The point at distances `r1` and `r2` from two centres which is nearer to `near`:
    the centre of a fillet of radius r between circles, for distances R + r or R - r."""
    c1, c2 = np.array(c1, float), np.array(c2, float)
    d = np.hypot(*(c2 - c1))
    along = (c2 - c1) / d
    a = (d**2 + r1**2 - r2**2) / (2 * d)
    h = np.sqrt(r1**2 - a**2) * np.array([-along[1], along[0]])
    both = c1 + a * along + h, c1 + a * along - h
    return min(both, key=lambda p: np.hypot(*(p - near)))


def on_circle(centre, radius, towards) -> tuple[float, float]:
    centre = np.array(centre, float)
    d = np.array(towards, float) - centre
    return tuple(centre + radius * d / np.hypot(*d))


def perforated_cross() -> Outline:
    """Macek, Starman, Mole and Halilovic 2020, doi 10.3390/met10040542, Fig. 2.

    [P] 30 x 70; slots 8 x 3 from x = 5 to 13; R3.5 round the outer bridges, 2 wide; R1;
    R8; small holes from y = 7.4 to 10.8, up to x = 4.3; large holes from y = 14.8 to 28.1,
    up to x = 6.7.
    [F] Everything else about the holes: arcs fitted to the printed curves (within 0.01 mm
    of the line, which is 0.2 mm thick), so 0.05 mm for positions; the fillets 0.41, 0.48
    and 0.55 within 0.1; the tip of the small hole, 0.85, within 0.4. The centre of R8 at
    y = 12.0 within 0.05. The straight edge between R8 and R1 is at 45 degrees (measured
    44.5).
    [A] Held at the ends of the drawing. The paper gives no grips: "equal to the standard
    uniaxial tensile test". The large holes end 6.9 mm from the ends."""
    # Outer edge, from the top right corner to the middle of the outer bridge.
    big, slope = np.array([7.0, 12.0]), np.array([1.0, -1.0]) / np.sqrt(2)
    leaves = big + 8 * slope
    # R1 touches this straight edge and the circle of R3.5 about (11.5, 0).
    offset = leaves + slope
    along = np.array([1.0, 1.0]) / np.sqrt(2)
    to = np.array([11.5, 0]) - offset
    s = to @ along + np.sqrt(4.5**2 - (to @ slope) ** 2)
    small = offset + s * along
    quarter = [
        Line((15, 12)),
        Arc(tuple(leaves), tuple(big)),
        Line(tuple(small - slope)),
        Arc(on_circle((11.5, 0), 3.5, small), tuple(small)),
        Arc((15, 0), (11.5, 0)),
    ]
    outer = closed(mirrored(*mirrored((15, 35), quarter, 1), 0))

    slot = Loop(
        (6.5, 1.5),
        [
            Line((11.5, 1.5)),
            Arc((13, 0), (11.5, 0)),
            Arc((11.5, -1.5), (11.5, 0)),
            Line((6.5, -1.5)),
            Arc((5, 0), (6.5, 0)),
            Arc((6.5, 1.5), (6.5, 0)),
        ],
    )

    # Large hole: tip, side curving in, side curving out, corner, bottom.
    inwards, r_in = (6.127, 30.189), 6.167
    outwards = (-3.284, 17.037)
    r_out = np.hypot(6.127 + 3.284, 30.189 - 17.037) - r_in
    bottom, r_bottom = (0, 0.25), 14.55
    # A circle about (0, 28.1 - r) which touches the first arc.
    d = inwards[1] - 28.1
    tip = (inwards[0] ** 2 + d**2 - r_in**2) / (2 * (r_in - d))
    corner = touching(outwards, r_out - 0.41, bottom, r_bottom + 0.41, (5.86, 14.13))
    large = [
        Arc(on_circle(inwards, r_in, (0, 28.1 - tip)), (0, 28.1 - tip)),
        Arc(on_circle(inwards, r_in, outwards), inwards),
        Arc(on_circle(outwards, r_out, corner), outwards),
        Arc(on_circle(bottom, r_bottom, corner), tuple(corner)),
        Arc((0, 14.8), bottom),
    ]

    # Small hole: top, corner, side, tip.
    top, r_top = (0, 27.4), 16.6
    side, r_side = (-8.892, 23.947), 18.89
    corner = touching(top, r_top + 0.55, side, r_side - 0.55, (3.79, 10.71))
    # A circle about (0, 7.4 + r) inside the arc of the side.
    d = side[1] - 7.4
    tip = (r_side**2 - side[0] ** 2 - d**2) / (2 * (r_side - d))
    small_hole = [
        Arc(on_circle(top, r_top, corner), top),
        Arc(on_circle(side, r_side, corner), tuple(corner)),
        Arc(on_circle(side, r_side, (0, 7.4 + tip)), side),
        Arc((0, 7.4), (0, 7.4 + tip)),
    ]
    holes = [
        closed(mirrored((0, 28.1), large, 0)),
        closed(mirrored((0, 10.8), small_hole, 0)),
    ]
    holes.append(slot)
    return Outline(outer, holes + [hole.moved(-1) for hole in holes])


def compliant() -> Outline:
    """Topology-optimised specimen of Barroqueiro et al. 2020,
    doi 10.1016/j.ijmecsci.2020.105764, Fig. 11.

    [D] everything: the user's CAD, the shape of the paper at a scale of 0.45 with longer
    grips. The file is not in this repository; coordinates in issue #54.
    [A] Held at the ends, 140 mm apart. The pin holes of the CAD, 12 mm wide at (0, 58) and
    (0, -58) inside the grips, are left out, as in the user's Abaqus model."""
    quarter = [
        Arc((31.8303, 3.5674), (26.1, 0)),
        Line((27.8158, 10.016)),
        Arc((27, 12.8699), (32.4, 12.8699)),
        Line((27, 18.5263)),
        Arc((23.3754, 29.359), (9, 18.5263)),
        Line((12.6092, 43.6463)),
        Arc((11.25, 47.7085), (18, 47.7085)),
        Line((11.25, 70)),
    ]
    central = [
        Arc((4.5452, 4.773), (-0.2277, 0)),
        Line((4.227, 5.0912)),
        Arc((2.25, 9.8641), (9, 9.8641)),
        Line((2.25, 13.9141)),
        Arc((0, 16.1641), (0, 13.9141)),
    ]
    slanted = Loop(
        (15.3, 4.275),
        [
            Line((16.2, 4.275)),
            Arc((18.2683, 8.7105), (16.2, 6.975)),
            Line((15.5348, 11.9682)),
            Arc((13.9483, 14.741), (22.4292, 17.7533)),
            Line((9.4298, 27.4623)),
            Arc((9.0474, 28.9118), (17.9107, 30.4747)),
            Line((7.8753, 35.5593)),
            Arc((6.089, 35.403), (6.989, 35.403)),
            Line((6.089, 26.853)),
            Arc((7.3745, 22.2177), (15.089, 26.853)),
            Line((11.3145, 15.6603)),
            Arc((12.6, 11.025), (3.6, 11.025)),
            Line((12.6, 6.975)),
            Arc((15.3, 4.275), (15.3, 6.975)),
        ],
    )
    outer = closed(mirrored(*mirrored((32.85, 0), quarter, 0), 1))
    middle = closed(mirrored(*mirrored((6.5223, 0), central, 0), 1))
    sides = [slanted, slanted.flipped(0), slanted.moved(-1), slanted.flipped(1)]
    return Outline(outer, [middle, *sides])


# The camera: pixels along its longer and shorter side, which may lie along the pull. The
# part of a side which the region fills at most, at any load step. Pixels between points.
CAMERA, FILLED, STEP = (2448, 2048), 0.9, 9
# Rows beyond the outermost edge of interest: those to be removed at a loaded end after the
# fit (`--ends 8`), and as many which stay. Eight rows are half the window of the local fit
# (three times its sigma of 2.65 points), so the points at that edge keep a whole window.
REMOVED = KEPT = 8


@dataclass(frozen=True)
class View:
    """What decides on region and picture, mm."""

    # Height from the middle of the outermost edge of interest: end of a notch, hole or slot.
    edge: float
    # Largest movement of the upper end of the region along the pull, from FE by
    # `regions.py`: Yld2000-2D, 45 degrees, at the pull of the shape. The lower end moves
    # up by 0.0 to 0.4 mm, so the picture must hold it where it starts.
    stretch: float


def pitch_for(wide: float, high: float) -> float:
    """The smallest for which `wide` x `high` mm fill `FILLED` of the picture."""
    sides = zip(sorted((wide, high)), sorted(CAMERA))
    return STEP * max(mm / (FILLED * pixels) for mm, pixels in sides)


def width_of(shape: Sheet | Outline, roi: float) -> tuple[float, float]:
    """Left and right end of the grid. That of a sheet has its full width."""
    if isinstance(shape, Sheet):
        return -shape.width / 2, shape.width / 2
    rows = [shape.intervals(y) for y in np.linspace(-0.5, 0.5, 201) * roi]
    return min(r[0, 0] for r in rows), max(r[-1, 1] for r in rows)


def region_for(shape: Sheet | Outline, view: View) -> tuple[float, float]:
    """Height and pitch. A row is as high as the pitch, which depends on the height."""
    pitch = 0.1
    for _ in range(100):
        roi = 2 * (view.edge + (REMOVED + KEPT) * pitch)
        left, right = width_of(shape, roi)
        pitch = pitch_for(right - left, roi + view.stretch)
    return round(roi, 1), round(pitch + 5e-4, 3)


@dataclass(frozen=True)
class Picture:
    """The field of view in the axes of the undeformed specimen, mm. The camera does not
    move; it looks at the middle of all that the region covers during the test."""

    left: float
    bottom: float
    wide: float
    high: float
    scale: float  # mm per pixel


def picture(shape: Shape, view: View) -> Picture:
    scale = shape.pitch / STEP
    left, right = width_of(shape.sheet, shape.roi)
    low, high = -shape.roi / 2, shape.roi / 2 + view.stretch
    sides = sorted(CAMERA, reverse=right - left > high - low)
    wide, tall = (scale * pixels for pixels in sides)
    return Picture(
        (left + right - wide) / 2, (low + high - tall) / 2, wide, tall, scale
    )


# The scaled ones have about the ratio of radius to thickness of the source when cut from
# our 1.5 mm sheet: 1.2, 1.0 and 0.68 mm there. In plane stress a scaled shape has the
# strains of the first at a pull scaled too, so it needs no FE run of its own.
#
# Pull: a largest strain of 20 to 27% with Yld2000-2D at 45 degrees, near the uniform
# elongation of DC04. The force still rises there.
#
# Regions: `region_for`. The user kept those of the spline notch and the D (issue 54), and
# that of the hourglass is a little higher than the rule asks. Their pitch follows from the
# region at the start, rounded to 0.01 mm; the picture holds them at the last step too.
VIEWS = {
    "spline-notch": View(6.3, 1.07),
    "d-specimen": View(45.7, 5.00),
    "hourglass": View(12.0, 1.75),
    "perforated-cross": View(12.03, 1.47),
    "compliant": View(36.3, 3.26),
    "deep-notched-tall": View(11.0, 2.60),
}


def _planned(name: str, outline: Sheet | Outline, pull: float, **sizes) -> Shape:
    roi, pitch = region_for(outline, VIEWS[name])
    return Shape(outline, roi, pull, pitch, **sizes)


def _kept(outline: Outline, roi: float, pull: float, **sizes) -> Shape:
    left, right = width_of(outline, roi)
    return Shape(outline, roi, pull, round(pitch_for(right - left, roi), 2), **sizes)


OUTLINES = {
    "spline-notch": _kept(spline_notch(), 30, 1.1, size=0.6, size_at_cuts=0.15),
    "d-specimen": _kept(d_specimen(), 100, 5.0, size=1.0, size_at_cuts=0.3),
    "hourglass": _kept(hourglass(), 30, 1.75, size=0.6, size_at_cuts=0.125),
    "perforated-cross": _planned(
        "perforated-cross", perforated_cross(), 1.6, size=0.5, size_at_cuts=0.1
    ),
    "compliant": _planned("compliant", compliant(), 3.6, size=0.8, size_at_cuts=0.1125),
    # The FE model and mesh of `deep-notched` in `specimen.py`, seen as in the user's
    # papers with the whole notch. That one keeps the lower region of the measured data
    # and of `data/yld2000_dn`.
    "deep-notched-tall": _planned(
        "deep-notched-tall",
        Sheet(45.0, 75.0, [Cut(-22.5, 0, 11, 11), Cut(22.5, 0, 11, 11)]),
        2.7,
        size=1.0,
        size_at_cuts=0.3,
    ),
}
for name, by in {
    "spline-notch": 1.25,
    "hourglass": 1.5,
    "perforated-cross": 2.2,
}.items():
    OUTLINES[f"{name}-x{by:g}"] = OUTLINES[name].scaled(by)
