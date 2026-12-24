"""Specimens other than notched sheets, for a machine which pulls along y.

Every dimension has its source here: [P] printed in the source, [C] published
coordinates, [F] measured by us in a figure of the source, with the error we expect, [A]
our assumption. `studies/specimens/specimen-shapes.md` has drawings and comments. The
measurements were made on 2026-12-24 in the figures of the open access PDFs, scaled by
the printed dimensions.
"""

import numpy as np
from mesh import Shape
from outline import Arc, Line, Loop, Outline, Spline, closed, mirrored, rounded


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


# The scaled ones have about the ratio of radius to thickness of the source when cut from
# our 1.5 mm sheet: 1.2, 1.0 and 0.68 mm there. In plane stress a scaled shape has the
# strains of the first at a pull scaled too, so it needs no FE run of its own.
#
# Pull: a largest strain of 20 to 26%, near the uniform elongation of DC04, by short runs
# on coarse meshes with von Mises. The force still rises there.
#
# Pitch: 9 pixels, with the region filling 90% of the longer or shorter side of 2448 x 2048
# pixels, whichever is the tighter. The real DN-45-3 has about that (0.14 mm).
def _shape(outline: Outline, roi: float, pull: float, **sizes) -> Shape:
    rows = [outline.intervals(y) for y in np.linspace(-0.5, 0.5, 201) * roi]
    wide = max(r[-1, 1] for r in rows) - min(r[0, 0] for r in rows)
    short, long = sorted((wide, roi))
    pitch = 9 * max(long / (0.9 * 2448), short / (0.9 * 2048))
    return Shape(outline, roi, pull, round(pitch, 2), **sizes)


OUTLINES = {
    "spline-notch": _shape(spline_notch(), 30, 1.1, size=0.6, size_at_cuts=0.15),
    "d-specimen": _shape(d_specimen(), 100, 5.0, size=1.0, size_at_cuts=0.3),
    "hourglass": _shape(hourglass(), 30, 2.0, size=0.6, size_at_cuts=0.125),
    "perforated-cross": _shape(perforated_cross(), 26, 1.6, size=0.5, size_at_cuts=0.1),
}
for name, by in {
    "spline-notch": 1.25,
    "hourglass": 1.5,
    "perforated-cross": 2.2,
}.items():
    OUTLINES[f"{name}-x{by:g}"] = OUTLINES[name].scaled(by)
