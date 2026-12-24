"""uv run --project scripts/fe --with pytest pytest scripts/fe/test_outline.py"""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from fe import Located
from mesh import Cut, Sheet, mesh, quality, radius_of
from outline import (
    Arc,
    Line,
    Loop,
    Outline,
    Spline,
    closed,
    coverage,
    mirrored,
    near_edge,
    point_areas,
    rounded,
)
from section_force import section_forces
from shapes import (
    D_CENTRE,
    FILLED,
    KEPT,
    OUTLINES,
    REMOVED,
    VIEWS,
    deep_notched,
    picture,
    region_for,
    width_of,
)
from specimen import SHAPES, edges, grid, row_widths, span

needs_ccx = pytest.mark.skipif(
    not (os.environ.get("CCX") or shutil.which("ccx")),
    reason="CalculiX is not installed",
)
FULL_SIZE = [
    "spline-notch",
    "d-specimen",
    "hourglass",
    "perforated-cross",
    "compliant",
]


# Outer edge, then hole.
PUBLISHED = [
    (82.5264, 79.2922),
    (80.7187, 93.4313),
    (75.9553, 107.314),
    (68.4732, 120.0886),
    (15.8299, 119.8161),
    (29.4434, 114.1314),
    (33.9725, 101.7232),
    (33.9725, 78.2154),
    (33.9725, 47.6298),
    (24.4615, 38.2303),
    (10.0649, 33.8583),
    (71.6313, 39.5962),
    (78.0946, 52.7748),
    (81.7648, 66.9851),
    (82.5342, 78.9609),
    (38.8009, 77.0559),
    (38.8549, 67.8786),
    (38.9092, 58.655),
    (42.6921, 52.3421),
    (47.8346, 59.91),
    (51.0005, 68.5073),
    (52.07, 77.47),
    (47.8346, 95.03),
    (42.6921, 102.5979),
    (38.9092, 96.285),
    (38.8009, 77.8841),
]


def area_of(polygon: np.ndarray) -> float:
    x, y = polygon.T
    return 0.5 * abs(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))


def area_of_elements(model) -> float:
    ring = model.nodes[model.elements[:, [0, 4, 1, 5, 2, 6, 3, 7]]]
    x, y = np.moveaxis(ring, -1, 0)
    # Three nodes on a side: the area under a parabola, not under two chords.
    corners = np.sum(
        x[:, ::2] * np.roll(y[:, ::2], -1, 1) - np.roll(x[:, ::2], -1, 1) * y[:, ::2]
    )
    all_ = np.sum(x * np.roll(y, -1, 1) - np.roll(x, -1, 1) * y)
    return 0.5 * (corners + 4 / 3 * (all_ - corners))


def region(name: str, pitch: float | None = None):
    shape = SHAPES[name]
    left, right = span(shape.sheet, shape.roi)
    x, y, pitch = grid(right - left, shape.roi, pitch or shape.pitch)
    return shape.sheet, x + (left + right) / 2, y, pitch


# ---------------------------------------------------------------- named sheets


def test_sheets_get_the_meshes_they_had_before_outlines():
    """Counts from before `outline.py`; 5918 is in studies/anisotropy_fe/log.md. gmsh gives
    `hole-notches` one of two meshes, also before."""
    before = {
        "double-notch": {(11487, 3678)},
        "deep-notched": {(18223, 5918)},
        "hole-notches": {(8402, 2710), (8426, 2718)},
        "paper-2017": {(11441, 3664)},
    }
    for name, counts in before.items():
        model = mesh(SHAPES[name].sheet, 1.0, 0.3)
        assert (len(model.nodes), len(model.elements)) in counts, name
        assert (SHAPES[name].size, SHAPES[name].size_at_cuts) == (0.6, 0.2)
        assert SHAPES[name].pitch == 0.1618
    tilted = Sheet(20, 30, [Cut(3, 1, 2, 4, 30), Cut(-10, 0, 3, 3)])
    model = mesh(tilted, 1.0, 0.4, 1)
    assert (len(model.nodes), len(model.elements)) == (1574, 1478)


def test_width_of_a_sheet_less_tilted_ellipses():
    sheet = Sheet(20, 30, [Cut(3, 1, 2, 4, 30), Cut(-10, 0, 3, 3), Cut(3.5, 2, 1, 1)])
    x = np.linspace(-10, 10, 400_001)
    for y in (-4.2, -1.0, 0.3, 2.5, 4.4, 9):
        out = np.zeros(len(x), bool)
        for cut in sheet.cuts:
            t = np.radians(cut.angle)
            a = (x - cut.x) * np.cos(t) + (y - cut.y) * np.sin(t)
            b = -(x - cut.x) * np.sin(t) + (y - cut.y) * np.cos(t)
            out |= (a / cut.rx) ** 2 + (b / cut.ry) ** 2 < 1
        width = np.diff(sheet.intervals(y)).sum()
        assert np.isclose(width, 20 * (~out).mean(), atol=3e-4)


def test_whole_cells_overstate_the_deep_notched_specimen():
    """0.14%, found in studies/anisotropy_fe/log.md from the force. The exact areas have none of it."""
    sheet = SHAPES["deep-notched"].sheet
    x, y, pitch = grid(45, 17.6, 0.14)
    inside = np.zeros(x.shape, bool)
    for row, height in enumerate(y[:, 0]):
        for a, b in sheet.intervals(height):
            inside[row] |= (x[row] > a) & (x[row] < b)
    share = coverage(sheet, edges(x[0], pitch), edges(y[:, 0], pitch))
    height = len(y) * pitch / 2
    angle = np.arcsin(height / 11)
    lost = 2 * 11**2 * (angle + np.sin(angle) * np.cos(angle))
    true = 45 * 2 * height - lost
    areas = point_areas(share, inside)
    assert np.isclose(pitch**2 * areas.sum(), true, rtol=1e-5)
    assert not areas[~inside].any()
    assert 0.0012 < inside.sum() * pitch**2 / true - 1 < 0.0016


# ------------------------------------------------------------------- outlines


def test_parts_of_a_loop():
    # A quarter of a ring and a spline through points of a parabola.
    loop = Loop(
        (2, 0), [Arc((0, 2), (0, 0)), Line((0, 1)), Arc((1, 0), (0, 0)), Line((2, 0))]
    )
    assert np.isclose(area_of(loop.polygon(0.01)), np.pi * 3 / 4, rtol=1e-4)
    x = np.linspace(1, -1, 41)
    cap = Loop((1, 0), [Spline([(a, 1 - a * a) for a in x[1:]]), Line((1, 0))])
    assert np.isclose(area_of(cap.polygon(0.01)), 4 / 3, rtol=1e-3)
    with pytest.raises(ValueError, match="radii"):
        Loop((2, 0), [Arc((0, 1.9), (0, 0)), Line((2, 0))]).polygon()
    with pytest.raises(ValueError, match="half circle"):
        Loop((2, 0), [Arc((-2, 0), (0, 0)), Line((2, 0))]).polygon()
    with pytest.raises(ValueError, match="ends at"):
        Loop((2, 0), [Line((0, 1)), Line((0, 0))]).polygon()


def test_rounded_corners():
    square = rounded([(0, 0, 1), (4, 0, 0), (4, 4, 0.5), (0, 4, 0)])
    lost = (1 - np.pi / 4) * (1 + 0.25)
    assert np.isclose(area_of(square.polygon(0.01)), 16 - lost, rtol=1e-4)


def test_mirrored_quarter():
    quarter = [Line((3, 1)), Arc((2, 0), (3, 0))]
    whole = Outline(closed(mirrored(*mirrored((3, 5), quarter, 1), 0)))
    assert whole.limits().tolist() == [[-3, -5], [3, 5]]
    assert np.isclose(area_of(whole.outer.polygon(0.01)), 60 - np.pi, rtol=1e-4)
    assert np.allclose(whole.intervals(0.0), [[-2, 2]], atol=1e-3)


def test_deep_notched_as_an_outline_is_the_sheet():
    outline, sheet = deep_notched(), SHAPES["deep-notched"].sheet
    for y in np.linspace(-37, 37, 23):
        assert np.allclose(outline.intervals(y), sheet.intervals(y), atol=1e-3)


@pytest.mark.parametrize("name", FULL_SIZE)
def test_shapes(name):
    shape = OUTLINES[name]
    outline = Outline.read(json.loads(json.dumps(shape.sheet.record())))
    model = mesh(outline, 2 * shape.size, 2 * shape.size_at_cuts)
    assert quality(model).min() > 0.25
    exact = area_of(outline.outer.polygon(0.01))
    exact -= sum(area_of(hole.polygon(0.01)) for hole in outline.holes)
    assert np.isclose(area_of_elements(model), exact, rtol=2e-4)
    low, high = outline.limits()[:, 1]
    assert np.allclose(model.nodes[model.bottom][:, 1], low)
    assert np.allclose(model.nodes[model.top][:, 1], high)
    # Both held ends run over the full width there.
    for end, y in ((model.bottom, low + 1e-6), (model.top, high - 1e-6)):
        held = np.ptp(model.nodes[end][:, 0])
        assert np.isclose(held, np.diff(outline.intervals(y)).sum(), atol=1e-3)
    # Upside down it is the same, so nothing pulls it out of its plane of symmetry.
    for y in np.linspace(0.01, high - 0.01, 60):
        assert np.allclose(outline.intervals(y), outline.intervals(-y), atol=1e-6)


@pytest.mark.parametrize("name", FULL_SIZE)
def test_every_row_of_the_region_is_a_whole_section(name):
    outline, x, y, pitch = region(name)
    model = mesh(outline, OUTLINES[name].size, OUTLINES[name].size_at_cuts)
    points = np.stack([x.ravel(), y.ravel()], 1)
    inside = Located(model, points).inside.reshape(x.shape)
    missed, wide = row_widths(outline, x, y, inside).T
    # The tips beside the spline notch are thinner than the pitch.
    assert missed.sum() <= (4 if name == "spline-notch" else 0)
    assert abs(wide).max() < 6 * pitch
    share = coverage(outline, edges(x[0], pitch), edges(y[:, 0], pitch))
    areas = point_areas(share, inside)
    assert np.isclose(areas.sum(), share.sum())
    assert areas.max() < 2.5
    half = len(y) * pitch / 2
    lines = np.linspace(-half, half, 20_001)
    middles = (lines[1:] + lines[:-1]) / 2
    exact = 2 * half * np.mean([np.diff(outline.intervals(v)).sum() for v in middles])
    assert np.isclose(pitch**2 * areas.sum(), exact, rtol=1e-4)
    assert 0.05 < near_edge(outline, x[inside], y[inside], 1.3).mean() < 0.5


@pytest.mark.parametrize("name", VIEWS)
def test_the_picture_holds_the_region_at_both_ends_of_the_test(name):
    shape, view = OUTLINES[name], VIEWS[name]
    seen = picture(shape, view)
    left, right = width_of(shape.sheet, shape.roi)
    half, subset = shape.roi / 2, 21 / 2 * seen.scale
    assert seen.left + subset < left and right + subset < seen.left + seen.wide
    assert seen.bottom + subset < -half
    assert half + view.stretch + subset < seen.bottom + seen.high
    assert sorted((seen.wide / seen.scale, seen.high / seen.scale)) == pytest.approx(
        [2048, 2448]
    )


@pytest.mark.parametrize("name", ["perforated-cross", "compliant", "deep-notched-tall"])
def test_regions_by_the_rule(name):
    """Sixteen rows beyond the edge of interest, in 90% of the picture and not less."""
    shape, view = OUTLINES[name], VIEWS[name]
    assert (shape.roi, shape.pitch) == region_for(shape.sheet, view)
    assert np.isclose(
        shape.roi / 2 - view.edge, (REMOVED + KEPT) * shape.pitch, atol=0.05
    )
    seen, (left, right) = picture(shape, view), width_of(shape.sheet, shape.roi)
    filled = max((right - left) / seen.wide, (shape.roi + view.stretch) / seen.high)
    assert FILLED - 0.01 < filled <= FILLED + 1e-9


def test_regions_which_the_user_kept():
    kept = {
        "spline-notch": (30, 0.12),
        "d-specimen": (100, 0.41),
        "hourglass": (30, 0.16),
    }
    for name, region in kept.items():
        assert (OUTLINES[name].roi, OUTLINES[name].pitch) == region
    # That of the hourglass leaves eight rows after eight are removed, too.
    glass = OUTLINES["hourglass"]
    assert glass.roi / 2 - VIEWS["hourglass"].edge > (REMOVED + KEPT) * glass.pitch


def test_the_tall_deep_notched_specimen_is_the_low_one():
    """Same sheet, so same mesh. The low one makes `data/yld2000_dn` and stays."""
    low, tall = SHAPES["deep-notched"], SHAPES["deep-notched-tall"]
    assert low.sheet == tall.sheet
    assert (low.roi, low.pull) == (17.6, 1.5)
    assert (tall.size, tall.size_at_cuts) == (1.0, 0.3)


def test_scaled_shapes():
    small, large = OUTLINES["hourglass"], OUTLINES["hourglass-x1.5"]
    assert np.allclose(large.sheet.limits(), 1.5 * small.sheet.limits())
    assert (large.roi, large.pull, large.size) == (
        45,
        1.5 * small.pull,
        1.5 * small.size,
    )
    assert np.allclose(
        large.sheet.intervals(6), 1.5 * small.sheet.intervals(4), atol=1e-3
    )


def test_d_specimen_goes_through_the_published_coordinates():
    """Some points of the outer edge and the hole, CC0,
    doi 10.25452/figshare.plus.25483534, D-Specimen-NominalGeometry.mat."""
    published = np.array(PUBLISHED) - (D_CENTRE, 77.47)
    outline = OUTLINES["d-specimen"].sheet
    assert near_edge(outline, *published.T, 0.03).all()
    # Between points 0.01 mm apart, so the distance is that to the curve within 1e-3.
    curves = [c for loop in outline.loops() for c in loop.curves(0.01) if len(c) > 2]
    for p in published:
        on_line = np.isclose(p[0] + D_CENTRE, 33.9725, atol=1e-4)
        on_line |= 38.79 < p[0] + D_CENTRE < 38.94
        if not on_line:
            distance = min(np.hypot(*(c - p).T).min() for c in curves)
            assert distance < 6e-3, p + (D_CENTRE, 77.47)


@pytest.mark.parametrize("name", ["perforated-cross", "compliant"])
def test_outlines_from_cad(name):
    """Parts meet without corners, which a wrong digit would make, and both axes are axes of
    symmetry."""
    outline = OUTLINES[name].sheet
    (x0, y0), (x1, y1) = outline.limits()
    size = {"perforated-cross": (30, 70), "compliant": (65.7, 140)}[name]
    assert np.allclose((x1 - x0, y1 - y0), size, atol=1e-3)
    assert len(outline.holes) == {"perforated-cross": 6, "compliant": 5}[name]
    for loop in outline.loops():
        curves = loop.curves(0.002)
        for one, two in zip(curves, [*curves[1:], curves[0]]):
            if np.allclose(np.abs(two[0]), (x1 if name != "compliant" else 11.25, y1)):
                continue  # corners of the held ends
            a, b = one[-1] - one[-2], two[1] - two[0]
            turn = np.arctan2(a[0] * b[1] - a[1] * b[0], a @ b)
            assert abs(np.degrees(turn)) < 1.5, two[0]
    for y in np.linspace(0.013, y1 - 0.01, 200):
        row = outline.intervals(y)
        assert np.allclose(row, -row[::-1, ::-1], atol=1e-6)
        assert np.allclose(row, outline.intervals(-y), atol=1e-6)


# Of quarter models, read from the CAD of both shapes: size, points where parts meet, and
# (radius, a point in the middle of the arc).
CAD = {
    "compliant": (
        (65.7, 140),
        [
            (11.25, 47.7085),
            (12.6092, 43.6463),
            (23.3754, 29.359),
            (27, 18.5263),
            (27.8158, 10.016),
            (32.85, 0),
            (6.5223, 0),
            (4.227, 5.0912),
            (0, 16.1641),
            (15.3, 4.275),
            (18.2683, 8.7105),
            (9.4298, 27.4623),
            (12.6, 6.975),
        ],
        [
            (0.9, (6.9104, 36.2995)),
            (2.25, (0, 16.1641)),
            (2.7, (18.647, 5.8339)),
            (18, (26.0698, 24.2378)),
            (5.4, (27.2079, 11.3858)),
            (6.75, (32.5901, 1.8551)),
            (6.75, (6.0085, 2.5831)),
        ],
    ),
}


@pytest.mark.parametrize("name", CAD)
def test_joints_and_radii_of_the_cad(name):
    size, joints, arcs = CAD[name]
    outline = OUTLINES[name].sheet
    assert np.allclose(outline.limits(), np.outer([-0.5, 0.5], size), atol=1e-4)
    curves = [c for loop in outline.loops() for c in loop.curves(0.01)]
    for sx, sy in ((1, 1), (-1, 1), (1, -1), (-1, -1)):
        for p in joints:
            ends = np.array([c[0] for c in curves])
            distance = np.hypot(*(ends - np.multiply(p, (sx, sy))).T).min()
            assert distance < 2e-4, (sx, sy, p)
        for radius, p in arcs:
            at = np.multiply(p, (sx, sy))
            distance, curve = min(
                ((np.hypot(*(c - at).T).min(), c) for c in curves if len(c) > 2),
                key=lambda pair: pair[0],
            )
            assert distance < 6e-3, (sx, sy, p)
            assert np.isclose(radius_of(curve), radius, rtol=2e-3), (sx, sy, p)


def test_printed_dimensions():
    """Those which the construction does not take as input."""
    cross = OUTLINES["perforated-cross"].sheet
    large, small, slot = (hole.polygon(0.01) for hole in cross.holes[:3])
    assert np.isclose(large[:, 0].max(), 6.7, atol=0.05)
    assert np.isclose(small[:, 0].max(), 4.3, atol=0.05)
    assert np.allclose([large[:, 1].max(), small[:, 1].min()], [28.1, 7.4], atol=0.04)
    assert np.allclose(np.ptp(slot, 0), [8, 3], atol=1e-3)
    glass = OUTLINES["hourglass"].sheet
    assert np.isclose(np.diff(glass.intervals(0.0)).sum(), 18.28, atol=0.01)
    corner = max(
        p[1]
        for p in (glass.outer.start, *(q.end for q in glass.outer.parts))
        if p[1] < 30
    )
    assert np.isclose(corner, 11.77, atol=0.02)
    notch = OUTLINES["spline-notch"].sheet
    assert np.allclose(notch.intervals(0.0), [[-6.19, 6.19]], atol=1e-3)


@needs_ccx
def test_force_in_a_shape_with_holes(tmp_path):
    """Elastic: the reaction, the force through sections, and the uniform virtual field
    with the exact areas agree."""
    script = Path(__file__).parent / "specimen.py"
    command = [sys.executable, script, "--shape", "hourglass", "--clamped"]
    command += ["--size", "1.5", "--size-at-cuts", "0.4", "--pitch", "0.25"]
    command += ["--steps", "1", "--pull", "0.005", "--threads", "1"]
    command += ["--output", tmp_path / "out", "--exact", tmp_path / "exact"]
    subprocess.run([*command, "--work", tmp_path / "work"], check=True)
    reaction, forces = section_forces(tmp_path / "work", [-13, -8, -0.4, 5, 11])
    assert np.allclose(forces, reaction, rtol=5e-3)

    def read(name):
        return np.genfromtxt(tmp_path / "exact" / name, delimiter=",")

    y = read("Y.csv")
    height = np.nanmax(y) - np.nanmin(y) + 0.25
    work = np.nansum(read("stress/c22/0.csv") * read("area.csv")) / height
    assert np.isclose(work, reaction[0], rtol=2e-3)


def test_noise_takes_the_pixel_size_from_the_grid(tmp_path):
    folder = tmp_path / "in"
    x, y = np.meshgrid(np.arange(12) * 0.18, np.arange(10) * 0.18)
    for path, values in {
        "X.csv": x,
        "Y.csv": y,
        "Ux/0.csv": 0 * x,
        "Uy/0.csv": 0 * x,
    }.items():
        (folder / path).parent.mkdir(parents=True, exist_ok=True)
        np.savetxt(folder / path, values, delimiter=",")
    (folder / "FGlob.csv").write_text("1\n")
    (folder / "model.json").write_text(json.dumps({"pitch": 0.18}))

    def noise(out, *options):
        script = Path(__file__).parent / "noise.py"
        command = [
            sys.executable,
            script,
            "--input",
            folder,
            "--output",
            tmp_path / out,
        ]
        subprocess.run([*command, "--step", "9", *options], check=True)
        return np.genfromtxt(tmp_path / out / "Ux/0.csv", delimiter=",")

    grid = noise("a", "--seed", "1", "--mm-per-pixel", "grid")
    assert np.allclose(grid, noise("b", "--seed", "1", "--mm-per-pixel", "0.02"))
    assert not np.allclose(grid, noise("c", "--seed", "2", "--mm-per-pixel", "0.02"))
