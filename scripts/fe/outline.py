"""Outlines of lines, arcs and splines, with holes, and what a grid of points makes of
them: which width each row has, and how much of each cell is material. In mm."""

from dataclasses import asdict, dataclass, field

import numpy as np
from scipy.interpolate import CubicSpline

CLOSED = 1e-6  # mm, between the ends of parts which should meet
ROUND = 2e-3  # mm, between the distances of both ends of an arc from its centre


@dataclass
class Line:
    end: tuple[float, float]


@dataclass
class Arc:
    """Of a circle about `centre`, the shorter way round, so below 180 degrees."""

    end: tuple[float, float]
    centre: tuple[float, float]


@dataclass
class Spline:
    """Natural cubic through the start and `points`, over the length of its chords. The
    last point is its end."""

    points: list[tuple[float, float]]


PARTS = {"line": Line, "arc": Arc, "spline": Spline}


@dataclass
class Loop:
    """A closed curve: parts which each begin where the one before ends."""

    start: tuple[float, float]
    parts: list[Line | Arc | Spline]

    def curves(self, step: float = 0.05) -> list[np.ndarray]:
        """Points (n, 2) along each part, both ends included: two for a line, else about
        `step` mm apart, and never more than 2 degrees on an arc."""
        found, start = [], np.array(self.start, float)
        for part in self.parts:
            if isinstance(part, Line):
                points = np.array([start, part.end], float)
            elif isinstance(part, Arc):
                points = _arc(start, np.array(part.end, float), part.centre, step)
            else:
                points = _spline(np.array([start, *part.points], float), step)
            found.append(points)
            start = points[-1]
        if np.hypot(*(start - self.start)) > CLOSED:
            raise ValueError(f"the loop from {self.start} ends at {tuple(start)}")
        return found

    def polygon(self, step: float = 0.05) -> np.ndarray:
        """Corners (n, 2), the first not repeated."""
        return np.concatenate([c[:-1] for c in self.curves(step)])

    def moved(self, scale: float, x: float = 0.0, y: float = 0.0) -> "Loop":
        """Scaled about the origin, then shifted."""

        return self._mapped(lambda p: (scale * p[0] + x, scale * p[1] + y))

    def flipped(self, axis: int) -> "Loop":
        """Its mirror image; `axis` is the coordinate which changes its sign."""

        return self._mapped(lambda p: _flip(p, axis))

    def _mapped(self, at) -> "Loop":
        parts = []
        for part in self.parts:
            if isinstance(part, Line):
                parts.append(Line(at(part.end)))
            elif isinstance(part, Arc):
                parts.append(Arc(at(part.end), at(part.centre)))
            else:
                parts.append(Spline([at(p) for p in part.points]))
        return Loop(at(self.start), parts)


def _flip(p, axis: int) -> tuple[float, float]:
    return tuple(-v if i == axis else v for i, v in enumerate(p))


def _arc(start, end, centre, step):
    a, b = start - centre, end - centre
    radius = np.hypot(*a)
    if abs(np.hypot(*b) - radius) > ROUND:
        raise ValueError(f"an arc about {centre} has radii {radius}, {np.hypot(*b)}")
    turn = np.arctan2(a[0] * b[1] - a[1] * b[0], a @ b)
    if abs(turn) > np.radians(179.9):
        raise ValueError(f"split the half circle about {centre}")
    count = 1 + max(int(np.ceil(abs(turn) * radius / step)), int(abs(turn) / 0.035) + 1)
    s = np.linspace(0, 1, count)
    angle = np.arctan2(a[1], a[0]) + turn * s
    r = radius + (np.hypot(*b) - radius) * s
    points = centre + r[:, None] * np.stack([np.cos(angle), np.sin(angle)], 1)
    points[[0, -1]] = start, end
    return points


def _spline(through, step):
    lengths = np.r_[0, np.cumsum(np.hypot(*np.diff(through, axis=0).T))]
    curve = CubicSpline(lengths, through, bc_type="natural")
    points = curve(np.linspace(0, lengths[-1], 1 + int(np.ceil(lengths[-1] / step))))
    points[[0, -1]] = through[[0, -1]]
    return points


@dataclass
class Outline:
    """A sheet pulled along y at its two straight ends, which are its lowest and highest
    lines. The origin is the middle of the region of the grid."""

    outer: Loop
    holes: list[Loop] = field(default_factory=list)

    def loops(self) -> list[Loop]:
        return [self.outer, *self.holes]

    def limits(self) -> np.ndarray:
        """[[lowest x, y], [highest x, y]]"""
        points = self.outer.polygon()
        return np.array([points.min(0), points.max(0)])

    @property
    def width(self) -> float:
        return float(np.ptp(self.limits()[:, 0]))

    @property
    def height(self) -> float:
        return float(np.ptp(self.limits()[:, 1]))

    def scaled(self, by: float) -> "Outline":
        return Outline(self.outer.moved(by), [hole.moved(by) for hole in self.holes])

    def intervals(self, y: float) -> np.ndarray:
        """Where the line at height `y` runs in material: (n, 2), from left to right."""
        if not hasattr(self, "_edges"):
            rings = [loop.polygon(0.02) for loop in self.loops()]
            self._edges = (
                np.concatenate(rings),
                np.concatenate([np.roll(ring, -1, 0) for ring in rings]),
            )
        a, b = self._edges
        crosses = (a[:, 1] > y) != (b[:, 1] > y)
        a, b = a[crosses], b[crosses]
        x = a[:, 0] + (y - a[:, 1]) / (b[:, 1] - a[:, 1]) * (b[:, 0] - a[:, 0])
        return np.sort(x).reshape(-1, 2)

    def span(self, roi: float) -> tuple[float, float]:
        """Left and right end of the material in the region of height `roi`."""
        rows = [self.intervals(y) for y in np.linspace(-0.5, 0.5, 2001) * roi]
        return min(r[0, 0] for r in rows), max(r[-1, 1] for r in rows)

    def record(self) -> dict:
        """For JSON; `Outline.read` is the way back."""

        def loop(it: Loop) -> dict:
            names = {kind: name for name, kind in PARTS.items()}
            parts = [{"kind": names[type(p)], **asdict(p)} for p in it.parts]
            return {"start": it.start, "parts": parts}

        return {"outer": loop(self.outer), "holes": [loop(h) for h in self.holes]}

    @staticmethod
    def read(record: dict) -> "Outline":
        def loop(it: dict) -> Loop:
            parts = [
                PARTS[p["kind"]](**{k: v for k, v in p.items() if k != "kind"})
                for p in it["parts"]
            ]
            return Loop(it["start"], parts)

        return Outline(loop(record["outer"]), [loop(h) for h in record["holes"]])


def mirrored(start, parts: list, axis: int) -> tuple[tuple[float, float], list]:
    """A path, then its mirror image backwards, with a line between if there is a gap.
    `axis` is the coordinate which changes its sign. An outline symmetric about both axes
    needs a quarter: mirror it twice, then `closed`."""

    def flip(p):
        return _flip(p, axis)

    back, starts = [], [start]
    for part in parts:
        starts.append(part.points[-1] if isinstance(part, Spline) else part.end)
    for part, begin in zip(reversed(parts), reversed(starts[:-1])):
        if isinstance(part, Line):
            back.append(Line(flip(begin)))
        elif isinstance(part, Arc):
            back.append(Arc(flip(begin), flip(part.centre)))
        else:
            back.append(Spline([flip(p) for p in [*part.points[-2::-1], begin]]))

    gap = abs(starts[-1][axis]) > CLOSED
    return start, [*parts, *([Line(flip(starts[-1]))] if gap else []), *back]


def closed(path: tuple[tuple[float, float], list]) -> Loop:
    """With a line back to the start if the path does not end there."""
    start, parts = path
    last = parts[-1].points[-1] if isinstance(parts[-1], Spline) else parts[-1].end
    gap = np.hypot(last[0] - start[0], last[1] - start[1]) > CLOSED
    return Loop(start, [*parts, Line(start)] if gap else parts)


def rounded(corners: list[tuple[float, float, float]]) -> Loop:
    """A closed polygon of corners (x, y, radius), radius 0 for a sharp one."""
    points = np.array(corners, float)
    path = []
    for before, (x, y, r), after in zip(
        np.roll(points, 1, 0), points, np.roll(points, -1, 0)
    ):
        here = np.array([x, y])
        if r == 0:
            path.append(Line((x, y)))
            continue
        a, b = before[:2] - here, after[:2] - here
        a, b = a / np.hypot(*a), b / np.hypot(*b)
        half = 0.5 * np.arccos(np.clip(a @ b, -1, 1))
        middle = (a + b) / np.hypot(*(a + b))
        centre = here + r / np.sin(half) * middle
        path.append(Line(tuple(here + r / np.tan(half) * a)))
        path.append(Arc(tuple(here + r / np.tan(half) * b), tuple(centre)))
    return Loop(path[-1].end, path)


def coverage(shape, x: np.ndarray, y: np.ndarray, lines: int = 32) -> np.ndarray:
    """Share of material (rows, columns) in cells with edges at `x` and `y`, both
    ascending. `shape` has `intervals`. Exact along x, by `lines` heights in each row."""
    share = np.zeros((len(y) - 1, len(x) - 1))
    for row in range(len(y) - 1):
        for k in range(lines):
            height = y[row] + (k + 0.5) / lines * (y[row + 1] - y[row])
            for a, b in shape.intervals(height):
                share[row] += np.diff(np.clip(x, a, b))
    return share / (lines * np.diff(x))


def point_areas(share: np.ndarray, inside: np.ndarray, reach: int = 3) -> np.ndarray:
    """Area of each point in cells, zero outside. A cell whose centre lies outside gives
    its material to the nearest point inside, within `reach` cells: so the areas add up
    to the specimen, and no width is lost at an edge."""
    area = np.where(inside, share, 0.0)
    for r, c in zip(*np.nonzero(~inside & (share > 0))):
        r0, c0 = max(0, r - reach), max(0, c - reach)
        near = np.argwhere(inside[r0 : r + reach + 1, c0 : c + reach + 1])
        if len(near) == 0:
            raise ValueError(f"no point near the material of cell {r}, {c}")
        near += (r0, c0)
        distance = ((near - (r, c)) ** 2).sum(1)
        nearest = near[distance == distance.min()]
        area[tuple(nearest.T)] += share[r, c] / len(nearest)
    return area


def near_edge(shape, x: np.ndarray, y: np.ndarray, distance: float) -> np.ndarray:
    """Which points (n,) lie within `distance` of a free edge: any part of the outline
    but its two ends."""
    from scipy.spatial import cKDTree

    low, high = shape.limits()[:, 1]
    edges = []
    for loop in shape.loops():
        for curve in loop.curves(0.05):
            if len(curve) == 2:
                if np.ptp(curve[:, 1]) == 0 and curve[0, 1] in (low, high):
                    continue
                count = 2 + int(np.hypot(*(curve[1] - curve[0])) / 0.05)
                curve = np.linspace(*curve, count)
            edges.append(curve)
    tree = cKDTree(np.concatenate(edges))
    return tree.query(np.stack([x, y], 1))[0] < distance
