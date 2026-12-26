"""A small scene in three dimensions: the specimen as a sheet, the yield surface as a solid,
and threads between them, seen by one camera with perspective.

The shapes are exact: the solid is the fitted surface, scaled and turned as a whole. Only the
light is made up. World axes: x to the right, y up, z towards the viewer; lengths are free.
Everything is drawn from the back to the front, in pixels."""

from dataclasses import dataclass, field

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import to_rgb, to_rgba
from matplotlib.patches import Polygon
from matplotlib.path import Path as Curve
from scipy import ndimage
from solve import STRAIN, Test, normals, value

DPI = 100


def unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


@dataclass(frozen=True)
class Look:
    """Colours which only the scene needs."""

    shade: str  # of the solid, away from the light
    lit: str
    body: float  # opacity
    rim: str
    warm: str  # light which comes back from the specimen
    line: str
    shell: str
    side: str  # cut edge of the sheet
    shadow: str


LOOKS = {
    True: Look(
        "#050815",
        "#35508f",
        0.84,
        "#b9d0ff",
        "#d0457f",
        "#dbe7ff",
        "#8fb0f5",
        "#8a93a3",
        "#5a3f9a",
    ),
    False: Look(
        "#7388ad",
        "#ffffff",
        0.88,
        "#4d638d",
        "#f0785a",
        "#30415f",
        "#6480b5",
        "#8b95a3",
        "#5a6b8a",
    ),
}


class Camera:
    def __init__(self, eye, target, focal, width, height, shift=(0, 0)):
        self.eye = np.array(eye, float)
        self.back = unit(self.eye - target)
        self.right = unit(np.cross([0, 1, 0], self.back))
        self.up = np.cross(self.back, self.right)
        self.focal, self.width, self.height = focal, width, height
        self.middle = np.array([width / 2 + shift[0], height / 2 + shift[1]])

    def depth(self, p):
        return (self.eye - p) @ self.back

    def flat(self, p):
        q = np.asarray(p) - self.eye
        on = np.stack([q @ self.right, q @ self.up], -1)
        return on * (self.focal / -(q @ self.back))[..., None] + self.middle

    def rays(self, x, y):
        a, b = (x - self.middle[0]) / self.focal, (y - self.middle[1]) / self.focal
        return unit(a[..., None] * self.right + b[..., None] * self.up - self.back)


@dataclass
class Solid:
    """A yield surface in the world. `azimuth` and `height` say from where in stress space the
    viewer looks at it, in degrees."""

    surface: object
    centre: np.ndarray
    scale: float
    azimuth: float
    height: float
    turn: np.ndarray = field(init=False)

    def __post_init__(self):
        a, h = np.radians([self.azimuth, self.height])
        towards = np.array([np.cos(h) * np.cos(a), np.cos(h) * np.sin(a), np.sin(h)])
        right = unit(np.cross([0, 0, 1], towards))
        self.turn = np.array([right, np.cross(towards, right), towards]).T
        self.centre = np.array(self.centre, float)

    def world(self, p):
        return self.centre + self.scale * (p @ self.turn)

    def normal(self, p):
        return normals(self.surface, p) @ self.turn

    def cast(self, camera, step=2):
        """Rays through every `step`th pixel around the solid."""
        x0, y0 = camera.flat(self.centre)
        reach = 1.95 * self.scale * camera.focal / camera.depth(self.centre)
        x = np.arange(x0 - reach, x0 + reach, step)
        y = np.arange(y0 - reach, y0 + reach, step)
        ray = camera.rays(*np.meshgrid(x, y))
        middle = (self.centre - camera.eye) @ np.moveaxis(ray, -1, 0).reshape(3, -1)
        middle = middle.reshape(ray.shape[:2])
        begin = (camera.eye - self.centre) @ self.turn.T / self.scale
        way = ray @ self.turn.T / self.scale

        def at(t):
            return value(self.surface, begin + t[..., None] * way)

        far = 2.6 * self.scale
        low, high = middle - far, middle + far
        for _ in range(28):
            a, b = low + (high - low) / 3, high - (high - low) / 3
            left = at(a) < at(b)
            low, high = np.where(left, low, a), np.where(left, b, high)
        inner = (low + high) / 2
        least = at(inner)
        front, outer = inner, middle - far
        for _ in range(22):
            m = (front + outer) / 2
            inside = at(m) < 1
            front, outer = np.where(inside, m, front), np.where(inside, outer, m)
        hit = begin + front[..., None] * way
        return Cast(x, y, least, front, self.normal(hit), ray)


@dataclass
class Cast:
    x: np.ndarray
    y: np.ndarray
    least: np.ndarray  # 1 on the outline
    front: np.ndarray  # distance from the eye
    normal: np.ndarray
    ray: np.ndarray

    @property
    def box(self):
        return self.x[0], self.x[-1], self.y[0], self.y[-1]

    def outline(self) -> Curve:
        figure = plt.figure()
        lines = figure.add_subplot().contour(self.x, self.y, self.least, [1])
        path = lines.get_paths()[0]
        plt.close(figure)
        return path

    def hides(self, at, distance):
        """Whether the solid is in front of points at pixels `at`."""
        step = self.x[1] - self.x[0]
        where = [(at[..., 1] - self.y[0]) / step, (at[..., 0] - self.x[0]) / step]
        inside = ndimage.map_coordinates(self.least, where, order=1, cval=9) < 1
        front = ndimage.map_coordinates(self.front, where, order=1, cval=1e9)
        return inside & (distance > front + 1e-2)


class Scene:
    def __init__(self, test: Test, theme, width, height, camera):
        self.test, self.theme, self.look = test, theme, LOOKS[theme.dark]
        self.figure = plt.figure(figsize=(width / DPI, height / DPI), dpi=DPI)
        self.ax = self.figure.add_axes((0, 0, 1, 1))
        self.ax.axis("off")
        self.camera = camera
        self.layer = 0
        self.cast = None  # of the solid, once it is drawn

    def limits(self):
        c = self.camera
        self.ax.set(xlim=(0, c.width), ylim=(0, c.height), aspect="auto")
        return self.figure

    def next(self):
        self.layer += 1
        return self.layer

    def paint(self, image, box, clip=None, **options):
        drawn = self.ax.imshow(
            image, extent=box, origin="lower", zorder=self.next(), **options
        )
        if clip is not None:
            drawn.set_clip_path(clip, self.ax.transData)

    def lines(self, pieces, colours, width):
        self.ax.add_collection(
            LineCollection(pieces, colors=colours, linewidths=width, zorder=self.next())
        )

    # The sheet

    def place_sheet(self, centre, scale, spin, tilt):
        """It lies flat, turned by `spin` about its normal, then tilted towards the viewer
        by `tilt`, in degrees."""
        s, t = np.radians([spin, tilt])
        x = np.array([np.cos(s), 0, -np.sin(s)])
        y = np.array([-np.sin(s), 0, -np.cos(s)])
        lean = np.array(
            [[1, 0, 0], [0, np.cos(t), -np.sin(t)], [0, np.sin(t), np.cos(t)]]
        )
        self.across = scale * np.stack([x, y]) @ lean.T
        self.sheet_centre = np.array(centre, float)
        self.sheet_normal = unit(np.cross(*self.across))
        self.sheet_scale = scale

    def on_sheet(self, p):
        return self.sheet_centre + np.asarray(p) @ self.across

    def millimetres(self, centre):
        """Where each pixel sees the plane of the sheet through `centre`; far away where it
        does not."""
        c = self.camera
        x, y = np.meshgrid(np.arange(c.width) + 0.5, np.arange(c.height) + 0.5)
        ray = c.rays(x, y)
        t = (centre - c.eye) @ self.sheet_normal / (ray @ self.sheet_normal)
        hit = c.eye + t[..., None] * ray - centre
        return np.where((t > 0)[..., None], hit @ np.linalg.pinv(self.across), 1e6)

    def apart(self, artist):
        """The picture of one artist alone, from the bottom to the top."""
        c = self.camera
        figure = plt.figure(figsize=(c.width / DPI, c.height / DPI), dpi=DPI)
        figure.patch.set_alpha(0)
        ax = figure.add_axes((0, 0, 1, 1))
        ax.axis("off")
        ax.add_collection(artist)
        ax.set(xlim=(0, c.width), ylim=(0, c.height))
        figure.canvas.draw()
        image = np.asarray(figure.canvas.buffer_rgba())[::-1] / 255
        plt.close(figure)
        return image.copy()

    def sheet(self, reach=5.0, thickness=1.5):
        test, theme, camera = self.test, self.theme, self.camera
        x, y = np.nanmean(test.x, 0), np.nanmean(test.y, 1)
        half = abs(np.diff(x)).mean() / 2
        low, high = np.nanmin(y) - half, np.nanmax(y) + half

        def fade(at):
            return np.clip(1 - np.maximum(low - at, at - high) / reach, 0, 1)

        down = -thickness * self.sheet_scale * self.sheet_normal
        loops = [dense(loop.polygon()) for loop in test.outline.loops()]
        quads, colours = [], []
        for p in loops:
            top = self.on_sheet(p)
            a, b = top[:-1], top[1:]
            quads.append(camera.flat(np.stack([a, b, b + down, a + down], 1)))
            way = unit(np.cross(b - a, self.sheet_normal))
            bright = 0.45 + 0.55 * abs(way @ unit([-0.5, 0.6, 0.6]))
            colours.append(np.array(to_rgb(self.look.side)) * bright[:, None])
        quads, colours = np.concatenate(quads), np.concatenate(colours)
        order = np.argsort(
            -camera.depth(np.concatenate([self.on_sheet(p[:-1]) for p in loops]))
        )
        # Drawn apart and opaque, so that their joints do not show where they fade.
        walls = self.apart(
            PolyCollection(
                quads[order],
                facecolors=colours[order],
                edgecolors=colours[order],
                linewidths=0.4,
            )
        )
        walls[..., 3] *= (
            fade(self.millimetres(self.sheet_centre + down / 2)[..., 1]) ** 2
        )
        self.paint(walls, (0, camera.width, 0, camera.height))

        pieces = [camera.flat(self.on_sheet(p)) for p in loops]
        keep = [abs(p[:, 1]) < max(-low, high) + 2.5 * reach for p in loops]
        outline = compound([q[k] for q, k in zip(pieces, keep)])
        w, h = camera.width, camera.height
        mm = self.millimetres(self.sheet_centre)
        outside = ~np.isfinite(test.strain)
        nearest = ndimage.distance_transform_edt(
            outside, return_distances=False, return_indices=True
        )
        fine = ndimage.gaussian_filter(
            ndimage.zoom(test.strain[tuple(nearest)], 4, order=1), 2
        )
        rows, columns = test.strain.shape
        i = (mm[..., 1] - y[0]) / (y[-1] - y[0]) * (rows * 4 - 1)
        j = (mm[..., 0] - x[0]) / (x[-1] - x[0]) * (columns * 4 - 1)
        strain = ndimage.map_coordinates(fine, [i, j], order=1, mode="nearest")
        image = theme.strain(STRAIN(strain))
        field_ = (mm[..., 1] > low) & (mm[..., 1] < high)
        image[~field_, :3] = to_rgb(theme.grip)
        image[..., 3] = fade(mm[..., 1])
        self.paint(image, (0, w, 0, h), outline, interpolation="bilinear")
        for p, q in zip(loops, pieces):
            c = np.tile(to_rgba(theme.ink), (len(q) - 1, 1))
            c[:, 3] = 0.75 * fade(p[:-1, 1])
            self.lines(np.stack([q[:-1], q[1:]], 1), c, 1.1)

    def pull(self, begin=18.5, length=7.5, width=1.5, head=(2.8, 4.4)):
        """An arrow beyond each loaded end, flat in the plane of the sheet: the test is pulled
        along y. Lengths in mm; `begin` is the distance from the middle of the sheet."""
        long, wide = head
        neck, tip = begin + length - long, begin + length
        half = [(width / 2, begin), (width / 2, neck), (wide / 2, neck), (0, tip)]
        arrow = np.array(half + [(-x, y) for x, y in half[-2::-1]])
        for side in (1, -1):
            self.ax.add_patch(
                Polygon(
                    self.camera.flat(self.on_sheet(arrow * [1, side])),
                    facecolor=self.theme.ink,
                    alpha=0.75,
                    linewidth=0,
                    zorder=self.next(),
                )
            )

    # The solid

    def glow(self, centre, radius, strength, squash=0.35):
        """A soft pool of light, or a shadow, on a level ground."""
        x0, y0 = self.camera.flat(np.array(centre, float))
        r = radius * self.camera.focal / self.camera.depth(np.array(centre, float))
        g = np.linspace(-3, 3, 200)
        a, b = np.meshgrid(g, g)
        image = np.empty((200, 200, 4))
        image[..., :3] = to_rgb(self.look.shadow)
        image[..., 3] = strength * np.exp(-(a * a + b * b) / 1.2)
        self.paint(
            image,
            (x0 - 3 * r, x0 + 3 * r, y0 - 3 * r * squash, y0 + 3 * r * squash),
            interpolation="bilinear",
        )

    def wires(self, solid, near, alpha, width=0.8):
        """Lines of equal shear stress, and lines across them."""
        colour = to_rgb(self.look.line)
        for p in wire(solid.surface):
            q = solid.world(p)
            facing = np.einsum("ij,ij->i", solid.normal(p), unit(self.camera.eye - q))
            facing = facing if near else -facing
            c = np.empty((len(p) - 1, 4))
            c[:, :3] = colour
            c[:, 3] = alpha * np.clip(facing[:-1] * 6, 0, 1)
            at = self.camera.flat(q)
            seen = c[:, 3] > 0
            self.lines(np.stack([at[:-1], at[1:]], 1)[seen], c[seen], width)

    def dots(self, solid, near, area):
        p = self.test.stress
        strain = self.test.strain[self.test.shown]
        q = solid.world(p)
        facing = np.einsum("ij,ij->i", solid.normal(p), unit(self.camera.eye - q))
        side = np.flatnonzero(facing > 0 if near else facing < 0)
        side = side[np.argsort(strain[side])]
        c = self.theme.strain(STRAIN(strain[side]))
        self.ax.scatter(
            *self.camera.flat(q[side]).T,
            c=c,
            s=area * (0.3 + 0.7 * abs(facing[side])),
            linewidths=0,
            zorder=self.next(),
        )

    def body(self, solid, warm=(0, -1, 0.2), light=(-0.55, 0.75, 0.55)):
        cast = solid.cast(self.camera)
        self.cast = cast
        look, n = self.look, cast.normal
        light, half = unit(light), unit(unit(light) - cast.ray)
        facing = np.clip(-np.einsum("ijk,ijk->ij", n, cast.ray), 0, 1)
        lit = np.clip(0.38 + 0.62 * (n @ light), 0, 1)[..., None] ** 1.5
        rim = ((1 - facing) ** 3)[..., None]
        spot = np.clip(np.einsum("ijk,ijk->ij", n, half), 0, 1)[..., None]
        back = np.clip(n @ unit(warm), 0, 1)[..., None] ** 1.6
        shade, bright, edge, hot = (
            np.array(to_rgb(c)) for c in (look.shade, look.lit, look.rim, look.warm)
        )
        colour = shade + (bright - shade) * lit
        colour = colour + (hot - colour) * 0.45 * back
        colour = colour + (edge - colour) * (0.75 if self.theme.dark else 0.45) * rim
        shine = 0.75 * spot**90 + 0.12 * spot**14
        colour = colour + (1 - colour) * shine
        image = np.concatenate(
            [np.clip(colour, 0, 1), np.full((*facing.shape, 1), look.body)], -1
        )
        image[..., 3] += (1 - look.body) * np.clip(rim + shine, 0, 1)[..., 0]
        self.paint(image, cast.box, cast.outline(), interpolation="bicubic")

    def shell(self, solid, strength):
        """A bubble: seen at its rim, where one looks along it."""
        cast = solid.cast(self.camera, 3)
        facing = np.clip(-np.einsum("ijk,ijk->ij", cast.normal, cast.ray), 0, 1)
        image = np.empty((*facing.shape, 4))
        image[..., :3] = to_rgb(self.look.shell)
        image[..., 3] = strength * (0.06 + 0.94 * (1 - facing) ** 3)
        self.paint(image, cast.box, cast.outline(), interpolation="bicubic")

    def solid(self, solid, area):
        self.wires(solid, False, 0.5)
        self.dots(solid, False, area * 0.6)
        self.body(solid)
        self.wires(solid, False, 0.07)
        self.wires(solid, True, 0.30 if self.theme.dark else 0.28)
        self.dots(solid, True, area)

    # The threads

    def threads(self, solid, count, leave, arrive, alpha, width=0.8, seed=3):
        """From points of the sheet to their dots on the near side of the solid, which is
        drawn before. They leave the back of the sheet along its normal, and arrive along
        that of the solid. Where the solid hides them they are faint."""
        test = self.test
        strain = test.strain[test.shown]
        q, n = solid.world(test.stress), solid.normal(test.stress)
        near = np.einsum("ij,ij->i", n, unit(self.camera.eye - q)) > 0.12
        chance = np.where(near, strain, 0) ** 0.7
        rng = np.random.default_rng(seed)
        chosen = rng.choice(len(strain), count, replace=False, p=chance / chance.sum())
        chosen = chosen[np.argsort(strain[chosen])]
        points = np.stack([test.x[test.shown], test.y[test.shown]], -1)[chosen]
        a, b = self.on_sheet(points), q[chosen]
        a1, b1 = a - leave * self.sheet_normal, b + arrive * n[chosen]
        t = np.linspace(0, 1, 110)[:, None, None]
        curve = (
            (1 - t) ** 3 * a
            + 3 * t * (1 - t) ** 2 * a1
            + 3 * t**2 * (1 - t) * b1
            + t**3 * b
        )
        curve = curve.transpose(1, 0, 2)
        flat = self.camera.flat(curve)
        away = np.linalg.norm(curve - self.camera.eye, axis=-1)
        hidden = self.cast.hides(flat, away)[:, :-1]
        along = np.linspace(0, 1, 109)
        shade = (
            alpha
            * np.clip((along - 0.02) / 0.12, 0, 1)
            * np.clip((1 - along) / 0.3, 0.12, 1)
        )
        colours = np.repeat(self.theme.strain(STRAIN(strain[chosen]))[:, None], 109, 1)
        colours[..., 3] = shade
        colours[..., 3] *= np.where(hidden, 0.12, 1)
        pieces = np.stack([flat[:, :-1], flat[:, 1:]], 2)
        thick = width * (away.mean() / away[:, :-1]) ** 1.5
        self.lines(pieces.reshape(-1, 2, 2), colours.reshape(-1, 4), thick.ravel())

    def words(self, x, y, large):
        for word, down, weight in zip(
            ("10 parameters", "in under a second"), (0, 1.35), ("bold", "normal")
        ):
            self.ax.text(
                x,
                y - down * large * DPI / 72,
                word,
                fontsize=large,
                color=self.theme.ink,
                weight=weight,
                ha="center",
                zorder=999,
            )


def dense(p, step=0.4):
    """A closed polygon with corners at most `step` mm apart."""
    p = np.vstack([p, p[:1]])
    parts = []
    for a, b in zip(p[:-1], p[1:]):
        t = np.linspace(0, 1, 2 + int(np.hypot(*(b - a)) / step))[:-1, None]
        parts.append(a + t * (b - a))
    return np.vstack([*parts, p[:1]])


def compound(loops):
    """The first loop with the others as holes."""
    found = []
    for k, p in enumerate(loops):
        area = np.sum(p[:-1, 0] * p[1:, 1] - p[1:, 0] * p[:-1, 1])
        p = p if (area > 0) == (k == 0) else p[::-1]
        codes = [Curve.MOVETO] + [Curve.LINETO] * (len(p) - 1) + [Curve.CLOSEPOLY]
        found.append(Curve(np.vstack([p, p[:1]]), codes))
    return Curve.make_compound_path(*found)


def wire(surface, levels=9, across=12):
    long, short = unit([1, 1, 0]) * 1.6, unit([-1, 1, 0]) * 0.8
    turn = np.linspace(0, 2 * np.pi, 241)
    ring = np.cos(turn)[:, None] * long + np.sin(turn)[:, None] * short
    top = 1 / float(value(surface, np.array([0.0, 0, 1])))
    lines = []
    for level in np.sin(np.linspace(-np.pi / 2, np.pi / 2, levels + 2))[1:-1]:
        low, high = np.zeros(len(ring)), np.full(len(ring), 3.0)
        for _ in range(40):
            m = (low + high) / 2
            inside = value(surface, m[:, None] * ring + [0, 0, level * top]) < 1
            low, high = np.where(inside, m, low), np.where(inside, high, m)
        lines.append(low[:, None] * ring + [0, 0, level * top])
    for a in np.arange(across // 2) * 2 * np.pi / across:
        way = np.cos(turn)[:, None] * (np.cos(a) * long + np.sin(a) * short) + np.sin(
            turn
        )[:, None] * [0, 0, top]
        lines.append(way / value(surface, way)[:, None])
    return lines
