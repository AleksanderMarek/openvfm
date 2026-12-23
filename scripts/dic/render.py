"""Images of plane FE meshes with a speckle pattern, by Riley, the rasteriser of pyvale.

Everything is in pixels of the image: x to the right, y down, whole numbers at the
centres of pixels. The camera is perpendicular to the specimen, so this is a pure
2D setup without distortion of the lens.
"""

from dataclasses import dataclass

import numpy as np
import riley
from speckle import SpeckleImage

from look import Look, printed

MESH_TYPES = {
    4: (riley.EElemType.QUAD4, riley.MeshType.quad4),
    8: (riley.EElemType.QUAD8, riley.MeshType.quad8),
}


@dataclass(frozen=True)
class Pattern:
    """Grey levels fixed to the undeformed specimen. The centre of `texture[i, j]` is at
    pixel `(x0 + j / texels, y0 + i / texels)`."""

    texture: np.ndarray
    x0: float
    y0: float
    texels: int  # per pixel

    def uv(self, nodes: np.ndarray) -> np.ndarray:
        """Riley puts u = 0 and 1 at the centres of the first and last texel."""
        last = np.array(self.texture.shape[::-1]) - 1
        return (nodes - [self.x0, self.y0]) * self.texels / last


def _cover(nodes: np.ndarray, texels: int) -> tuple[np.ndarray, np.ndarray]:
    """First pixel, and columns and rows, of a pattern which covers the nodes."""
    margin = 3  # texels, for the interpolation at the edges
    low = np.floor(nodes.min(0)) - margin
    return low, np.ceil((nodes.max(0) - low + margin) * texels).astype(int)


def speckle_pattern(
    nodes: np.ndarray,
    speckle: float = 5.0,
    texels: int = 2,
    levels: tuple[float, float] = (40.0, 200.0),
    seed: int = 1,
) -> Pattern:
    """Black and white speckles of `speckle` pixels which cover the nodes."""
    low, size = _cover(nodes, texels)
    image = SpeckleImage(
        tuple(size), speckle * texels, binary_low=0.0, binary_high=1.0, seed=seed
    )
    white = image.gen_pattern() > 0
    texture = np.where(white, np.uint8(round(levels[1])), np.uint8(round(levels[0])))
    return Pattern(texture, *low, texels)


def look_pattern(
    nodes: np.ndarray, look: Look, texels: int = 2, seed: int = 1
) -> Pattern:
    """The pattern of a specimen with this look, without blur and light."""
    if not look.printed:
        return speckle_pattern(nodes, look.speckle, texels, look.levels, seed)
    low, size = _cover(nodes, texels)
    return Pattern(printed(tuple(size[::-1]), texels, look, seed), *low, texels)


def facing_camera(nodes: np.ndarray, elements: np.ndarray) -> np.ndarray:
    """Riley leaves out elements which face away from the camera, without a warning, so
    turn them if they do."""
    a, b, c, d = np.moveaxis(nodes[elements[:, :4]], 1, 0)
    p, q = c - a, d - b
    area = p[:, 0] * q[:, 1] - p[:, 1] * q[:, 0]
    if (area < 0).all():
        return elements
    if (area > 0).all():
        return elements[:, [0, 3, 2, 1, 7, 6, 5, 4][: elements.shape[1]]]
    raise ValueError("elements of both orientations, or degenerate ones")


def textured_mesh(
    nodes: np.ndarray,
    elements: np.ndarray,
    displacements: np.ndarray,
    pattern: Pattern,
    interpolation: riley.TextureSample = riley.TextureSample.cubic_catmull_rom,
    size: float = 1.0,
) -> riley.Mesh:
    """A flat sheet with the pattern, for Riley, whose y is up. `nodes` (x, y) and
    `displacements` (steps, nodes, 3) are in pixels, y down and z towards the camera.
    One pixel is `size` units of length for Riley."""
    elements = facing_camera(nodes, elements)
    kind, mesh_type = MESH_TYPES[elements.shape[1]]
    x, y, z = size * np.moveaxis(displacements, 2, 0)
    return riley.create_mesh(
        convention=riley.ConnectConvention(
            kind, riley.EConnectAxis.ROW, 0, riley.ENodeOrder.RILEY
        ),
        mesh_type=mesh_type,
        coords=np.c_[size * nodes[:, 0], -size * nodes[:, 1], np.zeros(len(nodes))],
        connect=elements,
        disp=(x.T, -y.T, z.T),
        shaders=riley.MeshShaderSet(
            mono=riley.TextureShader(
                uvs=pattern.uv(nodes),
                texture=pattern.texture[None],
                sample=interpolation,
            )
        ),
    )


def render(
    nodes: np.ndarray,
    elements: np.ndarray,
    displacements: np.ndarray,
    pattern: Pattern,
    shape: tuple[int, int],
    samples: int = 4,
    blur: float = 0.5,
    background: float = 0.0,
    threads: int = 4,
    interpolation: riley.TextureSample = riley.TextureSample.cubic_catmull_rom,
) -> np.ndarray:
    """Grey levels, not rounded, of shape (steps, *shape).

    `elements` has the corners first, and `displacements` is (steps, nodes, 2). Each
    pixel is the mean of `samples` x `samples` points, after a Gaussian blur of the lens
    with standard deviation `blur` pixels."""
    height, width = shape
    # Riley has y up. At this distance and focal length, one unit is one pixel.
    distance = 1e4
    centre = (width - 1) / 2, -(height - 1) / 2
    camera = riley.Camera(
        pixels_num=(width, height),
        pixels_size=(1.0, 1.0),
        pos_world=(*centre, distance),
        rot_world=(0.0, 0.0, 0.0),
        roi_cent_world=(*centre, 0.0),
        focal_length=distance,
        sub_sample=samples,
        background_value=background,
        psf_type=riley.PsfType.gaussian if blur else riley.PsfType.pixel_box,
        psf_sigma_x=blur,
        psf_sigma_y=blur,
        psf_support_rad=4 * blur,
    )
    flat = np.zeros((*displacements.shape[:2], 1))
    mesh = textured_mesh(
        nodes,
        elements,
        np.concatenate([displacements, flat], axis=2),
        pattern,
        interpolation,
    )
    config = riley.RasterConfig(
        parallel=threads, save_strategy=riley.SaveStrategy.memory
    )
    return riley.raster([mesh], [camera], config)[0, :, 0]
