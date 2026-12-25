"""What a speckled specimen and its light look like, and the options of the image scripts.

`Look()` is an ideal print: two grey levels, even light. `REALISTIC` matches the static
images of 2018, see docs/agents/records/realistic-images.md.

A print is made as follows. A random field with one wavelength gives the speckles, by the
method of S. Bossuyt which `speckle` uses. Two more fields are added to it, one with large
waves, which make blobs with more or less ink (`blobs`), and a fine one, which makes the
edges of the ink ragged (`rough`). Where the sum is low there is ink, so that the share
`white` is left. The paint is uneven too (`grain`). The camera blurs all of it.
"""

import argparse
from dataclasses import dataclass, fields, replace

import numpy as np
from scipy.fft import irfft2, rfft2
from scipy.ndimage import shift
from scipy.special import erf

BLOB = 61.0  # pixels, wavelength of the blobs
RING = 0.0022  # cycles per pixel, half the width of the bands of both fields
ROUGH = 0.61  # pixels, size of the bumps in the edges of the ink
GRAIN = 1.65  # the same, of the uneven brightness


@dataclass(frozen=True)
class Look:
    speckle: float = 5.0  # pixels, half the wavelength of the pattern
    levels: tuple[float, float] = (40.0, 200.0)  # grey levels of ink and paint
    blur: float = 0.5  # of the lens, standard deviation in pixels
    white: float = 0.5  # share of the paint which has no ink
    blobs: float = 0.0  # height of the field of the blobs / of the speckles
    rough: float = 0.0  # the same, of the ragged edges
    grain: float = 0.0  # relative change of brightness, at most
    # Relative change of the light from the centre of the image to its right and lower side.
    light: tuple[float, float] = (0.0, 0.0)

    @property
    def printed(self) -> bool:
        """If not, the pattern comes from `speckle` as it is."""
        return bool(self.blobs or self.rough or self.grain or self.white != 0.5)

    def lit(self, images: np.ndarray) -> np.ndarray:
        """Images (..., rows, columns) in the light, which stays where it is when the
        specimen moves."""
        if self.light == (0.0, 0.0):
            return images
        x, y = (np.linspace(-1, 1, n) for n in images.shape[:-3:-1])
        return images * (1 + self.light[0] * x + self.light[1] * y[:, None])


REALISTIC = Look(
    speckle=4.88,
    levels=(24.0, 123.0),
    blur=0.75,
    white=0.476,
    blobs=0.424,
    rough=0.602,
    grain=0.613,
    light=(-0.057, -0.265),
)
OPTIONS = {
    "speckle": "size of speckles, pixels",
    "levels": "grey levels of ink and paint",
    "blur": "of the lens, standard deviation in pixels",
    "white": "share of the surface without ink",
    "blobs": "strength of large blobs with more or less ink",
    "rough": "strength of the ragged edges of the ink",
    "grain": "relative change of brightness within the paint, at most",
    "light": "relative change of the light from the centre to the right and lower side",
}


def add_options(parser: argparse.ArgumentParser) -> None:
    group = parser.add_argument_group("look of the specimen")
    group.add_argument(
        "--realistic",
        action="store_true",
        help="values which match real images; the options below change single ones",
    )
    for field in fields(Look):
        many = isinstance(field.default, tuple)
        real = getattr(REALISTIC, field.name)
        group.add_argument(
            f"--{field.name}",
            type=float,
            nargs=2 if many else None,
            help=f"{OPTIONS[field.name]} [default: {field.default}, realistic: {real}]",
        )


def read_options(args: argparse.Namespace) -> Look:
    given = {f.name: getattr(args, f.name) for f in fields(Look)}
    given = {
        k: tuple(v) if isinstance(v, list) else v
        for k, v in given.items()
        if v is not None
    }
    return replace(REALISTIC if args.realistic else Look(), **given)


def field(
    shape: tuple[int, int], texels: int, spectrum, random: np.random.Generator
) -> np.ndarray:
    """A random field with a mean of 0 and a standard deviation of 1. `spectrum` gives
    the amplitude at a spatial frequency in cycles per pixel."""
    y = np.fft.fftfreq(shape[0], 1 / texels)[:, None]
    x = np.fft.rfftfreq(shape[1], 1 / texels)
    white = rfft2(random.standard_normal(shape, np.float32), workers=4)
    values = irfft2(white * spectrum(np.hypot(y, x)), shape, workers=4)
    return values / values.std()


def printed(shape: tuple[int, int], texels: int, look: Look, seed: int) -> np.ndarray:
    """Grey levels of a print of `shape` texels, `texels` of them per pixel."""
    random = np.random.default_rng(seed)

    def band(frequency: float) -> np.ndarray:
        # A small print has few waves of one frequency, so its band must be wider.
        half = max(RING, 1.5 * texels / min(shape))
        return field(shape, texels, lambda f: abs(f - frequency) < half, random)

    def fine(size: float) -> np.ndarray:
        """Bumps with a standard deviation of `size` pixels."""
        return field(
            shape, texels, lambda f: np.exp(-2 * (np.pi * size * f) ** 2), random
        )

    height = band(0.5 / look.speckle) + look.blobs * band(1 / BLOB)
    height += look.rough * fine(ROUGH)
    ink = height < np.quantile(height, 1 - look.white)
    # Even odds of every brightness between the two limits.
    uneven = 1 + look.grain * erf(fine(GRAIN) / np.sqrt(2))
    grey = np.where(ink, *look.levels) * uneven
    return np.clip(np.rint(grey), 0, 255).astype(np.uint8)


def vibrated(grey: np.ndarray, size: float, random: np.random.Generator) -> np.ndarray:
    """The image after a random motion of the camera, with a standard deviation of `size`
    pixels along each axis."""
    return shift(grey, size * random.standard_normal(2), order=3, mode="nearest")
