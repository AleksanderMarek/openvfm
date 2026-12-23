"""What speckle images look like in numbers, and the noise of a camera from repeats.

    uv run --project scripts/dic scripts/dic/image_statistics.py <image> [<image> ...]
    uv run --project scripts/dic scripts/dic/image_statistics.py --repeats <image> <image> ...

Takes 8-bit images, and those of `images.py` and `stereo_images.py` with 256 per grey
level. The specimen is found by its brightness; everything is measured inside it.

`--repeats` takes images of a specimen at rest, from one camera. Their differences hold
noise and vibration. Between two images the specimen, or the camera, moves by a few
hundredths of a pixel, which changes the grey level where the gradient is steep. That part
is fitted as a small shift, rotation and stretch of the whole image and taken out, with a
change of brightness. What is left is noise.
"""

import argparse
import json
from dataclasses import asdict, dataclass
from pathlib import Path

import cv2
import numpy as np
from scipy.ndimage import gaussian_filter, minimum_filter

from dic import read_image

PERCENTILES = 1, 5, 25, 50, 75, 95, 99
SPECKLES = 40  # pixels, at least: detail finer than this is pattern, not light
# Cycles per pixel. The pattern has one wavelength, black and white; its blobs of
# different brightness are much larger.
BLOBS = 0.01, 0.025
RING = 0.06, 0.2
FINE = 0.25, 0.42  # what sharp edges and noise add
DERIVATIVE = np.array([1, -8, 0, 8, -1]) / 12


def grey_levels(path: Path) -> np.ndarray:
    image = read_image(path)
    return image / 256 if image.dtype == np.uint16 else image.astype(float)


def specimen(image: np.ndarray, away: int = 20) -> np.ndarray:
    """Mask of the points at least `away` pixels inside the bright region."""
    smooth = gaussian_filter(image, 8)
    bright = smooth > 0.45 * np.median(smooth[smooth > smooth.mean() / 2])
    # Also away from the sides of the image, as far as the filters here reach.
    return minimum_filter(np.pad(bright, 1), 2 * away + 1)[1:-1, 1:-1] > 0


def gradient(image: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    return (
        cv2.filter2D(image, -1, DERIVATIVE[None]),
        cv2.filter2D(image, -1, DERIVATIVE[:, None]),
    )


def places(shape: tuple[int, int]) -> tuple[np.ndarray, np.ndarray]:
    """x and y from -1 to 1 across the image."""
    y, x = np.mgrid[: shape[0], : shape[1]].astype(float)
    return 2 * x / (shape[1] - 1) - 1, 2 * y / (shape[0] - 1) - 1


def least_squares(columns: np.ndarray, values: np.ndarray) -> np.ndarray:
    """`columns` of shape (unknowns, points)."""
    return np.linalg.solve(columns @ columns.T, columns @ values)


@dataclass
class Statistics:
    mean: float  # grey level
    percentiles: list[float]  # grey levels at PERCENTILES
    histogram: list[float]  # % of the pixels in 64 classes of 4 grey levels
    middle: float  # share of pixels in the middle half of the range from 5 to 95%
    light: list[float]  # relative change from the centre to the right and lower side
    light_left: float  # relative RMS at a scale of 40 pixels, without that plane
    gradient: float  # RMS along one axis, grey levels per pixel
    half_width: float  # distance in pixels where the correlation falls to 0.5
    speckle: float  # half the wavelength of the pattern, pixels
    # RMS of three bands of the spectrum, relative to the mean grey level.
    blobs: float
    ring: float
    fine: float


def spectrum(relative: np.ndarray, bands: list[tuple[float, float]]) -> list[float]:
    """Variance in bands of spatial frequency."""
    window = np.outer(*(np.hanning(n) for n in relative.shape))
    power = np.abs(np.fft.fft2(relative * window)) ** 2 / (window**2).sum()
    frequency = np.hypot(*np.meshgrid(*map(np.fft.fftfreq, relative.shape[::-1])))
    return [
        float(power[(frequency >= a) & (frequency < b)].sum() / relative.size)
        for a, b in bands
    ]


def largest_square(mask: np.ndarray) -> tuple[slice, slice]:
    """The largest square, up to 1200 pixels, within the mask."""
    depth = cv2.distanceTransform(np.uint8(np.pad(mask, 1)), cv2.DIST_C, 3)
    row, column = np.unravel_index(depth.argmax(), depth.shape)
    half = min(int(depth.max()) - 1, 600)
    return np.s_[row - 1 - half : row - 1 + half, column - 1 - half : column - 1 + half]


def statistics(image: np.ndarray, mask: np.ndarray | None = None) -> Statistics:
    mask = specimen(image) if mask is None else mask
    grey = image[mask]
    levels = np.percentile(grey, PERCENTILES)
    low, high = levels[1], levels[5]
    middle = (grey > low + (high - low) / 4) & (grey < high - (high - low) / 4)
    x, y = (v[mask] for v in places(image.shape))
    level, *slopes = least_squares(np.stack([np.ones_like(x), x, y]), grey)
    left = np.zeros_like(image)
    left[mask] = grey - (level + slopes[0] * x + slopes[1] * y)
    weight = gaussian_filter(mask.astype(float), SPECKLES)
    left = (gaussian_filter(left, SPECKLES) / np.maximum(weight, 0.5))[mask]

    square = image[largest_square(mask)]
    relative = square / gaussian_filter(square, 2 * SPECKLES)
    relative = relative / relative.mean() - 1
    edges = np.arange(*RING, 0.0025)
    rings = spectrum(relative, list(zip(edges, edges[1:])))
    peak = np.argmax(rings)
    near = slice(max(peak - 2, 0), peak + 3)
    centre = np.average(edges[:-1][near] + 0.00125, weights=rings[near])
    power = np.abs(np.fft.fft2(relative)) ** 2
    correlation = np.fft.ifft2(power).real
    correlation /= correlation[0, 0]
    widths = [
        np.interp(-0.5, -line, np.arange(12))
        for line in (correlation[0, :12], correlation[:12, 0])
    ]
    blobs, ring, fine = np.sqrt(spectrum(relative, [BLOBS, RING, FINE]))
    slope = [g[mask].var() for g in gradient(image)]
    return Statistics(
        float(grey.mean()),
        [float(v) for v in levels],
        (100 * np.histogram(grey, 64, (0, 256))[0] / len(grey)).tolist(),
        float(middle.mean()),
        [float(s / level) for s in slopes],
        float(left.std() / grey.mean()),
        float(np.sqrt(np.mean(slope))),
        float(np.mean(widths)),
        float(0.5 / centre),
        float(blobs),
        float(ring),
        float(fine),
    )


@dataclass
class Noise:
    a: float  # variance = a + b x grey level, with that of rounding
    b: float
    grey: list[float]  # centres of bins of the grey level
    variance: list[float]
    before: list[float]  # with the vibration
    steep: float  # variance on steep flanks / in flat places, 1 if no motion is left
    neighbours: float  # correlation of the noise of two pixels side by side
    shift: float  # RMS motion of an image along one axis, pixels
    turn: float  # RMS of the rotation and stretch, pixels at the side of the image
    flicker: float  # RMS relative change of brightness


def noise(images: np.ndarray, mask: np.ndarray | None = None, width: float = 20.0):
    """From repeats of shape (images, rows, columns)."""
    count = len(images)
    mean = images.mean(0)
    mask = specimen(mean) if mask is None else mask
    x, y = (v[mask] for v in places(mean.shape))
    gx, gy = (g[mask] for g in gradient(mean))
    grey, one = mean[mask], np.ones(mask.sum())
    # An image which moved by u is mean - u . gradient, to first order.
    columns = np.stack([one, grey, gx, gx * x, gx * y, gy, gy * x, gy * y])
    before = np.zeros(len(grey))
    after = np.zeros(len(grey))
    motions, pairs = [], []
    for image in images:
        difference = (image - mean)[mask]
        motion = least_squares(columns, difference)
        rest = difference - motion @ columns
        before += difference**2 / (count - 1)
        after += rest**2 / (count - 1)
        motions.append(motion)
        full = np.full(mean.shape, np.nan)
        full[mask] = rest
        pairs += [
            np.nanmean(full[1:] * full[:-1]) / rest.var(),
            np.nanmean(full[:, 1:] * full[:, :-1]) / rest.var(),
        ]
    motions = np.array(motions)
    # The mean takes 1 / count of every motion.
    size = np.sqrt((motions**2).mean(0) * count / (count - 1))
    bins = np.arange(0, 256, width)
    where = np.digitize(grey, bins) - 1
    enough = [i for i in range(len(bins)) if (where == i).sum() > 2000]
    slope = np.hypot(gx, gy)
    level = np.polyval(np.polyfit(grey, after, 1), grey)
    flat, steep = np.percentile(slope, [25, 90])
    ratio = after / level
    b, a = np.polyfit(grey, after, 1)
    return Noise(
        float(a),
        float(b),
        [float(grey[where == i].mean()) for i in enough],
        [float(after[where == i].mean()) for i in enough],
        [float(before[where == i].mean()) for i in enough],
        float(ratio[slope > steep].mean() / ratio[slope < flat].mean()),
        float(np.mean(pairs)),
        float(np.sqrt((size[[2, 5]] ** 2).mean())),
        float(np.sqrt((size[[3, 4, 6, 7]] ** 2).mean())),
        float(size[1]),
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("images", type=Path, nargs="*")
    parser.add_argument("--repeats", type=Path, nargs="+", default=[])
    parser.add_argument("--output", type=Path, help="JSON file with all numbers")
    args = parser.parse_args()
    if not (args.images or args.repeats):
        parser.error("give images or --repeats")
    if len(args.repeats) == 1:
        parser.error("--repeats needs at least two images")
    found = {"images": {}}
    for path in args.images:
        s = statistics(grey_levels(path))
        found["images"][path.name] = asdict(s)
        print(f"{path.name}: mean grey level {s.mean:.1f}")
        levels = ", ".join(f"{p}%: {v:.0f}" for p, v in zip(PERCENTILES, s.percentiles))
        print(f"  grey levels {levels}; {100 * s.middle:.0f}% in the middle half")
        print(
            f"  gradient {s.gradient:.1f} grey levels per pixel, {s.gradient / s.mean:.3f}"
            f" of the mean; correlation 0.5 at {s.half_width:.2f} pixels"
        )
        print(
            f"  light {s.light[0]:+.3f} to the right, {s.light[1]:+.3f} down; "
            f"{s.light_left:.3f} left at {SPECKLES} pixels"
        )
        print(
            f"  speckles of {s.speckle:.2f} pixels; relative RMS of blobs {s.blobs:.3f}, "
            f"pattern {s.ring:.3f}, fine detail {s.fine:.3f}"
        )
    if args.repeats:
        n = noise(np.array([grey_levels(path) for path in args.repeats]))
        found["noise"] = asdict(n)
        print(f"noise: variance {n.a:.3f} + {n.b:.4f} x grey level")
        for row in zip(n.grey, n.before, n.variance):
            print(
                "  grey {:5.1f}: {:.2f}, without vibration {:.2f}, line {:.2f}".format(
                    *row, n.a + n.b * row[0]
                )
            )
        print(
            f"  steep / flat {n.steep:.3f}; correlation of neighbours {n.neighbours:+.3f}"
        )
        print(
            f"  motion {n.shift:.4f} pixels, turn and stretch {n.turn:.4f} pixels at the "
            f"sides, brightness {100 * n.flicker:.3f}%"
        )
    if args.output:
        args.output.write_text(json.dumps(found, indent=1) + "\n")


if __name__ == "__main__":
    main()
