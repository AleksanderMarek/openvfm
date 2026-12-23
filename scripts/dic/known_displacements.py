"""Error of renderer and DIC, apart, on a rectangle which is shifted or stretched.

    uv run --project scripts/dic scripts/dic/known_displacements.py [--sweep]

Every image is made twice: by Riley, and by integrating the same pattern over each
pixel directly, which is possible here because the displacement along x depends on x
only, and the same for y. The errors of DIC on the second images are its own.
"""

import argparse
import time

import numpy as np

from camera import record
from dic import Job, Points, correlate
from render import Pattern, render, speckle_pattern

SHAPE = 480, 640
CENTRE = np.array([320.0, 235.0])
NODES = np.array([[30, 30], [610, 30], [610, 440], [30, 440]], float)
ELEMENTS = np.array([[0, 1, 2, 3]])
POINTS = Points(np.arange(80, 561, 8), np.arange(80, 381, 8))
JOB = Job(1.0, (320, 236), np.array([[60, 60], [580, 60], [580, 400], [60, 400]]))
INSIDE = np.s_[60:401, 60:581]


def catmull_rom(x: np.ndarray) -> np.ndarray:
    x = np.abs(x)
    near = (1.5 * x - 2.5) * x**2 + 1
    far = ((-0.5 * x + 2.5) * x - 4) * x + 2
    return np.where(x < 1, near, np.where(x < 2, far, 0.0))


def exact_image(
    pattern: Pattern,
    blur: float,
    shift: np.ndarray,
    stretch: np.ndarray,
    fine: int = 64,
) -> np.ndarray:
    """The pattern, interpolated as Riley does, blurred and averaged over pixels, by
    `fine` points per pixel along each axis. A point at x moves to
    centre + (1 + stretch) (x - centre) + shift."""
    beyond = int(np.ceil(5 * blur)) * fine
    at = (np.arange(-beyond, fine + beyond) + 0.5) / fine - 0.5
    weights = np.ones(1)
    if blur:
        pixel = (np.arange(fine) + 0.5) / fine - 0.5
        weights = np.exp(-0.5 * ((at[:, None] - pixel) / blur) ** 2).sum(1)
    weights = np.broadcast_to(
        weights / (weights.sum() * len(at) / len(weights)), at.shape
    )
    first = pattern.x0, pattern.y0
    maps = []
    for axis in (0, 1):
        pixels, texels = SHAPE[1 - axis], pattern.texture.shape[1 - axis]
        row = np.arange(pixels)
        integral = np.zeros((pixels, texels))
        for offset, weight in zip(at, weights):
            moved = row + offset - CENTRE[axis] - shift[axis]
            place = moved / (1 + stretch[axis]) + CENTRE[axis]
            place = (place - first[axis]) * pattern.texels
            low = np.floor(place).astype(int)
            for texel in range(-1, 3):
                here = (low + texel >= 0) & (low + texel < texels)
                value = weight * catmull_rom(place - low - texel)
                integral[row[here], (low + texel)[here]] += value[here]
        maps.append(integral)
    return maps[1] @ pattern.texture.astype(float) @ maps[0].T


def cases() -> tuple[np.ndarray, np.ndarray, list[str]]:
    """Shifts and stretches; the first case is the reference image."""
    steps = np.arange(0, 1.01, 0.1)
    shifts = np.r_[np.c_[steps, steps], np.zeros((2, 2))]
    stretches = np.zeros_like(shifts)
    stretches[-2:] = np.outer([0.01, 0.05], [1, -0.3])
    names = [f"shift {s:.1f}" for s in steps] + ["stretch 1%", "stretch 5%"]
    return shifts, stretches, names


def errors(images, shifts, stretches, threads: int) -> np.ndarray:
    """Measured less true displacement: (cases, components, rows, columns)."""
    images = [record(image) for image in images]
    found = np.stack(correlate(JOB, POINTS, images[0], images, threads), 1)
    grid = np.stack(np.meshgrid(POINTS.x, POINTS.y))
    away = grid - CENTRE[:, None, None]
    return found - shifts[..., None, None] - stretches[..., None, None] * away


def both(blur: float, texels: int, samples: int, speckle: float, threads: int):
    """Errors for Riley and for the exact images, RMS grey difference, s per image."""
    shifts, stretches, _ = cases()
    pattern = speckle_pattern(NODES, speckle, texels)
    exact = np.array([exact_image(pattern, blur, *c) for c in zip(shifts, stretches)])
    moved = stretches[:, None] * (NODES - CENTRE) + shifts[:, None]
    start = time.perf_counter()
    drawn = render(
        NODES, ELEMENTS, moved, pattern, SHAPE, samples, blur, threads=threads
    )
    seconds = (time.perf_counter() - start) / len(moved)
    grey = np.sqrt(np.mean((drawn - exact)[(slice(None), *INSIDE)] ** 2))
    found = [errors(i, shifts, stretches, threads) for i in (drawn, exact)]
    return *found, grey, seconds


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--sweep", action="store_true", help="over the settings of Riley"
    )
    parser.add_argument("--speckle", type=float, default=5.0)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    # Scatter is the standard deviation over the points, of both components.
    def scatter(e: np.ndarray) -> np.ndarray:
        return np.sqrt(np.nanvar(e, axis=(2, 3)).mean(1))

    if not args.sweep:
        riley, exact, grey, _ = both(0.5, 2, 4, args.speckle, args.threads)
        print(f"grey levels differ by {grey:.3f} RMS")
        print("| Case | Riley: bias x, y | scatter | Exact: bias x, y | scatter |")
        print("|---|---|---|---|---|")
        for i, name in enumerate(cases()[2]):
            row = f"| {name} |"
            for e in (riley, exact):
                bias = np.nanmean(e[i], axis=(1, 2))
                row += f" {bias[0]:+.4f}, {bias[1]:+.4f} | {scatter(e)[i]:.4f} |"
            print(row)
        return
    print(
        "| Blur | Texels | Samples | Grey RMS | Bias | Scatter | 5% | Exact: bias | Scatter | 5% | s per image |"
    )
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    for blur in (0.0, 0.5):
        for texels in (1, 2, 3, 4):
            for samples in (2, 4, 8):
                riley, exact, grey, seconds = both(
                    blur, texels, samples, args.speckle, args.threads
                )
                row = f"| {blur} | {texels} | {samples} | {grey:.2f} |"
                for e in (riley, exact):
                    bias = np.abs(np.nanmean(e[1:10], axis=(2, 3))).max()
                    spread = np.sqrt((scatter(e)[1:10] ** 2).mean())
                    row += f" {bias:.4f} | {spread:.4f} | {scatter(e)[-1]:.4f} |"
                print(row + f" {seconds:.2f} |", flush=True)


if __name__ == "__main__":
    main()
