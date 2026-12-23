"""Grey levels as a camera records them: noise, then rounding and clipping."""

import numpy as np

from look import vibrated

# Assumed, not measured: an 8-bit machine vision camera with a full well of 10000
# electrons at grey level 255 and 10 electrons of read noise. Shot noise then gives a
# variance of (255 / 10000) times the grey level, read noise (10 x 255 / 10000)^2.
TYPICAL_NOISE = 0.065, 0.0255


def record(
    grey: np.ndarray,
    noise: tuple[float, float] | None = None,
    random: np.random.Generator | None = None,
    vibration: float = 0.0,
) -> np.ndarray:
    """8-bit image. `noise` = (a, b) adds independent Gaussian noise with variance
    a + b * grey level to every pixel. `vibration` moves the whole image first, by a random
    distance with this standard deviation in pixels along each axis."""
    grey = grey.astype(float)
    if vibration:
        # From a stream of its own, so that the noise is the same without vibration.
        grey = vibrated(grey, vibration, random.spawn(1)[0])
    if noise is not None:
        constant, slope = noise
        sigma = np.sqrt(constant + slope * np.maximum(grey, 0))
        grey = grey + sigma * random.standard_normal(grey.shape)
    return np.clip(np.rint(grey), 0, 255).astype(np.uint8)
