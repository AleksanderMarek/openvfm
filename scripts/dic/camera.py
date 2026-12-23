"""Grey levels as a camera records them: noise, then rounding and clipping."""

import numpy as np

# Assumed, not measured: an 8-bit machine vision camera with a full well of 10000
# electrons at grey level 255 and 10 electrons of read noise. Shot noise then gives a
# variance of (255 / 10000) times the grey level, read noise (10 x 255 / 10000)^2.
TYPICAL_NOISE = 0.065, 0.0255


def record(
    grey: np.ndarray,
    noise: tuple[float, float] | None = None,
    random: np.random.Generator | None = None,
) -> np.ndarray:
    """8-bit image. `noise` = (a, b) adds independent Gaussian noise with variance
    a + b * grey level to every pixel."""
    grey = grey.astype(float)
    if noise is not None:
        constant, slope = noise
        sigma = np.sqrt(constant + slope * np.maximum(grey, 0))
        grey = grey + sigma * random.standard_normal(grey.shape)
    return np.clip(np.rint(grey), 0, 255).astype(np.uint8)
