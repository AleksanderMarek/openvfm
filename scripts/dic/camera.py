"""Grey levels as a camera records them: noise, then rounding and clipping."""

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from look import vibrated

# What an image shows. It keeps the noise of the three apart.
SPECIMEN, TARGET, UNLOADED = 0, 1, 2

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


@dataclass(frozen=True)
class Recording:
    """The images of a folder of `stereo_images.py` as the two cameras record them.
    `noise` is (a, b, seed), see `record`. Every image has a random stream of its own, so
    it is the same whenever and in whatever order it is asked for."""

    folder: Path
    noise: tuple[float, float, float] | None = None
    vibration: float = 0.0

    def specimen(self, camera: int, step: int) -> np.ndarray:
        return self._record(f"cam{camera}_{step:02d}", camera, SPECIMEN, step)

    def target(self, camera: int, pose: int) -> np.ndarray:
        return self._record(f"target{camera}_{pose:02d}", camera, TARGET, pose)

    def unloaded(self, camera: int, number: int) -> np.ndarray:
        """Another image before loading: the first one with new noise."""
        return self._record(f"cam{camera}_00", camera, UNLOADED, number)

    def _record(self, name: str, camera: int, kind: int, number: int) -> np.ndarray:
        # Here and in `write`, because the environment of scripts/demonstrator, which
        # imports `record`, has neither OpenCV nor pyvale.
        from dic import read_image

        grey = read_image(self.folder / f"{name}.tiff") / 256
        if self.noise is None:
            return record(grey)
        random = np.random.default_rng([int(self.noise[2]), camera, kind, number])
        return record(grey, self.noise[:2], random, self.vibration)

    def write(self, output: Path, unloaded: int = 0) -> None:
        """8-bit PNG: `cam<c>_<step>`, `target<c>_<pose>` and `unloaded<c>_<number>`."""
        import cv2

        output.mkdir(parents=True, exist_ok=True)

        def store(name: str, image: np.ndarray) -> None:
            if not cv2.imwrite(str(output / f"{name}.png"), image):
                raise SystemExit(f"cannot write {output / name}.png")

        for c in (0, 1):
            for t in range(len(list(self.folder.glob(f"cam{c}_*.tiff")))):
                store(f"cam{c}_{t:02d}", self.specimen(c, t))
            for n in range(len(list(self.folder.glob(f"target{c}_*.tiff")))):
                store(f"target{c}_{n:02d}", self.target(c, n))
            for n in range(unloaded):
                store(f"unloaded{c}_{n:02d}", self.unloaded(c, n))
