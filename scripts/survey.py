"""Integrate disk light on a sequence of fixed-width screens, using CPU tiles."""

import csv
from pathlib import Path

import numpy as np

from disk import Camera
from geodesic import CRITICAL_B

HALF_WIDTH = 27.0
SIZES = (512, 1024, 2048)
INCLINATIONS = range(0, 90, 5)


def measure(size, inclinations=INCLINATIONS, rows=64):
    """Yield angle, grid size, integrated intensity and three fractions per view."""
    pitch = 2 * HALF_WIDTH / size
    axis = pitch * (np.arange(size) - (size - 1) / 2)
    sums = np.zeros((len(inclinations), 4))
    for start in range(0, size, rows):
        # Each row strip shares its vacuum ray paths across all inclinations.
        camera = Camera(axis[None, :], -axis[start : start + rows, None])
        inside = camera.b < CRITICAL_B
        for k, angle in enumerate(inclinations):
            image = camera.observe(angle)
            intensity = image.intensity
            sums[k] += (
                intensity.sum(),
                intensity.sum(where=inside),
                intensity.sum(where=image.order >= 1),
                intensity.sum(where=image.past_rim),
            )
    for angle, (total, inner, higher, rim) in zip(inclinations, sums):
        if not np.isfinite(total) or total <= 0:
            raise ValueError(f"Invalid total at {angle} degrees on a {size}-pixel grid")
        yield angle, size, total * pitch**2, inner / total, higher / total, rim / total


def main():
    output = Path(__file__).resolve().parents[1] / "data" / "inclinations.csv"
    records = []
    for size in SIZES:
        for angle, n, *values in measure(size):
            records.append((angle, n, *(f"{value:.12g}" for value in values)))
        print(f"Completed {size} x {size}", flush=True)

    output.parent.mkdir(exist_ok=True)
    with output.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            (
                "inclination_deg",
                "grid_size",
                "flux",
                "inside_fraction",
                "higher_fraction",
                "past_rim_fraction",
            )
        )
        writer.writerows(records)


if __name__ == "__main__":
    main()
