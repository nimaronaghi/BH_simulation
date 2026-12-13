"""Generate a disk image or a star-field example from the command line."""

import argparse
from pathlib import Path

import numpy as np
from matplotlib.image import imsave

from black_hole import BlackHole
from disk import Camera
from ray_tracing import render


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scene", choices=("disk", "sky"), default="disk")
    parser.add_argument("--size", type=int, default=768, help="pixels per side")
    parser.add_argument("--inclination", type=float, default=72.0, help="disk tilt in degrees")
    parser.add_argument("--output", type=Path, default=Path("demo.png"))
    parser.add_argument("--data", type=Path, help="also save linear arrays in NPZ format")
    args = parser.parse_args()
    if args.size < 1:
        parser.error("--size must be positive")
    if args.data and args.data.suffix != ".npz":
        parser.error("--data must be an .npz file")
    if args.output.suffix.lower() != ".png":
        parser.error("--output must be a .png file")
    if args.scene == "disk":
        if not 0 <= args.inclination < 90:
            parser.error("inclination must satisfy 0 <= i < 90")
        camera = Camera.square(args.size)
        result = camera.observe(args.inclination)
        if args.data:
            np.savez_compressed(
                args.data,
                x=camera.x,
                y=camera.y,
                inclination_deg=args.inclination,
                **vars(result),
            )
        image = np.sqrt(result.intensity)
        palette = "inferno"
    else:
        image = render(BlackHole(5e30), args.size, fov=8)
        if args.data:
            np.savez_compressed(args.data, intensity=image)
        image = image**0.4
        palette = "gray"
    imsave(args.output, image, cmap=palette, vmin=0, origin="upper")


if __name__ == "__main__":
    main()
