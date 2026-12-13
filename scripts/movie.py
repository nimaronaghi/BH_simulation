"""Render a 1080p inclination sweep. Run as python -m scripts.movie."""

import argparse
from pathlib import Path

import imageio_ffmpeg
import matplotlib as mpl
import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.patches import Circle

from disk import Camera
from geodesic import CRITICAL_B

DEST = Path(__file__).resolve().parents[1] / "figures"
FPS = 24


def scene():
    """Two fields of view with the same intensity transfer in every frame."""
    mpl.rcParams.update(
        {
            "font.size": 13,
            "text.color": "white",
            "axes.labelcolor": "white",
            "axes.edgecolor": "0.65",
            "xtick.color": "white",
            "ytick.color": "white",
        }
    )
    fig = Figure(figsize=(16, 9), dpi=120, facecolor="#090b10")
    FigureCanvasAgg(fig)
    norm = mpl.colors.PowerNorm(0.5, vmin=0, vmax=0.18)
    views = []
    for left, half, tick, size in [(0.061, 27, 10, 1152), (0.535, 8, 3, 1440)]:
        ax = fig.add_axes([left, 0.136, 0.397, 0.706])
        im = ax.imshow(
            np.zeros((2, 2)),
            origin="upper",
            cmap="inferno",
            norm=norm,
            extent=(-half, half, -half, half),
            interpolation="antialiased",
            interpolation_stage="data",
        )
        ax.set(
            xlabel=r"$x\,/\,M$",
            ylabel=r"$y\,/\,M$",
            xticks=np.arange(-2, 3) * tick,
            yticks=np.arange(-2, 3) * tick,
        )
        ax.tick_params(which="both", top=True, right=True, direction="in", length=6, pad=7)
        views.append((im, Camera.square(size, half)))
    ax.add_patch(
        Circle(
            (0, 0),
            CRITICAL_B,
            fc="none",
            ec="white",
            lw=1.25,
            linestyle=(0, (5, 4)),
            alpha=0.92,
        )
    )
    title = fig.text(0.2595, 0.925, "", ha="center", fontsize=18)
    fig.text(
        0.2595, 0.881, "Face-on at 0°, edge-on at 90°", ha="center", fontsize=13, color="0.84"
    )
    fig.text(0.7335, 0.925, "Central image", ha="center", fontsize=18)
    fig.text(
        0.7335,
        0.881,
        r"Dashes mark the critical curve at $b=3\sqrt{3}\,M$",
        ha="center",
        fontsize=13,
        color="0.84",
    )
    # Place a common intensity scale in the outer margin.
    bar = fig.colorbar(
        im, cax=fig.add_axes([0.955, 0.19, 0.009, 0.6]), ticks=[0, 0.01, 0.04, 0.09, 0.16]
    )
    bar.ax.tick_params(labelsize=11)
    bar.ax.set_title(r"$I_{\rm obs}$", pad=12, fontsize=14)
    return fig, title, views


def draw(scene_data, angle):
    fig, title, views = scene_data
    title.set_text(f"Disk inclination   {angle:.1f}°")
    for im, camera in views:
        im.set_data(camera.observe(angle).intensity)
    fig.canvas.draw()
    return np.asarray(fig.canvas.buffer_rgba())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preview", type=Path, help="write one PNG frame instead")
    args = parser.parse_args()
    setup = scene()
    if args.preview:
        from PIL import Image

        Image.fromarray(draw(setup, 78)).save(args.preview)
        return
    DEST.mkdir(exist_ok=True)
    stream = imageio_ffmpeg.write_frames(
        str(DEST / "inclination.mp4"),
        (1920, 1080),
        fps=FPS,
        pix_fmt_in="rgba",
        codec="libx264",
        macro_block_size=1,
        quality=None,
        output_params=["-crf", "16", "-movflags", "+faststart"],
    )
    stream.send(None)
    # Ease into and out of the sweep. Hold both endpoints for one second.
    times = np.clip((np.arange(14 * FPS) - FPS + 0.5) / (12 * FPS), 0, 1)
    previous = None
    try:
        for frame, angle in enumerate(42.5 * (1 - np.cos(np.pi * times))):
            if angle != previous:
                pixels = draw(setup, angle)
            stream.send(pixels)
            previous = angle
            if frame % FPS == 0:
                print(f"Encoded frame {frame}", flush=True)
    finally:
        stream.close()


if __name__ == "__main__":
    main()
