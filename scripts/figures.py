"""Regenerate the paper figures and the wide disk image from the repository root."""

from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.ticker import AutoMinorLocator

from disk import Camera
from geodesic import CRITICAL_B, bending_angle
from tests.reference import orbit

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures"
BLUE = "#006396"
RED = "#b53a07"


def save(fig, name):
    for ax in fig.axes:
        ax.tick_params(which="both", direction="in", top=True, right=True)
        ax.tick_params(which="major", length=4)
        if ax.get_xscale() == "linear":
            ax.xaxis.set_minor_locator(AutoMinorLocator(3))
        if ax.get_yscale() == "linear":
            ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    fig.savefig(OUT / f"{name}.pdf", metadata={"CreationDate": None})
    fig.savefig(OUT / f"{name}.png", dpi=240)
    plt.close(fig)


def fractions():
    rows = np.genfromtxt(ROOT / "data" / "inclinations.csv", names=True, delimiter=",")
    fine = rows[rows["grid_size"] == 2048]
    angles = fine["inclination_deg"]
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.95), layout="constrained")
    onset = 90 - np.rad2deg(2 * (np.arctanh(np.sqrt(2 / 3)) - np.arctanh(np.sqrt(1 / 3))))
    axes[0].axvline(onset, color="0.4", ls=":", lw=1)
    axes[0].text(onset - 2, 3.35, r"$34.1^\circ$", ha="right", color="0.25")
    for ax, field, title, symbol, color, limits in [
        (
            axes[0],
            "inside_fraction",
            r"(a) Inside the critical curve",
            "o",
            BLUE,
            (-0.16, 4.85),
        ),
        (axes[1], "higher_fraction", r"(b) Higher orders ($n\geq 1$)", "s", RED, (-0.65, 21.6)),
    ]:
        ax.plot(angles, 100 * fine[field], marker=symbol, ms=3.7, lw=1.1, color=color)
        ax.set(
            xlim=(-3, 90),
            xticks=np.arange(0, 91, 15),
            ylim=limits,
            xlabel=r"Inclination $i$ (deg)",
            ylabel="Fraction of disk flux (%)",
        )
        ax.set_title(title, loc="left", pad=7)
    save(fig, "fractions")


def scattering():
    delta = np.geomspace(1e-6, 100, 512)
    b = CRITICAL_B * (1 + delta)
    alpha = bending_angle(b)
    strong = np.log(216 * (7 - 4 * np.sqrt(3)) / delta) - np.pi
    refs = np.geomspace(1e-5, 55, 15)
    direct = [orbit(B).t_events[1][0] - np.pi for B in CRITICAL_B * (1 + refs)]
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 3.0), layout="constrained")
    ax = axes[0]
    ax.semilogx(delta, alpha, color=BLUE, label="Quadrature")
    ax.plot(refs, direct, "o", mec="black", ms=4, mfc="none", label="Orbit integration")
    ax.plot(delta, 4 / b, ls="--", color=RED, label=r"Weak limit $4M/b$")
    ax.set(ylabel=r"Bending angle $\alpha$ (rad)", ylim=(-0.55, 14.3))
    ax.legend(loc="upper right")
    ax = axes[1]
    ax.loglog(delta, 1 - 4 / (b * alpha), ls="--", color=RED, label="Weak limit")
    valid = delta <= 0.3
    ax.loglog(delta[valid], (1 - strong / alpha)[valid], color=BLUE, label="Logarithmic limit")
    ax.set(ylabel="Fractional underestimate", ylim=(1e-7, 2.8))
    ax.legend(loc="lower right")
    for ax, title in zip(axes, ("(a) Scattering from infinity", "(b) Accuracy of the limits")):
        ax.set(
            xlabel=r"Distance from capture $b/b_{\rm c}-1$",
            xlim=(1e-6, 100),
            xticks=10.0 ** np.arange(-6, 3, 2),
        )
        ax.set_title(title, loc="left", pad=7)
    save(fig, "scattering")


def panorama():
    # Average four rays in linear intensity before applying the display stretch.
    width, height = 1920, 960
    scale = 54 / (2 * width)
    x = (np.arange(2 * width) + 0.5 - width) * scale
    y = 2 + (height - 0.5 - np.arange(2 * height)) * scale
    result = np.zeros((height, width))
    for start in range(0, height, 32):
        camera = Camera(x[None, :], y[2 * start : 2 * (start + 32), None])
        block = camera.observe(76).intensity
        # Resolve the fine substructure with 8 × 8 samples per output pixel.
        near = np.abs(camera.b - CRITICAL_B) < 0.12
        if np.any(near):
            offset = scale * (np.arange(4) - 1.5) / 4
            fine = Camera(
                camera.x[near, None, None] + offset,
                camera.y[near, None, None] + offset[:, None],
            )
            block[near] = fine.observe(76).intensity.mean(axis=(1, 2))
        result[start : start + 32] = block.reshape(-1, 2, width, 2).mean(axis=(1, 3))
    plt.imsave(OUT / "disk.png", np.sqrt(result), origin="upper", cmap="inferno", vmin=0)


def main():
    OUT.mkdir(exist_ok=True)
    with mpl.rc_context(
        {
            "font.family": "serif",
            "mathtext.fontset": "dejavuserif",
            "font.size": 9,
            "axes.titlesize": 10,
            "legend.fontsize": 8,
            "legend.frameon": False,
            "pdf.fonttype": 42,
            "lines.linewidth": 1.3,
            "axes.linewidth": 0.8,
            "figure.constrained_layout.w_pad": 0.08,
            "figure.constrained_layout.h_pad": 0.08,
        }
    ):
        fractions()
        scattering()
        panorama()


if __name__ == "__main__":
    main()
