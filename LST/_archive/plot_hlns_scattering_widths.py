"""Compare the normalized Type-I scattering spectra at three roughness widths."""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from plot_hlns_scattering_scan import BASELINE, DPI, INK, load_scan


WIDTHS = (
    (5, "#236fa1", "o", "-"),
    (10, "#b44836", "s", "-"),
    (15, "#16775e", "^", "--"),
)


def plot_widths(folder):
    scans = {width: load_scan(folder / f"width_{width}.csv") for width, *_ in WIDTHS}
    plt.rcParams.update({
        "font.size": 10.5, "text.color": INK, "axes.labelcolor": INK,
        "axes.titlelocation": "left", "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#8295a7", "grid.color": "#dde5ec", "axes.axisbelow": True,
    })
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.6), sharex=True, sharey=True,
                             layout="constrained")
    fig.suptitle(r"Roughness width and Type-I response at $r/\delta=375$"
                 r"   ·   $n=16$, $\omega_{\rm rot}/\Omega=8$",
                 fontsize=14.5, fontweight="semibold")
    for ax, key, title in zip(
        axes, ("full_375", "near_375"), ("(a) Complete source", "(b) Near-roughness source"),
    ):
        ax.axvline(0, color=BASELINE, linestyle=":", lw=1.1)
        for width, color, marker, linestyle in WIDTHS:
            scan = scans[width]
            detuning = scan["kappa"] - scan["nominal_kappa"]
            amplitude = scan[key]
            peak = np.argmax(amplitude)
            ratio = amplitude / amplitude[peak]
            ax.plot(detuning, ratio, color=color, linestyle=linestyle, lw=1.7)
            ax.scatter(detuning[peak], 1, s=40, marker=marker, facecolor="white",
                       edgecolor=color, linewidth=1.4, zorder=4)
        ax.set(title=title, xlabel=r"Detuning $(\kappa-\kappa_{\rm nom})\delta$",
               ylim=(0, 1.07))
        ax.set_yticks(np.linspace(0, 1, 6))
        ax.grid(axis="y", linewidth=0.6)
    axes[0].set_ylabel("Amplitude / sampled maximum")
    legend = [
        Line2D([], [], color=color, linestyle=linestyle, marker=marker, mfc="white",
               label=rf"$\sigma_h/\delta={width}$")
        for width, color, marker, linestyle in WIDTHS
    ]
    legend.append(Line2D([], [], color=BASELINE, linestyle=":", label="Nominal match"))
    fig.legend(handles=legend, loc="outside lower center", frameon=False, ncols=4,
               columnspacing=2.4)
    output = folder / "hlns_scattering_width_comparison.png"
    fig.savefig(output, dpi=DPI, facecolor="white")
    plt.close(fig)
    print(f"Wrote {output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = Path(__file__).resolve().parent / "results" / "hlns_scattering_widths"
    parser.add_argument("folder", nargs="?", type=Path, default=default)
    plot_widths(parser.parse_args().folder)


if __name__ == "__main__":
    main()
