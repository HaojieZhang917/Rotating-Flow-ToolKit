"""Plot the Type-I amplitude over the sampled roughness wavenumbers."""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


DPI = 450
INK = "#243448"
BASELINE = "#72808f"
SOURCES = (
    ("full", "Complete source", "#236fa1", "o"),
    ("near", "Near-roughness source", "#b44836", "s"),
)


def load_scan(path):
    rows = np.atleast_1d(np.genfromtxt(path, names=True, delimiter=",",
                                      dtype=None, encoding="utf-8"))
    # Retain the most recent entry when refinement revisits a discovery point.
    _, latest = np.unique(np.round(rows["kappa"][::-1], 10), return_index=True)
    return np.sort(rows[-1 - latest], order="kappa")


def plot_scan(rows, output):
    plt.rcParams.update({
        "font.size": 10, "text.color": INK, "axes.labelcolor": INK, "axes.titlelocation": "left",
        "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#8295a7",
        "grid.color": "#dde5ec", "axes.axisbelow": True,
    })
    kappa = rows["kappa"]
    nominal = rows["nominal_kappa"][0]
    fig, (response, radius) = plt.subplots(
        1, 2, figsize=(11.6, 4.2), sharex=True, layout="constrained",
        gridspec_kw={"width_ratios": (1.12, 1)},
    )
    fig.suptitle(r"Roughness wavenumber scan  ·  Type-I response at $n=16$, $\omega_{\rm rot}/\Omega=8$",
                 fontsize=15, fontweight="semibold")

    for key, name, color, marker in SOURCES:
        values = rows[f"{key}_375"]
        peak = np.argmax(values)
        label = f"{name}, peak at {kappa[peak]:.3f}"
        response.plot(kappa, values, color=color, marker=marker, markersize=3.1,
                      linewidth=1.35, label=label)
        response.scatter(kappa[peak], values[peak], s=55, facecolor="white",
                         edgecolor=color, marker=marker, linewidth=1.65, zorder=4)
    response.axvline(nominal, ls="--", lw=1.05, color=BASELINE,
                     label=f"Nominal match at {nominal:.3f}")
    response.margins(y=0.20)
    response.set(title=r"(a) Sampled amplitude at $r/\delta=375$",
                 ylabel=r"Type-I amplitude $|\hat a_{\rm I}|/(\Omega\delta)$", ylim=(0, None))
    response.legend(frameon=False, fontsize=9, loc="upper right")

    patterns = ((348, "--", 1.2), (375, "-", 1.8), (390, ":", 1.4))
    for key, _, color, _ in SOURCES:
        for station, linestyle, width in patterns:
            values = rows[f"{key}_{station}"]
            radius.plot(kappa, values / np.max(values), color=color,
                        linestyle=linestyle, linewidth=width)
    radius.axvline(nominal, ls="--", lw=1.05, color=BASELINE, alpha=0.7)
    radius.set(title="(b) Wavenumber dependence at three radii",
               ylabel="Amplitude / sampled maximum", ylim=(0, 1.06))
    radii_legend = [
        Line2D([], [], color=INK, linestyle=style, linewidth=width, label=rf"$r/\delta={r}$")
        for r, style, width in patterns
    ]
    radius.legend(handles=radii_legend, frameon=False, fontsize=9, loc="best")

    for axis in (response, radius):
        axis.set_xlabel(r"Roughness wavenumber $\kappa\delta$")
        axis.grid(axis="y", linewidth=0.6)
    fig.savefig(output, dpi=DPI, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = Path(__file__).resolve().parent / "results" / "hlns_scattering_scan"
    parser.add_argument("folder", nargs="?", type=Path, default=default)
    folder = parser.parse_args().folder
    output = folder / "hlns_scattering_kappa_scan.png"
    plot_scan(load_scan(folder / "scan.csv"), output)
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
