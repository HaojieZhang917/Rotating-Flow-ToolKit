"""Compare the post-source roughness-wavenumber response for two inlet treatments."""
import argparse
from pathlib import Path

from plot_hlns_scattering_scan import DPI, INK, load_scan
import matplotlib.pyplot as plt
import numpy as np


BASE = "#2374a2"
WIDE = "#b64b36"


def plot_initial_match(original, wide, output, phase=None):
    plt.rcParams.update({
        "font.size": 10, "text.color": INK, "axes.labelcolor": INK, "axes.titlelocation": "left",
        "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#8295a7",
        "grid.color": "#dde5ec", "axes.axisbelow": True,
    })
    fig, (comparison, station) = plt.subplots(
        1, 2, figsize=(11.4, 4.3), sharex=True, layout="constrained",
    )
    fig.suptitle(
        r"Type-I response to the near-roughness source  ·  Source ends at $r/\delta=342$",
        fontsize=14, fontweight="semibold",
    )
    for rows, label, color, marker in (
        (original, "Original buffer", BASE, "o"),
        (wide, "Wide buffer", WIDE, "s"),
    ):
        kappa, amplitude = rows["kappa"], rows["near_348"]
        peak = np.argmax(amplitude)
        nominal = rows["nominal_kappa"][0]
        comparison.plot(kappa, amplitude, marker=marker, markersize=2.8, lw=1.45, color=color,
                        label=f"{label}, peak at {kappa[peak]:.3f}")
        comparison.scatter(kappa[peak], amplitude[peak], s=55, edgecolor=color, facecolor="white",
                           marker=marker, linewidth=1.55, zorder=4)
        comparison.axvline(nominal, ls="--", color=color, lw=1.1, alpha=0.85,
                           label=f"{label} nominal {nominal:.3f}")
    comparison.margins(y=0.25)
    comparison.set(title=r"(a) Post-source amplitude at $r/\delta=348$",
                   ylabel=r"$|\hat a_{\rm I}|/(\Omega\delta)$", ylim=(0, None))
    comparison.legend(frameon=False, fontsize=9, loc="upper right")

    for radius, color, linestyle, marker in (
        (348, WIDE, "-", "s"),
        (375, "#178275", "--", "o"),
        (390, "#71559a", ":", "D"),
    ):
        kappa, amplitude = wide["kappa"], wide[f"near_{radius}"]
        peak = np.argmax(amplitude)
        station.plot(kappa, amplitude / amplitude[peak], color=color, linestyle=linestyle, lw=1.5,
                     label=rf"$r/\delta={radius}$, peak at {kappa[peak]:.3f}")
        station.scatter(kappa[peak], 1, s=48, edgecolor=color, facecolor="white",
                        marker=marker, linewidth=1.35, zorder=4)
    station_xlabel = r"Roughness wavenumber $\kappa\delta$"
    if phase is not None:
        x, amplitude = phase["effective_kappa"], phase["near_348"]
        peak = np.argmax(amplitude)
        station.plot(x, amplitude / amplitude[peak], color=INK, linestyle=(0, (6, 3)),
                     lw=1.4, label=f"Fixed source, phase shifted · peak {x[peak]:.3f}")
        station.scatter(x[peak], 1, s=52, edgecolor=INK, facecolor="white",
                        marker="^", linewidth=1.35, zorder=4)
        station_xlabel = r"Roughness $\kappa\delta$ or phase-only $\kappa_{\rm eff}\delta$"
    station.axvline(wide["nominal_kappa"][0], ls="--", color="#8295a7", lw=1.0)
    station.set(title="(b) Wide buffer at three observation radii",
                ylabel="Amplitude / sampled maximum", ylim=(0, 1.36))
    station.legend(frameon=False, fontsize=8.5, loc="upper right")
    comparison.set_xlabel(r"Roughness wavenumber $\kappa\delta$")
    station.set_xlabel(station_xlabel)
    for axis in (comparison, station):
        axis.grid(axis="y", linewidth=0.65)

    fig.savefig(output, dpi=DPI, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = Path(__file__).resolve().parent / "results" / "hlns_scattering_scan"
    parser.add_argument("folder", nargs="?", type=Path, default=default)
    folder = parser.parse_args().folder
    wide = folder / "wide_buffer"
    output = wide / "hlns_initial_match_comparison.png"
    phase_path = wide / "phase_scan.csv"
    phase = None
    if phase_path.is_file():
        phase = np.sort(np.genfromtxt(phase_path, names=True, delimiter=","), order="effective_kappa")
    plot_initial_match(load_scan(folder / "scan.csv"), load_scan(wide / "scan.csv"), output, phase)
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
