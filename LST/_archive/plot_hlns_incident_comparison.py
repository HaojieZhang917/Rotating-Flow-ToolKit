"""Compare the four smooth-cavity responses on one absolute velocity scale."""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.ticker import LogFormatterMathtext
import numpy as np


DPI = 450
INK = "#243448"
FORCE_CENTER = (304.0, 0.955)


def velocity_grid(rows):
    ordered = np.sort(rows, order=("r", "z_over_gap"))
    r = np.unique(ordered["r"])
    z = np.unique(ordered["z_over_gap"])
    if not len(ordered) or len(ordered) != len(r) * len(z):
        raise ValueError("Expected a complete velocity grid for every harmonic and packet")
    amplitude = np.hypot(ordered["v_re"], ordered["v_im"])
    return r, z, amplitude.reshape(len(r), len(z)).T


def plot_comparison(rows, output):
    harmonics = np.unique(rows["n"])[::-1]
    frequencies = np.unique(rows["omega_rot"])
    packets = sorted(set(zip(rows["kappa_f"], rows["width"])), key=lambda packet: packet[1])
    if len(harmonics) != 2 or len(packets) != 2 or len(frequencies) != 1:
        raise ValueError("Expected two harmonics and two packets at one rotor-frame frequency")
    grids = [
        velocity_grid(rows[(rows["n"] == n) & (rows["kappa_f"] == carrier) & (rows["width"] == width)])
        for n in harmonics
        for carrier, width in packets
    ]
    r, z, _ = grids[0]
    if any(not (np.array_equal(r, ri) and np.array_equal(z, zi)) for ri, zi, _ in grids):
        raise ValueError("All four cases must use the same plotted grid")
    peak = max(np.max(amplitude) for _, _, amplitude in grids)
    if not peak > 0:
        raise ValueError("Expected a nonzero amplitude for the logarithmic scale")
    high_decade = int(np.floor(np.log10(peak)))
    decades = 10.0 ** np.arange(high_decade - 6, high_decade + 1)
    floor = decades[0]
    norm = LogNorm(vmin=floor, vmax=peak)

    plt.rcParams.update({
        "font.size": 10, "text.color": INK, "axes.labelcolor": INK, "axes.titlelocation": "left",
        "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#8295a7",
    })
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 6.45), sharex=True, sharey=True, layout="constrained")
    omega_rot = frequencies[0]
    fig.suptitle(rf"Response to stator forcing in the smooth cavity  ·  $\omega_{{\rm rot}}/\Omega={omega_rot:g}$",
                 fontsize=15, fontweight="semibold")
    for i, (axis, (_, _, amplitude)) in enumerate(zip(axes.flat, grids)):
        row, col = divmod(i, 2)
        n = harmonics[row]
        carrier, width = packets[col]
        mesh = axis.pcolormesh(r, z, np.maximum(amplitude, floor), cmap="rainbow", norm=norm,
                                shading="gouraud")
        axis.plot(*FORCE_CENTER, marker="o", markersize=5, linestyle="none",
                  markerfacecolor="none", markeredgecolor=INK, markeredgewidth=1.45)
        axis.plot(*FORCE_CENTER, marker="o", markersize=4, linestyle="none",
                  markerfacecolor="none", markeredgecolor="white", markeredgewidth=0.9)
        axis.set(title=rf"({chr(97+i)}) $n={n:g}$, $\kappa_f\delta={carrier:.4g}$, $\sigma_r/\delta={width:g}$",
                 xlim=(r[0], r[-1]), ylim=(z[0], z[-1]))
        if row:
            axis.set_xlabel(r"Radius $r/\delta$")
        if not col:
            axis.set_ylabel(r"$\zeta/Z$")
    colorbar = fig.colorbar(mesh, ax=axes.ravel().tolist(), pad=0.018, extend="min",
                            ticks=decades, format=LogFormatterMathtext(),
                            label=r"$|\hat v|/(\Omega\delta)$")
    colorbar.minorticks_off()

    fig.savefig(output, dpi=DPI, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = Path(__file__).resolve().parent / "results" / "hlns_incident_comparison"
    parser.add_argument("folder", nargs="?", type=Path, default=default)
    folder = parser.parse_args().folder
    rows = np.genfromtxt(folder / "fields.csv", names=True, delimiter=",")
    output = folder / "hlns_incident_cross_comparison.png"
    plot_comparison(rows, output)
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
