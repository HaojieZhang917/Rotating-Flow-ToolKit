"""Show the raw incident azimuthal-velocity amplitude across the HLNS cavity."""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np


DPI = 450
INK = "#243448"
STATOR_LIMIT = 0.85
ROTOR_HEIGHT = 0.10
STATIONS = (280, 304, 328, 375)
STATION_COLORS = ("#188176", "#b44836", "#236fa1", "#785998")


def load_incident(path):
    rows = np.genfromtxt(path, names=True, delimiter=",", dtype=None, encoding="utf-8")
    rows = np.sort(rows[rows["case"] == "incident"], order=("r", "z_over_gap"))
    r = np.unique(rows["r"])
    z = np.unique(rows["z_over_gap"])
    if not len(rows) or len(rows) != len(r) * len(z):
        raise ValueError("Expected a rectangular incident field grid")
    v = rows["v_re"] + 1j * rows["v_im"]
    return r, z, v.reshape(len(r), len(z)).T


def plot_incident(r, z, v, output):
    plt.rcParams.update({
        "font.size": 10, "text.color": INK, "axes.labelcolor": INK, "axes.titlelocation": "left",
        "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#8295a7",
        "grid.color": "#dce5ed", "axes.axisbelow": True,
    })
    magnitude = np.abs(v)
    stator_peak = magnitude[z >= STATOR_LIMIT].max(axis=0)
    core_peak = magnitude[(0.2 <= z) & (z <= 0.8)].max(axis=0)
    rotor = np.abs([np.interp(ROTOR_HEIGHT, z, column) for column in v.T])
    if np.any(stator_peak <= 0):
        raise ValueError("Each display radius needs a nonzero stator-band amplitude")
    with np.errstate(divide="ignore"):
        level_db = 20 * np.log10(magnitude / stator_peak)
    stations = [np.argmin(np.abs(r - position)) for position in STATIONS]

    fig = plt.figure(figsize=(11.4, 7.0), layout="constrained")
    fig.suptitle(r"Incident azimuthal velocity  ·  $n_f=-10$, $\omega_{\rm rot}/\Omega=8$",
                 fontsize=15, fontweight="semibold")
    grid = fig.add_gridspec(2, 2, height_ratios=(1.10, 1))
    transfer = fig.add_subplot(grid[0, :])
    wall_normal = fig.add_subplot(grid[1, 0])
    radial = fig.add_subplot(grid[1, 1])

    floor = -42
    ceiling = max(12, 3 * np.ceil(np.max(level_db) / 3))
    mesh = transfer.pcolormesh(r, z, np.maximum(level_db, floor), cmap="RdBu_r",
                               norm=TwoSlopeNorm(vmin=floor, vcenter=0, vmax=ceiling),
                               shading="gouraud")
    fig.colorbar(mesh, ax=transfer, pad=0.016, extend="min",
                 ticks=[-40, -30, -20, -10, 0, 3, 6, 9, 12],
                 label=r"$20\log_{10}(|\hat v_f|/V_s)$  (dB)")
    for i, color in zip(stations, STATION_COLORS):
        transfer.axvline(r[i], color=color, ls="--", lw=0.9, alpha=0.92)
    transfer.axhline(STATOR_LIMIT, color=INK, ls=":", lw=0.8, alpha=0.75)
    transfer.axhline(ROTOR_HEIGHT, color="white", ls=":", lw=0.8, alpha=0.80)
    transfer.set(
        title=(r"(a) Relative to the stator-band peak $V_s(r)$ at each radius"
               r"  ·  $V_s=\max_{\zeta/Z\geq 0.85}|\hat v_f|$"),
        xlim=(r[0], r[-1]), ylim=(z[0], z[-1]), xlabel=r"Radius $r/\delta$", ylabel=r"$\zeta/Z$",
    )

    for i, color in zip(stations, STATION_COLORS):
        wall_normal.semilogx(magnitude[:, i], z, color=color, lw=1.65,
                             label=rf"$r/\delta={r[i]:g}$")
        print(f"r/δ={r[i]:g}: stator peak {stator_peak[i]:.6g}, core peak {core_peak[i]:.6g}, "
              f"|v| at ζ/Z={ROTOR_HEIGHT:g} {rotor[i]:.6g}, "
              f"rotor/stator {20*np.log10(rotor[i]/stator_peak[i]):.2f} dB")
    wall_normal.axhline(STATOR_LIMIT, color=INK, ls=":", lw=0.8, alpha=0.55)
    wall_normal.axhline(ROTOR_HEIGHT, color=INK, ls=":", lw=0.8, alpha=0.55)
    wall_normal.set(title="(b) Wall-normal cuts on an absolute scale",
                    xlabel=r"$|\hat v_f|/(\Omega\delta)$", ylabel=r"$\zeta/Z$",
                    ylim=(z[0], z[-1]))
    wall_normal.grid(axis="x", linewidth=0.65)
    wall_normal.legend(frameon=False, fontsize=9, loc="center left")

    radial.semilogy(r, stator_peak, color="#b44836", lw=1.65, label=r"Stator peak ($\zeta/Z\geq 0.85$)")
    radial.semilogy(r, core_peak, color="#785998", lw=1.65, label=r"Core peak ($0.2\leq\zeta/Z\leq0.8$)")
    radial.semilogy(r, rotor, color="#236fa1", lw=1.65, label=r"Rotor-side ($\zeta/Z=0.10$)")
    radial.axvline(304, color=INK, ls=":", lw=0.8, alpha=0.55)
    radial.set(title="(c) Radial development at the stator, core and rotor side",
               xlim=(r[0], r[-1]), xlabel=r"Radius $r/\delta$", ylabel=r"$|\hat v_f|/(\Omega\delta)$")
    radial.grid(axis="y", linewidth=0.65)
    radial.legend(frameon=False, fontsize=9, loc="lower right")

    fig.savefig(output, dpi=DPI, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = Path(__file__).resolve().parent / "results" / "hlns_scattering"
    parser.add_argument("folder", nargs="?", type=Path, default=default)
    folder = parser.parse_args().folder
    output = folder / "hlns_incident_transfer.png"
    plot_incident(*load_incident(folder / "fields.csv"), output)
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
