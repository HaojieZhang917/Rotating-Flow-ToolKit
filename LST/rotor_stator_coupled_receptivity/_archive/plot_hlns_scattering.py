"""Plot the global roughness-scattering response from the HLNS CSV outputs."""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import LogFormatterMathtext
import numpy as np


DPI = 450
INK = "#243448"
CASES = ("lower", "matched", "upper")
NAMES = {"lower": "Lower wavenumber", "matched": "Near match", "upper": "Higher wavenumber"}
COLORS = {"lower": "#236fa1", "matched": "#b44836", "upper": "#178275"}

plt.rcParams.update({
    "font.size": 10, "text.color": INK, "axes.labelcolor": INK, "axes.titlelocation": "left",
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#8295a7",
    "grid.color": "#dde5ec", "axes.axisbelow": True,
})


def read_csv(path):
    return np.atleast_1d(np.genfromtxt(path, names=True, delimiter=",", dtype=None, encoding="utf-8"))


def save(fig, folder, name):
    path = folder / f"{name}.png"
    fig.savefig(path, dpi=DPI, facecolor="white")
    plt.close(fig)
    print(f"Wrote {path}")


def complex_column(rows, name):
    return rows[f"{name}_re"] + 1j * rows[f"{name}_im"]


def plot_amplitudes(folder, amplitudes):
    grouped = {
        name: np.sort(amplitudes[amplitudes["case"] == name], order="r")
        for name in np.unique(amplitudes["case"])
    }
    kappa = {name: rows["kappa"][0] for name, rows in grouped.items()}
    primary = [name for name in CASES if name in grouped] or list(grouped)
    fig, (radial, comparison) = plt.subplots(
        1, 2, figsize=(11.2, 4.35), sharey=True, layout="constrained",
        gridspec_kw={"width_ratios": [1.9, 1]},
    )
    fig.suptitle(r"Downstream Type-I response  ·  $n=16$, $\omega_{\rm rot}/\Omega=8$",
                 fontsize=15, fontweight="semibold")

    for name in primary:
        rows = grouped[name]
        color = COLORS.get(name, "#647f95")
        label = rf"{NAMES.get(name, name)} ($\kappa\delta={kappa[name]:.3f}$)"
        radial.plot(rows["r"], np.abs(complex_column(rows, "adj")), color=color,
                    lw=1.8, label=label)
        radial.plot(rows["r"], np.abs(complex_column(rows, "fit")), color=color,
                    lw=1.45, linestyle=":", alpha=0.8)
    radial.set(title="(a) Radial evolution", xlabel=r"Radius $r/\delta$",
               ylabel=r"Type-I amplitude $|\hat a_{\rm I}|/(\Omega\delta)$", yscale="log")
    radial.grid(axis="y", which="both", alpha=0.7, linewidth=0.6)
    cases = radial.legend(frameon=False, fontsize=9, loc="upper left")
    radial.add_artist(cases)
    methods = [Line2D([], [], color=INK, lw=1.7, label="Adjoint projection"),
               Line2D([], [], color=INK, lw=1.5, linestyle=":", label="Velocity-profile fit")]
    radial.legend(handles=methods, frameon=False, fontsize=9, loc="lower right")

    for name in sorted(grouped, key=kappa.get):
        rows = grouped[name]
        adj, fit = (np.abs(complex_column(rows, key)) for key in ("adj", "fit"))
        lo, median, hi = np.percentile(adj, (25, 50, 75))
        color = COLORS.get(name, "#647f95")
        comparison.vlines(kappa[name], lo, hi, color=color, lw=2.2, alpha=0.8)
        comparison.plot(kappa[name], median, marker="o", color=color, ms=6)
        comparison.plot(kappa[name], np.median(fit), marker="D", color=color, ms=5, mfc="white")
    if len(grouped) <= 4:
        ticks = sorted(kappa.values())
        comparison.set_xticks(ticks, labels=[f"{value:.3f}" for value in ticks])
    comparison.set(title="(b) Wavenumber comparison",
                   xlabel=r"Roughness wavenumber $\kappa\delta$")
    comparison.grid(axis="y", which="both", alpha=0.7, linewidth=0.6)
    summaries = [Line2D([], [], color=INK, marker="o", linestyle="none",
                        label="Projection median and middle 50%"),
                 Line2D([], [], color=INK, marker="D", mfc="white", linestyle="none",
                        label="Velocity-fit median")]
    comparison.legend(handles=summaries, frameon=False, fontsize=8.5, loc="lower center")
    save(fig, folder, "hlns_scattering_amplitudes")
    return kappa


def field_grid(fields, name):
    rows = np.sort(fields[fields["case"] == name], order=("r", "z_over_gap"))
    r = np.unique(rows["r"])
    z = np.unique(rows["z_over_gap"])
    if not len(rows) or len(rows) != len(r) * len(z):
        raise ValueError(f"Expected a complete field grid for case {name!r}")
    return r, z, complex_column(rows, "v").reshape(len(r), len(z)).T


def plot_fields(folder, fields, kappa):
    names = [name for name in CASES if name in fields["case"] and name in kappa]
    if not names:
        raise ValueError("Expected a rotor-layer field for at least one roughness case")
    rotor_fields = [field_grid(fields, name) for name in names]
    incident_r, incident_z, incident = field_grid(fields, "incident")
    fig = plt.figure(figsize=(11.2, 6.0), layout="constrained")
    fig.suptitle("Incident disturbance and scattered rotor-layer response",
                 fontsize=15, fontweight="semibold")
    grid = fig.add_gridspec(2, len(rotor_fields), height_ratios=(1.12, 1))
    full = fig.add_subplot(grid[0, :])
    magnitude = np.abs(incident)
    vmax = magnitude.max()
    if not vmax > 0:
        raise ValueError("Expected a nonzero incident velocity for the logarithmic color scale")
    vmin = 10.0 ** (np.floor(np.log10(vmax)) - 5)
    mesh = full.pcolormesh(incident_r, incident_z, np.maximum(magnitude, vmin), cmap="rainbow",
                           norm=LogNorm(vmin=vmin, vmax=vmax), shading="gouraud")
    bar = fig.colorbar(mesh, ax=full, pad=0.018, extend="min",
                       label=r"$|\hat v_f|/(\Omega\delta)$", format=LogFormatterMathtext())
    bar.minorticks_off()
    full.set(title=r"(a) Incident wave in the full gap ($n_f=-10$)", ylabel=r"$\zeta/Z$",
             xlabel=r"Radius $r/\delta$", xlim=(incident_r[0], incident_r[-1]),
             ylim=(incident_z[0], incident_z[-1]))

    limit = max(np.max(np.abs(v.real)) for _, _, v in rotor_fields)
    exponent = int(np.floor(np.log10(limit))) if limit else 0
    scale = 10.0**exponent
    axes = []
    for col, (name, (r, z, v)) in enumerate(zip(names, rotor_fields)):
        axis = fig.add_subplot(grid[1, col], sharex=axes[0] if axes else None,
                               sharey=axes[0] if axes else None)
        axes.append(axis)
        signed = axis.pcolormesh(r, z, v.real / scale, cmap="RdBu_r", shading="gouraud",
                                 vmin=-limit / scale, vmax=limit / scale)
        title = rf"({chr(98 + col)}) {NAMES[name]} ($\kappa\delta={kappa[name]:.3f}$)"
        axis.set(title=title, xlabel=r"Radius $r/\delta$", xlim=(r[0], r[-1]), ylim=(z[0], z[-1]))
        if col:
            axis.tick_params(labelleft=False)
    axes[0].set_ylabel(r"$\zeta/Z$")
    fig.colorbar(signed, ax=axes, pad=0.018,
                 label=rf"$\mathrm{{Re}}(\hat v_{{hf}})/(10^{{{exponent}}}\Omega\delta)$")
    save(fig, folder, "hlns_scattering_fields")


def plot_source_check(folder, amplitudes, phase):
    station = np.isclose(amplitudes["r"], 375.0, rtol=0, atol=1e-6)
    at_radius = np.sort(amplitudes[station], order="kappa")
    if not len(at_radius):
        raise ValueError("Expected scattering amplitudes at r/δ = 375 for the source check")

    fig, (extent, phase_ax) = plt.subplots(1, 2, figsize=(10.5, 4.0), layout="constrained")
    fig.suptitle(r"Source checks at $r/\delta=375$  ·  Type-I amplitude",
                 fontsize=15, fontweight="semibold")
    plotted = []
    for column, label, color, marker, style, face in (
        ("guard", r"Volume source cut off at $r/\delta=420$", "#178275", "D", "--", "white"),
        ("adj", "Complete mixed source", "#236fa1", "o", ":", "#236fa1"),
        ("near", "Roughness neighborhood only", "#b44836", "s", "-", "#b44836"),
    ):
        magnitude = np.abs(complex_column(at_radius, column))
        plotted.append(magnitude)
        extent.plot(at_radius["kappa"], magnitude, color=color, marker=marker, lw=1.35,
                    linestyle=style, markersize=6, markerfacecolor=face, label=label)
    if len(at_radius) <= 5:
        ticks = at_radius["kappa"]
        extent.set_xticks(ticks, labels=[f"{value:.3f}" for value in ticks])
    magnitudes = np.concatenate(plotted)
    if np.min(magnitudes) > 0 and np.max(magnitudes) >= 20 * np.min(magnitudes):
        extent.set_yscale("log")
    else:
        extent.set_ylim(bottom=0)
    extent.set(title="(a) Radial extent of the source",
               xlabel=r"Roughness wavenumber $\kappa\delta$")
    extent.legend(frameon=False, fontsize=9, loc="best")

    points = np.sort(phase, order="phase_shift")
    shift, response = points["phase_shift"], points["abs_at_375"]
    phase_ax.axvline(0, color="#a1aebb", linewidth=1, linestyle="--")
    phase_ax.plot(shift, response, color=INK, marker="o", markersize=5, lw=1.45)
    unchanged = np.isclose(shift, 0.0, rtol=0, atol=1e-12)
    phase_ax.scatter(shift[unchanged], response[unchanged], s=48, color="#b44836",
                     zorder=3, label="Original phase")
    phase_ax.set(title="(b) Phase change of the near source",
                 xlabel=r"Imposed radial phase slope shift $\Delta\kappa\delta$", ylim=(0, None))
    phase_ax.legend(frameon=False, fontsize=9, loc="best")

    for axis in (extent, phase_ax):
        axis.set_ylabel(r"$|\hat a_{\rm I}|/(\Omega\delta)$")
        axis.grid(axis="y", which="both", alpha=0.7, linewidth=0.6)
    save(fig, folder, "hlns_scattering_source_check")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = Path(__file__).resolve().parent / "results" / "hlns_scattering"
    parser.add_argument("folder", nargs="?", type=Path, default=default)
    folder = parser.parse_args().folder
    amplitudes = read_csv(folder / "amplitudes.csv")
    kappa = plot_amplitudes(folder, amplitudes)
    plot_fields(folder, read_csv(folder / "fields.csv"), kappa)
    phase = folder / "phase_control.csv"
    source_columns = {"near_re", "near_im", "guard_re", "guard_im"}
    if phase.is_file() and source_columns.issubset(amplitudes.dtype.names):
        plot_source_check(folder, amplitudes, read_csv(phase))


if __name__ == "__main__":
    main()
