"""Plot full-gap HLNS fields and radial amplitudes for the outlet comparison."""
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
INK = "#26384b"
COMMON_RANGE = (275, 410)
EXTENDED_RANGE = (410, 550)
BASELINE_OUTLET = 450
EXTENDED_SPONGE = 530
CASES = {
    "baseline": (r"450, width 30, damping 4", INK),
    "extended": (r"550, width 30, damping 4", "#236fa1"),
    "extended_strong": (r"550, width 20, damping 8", "#b44836"),
}


def field_grid(data, case, field):
    rows = np.sort(data[(data["case"] == case) & (data["field"] == field)], order=("r", "eta"))
    r, eta = np.unique(rows["r"]), np.unique(rows["eta"])
    if not len(rows) or len(rows) != len(r) * len(eta):
        raise ValueError(f"Expected a complete (r, eta) grid for {case}/{field}")
    amplitude = np.hypot(rows["v_re"], rows["v_im"]).reshape(len(r), len(eta)).T
    return r, eta, amplitude


def plot_field_row(fig, axes, color_axis, data, field, label, first_row):
    ranges = (COMMON_RANGE, COMMON_RANGE, EXTENDED_RANGE)
    grids = {case: field_grid(data, case, field) for case in ("baseline", "extended_strong")}
    panels = []
    for case, limits in zip(("baseline", "extended_strong", "extended_strong"), ranges):
        r, eta, amplitude = grids[case]
        columns = (r >= limits[0]) & (r <= limits[1])
        if not columns.any():
            raise ValueError(f"No plotted radii in {case}/{field} over {limits}")
        panels.append((r[columns], eta, amplitude[:, columns]))
    peak = max(amplitude.max() for _, _, amplitude in panels)
    if not np.isfinite(peak) or peak <= 0:
        raise ValueError(f"Expected a finite nonzero velocity in {field}")
    decade = np.floor(np.log10(peak))
    ticks = 10.0 ** np.arange(decade - 6, decade + 1)
    floor = ticks[0]
    norm = LogNorm(vmin=floor, vmax=peak)

    for axis, (r, eta, amplitude), limits in zip(axes, panels, ranges):
        mesh = axis.pcolormesh(r, eta, np.maximum(amplitude, floor), cmap="rainbow",
                               norm=norm, shading="auto")
        axis.set(xlim=limits, ylim=(0, 1))
        if not first_row:
            axis.set_xlabel(r"Radius $r/\delta$")
    for wall in (BASELINE_OUTLET, EXTENDED_SPONGE):
        axes[2].axvline(wall, color="white", linestyle="--", linewidth=0.9, alpha=0.8)
    axes[2].set_xticks((410, 450, 490, 530, 550))
    axes[0].set_ylabel(r"Axial position $\zeta/Z$")
    for axis in axes[1:]:
        axis.tick_params(axis="y", labelleft=False)
    colorbar = fig.colorbar(mesh, cax=color_axis, extend="min", ticks=ticks,
                           format=LogFormatterMathtext(), label=label)
    colorbar.minorticks_off()


def plot_profiles(axes, data):
    incident_axis, scattering_axis = axes
    for case, (label, color) in CASES.items():
        incident = np.sort(data[(data["case"] == case) & (data["field"] == "incident")], order="r")
        if not len(incident):
            raise ValueError(f"No incident profiles for {case}")
        incident_axis.semilogy(incident["r"], incident["core_v"], color=color, lw=1.65, label=label)
        for field, style in (("full", "-"), ("near", "--")):
            rows = np.sort(data[(data["case"] == case) & (data["field"] == field)], order="r")
            amplitude = np.hypot(rows["type_i_re"], rows["type_i_im"])
            valid = np.isfinite(amplitude) & (amplitude > 0)
            if not np.any(valid):
                raise ValueError(f"No Type-I samples for {case}/{field}")
            scattering_axis.semilogy(rows["r"][valid], amplitude[valid], color=color,
                                     linestyle=style, lw=1.65)

    incident_axis.set(title="Incident core peak", ylabel=r"Peak $|\hat v_f|/(\Omega\delta)$")
    incident_axis.legend(frameon=False, loc="best", title=r"Outlet and sponge width in $\delta$")
    scattering_axis.set(title="Scattered Type-I amplitude", ylabel=r"$|A_{\rm I}|/(\Omega\delta)$")
    source_styles = [
        Line2D([0], [0], color=INK, linestyle=style, label=label)
        for style, label in (("-", "Full source"), ("--", "Near-roughness source"))
    ]
    scattering_axis.legend(handles=source_styles, frameon=False, loc="best")
    for axis in axes:
        axis.axvline(BASELINE_OUTLET, color="#8295a7", ls=":", lw=1.05)
        axis.axvspan(EXTENDED_SPONGE, EXTENDED_RANGE[1], color="#8295a7", alpha=0.15)
        axis.set(xlim=(COMMON_RANGE[0], EXTENDED_RANGE[1]), xlabel=r"Radius $r/\delta$")
        axis.grid(axis="y", which="major", linewidth=0.65)


def plot_comparison(fields, profiles, output):
    plt.rcParams.update({
        "font.size": 10, "text.color": INK, "axes.labelcolor": INK, "axes.titlelocation": "left",
        "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#8295a7",
        "grid.color": "#dce5ed", "axes.axisbelow": True, "legend.fontsize": 8.4,
        "legend.title_fontsize": 8.4,
    })
    fig = plt.figure(figsize=(13.75, 8.55), layout="constrained")
    sections = fig.add_gridspec(2, 1, height_ratios=(2, 1))
    maps = sections[0].subgridspec(2, 4, width_ratios=(1, 1, 1, 0.04))
    curves = sections[1].subgridspec(1, 2)
    fig.suptitle("HLNS outlet and sponge sensitivity", fontsize=15, fontweight="semibold")
    for row, (field, label) in enumerate((
        ("incident", r"$|\hat v_f|/(\Omega\delta)$, $n=-10$"),
        ("full", r"$|\hat v_{hf}|/(\Omega\delta)$, $n=16$"),
    )):
        axes = [fig.add_subplot(maps[row, col]) for col in range(3)]
        if row == 0:
            titles = (r"Baseline, outlet $450\delta$", r"Stronger sponge, outlet $550\delta$",
                      "Extended downstream field")
            for axis, title in zip(axes, titles):
                axis.set_title(title)
        plot_field_row(fig, axes, fig.add_subplot(maps[row, 3]), fields, field, label, row == 0)
    plot_profiles([fig.add_subplot(curves[0, col]) for col in range(2)], profiles)
    fig.savefig(output, dpi=DPI, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = Path(__file__).resolve().parent / "results" / "hlns_outlet_sensitivity"
    parser.add_argument("folder", nargs="?", type=Path, default=default)
    folder = parser.parse_args().folder
    fields = np.genfromtxt(folder / "fields.csv", names=True, delimiter=",", dtype=None,
                           encoding="utf-8", usecols=("case", "field", "r", "eta", "v_re", "v_im"))
    profiles = np.genfromtxt(folder / "profiles.csv", names=True, delimiter=",", dtype=None,
                             encoding="utf-8")
    output = folder / "hlns_outlet_sensitivity.png"
    plot_comparison(fields, profiles, output)
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
