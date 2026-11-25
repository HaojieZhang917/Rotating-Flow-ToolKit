"""Plot the full-gap response and modal comparison for Type-II scattering."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.ticker import LogFormatterMathtext
import numpy as np


DPI = 450
INK = "#24384b"
BLUE = "#236fa1"
ORANGE = "#ba5a30"
ROTOR_LAYER = 0.18


def read_csv(path):
    return np.atleast_1d(np.genfromtxt(path, names=True, delimiter=",", dtype=None, encoding="utf-8"))


def amplitudes(rows, name):
    return np.hypot(rows[f"{name}_re"], rows[f"{name}_im"])


def field_grid(fields, name, radial_window=None, *, signed=False):
    rows = fields[fields["field"] == name]
    if radial_window is not None:
        lo, hi = radial_window
        rows = rows[(rows["r"] >= lo) & (rows["r"] <= hi)]
    rows = np.sort(rows, order=("r", "eta"))
    r, eta = np.unique(rows["r"]), np.unique(rows["eta"])
    if len(r) < 2 or len(eta) < 2 or len(rows) != len(r) * len(eta):
        raise ValueError(f"Expected a complete radial and axial grid for {name!r}")
    values = rows["v_re"] if signed else amplitudes(rows, "v")
    return r, eta, values.reshape(len(r), len(eta)).T


def draw_field(fig, axis, field, title, label, source):
    r, eta, v = field
    peak = np.max(v)
    if not np.isfinite(peak) or peak <= 0.0:
        raise ValueError("Expected a finite, nonzero velocity for the field color scale")
    decade = int(np.floor(np.log10(peak)))
    ticks = 10.0 ** np.arange(decade - 5, decade + 1)
    floor = ticks[0]
    mesh = axis.pcolormesh(r, eta, np.maximum(v, floor), cmap="rainbow",
                           norm=LogNorm(vmin=floor, vmax=peak), shading="auto")
    bar = fig.colorbar(mesh, ax=axis, ticks=ticks, pad=0.02, extend="min",
                       format=LogFormatterMathtext(), label=label)
    bar.minorticks_off()
    axis.plot(*source, marker="D", markersize=5.3, markerfacecolor="none",
              markeredgecolor="white", markeredgewidth=1.0, clip_on=False)
    axis.set(xlim=(r[0], r[-1]), ylim=(eta[0], eta[-1]), title=title,
             xlabel=r"Radius $r/\delta$", ylabel=r"Axial position $\eta$")


def draw_radial(axis, rows, probe):
    for key, label, color, style in (
        ("near", "Near-source projection", BLUE, "-"),
        ("fit", "Rotor-layer velocity fit", BLUE, ":"),
        ("full", "Full-source projection", INK, "--"),
        ("lst", "Local LST evolution", ORANGE, "-."),
    ):
        v = amplitudes(rows, key)
        good = np.isfinite(v) & (v > 0)
        axis.semilogy(rows["r"][good], v[good], linestyle=style, color=color, lw=1.55, label=label)
    axis.axvline(probe, color="#8191a0", lw=0.9, alpha=0.8)
    axis.set(title="(c) Downstream Type-II amplitude", xlabel=r"Radius $r/\delta$",
             ylabel=r"$|A_{\mathrm{II}}|/(\Omega\delta)$")
    axis.grid(axis="y", which="both", alpha=0.55, lw=0.55, color="#dce5ed")
    axis.legend(frameon=False)


def draw_profile(axis, near, mode, probe):
    profiles = []
    for r, eta, v in (near, mode):
        col = np.flatnonzero(np.isclose(r, probe))
        if not len(col):
            raise ValueError(f"Could not find the axial profile at r/δ={probe:g}")
        keep = eta <= ROTOR_LAYER
        profiles.append((eta[keep], v[keep, col[0]]))
    scale = np.max(profiles[0][1])
    if not np.isfinite(scale) or scale <= 0.0:
        raise ValueError("Expected a finite, nonzero near-source rotor velocity")
    for (eta, v), color, style, label in zip(
        profiles, (BLUE, ORANGE), ("-", "--"), ("Near-source HLNS", "Type-II reconstruction")
    ):
        axis.plot(v / scale, eta, linestyle=style, color=color, lw=1.55, label=label)
    axis.set(title=rf"(d) Rotor layer at $r/\delta={probe:g}$", ylim=(0, ROTOR_LAYER),
             yticks=(0, 0.05, 0.10, 0.15), ylabel=r"Axial position $\eta$",
             xlabel=r"$|\hat v|/\max_{\eta\leq 0.18}|\hat v_{\mathrm{HLNS}}|$")
    axis.legend(frameon=False)


def plot_comparison(fields, profiles, output, center, incident_n):
    incident = field_grid(fields, "incident", (60, 180))
    scattered = field_grid(fields, "scattered", (60, 180))
    near = field_grid(fields, "near", (60, 180))
    mode = field_grid(fields, "mode")
    downstream = profiles[np.isfinite(amplitudes(profiles, "lst"))]
    downstream = np.sort(downstream, order="r")
    probes = np.intersect1d(downstream["r"], np.intersect1d(near[0], mode[0]))
    if probes.size < 2:
        raise ValueError("Expected common downstream radii for response and reconstruction")
    probe = probes[(probes.size - 1) // 2]

    plt.rcParams.update({
        "font.size": 10.2, "text.color": INK, "axes.labelcolor": INK, "axes.titlelocation": "left",
        "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#8295a7",
        "legend.fontsize": 8.5, "axes.axisbelow": True,
    })
    fig, axes = plt.subplots(2, 2, figsize=(11.3, 7.35), layout="constrained")
    fig.suptitle(r"Global scattering at the Type-II target harmonic   ·   $\omega_{\mathrm{rot}}/\Omega=8$",
                 fontsize=15, fontweight="semibold")
    draw_field(fig, axes[0, 0], incident, rf"(a) Incident response, $n_f={incident_n}$",
               r"$|\hat v_f|/(\Omega\delta)$", (center, 0.955))
    draw_field(fig, axes[0, 1], scattered, r"(b) Full scattered response, $n=-7$",
               r"$|\hat v_{hf}|/(\Omega\delta)$", (center, 0.0))
    draw_radial(axes[1, 0], downstream, probe)
    draw_profile(axes[1, 1], near, mode, probe)
    fig.savefig(output, dpi=DPI, facecolor="white")
    plt.close(fig)


def plot_full_domain(folder, center):
    standard = read_csv(folder / "fields.csv")
    extra = read_csv(folder / "early_buffer" / "fields.csv")
    normal_field = field_grid(standard, "scattered")
    damped_field = field_grid(extra, "scattered")
    r, eta, _ = normal_field
    if r[0] != 20 or r[-1] != 550:
        raise ValueError("Expected the exported HLNS domain from 20 to 550")
    if not np.array_equal(damped_field[0], r) or not np.array_equal(damped_field[1], eta):
        raise ValueError("Expected matching full-domain grids for the two scattered fields")

    plt.rcParams.update({
        "font.size": 10.5, "text.color": INK, "axes.labelcolor": INK,
        "axes.titlelocation": "left", "axes.spines.top": False,
        "axes.spines.right": False, "legend.fontsize": 8.5, "axes.axisbelow": True,
    })
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 7.25), layout="constrained")
    fig.suptitle(r"Scattered azimuthal velocity at $n=-7$   ·   $\omega_{\rm rot}/\Omega=8$",
                 fontsize=16, fontweight="semibold")
    for panel, grid, title in zip(axes[0], (normal_field, damped_field),
                                  ("(a) Standard damping", "(b) Added damping from $195\\delta$")):
        draw_field(fig, panel, grid, title, r"$|\hat v_{hf}|/(\Omega\delta)$", (center, 0.0))
        panel.set_yticks((0, 0.25, 0.5, 0.75, 1))
    axes[0, 1].axvline(195, color="white", ls="--", lw=1)

    axis = axes[1, 0]
    for grid, color, name in ((normal_field, ORANGE, "Standard"), (damped_field, BLUE, "Added damping")):
        v = grid[2]
        for mask, style, layer in ((eta >= 0.82, "-", "stator"), (eta <= ROTOR_LAYER, "--", "rotor")):
            peak = v[mask].max(axis=0)
            axis.semilogy(r, np.where(peak > 0, peak, np.nan), color=color, lw=1.55,
                          linestyle=style, label=f"{name}, {layer}")
    axis.axvline(195, color="#687789", ls=":", lw=0.9)
    axis.set(xlim=(20, 550), ylim=(1e-12, 2e4), xlabel=r"Radius $r/\delta$",
             ylabel=r"Layer peak $|\hat v_{hf}|/(\Omega\delta)$", title="(c) Amplitudes on a common scale")
    axis.grid(axis="y", which="major", color="#dce5ed", lw=0.55)
    axis.legend(loc="upper right", ncols=2, frameon=True, facecolor="white", framealpha=0.92)

    axis = axes[1, 1]
    rz, zz, vz = field_grid(extra, "near", (96, 188), signed=True)
    keep = (zz <= ROTOR_LAYER)
    vz = 1e5*vz[keep]
    limit = np.max(np.abs(vz))
    mesh = axis.pcolormesh(rz, zz[keep], vz, cmap="RdBu_r", vmin=-limit, vmax=limit, shading="gouraud")
    axis.axvline(132, ls="--", color=INK, lw=0.95)
    axis.set(xlim=(96, 188), ylim=(0, zz[keep][-1]), xticks=(100, 120, 132, 150, 170, 180),
             yticks=(0, 0.05, 0.1, 0.15), xlabel=r"Radius $r/\delta$",
             ylabel=r"Axial position $\eta$", title="(d) Rotor wave with the near-source forcing")
    fig.colorbar(mesh, ax=axis, pad=0.02, label=r"$\mathrm{Re}(\hat v_{hf})/(10^{-5}\Omega\delta)$")
    output = folder / "hlns_type_ii_field_comparison.png"
    fig.savefig(output, dpi=DPI, facecolor="white")
    plt.close(fig)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = Path(__file__).resolve().parent / "results" / "hlns_type_ii_scattering"
    parser.add_argument("folder", nargs="?", type=Path, default=default)
    parser.add_argument("--center", type=float, default=100.0, help="Source radius in viscous units")
    parser.add_argument("--incident-n", type=int, default=-10)
    parser.add_argument("--full-domain", action="store_true", help="Compare both sponge settings")
    args = parser.parse_args()
    if args.full_domain:
        print(f"Wrote {plot_full_domain(args.folder, args.center)}")
        return
    fields = read_csv(args.folder / "fields.csv")
    profiles = read_csv(args.folder / "profiles.csv")
    output = args.folder / "hlns_type_ii_scattering.png"
    plot_comparison(fields, profiles, output, args.center, args.incident_n)
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
