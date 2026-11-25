"""Visualize the stator body-force case and Type-I reconstruction from HLNS."""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, SymLogNorm
from matplotlib.ticker import LogFormatterMathtext
import numpy as np


INK = "#263648"
BLUE = "#136e9e"
ORANGE = "#a95028"
ROTOR_LIMIT = 0.18
CUT = 0.0478
DPI = 450


def read_grid(path):
    rows = np.genfromtxt(path, delimiter=",", names=True)
    rows = np.sort(rows, order=("r", "z_over_gap"))
    r, z = np.unique(rows["r"]), np.unique(rows["z_over_gap"])
    if len(rows) != len(r) * len(z):
        raise ValueError(f"Expected a complete r-z grid in {path}")
    fields = {name: rows[name].reshape(len(r), len(z)).T for name in rows.dtype.names[2:]}
    return r, z, fields


def complex_field(fields, name):
    return fields[f"{name}_re"] + 1j * fields[f"{name}_im"]


def at_height(z, field, height):
    j = np.searchsorted(z, height)
    weight = (height - z[j-1]) / (z[j] - z[j-1])
    return (1 - weight) * field[j-1, :] + weight * field[j, :]


def save(fig, folder, name):
    path = folder / f"{name}.png"
    fig.savefig(path, dpi=DPI, facecolor="white")
    plt.close(fig)
    print(f"Wrote {path}")


def signed_field(ax, r, z, field, limit, title):
    mesh = ax.pcolormesh(r, z, np.real(field), shading="gouraud", cmap="RdBu_r",
                         vmin=-limit, vmax=limit)
    ax.set(xlim=(r[0], r[-1]), ylim=(0, ROTOR_LIMIT), title=title,
           xlabel=r"Radius $r/\delta$")
    return mesh


def direct_figure(folder, r, z, fields, v, v_mode, window):
    fig = plt.figure(figsize=(12, 6.75), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.065, h_pad=0.08)
    fig.suptitle(
        r"Direct response to stator body forcing   ·   $Re_h=1000$, $n=16$, $\omega_{\rm rot}/\Omega=8$",
        fontsize=15, fontweight="semibold",
    )
    grid = fig.add_gridspec(2, 1, height_ratios=(1.28, 1))
    top = grid[0].subgridspec(1, 2, width_ratios=(2.35, 1), wspace=0.06)
    bottom = grid[1].subgridspec(1, 2, wspace=0.13)
    a = fig.add_subplot(top[0])
    detail = fig.add_subplot(top[1])

    magnitude = np.sqrt(np.abs(complex_field(fields, "u"))**2 + np.abs(v)**2
                        + np.abs(complex_field(fields, "w"))**2)
    decades = 10.0**np.arange(-7, -1)
    mesh = a.pcolormesh(r, z, np.maximum(magnitude, decades[0]), shading="gouraud", cmap="rainbow",
                        norm=LogNorm(vmin=decades[0], vmax=magnitude.max()))
    scale = fig.colorbar(mesh, ax=a, label=r"$|\hat{\mathbf{u}}|/(\Omega\delta)$",
                         ticks=decades, format=LogFormatterMathtext(), pad=0.018, extend="min")
    scale.minorticks_off()
    for left, right, name in ((r[0], r[0] + 40, "Inner\nsponge"),
                              (r[-1] - 30, r[-1], "Outer\nsponge")):
        a.axvspan(left, right, fc="#c5d6e5", alpha=0.13, linewidth=0)
        edge = right if left == r[0] else left
        a.axvline(edge, color="white", alpha=0.38, ls=":", lw=0.85)
        a.text((left + right)/2, 0.48, name, color="white", va="center", ha="center", fontsize=8.5)

    iz, ir = np.unravel_index(np.argmax(fields["force_abs"]), fields["force_abs"].shape)
    source_peak = (r[ir], z[iz])
    a.plot(*source_peak, marker="o", ms=4.4, mfc=INK, mec="white", mew=0.85, zorder=5)
    a.annotate("Force center", xy=source_peak, xytext=(328, 0.79), ha="left", va="center",
               color=INK, fontsize=8.5,
               arrowprops={"arrowstyle": "-", "color": INK, "lw": 0.8, "shrinkB": 4})

    x0, x1 = 220, 290
    z0, z1 = 0.83, 1.0
    a.add_patch(plt.Rectangle((x0, z0), x1-x0, z1-z0, fill=False, ec=INK, lw=1.25, ls="--"))
    a.text((x0+x1)/2, z0-0.035, "Stator-layer zoom", ha="center", va="top", color=INK, fontsize=8.5)
    rv = r[window]
    a.add_patch(plt.Rectangle((r[window][0], 0), r[window][-1]-r[window][0], ROTOR_LIMIT,
                              fill=False, ec="white", ls=":", lw=1.15))
    a.text((rv[0]+rv[-1])/2, ROTOR_LIMIT+0.03, "(b, c)", color="white", ha="center", fontsize=8.5)
    a.set(xlim=(r[0], r[-1]), ylim=(0, 1), ylabel=r"Axial coordinate $\zeta/Z$",
          xlabel=r"Radius $r/\delta$", title="(a) Full-gap velocity magnitude")
    a.text(r[0]+4, 0.965, "Stator", va="top", color="white", fontsize=9)
    a.text(r[0]+4, 0.035, "Rotor", va="bottom", color="white", fontsize=9)

    ri = (x0 <= r) & (r <= x1)
    zi = z >= z0 - 0.02
    # The forcing is radial, but the inward phase progression is clearer in v.
    stator_v = v[zi][:, ri].real / 1e-4
    mesh = detail.pcolormesh(r[ri], z[zi], stator_v, shading="gouraud", cmap="RdBu_r",
                             norm=SymLogNorm(linthresh=0.03, vmin=-3, vmax=3))
    detail.set(xlim=(x0, x1), ylim=(z0, z1), xticks=[220, 240, 260, 280], yticks=[0.85, 0.90, 0.95, 1],
               xlabel=r"Radius $r/\delta$", ylabel=r"$\zeta/Z$", title="Stator-layer zoom")
    for spine in detail.spines.values():
        spine.set_visible(True)
        spine.set_color("#478293")
    detail.annotate("Upstream phase", xy=(0.11, 0.925), xytext=(0.27, 0.925), xycoords="axes fraction",
                    va="center", fontsize=8.5, color=INK,
                    arrowprops={"arrowstyle": "->", "color": INK, "lw": 1.05},
                    bbox={"fc": "white", "ec": "none", "alpha": 0.83, "pad": 2})
    cb = fig.colorbar(mesh, ax=detail, label=r"$\mathrm{Re}(\hat v)/(10^{-4}\Omega\delta)$", pad=0.02)
    cb.set_ticks([-3, -0.3, -0.03, 0, 0.03, 0.3, 3],
                 labels=["−3", "−0.3", "−0.03", "0", "0.03", "0.3", "3"])
    cb.minorticks_off()

    b = fig.add_subplot(bottom[0])
    c = fig.add_subplot(bottom[1], sharex=b, sharey=b)
    rotor = z <= ROTOR_LIMIT + 0.025
    total = v[rotor][:, window].real / 1e-5
    reconstructed = v_mode[rotor][:, window].real / 1e-7
    mesh = b.pcolormesh(rv, z[rotor], total, shading="gouraud", cmap="rainbow", vmin=0, vmax=4.2)
    fig.colorbar(mesh, ax=b, ticks=[0, 1, 2, 3, 4], pad=0.02,
                 label=r"$\mathrm{Re}(\hat v)/(10^{-5}\Omega\delta)$")
    mesh = c.pcolormesh(rv, z[rotor], reconstructed, shading="gouraud", cmap="RdBu_r", vmin=-5, vmax=5)
    fig.colorbar(mesh, ax=c, ticks=[-5, -2.5, 0, 2.5, 5], pad=0.02,
                 label=r"$\mathrm{Re}(\hat v_{\rm I})/(10^{-7}\Omega\delta)$")
    b.set(xlim=(rv[0], rv[-1]), ylim=(0, ROTOR_LIMIT), xlabel=r"Radius $r/\delta$",
          title="(b) Rotor layer · HLNS total response", yticks=[0, 0.05, 0.10, 0.15, 0.18])
    c.set(xlabel=r"Radius $r/\delta$", title="(c) Rotor layer · Type-I reconstruction")
    b.set_ylabel(r"Axial coordinate $\zeta/Z$")
    c.tick_params(labelleft=False, left=False)
    save(fig, folder, "step2_hlns_direct_fields")


def boundary_figure(folder, r, z, v, v_mode, window, old_r, old_z, old_v):
    fig = plt.figure(figsize=(10.1, 6.5), layout="constrained")
    fig.suptitle("Rotor-layer response before and after moving the radial boundaries",
                 fontsize=15, fontweight="semibold")
    grid = fig.add_gridspec(2, 2, height_ratios=(1, 0.9))
    a = fig.add_subplot(grid[0, 0])
    b = fig.add_subplot(grid[0, 1], sharex=a, sharey=a)
    left, right = r[window][[0, -1]]
    earlier = (left <= old_r) & (old_r <= right)
    limit = max(np.abs(old_v[old_z <= ROTOR_LIMIT][:, earlier].real).max(),
                np.abs(v[z <= ROTOR_LIMIT][:, window].real).max())
    mesh = signed_field(a, old_r[earlier], old_z, old_v[:, earlier], limit, "(a) Original Step 2 domain")
    signed_field(b, r[window], z, v[:, window], limit, "(b) Expanded domain with both sponges")
    a.set_ylabel(r"Axial coordinate $\zeta/Z$")
    b.tick_params(labelleft=False)
    fig.colorbar(mesh, ax=(a, b), label=r"$\mathrm{Re}(\hat v)/(\Omega\delta)$", pad=0.018)

    c = fig.add_subplot(grid[1, :])
    c.semilogy(old_r[earlier], np.abs(at_height(old_z, old_v[:, earlier], CUT)), "--", color=INK,
               lw=1.6, label="Original HLNS")
    c.semilogy(r[window], np.abs(at_height(z, v[:, window], CUT)), color=BLUE,
               lw=1.6, label="Expanded HLNS")
    c.semilogy(r[window], np.abs(at_height(z, v_mode[:, window], CUT)), color=ORANGE,
               lw=1.6, label="Type-I reconstruction in expanded domain")
    c.set(xlim=(left, right), xlabel=r"Radius $r/\delta$",
          ylabel=r"$|\hat v|/(\Omega\delta)$",
          title=rf"(c) Azimuthal velocity amplitude at $\zeta/Z={CUT}$")
    c.grid(axis="y", which="major", alpha=0.2)
    fig.legend(*c.get_legend_handles_labels(), ncols=3, fontsize=9, frameon=False,
               loc="outside lower center")
    save(fig, folder, "step2_hlns_direct_boundary_comparison")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = Path(__file__).resolve().parent / "results" / "global_check"
    parser.add_argument("folder", nargs="?", type=Path, default=default)
    folder = parser.parse_args().folder
    plt.rcParams.update({"font.size": 10.5, "axes.titlelocation": "left", "axes.spines.top": False,
                         "axes.spines.right": False, "axes.edgecolor": "#8597a7",
                         "text.color": INK, "axes.labelcolor": INK})

    r, z, fields = read_grid(folder / "step2_hlns_direct_fields.csv")
    v, v_mode = (complex_field(fields, key) for key in ("v", "type_i_v"))
    window = np.all(np.isfinite(v_mode), axis=0)
    if np.count_nonzero(window) < 2:
        raise ValueError("Expected a Type-I reconstruction at multiple radial stations")
    direct_figure(folder, r, z, fields, v, v_mode, window)
    original = folder / "step2_hlns_azimuthal_fields.csv"
    if original.is_file():
        old_r, old_z, old_fields = read_grid(original)
        boundary_figure(folder, r, z, v, v_mode, window, old_r, old_z, complex_field(old_fields, "force_v"))


if __name__ == "__main__":
    main()
