import csv
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np

OUT_DIR = os.path.join(os.path.dirname(__file__), "results", "hlns_roughness_closure")
DELTA_UM = 500.0  # reference rotor boundary-layer thickness delta = 0.5 mm = 500 um


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def style_axes():
    plt.rcParams.update({
        "font.size": 10.5,
        "axes.titlesize": 11.2,
        "axes.labelsize": 10.2,
        "legend.fontsize": 8.6,
        "xtick.labelsize": 9.5,
        "ytick.labelsize": 9.5,
        "figure.dpi": 150,
    })


def add_micron_axis(ax, show_label=True):
    ax_um = ax.twinx()
    ax_um.set_yscale("log")
    lo, hi = ax.get_ylim()
    ax_um.set_ylim(lo * DELTA_UM, hi * DELTA_UM)
    ax_um.yaxis.set_major_locator(ticker.LogLocator(base=10.0, numticks=10))
    ax_um.yaxis.set_minor_locator(ticker.LogLocator(base=10.0, subs=np.arange(2, 10) * 0.1, numticks=12))
    ax_um.yaxis.set_minor_formatter(ticker.NullFormatter())
    if show_label:
        ax_um.set_ylabel(r"Physical height $h_{\mathrm{phys}}\ (\mu\mathrm{m})$ at $\delta_{\mathrm{ref}}=0.5\,\mathrm{mm}$")
    else:
        ax_um.set_yticklabels([])
    return ax_um


def plot_width_conversion(width_rows, opt_rows, spot_rows, scaling_rows):
    fig, axes = plt.subplots(1, 2, figsize=(13.6, 5.9))

    series_specs = [
        (1000, -8, dict(color="#1f77b4", ls="-", lw=2.3, label=r"$Re_h=1000,\ n_f=-8$ (primary)")),
        (1000, -10, dict(color="#1f77b4", ls="--", lw=1.9, label=r"$Re_h=1000,\ n_f=-10$ (resonant)")),
        (2000, -8, dict(color="#d62728", ls="-", lw=2.3, label=r"$Re_h=2000,\ n_f=-8$ (primary)")),
        (2000, -10, dict(color="#d62728", ls="--", lw=1.9, label=r"$Re_h=2000,\ n_f=-10$ (resonant)")),
    ]

    grouped = {}
    for row in width_rows:
        key = (int(row["re"]), int(row["nf"]))
        grouped.setdefault(key, []).append(row)
    for key in grouped:
        grouped[key].sort(key=lambda r: float(r["c"]))

    opt_map = {(int(r["re"]), int(r["nf"])): r for r in opt_rows}
    scale_map = {(int(r["re"]), int(r["nf"])): r for r in scaling_rows}

    polish_lo, polish_hi = 0.05 / DELTA_UM, 0.5 / DELTA_UM
    mach_lo, mach_hi = 1.0 / DELTA_UM, 10.0 / DELTA_UM

    legend_handles = []
    legend_labels = []

    for idx, (ax, geom_flat, geom_wf12, opt_c_key, opt_h_key, title) in enumerate([
        (axes[0], "h_array_U_flat", "h_array_U_wf12", "c_arr_opt_flat", "h_arr_opt_U_flat",
         r"(a) Unmodulated $n_h$-bump array: $h_{\mathrm{array}}^*(c)/\delta$"),
        (axes[1], "h_3d_U_flat", "h_3d_U_wf12", "c_3d_opt_flat", "h_3d_opt_U_flat",
         r"(b) Isolated 3D circular bump: $h_{\mathrm{3D}}^*(c)/\delta$"),
    ]):
        ax.axhspan(polish_lo, polish_hi, color="#2ca02c", alpha=0.12, zorder=0)
        ax.axhspan(mach_lo, mach_hi, color="#ff7f0e", alpha=0.12, zorder=0)
        ax.axhline(0.1, color="#555555", ls=(0, (4, 3)), lw=1.1, zorder=2)

        # Finite forcing-width band [Wf=12 delta, Wf=Inf] on primary (Re=1000, nf=-8)
        rows_pri = grouped[(1000, -8)]
        c_pri = np.array([float(r["c"]) for r in rows_pri])
        h_pri_flat = np.array([float(r[geom_flat]) for r in rows_pri])
        h_pri_wf12 = np.array([float(r[geom_wf12]) for r in rows_pri])
        band = ax.fill_between(c_pri, h_pri_wf12, h_pri_flat, color="#1f77b4", alpha=0.14, zorder=2)
        wf12_line, = ax.semilogy(c_pri, h_pri_wf12, color="#1f77b4", ls=":", lw=1.3, alpha=0.85, zorder=2)
        if idx == 0:
            legend_handles.append(wf12_line)
            legend_labels.append(r"Finite $W_f=12\delta$ bound ($Re_h=1000,\ n_f=-8$)")

        for re, nf, kw in series_specs:
            rows = grouped[(re, nf)]
            c = np.array([float(r["c"]) for r in rows])
            h = np.array([float(r[geom_flat]) for r in rows])
            line, = ax.semilogy(c, h, **kw, zorder=3)
            if idx == 0:
                legend_handles.append(line)
                legend_labels.append(kw["label"])

            orow = opt_map[(re, nf)]
            c_opt = float(orow[opt_c_key])
            h_opt = float(orow[opt_h_key])
            ax.scatter([c_opt], [h_opt], color=kw["color"], edgecolor="k",
                       s=44, zorder=5, marker="o")

        if idx == 0:
            hstar_U_pri = float(scale_map[(1000, -8)]["hstar_U"])
            c_spots = [float(r["c"]) for r in spot_rows]
            h_spots = [2.0 * hstar_U_pri / float(r["ratio_hlns"]) for r in spot_rows]
            star = ax.scatter(c_spots, h_spots, marker="*", s=210, color="#ffcc00",
                              edgecolor="k", linewidth=0.9, zorder=7)
            legend_handles.append(star)
            legend_labels.append(r"2D HLNS [396, 420] ($Re_h=1000,\ n_f=-8$)")

            ax.annotate(
                f"2D HLNS ($c=1.5, 3.0\\delta$)\n"
                f"{h_spots[0]*DELTA_UM:.2f}, {h_spots[1]*DELTA_UM:.2f} $\\mu$m\n"
                f"({float(spot_rows[1]['factor_flat']):.2f}x vs $W_f=\\infty$ at $3\\delta$)",
                xy=(c_spots[1], h_spots[1]), xytext=(1.0, 2.2e-2),
                fontsize=8.3,
                bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#666666", alpha=0.94),
                arrowprops=dict(arrowstyle="->", color="k", lw=1.0),
                zorder=8,
            )
            ax.annotate(
                f"$c=6.0\\delta$: {h_spots[2]*DELTA_UM:.2f} $\\mu$m\n"
                f"({float(spot_rows[2]['factor_flat']):.2f}x vs $W_f=\\infty$)",
                xy=(c_spots[2], h_spots[2]), xytext=(4.0, 6.2e-2),
                fontsize=8.3,
                bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#666666", alpha=0.94),
                arrowprops=dict(arrowstyle="->", color="k", lw=1.0),
                zorder=8,
            )

        ax.set_xlim(0.5, 8.0)
        if idx == 0:
            ax.set_ylim(8e-7, 2.5e-1)
            ax.text(7.75, 0.112, r"Linear limit ($h/\delta\approx 0.1$)",
                    color="#444444", fontsize=8.0, ha="right", va="bottom",
                    bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.78))
            ax.text(7.75, 0.18 / DELTA_UM, "Polish\n0.05–0.5 μm", color="#1b7837",
                    fontsize=8.3, ha="right", va="center", weight="bold",
                    bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.78))
            ax.text(7.75, 4.5 / DELTA_UM, "Machining\n1–10 μm", color="#b35806",
                    fontsize=8.3, ha="right", va="center", weight="bold",
                    bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.78))
            ax.axvline(2.54, color="#555555", ls=":", lw=1.1, zorder=1)
            ax.text(2.40, 1.3e-6, r"$c_{\mathrm{opt}}\approx 2.54\delta$",
                    fontsize=8.7, color="#333333", ha="right")
        else:
            ax.set_ylim(5e-5, 8.5)
            ax.text(7.75, 0.112, r"Linear limit ($h/\delta\approx 0.1$)",
                    color="#444444", fontsize=8.0, ha="right", va="bottom",
                    bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.78))
            ax.text(7.75, 0.20 / DELTA_UM, "Polish\n0.05–0.5 μm", color="#1b7837",
                    fontsize=8.3, ha="right", va="center", weight="bold",
                    bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.78))
            ax.text(7.75, 3.2 / DELTA_UM, "Machining\n1–10 μm", color="#b35806",
                    fontsize=8.3, ha="right", va="center", weight="bold",
                    bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.78))
            ax.axvline(3.52, color="#555555", ls=":", lw=1.1, zorder=1)
            ax.text(3.38, 7.5e-5, r"$c_{\mathrm{opt}}\approx 3.52\delta$",
                    fontsize=8.7, color="#333333", ha="right")

            h_opt_1000_8 = float(opt_map[(1000, -8)][opt_h_key])
            h_opt_1000_10 = float(opt_map[(1000, -10)][opt_h_key])
            h_opt_2000_8 = float(opt_map[(2000, -8)][opt_h_key])
            ax.annotate(
                f"Resonant ($Re_h=1000, n_f=-10$)\n$c=3.51\\delta$: {h_opt_1000_10*DELTA_UM:.1f} μm",
                xy=(3.51, h_opt_1000_10), xytext=(4.3, 0.044),
                fontsize=8.2,
                bbox=dict(boxstyle="round,pad=0.24", fc="white", ec="#1f77b4", alpha=0.92),
                arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.0),
                zorder=8,
            )
            ax.annotate(
                f"Primary ($Re_h=2000, n_f=-8$)\n$c=3.52\\delta$: {h_opt_2000_8*DELTA_UM:.2f} μm",
                xy=(3.52, h_opt_2000_8), xytext=(4.35, 1.3e-4),
                fontsize=8.2,
                bbox=dict(boxstyle="round,pad=0.24", fc="white", ec="#d62728", alpha=0.92),
                arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.0),
                zorder=8,
            )

        ax.set_xlabel(r"Gaussian bump half-width $c/\delta$")
        ax.set_ylabel(r"Critical height $h_{\mathrm{phys},U}^*/\delta$ ($|U_{s,\mathrm{inc}}|=|U_{s,\mathrm{dir}}|$)")
        ax.set_title(title)
        ax.grid(True, which="major", alpha=0.28)
        ax.grid(True, which="minor", alpha=0.10)
        add_micron_axis(ax, show_label=(idx == 1))

    fig.suptitle(
        r"Critical Unmodulated Physical Roughness vs. Bump Width ($\mathcal{R}_s=1$, extended-incident $W_f=\infty$ & $W_f=12\delta$ envelope)",
        fontsize=12.1, fontweight="bold", y=0.98
    )
    fig.legend(legend_handles, legend_labels, loc="upper center", bbox_to_anchor=(0.5, 0.935),
               ncol=3, frameon=True, framealpha=0.95, fontsize=8.5)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.83])

    out_path = os.path.join(OUT_DIR, "physical_roughness_width.png")
    fig.savefig(out_path, dpi=260)
    plt.close(fig)
    print(f"Saved {out_path}")


def plot_regime_map(opt_rows, spot_rows, scaling_rows, pol_rows):
    fig, axes = plt.subplots(1, 2, figsize=(13.6, 6.0))
    opt_map = {(int(r["re"]), int(r["nf"])): r for r in opt_rows}
    scale_map = {(int(r["re"]), int(r["nf"])): r for r in scaling_rows}
    pol_map = {r["polarization"]: r for r in pol_rows}
    Rs = np.logspace(-2, 2, 200)

    specs = [
        (1000, -8, dict(color="#1f77b4", ls="-", lw=2.3, label=r"$Re_h=1000,\ n_f=-8$ (primary)")),
        (1000, -10, dict(color="#1f77b4", ls="--", lw=1.9, label=r"$Re_h=1000,\ n_f=-10$ (resonant)")),
        (2000, -8, dict(color="#d62728", ls="-", lw=2.3, label=r"$Re_h=2000,\ n_f=-8$ (primary)")),
        (2000, -10, dict(color="#d62728", ls="--", lw=1.9, label=r"$Re_h=2000,\ n_f=-10$ (resonant)")),
    ]

    ref_polish = 0.1 / DELTA_UM
    ref_machine = 5.0 / DELTA_UM
    pol_factor = float(pol_map["e_theta"]["hstar_U"]) / float(pol_map["e_r"]["hstar_U"])

    panels = [
        (axes[0], "h_arr_c3_U_flat", r"(a) $n_h$-bump array at $c=3.0\delta$", (1e-8, 3e-1)),
        (axes[1], "h_3d_opt_U_flat", r"(b) Single isolated 3D circular bump at $c_{\mathrm{opt}}\approx 3.52\delta$", (1e-6, 2.5)),
    ]

    legend_handles = []
    legend_labels = []

    for idx, (ax, hkey, title, ylims) in enumerate(panels):
        ax.axvspan(1.0, 20.0, color="#7f7f7f", alpha=0.14, zorder=0)

        h_curves = {}
        for re, nf, kw in specs:
            h_Rs1 = float(opt_map[(re, nf)][hkey])
            h_line = h_Rs1 / Rs
            h_curves[(re, nf)] = h_line
            line, = ax.loglog(Rs, h_line, **kw, zorder=4)
            if idx == 0:
                legend_handles.append(line)
                legend_labels.append(kw["label"])

        ax.fill_between(Rs, h_curves[(1000, -10)], h_curves[(1000, -8)],
                        color="#1f77b4", alpha=0.12, zorder=2)
        ax.fill_between(Rs, h_curves[(2000, -10)], h_curves[(2000, -8)],
                        color="#d62728", alpha=0.12, zorder=2)

        ax.fill_between(Rs, np.maximum(h_curves[(1000, -8)], ylims[0]), ylims[1],
                        color="#ff9896", alpha=0.10, zorder=1)
        ax.fill_between(Rs, ylims[0], np.minimum(h_curves[(2000, -10)], ylims[1]),
                        color="#aec7e8", alpha=0.16, zorder=1)

        ax.axhline(ref_machine, color="#b35806", ls="-.", lw=1.4, zorder=3)
        ax.axhline(ref_polish, color="#1b7837", ls=":", lw=1.6, zorder=3)
        ax.axhline(0.1, color="#555555", ls=(0, (4, 3)), lw=1.1, zorder=2)

        # Polarization range marker (e_r to e_theta = pol_factor x) at Rs = 1 on primary Re=1000 curve
        h_pri_Rs1 = float(opt_map[(1000, -8)][hkey])
        ax.plot([1.0, 1.0], [h_pri_Rs1, h_pri_Rs1 * pol_factor], color="#1f77b4", lw=2.6, zorder=6)
        ax.scatter([1.0], [h_pri_Rs1 * pol_factor], marker="^", s=55, color="#1f77b4", edgecolor="k", lw=0.7, zorder=6)
        if idx == 0:
            ax.annotate(
                rf"$e_r \to e_\theta$ ({pol_factor:.2f}$\times$)",
                xy=(1.0, h_pri_Rs1 * pol_factor),
                xytext=(1.45, h_pri_Rs1 * pol_factor * 1.45),
                fontsize=7.9, color="#0b4f8c", weight="bold",
                bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#1f77b4", alpha=0.88),
                arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=0.9),
                zorder=8,
            )
        else:
            ax.annotate(
                rf"$e_r \to e_\theta$ ({pol_factor:.2f}$\times$)",
                xy=(1.0, h_pri_Rs1 * pol_factor),
                xytext=(0.72, 1.55),
                ha="right",
                fontsize=7.9, color="#0b4f8c", weight="bold",
                bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#1f77b4", alpha=0.88),
                arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=0.9),
                zorder=8,
            )

        if idx == 0:
            spot_c3 = next(r for r in spot_rows if abs(float(r["c"]) - 3.0) < 1e-6)
            h_hlns = 2.0 * float(scale_map[(1000, -8)]["hstar_U"]) / float(spot_c3["ratio_hlns"])
            star = ax.scatter([1.0], [h_hlns], marker="*", s=200, color="#ffcc00",
                              edgecolor="k", lw=0.9, zorder=7)
            legend_handles.append(star)
            legend_labels.append(r"2D HLNS [396, 420] ($Re_h=1000,\ n_f=-8,\ c=3\delta$)")

        ax.set_xlim(1e-2, 1e2)
        ax.set_ylim(ylims)
        ax.set_xlabel(r"Stator-edge velocity spectrum ratio $\mathcal{R}_s = U_{s,\mathrm{long}} / U_{s,\mathrm{short}}$")
        ax.set_ylabel(r"Critical roughness height $h_{\mathrm{phys}}^{\mathrm{crit}}/\delta$")
        ax.set_title(title)
        ax.grid(True, which="major", alpha=0.28)
        ax.grid(True, which="minor", alpha=0.10)
        add_micron_axis(ax, show_label=(idx == 1))

        y_rs_txt = ylims[1] * 0.56
        x_rs_txt = 4.5 if idx == 0 else 6.2
        ax.text(x_rs_txt, y_rs_txt, "Realistic red\nstator spectrum\n" + r"($\mathcal{R}_s\in[1,20]$)",
                ha="center", va="top", fontsize=8.4, color="#333333",
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#aaaaaa", alpha=0.90))

        if idx == 0:
            ax.text(82.0, ref_machine * 0.72, r"Machined ($5\,\mu\mathrm{m}$)",
                    fontsize=8.3, color="#b35806", weight="bold", ha="right", va="top",
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.82))
            ax.text(82.0, ref_polish * 1.28, r"Mirror polish ($0.1\,\mu\mathrm{m}$)",
                    fontsize=8.3, color="#1b7837", weight="bold", ha="right", va="bottom",
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.82))
            ax.text(45.0, 0.033,
                    "Scattering\ndominates\n($|A_{\\mathrm{scat}}|>|A_{\\mathrm{dir}}|$)",
                    fontsize=8.8, color="#8c1d18", fontweight="bold", ha="center", va="center")
        else:
            ax.text(0.014, 0.115, r"Linear limit ($h/\delta\approx 0.1$)",
                    fontsize=8.0, color="#444444", ha="left", va="bottom",
                    bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.80))
            ax.text(82.0, ref_machine * 1.28, r"Machined ($5\,\mu\mathrm{m}$)",
                    fontsize=8.3, color="#b35806", weight="bold", ha="right", va="bottom",
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.82))
            ax.text(0.014, ref_polish * 1.28, r"Mirror polish ($0.1\,\mu\mathrm{m}$)",
                    fontsize=8.3, color="#1b7837", weight="bold", ha="left", va="bottom",
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.82))
            ax.text(45.0, 0.65,
                    "Scattering\ndominates\n($|A_{\\mathrm{scat}}|>|A_{\\mathrm{dir}}|$)",
                    fontsize=8.8, color="#8c1d18", fontweight="bold", ha="center", va="center")

        ax.text(0.055, ylims[0] * 4.5 if idx == 0 else ylims[0] * 3.5,
                "Direct cross-gap\ndominates\n($|A_{\\mathrm{dir}}|>|A_{\\mathrm{scat}}|$)",
                fontsize=8.8, color="#1b4f72", fontweight="bold", ha="center", va="center")

    fig.suptitle(
        r"Competition Regime Map: Stator Spectral Balance $\mathcal{R}_s$ vs. Unmodulated Rotor Roughness ($\delta_{\mathrm{ref}}=0.5\,\mathrm{mm}$)",
        fontsize=12.2, fontweight="bold", y=0.98
    )
    fig.legend(legend_handles, legend_labels, loc="upper center", bbox_to_anchor=(0.5, 0.935),
               ncol=3, frameon=True, framealpha=0.95, fontsize=8.5)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.83])

    out_path = os.path.join(OUT_DIR, "stator_spectrum_regime_map.png")
    fig.savefig(out_path, dpi=260)
    plt.close(fig)
    print(f"Saved {out_path}")


def main():
    style_axes()
    width_rows = read_csv(os.path.join(OUT_DIR, "width_conversion.csv"))
    opt_rows = read_csv(os.path.join(OUT_DIR, "optimal_widths.csv"))
    spot_rows = read_csv(os.path.join(OUT_DIR, "bump_spot_check.csv"))
    scaling_rows = read_csv(os.path.join(OUT_DIR, "stator_edge_scaling.csv"))
    pol_rows = read_csv(os.path.join(OUT_DIR, "polarization_check.csv"))
    plot_width_conversion(width_rows, opt_rows, spot_rows, scaling_rows)
    plot_regime_map(opt_rows, spot_rows, scaling_rows, pol_rows)


if __name__ == "__main__":
    main()
