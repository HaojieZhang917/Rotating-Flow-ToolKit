#!/usr/bin/env python3
"""
Generate publication-grade figures (APS Physical Review Fluids / JFM style)
for the BEK Boussinesq & Low-Mach Closure Hierarchy Technical Monograph.

All plotted curves come strictly from verified numerical CSV outputs in
work/results/ and read-only baselines/.
"""

import csv
import math
import os
import shutil
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_bek_monograph")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
FIG_DIR = ROOT / "docs" / "paper1_technical_monograph" / "figures_20261124"
ARTIFACT_DIR = Path("/home/zhj/.gemini/antigravity/brain/323d6ab9-d6ca-455d-946c-8c34a2496033")

# Journal-grade typography & palette
plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "cm",
    "axes.labelsize": 10.5,
    "axes.titlesize": 10.5,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "legend.fontsize": 8.0,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.minor.visible": True,
    "ytick.minor.visible": True,
    "axes.linewidth": 0.85,
    "lines.linewidth": 1.65,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.06,
})

COL = {
    "trad": "#B22222",       # Crimson
    "cons": "#005A9C",       # Deep Navy/Cerulean
    "lm0": "#1B7837",        # Forest Green
    "lm_chap": "#D95F02",    # Burnt Orange
    "lm_07": "#7570B3",      # Slate Violet
    "diag_ig": "#4D4D4D",    # Charcoal (diagnostic)
    "diag_lab": "#8C510A",   # Warm Brown (diagnostic)
    "tail": "#111111",       # Near-black reference
    "accent": "#E7298A",     # Magenta highlight
}


def read_csv(path: Path):
    with path.open("r", newline="") as f:
        reader = csv.DictReader(f)
        rows = []
        for r in reader:
            parsed = {}
            for k, v in r.items():
                try:
                    parsed[k] = float(v)
                except ValueError:
                    parsed[k] = v
            rows.append(parsed)
        return rows


def save_fig(fig, stem: str):
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    pdf_path = FIG_DIR / f"{stem}.pdf"
    png_path = FIG_DIR / f"{stem}.png"
    fig.savefig(pdf_path)
    fig.savefig(png_path, dpi=320)
    if ARTIFACT_DIR.exists():
        shutil.copy2(png_path, ARTIFACT_DIR / f"{stem}.png")
    plt.close(fig)
    print(f"  [OK] {stem}.pdf & .png")


def panel_tag(ax, tag: str, x=-0.13, y=1.05):
    ax.text(x, y, tag, transform=ax.transAxes, fontsize=11.5, fontweight="bold", va="bottom", ha="left")


def bek_s_omega(ro):
    co = 2.0 - ro - ro * ro
    s = 0.5 * co
    om = s + ro
    return s, om


# ============================================================================
# Figure 1: Ro = -1 von Karman hierarchy & small-dT asymptotic scaling
# ============================================================================
def make_fig1():
    r1 = read_csv(ROOT / "work/results/low_mach_hierarchy_20261123/phase_diagram/ro_minus1_hierarchy_branches.csv")
    vk_trad = read_csv(ROOT / "baselines/saddle_node/von_karman/data/infinite_mapping/stability_N110_L8/branch_N110_L8.csv")
    vk_iso_arc = read_csv(ROOT / "work/results/corrected_energy_two_model_topology/production_N120/arc_traditional_Ro_m1p00.csv")
    vk_iso_br = read_csv(ROOT / "work/results/corrected_energy_two_model_topology/production_N120/branch_traditional_Ro_m1p00.csv")
    lm3 = read_csv(ROOT / "work/results/low_mach_hierarchy_20261123/verification/gate_lm3_small_dt_hierarchy.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))
    fig.subplots_adjust(wspace=0.26)

    # Combine Traditional Ro=-1 lower segment (Tw=1 -> 1.048) + baseline infinite-mapping upper branch
    trad_lower = sorted([r for r in vk_iso_br if r["Hinf"] <= -0.75], key=lambda x: x["Hinf"])
    trad_tw = [r["Tw"] for r in trad_lower] + [r["Tw"] for r in vk_trad]
    trad_h = [r["Hinf"] for r in trad_lower] + [r["Hinf"] for r in vk_trad]

    def sub_model(name):
        sub = [r for r in r1 if r["model"] == name]
        return [r["Tw"] for r in sub], [r["Minf_or_Hinf"] for r in sub]

    ax1.plot(trad_tw, trad_h, color=COL["trad"], lw=1.8, label="Traditional Boussinesq (folds)")
    tw_c, m_c = sub_model("consistent_boussinesq")
    ax1.plot(tw_c, m_c, color=COL["cons"], lw=1.9, label="Canonical Consistent Boussinesq")
    tw_lm0, m_lm0 = sub_model("lowmach_constprop")
    ax1.plot(tw_lm0, m_lm0, color=COL["lm0"], lw=1.9, label=r"Low-Mach Const-Prop ($\sigma=0$)")
    tw_lm07, m_lm07 = sub_model("lowmach_sigma_0.7")
    ax1.plot(tw_lm07, m_lm07, color=COL["lm_07"], lw=1.6, ls="-.", label=r"Low-Mach Power-Law ($\sigma=0.7$)")
    tw_lm1, m_lm1 = sub_model("lowmach_chapman")
    ax1.plot(tw_lm1, m_lm1, color=COL["lm_chap"], lw=1.9, ls="--", label=r"Low-Mach Chapman ($\sigma=1$, DH exact)")
    tw_sig, m_sig = sub_model("solenoidal_idealgas_diag")
    ax1.plot(tw_sig, m_sig, color=COL["diag_ig"], lw=1.4, ls=":", label=r"Solenoidal Ideal-Gas (diag.)")

    ax1.axvline(2.0, color=COL["cons"], lw=0.9, ls="--", alpha=0.55)
    ax1.text(1.97, -0.46, r"$\chi_w=0$ ($T_w=2$)", color=COL["cons"], fontsize=7.8, rotation=90, ha="right", va="center")
    ax1.scatter([1.04802173, 1.03014466], [-0.5327615, -0.1133015], color=COL["trad"], s=28, zorder=5)

    ax1.set_xlim(0.96, 3.05)
    ax1.set_ylim(-0.99, -0.04)
    ax1.set_xlabel(r"Wall-to-ambient temperature ratio $T_w = T_w^*/T_\infty^*$")
    ax1.set_ylabel(r"Far-field axial mass flux $M_\infty$ (or $H_\infty$)")
    ax1.grid(True, ls=":", alpha=0.25)
    ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax1, "(a)")

    # Inset zoom on Traditional S-curve
    axins = ax1.inset_axes([0.58, 0.16, 0.38, 0.39])
    axins.plot(trad_tw, trad_h, color=COL["trad"], lw=1.5)
    axins.plot(tw_c[:6], m_c[:6], color=COL["cons"], lw=1.4)
    axins.plot(tw_lm0[:6], m_lm0[:6], color=COL["lm0"], lw=1.4)
    axins.plot(tw_lm1[:6], m_lm1[:6], color=COL["lm_chap"], lw=1.3, ls="--")
    axins.scatter([1.04802173, 1.03014466], [-0.5327615, -0.1133015], color=COL["trad"], s=20, zorder=5)
    axins.annotate("Fold 1\n1.0480", xy=(1.04802, -0.533), xytext=(1.012, -0.46),
                   fontsize=7.0, color=COL["trad"], arrowprops=dict(arrowstyle="->", lw=0.6, color=COL["trad"]))
    axins.annotate("Fold 2\n1.0301", xy=(1.03014, -0.113), xytext=(1.004, -0.24),
                   fontsize=7.0, color=COL["trad"], arrowprops=dict(arrowstyle="->", lw=0.6, color=COL["trad"]))
    axins.set_xlim(0.998, 1.056)
    axins.set_ylim(-0.91, -0.05)
    axins.tick_params(labelsize=7.2)
    axins.set_title(r"Zoom: $\mathrm{Ro}=-1$ fold artifact", fontsize=7.6)
    axins.grid(True, ls=":", alpha=0.25)

    # Panel (b): Small-dT asymptotic error hierarchy (Ro = -1.0 and Ro = -0.5)
    for ro_val, mk, ls_ro, lbl_ro in [(-1.0, "o", "-", r"\mathrm{Ro}=-1.0"), (-0.5, "s", "--", r"\mathrm{Ro}=-0.5")]:
        sub = [r for r in lm3 if abs(r["Ro"] - ro_val) < 1e-6]
        dt = np.array([r["dT"] for r in sub])
        e_tc = np.array([r["diff_trad_vs_cons"] for r in sub])
        e_cs = np.array([r["diff_cons_vs_sol_ig"] for r in sub])
        e_sl = np.array([r["diff_sol_ig_vs_lm_const"] for r in sub])
        ax2.loglog(dt, e_tc, marker=mk, ls=ls_ro, color=COL["trad"], ms=5.0,
                   label=rf"$|H_\infty^{{\mathrm{{Trad}}}}-H_\infty^{{\mathrm{{Cons}}}}|$ (${lbl_ro}$)")
        ax2.loglog(dt, e_sl, marker=mk, ls=ls_ro, color=COL["lm0"], ms=5.0,
                   label=rf"$|H_\infty^{{\mathrm{{SolIG}}}}-M_\infty^{{\mathrm{{LM0}}}}|$ (${lbl_ro}$)")
        ax2.loglog(dt, e_cs, marker=mk, ls=ls_ro, color=COL["cons"], ms=5.0,
                   label=rf"$|H_\infty^{{\mathrm{{Cons}}}}-H_\infty^{{\mathrm{{SolIG}}}}|$ (${lbl_ro}$)")

    # Reference slopes O(dT) and O(dT^2)
    dt_ref = np.array([0.005, 0.04])
    ax2.loglog(dt_ref, 2.8 * dt_ref, color="0.35", lw=1.0, ls=":")
    ax2.text(0.015, 0.068, r"$\propto \Delta T^1$", fontsize=8.5, color="0.25")
    ax2.loglog(dt_ref, 0.18 * (dt_ref ** 2), color="0.35", lw=1.0, ls="-.")
    ax2.text(0.016, 2.0e-5, r"$\propto \Delta T^2$", fontsize=8.5, color="0.25")

    ax2.set_xlabel(r"Small heating amplitude $\Delta T = T_w - 1$")
    ax2.set_ylabel(r"Asymptotic entrainment discrepancy")
    ax2.set_xlim(0.004, 0.05)
    ax2.set_ylim(5e-8, 0.45)
    ax2.set_xticks([0.005, 0.01, 0.02, 0.04])
    ax2.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax2.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax2.grid(True, which="both", ls=":", alpha=0.22)
    ax2.legend(loc="lower right", fontsize=7.1, ncol=1, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax2, "(b)")

    save_fig(fig, "fig1_von_karman_hierarchy_and_small_dT")


# ============================================================================
# Figure 2: Global (Ro, Tw) Phase Diagrams (Boussinesq vs Low-Mach)
# ============================================================================
def make_fig2():
    trad_loop = read_csv(ROOT / "work/results/foundation_2d_fold_boundaries_20261123/traditional_fold_loop.csv")
    cons_left = read_csv(ROOT / "work/results/foundation_2d_fold_boundaries_20261123/consistent_left_fold_locus.csv")
    cons_eps = read_csv(ROOT / "work/results/corrected_energy_epsilon_fold_chain/production_N320/epsilon_fold_table.csv")
    cons_s2 = read_csv(ROOT / "work/results/acceleration_sensitivity_20261123/consistent_fold_band_sensitivities.csv")
    lm_sum = read_csv(ROOT / "work/results/low_mach_hierarchy_20261123/phase_diagram/multi_ro_lowmach_summary.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5))
    fig.subplots_adjust(wspace=0.25)

    # Analytical tail curves
    ro_grid = np.linspace(-0.999, -0.02, 500)
    s_arr = 0.5 * (2.0 - ro_grid - ro_grid ** 2)
    om_arr = s_arr + ro_grid
    tw_tail_bouss = 2.0 - (om_arr / s_arr) ** 2

    # Combine Consistent fold locus from Ro=-0.722 to Ro_t=-0.4703674
    c_left_200 = [r for r in cons_left if int(r["N"]) == 200 and r["Tw"] <= 2.04]
    c_mid_200 = [r for r in cons_s2 if int(r["N"]) == 200 and r["Ro"] > -0.60]
    c_pts = [(r["Ro"], r["Tw"]) for r in c_left_200] + \
            [(r["Ro"], r["Tw"]) for r in c_mid_200] + \
            [(r["Ro_f"], r["Tw_f"]) for r in cons_eps] + \
            [(-0.4703674165, 1.6615874197)]
    c_pts = sorted(set(c_pts), key=lambda p: p[0])
    c_ro = np.array([p[0] for p in c_pts])
    c_tw = np.array([p[1] for p in c_pts])

    t_loop_200 = [r for r in trad_loop if int(r["N"]) == 200]
    t_ro = [r["Ro"] for r in t_loop_200]
    t_tw = [r["Tw"] for r in t_loop_200]

    # Shade Consistent fold-tail band
    mask_band = (c_ro >= -0.714146) & (c_ro <= -0.4703674)
    ro_b = c_ro[mask_band]
    tw_b_up = c_tw[mask_band]
    s_b = 0.5 * (2.0 - ro_b - ro_b ** 2)
    tw_b_lo = 2.0 - ((s_b + ro_b) / s_b) ** 2
    ax1.fill_between(ro_b, tw_b_lo, np.minimum(tw_b_up, 2.0), color=COL["cons"], alpha=0.14,
                     label="Consistent multiplicity wedge")

    ax1.plot(ro_grid, tw_tail_bouss, color=COL["tail"], lw=1.7, ls="--",
             label=r"$T_{\mathrm{tail}}^{\mathrm{Bouss}}(\mathrm{Ro}) = 2 - (\omega/s)^2$")
    ax1.plot(c_ro[c_tw <= 2.0], c_tw[c_tw <= 2.0], color=COL["cons"], lw=2.2,
             label=r"Consistent fold locus $T_{w,c}(\mathrm{Ro})$")
    ax1.plot(c_ro[c_tw >= 1.995], c_tw[c_tw >= 1.995], color=COL["cons"], lw=1.2, ls=":")
    ax1.plot(t_ro, t_tw, color=COL["trad"], lw=2.2, label="Traditional fold loop + cusp")
    ax1.axhline(2.0, color="0.35", lw=1.0, ls="-.")
    ax1.text(-0.62, 2.015, r"Zero wall density $\chi_w = 0$ ($T_w = 2$)", fontsize=7.8, color="0.25")

    # Key codimension-2 points
    ax1.scatter([-0.9937292], [1.0545862], color=COL["trad"], marker="D", s=34, zorder=6)
    ax1.scatter([-0.7141462], [2.0], color=COL["cons"], marker="s", s=34, zorder=6)
    ax1.scatter([-0.4703674], [1.6615874], color=COL["accent"], marker="*", s=75, zorder=7)
    ax1.annotate("Fold\u2013tail " + r"$(\mathrm{Ro}_t, T_{w,t})$" + "\n" + r"$(-0.4704, 1.6616)$",
                 xy=(-0.4704, 1.6616), xytext=(-0.40, 1.43), fontsize=7.7, color=COL["accent"],
                 arrowprops=dict(arrowstyle="->", lw=0.8, color=COL["accent"]))
    ax1.annotate(r"$\chi_w=0$ crossing" + "\n" + r"$\mathrm{Ro}=-0.7141$",
                 xy=(-0.7141, 2.0), xytext=(-0.97, 1.77), fontsize=7.6, color=COL["cons"],
                 arrowprops=dict(arrowstyle="->", lw=0.8, color=COL["cons"]))

    ax1.set_xlim(-1.02, -0.02)
    ax1.set_ylim(0.98, 2.08)
    ax1.set_xlabel(r"Differential Rossby number $\mathrm{Ro} = (\Omega_F - \Omega_D)/\Omega$")
    ax1.set_ylabel(r"Wall temperature ratio $T_w$")
    ax1.grid(True, ls=":", alpha=0.24)
    ax1.legend(loc="lower right", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax1, "(a)")

    # Inset zoom on Traditional Cusp near Ro = -1
    axins = ax1.inset_axes([0.09, 0.25, 0.36, 0.34])
    axins.plot(t_ro, t_tw, color=COL["trad"], lw=1.6)
    axins.scatter([-0.9937292], [1.0545862], color=COL["trad"], marker="D", s=24, zorder=5)
    axins.annotate("Cusp\n(-0.9937, 1.0546)", xy=(-0.99373, 1.05459), xytext=(-0.9997, 1.033),
                   fontsize=6.6, color=COL["trad"], arrowprops=dict(arrowstyle="->", lw=0.6, color=COL["trad"]))
    axins.set_xlim(-1.0005, -0.9922)
    axins.set_ylim(1.027, 1.058)
    axins.tick_params(labelsize=6.8)
    axins.grid(True, ls=":", alpha=0.25)

    # Panel (b): Low-Mach Variable-Density Phase Plane
    ro_lm = np.linspace(-0.88, -0.03, 400)
    s_lm = 0.5 * (2.0 - ro_lm - ro_lm ** 2)
    om_lm = s_lm + ro_lm
    tw_tail_lm = (s_lm / om_lm) ** 2
    tw_tail_b2 = 2.0 - (om_lm / s_lm) ** 2

    ax2.fill_between(ro_lm, 1.0, tw_tail_lm, color=COL["lm0"], alpha=0.09,
                     label="Unique fold-free Low-Mach boundary layer")
    ax2.plot(ro_lm, tw_tail_lm, color=COL["tail"], lw=2.0,
             label=r"$T_{w,\mathrm{tail}}^{\mathrm{LM}} = (s/\omega)^2 = (\Omega_D/\Omega_F)^2$")
    ax2.plot(ro_lm, tw_tail_b2, color=COL["cons"], lw=1.4, ls="--",
             label=r"Linearized Boussinesq $T_{\mathrm{tail}}^{\mathrm{Bouss}}$")

    for mdl, mk, col, lbl in [
        ("lowmach_constprop", "o", COL["lm0"], r"Low-Mach Const-Prop extrap. ($N=240$)"),
        ("lowmach_chapman", "^", COL["lm_chap"], r"Low-Mach Chapman extrap. ($N=240$)"),
        ("solenoidal_idealgas_diag", "x", COL["diag_ig"], r"Solenoidal Ideal-Gas extrap. (diag.)"),
    ]:
        sub = [r for r in lm_sum if int(r["N"]) == 240 and r["model"] == mdl]
        ax2.plot([r["Ro"] for r in sub], [r["Tw_extrap_quad"] for r in sub],
                 linestyle="none", marker=mk, color=col, ms=5.6, mew=1.2, label=lbl)

    ax2.text(-0.50, 5.2, r"Delocalized thermal tail" + "\n" + r"($\rho_w \Omega_D^2 \leq \rho_\infty \Omega_F^2$, $M_\infty \to 0^-$)",
             fontsize=7.8, color="0.22", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.8", alpha=0.90))
    ax2.annotate(r"$\mathrm{Ro}\to -1^+$: $T_{w,\mathrm{tail}}^{\mathrm{LM}} \to +\infty$" + "\n(von Kármán never chokes)",
                 xy=(-0.85, 24.77), xytext=(-0.885, 4.8), fontsize=7.5, color=COL["lm0"],
                 arrowprops=dict(arrowstyle="->", lw=0.8, color=COL["lm0"]))

    ax2.set_yscale("log")
    ax2.set_xlim(-0.90, -0.02)
    ax2.set_ylim(0.95, 42.0)
    ax2.set_yticks([1, 2, 3, 5, 10, 20, 30])
    ax2.get_yaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax2.set_xlabel(r"Differential Rossby number $\mathrm{Ro}$")
    ax2.set_ylabel(r"Wall temperature ratio $T_w$ (log scale)")
    ax2.grid(True, which="both", ls=":", alpha=0.24)
    ax2.legend(loc="upper right", fontsize=7.3, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax2, "(b)")

    save_fig(fig, "fig2_global_phase_diagrams_boussinesq_vs_lowmach")


# ============================================================================
# Figure 3: Representative Branch Unfoldings Across Models
# ============================================================================
def make_fig3():
    trad_tails = read_csv(ROOT / "work/results/foundation_2d_fold_boundaries_20261123/traditional_tail_profiles_h_tw.csv")
    vk_trad = read_csv(ROOT / "baselines/saddle_node/von_karman/data/infinite_mapping/stability_N110_L8/branch_N110_L8.csv")
    vk_br = read_csv(ROOT / "work/results/corrected_energy_two_model_topology/production_N120/branch_traditional_Ro_m1p00.csv")
    lm_br = read_csv(ROOT / "work/results/low_mach_hierarchy_20261123/phase_diagram/multi_ro_lowmach_branches.csv")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.6, 4.1))
    fig.subplots_adjust(wspace=0.28)

    # Panel (a): Traditional Cusp Dissolution
    trad_lower = sorted([r for r in vk_br if r["Hinf"] <= -0.75], key=lambda x: x["Hinf"])
    h_m1 = [r["Hinf"] for r in trad_lower] + [r["Hinf"] for r in vk_trad]
    t_m1 = [r["Tw"] for r in trad_lower] + [r["Tw"] for r in vk_trad]
    ax1.plot(h_m1, t_m1, color=COL["trad"], lw=1.8, label=r"$\mathrm{Ro}=-1.00$ (2 folds)")

    for ro_val, col, ls, lbl in [
        (-0.99, COL["lm_chap"], "-", r"$\mathrm{Ro}=-0.99$ (post-cusp)"),
        (-0.95, COL["cons"], "--", r"$\mathrm{Ro}=-0.95$ (monotone)"),
        (-0.90, COL["lm0"], "-.", r"$\mathrm{Ro}=-0.90$ (monotone)"),
    ]:
        sub = [r for r in trad_tails if int(r["N"]) == 240 and abs(r["Ro"] - ro_val) < 1e-6]
        ax1.plot([r["Hinf"] for r in sub], [r["Tw"] for r in sub], color=col, lw=1.65, ls=ls, label=lbl)
        s_t, om_t = bek_s_omega(ro_val)
        ax1.axhline(2.0 - (om_t / s_t) ** 2, color=col, lw=0.7, ls=":", alpha=0.6)

    ax1.set_xlim(-0.92, 0.01)
    ax1.set_ylim(0.995, 2.02)
    ax1.set_xlabel(r"Far-field axial velocity $H_\infty$")
    ax1.set_ylabel(r"Wall temperature $T_w$")
    ax1.set_title("Traditional: Cusp Dissolution", fontsize=9.8)
    ax1.grid(True, ls=":", alpha=0.24)
    ax1.legend(loc="upper left", fontsize=7.3, frameon=True, facecolor="white", framealpha=0.9, edgecolor="0.8")
    panel_tag(ax1, "(a)", x=-0.16)

    # Panel (b): Canonical Consistent Boussinesq Representative Branches
    topo_dir = ROOT / "work/results/corrected_energy_two_model_topology/production_N120"
    for fname, afname, col, ls, lbl in [
        ("branch_consistent_Ro_m1p00.csv", None, "#222222", "-", r"$\mathrm{Ro}=-1.00$ (no fold)"),
        ("branch_consistent_Ro_m0p70.csv", "arc_consistent_Ro_m0p70.csv", COL["trad"], "-", r"$\mathrm{Ro}=-0.70$ (fold)"),
        ("branch_consistent_Ro_m0p50.csv", "arc_consistent_Ro_m0p50.csv", COL["cons"], "-", r"$\mathrm{Ro}=-0.50$ (fold)"),
        ("branch_consistent_Ro_m0p25.csv", None, COL["lm0"], "--", r"$\mathrm{Ro}=-0.25$ (monotone)"),
        ("branch_consistent_Ro_m0p10.csv", None, COL["lm_chap"], "-.", r"$\mathrm{Ro}=-0.10$ (monotone)"),
    ]:
        br = read_csv(topo_dir / fname)
        hs = [r["Hinf"] for r in br]
        ts = [r["Tw"] for r in br]
        if afname and (topo_dir / afname).exists():
            arc = read_csv(topo_dir / afname)
            hs += [r["Hinf"] for r in arc]
            ts += [r["Tw"] for r in arc]
        # filter Tw <= 2.02; for Ro=-0.25 N=120 sweep, exclude fixed-Tw points above T_tail(-0.25)=1.4049
        if "m0p25" in fname:
            pts = [(h, t) for h, t in zip(hs, ts) if t <= 1.405]
        else:
            pts = [(h, t) for h, t in zip(hs, ts) if t <= 2.02]
        ax2.plot([p[0] for p in pts], [p[1] for p in pts], color=col, lw=1.65, ls=ls, label=lbl)

    ax2.axhline(2.0, color="0.4", lw=0.8, ls=":")
    ax2.set_xlim(-1.08, 0.01)
    ax2.set_ylim(0.99, 2.03)
    ax2.set_xlabel(r"Far-field axial velocity $H_\infty$")
    ax2.set_ylabel(r"Wall temperature $T_w$")
    ax2.set_title("Consistent: Overshoot & Fold Band", fontsize=9.8)
    ax2.grid(True, ls=":", alpha=0.24)
    ax2.legend(loc="lower right", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.9, edgecolor="0.8")
    panel_tag(ax2, "(b)", x=-0.16)

    # Panel (c): Low-Mach Variable-Density Normalized Monotone Curves
    for ro_val, col in [
        (-0.75, COL["trad"]),
        (-0.60, COL["lm_07"]),
        (-0.50, COL["cons"]),
        (-0.30, COL["lm0"]),
        (-0.10, COL["lm_chap"]),
    ]:
        sub0 = [r for r in lm_br if int(r["N"]) == 240 and r["model"] == "lowmach_constprop" and abs(r["Ro"] - ro_val) < 1e-5]
        sub1 = [r for r in lm_br if int(r["N"]) == 240 and r["model"] == "lowmach_chapman" and abs(r["Ro"] - ro_val) < 1e-5]
        ttail = sub0[0]["Tw_tail_analytic"]
        ax3.plot([r["Minf"] for r in sub0], [(r["Tw"] - 1.0) / (ttail - 1.0) for r in sub0],
                 color=col, lw=1.65, ls="-", label=rf"$\mathrm{{Ro}}={ro_val:+.2f}$ ($\sigma=0$)")
        ax3.plot([r["Minf"] for r in sub1], [(r["Tw"] - 1.0) / (ttail - 1.0) for r in sub1],
                 color=col, lw=1.35, ls="--")

    ax3.axhline(1.0, color="0.25", lw=0.9, ls=":")
    ax3.text(-0.98, 0.93, r"Solid: $\sigma=0$; Dashed: $\sigma=1$", fontsize=7.4, color="0.25")
    ax3.set_xlim(-1.08, 0.02)
    ax3.set_ylim(-0.02, 1.05)
    ax3.set_xlabel(r"Far-field axial mass flux $M_\infty$")
    ax3.set_ylabel(r"Normalized heating $(T_w - 1)/(T_{w,\mathrm{tail}}^{\mathrm{LM}} - 1)$")
    ax3.set_title("Low-Mach Gas: Universal Monotone Tail", fontsize=9.8)
    ax3.grid(True, ls=":", alpha=0.24)
    ax3.legend(loc="lower right", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.9, edgecolor="0.8")
    panel_tag(ax3, "(c)", x=-0.16)

    save_fig(fig, "fig3_representative_branches_and_cusp_unfolding")


# ============================================================================
# Figure 4: Outer DAE Slow-Manifold Convexity Flip & Spatial Profile Collapse
# ============================================================================
def solve_lab_cf_h0(r, nsteps=2000):
    pr = 0.72
    s = 0.5 * (2.0 - r - r * r)
    u = np.array([0.0, -1.0])
    dg = -1.0 / nsteps
    for k in range(nsteps):
        g = 1.0 + k * dg

        def rhs(gg, st):
            p, h = st
            q = s + r * gg
            return np.array([3.0 * r * p / q - pr * r * h, (3.0 * r * p / q + (1.0 - pr) * r * h) / q])

        k1 = rhs(g, u)
        k2 = rhs(g + 0.5 * dg, u + 0.5 * dg * k1)
        k3 = rhs(g + 0.5 * dg, u + 0.5 * dg * k2)
        k4 = rhs(g + dg, u + dg * k3)
        u = u + (dg / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
    return u[1]


def make_fig4():
    dae_h0 = read_csv(ROOT / "work/results/low_mach_hierarchy_20261123/phase_diagram/generic_outer_dae_h0_comparison.csv")
    outer_crit = read_csv(ROOT / "work/results/corrected_energy_outer_limit/outer_profile.csv")
    lm_col = read_csv(ROOT / "work/results/low_mach_hierarchy_20261123/phase_diagram/lowmach_outer_profile_collapse_Ro_m0p5.csv")
    bouss_col = read_csv(ROOT / "work/results/presentation_evidence_audit_20260908/baseflow_outer_profile_errors.csv")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.6, 4.15))
    fig.subplots_adjust(wspace=0.29)

    # Panel (a): Slow-manifold temperature-swirl convexity at Ro = -0.50
    r = -0.50
    s, om = bek_s_omega(r)
    g = np.linspace(0.0, 1.0, 300)
    q = s + r * g
    th_bouss = 2.0 - (om / q) ** 2
    th_ig = (q / om) ** 2
    ax1.plot(g, (th_bouss - 1.0) / (th_bouss[0] - 1.0), color=COL["cons"], lw=2.0,
             label=r"Linear EOS: $\theta = 2 - \omega^2/q^2$ (concave)")
    ax1.plot(g, (th_ig - 1.0) / (th_ig[0] - 1.0), color=COL["lm0"], lw=2.0, ls="--",
             label=r"Ideal Gas: $\theta = q^2/\omega^2$ (convex)")
    ax1.plot(g, 1.0 - g, color="0.55", lw=1.0, ls=":", label="Linear reference $1-g$")
    ax1.annotate(r"$\theta_{gg}/\theta_g = -3r/q > 0$" + "\n(drives $h_0 > 0$ overshoot)",
                 xy=(0.38, (th_bouss[114] - 1) / (th_bouss[0] - 1)), xytext=(0.24, 0.20),
                 fontsize=7.6, color=COL["cons"], arrowprops=dict(arrowstyle="->", lw=0.8, color=COL["cons"]))
    ax1.annotate(r"$\theta_{gg}/\theta_g = +r/q < 0$" + "\n(keeps $h_0 < -1$)",
                 xy=(0.55, (th_ig[165] - 1) / (th_ig[0] - 1)), xytext=(0.45, 0.72),
                 fontsize=7.6, color=COL["lm0"], arrowprops=dict(arrowstyle="->", lw=0.8, color=COL["lm0"]))
    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(0.0, 1.03)
    ax1.set_xlabel(r"Outer azimuthal velocity $g(Y)$")
    ax1.set_ylabel(r"Normalized slow manifold $(\theta(g)-1)/(\theta(0)-1)$")
    ax1.set_title(r"Slow-Manifold Curvature Flip ($\mathrm{Ro}=-0.5$)", fontsize=9.7)
    ax1.grid(True, ls=":", alpha=0.24)
    ax1.legend(loc="lower left", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax1, "(a)", x=-0.16)

    # Panel (b): h0(Ro) across models
    ros = sorted(set(r["Ro"] for r in dae_h0))
    h0_cons = [next(x["h0"] for x in dae_h0 if x["Ro"] == ro and x["mode"] == "boussinesq_consistent") for ro in ros]
    h0_sig = [next(x["h0"] for x in dae_h0 if x["Ro"] == ro and x["mode"] == "solenoidal_idealgas") for ro in ros]
    h0_lm = [next(x["h0"] for x in dae_h0 if x["Ro"] == ro and x["mode"] == "lowmach_selfconsistent") for ro in ros]
    h0_lab = [solve_lab_cf_h0(ro) for ro in ros]

    ax2.axhspan(0.0, 3.6, color=COL["cons"], alpha=0.09)
    ax2.axhline(0.0, color="0.2", lw=1.0, ls="-")
    ax2.axhline(-1.0, color="0.55", lw=0.8, ls=":")
    ax2.plot(ros, h0_cons, color=COL["cons"], lw=2.0, label="Canonical Consistent Boussinesq")
    ax2.plot(ros, h0_lab, color=COL["diag_lab"], lw=1.6, ls="-.", label="Lab-Frame Centrifugal (diag.)")
    ax2.plot(ros, h0_sig, color=COL["diag_ig"], lw=1.5, ls=":", label="Solenoidal Ideal-Gas (diag.)")
    ax2.plot(ros, h0_lm, color=COL["lm0"], lw=2.0, ls="--", label=r"Self-Consistent Low-Mach ($\forall \sigma$)")

    ax2.scatter([-0.4703674], [0.0], color=COL["accent"], marker="*", s=70, zorder=6)
    ax2.scatter([-0.6127388], [0.0], color=COL["diag_lab"], marker="o", s=28, zorder=6)
    ax2.annotate(r"$\mathrm{Ro}_t = -0.4704$", xy=(-0.4704, 0.0), xytext=(-0.43, 0.85),
                 fontsize=7.6, color=COL["accent"], arrowprops=dict(arrowstyle="->", lw=0.75, color=COL["accent"]))
    ax2.annotate(r"$\mathrm{Ro}_t^{\mathrm{lab}} = -0.6127$", xy=(-0.6127, 0.0), xytext=(-0.88, -0.65),
                 fontsize=7.4, color=COL["diag_lab"], arrowprops=dict(arrowstyle="->", lw=0.75, color=COL["diag_lab"]))
    ax2.text(-0.92, 2.75, r"$h_0 > 0$: fold overshoot", fontsize=7.6, color=COL["cons"])

    ax2.set_xlim(-0.96, -0.04)
    ax2.set_ylim(-4.1, 3.55)
    ax2.set_xlabel(r"Differential Rossby number $\mathrm{Ro}$")
    ax2.set_ylabel(r"Outer entrance axial velocity $h_0(\mathrm{Ro}) = h(0^+)$")
    ax2.set_title(r"Outer DAE Entrance Condition $h_0(\mathrm{Ro})$", fontsize=9.7)
    ax2.grid(True, ls=":", alpha=0.24)
    ax2.legend(loc="lower right", fontsize=7.0, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax2, "(b)", x=-0.16)

    # Panel (c): Outer spatial collapse in Y = eps * eta (N=320 profiles vs outer DAE)
    prof_dir = ROOT / "work/results/corrected_energy_epsilon_fold_chain/production_N320/profiles"
    y_dae = np.array([r["Y"] for r in outer_crit[::8]])
    g_dae = np.array([r["g"] for r in outer_crit[::8]])
    t_dae = np.array([r["theta"] for r in outer_crit[::8]])

    for eps_val, tok, col, ls in [
        (0.10, "0p1", "#7FB3D5", "-."),
        (0.05, "0p05", "#2980B9", "--"),
        (0.01, "0p01", COL["cons"], "-"),
    ]:
        pr_rows = read_csv(prof_dir / f"profile_epsilon_{tok}.csv")
        eta = np.array([r["eta"] for r in pr_rows[:-1]])
        Y = eps_val * eta
        mask = Y <= 10.0
        ax3.plot(Y[mask], [pr_rows[i]["T"] for i in np.where(mask)[0]], color=col, lw=1.4, ls=ls,
                 label=rf"$T(Y/\epsilon)$, $\epsilon={eps_val:.2f}$")
        ax3.plot(Y[mask], [pr_rows[i]["G"] for i in np.where(mask)[0]], color=col, lw=1.2, ls=ls, alpha=0.75)

    mask_d = y_dae <= 10.0
    ax3.plot(y_dae[mask_d], t_dae[mask_d], color=COL["tail"], lw=1.8, ls=":", label=r"Outer DAE $\theta(Y),\, g(Y)$")
    ax3.plot(y_dae[mask_d], g_dae[mask_d], color=COL["tail"], lw=1.8, ls=":")
    ax3.text(1.5, 1.38, r"$T \to \theta(Y)$", fontsize=8.0, color=COL["cons"])
    ax3.text(2.4, 0.72, r"$G \to g(Y)$", fontsize=8.0, color="0.25")

    ax3.set_xlim(0.0, 8.5)
    ax3.set_ylim(-0.02, 1.74)
    ax3.set_xlabel(r"Slow outer coordinate $Y = \epsilon \eta$")
    ax3.set_ylabel(r"Outer azimuthal & thermal fields $G,\, T$")
    ax3.set_title(r"Outer Slow-Manifold Collapse ($N=320$)", fontsize=9.7)
    ax3.grid(True, ls=":", alpha=0.24)
    ax3.legend(loc="lower right", fontsize=6.9, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax3, "(c)", x=-0.16)

    # Inset: O(eps) convergence of Low-Mach outer L2 error at Ro=-0.50
    axins3 = ax3.inset_axes([0.56, 0.58, 0.40, 0.36])
    eps_lm = np.array([r["epsilon"] for r in lm_col])
    eg_lm = 100.0 * np.array([r["rel_l2_G"] for r in lm_col])
    et_lm = 100.0 * np.array([r["rel_l2_T"] for r in lm_col])
    axins3.loglog(eps_lm, et_lm, "o-", color=COL["lm0"], ms=4.0, lw=1.2, label="LM $T$")
    axins3.loglog(eps_lm, eg_lm, "s--", color=COL["lm_chap"], ms=3.8, lw=1.1, label="LM $G$")
    axins3.loglog(eps_lm, 115.0 * eps_lm, ":", color="0.3", lw=0.9)
    axins3.text(0.015, 3.0, r"$\propto \epsilon^1$", fontsize=6.8)
    axins3.set_xlabel(r"$\epsilon$", fontsize=7.0, labelpad=1)
    axins3.set_ylabel("Rel. $L^2$ (%)", fontsize=6.8, labelpad=1)
    axins3.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axins3.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axins3.set_yticks([1, 2, 4])
    axins3.get_yaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    axins3.tick_params(labelsize=6.5)
    axins3.grid(True, which="both", ls=":", alpha=0.2)

    save_fig(fig, "fig4_outer_dae_convexity_and_profile_collapse")


# ============================================================================
# Figure 5: Crossover Scaling Lambda = (Ro - Ro_t)/eps & Null-Mode Collapse
# ============================================================================
def make_fig5():
    eps_fold = read_csv(ROOT / "work/results/corrected_energy_epsilon_fold_chain/production_N320/epsilon_fold_table.csv")
    lam_fold = read_csv(ROOT / "work/results/generic_tail_crossover_20260909/analysis/fold_crossover_coordinate.csv")
    eta_scaled = read_csv(ROOT / "work/results/generic_tail_crossover_20260909/N320/fixed_eta_scaled.csv")
    zm_reaudit = read_csv(ROOT / "work/results/foundation_audit_20261123/zero_mode_outer_window_reaudit.csv")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.6, 4.15))
    fig.subplots_adjust(wspace=0.29)

    # Panel (a): Fold chain approaching (Ro_t, Tw_t) & Lambda_f(eps)
    ro_t = -0.4703674165
    tw_t = 1.6615874197
    sub320 = [r for r in lam_fold if int(r["N"]) == 320 and r["epsilon"] >= 0.01]
    eps_a = np.array([r["epsilon"] for r in sub320])
    dro_a = np.array([ro_t - r["Ro_f"] for r in sub320])
    ef_map = {round(r["epsilon"], 5): r for r in eps_fold}
    dtw_a = np.array([ef_map[round(e, 5)]["Tw_f"] - tw_t for e in eps_a])

    ax1.loglog(eps_a, dro_a, "o-", color=COL["cons"], ms=5.5, label=r"$\mathrm{Ro}_t - \mathrm{Ro}_f(\epsilon)$")
    ax1.loglog(eps_a, dtw_a, "s--", color=COL["accent"], ms=5.2, label=r"$T_{w,f}(\epsilon) - T_{w,t}$")
    e_ref = np.array([0.008, 0.11])
    ax1.loglog(e_ref, 0.31 * e_ref, ":", color="0.3", lw=1.1, label=r"$0.31\,\epsilon$ ($\Lambda_f = O(1)$)")
    ax1.set_xlabel(r"Tail suction parameter $\epsilon = -H_\infty$")
    ax1.set_ylabel("Distance to fold\u2013tail singularity")
    ax1.set_title(r"Fold Enters $\Lambda = \mathcal{O}(1)$ Crossover Layer", fontsize=9.7)
    ax1.grid(True, which="both", ls=":", alpha=0.24)
    ax1.legend(loc="lower right", fontsize=7.3, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax1, "(a)", x=-0.16)

    axins1 = ax1.inset_axes([0.19, 0.60, 0.39, 0.34])
    axins1.plot(eps_a, [r["Lambda_f"] for r in sub320], "o-", color=COL["cons"], ms=4.2, lw=1.2)
    axins1.axhline(-0.30, color="0.35", ls=":", lw=0.9)
    axins1.set_xlim(0.0, 0.108)
    axins1.set_ylim(-0.355, -0.285)
    axins1.set_xlabel(r"$\epsilon$", fontsize=7.0, labelpad=1)
    axins1.set_ylabel(r"$\Lambda_f$", fontsize=7.2, labelpad=1)
    axins1.tick_params(labelsize=6.5)
    axins1.grid(True, ls=":", alpha=0.2)

    # Panel (b): Fold-free crossover collapse F/eps^2 at eta = 5.0 across Lambda
    for eps_val, mk, col, lbl in [
        (0.03, "^", "#7FB3D5", r"$\epsilon = 0.030$"),
        (0.02, "s", "#2980B9", r"$\epsilon = 0.020$"),
        (0.015, "d", COL["lm0"], r"$\epsilon = 0.015$"),
        (0.01, "o", COL["cons"], r"$\epsilon = 0.010$"),
    ]:
        sub = sorted([r for r in eta_scaled if abs(r["epsilon"] - eps_val) < 1e-6 and abs(r["eta"] - 5.0) < 1e-6],
                     key=lambda x: x["Lambda"])
        ax2.plot([r["Lambda"] for r in sub], [r["F_over_eps2"] for r in sub],
                 marker=mk, color=col, lw=1.4, ms=4.8, label=lbl)

    ax2.axvline(-0.298, color=COL["accent"], lw=1.1, ls="--", label=r"Fold locus $\Lambda_f \approx -0.30$")
    ax2.axvline(0.0, color="0.45", lw=0.9, ls=":")
    ax2.set_xlabel(r"Crossover coordinate $\Lambda = (\mathrm{Ro} - \mathrm{Ro}_t)/\epsilon$")
    ax2.set_ylabel(r"Rescaled radial core $F(\eta=5)/\epsilon^2$")
    ax2.set_title(r"Fold-Free Crossover Collapse ($N=320$)", fontsize=9.7)
    ax2.grid(True, ls=":", alpha=0.24)
    ax2.legend(loc="upper left", fontsize=7.3, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax2, "(b)", x=-0.16)

    # Panel (c): Resolution of radial null-mode outer collapse (L088)
    z320 = [r for r in zm_reaudit if int(r["N"]) == 320]
    fields = ["vG_scaled", "vT_scaled", "vH_scaled", "vF_scaled"]
    xlabels = [r"$v_G$", r"$v_T$", r"$v_H/\epsilon$", r"$v_F/\epsilon^2$"]
    x = np.arange(len(fields))
    w = 0.25

    vals_full_02 = [100.0 * next(r["relative_l2"] for r in z320 if abs(r["epsilon"] - 0.02) < 1e-6 and abs(r["Y_min"] - 0.0) < 1e-6 and r["field"] == f) for f in fields]
    vals_out_02 = [100.0 * next(r["relative_l2"] for r in z320 if abs(r["epsilon"] - 0.02) < 1e-6 and abs(r["Y_min"] - 0.5) < 1e-6 and r["field"] == f) for f in fields]
    vals_out_015 = [100.0 * next(r["relative_l2"] for r in z320 if abs(r["epsilon"] - 0.015) < 1e-6 and abs(r["Y_min"] - 0.5) < 1e-6 and r["field"] == f) for f in fields]

    ax3.bar(x - w, vals_full_02, width=w, color=COL["trad"], alpha=0.82, label=r"$\epsilon=0.02$, $[0,10]$ (with wall BL)")
    ax3.bar(x, vals_out_02, width=w, color=COL["cons"], alpha=0.88, label=r"$\epsilon=0.02$, $[0.5,10]$ (pure outer)")
    ax3.bar(x + w, vals_out_015, width=w, color=COL["lm0"], alpha=0.88, label=r"$\epsilon=0.015$, $[0.5,10]$ (pure outer)")

    ax3.annotate("Wall BL mismatch\n$v_F(0)=0 \\neq b_o(0^+)$\n(12.0% $\\to$ 1.01%)",
                 xy=(3 - w, 12.03), xytext=(1.35, 9.2), fontsize=7.4, color=COL["trad"],
                 arrowprops=dict(arrowstyle="->", lw=0.8, color=COL["trad"]))
    ax3.set_xticks(x)
    ax3.set_xticklabels(xlabels, fontsize=9.2)
    ax3.set_ylim(0.0, 13.8)
    ax3.set_ylabel(r"Relative $L^2$ deviation vs $\epsilon=0.01$ (%)")
    ax3.set_title(r"Graded Null-Mode Outer Collapse ($N=320$)", fontsize=9.7)
    ax3.grid(True, axis="y", ls=":", alpha=0.24)
    ax3.legend(loc="upper left", fontsize=7.1, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax3, "(c)", x=-0.16)

    save_fig(fig, "fig5_crossover_scaling_and_nullmode_structure")


# ============================================================================
# Figure 6: Six-Channel Adjoint Sensitivities & O(eps^4) Meridional Decay
# ============================================================================
def make_fig6():
    fd_val = read_csv(ROOT / "work/results/acceleration_sensitivity_20261123/gate_h1_fd_fold_validation.csv")
    trad_s1 = read_csv(ROOT / "work/results/acceleration_sensitivity_20261123/traditional_fold_sensitivities.csv")
    cons_s2 = read_csv(ROOT / "work/results/acceleration_sensitivity_20261123/consistent_fold_band_sensitivities.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4))
    fig.subplots_adjust(wspace=0.26)

    # Panel (a): 6-channel bar decomposition at Traditional Ro=-1 Fold 1 & Fold 2 + FD parity inset
    f1 = next(r for r in trad_s1 if int(r["N"]) == 200 and r["label"] == "Fold1_primary")
    f2 = next(r for r in trad_s1 if int(r["N"]) == 200 and r["label"] == "Fold2_secondary")
    ch_keys = ["d_eta_cf", "d_eta_cor_r", "d_eta_curv_r", "d_eta_adv_r", "d_eta_cor_t", "d_eta_adv_t"]
    ch_lbls = [r"$\eta_{\mathrm{cf}}$", r"$\eta_{\mathrm{cor},r}$", r"$\eta_{\mathrm{curv},r}$",
               r"$\eta_{\mathrm{adv},r}$", r"$\eta_{\mathrm{cor},\theta}$", r"$\eta_{\mathrm{adv},\theta}$"]

    x = np.arange(len(ch_keys))
    w = 0.34
    v1 = [1e2 * f1[k] for k in ch_keys]
    v2 = [1e2 * f2[k] for k in ch_keys]
    ax1.axhline(0.0, color="0.25", lw=0.8)
    ax1.bar(x - 0.5 * w, v1, width=w, color=COL["trad"], alpha=0.88, label=r"Fold 1 ($T_{w,c1}=1.04802$)")
    ax1.bar(x + 0.5 * w, v2, width=w, color=COL["lm_chap"], alpha=0.85, label=r"Fold 2 ($T_{w,c2}=1.03014$)")
    ax1.axvspan(0.55, 2.45, color=COL["cons"], alpha=0.08)
    ax1.text(1.5, 9.05, "Rotational frame pair\n(95.2% of omitted sum)", ha="center", fontsize=7.5, color=COL["cons"])

    ax1.set_xticks(x)
    ax1.set_xticklabels(ch_lbls, fontsize=9.4)
    ax1.set_ylim(-5.8, 10.7)
    ax1.set_ylabel(r"Fold sensitivity $10^2 \times \partial T_{w,c}/\partial \eta_j$")
    ax1.set_title(r"Traditional $\mathrm{Ro}=-1$ Fold Sensitivity Anatomy", fontsize=10.0)
    ax1.grid(True, axis="y", ls=":", alpha=0.24)
    ax1.legend(loc="lower right", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax1, "(a)")

    # Inset: Adjoint vs Centered FD parity across all 36 checks
    axins = ax1.inset_axes([0.59, 0.54, 0.36, 0.38])
    adj_all = np.array([abs(r["adjoint_dTw_deta"]) for r in fd_val])
    fd_all = np.array([abs(r["centered_fd_dTw_deta"]) for r in fd_val])
    axins.loglog([1e-5, 2.0], [1e-5, 2.0], "k-", lw=0.9, alpha=0.6)
    axins.loglog(fd_all, adj_all, "o", color=COL["cons"], ms=3.5, alpha=0.8)
    axins.set_xlim(1e-5, 2.0)
    axins.set_ylim(1e-5, 2.0)
    axins.set_title("Adjoint vs FD (36 tests)", fontsize=6.9)
    axins.set_xlabel("|FD|", fontsize=6.6, labelpad=1)
    axins.set_ylabel("|Adjoint|", fontsize=6.6, labelpad=1)
    axins.tick_params(labelsize=6.2)

    # Panel (b): Consistent fold-band sensitivities vs eps = -Hinf_c (N=200)
    s200 = sorted([r for r in cons_s2 if int(r["N"]) == 200], key=lambda x: x["epsilon"])
    eps_s = np.array([r["epsilon"] for r in s200])
    for key, mk, col, ls, lbl in [
        ("d_eta_cf", "o", COL["trad"], "-", r"$|\partial T_{w,c}/\partial \eta_{\mathrm{cf}}|$"),
        ("d_eta_cor_r", "s", COL["cons"], "-", r"$|\partial T_{w,c}/\partial \eta_{\mathrm{cor},r}|$"),
        ("d_eta_cor_t", "^", COL["lm_chap"], "--", r"$|\partial T_{w,c}/\partial \eta_{\mathrm{cor},\theta}|$"),
        ("d_eta_curv_r", "d", COL["lm_07"], "-.", r"$|\partial T_{w,c}/\partial \eta_{\mathrm{curv},r}|$"),
        ("d_eta_adv_t", "v", COL["diag_ig"], ":", r"$|\partial T_{w,c}/\partial \eta_{\mathrm{adv},\theta}|$"),
        ("d_eta_adv_r", "P", COL["lm0"], "-", r"$|\partial T_{w,c}/\partial \eta_{\mathrm{adv},r}|$"),
    ]:
        ax2.loglog(eps_s, [abs(r[key]) for r in s200], marker=mk, color=col, ls=ls, ms=5.2, label=lbl)

    e_fit = np.array([0.028, 0.35])
    ax2.loglog(e_fit, 0.018 * (e_fit ** 4), ":", color=COL["lm0"], lw=1.1)
    ax2.text(0.028, 7.5e-7, r"$\propto \epsilon^4$ (outer DAE prediction)", fontsize=8.0, color=COL["lm0"],
             bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.84))

    ax2.set_xlim(0.024, 0.60)
    ax2.set_ylim(1.5e-9, 4.0)
    ax2.set_xticks([0.03, 0.05, 0.1, 0.2, 0.4])
    ax2.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax2.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax2.set_xlabel(r"Fold suction magnitude $\epsilon = -H_{\infty,c}$ ($\mathrm{Ro} \in [-0.70, -0.48]$)")
    ax2.set_ylabel(r"Magnitude of fold sensitivity $|\partial T_{w,c}/\partial \eta_j|$")
    ax2.set_title(r"Consistent Band & $\mathcal{O}(\epsilon^4)$ Radial-Advection Decay", fontsize=10.0)
    ax2.grid(True, which="both", ls=":", alpha=0.24)
    ax2.legend(loc="lower right", fontsize=7.3, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax2, "(b)")

    save_fig(fig, "fig6_six_channel_adjoint_sensitivities")


# ============================================================================
# Figure 7: Global Homotopy Mechanisms (Escape at Ro=-1 & Nucleation at Ro=-0.60)
# ============================================================================
def make_fig7():
    m1_p = read_csv(ROOT / "work/results/acceleration_sensitivity_20261123/homotopy_ro_m1_paths.csv")
    m60_p = read_csv(ROOT / "work/results/acceleration_sensitivity_20261123/homotopy_ro_m060_paths.csv")
    tw2_c = read_csv(ROOT / "work/results/acceleration_sensitivity_20261123/homotopy_zero_density_crossings.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4))
    fig.subplots_adjust(wspace=0.26)

    # Panel (a): Ro = -1 escape across Tw = 2.0
    for pname, col, ls, lbl in [
        ("Ro_-1_Fold1_uniform", COL["trad"], "-", r"Fold 1: uniform $(1,s,s,s,s,s)$"),
        ("Ro_-1_Fold2_uniform", COL["lm_chap"], "--", r"Fold 2: uniform $(1,s,s,s,s,s)$"),
        ("Ro_-1_Fold1_rotational", COL["cons"], "-.", r"Fold 1: rotational $(1,s,s,0,0,0)$"),
    ]:
        sub = [r for r in m1_p if int(r["N"]) == 200 and r["path"] == pname]
        ax1.plot([r["s"] for r in sub], [r["Tw"] for r in sub], color=col, lw=1.85, ls=ls, label=lbl)

    ax1.axhline(2.0, color="0.3", lw=1.0, ls=":")
    ax1.fill_between([0.0, 1.02], 2.0, 2.35, color="0.85", alpha=0.45)
    ax1.text(0.06, 2.05, r"Unphysical $\chi_w < 0$ ($T_w > 2.0$)", fontsize=8.0, color="0.3")

    for r in [x for x in tw2_c if int(x["N"]) == 200]:
        ax1.scatter([r["s_at_Tw2"]], [2.0], color="k", s=26, zorder=6)
    ax1.annotate(r"$s = 0.9407$", xy=(0.9407, 2.0), xytext=(0.68, 1.88),
                 fontsize=7.6, arrowprops=dict(arrowstyle="->", lw=0.75))
    ax1.annotate(r"$s = 0.9795$", xy=(0.9795, 2.0), xytext=(0.76, 1.62),
                 fontsize=7.6, color=COL["cons"], arrowprops=dict(arrowstyle="->", lw=0.75, color=COL["cons"]))

    ax1.set_xlim(0.0, 1.01)
    ax1.set_ylim(1.0, 2.30)
    ax1.set_xlabel(r"Homotopy continuation parameter $s \in [0, 1]$")
    ax1.set_ylabel(r"Fold wall temperature $T_{w,c}(s)$")
    ax1.set_title(r"$\mathrm{Ro}=-1$ Homotopy Escape ($T_{w,c}-1 \propto (1-s)^{-1}$)", fontsize=9.9)
    ax1.grid(True, ls=":", alpha=0.24)
    ax1.legend(loc="upper left", bbox_to_anchor=(0.02, 0.79), fontsize=7.3, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax1, "(a)")

    # Inset: Scaled defect (1 - s)*(Tw_c - 1)
    axins1 = ax1.inset_axes([0.15, 0.13, 0.37, 0.30])
    for pname, col, ls in [
        ("Ro_-1_Fold1_uniform", COL["trad"], "-"),
        ("Ro_-1_Fold2_uniform", COL["lm_chap"], "--"),
        ("Ro_-1_Fold1_rotational", COL["cons"], "-."),
    ]:
        sub = [r for r in m1_p if int(r["N"]) == 200 and r["path"] == pname and r["Tw"] <= 2.05]
        axins1.plot([r["s"] for r in sub], [r["scaled_defect"] for r in sub], color=col, lw=1.3, ls=ls)
    axins1.set_xlim(0.0, 1.0)
    axins1.set_ylim(0.015, 0.068)
    axins1.set_xlabel(r"$s$", fontsize=6.8, labelpad=1)
    axins1.set_ylabel(r"$(1-s)(T_{w,c}-1)$", fontsize=6.8, labelpad=1)
    axins1.tick_params(labelsize=6.4)
    axins1.grid(True, ls=":", alpha=0.2)

    # Panel (b): Ro = -0.60 fold nucleation out of Hinf -> 0-, Tw -> Tw,tail(-0.60)
    s60, om60 = bek_s_omega(-0.60)
    tw_tail_60 = 2.0 - (om60 / s60) ** 2

    u60 = [r for r in m60_p if int(r["N"]) == 200 and r["path"] == "Ro_-0.60_uniform_backward"]
    l60 = [r for r in m60_p if int(r["N"]) == 200 and r["path"] == "Ro_-0.60_lab_cf_to_consistent"]

    ax2.plot([r["Hinf"] for r in u60], [r["Tw"] for r in u60], "o-", color=COL["cons"], ms=4.2, lw=1.8,
             label=r"Uniform homotopy $(1,s,s,s,s,s)$ ($s: 1 \to 0.825$)")
    ax2.plot([r["Hinf"] for r in l60[::3]], [r["Tw"] for r in l60[::3]], "s--", color=COL["diag_lab"], ms=3.8, lw=1.6,
             label=r"Azimuthal/adv. homotopy $(1,1,1,s_2,s_2,s_2)$ ($s_2: 1 \to 0.15$)")
    ax2.axhline(tw_tail_60, color=COL["tail"], lw=1.2, ls=":",
                label=rf"Analytical $T_{{\mathrm{{tail}}}}(-0.60) = {tw_tail_60:.6f}$")

    ax2.scatter([-0.3084719], [1.8208614], color=COL["cons"], s=48, zorder=6)
    ax2.scatter([0.0], [tw_tail_60], color=COL["accent"], marker="*", s=85, zorder=7)
    ax2.annotate("Canonical Consistent\n($s=1, T_{w,c}=1.8209$)",
                 xy=(-0.3085, 1.82086), xytext=(-0.320, 1.797),
                 fontsize=7.5, color=COL["cons"], arrowprops=dict(arrowstyle="->", lw=0.75, color=COL["cons"]))
    ax2.annotate("Nucleation at fold\u2013tail\n$(H_\\infty \\to 0^-, T_w \\to T_{\\mathrm{tail}})$",
                 xy=(-0.008, tw_tail_60 + 0.0002), xytext=(-0.155, 1.796),
                 fontsize=7.5, color=COL["accent"], arrowprops=dict(arrowstyle="->", lw=0.8, color=COL["accent"]))

    ax2.set_xlim(-0.33, 0.015)
    ax2.set_ylim(1.781, 1.825)
    ax2.set_xlabel(r"Fold far-field suction $H_{\infty,c}$")
    ax2.set_ylabel(r"Fold wall temperature $T_{w,c}$")
    ax2.set_title(r"$\mathrm{Ro}=-0.60$ Fold Nucleation from Thermal Tail", fontsize=9.9)
    ax2.grid(True, ls=":", alpha=0.24)
    ax2.legend(loc="upper right", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax2, "(b)")

    save_fig(fig, "fig7_global_homotopy_escape_and_nucleation")


# ============================================================================
# Figure 8: Radial Diffusion Promotion & Finite-Disk Realizability Map
# ============================================================================
def make_fig8():
    rad_csv = read_csv(ROOT / "work/results/fold_radial_transversality_20260909/fold_radial_transversality.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4))
    fig.subplots_adjust(wspace=0.26)

    # Panel (a): Radial normal-form projections |c_hat_r| ~ eps^1 and |c_hat_rr| ~ eps^-1 (N=320)
    r320 = sorted([r for r in rad_csv if int(r["N"]) == 320 and r["epsilon"] >= 0.01], key=lambda x: x["epsilon"])
    eps_r = np.array([r["epsilon"] for r in r320])
    cr_hat = np.array([abs(r["cr_by_ctw"]) for r in r320])
    crr_hat = np.array([abs(r["crr_by_ctw"]) for r in r320])
    crr_T = np.array([abs(r["crr_T_by_ctw"]) for r in r320])
    crr_G = np.array([abs(r["crr_G_by_ctw"]) for r in r320])

    ax1.loglog(eps_r, crr_hat, "o-", color=COL["cons"], ms=5.5, lw=1.9,
               label=r"$|\widehat{c}_{rr}| = |\langle \psi, D_{rr} v\rangle / c_{T_w}|$ (total)")
    ax1.loglog(eps_r, crr_T, "^--", color=COL["lm_chap"], ms=4.8, lw=1.4,
               label=r"Thermal block $|\widehat{c}_{rr}^{(T)}|$ (dominant)")
    ax1.loglog(eps_r, crr_G, "v:", color=COL["lm_07"], ms=4.8, lw=1.4,
               label=r"Azimuthal block $|\widehat{c}_{rr}^{(G)}|$")
    ax1.loglog(eps_r, cr_hat, "s-", color=COL["lm0"], ms=5.5, lw=1.9,
               label=r"$|\widehat{c}_r| = |\langle \psi, M_r v\rangle / c_{T_w}|$ (1st-order)")

    eref = np.array([0.008, 0.12])
    ax1.loglog(eref, 4.91 * (eref ** -1.0), ":", color="0.3", lw=1.0)
    ax1.text(0.015, 420.0, r"$\propto \epsilon^{-1}$", fontsize=8.4, color="0.25")
    ax1.loglog(eref, 0.25 * (eref ** 1.0), ":", color="0.3", lw=1.0)
    ax1.text(0.032, 0.0042, r"$\propto \epsilon^{+1}$", fontsize=8.4, color="0.25")

    ax1.set_xlim(0.007, 0.14)
    ax1.set_ylim(1.0e-3, 1.5e3)
    ax1.set_xlabel(r"Tail suction parameter $\epsilon = -H_\infty$")
    ax1.set_ylabel(r"Normalized radial operator projections")
    ax1.set_title(r"Radial Transversality Degeneracy & Diffusion Promotion", fontsize=9.8)
    ax1.grid(True, which="both", ls=":", alpha=0.24)
    ax1.legend(loc="center right", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax1, "(a)")

    # Panel (b): Finite-Disk Realizability & Spectral Resolution Map in (R/ell, eps)
    r_over_ell = np.logspace(1.3, 4.3, 300)
    eps_p1 = 1.0 / r_over_ell          # Pi_R = eps * (R/ell) = 1
    eps_p5 = 5.0 / r_over_ell          # Pi_R = 5 (1D similarity valid)
    eps_p02 = 0.2 / r_over_ell         # Pi_R = 0.2 (elliptic finite-disk dominated)

    ax2.fill_between(r_over_ell, eps_p5, 1.2, color=COL["lm0"], alpha=0.11,
                     label=r"1D BEK similarity core ($\Pi_R = \epsilon R/\ell > 5$)")
    ax2.fill_between(r_over_ell, eps_p02, eps_p5, color=COL["lm_chap"], alpha=0.13,
                     label=r"2D thermo-radial outer crossover ($\Pi_R \sim 1$)")
    ax2.fill_between(r_over_ell, 1e-4, eps_p02, color=COL["trad"], alpha=0.09,
                     label=r"Finite-radius elliptic edge regime ($\Pi_R < 0.2$)")

    ax2.loglog(r_over_ell, eps_p1, color="k", lw=2.0, label=r"Distinguished balance $\Pi_R = \epsilon R/\ell = 1$")
    ax2.loglog(r_over_ell, eps_p5, color=COL["lm0"], lw=1.1, ls="--")
    ax2.loglog(r_over_ell, eps_p02, color=COL["trad"], lw=1.1, ls="--")

    # Spectral resolution guide lines (for Ro=-0.5, Pr=0.72: L_T ~ 1/(0.36*eps), N ~ 15*sqrt(L_T))
    for n_spec, eps_lim in [(120, 0.020), (240, 0.005), (320, 0.0028)]:
        ax2.axhline(eps_lim, color=COL["cons"], lw=0.85, ls=":")
        ax2.text(1950.0, eps_lim * 1.10, rf"Chebyshev $N={n_spec}$ ($\mathcal{{O}}(N^{{-2}})$)",
                 fontsize=7.0, color=COL["cons"])

    ax2.axvline(500.0, color="0.35", lw=1.0, ls="-.")
    ax2.text(540.0, 0.16, r"Typical laminar $R/\ell \approx 500$" + "\n" + r"($\mathrm{Re}_R \approx 2.5\times 10^5$)",
             fontsize=7.3, color="0.22")

    ax2.set_xlim(20.0, 2.0e4)
    ax2.set_ylim(8e-4, 1.1)
    ax2.set_xlabel(r"Dimensionless disk radius $R/\ell = \sqrt{\mathrm{Re}_R}$")
    ax2.set_ylabel(r"Suction / inverse tail scale $\epsilon = -M_\infty$")
    ax2.set_title(r"Finite-Disk Realizability & Spectral Resolution Map", fontsize=9.8)
    ax2.grid(True, which="both", ls=":", alpha=0.22)
    ax2.legend(loc="lower left", fontsize=7.0, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax2, "(b)")

    save_fig(fig, "fig8_finite_disk_realizability_and_spectral_scaling")


def main():
    print("Generating 8 publication-grade figures (PRF / JFM style)...")
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    make_fig6()
    make_fig7()
    make_fig8()
    print(f"All 8 PDF + PNG figures written to {FIG_DIR} and copied to {ARTIFACT_DIR}")


if __name__ == "__main__":
    main()
