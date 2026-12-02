#!/usr/bin/env python3
"""
Generate fluid-physics-first publication-grade figures (JFM / PR Fluids style)
incorporating the Three Additions & Three Simplifications (2026-11-26):
  - Cut 1: Clean 3-closure physical core (Traditional, Frame-Consistent Boussinesq,
           Zero-Mach Ideal Gas incl. real-air Sutherland law);
  - Cut 2: Inertial-frame "ghost inward buoyancy" physical framing at Ro = -1;
  - Cut 3: Physical aspect-ratio & confinement realizability (delta_outer ~ ell/eps vs R, H_c, g)
           replacing unclosed Mellin amplitude equations;
  - Add 1: Thermodynamic convexity index Gamma_EoS > 3/2, arbitrary-Pr suction barrier
           (Pr in [0.1, 20]), Boussinesq Ro_t(Pr) locus, and Sutherland air verification;
  - Add 2: Full co-rotating BEK existence across Ro in [-1, +1] (von Karman, Ekman Ro=0,
           and cooled Bodewadt suction reversal) under 0 < Tw < (Omega_D / Omega_F)^2;
  - Add 3: Similarity-subspace temporal spectra (Traditional double instability at Fold 2;
           Lopez 2013 vs Blackburn 2021 mass-matrix comparison at Consistent fold).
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
FIG_DIR = ROOT / "docs" / "paper1_technical_monograph" / "figures"
ARTIFACT_DIR = Path("/home/zhj/.gemini/antigravity/brain/a0923f06-01b9-4132-a65f-620b70313aaf")

plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "cm",
    "axes.labelsize": 10.2,
    "axes.titlesize": 10.0,
    "xtick.labelsize": 8.6,
    "ytick.labelsize": 8.6,
    "legend.fontsize": 7.6,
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
    "cons": "#005A9C",       # Deep Cerulean
    "lm0": "#1B7837",        # Forest Green
    "lm_suth": "#0B5345",    # Deep Teal (Sutherland real air)
    "lm_chap": "#D95F02",    # Burnt Orange
    "lm_07": "#7570B3",      # Slate Violet
    "diag_ig": "#555555",    # Charcoal
    "diag_lab": "#8C510A",   # Warm Brown
    "tail": "#111111",       # Near-black
    "accent": "#C51B7D",     # Deep Magenta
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


def panel_tag(ax, tag: str, x=-0.14, y=1.05):
    ax.text(x, y, tag, transform=ax.transAxes, fontsize=11.2, fontweight="bold", va="bottom", ha="left")


def bek_s_omega(ro):
    co = 2.0 - ro - ro * ro
    s = 0.5 * co
    om = s + ro
    return s, om


# ============================================================================
# Figure 1: Three Physical Closures at Ro = -1 (incl. Sutherland Air) & Small-dT
# ============================================================================
def make_fig1():
    r1 = read_csv(ROOT / "work/results/low_mach_hierarchy_20261123/phase_diagram/ro_minus1_hierarchy_branches.csv")
    suth = read_csv(ROOT / "work/results/three_additions_physics_20261126/sutherland_air_branches.csv")
    vk_trad = read_csv(ROOT / "baselines/saddle_node/von_karman/data/infinite_mapping/stability_N110_L8/branch_N110_L8.csv")
    vk_iso_br = read_csv(ROOT / "work/results/corrected_energy_two_model_topology/production_N120/branch_traditional_Ro_m1p00.csv")
    lm3 = read_csv(ROOT / "work/results/low_mach_hierarchy_20261123/verification/gate_lm3_small_dt_hierarchy.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4))
    fig.subplots_adjust(wspace=0.26)

    trad_lower = sorted([r for r in vk_iso_br if r["Hinf"] <= -0.75], key=lambda x: x["Hinf"])
    trad_tw = [r["Tw"] for r in trad_lower] + [r["Tw"] for r in vk_trad]
    trad_w = [r["Hinf"] for r in trad_lower] + [r["Hinf"] for r in vk_trad]

    def sub_r1(name):
        sub = [r for r in r1 if r["model"] == name]
        return [r["Tw"] for r in sub], [r["Minf_or_Hinf"] for r in sub]

    suth_m1 = [r for r in suth if int(r["degree"]) == 240 and abs(r["Ro"] + 1.0) < 1e-6]

    ax1.plot(trad_tw, trad_w, color=COL["trad"], lw=1.9, label="Traditional centrifugal Boussinesq (folds)")
    tw_c, m_c = sub_r1("consistent_boussinesq")
    ax1.plot(tw_c, m_c, color=COL["cons"], lw=2.0, label="Frame-consistent Boussinesq (Lopez/Blackburn)")
    tw_lm0, m_lm0 = sub_r1("lowmach_constprop")
    ax1.plot(tw_lm0, m_lm0, color=COL["lm0"], lw=1.8, ls="-.", label=r"Zero-Mach ideal gas ($\mu=\kappa=1$)")
    ax1.plot([r["Tw"] for r in suth_m1], [r["Minf"] for r in suth_m1],
             color=COL["lm_suth"], lw=2.1, label="Zero-Mach ideal gas (Sutherland real air)")
    tw_lm1, m_lm1 = sub_r1("lowmach_chapman")
    ax1.plot(tw_lm1, m_lm1, color=COL["lm_chap"], lw=1.8, ls="--", label=r"Zero-Mach Chapman ($\mu=\kappa=T$, DH exact)")

    ax1.axvline(2.0, color=COL["cons"], lw=0.9, ls=":", alpha=0.7)
    ax1.text(1.97, -0.45, r"Linear EoS $\rho_w=0$ ($T_w=2$)", color=COL["cons"],
             fontsize=7.6, rotation=90, ha="right", va="center")
    ax1.scatter([1.04802173, 1.03014466], [-0.5327615, -0.1133015], color=COL["trad"], s=28, zorder=5)

    ax1.set_xlim(0.95, 4.02)
    ax1.set_ylim(-0.99, -0.04)
    ax1.set_xlabel(r"Wall-to-ambient temperature ratio $T_w = T_w^*/T_\infty^*$")
    ax1.set_ylabel(r"Axial suction mass flux $W_\infty = M_\infty$ ($\mathrm{Ro}=-1$)")
    ax1.set_title(r"von Kármán ($\mathrm{Ro}=-1$): Ghost Buoyancy vs True Closures", fontsize=9.9)
    ax1.grid(True, ls=":", alpha=0.25)
    ax1.legend(loc="upper right", fontsize=7.3, frameon=True, facecolor="white", framealpha=0.93, edgecolor="0.8")
    panel_tag(ax1, "(a)")

    axins = ax1.inset_axes([0.55, 0.14, 0.41, 0.39])
    axins.plot(trad_tw, trad_w, color=COL["trad"], lw=1.5)
    axins.plot(tw_c[:5], m_c[:5], color=COL["cons"], lw=1.4)
    axins.plot([r["Tw"] for r in suth_m1[:3]], [r["Minf"] for r in suth_m1[:3]], color=COL["lm_suth"], lw=1.5)
    axins.plot(tw_lm1[:5], m_lm1[:5], color=COL["lm_chap"], lw=1.3, ls="--")
    axins.scatter([1.04802173, 1.03014466], [-0.5327615, -0.1133015], color=COL["trad"], s=18, zorder=5)
    axins.annotate("Fold 1\n1.0480", xy=(1.04802, -0.533), xytext=(1.012, -0.46),
                   fontsize=6.9, color=COL["trad"], arrowprops=dict(arrowstyle="->", lw=0.6, color=COL["trad"]))
    axins.annotate("Fold 2\n1.0301", xy=(1.03014, -0.113), xytext=(1.004, -0.24),
                   fontsize=6.9, color=COL["trad"], arrowprops=dict(arrowstyle="->", lw=0.6, color=COL["trad"]))
    axins.set_xlim(0.998, 1.056)
    axins.set_ylim(-0.92, -0.05)
    axins.tick_params(labelsize=7.0)
    axins.set_title("Ghost-buoyancy S-curve", fontsize=7.4)
    axins.grid(True, ls=":", alpha=0.25)

    # Panel (b): Small-dT asymptotic error scaling
    for ro_val, mk, ls_ro, lbl_ro in [(-1.0, "o", "-", r"\mathrm{Ro}=-1.0"), (-0.5, "s", "--", r"\mathrm{Ro}=-0.5")]:
        sub = [r for r in lm3 if abs(r["Ro"] - ro_val) < 1e-6]
        dt = np.array([r["dT"] for r in sub])
        ax2.loglog(dt, [r["diff_trad_vs_cons"] for r in sub], marker=mk, ls=ls_ro, color=COL["trad"], ms=4.8,
                   label=rf"Ghost-buoyancy error $|W_\infty^{{\mathrm{{Trad}}}}-W_\infty^{{\mathrm{{Cons}}}}|/{abs(ro_val):.1f}$ (${lbl_ro}$)")
        ax2.loglog(dt, [r["diff_sol_ig_vs_lm_const"] for r in sub], marker=mk, ls=ls_ro, color=COL["lm0"], ms=4.8,
                   label=rf"Thermal dilatation $|\Delta M_\infty^{{\nabla\cdot(\rho u)}}|$ (${lbl_ro}$)")
        ax2.loglog(dt, [r["diff_cons_vs_sol_ig"] for r in sub], marker=mk, ls=ls_ro, color=COL["cons"], ms=4.8,
                   label=rf"EoS curvature $|1/T - (2-T)|$ effect (${lbl_ro}$)")

    dt_ref = np.array([0.005, 0.04])
    ax2.loglog(dt_ref, 2.8 * dt_ref, color="0.35", lw=1.0, ls=":")
    ax2.text(0.015, 0.068, r"$\propto \Delta T^1$", fontsize=8.4, color="0.25")
    ax2.loglog(dt_ref, 0.18 * (dt_ref ** 2), color="0.35", lw=1.0, ls="-.")
    ax2.text(0.016, 2.0e-5, r"$\propto \Delta T^2$", fontsize=8.4, color="0.25")

    ax2.set_xlabel(r"Small heating amplitude $\Delta T = T_w - 1$")
    ax2.set_ylabel(r"Suction flux discrepancy magnitude")
    ax2.set_title(r"Small-$\Delta T$ Physical Error Hierarchy", fontsize=9.9)
    ax2.set_xlim(0.004, 0.05)
    ax2.set_ylim(5e-8, 0.45)
    ax2.set_xticks([0.005, 0.01, 0.02, 0.04])
    ax2.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax2.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax2.grid(True, which="both", ls=":", alpha=0.22)
    ax2.legend(loc="lower right", fontsize=6.9, frameon=True, facecolor="white", framealpha=0.93, edgecolor="0.8")
    panel_tag(ax2, "(b)")

    save_fig(fig, "fig1_von_karman_hierarchy_and_small_dT")


# ============================================================================
# Figure 2: Unified Full-BEK Master Phase Diagram (Ro in [-1, +1], Heated & Cooled)
# ============================================================================
def make_fig2():
    trad_loop = read_csv(ROOT / "work/results/foundation_2d_fold_boundaries_20261123/traditional_fold_loop.csv")
    cons_left = read_csv(ROOT / "work/results/foundation_2d_fold_boundaries_20261123/consistent_left_fold_locus.csv")
    cons_eps = read_csv(ROOT / "work/results/corrected_energy_epsilon_fold_chain/production_N320/epsilon_fold_table.csv")
    cons_s2 = read_csv(ROOT / "work/results/acceleration_sensitivity_20261123/consistent_fold_band_sensitivities.csv")
    lm_sum = read_csv(ROOT / "work/results/low_mach_hierarchy_20261123/phase_diagram/multi_ro_lowmach_summary.csv")
    suth_br = read_csv(ROOT / "work/results/three_additions_physics_20261126/sutherland_air_branches.csv")
    pos_cool = read_csv(ROOT / "work/results/three_additions_physics_20261126/positive_ro_cooled_suction_reversal.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6))
    fig.subplots_adjust(wspace=0.25)

    # Panel (a): Full BEK Ro in [-1, +1] Master Suction-Neutralization Phase Diagram!
    ro_full = np.linspace(-0.88, 0.96, 600)
    s_f = 0.5 * (2.0 - ro_full - ro_full ** 2)
    om_f = s_f + ro_full
    tw_master_lm = (s_f / om_f) ** 2

    ro_bs = np.linspace(-0.995, 0.34, 400)
    s_bs = 0.5 * (2.0 - ro_bs - ro_bs ** 2)
    om_bs = s_bs + ro_bs
    tw_master_bs = 2.0 - (om_bs / s_bs) ** 2

    # Shade full Low-Mach existence region 0 < Tw < (Omega_D/Omega_F)^2
    ro_shade = np.linspace(-1.0, 0.99, 700)
    s_sh = 0.5 * (2.0 - ro_shade - ro_shade ** 2)
    om_sh = np.maximum(s_sh + ro_shade, 1e-4)
    tw_cap = np.minimum((s_sh / om_sh) ** 2, 16.0)
    ax1.fill_between(ro_shade, 0.0, tw_cap, color=COL["lm0"], alpha=0.10,
                     label=r"Self-similar suction exists ($\rho_w^*\Omega_D^2 > \rho_\infty^*\Omega_F^2$)")
    ax1.fill_between(ro_shade, tw_cap, 16.0, color="#FADBD8", alpha=0.22,
                     label=r"No decaying thermal BL ($W_\infty \geq 0$ efflux)")

    ax1.plot(ro_full, tw_master_lm, color=COL["tail"], lw=2.2,
             label=r"Master law $T_{w,\mathrm{tail}}^{\mathrm{LM}} = (\Omega_D/\Omega_F)^2 = (s/\omega)^2$")
    mask_pos_bs = tw_master_bs >= 0.0
    ax1.plot(ro_bs[mask_pos_bs], tw_master_bs[mask_pos_bs], color=COL["cons"], lw=1.6, ls="--",
             label=r"Linear Boussinesq $2 - (\Omega_F/\Omega_D)^2$")
    ax1.axhline(1.0, color="0.45", lw=0.85, ls=":")
    ax1.axvline(0.0, color="0.45", lw=0.85, ls=":")

    # Plot heated Low-Mach ConstProp extrap + Sutherland Air endpoints (Ro < 0)
    sub_lm240 = [r for r in lm_sum if int(r["N"]) == 240 and r["model"] == "lowmach_constprop" and r["Ro"] >= -0.82]
    ax1.plot([r["Ro"] for r in sub_lm240], [r["Tw_extrap_quad"] for r in sub_lm240],
             "o", color=COL["lm0"], ms=5.2, label=r"Zero-Mach $\sigma=0$ ($W_\infty\to 0^-$)")

    # Sutherland heated & cooled verified endpoints (quadratic extrap in Winf -> 0^-)
    suth_pts_ro, suth_pts_tw = [], []
    for ro_v in [-0.75, -0.50, -0.25]:
        pts = sorted([r for r in suth_br if int(r["degree"]) == 240 and abs(r["Ro"] - ro_v) < 1e-5],
                     key=lambda x: abs(x["Winf"]))[:3]
        ws = np.array([abs(x["Winf"]) for x in pts])
        ts = np.array([x["Tw"] for x in pts])
        suth_pts_ro.append(ro_v)
        suth_pts_tw.append(np.polyfit(ws, ts, 2)[2])
    for ro_v in [0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70]:
        pts = sorted([r for r in pos_cool if r["model"] == "lowmach_sutherland_air" and abs(r["Ro"] - ro_v) < 1e-5],
                     key=lambda x: abs(x["Winf"]))[:4]
        ws = np.array([abs(x["Winf"]) for x in pts])
        ts = np.array([x["Tw"] for x in pts])
        suth_pts_ro.append(ro_v)
        suth_pts_tw.append(np.polyfit(ws, ts, 2)[2])
    suth_pts_ro.append(0.0)
    suth_pts_tw.append(1.0)
    ax1.plot(suth_pts_ro, suth_pts_tw, "^", color=COL["lm_suth"], ms=5.4,
             label="Sutherland real air (heated & cooled)")

    # Mark Ekman (0, 1) and Boussinesq cold cutoff (+0.3262, 0)
    ax1.scatter([0.0], [1.0], color=COL["accent"], marker="o", s=42, zorder=7)
    ax1.scatter([0.326238], [0.0], color=COL["cons"], marker="X", s=52, zorder=7)
    ax1.annotate("Ekman\n" + r"$(\mathrm{Ro}=0, T_w=1)$", xy=(0.0, 1.0), xytext=(-0.46, 0.44),
                 fontsize=7.3, color=COL["accent"], arrowprops=dict(arrowstyle="->", lw=0.75, color=COL["accent"]))
    ax1.annotate("Linear EoS hits $T_w=0$\n" + r"($\mathrm{Ro}=+0.3262$, $\chi_w=2$)",
                 xy=(0.3262, 0.02), xytext=(0.24, 1.62),
                 fontsize=7.0, color=COL["cons"], arrowprops=dict(arrowstyle="->", lw=0.75, color=COL["cons"]))
    ax1.annotate("Cooled Bödewadt\nsuction reversal", xy=(0.50, 0.29), xytext=(0.48, 0.68),
                 fontsize=7.2, color=COL["lm_suth"], fontweight="bold",
                 arrowprops=dict(arrowstyle="->", lw=0.75, color=COL["lm_suth"]))

    ax1.set_yscale("symlog", linthresh=1.2, linscale=1.15)
    ax1.set_xlim(-1.02, 1.02)
    ax1.set_ylim(0.0, 14.5)
    ax1.set_yticks([0.0, 0.3, 0.6, 1.0, 2.0, 4.0, 8.0, 12.0])
    ax1.get_yaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax1.set_xlabel(r"BEK Rossby number $\mathrm{Ro}$ ($-1$: von Kármán, $0$: Ekman, $+1$: Bödewadt)")
    ax1.set_ylabel(r"Wall temperature ratio $T_w = T_w^*/T_\infty^*$")
    ax1.set_title("Unified Full-BEK Thermal Existence Phase Diagram", fontsize=9.9)
    ax1.grid(True, ls=":", alpha=0.24)
    ax1.legend(loc="upper right", fontsize=6.9, frameon=True, facecolor="white", framealpha=0.93, edgecolor="0.8")
    panel_tag(ax1, "(a)")

    # Panel (b): Zoom on Boussinesq Bifurcation Plane (-1 <= Ro <= 0, 1 <= Tw <= 2)
    ro_grid = np.linspace(-0.999, -0.01, 500)
    s_arr = 0.5 * (2.0 - ro_grid - ro_grid ** 2)
    om_arr = s_arr + ro_grid
    tw_tail_bouss = 2.0 - (om_arr / s_arr) ** 2

    c_left_200 = [r for r in cons_left if int(r["N"]) == 200 and r["Tw"] <= 2.04]
    c_mid_200 = [r for r in cons_s2 if int(r["N"]) == 200 and r["Ro"] > -0.60]
    c_pts = sorted(set(
        [(r["Ro"], r["Tw"]) for r in c_left_200] +
        [(r["Ro"], r["Tw"]) for r in c_mid_200] +
        [(r["Ro_f"], r["Tw_f"]) for r in cons_eps] +
        [(-0.4703674165, 1.6615874197)]
    ), key=lambda p: p[0])
    c_ro = np.array([p[0] for p in c_pts])
    c_tw = np.array([p[1] for p in c_pts])

    t_loop_200 = [r for r in trad_loop if int(r["N"]) == 200]
    t_ro = [r["Ro"] for r in t_loop_200]
    t_tw = [r["Tw"] for r in t_loop_200]

    mask_band = (c_ro >= -0.714146) & (c_ro <= -0.4703674)
    ro_b = c_ro[mask_band]
    s_b = 0.5 * (2.0 - ro_b - ro_b ** 2)
    tw_b_lo = 2.0 - ((s_b + ro_b) / s_b) ** 2
    ax2.fill_between(ro_b, tw_b_lo, np.minimum(c_tw[mask_band], 2.0), color=COL["cons"], alpha=0.15,
                     label="Consistent EoS-artifact fold wedge")

    ax2.plot(ro_grid, tw_tail_bouss, color=COL["tail"], lw=1.7, ls="--",
             label=r"$T_{\mathrm{tail}}^{\mathrm{Bouss}} = 2 - (\Omega_F/\Omega_D)^2$")
    ax2.plot(c_ro[c_tw <= 2.0], c_tw[c_tw <= 2.0], color=COL["cons"], lw=2.2,
             label=r"Consistent fold locus ($\mathrm{Pr}=0.72$)")
    ax2.plot(t_ro, t_tw, color=COL["trad"], lw=2.2, label="Traditional ghost-buoyancy cusp loop")
    ax2.axhline(2.0, color="0.35", lw=1.0, ls="-.")
    ax2.text(-0.63, 2.015, r"Linear EoS $\chi_w = 0$ ($T_w = 2$)", fontsize=7.6, color="0.25")

    ax2.scatter([-0.9937292], [1.0545862], color=COL["trad"], marker="D", s=32, zorder=6)
    ax2.scatter([-0.7141462], [2.0], color=COL["cons"], marker="s", s=32, zorder=6)
    ax2.scatter([-0.4703674], [1.6615874], color=COL["accent"], marker="*", s=75, zorder=7)
    ax2.annotate("Fold\u2013tail " + r"$(\mathrm{Ro}_t, T_{w,t})$" + "\n" + r"$(-0.4704, 1.6616)$",
                 xy=(-0.4704, 1.6616), xytext=(-0.38, 1.76), fontsize=7.5, color=COL["accent"],
                 arrowprops=dict(arrowstyle="->", lw=0.8, color=COL["accent"]))

    ax2.set_xlim(-1.02, -0.01)
    ax2.set_ylim(0.98, 2.08)
    ax2.set_xlabel(r"Sub-rotating Rossby number $\mathrm{Ro}$")
    ax2.set_ylabel(r"Wall temperature ratio $T_w$")
    ax2.set_title("Zoom: Boussinesq Closure Artifacts in Heated Suction", fontsize=9.9)
    ax2.grid(True, ls=":", alpha=0.24)
    ax2.legend(loc="lower right", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.93, edgecolor="0.8")
    panel_tag(ax2, "(b)")

    axins = ax2.inset_axes([0.09, 0.25, 0.36, 0.34])
    axins.plot(t_ro, t_tw, color=COL["trad"], lw=1.6)
    axins.scatter([-0.9937292], [1.0545862], color=COL["trad"], marker="D", s=22, zorder=5)
    axins.annotate("Cusp\n(-0.9937, 1.0546)", xy=(-0.99373, 1.05459), xytext=(-0.9982, 1.030),
                   fontsize=6.5, color=COL["trad"], arrowprops=dict(arrowstyle="->", lw=0.6, color=COL["trad"]))
    axins.set_xlim(-1.0005, -0.9922)
    axins.set_ylim(1.027, 1.058)
    axins.tick_params(labelsize=6.6)
    axins.grid(True, ls=":", alpha=0.25)

    save_fig(fig, "fig2_global_phase_diagrams_boussinesq_vs_lowmach")


# ============================================================================
# Figure 3: Representative Branches Across Heating (Ro<0) & Ekman/Bodewadt Cooling (Ro>=0)
# ============================================================================
def make_fig3():
    trad_tails = read_csv(ROOT / "work/results/foundation_2d_fold_boundaries_20261123/traditional_tail_profiles_h_tw.csv")
    vk_trad = read_csv(ROOT / "baselines/saddle_node/von_karman/data/infinite_mapping/stability_N110_L8/branch_N110_L8.csv")
    vk_br = read_csv(ROOT / "work/results/corrected_energy_two_model_topology/production_N120/branch_traditional_Ro_m1p00.csv")
    ek_cool = read_csv(ROOT / "work/results/three_additions_physics_20261126/ekman_ro0_cooled_branches.csv")
    pos_cool = read_csv(ROOT / "work/results/three_additions_physics_20261126/positive_ro_cooled_suction_reversal.csv")
    suth_br = read_csv(ROOT / "work/results/three_additions_physics_20261126/sutherland_air_branches.csv")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.8, 4.15))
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
    ax1.set_xlim(-0.92, 0.01)
    ax1.set_ylim(0.995, 2.02)
    ax1.set_xlabel(r"Scaled suction $H_\infty$")
    ax1.set_ylabel(r"Wall temperature $T_w$")
    ax1.set_title("Traditional: Cusp Dissolution", fontsize=9.7)
    ax1.grid(True, ls=":", alpha=0.24)
    ax1.legend(loc="upper left", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.9, edgecolor="0.8")
    panel_tag(ax1, "(a)", x=-0.16)

    # Panel (b): Frame-Consistent Boussinesq Overshoot vs Sutherland Monotone Heating
    topo_dir = ROOT / "work/results/corrected_energy_two_model_topology/production_N120"
    for fname, afname, col, ls, lbl in [
        ("branch_consistent_Ro_m1p00.csv", None, "#222222", "-", r"Cons. $\mathrm{Ro}=-1.00$"),
        ("branch_consistent_Ro_m0p70.csv", "arc_consistent_Ro_m0p70.csv", COL["trad"], "-", r"Cons. $\mathrm{Ro}=-0.70$ (fold)"),
        ("branch_consistent_Ro_m0p50.csv", "arc_consistent_Ro_m0p50.csv", COL["cons"], "-", r"Cons. $\mathrm{Ro}=-0.50$ (fold)"),
        ("branch_consistent_Ro_m0p25.csv", None, COL["lm0"], "--", r"Cons. $\mathrm{Ro}=-0.25$ (mono.)"),
    ]:
        br = read_csv(topo_dir / fname)
        hs = [r["Hinf"] for r in br]
        ts = [r["Tw"] for r in br]
        if afname and (topo_dir / afname).exists():
            arc = read_csv(topo_dir / afname)
            hs += [r["Hinf"] for r in arc]
            ts += [r["Tw"] for r in arc]
        pts = [(h, t) for h, t in zip(hs, ts) if (t <= 1.405 if "m0p25" in fname else t <= 2.02)]
        ax2.plot([p[0] for p in pts], [p[1] for p in pts], color=col, lw=1.65, ls=ls, label=lbl)

    suth_50 = [r for r in suth_br if int(r["degree"]) == 240 and abs(r["Ro"] + 0.50) < 1e-5]
    ax2.plot([r["Minf"] for r in suth_50], [r["Tw"] for r in suth_50],
             color=COL["lm_suth"], lw=2.0, ls="-.", label=r"Sutherland $\mathrm{Ro}=-0.50$ ($\to 3.24$)")
    ax2.axhline(2.0, color="0.4", lw=0.8, ls=":")
    ax2.set_xlim(-1.08, 0.01)
    ax2.set_ylim(0.99, 3.30)
    ax2.set_xlabel(r"Suction flux $M_\infty$ (or $H_\infty$)")
    ax2.set_ylabel(r"Wall temperature $T_w$")
    ax2.set_title("Heated Overshoot vs Sutherland Air", fontsize=9.7)
    ax2.grid(True, ls=":", alpha=0.24)
    ax2.legend(loc="upper left", fontsize=7.0, frameon=True, facecolor="white", framealpha=0.9, edgecolor="0.8")
    panel_tag(ax2, "(b)", x=-0.16)

    # Panel (c): Cooled Ekman (Ro=0) & Super-Rotating Bodewadt Suction Reversal (0 < Ro <= 0.70)!
    ek_suth = [r for r in ek_cool if r["model"] == "lowmach_sutherland_air" and int(r["degree"]) == 240]
    ax3.plot([r["Winf"] for r in ek_suth], [r["Tw"] for r in ek_suth],
             color="#111111", lw=2.0, label=r"Ekman $\mathrm{Ro}=0$ ($T_{w,\mathrm{tail}}=1$)")

    for ro_v, col, ls in [
        (0.10, COL["cons"], "-"),
        (0.20, COL["lm0"], "-"),
        (0.40, COL["lm_chap"], "--"),
        (0.60, COL["trad"], "-."),
        (0.70, COL["accent"], ":"),
    ]:
        sub = [r for r in pos_cool if r["model"] == "lowmach_sutherland_air" and abs(r["Ro"] - ro_v) < 1e-5]
        tt = sub[0]["Tw_tail_theory"]
        ax3.plot([r["Winf"] for r in sub], [r["Tw"] for r in sub], color=col, lw=1.75, ls=ls,
                 label=rf"$\mathrm{{Ro}}=+{ro_v:.2f}$ ($\to {tt:.2f}$)")
        ax3.scatter([0.0], [tt], color=col, s=20, zorder=5)

    ax3.axvline(0.0, color="0.35", lw=0.9, ls=":")
    ax3.set_xlim(-0.54, 0.02)
    ax3.set_ylim(0.08, 1.04)
    ax3.set_xlabel(r"Physical axial suction flux $W_\infty < 0$")
    ax3.set_ylabel(r"Cooled wall temperature $T_w < 1$")
    ax3.set_title(r"Ekman & Bödewadt Cooled Suction ($\mathrm{Ro}\geq 0$)", fontsize=9.7)
    ax3.grid(True, ls=":", alpha=0.24)
    ax3.legend(loc="lower left", fontsize=6.9, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax3, "(c)", x=-0.16)

    save_fig(fig, "fig3_representative_branches_and_cusp_unfolding")


# ============================================================================
# Figure 4: Thermodynamic Convexity Gamma_EoS > 3/2, Arbitrary-Pr Barrier & Collapse
# ============================================================================
def make_fig4():
    h0_pr = read_csv(ROOT / "work/results/three_additions_physics_20261126/outer_h0_across_pr.csv")
    rot_pr = read_csv(ROOT / "work/results/three_additions_physics_20261126/boussinesq_critical_rot_vs_pr.csv")
    outer_crit = read_csv(ROOT / "work/results/corrected_energy_outer_limit/outer_profile.csv")
    lm_col = read_csv(ROOT / "work/results/low_mach_hierarchy_20261123/phase_diagram/lowmach_outer_profile_collapse_Ro_m0p5.csv")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.8, 4.2))
    fig.subplots_adjust(wspace=0.29)

    # Panel (a): Thermodynamic Convexity Index Gamma_EoS = chi * chi'' / (chi')^2
    r = -0.50
    s, om = bek_s_omega(r)
    g = np.linspace(0.0, 1.0, 300)
    q = s + r * g
    th_bouss = 2.0 - (om / q) ** 2
    th_ig = (q / om) ** 2
    ax1.plot(g, (th_bouss - 1.0) / (th_bouss[0] - 1.0), color=COL["cons"], lw=2.1,
             label=r"Linear EoS ($\Gamma_{\mathrm{EoS}}=0 < 3/2$, concave)")
    ax1.plot(g, (th_ig - 1.0) / (th_ig[0] - 1.0), color=COL["lm0"], lw=2.1, ls="--",
             label=r"Ideal Gas ($\Gamma_{\mathrm{EoS}}=2 > 3/2$, convex)")
    ax1.plot(g, 1.0 - g, color="0.55", lw=1.0, ls=":", label="Neutral reference $1-g$")
    ax1.annotate(r"$\Gamma_{\mathrm{EoS}}=0 \Rightarrow \left.\frac{\mathrm{d}h}{\mathrm{d}(1-g)}\right|_{h=0} > 0$" + "\n(breaks suction barrier)",
                 xy=(0.55, (th_bouss[165] - 1) / (th_bouss[0] - 1)), xytext=(0.40, 0.80),
                 fontsize=7.2, color=COL["cons"], arrowprops=dict(arrowstyle="->", lw=0.8, color=COL["cons"]))
    ax1.annotate(r"$\Gamma_{\mathrm{EoS}}=2 \Rightarrow \left.\frac{\mathrm{d}\tilde{h}}{\mathrm{d}(1-g)}\right|_{\tilde{h}=0} < 0$" + "\n(strict barrier $\\forall\\,\\mathrm{Pr}>0$)",
                 xy=(0.42, (th_ig[126] - 1) / (th_ig[0] - 1)), xytext=(0.04, 0.32),
                 fontsize=7.2, color=COL["lm0"], arrowprops=dict(arrowstyle="->", lw=0.8, color=COL["lm0"]))
    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(0.0, 1.04)
    ax1.set_xlabel(r"Outer swirl deficit variable $g(Y)$")
    ax1.set_ylabel(r"Normalized slow manifold $(\theta(g)-1)/(\theta(0)-1)$")
    ax1.set_title(r"EoS Convexity Criterion $\Gamma_{\mathrm{EoS}} \gtrless 3/2$", fontsize=9.7)
    ax1.grid(True, ls=":", alpha=0.24)
    ax1.legend(loc="lower left", fontsize=6.9, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax1, "(a)", x=-0.16)

    # Panel (b): Arbitrary-Pr Phase-Space Suction Barrier (Pr = 0.72, 2.0, 5.0, 20.0) + Ro_t(Pr) inset!
    ax2.axhspan(0.0, 3.6, color=COL["cons"], alpha=0.09)
    ax2.axhline(0.0, color="k", lw=1.25, ls="-")
    ax2.text(-0.94, -0.42, r"Suction barrier $\tilde{h}=0$",
             fontsize=7.0, color="0.12", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.86))

    for pr_v, col, ls_lm, ls_bs in [
        (0.72, COL["lm0"], "-", "-"),
        (2.00, COL["lm_chap"], "--", "--"),
        (5.00, COL["lm_07"], "-.", "-."),
        (20.0, COL["accent"], ":", ":"),
    ]:
        sub = sorted([r for r in h0_pr if abs(r["Pr"] - pr_v) < 1e-4], key=lambda x: x["Ro"])
        ros = [r["Ro"] for r in sub]
        ax2.plot(ros, [r["h0_lowmach"] for r in sub], color=col, lw=1.8, ls=ls_lm,
                 label=rf"Ideal gas $\mathrm{{Pr}}={pr_v:g}$ ($h_0<0$)")
        if pr_v in (0.72, 2.00, 5.00):
            ax2.plot(ros, [r["h0_consistent"] for r in sub], color=COL["cons"], lw=1.35, ls=ls_bs, alpha=0.82)

    ax2.text(-0.94, 2.15, r"Linear EoS ($h_0>0$)" + "\n" + r"($\mathrm{Pr}=0.72, 2, 5$)",
             fontsize=7.0, color=COL["cons"],
             bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.75))
    ax2.set_xlim(-0.96, -0.04)
    ax2.set_ylim(-4.05, 3.55)
    ax2.set_xlabel(r"Sub-rotating Rossby number $\mathrm{Ro}$")
    ax2.set_ylabel(r"Outer entrance entrainment $h_0(\mathrm{Ro}; \mathrm{Pr})$")
    ax2.set_title(r"Universal Suction Barrier Across $\mathrm{Pr} \in [0.1, 20]$", fontsize=9.7)
    ax2.grid(True, ls=":", alpha=0.24)
    ax2.legend(loc="lower left", fontsize=6.7, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax2, "(b)", x=-0.16)

    # Inset: Boussinesq Ro_t(Pr) locus across Pr in [0.1, 10]
    axins2 = ax2.inset_axes([0.57, 0.64, 0.39, 0.32])
    axins2.semilogx([r["Pr"] for r in rot_pr], [r["Ro_t"] for r in rot_pr], "-", color=COL["cons"], lw=1.5)
    axins2.scatter([0.72, 2.0, 7.0], [-0.4704, -0.3355, -0.1907], color=COL["accent"], s=16, zorder=5)
    axins2.set_xlabel(r"$\mathrm{Pr}$", fontsize=6.8, labelpad=1)
    axins2.set_ylabel(r"$\mathrm{Ro}_t(\mathrm{Pr})$", fontsize=6.8, labelpad=1)
    axins2.set_ylim(-0.74, -0.12)
    axins2.tick_params(labelsize=6.3)
    axins2.grid(True, which="both", ls=":", alpha=0.2)

    # Panel (c): Outer Slow-Manifold Spatial Collapse (N=320)
    prof_dir = ROOT / "work/results/corrected_energy_epsilon_fold_chain/production_N320/profiles"
    y_dae = np.array([r["Y"] for r in outer_crit[::8]])
    g_dae = np.array([r["g"] for r in outer_crit[::8]])
    t_dae = np.array([r["theta"] for r in outer_crit[::8]])

    for eps_val, tok, col, ls in [(0.10, "0p1", "#7FB3D5", "-."), (0.05, "0p05", "#2980B9", "--"), (0.01, "0p01", COL["cons"], "-")]:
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
    ax3.set_xlim(0.0, 8.5)
    ax3.set_ylim(-0.02, 1.74)
    ax3.set_xlabel(r"Slow outer coordinate $Y = \epsilon \eta$")
    ax3.set_ylabel(r"Outer swirl & temperature $G,\, T$")
    ax3.set_title(r"Outer Slow-Manifold Collapse ($N=320$)", fontsize=9.7)
    ax3.grid(True, ls=":", alpha=0.24)
    ax3.legend(loc="lower right", fontsize=6.9, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax3, "(c)", x=-0.16)

    axins3 = ax3.inset_axes([0.56, 0.58, 0.40, 0.36])
    eps_lm = np.array([r["epsilon"] for r in lm_col])
    axins3.loglog(eps_lm, 100.0 * np.array([r["rel_l2_T"] for r in lm_col]), "o-", color=COL["lm0"], ms=3.8, lw=1.2)
    axins3.loglog(eps_lm, 100.0 * np.array([r["rel_l2_G"] for r in lm_col]), "s--", color=COL["lm_chap"], ms=3.6, lw=1.1)
    axins3.loglog(eps_lm, 115.0 * eps_lm, ":", color="0.3", lw=0.9)
    axins3.text(0.015, 3.0, r"$\propto \epsilon^1$", fontsize=6.8)
    axins3.set_xlabel(r"$\epsilon$", fontsize=6.8, labelpad=1)
    axins3.set_ylabel("Rel. $L^2$ (%)", fontsize=6.6, labelpad=1)
    axins3.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axins3.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axins3.set_yticks([1, 2, 4])
    axins3.get_yaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    axins3.tick_params(labelsize=6.3)
    axins3.grid(True, which="both", ls=":", alpha=0.2)

    save_fig(fig, "fig4_outer_dae_convexity_and_profile_collapse")


# ============================================================================
# Figure 5: Inner-Outer Pumping Shear Degeneracy & Crossover Scaling Lambda
# ============================================================================
def make_fig5():
    eps_fold = read_csv(ROOT / "work/results/corrected_energy_epsilon_fold_chain/production_N320/epsilon_fold_table.csv")
    lam_fold = read_csv(ROOT / "work/results/generic_tail_crossover_20260909/analysis/fold_crossover_coordinate.csv")
    eta_scaled = read_csv(ROOT / "work/results/generic_tail_crossover_20260909/N320/fixed_eta_scaled.csv")
    zm_reaudit = read_csv(ROOT / "work/results/foundation_audit_20261123/zero_mode_outer_window_reaudit.csv")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.8, 4.15))
    fig.subplots_adjust(wspace=0.29)

    ro_t, tw_t = -0.4703674165, 1.6615874197
    sub320 = [r for r in lam_fold if int(r["N"]) == 320 and r["epsilon"] >= 0.01]
    eps_a = np.array([r["epsilon"] for r in sub320])
    dro_a = np.array([ro_t - r["Ro_f"] for r in sub320])
    ef_map = {round(r["epsilon"], 5): r for r in eps_fold}
    dtw_a = np.array([ef_map[round(e, 5)]["Tw_f"] - tw_t for e in eps_a])

    ax1.loglog(eps_a, dro_a, "o-", color=COL["cons"], ms=5.4, label=r"$\mathrm{Ro}_t - \mathrm{Ro}_f(\epsilon)$")
    ax1.loglog(eps_a, dtw_a, "s--", color=COL["accent"], ms=5.0, label=r"$T_{w,f}(\epsilon) - T_{w,t}$")
    e_ref = np.array([0.008, 0.11])
    ax1.loglog(e_ref, 0.31 * e_ref, ":", color="0.3", lw=1.1, label=r"$0.31\,\epsilon$ ($\Lambda_f = \mathcal{O}(1)$)")
    ax1.set_xlabel(r"Weak suction amplitude $\epsilon = -H_\infty$")
    ax1.set_ylabel("Distance to entrainment reversal")
    ax1.set_title(r"Inner Pumping Degeneracy & $\Lambda$ Scaling", fontsize=9.7)
    ax1.grid(True, which="both", ls=":", alpha=0.24)
    ax1.legend(loc="lower right", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax1, "(a)", x=-0.16)

    axins1 = ax1.inset_axes([0.19, 0.60, 0.39, 0.34])
    axins1.plot(eps_a, [r["Lambda_f"] for r in sub320], "o-", color=COL["cons"], ms=4.0, lw=1.2)
    axins1.axhline(-0.30, color="0.35", ls=":", lw=0.9)
    axins1.set_xlim(0.0, 0.108)
    axins1.set_ylim(-0.355, -0.285)
    axins1.set_xlabel(r"$\epsilon$", fontsize=6.8, labelpad=1)
    axins1.set_ylabel(r"$\Lambda_f$", fontsize=7.0, labelpad=1)
    axins1.tick_params(labelsize=6.3)
    axins1.grid(True, ls=":", alpha=0.2)

    for eps_val, mk, col, lbl in [
        (0.03, "^", "#7FB3D5", r"$\epsilon = 0.030$"),
        (0.02, "s", "#2980B9", r"$\epsilon = 0.020$"),
        (0.015, "d", COL["lm0"], r"$\epsilon = 0.015$"),
        (0.01, "o", COL["cons"], r"$\epsilon = 0.010$"),
    ]:
        sub = sorted([r for r in eta_scaled if abs(r["epsilon"] - eps_val) < 1e-6 and abs(r["eta"] - 5.0) < 1e-6],
                     key=lambda x: x["Lambda"])
        ax2.plot([r["Lambda"] for r in sub], [r["F_over_eps2"] for r in sub],
                 marker=mk, color=col, lw=1.4, ms=4.6, label=lbl)
    ax2.axvline(-0.298, color=COL["accent"], lw=1.1, ls="--", label=r"Fold locus $\Lambda_f \approx -0.30$")
    ax2.axvline(0.0, color="0.45", lw=0.9, ls=":")
    ax2.set_xlabel(r"Crossover coordinate $\Lambda = (\mathrm{Ro} - \mathrm{Ro}_t)/\epsilon$")
    ax2.set_ylabel(r"Rescaled radial pumping $F(\eta=5)/\epsilon^2$")
    ax2.set_title(r"Inner-Outer Pumping Matching ($N=320$)", fontsize=9.7)
    ax2.grid(True, ls=":", alpha=0.24)
    ax2.legend(loc="upper left", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax2, "(b)", x=-0.16)

    z320 = [r for r in zm_reaudit if int(r["N"]) == 320]
    fields = ["vG_scaled", "vT_scaled", "vH_scaled", "vF_scaled"]
    xlabels = [r"$v_G$", r"$v_T$", r"$v_H/\epsilon$", r"$v_F/\epsilon^2$"]
    x = np.arange(len(fields))
    w = 0.25
    vals_full_02 = [100.0 * next(r["relative_l2"] for r in z320 if abs(r["epsilon"] - 0.02) < 1e-6 and abs(r["Y_min"] - 0.0) < 1e-6 and r["field"] == f) for f in fields]
    vals_out_02 = [100.0 * next(r["relative_l2"] for r in z320 if abs(r["epsilon"] - 0.02) < 1e-6 and abs(r["Y_min"] - 0.5) < 1e-6 and r["field"] == f) for f in fields]
    vals_out_015 = [100.0 * next(r["relative_l2"] for r in z320 if abs(r["epsilon"] - 0.015) < 1e-6 and abs(r["Y_min"] - 0.5) < 1e-6 and r["field"] == f) for f in fields]
    ax3.bar(x - w, vals_full_02, width=w, color=COL["trad"], alpha=0.82, label=r"$\epsilon=0.02$, $[0,10]$ (incl. Ekman wall BL)")
    ax3.bar(x, vals_out_02, width=w, color=COL["cons"], alpha=0.88, label=r"$\epsilon=0.02$, $[0.5,10]$ (pure outer)")
    ax3.bar(x + w, vals_out_015, width=w, color=COL["lm0"], alpha=0.88, label=r"$\epsilon=0.015$, $[0.5,10]$ (pure outer)")
    ax3.annotate("Near-wall no-slip layer\n$v_F(0)=0 \\neq b_o(0^+)$\n(12.0% $\\to$ 1.01%)",
                 xy=(3 - w, 12.03), xytext=(1.32, 9.1), fontsize=7.3, color=COL["trad"],
                 arrowprops=dict(arrowstyle="->", lw=0.8, color=COL["trad"]))
    ax3.set_xticks(x)
    ax3.set_xticklabels(xlabels, fontsize=9.2)
    ax3.set_ylim(0.0, 13.8)
    ax3.set_ylabel(r"Relative $L^2$ deviation vs $\epsilon=0.01$ (%)")
    ax3.set_title(r"Two-Deck Null-Mode Collapse ($N=320$)", fontsize=9.7)
    ax3.grid(True, axis="y", ls=":", alpha=0.24)
    ax3.legend(loc="upper left", fontsize=7.0, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax3, "(c)", x=-0.16)

    save_fig(fig, "fig5_crossover_scaling_and_nullmode_structure")


# ============================================================================
# Figure 6: Ghost-Buoyancy Force Anatomy & O(eps^4) Meridional Decay
# ============================================================================
def make_fig6():
    fd_val = read_csv(ROOT / "work/results/acceleration_sensitivity_20261123/gate_h1_fd_fold_validation.csv")
    trad_s1 = read_csv(ROOT / "work/results/acceleration_sensitivity_20261123/traditional_fold_sensitivities.csv")
    cons_s2 = read_csv(ROOT / "work/results/acceleration_sensitivity_20261123/consistent_fold_band_sensitivities.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4))
    fig.subplots_adjust(wspace=0.26)

    f1 = next(r for r in trad_s1 if int(r["N"]) == 200 and r["label"] == "Fold1_primary")
    f2 = next(r for r in trad_s1 if int(r["N"]) == 200 and r["label"] == "Fold2_secondary")
    ch_keys = ["d_eta_cf", "d_eta_cor_r", "d_eta_curv_r", "d_eta_adv_r", "d_eta_cor_t", "d_eta_adv_t"]
    ch_lbls = [r"$\eta_{\mathrm{cf}}$", r"$\eta_{\mathrm{cor},r}$", r"$\eta_{\mathrm{curv},r}$",
               r"$\eta_{\mathrm{adv},r}$", r"$\eta_{\mathrm{cor},\theta}$", r"$\eta_{\mathrm{adv},\theta}$"]

    x = np.arange(len(ch_keys))
    w = 0.34
    ax1.axhline(0.0, color="0.25", lw=0.8)
    ax1.bar(x - 0.5 * w, [1e2 * f1[k] for k in ch_keys], width=w, color=COL["trad"], alpha=0.88,
            label=r"Fold 1 ($T_{w,c1}=1.04802$)")
    ax1.bar(x + 0.5 * w, [1e2 * f2[k] for k in ch_keys], width=w, color=COL["lm_chap"], alpha=0.85,
            label=r"Fold 2 ($T_{w,c2}=1.03014$)")
    ax1.axvspan(0.55, 2.45, color=COL["cons"], alpha=0.09)
    ax1.text(1.5, 8.95, "Missing Coriolis+curvature\n(95.2% of ghost-buoyancy fix)",
             ha="center", fontsize=7.3, color=COL["cons"])
    ax1.set_xticks(x)
    ax1.set_xticklabels(ch_lbls, fontsize=9.3)
    ax1.set_ylim(-5.8, 10.7)
    ax1.set_ylabel(r"Fold sensitivity $10^2 \times \partial T_{w,c}/\partial \eta_j$")
    ax1.set_title(r"Anatomy of $\mathrm{Ro}=-1$ Ghost-Buoyancy Artifact", fontsize=9.9)
    ax1.grid(True, axis="y", ls=":", alpha=0.24)
    ax1.legend(loc="lower right", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax1, "(a)")

    axins = ax1.inset_axes([0.59, 0.54, 0.36, 0.38])
    adj_all = np.array([abs(r["adjoint_dTw_deta"]) for r in fd_val])
    fd_all = np.array([abs(r["centered_fd_dTw_deta"]) for r in fd_val])
    axins.loglog([1e-5, 2.0], [1e-5, 2.0], "k-", lw=0.9, alpha=0.6)
    axins.loglog(fd_all, adj_all, "o", color=COL["cons"], ms=3.4, alpha=0.8)
    axins.set_xlim(1e-5, 2.0)
    axins.set_ylim(1e-5, 2.0)
    axins.set_title("Adjoint vs FD (36 tests)", fontsize=6.8)
    axins.set_xlabel("|FD|", fontsize=6.5, labelpad=1)
    axins.set_ylabel("|Adjoint|", fontsize=6.5, labelpad=1)
    axins.tick_params(labelsize=6.1)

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
        ax2.loglog(eps_s, [abs(r[key]) for r in s200], marker=mk, color=col, ls=ls, ms=5.0, label=lbl)

    e_fit = np.array([0.028, 0.35])
    ax2.loglog(e_fit, 0.018 * (e_fit ** 4), ":", color=COL["lm0"], lw=1.1)
    ax2.text(0.028, 7.5e-7, r"$\propto \epsilon^4$ (meridional inertia decouples)", fontsize=7.8, color=COL["lm0"],
             bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.84))
    ax2.set_xlim(0.024, 0.60)
    ax2.set_ylim(1.5e-9, 4.0)
    ax2.set_xticks([0.03, 0.05, 0.1, 0.2, 0.4])
    ax2.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax2.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax2.set_xlabel(r"Suction magnitude $\epsilon = -H_{\infty,c}$ ($\mathrm{Ro} \in [-0.70, -0.48]$)")
    ax2.set_ylabel(r"Sensitivity magnitude $|\partial T_{w,c}/\partial \eta_j|$")
    ax2.set_title(r"$\mathcal{O}(\epsilon^4)$ Decoupling of Radial Advection", fontsize=9.9)
    ax2.grid(True, which="both", ls=":", alpha=0.24)
    ax2.legend(loc="lower right", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax2, "(b)")

    save_fig(fig, "fig6_six_channel_adjoint_sensitivities")


# ============================================================================
# Figure 7: Similarity-Subspace Temporal Spectra (Lopez vs Blackburn) & Homotopy
# ============================================================================
def make_fig7():
    sp_trad = read_csv(ROOT / "work/results/three_additions_physics_20261126/temporal_spectrum_traditional_ro_m1_N160.csv")
    sp_cons = read_csv(ROOT / "work/results/three_additions_physics_20261126/temporal_spectrum_consistent_ro_m060_N200.csv")
    tr_cons = read_csv(ROOT / "work/results/three_additions_physics_20261126/tracked_fold_mode_consistent_ro_m060.csv")
    m1_p = read_csv(ROOT / "work/results/acceleration_sensitivity_20261123/homotopy_ro_m1_paths.csv")
    tw2_c = read_csv(ROOT / "work/results/acceleration_sensitivity_20261123/homotopy_zero_density_crossings.csv")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.9, 4.2))
    fig.subplots_adjust(wspace=0.29)

    # Panel (a): Traditional Ro=-1 S-curve double instability (0 -> 1 -> 2 unstable modes!)
    s0 = [r for r in sp_trad if int(r["unstable_count"]) == 0]
    s1 = [r for r in sp_trad if int(r["unstable_count"]) == 1]
    s2 = [r for r in sp_trad if int(r["unstable_count"]) == 2]

    ax1.plot([r["Tw"] for r in s0], [r["Winf"] for r in s0], "-", color=COL["lm0"], lw=2.2,
             label="Lower branch (0 unstable, stable)")
    ax1.plot([r["Tw"] for r in s1], [r["Winf"] for r in s1], "--", color=COL["lm_chap"], lw=2.1,
             label="Middle branch (1 unstable mode)")
    ax1.plot([r["Tw"] for r in s2], [r["Winf"] for r in s2], "-.", color=COL["trad"], lw=2.2,
             label="Upper branch (2 unstable modes!)")
    ax1.scatter([1.04802173, 1.03014466], [-0.5327615, -0.1133015], color="k", s=28, zorder=6)
    ax1.annotate("Fold 1: $\\lambda_1: - \\to +$", xy=(1.04802, -0.533), xytext=(1.016, -0.62),
                 fontsize=7.3, arrowprops=dict(arrowstyle="->", lw=0.75))
    ax1.annotate("Fold 2: $\\lambda_2: - \\to +$\n(NOT restabilized!)", xy=(1.03014, -0.113), xytext=(1.012, -0.25),
                 fontsize=7.3, color=COL["trad"], arrowprops=dict(arrowstyle="->", lw=0.75, color=COL["trad"]))
    ax1.set_xlim(0.998, 1.054)
    ax1.set_ylim(-0.91, -0.04)
    ax1.set_xlabel(r"Wall temperature $T_w$")
    ax1.set_ylabel(r"Suction flux $W_\infty = H_\infty$")
    ax1.set_title(r"Traditional $\mathrm{Ro}=-1$: Double Instability", fontsize=9.6)
    ax1.grid(True, ls=":", alpha=0.24)
    ax1.legend(loc="lower left", fontsize=6.9, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax1, "(a)", x=-0.16)

    # Panel (b): Consistent Ro=-0.60 Temporal Eigenvalue Crossing: Lopez (2013) vs Blackburn (2021)
    ax2.axhline(0.0, color="0.25", lw=0.95, ls=":")
    ax2.axvline(-0.1850831, color=COL["accent"], lw=1.0, ls=":")

    # Tracked Blackburn discrete mode across both stable & unstable sides + N=200 post-fold Lopez & Blackburn
    pre_blk = [r for r in tr_cons if r["Winf"] <= -0.185]
    post200 = [r for r in sp_cons if int(r["lopez_unstable"]) == 1]
    ax2.plot([r["Winf"] for r in post200], [1e3 * r["lopez_real"] for r in post200],
             "o--", color=COL["trad"], ms=3.5, lw=1.75, label="Lopez (2013) $\\mathcal{M}_\\rho=1$ ($N=200$)")
    ax2.plot([r["Winf"] for r in pre_blk] + [r["Winf"] for r in post200],
             [1e3 * r["lambda_blackburn"] for r in pre_blk] + [1e3 * r["blackburn_real"] for r in post200],
             "s-", color=COL["cons"], ms=3.2, lw=1.9, markevery=2,
             label="Blackburn (2021) $\\mathcal{M}_\\rho=\\chi(T)$ ($N=200$)")

    ax2.scatter([-0.1850831], [0.0], color=COL["accent"], marker="*", s=75, zorder=7)
    ax2.annotate("Identical fold\n$T_{w,c}=1.82086$", xy=(-0.1851, 0.0), xytext=(-0.216, 6.8),
                 fontsize=7.2, color=COL["accent"], arrowprops=dict(arrowstyle="->", lw=0.75, color=COL["accent"]))
    ax2.text(-0.152, 2.3, "Thermal heat capacity\nmoderates $\\lambda_1$ by $28\\%$", fontsize=7.0, color=COL["cons"])

    ax2.set_xlim(-0.218, -0.050)
    ax2.set_ylim(-5.6, 11.4)
    ax2.set_xlabel(r"Suction flux $W_\infty$ along $\mathrm{Ro}=-0.60$ branch")
    ax2.set_ylabel(r"Similarity growth rate $10^3 \times \mathrm{Re}(\lambda_1)$")
    ax2.set_title("Lopez (2013) vs Blackburn (2021) Dynamics", fontsize=9.6)
    ax2.grid(True, ls=":", alpha=0.24)
    ax2.legend(loc="lower right", fontsize=6.7, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax2, "(b)", x=-0.16)

    # Panel (c): Global Homotopy (1-s)^-1 Escape across Tw = 2.0 at Ro = -1
    for pname, col, ls, lbl in [
        ("Ro_-1_Fold1_uniform", COL["trad"], "-", r"Fold 1: $(1,s,s,s,s,s)$"),
        ("Ro_-1_Fold2_uniform", COL["lm_chap"], "--", r"Fold 2: $(1,s,s,s,s,s)$"),
        ("Ro_-1_Fold1_rotational", COL["cons"], "-.", r"Fold 1: $(1,s,s,0,0,0)$"),
    ]:
        sub = [r for r in m1_p if int(r["N"]) == 200 and r["path"] == pname]
        ax3.plot([r["s"] for r in sub], [r["Tw"] for r in sub], color=col, lw=1.85, ls=ls, label=lbl)

    ax3.axhline(2.0, color="0.3", lw=1.0, ls=":")
    ax3.fill_between([0.0, 1.02], 2.0, 2.35, color="0.85", alpha=0.45)
    ax3.text(0.05, 2.06, r"Unphysical $\chi_w < 0$ ($T_w > 2$)", fontsize=7.5, color="0.3")
    for r in [x for x in tw2_c if int(x["N"]) == 200]:
        ax3.scatter([r["s_at_Tw2"]], [2.0], color="k", s=24, zorder=6)
    ax3.set_xlim(0.0, 1.01)
    ax3.set_ylim(1.0, 2.30)
    ax3.set_xlabel(r"Covariance restoration parameter $s \in [0, 1]$")
    ax3.set_ylabel(r"Fold wall temperature $T_{w,c}(s)$")
    ax3.set_title(r"$\mathrm{Ro}=-1$ Homotopy Escape ($\propto (1-s)^{-1}$)", fontsize=9.6)
    ax3.grid(True, ls=":", alpha=0.24)
    ax3.legend(loc="upper left", bbox_to_anchor=(0.02, 0.78), fontsize=7.0, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax3, "(c)", x=-0.16)

    save_fig(fig, "fig7_global_homotopy_escape_and_nucleation")


# ============================================================================
# Figure 8: Physical Aspect-Ratio, Shroud-Gap & Gravity Realizability Window (Cut 3)
# ============================================================================
def make_fig8():
    rad_csv = read_csv(ROOT / "work/results/fold_radial_transversality_20260909/fold_radial_transversality.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4))
    fig.subplots_adjust(wspace=0.26)

    # Panel (a): Outer layer thickening delta_outer/ell = 1/eps causing radial diffusion promotion
    r320 = sorted([r for r in rad_csv if int(r["N"]) == 320 and r["epsilon"] >= 0.01], key=lambda x: x["epsilon"])
    eps_r = np.array([r["epsilon"] for r in r320])
    ax1.loglog(eps_r, [abs(r["crr_by_ctw"]) for r in r320], "o-", color=COL["cons"], ms=5.4, lw=1.9,
               label=r"Radial Laplace diffusion $|\widehat{c}_{rr}| \propto \delta_{\mathrm{outer}}/\ell \sim \epsilon^{-1}$")
    ax1.loglog(eps_r, [abs(r["crr_T_by_ctw"]) for r in r320], "^--", color=COL["lm_chap"], ms=4.6, lw=1.4,
               label=r"Thermal diffusion component $|\widehat{c}_{rr}^{(T)}|$")
    ax1.loglog(eps_r, [abs(r["cr_by_ctw"]) for r in r320], "s-", color=COL["lm0"], ms=5.4, lw=1.9,
               label=r"Radial advection drift $|\widehat{c}_r| \propto \epsilon^{+1}$")

    eref = np.array([0.008, 0.12])
    ax1.loglog(eref, 4.91 * (eref ** -1.0), ":", color="0.3", lw=1.0)
    ax1.text(0.015, 420.0, r"$\propto \epsilon^{-1}$", fontsize=8.4, color="0.25")
    ax1.loglog(eref, 0.25 * (eref ** 1.0), ":", color="0.3", lw=1.0)
    ax1.text(0.032, 0.0042, r"$\propto \epsilon^{+1}$", fontsize=8.4, color="0.25")

    ax1.set_xlim(0.007, 0.14)
    ax1.set_ylim(1.0e-3, 1.5e3)
    ax1.set_xlabel(r"Suction-shutdown parameter $\epsilon = \ell / \delta_{\mathrm{outer}}$")
    ax1.set_ylabel(r"Radial operator magnitude")
    ax1.set_title(r"Aspect-Ratio Breakdown: $\partial_{rr} \sim \partial_{zz}$ at $\delta_{\mathrm{outer}} \sim R$", fontsize=9.7)
    ax1.grid(True, which="both", ls=":", alpha=0.24)
    ax1.legend(loc="center right", fontsize=7.0, frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.8")
    panel_tag(ax1, "(a)")

    # Panel (b): Clean 3-Scale Physical Realizability Window (Pi_R, Pi_H, Gravity G_eps)
    r_over_ell = np.logspace(1.3, 4.3, 300)
    eps_p1 = 1.0 / r_over_ell
    eps_p5 = 5.0 / r_over_ell
    eps_p02 = 0.2 / r_over_ell

    ax2.fill_between(r_over_ell, eps_p5, 1.2, color=COL["lm0"], alpha=0.11,
                     label=r"1D self-similar BEK valid ($\Pi_R = \epsilon\sqrt{\mathrm{Re}_R} \gg 1$)")
    ax2.fill_between(r_over_ell, eps_p02, eps_p5, color=COL["lm_chap"], alpha=0.13,
                     label=r"Aspect-ratio $z/R \sim 1$ crossover ($\delta_{\mathrm{outer}} \sim R$)")
    ax2.fill_between(r_over_ell, 1e-4, eps_p02, color=COL["trad"], alpha=0.09,
                     label=r"Finite-disk elliptic core ($\Pi_R \lesssim 0.2$)")

    ax2.loglog(r_over_ell, eps_p1, color="k", lw=2.0, label=r"Radial breakdown $\Pi_R = R/\delta_{\mathrm{outer}} = 1$")
    ax2.axhline(0.02, color=COL["cons"], lw=1.3, ls="--",
                label=r"Example shroud confinement $\Pi_H = \epsilon H_c/\ell = 1$ ($H_c=50\ell$)")
    ax2.axhline(0.008, color=COL["accent"], lw=1.2, ls="-.",
                label=r"Axial gravity threshold $\epsilon \sim (g\beta^*\Delta T^*/\Omega^{*2}\ell)^{1/3}$")

    ax2.axvline(500.0, color="0.35", lw=1.0, ls=":")
    ax2.text(550.0, 0.18, r"Laminar disk $R/\ell \approx 500$" + "\n" + r"($\mathrm{Re}_R \approx 2.5\times 10^5$)",
             fontsize=7.3, color="0.22")

    ax2.set_xlim(20.0, 2.0e4)
    ax2.set_ylim(8e-4, 1.1)
    ax2.set_xlabel(r"Dimensionless disk radius $R/\ell = \sqrt{\mathrm{Re}_R}$")
    ax2.set_ylabel(r"Dimensionless suction $\epsilon = |W_\infty|/|\mathrm{Ro}| = \ell/\delta_{\mathrm{outer}}$")
    ax2.set_title("Physical Realizability Window on a Finite Disk", fontsize=9.8)
    ax2.grid(True, which="both", ls=":", alpha=0.22)
    ax2.legend(loc="lower left", fontsize=6.7, frameon=True, facecolor="white", framealpha=0.93, edgecolor="0.8")
    panel_tag(ax2, "(b)")

    save_fig(fig, "fig8_finite_disk_realizability_and_spectral_scaling")


def main():
    print("Generating fluid-physics-first 8 publication figures (2026-11-26)...")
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
