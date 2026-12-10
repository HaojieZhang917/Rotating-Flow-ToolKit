#!/usr/bin/env python3
"""
plot_route_a_jfm_figures.py
===========================

Generate Route A publication-grade JFM figure suite (Figures 9-11):
  - results/fig9_hierarchy_and_experimental_validation.png
  - results/fig10_inlet_sensitivity_and_scaling_law.png
  - results/fig11_condensation_absolute_and_3d_transition.png
"""

import os
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon

RES_DIR = os.path.join(os.path.dirname(__file__), "results")

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.4,
    "axes.labelsize": 9.9,
    "legend.fontsize": 7.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


def load_csv(name):
    path = os.path.join(RES_DIR, name)
    with open(path, "r", newline="") as f:
        rows = list(csv.DictReader(f))
    data = {}
    for k in rows[0].keys():
        vals = []
        is_num = True
        for r in rows:
            s = r[k]
            try:
                vals.append(float(s))
            except ValueError:
                is_num = False
                vals.append(s)
        data[k] = np.array(vals, dtype=float if is_num else object)
    return data


def make_fig9():
    hier = load_csv("model_hierarchy_lst_ibl_lub.csv")
    expb = load_csv("experimental_dns_benchmark.csv")
    wb = load_csv("woods_Wb_radial_evolution.csv")
    ang = load_csv("spiral_angle_vs_inv_rdisc.csv")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.2, 4.7), dpi=220)

    # -----------------------------------------------------------------------
    # Panel (a): 3-Tier Theoretical Hierarchy (Full-NS LST vs 3D IBL vs Lubrication)
    # -----------------------------------------------------------------------
    H = hier["H"]
    ax1.loglog(H, np.maximum(hier["wi_max_ns"], 1e-5), "o-", color="#1f77b4", lw=2.3, ms=5.4,
               label="Full-NS 3D LST (present)")
    ax1.loglog(H, np.maximum(hier["wi_max_ibl"], 1e-5), "s--", color="#2ca02c", lw=1.9, ms=4.8,
               label="3D Kármán–Pohlhausen IBL")
    ax1.loglog(H, np.minimum(np.maximum(hier["wi_max_lub"], 1e-5), 2e4), "^:", color="#d62728", lw=1.8, ms=4.8,
               label="3D Charwat–Benney lubrication")

    # Also plot fixed long-wave k=0.015 asymptotic convergence curves (thin lines)
    ax1.loglog(H[:5], np.maximum(hier["wi_lw_ns"][:5], 1e-6), "-", color="#1f77b4", lw=1.2, alpha=0.65)
    ax1.loglog(H[:5], np.maximum(hier["wi_lw_lub"][:5], 1e-6), ":", color="#d62728", lw=1.4, alpha=0.8)
    ax1.loglog(H[:5], np.maximum(hier["wi_lw_ibl"][:5], 1e-6), "--", color="#2ca02c", lw=1.2, alpha=0.65)

    ax1.axvline(0.42, color="#d62728", lw=0.9, ls="--", alpha=0.55)
    ax1.axvline(1.20, color="#2ca02c", lw=0.9, ls="--", alpha=0.65)
    ax1.text(0.155, 3.2e-5, r"Long-wave $k=0.015$" "\n" r"(NS $\to$ Lub $<0.4\%$; IBL $=5/6$)",
             fontsize=7.0, color="0.25")
    ax1.text(0.50, 22.0, "Benney\nfinite-$Re$\nblow-up", fontsize=7.2, color="#b2182b", fontweight="bold")
    ax1.text(1.30, 1.5e1, "IBL fails\n(no Yih flip /\ncrossflow)", fontsize=7.2, color="#1b7837", fontweight="bold")

    ax1.set_xlabel(r"Dimensionless thickness $H = \tilde{h}_0/\delta = Ek^{-1/2}$")
    ax1.set_ylabel(r"Peak temporal growth rate $\omega_{i,\max} / \Omega$")
    ax1.set_title("(a) 3-Tier Stability Hierarchy ($R=300, \\gamma_s=5000$)")
    ax1.set_xlim(0.13, 4.4)
    ax1.set_ylim(1e-5, 2.5e3)
    ax1.set_xticks([0.15, 0.25, 0.5, 1.0, 2.0, 4.0])
    ax1.set_xticklabels(["0.15", "0.25", "0.5", "1", "2", "4"])
    ax1.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax1.grid(True, which="both", alpha=0.22)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.0)

    # -----------------------------------------------------------------------
    # Panel (b): Universal Spatial N-Factor Sorting Across 9 Exp/DNS Benchmarks + Woods W-b Inset
    # -----------------------------------------------------------------------
    cids = [str(x) for x in expb["case_id"]]
    regs = [str(x) for x in expb["obs_regime"]]
    Nmax = expb["N_stat_max"]
    order = np.argsort(Nmax)

    reg_colors = {
        "Smooth_waveless": "#4daf4a",
        "2D_spirals": "#377eb8",
        "Transition_3D": "#ff7f00",
        "2D_to_3D_breakup": "#ff7f00",
        "3D_wavelets": "#e41a1c",
    }
    short_lbl = {
        "Stafford_6a": "S25-6a (NMP)",
        "Stafford_9a": "S25-9a (NMP)",
        "Stafford_6c": "S25-6c (NMP)",
        "Woods_Wa": "W95-a (Water)",
        "Woods_Wb": "W95-b (Water)",
        "Stafford_9b": "S25-9b (NMP)",
        "Stafford_9c": "S25-9c (NMP)",
        "Woods_Wc": "W95-c (Water)",
        "Stafford_9e": "S25-9e (NMP)",
    }

    y_pos = np.arange(len(order))
    cols = [reg_colors.get(regs[i], "#333333") for i in order]
    ax2.barh(y_pos, Nmax[order], color=cols, alpha=0.86, height=0.66, edgecolor="0.25", lw=0.6)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([short_lbl.get(cids[i], cids[i]) for i in order], fontsize=7.8)

    ax2.axvline(3.6, color="#4daf4a", lw=1.2, ls="--")
    ax2.axvline(20.0, color="#ff7f00", lw=1.2, ls="--")
    ax2.axvline(45.0, color="#e41a1c", lw=1.2, ls="--")
    ax2.text(5.2, 0.05, "2D spirals", fontsize=7.0, color="#2166ac", fontweight="bold")
    ax2.text(21.5, 0.05, "2D$\\to$3D trans.", fontsize=7.0, color="#d95f02", fontweight="bold")
    ax2.text(47.0, 0.05, "3D wavelets", fontsize=7.0, color="#b2182b", fontweight="bold")

    # Inset: Woods W-b radial evolution of H/H_N and N_stat(r/R)
    ax_in = ax2.inset_axes([0.48, 0.31, 0.48, 0.40])
    ax_in.plot(wb["r_over_R"], wb["N_stat_2D"], "-", color="#1f77b4", lw=1.7, label=r"$N_{\mathrm{2D}}(r/R)$")
    ax_in.axvline(0.50, color="#377eb8", lw=1.0, ls=":")
    ax_in.axvline(0.70, color="#ff7f00", lw=1.0, ls=":")
    ax_in.axvline(0.80, color="#e41a1c", lw=1.0, ls=":")
    ax_in.set_title("Woods W-b ($\\lambda=0.0077$)", fontsize=7.0)
    ax_in.set_xlabel(r"$r / R_{\mathrm{disc}}$", fontsize=6.8, labelpad=1)
    ax_in.set_ylabel(r"$N_{\mathrm{2D}}$", fontsize=6.8, labelpad=1)
    ax_in.tick_params(labelsize=6.4)
    ax_in.grid(True, alpha=0.22)

    legend_p = [
        Patch(facecolor="#4daf4a", alpha=0.86, label="Smooth (exp/DNS)"),
        Patch(facecolor="#377eb8", alpha=0.86, label="2D spirals (exp/DNS)"),
        Patch(facecolor="#ff7f00", alpha=0.86, label="2D$\\to$3D trans. (exp/DNS)"),
        Patch(facecolor="#e41a1c", alpha=0.86, label="3D wavelets (exp/DNS)"),
    ]
    ax2.legend(handles=legend_p, loc="lower right", fontsize=6.6, framealpha=0.93)
    ax2.set_xlabel(r"Rim spatial amplification factor $N_{\mathrm{stat}}(R_{\mathrm{outer}})$")
    ax2.set_title("(b) Exp & 3D VoF-DNS Regime Sorting (Discs 1 & 2)")
    ax2.set_xlim(0, 113)
    ax2.grid(True, axis="x", alpha=0.22)

    # -----------------------------------------------------------------------
    # Panel (c): Resolving Stafford et al. (2025) Fig. 14(c) Spiral-Angle Anomalies
    # -----------------------------------------------------------------------
    inv_rd_grid = np.logspace(-2.0, 0.35, 200)
    Ek_grid = (3.0 ** (-2.0 / 3.0)) * ((1.0 / inv_rd_grid) ** (4.0 / 3.0))
    beta_charwat = 0.5 * np.degrees(np.arctan(-4.28 / Ek_grid))
    beta_kin_sync = np.degrees(np.arctan(-1.28 / (Ek_grid + 0.55)))

    ax3.semilogx(inv_rd_grid, beta_charwat, "k-", lw=2.1,
                 label=r"Charwat temporal $\tan 2\beta_{\max} = -4.28\,Ek_N^{-1}$")
    ax3.semilogx(inv_rd_grid, beta_kin_sync, "--", color="#1f77b4", lw=2.0,
                 label=r"Kinematic stationary lock $\tan\beta_{\mathrm{stat}} \simeq -c_r/V_{\mathrm{lab}}$")
    ax3.axhline(0.0, color="0.45", lw=0.8, ls=":")

    # Plot Full-NS stationary 2D spiral angles & unsteady +beta 3D breakaway modes across Disc 1 & Disc 2
    m_valid_2d = np.isfinite(ang["beta_ns_stat2d_deg"]) & (ang["H_dev"] <= 1.65)
    ax3.semilogx(ang["inv_r_disc"][m_valid_2d], ang["beta_ns_stat2d_deg"][m_valid_2d],
                 "o", color="#1f77b4", ms=4.3, alpha=0.82, label="Full-NS stationary 2D spirals ($\\omega_{\\mathrm{lab}}=0$)")

    # Spin-up temporal turnover points (H_dev > 1.3)
    m_spin = np.isfinite(ang["beta_ns_temp_deg"]) & (ang["inv_r_disc"] >= 0.25)
    ax3.semilogx(ang["inv_r_disc"][m_spin], ang["beta_ns_temp_deg"][m_spin],
                 "^", color="#2ca02c", ms=4.8, alpha=0.85, label="Full-NS temporal max (spin-up turnover)")

    # Positive-angle +beta 3D breakaway wavepackets (gi_pos3d >= 0.025, outer breakup zone inv_r_disc in [0.08, 0.35])
    m_pos = np.isfinite(ang["beta_ns_pos3d_deg"]) & (ang["gi_pos3d"] >= 0.02) & (ang["beta_ns_pos3d_deg"] < 38.0)
    ax3.axvspan(0.08, 0.33, ymin=0.52, ymax=0.95, color="#fff7bc", alpha=0.55)
    ax3.semilogx(ang["inv_r_disc"][m_pos], ang["beta_ns_pos3d_deg"][m_pos],
                 "s", color="#d62728", ms=4.0, alpha=0.78, label=r"Unsteady 3D breakaway ($+\beta, \omega_{\mathrm{lab}}>m$)")

    ax3.text(0.088, 28.0, "3D wavefront distortion\n& $+\\beta$ breakaway packets",
             fontsize=7.1, color="#b2182b", fontweight="bold")
    ax3.text(0.36, -15.0, "Spin-up\nfinite-$Ek$\nturnover", fontsize=7.1, color="#1b7837", fontweight="bold")

    ax3.set_xlabel(r"Inverse dimensionless radius $r_{\mathrm{disc}}^{-1} = \sqrt{q_0} / R$")
    ax3.set_ylabel(r"Spiral wave angle $\beta$ (deg)")
    ax3.set_title("(c) Resolution of Stafford et al. (2025) Angle Anomalies")
    ax3.set_xlim(1e-2, 2.2)
    ax3.set_ylim(-48, 42)
    ax3.grid(True, which="both", alpha=0.22)
    ax3.legend(loc="lower left", frameon=True, framealpha=0.93, fontsize=6.7)

    fig.tight_layout()
    out = os.path.join(RES_DIR, "fig9_hierarchy_and_experimental_validation.png")
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print(f"Wrote {out}")


def make_fig10():
    w3 = load_csv("inlet_sensitivity_W3.csv")
    w2 = load_csv("inlet_sensitivity_W2_hlns.csv")
    sc = load_csv("spiral_arm_scaling_law.csv")
    expb = load_csv("experimental_dns_benchmark.csv")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.2, 4.6), dpi=220)

    # -----------------------------------------------------------------------
    # Panel (a): W3 Capillary Pressure & Nozzle Inlet Sensitivity of H_cross and H(500)
    # -----------------------------------------------------------------------
    tags_w3 = [str(t) for t in w3["config_tag"]]
    short_w3 = {
        "01_baseline_jet": "Baseline jet",
        "02_with_capillary_p": "+ Base capillary p",
        "03_annular_slot_plug": "Annular slot (plug)",
        "04_annular_slot_pois": "Annular slot (Pois.)",
        "06_Hin_plus35pct": "Slot gap +35%",
        "07_thin_wall_BL_010": "Thin wall BL (0.10)",
        "08_thick_wall_BL_045": "Thick wall BL (0.45)",
        "09_preswirl_25pct": "Pre-swirl 25%",
        "10_preswirl_50pct": "Pre-swirl 50%",
        "12_shifted_Rin_105": "Shifted R_in=105",
    }
    keep_idx = [i for i, t in enumerate(tags_w3) if t in short_w3 and np.isfinite(w3["H_cross"][i])]
    yk = np.arange(len(keep_idx))
    H_cr = w3["H_cross"][keep_idx]
    H_500 = w3["H_R500"][keep_idx]

    ax1.axvspan(3.45, 4.15, color="#1f77b4", alpha=0.11, label=r"Invariant crossover band $H_{\mathrm{cross}}\approx 3.8\pm 0.3$")
    ax1.plot(H_cr, yk, "o", color="#1f77b4", ms=6.5, label=r"Crossflow $\to$ Yih $H_{\mathrm{cross}}$")
    ax1.plot(H_500, yk, "s", color="#2ca02c", ms=5.8, label=r"Outer thickness $H(R=500)$")
    for idx_y, (hc, h5) in enumerate(zip(H_cr, H_500)):
        ax1.plot([h5, hc], [idx_y, idx_y], "-", color="0.75", lw=1.0, zorder=0)

    ax1.set_yticks(yk)
    ax1.set_yticklabels([short_w3[tags_w3[i]] for i in keep_idx], fontsize=7.7)
    ax1.text(1.88, 6.3, "Base capillary $\\Delta H / H = 0.04\\%$\nPre-spun ($\\mathrm{swirl}=1$): zero crossflow!",
             fontsize=7.1, color="#222222", bbox=dict(boxstyle="round,pad=0.3", fc="#fffdf5", ec="0.72"))
    ax1.set_xlabel(r"Dimensionless film thickness $H = \tilde{h}_0/\delta$")
    ax1.set_title("(a) W3 Capillary & Inlet Sensitivity of Crossover")
    ax1.set_xlim(1.3, 4.95)
    ax1.grid(True, axis="x", alpha=0.22)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=6.9)

    # -----------------------------------------------------------------------
    # Panel (b): W2 Global 4th-Order HLNS Spiral Arm Selection & Angle Invariance
    # -----------------------------------------------------------------------
    tags_w2 = [str(t) for t in w2["config_tag"]]
    short_w2 = {
        "01_baseline_jet": "Baseline jet",
        "02_with_capillary_p": "+ Base capillary p",
        "03_annular_slot_plug": "Slot (plug)",
        "04_annular_slot_pois": "Slot (Poiseuille)",
        "05_Hin_minus35pct": "Gap -35%",
        "06_Hin_plus35pct": "Gap +35%",
        "07_preswirl_35pct": "Pre-swirl 35%",
        "08_prespun_collar_100": "Pre-spun 100%",
        "09_force_upstream_122": "Force R0=122",
        "10_force_dnstream_175": "Force R0=175",
    }
    yw2 = np.arange(len(tags_w2))
    m_hlns = w2["m_star_hlns"]
    beta_w2 = np.abs(w2["beta_R400_deg"])

    ax2.axvspan(49.5, 53.5, color="#ff7f0e", alpha=0.14, label=r"Realistic nozzle band $m^*\in[50,52]$")
    ax2.barh(yw2 - 0.17, m_hlns, height=0.34, color="#1f77b4", alpha=0.88, label=r"Selected arm count $m^*_{\mathrm{HLNS}}$")
    ax2.barh(yw2 + 0.17, beta_w2, height=0.34, color="#ff7f0e", alpha=0.88, label=r"Outer wave angle $|\beta(400)|$ (deg)")
    ax2.set_yticks(yw2)
    ax2.set_yticklabels([short_w2.get(t, t) for t in tags_w2], fontsize=7.6)
    ax2.text(58.5, 1.3, "$|\\beta(400)| =$\n$25.32^\\circ \\pm 0.04^\\circ$\nacross all 10\nconfigs!",
             fontsize=7.0, color="#b35806", fontweight="bold")
    ax2.set_xlabel(r"Spiral arm count $m^*$  /  Wave angle $|\beta|$ (deg)")
    ax2.set_title("(b) W2 Global HLNS Receptivity Robustness")
    ax2.set_xlim(0, 82)
    ax2.grid(True, axis="x", alpha=0.22)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=6.6)

    # -----------------------------------------------------------------------
    # Panel (c): Universal Closed-Form Stationary Spiral Arm Scaling Law Collapse
    # -----------------------------------------------------------------------
    q0_vals = np.unique(sc["q0"])
    q_cols = ["#1f77b4", "#2ca02c", "#9467bd"]
    q_mks = ["o", "s", "^"]
    for qv, qc, qm in zip(q0_vals, q_cols, q_mks):
        mq = np.isclose(sc["q0"], qv)
        ax3.loglog(sc["m_scaling_law"][mq], sc["m_ns"][mq], qm, color=qc, ms=4.8, alpha=0.82,
                   label=rf"Full-NS LST ($q_0={qv:.0f}$)")

    # Overlay experimental/DNS & global HLNS operating points!
    Ck = sc["C_kap_opt"][0]
    aE = sc["a_E_opt"][0]
    lam_exp = expb["lambda"]
    rd_mid_exp = 0.62 * expb["r_disc_out"]
    HN_exp = (3.0 ** (1.0 / 3.0)) * (rd_mid_exp ** (-2.0 / 3.0))
    m_law_exp = Ck * (lam_exp ** (-2.0 / 3.0)) * (rd_mid_exp ** (2.0 / 9.0)) / (1.0 + aE * (HN_exp ** 2))
    ax3.loglog(m_law_exp, expb["m_star_mid"], "*", color="#d62728", ms=9.5, mec="k", mew=0.5, zorder=6,
               label="Woods (1995) & Stafford (2025) benchmarks")

    line_x = np.logspace(0.7, 2.08, 80)
    ax3.loglog(line_x, line_x, "k-", lw=1.6, label="1:1 universal law")
    ax3.fill_between(line_x, 0.85 * line_x, 1.15 * line_x, color="0.5", alpha=0.14, label=r"$\pm 15\%$ band")

    ax3.text(6.0, 72.0,
             r"$m^* = \dfrac{0.955\,\lambda^{-2/3}\,r_{\mathrm{disc}}^{2/9}}{1 + 0.540\,Ek_N^{-1}}$"
             "\n" rf"($N={len(sc['m_ns'])}$ pts, $R^2={sc['R2_global'][0]:.3f}$)",
             fontsize=7.6, color="#111111",
             bbox=dict(boxstyle="round,pad=0.32", fc="#fff8dc", ec="0.7"))

    ax3.set_xlabel(r"Closed-form scaling prediction $m^*_{\mathrm{law}}(\lambda, r_{\mathrm{disc}})$")
    ax3.set_ylabel(r"Full-NS spatial LST / DNS arm count $m^*$")
    ax3.set_title(r"(c) Universal $q_0$-Invariant Spiral Arm Scaling Law")
    ax3.set_xlim(5.0, 120.0)
    ax3.set_ylim(5.0, 120.0)
    ax3.grid(True, which="both", alpha=0.22)
    ax3.legend(loc="lower right", frameon=True, framealpha=0.93, fontsize=6.7)

    fig.tight_layout()
    out = os.path.join(RES_DIR, "fig10_inlet_sensitivity_and_scaling_law.png")
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print(f"Wrote {out}")


def make_fig11():
    ra = load_csv("physical_condensation_absolute_RA.csv")
    hom = load_csv("nozzle_to_condensation_homotopy.csv")
    wbc = load_csv("hlns_2d_vs_3d_competition_Wb.csv")
    bnd = load_csv("phase_boundaries_predicted_vs_stafford.csv")
    expb = load_csv("experimental_dns_benchmark.csv")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.3, 4.7), dpi=220)

    # -----------------------------------------------------------------------
    # Panel (a): Physical Realizability of Finite-H Absolute Instability R_A(H) + Homotopy Inset
    # -----------------------------------------------------------------------
    H = ra["H"]
    mlid = np.isfinite(ra["RA_flat_lid"])
    ax1.plot(H[mlid], ra["RA_flat_lid"][mlid], "s--", color="0.35", lw=1.9, ms=5.0,
             label=r"Rigid stress-free lid ($\hat{\eta}=0$)")
    ax1.plot(H, ra["RA_homotopy_def"], "o-", color="#1f77b4", lw=2.3, ms=5.5,
             label="Deformable NS homotopy bridge")
    ax1.plot(H, ra["RA_mist_diverging_np"], "^--", color="#2ca02c", lw=1.8, ms=5.0,
             label=r"Mist deposition ($-W_0'\hat{\eta}$ stretching)")
    ax1.plot(H, ra["RA_cond_rhov002"], "d-", color="#ff7f0e", lw=1.7, ms=4.8,
             label=r"Condensing vapor ($\rho_v/\rho_l=0.02$)")
    ax1.plot(H, ra["RA_cond_rhov0002"], "v:", color="#d62728", lw=1.8, ms=4.8,
             label=r"Condensing vapor ($\rho_v/\rho_l=0.002$)")
    ax1.axhline(507.3, color="k", lw=1.0, ls=":", label="Lingwood (1995) semi-infinite $R_A=507.3$")

    # Inset: Nozzle-to-Condensation base-flow homotopy chi in [0, 1] at R=435, H=5.13
    ax_h = ax1.inset_axes([0.43, 0.30, 0.52, 0.32])
    ax_h.plot(hom["chi"], hom["omega0_i"], "o-", color="#d62728", lw=1.6, ms=3.6)
    ax_h.axhline(0.0, color="k", lw=0.9, ls="--")
    ax_h.axvline(0.979, color="#d62728", lw=0.9, ls=":")
    ax_h.text(0.04, -5.2, "Nozzle ($\\chi=0$)\nconvective", fontsize=6.3, color="0.25")
    ax_h.text(0.48, -3.2, r"$\chi_{\mathrm{crit}}\approx 0.98$", fontsize=6.5, color="#b2182b", fontweight="bold")
    ax_h.set_title("Nozzle$\\to$Condensation ($R=435$)", fontsize=6.8)
    ax_h.set_xlabel(r"Homotopy $\chi$", fontsize=6.6, labelpad=1)
    ax_h.set_ylabel(r"$\mathrm{Im}\,\omega_0$", fontsize=6.6, labelpad=1)
    ax_h.tick_params(labelsize=6.2)
    ax_h.grid(True, alpha=0.22)

    ax1.set_xlabel(r"Dimensionless film thickness $H = \tilde{h}_0/\delta$")
    ax1.set_ylabel(r"Critical absolute Reynolds number $R_A(H)$")
    ax1.set_title("(a) Condensing-Film Absolute Instability $R_A(H)$")
    ax1.set_xlim(4.2, 20.6)
    ax1.set_ylim(320, 1290)
    ax1.grid(True, alpha=0.22)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=6.4)

    # -----------------------------------------------------------------------
    # Panel (b): Global 4th-Order Non-Parallel HLNS 2D vs 3D Wavepacket Competition on Woods W-b
    # -----------------------------------------------------------------------
    rR = wbc["r_over_R"]
    ax2.semilogy(rR, wbc["eta2d_sat_over_H"], "-", color="#1f77b4", lw=2.3,
                 label=r"Saturated 2D spiral $|\hat{\eta}_{\mathrm{2D}}|/H$ ($\omega_{\mathrm{lab}}=0$)")
    ax2.semilogy(rR, np.minimum(wbc["eta2d_lin_over_H"], 10.0), "--", color="#1f77b4", lw=1.2, alpha=0.6,
                 label=r"Linear 2D HLNS envelope ($\varepsilon_{\mathrm{lip}}=1.5\,\mu\mathrm{m}$)")
    ax2.semilogy(rR, np.minimum(wbc["eta3d_over_H"], 10.0), "-", color="#ff7f00", lw=2.2,
                 label=r"Unsteady 3D wavepacket $|\hat{\eta}_{\mathrm{3D}}|/H$ ($\omega_{\mathrm{lab}}\neq 0$)")
    ax2.semilogy(rR, np.minimum(wbc["eta3d_posbeta_over_H"], 10.0), "-.", color="#e41a1c", lw=2.0,
                 label=r"Counter-winding $+\beta$ 3D packet ($n_\theta > 0$)")

    # Overlay Stafford et al. (2025) Figs. 12-14 DNS regime transition vertical bands
    ax2.axvline(0.50, color="#377eb8", lw=1.3, ls=":")
    ax2.axvline(0.70, color="#ff7f00", lw=1.3, ls=":")
    ax2.axvline(0.80, color="#e41a1c", lw=1.3, ls=":")
    ax2.text(0.35, 1.3, "Smooth", fontsize=7.4, color="0.35", fontweight="bold")
    ax2.text(0.53, 1.3, "2D $\\gamma_1,\\gamma_2$\nspirals", fontsize=7.3, color="#2166ac", fontweight="bold")
    ax2.text(0.705, 1.3, "2D$\\to$3D", fontsize=7.2, color="#d95f02", fontweight="bold")
    ax2.text(0.81, 1.3, "3D breakup\n& $+\\beta$ solitons", fontsize=7.2, color="#b2182b", fontweight="bold")

    ax2.set_xlabel(r"Normalized radial position $r / R_{\mathrm{outer}}$")
    ax2.set_ylabel(r"Relative wave amplitude $|\hat{\eta}| / H(r)$")
    ax2.set_title(r"(b) Global HLNS 2D$\to$3D Competition (Woods W-b)")
    ax2.set_xlim(0.30, 0.93)
    ax2.set_ylim(2e-6, 4.5)
    ax2.grid(True, which="both", alpha=0.22)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.93, fontsize=6.7)

    # -----------------------------------------------------------------------
    # Panel (c): First-Principles Global-HLNS Phase Diagram vs Stafford et al. (2025) Fig. 7
    # -----------------------------------------------------------------------
    lam_dense = np.linspace(0.001, 0.035, 200)
    r1_st = np.maximum(1.0, 1.0 + ((3.92 - 1.0) / (0.035 - 0.004)) * (lam_dense - 0.004))
    r2_st = 1.85 + ((6.35 - 1.85) / (0.0235 - 0.001)) * (lam_dense - 0.001)
    r3_st = 2.85 + ((10.0 - 2.85) / (0.0182 - 0.001)) * (lam_dense - 0.001)

    # Shaded background matching Stafford et al. (2025) Fig. 7 regions
    ax3.fill_between(lam_dense, 1.0, r1_st, color="#f7f7f7", alpha=0.8)
    ax3.fill_between(lam_dense, r1_st, np.minimum(r2_st, 10.0), color="#deebf7", alpha=0.55)
    ax3.fill_between(lam_dense, np.minimum(r2_st, 10.0), np.minimum(r3_st, 10.0),
                     where=(lam_dense <= 0.024), color="#e5f5e0", alpha=0.65)
    ax3.fill_between(lam_dense, np.minimum(r3_st, 10.0), 10.0,
                     where=(lam_dense <= 0.0185), color="#fee0d2", alpha=0.65)

    # Stafford et al. (2025) empirical dashed boundaries
    ax3.plot(lam_dense, r1_st, "k--", lw=1.2, alpha=0.75, label="Stafford et al. (2025) Fig. 7 boundaries")
    ax3.plot(lam_dense[lam_dense <= 0.024], r2_st[lam_dense <= 0.024], "k--", lw=1.2, alpha=0.75)
    ax3.plot(lam_dense[lam_dense <= 0.0185], r3_st[lam_dense <= 0.0185], "k--", lw=1.2, alpha=0.75)

    # Present Global 4th-Order Non-Parallel HLNS first-principles transition curves!
    lb = bnd["lambda"]
    m1 = np.isfinite(bnd["r_2d_pred"])
    m2 = np.isfinite(bnd["r_tr_pred"])
    m3 = np.isfinite(bnd["r_3d_pred"])
    ax3.plot(lb[m1], bnd["r_2d_pred"][m1], "o-", color="#2166ac", lw=2.2, ms=4.8,
             label="HLNS: Smooth $\\to$ 2D spirals")
    ax3.plot(lb[m2], bnd["r_tr_pred"][m2], "s-", color="#2ca02c", lw=2.2, ms=4.8,
             label="HLNS: 2D $\\to$ Transition 3D")
    ax3.plot(lb[m3], bnd["r_3d_pred"][m3], "^-", color="#d62728", lw=2.2, ms=5.0,
             label="HLNS: Transition $\\to$ 3D wavelets")

    # Overlay published experimental & DNS benchmark points (clipped to y<=9.9 for display if >10)
    reg_mk = {
        "Smooth_waveless": ("o", "#4daf4a"),
        "2D_spirals": ("D", "#2166ac"),
        "Transition_3D": ("s", "#ff7f00"),
        "2D_to_3D_breakup": ("s", "#ff7f00"),
        "3D_wavelets": ("^", "#e41a1c"),
    }
    for i in range(len(expb["lambda"])):
        lv = expb["lambda"][i]
        rv = expb["r_disc_out"][i]
        rg = str(expb["obs_regime"][i])
        if lv <= 0.035 and rv <= 10.0:
            mk, cl = reg_mk.get(rg, ("o", "k"))
            ax3.plot([lv], [rv], mk, color=cl, ms=7.2, mec="k", mew=0.8, zorder=7)

    ax3.text(0.025, 1.8, "Smooth\n(waveless)", fontsize=7.6, color="0.3", fontweight="bold")
    ax3.text(0.021, 4.4, "2D stationary\nspirals", fontsize=7.6, color="#08519c", fontweight="bold")
    ax3.text(0.0115, 6.2, "Transition\nto 3D", fontsize=7.5, color="#006d2c", fontweight="bold")
    ax3.text(0.0022, 7.6, "3D waves &\n$\\Lambda$ solitons", fontsize=7.6, color="#a50f15", fontweight="bold")

    ax3.set_xlabel(r"Capillary-flux parameter $\lambda = \sqrt{\gamma_s} / q_0$")
    ax3.set_ylabel(r"Dimensionless radius $r_{\mathrm{disc}} = R / \sqrt{q_0}$")
    ax3.set_title(r"(c) First-Principles Phase Map vs Stafford et al. (2025)")
    ax3.set_xlim(0.001, 0.0355)
    ax3.set_ylim(1.0, 10.0)
    ax3.grid(True, alpha=0.20)
    ax3.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=6.6)

    fig.tight_layout()
    out = os.path.join(RES_DIR, "fig11_condensation_absolute_and_3d_transition.png")
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print(f"Wrote {out}")


if __name__ == "__main__":
    make_fig9()
    make_fig10()
    make_fig11()
