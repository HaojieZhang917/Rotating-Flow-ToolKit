#!/usr/bin/env python3
"""
plot_full_study_figures.py
==========================

Generate post-audit publication-grade JFM/PRF figure suite (Figures 5-8):
  - results/fig5_developing_baseflow_and_spray_vs_nozzle.png
  - results/fig6_hlns_validation_and_receptivity.png
  - results/fig7_lab_stationary_2d_spiral_and_resolvent.png
  - results/fig8_energy_budget_and_master_phase_diagram.png
"""

import os
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from matplotlib.patches import Patch

RES_DIR = os.path.join(os.path.dirname(__file__), "results")

plt.rcParams.update({
    "font.size": 9.6,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10.0,
    "legend.fontsize": 7.7,
    "xtick.labelsize": 8.6,
    "ytick.labelsize": 8.6,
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


def make_fig5():
    traj = load_csv("developing_water_trajectories.csv")
    profs = load_csv("developing_vs_vonkarman_profiles.csv")
    comp = load_csv("spray_vs_nozzle_comparison.csv")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.6, 4.4), dpi=220)

    styles = [
        ("W1_spincoat", "#1f77b4", "W1: $Q=5$ mL/s, $\\Omega=150$ rad/s"),
        ("W2_moderate", "#ff7f0e", "W2: $Q=18$ mL/s, $\\Omega=120$ rad/s"),
        ("W3_highQ_jet", "#2ca02c", "W3: $Q=55$ mL/s, $\\Omega=100$ rad/s"),
    ]
    ax1.axhspan(0.65, 2.2, color="#1f77b4", alpha=0.09, label="$E\\sim O(1)$ 3D Coriolis spiral belt")
    for cid, col, lbl in styles:
        m = traj["case_id"] == cid
        R = traj["R"][m]
        H = traj["H"][m]
        Hek = traj["H_ek_eq"][m]
        ax1.semilogy(R, H, "-", color=col, lw=2.1, label=lbl)
        mek = np.isfinite(Hek)
        if np.any(mek):
            ax1.semilogy(R[mek], Hek[mek], "--", color=col, lw=1.2, alpha=0.75)

    ax1.text(345, 0.41, "Dashed: local Ekman\nasymptote $H_{\\mathrm{Ek}}(R)$",
             fontsize=7.7, color="0.3")
    ax1.set_xlabel(r"Dimensionless radius $R = \tilde{r}/\delta$")
    ax1.set_ylabel(r"Film thickness $H(R) = \tilde{h}_0/\delta = E^{-1/2}$")
    ax1.set_title("(a) Continuous-Feed Water Film Trajectories")
    ax1.set_xlim(50, 660)
    ax1.set_ylim(0.35, 11.5)
    ax1.set_yticks([0.5, 1.0, 2.0, 5.0, 10.0])
    ax1.set_yticklabels(["0.5", "1", "2", "5", "10"])
    ax1.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax1.grid(True, which="both", alpha=0.22)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=7.4)

    R_stations = sorted(set(profs["R_station"]))
    R_pick = R_stations[1] if len(R_stations) > 1 else R_stations[0]
    mp = np.isclose(profs["R_station"], R_pick)
    xi = profs["xi"][mp]
    H_p = profs["H"][mp][0]
    ax2.plot(profs["F_dev"][mp], xi, "-", color="#2ca02c", lw=2.2,
             label=r"Nozzle developing $F(\zeta)$ ($W_s = U_s H'$)")
    ax2.plot(profs["G_rot_dev"][mp], xi, "--", color="#2ca02c", lw=1.8,
             label=r"Nozzle developing $G_{\mathrm{rot}}(\zeta)$")
    ax2.plot(profs["F_vk"][mp], xi, "-", color="#d62728", lw=2.0,
             label=r"Normal-flux similarity $F(\zeta)$ ($W_s < 0$)")
    ax2.plot(profs["G_rot_vk"][mp], xi, "--", color="#d62728", lw=1.6,
             label=r"Normal-flux similarity $G_{\mathrm{rot}}(\zeta)$")
    ax2.axvline(0.0, color="0.45", lw=0.8, ls=":")
    ax2.set_xlabel(r"Dimensionless velocity $F = U/R$, $G_{\mathrm{rot}} = V_{\mathrm{rot}}/R$")
    ax2.set_ylabel(r"Normalized height $\zeta / H$")
    ax2.set_title(rf"(b) Nozzle vs Similarity Base Flow ($R={R_pick:.0f},\,H={H_p:.2f}$)")
    ax2.set_ylim(0.0, 1.0)
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.93, fontsize=7.3)

    R_ref = 520.0 if np.any(np.isclose(comp["R"], 520.0)) else comp["R"][0]
    mc = np.isclose(comp["R"], R_ref)
    idx_s = np.argsort(comp["H"][mc])
    Hc = comp["H"][mc][idx_s]
    wi_nf = comp["wi_nozzle_full"][mc][idx_s]
    wi_nl = comp["wi_nozzle_lid"][mc][idx_s]
    wi_sf = comp["wi_spray_full"][mc][idx_s]
    wi_sl = comp["wi_spray_lid"][mc][idx_s]

    ax3.plot(Hc, wi_nf, "o-", color="#2ca02c", lw=2.1, ms=5.8,
             label="Nozzle film (deformable surface)")
    ax3.plot(Hc, np.maximum(wi_nl, -2.5), "s--", color="#2ca02c", lw=1.5, ms=4.8, alpha=0.8,
             label="Nozzle film (flat lid $\\hat{\\eta}=0$)")
    ax3.plot(Hc, wi_sf, "^-", color="#d62728", lw=1.9, ms=5.5,
             label="Similarity film (deformable surface)")
    ax3.plot(Hc, np.maximum(wi_sl, -2.5), "v:", color="#d62728", lw=1.4, ms=4.8, alpha=0.8,
             label="Similarity film (flat lid $\\hat{\\eta}=0$)")
    ax3.axhline(0.0, color="0.4", lw=0.9, ls=":")
    ax3.set_xlabel(r"Matched film thickness $H = h_0/\delta$")
    ax3.set_ylabel(r"Peak temporal growth rate $\omega_{i,\max} / \Omega$")
    ax3.set_title(rf"(c) Nozzle vs Similarity Stability ($R={R_ref:.0f}$)")
    ax3.grid(True, alpha=0.25)
    ax3.legend(loc="best", frameon=True, framealpha=0.93, fontsize=7.3)

    fig.tight_layout()
    out = os.path.join(RES_DIR, "fig5_developing_baseflow_and_spray_vs_nozzle.png")
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print(f"Wrote {out}")


def make_fig6():
    val = load_csv("hlns_vs_lst_validation.csv")
    mms = load_csv("hlns_mms_convergence.csv")
    rec = load_csv("hlns_receptivity_scan.csv")
    env = load_csv("hlns_vs_wkb_envelope.csv")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.8, 4.5), dpi=220)

    # Panel (a): 4th-order HLNS vs 1st-order multi-scale WKB1 + non-parallel MMS O(dR^4) inset
    Rv = val["R"]
    eta_a = val["eta_abs"]
    eta_r = val["eta_real"]
    norm0 = np.max(eta_a)
    ax1.plot(Rv, eta_a / norm0, "-", color="#1f77b4", lw=2.2, label=r"4th-order HLNS $|\hat{\eta}(R)|$")
    ax1.plot(Rv, eta_r / norm0, "-", color="#aec7e8", lw=1.2, label=r"HLNS $\mathrm{Re}\,\hat{\eta}(R)$")
    ax1.plot(Rv, val["amp_wkb1"] / norm0, "k--", lw=1.7, label=r"1st-order multi-scale $\mathrm{WKB}_1$")

    ax_mms = ax1.inset_axes([0.16, 0.43, 0.40, 0.36])
    dRs = mms["dR"]
    e_st = mms["rel_err_vel_eta_stabilized"]
    ax_mms.loglog(dRs, e_st, "o-", color="#d62728", lw=1.6, ms=4.2, label="Non-parallel MMS")
    ax_mms.loglog(dRs, e_st[-1] * (dRs / dRs[-1]) ** 4, "k:", lw=1.2, label=r"$\mathcal{O}(\Delta R^4)$")
    ax_mms.set_xticks([0.4, 0.8, 1.5])
    ax_mms.set_xticklabels(["0.4", "0.8", "1.5"])
    ax_mms.minorticks_off()
    ax_mms.set_title("Thinning-film MMS", fontsize=7.1)
    ax_mms.set_xlabel(r"$\Delta R$", fontsize=6.9, labelpad=1)
    ax_mms.set_ylabel("Rel. err", fontsize=6.9, labelpad=1)
    ax_mms.tick_params(labelsize=6.5)
    ax_mms.grid(True, which="both", alpha=0.22)
    ax_mms.legend(loc="lower right", fontsize=6.0, framealpha=0.9)

    ax1.set_xlabel(r"Radius $R = \tilde{r}/\delta$")
    ax1.set_ylabel("Normalized surface wave amplitude")
    ax1.set_title(r"(a) 4th-Order HLNS vs $\mathrm{WKB}_1$ & MMS ($H=0.85$)")
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.93, fontsize=7.3)

    # Panel (b): Commensurate unit-L2 geometric boundary receptivity gain G(m) on W2
    m_arms = rec["m_arms"]
    ax2.semilogy(m_arms, rec["noz140_gain_L2"], "o-", color="#1f77b4", lw=2.2, ms=5.0,
                 label=r"Distributor lip runout ($R_0=140, \omega_{\mathrm{lab}}=0$)")
    ax2.semilogy(m_arms, rec["noz235_gain_L2"], "^--", color="#ff7f0e", lw=1.7, ms=4.6,
                 label=r"Distributor lip runout ($R_0=235, \omega_{\mathrm{lab}}=0$)")
    ax2.semilogy(m_arms, np.maximum(rec["wall140_gain_L2"], 1e-12), "s-", color="#d62728", lw=1.8, ms=4.5,
                 label=r"Disk wall roughness ($R_0=140, \omega_{\mathrm{rot}}=0$)")
    ax2.semilogy(m_arms, np.maximum(rec["wall235_gain_L2"], 1e-12), "d:", color="#9467bd", lw=1.6, ms=4.3,
                 label=r"Disk wall roughness ($R_0=235, \omega_{\mathrm{rot}}=0$)")

    i_best = np.argmax(rec["noz140_gain_L2"])
    m_star = int(m_arms[i_best])
    ax2.annotate(r"Peak band $m^* \approx 52$" "\n" r"($n_\theta^* = -52$)",
                 xy=(m_star, rec["noz140_gain_L2"][i_best]),
                 xytext=(15, rec["noz140_gain_L2"][i_best] * 0.42),
                 arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.0),
                 fontsize=7.8, color="#1f77b4", fontweight="bold")
    ax2.set_xlabel(r"Spiral arm count $m = |n_\theta|$")
    ax2.set_ylabel(r"Unit-$L^2$ geometric gain $\max_R|\hat{\eta}| / \|\delta h\|_{L^2}$")
    ax2.set_title(r"(b) Calibrated Geometric Receptivity on W2 ($\tilde{a}=0.01\delta$)")
    ax2.grid(True, which="both", alpha=0.22)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.93, fontsize=7.0)

    # Panel (c): Matched-window [265, 530] Non-parallel HLNS vs WKB1 vs Frozen HLNS vs raw WKB0
    Re = env["R"]
    ax3.semilogy(Re, env["amp_hlns_np"], "-", color="#1f77b4", lw=2.3,
                 label=rf"Full non-parallel 2D HLNS (${env['amp_hlns_np'][-1]:.0f}\times$)")
    ax3.semilogy(Re, env["amp_wkb1_np"], "--", color="#2ca02c", lw=1.9,
                 label=rf"1st-order multi-scale $\mathrm{{WKB}}_1$ (${env['amp_wkb1_np'][-1]:.0f}\times$)")
    ax3.semilogy(Re, env["amp_hlns_frozen"], "-.", color="#ff7f0e", lw=1.8,
                 label=rf"Slope-neglected HLNS (${env['amp_hlns_frozen'][-1]:.0f}\times$)")
    ax3.semilogy(Re, env["amp_wkb0_raw"], ":", color="0.25", lw=1.8,
                 label=rf"0th-order parallel $\mathrm{{WKB}}_0$ (${env['amp_wkb0_raw'][-1]:.0f}\times$)")
    ax3.set_xlabel(r"Radius $R = \tilde{r}/\delta$ along W2 ($R \in [265, 530]$)")
    ax3.set_ylabel(r"Matched-window amplification $|\hat{\eta}(R)| / |\hat{\eta}(265)|$")
    ax3.set_title(r"(c) Non-Parallel HLNS vs Multi-Scale WKB ($m^*=52$)")
    ax3.grid(True, which="both", alpha=0.22)
    ax3.legend(loc="upper left", frameon=True, framealpha=0.93, fontsize=7.2)

    fig.tight_layout()
    out = os.path.join(RES_DIR, "fig6_hlns_validation_and_receptivity.png")
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print(f"Wrote {out}")


def make_fig7():
    mm = load_csv("hlns_multimode_2d_field.csv")
    res = load_csv("hlns_resolvent_map.csv")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.0, 4.7), dpi=220)

    r_vals = np.unique(mm["r_mm"])
    th_vals = np.unique(mm["theta_rad"])
    nr = len(r_vals)
    nth = len(th_vals)

    # Close periodic seam in theta by appending 2*pi
    th_closed = np.append(th_vals, 2.0 * np.pi)
    RR, TT = np.meshgrid(r_vals, th_closed)
    XX = RR * np.cos(TT)
    YY = RR * np.sin(TT)

    # Reshape fields (csv written outer loop R, inner loop theta => shape (nr, nth) -> transpose (nth, nr))
    Z_notch_raw = mm["eta_notch"].reshape(nr, nth).T
    Z_rand_raw  = mm["eta_random_lip"].reshape(nr, nth).T
    Z_notch_raw = np.vstack([Z_notch_raw, Z_notch_raw[0:1, :]])
    Z_rand_raw  = np.vstack([Z_rand_raw,  Z_rand_raw[0:1, :]])

    # Gentle signed power-law compression sign(z)*(|z|/max)^0.55 so both inner onset and outer arms are visible
    def compress_field(Z):
        m = max(np.max(np.abs(Z)), 1e-30)
        Zn = Z / m
        return np.sign(Zn) * (np.abs(Zn) ** 0.55)

    Zn1 = compress_field(Z_notch_raw)
    Zn2 = compress_field(Z_rand_raw)

    for ax, Zp, ttl, mark_notch in [
        (ax1, Zn1, r"(a) Single Lip Notch ($\sum_{m=0}^{70}$, $\sigma_\theta=4^\circ$)", True),
        (ax2, Zn2, r"(b) Random Broadband Lip Roughness ($\sum_{m=1}^{70}$)", False),
    ]:
        pcm = ax.pcolormesh(XX, YY, Zp, shading="gouraud", cmap="RdBu_r", vmin=-1.0, vmax=1.0)
        cbar = fig.colorbar(pcm, ax=ax, fraction=0.046, pad=0.03)
        cbar.set_label(r"Normalized $\eta(r,\theta)$ (compressed)")
        ang_arc = np.linspace(0.18 * np.pi, 0.82 * np.pi, 40)
        r_arc = 0.24 * np.max(r_vals)
        ax.plot(r_arc * np.cos(ang_arc), r_arc * np.sin(ang_arc), "k-", lw=1.4)
        ax.annotate("", xy=(r_arc * np.cos(ang_arc[-1]), r_arc * np.sin(ang_arc[-1])),
                    xytext=(r_arc * np.cos(ang_arc[-3]), r_arc * np.sin(ang_arc[-3])),
                    arrowprops=dict(arrowstyle="->", color="k", lw=1.4))
        ax.text(0.0, 1.0, r"$+\Omega$", fontsize=8.3, fontweight="bold", ha="center", va="center")
        if mark_notch:
            r_in = np.min(r_vals)
            ax.plot([r_in], [0.0], "ko", ms=5.5, mfc="gold", zorder=6, label=r"Notch at $\theta=0$")
            ax.legend(loc="lower left", fontsize=7.2, framealpha=0.92)
        ax.set_aspect("equal")
        ax.set_xlabel(r"$x$ (mm)")
        ax.set_ylabel(r"$y$ (mm)")
        ax.set_title(ttl)

    # Panel (c): 13 x 15 High-Resolution Exact-Energy-Norm Harmonic Resolvent Map
    oms = np.unique(res["omega_lab"])
    nts = np.unique(res["n_theta"])
    S1 = np.full((len(nts), len(oms)), np.nan)
    for i_n, nv in enumerate(nts):
        for j_o, ov in enumerate(oms):
            m = np.isclose(res["n_theta"], nv) & np.isclose(res["omega_lab"], ov)
            if np.any(m):
                S1[i_n, j_o] = np.log10(max(res["sigma1"][m][0], 1e-12))

    cf = ax3.contourf(oms, nts, S1, levels=18, cmap="magma")
    cbar3 = fig.colorbar(cf, ax=ax3, pad=0.02)
    cbar3.set_label(r"$\log_{10}\,\sigma_1(\omega_{\mathrm{lab}}, n_\theta)$ (exact energy norm)")
    ax3.axvline(0.0, color="cyan", lw=1.3, ls="--", label=r"Lab-stationary $\omega_{\mathrm{lab}}=0$")
    ax3.axhline(0.0, color="white", lw=1.0, ls=":", label=r"Axisymmetric $n_\theta=0$")
    imax = np.unravel_index(np.nanargmax(S1), S1.shape)
    ax3.plot(oms[imax[1]], nts[imax[0]], "*", color="lime", ms=11, mec="k",
             label=rf"Grid peak $10^{{{S1[imax]:.2f}}}$ ($({oms[imax[1]]:.0f},{int(nts[imax[0]])})$)")
    ax3.set_xlabel(r"Laboratory-frame frequency $\omega_{\mathrm{lab}} / \Omega$")
    ax3.set_ylabel(r"Azimuthal mode number $n_\theta$")
    ax3.set_title(r"(c) $13\times 15$ Global Harmonic Resolvent Map")
    ax3.legend(loc="upper right", frameon=True, framealpha=0.91, fontsize=7.2)

    fig.tight_layout()
    out = os.path.join(RES_DIR, "fig7_lab_stationary_2d_spiral_and_resolvent.png")
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print(f"Wrote {out}")


def make_fig8():
    eb_ho = load_csv("energy_budget_homotopy.csv")
    ph = load_csv("master_phase_diagram.csv")
    traj = load_csv("developing_water_trajectories.csv")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.0, 4.6), dpi=220)

    # Panel (a): Unclipped signed normalized Reynolds-Orr-Yih energy rates across dense H
    Hh = eb_ho["H"]
    ax1.semilogx(Hh, 0.5 * eb_ho["rate_Wtan"], "o-", color="#1f77b4", lw=2.1, ms=5.0,
                 label=r"Interfacial curvature work $\mathcal{W}_{\mathrm{tan},\eta}/(2\mathcal{E})$")
    ax1.semilogx(Hh, 0.5 * eb_ho["rate_Pbulk"], "s-", color="#d62728", lw=2.1, ms=4.8,
                 label=r"Bulk Reynolds shear $(\mathcal{P}_r+\mathcal{P}_\theta)/(2\mathcal{E})$")
    ax1.semilogx(Hh, eb_ho["wi_full"], "k--", lw=1.6,
                 label=r"Net growth rate $\omega_i = \sum\mathrm{rates}$")
    ax1.axhline(0.0, color="0.45", lw=0.8, ls=":")
    ax1.axvspan(3.0, 3.6, color="0.6", alpha=0.15, label="Branch dominance crossover")
    ax1.set_xlabel(r"Dimensionless film thickness $H = h_0/\delta = E^{-1/2}$")
    ax1.set_ylabel(r"Signed contribution to $\omega_i / \Omega$")
    ax1.set_title("(a) Signed Reynolds–Orr–Yih Energy Rates")
    ax1.set_xlim(0.36, 16.0)
    ax1.set_xticks([0.5, 1.0, 2.0, 5.0, 10.0])
    ax1.set_xticklabels(["0.5", "1", "2", "5", "10"])
    ax1.grid(True, which="both", alpha=0.22)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=7.2)

    # Panel (b): 3-way causal kinematic-unclamping control experiment + tracked branches
    ax2.semilogx(Hh, eb_ho["wi_full"], "o-", color="#1f77b4", lw=2.2, ms=5.2,
                 label=r"Full deformable ($\mathcal{W}_{\mathrm{tan}}\neq 0, \hat{w}_s\neq 0$)")
    ax2.semilogx(Hh, np.maximum(eb_ho["wi_no_yih"], -1.5), "^--", color="#9467bd", lw=2.0, ms=5.0,
                 label=r"Zero-Yih control ($\mathcal{W}_{\mathrm{tan}}\equiv 0, \hat{w}_s\neq 0$)")
    ax2.semilogx(Hh, np.maximum(eb_ho["wi_flat_lid"], -1.5), "s-.", color="#2ca02c", lw=1.8, ms=4.6,
                 label=r"Flat stress-free lid ($\hat{\eta}=0, \hat{w}_s=0$)")
    ax2.axhline(0.0, color="0.45", lw=0.8, ls=":")
    ax2.annotate("Zero-Yih matches full film:\nproves $\\hat{w}_s\\neq 0$ unclamping!",
                 xy=(5.2, 0.99), xytext=(2.0, 2.35),
                 arrowprops=dict(arrowstyle="->", color="#9467bd", lw=1.1),
                 fontsize=7.7, color="#9467bd", fontweight="bold")
    ax2.set_xlabel(r"Dimensionless film thickness $H = h_0/\delta = E^{-1/2}$")
    ax2.set_ylabel(r"Peak growth rate $\omega_i / \Omega$ ($R=300$)")
    ax2.set_title("(b) Causal Proof of Kinematic Unclamping")
    ax2.set_xlim(0.36, 16.0)
    ax2.set_ylim(-1.6, 3.85)
    ax2.set_xticks([0.5, 1.0, 2.0, 5.0, 10.0])
    ax2.set_xticklabels(["0.5", "1", "2", "5", "10"])
    ax2.grid(True, which="both", alpha=0.22)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=7.1)

    # Panel (c): Self-consistent Developing-Film 2D Master Phase Diagram in (R, H)
    R_ph = ph["R"]
    H_ph = ph["H"]
    reg_ph = ph["regime_code"]
    wi_ph = ph["wi_3d"]

    # Triangulate in normalized (R/500, log10(H)) space so Delaunay triangles are well-shaped
    x_tri = R_ph / 500.0
    y_tri = np.log10(H_ph)
    tri_norm = mtri.Triangulation(x_tri, y_tri)
    tri_phys = mtri.Triangulation(R_ph, H_ph, triangles=tri_norm.triangles)

    reg_colors = ["#e8ecf0", "#fdd0a2", "#9ecae1", "#c7b9e8"]
    # Color each triangle by majority/rounded regime at centroid or nearest vertex, plus crisp regime scatter markers
    tri_reg = np.round(np.mean(reg_ph[tri_phys.triangles], axis=1)).astype(int)
    cmap_reg = matplotlib.colors.ListedColormap(reg_colors)
    norm_reg = matplotlib.colors.BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], cmap_reg.N)
    ax3.tripcolor(tri_phys, facecolors=tri_reg, cmap=cmap_reg, norm=norm_reg, alpha=0.82, edgecolors="none")
    cs = ax3.tricontour(tri_phys, wi_ph, levels=[0.3, 1.2, 2.8, 4.5], colors="0.25", linewidths=0.9, linestyles="--")
    ax3.clabel(cs, fmt=r"$\omega_i=%.1f$", fontsize=7.0)

    for cid, col, lbl in [
        ("W1_spincoat", "#08519c", "W1 ($5$ mL/s, $150$ rad/s)"),
        ("W2_moderate", "#d94801", "W2 ($18$ mL/s, $120$ rad/s)"),
        ("W3_highQ_jet", "#006d2c", "W3 ($55$ mL/s, $100$ rad/s)"),
    ]:
        m = traj["case_id"] == cid
        ax3.plot(traj["R"][m], traj["H"][m], "-", color=col, lw=2.2, label=lbl)

    handles, _ = ax3.get_legend_handles_labels()
    reg_patches = [
        Patch(facecolor="#e8ecf0", edgecolor="0.6", label=r"0: Waveless ($\omega_i \leq 0.02$)"),
        Patch(facecolor="#fdd0a2", edgecolor="0.6", label=r"1: Nearly axisymmetric ($|n_\theta|\leq 3$)"),
        Patch(facecolor="#9ecae1", edgecolor="0.6", label=r"2: Interfacial Coriolis spirals ($n_\theta < -3$)"),
        Patch(facecolor="#c7b9e8", edgecolor="0.6", label=r"3: Crossflow shear / $n_\theta > 3$ transition"),
    ]
    ax3.set_yscale("log")
    ax3.set_xlim(68, 575)
    ax3.set_ylim(0.28, 7.8)
    ax3.set_yticks([0.3, 0.5, 1.0, 2.0, 4.0, 7.0])
    ax3.set_yticklabels(["0.3", "0.5", "1.0", "2.0", "4.0", "7.0"])
    ax3.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax3.set_xlabel(r"Dimensionless radius $R = \tilde{r}/\delta$")
    ax3.set_ylabel(r"Developing film thickness $H(R) = \tilde{h}_0/\delta$")
    ax3.set_title(r"(c) Developing-Film Water Phase Map ($\Omega=120$ rad/s)")
    ax3.legend(handles=reg_patches + handles, loc="upper right", frameon=True,
               framealpha=0.93, fontsize=6.7)

    fig.tight_layout()
    out = os.path.join(RES_DIR, "fig8_energy_budget_and_master_phase_diagram.png")
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print(f"Wrote {out}")


if __name__ == "__main__":
    make_fig5()
    make_fig6()
    make_fig7()
    make_fig8()
