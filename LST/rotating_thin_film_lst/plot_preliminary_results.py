#!/usr/bin/env python3
"""
plot_preliminary_results.py
===========================

Generate 4 publication-quality diagnostic figures for the rotating thin-film
LST Route 1 preliminary assessment:
  1. results/fig1_dual_limit_validation.png
  2. results/fig2_ekman_homotopy_mode_map.png
  3. results/fig3_ekman_film_spiral_selection.png
  4. results/fig4_absolute_instability_shift.png
"""

import os
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RES_DIR = os.path.join(os.path.dirname(__file__), "results")

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10.5,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


def load_csv(name):
    path = os.path.join(RES_DIR, name)
    with open(path, "r", newline="") as f:
        reader = csv.DictReader(f)
        rows = list(reader)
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


def make_fig1():
    prof = load_csv("baseflow_profiles_sample.csv")
    vk_conv = load_csv("vonkarman_limit_convergence.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=220)

    # Panel (a): Exact base-flow homotopy F(zeta) and G_rot(zeta)
    Hs = sorted(set(prof["H"]))
    colors = plt.cm.viridis(np.linspace(0.08, 0.92, len(Hs)))
    for H, col in zip(Hs, colors):
        mask = np.isclose(prof["H"], H)
        xi = prof["xi"][mask]
        F = prof["F"][mask]
        Grot = prof["G_rot"][mask]
        ax1.plot(F, xi, "-", color=col, lw=1.8, label=rf"$H={H:g}\,(E={1/H**2:.2g})$")
        ax1.plot(Grot, xi, "--", color=col, lw=1.4, alpha=0.85)

    ax1.axvline(0.0, color="0.5", lw=0.8, ls=":")
    ax1.set_xlabel(r"Base-flow velocity: $F(\zeta)$ (solid), $G_{\mathrm{rot}}(\zeta)$ (dashed)")
    ax1.set_ylabel(r"Normalized film coordinate $\zeta / H$")
    ax1.set_title("(a) Exact 3D Free-Surface Ekman–von Kármán Base-Flow Family")
    ax1.set_xlim(-1.05, 0.30)
    ax1.set_ylim(0.0, 1.0)
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc="center left", frameon=True, framealpha=0.92, fontsize=7.8)

    # Panel (b): Small-E convergence to classical VonKarmanLST
    H_c = vk_conv["H"]
    err_sp = vk_conv["rel_diff_spatial_prim"]
    err_os = vk_conv["rel_diff_os"]

    ax2.loglog(H_c, err_sp, "o-", color="#1f77b4", lw=2.0, ms=6,
               label=r"Stationary spatial $\alpha$ ($R=285.36,\beta=0.0776,\omega=0$)")
    ax2.loglog(H_c, err_os, "s--", color="#d62728", lw=1.8, ms=5.5,
               label=r"Temporal primitive $\omega$ ($R=350,\alpha=0.38,\beta=0.08$)")
    ax2.axhline(1e-4, color="0.45", ls=":", lw=1.0)
    ax2.text(4.3, 1.35e-4, r"$10^{-4}$ tolerance", color="0.35", fontsize=8.5)
    ax2.annotate(rf"${err_sp[-1]:.1e}$ at $H={H_c[-1]:g}$",
                 xy=(H_c[-1], err_sp[-1]), xytext=(9.5, 2.5e-5),
                 arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.1),
                 color="#1f77b4", fontsize=8.3, fontweight="bold")
    ax2.set_xlabel(r"Dimensionless film thickness $H = h_0/\delta = E^{-1/2}$")
    ax2.set_ylabel("Relative difference vs semi-infinite primitive LST")
    ax2.set_title(r"(b) Spectral Convergence to Classical von Kármán LST ($H \to \infty$)")
    ax2.set_xlim(3.5, 29.0)
    ax2.set_ylim(2e-5, 1.5)
    ax2.grid(True, which="both", alpha=0.22)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=8.0)

    fig.tight_layout()
    out = os.path.join(RES_DIR, "fig1_dual_limit_validation.png")
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print(f"Wrote {out}")


def make_fig2():
    homo = load_csv("ekman_homotopy_scan.csv")
    crit = load_csv("critical_R_vs_H.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6), dpi=220)

    # Panel (a): Peak growth rate across H at R = 300
    m7200 = np.isclose(homo["gamma_s"], 7200.0)
    m500 = np.isclose(homo["gamma_s"], 500.0)
    H7 = homo["H"][m7200]
    wi7 = homo["wi_full"][m7200]
    wi_lid = homo["wi_flat_lid"][m7200]
    H5 = homo["H"][m500]
    wi5 = homo["wi_full"][m500]

    ax1.semilogx(H5, wi5, "d--", color="#ff7f0e", lw=1.8, ms=5.5,
                 label=r"Deformable surface ($\gamma_s = 500$, low surface tension)")
    ax1.semilogx(H7, wi7, "o-", color="#1f77b4", lw=2.2, ms=6.0,
                 label=r"Deformable surface ($\gamma_s = 7200$, water-like)")
    ax1.semilogx(H7, np.maximum(wi_lid, -5.0), "s-.", color="#2ca02c", lw=1.9, ms=5.0,
                 label=r"Flat stress-free lid ($\hat{\eta}\equiv 0$, shear only)")
    ax1.axhline(0.0, color="0.35", lw=1.0, ls=":")
    ax1.axvline(3.15, color="#2ca02c", lw=0.9, ls="--", alpha=0.6)

    ax1.annotate("Kapitza surface wave peak\n($E \\approx 1.6$)",
                 xy=(0.8, wi7[np.argmin(np.abs(H7 - 0.8))]), xytext=(0.30, 4.2),
                 arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.0),
                 fontsize=8.2, color="#1f77b4")
    ax1.annotate("Free-surface–enhanced\ncrossflow ($H=6$ vs lid)",
                 xy=(6.0, wi7[np.argmin(np.abs(H7 - 6.0))]), xytext=(4.8, 2.35),
                 arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.0),
                 fontsize=8.2, color="#1f77b4")
    ax1.text(0.32, -3.5, "Flat lid damped\nfor $H \\lesssim 3.1$", color="#2ca02c", fontsize=8.2)

    ax1.set_xlabel(r"Film thickness $H = h_0/\delta = E^{-1/2}$")
    ax1.set_ylabel(r"Maximum temporal growth rate $\omega_{i,\max}/\Omega$")
    ax1.set_title(r"(a) Mode Competition & Hybridization Across $H$ ($R = 300$)")
    ax1.set_xlim(0.22, 17.0)
    ax1.set_ylim(-4.6, 6.7)
    ax1.grid(True, which="both", alpha=0.22)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.95, fontsize=7.9)

    # Panel (b): Critical Reynolds numbers Rc_stat(H) and Rc_II(H)
    Hc = crit["H"]
    Rc_st = crit["Rc_stat"]
    Rc_II = crit["Rc_II_lid"]
    m_st = np.isfinite(Rc_st)
    m_ii = np.isfinite(Rc_II)

    ax2.semilogy(Hc[m_st], Rc_st[m_st], "o-", color="#9467bd", lw=2.1, ms=6.0,
                 label=r"Stationary crossflow $R_{c,\mathrm{stat}}(H)$ ($\omega=0$)")
    ax2.semilogy(Hc[m_ii], Rc_II[m_ii], "s-", color="#2ca02c", lw=2.1, ms=5.5,
                 label=r"Traveling Type-II shear $R_{c,\mathrm{II}}(H)$ ($\hat{\eta}\equiv 0$)")
    ax2.axhline(285.36, color="#9467bd", lw=1.0, ls=":", alpha=0.75)
    ax2.text(10.5, 315.0, r"Malik $R_{c,\mathrm{stat}}(\infty)\approx 285.4$", color="#9467bd", fontsize=8.2)
    ax2.axhline(65.0, color="#2ca02c", lw=1.0, ls=":", alpha=0.75)
    ax2.text(9.8, 52.0, r"Classical Type-II $R_{c,\mathrm{II}}(\infty)\approx 65$", color="#2ca02c", fontsize=8.2)
    ax2.axvline(2.2, color="0.5", lw=0.9, ls="--")
    ax2.text(2.4, 1500.0, "Shear cutoff\n$H \\lesssim 2.2$", color="0.35", fontsize=8.2)

    ax2.set_xlabel(r"Film thickness $H = h_0/\delta$")
    ax2.set_ylabel(r"Critical Reynolds number $R_c$")
    ax2.set_title("(b) Confinement Stabilization of Shear Critical Reynolds Numbers")
    ax2.set_xlim(1.5, 21.0)
    ax2.set_ylim(45.0, 2600.0)
    ax2.grid(True, which="both", alpha=0.22)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=8.2)

    fig.tight_layout()
    out = os.path.join(RES_DIR, "fig2_ekman_homotopy_mode_map.png")
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print(f"Wrote {out}")


def make_fig3():
    sp = load_csv("ekman_film_spiral_scan.csv")
    map2d = load_csv("ekman_film_2d_spectrum_H0p8.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6), dpi=220)

    # Panel (a): R = 250 model comparison across H
    m250 = np.isclose(sp["R"], 250.0)
    H = sp["H"][m250]
    wi_3d = sp["wi_3d_ek"][m250]
    wi_ax = sp["wi_axisym_ek"][m250]
    wi_nu0 = sp["wi_nusselt_nocor"][m250]
    wi_nu4 = sp["wi_nusselt_qcor"][m250]
    psi = sp["psi_deg_ek"][m250]

    ax1.semilogx(H, wi_3d, "o-", color="#1f77b4", lw=2.2, ms=6.0,
                 label=r"Exact 3D Ekman film ($\max_{n_\theta,\alpha}\omega_i$)")
    ax1.semilogx(H, wi_ax, "s--", color="#d62728", lw=1.9, ms=5.5,
                 label=r"Axisymmetric restriction ($n_\theta = 0$)")
    ax1.semilogx(H, wi_nu0, "^:", color="#7f7f7f", lw=1.7, ms=5.0,
                 label=r"Nusselt parabolic (no Coriolis)")
    # Mask catastrophic Nu4 blow-up above 6.5 for clear plotting scale
    m_nu4_vis = wi_nu4 <= 6.2
    ax1.semilogx(H[m_nu4_vis], wi_nu4[m_nu4_vis], "v-.", color="#9467bd", lw=1.6, ms=5.0,
                 label=r"Perturbative $O(H^4)$ Coriolis (diverges $H > 1.1$)")

    ax1.fill_between(H, wi_ax, wi_3d, where=(wi_3d > wi_ax + 0.02),
                     color="#1f77b4", alpha=0.14, label="3D spiral bypass of Coriolis dip")
    ax1.axhline(0.0, color="0.4", lw=0.8, ls=":")
    ax1.annotate(r"Spirals $+57\%$ vs ring" "\n" r"at $H=1.2\,(n_\theta=-47)$",
                 xy=(1.2, wi_3d[np.argmin(np.abs(H - 1.2))]), xytext=(1.85, 3.65),
                 arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.0),
                 fontsize=8.2, color="#1f77b4")
    ax1.annotate(r"Radius of convergence" "\n" r"$\mathrm{sech}((1+i)H)$ limit",
                 xy=(1.5, 5.95), xytext=(2.05, 5.15),
                 arrowprops=dict(arrowstyle="->", color="#9467bd", lw=1.0),
                 fontsize=8.0, color="#9467bd")

    ax1.set_xlabel(r"Film thickness $H = h_0/\delta = E^{-1/2}$")
    ax1.set_ylabel(r"Maximum temporal growth rate $\omega_i / \Omega$")
    ax1.set_title(r"(a) Exact Ekman Spiral Bypass & Lubrication Breakdown ($R=250$)")
    ax1.set_xlim(0.18, 5.0)
    ax1.set_ylim(-0.35, 6.25)
    ax1.grid(True, which="both", alpha=0.22)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.6)

    # Panel (b): 2D growth rate spectrum omega_i(alpha, n_theta) at H = 0.8, R = 250
    als = np.unique(map2d["alpha"])
    nts = np.unique(map2d["n_theta"])
    WI = np.full((len(nts), len(als)), np.nan)
    for i_nt, nt in enumerate(nts):
        for j_a, a in enumerate(als):
            m = (np.isclose(map2d["n_theta"], nt) & np.isclose(map2d["alpha"], a))
            if np.any(m):
                WI[i_nt, j_a] = map2d["omega_i"][m][0]

    vmax = np.nanmax(WI)
    levels = np.linspace(max(-1.0, np.nanmin(WI)), vmax, 18)
    cf = ax2.contourf(als, nts, WI, levels=levels, cmap="RdYlBu_r")
    ax2.contour(als, nts, WI, levels=[0.0], colors="k", linewidths=1.3, linestyles="--")
    ax2.axhline(0.0, color="white", lw=1.0, ls=":")
    # Mark axisymmetric peak vs 3D spiral peak
    i0 = np.argmin(np.abs(nts - 0.0))
    j0 = np.nanargmax(WI[i0, :])
    imax = np.unravel_index(np.nanargmax(WI), WI.shape)
    ax2.plot(als[j0], 0.0, "ws", ms=6.5, mec="k", label=rf"Axisym peak ($\omega_i={WI[i0, j0]:.2f}$)")
    ax2.plot(als[imax[1]], nts[imax[0]], "*", color="gold", ms=11, mec="k",
             label=rf"3D spiral peak ($n_\theta={int(nts[imax[0]])}, \omega_i={vmax:.2f}$)")

    cbar = fig.colorbar(cf, ax=ax2, pad=0.02)
    cbar.set_label(r"$\omega_i / \Omega$")
    ax2.set_xlabel(r"Radial wavenumber $\alpha$")
    ax2.set_ylabel(r"Azimuthal mode number $n_\theta = \beta R$")
    ax2.set_title(r"(b) Growth-Rate Map $\omega_i(\alpha, n_\theta)$ at $H=0.8\,(E=1.56),\,R=250$")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=8.0)

    fig.tight_layout()
    out = os.path.join(RES_DIR, "fig3_ekman_film_spiral_selection.png")
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print(f"Wrote {out}")


def make_fig4():
    abs_d = load_csv("absolute_instability_scan.csv")
    pinch = load_csv("pinch_contours.csv")
    conv = load_csv("ekman_film_convective_check.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6), dpi=220)

    # Panel (a): Briggs-Bers pinch trajectories in complex alpha-plane
    Hs_p = sorted(set(pinch["H"]))
    cols = ["#1f77b4", "#d62728", "#2ca02c"]
    for idx, Hval in enumerate(Hs_p):
        m = np.isclose(pinch["H"], Hval)
        ap_r, ap_i = pinch["alpha_plus_r"][m], pinch["alpha_plus_i"][m]
        am_r, am_i = pinch["alpha_minus_r"][m], pinch["alpha_minus_i"][m]
        R_lbl = pinch["R"][m][0]
        c = cols[idx % len(cols)]
        ax1.plot(ap_r, ap_i, "o-", color=c, lw=1.9, ms=4.5,
                 label=rf"$H={Hval:g}$ ($R_A={R_lbl:.1f}$): $\alpha^+$ ($\eta_\omega\uparrow$)")
        ax1.plot(am_r, am_i, "s--", color=c, lw=1.6, ms=4.0, alpha=0.8,
                 label=rf"$H={Hval:g}$: $\alpha^-$ ($\eta_\omega\uparrow$)")
        ax1.plot(ap_r[0], ap_i[0], "*", color="gold", ms=11, mec="k", zorder=6)

    ax1.axhline(0.0, color="0.3", lw=1.1, ls=":")
    ax1.set_xlabel(r"$\mathrm{Re}(\alpha)$")
    ax1.set_ylabel(r"$\mathrm{Im}(\alpha)$")
    ax1.set_title(r"(a) Briggs–Bers Spatial Pinch Trajectories ($\omega = \omega_0 + i\eta_\omega$)")
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.6)

    # Panel (b): Critical absolute instability R_A(H) vs H
    H_a = abs_d["H"]
    RA_l = abs_d["RA_lid"]
    RA_d = abs_d["RA_deform"]
    ml = np.isfinite(RA_l)
    md = np.isfinite(RA_d)

    ax2.plot(H_a[ml], RA_l[ml], "s-", color="#2ca02c", lw=2.1, ms=6.0,
             label=r"Flat stress-free lid $R_{A,\mathrm{lid}}(H)$ ($\hat{\eta}=0,\hat{w}_s=0$)")
    ax2.plot(H_a[md], RA_d[md], "o-", color="#d62728", lw=2.2, ms=6.2,
             label=r"Deformable surface $R_{A,\mathrm{def}}(H)$ ($\gamma_s=7200$)")
    if "RA_no_yih" in abs_d:
        RA_ny = abs_d["RA_no_yih"]
        mny = np.isfinite(RA_ny)
        if np.any(mny):
            ax2.plot(H_a[mny], RA_ny[mny], "^--", color="#9467bd", lw=1.6, ms=5.5,
                     label=r"Zero-Yih control ($\mathcal{W}_{\mathrm{tan}}\equiv 0, \hat{w}_s\neq 0$)")
    ax2.axhline(507.3, color="0.35", lw=1.0, ls=":")
    ax2.text(12.2, 535.0, r"Lingwood (1995) $R_A(\infty)\approx 507.3$", color="0.3", fontsize=8.1)

    if np.any(ml) and np.any(np.isclose(H_a[ml], 8.0)):
        ax2.annotate("Rigid-lid confinement\nsuppresses global pinch",
                     xy=(8.0, RA_l[np.argmin(np.abs(H_a - 8.0))]), xytext=(4.4, 980.0),
                     arrowprops=dict(arrowstyle="->", color="#2ca02c", lw=1.0),
                     fontsize=7.9, color="#2ca02c")
    if np.any(md):
        idx_min_d = np.argmin(RA_d[md])
        h_min_d = H_a[md][idx_min_d]
        r_min_d = RA_d[md][idx_min_d]
        ax2.annotate(rf"Minimum $R_A = {r_min_d:.1f}$ at $H = {h_min_d:g}$" "\n(kinematic unclamping)",
                     xy=(h_min_d, r_min_d), xytext=(9.2, 290.0),
                     arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.0),
                     fontsize=7.9, color="#d62728")

    # Inset showing finite-E Ekman film convective group velocity cg_r > 0
    ax_ins = ax2.inset_axes([0.56, 0.42, 0.40, 0.30])
    ax_ins.plot(conv["H"], conv["cg_r"], "o-", color="#1f77b4", lw=1.5, ms=3.8)
    ax_ins.axhline(0.0, color="0.5", lw=0.7, ls=":")
    ax_ins.set_title(r"Ekman spiral $c_{g,r} > 0$ (convective)", fontsize=7.4)
    ax_ins.set_xlabel(r"$H$", fontsize=7.4)
    ax_ins.set_ylabel(r"$c_{g,r}$", fontsize=7.4, labelpad=1.5)
    ax_ins.tick_params(labelsize=6.9)
    ax_ins.grid(True, alpha=0.25)

    h_lo = min(5.5, (np.min(H_a[md]) - 0.6) if np.any(md) else 5.5)
    ax2.set_xlabel(r"Film thickness $H = h_0/\delta = E^{-1/2}$")
    ax2.set_ylabel(r"Critical absolute Reynolds number $R_A$")
    ax2.set_title("(b) Absolute Instability on Idealized Normal-Flux Similarity Film")
    ax2.set_xlim(h_lo, 21.0)
    ax2.set_ylim(245.0, 1380.0)
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.3)

    fig.tight_layout()
    out = os.path.join(RES_DIR, "fig4_absolute_instability_shift.png")
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print(f"Wrote {out}")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
