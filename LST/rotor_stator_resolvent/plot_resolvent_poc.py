#!/usr/bin/env python3
"""
Generate 4 diagnostic publication-style figures for the Resolvent PoC (`resolvent-poc`).
Reads CSV files from `LST/results/resolvent_poc` and writes 300 DPI PNGs to the same folder.
"""

import os
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

POC_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 150,
})


def read_csv_dicts(filename):
    path = os.path.join(POC_DIR, filename)
    with open(path, "r", newline="") as f:
        return list(csv.DictReader(f))


def plot_fig1_pitfalls():
    rows_t1 = read_csv_dicts("trap1_unmasked_axial_profile.csv")
    z_norm = np.array([float(r["z_over_Z"]) for r in rows_t1])
    zeta_d = np.array([float(r["zeta_delta"]) for r in rows_t1])
    f_dens = np.array([float(r["forcing_energy_density"]) for r in rows_t1])
    f_dens_norm = f_dens / max(np.max(f_dens), 1e-30)

    rows_t2 = read_csv_dicts("trap2_stator_radial_profiles.csv")

    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4), constrained_layout=True)

    # Panel (a): Trap 1 unmasked axial profile
    ax = axes[0]
    ax.semilogx(np.maximum(f_dens_norm, 1e-18), z_norm, "o-", lw=1.8, ms=3.5, color="#c0392b",
                label=r"Unmasked $\mathbf{f}_1$ at $(n=16,\omega_R=8)$")
    ax.axhspan(0.0, 6.0 / zeta_d[-1], color="#fdebd0", alpha=0.65, label=r"Laminar rotor layer ($\zeta \leq 6\delta$)")
    ax.axhspan(1.0 - 6.0 / zeta_d[-1], 1.0, color="#d6eaf8", alpha=0.65, label=r"Turbulent stator layer ($\zeta \geq Z-6\delta$)")
    ax.set_xlim(1e-16, 3.0)
    ax.set_ylim(0.0, 1.0)
    ax.set_xlabel(r"Normalized optimal forcing density $\|\mathbf{f}_1(\zeta)\|^2 / \max$")
    ax.set_ylabel(r"Normalized axial height $\zeta / Z$")
    ax.set_title("(a) Trap 1: Unmasked SVD collapses into rotor layer")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="center left", frameon=True)

    # Panel (b): Trap 2 radial stator Reynolds-stress distribution
    ax = axes[1]
    styles = [
        ("laminar",    0,   "#e74c3c", "--", r"Laminar base ($\nu_t=0$), $n_f=0$"),
        ("turb_quasi", 0,   "#f39c12", "-.", r"Turb. base ($\nu_t^{\mathrm{pert}}=0$), $n_f=0$"),
        ("turb_eddy",  0,   "#1f77b4", "-",  r"Turb. base + eddy $\nu_t$, $n_f=0$"),
        ("laminar",   -11,  "#8e44ad", ":",  r"Laminar base ($\nu_t=0$), $n_f=-11$"),
        ("turb_eddy", -11,  "#16a085", "-",  r"Turb. base + eddy $\nu_t$, $n_f=-11$"),
    ]
    for mod, nf, col, ls, lab in styles:
        sub = [r for r in rows_t2 if r["model"] == mod and int(r["nf"]) == nf]
        if not sub:
            continue
        rr = np.array([float(r["r"]) for r in sub])
        ee = np.array([float(r["tau_radial_energy"]) for r in sub])
        lw = 2.2 if mod == "turb_eddy" else 1.5
        ax.plot(rr, ee, color=col, ls=ls, lw=lw, label=lab)

    ax.axvspan(300.0, 308.0, color="#d5f5e3", alpha=0.65, label=r"Rotor target patch $[300,308]\delta$")
    ax.set_xlim(250, 410)
    ax.set_xlabel(r"Radial coordinate $r / \delta$")
    ax.set_ylabel(r"Stator optimal input radial PDF $p_\tau(r)$")
    ax.set_title("(b) Trap 2: Stator operator regularization across models")
    ax.grid(True, ls=":", alpha=0.5)
    ax.legend(loc="upper right", frameon=True, fontsize=7.8)

    out_png = os.path.join(POC_DIR, "fig1_pitfalls_and_regularization.png")
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print("Saved", out_png)


def load_2d_grid(filename):
    rows = read_csv_dicts(filename)
    r_vals = sorted(set(float(row["r"]) for row in rows))
    z_vals = sorted(set(float(row["z_over_Z"]) for row in rows))
    nr, nz = len(r_vals), len(z_vals)
    r_map = {v: i for i, v in enumerate(r_vals)}
    z_map = {v: j for j, v in enumerate(z_vals)}
    data = {}
    keys = [k for k in rows[0].keys() if k not in ("r", "zeta", "z_over_Z")]
    for k in keys:
        data[k] = np.zeros((nz, nr))
    zeta_1d = np.zeros(nz)
    for row in rows:
        i = r_map[float(row["r"])]
        j = z_map[float(row["z_over_Z"])]
        zeta_1d[j] = float(row["zeta"])
        for k in keys:
            data[k][j, i] = float(row[k])
    R2, Z2 = np.meshgrid(np.array(r_vals), zeta_1d)
    return R2, Z2, data


def plot_fig2_cross_gap():
    rows = read_csv_dicts("smooth_gap_resolvent_spectrum.csv")
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.2), constrained_layout=True)

    # Panel (a): Gain spectrum sigma1 & Frobenius norm vs nf
    ax = axes[0, 0]
    for re, col, mk in ((1000, "#1f77b4", "o"), (2000, "#d62728", "s")):
        sub = sorted([r for r in rows if int(r["Re_h"]) == re], key=lambda x: int(x["nf"]))
        nf = np.array([int(r["nf"]) for r in sub])
        s1 = np.array([float(r["sigma1"]) for r in sub])
        fr = np.array([float(r["frob6"]) for r in sub])
        ax.semilogy(nf, s1, marker=mk, color=col, lw=2.0, ms=5, label=rf"$Re_h={re}$ optimal $\sigma_1$")
        ax.semilogy(nf, fr, marker=mk, color=col, lw=1.2, ls="--", ms=3.5, alpha=0.75,
                    label=rf"$Re_h={re}$ stochastic $\|\mathcal{{H}}\|_F$")
    ax.axvspan(-12.5, -10.5, facecolor="#fef9e7", edgecolor="#f1c40f", alpha=0.8,
               label=r"Inertial waveguide ($|\sigma|<2K$)")
    ax.set_xlabel(r"Azimuthal wavenumber $n_f$ ($\omega_R/\Omega = 8$)")
    ax.set_ylabel(r"Stator-to-rotor I/O gain ($\boldsymbol{\tau}_{\mathrm{stat}} \to \mathbf{u}_{\mathrm{rot}}$)")
    ax.set_title(r"(a) Operator-intrinsic cross-gap gain spectrum $\mathcal{H}_{\mathrm{gap}}(n_f)$")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="lower left", fontsize=8)

    # Panel (b): Low-rank fraction & optimal stator launch radius r_s*
    ax = axes[0, 1]
    ax2 = ax.twinx()
    for re, col, mk in ((1000, "#1f77b4", "o"), (2000, "#d62728", "s")):
        sub = sorted([r for r in rows if int(r["Re_h"]) == re], key=lambda x: int(x["nf"]))
        nf = np.array([int(r["nf"]) for r in sub])
        r1 = 100.0 * np.array([float(r["rank1_frac"]) for r in sub])
        rp = np.array([float(r["r_peak"]) for r in sub])
        ax.plot(nf, r1, marker=mk, color=col, lw=1.8, ms=4.5, label=rf"$Re_h={re}$ $\sigma_1^2/\sum\sigma_k^2$ (%)")
        ax2.plot(nf, rp, marker="^", color=col, lw=1.3, ls=":", ms=4, alpha=0.8,
                 label=rf"$Re_h={re}$ optimal $r_s^*/\delta$")
    ax.axvspan(-12.5, -10.5, color="#fef9e7", alpha=0.7)
    ax2.axhline(304.0, color="gray", ls="--", lw=1.0, alpha=0.7)
    ax.set_ylim(0, 105)
    ax2.set_ylim(260, 395)
    ax.set_xlabel(r"Azimuthal wavenumber $n_f$ ($\omega_R/\Omega = 8$)")
    ax.set_ylabel(r"Leading mode share $\sigma_1^2 / \sum_{k=1}^5 \sigma_k^2$ (%)")
    ax2.set_ylabel(r"Optimal stator launch radius $r_s^* / \delta$")
    ax.set_title("(b) Low-rank filter metric & optimal launch radius")
    ax.grid(True, ls=":", alpha=0.5)
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc="lower right", fontsize=7.6)

    # Panels (c) & (d): 2D fields at Re_h = 2000 for n_f = -8 vs n_f = -11
    for idx, (nf_plot, title_tag) in enumerate([
        (-8, "(c) Smooth I/O $n_f=-8$ ($Re_h=2000$): local evanescent transfer"),
        (-11, "(d) Smooth I/O $n_f=-11$ ($Re_h=2000$): St. Andrew's cross beam")
    ]):
        ax = axes[1, idx]
        R2, Z2, d = load_2d_grid(f"fields_gap_Re2000_nf{nf_plot}.csv")
        vmax_v = np.percentile(np.abs(d["v_re"]), 99.2)
        vmax_v = max(vmax_v, 1e-12)
        pcm = ax.pcolormesh(R2, Z2, d["v_re"], cmap="RdBu_r", vmin=-vmax_v, vmax=vmax_v, shading="gouraud")
        fig.colorbar(pcm, ax=ax, pad=0.02, fraction=0.046, label=r"Optimal response $\mathrm{Re}(\hat{v}_1)$")

        tau = d["tau_norm"]
        if np.max(tau) > 0:
            ax.contour(R2, Z2, tau / np.max(tau), levels=[0.35, 0.65, 0.90],
                       colors=["#117864", "#0e6251", "#0b5345"], linewidths=1.5)
        ax.axvspan(300.0, 308.0, ymin=0.0, ymax=6.0 / np.max(Z2), color="gold", alpha=0.45)
        ax.set_xlim(255, 400)
        ax.set_ylim(0, np.max(Z2))
        ax.set_xlabel(r"Radius $r / \delta$")
        ax.set_ylabel(r"Axial coordinate $\zeta / \delta$")
        ax.set_title(title_tag)

    out_png = os.path.join(POC_DIR, "fig2_cross_gap_spectrum_and_beams.png")
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print("Saved", out_png)


def plot_fig3_scattering_and_branches():
    rows_c = read_csv_dicts("direct_vs_scattering_resolvent.csv")
    rows_b = read_csv_dicts("downstream_branch_competition.csv")

    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.4), constrained_layout=True)

    # Panel (a): Modal Type-I Gain (sigma_modal) & Energy Gain (sigma1_E)
    ax = axes[0]
    for re, col, mk in ((1000, "#1f77b4", "o"), (2000, "#d62728", "s")):
        r_dir = [r for r in rows_c if int(r["Re_h"]) == re and r["pathway"] == "direct_smooth"][0]
        s_dir_m = float(r_dir["sigma_modal"])
        sub_s = sorted([r for r in rows_c if int(r["Re_h"]) == re and r["pathway"] == "rough_scatter"],
                       key=lambda x: int(x["nf"]))
        nf = np.array([int(r["nf"]) for r in sub_s])
        s_sc_m = np.array([float(r["sigma_modal"]) for r in sub_s])
        ax.semilogy(nf, s_sc_m, marker=mk, color=col, lw=2.0, ms=5.5,
                    label=rf"$Re_h={re}$ Modal $\mathcal{{H}}_{{\mathrm{{I,scat}}}}(n_f\to 16)$")
        ax.axhline(s_dir_m, color=col, ls="--", lw=1.6,
                   label=rf"$Re_h={re}$ Smooth direct $\mathcal{{H}}_{{\mathrm{{I,dir}}}}(16)$")
    ax.axvspan(-12.3, -10.7, color="#fef9e7", alpha=0.8)
    ax.set_xlabel(r"Incident stator harmonic $n_f$ ($n_h = 16 - n_f$)")
    ax.set_ylabel(r"Optimal Type-I modal gain $|A_{\mathrm{I}}(r_*)| / \|\boldsymbol{\tau}\|_{W_\tau}$")
    ax.set_title(r"(a) Modal Type-I direct vs scattering gain")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="center right", fontsize=7.4)

    # Panel (b): Critical parity roughness height h*_modal vs h*_E vs h*_H2
    ax = axes[1]
    for re, col, mk in ((1000, "#1f77b4", "o"), (2000, "#d62728", "s")):
        sub_s = sorted([r for r in rows_c if int(r["Re_h"]) == re and r["pathway"] == "rough_scatter"],
                       key=lambda x: int(x["nf"]))
        nf = np.array([int(r["nf"]) for r in sub_s])
        hm = np.array([float(r["h_star_modal"]) for r in sub_s])
        he = np.array([float(r["h_star_E"]) for r in sub_s])
        hh = np.array([float(r["h_star_H2"]) for r in sub_s])
        ax.semilogy(nf, hm, marker=mk, color=col, lw=2.1, ms=5.5,
                    label=rf"$Re_h={re}$ Modal $h^*_{{\mathrm{{I}}}}/\delta$ (pure Type-I)")
        ax.semilogy(nf, he, marker=mk, color=col, lw=1.3, ls="--", ms=3.8, alpha=0.75,
                    label=rf"$Re_h={re}$ Energy $h^*_E/\delta$ (incl. non-modal)")
        ax.semilogy(nf, hh, marker="^", color=col, lw=1.1, ls=":", ms=3.5, alpha=0.7,
                    label=rf"$Re_h={re}$ Stochastic $h^*_{{H_2}}/\delta$")
    ax.axvspan(-12.3, -10.7, color="#fef9e7", alpha=0.8)
    ax.set_xlabel(r"Incident stator harmonic $n_f$")
    ax.set_ylabel(r"Critical roughness height $h^* / \delta$")
    ax.set_title(r"(b) Modal vs energy-norm critical roughness")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="best", fontsize=7.0)

    # Panel (c): Downstream target-branch competition across n_out
    ax = axes[2]
    for re, col, mk in ((1000, "#1f77b4", "o"), (2000, "#d62728", "s")):
        sub_b = sorted([r for r in rows_b if int(r["Re_h"]) == re], key=lambda x: int(x["n_out"]))
        nout = np.array([int(r["n_out"]) for r in sub_b])
        s_sm = np.array([float(r["sigma1_smooth"]) for r in sub_b])
        ax.semilogy(nout, s_sm, marker=mk, color=col, lw=1.8, ls="--", ms=4.5,
                    label=rf"$Re_h={re}$ Smooth direct $\sigma_1(n_{{\mathrm{{out}}}})$")

        sub_r = [r for r in sub_b if r["sigma1_scat_h001"] != "NaN"]
        nr_x = np.array([int(r["n_out"]) for r in sub_r])
        sr_y = 0.1 * np.array([float(r["sigma1_scat_h001"]) for r in sub_r])
        ax.semilogy(nr_x, sr_y, marker="*", color=col, lw=2.2, ms=9,
                    label=rf"$Re_h={re}$ Rough ($h_0=10^{{-3}}\delta$, via $n_f=-11$)")

    ax.set_xlabel(r"Target rotor harmonic $n_{\mathrm{out}}$ ($\omega_R/\Omega = 8$)")
    ax.set_ylabel(r"Downstream rotor response gain $\sigma_1$")
    ax.set_title(r"(c) Smooth vs micro-rough rotor spectrum flip")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="lower left", fontsize=7.5)

    out_png = os.path.join(POC_DIR, "fig3_scattering_and_branch_competition.png")
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print("Saved", out_png)


def plot_fig4_composite_modes():
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 7.6), constrained_layout=True)

    for col_idx, (nf_plot, tag) in enumerate([
        (-8, r"$n_f=-8 \rightarrow 16$ (Evanescent)"),
        (-11, r"$n_f=-11 \rightarrow 16$ (Inertial waveguide)")
    ]):
        R2, Z2, d = load_2d_grid(f"fields_scat_Re2000_nf{nf_plot}.csv")

        # Top row: Incident field Re(v_f) + optimal stator Reynolds-stress contours
        ax_top = axes[0, col_idx]
        vmax_i = max(np.percentile(np.abs(d["inc_v_re"]), 99.2), 1e-12)
        pcm1 = ax_top.pcolormesh(R2, Z2, d["inc_v_re"], cmap="RdBu_r",
                                 vmin=-vmax_i, vmax=vmax_i, shading="gouraud")
        fig.colorbar(pcm1, ax=ax_top, pad=0.02, fraction=0.046, label=r"Incident $\mathrm{Re}(\hat{v}_{f,1})$")
        tau = d["tau_norm"]
        if np.max(tau) > 0:
            ax_top.contour(R2, Z2, tau / np.max(tau), levels=[0.35, 0.65, 0.90],
                           colors=["#117864", "#0e6251", "#0b5345"], linewidths=1.5)
        ax_top.axvline(304.0, color="k", ls="--", lw=1.1, alpha=0.7)
        ax_top.set_xlim(255, 405)
        ax_top.set_ylim(0, np.max(Z2))
        ax_top.set_ylabel(r"Axial coordinate $\zeta / \delta$")
        ax_top.set_title(f"{tag}: Stator source & incident wave ($Re_h=2000$)")

        # Bottom row: Scattered Type-I wave Re(v_scat) zoomed on rotor region [0, 12 delta]
        ax_bot = axes[1, col_idx]
        mask_z = Z2[:, 0] <= 12.0
        R_sub = R2[mask_z, :]
        Z_sub = Z2[mask_z, :]
        v_sub = d["scat_v_re"][mask_z, :]
        vmax_s = max(np.percentile(np.abs(v_sub), 99.2), 1e-12)
        pcm2 = ax_bot.pcolormesh(R_sub, Z_sub, v_sub, cmap="RdBu_r",
                                 vmin=-vmax_s, vmax=vmax_s, shading="gouraud")
        fig.colorbar(pcm2, ax=ax_bot, pad=0.02, fraction=0.046, label=r"Scattered $\mathrm{Re}(\hat{v}_{\mathrm{scat},1})$")
        ax_bot.axvline(304.0, color="k", ls="--", lw=1.1, alpha=0.7, label=r"Roughness $r_0=304\delta$")
        ax_bot.axvspan(350.0, 378.0, color="gold", alpha=0.22, label=r"Output window")
        ax_bot.set_xlim(255, 405)
        ax_bot.set_ylim(0, 12.0)
        ax_bot.set_xlabel(r"Radius $r / \delta$")
        ax_bot.set_ylabel(r"Rotor layer $\zeta / \delta$")
        ax_bot.set_title(f"{tag}: Scattered Type-I mode ($n_{{\\mathrm{{out}}}}=16$)")
        ax_bot.legend(loc="upper left", fontsize=7.8)

    out_png = os.path.join(POC_DIR, "fig4_composite_scattering_beams.png")
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print("Saved", out_png)


if __name__ == "__main__":
    plot_fig1_pitfalls()
    plot_fig2_cross_gap()
    plot_fig3_scattering_and_branches()
    plot_fig4_composite_modes()
