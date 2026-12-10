#!/usr/bin/env python3
"""
Generate 4 publication-grade diagnostic figures for the full Paper-2 Resolvent study:
  1. fig_p2_01_sa_and_type2_relay.png
  2. fig_p2_02_three_level_hierarchy.png
  3. fig_p2_03_distributed_random_roughness_Rq.png
  4. fig_p2_04_2d_spectrum_crossover.png
Reads CSVs from `LST/rotor_stator_resolvent/results/paper2_resolvent/`.
"""

import os
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "paper2_resolvent")

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 150,
})


def read_csv(fname):
    with open(os.path.join(OUT_DIR, fname), "r", newline="") as f:
        return list(csv.DictReader(f))


def plot_fig1_sa_and_relay():
    c_rows = read_csv("p1_closure_gap_audit.csv")
    s_rows = read_csv("p1_sa_scattering_and_relay.csv")

    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.2), constrained_layout=True)

    # (a) Closure comparison on cross-gap transfer
    ax = axes[0, 0]
    m_cfg = [
        ("sa_boussinesq", "#1f77b4", "o", "-",  "2D SA + Full Boussinesq $\\nu_t$"),
        ("sa_nonsim_ql",  "#ff7f0e", "s", "--", "2D SA Quasi-Laminar ($\\nu_t^{\\mathrm{pert}}=0$)"),
        ("ml_boussinesq", "#2ca02c", "^", "-.", "2D Mixing-Length + Boussinesq $\\nu_t$"),
    ]
    for mname, col, mk, ls, lab in m_cfg:
        sub = sorted([r for r in c_rows if r["model"] == mname], key=lambda x: int(x["nf"]))
        nf = np.array([int(r["nf"]) for r in sub])
        s1 = np.array([float(r["sigma1"]) for r in sub])
        ax.semilogy(nf, s1, color=col, marker=mk, ls=ls, lw=1.9, ms=5, label=lab)
    ax.axvspan(-12.4, -10.6, facecolor="#fef9e7", edgecolor="#f1c40f", alpha=0.8, label="Inertial passband")
    ax.set_xlabel(r"Incident stator harmonic $n_f$ ($\omega_R/\Omega = 8,\ Re_h=1000$)")
    ax.set_ylabel(r"Cross-gap gain $\sigma_1$ ($\boldsymbol{\tau}_{\mathrm{stat}} \to \mathbf{u}_{\mathrm{rot}}$)")
    ax.set_title("(a) Stator turbulence closure & Boussinesq viscosity audit")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="lower left", fontsize=7.8)

    # (b) Full SA-Boussinesq composite scattering critical roughness h*_modal
    ax = axes[0, 1]
    for re, col, mk in ((1000, "#1f77b4", "o"), (2000, "#d62728", "s")):
        sub = sorted([r for r in s_rows if int(r["Re_h"]) == re and r["pathway"] == "rough_scatter"],
                     key=lambda x: int(x["nf"]))
        nf = np.array([int(r["nf"]) for r in sub])
        hm = np.array([float(r["h_star_modal"]) for r in sub])
        ax.semilogy(nf, hm, color=col, marker=mk, lw=2.1, ms=5.5,
                    label=rf"$Re_h={re}$ SA-Boussinesq $h^*_{{\mathrm{{I}}}}/\delta$")
    ax.axvspan(-12.4, -10.6, facecolor="#fef9e7", alpha=0.85, label="Coriolis inertial waveguide ($n_f=-12,-11$)")
    ax.set_xlabel(r"Incident stator harmonic $n_f$ ($n_h = 16 - n_f$)")
    ax.set_ylabel(r"Modal critical roughness $h^*_{\mathrm{I}} / \delta$")
    ax.set_title("(b) Full SA-Boussinesq critical roughness spectrum")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="upper left", fontsize=7.8)

    # (c) & (d) Three-layer radial anatomy for n_f = -11 (Inertial waveguide) vs n_f = -8 (Evanescent) at Re_h=2000
    for idx, (nf_p, t_str) in enumerate([
        (-11, r"(c) $n_f=-11$ ($Re_h=2000$): Core inertial waveguide illumination"),
        (-8,  r"(d) $n_f=-8$ ($Re_h=2000$): Core evanescent attenuation")
    ]):
        ax = axes[1, idx]
        arows = read_csv(f"p1_relay_anatomy_Re2000_nf{nf_p}.csv")
        rr = np.array([float(r["r"]) for r in arows])
        u_st = np.array([float(r["u_stator_rms"]) for r in arows])
        u_co = np.array([float(r["u_core_rms"]) for r in arows])
        u_ro = np.array([float(r["u_rotor_rms"]) for r in arows])
        t_pdf = np.array([float(r["stator_tau_pdf"]) for r in arows])

        ax.semilogy(rr, np.maximum(u_st, 1e-12), "--", color="#2980b9", lw=1.6, label=r"Stator slab $\|\mathbf{u}_f\|_{\mathrm{stat}}$")
        ax.semilogy(rr, np.maximum(u_co, 1e-12), "-.", color="#7f8c8d", lw=1.6, label=r"Rotating core $\|\mathbf{u}_f\|_{\mathrm{core}}$")
        ax.semilogy(rr, np.maximum(u_ro, 1e-12), "-",  color="#c0392b", lw=2.3, label=r"Rotor layer $\|\mathbf{u}_f\|_{\mathrm{rot}}$ ($\zeta\leq 6\delta$)")

        # Overlay WKB local 1D rotor branch slope from r = 275 to 310
        aim = np.array([float(r["alpha_II_im"]) if r["alpha_II_im"] != "NaN" else np.nan for r in arows])
        valid = np.where((~np.isnan(aim)) & (rr >= 275.0) & (rr <= 310.0))[0]
        if len(valid) >= 3:
            r_v = rr[valid]
            g_v = -aim[valid]
            i0 = valid[0]
            wkb = u_ro[i0] * np.exp(np.concatenate([[0.0], np.cumsum(0.5 * (g_v[:-1] + g_v[1:]) * np.diff(r_v))]))
            ax.semilogy(r_v, wkb, "k:", lw=2.0, label=r"Local 1D rotor branch $\mathrm{e}^{-\int \alpha_i\,\mathrm{d}r}$")

        ax2 = ax.twinx()
        if np.max(t_pdf) > 0:
            ax2.fill_between(rr, 0, t_pdf / np.max(t_pdf), color="#16a085", alpha=0.18, label="Optimal stator source PDF")
        ax2.set_ylim(0, 1.35)
        ax2.set_ylabel(r"Normalized stator source PDF")
        ax.axvline(304.0, color="k", ls="--", lw=1.1, alpha=0.75)
        ax.set_xlim(250, 385)
        ax.set_ylim(2e-5, 1.5e-2)
        ax.set_xlabel(r"Radius $r / \delta$")
        ax.set_ylabel(r"Incident wave slab RMS amplitude")
        ax.set_title(t_str)
        ax.grid(True, which="both", ls=":", alpha=0.5)
        ax.legend(loc="lower right", fontsize=7.5)

    out = os.path.join(OUT_DIR, "fig_p2_01_sa_and_type2_relay.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print("Saved", out)


def plot_fig2_hierarchy():
    rows = read_csv("p2_three_level_hierarchy.csv")
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.5), constrained_layout=True)

    # (a) Re_h = 2000 gains across L1, L2, L3
    ax = axes[0]
    r_dir = [r for r in rows if int(r["Re_h"]) == 2000 and r["pathway"] == "direct_smooth"][0]
    sub = sorted([r for r in rows if int(r["Re_h"]) == 2000 and r["pathway"] == "rough_scatter"],
                 key=lambda x: int(x["nf"]))
    nf = np.array([int(r["nf"]) for r in sub])
    for lvl, col, mk, ls, name in [
        ("L1", "#2c3e50", "o", "-",  "Level 1: Worst-case coherent ($\\sigma_1$)"),
        ("L2", "#2980b9", "s", "--", "Level 2: SA white-noise ($H_2$)"),
        ("L3", "#c0392b", "*", "-",  "Level 3: SA convective-ridge colored"),
    ]:
        g_sc = np.array([float(r[f"G_{lvl}"]) for r in sub])
        g_dr = float(r_dir[f"G_{lvl}"])
        ax.semilogy(nf, g_sc, color=col, marker=mk, ls=ls, lw=1.9, ms=6 if mk != "*" else 8,
                    label=f"Scat {name}")
        ax.axhline(g_dr, color=col, ls=":", lw=1.3, alpha=0.8)
    ax.set_xlabel(r"Incident stator harmonic $n_f$ ($Re_h=2000$)")
    ax.set_ylabel(r"Modal Type-I response amplitude / RMS")
    ax.set_title("(a) Three-level response ($Re_h=2000$; dotted = direct)")
    ax.set_ylim(5e-12, 3e-4)
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="lower right", fontsize=7.2, framealpha=0.92)

    # (b) Critical roughness height h* across L1, L2, L3 for Re_h = 1000 & 2000
    ax = axes[1]
    for re, col in ((1000, "#1f77b4"), (2000, "#d62728")):
        sub_r = sorted([r for r in rows if int(r["Re_h"]) == re and r["pathway"] == "rough_scatter"],
                       key=lambda x: int(x["nf"]))
        nfx = np.array([int(r["nf"]) for r in sub_r])
        ax.semilogy(nfx, [float(r["hstar_L1"]) for r in sub_r], color=col, marker="o", ls="--", lw=1.4, ms=4.5,
                    alpha=0.75, label=rf"$Re_h={re}$ L1 worst-case $h^*_{{\mathrm{{L1}}}}/\delta$")
        ax.semilogy(nfx, [float(r["hstar_L2"]) for r in sub_r], color=col, marker="^", ls=":", lw=1.4, ms=4.5,
                    alpha=0.75, label=rf"$Re_h={re}$ L2 SA-white $h^*_{{\mathrm{{L2}}}}/\delta$")
        ax.semilogy(nfx, [float(r["hstar_L3"]) for r in sub_r], color=col, marker="*", ls="-", lw=2.2, ms=8.0,
                    label=rf"$Re_h={re}$ L3 SA-colored $h^*_{{\mathrm{{L3}}}}/\delta$")
    ax.set_xlabel(r"Incident stator harmonic $n_f$")
    ax.set_ylabel(r"Critical parity roughness height $h^* / \delta$")
    ax.set_title("(b) Three-level critical roughness bounds")
    ax.set_ylim(4e-7, 2e-3)
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="upper left", fontsize=7.0, framealpha=0.92)

    # (c) Convective-ridge coloring boost factor h*_L2 / h*_L3
    ax = axes[2]
    for re, col, mk in ((1000, "#1f77b4", "o"), (2000, "#d62728", "s")):
        sub_r = sorted([r for r in rows if int(r["Re_h"]) == re and r["pathway"] == "rough_scatter"],
                       key=lambda x: int(x["nf"]))
        nfx = np.array([int(r["nf"]) for r in sub_r])
        bst = np.array([float(r["L3_to_L2_boost"]) for r in sub_r])
        ax.plot(nfx, bst, color=col, marker=mk, lw=2.0, ms=5.5, label=rf"$Re_h={re}$ coloring boost $h^*_{{\mathrm{{L2}}}} / h^*_{{\mathrm{{L3}}}}$")
    ax.axhline(1.0, color="gray", ls="--", lw=1.1)
    ax.set_xlabel(r"Incident stator harmonic $n_f$ ($\omega_{\mathrm{lab}} = 8 + n_f$)")
    ax.set_ylabel(r"Convective-ridge enhancement $h^*_{\mathrm{L2}} / h^*_{\mathrm{L3}}$")
    ax.set_title("(c) Stator convective-ridge coloring boost")
    ax.grid(True, ls=":", alpha=0.5)
    ax.legend(loc="lower left", fontsize=8.0)

    out = os.path.join(OUT_DIR, "fig_p2_02_three_level_hierarchy.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print("Saved", out)


def plot_fig3_random_roughness():
    rows = read_csv("p2_distributed_random_roughness_Rq.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4), constrained_layout=True)

    # (a) Dimensionless R_q* / delta vs correlation scale ell_h / delta
    ax = axes[0]
    cfg = [
        (1000, -11, "#1f77b4", "o", "-",  r"$Re_h=1000,\ n_f=-11$ (Inertial)"),
        (1000, -12, "#1f77b4", "d", ":",  r"$Re_h=1000,\ n_f=-12$ (Inertial)"),
        (1000, -8,  "#1f77b4", "^", "--", r"$Re_h=1000,\ n_f=-8$ (Evanescent)"),
        (2000, -11, "#d62728", "s", "-",  r"$Re_h=2000,\ n_f=-11$ (Inertial)"),
        (2000, -12, "#d62728", "P", ":",  r"$Re_h=2000,\ n_f=-12$ (Inertial)"),
        (2000, -8,  "#d62728", "v", "--", r"$Re_h=2000,\ n_f=-8$ (Evanescent)"),
    ]
    for re, nf, col, mk, ls, lab in cfg:
        sub = sorted([r for r in rows if int(r["Re_h"]) == re and int(r["nf"]) == nf],
                     key=lambda x: float(x["ell_h"]))
        if not sub:
            continue
        eh = np.array([float(r["ell_h"]) for r in sub])
        rq = np.array([float(r["Rq_star_L3"]) for r in sub])
        ax.semilogy(eh, rq, color=col, marker=mk, ls=ls, lw=1.9, ms=6, label=lab)
    ax.set_xlabel(r"Surface roughness correlation length $\ell_h / \delta$")
    ax.set_ylabel(r"Critical 2D surface RMS roughness $R_q^* / \delta$ (Level-3 colored)")
    ax.set_title(r"(a) Distributed random roughness critical RMS $R_q^*/\delta$")
    ax.set_ylim(2e-6, 1.2e-2)
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="upper left", ncol=2, fontsize=6.9, framealpha=0.92)

    # (b) Physical microns at reference delta = 500 um vs finish classes
    ax = axes[1]
    for re, nf, col, mk, ls, lab in cfg:
        sub = sorted([r for r in rows if int(r["Re_h"]) == re and int(r["nf"]) == nf],
                     key=lambda x: float(x["ell_h"]))
        if not sub:
            continue
        eh = np.array([float(r["ell_h"]) for r in sub])
        rq_um = 500.0 * np.array([float(r["Rq_star_L3"]) for r in sub])
        ax.semilogy(eh, rq_um, color=col, marker=mk, ls=ls, lw=1.9, ms=6, label=lab)
    ax.axhspan(0.8, 3.2, color="#fadbd8", alpha=0.40, label=r"Precision CNC / ground ($0.8\text{–}3.2\,\mu\mathrm{m}$)")
    ax.axhspan(0.05, 0.25, color="#d5f5e3", alpha=0.45, label=r"Mirror-polished finish ($0.05\text{–}0.25\,\mu\mathrm{m}$)")
    ax.set_xlabel(r"Surface roughness correlation length $\ell_h / \delta$")
    ax.set_ylabel(r"Critical RMS finish $R_q^*$ ($\mu\mathrm{m}$, at $\delta_{\mathrm{ref}}=500\,\mu\mathrm{m}$)")
    ax.set_title("(b) Engineering surface-finish threshold comparison")
    ax.set_ylim(1e-3, 18.0)
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="upper left", ncol=2, fontsize=6.7, framealpha=0.92)

    out = os.path.join(OUT_DIR, "fig_p2_03_distributed_random_roughness_Rq.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print("Saved", out)


def plot_fig4_2d_spectrum():
    rows = read_csv("p3_2d_transition_spectrum.csv")
    fig, axes = plt.subplots(2, 3, figsize=(14.5, 7.8), constrained_layout=True)

    for r_idx, re in enumerate((1000, 2000)):
        sub = [r for r in rows if int(r["Re_h"]) == re]
        omegas = sorted(set(float(r["omega_R"]) for r in sub))
        nouts  = sorted(set(int(r["n_out"]) for r in sub))
        N_mat, W_mat = np.meshgrid(np.array(nouts), np.array(omegas))

        E_sm = np.zeros_like(W_mat)
        E_tot_h1e3 = np.zeros_like(W_mat)
        n_pos = sorted([n for n in nouts if n >= 6])
        Np_mat, Wp_mat = np.meshgrid(np.array(n_pos), np.array(omegas))
        Ratio_dB = np.zeros_like(Wp_mat)

        rmap = {(int(r["n_out"]), float(r["omega_R"])): r for r in sub}
        for j, om in enumerate(omegas):
            for i, no in enumerate(nouts):
                row = rmap[(no, om)]
                p_sm = float(row["rms_L3_smooth"]) ** 2
                E_sm[j, i] = p_sm
                if row["rms_L3_scat_h001"] != "NaN":
                    # h_0 = 1e-3 delta = 0.1 * (0.01 delta) -> power scales by 0.01!
                    p_sc = (0.1 * float(row["rms_L3_scat_h001"])) ** 2
                    E_tot_h1e3[j, i] = p_sm + p_sc
                else:
                    E_tot_h1e3[j, i] = p_sm

            for ip, nop in enumerate(n_pos):
                row = rmap[(nop, om)]
                p_sm = max(float(row["rms_L3_smooth"]) ** 2, 1e-300)
                p_sc = max((0.1 * float(row["rms_L3_scat_h001"])) ** 2, 1e-300)
                Ratio_dB[j, ip] = 10.0 * np.log10(p_sc / p_sm)

        vmax = np.log10(max(np.max(E_tot_h1e3), 1e-30))
        vmin = vmax - 6.5
        p_lets = ("(a)", "(b)", "(c)") if r_idx == 0 else ("(d)", "(e)", "(f)")

        # Inertial carrier ridge n_f*(omega_R) from CSV
        nf_ridge = [int(rmap[(nouts[0], om)]["nf_inertial"]) for om in omegas]

        # Col 0: Smooth rotor spectrum
        ax = axes[r_idx, 0]
        pcm0 = ax.pcolormesh(N_mat, W_mat, np.maximum(np.log10(np.maximum(E_sm, 1e-30)), vmin),
                             cmap="inferno", vmin=vmin, vmax=vmax, shading="nearest")
        fig.colorbar(pcm0, ax=ax, label=r"$\log_{10} E_{\mathrm{rot}}^{\mathrm{L3}}$")
        ax.axvline(0, color="w", ls="--", lw=1.0, alpha=0.7)
        ax.plot(nf_ridge, omegas, "c--o", lw=1.6, ms=4.5, label=r"Coriolis ridge $n_f^*(\omega_R)$")
        ax.set_xlim(-18, 26)
        ax.legend(loc="lower right", fontsize=7.4, framealpha=0.85)
        ax.set_title(rf"{p_lets[0]} Smooth rotor spectrum ($Re_h={re}$)")
        ax.set_xlabel(r"Target azimuthal wavenumber $n_{\mathrm{out}}$")
        ax.set_ylabel(r"Rotor-frame frequency $\omega_R / \Omega$")

        # Col 1: Micro-rough rotor (h_0 = 1e-3 delta) total spectrum
        ax = axes[r_idx, 1]
        pcm1 = ax.pcolormesh(N_mat, W_mat, np.maximum(np.log10(np.maximum(E_tot_h1e3, 1e-30)), vmin),
                             cmap="inferno", vmin=vmin, vmax=vmax, shading="nearest")
        fig.colorbar(pcm1, ax=ax, label=r"$\log_{10} E_{\mathrm{rot,tot}}^{\mathrm{L3}}$")
        ax.axvline(0, color="w", ls="--", lw=1.0, alpha=0.7)
        ax.plot(nf_ridge, omegas, "c--o", lw=1.6, ms=4.5, label=r"Coriolis ridge $n_f^*(\omega_R)$")
        ax.set_xlim(-18, 26)
        ax.legend(loc="lower right", fontsize=7.4, framealpha=0.85)
        ax.set_title(rf"{p_lets[1]} Micro-rough rotor ($h_0=10^{{-3}}\delta$, $Re_h={re}$)")
        ax.set_xlabel(r"Target azimuthal wavenumber $n_{\mathrm{out}}$")
        ax.set_ylabel(r"Rotor-frame frequency $\omega_R / \Omega$")

        # Col 2: Scattering-to-smooth dominance ratio (dB) in Type-I quadrant n_out >= 6
        ax = axes[r_idx, 2]
        pcm2 = ax.pcolormesh(Np_mat, Wp_mat, Ratio_dB, cmap="RdYlBu_r", vmin=-10.0, vmax=45.0, shading="nearest")
        fig.colorbar(pcm2, ax=ax, label=r"$10\log_{10}(E_{\mathrm{scat}}/E_{\mathrm{smooth}})$ [dB]")
        cs = ax.contour(Np_mat, Wp_mat, Ratio_dB, levels=[0.0, 20.0, 30.0],
                        colors=["k", "#5b2c6f", "w"], linewidths=1.5)
        ax.clabel(cs, fmt=lambda v: f"{v:+.0f} dB", fontsize=8.0, inline=True)
        ax.set_title(rf"{p_lets[2]} Type-I scattering boost ($h_0=10^{{-3}}\delta$, $Re_h={re}$)")
        ax.set_xlabel(r"Prograde Type-I wavenumber $n_{\mathrm{out}}$")
        ax.set_ylabel(r"Rotor-frame frequency $\omega_R / \Omega$")

    out = os.path.join(OUT_DIR, "fig_p2_04_2d_spectrum_crossover.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print("Saved", out)


if __name__ == "__main__":
    plot_fig1_sa_and_relay()
    plot_fig2_hierarchy()
    plot_fig3_random_roughness()
    plot_fig4_2d_spectrum()
