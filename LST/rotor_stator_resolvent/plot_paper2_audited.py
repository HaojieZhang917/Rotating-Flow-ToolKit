#!/usr/bin/env python3
"""
Generate 4 strictly audit-compliant publication figures for the narrowed Paper-2 Resolvent study:
  1. fig_a01_verification_and_sensitivity.png   (R1, R4, R5, Y1, Y2 audits)
  2. fig_a02_equal_spectrum_operator_gains.png  (Coherent vs incoherent equal-spectrum gains & parity)
  3. fig_a03_source_agnostic_spectrum_ratio_law.png (Core thesis: h*(Upsilon_tau) phase diagram + R2 tail audit)
  4. fig_a04_appendix_kl_parity.png             (Appendix R6-compliant KL pathway-parity & efficiency)
Reads CSVs from `LST/rotor_stator_resolvent/results/paper2_audited/`.
"""

import os
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "paper2_audited")

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "legend.fontsize": 7.8,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 150,
})


def read_csv(fname):
    with open(os.path.join(OUT_DIR, fname), "r", newline="") as f:
        return list(csv.DictReader(f))


def plot_fig1_verification():
    conv = read_csv("a1_grid_convergence.csv")
    win  = read_csv("a1_window_domain_independence.csv")
    nut  = read_csv("a1_core_nut_sensitivity.csv")

    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.6), constrained_layout=True)

    # (a) Grid convergence in N_z and dr (up to Nz=104 before N_base=140 kink floor; sc(-11) flat to 5 digits)
    ax = axes[0]
    for re, col, mk in ((1000, "#1f77b4", "o"), (2000, "#d62728", "s")):
        sub1 = sorted([r for r in conv if int(r["Re_h"]) == re and float(r["dr"]) == 1.0 and int(r["Nz"]) <= 104],
                      key=lambda x: int(x["Nz"]))
        nzs = [int(r["Nz"]) for r in sub1]
        ax.semilogy(nzs, [float(r["hstar_coh_11"]) for r in sub1], color=col, marker=mk, ls="-", lw=1.9, ms=5.5,
                    label=rf"$Re_h={re},\ n_f=-11$ ($\Delta r=1\delta$, coh)")
        ax.semilogy(nzs, [float(r["hstar_inc_11"]) for r in sub1], color=col, marker=mk, ls="--", lw=1.5, ms=4.5,
                    alpha=0.8, label=rf"$Re_h={re},\ n_f=-11$ ($\Delta r=1\delta$, inc)")
        sub05 = [r for r in conv if int(r["Re_h"]) == re and float(r["dr"]) == 0.5]
        if sub05:
            ax.semilogy([int(sub05[0]["Nz"])], [float(sub05[0]["hstar_coh_11"])], color="k", marker="*",
                        ms=10, ls="none", label=rf"$Re_h={re}$ fine $\Delta r=0.5\delta$")
    ax.set_xlabel(r"Axial Chebyshev polynomial order $N_z$")
    ax.set_ylabel(r"Equal-spectrum parity height $h^*_{\mathrm{iso}} / \delta$")
    ax.set_title(r"(a) $(N_z, \Delta r)$ convergence audit ($n_f=-11 \rightarrow 16$)")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="center left", fontsize=6.8, framealpha=0.92)

    # (b) Symmetric window, domain [180,550] & sponge independence (Re_h = 2000)
    ax = axes[1]
    w_styles = [
        ("W1_compact",  "#27ae60", "^", "--", r"W1 $[268,340]\delta$ on $[180,480]\delta$"),
        ("W2_baseline", "#c0392b", "o", "-",  r"W2 $[248,360]\delta$ on $[180,480]\delta$ (base)"),
        ("W3_wide",     "#2980b9", "s", "-.", r"W3 $[228,374]\delta$ on $[180,480]\delta$"),
        ("D2_paper1",   "#8e44ad", "d", ":",  r"W2 on Paper-1 domain $[180,550]\delta$"),
        ("S2_softspg",  "#7f8c8d", "x", "--", r"W2 with soft $50\delta$ sponge"),
    ]
    for cname, col, mk, ls, lab in w_styles:
        sub = sorted([r for r in win if int(r["Re_h"]) == 2000 and r["config"] == cname and r["pathway"] == "scatter"],
                     key=lambda x: int(x["nf"]))
        nfs = [int(r["nf"]) for r in sub]
        hs  = [float(r["hstar_iso_coh"]) for r in sub]
        edg = [float(r["edge_share"]) for r in sub]
        ax.semilogy(nfs, hs, color=col, ls=ls, lw=1.8, label=lab)
        for x, y, es in zip(nfs, hs, edg):
            ax.plot(x, y, marker=mk, color=col, ms=6.0,
                    markerfacecolor=(col if es < 0.15 else "white"), markeredgewidth=1.5)
    ax.plot([], [], "ko", mfc="white", mew=1.5, label=r"Open symbol: $\geq 15\%$ window-edge share")
    ax.set_xlabel(r"Incident stator harmonic $n_f$ ($Re_h=2000$)")
    ax.set_ylabel(r"Coherent parity ratio $h^*_{\mathrm{iso,coh}} / \delta$")
    ax.set_title("(b) Symmetric window, domain & sponge independence")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="upper left", fontsize=6.7, framealpha=0.92)

    # (c) Core eddy-viscosity confinement scan alpha_core in {1.0, 0.25, 0.0} on scattered gain sigma1_sc (Y1)
    ax = axes[2]
    n_styles = [
        ("SA_core1.00",              "#c0392b", "o", "-",  r"SA full profile ($\alpha_{\mathrm{core}}=1.0$)"),
        ("SA_core0.25",              "#e67e22", "s", "--", r"SA reduced core ($\alpha_{\mathrm{core}}=0.25$)"),
        ("SA_core0.00_laminar_core", "#2980b9", "^", "-",  r"SA laminar core ($\alpha_{\mathrm{core}}=0$, stator $\nu_t$ only)"),
        ("SA_quasi_laminar_nut0",    "#7f8c8d", "v", ":",  r"SA quasi-laminar ($\nu_t^{\mathrm{pert}}\equiv 0$ everywhere)"),
        ("ML_core0.00_laminar_core", "#27ae60", "d", "-.", r"ML laminar core ($\alpha_{\mathrm{core}}=0$, stator $\nu_t$ only)"),
    ]
    for vname, col, mk, ls, lab in n_styles:
        sub = sorted([r for r in nut if int(r["Re_h"]) == 2000 and r["variant"] == vname and r["pathway"] == "scatter"],
                     key=lambda x: int(x["nf"]))
        if not sub:
            continue
        ax.semilogy([int(r["nf"]) for r in sub], [float(r["sigma1"]) for r in sub],
                    color=col, marker=mk, ls=ls, lw=1.8, ms=5.2, label=lab)
    ax.set_ylim(5e-7, 3e0)
    ax.set_xlabel(r"Incident stator harmonic $n_f$ ($Re_h=2000$)")
    ax.set_ylabel(r"Scattered Type-I gain $\sigma_1^{\mathrm{sc}}(n_f)$ ($h_{\mathrm{ref}}=0.01\delta$)")
    ax.set_title(r"(c) Core vs stator frozen $\nu_t$ audit ($Re_h=2000$)")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="upper left", fontsize=6.6, framealpha=0.92)

    out = os.path.join(OUT_DIR, "fig_a01_verification_and_sensitivity.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print("Saved", out)


def plot_fig2_operator_gains():
    rows = read_csv("a2_operator_harmonic_gains.csv")
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.5), constrained_layout=True)

    # (a) Coherent & incoherent gains across n_f
    ax = axes[0]
    for re, col in ((1000, "#1f77b4"), (2000, "#d62728")):
        r_dir = [r for r in rows if int(r["Re_h"]) == re and r["pathway"] == "direct"][0]
        sub   = sorted([r for r in rows if int(r["Re_h"]) == re and r["pathway"] == "scatter"],
                       key=lambda x: int(x["nf"]))
        nfs = [int(r["nf"]) for r in sub]
        ax.semilogy(nfs, [float(r["sigma1_coh"]) for r in sub], color=col, marker="o", ls="-", lw=1.9, ms=5.0,
                    label=rf"$Re_h={re}$ Scat coherent $\sigma_1$")
        ax.semilogy(nfs, [float(r["G_inc"]) for r in sub], color=col, marker="s", ls="--", lw=1.6, ms=4.5,
                    label=rf"$Re_h={re}$ Scat incoherent $G_{{\mathrm{{inc}}}}$")
        ax.axhline(float(r_dir["sigma1_coh"]), color=col, ls=":", lw=1.3, alpha=0.85)
        ax.axhline(float(r_dir["G_inc"]), color=col, ls="-.", lw=1.1, alpha=0.75)
    ax.axvspan(-12.55, -10.45, color="#fef9e7", alpha=0.85, label=r"Coriolis passband $|\sigma|<2K_{\mathrm{SA}}$")
    ax.set_xlabel(r"Incident stator harmonic $n_f$ ($h_{\mathrm{ref}}=0.01\delta$)")
    ax.set_ylabel(r"Type-I modal gain (horiz. lines = direct $16\rightarrow 16$)")
    ax.set_title("(a) Symmetric-window operator gains")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="center right", fontsize=6.7, framealpha=0.92)

    # (b) Equal-spectrum parity height h*_iso,coh & h*_iso,inc
    ax = axes[1]
    for re, col in ((1000, "#1f77b4"), (2000, "#d62728")):
        sub = sorted([r for r in rows if int(r["Re_h"]) == re and r["pathway"] == "scatter"],
                     key=lambda x: int(x["nf"]))
        nfs = [int(r["nf"]) for r in sub]
        h_c = [float(r["hstar_iso_coh"]) for r in sub]
        h_i = [float(r["hstar_iso_inc"]) for r in sub]
        edg = [float(r["edge_share"]) for r in sub]
        ax.semilogy(nfs, h_c, color=col, ls="-", lw=2.0, label=rf"$Re_h={re}$ coherent $h^*_{{\mathrm{{iso,coh}}}}/\delta$")
        ax.semilogy(nfs, h_i, color=col, ls="--", lw=1.7, label=rf"$Re_h={re}$ incoherent $h^*_{{\mathrm{{iso,inc}}}}/\delta$")
        for x, yc, yi, es in zip(nfs, h_c, h_i, edg):
            ax.plot(x, yc, "o", color=col, ms=5.5, mfc=(col if es < 0.15 else "white"), mew=1.4)
            ax.plot(x, yi, "s", color=col, ms=4.8, mfc=(col if es < 0.15 else "white"), mew=1.3)
    ax.plot([], [], "ko", mfc="white", mew=1.4, label=r"Open symbol: $\geq 15\%$ window-edge share")
    ax.axvspan(-12.55, -10.45, color="#fef9e7", alpha=0.85)
    ax.set_ylim(1.2e-7, 1.2e-2)
    ax.set_xlabel(r"Incident stator harmonic $n_f$ ($\Upsilon_\tau = 1$)")
    ax.set_ylabel(r"Equal-spectrum parity height $h^*_{\mathrm{iso}} / \delta$")
    ax.set_title(r"(b) Equal-harmonic-norm ($\Upsilon_\tau=1$) parity spectrum")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="upper left", fontsize=6.7, framealpha=0.92)

    # (c) Incoherent-to-coherent parity ratio
    ax = axes[2]
    for re, col, mk in ((1000, "#1f77b4", "o"), (2000, "#d62728", "s")):
        sub = sorted([r for r in rows if int(r["Re_h"]) == re and r["pathway"] == "scatter"],
                     key=lambda x: int(x["nf"]))
        ax.plot([int(r["nf"]) for r in sub], [float(r["coh_to_inc_ratio"]) for r in sub],
                color=col, marker=mk, lw=2.0, ms=5.5, label=rf"$Re_h={re}$ $h^*_{{\mathrm{{iso,inc}}}} / h^*_{{\mathrm{{iso,coh}}}}$")
    ax.axhline(1.0, color="gray", ls="--", lw=1.2)
    ax.set_ylim(0.5, 2.0)
    ax.set_xlabel(r"Incident stator harmonic $n_f$")
    ax.set_ylabel(r"Incoherent / coherent parity ratio")
    ax.set_title("(c) Insensitivity to spatial forcing coherence")
    ax.grid(True, ls=":", alpha=0.5)
    ax.legend(loc="upper left", fontsize=8.0)

    out = os.path.join(OUT_DIR, "fig_a02_equal_spectrum_operator_gains.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print("Saved", out)


def plot_fig3_source_agnostic_law():
    gains = read_csv("a2_operator_harmonic_gains.csv")
    tails = read_csv("a2_colored_tail_sensitivity.csv")

    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.9), constrained_layout=True)

    # (a) Source-agnostic dominance phase diagram h*(Upsilon_tau) = h*_iso * Upsilon_tau
    ax = axes[0]
    ups = np.logspace(-3, 2, 200)
    for re, nf, col, ls, lbl in [
        (1000, -11, "#1f77b4", "-",  r"$Re_h=1000,\ n_f=-11$ (Inertial waveguide)"),
        (1000, -8,  "#1f77b4", "--", r"$Re_h=1000,\ n_f=-8$ (Evanescent)"),
        (2000, -11, "#d62728", "-",  r"$Re_h=2000,\ n_f=-11$ (Inertial waveguide)"),
        (2000, -8,  "#d62728", "--", r"$Re_h=2000,\ n_f=-8$ (Evanescent)"),
    ]:
        row = [r for r in gains if int(r["Re_h"]) == re and r["pathway"] == "scatter" and int(r["nf"]) == nf][0]
        h_inc = float(row["hstar_iso_inc"])
        ax.loglog(ups, h_inc * ups, color=col, ls=ls, lw=2.1, label=lbl)

        # Overlay example colored models (Lorentzian & Exponential at eta=0.50 ds99) on the exact line!
        if nf == -11:
            for tsh, mk, mname in (("lorentzian", "o", "Lorentz"), ("exponential", "^", "Exp")):
                tr = [r for r in tails if int(r["Re_h"]) == re and int(r["nf"]) == -11
                      and r["conv_loc"] == "eta_050" and r["tail_shape"] == tsh][0]
                u_eff = max(float(tr["Upsilon_eff"]), 1e-3)
                ax.plot(u_eff, float(tr["hstar_colored"]), marker=mk, color=col, ms=7.5,
                        mfc="white", mew=1.8,
                        label=rf"$Re_h={re}$ example {mname} ($\eta=0.5\delta_{{s,99}}$)")

    ax.axvline(1.0, color="k", ls=":", lw=1.4, label=r"Equal harmonic power ($\Upsilon_\tau = 1$)")
    ax.axvspan(1e-3, 1.0, color="#ebf5fb", alpha=0.45, label=r"Turbulent roll-off regime ($\Upsilon_\tau \leq 1$)")
    ax.text(2.2e-3, 1.5e-3, "Roughness-scattering\ndominated\n" + r"($|A_{\mathrm{I}}^{\mathrm{scat}}| > |A_{\mathrm{I}}^{\mathrm{dir}}|$)",
            fontsize=8.8, fontweight="bold", color="#1b4f72")
    ax.text(3.8, 1.5e-8, "Direct smooth\ndominated", fontsize=8.8, color="#7b241c")
    ax.set_xlim(1e-3, 1e2)
    ax.set_ylim(2.5e-9, 2e-2)
    ax.set_xlabel(r"Stator short-to-long forcing amplitude ratio $\Upsilon_\tau = \sqrt{E_\tau(16,24)/E_\tau(n_f,8+n_f)}$")
    ax.set_ylabel(r"Parity roughness height $h^*(n_f;\, \Upsilon_\tau) / \delta$")
    ax.set_title(r"(a) Source-agnostic dominance map $h^*(n_f;\,\Upsilon_\tau) = h^*_{\mathrm{iso}}\Upsilon_\tau$")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="lower right", fontsize=6.7, framealpha=0.92)

    # (b) R2 Audit: Sensitivity of example colored spectrum Upsilon_eff to interior height & tail law
    ax = axes[1]
    locs = ["eta_025", "eta_050", "eta_075"]
    x_pos = np.array([0.25, 0.50, 0.75])
    for re, col in ((1000, "#1f77b4"), (2000, "#d62728")):
        for tsh, mk, ls, tlab in [
            ("lorentzian",  "o", "-",  "Algebraic Lorentzian tail"),
            ("exponential", "^", "--", "Exponential tail"),
            ("gaussian",    "s", ":",  "Gaussian tail"),
        ]:
            vals = []
            for lc in locs:
                tr = [r for r in tails if int(r["Re_h"]) == re and int(r["nf"]) == -11
                      and r["conv_loc"] == lc and r["tail_shape"] == tsh][0]
                vals.append(max(float(tr["Upsilon_eff"]), 1e-8))
            ax.semilogy(x_pos, vals, color=col, marker=mk, ls=ls, lw=1.9, ms=6.0,
                        label=rf"$Re_h={re}$ {tlab}")
    ax.axhline(1.0, color="k", ls=":", lw=1.3, label=r"Uncolored white reference ($\Upsilon_\tau = 1$)")
    ax.set_ylim(4e-4, 2.5)
    ax.set_xticks([0.25, 0.50, 0.75])
    ax.set_xticklabels([r"$0.25\,\delta_{s,99}$", r"$0.50\,\delta_{s,99}$", r"$0.75\,\delta_{s,99}$"])
    ax.set_xlabel(r"Stator interior convection sampling height $\eta$ ($U_{\theta,c}/r < K$)")
    ax.set_ylabel(r"Effective projected spectral ratio $\Upsilon_{\tau,\mathrm{eff}}(-11)$")
    ax.set_title("(b) Colored-spectrum tail & convection-height sensitivity")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="lower left", ncol=2, fontsize=6.6, framealpha=0.92)

    out = os.path.join(OUT_DIR, "fig_a03_source_agnostic_spectrum_ratio_law.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print("Saved", out)


def plot_fig4_appendix_kl():
    rows = read_csv("a2_appendix_kl_parity.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4), constrained_layout=True)

    cfg = [
        (1000, -11, "#1f77b4", "o", "-",  r"$Re_h=1000,\ n_f=-11$ (Inertial)"),
        (1000, -12, "#1f77b4", "d", ":",  r"$Re_h=1000,\ n_f=-12$ (Inertial)"),
        (1000, -8,  "#1f77b4", "^", "--", r"$Re_h=1000,\ n_f=-8$ (Evanescent)"),
        (2000, -11, "#d62728", "s", "-",  r"$Re_h=2000,\ n_f=-11$ (Inertial)"),
        (2000, -12, "#d62728", "P", ":",  r"$Re_h=2000,\ n_f=-12$ (Inertial)"),
        (2000, -8,  "#d62728", "v", "--", r"$Re_h=2000,\ n_f=-8$ (Evanescent)"),
    ]

    # (a) Equal-spectrum pathway-parity RMS R_{q,parity,iso} / delta (NO finish bands!)
    ax = axes[0]
    for re, nf, col, mk, ls, lab in cfg:
        sub = sorted([r for r in rows if int(r["Re_h"]) == re and int(r["nf"]) == nf],
                     key=lambda x: float(x["ell_h"]))
        if not sub:
            continue
        ax.semilogy([float(r["ell_h"]) for r in sub], [float(r["Rq_parity_iso"]) for r in sub],
                    color=col, marker=mk, ls=ls, lw=1.9, ms=5.8, label=lab)
    ax.set_ylim(4e-7, 3.5e-2)
    ax.set_xlabel(r"Random roughness correlation length $\ell_h / \delta$")
    ax.set_ylabel(r"Pathway-parity RMS $R_{q,\mathrm{parity,iso}} / \delta$ ($\Upsilon_\tau = 1$)")
    ax.set_title(r"(a) Distributed roughness pathway-parity RMS ($\Upsilon_\tau=1$)")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="upper left", ncol=2, fontsize=6.8, framealpha=0.92)

    # (b) Normalized Type-I modal receptivity efficiency K_Rq(ell_h)
    ax = axes[1]
    for re, nf, col, mk, ls, lab in cfg:
        sub = sorted([r for r in rows if int(r["Re_h"]) == re and int(r["nf"]) == nf],
                     key=lambda x: float(x["ell_h"]))
        if not sub:
            continue
        ax.semilogy([float(r["ell_h"]) for r in sub], [float(r["K_Rq_inc"]) for r in sub],
                    color=col, marker=mk, ls=ls, lw=1.9, ms=5.8, label=lab)
    ax.set_ylim(1.2e-7, 1.4e-4)
    ax.set_xlabel(r"Random roughness correlation length $\ell_h / \delta$")
    ax.set_ylabel(r"Modal receptivity efficiency $\mathcal{K}_{R_q} = \mathrm{RMS}(A_{\mathrm{I}}^{\mathrm{scat}})/(R_q/\delta)$")
    ax.set_title(r"(b) Bragg scale-matching receptivity efficiency $\mathcal{K}_{R_q}(\ell_h)$")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(loc="lower left", ncol=2, fontsize=6.8, framealpha=0.92)

    out = os.path.join(OUT_DIR, "fig_a04_appendix_kl_parity.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print("Saved", out)


if __name__ == "__main__":
    plot_fig1_verification()
    plot_fig2_operator_gains()
    plot_fig3_source_agnostic_law()
    plot_fig4_appendix_kl()
