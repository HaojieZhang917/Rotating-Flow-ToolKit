"""Plot converged global HLNS direct-vs-scattering results and 2D mechanism fields."""
from pathlib import Path
import csv
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).parent / "results" / "hlns_direct_vs_scattering"
REFINED = ROOT / "refined"
ROTOR_EDGE_DELTA = 3.928
STATOR_EDGE_DELTA = 26.731
TYPE_I_PEAK_DELTA = 1.5116
ROUGH_HEIGHT_REF = 0.01


def read_csv(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def load_2d_grid(rows, field_name):
    sub = [r for r in rows if r["field"] == field_name]
    rr = np.array([float(r["r"]) for r in sub])
    zz = np.array([float(r["zeta_over_delta"]) for r in sub])
    vv = np.array([float(r["value"]) for r in sub])
    ur = np.unique(rr)
    uz = np.unique(zz)
    # Rows are written outer loop i (r), inner loop j (zeta)
    mat = vv.reshape(len(ur), len(uz)).T
    return ur, uz, mat


def plot_mechanism_2d():
    fields = read_csv(REFINED / "fields_re1000_nf-8.csv")
    source = read_csv(REFINED / "source_fields_re1000_nf-8.csv")

    fig, axs = plt.subplots(2, 2, figsize=(13.2, 8.2), layout="constrained")

    def draw_full_panel(ax, label, title, vmin=-11, vmax=None):
        ur, uz, mat = load_2d_grid(fields, label)
        logm = np.log10(np.maximum(mat, 1e-14))
        if vmax is None:
            vmax = float(np.nanmax(logm))
        im = ax.pcolormesh(ur, uz, logm, shading="auto", cmap="magma", vmin=vmin, vmax=vmax)
        ax.axhline(ROTOR_EDGE_DELTA, color="cyan", ls="--", lw=1.0, alpha=0.85, label="rotor edge (3.93δ)")
        ax.axhline(STATOR_EDGE_DELTA, color="white", ls=":", lw=1.0, alpha=0.85, label="stator edge (26.73δ)")
        ax.set_title(title, fontsize=11)
        ax.set_xlabel(r"$r/\delta$")
        ax.set_ylabel(r"$\zeta/\delta$")
        fig.colorbar(im, ax=ax, label=r"$\log_{10}|\hat v|$")

    draw_full_panel(axs[0, 0], "direct", r"(a) Direct path ($n_f=16,\ \omega_R/\Omega=8$): $|\hat v|$", vmin=-11, vmax=-1.5)
    draw_full_panel(axs[0, 1], "incident", r"(b) Long-wave incident ($n_f=-8,\ \omega_R/\Omega=8$): $|\hat v|$", vmin=-5.5, vmax=-0.5)
    draw_full_panel(axs[1, 1], "scattered", r"(d) Scattered Type-I ($n_{\rm out}=16,\ \omega_R/\Omega=8$): $|\hat v|$", vmin=-9, vmax=0.5)
    axs[0, 0].legend(loc="lower left", fontsize=8, frameon=True, facecolor="black", framealpha=0.45, labelcolor="white")

    # Panel (c): zoom into roughness zone [270, 350] x [0, 8]
    ur_c, uz_c, cross = load_2d_grid(source, "cross_source")
    _, _, wake = load_2d_grid(source, "roughness_wake")
    rmask = (ur_c >= 270.0) & (ur_c <= 350.0)
    zmask = uz_c <= 8.0
    ur_z = ur_c[rmask]
    uz_z = uz_c[zmask]
    cross_z = cross[np.ix_(zmask, rmask)]
    wake_z = wake[np.ix_(zmask, rmask)]

    log_cross = np.log10(np.maximum(cross_z, 1e-14))
    cmax = float(np.max(log_cross))
    cmin = cmax - 4.0
    axc = axs[1, 0]
    imc = axc.pcolormesh(ur_z, uz_z, log_cross, shading="auto", cmap="inferno", vmin=cmin, vmax=cmax)
    levels = [0.05, 0.2, 0.5, 1.0, 2.0]
    cs = axc.contour(ur_z, uz_z, wake_z, levels=levels, colors="cyan", linewidths=0.9, alpha=0.85)
    axc.clabel(cs, fmt="%.2g", fontsize=7.5, inline=True)
    axc.axhline(ROTOR_EDGE_DELTA, color="white", ls="--", lw=1.1, alpha=0.9)
    axc.text(272.0, ROTOR_EDGE_DELTA + 0.25, "rotor edge (3.93δ)", color="white", fontsize=8.5)
    axc.axvline(304.0, color="white", ls=":", lw=0.8, alpha=0.6)
    axc.set_xlim(270, 350)
    axc.set_ylim(0, 8)
    axc.set_title(r"(c) Roughness zone: $\log_{10}|\mathrm{cross\ source}|$ + wake $|\boldsymbol{u}_h|$ contours", fontsize=11)
    axc.set_xlabel(r"$r/\delta$")
    axc.set_ylabel(r"$\zeta/\delta$")
    fig.colorbar(imc, ax=axc, label=r"$\log_{10}|(\boldsymbol{u}_h\!\cdot\!\nabla)\boldsymbol{u}_f+(\boldsymbol{u}_f\!\cdot\!\nabla)\boldsymbol{u}_h|$")

    for ax in axs.flat:
        ax.grid(alpha=0.12)
    fig.suptitle(r"Direct excitation vs roughness scattering mechanism ($Re_h=1000,\ N_z=64,\ \Delta r/\delta=0.5$)", fontsize=13.5)
    fig.savefig(ROOT / "mechanism_2d_fields.png", dpi=260)
    plt.close(fig)


def load_converged_direct():
    rows = read_csv(ROOT / "direct_convergence.csv")
    best = {}
    for re in (1000, 2000):
        sub = [r for r in rows if int(r["re"]) == re]
        # Highest N, then smallest dr
        sub.sort(key=lambda r: (int(r["N"]), -float(r["dr"])))
        rbest = sub[-1]
        best[re] = {
            "adj": float(rbest["adj_win360_384"]),
            "fit": float(rbest["fit_win360_384"]),
            "N": int(rbest["N"]),
            "dr": float(rbest["dr"]),
        }
    return best


def plot_direct_vs_scattering():
    amp = read_csv(REFINED / "amplitudes.csv")
    summ = read_csv(REFINED / "case_summary.csv")
    dir_conv = load_converged_direct()
    dir_re2000_curve = read_csv(ROOT / "direct_re2000_n128.csv")

    fig, ax = plt.subplots(1, 3, figsize=(15.6, 5.1), layout="constrained")

    # Left panel: true folded-back amplitudes on semilogy
    colors = {-8: "#d1495b", -11: "#117a65", -10: "#1769aa"}
    role_tag = {-8: "primary", -11: "inertial", -10: "resonant"}
    for nf in (-8, -11, -10):
        for re, ls in ((1000, "-"), (2000, "--")):
            rr = [r for r in amp if int(r["nf"]) == nf and int(r["re"]) == re]
            rr.sort(key=lambda r: float(r["r"]))
            x = np.array([float(r["r"]) for r in rr])
            scat = np.array([float(r["scat_adj_abs"]) for r in rr])
            near = np.array([float(r["near_adj_abs"]) for r in rr])
            wall = np.array([float(r["wall_adj_abs"]) for r in rr])
            ax[0].semilogy(x, scat, color=colors[nf], ls=ls, lw=2.0,
                           label=fr"scat ({role_tag[nf]}, $n_f={nf},\ Re_h={re}$)")
            ax[0].semilogy(x, near, color=colors[nf], ls=ls, lw=1.0, alpha=0.50)
            if nf == -8:
                ax[0].semilogy(x, wall, color="#2e8b57", ls=ls, lw=1.2, alpha=0.85,
                               label=fr"wall only ($n_f=-8,\ Re_h={re}$)")

    # Direct paths: Re=1000 from refined N=64 dr=0.5 (converged to 3.3%), Re=2000 from N=128 dr=0.5
    rr1000 = sorted([r for r in amp if int(r["nf"]) == -8 and int(r["re"]) == 1000], key=lambda r: float(r["r"]))
    ax[0].semilogy([float(r["r"]) for r in rr1000], [float(r["dir_adj_abs"]) for r in rr1000],
                   color="black", ls="-", lw=2.0, label=r"direct ($Re_h=1000,\ N_z=64$)")
    ax[0].semilogy([float(r["r"]) for r in dir_re2000_curve], [float(r["dir_adj_abs"]) for r in dir_re2000_curve],
                   color="black", ls="--", lw=2.0, label=r"direct ($Re_h=2000,\ N_z=128$)")

    ax[0].axvspan(360, 384, color="0.86", alpha=0.55, zorder=0, label="direct window [360, 384]")
    ax[0].axvspan(396, 420, color="#c8e6c9", alpha=0.55, zorder=0, label="clean scat window [396, 420]")
    ax[0].set_xlabel(r"$r/\delta$")
    ax[0].set_ylabel(r"$|A_{\rm fold}(r_*=348\delta)|$")
    ax[0].set_title(r"Folded-back Type-I amplitudes (adjoint)")
    ax[0].set_ylim(1e-9, 1e-1)
    ax[0].legend(fontsize=6.4, ncol=1, frameon=True, framealpha=0.90, loc="center right")

    # Middle panel: global HLNS h*/delta vs finite-Gaussian local 1D h*/delta on semilogy
    for nf in (-8, -11, -10):
        c = colors[nf]
        res = [1000, 2000]
        h_glob = []
        h_loc = []
        for re in res:
            row = next(r for r in summ if int(r["nf"]) == nf and int(r["re"]) == re)
            scat_w = float(row["scat_adj_win"])
            dir_w = dir_conv[re]["adj"]
            h_glob.append(ROUGH_HEIGHT_REF * dir_w / scat_w)
            h_loc.append(float(row["hstar_local"]))
        ax[1].semilogy(res, h_glob, "-o", color=c, lw=2.1, ms=7,
                       label=fr"Global HLNS ({role_tag[nf]}, $n_f={nf}$)")
        ax[1].semilogy(res, h_loc, "--s", color=c, lw=1.4, ms=6.5, mfc="white",
                       label=fr"Local 1D Gaussian ($n_f={nf}$)")
        for re, hg, hl in zip(res, h_glob, h_loc):
            yoff = 6 if nf == -8 else (-14 if nf == -11 else -13)
            ax[1].annotate(f"{hg:.2e}", (re, hg), textcoords="offset points",
                           xytext=(6 if re == 1000 else -46, yoff),
                           fontsize=7.5, color=c, fontweight="bold")
    ax[1].set_xticks([1000, 2000])
    ax[1].set_xlim(820, 2180)
    ax[1].set_ylim(1e-9, 2e-4)
    ax[1].set_xlabel(r"$Re_h$")
    ax[1].set_ylabel(r"$h^*/\delta$")
    ax[1].set_title(r"Critical roughness height (Global vs Local 1D)")
    ax[1].legend(fontsize=6.9, frameon=True, framealpha=0.90, loc="lower left")

    # Right panel: arrival-normalized scattering sensitivity on clean [396, 420] window
    for nf in (-8, -11, -10):
        c = colors[nf]
        res = [1000, 2000]
        vals = []
        for re in res:
            row = next(r for r in summ if int(r["nf"]) == nf and int(r["re"]) == re)
            val = float(row["sens_adj_win"])
            vals.append(val)
            ax[2].annotate(f"{val:.3f}", (re, val), textcoords="offset points",
                           xytext=(6 if re == 1000 else -34, 6 if nf != -11 else -13), fontsize=8.0, color=c, fontweight="bold")
        ax[2].semilogy(res, vals, "-o", color=c, lw=2.1, ms=7, label=fr"$n_f={nf}$ ({role_tag[nf]})")
    ax[2].set_xticks([1000, 2000])
    ax[2].set_xlim(820, 2180)
    ax[2].set_ylim(0.1, 20.0)
    ax[2].set_xlabel(r"$Re_h$")
    ax[2].set_ylabel(r"$|A_{\rm scat}| / |U_{\rm edge}|$")
    ax[2].set_title("Arrival sensitivity (clean plateau [396, 420])")
    ax[2].legend(fontsize=8.3, frameon=False, loc="upper right")

    for a in ax:
        a.grid(alpha=0.22, which="both")
    fig.suptitle(r"Direct vs roughness-scattering competition (post-wake [396, 420] scat & converged direct)", fontsize=13)
    fig.savefig(ROOT / "direct_vs_scattering_gap.png", dpi=260)
    plt.close(fig)


def plot_boundary_layer_profiles():
    fields = read_csv(REFINED / "fields_re1000_nf-8.csv")
    source = read_csv(REFINED / "source_fields_re1000_nf-8.csv")

    frows = sorted([r for r in fields if r["field"] == "incident" and abs(float(r["r"]) - 304.0) < 1e-8],
                   key=lambda r: float(r["zeta_over_delta"]))
    crows = sorted([r for r in source if r["field"] == "cross_source" and abs(float(r["r"]) - 304.0) < 1e-8],
                   key=lambda r: float(r["zeta_over_delta"]))
    wrows = sorted([r for r in source if r["field"] == "roughness_wake" and abs(float(r["r"]) - 304.0) < 1e-8],
                   key=lambda r: float(r["zeta_over_delta"]))

    zf = np.array([float(r["zeta_over_delta"]) for r in frows])
    uf = np.array([float(r["value"]) for r in frows])
    zc = np.array([float(r["zeta_over_delta"]) for r in crows])
    vc = np.array([float(r["value"]) for r in crows])
    zw = np.array([float(r["zeta_over_delta"]) for r in wrows])
    vw = np.array([float(r["value"]) for r in wrows])

    fig, ax = plt.subplots(figsize=(7.4, 5.4), layout="constrained")
    ax.semilogy(zw, np.maximum(vw, 1e-14), color="#0b3c6d", ls="-", lw=2.1,
                label=r"Roughness steady wake $|\boldsymbol{u}_h|$")
    ax.semilogy(zf, np.maximum(uf, 1e-14), color="#e67e22", ls="--", lw=2.2,
                label=r"Incident long wave $|\hat v_f|$")
    ax.semilogy(zc, np.maximum(vc, 1e-14), color="#c0392b", ls="-", lw=2.6,
                label=r"Volume cross source $|(\boldsymbol{u}_h\!\cdot\!\nabla)\boldsymbol{u}_f + (\boldsymbol{u}_f\!\cdot\!\nabla)\boldsymbol{u}_h|$")

    ax.axvline(TYPE_I_PEAK_DELTA, color="#2c3e50", ls="--", lw=1.2, alpha=0.85,
               label=fr"Type-I peak ($\zeta/\delta={TYPE_I_PEAK_DELTA:.2f}$)")
    ax.axvline(ROTOR_EDGE_DELTA, color="#16a085", ls="-.", lw=1.3, alpha=0.9,
               label=fr"Rotor layer edge ($\zeta/\delta={ROTOR_EDGE_DELTA:.2f}$)")

    ax.set_xlim(0, 6.0)
    ax.set_ylim(1e-5, 1e1)
    ax.set_xlabel(r"Wall-normal coordinate $\zeta/\delta$")
    ax.set_ylabel("Amplitude (dimensionless)")
    ax.set_title(r"Boundary-layer overlap at roughness center $r/\delta=304$ ($Re_h=1000,\ n_f=-8$)")
    ax.legend(frameon=True, framealpha=0.9, fontsize=8.5, loc="lower right")
    ax.grid(alpha=0.22, which="both")
    fig.savefig(ROOT / "boundary_layer_source_profiles.png", dpi=260)
    plt.close(fig)


if __name__ == "__main__":
    plot_mechanism_2d()
    plot_direct_vs_scattering()
    plot_boundary_layer_profiles()
    print("refined plots written successfully")
