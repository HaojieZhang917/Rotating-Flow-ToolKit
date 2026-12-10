#!/usr/bin/env python3
"""
Generate Figures 8-9 and 12-16 of the unified JFM-grade figure suite in notes/figs/:
  - fig08_cavity_2d_benchmark.png
  - fig09_nearwall_and_modal_profiles.png
  - fig12_competition_and_multimode.png
  - fig13_unmodulated_width_scaling.png
  - fig14_dominance_regime_map.png
  - fig15_two_stage_decoupling.png
  - fig16_turbulent_baseflow_check.png
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from jfm_plot_style import (
    AMBER,
    BLACK,
    BORDER,
    CMAP_AMP,
    CMAP_WAVE,
    CORAL,
    CRIMSON,
    DELTA_UM,
    FIGS,
    NAVY,
    RESULTS,
    SHADE,
    SHADE_DARK,
    SLATE,
    STEEL,
    TEAL,
    VIOLET,
    add_micron_axis,
    draw_cavity_walls,
    load_fast_2d,
    read_dict_csv,
    sci_tex,
    set_jfm_style,
    style_axes,
)


# ---------------------------------------------------------------------------
# Figure 8 (Guide Fig. 7): 2D full-cavity benchmark (Re_h=1000 vs Re_h=2000)
#   Unified log10|v/(Omega*delta)| amplitude layout across all 3 columns:
#   Col 0: Path 1 direct smooth short wave (n_f=+16, full cavity, [-10.5, -2.0])
#   Col 1: Path 2 Step 1 incident long wave (n_f=-8, full cavity, [-5.0, -1.4])
#   Col 2: Path 2 Step 3 scattered target wave (n_out=+16, rotor layer zoom, [-5.5, -1.5])
# ---------------------------------------------------------------------------
def make_fig08():
    audit_dir = RESULTS / "hlns_direct_vs_scattering" / "modal_audit"
    configs = [
        (1000, 64, ("(a)", "(b)", "(c)"), r"$|A_{\mathrm{dir}}|=1.03\times 10^{-6}$"),
        (2000, 96, ("(d)", "(e)", "(f)"), r"$|A_{\mathrm{dir}}|=2.21\times 10^{-9}$（降 $467\times$）"),
    ]
    VMIN_DIR, VMAX_DIR = -10.5, -2.0
    VMIN_INC, VMAX_INC = -5.0, -1.4
    VMIN_ROT, VMAX_ROT = -5.5, -1.5
    r_lo, r_hi = 220.0, 480.0
    rz_lo, rz_hi = 280.0, 460.0
    z_zoom_max = 7.0

    def style_labels(txts, halo=True, alpha=0.82):
        for t in txts:
            t.set_rotation(0)
            if halo:
                t.set_bbox(dict(boxstyle="round,pad=0.07", fc="white", ec="none", alpha=alpha))

    fig = plt.figure(figsize=(11.9, 6.05))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.0, 1.0, 0.055],
                          left=0.064, right=0.940, top=0.940, bottom=0.100,
                          hspace=0.28, wspace=0.15)
    axs = np.array([[fig.add_subplot(gs[r, c]) for c in range(3)] for r in range(2)])
    cax0 = fig.add_subplot(gs[2, 0])
    cax1 = fig.add_subplot(gs[2, 1])
    cax2 = fig.add_subplot(gs[2, 2])

    im_dir = None
    im_inc = None
    im_rot = None

    for row, (re_val, nz_val, tags, dir_badge) in enumerate(configs):
        tag = f"re{re_val}_n{nz_val}_nf-8"
        meta = read_dict_csv(audit_dir / f"{tag}_meta.csv")[0]
        ur, uz, cols_2d = load_fast_2d(audit_dir / f"{tag}_2d_fields.csv")
        m_dir, m_inc, m_tot, m_t1 = cols_2d[0], cols_2d[1], cols_2d[2], cols_2d[3]

        Z = float(meta["Z"])
        uz_n = uz / Z
        zr_d = float(meta["zr_delta"])
        zr_n = zr_d / Z
        zs_n = float(meta["zs_delta"]) / Z
        r_I = float(meta["r_neutral"])
        zeta_dag = float(meta["zeta_dag"])

        def style_full(ax, title_str, has_roughness):
            style_axes(ax, grid=False)
            ax.axhline(zr_n, color=TEAL, ls="--", lw=0.9, alpha=0.90, zorder=5)
            ax.axhline(zs_n, color=SLATE, ls=":", lw=0.85, alpha=0.85, zorder=5)
            draw_cavity_walls(ax, ur[0], ur[-1], 1.0, has_roughness=has_roughness, normalized_z=True)
            ax.set_yticks([0.0, 0.25, 0.50, 0.75, 1.0])
            ax.set_xlim(r_lo, r_hi)
            ax.set_title(title_str, loc="left", pad=5)
            if row == 1:
                ax.set_xlabel(r"无量纲半径 $r/\delta$")

        # ---- Col 0: Path 1 direct smooth short wave (log10|v_dir|, [-10.5, -2.0]) ----
        ax0 = axs[row, 0]
        log_dir = np.log10(np.clip(m_dir, 10.0 ** (VMIN_DIR - 1.5), 10.0 ** VMAX_DIR))
        im_dir = ax0.imshow(
            np.clip(log_dir, VMIN_DIR, VMAX_DIR),
            extent=[ur[0], ur[-1], uz_n[0], uz_n[-1]], origin="lower", aspect="auto",
            interpolation="bicubic", cmap=CMAP_AMP, vmin=VMIN_DIR, vmax=VMAX_DIR, zorder=1,
        )
        cs_dark_lo = ax0.contour(ur, uz_n, log_dir, levels=[-9.0],
                                 colors="#FFFFFF", linestyles="solid", linewidths=0.52, alpha=0.80, zorder=3)
        cs_mid = ax0.contour(ur, uz_n, log_dir, levels=[-8.0, -7.0, -6.0, -5.0],
                             colors="#1E293B", linestyles="solid", linewidths=0.46, alpha=0.65, zorder=3)
        cs_dark_hi = ax0.contour(ur, uz_n, log_dir, levels=[-4.0, -3.0],
                                 colors="#FFFFFF", linestyles="solid", linewidths=0.56, alpha=0.84, zorder=3)
        if row == 0:
            lbl_lo = ax0.clabel(cs_dark_lo, levels=[-9.0], fmt="%.0f", fontsize=6.5, inline=True,
                                inline_spacing=2, manual=[(256.0, 0.56)])
            lbl_md = ax0.clabel(cs_mid, levels=[-7.0, -5.0], fmt="%.0f", fontsize=6.5, inline=True,
                                inline_spacing=2, manual=[(304.0, 0.22), (304.0, 0.52), (448.0, 0.06)])
            lbl_hi = ax0.clabel(cs_dark_hi, levels=[-3.0], fmt="%.0f", fontsize=6.5, inline=True,
                                inline_spacing=2, manual=[(304.0, 0.79)])
        else:
            lbl_lo = ax0.clabel(cs_dark_lo, levels=[-9.0], fmt="%.0f", fontsize=6.5, inline=True,
                                inline_spacing=2, manual=[(304.0, 0.23)])
            lbl_md = ax0.clabel(cs_mid, levels=[-7.0, -5.0], fmt="%.0f", fontsize=6.5, inline=True,
                                inline_spacing=2, manual=[(304.0, 0.45), (304.0, 0.67), (448.0, 0.045)])
            lbl_hi = ax0.clabel(cs_dark_hi, levels=[-3.0], fmt="%.0f", fontsize=6.5, inline=True,
                                inline_spacing=2, manual=[(304.0, 0.85)])
        style_labels(lbl_lo, halo=False)
        style_labels(lbl_md, halo=True, alpha=0.80)
        style_labels(lbl_hi, halo=False)
        ax0.axvline(r_I, color="#E2E8F0", ls=":", lw=0.85, alpha=0.75, zorder=4)
        style_full(ax0, fr"{tags[0]} 路径① 直接短波 ($n_f=+16$)", has_roughness=False)
        ax0.set_ylabel(fr"$Re_h={re_val}\ (H={Z:.1f}\delta)$" + "\n" + r"$\zeta/H$")
        if row == 0:
            tag_w = dict(boxstyle="round,pad=0.06", fc="white", ec="none", alpha=0.84)
            ax0.text(225.0, zr_n + 0.045, r"$\zeta_r$", fontsize=7.4, color=TEAL, bbox=tag_w, zorder=8)
            ax0.text(225.0, zs_n - 0.080, r"$\zeta_s$", fontsize=7.4, color=SLATE, bbox=tag_w, zorder=8)
            ax0.text(r_I + 8.0, 0.38, r"$r_{\mathrm{I}}$", fontsize=7.3, color=SLATE, bbox=tag_w, zorder=8)
        ax0.text(474.0, 0.68, dir_badge, ha="right", va="center", fontsize=7.2, color=BLACK,
                 bbox=dict(boxstyle="round,pad=0.16", fc="white", ec=BORDER, lw=0.45, alpha=0.90), zorder=8)

        # ---- Col 1: Path 2 Step 1 incident long wave (log10|v_f|, [-5.0, -1.4]) ----
        ax1 = axs[row, 1]
        log_inc = np.log10(np.clip(m_inc, 10.0 ** (VMIN_INC - 1.5), 10.0 ** VMAX_INC))
        im_inc = ax1.imshow(
            np.clip(log_inc, VMIN_INC, VMAX_INC),
            extent=[ur[0], ur[-1], uz_n[0], uz_n[-1]], origin="lower", aspect="auto",
            interpolation="bicubic", cmap=CMAP_AMP, vmin=VMIN_INC, vmax=VMAX_INC, zorder=1,
        )
        cs_il = ax1.contour(ur, uz_n, log_inc, levels=[-4.5],
                            colors="#FFFFFF", linestyles="solid", linewidths=0.50, alpha=0.78, zorder=3)
        cs_im = ax1.contour(ur, uz_n, log_inc, levels=[-4.0, -3.5, -3.0, -2.5],
                            colors="#1E293B", linestyles="solid", linewidths=0.46, alpha=0.65, zorder=3)
        cs_ih = ax1.contour(ur, uz_n, log_inc, levels=[-2.0],
                            colors="#FFFFFF", linestyles="solid", linewidths=0.56, alpha=0.84, zorder=3)
        if row == 0:
            lbl_im = ax1.clabel(cs_im, levels=[-4.0, -3.5, -3.0], fmt="%.1f", fontsize=6.4, inline=True,
                                inline_spacing=2, manual=[(356.0, 0.45), (320.0, 0.45), (278.0, 0.45)])
            lbl_ih = ax1.clabel(cs_ih, levels=[-2.0], fmt="%.1f", fontsize=6.4, inline=True,
                                inline_spacing=2, manual=[(285.0, 0.85)])
            style_labels(lbl_im, halo=True, alpha=0.82)
            style_labels(lbl_ih, halo=False)
        else:
            lbl_il = ax1.clabel(cs_il, levels=[-4.5], fmt="%.1f", fontsize=6.4, inline=True,
                                inline_spacing=2, manual=[(393.0, 0.45)])
            lbl_im = ax1.clabel(cs_im, levels=[-4.0, -3.5, -3.0], fmt="%.1f", fontsize=6.4, inline=True,
                                inline_spacing=2, manual=[(346.0, 0.45), (303.0, 0.45), (265.0, 0.56)])
            lbl_ih = ax1.clabel(cs_ih, levels=[-2.0], fmt="%.1f", fontsize=6.4, inline=True,
                                inline_spacing=2, manual=[(285.0, 0.89)])
            style_labels(lbl_il, halo=False)
            style_labels(lbl_im, halo=True, alpha=0.82)
            style_labels(lbl_ih, halo=False)
        ax1.axvline(304.0, color=SLATE, ls=":", lw=0.75, alpha=0.65, zorder=4)
        style_full(ax1, fr"{tags[1]} 路径②第1步 入射长波 ($n_f=-8$)", has_roughness=True)
        ax1.set_yticklabels([])

        # ---- Col 2: Path 2 Step 3 scattered target wave (log10|v_tot| + pure Type-I contours) ----
        ax2 = axs[row, 2]
        rm_z = (ur >= rz_lo) & (ur <= rz_hi)
        zm_z = uz <= z_zoom_max
        ur_z = ur[rm_z]
        uz_z = uz[zm_z]
        log_tot_z = np.log10(np.clip(m_tot[np.ix_(zm_z, rm_z)], 10.0 ** (VMIN_ROT - 1.5), 10.0 ** VMAX_ROT))
        log_t1_z = np.log10(np.clip(m_t1[np.ix_(zm_z, rm_z)], 1e-10, 1.0))

        im_rot = ax2.imshow(
            np.clip(log_tot_z, VMIN_ROT, VMAX_ROT),
            extent=[ur_z[0], ur_z[-1], uz_z[0], uz_z[-1]], origin="lower", aspect="auto",
            interpolation="bicubic", cmap=CMAP_AMP, vmin=VMIN_ROT, vmax=VMAX_ROT, zorder=1,
        )
        # Thin solid contours of full Step-3 scattered field log10|v_tot|
        ax2.contour(ur_z, uz_z, log_tot_z, levels=[-5.0, -2.0],
                    colors="#FFFFFF", linestyles="solid", linewidths=0.48, alpha=0.70, zorder=3)
        ax2.contour(ur_z, uz_z, log_tot_z, levels=[-4.5, -4.0, -3.5, -3.0, -2.5],
                    colors="#1E293B", linestyles="solid", linewidths=0.42, alpha=0.55, zorder=3)
        # Bold charcoal-black dashed contours of adjoint-reconstructed pure Type-I mode log10|v_I|
        cs_t1 = ax2.contour(ur_z, uz_z, log_t1_z, levels=[-4.0, -3.0, -2.0],
                            colors=BLACK, linestyles="--", linewidths=1.25, alpha=0.95, zorder=4)
        t1_manual = [(375.0, 2.95), (424.0, 2.75), (450.0, 1.85)] if row == 0 else [(396.0, 2.65), (446.0, 2.35)]
        t1_lvls = [-4.0, -3.0, -2.0] if row == 0 else [-4.0, -3.0]
        lbl_t1 = ax2.clabel(cs_t1, levels=t1_lvls, fmt="%.0f", fontsize=6.6, inline=True,
                            inline_spacing=2, manual=t1_manual)
        style_labels(lbl_t1, halo=True, alpha=0.88)
        ax2.axhline(zr_d, color=TEAL, ls="--", lw=1.05, alpha=0.95, zorder=5)
        ax2.axhline(zeta_dag, color=AMBER, ls=":", lw=1.05, alpha=0.95, zorder=5)
        ax2.axvline(r_I, color="#E2E8F0", ls=":", lw=0.95, alpha=0.85, zorder=5)
        # Solid rotor wall strip + active roughness patch
        ax2.add_patch(
            Rectangle((rz_lo, -0.36), rz_hi - rz_lo, 0.36,
                      facecolor="#E2E8F0", edgecolor=BORDER, lw=0.75, zorder=6)
        )
        ax2.plot([rz_lo, rz_hi], [0.0, 0.0], color=BORDER, lw=0.85, zorder=7)
        ax2.plot([294.0, 314.0], [0.0, 0.0], color=CRIMSON, lw=2.8, solid_capstyle="butt", zorder=9)
        style_axes(ax2, grid=False)
        ax2.set_xlim(rz_lo, rz_hi)
        ax2.set_ylim(-0.36, z_zoom_max)
        ax2.set_yticks([0.0, 2.0, 4.0, 6.0])
        ax2.yaxis.tick_right()
        ax2.yaxis.set_label_position("right")
        ax2.set_ylabel(r"转盘层 $\zeta/\delta$")
        ax2.set_title(fr"{tags[2]} 路径②第3步 散射波 ($n_{{\mathrm{{out}}}}=+16$)", loc="left", pad=5)
        if row == 0:
            tag_bg = dict(boxstyle="round,pad=0.06", fc="white", ec="none", alpha=0.84)
            ax2.text(283.0, zr_d + 0.34, fr"$\zeta_r={zr_d:.1f}\delta$", fontsize=6.9, color=TEAL, bbox=tag_bg, zorder=8)
            ax2.text(283.0, zeta_dag + 0.34, fr"$\zeta^\dagger={zeta_dag:.2f}\delta$", fontsize=6.8, color=AMBER, bbox=tag_bg, zorder=8)
            ax2.text(r_I + 3.0, 6.20, fr"$r_{{\mathrm{{I}}}}={r_I:.1f}\delta$", fontsize=7.0, color=SLATE, bbox=tag_bg, zorder=8)
        if row == 1:
            ax2.set_xlabel(r"无量纲半径 $r/\delta$")

    cb0 = fig.colorbar(im_dir, cax=cax0, orientation="horizontal")
    cb0.set_ticks([-10, -8, -6, -4, -2])
    cb0.set_label(r"(a, d) 直接路径 $\log_{10}|\hat{v}_{\mathrm{dir}}/(\Omega\delta)|$", fontsize=7.9)

    cb1 = fig.colorbar(im_inc, cax=cax1, orientation="horizontal")
    cb1.set_ticks([-5.0, -4.0, -3.0, -2.0])
    cb1.set_label(r"(b, e) 入射长波 $\log_{10}|\hat{v}_f/(\Omega\delta)|$", fontsize=7.9)

    cb2 = fig.colorbar(im_rot, cax=cax2, orientation="horizontal")
    cb2.set_ticks([-5.5, -4.5, -3.5, -2.5, -1.5])
    cb2.set_label(r"(c, f) 散射总场 $\log_{10}|\hat{v}_{\mathrm{tot}}/(\Omega\delta)|$（黑虚线：纯 Type-I）", fontsize=7.7)

    out = FIGS / "fig08_cavity_2d_benchmark.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# Figure 9: Near-wall cross forcing zoom, 1D overlap, & multi-station profiles
# ---------------------------------------------------------------------------
def make_fig09():
    audit_dir = RESULTS / "hlns_direct_vs_scattering" / "modal_audit"
    tag = "re1000_n64_nf-8"
    meta = read_dict_csv(audit_dir / f"{tag}_meta.csv")[0]
    ur_z, uz_z, cols_zoom = load_fast_2d(audit_dir / f"{tag}_zoom_source.csv")
    m_cross, m_wake, _ = cols_zoom
    ov = read_dict_csv(audit_dir / f"{tag}_r304_overlap.csv")
    st_prof = read_dict_csv(audit_dir / f"{tag}_station_profiles.csv")

    zr = float(meta["zr_delta"])
    zeta_dag = float(meta["zeta_dag"])

    fig, (axa, axb, axc) = plt.subplots(1, 3, figsize=(11.0, 3.65), layout="constrained",
                                        gridspec_kw={"width_ratios": [1.15, 0.98, 0.98]})

    # (a) Near-wall 2D cross-forcing zoom
    style_axes(axa, grid=False)
    rmask = (ur_z >= 274.0) & (ur_z <= 346.0)
    zmask = uz_z <= 6.0
    urz, uzz = ur_z[rmask], uz_z[zmask]
    cross_norm = m_cross[np.ix_(zmask, rmask)] / np.max(m_cross[np.ix_(zmask, rmask)])
    wake_norm = m_wake[np.ix_(zmask, rmask)] / np.max(m_wake[np.ix_(zmask, rmask)])

    imc = axa.imshow(
        cross_norm,
        extent=[urz[0], urz[-1], uzz[0], uzz[-1]], origin="lower", aspect="auto",
        interpolation="bicubic", cmap=CMAP_AMP, vmin=0.0, vmax=1.0, zorder=1,
    )
    cs = axa.contour(urz, uzz, wake_norm, levels=[0.25, 0.55, 0.85], colors=BLACK, linewidths=1.10, zorder=3)
    lbl_w = axa.clabel(cs, fmt="%.2f", fontsize=7.0, inline=True,
                       manual=[(315.0, 2.58), (334.0, 0.56), (318.0, 0.96)])
    for t in lbl_w:
        t.set_rotation(0)
        t.set_bbox(dict(boxstyle="round,pad=0.06", fc="white", ec="none", alpha=0.84))
    axa.axhline(zeta_dag, color="#F59E0B", ls="--", lw=1.40, zorder=4, label=fr"$\zeta^\dagger={zeta_dag:.2f}\delta$")
    axa.axhline(zr, color="#2DD4BF", ls=":", lw=1.35, zorder=4, label=fr"$\zeta_r={zr:.2f}\delta$")
    axa.plot([294.0, 314.0], [0.0, 0.0], color=CRIMSON, lw=2.8, zorder=6)
    axa.set_xlim(274.0, 346.0)
    axa.set_ylim(-0.25, 6.0)
    axa.set_xlabel(r"无量纲半径 $r/\delta$")
    axa.set_ylabel(r"法向坐标 $\zeta/\delta$")
    axa.set_title(r"(a) 近壁体积交叉源 $|\boldsymbol{f}_{\mathrm{vol}}|/\max$ 与尾迹", loc="left")
    axa.legend(loc="upper right", frameon=True, edgecolor="none", facecolor="white", framealpha=0.88, fontsize=7.4)
    fig.colorbar(imc, ax=axa, fraction=0.044, pad=0.02)

    # (b) 1D wall-normal overlap at r0 = 304 delta
    style_axes(axb, grid=True)
    z = np.array([float(x["zeta_over_delta"]) for x in ov])
    m6 = z <= 6.0
    zm = z[m6]
    def norm6(key):
        arr = np.array([float(x[key]) for x in ov])[m6]
        return arr / np.max(arr)

    n_cross = norm6("cross_source_mag")
    axb.fill_between(zm, 0.0, n_cross, color=CRIMSON, alpha=0.10, zorder=1)
    axb.plot(zm, n_cross, color=CRIMSON, lw=2.0, label=r"体积交叉源 $|\boldsymbol{f}_{\mathrm{vol}}|$")
    axb.plot(zm, norm6("adj_vel_norm"), color=VIOLET, ls="--", lw=1.7, label=r"伴随核 $|\boldsymbol{u}^\dagger|$ ($\zeta^\dagger=2.04\delta$)")
    axb.plot(zm, norm6("rough_wake_mag"), color=NAVY, ls="-.", lw=1.55, label=r"定常尾迹 $|\boldsymbol{u}_h|$")
    axb.plot(zm, norm6("v_inc_abs"), color=SLATE, ls=":", lw=1.5, label=r"到达长波 $|\hat{v}_f|$")
    axb.axvline(zr, color=TEAL, ls=":", lw=1.0)
    axb.set_xlim(0.0, 6.0)
    axb.set_ylim(0.0, 1.28)
    axb.set_xlabel(r"法向坐标 $\zeta/\delta$")
    axb.set_ylabel("归一化幅值")
    axb.set_title(r"(b) $r_0=304\delta$ 处边界层法向重叠", loc="left")
    axb.legend(loc="upper center", ncol=2, frameon=False, fontsize=6.7)

    # (c) Multi-station axial velocity profiles (zero insets)
    style_axes(axc, grid=True)
    st_styles = [(316.0, SLATE), (360.0, TEAL), (408.0, NAVY)]
    xmax = 0.0
    for rst, col in st_styles:
        srows = sorted([x for x in st_prof if abs(float(x["r"]) - rst) < 1e-6],
                       key=lambda x: float(x["zeta_over_delta"]))
        zz = np.array([float(x["zeta_over_delta"]) for x in srows])
        vt = np.array([float(x["v_tot_abs"]) for x in srows]) * 1e3
        vt1 = np.array([float(x["v_type1_abs"]) for x in srows]) * 1e3
        z8 = zz <= 8.0
        xmax = max(xmax, float(np.max(vt[z8])), float(np.max(vt1[z8])))
        axc.plot(vt[z8], zz[z8], color=col, lw=1.8, label=fr"$r={int(rst)}\delta$ HLNS")
        step = max(1, int(np.sum(z8) // 13))
        axc.plot(vt1[z8], zz[z8], color=col, ls="none", marker="o", ms=3.5, mfc="white",
                 markevery=step, label=fr"$r={int(rst)}\delta$ Type-I" if rst == 408.0 else None)

    axc.axhline(zr, color=TEAL, ls=":", lw=1.0)
    axc.set_xlim(0.0, xmax * 1.08)
    axc.set_ylim(0.0, 8.0)
    axc.set_xlabel(r"周向速度幅值 $|\hat{v}| \times 10^3$")
    axc.set_ylabel(r"法向坐标 $\zeta/\delta$")
    axc.set_title("(c) 多站位轴向模态重构对比", loc="left")
    axc.legend(loc="upper right", frameon=False, fontsize=7.2)

    out = FIGS / "fig09_nearwall_and_modal_profiles.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# Figure 12: Quantitative competition, converged channels, Nz check & multi-mode
# ---------------------------------------------------------------------------
def make_fig12():
    amp = read_dict_csv(RESULTS / "hlns_direct_vs_scattering" / "refined" / "amplitudes.csv")
    d128 = read_dict_csv(RESULTS / "hlns_direct_vs_scattering" / "direct_re2000_n128.csv")
    dconv = read_dict_csv(RESULTS / "hlns_direct_vs_scattering" / "direct_convergence.csv")
    sconv = read_dict_csv(RESULTS / "jfm_audit_supplements" / "re2000_scattering_nz_convergence.csv")
    allch = read_dict_csv(RESULTS / "jfm_audit_supplements" / "re2000_all_channels_converged.csv")
    summ = read_dict_csv(RESULTS / "hlns_direct_vs_scattering" / "refined" / "case_summary.csv")
    inert = read_dict_csv(RESULTS / "hlns_roughness_closure" / "inertial_closure_nf-11.csv")
    mm1d = read_dict_csv(RESULTS / "jfm_audit_supplements" / "multimode_1d_ridge.csv")
    mm2d = read_dict_csv(RESULTS / "jfm_audit_supplements" / "second_mode_2d_hlns.csv")
    rpos = read_dict_csv(RESULTS / "jfm_audit_supplements" / "roughness_position_scan.csv")

    fig, axs = plt.subplots(2, 2, figsize=(10.5, 7.1), layout="constrained")
    axa, axb, axc, axd = axs[0, 0], axs[0, 1], axs[1, 0], axs[1, 1]

    # (a) WKB-folded downstream amplitudes (6 clean curves: Re=1000 & Re=2000 for n_f=-8 scat, wall, direct)
    style_axes(axa, grid=True)
    axa.axvspan(396.0, 420.0, color=SHADE, alpha=0.80, zorder=0, label=r"提取窗 $[396,420]\delta$")
    for re, col in ((1000, NAVY), (2000, CRIMSON)):
        sub = sorted([x for x in amp if int(x["nf"]) == -8 and int(x["re"]) == re],
                     key=lambda x: float(x["r"]))
        r = np.array([float(x["r"]) for x in sub])
        axa.semilogy(r, [float(x["scat_adj_abs"]) for x in sub], color=col, lw=1.9,
                     label=fr"散射 $n_f=-8$ ($Re_h={re}$)")
        axa.semilogy(r, [float(x["wall_adj_abs"]) for x in sub], color=col, ls="--", lw=1.25, alpha=0.85,
                     label=fr"壁面滑移项 ($Re_h={re}$)")
        if re == 1000:
            axa.semilogy(r, [float(x["dir_adj_abs"]) for x in sub], color=col, ls="-.", lw=1.45,
                         label=r"直接路径 ($Re_h=1000$)")
    axa.semilogy([float(x["r"]) for x in d128], [float(x["dir_adj_abs"]) for x in d128],
                 color=CRIMSON, ls="-.", lw=1.45, label=r"直接路径 ($Re_h=2000,\ N_z=128$)")
    axa.set_xlim(348.0, 420.0)
    axa.set_ylim(1e-9, 1e-3)
    axa.set_xlabel(r"无量纲半径 $r/\delta$")
    axa.set_ylabel(r"WKB 折回幅值 $|A_{\mathrm{fold}}(r_*=348\delta)|$")
    axa.set_title("(a) 折回模态幅值竞争对比", loc="left")
    axa.legend(loc="center right", bbox_to_anchor=(0.99, 0.42), frameon=True, edgecolor="none",
               facecolor="white", framealpha=0.88, fontsize=7.0)

    # (b) Converged critical roughness heights across channels
    style_axes(axb, grid=True)
    def pick_allch(re_v, nf_v, cfg):
        return next(x for x in allch if int(x["re"]) == re_v and int(x["nf"]) == nf_v and x["config"] == cfg and int(x["Nz"]) == 72)

    h8_1000 = float(pick_allch(1000, -8, "r0_304")["hstar_NL_396_420"])
    h8_2000 = float(next(x for x in sconv if int(x["Nz"]) == 96)["hstar_NL"])
    h11_1000 = float(pick_allch(1000, -11, "ray_aligned")["hstar_NL_432_456"])
    h11_2000 = float(pick_allch(2000, -11, "ray_aligned")["hstar_NL_432_456"])
    h10_1000 = float(pick_allch(1000, -10, "r0_304")["hstar_NL_396_420"])
    h10_2000 = float(pick_allch(2000, -10, "r0_304")["hstar_NL_396_420"])
    h11w_1000 = float(next(x for x in inert if int(x["re"]) == 1000 and x["config"] == "extended_ring_Wf45")["hstar_NL"])
    h11w_2000 = float(next(x for x in inert if int(x["re"]) == 2000 and x["config"] == "extended_ring_Wf45")["hstar_NL"])

    hl_8_1 = float(next(x for x in summ if int(x["re"]) == 1000 and int(x["nf"]) == -8)["hstar_local"])
    hl_8_2 = float(next(x for x in summ if int(x["re"]) == 2000 and int(x["nf"]) == -8)["hstar_local"])

    res = [1000, 2000]
    axb.semilogy(res, [h8_1000, h8_2000], "-o", color=CRIMSON, lw=2.0, ms=6.0,
                 label=fr"$n_f=-8$ 亚临界 ($165.0\times$)")
    axb.semilogy(res, [hl_8_1, hl_8_2], "--o", color=SLATE, lw=1.4, ms=5.0, mfc="white",
                 label=r"$n_f=-8$ 1D 高斯理论")
    axb.semilogy(res, [h11_1000, h11_2000], "-s", color=TEAL, lw=1.9, ms=5.8,
                 label=fr"$n_f=-11$ 对准 ($253.6\times$)")
    axb.semilogy(res, [h11w_1000, h11w_2000], "-.^", color=TEAL, lw=1.5, ms=5.6, mfc="white",
                 label=fr"$n_f=-11$ 宽环带 ($264.6\times$)")
    axb.semilogy(res, [h10_1000, h10_2000], "-D", color=AMBER, lw=1.8, ms=5.5,
                 label=fr"$n_f=-10$ 三波共振 ($56.5\times$)")

    axb.text(1040, h8_1000 * 0.52, fr"${sci_tex(h8_1000, 2)}$", fontsize=7.6, color=CRIMSON)
    axb.text(1940, h8_2000 * 0.62, fr"${sci_tex(h8_2000, 2)}$", ha="right", fontsize=7.6, color=CRIMSON)
    axb.text(1950, h11_2000 * 1.48, fr"${sci_tex(h11_2000, 2)}$", ha="right", fontsize=7.6, color=TEAL)
    axb.text(1950, h10_2000 * 0.48, fr"${sci_tex(h10_2000, 2)}$", ha="right", fontsize=7.6, color=AMBER)

    axb.set_xticks(res)
    axb.set_xlim(850, 2150)
    axb.set_ylim(8e-9, 2e-4)
    axb.set_xlabel(r"盘隙雷诺数 $Re_h$")
    axb.set_ylabel(r"临界粗糙高度 $h^*_{\mathrm{NL}}/\delta$")
    axb.set_title("(b) 收敛临界高度随盘隙变化", loc="left")
    axb.legend(loc="lower left", frameon=False, fontsize=7.3)

    # (c) Re_h = 2000 axial Chebyshev convergence (Direct vs Scattering)
    style_axes(axc, grid=True)
    sub_d2 = sorted([x for x in dconv if int(x["re"]) == 2000], key=lambda x: int(x["N"]))
    nz_d = np.array([int(x["N"]) for x in sub_d2])
    ad_norm = np.array([float(x["adj_win360_384"]) for x in sub_d2])
    ad_norm = ad_norm / ad_norm[-1]

    sub_s2 = sorted(sconv, key=lambda x: int(x["Nz"]))
    nz_s = np.array([int(x["Nz"]) for x in sub_s2])
    as_norm = np.array([float(x["A_scat_396_420"]) for x in sub_s2])
    as_norm = as_norm / as_norm[-1]

    axc.axhspan(0.95, 1.05, color=SHADE, alpha=0.80, zorder=0)
    axc.axhline(1.0, color=SLATE, ls=":", lw=0.9, zorder=1)
    axc.semilogy(nz_d, ad_norm, "-o", color=NAVY, lw=1.8, ms=5.8,
                 label=r"直接路径 ($N_z=96\text{-}128$ 差 $<0.9\%$)")
    axc.semilogy(nz_s, as_norm, "-s", color=CRIMSON, lw=1.8, ms=5.8,
                 label=r"散射路径 $n_f=-8$ ($N_z=72\text{-}96$ 差 $0.56\%$)")
    axc.set_xticks([64, 72, 80, 96, 112, 128])
    axc.set_xlim(60, 132)
    axc.set_ylim(0.55, 2500.0)
    axc.set_xlabel(r"轴向 Chebyshev 阶数 $N_z$")
    axc.set_ylabel(r"归一化幅值 $|A(N_z)| / |A_{\max\,N_z}|$")
    axc.set_title(r"(c) 宽盘隙轴向谱阶次收敛 ($Re_h=2000$)", loc="left")
    axc.legend(loc="upper right", frameon=False, fontsize=7.5)

    # (d) Multi-mode Type-I ridge & radial station scan
    style_axes(axd, grid=True)
    om_1d = [float(x["omR"]) for x in mm1d]
    dr_1d = [float(x["hstar_drop_1d"]) for x in mm1d]
    nt_lbl = [f"({int(x['nt'])},{int(float(x['omR']))})" for x in mm1d]

    rp_vals = [float(x["gap_drop_ratio"]) for x in rpos]
    axd.axhspan(min(rp_vals), max(rp_vals), color=SHADE, alpha=0.85, zorder=0,
                label=fr"$r_0\in[290,330]\delta$ 站位扫描 ({min(rp_vals):.0f}-{max(rp_vals):.0f}$\times$)")

    axd.plot(om_1d, dr_1d, "--o", color=SLATE, lw=1.55, ms=5.2, mfc="white", label="一维局部脊线 (5 模态)")

    def pick_2d(nt_v, reg):
        r1 = next(x for x in mm2d if int(x["nt"]) == nt_v and int(x["re"]) == 1000 and x["regime"] == reg)
        r2 = next(x for x in mm2d if int(x["nt"]) == nt_v and int(x["re"]) == 2000 and x["regime"] == reg)
        return float(r1["hstar_NL"]) / float(r2["hstar_NL"])

    sub_om = [4.0, 8.0, 10.0]
    sub_2d = [pick_2d(22, "subcritical"), h8_1000 / h8_2000, pick_2d(14, "subcritical")]
    in_om = [4.0, 8.0]
    in_2d = [pick_2d(22, "inertial_band"), h11_1000 / h11_2000]

    axd.plot(sub_om, sub_2d, "o", color=CRIMSON, ms=6.8, zorder=5, label="二维 HLNS 亚临界通道")
    axd.plot(in_om, in_2d, "s", color=TEAL, ms=6.5, zorder=5, label="二维 HLNS 惯性波通道")
    for xo, yd in zip(sub_om, sub_2d):
        if xo == 10.0:
            axd.text(xo, yd + 9.0, f"{yd:.1f}x", ha="center", va="bottom", fontsize=7.5, color=CRIMSON)
        else:
            axd.text(xo, yd - 14.0, f"{yd:.1f}x", ha="center", va="top", fontsize=7.5, color=CRIMSON)
    for xo, yd in zip(in_om, in_2d):
        axd.text(xo, yd + 9.0, f"{yd:.1f}x", ha="center", va="bottom", fontsize=7.5, color=TEAL)

    axd.set_xticks(om_1d)
    axd.set_xticklabels(nt_lbl, fontsize=7.8)
    axd.set_xlim(3.2, 12.8)
    axd.set_ylim(45.0, 290.0)
    axd.set_xlabel(r"目标 Type-I 模态 $(n_{\mathrm{out}}, \omega_R/\Omega)$")
    axd.set_ylabel(r"临界高度跨隙下降比 $h^*(1000)/h^*(2000)$")
    axd.set_title("(d) 多模态与径向站位稳健性", loc="left")
    axd.legend(loc="lower right", frameon=True, edgecolor="none", facecolor="white", framealpha=0.88, fontsize=7.1)

    out = FIGS / "fig12_competition_and_multimode.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# Figure 13: Unmodulated width scaling verification & array / 3D bump curves
# ---------------------------------------------------------------------------
def make_fig13():
    rc_dir = RESULTS / "hlns_roughness_closure"
    opt_rows = read_dict_csv(rc_dir / "optimal_widths.csv")
    dense_rows = read_dict_csv(rc_dir / "bump_dense_scan.csv")
    dense10_rows = read_dict_csv(rc_dir / "bump_dense_scan_nf-10.csv")
    theory_rows = read_dict_csv(rc_dir / "bump_theory_curves.csv")
    scale_rows = read_dict_csv(rc_dir / "stator_edge_scaling.csv")

    opt_map = {(int(r["re"]), int(r["nf"])): r for r in opt_rows}
    scale_map = {(int(r["re"]), int(r["nf"])): r for r in scale_rows}

    conv_scale = {
        (1000, -8): 4.676124664302342e-5 / float(scale_map[(1000, -8)]["hstar_f"]),
        (2000, -8): 2.8345372988943297e-7 / float(scale_map[(2000, -8)]["hstar_f"]),
        (1000, -10): 1.0056329473847606e-6 / float(scale_map[(1000, -10)]["hstar_f"]),
        (2000, -10): 1.7785402607816952e-8 / float(scale_map[(2000, -10)]["hstar_f"]),
    }

    th_1000 = sorted([r for r in theory_rows if int(r["re"]) == 1000], key=lambda x: float(x["c"]))
    th_2000 = sorted([r for r in theory_rows if int(r["re"]) == 2000], key=lambda x: float(x["c"]))
    c_th = np.array([float(x["c"]) for x in th_1000])
    eta_flat_th = np.array([float(x["eta_flat"]) for x in th_1000])
    eta_c12_1000 = np.array([float(x["eta_core_wf12"]) for x in th_1000])
    eta_c12_2000 = np.array([float(x["eta_core_wf12"]) for x in th_2000])

    # Three-wave wake-resonance width law for nf=-10, nh=26 (eigenmode alpha_h from Table 4)
    W0 = 10.0
    R0 = 304.0
    ah_map = {1000: 0.3378, 2000: 0.3371}
    kap_map = {1000: 0.39431334131324847, 2000: 0.3935382572827818}

    def eta_res_fn(c_arr, re_val):
        ah = ah_map[re_val]
        kap = kap_map[re_val]
        denom = W0 * np.exp(-0.5 * ((ah - kap) * W0) ** 2)
        return (c_arr * np.exp(-0.5 * (ah * c_arr) ** 2)) / denom

    eta_res_2000 = eta_res_fn(c_th, 2000)

    def get_dense(rows, re_val, wf_val):
        sub = sorted([r for r in rows if int(r["re"]) == re_val and abs(float(r["wf"]) - wf_val) < 0.1],
                     key=lambda x: float(x["c"]))
        return np.array([float(x["c"]) for x in sub]), np.array([float(x["ratio_hlns"]) for x in sub])

    c_1000_45, r_1000_45 = get_dense(dense_rows, 1000, 45.0)
    c_2000_45, r_2000_45 = get_dense(dense_rows, 2000, 45.0)
    c_1000_12, r_1000_12 = get_dense(dense_rows, 1000, 12.0)
    c_2000_12, r_2000_12 = get_dense(dense_rows, 2000, 12.0)
    c10_1000_12, r10_1000_12 = get_dense(dense10_rows, 1000, 12.0)
    c10_2000_12, r10_2000_12 = get_dense(dense10_rows, 2000, 12.0)

    fig, axs = plt.subplots(1, 3, figsize=(11.5, 3.80), layout="constrained")

    # (a) 72-case dense width verification: flat (-8, Wf=45), core-filtered (-8, Wf=12), wake-resonance (-10, Wf=12)
    axa = axs[0]
    style_axes(axa, grid=True)
    axa.fill_between(c_th, eta_flat_th, eta_c12_2000, color=SHADE, alpha=0.55, zorder=1)
    axa.plot(c_th, eta_flat_th, color=SLATE, ls="--", lw=1.65, label=r"$-8$ 平面波 $\eta_{\mathrm{flat}}$ ($2.54\delta$)")
    axa.plot(c_th, eta_c12_1000, color=NAVY, lw=1.70, label=r"$-8$ 窄源 $\eta_{\mathrm{core}}$ ($1000$)")
    axa.plot(c_th, eta_c12_2000, color=CRIMSON, ls="-.", lw=1.70, label=r"$-8$ 窄源 $\eta_{\mathrm{core}}$ ($2000$)")
    axa.plot(c_th, eta_res_2000, color=TEAL, lw=1.80, label=r"$-10$ 尾迹共振 $\eta_{\mathrm{res}}$ ($2.96\delta$)")

    axa.scatter(c_1000_45, r_1000_45, marker="s", s=22, facecolors="white", edgecolor=SLATE, lw=1.0, zorder=5,
                label=r"$-8\ W_f=45$ (1000/2000)")
    axa.scatter(c_2000_45, r_2000_45, marker="D", s=20, facecolors="white", edgecolor=CORAL, lw=1.0, zorder=5)
    axa.scatter(c_1000_12, r_1000_12, marker="o", s=23, color=NAVY, lw=0.5, zorder=6,
                label=r"$-8\ W_f=12$ (1000/2000)")
    axa.scatter(c_2000_12, r_2000_12, marker="^", s=25, color=CRIMSON, lw=0.5, zorder=6)
    axa.scatter(c10_1000_12, r10_1000_12, marker="s", s=24, facecolors="white", edgecolor=TEAL, lw=1.15, zorder=7,
                label=r"$-10\ W_f=12$ (1000/2000)")
    axa.scatter(c10_2000_12, r10_2000_12, marker="D", s=22, color=TEAL, lw=0.5, zorder=7)

    axa.axvline(2.54, color=SLATE, ls=":", lw=0.85)
    axa.axvline(2.96, color=TEAL, ls=":", lw=0.85)
    axa.text(2.47, 0.012, r"$2.54\delta$", ha="right", va="bottom", fontsize=7.1, color=SLATE)
    axa.text(3.03, 0.012, r"$2.96\delta$", ha="left", va="bottom", fontsize=7.1, color=TEAL)
    axa.set_xlim(0.5, 6.4)
    axa.set_ylim(0.0, 0.310)
    axa.set_xlabel(r"光滑凸起高斯半宽 $c/\delta$")
    axa.set_ylabel(r"相对径向散射效率 $\eta(c)$")
    axa.set_title("(a) 72 组 HLNS 三态宽度律检验", loc="left")
    axa.legend(loc="upper right", ncol=1, frameon=True, edgecolor="none", facecolor="white",
               framealpha=0.92, fontsize=6.1, handlelength=2.0, labelspacing=0.26)

    # (b) & (c) Periodic array & 3D single bump thresholds vs width c (c in [0.5, 6.4], all 4 curves verified!)
    c_grid = np.linspace(0.50, 6.40, 240)
    specs = [
        (1000, -8,  24, dict(color=NAVY,    ls="-",  lw=1.80, label=r"$Re_h=1000,\ n_f=-8$"),  c_1000_45,   r_1000_45,   "o"),
        (1000, -10, 26, dict(color=NAVY,    ls="--", lw=1.55, label=r"$Re_h=1000,\ n_f=-10$"), c10_1000_12, r10_1000_12, "s"),
        (2000, -8,  24, dict(color=CRIMSON, ls="-",  lw=1.80, label=r"$Re_h=2000,\ n_f=-8$"),  c_2000_45,   r_2000_45,   "^"),
        (2000, -10, 26, dict(color=CRIMSON, ls="--", lw=1.55, label=r"$Re_h=2000,\ n_f=-10$"), c10_2000_12, r10_2000_12, "D"),
    ]

    for idx, (ax, ylims, ttl) in enumerate([
        (axs[1], (1.8e-7, 3e-1), r"(b) 周期粗糙环阵 ($\mathcal{R}_s=1$)"),
        (axs[2], (2.8e-5, 10.0), r"(c) 孤立 3D 圆凸起 ($\mathcal{R}_s=1$)"),
    ]):
        style_axes(ax, grid=True)
        if ylims[1] > 0.1:
            ax.axhspan(0.1, ylims[1], color=SHADE_DARK, alpha=0.55, zorder=0)
        ax.axhline(0.1, color=SLATE, ls="--", lw=1.0, zorder=2)

        for re, nf, nh, kw, c_pts, r_pts, mk in specs:
            hU = float(scale_map[(re, nf)]["hstar_U"]) * conv_scale[(re, nf)]
            kap = kap_map[re]
            bh = nh / R0
            if nf == -8:
                eta_curve = (c_grid / W0) * np.exp(-0.5 * (kap * c_grid) ** 2)
            else:
                eta_curve = eta_res_fn(c_grid, re)

            if idx == 0:
                hh = 2.0 * hU / eta_curve
                hh_pts = 2.0 * hU / r_pts
            else:
                az_grid = (c_grid / (np.sqrt(2.0 * np.pi) * R0)) * np.exp(-0.5 * (bh * c_grid) ** 2)
                az_pts = (c_pts / (np.sqrt(2.0 * np.pi) * R0)) * np.exp(-0.5 * (bh * c_pts) ** 2)
                hh = hU / (eta_curve * az_grid)
                hh_pts = hU / (r_pts * az_pts)

            hh_lin = np.where(hh <= 0.1, hh, np.nan)
            hh_ext = np.where(hh > 0.085, hh, np.nan)
            line_kw = dict(kw) if idx == 0 else {k: v for k, v in kw.items() if k != "label"}
            ax.semilogy(c_grid, hh_lin, **line_kw, zorder=3)
            if np.any(~np.isnan(hh_ext)):
                ax.semilogy(c_grid, hh_ext, color=kw["color"], ls=":", lw=1.1, alpha=0.6, zorder=3)
            ax.scatter(c_pts, hh_pts, marker=mk, s=22, facecolors="white",
                       edgecolor=kw["color"], lw=1.05, alpha=0.92 if idx == 0 else 0.88, zorder=6)

        if idx == 0:
            ax.axvline(2.54, color=SLATE, ls=":", lw=0.9)
            ax.axvline(2.96, color=TEAL, ls=":", lw=0.85)
            ax.text(2.45, 2.7e-7, r"$2.54\delta$", ha="right", va="bottom", fontsize=7.1, color=SLATE)
            ax.text(3.05, 2.7e-7, r"$2.96\delta$", ha="left", va="bottom", fontsize=7.1, color=TEAL)
            ax.scatter([], [], marker="o", s=22, facecolors="white", edgecolor=BLACK, lw=1.0,
                       label="空心点：二维 HLNS 实测")
            ax.legend(loc="center", bbox_to_anchor=(0.56, 0.57), ncol=1, frameon=True,
                      edgecolor="none", facecolor="white", framealpha=0.92, fontsize=6.1, labelspacing=0.25)
        else:
            ax.axvline(3.52, color=SLATE, ls=":", lw=0.9)
            ax.axvline(4.06, color=TEAL, ls=":", lw=0.85)
            ax.text(3.43, 4.0e-5, r"$3.52\delta$", ha="right", va="bottom", fontsize=7.1, color=SLATE)
            ax.text(4.15, 4.0e-5, r"$4.06\delta$", ha="left", va="bottom", fontsize=7.1, color=TEAL)
            ax.scatter([], [], marker="o", s=22, facecolors="white", edgecolor=BLACK, lw=1.0,
                       label="空心点：2D HLNS 单模周向投影")
            ax.legend(loc="upper center", bbox_to_anchor=(0.56, 0.985), frameon=True, edgecolor="none",
                      facecolor="white", framealpha=0.90, fontsize=6.2)

        ax.text(6.28, 0.125, r"$h/\delta=0.1$", ha="right", va="bottom", fontsize=7.2, color=SLATE)
        ax.set_xlim(0.5, 6.4)
        ax.set_ylim(ylims)
        ax.set_xlabel(r"光滑凸起高斯半宽 $c/\delta$")
        ax.set_ylabel(r"临界高度 $h^*_U/\delta$")
        ax.set_title(ttl, loc="left")
        add_micron_axis(ax, show_label=(idx == 1))

    out = FIGS / "fig13_unmodulated_width_scaling.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# Figure 14: (Rs, h*/delta) travelling-wave dominance regime map (strictly model-based)
# ---------------------------------------------------------------------------
def make_fig14():
    rc_dir = RESULTS / "hlns_roughness_closure"
    opt_rows = read_dict_csv(rc_dir / "optimal_widths.csv")
    inert_rows = read_dict_csv(rc_dir / "inertial_closure_nf-11.csv")
    scale_rows = read_dict_csv(rc_dir / "stator_edge_scaling.csv")
    allch = read_dict_csv(RESULTS / "jfm_audit_supplements" / "re2000_all_channels_converged.csv")
    sconv = read_dict_csv(RESULTS / "jfm_audit_supplements" / "re2000_scattering_nz_convergence.csv")

    opt_map = {(int(r["re"]), int(r["nf"])): r for r in opt_rows}
    for r in inert_rows:
        if r["config"] == "ray_aligned_Wf12":
            opt_map[(int(r["re"]), int(r["nf"]))] = r
    scale_map = {(int(r["re"]), int(r["nf"])): r for r in scale_rows}

    def pick_allch(re_v, nf_v, cfg):
        return next(x for x in allch if int(x["re"]) == re_v and int(x["nf"]) == nf_v and x["config"] == cfg and int(x["Nz"]) == 72)

    conv_scale = {
        (1000, -8): float(pick_allch(1000, -8, "r0_304")["hstar_NL_396_420"]) / float(scale_map[(1000, -8)]["hstar_f"]),
        (2000, -8): float(next(x for x in sconv if int(x["Nz"]) == 96)["hstar_NL"]) / float(scale_map[(2000, -8)]["hstar_f"]),
        (1000, -10): float(pick_allch(1000, -10, "r0_304")["hstar_NL_396_420"]) / float(scale_map[(1000, -10)]["hstar_f"]),
        (2000, -10): float(pick_allch(2000, -10, "r0_304")["hstar_NL_396_420"]) / float(scale_map[(2000, -10)]["hstar_f"]),
        (1000, -11): float(pick_allch(1000, -11, "ray_aligned")["hstar_NL_432_456"]) / float(opt_map[(1000, -11)]["hstar_NL"]),
        (2000, -11): float(pick_allch(2000, -11, "ray_aligned")["hstar_NL_432_456"]) / float(opt_map[(2000, -11)]["hstar_NL"]),
    }

    # Natural stator-edge ratio span across equal-energy spiral-roll benchmarks (-8, -10, -11)
    nl_ratios = [float(r["Us_ratio"]) for r in scale_rows if int(r["nf"]) in (-8, -10)]
    nl_ratios += [float(r["Us_ratio"]) for r in inert_rows]
    Rs_lo = min(nl_ratios)
    Rs_hi = max(nl_ratios)
    Rs = np.logspace(-2, 2, 240)
    Rs_NL = float(scale_map[(1000, -8)]["Us_ratio"])

    fig, axs = plt.subplots(1, 2, figsize=(10.8, 4.45), layout="constrained")
    specs = [
        (1000, -8, dict(color=NAVY, ls="-", lw=1.95, label=r"$Re_h=1000,\ n_f=-8$")),
        (1000, -11, dict(color=TEAL, ls="-.", lw=1.6, label=r"$Re_h=1000,\ n_f=-11$")),
        (1000, -10, dict(color=NAVY, ls="--", lw=1.45, label=r"$Re_h=1000,\ n_f=-10$")),
        (2000, -8, dict(color=CRIMSON, ls="-", lw=1.95, label=r"$Re_h=2000,\ n_f=-8$")),
        (2000, -11, dict(color=CORAL, ls="-.", lw=1.6, label=r"$Re_h=2000,\ n_f=-11$")),
        (2000, -10, dict(color=CRIMSON, ls="--", lw=1.45, label=r"$Re_h=2000,\ n_f=-10$")),
    ]

    ref_polish = 0.1 / DELTA_UM
    ref_machine = 5.0 / DELTA_UM

    for idx, (ax, hkey, ttl, ylims) in enumerate([
        (axs[0], "h_arr_c3_U_flat", r"(a) 周期环阵 ($c=3.0\delta$)：行进波通道分界", (1e-8, 2.0)),
        (axs[1], "h_3d_opt_U_flat", r"(b) 孤立 3D 凸起 (最敏感宽度 $c_{\mathrm{opt}}$)：行进波通道分界", (1e-6, 3.0)),
    ]):
        style_axes(ax, grid=True)
        ax.axvspan(Rs_lo, Rs_hi, color=SHADE, alpha=0.85, zorder=0,
                   label=fr"等母涡自然谱比区 [{Rs_lo:.1f}, {Rs_hi:.1f}]" if idx == 0 else None)
        ax.axhspan(0.1, ylims[1], color=SHADE_DARK, alpha=0.55, zorder=1)
        ax.axvline(Rs_NL, color=SLATE, ls=":", lw=1.2, zorder=3)
        ax.axhline(0.1, color=SLATE, ls="--", lw=1.0, zorder=3)
        ax.axhline(ref_machine, color=AMBER, ls=":", lw=1.1, zorder=2)
        ax.axhline(ref_polish, color=TEAL, ls=":", lw=1.1, zorder=2)

        for re, nf, kw in specs:
            if nf == -10:
                # Use HLNS-verified wake-resonance efficiency (alpha_h = 0.3378 / 0.3371) for nf=-10
                hU_10 = float(scale_map[(re, -10)]["hstar_U"]) * conv_scale[(re, -10)]
                ah = 0.3378 if re == 1000 else 0.3371
                kap10 = 0.39431334131324847 if re == 1000 else 0.3935382572827818
                denom10 = 10.0 * np.exp(-0.5 * ((ah - kap10) * 10.0) ** 2)
                if idx == 0:
                    eta_c3 = (3.0 * np.exp(-0.5 * (ah * 3.0) ** 2)) / denom10
                    h1 = 2.0 * hU_10 / eta_c3
                else:
                    bh10 = 26.0 / 304.0
                    c3d = np.sqrt(2.0 / (ah ** 2 + bh10 ** 2))
                    eta_3d = (c3d * np.exp(-0.5 * (ah * c3d) ** 2)) / denom10
                    az_3d = (c3d / (np.sqrt(2.0 * np.pi) * 304.0)) * np.exp(-0.5 * (bh10 * c3d) ** 2)
                    h1 = hU_10 / (eta_3d * az_3d)
            else:
                h1 = float(opt_map[(re, nf)][hkey]) * conv_scale[(re, nf)]
            hc = h1 / Rs
            hc_lin = np.where(hc <= 0.1, hc, np.nan)
            hc_ext = np.where(hc > 0.095, hc, np.nan)
            ax.loglog(Rs, hc_lin, **kw, zorder=4)
            if np.any(~np.isnan(hc_ext)):
                ax.loglog(Rs, hc_ext, color=kw["color"], ls=":", lw=1.0, alpha=0.55, zorder=4)

        ax.text(Rs_hi * 1.12, ylims[0] * 2.2, fr"$\mathcal{{R}}_{{s,\mathrm{{NL}}}}={Rs_NL:.2f}$",
                fontsize=7.5, color=SLATE)
        if idx == 0:
            ax.text(0.015, ref_machine * 1.28, r"机加工参考 $5\,\mu\mathrm{m}$", fontsize=7.4, color=AMBER)
            ax.text(0.015, ref_polish * 1.28, r"抛光参考 $0.1\,\mu\mathrm{m}$", fontsize=7.4, color=TEAL)
            ax.text(0.08, 0.35, r"线性微粗糙上限 $h/\delta > 0.1$", ha="center", fontsize=7.4, color=SLATE)
            ax.legend(loc="lower left", frameon=True, edgecolor="none", facecolor="white", framealpha=0.92, fontsize=6.7)
        else:
            ax.text(0.015, ref_machine * 1.28, r"机加工参考 $5\,\mu\mathrm{m}$", ha="left", fontsize=7.4, color=AMBER)
            ax.text(0.015, ref_polish * 1.28, r"抛光参考 $0.1\,\mu\mathrm{m}$", ha="left", fontsize=7.4, color=TEAL)
            ax.text(28.0, 0.35, r"线性微粗糙上限 $h/\delta > 0.1$", ha="center", fontsize=7.4, color=SLATE)
            ax.text(32.0, 4.2e-2, "微粗糙散射行进波占优\n" + r"($h > h^*$，不含定常涡竞争)", ha="center", fontsize=7.4, color=CRIMSON,
                    bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.82), zorder=5)
            ax.text(0.14, 1.2e-5, "光滑直接穿透占优\n" + r"($h < h^*$)", ha="center", fontsize=7.9, color=NAVY)

        ax.set_xlim(1e-2, 1e2)
        ax.set_ylim(ylims)
        ax.set_xlabel(r"静盘外缘谱比参数 $\mathcal{R}_s = |U_{s,\mathrm{long}}| / |U_{s,\mathrm{short}}|$")
        ax.set_ylabel(r"无量纲粗糙高度 $h/\delta$（斜线：$h=h^*$）")
        ax.set_title(ttl, loc="left")
        add_micron_axis(ax, show_label=(idx == 1))

    out = FIGS / "fig14_dominance_regime_map.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# Figure 15: Two-stage decoupling out-of-sample test & gap invariance
# ---------------------------------------------------------------------------
def make_fig15():
    cc_dir = RESULTS / "coupling_collapse"
    all_sc = read_dict_csv(cc_dir / "scatter.csv")
    dc_rows = read_dict_csv(cc_dir / "direct.csv")

    def cplx(row, key):
        return complex(float(row[f"{key}_r"]), float(row[f"{key}_i"]))

    def solve_2x2(u0, v0, L0, u1, v1, L1):
        det = u0 * v1 - u1 * v0
        return (L0 * v1 - L1 * v0) / det, (u0 * L1 - u1 * L0) / det

    def edge_amp(row):
        return np.hypot(abs(cplx(row, "us")), abs(cplx(row, "vs")))

    d_map = {(x["case"], x["dir"]): x for x in dc_rows}
    dirs = ("r", "theta", "z")
    d0_r, d0_t = d_map[("lam_Re1000", "r")], d_map[("lam_Re1000", "theta")]
    Lud_ref, Lvd_ref = solve_2x2(
        cplx(d0_r, "us"), cplx(d0_r, "vs"), cplx(d0_r, "Ldir"),
        cplx(d0_t, "us"), cplx(d0_t, "vs"), cplx(d0_t, "Ldir"),
    )

    by_case_grp = {}
    for r in all_sc:
        by_case_grp.setdefault(r["case"], {}).setdefault((r["n_f"], r["alpha_f"]), []).append(r)
    ref_grp = by_case_grp["lam_Re1000"]

    fig, (axa, axb) = plt.subplots(1, 2, figsize=(10.3, 4.15), layout="constrained")
    style_axes(axa, grid=True)
    axa.axhspan(0.85, 1.15, color=SHADE, alpha=0.85, zorder=0, label=r"$\pm 15\%$ 误差带")
    axa.axhline(1.0, color=SLATE, ls="--", lw=1.2, zorder=2)

    case_specs = [
        ("lam_Re1000", r"层流 $Re_h=1000$ 第3倾角 (0.39%)", NAVY, "o"),
        ("lam_Re2000", r"层流 $Re_h=2000$ (11.4%)", STEEL, "D"),
        ("lam_Re3000", r"层流 $Re_h=3000$ (15.2%)", CRIMSON, "v"),
        ("SA_Re1000", r"静盘 SA 湍流 (13.0%)", TEAL, "^"),
        ("ML_Re1000", r"静盘混合长 (62.1%, $K=0.265$)", AMBER, "s"),
    ]

    n_oos = 0
    for cname, lbl, col, mk in case_specs:
        af_list, rat_list = [], []
        c_grp = by_case_grp[cname]
        for k, g in c_grp.items():
            if k not in ref_grp:
                continue
            g0 = ref_grp[k]
            if g[0]["clean"] != "true" or g0[0]["clean"] != "true":
                continue
            s0 = np.sqrt(float(g0[0]["Re"]))
            Gs_ref = abs(cplx(g0[0], "Lhf")) / (s0 * edge_amp(g0[0]))
            idx_iter = (2,) if cname == "lam_Re1000" else (0, 1, 2)
            for idx_k in idx_iter:
                row = g[idx_k]
                drow = d_map[(cname, dirs[idx_k])]
                Ls_pred = Gs_ref * edge_amp(row)
                Ld_pred = abs(Lud_ref * cplx(drow, "us") + Lvd_ref * cplx(drow, "vs"))
                af_list.append(float(row["alpha_f"]))
                rat_list.append((Ld_pred / Ls_pred) / float(row["hstar"]))
                n_oos += 1
        axa.semilogy(af_list, rat_list, mk, ms=3.5, color=col, alpha=0.65, mec="none", label=lbl, zorder=4)

    axa.set_xlim(-0.31, 0.43)
    axa.set_ylim(0.16, 3.0)
    axa.set_yticks([0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0])
    axa.yaxis.set_major_formatter(mticker.FormatStrFormatter("%.1f"))
    axa.yaxis.set_minor_formatter(mticker.NullFormatter())
    axa.set_xlabel(r"入射长波径向波数 $\alpha_f\delta$")
    axa.set_ylabel(r"阶段二冻结耦合预测比 $h^*_{\mathrm{pred}} / h^*_{\mathrm{exact}}$")
    axa.set_title(fr"(a) 阶段二局部耦合 $O(1)$ 迁移比值 ($N={n_oos}$)", loc="left")
    axa.legend(loc="upper center", ncol=2, frameon=True, edgecolor="none", facecolor="white", framealpha=0.92, fontsize=6.5)

    # (b) Local coupling gap invariance vs core attenuation
    style_axes(axb, grid=True)
    axb_r = axb.twinx()
    lam_cases = ["lam_Re1000", "lam_Re2000", "lam_Re3000"]
    Re_vals = [1000, 2000, 3000]
    Lu_v, Lv_v, Gs_v, ArAs_v, Tth_v = [], [], [], [], []
    for cn in lam_cases:
        r0 = next(x for x in dc_rows if x["case"] == cn and x["dir"] == "r")
        Lu_v.append(np.hypot(float(r0["Lu_r"]), float(r0["Lu_i"])))
        Lv_v.append(np.hypot(float(r0["Lv_r"]), float(r0["Lv_i"])))
        ArAs_v.append(float(r0["Ar"]) / float(r0["As"]))
        Tth_v.append(float(r0["Tth"]))
        rs0 = by_case_grp[cn][("-8", "0.1")][0]
        s_re = np.sqrt(float(rs0["Re"]))
        Gs_v.append(4.0 * abs(cplx(rs0, "Lhf")) / (s_re * edge_amp(rs0)))

    l1, = axb.plot(Re_vals, Lv_v, "-o", color=NAVY, lw=1.8, ms=5.8, label=r"$|\Lambda_v^{\mathrm{dir}}|$ (变化 2.3%)")
    l2, = axb.plot(Re_vals, Gs_v, "-.s", color=TEAL, lw=1.75, ms=5.6, label=r"$4\,G_{\mathrm{scat},\delta}$ (变化 1.3%)")
    l3, = axb.plot(Re_vals, Lu_v, "--D", color=STEEL, lw=1.6, ms=5.0, label=r"$|\Lambda_u^{\mathrm{dir}}|$ (变化 0.5%)")
    l4, = axb_r.semilogy(Re_vals, ArAs_v, "-^", color=CRIMSON, lw=1.8, ms=5.8, label=r"数值到达比 $A_r/A_s$")
    l5, = axb_r.semilogy(Re_vals, Tth_v, ":v", color=SLATE, lw=1.55, ms=5.2, label=r"$1/|\cosh(mH_c)|$")

    axb.set_xticks(Re_vals)
    axb.set_xlim(850, 3150)
    axb.set_ylim(0.0, 9.2)
    axb_r.set_ylim(5e-10, 5e-4)
    axb.set_xlabel(r"盘隙雷诺数 $Re_h$")
    axb.set_ylabel("转盘局部耦合系数", color=NAVY)
    axb_r.set_ylabel(r"跨隙到达比 $A_r / A_s$", color=CRIMSON)
    axb.set_title("(b) 局部耦合盘隙无关性与穿核衰减", loc="left")
    axb.legend([l1, l2, l3, l4, l5], [l.get_label() for l in (l1, l2, l3, l4, l5)],
               loc="center right", bbox_to_anchor=(0.98, 0.50), frameon=True, edgecolor="none",
               facecolor="white", framealpha=0.90, fontsize=7.0)

    out = FIGS / "fig15_two_stage_decoupling.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# Figure 16: Turbulent stator base-flow sensitivity (1D scan & 2D Boussinesq HLNS)
# ---------------------------------------------------------------------------
def make_fig16():
    bf_rows = read_dict_csv(RESULTS / "baseflow_sensitivity" / "scan.csv")
    turb2d = read_dict_csv(RESULTS / "jfm_audit_supplements" / "turbulent_2d_boussinesq_check.csv")
    allch = read_dict_csv(RESULTS / "jfm_audit_supplements" / "re2000_all_channels_converged.csv")
    sconv = read_dict_csv(RESULTS / "jfm_audit_supplements" / "re2000_scattering_nz_convergence.csv")

    fig, (axa, axb) = plt.subplots(1, 2, figsize=(10.5, 4.15), layout="constrained")

    # (a) 1D local wavenumber scan
    style_axes(axa, grid=True)
    m_specs = [
        ("laminar", NAVY, "-", r"纯层流 ($K=0.315$)"),
        ("sa", TEAL, "-.", r"静盘 SA 湍流 ($K=0.307$)"),
        ("mixing_length", AMBER, "--", r"静盘混合长 ($K=0.265$)"),
    ]
    for mkey, col, ls, lbl in m_specs:
        sub = sorted([x for x in bf_rows if x["target"] == "TypeI_R330_n16" and x["model"] == mkey and int(x["n_f"]) == -10],
                     key=lambda x: float(x["alpha_f"]))
        axa.semilogy([float(x["alpha_f"]) for x in sub], [float(x["hstar_delta"]) for x in sub],
                     color=col, ls=ls, lw=1.85, label=lbl)

    axa.axvspan(-0.15, 0.15, color=SHADE, alpha=0.80, zorder=0, label=r"长波主带 $|\alpha_f|\delta\leq 0.15$")
    axa.set_xlim(-0.30, 0.42)
    axa.set_ylim(1e-7, 1e-1)
    axa.set_xlabel(r"入射长波径向波数 $\alpha_f\delta$")
    axa.set_ylabel(r"临界粗糙高度 $h^*/\delta$")
    axa.set_title(r"(a) 一维静盘湍流基流敏感性 ($n_f=-10$)", loc="left")
    axa.legend(loc="lower left", frameon=True, edgecolor="none", facecolor="white", framealpha=0.90, fontsize=7.3)

    # (b) 2D global HLNS with Boussinesq perturbation eddy viscosity: Laminar vs SA(304, 400), ML(304)
    style_axes(axb, grid=True)
    lam_1000 = next(x for x in allch if int(x["re"]) == 1000 and int(x["nf"]) == -8 and x["config"] == "r0_304" and int(x["Nz"]) == 72)
    lam_2000_s = next(x for x in sconv if int(x["Nz"]) == 96)

    def t2_pick(mdl, r0v, re_v):
        return next(x for x in turb2d
                    if x["model"] == mdl and abs(float(x["R0_base"]) - r0v) < 0.1
                    and int(x["re"]) == re_v and x["eddy_visc"].lower() == "true")

    s304_1, s304_2 = t2_pick("SA", 304.0, 1000), t2_pick("SA", 304.0, 2000)
    s400_1, s400_2 = t2_pick("SA", 400.0, 1000), t2_pick("SA", 400.0, 2000)
    ml304_1, ml304_2 = t2_pick("ML", 304.0, 1000), t2_pick("ML", 304.0, 2000)

    metrics = [
        (r"$|A_{\mathrm{dir}}|$", 1.03199096e-6, 2.20793168e-9,
         float(s304_1["A_dir"]), float(s304_2["A_dir"]),
         float(s400_1["A_dir"]), float(s400_2["A_dir"]),
         float(ml304_1["A_dir"]), float(ml304_2["A_dir"])),
        (r"$|A_{\mathrm{scat}}|$", float(lam_1000["A_scat_396_420"]), float(lam_2000_s["A_scat_396_420"]),
         float(s304_1["A_scat"]), float(s304_2["A_scat"]),
         float(s400_1["A_scat"]), float(s400_2["A_scat"]),
         float(ml304_1["A_scat"]), float(ml304_2["A_scat"])),
        (r"$h^*_{\mathrm{NL}}/\delta$", float(lam_1000["hstar_NL_396_420"]), float(lam_2000_s["hstar_NL"]),
         float(s304_1["hstar_NL"]), float(s304_2["hstar_NL"]),
         float(s400_1["hstar_NL"]), float(s400_2["hstar_NL"]),
         float(ml304_1["hstar_NL"]), float(ml304_2["hstar_NL"])),
    ]

    xpos = np.arange(len(metrics))
    series = [
        (-0.21, 1, 2, "o", NAVY, r"层流 ($1000\to 2000$)"),
        (-0.07, 3, 4, "s", TEAL, r"SA $R_0=304$ (含扰动 $\nu_t$)"),
        (+0.07, 5, 6, "^", STEEL, r"SA $R_0=400$ (含扰动 $\nu_t$)"),
        (+0.21, 7, 8, "D", AMBER, r"ML $R_0=304$ (含扰动 $\nu_t$)"),
    ]
    for dx, i1, i2, mk, col, lbl in series:
        axb.semilogy(xpos + dx, [m[i1] for m in metrics], mk, color=col, ms=5.8, label=lbl, zorder=4)
        axb.semilogy(xpos + dx, [m[i2] for m in metrics], mk, color=col, ms=5.8, mfc="white", mew=1.5, zorder=4)
        for j, m in enumerate(metrics):
            lo, hi = min(m[i1], m[i2]), max(m[i1], m[i2])
            axb.plot([j + dx, j + dx], [lo, hi], color=col, lw=1.0, alpha=0.65, zorder=2)

    axb.text(2.0 - 0.27, 3.8e-6, "165x", ha="right", fontsize=7.1, color=NAVY)
    axb.text(2.0 + 0.00, 1.5e-4, "148-152x", ha="center", fontsize=6.9, color=TEAL,
             bbox=dict(facecolor="white", edgecolor="none", alpha=0.88, pad=1.0), zorder=5)
    axb.text(2.0 + 0.27, 6.5e-7, "422x", ha="left", fontsize=7.1, color=AMBER)

    axb.set_xticks(xpos)
    axb.set_xticklabels([m[0] for m in metrics], fontsize=9.0)
    axb.set_xlim(-0.55, 2.65)
    axb.set_ylim(1e-9, 1e-2)
    axb.set_ylabel("无量纲幅值 / 临界高度（实心 1000，空心 2000）")
    axb.set_title(r"(b) 二维全局 HLNS（含 Boussinesq 扰动 $\nu_t,\ n_f=-8$）", loc="left")
    axb.legend(loc="upper right", frameon=True, edgecolor="none", facecolor="white", framealpha=0.92, fontsize=6.6)

    out = FIGS / "fig16_turbulent_baseflow_check.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


if __name__ == "__main__":
    set_jfm_style()
    make_fig08()
    make_fig09()
    make_fig12()
    make_fig13()
    make_fig14()
    make_fig15()
    make_fig16()
    print("Completed JFM figures fig08, fig09, fig12-fig16.")
