#!/usr/bin/env python3
"""
Generate Figures 10-11 of the unified JFM-grade figure suite in notes/figs/:
  - fig10_inertial_narrow_beams.png (nf=-11 narrow St. Andrew's beams: collocated, aligned, wavefront)
  - fig11_inertial_wide_ring.png (nf=-11 distributed Wf=45 ring: incident, chevron wavefront, scattered)
"""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from jfm_plot_style import (
    AMBER,
    BLACK,
    BORDER,
    CMAP_AMP,
    CMAP_WAVE,
    CRIMSON,
    FIGS,
    RESULTS,
    SLATE,
    TEAL,
    draw_cavity_walls,
    load_fast_2d,
    read_dict_csv,
    sci_tex,
    set_jfm_style,
    style_axes,
)

AUDIT_DIR = RESULTS / "hlns_direct_vs_scattering" / "modal_audit"


def load_inertial_case(re_val, nz_val):
    tag = AUDIT_DIR / f"re{re_val}_n{nz_val}_nf-11"
    meta = read_dict_csv(Path(str(tag) + "_meta.csv"))[0]
    ur, uz, cols = load_fast_2d(Path(str(tag) + "_2d_fields.csv"))
    fields = dict(
        v_inc_col_abs=cols[0],
        v_inc_col_re=cols[1],
        v_inc_aln_abs=cols[2],
        v_inc_aln_re=cols[3],
        v_inc_rng_abs=cols[4],
        v_inc_rng_re=cols[5],
        v_tot_col_abs=cols[6],
        v_t1_col_abs=cols[7],
        v_tot_aln_abs=cols[8],
        v_t1_aln_abs=cols[9],
        v_tot_rng_abs=cols[10],
        v_t1_rng_abs=cols[11],
        snl_col_abs=cols[12],
        snl_aln_abs=cols[13],
    )
    if len(cols) >= 16:
        fields["v_tot_rng_re"] = cols[14]
        fields["v_t1_rng_re"] = cols[15]
    return meta, ur, uz, fields


def make_fig10():
    cases = [
        (1000, 64, 1.03199e-6, ("(a)", "(b)", "(c)")),
        (2000, 72, 2.20793e-9, ("(d)", "(e)", "(f)")),
    ]
    VMIN, VMAX = -4.6, -1.2
    r_lo, r_hi = 220.0, 480.0

    fig = plt.figure(figsize=(11.5, 5.90))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.0, 1.0, 0.055],
                          left=0.065, right=0.985, top=0.940, bottom=0.098,
                          hspace=0.28, wspace=0.14)
    axs = np.array([[fig.add_subplot(gs[r, c]) for c in range(3)] for r in range(2)])
    cax_log = fig.add_subplot(gs[2, 0:2])
    cax_re = fig.add_subplot(gs[2, 2])

    im_log = None
    im_re = None

    for row, (re_val, nz_val, a_dir_ref, tags) in enumerate(cases):
        meta, ur, uz, f = load_inertial_case(re_val, nz_val)
        Z = float(meta["Z"])
        uz_n = uz / Z
        zr_n = float(meta["zr_delta"]) / Z
        zs_n = float(meta["zs_delta"]) / Z
        rs_aln = float(meta["rs_aligned"])
        slope = float(meta["ray_dr_dzeta"])
        A_col = float(meta["A_col"])
        h_col = 0.01 * a_dir_ref / A_col

        iz_s = int(np.argmin(np.abs(uz_n - zs_n)))
        rmask_src = (ur >= 240.0) & (ur <= 400.0)
        z_ray_n = np.linspace(zr_n, zs_n, 80)

        def style_p(ax, title_str):
            style_axes(ax, grid=False)
            ax.axhline(zr_n, color=TEAL, ls="--", lw=0.9, alpha=0.88, zorder=5)
            ax.axhline(zs_n, color=SLATE, ls=":", lw=0.85, alpha=0.82, zorder=5)
            draw_cavity_walls(ax, ur[0], ur[-1], 1.0, has_roughness=True, normalized_z=True)
            ax.set_yticks([0.0, 0.25, 0.50, 0.75, 1.0])
            ax.set_xlim(r_lo, r_hi)
            ax.set_title(title_str, loc="left", pad=5)
            if row == 1:
                ax.set_xlabel(r"无量纲半径 $r/\delta$")

        def overlay_amp_contours(ax, field_abs, pts_m):
            logf = np.log10(np.clip(field_abs, 1e-8, 1.0))
            cs_m = ax.contour(ur, uz_n, logf, levels=[-3.5, -3.0, -2.5],
                              colors="#1E293B", linestyles="solid", linewidths=0.45, alpha=0.60, zorder=3)
            ax.contour(ur, uz_n, logf, levels=[-2.0],
                       colors="#FFFFFF", linestyles="solid", linewidths=0.52, alpha=0.76, zorder=3)
            lbls = ax.clabel(cs_m, levels=[-3.5, -2.5], fmt="%.1f", fontsize=6.2, inline=True,
                             inline_spacing=2, manual=pts_m)
            for t in lbls:
                t.set_rotation(0)
                t.set_bbox(dict(boxstyle="round,pad=0.06", fc="white", ec="none", alpha=0.82))

        # Col 0: Collocated narrow source (r_s = 304)
        ax0 = axs[row, 0]
        im_log = ax0.imshow(
            np.log10(np.clip(f["v_inc_col_abs"], 10.0 ** VMIN, 10.0 ** VMAX)),
            extent=[ur[0], ur[-1], uz_n[0], uz_n[-1]], origin="lower", aspect="auto",
            interpolation="bicubic", cmap=CMAP_AMP, vmin=VMIN, vmax=VMAX, zorder=1,
        )
        overlay_amp_contours(ax0, f["v_inc_col_abs"],
                             [(292.0, 0.36), (345.0, 0.62)] if row == 0 else [(292.0, 0.36), (355.0, 0.60)])
        r_launch_col = ur[rmask_src][np.argmax(f["v_inc_col_abs"][iz_s, rmask_src])]
        ax0.plot(r_launch_col - slope * Z * (zs_n - z_ray_n), z_ray_n, color=BLACK, ls="--", lw=1.45, zorder=5)
        ax0.plot(r_launch_col + slope * Z * (zs_n - z_ray_n), z_ray_n, color=AMBER, ls=":", lw=1.20, zorder=5)
        ax0.axvline(304.0, color=SLATE, ls=":", lw=0.75, alpha=0.65, zorder=4)
        style_p(ax0, fr"{tags[0]} $Re_h={re_val}$ 同站窄源 ($r_s=304\delta$)")
        ax0.set_ylabel(fr"$Re_h={re_val}\ (H={Z:.1f}\delta)$" + "\n" + r"$\zeta/H$")
        ax0.text(472.0, 0.52, fr"$h^*_{{\mathrm{{NL}}}}/\delta={sci_tex(h_col, 2)}$",
                 ha="right", va="center", fontsize=7.6, color=BLACK,
                 bbox=dict(boxstyle="round,pad=0.16", fc="white", ec=BORDER, lw=0.45, alpha=0.88), zorder=8)

        # Col 1: Ray-aligned narrow source (r_s = 344 / 336)
        ax1 = axs[row, 1]
        ax1.imshow(
            np.log10(np.clip(f["v_inc_aln_abs"], 10.0 ** VMIN, 10.0 ** VMAX)),
            extent=[ur[0], ur[-1], uz_n[0], uz_n[-1]], origin="lower", aspect="auto",
            interpolation="bicubic", cmap=CMAP_AMP, vmin=VMIN, vmax=VMAX, zorder=1,
        )
        overlay_amp_contours(ax1, f["v_inc_aln_abs"],
                             [(330.0, 0.38), (382.0, 0.60)] if row == 0 else [(322.0, 0.38), (378.0, 0.60)])
        r_launch_aln = ur[rmask_src][np.argmax(f["v_inc_aln_abs"][iz_s, rmask_src])]
        ax1.plot(r_launch_aln - slope * Z * (zs_n - z_ray_n), z_ray_n, color=BLACK, ls="--", lw=1.50, zorder=5)
        ax1.plot(r_launch_aln + slope * Z * (zs_n - z_ray_n), z_ray_n, color=AMBER, ls=":", lw=1.20, zorder=5)
        ax1.axvline(304.0, color=SLATE, ls=":", lw=0.75, alpha=0.65, zorder=4)
        style_p(ax1, fr"{tags[1]} 射线对准窄源 ($r_s={rs_aln:.0f}\delta$)")
        ax1.set_yticklabels([])
        ax1.text(472.0, 0.52, fr"$(\mathrm{{d}}r/\mathrm{{d}}\zeta)_{{\mathrm{{ray}}}} \approx +{slope:.2f}$",
                 ha="right", va="center", fontsize=7.6, color=BLACK,
                 bbox=dict(boxstyle="round,pad=0.16", fc="white", ec=BORDER, lw=0.45, alpha=0.88), zorder=8)

        # Col 2: Instantaneous core-normalized wavefront Re(v_f)/sigma_core
        ax2 = axs[row, 2]
        mid_mask = (uz_n >= zr_n) & (uz_n <= zr_n + 0.68 * (zs_n - zr_n))
        core_r = (ur >= 235.0) & (ur <= 450.0)
        v_core_scale = np.percentile(np.abs(f["v_inc_aln_re"][np.ix_(mid_mask, core_r)]), 96.0)
        v_norm = np.clip(f["v_inc_aln_re"] / v_core_scale, -1.0, 1.0)
        im_re = ax2.imshow(
            v_norm,
            extent=[ur[0], ur[-1], uz_n[0], uz_n[-1]], origin="lower", aspect="auto",
            interpolation="bicubic", cmap=CMAP_WAVE, vmin=-1.0, vmax=1.0, zorder=1,
        )
        ax2.contour(ur, uz_n, v_norm, levels=[-0.5, 0.0, 0.5],
                    colors=[BLACK, SLATE, BLACK], linewidths=[0.35, 0.45, 0.35],
                    linestyles="solid", alpha=0.42, zorder=3)
        ax2.plot(r_launch_aln - slope * Z * (zs_n - z_ray_n), z_ray_n, color=BLACK, ls="--", lw=1.35, zorder=5)
        style_p(ax2, fr"{tags[2]} 对准波束核心波阵面 $\operatorname{{Re}}(\hat{{v}}_f)/\sigma_{{\mathrm{{core}}}}$")
        ax2.set_yticklabels([])

    cbar1 = fig.colorbar(im_log, cax=cax_log, orientation="horizontal")
    cbar1.set_ticks([-4.5, -4.0, -3.5, -3.0, -2.5, -2.0, -1.5])
    cbar1.set_label(r"(a, b, d, e) 对数周向速度幅值 $\log_{10}|\hat{v}_f / (\Omega\delta)|$（等值线间隔 $0.5$ 量级）", fontsize=8.5)

    cbar2 = fig.colorbar(im_re, cax=cax_re, orientation="horizontal")
    cbar2.set_ticks([-1.0, -0.5, 0.0, 0.5, 1.0])
    cbar2.set_label(r"(c, f) 核心归一化实部", fontsize=8.5)

    out = FIGS / "fig10_inertial_narrow_beams.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


def make_fig11():
    cases = [
        (1000, 64, 1.93217e-6, ("(a)", "(b)", "(c)")),
        (2000, 72, 3.68910e-9, ("(d)", "(e)", "(f)")),
    ]
    VMIN, VMAX = -4.6, -1.1
    VMIN_ROT, VMAX_ROT = -5.5, -1.0
    r_lo, r_hi = 220.0, 480.0
    rz_lo, rz_hi = 280.0, 460.0
    z_zoom_max = 7.0

    fig = plt.figure(figsize=(11.9, 6.05))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.0, 1.0, 0.055],
                          left=0.064, right=0.940, top=0.940, bottom=0.100,
                          hspace=0.28, wspace=0.15)
    axs = np.array([[fig.add_subplot(gs[r, c]) for c in range(3)] for r in range(2)])
    cax0 = fig.add_subplot(gs[2, 0])
    cax1 = fig.add_subplot(gs[2, 1])
    cax2 = fig.add_subplot(gs[2, 2])

    im_log = None
    im_re = None
    im_rot = None

    for row, (re_val, nz_val, a_dir_rng, tags) in enumerate(cases):
        meta, ur, uz, f = load_inertial_case(re_val, nz_val)
        Z = float(meta["Z"])
        uz_n = uz / Z
        zr_d = float(meta["zr_delta"])
        zr_n = zr_d / Z
        zs_n = float(meta["zs_delta"]) / Z
        r_I = float(meta["r_neutral"])
        slope = float(meta["ray_dr_dzeta"])
        A_rng = float(meta["A_rng"])
        h_rng = 0.01 * a_dir_rng / A_rng

        def style_p(ax, title_str):
            style_axes(ax, grid=False)
            ax.axhline(zr_n, color=TEAL, ls="--", lw=0.9, alpha=0.88, zorder=5)
            ax.axhline(zs_n, color=SLATE, ls=":", lw=0.85, alpha=0.82, zorder=5)
            draw_cavity_walls(ax, ur[0], ur[-1], 1.0, has_roughness=True, normalized_z=True)
            ax.set_yticks([0.0, 0.25, 0.50, 0.75, 1.0])
            ax.set_xlim(r_lo, r_hi)
            ax.set_title(title_str, loc="left", pad=5)
            if row == 1:
                ax.set_xlabel(r"无量纲半径 $r/\delta$")

        # Col 0: Step 1 distributed wide ring W_f=45 incident amplitude + iso-contours
        ax0 = axs[row, 0]
        log_rng = np.log10(np.clip(f["v_inc_rng_abs"], 10.0 ** (VMIN - 1.0), 10.0 ** VMAX))
        im_log = ax0.imshow(
            np.clip(log_rng, VMIN, VMAX),
            extent=[ur[0], ur[-1], uz_n[0], uz_n[-1]], origin="lower", aspect="auto",
            interpolation="bicubic", cmap=CMAP_AMP, vmin=VMIN, vmax=VMAX, zorder=1,
        )
        cs_m = ax0.contour(ur, uz_n, log_rng, levels=[-3.5, -3.0, -2.5],
                           colors="#1E293B", linestyles="solid", linewidths=0.45, alpha=0.60, zorder=3)
        cs_h = ax0.contour(ur, uz_n, log_rng, levels=[-2.0, -1.5],
                           colors="#FFFFFF", linestyles="solid", linewidths=0.52, alpha=0.78, zorder=3)
        lbl_m = ax0.clabel(cs_m, levels=[-3.5, -2.5], fmt="%.1f", fontsize=6.2, inline=True, inline_spacing=2,
                           manual=[(236.0, 0.62), (345.0, 0.20)] if row == 0 else [(234.0, 0.34), (300.0, 0.22)])
        for t in lbl_m:
            t.set_rotation(0)
            t.set_bbox(dict(boxstyle="round,pad=0.06", fc="white", ec="none", alpha=0.82))
        lbl_h = ax0.clabel(cs_h, levels=[-2.0], fmt="%.1f", fontsize=6.2, inline=True, inline_spacing=2,
                           manual=[(350.0, 0.62)] if row == 0 else [(345.0, 0.72)])
        for t in lbl_h:
            t.set_rotation(0)
        ax0.axvline(304.0, color=SLATE, ls=":", lw=0.75, alpha=0.65, zorder=4)
        style_p(ax0, fr"{tags[0]} 第1步 宽环带幅值 ($W_f=45\delta$)")
        ax0.set_ylabel(fr"$Re_h={re_val}\ (H={Z:.1f}\delta)$" + "\n" + r"$\zeta/H$")

        # Col 1: Step 1 chevron reflection wavefront (NO misleading zoom box)
        ax1 = axs[row, 1]
        mid_mask = (uz_n >= zr_n) & (uz_n <= zr_n + 0.68 * (zs_n - zr_n))
        core_r = (ur >= 235.0) & (ur <= 450.0)
        v_sc = np.percentile(np.abs(f["v_inc_rng_re"][np.ix_(mid_mask, core_r)]), 96.0)
        v_norm = np.clip(f["v_inc_rng_re"] / v_sc, -1.0, 1.0)
        im_re = ax1.imshow(
            v_norm,
            extent=[ur[0], ur[-1], uz_n[0], uz_n[-1]], origin="lower", aspect="auto",
            interpolation="bicubic", cmap=CMAP_WAVE, vmin=-1.0, vmax=1.0, zorder=1,
        )
        ax1.contour(ur, uz_n, v_norm, levels=[-0.5, 0.0, 0.5],
                    colors=[BLACK, SLATE, BLACK], linewidths=[0.35, 0.45, 0.35],
                    linestyles="solid", alpha=0.42, zorder=3)
        z_ray_n = np.linspace(zr_n, zs_n, 60)
        ax1.plot(312.0 + slope * Z * (z_ray_n - zr_n), z_ray_n, color=BLACK, ls="--", lw=1.25, alpha=0.88, zorder=5)
        ax1.plot(312.0 - slope * Z * (z_ray_n - zr_n), z_ray_n, color=AMBER, ls="-.", lw=1.25, alpha=0.92, zorder=5)
        style_p(ax1, fr"{tags[1]} 第1步 跨隙干涉波阵面 ($n_f=-11$)")
        ax1.set_yticklabels([])

        # Col 2: Step 3 scattered target wave log-amplitude + pure Type-I contours (rotor layer)
        ax2 = axs[row, 2]
        rm_z = (ur >= rz_lo) & (ur <= rz_hi)
        zm_z = uz <= z_zoom_max
        ur_z = ur[rm_z]
        uz_z = uz[zm_z]
        log_tot_z = np.log10(np.clip(f["v_tot_rng_abs"][np.ix_(zm_z, rm_z)], 10.0 ** (VMIN_ROT - 1.5), 10.0 ** VMAX_ROT))
        log_t1_z = np.log10(np.clip(f["v_t1_rng_abs"][np.ix_(zm_z, rm_z)], 1e-10, 1.0))

        im_rot = ax2.imshow(
            np.clip(log_tot_z, VMIN_ROT, VMAX_ROT),
            extent=[ur_z[0], ur_z[-1], uz_z[0], uz_z[-1]], origin="lower", aspect="auto",
            interpolation="bicubic", cmap=CMAP_AMP, vmin=VMIN_ROT, vmax=VMAX_ROT, zorder=1,
        )
        ax2.contour(ur_z, uz_z, log_tot_z, levels=[-5.0, -2.0, -1.5],
                    colors="#FFFFFF", linestyles="solid", linewidths=0.48, alpha=0.72, zorder=3)
        ax2.contour(ur_z, uz_z, log_tot_z, levels=[-4.5, -4.0, -3.5, -3.0, -2.5],
                    colors="#1E293B", linestyles="solid", linewidths=0.42, alpha=0.55, zorder=3)
        cs_t1 = ax2.contour(ur_z, uz_z, log_t1_z, levels=[-4.0, -3.0, -2.0],
                            colors=BLACK, linestyles="--", linewidths=1.25, alpha=0.95, zorder=4)
        t1_manual = [(348.0, 2.95), (392.0, 2.85), (434.0, 2.75)] if row == 0 else [(362.0, 2.90), (408.0, 2.80), (446.0, 2.55)]
        lbl_t1 = ax2.clabel(cs_t1, levels=[-4.0, -3.0, -2.0], fmt="%.0f", fontsize=6.6, inline=True,
                            inline_spacing=2, manual=t1_manual)
        for t in lbl_t1:
            t.set_rotation(0)
            t.set_bbox(dict(boxstyle="round,pad=0.07", fc="white", ec="none", alpha=0.88))
        ax2.axhline(zr_d, color=TEAL, ls="--", lw=1.05, alpha=0.95, zorder=5)
        ax2.axvline(r_I, color="#E2E8F0", ls=":", lw=0.95, alpha=0.85, zorder=5)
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
        ax2.set_title(fr"{tags[2]} 第3步 散射波 ($h^*_{{\mathrm{{NL}}}}/\delta={sci_tex(h_rng, 2)}$)", loc="left", pad=5)
        if row == 0:
            tag_bg = dict(boxstyle="round,pad=0.06", fc="white", ec="none", alpha=0.84)
            ax2.text(283.0, zr_d + 0.34, fr"$\zeta_r={zr_d:.1f}\delta$", fontsize=6.9, color=TEAL, bbox=tag_bg, zorder=8)
            ax2.text(r_I + 3.0, 6.20, fr"$r_{{\mathrm{{I}}}}={r_I:.1f}\delta$", fontsize=7.0, color=SLATE, bbox=tag_bg, zorder=8)
        if row == 1:
            ax2.set_xlabel(r"无量纲半径 $r/\delta$")

    cb0 = fig.colorbar(im_log, cax=cax0, orientation="horizontal")
    cb0.set_ticks([-4.5, -3.5, -2.5, -1.5])
    cb0.set_label(r"(a, d) 入射幅值 $\log_{10}|\hat{v}_f/(\Omega\delta)|$", fontsize=7.9)

    cb1 = fig.colorbar(im_re, cax=cax1, orientation="horizontal")
    cb1.set_ticks([-1.0, -0.5, 0.0, 0.5, 1.0])
    cb1.set_label(r"(b, e) 核心归一化实部 $\operatorname{Re}(\hat{v}_f)/\sigma_{\mathrm{core}}$", fontsize=7.9)

    cb2 = fig.colorbar(im_rot, cax=cax2, orientation="horizontal")
    cb2.set_ticks([-5.5, -4.5, -3.5, -2.5, -1.5])
    cb2.set_label(r"(c, f) 散射总场 $\log_{10}|\hat{v}_{\mathrm{tot}}/(\Omega\delta)|$（黑虚线：纯 Type-I）", fontsize=7.7)

    out = FIGS / "fig11_inertial_wide_ring.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


if __name__ == "__main__":
    set_jfm_style()
    make_fig10()
    make_fig11()
    print("Completed JFM figures fig10-fig11.")
