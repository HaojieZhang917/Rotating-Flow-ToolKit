#!/usr/bin/env python3
"""
绘制惯性波导通带通道 (nf = -11, nh = 27, omega = 8) 在 Re_h = 1000 与 Re_h = 2000 下的
二维全腔 (r, zeta) 流场云图：
  1) notes/figs/fig06c_res_2d_inertial_wave_fields.png
     (2x4 + 独立底栏色标与图例: 同心窄源 | 射线对准窄源 | 核心瞬时实部波阵面 Re(v_f) | 散射总场 + 伴随纯 Type-I)
  2) results/hlns_direct_vs_scattering/modal_audit/fig_inertial_ring_Wf45_2d.png
     (2x3 + 独立底栏色标与图例: 分布式静盘湍流宽环带 Wf=45δ 的入射惯性波、瞬时波阵面与散射 Type-I 场)
"""
import csv
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parent
AUDIT_DIR = ROOT / "results" / "hlns_direct_vs_scattering" / "modal_audit"
FIGS_DIR = ROOT / "notes" / "figs"
FIGS_DIR.mkdir(parents=True, exist_ok=True)


def set_jfm_style():
    for fp in (
        "/usr/share/fonts/truetype/arphic/uming.ttc",
        "/usr/share/fonts/truetype/arphic-gbsn00lp/gbsn00lp.ttf",
        "/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf",
    ):
        if Path(fp).exists():
            fm.fontManager.addfont(fp)
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["AR PL UMing CN", "AR PL SungtiL GB", "DejaVu Serif"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "STIXGeneral",
        "mathtext.bf": "STIXGeneral:bold",
        "mathtext.it": "STIXGeneral:italic",
        "mathtext.fallback": "stix",
        "axes.unicode_minus": False,
        "font.size": 9.8,
        "axes.titlesize": 9.9,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.linewidth": 0.9,
        "savefig.dpi": 320,
    })


def sci_tex(val, digits=2):
    if val == 0:
        return "0"
    exp = int(np.floor(np.log10(abs(val))))
    mant = val / (10.0 ** exp)
    return fr"{mant:.{digits}f}\times 10^{{{exp}}}"


JFM_FIELD_CMAP = LinearSegmentedColormap.from_list(
    "jfm_lajolla_seq",
    [
        (0.00, "#ffffff"),
        (0.08, "#fff9f0"),
        (0.22, "#fee391"),
        (0.42, "#fe9929"),
        (0.62, "#ec4c27"),
        (0.82, "#b10026"),
        (1.00, "#3b0014"),
    ],
    N=512,
)


def read_meta(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))[0]


def load_2d_fields(path):
    data = np.loadtxt(path, delimiter=",", skiprows=1)
    ur = np.unique(data[:, 0])
    uz = np.unique(data[:, 1])
    nr, nz = len(ur), len(uz)
    cols = [data[:, c].reshape(nr, nz).T for c in range(2, data.shape[1])]
    return ur, uz, cols


def draw_walls(ax, r_min, r_max, Z, kappa):
    y_bot = -0.092 * Z
    y_top = 1.036 * Z
    ax.add_patch(Rectangle((r_min, Z), r_max - r_min, y_top - Z,
                           facecolor="#dfe4ea", edgecolor="#2c3e50", hatch="////", lw=0.8, zorder=6))
    ax.add_patch(Rectangle((r_min, y_bot), r_max - r_min, -y_bot,
                           facecolor="#dfe4ea", edgecolor="#1c2833", lw=0.85, zorder=6))
    rf = np.linspace(r_min, r_max, 1400)
    env = np.exp(-0.5 * ((rf - 304.0) / 10.0) ** 2)
    crest_amp = 0.068 * Z
    h_wavy = crest_amp * env * (0.50 + 0.50 * np.cos(kappa * (rf - 304.0)))
    m_act = (rf >= 274.0) & (rf <= 334.0)
    ax.plot(rf[m_act], h_wavy[m_act], color="white", lw=1.9, zorder=7)
    ax.fill_between(rf[m_act], 0.0, h_wavy[m_act], facecolor="#1b4f72", edgecolor="#0b2545",
                    lw=0.9, zorder=8)
    ax.text(304.0, 0.50 * y_bot, r"粗糙元 $r_0=304\delta$",
            ha="center", va="center", fontsize=7.2, color="#0b2545", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.06", fc="#dfe4ea", ec="none", alpha=0.92), zorder=9)
    ax.set_ylim(y_bot, y_top)


def load_case(re_val, nz_val):
    tag = AUDIT_DIR / f"re{re_val}_n{nz_val}_nf-11"
    meta = read_meta(Path(str(tag) + "_meta.csv"))
    ur, uz, cols = load_2d_fields(Path(str(tag) + "_2d_fields.csv"))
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
    return meta, ur, uz, fields


def make_main_inertial_2d():
    cases = [
        (1000, 64, 1.03199e-6, ("(a)", "(b)", "(c)", "(d)")),
        (2000, 72, 2.20793e-9, ("(e)", "(f)", "(g)", "(h)")),
    ]
    VMIN, VMAX = -7.0, -1.6

    fig = plt.figure(figsize=(18.8, 8.6))
    gs = fig.add_gridspec(3, 4, height_ratios=[1.0, 1.0, 0.085],
                          left=0.050, right=0.990, top=0.920, bottom=0.065,
                          hspace=0.25, wspace=0.14)
    axs = np.array([[fig.add_subplot(gs[r, c]) for c in range(4)] for r in range(2)])
    cax_log = fig.add_subplot(gs[2, 0:2])
    cax_re  = fig.add_subplot(gs[2, 2])
    ax_leg  = fig.add_subplot(gs[2, 3])
    ax_leg.axis("off")

    im_log = None
    im_re = None

    for row, (re_val, nz_val, a_dir_ref, tags) in enumerate(cases):
        meta, ur, uz, f = load_case(re_val, nz_val)
        Z = float(meta["Z"])
        zr = float(meta["zr_delta"])
        zs = float(meta["zs_delta"])
        r_I = float(meta["r_neutral"])
        kappa = float(meta["kappa"])
        rs_aln = float(meta["rs_aligned"])
        slope = float(meta["ray_dr_dzeta"])
        A_col = float(meta["A_col"])
        A_aln = float(meta["A_aln"])
        mm_aln = 100.0 * float(meta["mm_aln"])
        h_col = 0.01 * a_dir_ref / A_col
        h_aln = 0.01 * a_dir_ref / A_aln

        yticks = [0, 5, 10, 15, 20, 25, 30] if re_val == 1000 else [0, 10, 20, 30, 40]
        r_lo, r_hi = 225.0, 485.0

        def style_panel(ax, title_str, dark_bg=True):
            ax.axhline(zr, color="#16a085" if dark_bg else "#117a65", ls="--", lw=1.1, alpha=0.95, zorder=5)
            ax.axhline(zs, color="#f0f0f0" if dark_bg else "#444444", ls=":", lw=1.0, alpha=0.88, zorder=5)
            draw_walls(ax, ur[0], ur[-1], Z, kappa)
            ax.set_yticks(yticks)
            ax.set_xlim(r_lo, r_hi)
            ax.set_title(title_str, fontweight="bold", pad=5)
            if row == 1:
                ax.set_xlabel(r"无量纲半径 $r/\delta$")

        z_ray = np.linspace(zr, zs, 80)
        iz_s = int(np.argmin(np.abs(uz - zs)))
        rmask_src = (ur >= 240) & (ur <= 400)

        # --- Col 0: 同心窄源入射惯性波 log10|v_f| ---
        ax0 = axs[row, 0]
        im_log = ax0.imshow(
            np.log10(np.clip(f["v_inc_col_abs"], 10.0 ** VMIN, 10.0 ** VMAX)),
            extent=[ur[0], ur[-1], uz[0], uz[-1]], origin="lower", aspect="auto",
            interpolation="bicubic", cmap=JFM_FIELD_CMAP, vmin=VMIN, vmax=VMAX, zorder=1,
        )
        snl0 = f["snl_col_abs"] / np.max(f["snl_col_abs"])
        ax0.contour(ur, uz, snl0, levels=[0.20, 0.60], colors="#85c1e9", linewidths=1.05, zorder=4)
        r_launch_col = ur[rmask_src][np.argmax(f["v_inc_col_abs"][iz_s, rmask_src])]
        ax0.plot(r_launch_col - slope * (zs - z_ray), z_ray, color="#00d2ff", ls="--", lw=1.45, zorder=5)
        ax0.plot(r_launch_col + slope * (zs - z_ray), z_ray, color="#00d2ff", ls=":", lw=1.05, alpha=0.8, zorder=5)
        ax0.axvline(304.0, color="#ffffff", ls="-.", lw=0.85, alpha=0.55, zorder=4)
        style_panel(ax0, fr"{tags[0]} $Re_h={re_val}$ 同心窄源 ($r_s=304\delta$)：$\log_{{10}}|\hat{{v}}_f|$", dark_bg=True)
        ax0.set_ylabel(fr"$Re_h={re_val}\ (Z={Z:.1f}\delta)$" + "\n" + r"轴向坐标 $\zeta/\delta$")
        ax0.text(479, 0.54 * Z,
                 "内向平流+斜射脱靶\n" + fr"$h^*_{{\mathrm{{NL}}}}/\delta={sci_tex(h_col)}$",
                 ha="right", va="center", fontsize=7.5, color="#78281f", fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#e6b0aa", alpha=0.93), zorder=9)
        if row == 0:
            ax0.text(229, zr + 1.0, fr"$\zeta_r={zr:.1f}\delta$", fontsize=7.3, color="#0e6251", fontweight="bold",
                     bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.82), zorder=9)
            ax0.text(229, zs - 2.9, fr"$\zeta_s={zs:.1f}\delta$", fontsize=7.3, color="#2c3e50", fontweight="bold",
                     bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.82), zorder=9)

        # --- Col 1: 射线对准窄源入射惯性波 log10|v_f| ---
        ax1 = axs[row, 1]
        ax1.imshow(
            np.log10(np.clip(f["v_inc_aln_abs"], 10.0 ** VMIN, 10.0 ** VMAX)),
            extent=[ur[0], ur[-1], uz[0], uz[-1]], origin="lower", aspect="auto",
            interpolation="bicubic", cmap=JFM_FIELD_CMAP, vmin=VMIN, vmax=VMAX, zorder=1,
        )
        snl1 = f["snl_aln_abs"] / np.max(f["snl_aln_abs"])
        ax1.contour(ur, uz, snl1, levels=[0.20, 0.60], colors="#85c1e9", linewidths=1.05, zorder=4)
        r_launch_aln = ur[rmask_src][np.argmax(f["v_inc_aln_abs"][iz_s, rmask_src])]
        ax1.plot(r_launch_aln - slope * (zs - z_ray), z_ray, color="#00d2ff", ls="--", lw=1.55, zorder=5)
        ax1.plot(r_launch_aln + slope * (zs - z_ray), z_ray, color="#00d2ff", ls=":", lw=1.05, alpha=0.8, zorder=5)
        ax1.axvline(304.0, color="#ffffff", ls="-.", lw=0.85, alpha=0.55, zorder=4)
        style_panel(ax1, fr"{tags[1]} 射线对准 ($r_s={rs_aln:.0f}\delta$)：$\log_{{10}}|\hat{{v}}_f|$", dark_bg=True)
        ax1.text(479, 0.54 * Z,
                 "斜向波束正中粗糙元\n" + fr"$\mathrm{{d}}r/\mathrm{{d}}\zeta\approx\pm{slope:.2f}$",
                 ha="right", va="center", fontsize=7.5, color="#0b4f8c", fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#aed6f1", alpha=0.93), zorder=9)

        # --- Col 2: 核心瞬时实部波阵面 Re(v_f)（中下部核心归一化以清晰呈现贯穿斜波列） ---
        ax2 = axs[row, 2]
        mid_mask = (uz >= zr) & (uz <= zr + 0.68 * (zs - zr))
        core_r = (ur >= 235.0) & (ur <= 450.0)
        v_core_scale = np.percentile(np.abs(f["v_inc_aln_re"][np.ix_(mid_mask, core_r)]), 96.0)
        v_norm = np.clip(f["v_inc_aln_re"] / v_core_scale, -1.0, 1.0)
        im_re = ax2.imshow(
            v_norm,
            extent=[ur[0], ur[-1], uz[0], uz[-1]], origin="lower", aspect="auto",
            interpolation="bicubic", cmap="RdBu_r", vmin=-1.0, vmax=1.0, zorder=1,
        )
        ax2.contour(ur, uz, v_norm, levels=[0.0], colors="#222222", linewidths=0.50, alpha=0.60, zorder=3)
        ax2.plot(r_launch_aln - slope * (zs - z_ray), z_ray, color="#111111", ls="--", lw=1.45, zorder=5)
        style_panel(ax2, fr"{tags[2]} 瞬时波阵面 $\operatorname{{Re}}(\hat{{v}}_f)/\sigma_{{\mathrm{{core}}}}$", dark_bg=False)
        ax2.text(479, 0.22 * Z,
                 r"波峰平行群速度射线" + "\n" + r"($\boldsymbol{c}_g \perp \boldsymbol{k}$，惯性波铁证)",
                 ha="right", va="center", fontsize=7.4, color="#1c2833", fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#bdc3c7", alpha=0.93), zorder=9)

        # --- Col 3: 射线对准散射总场 log10|v_tot| + 伴随纯 Type-I 等值线 ---
        ax3 = axs[row, 3]
        ax3.imshow(
            np.log10(np.clip(f["v_tot_aln_abs"], 10.0 ** VMIN, 10.0 ** VMAX)),
            extent=[ur[0], ur[-1], uz[0], uz[-1]], origin="lower", aspect="auto",
            interpolation="bicubic", cmap=JFM_FIELD_CMAP, vmin=VMIN, vmax=VMAX, zorder=1,
        )
        log_t1 = np.log10(np.clip(f["v_t1_aln_abs"], 1e-12, 1.0))
        ax3.contour(ur, uz, log_t1, levels=[-4.0, -3.2, -2.4],
                    colors="#00838f", linestyles="--", linewidths=1.2, zorder=4)
        ax3.axvline(r_I, color="#6c3483", ls=":", lw=1.25, zorder=5)
        style_panel(ax3, fr"{tags[3]} 散射总场 $\log_{{10}}|\hat{{v}}_{{\mathrm{{tot}}}}|$ + 纯 Type-I", dark_bg=False)
        ax3.text(230, 0.72 * Z,
                 fr"$h^*_{{\mathrm{{NL}}}}/\delta = {sci_tex(h_aln)}$" + "\n"
                 + fr"$\mathrm{{mismatch}}(444\delta) = {mm_aln:.1f}\%$" + "\n"
                 + fr"($N_z={nz_val}$ 收敛验证)",
                 ha="left", va="center", fontsize=7.5, color="#006064", fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#80deea", alpha=0.94), zorder=9)

    cbar1 = fig.colorbar(im_log, cax=cax_log, orientation="horizontal")
    cbar1.set_label(r"(a, b, d, e, f, h) 共用对数速度幅值色标（与图 6 / 图 6b 一致）：$\log_{10}(|\hat{v}|/\Omega\delta)$", fontsize=9.1)

    cbar2 = fig.colorbar(im_re, cax=cax_re, orientation="horizontal")
    cbar2.set_ticks([-1.0, -0.5, 0.0, 0.5, 1.0])
    cbar2.set_label(r"(c, g) 中下核心归一化实部 $\operatorname{Re}(\hat{v}_f)/\sigma_{\mathrm{core}}$", fontsize=9.0)

    leg_handles = [
        Line2D([0], [0], color="#00a8cc", ls="--", lw=1.5, label=r"圣安德鲁十字内射射线 ($c_{g,r}, c_{g,z}<0$)"),
        Line2D([0], [0], color="#00838f", ls="--", lw=1.3, label=r"伴随投影重构纯 Type-I ($\log_{10}=-4.0,-3.2,-2.4$)"),
        Line2D([0], [0], color="#6c3483", ls=":", lw=1.3, label=r"Type-I 第一分支中性点 $r_{\mathrm{I}}\approx 302.9\delta$"),
    ]
    ax_leg.legend(handles=leg_handles, loc="center", frameon=True, framealpha=0.95,
                  fontsize=7.6, borderpad=0.35, labelspacing=0.3)

    fig.suptitle(
        r"惯性波导通带通道 ($n_f=-11,\ n_h=27,\ \omega=8$) 二维全腔圣安德鲁十字波束与粗糙散射流场对比",
        fontsize=12.4, fontweight="bold", y=0.975,
    )
    out_main = FIGS_DIR / "fig06c_res_2d_inertial_wave_fields.png"
    fig.savefig(out_main, dpi=320)
    plt.close(fig)
    print(f"Wrote {out_main}")


def make_ring_wf45_2d():
    cases = [
        (1000, 64, 1.93217e-6, ("(a)", "(b)", "(c)")),
        (2000, 72, 3.68910e-9, ("(d)", "(e)", "(f)")),
    ]
    VMIN, VMAX = -7.0, -1.6
    fig = plt.figure(figsize=(15.6, 8.3))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.0, 1.0, 0.085],
                          left=0.055, right=0.988, top=0.915, bottom=0.068,
                          hspace=0.25, wspace=0.14)
    axs = np.array([[fig.add_subplot(gs[r, c]) for c in range(3)] for r in range(2)])
    cax_log = fig.add_subplot(gs[2, 0])
    cax_re  = fig.add_subplot(gs[2, 1])
    ax_leg  = fig.add_subplot(gs[2, 2])
    ax_leg.axis("off")

    im_log = None
    im_re = None

    for row, (re_val, nz_val, a_dir_rng, tags) in enumerate(cases):
        meta, ur, uz, f = load_case(re_val, nz_val)
        Z = float(meta["Z"])
        zr = float(meta["zr_delta"])
        zs = float(meta["zs_delta"])
        r_I = float(meta["r_neutral"])
        kappa = float(meta["kappa"])
        A_rng = float(meta["A_rng"])
        mm_rng = 100.0 * float(meta["mm_rng"])
        h_rng = 0.01 * a_dir_rng / A_rng
        yticks = [0, 5, 10, 15, 20, 25, 30] if re_val == 1000 else [0, 10, 20, 30, 40]

        def style_p(ax, title_str, dark_bg=True):
            ax.axhline(zr, color="#16a085" if dark_bg else "#117a65", ls="--", lw=1.1, alpha=0.95, zorder=5)
            ax.axhline(zs, color="#f0f0f0" if dark_bg else "#444444", ls=":", lw=1.0, alpha=0.88, zorder=5)
            draw_walls(ax, ur[0], ur[-1], Z, kappa)
            ax.set_yticks(yticks)
            ax.set_xlim(225, 485)
            ax.set_title(title_str, fontweight="bold", pad=5)
            if row == 1:
                ax.set_xlabel(r"无量纲半径 $r/\delta$")

        im_log = axs[row, 0].imshow(
            np.log10(np.clip(f["v_inc_rng_abs"], 10.0 ** VMIN, 10.0 ** VMAX)),
            extent=[ur[0], ur[-1], uz[0], uz[-1]], origin="lower", aspect="auto",
            interpolation="bicubic", cmap=JFM_FIELD_CMAP, vmin=VMIN, vmax=VMAX, zorder=1,
        )
        style_p(axs[row, 0], fr"{tags[0]} $Re_h={re_val}$ 分布式宽环带 ($W_f=45\delta$)：$\log_{{10}}|\hat{{v}}_f|$", dark_bg=True)
        axs[row, 0].set_ylabel(fr"$Re_h={re_val}\ (Z={Z:.1f}\delta)$" + "\n" + r"轴向坐标 $\zeta/\delta$")

        mid_mask = (uz >= zr) & (uz <= zr + 0.68 * (zs - zr))
        core_r = (ur >= 235.0) & (ur <= 450.0)
        v_sc = np.percentile(np.abs(f["v_inc_rng_re"][np.ix_(mid_mask, core_r)]), 96.0)
        v_norm = np.clip(f["v_inc_rng_re"] / v_sc, -1.0, 1.0)
        im_re = axs[row, 1].imshow(
            v_norm,
            extent=[ur[0], ur[-1], uz[0], uz[-1]], origin="lower", aspect="auto",
            interpolation="bicubic", cmap="RdBu_r", vmin=-1.0, vmax=1.0, zorder=1,
        )
        axs[row, 1].contour(ur, uz, v_norm, levels=[0.0], colors="#222222", linewidths=0.50, alpha=0.60, zorder=3)
        style_p(axs[row, 1], fr"{tags[1]} 宽环带惯性波瞬时波阵面 $\operatorname{{Re}}(\hat{{v}}_f)/\sigma_{{\mathrm{{core}}}}$", dark_bg=False)

        axs[row, 2].imshow(
            np.log10(np.clip(f["v_tot_rng_abs"], 10.0 ** VMIN, 10.0 ** VMAX)),
            extent=[ur[0], ur[-1], uz[0], uz[-1]], origin="lower", aspect="auto",
            interpolation="bicubic", cmap=JFM_FIELD_CMAP, vmin=VMIN, vmax=VMAX, zorder=1,
        )
        log_t1 = np.log10(np.clip(f["v_t1_rng_abs"], 1e-12, 1.0))
        axs[row, 2].contour(ur, uz, log_t1, levels=[-4.0, -3.2, -2.4],
                            colors="#00838f", linestyles="--", linewidths=1.2, zorder=4)
        axs[row, 2].axvline(r_I, color="#6c3483", ls=":", lw=1.25, zorder=5)
        style_p(axs[row, 2], fr"{tags[2]} 散射总场 + 纯 Type-I ($h^*_{{\mathrm{{NL}}}}/\delta={sci_tex(h_rng)}$)", dark_bg=False)
        axs[row, 2].text(230, 0.72 * Z,
                         fr"$\mathrm{{mismatch}}(444\delta)={mm_rng:.1f}\%$" + "\n"
                         + "无需人工对准即自然照亮 $r_0=304\\delta$",
                         ha="left", va="center", fontsize=7.5, color="#006064", fontweight="bold",
                         bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#80deea", alpha=0.94), zorder=9)

    cbar1 = fig.colorbar(im_log, cax=cax_log, orientation="horizontal")
    cbar1.set_label(r"(a, c, d, f) 对数速度幅值 $\log_{10}(|\hat{v}|/\Omega\delta)$", fontsize=9.0)

    cbar2 = fig.colorbar(im_re, cax=cax_re, orientation="horizontal")
    cbar2.set_ticks([-1.0, -0.5, 0.0, 0.5, 1.0])
    cbar2.set_label(r"(b, e) 中下核心归一化实部 $\operatorname{Re}(\hat{v}_f)/\sigma_{\mathrm{core}}$", fontsize=9.0)

    leg_handles = [
        Line2D([0], [0], color="#117a65", ls="--", lw=1.2, label=r"转盘外缘 $\zeta_r\approx 3.9\delta$（虚线） / 静盘外缘 $\zeta_s$（点线）"),
        Line2D([0], [0], color="#00838f", ls="--", lw=1.3, label=r"伴随投影重构纯 Type-I ($\log_{10}=-4.0,-3.2,-2.4$)"),
        Line2D([0], [0], color="#6c3483", ls=":", lw=1.3, label=r"Type-I 第一分支中性点 $r_{\mathrm{I}}\approx 302.9\delta$"),
    ]
    ax_leg.legend(handles=leg_handles, loc="center", frameon=True, framealpha=0.95,
                  fontsize=7.4, borderpad=0.35, labelspacing=0.3)

    fig.suptitle(
        r"分布式静盘湍流宽环带 ($W_f=45\delta,\ n_f=-11,\ n_h=27$) 惯性波跨隙传播与散射二维流场",
        fontsize=12.0, fontweight="bold", y=0.975,
    )
    out_rng = FIGS_DIR / "fig06d_res_2d_inertial_ring_wf45.png"
    fig.savefig(out_rng, dpi=320)
    fig.savefig(AUDIT_DIR / "fig_inertial_ring_Wf45_2d.png", dpi=320)
    plt.close(fig)
    print(f"Wrote {out_rng}")


if __name__ == "__main__":
    set_jfm_style()
    make_main_inertial_2d()
    make_ring_wf45_2d()
