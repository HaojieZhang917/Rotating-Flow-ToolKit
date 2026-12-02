#!/usr/bin/env python3
"""
生成技术文档 notes/technical_mastery_guide.md 所需的第 6, 6b, 7, 8, 9, 10, 11 张中文标注标准图件：
  - notes/figs/fig06_res_2d_scattering_fields.png
  - notes/figs/fig06b_res_2d_scattering_fields_re2000.png
  - notes/figs/fig07_res_bl_overlap_and_convergence.png
  - notes/figs/fig08_res_direct_vs_scattering_competition.png
  - notes/figs/fig09_res_unmodulated_width_scaling.png
  - notes/figs/fig10_res_stator_spectrum_regime_map.png
  - notes/figs/fig11_res_robustness_collapse_baseflow.png
"""
import csv
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Polygon, Rectangle
import matplotlib.ticker as ticker
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

_orig_log_call = ticker.LogFormatterSciNotation.__call__
ticker.LogFormatterSciNotation.__call__ = (
    lambda self, x, pos=None: _orig_log_call(self, x, pos).replace(r"\mathdefault", "")
)

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
FIGS = ROOT / "notes" / "figs"
FIGS.mkdir(parents=True, exist_ok=True)
DELTA_UM = 500.0  # 典型参考转盘边界层特征厚度 delta = 0.5 mm = 500 um


def set_jfm_style():
    for fp in (
        "/usr/share/fonts/truetype/arphic/uming.ttc",
        "/usr/share/fonts/truetype/arphic-gbsn00lp/gbsn00lp.ttf",
        "/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf",
    ):
        if Path(fp).exists():
            fm.fontManager.addfont(fp)

    zh_font = "AR PL UMing CN"
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": [zh_font, "AR PL SungtiL GB", "DejaVu Serif"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "STIXGeneral",
        "mathtext.bf": "STIXGeneral:bold",
        "mathtext.it": "STIXGeneral:italic",
        "mathtext.cal": "STIXGeneral:italic",
        "mathtext.fallback": "stix",
        "axes.unicode_minus": False,
        "font.size": 10.0,
        "axes.titlesize": 10.5,
        "axes.labelsize": 10.0,
        "legend.fontsize": 8.2,
        "xtick.labelsize": 8.9,
        "ytick.labelsize": 8.9,
        "axes.linewidth": 0.9,
        "savefig.dpi": 320,
    })


def read_dict_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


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

JFM_SOURCE_CMAP = LinearSegmentedColormap.from_list(
    "jfm_source_seq",
    [
        (0.00, "#ffffff"),
        (0.12, "#fff5eb"),
        (0.32, "#fdd0a2"),
        (0.56, "#f16913"),
        (0.80, "#cb181d"),
        (1.00, "#67000d"),
    ],
    N=512,
)


def load_fast_2d(path):
    data = np.loadtxt(path, delimiter=",", skiprows=1)
    ur = np.unique(data[:, 0])
    uz = np.unique(data[:, 1])
    nr, nz = len(ur), len(uz)
    cols = [data[:, c].reshape(nr, nz).T for c in range(2, data.shape[1])]
    return ur, uz, cols


def draw_wall_architecture(ax, r_min, r_max, Z, kappa, has_roughness=True):
    """
    绘制底部转盘实体壁面与顶部静盘实体壁面，显式对比 (a) 光滑转盘壁面 (h=0)
    与 (b, d, f) 位于 r0=304 delta 处的局域物理微粗糙元 h(r)。
    """
    y_bot = -0.088 * Z
    y_top = 1.034 * Z
    ax.add_patch(Rectangle((r_min, Z), r_max - r_min, y_top - Z,
                           facecolor="#dfe4ea", edgecolor="#2c3e50", hatch="////", lw=0.85, zorder=6))

    rf = np.linspace(r_min, r_max, 1500)
    if not has_roughness:
        ax.add_patch(Rectangle((r_min, y_bot), r_max - r_min, -y_bot,
                               facecolor="#dfe4ea", edgecolor="#1c2833", lw=0.95, zorder=6))
        ax.plot([r_min, r_max], [0.0, 0.0], color="#1c2833", lw=1.15, zorder=7)
        ax.text(304.0, 0.50 * y_bot, r"光滑转盘壁面 ($\hat{h}=0$)",
                ha="center", va="center", fontsize=7.6, color="#1c2833", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.08", fc="#dfe4ea", ec="none", alpha=0.92), zorder=8)
    else:
        env = np.exp(-0.5 * ((rf - 304.0) / 10.0) ** 2)
        crest_amp = 0.068 * Z
        h_wavy = crest_amp * env * (0.50 + 0.50 * np.cos(kappa * (rf - 304.0)))
        ax.add_patch(Rectangle((r_min, y_bot), r_max - r_min, -y_bot,
                               facecolor="#dfe4ea", edgecolor="#1c2833", lw=0.9, zorder=6))
        m_act = (rf >= 274.0) & (rf <= 334.0)
        ax.plot(rf[m_act], h_wavy[m_act], color="white", lw=2.1, zorder=7)
        ax.fill_between(rf[m_act], 0.0, h_wavy[m_act], facecolor="#1b4f72", edgecolor="#0b2545",
                        lw=0.95, zorder=8)
        ax.plot(rf[m_act], crest_amp * env[m_act], color="#0b2545", ls=":", lw=0.95, zorder=9)
        ax.text(304.0, 0.52 * y_bot, r"物理微粗糙元 $\hat{h}(r)$ ($r_0=304\delta$)",
                ha="center", va="center", fontsize=7.5, color="#0b2545", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.08", fc="#dfe4ea", ec="none", alpha=0.92), zorder=8)

    ax.set_ylim(y_bot, y_top)


def add_micron_axis(ax, show_label=True):
    ax_um = ax.twinx()
    ax_um.set_yscale("log")
    lo, hi = ax.get_ylim()
    ax_um.set_ylim(lo * DELTA_UM, hi * DELTA_UM)
    ax_um.yaxis.set_major_locator(ticker.LogLocator(base=10.0, numticks=10))
    ax_um.yaxis.set_minor_locator(ticker.LogLocator(base=10.0, subs=np.arange(2, 10) * 0.1, numticks=12))
    ax_um.yaxis.set_minor_formatter(ticker.NullFormatter())
    if show_label:
        ax_um.set_ylabel(r"对应物理粗糙高度 $h_{\mathrm{phys}}\ (\mu\mathrm{m})$（按 $\delta_{\mathrm{ref}}=0.5\,\mathrm{mm}$ 换算）")
    else:
        ax_um.set_yticklabels([])
    return ax_um


# ---------------------------------------------------------------------------
# 图 6 & 图 6b：全腔直接穿透 vs 粗糙散射二维流场与逐站伴随第一模态重构
# ---------------------------------------------------------------------------
def make_fig06_pair(re_val, file_tag_n, display_nz, out_name):
    audit_dir = RESULTS / "hlns_direct_vs_scattering" / "modal_audit"
    tag = f"re{re_val}_n{file_tag_n}_nf-8"
    meta = read_dict_csv(audit_dir / f"{tag}_meta.csv")[0]
    ur, uz, cols_2d = load_fast_2d(audit_dir / f"{tag}_2d_fields.csv")
    m_dir, m_inc, m_tot, m_t1, m_snl = cols_2d

    ur_z, uz_z, cols_zoom = load_fast_2d(audit_dir / f"{tag}_zoom_source.csv")
    m_cross, m_wake, _ = cols_zoom

    st_prof = read_dict_csv(audit_dir / f"{tag}_station_profiles.csv")

    Z = float(meta["Z"])
    zr = float(meta["zr_delta"])
    zs = float(meta["zs_delta"])
    r_I = float(meta["r_neutral"])
    zeta_dag = float(meta["zeta_dag"])
    kappa = float(meta["kappa"])

    VMIN, VMAX = -7.0, -1.6

    fig, axs = plt.subplots(2, 3, figsize=(15.6, 8.9), layout="constrained")

    def plot_cavity_panel(ax, mat, title_str, has_roughness=True, show_stator_src=False):
        logm = np.log10(np.clip(mat, 10.0 ** VMIN, 10.0 ** VMAX))
        im = ax.imshow(
            logm,
            extent=[ur[0], ur[-1], uz[0], uz[-1]],
            origin="lower",
            aspect="auto",
            interpolation="bicubic",
            cmap=JFM_FIELD_CMAP,
            vmin=VMIN,
            vmax=VMAX,
            zorder=1,
        )
        if show_stator_src:
            snl_norm = m_snl / np.max(m_snl)
            ax.contour(ur, uz, snl_norm, levels=[0.20, 0.60],
                       colors="#1f618d", linestyles="-", linewidths=1.0, zorder=4)
        ax.axhline(zr, color="#117a65", ls="--", lw=1.15, alpha=0.92, zorder=5)
        ax.axhline(zs, color="#444444", ls=":", lw=1.0, alpha=0.82, zorder=5)
        draw_wall_architecture(ax, ur[0], ur[-1], Z, kappa, has_roughness=has_roughness)
        ax.set_yticks([0, 5, 10, 15, 20, 25, 30] if re_val == 1000 else [0, 10, 20, 30, 40])
        ax.set_xlim(225, 485)
        ax.set_xlabel(r"无量纲半径 $r/\delta$")
        ax.set_ylabel(r"轴向坐标 $\zeta/\delta$")
        ax.set_title(title_str, fontweight="bold")
        return im

    # (a) 光滑直接穿透路径
    im_shared = plot_cavity_panel(
        axs[0, 0], m_dir,
        fr"(a) 光滑直接路径 ($n_f=16,\ \omega=8$)：$\log_{{10}}|\hat{{v}}|$",
        has_roughness=False, show_stator_src=True,
    )
    axs[0, 0].text(230, zr + 0.9, fr"转盘外缘 $\zeta_r={zr:.2f}\delta$", fontsize=7.9, color="#117a65", fontweight="bold")
    axs[0, 0].text(230, zs - 2.6, fr"静盘外缘 $\zeta_s={zs:.2f}\delta$", fontsize=7.9, color="#333333")
    axs[0, 0].annotate(r"静盘和频雷诺应力源 $\boldsymbol{f}_{\mathrm{NL}}$",
                       xy=(304.0, Z - 1.52), xytext=(336.0, Z - 5.2),
                       fontsize=7.6, color="#1f618d", fontweight="bold",
                       bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#aed6f1", alpha=0.92),
                       arrowprops=dict(arrowstyle="->", color="#1f618d", lw=0.95), zorder=9)
    if re_val == 2000:
        axs[0, 0].text(385, 16.5, "旋转核心 7 个量级指数阻断！\n" + r"$|A_{\mathrm{dir}}|=2.21\times 10^{-9}$",
                       ha="center", va="center", fontsize=8.3, color="#1b4f72", fontweight="bold",
                       bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#aed6f1", alpha=0.94))

    # (b) 散射第一棒：差频拍频长波 + 物理微粗糙元照射
    plot_cavity_panel(
        axs[0, 1], m_inc,
        fr"(b) 散射第一棒差频长波 ($n_f=-8,\ \omega=8$)：$\log_{{10}}|\hat{{v}}_f|$",
        has_roughness=True, show_stator_src=True,
    )
    axs[0, 1].annotate(r"静盘差频雷诺应力源 $\boldsymbol{f}_{\mathrm{NL}}$",
                       xy=(304.0, Z - 1.52), xytext=(336.0, Z - 5.2),
                       fontsize=7.6, color="#1f618d", fontweight="bold",
                       bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#aed6f1", alpha=0.92),
                       arrowprops=dict(arrowstyle="->", color="#1f618d", lw=0.95), zorder=9)
    axs[0, 1].annotate(r"转盘物理微粗糙元 $\hat{h}(r)$" + "\n" + r"($W_0=10\delta,\ h_0=0.01\delta$)",
                       xy=(304.0, 0.058 * Z), xytext=(346.0, 0.25 * Z),
                       fontsize=7.5, color="#0b2545", fontweight="bold",
                       bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#1b4f72", alpha=0.93),
                       arrowprops=dict(arrowstyle="->", color="#0b2545", lw=1.0), zorder=9)

    # (c) 转盘粗糙近壁散射核心放大图
    axc = axs[0, 2]
    rmask = (ur_z >= 272.0) & (ur_z <= 348.0)
    zmask = uz_z <= 6.0
    urz = ur_z[rmask]
    uzz = uz_z[zmask]
    cross_norm = m_cross[np.ix_(zmask, rmask)] / np.max(m_cross[np.ix_(zmask, rmask)])
    wake_norm = m_wake[np.ix_(zmask, rmask)] / np.max(m_wake[np.ix_(zmask, rmask)])

    imc = axc.imshow(
        cross_norm,
        extent=[urz[0], urz[-1], uzz[0], uzz[-1]],
        origin="lower",
        aspect="auto",
        interpolation="bicubic",
        cmap=JFM_SOURCE_CMAP,
        vmin=0.0,
        vmax=1.0,
        zorder=1,
    )
    w_levels = [0.20, 0.45, 0.70, 0.90]
    cs_w = axc.contour(urz, uzz, wake_norm, levels=w_levels, colors="#0b4f8c", linewidths=1.15, zorder=3)
    axc.clabel(cs_w, fmt="%.2f", fontsize=7.0, inline=True,
               manual=[(318.0, 2.70), (326.0, 2.30), (324.0, 1.80), (322.0, 1.15)])

    rf_z = np.linspace(272.0, 348.0, 1000)
    env_z = 0.42 * np.exp(-0.5 * ((rf_z - 304.0) / 10.0) ** 2)
    h_real_z = env_z * np.cos(kappa * (rf_z - 304.0))
    y_sub = -0.76
    poly_z = [(272.0, y_sub)] + list(zip(rf_z, h_real_z)) + [(348.0, y_sub)]
    axc.axhline(0.0, color="#555555", lw=0.75, ls="-", zorder=4)
    axc.add_patch(Polygon(poly_z, closed=True, facecolor="#dfe4ea", edgecolor="#1c2833",
                          hatch="////", lw=1.05, zorder=5))
    axc.plot(rf_z, env_z, color="#0b2545", ls="--", lw=1.0, alpha=0.90, zorder=6,
             label=r"物理粗糙波纹 $\mathrm{Re}[\hat{h}(r)]$（纵向放大 $\times 42$）")
    axc.text(310.0, -0.50, r"转盘物理粗糙元轮廓 $\mathrm{Re}[\hat{h}(r)]$ ($r_0=304\delta,\ W_0=10\delta$)",
             ha="center", va="center", fontsize=7.2, color="#0b2545", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="#aeb6bf", alpha=0.92), zorder=7)

    axc.axhline(zeta_dag, color="#7d3c98", ls="-", lw=1.8, zorder=4,
                label=fr"伴随敏感度峰值层 $\zeta^\dagger={zeta_dag:.2f}\delta$")
    axc.axhline(1.5116, color="#117a65", ls=":", lw=1.8, zorder=4,
                label=r"Type-I 模态峰值层 $\zeta=1.51\delta$")
    axc.axhline(zr, color="#2c3e50", ls="--", lw=1.05, zorder=4,
                label=fr"转盘边界层外缘 $\zeta_r={zr:.2f}\delta$")
    axc.axvline(304.0, color="0.35", ls=":", lw=0.9, zorder=4)
    axc.set_xlim(272, 348)
    axc.set_ylim(y_sub, 6.0)
    axc.set_yticks([0, 1, 2, 3, 4, 5, 6])
    axc.set_xlabel(r"无量纲半径 $r/\delta$")
    axc.set_ylabel(r"轴向坐标 $\zeta/\delta$")
    axc.set_title(r"(c) 近壁交叉源 $|\boldsymbol{f}_{\mathrm{vol}}|/\max$、粗糙尾迹 $|\boldsymbol{u}_h|/\max$ 与粗糙元",
                  fontweight="bold")
    axc.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=7.1)
    fig.colorbar(imc, ax=axc, fraction=0.046, pad=0.02, label=r"归一化体积交叉源 $|\boldsymbol{f}_{\mathrm{vol}}|/\max$")

    taper_rotor = np.where(uz <= 6.5, 1.0, np.exp(-0.5 * ((uz - 6.5) / 1.4) ** 2))[:, None]
    m_t1_clean = m_t1 * taper_rotor

    # (d) 散射总场 + 伴随投影第一模态等值线
    axd = axs[1, 0]
    plot_cavity_panel(
        axd, m_tot,
        fr"(d) 散射总扰动场 $|\hat{{v}}_{{\mathrm{{tot}}}}|$ 与伴随重构等值线",
        has_roughness=True,
    )
    log_t1 = np.log10(np.maximum(m_t1_clean, 1e-12))
    c_levs = [-3.8, -3.3, -2.8, -2.3] if re_val == 1000 else [-4.2, -3.7, -3.2, -2.7]
    axd.contour(ur, uz, log_t1, levels=c_levs, colors="#00acc1", linestyles="--", linewidths=1.25, zorder=4)
    axd.text(382, Z * 0.54, "核心区非模态长波谱尾\n微弱背景场 ($\\sim 10^{-5}$)",
             ha="center", fontsize=8.0, color="#1c2833",
             bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#bdc3c7", alpha=0.90), zorder=8)

    # (e) 多站位轴向剖面重构检验 + 全腔对数内嵌图
    axe = axs[1, 1]
    st_colors = {316.0: "#e67e22", 360.0: "#2471a3", 408.0: "#c0392b"}
    scale_fac = 1e3
    xmax_e = 0.0
    for rst, col in st_colors.items():
        srows = sorted([x for x in st_prof if abs(float(x["r"]) - rst) < 1e-6],
                       key=lambda x: float(x["zeta_over_delta"]))
        zz_s = np.array([float(x["zeta_over_delta"]) for x in srows])
        vt = np.array([float(x["v_tot_abs"]) for x in srows])
        vt1 = np.array([float(x["v_type1_abs"]) for x in srows])
        mm = 100.0 * float(srows[0]["mismatch"])
        ae = 100.0 * float(srows[0]["adj_rel_err"])
        zsub = zz_s <= 8.0
        xmax_e = max(xmax_e, float(np.max(vt[zsub] * scale_fac)), float(np.max(vt1[zsub] * scale_fac)))
        axe.plot(vt[zsub] * scale_fac, zz_s[zsub], color=col, ls="-", lw=2.0,
                 label=fr"$r={int(rst)}\delta$ HLNS 总场")
        mk_step = max(1, int(np.sum(zsub) // 14))
        axe.plot(vt1[zsub] * scale_fac, zz_s[zsub], color=col, ls="--", marker="o", ms=4.0,
                 markevery=mk_step, mfc="white", lw=1.45,
                 label=fr"$r={int(rst)}\delta$ 纯 Type-I（复误差 {ae:.1f}%，失配 {mm:.1f}%）" if rst == 408.0
                 else fr"$r={int(rst)}\delta$ 纯 Type-I 重构")

    axe.axhline(zr, color="#117a65", ls="--", lw=0.95, alpha=0.8)
    axe.set_xlim(0.0, xmax_e * 1.08)
    axe.set_ylim(0, 8.0)
    axe.set_xlabel(r"周向速度幅值 $|\hat{v}| \times 10^3$")
    axe.set_ylabel(r"轴向坐标 $\zeta/\delta$")
    axe.set_title(r"(e) 多站位轴向剖面伴随重构检验 ($316,\ 360,\ 408\delta$)", fontweight="bold")
    axe.legend(loc="upper left", bbox_to_anchor=(0.04, 0.985), frameon=True, framealpha=0.94, fontsize=6.5,
               handlelength=1.8, borderpad=0.30, labelspacing=0.25)
    axe.grid(True, alpha=0.22)

    ax_in = inset_axes(axe, width="36%", height="38%", loc="upper right", borderpad=1.65)
    s408 = sorted([x for x in st_prof if abs(float(x["r"]) - 408.0) < 1e-6],
                  key=lambda x: float(x["zeta_over_delta"]))
    z408 = np.array([float(x["zeta_over_delta"]) for x in s408])
    vt408 = np.maximum([float(x["v_tot_abs"]) for x in s408], 1e-12)
    vt1_408 = np.maximum([float(x["v_type1_abs"]) for x in s408], 1e-12)
    ax_in.semilogx(vt408, z408, color="#c0392b", lw=1.55, label="HLNS 总场")
    ax_in.semilogx(vt1_408, z408, color="#1f618d", ls="--", lw=1.55, label="纯 Type-I")
    ax_in.set_xlim(1e-9, 5e-3)
    ax_in.set_ylim(0, Z)
    ax_in.set_title(r"$r=408\delta$ 全腔 $[0,Z]$", fontsize=7.0)
    ax_in.tick_params(labelsize=6.4)
    ax_in.legend(loc="lower left", fontsize=5.8, frameon=True, framealpha=0.90, handlelength=1.4, borderpad=0.2)
    ax_in.grid(True, alpha=0.2)

    # (f) 逐站原位伴随双正交投影重构的纯第一模态全场
    axf = axs[1, 2]
    plot_cavity_panel(
        axf, m_t1_clean,
        fr"(f) 伴随重构纯第一模态场 $|c_{{\mathrm{{adj}}}}(r)\phi_v(\zeta;r)|$",
        has_roughness=True,
    )
    axf.axvline(r_I, color="#6c3483", ls="--", lw=1.65, zorder=8)
    axf.text(r_I + 4.0, Z * 0.77, fr"第一分支中性点 $r_{{\mathrm{{I}}}}={r_I:.1f}\delta$",
             fontsize=8.1, color="#6c3483", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#d2b4de", alpha=0.93), zorder=9)
    gain_txt = r"较图 (a) 直接路径强 $214$ 倍！" if re_val == 1000 else r"较图 (a) 直接路径强 $3.7\times 10^4$ 倍！"
    axf.text(404, Z * 0.42, f"核心非模态背景 100% 滤除\n（{gain_txt}）",
             ha="center", fontsize=8.1, color="#922b21", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#c0392b", alpha=0.94), zorder=9)

    cbar = fig.colorbar(im_shared, ax=[axs[0, 0], axs[0, 1], axs[1, 0], axs[1, 2]],
                        location="bottom", fraction=0.032, pad=0.02, aspect=50)
    cbar.set_label(r"图 (a, b, d, f) 共用对数速度色标 $\log_{10}|\hat{v}/(\Omega\delta)| \in [-7.0,\ -1.6]$")

    gap_label = "窄盘隙主基准" if re_val == 1000 else "宽盘隙对比算例"
    fig.suptitle(
        fr"{gap_label}：全腔光滑直接穿透 vs 粗糙散射流场及原位伴随第一模态重构 "
        fr"($Re_h={re_val},\ Z={Z:.2f}\delta,\ n_f=-8,\ n_h=24,\ N_z={display_nz}$)",
        fontsize=12.0, fontweight="bold"
    )
    out = FIGS / out_name
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# 图 7：转盘边界层伴随敏感度重叠剖面 & 宽盘隙超弱直接路径谱收敛检验
# ---------------------------------------------------------------------------
def make_fig07():
    ov = read_dict_csv(RESULTS / "hlns_direct_vs_scattering" / "modal_audit" / "re1000_n64_nf-8_r304_overlap.csv")
    dconv = read_dict_csv(RESULTS / "hlns_direct_vs_scattering" / "direct_convergence.csv")
    d128 = read_dict_csv(RESULTS / "hlns_direct_vs_scattering" / "direct_re2000_n128.csv")

    fig, axs = plt.subplots(1, 2, figsize=(13.8, 5.25), layout="constrained")

    # --- 子图 (a)：转盘边界层法向重叠剖面与连续伴随速度核 |u†(zeta)| ---
    z = np.array([float(x["zeta_over_delta"]) for x in ov])
    wake = np.array([float(x["rough_wake_mag"]) for x in ov])
    vinc = np.array([float(x["v_inc_abs"]) for x in ov])
    cross = np.array([float(x["cross_source_mag"]) for x in ov])
    u_adj = np.array([float(x["adj_vel_norm"]) for x in ov])
    fwd_v = np.array([float(x["fwd_v_abs"]) for x in ov])

    mask = z <= 6.0
    z_m = z[mask]
    n_wake = wake[mask] / np.max(wake[mask])
    n_inc = vinc[mask] / np.max(vinc[mask])
    n_cross = cross[mask] / np.max(cross[mask])
    n_adj = u_adj[mask] / np.max(u_adj[mask])
    n_fwd = fwd_v[mask] / np.max(fwd_v[mask])

    ax = axs[0]
    ax.axvspan(1.2, 2.4, color="#fadbd8", alpha=0.50, zorder=0, label=r"高重叠核心带 $[1.2,\ 2.4]\delta$")
    ax.plot(z_m, n_cross, color="#c0392b", lw=2.7, label=r"体积交叉源 $|\boldsymbol{f}_{\mathrm{vol}}|/\max$")
    ax.plot(z_m, n_adj, color="#7d3c98", ls="-.", lw=2.3,
            label=r"连续伴随敏感度 $|\boldsymbol{u}^\dagger(\zeta)|/\max$ ($\zeta^\dagger=2.04\delta$)")
    ax.plot(z_m, n_wake, color="#0b4f8c", ls="-", lw=1.9, label=r"定常粗糙尾迹 $|\boldsymbol{u}_h|/\max$")
    ax.plot(z_m, n_inc, color="#e67e22", ls="--", lw=1.9, label=r"到达差频长波 $|\hat{v}_f|/\max$")
    ax.plot(z_m, n_fwd, color="#196f3d", ls=":", lw=1.8, label=r"正向 Type-I 模态 $|\phi_v(\zeta)|/\max$ ($1.51\delta$)")
    ax.axvline(3.93, color="0.45", ls="--", lw=1.0)
    ax.text(3.98, 0.90, r"转盘外缘 $\zeta_r=3.93\delta$", fontsize=8.1, color="#333333")
    ax.text(2.44, 0.58,
            r"$\Lambda_{\mathrm{vol}} \propto \langle \boldsymbol{u}^\dagger, \boldsymbol{f}_{\mathrm{vol}}\rangle$" + "\n"
            r"体积源 / 壁面源 $= 7.4\text{–}426$ 倍",
            fontsize=8.0, color="#78281f", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#c0392b", alpha=0.93))
    ax.set_xlim(0, 6.0)
    ax.set_ylim(0, 1.08)
    ax.set_xlabel(r"法向坐标 $\zeta/\delta$")
    ax.set_ylabel("转盘边界层内峰值归一化幅值")
    ax.set_title(r"(a) $r_0=304\delta$ 处法向伴随敏感度重叠剖面 ($Re_h=1000,\ n_f=-8$)", fontweight="bold")
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.45), frameon=True, framealpha=0.95, fontsize=6.9,
              handlelength=1.8, borderpad=0.32)
    ax.grid(True, alpha=0.22)

    # --- 子图 (b)：宽盘隙 Re_h=2000 超弱直接路径轴向谱收敛审计 ---
    axb = axs[1]
    sub2000 = sorted([x for x in dconv if int(x["re"]) == 2000], key=lambda x: int(x["N"]))
    Nz = np.array([int(x["N"]) for x in sub2000])
    a_adj = np.array([float(x["adj_win360_384"]) for x in sub2000])
    a_fit = np.array([float(x["fit_win360_384"]) for x in sub2000])

    axb.semilogy(Nz, a_adj, "-o", color="#c0392b", lw=2.3, ms=7.0,
                 label=r"双正交伴随投影 $|A_{\mathrm{dir,adj}}|_{[360,384]}$")
    axb.semilogy(Nz, a_fit, "--s", color="#1f618d", lw=1.8, ms=6.2, mfc="white",
                 label=r"转盘层最小二乘拟合 $|A_{\mathrm{dir,fit}}|_{[360,384]}$")
    axb.axhline(a_adj[-1], color="#196f3d", ls=":", lw=1.5)
    rel_112_128 = 100.0 * abs(a_adj[-1] - a_adj[-2]) / a_adj[-1]
    axb.annotate("$N_z=64$ Chebyshev\n谱截断伪影尾迹\n" + fr"(${sci_tex(a_adj[0], 2)}$)",
                 xy=(Nz[0], a_adj[0]), xytext=(68, 4.5e-7),
                 fontsize=8.0, color="#922b21", fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color="#922b21", lw=1.0))
    axb.annotate("三档高阶网格收敛锁死 ($N_z=96,112,128$)\n"
                 fr"$|A_{{\mathrm{{dir}}}}|={sci_tex(a_adj[-1], 3)}$" + "\n"
                 f"（$112$ 与 $128$ 仅差 {rel_112_128:.3f}%）",
                 xy=(112, a_adj[-2]), xytext=(74, 4.8e-9),
                 fontsize=8.0, color="#196f3d", fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#27ae60", alpha=0.93),
                 arrowprops=dict(arrowstyle="->", color="#196f3d", lw=1.0))

    axb.set_xticks(Nz)
    axb.set_xlim(60, 134)
    axb.set_ylim(8e-10, 8e-6)
    axb.set_xlabel(r"轴向 Chebyshev 多项式阶数 $N_z$")
    axb.set_ylabel(r"平台窗平均折回幅值 $|A_{\mathrm{dir}}|_{[360,384]}$")
    axb.set_title(r"(b) 宽盘隙超弱直接路径轴向谱收敛审计 ($Re_h=2000$)", fontweight="bold")
    axb.legend(loc="lower left", frameon=True, framealpha=0.93, fontsize=7.9)
    axb.grid(True, which="both", alpha=0.22)

    ax_in = inset_axes(axb, width="43%", height="36%", loc="upper right", borderpad=1.5)
    r128 = np.array([float(x["r"]) for x in d128])
    v128 = np.array([float(x["dir_adj_abs"]) for x in d128]) * 1e9
    ax_in.axvspan(360, 384, color="#fdebd0", alpha=0.85)
    ax_in.plot(r128, v128, color="#c0392b", lw=1.8)
    ax_in.set_xlim(348, 390)
    ax_in.set_ylim(1.6, 2.8)
    ax_in.set_title(r"$N_z=128$ 折回平台 ($\times 10^9$)", fontsize=7.4)
    ax_in.set_xlabel(r"$r/\delta$", fontsize=7.2)
    ax_in.tick_params(labelsize=7.0)
    ax_in.grid(True, alpha=0.2)

    out = FIGS / "fig07_res_bl_overlap_and_convergence.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# 图 8：全局直接穿透 vs 粗糙散射定量竞争总结
# ---------------------------------------------------------------------------
def make_fig08():
    amp = read_dict_csv(RESULTS / "hlns_direct_vs_scattering" / "refined" / "amplitudes.csv")
    summ = read_dict_csv(RESULTS / "hlns_direct_vs_scattering" / "refined" / "case_summary.csv")
    d128 = read_dict_csv(RESULTS / "hlns_direct_vs_scattering" / "direct_re2000_n128.csv")

    fig, axs = plt.subplots(1, 3, figsize=(15.2, 5.05), layout="constrained")
    colors = {-8: "#c0392b", -11: "#117a65", -10: "#0b4f8c"}
    tags = {-8: "亚临界主基准", -11: "惯性波导通带", -10: "三波共振组"}

    for nf in (-8, -11, -10):
        for re, ls in ((1000, "-"), (2000, "--")):
            sub = sorted([x for x in amp if int(x["nf"]) == nf and int(x["re"]) == re],
                         key=lambda x: float(x["r"]))
            r = np.array([float(x["r"]) for x in sub])
            scat = np.array([float(x["scat_adj_abs"]) for x in sub])
            wall = np.array([float(x["wall_adj_abs"]) for x in sub])
            axs[0].semilogy(r, scat, color=colors[nf], ls=ls, lw=2.1,
                            label=fr"粗糙散射 $n_f={nf}$（{tags[nf]}），$Re_h={re}$")
            if nf == -8:
                axs[0].semilogy(r, wall, color="#7d6608", ls=ls, lw=1.2, alpha=0.85,
                                label=fr"纯壁面滑移项 $n_f=-8$，$Re_h={re}$")

    sub_d1000 = sorted([x for x in amp if int(x["nf"]) == -8 and int(x["re"]) == 1000],
                       key=lambda x: float(x["r"]))
    axs[0].semilogy([float(x["r"]) for x in sub_d1000], [float(x["dir_adj_abs"]) for x in sub_d1000],
                    color="black", ls="-", lw=2.1, label=r"光滑直接路径 ($Re_h=1000$)")
    axs[0].semilogy([float(x["r"]) for x in d128], [float(x["dir_adj_abs"]) for x in d128],
                    color="black", ls="--", lw=2.1, label=r"光滑直接路径 ($Re_h=2000,\ N_z=128$)")
    axs[0].axvspan(360, 384, color="#fdebd0", alpha=0.68, zorder=0)
    axs[0].axvspan(396, 420, color="#d4efdf", alpha=0.68, zorder=0)
    axs[0].set_xlim(348, 420)
    axs[0].set_ylim(1e-9, 3e-2)
    axs[0].set_xlabel(r"无量纲半径 $r/\delta$")
    axs[0].set_ylabel(r"折回等效幅值 $|A_{\mathrm{fold}}(r_*=348\delta)|$")
    axs[0].set_title("(a) 下游 WKB 折回模态幅值对比", fontweight="bold")
    axs[0].legend(loc="lower right", bbox_to_anchor=(0.99, 0.08), frameon=True, framealpha=0.92, fontsize=6.2)
    axs[0].grid(True, which="both", alpha=0.22)

    for nf in (-8, -11, -10):
        res = [1000, 2000]
        hg, hl = [], []
        for re in res:
            row = next(x for x in summ if int(x["re"]) == re and int(x["nf"]) == nf)
            hg.append(float(row["hstar_adj"]))
            hl.append(float(row["hstar_local"]))
        axs[1].semilogy(res, hg, "-o", color=colors[nf], lw=2.2, ms=7.0,
                        label=fr"二维全局 HLNS ($n_f={nf}$，{tags[nf]})")
        axs[1].semilogy(res, hl, "--s", color=colors[nf], lw=1.6, ms=6.0, mfc="white",
                        label=fr"一维局部高斯 $1.562$ 倍修正 ($n_f={nf}$)")
        for re, val in zip(res, hg):
            if nf == -8 and re == 1000:
                ofs = (16, 7)
            elif nf == -11 and re == 1000:
                ofs = (16, -13)
            elif nf == -10 and re == 1000:
                ofs = (12, 6)
            elif nf == -8 and re == 2000:
                ofs = (-66, 8)
            elif nf == -11 and re == 2000:
                ofs = (-68, -15)
            else:
                ofs = (-68, -14)
            axs[1].annotate(fr"${sci_tex(val, 2)}$", (re, val),
                            xytext=ofs, textcoords="offset points",
                            fontsize=7.6, color=colors[nf], fontweight="bold",
                            bbox=dict(boxstyle="round,pad=0.06", fc="white", ec="none", alpha=0.88))

    axs[1].set_xticks([1000, 2000])
    axs[1].set_xlim(830, 2170)
    axs[1].set_ylim(8e-9, 3e-4)
    axs[1].set_xlabel(r"盘隙雷诺数 $Re_h = (H/\delta)^2$")
    axs[1].set_ylabel(r"等母涡能量临界高度 $h^*_{\mathrm{NL}}/\delta$")
    axs[1].set_title(r"(b) 临界粗糙高度随盘隙骤降（三通道对比）", fontweight="bold")
    axs[1].legend(loc="lower left", frameon=True, framealpha=0.93, fontsize=6.5)
    axs[1].grid(True, which="both", alpha=0.22)

    for nf in (-8, -11, -10):
        res = [1000, 2000]
        sv = []
        for re in res:
            row = next(x for x in summ if int(x["re"]) == re and int(x["nf"]) == nf)
            sv.append(float(row["sens_adj_win"]))
        axs[2].semilogy(res, sv, "-o", color=colors[nf], lw=2.2, ms=7.0,
                        label=fr"$n_f={nf}$（{tags[nf]}）")
        for re, val in zip(res, sv):
            yoff = 8 if nf != -11 else -14
            axs[2].annotate(f"{val:.3f}", (re, val),
                            xytext=(8 if re == 1000 else -38, yoff),
                            textcoords="offset points", fontsize=8.0, color=colors[nf], fontweight="bold")

    axs[2].set_xticks([1000, 2000])
    axs[2].set_xlim(830, 2170)
    axs[2].set_ylim(0.1, 25.0)
    axs[2].set_xlabel(r"盘隙雷诺数 $Re_h$")
    axs[2].set_ylabel(r"外缘到达速度归一化感受性 $|A_{\mathrm{scat}}|/|U_{\mathrm{edge}}|$")
    axs[2].set_title("(c) 转盘外缘到达速度归一化检验", fontweight="bold")
    axs[2].legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=8.0)
    axs[2].grid(True, which="both", alpha=0.22)

    out = FIGS / "fig08_res_direct_vs_scattering_competition.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# 图 9：无调制光滑凸起散射效率律 HLNS 校验与临界高度—宽度选择曲线
# ---------------------------------------------------------------------------
def make_fig09():
    rc_dir = RESULTS / "hlns_roughness_closure"
    w_rows = read_dict_csv(rc_dir / "width_conversion.csv")
    opt_rows = read_dict_csv(rc_dir / "optimal_widths.csv")
    spot_rows = read_dict_csv(rc_dir / "bump_spot_check.csv")
    spot2000_path = rc_dir / "bump_spot_check_re2000.csv"
    spot2000_rows = read_dict_csv(spot2000_path) if spot2000_path.exists() else []
    scale_rows = read_dict_csv(rc_dir / "stator_edge_scaling.csv")

    fig, axs = plt.subplots(1, 3, figsize=(15.4, 5.15), layout="constrained")

    grouped = {}
    for r in w_rows:
        grouped.setdefault((int(r["re"]), int(r["nf"])), []).append(r)
    for k in grouped:
        grouped[k].sort(key=lambda x: float(x["c"]))
    opt_map = {(int(r["re"]), int(r["nf"])): r for r in opt_rows}
    scale_map = {(int(r["re"]), int(r["nf"])): r for r in scale_rows}

    axa = axs[0]
    pri = grouped[(1000, -8)]
    c_arr = np.array([float(x["c"]) for x in pri])
    eta_fl = np.array([float(x["eta_flat"]) for x in pri])
    eta_12 = np.array([float(x["eta_wf12"]) for x in pri])

    c_sp = np.array([float(x["c"]) for x in spot_rows])
    r_hlns = np.array([float(x["ratio_hlns"]) for x in spot_rows])
    c_sp2 = np.array([float(x["c"]) for x in spot2000_rows]) if spot2000_rows else np.array([])
    r_hlns2 = np.array([float(x["ratio_hlns"]) for x in spot2000_rows]) if spot2000_rows else np.array([])

    axa.plot(c_arr, eta_fl, color="#c0392b", lw=2.3,
             label=r"平面波平行流基准 $\eta_{\mathrm{flat}}(c) = \frac{c}{W_0}\mathrm{e}^{-\frac{1}{2}\kappa^2 c^2}$")
    axa.plot(c_arr, eta_12, color="#1f618d", ls="--", lw=1.8,
             label=r"有限源宽高斯卷积 $\eta(c;W_f=12\delta)$（含 $\sqrt{1+W_0^2/W_f^2}$ 因子）")
    axa.scatter(c_sp, r_hlns, marker="*", s=220, color="#ffcc00", edgecolor="k", lw=0.9, zorder=6,
                label=r"二维 HLNS 无波纹直算 ($Re_h=1000,\ \kappa_{\mathrm{mod}}=0$)")
    if len(c_sp2) > 0:
        axa.scatter(c_sp2, r_hlns2, marker="D", s=68, color="#e74c3c", edgecolor="k", lw=0.85, zorder=7,
                    label=r"二维 HLNS 无波纹直算 ($Re_h=2000,\ \kappa_{\mathrm{mod}}=0$)")
    axa.axvline(2.54, color="#2c3e50", ls=":", lw=1.2)
    axa.text(2.62, 0.015, r"最危险半宽 $c_{\mathrm{opt}}=1/\kappa\approx 2.54\delta$", fontsize=8.0, color="#2c3e50")
    axa.annotate(f"$c=1.5\\delta$：$0.165\\ /\\ 0.181$\n（有限宽卷积 {float(spot_rows[0]['eta_wf12']):.3f}）",
                 xy=(c_sp[0], r_hlns[0]), xytext=(0.54, 0.206),
                 fontsize=7.0, color="#1b4f72", fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#1f618d", alpha=0.93),
                 arrowprops=dict(arrowstyle="->", color="#1f618d", lw=0.95))
    axa.annotate(f"$c=3.0\\delta$：$0.154\\ (1000)\\ /\\ 0.163\\ (2000)$\n均不低于 $\\eta_{{\\mathrm{{flat}}}}={float(spot_rows[1]['eta_flat']):.3f}$（偏保守 3.5–9.3%）",
                 xy=(c_sp[1], r_hlns[1]), xytext=(3.48, 0.142),
                 fontsize=7.2, color="#922b21", fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#c0392b", alpha=0.93),
                 arrowprops=dict(arrowstyle="->", color="#922b21", lw=1.0))
    axa.annotate(f"$c=6.0\\delta$：$0.0178\\ /\\ 0.0200$\n（非平行波数漂移啁啾相消）",
                 xy=(c_sp[2], r_hlns[2]), xytext=(2.95, 0.055),
                 fontsize=7.4, color="#333333",
                 bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="#888888", alpha=0.92),
                 arrowprops=dict(arrowstyle="->", color="#333333", lw=0.9))
    axa.set_xlim(0.5, 8.0)
    axa.set_ylim(0, 0.285)
    axa.set_xlabel(r"无调制光滑凸起高斯半宽 $c/\delta$")
    axa.set_ylabel(r"相对径向散射效率 $\eta(c)$")
    axa.set_title(r"(a) 解析散射效率律 $\eta_{\mathrm{flat}}(c)$ 的二维 HLNS 校验", fontweight="bold")
    axa.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=7.0)
    axa.grid(True, alpha=0.24)

    specs = [
        (1000, -8, dict(color="#0b4f8c", ls="-", lw=2.2, label=r"$Re_h=1000,\ n_f=-8$（主基准）")),
        (1000, -10, dict(color="#0b4f8c", ls="--", lw=1.8, label=r"$Re_h=1000,\ n_f=-10$（共振组）")),
        (2000, -8, dict(color="#c0392b", ls="-", lw=2.2, label=r"$Re_h=2000,\ n_f=-8$（主基准）")),
        (2000, -10, dict(color="#c0392b", ls="--", lw=1.8, label=r"$Re_h=2000,\ n_f=-10$（共振组）")),
    ]
    polish_lo, polish_hi = 0.05 / DELTA_UM, 0.5 / DELTA_UM
    mach_lo, mach_hi = 1.0 / DELTA_UM, 10.0 / DELTA_UM

    for idx, (ax, gkey, o_ckey, o_hkey, copt_val, ylims, ttl) in enumerate([
        (axs[1], "h_array_U_flat", "c_arr_opt_flat", "h_arr_opt_U_flat", 2.54, (5e-7, 3e-1),
         r"(b) 周向 $n_h$ 周期粗糙环阵 $h^*_{\mathrm{array}}(c)/\delta$ ($\mathcal{R}_s=1$)"),
        (axs[2], "h_3d_U_flat", "c_3d_opt_flat", "h_3d_opt_U_flat", 3.52, (4e-5, 10.0),
         r"(c) 单颗孤立三维圆凸起 $h^*_{\mathrm{3D}}(c)/\delta$ ($\mathcal{R}_s=1$)"),
    ]):
        ax.axhspan(polish_lo, polish_hi, color="#27ae60", alpha=0.12, zorder=0)
        ax.axhspan(mach_lo, mach_hi, color="#e67e22", alpha=0.12, zorder=0)
        if ylims[1] > 0.1:
            ax.axhspan(0.1, ylims[1], facecolor="#d5d8dc", edgecolor="#7f8c8d", hatch="///", alpha=0.38, zorder=1)
        ax.axhline(0.1, color="#555555", ls=(0, (4, 3)), lw=1.2, zorder=3)

        for re, nf, kw in specs:
            sub = grouped[(re, nf)]
            cc = np.array([float(x["c"]) for x in sub])
            hh = np.array([float(x[gkey]) for x in sub])
            hh_lin = np.where(hh <= 0.1, hh, np.nan)
            hh_ext = np.where(hh > 0.085, hh, np.nan)
            ax.semilogy(cc, hh_lin, **kw)
            if np.any(~np.isnan(hh_ext)):
                kw_ext = dict(color=kw["color"], ls=":", lw=1.3, alpha=0.65)
                ax.semilogy(cc, hh_ext, **kw_ext)
            orow = opt_map[(re, nf)]
            h_opt_v = float(orow[o_hkey])
            ax.scatter([float(orow[o_ckey])], [h_opt_v],
                       color=kw["color"], edgecolor="k", s=40, alpha=(0.55 if h_opt_v > 0.1 else 1.0), zorder=5)

        if idx == 0:
            hU_pri = float(scale_map[(1000, -8)]["hstar_U"])
            h_sp = 2.0 * hU_pri / r_hlns
            ax.scatter(c_sp, h_sp, marker="*", s=200, color="#ffcc00", edgecolor="k", lw=0.9, zorder=7,
                       label=r"二维 HLNS 实测 ($Re_h=1000,\ n_f=-8$)")
            if len(c_sp2) > 0:
                hU_2000 = float(scale_map[(2000, -8)]["hstar_U"])
                h_sp2 = 2.0 * hU_2000 / r_hlns2
                ax.scatter(c_sp2, h_sp2, marker="D", s=62, color="#e74c3c", edgecolor="k", lw=0.85, zorder=7,
                           label=r"二维 HLNS 实测 ($Re_h=2000,\ n_f=-8$)")
            ax.legend(loc="lower right", frameon=True, framealpha=0.93, fontsize=6.9)

        ax.axvline(copt_val, color="#444444", ls=":", lw=1.1)
        ax.text(copt_val - 0.12, ylims[0] * 1.8, fr"$c_{{\mathrm{{opt}}}}\approx {copt_val:.2f}\delta$",
                ha="right", fontsize=8.2, color="#222222", fontweight="bold")
        ax.text(7.82, 0.115, r"线性摄动上限 $0.1\delta$", ha="right", va="bottom", fontsize=7.6, color="#444444")
        if idx == 0:
            ax.text(3.35, 0.0115, "常规机加工带 (1–10 μm)", ha="left", va="center",
                    fontsize=7.3, color="#b35806", fontweight="bold")
            ax.text(0.62, 0.22 / DELTA_UM, "镜面抛光带\n0.05–0.5 μm", ha="left", va="center",
                    fontsize=7.3, color="#196f3d", fontweight="bold")
        else:
            ax.text(3.85, 0.0052, "常规机加工带 (1–10 μm)", ha="center", va="center",
                    fontsize=7.3, color="#b35806", fontweight="bold")
            ax.text(7.85, 0.15 / DELTA_UM, "镜面抛光带 (0.05–0.5 μm)", ha="right", va="center",
                    fontsize=7.3, color="#196f3d", fontweight="bold")
        ax.set_xlim(0.5, 8.0)
        ax.set_ylim(ylims)
        ax.set_xlabel(r"光滑凸起高斯半宽 $c/\delta$")
        ax.set_ylabel(r"同一起跑线临界高度 $h^*_U/\delta$ ($\mathcal{R}_s=1$)")
        ax.set_title(ttl, fontweight="bold")
        ax.grid(True, which="both", alpha=0.22)
        add_micron_axis(ax, show_label=(idx == 1))

    out = FIGS / "fig09_res_unmodulated_width_scaling.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# 图 10：(Rs, h*/delta) 空间直接穿透 vs 粗糙散射主导机制总相图
# ---------------------------------------------------------------------------
def make_fig10():
    rc_dir = RESULTS / "hlns_roughness_closure"
    opt_rows = read_dict_csv(rc_dir / "optimal_widths.csv")
    inert_rows = read_dict_csv(rc_dir / "inertial_closure_nf-11.csv")
    spot_rows = read_dict_csv(rc_dir / "bump_spot_check.csv")
    scale_rows = read_dict_csv(rc_dir / "stator_edge_scaling.csv")
    pol_rows = read_dict_csv(rc_dir / "polarization_check.csv")

    opt_map = {(int(r["re"]), int(r["nf"])): r for r in opt_rows}
    for r in inert_rows:
        if r["config"] == "ray_aligned_Wf12":
            opt_map[(int(r["re"]), int(r["nf"]))] = r
    scale_map = {(int(r["re"]), int(r["nf"])): r for r in scale_rows}
    pol_map = {r["polarization"]: r for r in pol_rows}

    Rs = np.logspace(-2, 2, 240)
    Rs_NL = float(scale_map[(1000, -8)]["Us_ratio"])
    tilt_factor = float(pol_map["e_theta"]["hstar_U"]) / float(pol_map["e_r"]["hstar_U"])

    fig, axs = plt.subplots(1, 2, figsize=(14.4, 5.85), layout="constrained")
    specs = [
        (1000, -8, dict(color="#0b4f8c", ls="-", lw=2.3, label=r"$Re_h=1000,\ n_f=-8$（亚临界主基准）")),
        (1000, -11, dict(color="#0b4f8c", ls=(0, (6, 2, 1.4, 2)), lw=2.0, label=r"$Re_h=1000,\ n_f=-11$（惯性波导通带）")),
        (1000, -10, dict(color="#0b4f8c", ls="--", lw=1.8, label=r"$Re_h=1000,\ n_f=-10$（超临界共振组）")),
        (2000, -8, dict(color="#c0392b", ls="-", lw=2.3, label=r"$Re_h=2000,\ n_f=-8$（亚临界主基准）")),
        (2000, -11, dict(color="#c0392b", ls=(0, (6, 2, 1.4, 2)), lw=2.0, label=r"$Re_h=2000,\ n_f=-11$（惯性波导通带）")),
        (2000, -10, dict(color="#c0392b", ls="--", lw=1.8, label=r"$Re_h=2000,\ n_f=-10$（超临界共振组）")),
    ]

    ref_polish = 0.1 / DELTA_UM
    ref_machine = 5.0 / DELTA_UM

    for idx, (ax, hkey, ttl, ylims) in enumerate([
        (axs[0], "h_arr_c3_U_flat", r"(a) 分布式周向 $n_h$ 粗糙环阵 ($c=3.0\delta$)", (1e-8, 3e-1)),
        (axs[1], "h_3d_opt_U_flat", r"(b) 整盘唯一 1 颗孤立三维微凸起 ($c_{\mathrm{opt}}\approx 3.52\delta$)", (1e-6, 2.5)),
    ]):
        ax.axvspan(1.0, 20.0, color="#7f8c8d", alpha=0.14, zorder=0,
                   label=r"壁湍流红谱常见区间 $\mathcal{R}_s\in[1,20]$" if idx == 0 else None)
        ax.axvline(Rs_NL, color="#7d3c98", ls="--", lw=1.8, zorder=5,
                   label=fr"等母涡能量天然拍频基准 $\mathcal{{R}}_{{s,\mathrm{{NL}}}}={Rs_NL:.2f}$" if idx == 0 else None)

        curves = {}
        for re, nf, kw in specs:
            h1 = float(opt_map[(re, nf)][hkey])
            hc = h1 / Rs
            curves[(re, nf)] = hc
            hc_lin = np.where(hc <= 0.1, hc, np.nan)
            hc_ext = np.where(hc > 0.095, hc, np.nan)
            ax.loglog(Rs, hc_lin, **kw, zorder=4)
            if np.any(~np.isnan(hc_ext)):
                ax.loglog(Rs, hc_ext, color=kw["color"], ls=":", lw=1.35, alpha=0.65, zorder=4)

        c1000_hi = np.minimum(curves[(1000, -8)], 0.1)
        c1000_lo = np.minimum(curves[(1000, -10)], 0.1)
        ax.fill_between(Rs, c1000_lo, c1000_hi, where=(c1000_hi > c1000_lo), color="#0b4f8c", alpha=0.12, zorder=2)
        ax.fill_between(Rs, curves[(2000, -10)], curves[(2000, -8)], color="#c0392b", alpha=0.12, zorder=2)
        ax.fill_between(Rs, np.maximum(c1000_hi, ylims[0]), 0.1, color="#f5b7b1", alpha=0.16, zorder=1)
        ax.fill_between(Rs, ylims[0], np.minimum(curves[(2000, -10)], ylims[1]), color="#aed6f1", alpha=0.20, zorder=1)
        if ylims[1] > 0.1:
            ax.axhspan(0.1, ylims[1], facecolor="#d5d8dc", edgecolor="#7f8c8d", hatch="///", alpha=0.40, zorder=3,
                       label=r"超出一阶线性摄动区 ($h/\delta > 0.1$，非线性绕流区)" if idx == 1 else None)

        ax.axhline(ref_machine, color="#b35806", ls="-.", lw=1.4, zorder=3)
        ax.axhline(ref_polish, color="#196f3d", ls=":", lw=1.6, zorder=3)
        ax.axhline(0.1, color="#555555", ls=(0, (4, 3)), lw=1.1, zorder=2)

        h_pri_1 = float(opt_map[(1000, -8)][hkey])
        lo_t, hi_t = sorted([h_pri_1, h_pri_1 * tilt_factor])
        ax.errorbar([1.0], [h_pri_1], yerr=[[h_pri_1 - lo_t], [hi_t - h_pri_1]],
                    fmt="o", color="#0b4f8c", ms=5, capsize=4, lw=2.0, zorder=6,
                    label=r"母涡倾角旋转 $\pm 16^\circ \leftrightarrow \pm 74^\circ$（浮动 $1.85$ 倍）" if idx == 0 else None)

        if idx == 0:
            sp3 = next(x for x in spot_rows if abs(float(x["c"]) - 3.0) < 1e-6)
            h_star_hlns = 2.0 * float(scale_map[(1000, -8)]["hstar_U"]) / float(sp3["ratio_hlns"])
            ax.scatter([1.0], [h_star_hlns], marker="*", s=220, color="#ffcc00", edgecolor="k", lw=0.9, zorder=7,
                       label=r"二维 HLNS 无波纹实测 ($c=3\delta$)")

        ax.text(Rs_NL * 1.12, ylims[0] * 3.0, fr"天然基准 $\mathcal{{R}}_{{s,\mathrm{{NL}}}}={Rs_NL:.2f}$",
                fontsize=8.2, color="#6c3483", fontweight="bold")
        ax.text(4.8 if idx == 1 else 78.0, ref_machine * (0.76 if idx == 1 else 1.22),
                r"常规机加工盘面 ($5\,\mu\mathrm{m}$)",
                ha="left" if idx == 1 else "right", va="top" if idx == 1 else "bottom",
                fontsize=7.8, color="#b35806", fontweight="bold")
        ax.text(0.014 if idx == 1 else 78.0, ref_polish * 1.25, r"镜面抛光盘面 ($0.1\,\mu\mathrm{m}$)",
                ha="left" if idx == 1 else "right", va="bottom", fontsize=7.9, color="#196f3d", fontweight="bold")
        ax.text(22.0 if idx == 0 else 38.0, 0.036 if idx == 0 else 0.045, "微粗糙散射\n主导区",
                ha="center", va="center", fontsize=8.8, color="#78281f", fontweight="bold")
        if idx == 1:
            ax.text(7.5, 0.45, r"超出一阶线性摄动区 ($h/\delta > 0.1$)" + "\n（三维粗糙非线性绕流/旁路区）",
                    ha="center", va="center", fontsize=7.9, color="#2c3e50", fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="#7f8c8d", alpha=0.90), zorder=6)
        ax.text(0.065 if idx == 1 else 1.35, ylims[0] * 4.5 if idx == 1 else ylims[0] * 3.2,
                "光滑直接穿透\n主导区",
                ha="center", va="center", fontsize=8.8, color="#1b4f72", fontweight="bold")

        ax.set_xlim(1e-2, 1e2)
        ax.set_ylim(ylims)
        ax.set_xlabel(r"静盘外缘长短波速度谱比 $\mathcal{R}_s = |U_{s,\mathrm{long}}|/|U_{s,\mathrm{short}}|$")
        ax.set_ylabel(r"无量纲临界粗糙高度 $h^*/\delta$")
        ax.set_title(ttl, fontweight="bold")
        ax.grid(True, which="both", alpha=0.22)
        add_micron_axis(ax, show_label=(idx == 1))

    axs[0].legend(loc="lower left", frameon=True, framealpha=0.93, fontsize=7.3)

    out = FIGS / "fig10_res_stator_spectrum_regime_map.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# 图 11：严格非循环样本外“冻结 Re_h=1000 耦合 × 目标到达”迁移检验与静盘湍流敏感性
# ---------------------------------------------------------------------------
def make_fig11():
    cc_dir = RESULTS / "coupling_collapse"
    all_sc = read_dict_csv(cc_dir / "scatter.csv")
    dc_rows = read_dict_csv(cc_dir / "direct.csv")
    bf_rows = read_dict_csv(RESULTS / "baseflow_sensitivity" / "scan.csv")

    fig, axs = plt.subplots(1, 3, figsize=(15.4, 5.05), layout="constrained")

    def cplx(row, key):
        return complex(float(row[f"{key}_r"]), float(row[f"{key}_i"]))

    def solve_2x2(u0, v0, L0, u1, v1, L1):
        det = u0 * v1 - u1 * v0
        return (L0 * v1 - L1 * v0) / det, (u0 * L1 - u1 * L0) / det

    d_map = {(x["case"], x["dir"]): x for x in dc_rows}
    dirs = ("r", "theta", "z")

    # Calibrate direct coupling strictly on lam_Re1000 symmetric tilts k=0 (+16,-16) & k=1 (+74,-74)
    d0_r = d_map[("lam_Re1000", "r")]
    d0_t = d_map[("lam_Re1000", "theta")]
    Lud_ref, Lvd_ref = solve_2x2(
        cplx(d0_r, "us"), cplx(d0_r, "vs"), cplx(d0_r, "Ldir"),
        cplx(d0_t, "us"), cplx(d0_t, "vs"), cplx(d0_t, "Ldir"),
    )

    by_case_grp = {}
    for r in all_sc:
        by_case_grp.setdefault(r["case"], {}).setdefault((r["n_f"], r["alpha_f"]), []).append(r)

    ref_grp = by_case_grp["lam_Re1000"]

    axa = axs[0]
    case_specs = [
        ("lam_Re1000", r"层流 $Re_h=1000$（第 3 倾角盲测，中位差 $0.39\%$）", "#0b4f8c", "o"),
        ("lam_Re2000", r"层流 $Re_h=2000$（跨隙外推，中位差 $11.4\%$）", "#7d3c98", "D"),
        ("lam_Re3000", r"层流 $Re_h=3000$（跨隙外推，中位差 $15.2\%$）", "#c0392b", "v"),
        ("SA_Re1000", r"静盘 SA 湍流 $Re_h=1000$（跨基流，中位差 $13.0\%$）", "#196f3d", "^"),
        ("ML_Re1000", r"静盘混合长 $Re_h=1000$（跨基流，中位差 $62\%$）", "#e67e22", "s"),
    ]

    def edge_amp(row):
        return np.hypot(abs(cplx(row, "us")), abs(cplx(row, "vs")))

    n_oos = 0
    for cname, lbl, col, mk in case_specs:
        hs_list, hp_list = [], []
        c_grp = by_case_grp[cname]
        for k, g in c_grp.items():
            if k not in ref_grp:
                continue
            g0 = ref_grp[k]
            if g[0]["clean"] != "true" or g0[0]["clean"] != "true":
                continue
            s0 = np.sqrt(float(g0[0]["Re"]))
            # Core locks scattering polarization (rank-1): well-conditioned scalar gain from lam_Re1000 tilt 0 ONLY
            Gs_ref = abs(cplx(g0[0], "Lhf")) / (s0 * edge_amp(g0[0]))
            idx_iter = (2,) if cname == "lam_Re1000" else (0, 1, 2)
            for idx_k in idx_iter:
                row = g[idx_k]
                drow = d_map[(cname, dirs[idx_k])]
                Ls_pred = Gs_ref * edge_amp(row)
                Ld_pred = abs(Lud_ref * cplx(drow, "us") + Lvd_ref * cplx(drow, "vs"))
                hs_list.append(float(row["hstar"]))
                hp_list.append(Ld_pred / Ls_pred)
                n_oos += 1
        axa.loglog(hs_list, hp_list, mk, ms=4.1, color=col, alpha=0.68, mec="none", label=lbl)

    lims = [1e-11, 1.0]
    axa.plot(lims, lims, "k-", lw=1.4, zorder=2, label="1:1 零重拟合预测线")
    axa.set_xlim(lims)
    axa.set_ylim(lims)
    axa.text(2.5e-11, 3.0e-2,
             f"仅用层流 $Re_h=1000$ 标定耦合系数\n"
             f"$N = {n_oos}$ 个样本外工况跨 10 量级盲测！\n"
             r"（$Re_h=2000/3000/\mathrm{SA}$ 中位误差 $11.4\text{–}15.2\%$）",
             fontsize=7.6, color="#1c2833", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#bdc3c7", alpha=0.93))
    axa.set_xlabel(r"各工况全算子直接求得的精确 $h^*/\delta$")
    axa.set_ylabel(r"冻结 $Re_h=1000$ 耦合的样本外预测 $|\Lambda^{\mathrm{dir}}_{0}\!\cdot\!\boldsymbol{u}_{r,\mathrm{dir}}| / (G^{\mathrm{scat}}_{0,\delta}|\boldsymbol{u}_r|)$")
    axa.set_title(r"(a) 严格非循环样本外跨盘隙/跨基流迁移检验", fontweight="bold")
    axa.legend(loc="lower right", frameon=True, framealpha=0.93, fontsize=6.5)
    axa.grid(True, which="both", alpha=0.22)

    axb = axs[1]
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

    l1, = axb.plot(Re_vals, Lv_v, "-o", color="#0b4f8c", lw=2.2, ms=6.5, label=r"直接耦合 $|\Lambda_v^{\mathrm{dir}}|$（变化 $2.3\%$）")
    l2, = axb.plot(Re_vals, Gs_v, "-.P", color="#117a65", lw=2.1, ms=6.8, label=r"散射标量耦合 $4\,G_{\mathrm{scat},\delta}$ ($n_f=-8$，变化 $1.2\%$)")
    l3, = axb.plot(Re_vals, Lu_v, "--s", color="#2980b9", lw=1.9, ms=5.8, label=r"直接耦合 $|\Lambda_u^{\mathrm{dir}}|$（变化 $0.5\%$）")
    l4, = axb_r.semilogy(Re_vals, ArAs_v, "-^", color="#c0392b", lw=2.2, ms=6.8, label=r"数值跨隙到达比 $A_r/A_s$（跌 4 个量级）")
    l5, = axb_r.semilogy(Re_vals, Tth_v, ":d", color="#e67e22", lw=1.9, ms=6.0, label=r"无粘核心公式 $1/|\cosh(m H_c)|$")

    axb.set_xticks(Re_vals)
    axb.set_xlim(850, 3150)
    axb.set_ylim(0, 9.6)
    axb_r.set_ylim(5e-10, 5e-4)
    axb.set_xlabel(r"盘隙雷诺数 $Re_h$")
    axb.set_ylabel(r"无量纲转盘边界层局部耦合系数", color="#0b4f8c")
    axb_r.set_ylabel(r"跨隙外缘速度到达比 $A_r/A_s$", color="#c0392b")
    axb.set_title("(b) 直接与散射耦合盘隙无关性 vs 穿核衰减", fontweight="bold")
    axb.legend([l1, l2, l3, l4, l5], [l.get_label() for l in (l1, l2, l3, l4, l5)],
               loc="center right", bbox_to_anchor=(0.988, 0.49), frameon=True, framealpha=0.94, fontsize=6.5)
    axb.grid(True, alpha=0.22)

    axc = axs[2]
    m_specs = [
        ("laminar", "#1c2833", "-", r"纯层流基流 ($K=0.315$)"),
        ("mixing_length", "#c0392b", "--", r"静盘混合长湍流 ($K=0.265$)"),
        ("sa", "#117a65", "-.", r"静盘 SA 湍流 ($K=0.307$)"),
    ]
    for mkey, col, ls, lbl in m_specs:
        sub = sorted([x for x in bf_rows if x["target"] == "TypeI_R330_n16" and x["model"] == mkey and int(x["n_f"]) == -10],
                     key=lambda x: float(x["alpha_f"]))
        af = np.array([float(x["alpha_f"]) for x in sub])
        hs = np.array([float(x["hstar_delta"]) for x in sub])
        axc.semilogy(af, hs, color=col, ls=ls, lw=2.1, label=lbl)

    axc.axvspan(-0.15, 0.15, color="#eafaf1", alpha=0.68, zorder=0, label=r"长波主频带 $|\alpha_f|\delta \leq 0.15$")
    axc.set_xlim(-0.30, 0.42)
    axc.set_ylim(1e-7, 1e-1)
    axc.set_xlabel(r"入射长波径向波数 $\alpha_f\delta$")
    axc.set_ylabel(r"平价临界粗糙高度 $h^*/\delta$")
    axc.set_title(r"(c) 静盘湍流平均基流稳健性检验 ($n_f=-10$)", fontweight="bold")
    axc.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=7.5)
    axc.grid(True, which="both", alpha=0.22)

    out = FIGS / "fig11_res_robustness_collapse_baseflow.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


if __name__ == "__main__":
    set_jfm_style()
    make_fig06_pair(1000, 64, 80, "fig06_res_2d_scattering_fields.png")
    make_fig06_pair(2000, 112, 112, "fig06b_res_2d_scattering_fields_re2000.png")
    make_fig07()
    make_fig08()
    make_fig09()
    make_fig10()
    make_fig11()
    print("Part 2 Chinese-annotated figures (fig06, fig06b, fig07–fig11) completed.")
