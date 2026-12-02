#!/usr/bin/env python3
"""
生成技术文档 notes/technical_mastery_guide.md 所需的第 1–5 张中文标注标准图件：
  - notes/figs/fig01_cavity_setup_and_paths.png
  - notes/figs/fig02_wall_taylor_and_grid.png
  - notes/figs/fig03_postprocessing_pipeline.png
  - notes/figs/fig04_res_smooth_axial_profiles.png
  - notes/figs/fig05_res_smooth_wavenumber_spectra.png
"""
import csv
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

_orig_log_call = ticker.LogFormatterSciNotation.__call__
ticker.LogFormatterSciNotation.__call__ = (
    lambda self, x, pos=None: _orig_log_call(self, x, pos).replace(r"\mathdefault", "")
)

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
FIGS = ROOT / "notes" / "figs"
FIGS.mkdir(parents=True, exist_ok=True)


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
        "axes.titlesize": 10.6,
        "axes.labelsize": 10.0,
        "legend.fontsize": 8.3,
        "xtick.labelsize": 9.0,
        "ytick.labelsize": 9.0,
        "axes.linewidth": 0.9,
        "savefig.dpi": 320,
    })


def read_dict_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def read_struct_csv(path):
    return np.atleast_1d(np.genfromtxt(path, delimiter=",", names=True))


def cplx_col(arr, prefix):
    return arr[prefix + "_re"] + 1j * arr[prefix + "_im"]


def sci_tex(val, digits=2):
    if val == 0:
        return "0"
    exp = int(np.floor(np.log10(abs(val))))
    mant = val / (10.0 ** exp)
    return fr"{mant:.{digits}f}\times 10^{{{exp}}}"


# ---------------------------------------------------------------------------
# 图 1：盘腔物理构型与两条竞争感受性路径示意图 + 层流/湍流基流剖面
# ---------------------------------------------------------------------------
def make_fig01():
    prof_rows = read_dict_csv(RESULTS / "turbulent_baseflow" / "profiles_R330.csv")

    fig = plt.figure(figsize=(14.5, 5.15), layout="constrained")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.56, 1.02, 0.84])
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2], sharey=ax_b)

    # --- 子图 (a)：盘腔构型与两条跨隙感受性竞争路径 ---
    ax_a.set_xlim(0, 10.5)
    ax_a.set_ylim(-1.42, 11.6)
    ax_a.axis("off")

    # 顶部静止盘 (zeta = Z)
    ax_a.add_patch(Rectangle((0.3, 10.0), 9.6, 0.65, facecolor="#d5d8dc", edgecolor="#2c3e50", lw=1.05))
    ax_a.text(5.1, 10.98, r"静止盘壁面 ($\zeta = Z = \sqrt{Re_h}\,\delta$，转盘系下 $G_R = -1$)",
              ha="center", va="center", fontsize=9.2, fontweight="bold", color="#1c2833")

    # 静盘 Bödewadt 边界层
    ax_a.add_patch(Rectangle((0.3, 8.2), 9.6, 1.8, facecolor="#fadbd8", edgecolor="none", alpha=0.55))
    ax_a.axhline(8.2, xmin=0.3 / 10.5, xmax=9.9 / 10.5, color="#c0392b", ls=":", lw=1.0)
    ax_a.text(9.8, 9.55, r"静盘 Bödewadt 边界层 (外缘 $\zeta_s$)", ha="right", va="center", fontsize=8.3, color="#922b21")

    # 中间无粘旋转核心区
    ax_a.add_patch(Rectangle((0.3, 1.7), 9.6, 6.5, facecolor="#f7f9fb", edgecolor="none", zorder=0))
    ax_a.text(5.35, 5.15,
              "无粘旋转核心区 ($H_c = \\zeta_s - \\zeta_r$)\n"
              r"Poincaré 跨隙滤波器：$P'' = m^2 P$， $m^2 = k_h^2 \frac{\sigma_{\mathrm{eff}}^2}{\sigma_{\mathrm{eff}}^2 - 4K^2}$",
              ha="center", va="center", fontsize=8.5, color="#2c3e50",
              bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#bdc3c7", alpha=0.94))

    # 转盘边界层
    ax_a.add_patch(Rectangle((0.3, 0.0), 9.6, 1.7, facecolor="#d6eaf8", edgecolor="none", alpha=0.58))
    ax_a.axhline(1.7, xmin=0.3 / 10.5, xmax=9.9 / 10.5, color="#1b4f72", ls="--", lw=1.0)
    ax_a.text(9.8, 1.94, r"转盘边界层外缘 ($\zeta_r \approx 3.93\delta$)", ha="right", va="bottom",
              fontsize=8.3, color="#1b4f72")

    # 转盘壁面与局域物理微粗糙元
    xr = np.linspace(0.3, 9.9, 600)
    env_r = np.exp(-0.5 * ((xr - 4.45) / 0.34) ** 2)
    bump = 0.36 * env_r * (0.55 + 0.45 * np.cos(14.0 * (xr - 4.45)))
    poly_pts = [(0.3, -0.68)] + list(zip(xr, bump)) + [(9.9, -0.68)]
    ax_a.add_patch(Polygon(poly_pts, closed=True, facecolor="#aeb6bf", edgecolor="#1c2833", lw=1.15))
    mask_b = (xr >= 3.65) & (xr <= 5.25)
    ax_a.fill_between(xr[mask_b], 0.0, bump[mask_b], color="#d35400", alpha=0.75, zorder=3)
    ax_a.text(4.45, -0.34, r"微粗糙元 $\hat{h}(r)$", ha="center", va="center",
              fontsize=7.6, color="white", fontweight="bold", zorder=4)
    ax_a.text(5.1, -1.08, r"旋转盘壁面 ($\zeta = 0$，角速度 $\Omega$，粗糙元定常 $\omega_h \equiv 0$)：$\hat{h}(r)\mathrm{e}^{\mathrm{i}n_h\theta}$",
              ha="center", va="center", fontsize=9.0, fontweight="bold", color="#1c2833")

    # 静盘无散母涡对雷诺应力源框
    ax_a.add_patch(FancyBboxPatch((0.72, 8.45), 4.82, 1.32, boxstyle="round,pad=0.12",
                                  fc="#fff5f0", ec="#cb4335", lw=1.2))
    ax_a.text(3.13, 9.11,
              "静盘无散螺旋母涡对 $(\\boldsymbol{u}_a, \\boldsymbol{u}_b)$\n"
              r"雷诺应力源 $\boldsymbol{f}_{\mathrm{NL}} = -\nabla\cdot(\boldsymbol{u}_a\otimes\boldsymbol{u}_b + \boldsymbol{u}_b\otimes\boldsymbol{u}_a)$",
              ha="center", va="center", fontsize=8.1, color="#78281f")

    # 路径 (1)：光滑直接路径（和频短波指数衰减）
    z_p1 = np.linspace(8.4, 1.3, 200)
    env_p1 = 0.38 * np.exp(-0.48 * (8.4 - z_p1))
    x_p1 = 2.05 + env_p1 * np.sin(9.0 * (8.4 - z_p1))
    ax_a.plot(x_p1, z_p1, color="#1f618d", lw=1.8, ls="--")
    ax_a.add_patch(FancyArrowPatch((2.05, 2.2), (2.05, 0.95), arrowstyle="-|>",
                                   mutation_scale=12, color="#1f618d", lw=1.5, ls="--"))
    ax_a.text(0.48, 6.42,
              "路径 (1) 光滑直接穿透\n"
              r"和频短波 $(n_f=16,\ \omega=8)$" + "\n"
              r"穿核衰减 $\mathrm{e}^{-m\zeta}$（盘隙加宽" + "\n"
              r"$1000\to 2000$ 暴跌 $467$ 倍）",
              fontsize=7.7, color="#1f618d", fontweight="bold",
              bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#1f618d", alpha=0.90))

    # 路径 (2) 第一棒：差频拍频长波顺畅跨腔
    z_p2 = np.linspace(8.4, 0.88, 220)
    x_p2 = 4.45 + 0.22 * np.sin(2.1 * (8.4 - z_p2))
    ax_a.plot(x_p2, z_p2, color="#c0392b", lw=2.3)
    ax_a.add_patch(FancyArrowPatch((4.45, 2.3), (4.45, 0.95), arrowstyle="-|>",
                                   mutation_scale=14, color="#c0392b", lw=2.2))
    ax_a.text(5.68, 7.18,
              "路径 (2) 第一棒：差频拍频长波\n"
              r"$(n_f=-8,-10,-11;\ \alpha_f\delta=0.10)$" + "\n"
              "低损贯穿核心 / 惯性波导通带",
              fontsize=7.9, color="#922b21", fontweight="bold",
              bbox=dict(boxstyle="round,pad=0.18", fc="#fff8f6", ec="#c0392b", alpha=0.92))

    # 路径 (2) 第二棒：边界层内部双线性散射节点与下游 Type-I 放大
    ax_a.scatter([4.45], [0.80], s=130, color="#f39c12", edgecolor="#7e5109", lw=1.2, zorder=6)
    ax_a.annotate("第二棒：层内双线性体积散射\n"
                  r"$\boldsymbol{f}_{\mathrm{vol}}$ 集中于 $\zeta\approx 1.5\delta$ ($n_f+n_h=16$)",
                  xy=(4.55, 0.80), xytext=(4.82, 2.85),
                  fontsize=7.9, color="#7e5109", fontweight="bold",
                  bbox=dict(boxstyle="round,pad=0.18", fc="#fef9e7", ec="#d68910", alpha=0.94),
                  arrowprops=dict(arrowstyle="->", color="#9a7d0a", lw=1.2))

    xr_w = np.linspace(4.65, 9.55, 320)
    amp_w = 0.08 * np.exp(0.42 * (xr_w - 4.65))
    yw = 0.80 + np.minimum(amp_w, 0.58) * np.sin(10.5 * (xr_w - 4.65))
    ax_a.plot(xr_w, yw, color="#b03a2e", lw=2.0)
    ax_a.add_patch(FancyArrowPatch((9.45, 0.80), (9.85, 0.80), arrowstyle="-|>",
                                   mutation_scale=13, color="#b03a2e", lw=1.9))
    ax_a.text(7.65, 1.42, r"下游空间放大的 Type-I 横流模态 ($n_{\mathrm{out}}=16,\ \omega=8$)",
              ha="center", fontsize=7.9, color="#922b21", fontweight="bold")
    ax_a.set_title("(a) 随盘旋转系下两条跨隙感受性竞争路径物理示意图", fontweight="bold")

    # --- 子图 (b) & (c)：实算层流/静盘湍流基流剖面 ---
    styles = {
        "laminar": dict(color="#0b3c6d", ls="-", lw=2.1, label="纯层流基流"),
        "mixing_length": dict(color="#c0392b", ls="--", lw=2.0, label="静盘混合长湍流"),
        "SA": dict(color="#117a65", ls="-.", lw=2.0, label="静盘 SA 湍流"),
    }
    Z = np.sqrt(1000.0)
    handles_b = []
    for model, st in styles.items():
        sub = sorted([r for r in prof_rows if r["model"] == model],
                     key=lambda r: float(r["zeta_over_delta"]))
        zeta = np.array([float(r["zeta_over_delta"]) for r in sub])
        G = np.array([float(r["G"]) for r in sub])
        F = np.array([float(r["F"]) for r in sub])
        nut = np.array([float(r["nut"]) for r in sub])

        ln, = ax_b.plot(G, zeta, color=st["color"], ls=st["ls"], lw=st["lw"], label=st["label"] + r"：$G(\zeta)$")
        handles_b.append(ln)
        ax_b.plot(3.0 * F, zeta, color=st["color"], ls=st["ls"], lw=1.15, alpha=0.72)
        ax_c.plot(nut, zeta, color=st["color"], ls=st["ls"], lw=st["lw"], label=st["label"])

    handles_b.append(Line2D([0], [0], color="#444444", lw=1.15, alpha=0.75, label=r"细线：径向速度 $3F(\zeta)$"))

    for ax in (ax_b, ax_c):
        ax.axhline(3.93, color="#1b4f72", ls="--", lw=1.0, alpha=0.85)
        ax.axhline(Z - 4.89, color="#555555", ls=":", lw=1.0, alpha=0.75)
        ax.set_ylim(0, Z)
        ax.grid(True, alpha=0.22)

    ax_b.axvline(0.0, color="0.65", lw=0.7)
    ax_b.text(0.50, 4.4, r"转盘外缘 $\zeta_r \approx 3.93\delta$", fontsize=8.0, color="#1b4f72")
    ax_b.text(0.42, Z - 5.9, r"层流静盘外缘 $\zeta_s = 26.73\delta$", fontsize=7.9, color="#444444")
    ax_b.set_xlim(-0.36, 1.04)
    ax_b.set_xlabel(r"无量纲平均速度 $G(\zeta)$ 与 $3F(\zeta)$")
    ax_b.set_ylabel(r"轴向无量纲坐标 $\zeta / \delta \in [0,\ 31.62]$")
    ax_b.set_title(r"(b) 基流速度剖面 ($Re_h=1000,\ R=330$)", fontweight="bold")
    ax_b.legend(handles=handles_b, loc="center right", frameon=True, framealpha=0.93, fontsize=7.7)

    ax_c.axhspan(0, 3.93, color="#d6eaf8", alpha=0.35, zorder=0)
    ax_c.text(2.05, 11.5, "旋转核心与转盘层\n保持转捩前层流态\n" + r"($\nu_t/\nu = 0$)",
              fontsize=8.2, color="#1b4f72", ha="left",
              bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#aed6f1", alpha=0.92))
    ax_c.set_xlim(-0.25, 7.4)
    ax_c.set_xlabel(r"无量纲涡黏度比 $\nu_t / \nu$")
    ax_c.set_title(r"(c) 静盘湍流涡黏度分布 $\nu_t/\nu$", fontweight="bold")
    ax_c.legend(loc="lower right", frameon=True, framealpha=0.93, fontsize=8.0)

    out = FIGS / "fig01_cavity_setup_and_paths.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# 图 2：粗糙壁面一阶 Taylor 滑移搬移、径向计算域海绵层与交错谱网格
# ---------------------------------------------------------------------------
def make_fig02():
    fig = plt.figure(figsize=(14.5, 5.25), layout="constrained")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.26, 1.0], height_ratios=[1.06, 1.0])
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[1, 0])
    ax_c = fig.add_subplot(gs[:, 1])

    # --- 子图 (a)：粗糙壁面 Taylor 展开搬移与三步光滑域 HLNS 求解链 ---
    ax_a.set_xlim(0, 12.1)
    ax_a.set_ylim(0, 4.6)
    ax_a.axis("off")

    xw = np.linspace(0.22, 3.32, 240)
    yw = 1.35 + 0.55 * np.exp(-0.5 * ((xw - 1.77) / 0.55) ** 2) * np.cos(5.5 * (xw - 1.77))
    ax_a.fill_between(xw, 0.52, yw, color="#d5dbdb", alpha=0.85)
    ax_a.plot(xw, yw, color="#1c2833", lw=1.7)
    ax_a.plot([0.22, 3.32], [1.35, 1.35], color="#c0392b", ls="--", lw=1.5)
    ax_a.annotate("", xy=(1.77, 1.35), xytext=(1.77, 1.90),
                  arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.4))
    ax_a.text(1.77, 3.92, "壁面边界条件一阶 Taylor\n搬移至光滑参考面 $\\zeta = 0$",
              ha="center", va="center", fontsize=8.6, fontweight="bold", color="#922b21")
    ax_a.text(1.77, 2.76,
              r"$\boldsymbol{U}_{\mathrm{tot}}(r,\theta,\zeta_w,t)=\mathbf{0}$" + "\n"
              r"$\Rightarrow \boldsymbol{u}(0) + \hat{h}\partial_\zeta\boldsymbol{U}(0) \approx \mathbf{0}$",
              ha="center", va="center", fontsize=8.2,
              bbox=dict(boxstyle="round,pad=0.2", fc="#fff8f6", ec="#c0392b"))
    ax_a.text(1.77, 0.22, r"光滑参考平面 $\zeta=0$ ($h \ll \delta$)",
              ha="center", fontsize=7.9, color="#922b21")

    boxes = [
        (3.75, 3.12, "#ebf5fb", "#2471a3",
         r"第 1 步 $O(\epsilon_s^2)$：$\mathcal{L}_{\mathrm{HLNS}}(n_f,\omega)\boldsymbol{q}_f = [\boldsymbol{f}_{\mathrm{NL}};0]$" + "\n"
         r"静盘无散雷诺应力源驱动，上下壁面无滑移 $\boldsymbol{u}_f|_{0,Z}=\mathbf{0}$"),
        (3.75, 1.68, "#fef9e7", "#b7950b",
         r"第 2 步 $O(\epsilon_h)$：$\mathcal{L}_{\mathrm{HLNS}}(n_h,0)\boldsymbol{q}_h = \mathbf{0}$" + "\n"
         r"基流在粗糙壁处的一阶定常滑移源 $\boldsymbol{u}_h|_0 = -\hat{h}(r)\partial_\zeta\boldsymbol{U}_0|_0$"),
        (3.75, 0.22, "#fdedec", "#cb4335",
         r"第 3 步 $O(\epsilon_s^2\epsilon_h)$：$\mathcal{L}_{\mathrm{HLNS}}(n_f+n_h,\omega)\boldsymbol{q}_{\mathrm{scat}} = [\boldsymbol{f}_{\mathrm{vol}};0]$" + "\n"
         r"层内体积交叉源 $\boldsymbol{f}_{\mathrm{vol}} = -\mathcal{C}(\boldsymbol{u}_h,\boldsymbol{u}_f)-\mathcal{C}(\boldsymbol{u}_f,\boldsymbol{u}_h)$ + 壁面二级滑移 $\boldsymbol{u}_{\mathrm{scat}}|_0 = -\hat{h}\partial_\zeta\boldsymbol{u}_f|_0$"),
    ]
    for bx, by, fc, ec, txt in boxes:
        ax_a.add_patch(FancyBboxPatch((bx, by), 7.65, 1.12, boxstyle="round,pad=0.10", fc=fc, ec=ec, lw=1.25))
        ax_a.text(bx + 3.825, by + 0.56, txt, ha="center", va="center", fontsize=7.85, color="#1c2833")

    ax_a.annotate("", xy=(7.58, 1.38), xytext=(7.58, 1.68),
                  arrowprops=dict(arrowstyle="->", color="#cb4335", lw=1.45))
    ax_a.annotate("", xy=(11.50, 0.78), xytext=(11.50, 3.68),
                  arrowprops=dict(arrowstyle="->", color="#2471a3", lw=1.5, connectionstyle="arc3,rad=-0.26"))
    ax_a.set_title("(a) 正则摄动壁面搬移与光滑矩形域三步单向 HLNS 求解链", fontweight="bold")

    # --- 子图 (b)：全局径向计算域功能分区图 r/delta in [180, 550] ---
    r = np.linspace(180, 550, 741)
    sponge = 4.0 * np.maximum(1.0 - (r - 180.0) / 40.0, 0.0) ** 2 + \
             4.0 * np.maximum(1.0 - (550.0 - r) / 30.0, 0.0) ** 2
    env_src = 3.2 * np.exp(-0.5 * ((r - 304.0) / 12.0) ** 2)
    env_rgh = 2.5 * np.exp(-0.5 * ((r - 304.0) / 10.0) ** 2)

    ax_b.axvspan(180, 220, color="#d5dbdb", alpha=0.65, label=r"首尾海绵层 $[180,220]$ 与 $[520,550]$")
    ax_b.axvspan(520, 550, color="#d5dbdb", alpha=0.65)
    ax_b.axvspan(360, 384, color="#fdebd0", alpha=0.85, label=r"直接路径平台窗 $[360,384]\delta$")
    ax_b.axvspan(396, 420, color="#d4efdf", alpha=0.85, label=r"散射干净平台窗 $[396,420]\delta$")

    ax_b.plot(r, sponge, color="#2c3e50", lw=2.0, label=r"抛物线海绵阻尼 $\sigma_{\mathrm{sp}}(r)$")
    ax_b.plot(r, env_src, color="#c0392b", lw=1.9, label=r"静盘源包络 $\boldsymbol{f}_{\mathrm{NL}}$ ($r_0=304\delta, W_f=12\delta$)")
    ax_b.plot(r, env_rgh, color="#1f618d", ls="--", lw=1.8, label=r"转盘粗糙元包络 $\hat{h}(r)$ ($W_0=10\delta$)")
    ax_b.axvline(348.0, color="#7d3c98", ls="-.", lw=1.6)
    ax_b.text(345.5, 2.65, r"折回基准点 $r_*=348\delta$", ha="right", fontsize=8.0, color="#7d3c98", fontweight="bold",
              bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#d2b4de", alpha=0.92))
    ax_b.text(223.0, 3.82, r"无阻尼真实物理域 ($\sigma_{\mathrm{sp}}\equiv 0$)",
              ha="left", fontsize=8.0, color="#1c2833")

    ax_b.set_xlim(180, 550)
    ax_b.set_ylim(0, 4.35)
    ax_b.set_xlabel(r"无量纲半径 $r/\delta$")
    ax_b.set_ylabel(r"海绵阻尼 $\sigma_{\mathrm{sp}}/\Omega$ 与包络示意")
    ax_b.set_title(r"(b) 全局径向计算域功能分区 ($r/\delta \in [180,\ 550]$)", fontweight="bold")
    ax_b.legend(loc="upper right", ncol=2, frameon=True, framealpha=0.93, fontsize=7.4)
    ax_b.grid(True, alpha=0.22)

    # --- 子图 (c)：轴向 P_N-P_{N-2} Chebyshev + 径向四阶半点交错网格 ---
    N_demo = 8
    z_cheb = 0.5 * (1.0 - np.cos(np.pi * np.arange(N_demo + 1) / N_demo))
    r_int = np.arange(1, 6, dtype=float)
    r_half = r_int[:-1] + 0.5

    for ri in r_int:
        ax_c.axvline(ri, color="#d6dbdf", lw=0.8, zorder=1)
    for zj in z_cheb:
        ax_c.axhline(zj, color="#d6dbdf", lw=0.8, zorder=1)

    RR_v, ZZ_v = np.meshgrid(r_int, z_cheb)
    ax_c.scatter(RR_v.ravel(), ZZ_v.ravel(), s=48, color="#1f618d", edgecolor="white", lw=0.6,
                 zorder=4, label=r"速度节点 $(u,v,w)$：整点 $(r_i, \zeta_j)$，$j=0\dots N$")

    RR_p, ZZ_p = np.meshgrid(r_half, z_cheb[1:-1])
    ax_c.scatter(RR_p.ravel(), ZZ_p.ravel(), s=54, marker="s", facecolor="#e67e22", edgecolor="#6e2c00",
                 lw=0.7, zorder=4, label=r"压力 $p$ 与连续性方程：半点 $(r_{k+1/2}, \zeta_j)$，$j=1\dots N-1$")

    RR_x, ZZ_x = np.meshgrid(r_half, [0.0, 1.0])
    ax_c.scatter(RR_x.ravel(), ZZ_x.ravel(), s=65, marker="x", color="#c0392b", lw=1.8,
                 zorder=5, label=r"剔除上下壁面压力自由度（$P_N\text{–}P_{N-2}$ 根除伪压模）")

    zj_st = z_cheb[4]
    ax_c.plot([1.5, 4.5], [zj_st, zj_st], color="#8e44ad", lw=2.4, zorder=3)
    ax_c.scatter([3.0], [zj_st], s=130, facecolor="none", edgecolor="#8e44ad", lw=2.2, zorder=6)
    for rk, wt in zip([1.5, 2.5, 3.5, 4.5], ["-1/16", "+9/16", "+9/16", "-1/16"]):
        ax_c.text(rk, zj_st + 0.042, wt, ha="center", va="bottom", fontsize=7.9,
                  color="#6c3483", fontweight="bold",
                  bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="#d2b4de", alpha=0.92))
    ax_c.text(3.0, zj_st - 0.068, r"整点压力四阶插值模板 $\mathrm{Iph}$", ha="center",
              fontsize=8.1, color="#6c3483", fontweight="bold")

    ax_c.set_xlim(0.65, 5.35)
    ax_c.set_ylim(-0.08, 1.18)
    ax_c.set_xticks(list(r_int) + list(r_half))
    ax_c.set_xticklabels([r"$r_{i-2}$", r"$r_{i-1}$", r"$r_i$", r"$r_{i+1}$", r"$r_{i+2}$",
                          r"$r_{i-\frac{3}{2}}$", r"$r_{i-\frac{1}{2}}$", r"$r_{i+\frac{1}{2}}$", r"$r_{i+\frac{3}{2}}$"],
                         fontsize=8.2)
    ax_c.set_ylabel(r"归一化轴向 Chebyshev 坐标 $\zeta / Z \in [0, 1]$")
    ax_c.set_title(r"(c) 轴向 $P_N\text{–}P_{N-2}$ 谱空间 + 径向四阶半点交错网格", fontweight="bold")
    ax_c.legend(loc="upper center", frameon=True, framealpha=0.94, fontsize=7.8)

    out = FIGS / "fig02_wall_taylor_and_grid.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# 图 3：模态纯度失配率检验、空间指数增长与 WKB 折回干净平台后处理流程
# ---------------------------------------------------------------------------
def make_fig03():
    rad_rows = read_dict_csv(RESULTS / "hlns_direct_vs_scattering" / "modal_audit" / "re1000_n64_nf-8_radial_modes.csv")
    sub = [r for r in rad_rows if 348.0 <= float(r["r"]) <= 420.0]
    r = np.array([float(x["r"]) for x in sub])
    mm_scat = 100.0 * np.array([float(x["scat_mismatch"]) for x in sub])
    mm_dir = 100.0 * np.array([float(x["dir_mismatch"]) for x in sub])
    v_znorm = np.array([float(x["v_tot_znorm_abs"]) for x in sub])
    c_adj_raw = np.array([float(x["c_adj_scat_abs"]) for x in sub])
    fold_adj = np.array([float(x["scat_fold_adj_abs"]) for x in sub])
    fold_fit = np.array([float(x["scat_fold_fit_abs"]) for x in sub])
    dir_fold_adj = np.array([float(x["dir_fold_adj_abs"]) for x in sub])
    dir_fold_fit = np.array([float(x["dir_fold_fit_abs"]) for x in sub])

    fig, axs = plt.subplots(1, 3, figsize=(14.6, 4.65), layout="constrained")

    for ax in axs:
        ax.axvspan(360, 384, color="#fdebd0", alpha=0.82, zorder=0)
        ax.axvspan(396, 420, color="#d4efdf", alpha=0.82, zorder=0)
        ax.set_xlim(348, 420)
        ax.set_xlabel(r"测量站无量纲半径 $r/\delta$")
        ax.grid(True, which="both", alpha=0.22)

    # 子图 (a)：剖面形状失配率 (%)
    axs[0].plot(r, mm_scat, color="#c0392b", lw=2.2, label=r"粗糙散射路径 ($n_f=-8,\ n_h=24$)")
    axs[0].plot(r, mm_dir, color="#1f618d", ls="--", lw=1.8, label=r"光滑直接路径 ($n_f=16$)")
    i360 = int(np.argmin(np.abs(r - 360.0)))
    i408 = int(np.argmin(np.abs(r - 408.0)))
    axs[0].scatter([360.0, 408.0], [mm_scat[i360], mm_scat[i408]], color="#c0392b", edgecolor="k", s=42, zorder=5)
    axs[0].annotate(f"$r=360\\delta$：{mm_scat[i360]:.1f}%\n（近场非模态尾迹未退尽）",
                    xy=(360.0, mm_scat[i360]), xytext=(362.5, mm_scat[i360] + 5.5),
                    fontsize=8.0, color="#922b21", fontweight="bold",
                    arrowprops=dict(arrowstyle="->", color="#922b21", lw=1.0))
    axs[0].annotate(f"$r=408\\delta$：{mm_scat[i408]:.1f}%\n（Type-I 模态能量占比 >99.9%）",
                    xy=(408.0, mm_scat[i408]), xytext=(371.0, 14.5),
                    fontsize=8.0, color="#196f3d", fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#27ae60", alpha=0.92),
                    arrowprops=dict(arrowstyle="->", color="#196f3d", lw=1.0))
    axs[0].set_ylim(0, 48)
    axs[0].set_ylabel("转盘边界层剖面形状失配率 (%)")
    axs[0].set_title("(a) 模态纯度诊断（剖面形状失配率）", fontweight="bold")
    axs[0].legend(loc="upper right", frameon=True, framealpha=0.93)

    # 子图 (b)：未折回物理波幅沿下游指数增长
    axs[1].semilogy(r, v_znorm, color="#2c3e50", lw=2.2, label=r"HLNS 原始幅值 $|\hat{v}_{\mathrm{scat}}(r, 1.51\delta)|$")
    axs[1].semilogy(r, c_adj_raw, color="#c0392b", ls="--", lw=2.0, label=r"逐站原位伴随幅值 $|c_{\mathrm{adj}}(r)|$")
    axs[1].scatter([r[0], r[-1]], [v_znorm[0], v_znorm[-1]], color="#2c3e50", s=38, zorder=5)
    axs[1].annotate(fr"${sci_tex(v_znorm[0], 2)}$", (r[0], v_znorm[0]), xytext=(6, 8),
                    textcoords="offset points", fontsize=8.3, fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.82))
    axs[1].annotate(fr"${sci_tex(v_znorm[-1], 2)}$" + "\n（空间放大 $10$ 倍！）",
                    (r[-1], v_znorm[-1]), xytext=(-108, -6),
                    textcoords="offset points", fontsize=8.0, color="#c0392b", fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.84))
    axs[1].set_ylabel(r"折回前物理速度幅值 ($\Omega\delta$)")
    axs[1].set_title("(b) 折回前下游指数空间增长", fontweight="bold")
    axs[1].legend(loc="upper left", frameon=True, framealpha=0.93)

    # 子图 (c)：向 r_* = 348 delta 逆向 WKB 折回后的干净平台
    axs[2].plot(r, fold_adj * 1e4, color="#c0392b", lw=2.3, label="散射路径折回幅值（伴随投影）")
    axs[2].plot(r, fold_fit * 1e4, color="#1f618d", ls="--", lw=1.9, label="散射路径折回幅值（最小二乘拟合）")
    clean_mask = (r >= 396.0) & (r <= 420.0)
    plat_val = np.mean(fold_adj[clean_mask])
    axs[2].axhline(plat_val * 1e4, xmin=(396 - 348) / 72, xmax=1.0, color="#196f3d", ls=":", lw=1.6)
    axs[2].text(408.0, plat_val * 1e4 - 0.36,
                f"干净平台窗 $[396,420]\\delta$\n"
                fr"$|A_{{\mathrm{{scat}}}}|={sci_tex(plat_val, 2)}$" + "\n"
                "（两种提取法仅差 1.0%）",
                ha="center", va="top", fontsize=7.9, color="#196f3d", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#27ae60", alpha=0.93))
    axs[2].text(372.0, 3.15, "尾迹过渡区\n$[360,384]\\delta$", ha="center", fontsize=8.0, color="#b9770e", fontweight="bold")
    axs[2].set_ylim(1.3, 3.55)
    axs[2].set_ylabel(r"折回等效幅值 $|A_{\mathrm{fold}}(r_*=348\delta)| \times 10^4$")
    axs[2].set_title(r"(c) WKB 逆向折回干净平台 ($r_*=348\delta$)", fontweight="bold")
    axs[2].legend(loc="upper right", frameon=True, framealpha=0.93)

    ax_in = inset_axes(axs[2], width="44%", height="34%", loc="lower left", borderpad=1.7)
    ax_in.axvspan(360, 384, color="#fdebd0", alpha=0.9)
    ax_in.plot(r, dir_fold_adj * 1e6, color="k", lw=1.6, label="直接伴随")
    ax_in.plot(r, dir_fold_fit * 1e6, color="#2471a3", ls="--", lw=1.3, label="直接拟合")
    ax_in.set_xlim(350, 400)
    ax_in.set_ylim(0.88, 1.22)
    ax_in.set_title(r"直接路径平台 ($\times 10^6$)", fontsize=7.4)
    ax_in.tick_params(labelsize=7.0)
    ax_in.grid(True, alpha=0.2)

    out = FIGS / "fig03_postprocessing_pipeline.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# 图 4：光滑盘腔跨隙水平速度幅值、展开相位与轴向压力功通量剖面
# ---------------------------------------------------------------------------
def make_fig04():
    fine = RESULTS / "hlns_smooth_gap" / "fine"
    pred = read_struct_csv(fine / "prediction.csv")

    fig, axes = plt.subplots(3, 2, figsize=(11.4, 9.5), sharex=True, layout="constrained")
    colors = {1000: ("#0b4f8c", "-"), 2000: ("#c0392b", "--")}
    titles = {
        -9: r"$n = -9$（倏逝衰减区：$|\overline{\sigma}_{\mathrm{eff}}|/f = 2.59,\ 2.70 > 1$）",
        -11: r"$n = -11$（惯性波导通带：$|\overline{\sigma}_{\mathrm{eff}}|/f = 0.41,\ 0.50 < 1$）",
    }

    for col, n in enumerate((-9, -11)):
        in_ax = inset_axes(axes[2, col], width="100%", height="100%",
                           bbox_to_anchor=(0.17, 0.10, 0.50, 0.44),
                           bbox_transform=axes[2, col].transAxes, loc="lower left")
        jz_scale = 1e4 if col == 0 else 1e3
        for re, (color, ls) in colors.items():
            tag = f"Re{re}_n{n}"
            vel = read_struct_csv(fine / f"{tag}_velocity.csv")
            flx = read_struct_csv(fine / f"{tag}_flux.csv")
            prow = pred[(pred["n"] == n) & (pred["Re"] == re)][0]
            zr, zs = float(prow["zr_over_gap"]), float(prow["zs_over_gap"])

            z = vel["z_over_gap"]
            u = cplx_col(vel, "u")
            v = cplx_col(vel, "v")
            uh = np.hypot(np.abs(u), np.abs(v))
            us = u[np.argmin(np.abs(z - zs))]

            lbl = fr"$Re_h={re}$（核心净厚 $H_c={float(prow['Hc_over_delta']):.1f}\delta$）"
            axes[0, col].semilogy(z, np.maximum(uh, 1e-12), color=color, ls=ls, lw=2.1, label=lbl)

            interior = (z > 0.0) & (z < 1.0)
            ph = np.rad2deg(np.unwrap(np.angle(u[interior] / us)))
            ph -= ph[np.argmin(np.abs(z[interior] - zs))]
            axes[1, col].plot(z[interior], ph, color=color, ls=ls, lw=2.0, label=lbl)

            zf = flx["z_over_gap"]
            jz = flx["axial_pressure_work"]
            axes[2, col].plot(zf, jz * jz_scale, color=color, ls=ls, lw=2.0, label=lbl)

            cmask = (zf >= 0.16) & (zf <= 0.55)
            in_ax.plot(zf[cmask], jz[cmask] * 1e6, color=color, ls=ls, lw=1.75)

            for r_ax in axes[:, col]:
                r_ax.axvline(zr, color=color, ls=":", lw=0.9, alpha=0.55)
                r_ax.axvline(zs, color=color, ls=":", lw=0.9, alpha=0.55)

        in_ax.axhline(0.0, color="0.5", lw=0.7)
        in_ax.set_xlim(0.16, 0.55)
        in_ax.set_title(r"核心区放大 $J_z \times 10^6$ $[0.16,0.55]$", fontsize=7.5)
        in_ax.tick_params(labelsize=7.2)
        in_ax.grid(True, alpha=0.22)

        axes[2, col].axhline(0.0, color="0.55", lw=0.8)
        axes[2, col].set_xlabel(r"归一化轴向坐标 $z/H = \zeta/Z$（$0$：旋转盘 $\to$ $1$：静止盘）")
        for r_ax in axes[:, col]:
            r_ax.grid(True, alpha=0.22)
            r_ax.set_xlim(0, 1)

    axes[0, 0].set_ylim(2e-5, 8e-2)
    axes[0, 1].set_ylim(2e-5, 8e-2)
    axes[0, 0].annotate("倏逝穿核指数衰减：\n$Re_h=2000$ 较 $1000$ 再跌 $4.4$ 倍",
                        xy=(0.24, 1.45e-4), xytext=(0.30, 3.3e-5),
                        fontsize=7.9, color="#922b21", fontweight="bold",
                        bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#c0392b", alpha=0.92),
                        arrowprops=dict(arrowstyle="->", color="#922b21", lw=1.0))
    axes[0, 1].annotate("惯性波导通带：跨核零指数衰减\n（$Re_h=2000$ 与 $1000$ 幅值持平！）",
                        xy=(0.24, 3.8e-3), xytext=(0.14, 1.4e-4),
                        fontsize=7.9, color="#0b4f8c", fontweight="bold",
                        bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#0b4f8c", alpha=0.92),
                        arrowprops=dict(arrowstyle="->", color="#0b4f8c", lw=1.0))

    axes[0, 0].set_title(f"(a) {titles[-9]}", fontweight="bold")
    axes[0, 1].set_title(f"(b) {titles[-11]}", fontweight="bold")
    axes[1, 0].set_title(r"(c) 轴向相位平缓锁定 ($n=-9$)", loc="left", fontweight="bold")
    axes[1, 1].set_title(r"(d) 惯性波跨核斜向传播相位偏转 ($n=-11$)", loc="left", fontweight="bold")
    axes[2, 0].set_title(r"(e) 轴向压力功通量 $J_z \times 10^4$ ($n=-9$)", loc="left", fontweight="bold")
    axes[2, 1].set_title(r"(f) 轴向压力功通量 $J_z \times 10^3$ ($n=-11$)", loc="left", fontweight="bold")

    axes[0, 0].set_ylabel(r"水平速度模 $\sqrt{|\hat{u}|^2+|\hat{v}|^2}/(\Omega\delta)$")
    axes[1, 0].set_ylabel(r"展开相位 $\arg(\hat{u}/\hat{u}_s)$ [度]")
    axes[2, 0].set_ylabel(r"轴向压力功 $J_z \times 10^4$")
    axes[2, 1].set_ylabel(r"轴向压力功 $J_z \times 10^3$")
    axes[0, 0].legend(loc="upper left", frameon=True, framealpha=0.93)
    axes[0, 1].legend(loc="lower right", frameon=True, framealpha=0.93)

    out = FIGS / "fig04_res_smooth_axial_profiles.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# 图 5：群延迟波包错位、余弦削边窗与加窗径向波数传递谱
# ---------------------------------------------------------------------------
def make_fig05():
    fine = RESULTS / "hlns_smooth_gap" / "fine"
    local = read_struct_csv(RESULTS / "hlns_smooth_gap" / "local" / "local_spectrum.csv")

    fig, axes = plt.subplots(2, 3, figsize=(14.6, 7.6), layout="constrained")
    colors = {1000: "#0b4f8c", 2000: "#c0392b"}

    ed11 = read_struct_csv(fine / "Re1000_n-11_edges.csv")
    ed09 = read_struct_csv(fine / "Re1000_n-9_edges.csv")
    rr = ed11["r"]
    ur11, vr11 = cplx_col(ed11, "ur"), cplx_col(ed11, "vr")
    us11, vs11 = cplx_col(ed11, "us"), cplx_col(ed11, "vs")
    uhr11 = np.hypot(np.abs(ur11), np.abs(vr11))
    uhs11 = np.hypot(np.abs(us11), np.abs(vs11))

    def cosine_taper(r_arr, left_zero=220.0, flat_lo=270.0, flat_hi=420.0, right_zero=465.0):
        w = np.zeros_like(r_arr, dtype=float)
        w[(r_arr >= flat_lo) & (r_arr <= flat_hi)] = 1.0
        ml = (r_arr > left_zero) & (r_arr < flat_lo)
        w[ml] = 0.5 * (1.0 - np.cos(np.pi * (r_arr[ml] - left_zero) / (flat_lo - left_zero)))
        mr = (r_arr > flat_hi) & (r_arr < right_zero)
        w[mr] = 0.5 * (1.0 + np.cos(np.pi * (r_arr[mr] - flat_hi) / (right_zero - flat_hi)))
        return w

    taper = cosine_taper(rr)

    ax_a = axes[0, 0]
    ax_a.plot(rr, uhs11 / np.max(uhs11), color="#2c3e50", lw=2.0, label=r"静盘外缘包络 $|U_{h,s}(r)|/\max$")
    ax_a.plot(rr, uhr11 / np.max(uhr11), color="#c0392b", lw=2.1, label=r"转盘外缘包络 $|U_{h,r}(r)|/\max$（群延迟右移）")
    ax_a.plot(rr, taper, color="#196f3d", ls="--", lw=1.8, label=r"非对称平顶余弦窗 $W(r)$ ($[270,420]\delta\equiv 1$)")
    ax_a.axvspan(270, 420, color="#eafaf1", alpha=0.82, zorder=0)
    ax_a.axvline(330.0, color="0.5", ls=":", lw=1.0)
    ax_a.set_xlim(220, 500)
    ax_a.set_ylim(-0.04, 1.15)
    ax_a.set_xlabel(r"无量纲半径 $r/\delta$")
    ax_a.set_ylabel(r"归一化包络幅值与窗函数 $W(r)$")
    ax_a.set_title(r"(a) 群延迟波包右移与非对称平顶窗 ($Re_h=1000,\ n=-11$)", fontweight="bold")
    ax_a.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=7.4)
    ax_a.grid(True, alpha=0.22)

    ax_d = axes[1, 0]
    mask_main = (rr >= 250) & (rr <= 465)
    ax_d.semilogy(rr[mask_main], ed11["Th"][mask_main], color="#c0392b", lw=2.1,
                  label=r"单点物理比值 $T_h(r)$，$n=-11$（平顶内跳变逾 $20$ 倍！）")
    ax_d.semilogy(rr[mask_main], ed09["Th"][mask_main], color="#0b4f8c", ls="--", lw=1.9,
                  label=r"单点物理比值 $T_h(r)$，$n=-9$")
    ax_d.axvspan(270, 420, color="#fdebd0", alpha=0.62, zorder=0, label=r"非对称窗平顶区 $[270,420]\delta$")
    ax_d.axvline(330.0, color="0.45", ls=":", lw=1.0)
    ax_d.set_xlim(250, 465)
    ax_d.set_ylim(5e-3, 2.0)
    ax_d.set_xlabel(r"无量纲半径 $r/\delta$")
    ax_d.set_ylabel(r"单站物理空间比值 $T_h(r) = |U_{h,r}(r)|/|U_{h,s}(r)|$")
    ax_d.set_title(r"(d) 为何单点比值 $T_h(r)$ 会失真？", fontweight="bold")
    ax_d.legend(loc="upper left", frameon=True, framealpha=0.93, fontsize=7.7)
    ax_d.grid(True, which="both", alpha=0.22)

    def unwrap_pair(g_arr, l_arr, a_arr, a0=0.10):
        ga, la = np.angle(g_arr), np.angle(l_arr)
        gu, lu = np.unwrap(ga), np.unwrap(la)
        i0 = int(np.argmin(np.abs(a_arr - a0)))
        tg = ga[i0] - (2.0 * np.pi if ga[i0] > np.deg2rad(100.0) else 0.0)
        gu = gu - 2.0 * np.pi * np.round((gu[i0] - tg) / (2.0 * np.pi))
        lu = lu - 2.0 * np.pi * np.round((lu[i0] - gu[i0]) / (2.0 * np.pi))
        return np.rad2deg(gu), np.rad2deg(lu)

    for col_idx, (n, tag_top, tag_bot, title_txt) in enumerate([
        (-11, "(b)", "(e)", r"惯性波导通带 $n=-11$：传递谱 $T_h(\alpha)$"),
        (-9, "(c)", "(f)", r"倏逝指数衰减区 $n=-9$：传递谱 $T_h(\alpha)$"),
    ], start=1):
        ax_top = axes[0, col_idx]
        ax_bot = axes[1, col_idx]
        for re, color in colors.items():
            g = read_struct_csv(fine / f"Re{re}_n{n}_spectrum.csv")
            l = local[(local["Re"] == re) & (local["n"] == n)]
            alpha = g["alpha"]
            band = (alpha >= 0.02) & (alpha <= 0.135)
            ab = alpha[band]
            gtv = cplx_col(g, "tv")[band]
            ltv = cplx_col(l, "tv")[band]
            g_ph, l_ph = unwrap_pair(gtv, ltv, ab)

            ax_top.semilogy(ab, g["Th"][band], "-", color=color, lw=2.2,
                            label=fr"二维全局 HLNS ($Re_h={re}$)")
            ax_top.semilogy(ab, l["Th"][band], "--", color=color, lw=1.7,
                            label=fr"一维局部理论 ($Re_h={re}$)")

            ax_bot.plot(ab, g_ph, "-", color=color, lw=2.1)
            ax_bot.plot(ab, l_ph, "--", color=color, lw=1.7)

        for ax in (ax_top, ax_bot):
            ax.axvline(0.10, color="#2c3e50", ls=":", lw=1.2)
            ax.set_xlim(0.02, 0.135)
            ax.grid(True, which="both", alpha=0.22)

        if n == -11:
            ax_top.annotate("中心载波 $\\alpha_0\\delta=0.10$\n宽/窄隙比 $= 0.912$ (一维 $0.911$)\n（惯性波跨隙不衰减！）",
                            xy=(0.10, 0.078), xytext=(0.076, 0.24),
                            fontsize=7.8, color="#922b21", fontweight="bold",
                            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#c0392b", alpha=0.93),
                            arrowprops=dict(arrowstyle="->", color="#922b21", lw=1.0))
        else:
            ax_top.set_ylim(5e-4, 0.42)
            ax_top.axvline(0.0464, color="#6c3483", ls="-.", lw=1.1)
            ax_bot.axvline(0.0464, color="#6c3483", ls="-.", lw=1.1)
            ax_top.annotate("非平行极点漂移去谐\n$\\alpha_p\\delta\\approx 0.0464$\n（局部共振峰削低约 $2$ 倍）",
                            xy=(0.0464, 0.075), xytext=(0.022, 0.0011),
                            fontsize=7.6, color="#6c3483", fontweight="bold",
                            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#8e44ad", alpha=0.93),
                            arrowprops=dict(arrowstyle="->", color="#6c3483", lw=1.0))
            ax_top.annotate("中心载波 $\\alpha_0\\delta=0.10$\n宽/窄隙比 $= 0.248$ (HLNS)\n对比 $0.245$ (一维理论)",
                            xy=(0.10, 0.0106), xytext=(0.076, 0.0018),
                            fontsize=7.6, color="#0b4f8c", fontweight="bold",
                            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#0b4f8c", alpha=0.93),
                            arrowprops=dict(arrowstyle="->", color="#0b4f8c", lw=1.0))

        ax_top.set_title(f"{tag_top} {title_txt}", fontweight="bold")
        ax_top.set_ylabel(r"加窗波数传递率 $T_h(\alpha)$")
        ax_top.legend(loc="lower left" if n == -11 else "upper right", frameon=True, framealpha=0.93, fontsize=7.6)

        ax_bot.set_title(f"{tag_bot} 连续展开周向传递相位 $\\arg T_v(\\alpha)$ ($n={n}$)", fontweight="bold")
        ax_bot.set_xlabel(r"无量纲径向波数 $\alpha\delta$")
        ax_bot.set_ylabel(r"展开传递相位 $\arg[\tilde{v}_r(\alpha)/\tilde{v}_s(\alpha)]$ [度]")
        if n == -11:
            ax_bot.set_ylim(-250, 35)
            ax_bot.annotate("全程零过零奇异跳变！\n负斜率 $\\mathrm{d}\\phi/\\mathrm{d}\\alpha < 0 \\Rightarrow$ 群延迟右移",
                            xy=(0.068, -135.0), xytext=(0.068, -32.0),
                            fontsize=7.6, color="#1c2833", fontweight="bold",
                            bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#bdc3c7", alpha=0.92),
                            arrowprops=dict(arrowstyle="->", color="#1c2833", lw=0.95))
        else:
            ax_bot.set_ylim(-680, 135)
            ax_bot.axhline(-150.0, color="0.6", lw=0.8, ls=":")
            ax_bot.annotate("主波包频带四线重合 ($\\approx -150^\\circ$)\n$\\mathrm{d}\\phi/\\mathrm{d}\\alpha \\approx 0 \\Rightarrow$ 倏逝衰减无群延迟\n（左侧 $\\alpha\\delta<0.06$ 受极点与反共振零点支配）",
                            xy=(0.10, -152.0), xytext=(0.048, -455.0),
                            fontsize=7.5, color="#1c2833", fontweight="bold",
                            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#bdc3c7", alpha=0.93),
                            arrowprops=dict(arrowstyle="->", color="#1c2833", lw=0.95))

    out = FIGS / "fig05_res_smooth_wavenumber_spectra.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


if __name__ == "__main__":
    set_jfm_style()
    make_fig01()
    make_fig02()
    make_fig03()
    make_fig04()
    make_fig05()
    print("Part 1 Chinese-annotated figures (fig01–fig05) completed.")
