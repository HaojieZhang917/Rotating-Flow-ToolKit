#!/usr/bin/env python3
"""
Generate Figures 1-7 of the unified JFM-grade figure suite in notes/figs/:
  - fig01_cavity_schematic.png
  - fig02_baseflow_profiles.png
  - fig03_perturbation_and_domain.png
  - fig04_postprocessing_pipeline.png
  - fig05_smooth_axial_profiles.png
  - fig06_smooth_group_shift.png
  - fig07_smooth_wavenumber_spectra.png
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle

from jfm_plot_style import (
    AMBER,
    BLACK,
    BORDER,
    BOX_BG,
    CRIMSON,
    FIGS,
    NAVY,
    RESULTS,
    SHADE,
    SLATE,
    STEEL,
    TEAL,
    cplx_col,
    read_dict_csv,
    read_struct_csv,
    sci_tex,
    set_jfm_style,
    style_axes,
)


# ---------------------------------------------------------------------------
# Figure 1: Batchelor cavity configuration & two competing receptivity pathways
# ---------------------------------------------------------------------------
def make_fig01():
    fig, ax = plt.subplots(figsize=(9.6, 3.85), layout="constrained")
    ax.set_xlim(0.0, 10.6)
    ax.set_ylim(-0.95, 6.55)
    ax.axis("off")

    # Stator (top) and rotor (bottom) boundary layers & walls
    ax.add_patch(Rectangle((0.4, 5.45), 9.8, 0.38, facecolor="#E2E8F0", edgecolor=BORDER, lw=0.85, zorder=5))
    ax.text(5.3, 6.12, r"静止盘 ($\zeta = H = \sqrt{Re_h}\,\delta$, $G_R = -1$)", ha="center", va="center", fontsize=9.2, color=BLACK)

    ax.add_patch(Rectangle((0.4, 4.40), 9.8, 1.05, facecolor="#F6ECEB", edgecolor="none", alpha=0.85, zorder=1))
    ax.plot([0.4, 10.2], [4.40, 4.40], color=CRIMSON, ls=":", lw=0.9, alpha=0.7, zorder=2)
    ax.text(10.1, 4.95, r"静盘 $\mathrm{B\ddot{o}dewadt}$ 层 ($\zeta_s$)", ha="right", va="center", fontsize=8.3, color=CRIMSON)

    # Core region
    ax.add_patch(Rectangle((0.4, 1.15), 9.8, 3.25, facecolor="white", edgecolor="none", zorder=0))
    ax.text(8.25, 3.05, "无粘旋转核心区\n" + r"$\mathrm{Poincar\acute{e}}$ 滤波：$|\sigma_{\mathrm{eff}}| / (2K) \gtrless 1$",
            ha="center", va="center", fontsize=8.6, color=SLATE)

    # Rotor boundary layer
    ax.add_patch(Rectangle((0.4, 0.00), 9.8, 1.15, facecolor="#EAF0F6", edgecolor="none", alpha=0.90, zorder=1))
    ax.plot([0.4, 10.2], [1.15, 1.15], color=NAVY, ls="--", lw=0.9, alpha=0.7, zorder=2)
    ax.text(10.1, 1.32, r"转盘 Ekman 层 ($\zeta_r \approx 3.93\delta$)", ha="right", va="bottom", fontsize=8.3, color=NAVY)

    # Rotor solid wall with compact roughness patch at r0
    ax.add_patch(Rectangle((0.4, -0.38), 9.8, 0.38, facecolor="#E2E8F0", edgecolor=BORDER, lw=0.85, zorder=5))
    ax.plot([3.65, 4.75], [0.0, 0.0], color=CRIMSON, lw=3.0, solid_capstyle="butt", zorder=7)
    ax.text(4.20, -0.19, r"$\hat{h}(r)\mathrm{e}^{\mathrm{i}n_h\theta}$", ha="center", va="center", fontsize=7.8, color=CRIMSON, zorder=8)
    ax.text(5.3, -0.70, r"旋转盘 ($\zeta = 0$, 角速度 $\Omega$, 微粗糙元中心 $r_0=304\delta$)", ha="center", va="center", fontsize=9.2, color=BLACK)

    # Stator forcing source block
    ax.add_patch(FancyBboxPatch((0.85, 4.55), 4.35, 0.72, boxstyle="round,pad=0.06",
                                fc=BOX_BG, ec=CRIMSON, lw=0.95, zorder=4))
    ax.text(3.025, 4.91,
            r"静盘非线性雷诺应力源 $\boldsymbol{f}_{\mathrm{NL}} = -\nabla\cdot(\boldsymbol{u}_a\otimes\boldsymbol{u}_b + \boldsymbol{u}_b\otimes\boldsymbol{u}_a)$",
            ha="center", va="center", fontsize=8.0, color=BLACK, zorder=5)

    # Path 1: Direct short-wave attenuation
    z_p1 = np.linspace(4.48, 0.85, 180)
    env_p1 = 0.25 * np.exp(-0.78 * (4.48 - z_p1))
    x_p1 = 2.25 + env_p1 * np.sin(10.0 * (4.48 - z_p1))
    ax.plot(x_p1, z_p1, color=NAVY, ls="--", lw=1.6, zorder=4)
    ax.add_patch(FancyArrowPatch((2.25, 1.35), (2.25, 0.55), arrowstyle="-|>", mutation_scale=11,
                                 color=NAVY, lw=1.35, ls="--", zorder=5))
    ax.text(0.50, 3.05, "路径 1：光滑直接穿透\n" + r"和频短波 ($n_f=16,\ \omega=8$)" + "\n随盘隙加宽指数衰减",
            ha="left", va="center", fontsize=8.1, color=NAVY)

    # Path 2: Long-wave / inertial core crossing + rotor scattering -> Type-I wave
    z_p2 = np.linspace(4.48, 0.55, 200)
    x_p2 = 4.20 + 0.14 * np.sin(2.5 * (4.48 - z_p2))
    ax.plot(x_p2, z_p2, color=CRIMSON, lw=2.0, zorder=4)
    ax.add_patch(FancyArrowPatch((4.20, 1.45), (4.20, 0.55), arrowstyle="-|>", mutation_scale=12,
                                 color=CRIMSON, lw=1.8, zorder=5))
    ax.text(4.55, 3.05, "路径 2：跨腔散射\n" + r"差频长波 / 惯性波 ($n_f=-8,-10,-11$)" + "\n弱衰减或沿射线跨隙抵达转盘",
            ha="left", va="center", fontsize=8.1, color=CRIMSON)

    # Scattering node and downstream Type-I wave growth
    ax.scatter([4.20], [0.46], s=55, color=CRIMSON, edgecolor="white", lw=0.9, zorder=8)
    xr_w = np.linspace(4.42, 9.55, 280)
    amp_w = 0.055 * np.exp(0.45 * (xr_w - 4.42))
    yw = 0.48 + np.minimum(amp_w, 0.34) * np.sin(11.5 * (xr_w - 4.42))
    ax.plot(xr_w, yw, color=CRIMSON, lw=1.7, zorder=5)
    ax.add_patch(FancyArrowPatch((9.45, 0.48), (9.95, 0.48), arrowstyle="-|>", mutation_scale=11,
                                 color=CRIMSON, lw=1.6, zorder=6))
    ax.text(5.85, 1.35, r"层内交叉散射激发 Type-I 横流模态 ($n_{\mathrm{out}}=16,\ \omega=8$)",
            ha="center", va="bottom", fontsize=8.1, color=CRIMSON)

    out = FIGS / "fig01_cavity_schematic.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# Figure 2: Laminar & turbulent stator base-flow profiles (separated G, F, nut)
# ---------------------------------------------------------------------------
def make_fig02():
    prof_rows = read_dict_csv(RESULTS / "turbulent_baseflow" / "profiles_R330.csv")
    styles = [
        ("laminar", dict(color=NAVY, ls="-", lw=1.9, label=r"层流 ($\nu_t = 0$)")),
        ("SA", dict(color=TEAL, ls="-.", lw=1.8, label="静盘 SA 湍流")),
        ("mixing_length", dict(color=AMBER, ls="--", lw=1.8, label="静盘混合长湍流")),
    ]
    Z = np.sqrt(1000.0)

    fig, axs = plt.subplots(1, 3, figsize=(10.6, 3.45), sharey=True, layout="constrained")
    for ax in axs:
        style_axes(ax, grid=True)
        ax.axhline(3.93, color=NAVY, ls=":", lw=0.85, alpha=0.65)
        ax.axhline(Z - 4.89, color=SLATE, ls=":", lw=0.85, alpha=0.65)
        ax.set_ylim(0.0, Z)

    for model, st in styles:
        sub = sorted([r for r in prof_rows if r["model"] == model],
                     key=lambda r: float(r["zeta_over_delta"]))
        zeta = np.array([float(r["zeta_over_delta"]) for r in sub])
        G = np.array([float(r["G"]) for r in sub])
        F = np.array([float(r["F"]) for r in sub])
        nut = np.array([float(r["nut"]) for r in sub])

        axs[0].plot(G, zeta, **st)
        axs[1].plot(F, zeta, **st)
        axs[2].plot(nut, zeta, **st)

    axs[0].axvline(0.0, color=SLATE, lw=0.6, alpha=0.5)
    axs[0].set_xlim(-0.08, 1.05)
    axs[0].set_xlabel(r"无量纲周向速度 $G(\zeta)$")
    axs[0].set_ylabel(r"轴向坐标 $\zeta / \delta$")
    axs[0].set_title(r"(a) 周向平均速度 ($Re_h=1000,\ R=330$)", loc="left")
    axs[0].text(0.42, 4.45, r"$\zeta_r \approx 3.93\delta$", fontsize=7.8, color=NAVY)
    axs[0].text(0.46, 25.0, r"层流 $\zeta_s = 26.73\delta$", va="top", fontsize=7.8, color=SLATE)
    axs[0].legend(loc="upper right", frameon=True, edgecolor="none", facecolor="white", framealpha=0.88)

    axs[1].axvline(0.0, color=SLATE, lw=0.6, alpha=0.5)
    axs[1].set_xlim(-0.14, 0.21)
    axs[1].set_xlabel(r"无量纲径向速度 $F(\zeta)$")
    axs[1].set_title("(b) 径向平均速度", loc="left")

    axs[2].axhspan(0.0, 3.93, color=SHADE, alpha=0.65, zorder=0)
    axs[2].set_xlim(-0.3, 9.4)
    axs[2].set_xlabel(r"涡黏度比 $\nu_t / \nu$")
    axs[2].set_title(r"(c) 静盘湍流涡黏分布", loc="left")
    axs[2].text(0.4, 8.0, "转盘侧与核心区\n" + r"保持层流 ($\nu_t=0$)", fontsize=7.8, color=SLATE)

    out = FIGS / "fig02_baseflow_profiles.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# Figure 3: Wall Taylor projection, radial sponge domain, & staggered grid
# ---------------------------------------------------------------------------
def make_fig03():
    fig, axs = plt.subplots(1, 3, figsize=(10.9, 3.55), layout="constrained",
                            gridspec_kw={"width_ratios": [1.15, 1.15, 0.95]})

    # (a) First-order wall projection & 3-step linear chain
    axa = axs[0]
    axa.set_xlim(0.0, 10.0)
    axa.set_ylim(0.0, 7.2)
    axa.axis("off")

    boxes = [
        (0.4, 5.15, NAVY, r"第 1 步 $O(\epsilon_s^2)$：$\mathcal{L}(n_f,\omega)\boldsymbol{q}_f = [\boldsymbol{f}_{\mathrm{NL}};0]$",
         r"静盘体源驱动，上下壁面 $\boldsymbol{u}_f|_{0,H}=\mathbf{0}$"),
        (0.4, 2.95, AMBER, r"第 2 步 $O(\epsilon_h)$：$\mathcal{L}(n_h,0)\boldsymbol{q}_h = \mathbf{0}$",
         r"壁面定常滑移 $\boldsymbol{u}_h|_0 = -\hat{h}(r)\partial_\zeta\boldsymbol{U}_0|_0$"),
        (0.4, 0.75, CRIMSON, r"第 3 步 $O(\epsilon_s^2\epsilon_h)$：$\mathcal{L}(n_{\mathrm{out}},\omega)\boldsymbol{q}_{\mathrm{scat}} = [\boldsymbol{f}_{\mathrm{vol}};0]$",
         r"体积交叉源 $\boldsymbol{f}_{\mathrm{vol}}$ + 二级滑移 $-\hat{h}\partial_\zeta\boldsymbol{u}_f|_0$"),
    ]
    for bx, by, ec, line1, line2 in boxes:
        axa.add_patch(FancyBboxPatch((bx, by), 9.1, 1.55, boxstyle="round,pad=0.08",
                                     fc=BOX_BG, ec=ec, lw=0.95))
        axa.text(bx + 4.55, by + 1.02, line1, ha="center", va="center", fontsize=7.9, color=BLACK)
        axa.text(bx + 4.55, by + 0.42, line2, ha="center", va="center", fontsize=7.5, color=SLATE)

    axa.annotate("", xy=(4.95, 2.38), xytext=(4.95, 2.90),
                 arrowprops=dict(arrowstyle="-|>", color=AMBER, lw=1.2))
    axa.annotate("", xy=(9.65, 1.50), xytext=(9.65, 5.90),
                 arrowprops=dict(arrowstyle="-|>", color=NAVY, lw=1.2, connectionstyle="arc3,rad=-0.18"))
    axa.set_title("(a) 光滑域一阶展开三步求解链", loc="left")

    # (b) Radial domain & sponge zones
    axb = axs[1]
    style_axes(axb, grid=True)
    r = np.linspace(180.0, 550.0, 741)
    sponge = 4.0 * np.maximum(1.0 - (r - 180.0) / 40.0, 0.0) ** 2 + \
             4.0 * np.maximum(1.0 - (550.0 - r) / 30.0, 0.0) ** 2
    env_src = 2.6 * np.exp(-0.5 * ((r - 304.0) / 12.0) ** 2)
    env_rgh = 2.0 * np.exp(-0.5 * ((r - 304.0) / 10.0) ** 2)

    axb.axvspan(180.0, 220.0, color="#DCE3EA", alpha=0.85, zorder=0)
    axb.axvspan(520.0, 550.0, color="#DCE3EA", alpha=0.85, zorder=0, label="首尾海绵吸收区")
    axb.axvspan(396.0, 420.0, color="#EEF2F6", alpha=0.95, zorder=0, label=r"散射平台窗 $[396,420]\delta$")
    axb.plot(r, sponge, color=SLATE, lw=1.7, label=r"海绵阻尼 $\sigma_{\mathrm{sp}}$")
    axb.plot(r, env_src, color=CRIMSON, lw=1.6, label=r"静盘源包络 ($r_0=304\delta$)")
    axb.plot(r, env_rgh, color=NAVY, ls="--", lw=1.5, label=r"粗糙元包络 ($W_0=10\delta$)")
    axb.axvline(348.0, color=NAVY, ls=":", lw=1.2)
    axb.text(353.0, 1.35, r"折回基准 $r_*=348\delta$", fontsize=7.6, color=NAVY)
    axb.set_xlim(180.0, 550.0)
    axb.set_ylim(0.0, 4.35)
    axb.set_xlabel(r"无量纲半径 $r/\delta$")
    axb.set_ylabel(r"阻尼与包络幅值")
    axb.set_title(r"(b) 径向计算域与海绵区 ($[180,550]\delta$)", loc="left")
    axb.legend(loc="upper center", frameon=True, edgecolor="none", facecolor="white", framealpha=0.90, fontsize=7.1)

    # (c) P_N - P_{N-2} axial + radial half-cell staggered grid
    axc = axs[2]
    style_axes(axc, grid=False)
    N_demo = 8
    z_cheb = 0.5 * (1.0 - np.cos(np.pi * np.arange(N_demo + 1) / N_demo))
    r_int = np.arange(1, 6, dtype=float)
    r_half = r_int[:-1] + 0.5

    for ri in r_int:
        axc.axvline(ri, color="#E2E8F0", lw=0.75, zorder=1)
    for zj in z_cheb:
        axc.axhline(zj, color="#E2E8F0", lw=0.75, zorder=1)

    RR_v, ZZ_v = np.meshgrid(r_int, z_cheb)
    axc.scatter(RR_v.ravel(), ZZ_v.ravel(), s=30, color=NAVY, edgecolor="white", lw=0.5,
                zorder=4, label=r"速度整点 $(r_j, \zeta_k),\ k=0\dots N$")
    RR_p, ZZ_p = np.meshgrid(r_half, z_cheb[1:-1])
    axc.scatter(RR_p.ravel(), ZZ_p.ravel(), s=34, marker="s", facecolor="white", edgecolor=CRIMSON, lw=1.05,
                zorder=4, label=r"内点压力半点 $(r_{j+1/2}, \zeta_k)$")

    zj_st = z_cheb[4]
    axc.plot([1.5, 4.5], [zj_st, zj_st], color=CRIMSON, lw=1.4, zorder=3)
    axc.scatter([3.0], [zj_st], s=85, facecolor="none", edgecolor=CRIMSON, lw=1.3, zorder=5)
    axc.text(3.0, zj_st + 0.05, r"四阶 $\mathrm{Iph}$ 中心于 $r_j$", ha="center", va="bottom",
             fontsize=7.3, color=CRIMSON)

    axc.set_xlim(0.65, 5.35)
    axc.set_ylim(-0.07, 1.15)
    axc.set_xticks(list(r_int))
    axc.set_xticklabels([r"$r_{j-2}$", r"$r_{j-1}$", r"$r_j$", r"$r_{j+1}$", r"$r_{j+2}$"], fontsize=8.0)
    axc.set_ylabel(r"归一化轴向节点 $\zeta/H$")
    axc.set_title(r"(c) $P_N\text{-}P_{N-2}$ 径向半格交错", loc="left")
    axc.legend(loc="upper center", frameon=True, edgecolor="none", facecolor="white", framealpha=0.92, fontsize=7.0)

    out = FIGS / "fig03_perturbation_and_domain.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# Figure 4: Postprocessing pipeline (mismatch, exponential growth, WKB plateau)
# ---------------------------------------------------------------------------
def make_fig04():
    rad_rows = read_dict_csv(RESULTS / "hlns_direct_vs_scattering" / "modal_audit" / "re1000_n64_nf-8_radial_modes.csv")
    sub = [r for r in rad_rows if 348.0 <= float(r["r"]) <= 420.0]
    r = np.array([float(x["r"]) for x in sub])
    mm_scat = 100.0 * np.array([float(x["scat_mismatch"]) for x in sub])
    mm_dir = 100.0 * np.array([float(x["dir_mismatch"]) for x in sub])
    v_znorm = np.array([float(x["v_tot_znorm_abs"]) for x in sub])
    c_adj_raw = np.array([float(x["c_adj_scat_abs"]) for x in sub])
    fold_adj = np.array([float(x["scat_fold_adj_abs"]) for x in sub])
    fold_fit = np.array([float(x["scat_fold_fit_abs"]) for x in sub])

    fig, axs = plt.subplots(1, 3, figsize=(10.8, 3.45), layout="constrained")
    for ax in axs:
        style_axes(ax, grid=True)
        ax.axvspan(396.0, 420.0, color=SHADE, alpha=0.80, zorder=0)
        ax.set_xlim(348.0, 420.0)
        ax.set_xlabel(r"无量纲半径 $r/\delta$")

    # (a) Modal mismatch (%)
    axs[0].plot(r, mm_scat, color=CRIMSON, lw=1.9, label=r"散射路径 ($n_f=-8$)")
    axs[0].plot(r, mm_dir, color=NAVY, ls="--", lw=1.6, label=r"直接路径 ($n_f=16$)")
    axs[0].axhline(5.0, color=SLATE, ls=":", lw=1.0)
    i408 = int(np.argmin(np.abs(r - 408.0)))
    axs[0].scatter([408.0], [mm_scat[i408]], color=CRIMSON, s=28, zorder=5)
    axs[0].text(407.0, 10.5, f"$r=408\\delta$: {mm_scat[i408]:.1f}%", ha="right", fontsize=8.0, color=CRIMSON)
    axs[0].set_ylim(0.0, 44.0)
    axs[0].set_ylabel("边界层剖面失配率 (%)")
    axs[0].set_title("(a) 目标模态纯度失配率", loc="left")
    axs[0].legend(loc="upper right", frameon=False)

    # (b) Unfolded spatial exponential growth
    axs[1].semilogy(r, v_znorm, color=NAVY, lw=1.9, label=r"HLNS 幅值 $|\hat{v}_{\mathrm{scat}}|$")
    axs[1].semilogy(r, c_adj_raw, color=CRIMSON, ls="--", lw=1.7, label=r"伴随投影 $|c_{\mathrm{adj}}(r)|$")
    axs[1].text(398.0, 1.35e-4, r"提取窗 $[396,420]\delta$", ha="center", fontsize=7.6, color=SLATE)
    axs[1].set_ylabel(r"折回前速度幅值 ($\Omega\delta$)")
    axs[1].set_title("(b) 折回前空间指数增长", loc="left")
    axs[1].legend(loc="upper left", frameon=False)

    # (c) WKB fold-back plateau at r_* = 348 delta (zero insets)
    axs[2].plot(r, fold_adj * 1e4, color=CRIMSON, lw=1.9, label=r"伴随投影 $|A_{\mathrm{adj}}|$")
    axs[2].plot(r, fold_fit * 1e4, color=NAVY, ls="--", lw=1.6, label=r"最小二乘 $|A_{\mathrm{fit}}|$")
    clean_mask = (r >= 396.0) & (r <= 420.0)
    plat_val = float(np.mean(fold_adj[clean_mask]))
    axs[2].axhline(plat_val * 1e4, xmin=(396 - 348) / 72, xmax=1.0, color=SLATE, ls=":", lw=1.2)
    axs[2].text(408.0, plat_val * 1e4 - 0.16, fr"$|A_{{\mathrm{{scat}}}}|={sci_tex(plat_val, 2)}$",
                ha="center", va="top", fontsize=8.0, color=CRIMSON)
    axs[2].set_ylim(1.45, 3.45)
    axs[2].set_ylabel(r"折回等效幅值 $|A_{\mathrm{fold}}| \times 10^4$")
    axs[2].set_title(r"(c) WKB 逆向空间折回平台 ($r_*=348\delta$)", loc="left")
    axs[2].legend(loc="upper right", frameon=False)

    out = FIGS / "fig04_postprocessing_pipeline.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# Figure 5: Smooth cavity axial profiles (zero insets; uniform core J_z scale)
# ---------------------------------------------------------------------------
def make_fig05():
    fine = RESULTS / "hlns_smooth_gap" / "fine"
    pred = read_struct_csv(fine / "prediction.csv")

    fig, axes = plt.subplots(3, 2, figsize=(9.6, 7.6), sharex=True, layout="constrained")
    colors = {1000: (NAVY, "-"), 2000: (CRIMSON, "--")}
    titles = {
        -9: r"$n=-9$ 倏逝衰减区 ($|\sigma_{\mathrm{eff}}|/2K > 1$)",
        -11: r"$n=-11$ 惯性波导通带 ($|\sigma_{\mathrm{eff}}|/2K < 1$)",
    }

    for col, n in enumerate((-9, -11)):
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

            lbl = fr"$Re_h={re}$ ($H_c={float(prow['Hc_over_delta']):.1f}\delta$)"
            axes[0, col].semilogy(z, np.maximum(uh, 1e-12), color=color, ls=ls, lw=1.8, label=lbl)

            interior = (z > 0.0) & (z < 1.0)
            ph = np.rad2deg(np.unwrap(np.angle(u[interior] / us)))
            ph -= ph[np.argmin(np.abs(z[interior] - zs))]
            axes[1, col].plot(z[interior], ph, color=color, ls=ls, lw=1.75)

            zf = flx["z_over_gap"]
            jz = flx["axial_pressure_work"] * 1e6
            # Focus cleanly on core and rotor layer, clipping only the thin stator-source spike near z/H -> 1
            axes[2, col].plot(zf, jz, color=color, ls=ls, lw=1.8)

            for r_ax in axes[:, col]:
                r_ax.axvline(zr, color=SLATE, ls=":", lw=0.8, alpha=0.55)
                r_ax.axvline(zs, color=SLATE, ls=":", lw=0.8, alpha=0.55)

        axes[2, col].axhline(0.0, color=SLATE, lw=0.75, alpha=0.75)
        axes[2, col].set_xlabel(r"归一化轴向坐标 $\zeta / H$ ($0$: 转盘, $1$: 静盘)")
        for r_ax in axes[:, col]:
            style_axes(r_ax, grid=True)
            r_ax.set_xlim(0.0, 1.0)

        axes[0, col].set_ylim(2e-5, 8e-2)
        axes[1, col].set_ylim(-540, 120)
        axes[2, col].set_yscale("symlog", linthresh=1.0, linscale=0.65)
        axes[2, col].set_ylim(-2200.0, 52.0)
        axes[2, col].yaxis.set_major_locator(ticker.FixedLocator([-1000, -100, -10, -2, 0, 2, 10]))
        axes[2, col].yaxis.set_major_formatter(ticker.FixedFormatter([r"$-10^3$", r"$-10^2$", r"$-10$", r"$-2$", r"$0$", r"$2$", r"$10$"]))
        axes[2, col].yaxis.set_minor_locator(ticker.NullLocator())

    axes[0, 0].set_title(f"(a) {titles[-9]}", loc="left")
    axes[0, 1].set_title(f"(b) {titles[-11]}", loc="left")
    axes[1, 0].set_title(r"(c) 轴向相位保持平坦 ($n=-9$)", loc="left")
    axes[1, 1].set_title(r"(d) 斜向行波相位偏转 ($n=-11$)", loc="left")
    axes[2, 0].set_title(r"(e) 全腔轴向压力功通量 ($n=-9$, 对称对数)", loc="left")
    axes[2, 1].set_title(r"(f) 全腔轴向压力功通量 ($n=-11$, 对称对数)", loc="left")

    axes[0, 0].set_ylabel(r"水平速度 $|\hat{\boldsymbol{u}}_h| / (\Omega\delta)$")
    axes[1, 0].set_ylabel(r"展开相位 $\arg(\hat{u}/\hat{u}_s)$ (deg)")
    axes[2, 0].set_ylabel(r"轴向压力功 $J_z \times 10^6$")

    axes[0, 0].text(0.14, 3.5e-5, r"$\zeta_r$", fontsize=7.6, color=SLATE)
    axes[0, 0].text(0.83, 3.5e-5, r"$\zeta_s$", fontsize=7.6, color=SLATE)
    axes[2, 0].text(0.36, -65.0, "中下核心降 6-9×\n(指数衰减)", ha="center", va="center", fontsize=7.4, color=CRIMSON)
    axes[2, 0].text(0.84, -700.0, "静盘源区\n局域注入", ha="right", va="center", fontsize=7.2, color=SLATE)
    axes[2, 1].text(0.36, -65.0, "中下核心保持 O(1)\n(-2.6 -> -2.0)", ha="center", va="center", fontsize=7.4, color=TEAL)
    axes[2, 1].text(0.67, 16.0, "反射干涉瓣", ha="center", va="bottom", fontsize=7.2, color=SLATE)
    axes[0, 0].legend(loc="upper left", frameon=False)
    axes[0, 1].legend(loc="lower right", frameon=False)

    out = FIGS / "fig05_smooth_axial_profiles.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# Figure 6: Group-delay packet shift & physical-space single-station ratio
# ---------------------------------------------------------------------------
def make_fig06():
    fine = RESULTS / "hlns_smooth_gap" / "fine"
    ed11_1000 = read_struct_csv(fine / "Re1000_n-11_edges.csv")
    ed11_2000 = read_struct_csv(fine / "Re2000_n-11_edges.csv")
    ed09_1000 = read_struct_csv(fine / "Re1000_n-9_edges.csv")
    ed09_2000 = read_struct_csv(fine / "Re2000_n-9_edges.csv")

    rr = ed11_1000["r"]

    def env_pair(ed):
        ur, vr = cplx_col(ed, "ur"), cplx_col(ed, "vr")
        us, vs = cplx_col(ed, "us"), cplx_col(ed, "vs")
        return np.hypot(np.abs(ur), np.abs(vr)), np.hypot(np.abs(us), np.abs(vs))

    uhr11_1, uhs11_1 = env_pair(ed11_1000)
    uhr11_2, _ = env_pair(ed11_2000)

    def cosine_taper(r_arr, left_zero=220.0, flat_lo=270.0, flat_hi=420.0, right_zero=465.0):
        w = np.zeros_like(r_arr, dtype=float)
        w[(r_arr >= flat_lo) & (r_arr <= flat_hi)] = 1.0
        ml = (r_arr > left_zero) & (r_arr < flat_lo)
        w[ml] = 0.5 * (1.0 - np.cos(np.pi * (r_arr[ml] - left_zero) / (flat_lo - left_zero)))
        mr = (r_arr > flat_hi) & (r_arr < right_zero)
        w[mr] = 0.5 * (1.0 + np.cos(np.pi * (r_arr[mr] - flat_hi) / (right_zero - flat_hi)))
        return w

    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(9.8, 3.55), layout="constrained")
    for ax in (ax_a, ax_b):
        style_axes(ax, grid=True)
        ax.axvspan(270.0, 420.0, color=SHADE, alpha=0.80, zorder=0)
        ax.axvline(330.0, color=SLATE, ls=":", lw=0.9)

    ax_a.plot(rr, uhs11_1 / np.max(uhs11_1), color=SLATE, ls=":", lw=1.7, label=r"静盘外缘包络 ($r_{\mathrm{pk}}\approx 312\delta$)")
    ax_a.plot(rr, uhr11_1 / np.max(uhr11_1), color=NAVY, lw=1.9, label=r"转盘外缘 $Re_h=1000$ ($r_{\mathrm{pk}}\approx 365\delta$)")
    ax_a.plot(rr, uhr11_2 / np.max(uhr11_2), color=CRIMSON, ls="--", lw=1.7, label=r"转盘外缘 $Re_h=2000$ ($r_{\mathrm{pk}}\approx 328\delta$)")
    ax_a.plot(rr, cosine_taper(rr), color=TEAL, ls="-.", lw=1.35, label=r"平顶余弦窗 $W(r)$")
    ax_a.set_xlim(220.0, 500.0)
    ax_a.set_ylim(-0.04, 1.15)
    ax_a.set_xlabel(r"无量纲半径 $r/\delta$")
    ax_a.set_ylabel("归一化包络与窗函数")
    ax_a.set_title(r"(a) 跨隙包络群延迟偏移 ($n=-11$)", loc="left")
    ax_a.legend(loc="upper right", frameon=True, edgecolor="none", facecolor="white", framealpha=0.90, fontsize=7.3)

    mask_m = (rr >= 250.0) & (rr <= 465.0)
    ax_b.semilogy(rr[mask_m], ed11_1000["Th"][mask_m], color=TEAL, lw=1.9, label=r"$n=-11,\ Re_h=1000$")
    ax_b.semilogy(rr[mask_m], ed11_2000["Th"][mask_m], color=TEAL, ls="--", lw=1.7, label=r"$n=-11,\ Re_h=2000$")
    ax_b.semilogy(rr[mask_m], ed09_1000["Th"][mask_m], color=NAVY, lw=1.7, label=r"$n=-9,\ Re_h=1000$")
    ax_b.semilogy(rr[mask_m], ed09_2000["Th"][mask_m], color=CRIMSON, ls="--", lw=1.7, label=r"$n=-9,\ Re_h=2000$")
    ax_b.set_xlim(250.0, 465.0)
    ax_b.set_ylim(3e-3, 3.0)
    ax_b.set_xlabel(r"无量纲半径 $r/\delta$")
    ax_b.set_ylabel(r"单站物理比值 $T_h(r) = |U_{h,r}|/|U_{h,s}|$")
    ax_b.set_title(r"(b) 物理空间单站传递比 $T_h(r)$", loc="left")
    ax_b.legend(loc="upper left", frameon=False, ncol=2, fontsize=7.4)

    out = FIGS / "fig06_smooth_group_shift.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# Figure 7 (Guide Fig. 6): Windowed radial wavenumber transfer spectra
#   3x2 layout: Row 0 shared-y T_h(alpha); Row 1 shared-y gap ratio T_h(2000)/T_h(1000);
#   Row 2 unwrapped transfer phase arg T_v(alpha)
# ---------------------------------------------------------------------------
def make_fig07():
    fine = RESULTS / "hlns_smooth_gap" / "fine"
    local = read_struct_csv(RESULTS / "hlns_smooth_gap" / "local" / "local_spectrum.csv")

    fig, axes = plt.subplots(3, 2, figsize=(10.0, 7.65), sharex=True, layout="constrained")
    colors = {1000: NAVY, 2000: CRIMSON}

    def unwrap_pair(g_arr, l_arr, a_arr, a0=0.10):
        ga, la = np.angle(g_arr), np.angle(l_arr)
        gu, lu = np.unwrap(ga), np.unwrap(la)
        i0 = int(np.argmin(np.abs(a_arr - a0)))
        tg = ga[i0] - (2.0 * np.pi if ga[i0] > np.deg2rad(100.0) else 0.0)
        gu = gu - 2.0 * np.pi * np.round((gu[i0] - tg) / (2.0 * np.pi))
        lu = lu - 2.0 * np.pi * np.round((lu[i0] - gu[i0]) / (2.0 * np.pi))
        return np.rad2deg(gu), np.rad2deg(lu)

    for col, (n, r_col, t0, t1, t2) in enumerate([
        (-11, TEAL,
         r"(a) 惯性波导通带传递率 $T_h(\alpha)$ ($n=-11$, 统一纵轴)",
         r"(c) 宽/窄盘隙传递比 $T_h(2000)/T_h(1000)$ ($n=-11$)",
         r"(e) 展开传递相位 $\arg T_v(\alpha)$ ($n=-11$)"),
        (-9, CRIMSON,
         r"(b) 倏逝衰减区传递率 $T_h(\alpha)$ ($n=-9$, 统一纵轴)",
         r"(d) 宽/窄盘隙传递比 $T_h(2000)/T_h(1000)$ ($n=-9$)",
         r"(f) 展开传递相位 $\arg T_v(\alpha)$ ($n=-9$)"),
    ]):
        ax_top, ax_mid, ax_bot = axes[0, col], axes[1, col], axes[2, col]
        g_th, l_th = {}, {}
        ab = None
        for re, color in colors.items():
            g = read_struct_csv(fine / f"Re{re}_n{n}_spectrum.csv")
            l = local[(local["Re"] == re) & (local["n"] == n)]
            alpha = g["alpha"]
            band = (alpha >= 0.02) & (alpha <= 0.135)
            ab = alpha[band]
            gtv = cplx_col(g, "tv")[band]
            ltv = cplx_col(l, "tv")[band]
            g_ph, l_ph = unwrap_pair(gtv, ltv, ab)

            g_th[re] = g["Th"][band]
            l_th[re] = l["Th"][band]

            ax_top.semilogy(ab, g_th[re], "-", color=color, lw=1.9, label=fr"二维 HLNS ($Re_h={re}$)")
            ax_top.semilogy(ab, l_th[re], "--", color=color, lw=1.45, label=fr"一维局部 ($Re_h={re}$)")
            ax_bot.plot(ab, g_ph, "-", color=color, lw=1.85)
            ax_bot.plot(ab, l_ph, "--", color=color, lw=1.45)

        # Shade gap-attenuation separation in carrier region alpha >= 0.075
        m_hi = ab >= 0.075
        ax_top.fill_between(ab[m_hi], g_th[2000][m_hi], g_th[1000][m_hi],
                            color=r_col, alpha=0.14, zorder=1)

        # Row 1: Direct wide/narrow gap ratio T_h(2000) / T_h(1000)
        ratio_2d = g_th[2000] / g_th[1000]
        ratio_1d = l_th[2000] / l_th[1000]
        ax_mid.axhline(1.0, color=SLATE, ls=":", lw=1.0, zorder=1)
        ax_mid.semilogy(ab, ratio_2d, "-", color=r_col, lw=2.0, label="二维 HLNS 宽/窄比")
        ax_mid.semilogy(ab, ratio_1d, "--", color=r_col, lw=1.55, label="一维局部理论比")
        ax_mid.set_ylim(0.08, 1.55)
        ax_mid.yaxis.set_major_locator(ticker.FixedLocator([0.1, 0.2, 0.5, 1.0]))
        ax_mid.yaxis.set_major_formatter(ticker.FixedFormatter(["0.1", "0.2", "0.5", "1.0"]))
        ax_mid.yaxis.set_minor_formatter(ticker.NullFormatter())

        # Shared y-axis on Row 0 so inertial vs evanescent amplitudes & separation compare directly!
        ax_top.set_ylim(1.5e-3, 0.75)

        for ax in (ax_top, ax_mid, ax_bot):
            style_axes(ax, grid=True)
            ax.axvspan(0.08, 0.12, color=SHADE, alpha=0.80, zorder=0)
            ax.axvline(0.10, color=SLATE, ls=":", lw=0.95)
            ax.set_xlim(0.02, 0.135)

        if n == -9:
            for ax in (ax_top, ax_mid, ax_bot):
                ax.axvline(0.0464, color=SLATE, ls="-.", lw=0.85, alpha=0.72)
            ax_top.text(0.049, 0.34, r"极点 $\alpha_p\delta\approx 0.046$", fontsize=7.4, color=SLATE)
            # Vertical double arrow showing 4.0x gap drop at alpha0 = 0.10
            i10 = int(np.argmin(np.abs(ab - 0.10)))
            ax_top.annotate("", xy=(0.10, g_th[2000][i10]), xytext=(0.10, g_th[1000][i10]),
                            arrowprops=dict(arrowstyle="<->", color=CRIMSON, lw=1.15))
            ax_top.text(0.103, np.sqrt(g_th[1000][i10] * g_th[2000][i10]), "降 4.0×",
                        va="center", fontsize=7.5, color=CRIMSON)
            ax_mid.text(0.082, 0.43, "椭圆指数衰减\n0.44 -> 0.25 -> 0.15", fontsize=7.4, color=CRIMSON)
            ax_bot.set_ylim(-640, 120)
            ax_top.set_yticklabels([])
            ax_mid.set_yticklabels([])
        else:
            ax_top.text(0.083, 0.011, "主载波带蓝红几乎重合\n(几乎无盘隙衰减)", fontsize=7.4, color=TEAL)
            ax_mid.text(0.078, 0.56, "双曲波导平台\n0.91-1.04 (无指数衰减)", fontsize=7.4, color=TEAL)
            ax_mid.text(0.045, 0.12, "低波数腔内\n驻波干涉", fontsize=7.1, color=SLATE)
            ax_bot.set_ylim(-250, 30)

        ax_top.set_title(t0, loc="left")
        ax_mid.set_title(t1, loc="left")
        ax_bot.set_title(t2, loc="left")
        ax_bot.set_xlabel(r"无量纲径向波数 $\alpha\delta$")

    axes[0, 0].set_ylabel(r"加窗波数传递率 $T_h(\alpha)$")
    axes[1, 0].set_ylabel(r"宽/窄比 $T_h(2000)/T_h(1000)$")
    axes[2, 0].set_ylabel(r"展开传递相位 $\arg[\tilde{v}_r/\tilde{v}_s]$ (deg)")
    axes[0, 0].legend(loc="lower left", frameon=True, edgecolor="none", facecolor="white", framealpha=0.88, fontsize=7.2)
    axes[1, 0].legend(loc="lower right", frameon=True, edgecolor="none", facecolor="white", framealpha=0.88, fontsize=7.2)
    axes[1, 1].legend(loc="lower left", frameon=True, edgecolor="none", facecolor="white", framealpha=0.88, fontsize=7.2)

    out = FIGS / "fig07_smooth_wavenumber_spectra.png"
    fig.savefig(out, dpi=320)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# Figure 5b (JFM Core Waveguide Panel): Re_h=1000->2000->3000 three-regime contrast
# ---------------------------------------------------------------------------
def make_fig05b():
    cc_dir = RESULTS / "coupling_collapse"
    dc_rows = read_dict_csv(cc_dir / "direct.csv")
    sc_rows = read_dict_csv(cc_dir / "scatter.csv")

    cases = ["lam_Re1000", "lam_Re2000", "lam_Re3000"]
    re_vals = np.array([1000.0, 2000.0, 3000.0])
    hc_vals = np.array([22.8, 35.9, 46.0])

    # Direct (+16) at dir == "r"
    dir_aras, dir_lam = [], []
    for cn in cases:
        r0 = next(x for x in dc_rows if x["case"] == cn and x["dir"] == "r")
        dir_aras.append(float(r0["Ar"]) / float(r0["As"]))
        dir_lam.append(np.hypot(float(r0["Ldir_r"]), float(r0["Ldir_i"])))
    dir_aras = np.array(dir_aras)
    dir_lam = np.array(dir_lam)

    # Scattering long waves at alpha_f = 0.10
    sc_specs = [
        ("-11", TEAL, "-", "s", 2.2, r"双曲惯性波 $n_f=-11$ ($|\sigma_{\mathrm{eff}}|<2K$)"),
        ("-10", STEEL, "--", "^", 1.55, r"近带倏逝波 $n_f=-10$"),
        ("-9", AMBER, ":", "D", 1.5, r"倏逝长波 $n_f=-9$"),
        ("-8", NAVY, "-", "o", 1.85, r"倏逝长波 $n_f=-8$"),
    ]
    sc_data = {}
    for nf, *_ in sc_specs:
        aras, lhf_d = [], []
        for cn in cases:
            r0 = next(x for x in sc_rows if x["case"] == cn and x["n_f"] == nf and abs(float(x["alpha_f"]) - 0.10) < 1e-6)
            aras.append(float(r0["Ar"]) / float(r0["As"]))
            # Divide by sqrt(Re_h) to convert from h/H=1 units to fixed physical roughness h/delta=1 units
            lhf_d.append(np.hypot(float(r0["Lhf_r"]), float(r0["Lhf_i"])) / np.sqrt(float(r0["Re"])))
        sc_data[nf] = (np.array(aras), np.array(lhf_d))

    fig, (axa, axb) = plt.subplots(1, 2, figsize=(10.5, 4.05), layout="constrained")

    # (a) Cross-core arrival ratio Ar/As
    style_axes(axa, grid=True)
    for nf, col, ls, mk, lw, lbl in sc_specs:
        axa.semilogy(re_vals, sc_data[nf][0], ls=ls, marker=mk, color=col, lw=lw, ms=5.8, label=lbl, zorder=4)
    axa.semilogy(re_vals, dir_aras, "-.v", color=CRIMSON, lw=2.05, ms=6.0, label=r"直接短波 $n=+16$ (椭圆阻带)", zorder=5)

    axa.text(2970, sc_data["-11"][0][-1] * 1.55, "双曲惯性波仅变 0.91×（无指数衰减）", ha="right", fontsize=7.4, color=TEAL)
    axa.text(2970, sc_data["-8"][0][-1] * 0.36, "倏逝长波降 11.5-15.7×", ha="right", fontsize=7.3, color=NAVY)
    axa.annotate(
        "直接短波降 15,300×",
        xy=(2980, dir_aras[-1] * 1.35),
        xytext=(3020, 4.5e-7),
        ha="right",
        fontsize=7.5,
        color=CRIMSON,
        arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=0.9, shrinkA=2, shrinkB=2),
    )

    axa.set_xticks(re_vals)
    axa.set_xlim(850, 3150)
    axa.set_ylim(5e-10, 4e-1)
    axa.set_xlabel(r"盘隙雷诺数 $Re_h$（对应核心净厚 $H_c/\delta = 22.8,\ 35.9,\ 46.0$）")
    axa.set_ylabel(r"跨核到达速度比 $A_r / A_s$ ($\alpha_f\delta=0.10$)")
    axa.set_title("(a) 三类波动跨旋转核心衰减机制对比", loc="left")
    axa.legend(loc="lower left", frameon=True, edgecolor="none", facecolor="white", framealpha=0.92, fontsize=6.9)

    # (b) Normalized 1D receptivity residue |Lambda(Re_h)| / |Lambda(1000)|
    style_axes(axb, grid=True)
    axb.axhline(1.0, color=SLATE, ls=":", lw=1.0, zorder=1)
    for nf, col, ls, mk, lw, lbl in sc_specs:
        l_arr = sc_data[nf][1]
        axb.semilogy(re_vals, l_arr / l_arr[0], ls=ls, marker=mk, color=col, lw=lw, ms=5.8, label=lbl, zorder=4)
    axb.semilogy(re_vals, dir_lam / dir_lam[0], "-.v", color=CRIMSON, lw=2.05, ms=6.0, label=r"直接短波 $n=+16$ (椭圆阻带)", zorder=5)

    ev_min_end = min(sc_data[k][1][-1] / sc_data[k][1][0] for k in ("-8", "-9", "-10"))
    axb.text(2970, 1.42, "双曲波导保持 O(1)（0.64×，无指数衰减）", ha="right", fontsize=7.3, color=TEAL)
    axb.text(2970, ev_min_end * 0.42, "倏逝通道降 11.4-15.0×", ha="right", fontsize=7.3, color=NAVY)
    axb.annotate(
        "直接留数降 33,500×",
        xy=(2980, (dir_lam[-1] / dir_lam[0]) * 1.25),
        xytext=(3020, 1.8e-3),
        ha="right",
        fontsize=7.5,
        color=CRIMSON,
        arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=0.9, shrinkA=2, shrinkB=2),
    )

    axb.set_xticks(re_vals)
    axb.set_xlim(850, 3150)
    axb.set_ylim(1e-5, 5.0)
    axb.set_xlabel(r"盘隙雷诺数 $Re_h$（对应核心净厚 $H_c/\delta = 22.8,\ 35.9,\ 46.0$）")
    axb.set_ylabel(r"固定 $h/\delta$ 相对激发留数 $|\Lambda_\delta(Re_h)| / |\Lambda_\delta(1000)|$")
    axb.set_title("(b) 宽盘隙下双曲波导与椭圆衰减的分野", loc="left")
    axb.legend(loc="lower left", frameon=True, edgecolor="none", facecolor="white", framealpha=0.92, fontsize=6.9)

    out = FIGS / "fig05b_core_waveguide_three_regimes.png"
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
    make_fig05b()
    make_fig06()
    make_fig07()
    print("Completed JFM figures fig01-fig07 (including fig05b).")
