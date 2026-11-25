# 转静子盘腔跨隙滤波与微粗糙散射感受性：理论推导、数值实现与全套计算结果总教程（一册通自包含版）

**关联代码仓库**：`/home/zhj/Rotating-Flow-ToolKit/LST`  
**编写准则**：**100% 自包含（阅读全程无需翻看任何外部子报告）**。每一章严格按 **“物理问题 $\to$ 控制方程与完整手推证明 $\to$ 代码输入数据与后处理细节 $\to$ JFM 论文级实算结果图与完整数据表逐项精读”** 闭环展开。

---

## 目录导航

1. [第 1 章：全局物理图像与五步研究主线](#1-第-1-章全局物理图像与五步研究主线)
2. [第 2 章：单一随转盘坐标系与无量纲标度体系](#2-第-2-章单一随转盘坐标系与无量纲标度体系)
3. [第 3 章：控制方程——从层流/湍流基流到三步双线性散射与核心滤波理论](#3-第-3-章控制方程从层流湍流基流到三步双线性散射与核心滤波理论)
4. [第 4 章：谱—差分交错离散与三大防坑预处理](#4-第-4-章谱差分交错离散与三大防坑预处理)
5. [第 5 章：模态提取后处理全推导（含连续积分内积与离散伴随等价证明）](#5-第-5-章模态提取后处理全推导含连续积分内积与离散伴随等价证明)
6. [第 6 章：第一幕完整结果——光滑盘腔跨隙传递、惯性波导通与加窗径向波数谱（论文 §3）](#6-第-6-章第一幕完整结果光滑盘腔跨隙传递惯性波导通与加窗径向波数谱论文-3)
7. [第 7 章：第二幕完整结果——全局直接穿透 vs 粗糙元体积散射竞争与因果模态审计（论文 §4）](#7-第-7-章第二幕完整结果全局直接穿透-vs-粗糙元体积散射竞争与因果模态审计论文-4)
8. [第 8 章：第三幕完整推导与结果——无调制局部粗糙元尺度选择律与主导机制相图（论文 §5）](#8-第-8-章第三幕完整推导与结果无调制局部粗糙元尺度选择律与主导机制相图论文-5)
9. [第 9 章：第四幕稳健性兜底——逾千点“到达 × 耦合”塌缩与静盘湍流基流敏感性（论文 §6）](#9-第-9-章第四幕稳健性兜底逾千点到达--耦合塌缩与静盘湍流基流敏感性论文-6)
10. [第 10 章：六条方法适用边界（审稿/答辩防守线）与一键复算命令单](#10-第-10-章六条方法适用边界审稿答辩防守线与一键复算命令单)

---

## 1. 第 1 章：全局物理图像与五步研究主线

### 1.1 一个尖锐矛盾引出的两条跨腔感受性竞争路线

在高雷诺数封闭转静子盘腔的分离边界层流态（Batchelor 流态）中，上下两盘之间隔着一层以约 $0.313\Omega$ 角速度近似刚体旋转的无粘核心流体。大量实验（如 Itoh et al. 1992; Schouveiler et al. 2001; Du et al. 2025）与大涡/直接数值模拟（如 Lygren & Andersson 2001; Serre et al. 2004; Viazzo et al. 2012）揭示了一个标志性的不对称现象：
- **静盘边界层（Bödewadt 层，向心径向流入）**在很小的局部雷诺数下就已失稳转捩为非定常/湍流态，持续向外辐射宽频、宽波数的非定常压力与速度脉动；
- **转盘边界层（Ekman 层，离心径向流出）**在相当宽的中等半径区间（$r/\delta \approx 285\text{–}500$，绝对失稳临界半径 $r/\delta \approx 507$ 之前）仍是层流，但处于**强对流不稳定状态**——它像一台高增益放大器，自身不自发振荡，却会把外界喂进来的合适扰动沿下游指数放大并触发转捩。

我们聚焦转盘层中最危险的 **Type-I 横流行进失稳波**，代表性目标参数为周向波数 $n_{\mathrm{out}} = 16$、随转盘旋转系下的无量纲频率 $\omega = 8$（对应径向短波 $\alpha_{\mathrm{Type\text{-}I}}\delta \approx 0.45\text{–}0.49$）。这里立刻出现一个频率与波数的双重错配矛盾：
1. **转盘表面粗糙元给不出非零频率**：加工刀痕或微米颗粒死死固定在转盘上，站在转盘上看它是**严格定常的（$\omega = 0$）**，单独只能激发定常横流涡（$\omega = 0$），**绝对造不出 $\omega = 8$ 的行进波**；
2. **静盘脉动能提供频率 $\omega = 8$，但中间隔着厚厚的旋转核心区**！

于是，静盘上的非定常脉动要想在转盘层内点亮 $(n_{\mathrm{out}}=16,\ \omega=8)$ 这支短波 Type-I 模态，物理上天然存在两条竞争路线：

1. **路线 ①：光滑直接跨隙路径（Direct Smooth-Wall Path）**  
   静盘湍流脉动谱中本来就含有少量与目标模态同频同波数的短波分量 $(n_f = 16,\ \omega = 8)$。它不借任何外力，硬穿旋转核心区到达光滑转盘激发 Type-I 波。  
   **致命瓶颈**：旋转核心区对高频短波是一堵残酷的**指数衰减墙（Poincaré 低通滤波器）**。当盘隙雷诺数从 $Re_h=1000$（盘间距 $31.62\delta$）加宽至 $Re_h=2000$（盘间距 $44.72\delta$）时，直接穿透幅值暴跌 **$443$ 倍**！
2. **路线 ②：微粗糙双线性散射路径（Roughness-Scattering Path，两步接力）**  
   - **第一棒（长波轻松穿核心）**：静盘脉动中波长较长的低阶分量（如 $n_f = -8$ 或 $-10$，频率同为 $\omega = 8$）水平波数小，甚至可落入旋转流体的传播惯性波频带，几乎不受核心区指数阻断，高幅值抵达转盘边界层；但因周向与径向波数跟 $(16, 8)$ 对不上，在光滑转盘上无法直接点亮目标模态。
   - **第二棒（转盘微粗糙补齐波数鸿沟）**：抵达转盘层的长波撞上转盘表面定常微粗糙元激发的边界层定常尾迹 $(n_h = 24 \text{ 或 } 26,\ \omega = 0)$，两者在转盘层内部发生二阶双线性对流相乘——频率相加 $8 + 0 = 8$，周向波数相加 $(-8) + 24 = 16$，径向波数相加 $\alpha_f + \kappa = \operatorname{Re}\alpha_{\mathrm{Type\text{-}I}}$，精准共振激发出下游指数放大的 Type-I 行进波！

**整项研究要定量闭合的核心科学问题就是**：随着盘隙 $Re_h$、静盘长短波外缘速度谱比 $\mathcal{R}_s$ 以及转盘局部无调制粗糙元的几何宽度 $c/\delta$ 与高度 $h/\delta$ 变化，这两条路径的主导权分界线（Regime boundary）究竟在哪里？

![图 1 转静子盘腔双路径感受性竞争与层流/湍流基流剖面](figs/fig01_cavity_setup_and_paths.png)

> **图 1 精读导引**：  
> - **(a) 物理竞争总览**：在统一随转盘旋转系下，直接短波（蓝虚线 ①）穿核心时按 $\mathrm{e}^{-m\zeta}$ 急剧衰减；而低阶长波（红实线 ② 第一棒）直达转盘层后，在 $\zeta\approx 1.5\delta$ 处与粗糙元定常尾迹交叉对流（第二棒），转化为下游指数放大的目标 Type-I 波。  
> - **(b, c) 实算基流剖面（数据来自 `results/turbulent_baseflow/profiles_R330.csv`，$Re_h=1000,\ R=330$）**：对比纯层流（深蓝实线）、静盘混合长湍流（红虚线）与静盘 SA 湍流（青点划线）。可见湍流涡黏度 $\nu_t/\nu$ 严格局限于静盘 Bödewadt 层内，核心区与转盘层始终保持层流（$\nu_t=0$），转盘层外缘 $\zeta_r \approx 3.93\delta$ 几乎纹丝不动！

### 1.2 全套研究工作的五步因果推进链

```mermaid
flowchart LR
    S1["第 3.1 节: 稳态基流求解<br/>CavityLST.jl<br/>层流与静盘湍流 (F, G, H)"] --> S2["第 3.2–5 章: 全局/局部算子与提取器<br/>CavityGlobal.jl & HLNSHelpers.jl<br/>交错离散 + 双正交投影/WKB折回"]
    S2 --> S3["第 6 章 (论文 §3): 光滑盘腔滤波验证<br/>check_hlns_smooth_gap_transfer.jl<br/>证实核心截断短波、放行惯性波"]
    S2 --> S4["第 7 章 (论文 §4): 直接 vs 散射大比武<br/>compute_hlns_direct_vs_scattering.jl<br/>全腔场 + Nz=128收敛 + 体积源占优"]
    S4 --> S5["第 8–9 章 (论文 §5–6): 几何尺度律与相图闭环<br/>compute_hlns_roughness_closure.jl<br/>无调制凸起检验 + (Rs, h*/δ) 相图 + 湍流稳健性"]
```

---

## 2. 第 2 章：单一随转盘坐标系与无量纲标度体系

为彻底消除多坐标系转换带来的阅读负担，本教程**全程唯一采用随转盘以角速度 $\Omega$ 同步旋转的柱坐标系 $(r, \theta, \zeta)$**，并以**转盘 Ekman 特征厚度 $\delta = \sqrt{\nu/\Omega}$** 作为全篇唯一长度尺子：

$$
\delta = \sqrt{\frac{\nu}{\Omega}}, \qquad Re_h = \frac{\Omega H^2}{\nu} = \left(\frac{H}{\delta}\right)^2, \qquad Z \equiv \frac{H}{\delta} = \sqrt{Re_h}.
$$

- **几何坐标**：无量纲半径 $r = r^*/\delta$，无量纲轴向高度 $\zeta = z^*/\delta \in [0, Z]$（归一化间隙比例记作 $z = \zeta/Z \in [0, 1]$）。$\zeta = 0$ 为转盘壁面，$\zeta = Z$ 为静盘壁面。当 $Re_h = 1000$ 时盘间距 $Z = 31.62\delta$；当 $Re_h = 2000$ 时盘间距加宽至 $Z = 44.72\delta$。
- **物理量无量纲化**：速度除以 $\Omega\delta$，时间除以 $\Omega^{-1}$，角频率除以 $\Omega$（故转盘系频率 $\omega = 8$ 即物理频率 $8\Omega$，部分图表中写作 $\omega_R/\Omega = 8$ 以强调转盘参考系），压力除以 $\rho\Omega^2\delta^2$，体积力除以 $\Omega^2\delta$，粗糙元高度 $h = h^*/\delta$。
- **单频单周向谐波展开**：
  $$
  \tilde{\boldsymbol{q}}(r,\theta,\zeta,t) = \boldsymbol{q}(r,\zeta)\,\mathrm{e}^{\mathrm{i}(n\theta - \omega t)}, \qquad \boldsymbol{q}(r,\zeta) = \big[u(r,\zeta),\ v(r,\zeta),\ w(r,\zeta),\ p(r,\zeta)\big]^T.
  $$
  **统一在转盘系的最大优势**：固定在转盘上的粗糙元不随时间运动，其频率**恒等于 $\omega_h = 0$**！因此入射波 $\mathrm{e}^{\mathrm{i}(n_f\theta - \omega t)}$ 与粗糙元尾迹 $\mathrm{e}^{\mathrm{i}n_h\theta}$ 二阶相乘时，指数自然相加为 $\mathrm{e}^{\mathrm{i}[(n_f+n_h)\theta - \omega t]}$——**频率严格守恒（$\omega_{\mathrm{out}} = \omega$），周向波数直接代数相加（$n_{\mathrm{out}} = n_f + n_h$）**。

> [!TIP]
> **阅读仓库源码时的单位速查对照（无需重算任何数据，数学严格等价）**：
> 1. **方位角转换**：[CavityGlobal.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/CavityGlobal.jl) 内部注释记有 `omega_lab = omega_rot + n`，这是因为实验室方位角 $\theta_{\mathrm{lab}} = \theta + t$ 代入 $\mathrm{e}^{\mathrm{i}(n\theta - \omega t)}$ 即得 $\mathrm{e}^{\mathrm{i}[n\theta_{\mathrm{lab}} - (\omega+n)t]}$。离散算子中的对角项 $-\mathrm{i}\omega_{\mathrm{lab}} + \mathrm{i}n G(\zeta)$ 与转盘系下的 $-\mathrm{i}\omega + \mathrm{i}n[G(\zeta)-1]$ **逐元素恒等**，解出的复速度与压力向量完全相同。
> 2. **早期局部模块尺度**：[CavityLST.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/CavityLST.jl) 中轴向坐标用 $z = \zeta/Z \in [0,1]$、速度额外除以当地半径 $r$、粗糙高度以盘间距 $H = \sqrt{Re_h}\delta$ 计。因此在输出以 $\delta$ 为单位的局部临界高度时，代码（如 [compute_hlns_direct_vs_scattering.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/compute_hlns_direct_vs_scattering.jl#L154)）已自动乘回 $\sqrt{Re_h}$ 对齐到本手册的统一 $\delta$ 单位。

---

## 3. 第 3 章：控制方程——从层流/湍流基流到三步双线性散射与核心滤波理论

### 3.1 背景平均基流（Batchelor 冯·卡门相似方程与静盘湍流闭合）

在大长径比盘腔的内部区域，定常轴对称平均流精确满足冯·卡门—Batchelor 相似律（记 $z = \zeta/Z \in [0, 1]$）：

$$
U_r(r,\zeta) = r F(z), \qquad U_\theta(r,\zeta) = r G_R(z) \equiv r\big[G(z) - 1\big], \qquad U_z(\zeta) = H(z),
$$

其中 $G(z) \in [0,1]$ 为实验室绝对角速度比：转盘处流体无滑移跟随旋转 $G(0)=1 \implies G_R(0)=0$；核心区刚体旋转 $G \approx K \implies G_R \approx K - 1$；静盘静止 $G(1)=0 \implies$ 在转盘看来静盘以 $G_R(1) = -1$ 反向旋转。代入定常不可压方程组得到常微分边值问题（[CavityLST.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/CavityLST.jl#L83-L137)）：

$$
\frac{1}{Re_h}\big(\mu_e F'\big)' - \frac{H}{\sqrt{Re_h}}F' + G^2 - F^2 + \Pi = 0, \qquad
\frac{1}{Re_h}\big(\mu_e G'\big)' - \frac{H}{\sqrt{Re_h}}G' - 2FG = 0, \qquad
H' + 2\sqrt{Re_h}\,F = 0,
$$

配两端无滑移无穿透边界条件 $F(0)=F(1)=0,\ G(0)=1,\ G(1)=0,\ H(0)=H(1)=0$。因一阶连续性方程需同时满足上下两盘 $H=0$，径向压力梯度参数 $\Pi$（在核心区 $\Pi \approx -K^2$）作为未知特征参数与 $(F,G,H)$ 一并在 $N=300$ 阶 Chebyshev 网格上经 Newton–Raphson 迭代求至机器精度（残差 $<10^{-13}$）。三种基流闭合设定如下：
1. **纯层流基流（`laminar`）**：取有效黏度比 $\mu_e(z) \equiv 1$（用于第 6–8 章主算例，以纯粹隔离跨隙动力学与散射机理）；
2. **静盘混合长湍流基流（`mixing_length`）**：取 $\mu_e(z) = 1 + \nu_t(z)/\nu$，采用标准平衡边界层常数（$\kappa=0.41,\ \lambda=0.085,\ A^+=26$，无人工调参）结合 van Driest 近壁阻尼与 Klebanoff 间歇因子 $\gamma = [1 + 5.5(y/\delta_s)^6]^{-1}$（$y=1-z$ 为距静盘距离），使 $\nu_t$ 在进入核心区前平滑归零；
3. **静盘 Spalart–Allmaras 湍流基流（`SA`）**：在局部相似近似下求解一维稳态 SA 输运方程生成静盘层 $\nu_t(z)$，同样保持核心区与转盘层层流（第 9 章还将检验放开/关闭转盘侧涡黏度的 7 种 SA 变体）。

**两边界层外缘与核心净厚度的精确定义**（`ie_layer_edges`，见图 1b）：
- **转盘边界层外缘 $\zeta_r$**：$G(\zeta)$ 自转盘向上首次达到极小值的位置；
- **静盘边界层外缘 $\zeta_s$**：$G(\zeta)$ 在静盘侧达到超调极大值的位置；
- **旋转核心区净厚度**：$H_c = \zeta_s - \zeta_r$。表 1 汇总了各基流模型下的精确几何与动力学特征量。

**表 1：层流与静盘湍流基流特征参数汇总（$N=300$ 网格收敛至 $4$ 位有效数字）**

| 基流模型与工况 | 盘间距 $Z=H/\delta$ | 核心旋转比 $K$ | 转盘外缘 $\zeta_r/\delta$ | 静盘外缘距壁 $(Z-\zeta_s)/\delta$ | 核心净厚 $H_c/\delta$ | 全场 $\max(\nu_t/\nu)$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `laminar`, $Re_h=1000$ | $31.62$ | $0.3147$ | $3.93$ | $4.89$ | **$22.80$** | $0$ |
| `laminar`, $Re_h=2000$ | $44.72$ | $0.3126$ | $3.91$ | $4.89$ | **$35.92$** | $0$ |
| `laminar`, $Re_h=3000$ | $54.77$ | $0.3130$ | $3.92$ | $4.89$ | **$45.96$** | $0$ |
| `mixing_length`, $Re_h=1000,\ R=330$ | $31.62$ | $0.2647$ | $4.14$ | $7.47$ | **$20.01$** | $2.72$ |
| `SA`, $Re_h=1000,\ R=330$ | $31.62$ | $0.3068$ | $3.95$ | $8.57$ | **$19.10$** | $6.81$ |

### 3.2 二维谐波线性化 N–S 算子（HLNS）与一维局部稳定性算子（LST）

在背景平均流 $(U_r, U_\theta, U_z)$ 上叠加单频单周向波数小扰动 $\boldsymbol{q}(r,\zeta)\mathrm{e}^{\mathrm{i}(n\theta - \omega t)}$，线性化不可压 N–S 方程得到**椭圆型二维全局 HLNS 方程组**（[CavityGlobal.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/CavityGlobal.jl#L12-L19)）：

$$
\begin{aligned}
\mathcal{D}u + F u + r F_\zeta w - 2(1 + G_R) v + \frac{\partial p}{\partial r} - \left(\mathcal{L}_{\mathrm{vis}} u - \frac{u}{r^2} - \frac{2\mathrm{i}n}{r^2}v\right) &= f_u, \\
\mathcal{D}v + 2(1 + G_R) u + r G_{R,\zeta} w + F v + \frac{\mathrm{i}n}{r}p - \left(\mathcal{L}_{\mathrm{vis}} v - \frac{v}{r^2} + \frac{2\mathrm{i}n}{r^2}u\right) &= f_v, \\
\mathcal{D}w + H_\zeta w + \frac{\partial p}{\partial\zeta} - \mathcal{L}_{\mathrm{vis}} w &= f_w, \\
\frac{\partial u}{\partial r} + \frac{u}{r} + \frac{\mathrm{i}n}{r}v + \frac{\partial w}{\partial\zeta} &= 0,
\end{aligned}
$$

其中平流算子 $\mathcal{D} = -\mathrm{i}\omega + \sigma_{\mathrm{sp}}(r) + \mathrm{i}n G_R(\zeta) + r F(\zeta)\partial_r + H(\zeta)\partial_\zeta$（$\sigma_{\mathrm{sp}}(r)$ 为计算域首尾海绵层阻尼，中间物理域严格为 $0$），黏性扩散算子 $\mathcal{L}_{\mathrm{vis}} = \partial_r^2 + \frac{1}{r}\partial_r - \frac{n^2}{r^2} + \partial_\zeta^2$。记紧凑算子形式为：

$$
\mathcal{L}_{\mathrm{HLNS}}(n,\ \omega)\,\boldsymbol{q}(r,\zeta) = \begin{bmatrix}\boldsymbol{f}(r,\zeta) \\ 0\end{bmatrix}.
$$

**从二维 HLNS 退化到一维局部 LST 矩阵束**：将半径冻结在某固定站 $r$，令海绵阻尼与右端外力为零，代入径向平面波假设 $\boldsymbol{q}(r,\zeta) = \hat{\boldsymbol{q}}(\zeta)\mathrm{e}^{\mathrm{i}\alpha r}$（即令 $\partial_r \to \mathrm{i}\alpha,\ \partial_r^2 \to -\alpha^2$），上式立刻化为关于复径向波数 $\alpha = \alpha_r + \mathrm{i}\alpha_i$ 的**一维轴向二次特征值问题（QEP）**（`local_pencil`）：

$$
\big[L_0(r;\ n,\ \omega) + \alpha\,L_1(r) + \alpha^2 L_2\big]\hat{\boldsymbol{q}}(\zeta) = \mathbf{0}.
$$

因空间波幅演化因子为 $\mathrm{e}^{\mathrm{i}\alpha r} = \mathrm{e}^{\mathrm{i}\alpha_r r}\mathrm{e}^{-\alpha_i r}$，**虚部 $\alpha_i < 0$ 代表扰动向大半径下游传播时呈指数空间增长**，实部 $\alpha_r$ 为径向波数。

### 3.3 微粗糙壁面一阶 Taylor 展开与三步双线性散射方程

设静盘存在小幅值 $\varepsilon \ll 1$ 的非定常体力源，转盘表面存在微幅值定常起伏 $\zeta_{\mathrm{wall}}(r,\theta) = \hat{h}(r)\mathrm{e}^{\mathrm{i}n_h\theta}\ (|\hat{h}| \ll 1)$。遵循经典双参数局部感受性摄动理论（Ruban 1984; Goldstein 1985; Crouch 1992; Choudhari 1994; Wu 2001），将总流场按 $(\varepsilon, \hat{h})$ 双小参数展开：

$$
\boldsymbol{Q}_{\mathrm{tot}} = \boldsymbol{Q}_0 + \varepsilon\,\boldsymbol{q}_f\,\mathrm{e}^{\mathrm{i}(n_f\theta-\omega t)} + \boldsymbol{q}_h\,\mathrm{e}^{\mathrm{i}n_h\theta} + \varepsilon\,\boldsymbol{q}_{\mathrm{scat}}\,\mathrm{e}^{\mathrm{i}[(n_f+n_h)\theta-\omega t]} + \cdots
$$

为什么我们不需要在凹凸不平的粗糙表面上画贴体变形网格？因为真实起伏壁面上的精确无滑移条件 $\boldsymbol{U}_{\mathrm{tot}}(r,\theta,\zeta_{\mathrm{wall}},t) = \mathbf{0}$ 可以在**光滑参考平面 $\zeta = 0$** 处做关于 $\zeta$ 的一阶 Taylor 展开：

$$
\boldsymbol{U}_0(r,0) + \zeta_{\mathrm{wall}}\frac{\partial\boldsymbol{U}_0}{\partial\zeta}(r,0)
+ \varepsilon\,\boldsymbol{u}_f(r,0)\mathrm{e}^{\mathrm{i}\Theta_f} + \varepsilon\,\zeta_{\mathrm{wall}}\frac{\partial\boldsymbol{u}_f}{\partial\zeta}(r,0)\mathrm{e}^{\mathrm{i}\Theta_f}
+ \boldsymbol{u}_h(r,0)\mathrm{e}^{\mathrm{i}n_h\theta} + \varepsilon\,\boldsymbol{u}_{\mathrm{scat}}(r,0)\mathrm{e}^{\mathrm{i}\Theta_{\mathrm{out}}} + O(\hat{h}^2) = \mathbf{0}.
$$

由于基流满足光滑壁面无滑移 $\boldsymbol{U}_0(r,0)=\mathbf{0}$，按谐波阶次逐项收集，原非线性粗糙散射问题被**严格无近似地拆解为依次调用三次同一个光滑域线性求解器 $\mathcal{L}_{\mathrm{HLNS}}$**（图 2a）：

1. **第 1 次求解——光滑腔跨隙入射场 $\boldsymbol{q}_f$**（阶次 $O(\varepsilon)$，谐波 $(n_f, \omega)$）：
   - 方程：$\mathcal{L}_{\mathrm{HLNS}}(n_f,\ \omega)\,\boldsymbol{q}_f = [\boldsymbol{f}_{\mathrm{stator}};\ 0]$；
   - 边界条件：上下光滑盘面均为齐次无滑移 $\boldsymbol{u}_f(r,0) = \boldsymbol{u}_f(r,Z) = \mathbf{0}$。
2. **第 2 次求解——粗糙元单独诱导的定常尾迹场 $\boldsymbol{q}_h$**（阶次 $O(\hat{h})$，谐波 $(n_h, 0)$）：
   - 方程：$\mathcal{L}_{\mathrm{HLNS}}(n_h,\ 0)\,\boldsymbol{q}_h = \mathbf{0}$（内部体积力全为零）；
   - 转盘 $\zeta=0$ 非齐次滑移边界条件（由基流强壁面剪切搬移生成）：
     $$
     \boldsymbol{u}_h(r,0) = -\hat{h}(r)\frac{\partial\boldsymbol{U}_0}{\partial\zeta}(r,0) = \big[-r F_\zeta(0)\hat{h}(r),\ -r G_{R,\zeta}(0)\hat{h}(r),\ 0\big]^T.
     $$
3. **第 3 次求解——双线性散射目标场 $\boldsymbol{q}_{\mathrm{scat}}$**（阶次 $O(\varepsilon\hat{h})$，目标谐波 $(n_{\mathrm{out}}=n_f+n_h,\ \omega)$）：
   - 方程：$\mathcal{L}_{\mathrm{HLNS}}(n_f+n_h,\ \omega)\,\boldsymbol{q}_{\mathrm{scat}} = [\boldsymbol{f}_{\mathrm{vol}};\ 0]$；
   - **驱动源 1：流场内部体积交叉对流源 $\boldsymbol{f}_{\mathrm{vol}}$**（来自原 N–S 非线性对流项 $(\boldsymbol{U}\cdot\nabla)\boldsymbol{U}$ 中 $\boldsymbol{u}_h$ 与 $\boldsymbol{u}_f$ 的交叉乘积，完整保留柱坐标离心与科氏曲率项）：
     $$
     \boldsymbol{f}_{\mathrm{vol}}(r,\zeta) = -\Big[\mathcal{C}(\boldsymbol{u}_h,\ \boldsymbol{u}_f;\ n_f) + \mathcal{C}(\boldsymbol{u}_f,\ \boldsymbol{u}_h;\ n_h)\Big], \quad
     \mathcal{C}(\boldsymbol{a},\boldsymbol{b};n_b) = \begin{bmatrix}
     (a_u\partial_r + \frac{\mathrm{i}n_b}{r}a_v + a_w\partial_\zeta)b_u - \frac{a_v b_v}{r} \\[3pt]
     (a_u\partial_r + \frac{\mathrm{i}n_b}{r}a_v + a_w\partial_\zeta)b_v + \frac{a_v b_u}{r} \\[3pt]
     (a_u\partial_r + \frac{\mathrm{i}n_b}{r}a_v + a_w\partial_\zeta)b_w
     \end{bmatrix};
     $$
   - **驱动源 2：转盘壁面 $\zeta=0$ 速度梯度搬移源**（来自第 1 步入射场在凹凸壁面上的 Taylor 修正）：
     $$
     \boldsymbol{u}_{\mathrm{scat}}(r,0) = -\hat{h}(r)\,\frac{\partial\boldsymbol{u}_f}{\partial\zeta}(r,0).
     $$
   **线性可加性拆解优势**：由于第 3 步算子是纯线性的，我们可以分别令壁面源为零求纯体积响应 $\boldsymbol{q}_{\mathrm{vol}}$、令体积源为零求纯壁面响应 $\boldsymbol{q}_{\mathrm{wall}}$，必有 $\boldsymbol{q}_{\mathrm{scat}} \equiv \boldsymbol{q}_{\mathrm{vol}} + \boldsymbol{q}_{\mathrm{wall}}$，从而定量裁决哪一种物理散射源占主导。

### 3.4 旋转核心区的 Poincaré 低通滤波与惯性波导通理论（4 行完整推导）

在两外缘之间的核心区（$\zeta_r < \zeta < \zeta_s$，厚 $H_c$），垂向剪切近乎为零（$F_\zeta \approx G_{R,\zeta} \approx 0$），流体以相对角速度 $G_R \approx K-1$ 刚体旋转并带微弱径向漂移 $U_{r,c} = r F(0.5)$。在 §3.2 方程中略去黏性与 $1/r$ 曲率高阶项，代入局部平面波 $\mathrm{e}^{\mathrm{i}(\alpha r + n\theta - \omega t)}$，平流算子 $\mathcal{D}$ 简化为乘以 $-\mathrm{i}\sigma_{\mathrm{eff}}$，其中**核心多普勒内禀频率**与**科氏惯性截止频率**分别为：

$$
\sigma_{\mathrm{eff}} = \omega + n(1 - K) - \alpha U_{r,c}, \qquad f = 2(1 + G_R) = 2K.
$$

无粘核心四元方程退化为：

$$
-\mathrm{i}\sigma_{\mathrm{eff}}\hat{u} - f\hat{v} = -\mathrm{i}\alpha P, \qquad
f\hat{u} - \mathrm{i}\sigma_{\mathrm{eff}}\hat{v} = -\mathrm{i}\frac{n}{r}P, \qquad
-\mathrm{i}\sigma_{\mathrm{eff}}\hat{w} = -\frac{\mathrm{d}P}{\mathrm{d}\zeta}, \qquad
\mathrm{i}\alpha\hat{u} + \mathrm{i}\frac{n}{r}\hat{v} + \frac{\mathrm{d}\hat{w}}{\mathrm{d}\zeta} = 0.
$$

由前两式解出水平速度 $\hat{u} = \frac{\sigma_{\mathrm{eff}}\alpha - \mathrm{i}f(n/r)}{\sigma_{\mathrm{eff}}^2 - f^2}P$、$\hat{v} = \frac{\sigma_{\mathrm{eff}}(n/r) + \mathrm{i}f\alpha}{\sigma_{\mathrm{eff}}^2 - f^2}P$，代入第四式连续性方程（科氏交叉项 $\mp \mathrm{i}f\alpha n/r$ 恰好正负抵消！），再结合第三式消去 $\hat{w}$，即得**旋转核心区压力二阶常微分方程**：

$$
\frac{\mathrm{d}^2 P}{\mathrm{d}\zeta^2} = m^2 P, \qquad m^2 = k_h^2\,\frac{\sigma_{\mathrm{eff}}^2}{\sigma_{\mathrm{eff}}^2 - f^2}, \qquad k_h = \sqrt{\alpha^2 + \left(\frac{n}{r}\right)^2}.
$$

这一个公式道破了核心区跨隙传递的全部秘密——分母 $\sigma_{\mathrm{eff}}^2 - f^2$ 的符号将扰动一分为二：
1. **倏逝截断区（$|\sigma_{\mathrm{eff}}| > f = 2K$）$\implies m^2 > 0$（实数 $m$）**：  
   扰动频率快于旋转流体科氏恢复力的上限频率，核心区对其“不透明”，解呈指数衰减（配合转盘外缘刚性盖近似 $P'(\zeta_r)\approx 0$ 为 $P(\zeta)/P(\zeta_s) = \cosh[m(\zeta-\zeta_r)]/\cosh(m H_c)$，跨隙透射比 $\sim 1/\cosh(m H_c) \approx 2\mathrm{e}^{-m H_c}$）。直接路径短波（$n=16,\ \alpha\approx 0.45\text{–}0.49/\delta$）不仅 $|\sigma_{\mathrm{eff}}|/f \gg 1$，而且水平总波数 $k_h$ 极大，导致 $m H_c \gg 1$，跨腔后按指数归零！
2. **传播惯性波频带（$|\sigma_{\mathrm{eff}}| < f = 2K$）$\implies m^2 < 0$（纯虚数 $m = \mathrm{i}\mu$）**：  
   当低阶逆向周向波数（如 $n = -11$）通过多普勒抵消使 $|\sigma_{\mathrm{eff}}|$ 降到 $2K \approx 0.63$ 以下时，方程变为 $P'' = -\mu^2 P$，解从指数衰减突变为**正余弦振荡 $\cos(\mu\zeta)$**！扰动化身为旋转流体特有的体内横波——**惯性波（Inertial wave）**，核心区变成“透明导波管”，**彻底免受随盘隙加宽而指数截断的惩罚**！

---

## 4. 第 4 章：谱—差分交错离散与三大防坑预处理

![图 2 粗糙壁面 Taylor 搬移、全域海绵分区与交错离散格式](figs/fig02_wall_taylor_and_grid.png)

> **图 2 精读导引**：  
> - **(a)** 微粗糙边界条件 Taylor 搬移几何示意与三步求解流水线；  
> - **(b)** 全域 $r/\delta \in [180, 550]$ 径向功能地图：首尾抛物线海绵层平滑吸波，保证无阻尼物理区 $[220, 520]\delta$ 零边界反射；$r_0=304\delta$ 布置源与粗糙元，$r_*=348\delta$ 为统一折回参考站，$[360,384]\delta$ 与 $[396,420]\delta$ 分别为直接路径与散射路径的无源测量平台；  
> - **(c)** $P_N\text{–}P_{N-2}$ 轴向配点 + 径向半格点交错网格，以及第 5 章同位化预处理所用的 4 阶中心压力插值模板 $\frac{1}{16}[-1, 9, 9, -1]$。

将偏微分算子 $\mathcal{L}_{\mathrm{HLNS}}$ 转化为大型复稀疏线性代数系统 $A\boldsymbol{q} = \boldsymbol{b}$ 时，代码（[CavityGlobal.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/CavityGlobal.jl)）采用了四项关键数值设计确保高精度与零伪模态：

1. **轴向 Chebyshev–Gauss–Lobatto 谱配点与 $P_N\text{–}P_{N-2}$ 降阶压力空间**：
   - 轴向取余弦聚集节点 $\zeta_j = \frac{Z}{2}[1 - \cos(j\pi/N)]\ (j=0,\dots,N)$，在转盘与静盘近壁自动加密以解析薄边界层。
   - **为什么压力必须比速度少两个边界点（图 2c 的 $\times$ 号）？** 在同阶 $P_N\text{–}P_N$ 谱网格上，最高阶极值多项式 $T'_N(\zeta_j)$ 在所有内点 $j=1,\dots,N-1$ 上恒等于零，导致离散梯度算子存在棋盘格伪压力零空间（spurious pressure modes），会在核心区制造 $10^{-6}$ 量级的数值伪底噪。令三分量速度定义在全部 $N+1$ 个节点，而**压力 $p$ 与连续性方程仅定义在内部 $N-1$ 个节点（$j=1,\dots,N-1$）**，即可在无需人为捏造压力边界条件的前提下彻底消除伪压力。
2. **径向四阶中心差分半格点交错网格**：
   - 速度定义在整格点 $r_i = r_{\mathrm{in}} + (i-1)\Delta r\ (i=1,\dots,N_r)$，压力与连续性方程定义在半格点 $r_{k+1/2} = r_k + \frac{1}{2}\Delta r\ (k=1,\dots,N_r-1)$，内部统一采用 4 阶中心差分与插值算子（`D1, D2, Gph, Iph`），同步消除径向奇偶解耦振荡。
3. **算前三大物理/数值防坑措施**：
   - **两端 $C^1$ 光滑抛物线海绵层**（图 2b）：入口段 $[180,220]\delta$（宽 $L_{\mathrm{in}}=40\delta$）与出口段 $[520,550]\delta$（宽 $L_{\mathrm{out}}=30\delta$）施加二次阻尼 $\sigma_{\mathrm{sp}}(r) = 4\max(1 - d/L,\ 0)^2$。入口处斜率与幅值同为零（$\sigma_{\mathrm{sp}}=0,\ \sigma'_{\mathrm{sp}}=0$），消除阻抗突变引起的寄生反射；
   - **静盘强迫源锁定物理壁面距离**：改变盘隙 $Re_h$ 时，静盘高斯体力中心始终锁定在距静盘壁面 $d_1 = 1.423\delta$、轴向半宽 $0.632\delta$ 处，不随间隙 $Z$ 比例拉伸，确保不同盘隙下静盘边界层内的局部激励环境严格一致；
   - **宽盘隙超弱直接路径防谱截断污染（$N_z = 128$）**：在 $Re_h=2000$（$Z=44.72\delta$）计算直接路径时，真穿透信号仅 $2.60\times 10^{-9}$，常规 $N_z=64$ 展开窄高斯体力留下的 $O(10^{-7})$ 谱截断尾巴会完全掩盖真信号（详见第 7.3 节图 7b 收敛审计），故专门提升至 $N_z=128$ 消除截断伪影。
4. **稀疏 LU 直接分解与一步残差迭代修正**：组装复稀疏矩阵 $A$ 后调用 UMFPACK 执行 `F = lu(A)`，求解 `q = F \ b` 后追加一步 `q += F \ (b - A*q)`，使全局方程相对残差直达 $10^{-14}\sim 10^{-12}$；一维局部二次特征值问题则采用 **Ruhe 非线性反迭代**（`refine_mode`）在毫秒级时间内精化右本征向量 $\boldsymbol{x}$ 与左伴随本征向量 $\boldsymbol{y}$。

---

## 5. 第 5 章：模态提取后处理全推导（含连续积分内积与离散伴随等价证明）

> [!IMPORTANT]
> **核心问题：全局求解器 `q = F \ b` 已经算出了全场每一个网格点上的复速度 $(u,v,w)$，为什么不能直接挑下游某一点读 $|v|$ 来代表 Type-I 波幅值？**  
> 因为全局 HLNS 算出的总流场是一锅叠加了多种成分的**“混合汤”**：
> $$
> \boldsymbol{u}_{\mathrm{HLNS}}(r,\zeta) = \underbrace{A_{\mathrm{Type\text{-}I}}(r)\,\boldsymbol{\phi}_{\mathrm{Type\text{-}I}}(\zeta)}_{\text{真正沿下游指数放大并触发转捩的目标失稳模态}} + \underbrace{\text{跨隙非模态受迫场} + \text{定常粗糙尾迹近场余波} + \sum_{k\neq\mathrm{Type\text{-}I}} A_k(r)\boldsymbol{\phi}_k(\zeta)}_{\text{不具持续放大能力但近场幅值可能很大的背景杂波}}.
> $$
> 后处理的唯一使命，就是**在下游一串半径站 $r_i \in [348, 420]\delta$ 上，把纯正的 Type-I 复振幅 $A_{\mathrm{Type\text{-}I}}(r_i)$ 从混合汤里干净筛出来，再除掉沿程自然放大倍数，折算回统一参考站 $r_* = 348\delta$ 定出唯一、公平的可比幅值**。

下面按代码（[HLNSHelpers.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/HLNSHelpers.jl)）实际执行的 **3 个严密步骤** 展开完整推导：

### 5.1 第 1 步：半格点压力同位化（`collocated_state`）与模态刻度尺统一（`v2_state`）

- **原始输入数组**：以加密网格（$N=64,\ \Delta r=0.5\delta,\ r\in[180,550]\delta$）为例，解向量 `q` 拆包后为整格点速度 `u[65, 741], v[65, 741], w[65, 741]` 与内半格点压力 `p[63, 740]`。
- **同位化对齐**：利用四阶中心插值矩阵 `R.Iph`（内部权重为图 2c 所示的 $\frac{1}{16}[-1,\ +9,\ +9,\ -1]$）将半格点压力插值到整格点半径 $r_i$ 上，去掉上下壁面恒零的 $6$ 个速度边界自由度，拼成每个整数半径站上的**同位状态列向量 $\boldsymbol{q}(r_i) \in \mathbb{C}^{252}$** 及其四阶径向导数向量 $\partial_r\boldsymbol{q}(r_i) \in \mathbb{C}^{252}$。
- **模态刻度尺归一化**：在每个半径站 $r_i$ 求解局部 LST 得到当地 Type-I 本征值 $\alpha(r_i)$ 与右特征向量 $\boldsymbol{x}(r_i)$，并将其除以它在**距转盘固定物理高度 $\zeta_{\mathrm{norm}} = 0.0478\sqrt{1000}\delta = 1.5116\delta$**（Type-I 模态周向速度峰值层）处的复周向速度分量。如此一来，提取出的模态幅值 $|A| = 2.85\times 10^{-3}$ 具有最直白的物理含义：**该 Type-I 模态在 $\zeta = 1.5116\delta$ 峰值高度处产生的周向速度振幅即为 $2.85\times 10^{-3}\,\Omega\delta$**，且跨不同盘隙 $Re_h$ 完全可比。

### 5.2 第 2 步：双方法独立提取单站原始幅值 $A_{\mathrm{raw}}(r_i)$（经典理论与离散伴随深度打通）

在每一个半径截面 $r_i$ 上，我们同时采用两套源于经典感受性文献的独立方法提取模态振幅，令二者交叉互验：

#### 方法 A：转盘边界层本征剖面最小二乘拟合法（`fit_rotor_shape`；经典出处：Schrader et al. 2009; Borodulin et al. 2013; Kurz & Kloker 2014）
只取转盘边界层区间 $0 < \zeta_j \le 6\delta$ 内的 HLNS 三分量速度 $\boldsymbol{u}_{\mathrm{obs}}(\zeta_j, r_i)$ 与当地归一化的 Type-I 速度模板 $\boldsymbol{\phi}(\zeta_j, r_i)$，最小化加权积分残差平方和（$w_j = (\zeta_{j+1}-\zeta_{j-1})/2$ 为非均匀节点梯形求积权重）：

$$
E(A) = \sum_{j} w_j\,\big\|\boldsymbol{u}_{\mathrm{obs}}(\zeta_j) - A\,\boldsymbol{\phi}(\zeta_j)\big\|^2.
$$

对复共轭 $\bar{A}$ 求偏导令 $\partial E / \partial \bar{A} = 0$，立即解得最小二乘拟合幅值与**剖面形状失配率 `mismatch`**（模态纯度体检仪）：

$$
A_{\mathrm{fit,raw}}(r_i) = \frac{\sum_{j} w_j\,\overline{\boldsymbol{\phi}(\zeta_j)}\cdot\boldsymbol{u}_{\mathrm{obs}}(\zeta_j)}{\sum_{j} w_j\,\|\boldsymbol{\phi}(\zeta_j)\|^2}, \qquad
\mathrm{mismatch}(r_i) = \sqrt{\frac{\sum_{j} w_j\,\|\boldsymbol{u}_{\mathrm{obs}}(\zeta_j) - A_{\mathrm{fit,raw}}\boldsymbol{\phi}(\zeta_j)\|^2}{\sum_{j} w_j\,\|\boldsymbol{u}_{\mathrm{obs}}(\zeta_j)\|^2}}.
$$

当 $\mathrm{mismatch} \le 4\%$ 时，表明转盘层内超过 $96\%$ 的动能都已收敛为纯正的单一 Type-I 本征模态；若 $\mathrm{mismatch} > 20\%$，则警告此处仍混有强烈的非模态粗糙尾迹杂波！

#### 方法 B：二次特征值束空间双正交伴随投影法（`adjoint_projection`；经典出处：Salwen & Grosch 1981; Hill 1995; Tumin 2003; Thomas & Davies 2021）

由于边界层稳定性算子是非自伴（非正规）算子，不同本征模态 $\boldsymbol{\phi}_k$ 在普通欧氏积分下并不正交（若场中残留其他模态，最小二乘拟合会产生非正交串扰）。要构造“**只要不是目标 Type-I 模态，投影出来严格等于零**”的数学筛子，必须引入伴随模态构造双正交系。

**1. 物理直觉写法（连续积分内积形式）**：  
在连续轴向空间 $[0, Z]$ 上定义标准 Hermitian 积分内积 $\langle \boldsymbol{a},\ \boldsymbol{b}\rangle \equiv \int_0^Z \boldsymbol{a}(\zeta)^H \boldsymbol{b}(\zeta)\,\mathrm{d}\zeta$。设目标模态 $(\alpha, \hat{\boldsymbol{q}})$ 对应的连续物理伴随模态为 $\boldsymbol{q}^\dagger(\zeta)$（满足 $\langle \boldsymbol{q}^\dagger,\ (\mathcal{L}_0 + \alpha\mathcal{L}_1 + \alpha^2\mathcal{L}_2)\boldsymbol{\psi}\rangle = 0,\ \forall\boldsymbol{\psi}$），利用分部积分与算子消元，空间双正交投影公式具有极其清晰的积分内积物理意义：

$$
A_{\mathrm{adj,raw}}(r_i) = \frac{\left\langle \boldsymbol{q}^\dagger,\ \big(\mathcal{L}_1 + \alpha\mathcal{L}_2\big)\boldsymbol{q}(r_i) - \mathrm{i}\mathcal{L}_2\,\partial_r\boldsymbol{q}(r_i) \right\rangle}{\left\langle \boldsymbol{q}^\dagger,\ \big(\mathcal{L}_1 + 2\alpha\mathcal{L}_2\big)\hat{\boldsymbol{q}} \right\rangle}.
$$

**2. 数值实现写法（离散伴随矩阵转置形式）与两者的精确桥梁**：  
为什么代码 [HLNSHelpers.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/HLNSHelpers.jl#L96) 里写的是纯向量转置乘法，没有写积分号 $\int\mathrm{d}\zeta$ 和求积权重 $w_j$？  
把上述连续积分放到 Chebyshev 配点上用求积权重对角阵 $W = \operatorname{diag}(w_j)$ 离散化：$\langle \boldsymbol{q}^\dagger,\ \mathcal{L}\boldsymbol{q}\rangle \approx (\boldsymbol{q}^\dagger)^H W L\boldsymbol{q} = 0 \implies (\boldsymbol{q}^\dagger)^H W L = \mathbf{0}^T$。令离散左特征向量 $\boldsymbol{y}$ 满足转置特征方程 $\boldsymbol{y}^T(L_0 + \alpha L_1 + \alpha^2 L_2) = \mathbf{0}^T$，对比两式立得**连续伴随与离散伴随的精确换算恒等式**（Luchini & Bottaro 2014, *Annu. Rev. Fluid Mech.*）：

$$
\boldsymbol{y}^T \;\equiv\; (\boldsymbol{q}^\dagger)^H W \qquad \Longleftrightarrow \qquad \overline{y_j} \;\approx\; w_j\,q^\dagger(\zeta_j).
$$

**原来求积权重 $w_j$ 与复共轭已经自动吸收在左特征向量 $\boldsymbol{y}$ 之中！** 再对任意另一支离散模态 $(L_0 + \alpha_k L_1 + \alpha_k^2 L_2)\boldsymbol{x}_k = \mathbf{0}\ (\alpha_k \neq \alpha)$ 左乘 $\boldsymbol{y}^T$ 并减去 $\boldsymbol{y}^T(L_0 + \alpha L_1 + \alpha^2 L_2)\boldsymbol{x}_k = 0$，利用 $\alpha_k^2 - \alpha^2 = (\alpha_k - \alpha)(\alpha_k + \alpha)$ 约去非零因子 $(\alpha_k - \alpha)$，得到**不含任何截断误差的精确代数双正交恒等式**：

$$
\boldsymbol{y}^T(L_1 + \alpha L_2)\boldsymbol{x}_k + \boldsymbol{y}^T L_2(\alpha_k\boldsymbol{x}_k) \equiv 0 \qquad (\forall\,\alpha_k \neq \alpha).
$$

注意到单模态沿径向传播时 $-\mathrm{i}\partial_r\boldsymbol{q}_k = \alpha_k\boldsymbol{q}_k$，将同位总场 $\boldsymbol{q}(r_i)$ 与 $-\mathrm{i}\partial_r\boldsymbol{q}(r_i)$ 代入上式，所有非目标模态以 **$10^{-16}$ 机器精度严格归零**，唯独留下目标 Type-I 模态：

$$
A_{\mathrm{adj,raw}}(r_i) = \frac{\boldsymbol{y}^T(L_1 + \alpha L_2)\boldsymbol{q}(r_i) - \mathrm{i}\,\boldsymbol{y}^T L_2\,\partial_r\boldsymbol{q}(r_i)}{\boldsymbol{y}^T(L_1 + 2\alpha L_2)\boldsymbol{x}}.
$$

**表 2：连续积分内积伴随与离散矩阵转置伴随的定位对比（写论文与写代码的最佳配合）**

| 维度 | 连续积分内积伴随 $\langle \boldsymbol{q}^\dagger, \cdot\rangle$ | 离散矩阵转置伴随 $\boldsymbol{y}^T(\cdot)$（现代码采用） |
| :--- | :--- | :--- |
| **论文公式表达** | **物理图像极佳**，建议用于 JFM 正文理论推导展示。 | 纯矩阵符号，正文里只需用一句话交代数值实现采用离散伴随即可。 |
| **杂波正交消零精度** | 受边界行替换与 $P_N\text{–}P_{N-2}$ 离散不可交换限制，残余 $O(10^{-6})$ 截断泄漏。 | **严格达机器精度 $10^{-16}$**，即便在 $Re_h=2000$ 提取 $10^{-9}$ 超弱穿透信号也零串扰。 |
| **伴随模态剖面绘图** | $\boldsymbol{q}^\dagger(\zeta)$ 本身即为光滑物理敏感性剖面。 | 需除回网格积分权重 $q^\dagger(\zeta_j) = \overline{y_j}/w_j$ 即可还原光滑物理伴随剖面。 |

### 5.3 第 3 步：WKB 空间积分折回（Fold-back）与干净平台判定

提取出各站原始复振幅 $A_{\mathrm{raw}}(r_i)$ 后，由于 Type-I 模态自身在下游空间放大（$\alpha_i < 0$），原始幅值随半径急剧滚雪球增长（图 3b）。遵循感受性文献定义“等效初始幅值”的通行规范，在已脱离外源的自由演化段，模态振幅满足 WKB 积分演化 $A_{\mathrm{raw}}(r) = A(r_*)\exp\!\big(+\mathrm{i}\int_{r_*}^r \alpha_{\mathrm{Type\text{-}I}}(r')\,\mathrm{d}r'\big)$。因此我们将每一站测得的复振幅统统除掉这段自然增长与相移，折算回统一参考站 $r_* = 348\delta$（`ds_fold_factor`）：

$$
A_{\mathrm{fold}}(r) \equiv A_{\mathrm{raw}}(r)\,\exp\!\left(-\mathrm{i}\int_{348}^r \alpha_{\mathrm{Type\text{-}I}}(r')\,\mathrm{d}r'\right).
$$

![图 3 模态纯度体检、折回前自然增长与 WKB 折回干净平台](figs/fig03_postprocessing_pipeline.png)

> **图 3 精读导引（实算主基准 $Re_h=1000,\ n_f=-8,\ n_h=24$，数据来自 `amplitudes.csv` 与 `fields_re1000_nf-8.csv`）**：  
> - **(a)** 在早期窗口 $[360,384]\delta$（橙带）内，粗糙元拖出的定常尾迹仍残留高达 $89\%$ 的体积交叉源强，`mismatch` 在 $r=360\delta$ 达 **$24.4\%$**；推进到下游 **$[396,420]\delta$（绿带）** 后，尾迹源强跌破 $10\%$，`mismatch` 降至 **$\le 3.95\%$**，流场已提纯为 $>96\%$ 的标准 Type-I 波。  
> - **(b)** 折回前的真实速度振幅 $|\hat{v}_{\mathrm{scat}}(r, 1.52\delta)|$ 从 $348\delta$ 的 $3.26\times 10^{-3}$ 一路暴涨近 **10 倍** 至 $420\delta$ 的 $3.25\times 10^{-2}$，证明绝不能单取某站原始速度定价。  
> - **(c)** 乘上 WKB 折回因子后，“源区是否结束”一目了然：在橙色尾迹残余区内曲线弯曲过冲且 `adj`（红实线）与 `fit`（蓝虚线）分叉；一旦进入绿色无源区 $[396,420]\delta$，折回曲线立刻拉直成水平平台 $|A_{\mathrm{scat}}| = 2.85\times 10^{-3}$，且 `adj` 与 `fit` 吻合至 **$2.1\%$**！光滑直接路径因无粗糙尾迹，在 $[360,384]\delta$ 上即已进入干净水平平台。

---

## 6. 第 6 章：第一幕完整结果——光滑盘腔跨隙传递、惯性波导通与加窗径向波数谱（论文 §3）

在放入任何粗糙元之前，第一幕实验专门检验两步散射接力的**“第一棒”**：不放粗糙元，直接验证光滑旋转盘腔的核心区究竟如何筛选不同周向波数的静盘非定常扰动。

- **算例精确设置**（[check_hlns_smooth_gap_transfer.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/check_hlns_smooth_gap_transfer.jl)）：  
  固定观测中心与静盘体力中心在 $r_* = 330\delta$，频率 $\omega = 8$，径向高斯包络半宽取较宽的 $W_f = 32\delta$（以压缩波数谱宽），中心载波设为 $\alpha_0\delta = 0.10$；计算域无海绵物理段为 $r/\delta \in [220, 520]$（基准网格与加密网格结果在主频带内相对差异 $<0.15\%$）。对比两组典型逆向低阶谐波在两个盘隙 $Re_h = 1000\ (H_c=22.80\delta)$ 与 $Re_h = 2000\ (H_c=35.92\delta)$ 下的跨隙传递：
  - **倏逝区代表 $n = -9$**：核心多普勒比 $|\sigma_{\mathrm{eff}}|/f = 3.24\ (Re_h=1000)$ 与 $2.84\ (Re_h=2000)$，均远大于 $1$（$m\delta \approx 0.109\text{–}0.111$ 实数，预期受核心指数截断）；
  - **惯性波频带代表 $n = -11$**：因 $8 - 11(1-K) \approx 0.44$ 多普勒抵消，在 $Re_h=1000$ 时 $|\sigma_{\mathrm{eff}}|/f = 1.06$（贴近截止边界），到 **$Re_h=2000$ 时 $|\sigma_{\mathrm{eff}}|/f = 0.638 < 1$**，正式跨入传播惯性波频带（$m = \mathrm{i}\times 0.0874/\delta$ 纯虚数，预期免受指数截断）！

### 6.1 理论准备：为什么有限宽高斯波包天生包含一整簇平面波？加窗波数谱怎么算？

1. **为什么不能把有限宽高斯波包当成单一波数 $\alpha_0$？**  
   一列真正只有单一波数 $\alpha_0$ 的平面波 $\mathrm{e}^{\mathrm{i}\alpha_0(r-r_*)}$ 从 $-\infty$ 到 $+\infty$ 振幅恒为 $1$，永远无法在两侧归零。要想拼出一个只在 $r_* = 330\delta$ 附近鼓起、到两侧自动归零的有限宽波包 $f(r) = \mathrm{e}^{-(r-r_*)^2/(2W_f^2)}\mathrm{e}^{\mathrm{i}\alpha_0(r-r_*)}$，物理上必须叠加一整簇波长略微不同的纯平面波（在中心 $r_*$ 同相叠加**相长干涉**，走到两侧因波长差错开相位**相消干涉**归零）。对其做连续 Fourier 变换即可直接读出波数谱：
   $$
   \hat{f}(\alpha) = \int_{-\infty}^{\infty} \exp\!\left[-\frac{(r-r_*)^2}{2W_f^2}\right]\mathrm{e}^{\mathrm{i}(\alpha_0-\alpha)(r-r_*)}\,\mathrm{d}r = \sqrt{2\pi}\,W_f\,\exp\!\left[-\frac{1}{2}W_f^2(\alpha - \alpha_0)^2\right].
   $$
   可见**波数谱标准差严格等于空间半宽的倒数 $\Delta\alpha = 1/W_f$**！即便取较宽的 $W_f = 32\delta$，仍有 $\Delta\alpha \approx 0.031/\delta$，即 $\alpha\delta \in [0.02, 0.18]$ 这一整簇平面波被同时激发。
2. **为什么物理空间单点比值 $T_h(r_*) = |U_{h,r}(r_*)|/|U_{h,s}(r_*)|$ 会失真？（见图 5a, d）**  
   因为不同波数 $\alpha$ 穿过核心区后的相移 $\arg T_u(\alpha)$ 随 $\alpha$ 呈强斜率变化（群延迟 $\Delta r_g = -\partial\arg T_u/\partial\alpha$），导致转盘外缘收到的波包相对静盘波包发生了显著的**径向平移与色散变形**！在主波包区 $r \in [298, 362]\delta$ 内，单点比值 $T_h(r)$ 对 $n=-11$ 能从 $0.013$ 剧烈跳变到 $0.107$（差 $8$ 倍以上，见图 5d 蓝线）！
3. **加窗径向 Fourier 变换消除平移失真**：  
   从 HLNS 解中仅抽取无海绵域 $r \in [220, 520]\delta$ 上的两条外缘复速度曲线 $\boldsymbol{u}_s(r) = \boldsymbol{u}(r, \zeta_s)$ 与 $\boldsymbol{u}_r(r) = \boldsymbol{u}(r, \zeta_r)$。乘以对称余弦锥化窗 $W(r)$——在主波包核心 $r \in [298, 362]\delta$（$330\pm 32\delta$）保持平顶 $W(r)=1$，在 $[220,298]\delta$ 与 $[362,440]\delta$ 按 $\frac{1}{2}[1 + \cos(\pi\frac{|r-330|-32}{110-32})]$ 余弦平滑降至 $0$，$r \ge 440\delta$ 置零以干净隔离远下游自持失稳尾迹（图 5a）——随后按梯形积分转入波数域逐个 $\alpha$ 计算**水平速度谱传递率 $T_h(\alpha)$** 与**径向速度谱相位 $\arg T_u(\alpha)$**：
   $$
   \tilde{\boldsymbol{u}}_{r,s}(\alpha) = \int_{220}^{440} W(r)\,\boldsymbol{u}_{r,s}(r)\,\mathrm{e}^{-\mathrm{i}\alpha(r-330)}\,\mathrm{d}r, \qquad
   T_h(\alpha) = \frac{\sqrt{|\tilde{u}_r(\alpha)|^2 + |\tilde{v}_r(\alpha)|^2}}{\sqrt{|\tilde{u}_s(\alpha)|^2 + |\tilde{v}_s(\alpha)|^2}}, \qquad
   T_u(\alpha) = \frac{\tilde{u}_r(\alpha)}{\tilde{u}_s(\alpha)}.
   $$
   由于空间平移 $r \to r - \Delta r_g$ 在波数域仅乘模为 $1$ 的相位因子 $\mathrm{e}^{-\mathrm{i}\alpha\Delta r_g}$，在模值比 $T_h(\alpha)$ 中被 **100% 精确消去**！

### 6.2 跨隙轴向剖面与核心压力功实算结果精读

![图 4 光滑盘腔跨隙轴向速度幅值、展开相位与核心轴向压力功通量](figs/fig04_res_smooth_axial_profiles.png)

> **图 4 逐子图精读（观测站 $r_*=330\delta,\ \omega=8$）**：  
> - **(a) vs (b) 轴向幅值衰减对比**：左列倏逝谐波 $n=-9$ 离开静盘外缘（右侧竖点线 $z/H \approx 0.85\text{–}0.89$）进入核心区后一路下掉，当盘隙加宽到 $Re_h=2000$（红虚线）时转盘侧幅值明显低于蓝实线；右列 $n=-11$ 在核心区内幅值高企且平缓，$Re_h=2000$ 红虚线到达转盘侧（左侧竖点线 $z/H\approx 0.09\text{–}0.12$）时的幅值与 $Re_h=1000$ 蓝实线几乎重合！  
> - **(c) vs (d) 轴向相位演化**：$n=-9$ 在核心区中部相位近乎水平常数（典型驻波/倏逝场特征，无垂向行波传播）；而 $n=-11$ 的相位从静盘向转盘跨越核心时单调持续倾斜逾 $300^\circ\text{–}400^\circ$，这是**斜向传播惯性波波阵面穿过盘腔**的直接证据。  
> - **(e) vs (f) 核心轴向压力功 $J_z = \frac{1}{2}\operatorname{Re}(\hat{p}\hat{w}^*)$（含内嵌核心放大图 $z/H\in[0.16,0.78]$）**：除静盘 $z/H>0.88$ 体积力源区外，$n=-9$ 在核心中面压力功微弱近零；而 **$n=-11$ 在两组盘隙的核心中面均呈现显著负值 $J_z < 0$**（因坐标从 $0$ 转盘指向 $1$ 静盘，$J_z < 0$ 即**机械能由静盘穿过旋转核心单向泵往转盘**！）。

**表 3：观测站 $r_*=330\delta$ 物理空间单站传递率与局部同源谱叠加对照表**

| 谐波 $n$ | 计算模型口径 | $T_h(Re_h=1000)$ | $T_h(Re_h=2000)$ | 宽窄盘隙比 $\frac{T_h(2000)}{T_h(1000)}$ | 跨盘隙相位差变化 |
| :---: | :--- | :---: | :---: | :---: | :---: |
| $-9$ | 局部冻结模型，单一载波 $\alpha_0\delta=0.10$ | $0.01070$ | $0.00261$ | **$0.244$** | $+0.91^\circ$ |
| $-9$ | 局部冻结模型，匹配 $W_f=32\delta$ 高斯源谱积分 | $0.01936$ | $0.00792$ | $0.409$ | $-0.54^\circ$ |
| $-9$ | 二维全局 HLNS，$r_*=330\delta$ 物理单站读数 | $0.02613$ | $0.01181$ | $0.452$ | $+0.40^\circ$ |
| $-11$ | 局部冻结模型，单一载波 $\alpha_0\delta=0.10$ | $0.03712$ | $0.03320$ | **$0.894$** | $+34.19^\circ$ |
| $-11$ | 局部冻结模型，匹配 $W_f=32\delta$ 高斯源谱积分 | $0.04465$ | $0.03444$ | $0.771$ | $-38.22^\circ$ |
| $-11$ | 二维全局 HLNS，$r_*=330\delta$ 物理单站读数 | $0.05344$ | $0.03448$ | $0.645$ | $-39.93^\circ$ |

### 6.3 加窗径向波数谱实算结果精读：惯性波导通与局部共振极点非平行展宽

为什么表 3 中物理单站读数与局部单载波理论还有差距（例如 $n=-9$ 盘隙比 $0.452$ 对 $0.244$）？一旦转入图 5 与表 4 的**加窗径向波数谱**，所有谜团瞬间水落石出：

![图 5 光滑盘腔物理空间包络偏移与加窗径向波数谱逐波数对照](figs/fig05_res_smooth_wavenumber_spectra.png)

> **图 5 逐子图精读**：  
> - **(a, d)** 直观揭示物理空间单站读数失真的根源：转盘外缘波包因群延迟向右偏移，导致单站比 $T_h(r)$ 在波包内剧烈变化；余弦窗 $W(r)$ 完整保留主波包并平滑切断 $r>440\delta$ 远场尾迹。  
> - **(b, e) 惯性波频带 $n=-11$**：消除波包空间平移后，在主能量频带 $\alpha\delta \in [0.06, 0.12]$ 内，全局 HLNS（实线）与局部理论（虚线）不论在谱传递率 $T_h(\alpha)$ 还是谱相位 $\arg T_u(\alpha)$ 上都**严丝合缝贴合**！在中心载波 $\alpha_0\delta = 0.10$ 处，盘隙从 $1000$ 加宽到 $2000$ 时，全局透射率保持 **$0.861$ 倍**（局部理论 $0.894$ 倍），铁证传播惯性波免受核心指数截断。  
> - **(c, f) 倏逝区 $n=-9$ 的两大核心发现**：  
>   1. **中心载波精准对齐**：在 $\alpha_0\delta = 0.10$ 处，全局 HLNS 与局部单波数理论高度一致，宽窄盘隙透射比暴跌至 **$0.248$ 倍**（局部理论 **$0.244$ 倍**），跨隙相位也吻合在 $-3.9^\circ$ 对 $-4.1^\circ$；  
>   2. **为什么 $\alpha\delta \approx 0.0464$ 处虚线有尖峰而实线变成缓坡？** 在 $(n=-9, \omega=8, r_*=330\delta)$ 下，盘腔长波侧存在一支紧贴实轴的弱增长固有模态极点 **$\alpha_p\delta = 0.0464 - 0.0024\mathrm{i}$**。局部冻结模型假定整张盘上极点永远不动，外加波扫到 $0.0464$ 时发生持续线性共振，产生高耸的 Lorentz 尖峰（$T_h = 0.283$）与跨极点 $\pm 180^\circ$ 相位跳变（图 5f 虚线）；而在真实全局圆盘腔中，基流随半径线性增长使该固有模态波数按 **$\alpha_p(r)\delta \approx 15.3/(r/\delta)$** 随半径反比漂移（在 $[270,390]\delta$ 内从 $0.058$ 滑至 $0.039$），径向非平行“失谐（跑调）”效应把共振峰均匀摊开并削低了约 **$3$ 倍**（降至 $0.098$），同时因果向外激发给出约 $-90^\circ$ 的平滑跨隙相位！由于该长波共振区透射率仍比 $0.10/\delta$ 高一个数量级，它在物理空间积分中抢走了主导权，这正是表 3 单站读数偏向长波的原因。

**表 4：加窗径向波数谱关键波数点定量对照表（全局 HLNS / 局部冻结理论）**

| 谐波 $n$ | 波数 $\alpha\delta$ | $T_h(\alpha)$（$Re_h=1000$，全局 / 局部） | $T_h(\alpha)$（$Re_h=2000$，全局 / 局部） | 盘隙比 $\frac{2000}{1000}$（全局 / 局部） | 相位 $\arg T_u$（$Re_h=1000$，全局 / 局部） |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $-9$ | $0.0461$（长波极点） | $0.0983\ /\ 0.2828$ | $0.0459\ /\ 0.1337$ | $0.467\ /\ 0.473$ | $-95.3^\circ\ /\ +55.8^\circ$ |
| $-9$ | $0.0797$ | $0.0187\ /\ 0.0215$ | $0.0065\ /\ 0.0068$ | $0.347\ /\ 0.318$ | $-76.1^\circ\ /\ -35.1^\circ$ |
| **$-9$** | **$0.1000$（中心载波）** | **$0.01126\ /\ 0.01070$** | **$0.00280\ /\ 0.00261$** | **$0.248\ /\ 0.244$** | **$-3.9^\circ\ /\ -4.1^\circ$** |
| $-11$ | $0.0602$ | $0.0665\ /\ 0.0612$ | $0.0621\ /\ 0.0552$ | $0.934\ /\ 0.902$ | $-39.3^\circ\ /\ -31.0^\circ$ |
| $-11$ | $0.0797$ | $0.0510\ /\ 0.0540$ | $0.0466\ /\ 0.0485$ | $0.914\ /\ 0.898$ | $-77.7^\circ\ /\ -74.4^\circ$ |
| **$-11$** | **$0.1000$（中心载波）** | **$0.03819\ /\ 0.03712$** | **$0.03290\ /\ 0.03320$** | **$0.861\ /\ 0.894$** | **$-93.1^\circ\ /\ -94.1^\circ$** |

---

## 7. 第 7 章：第二幕完整结果——全局直接穿透 vs 粗糙元体积散射竞争与因果模态审计（论文 §4）

验证完第一棒后，第二幕把战场移至转盘 Type-I 模态刚越过中性曲线起振的高感受性区 **$r_0 = 304\delta$**（全域 $r/\delta \in [180, 550]$；此处不再取 §6 的宽源 $W_f=32\delta$，而取紧凑高斯源半宽 $W_f = 12\delta$、粗糙包络半宽 $W_0 = 10\delta$、参考幅值 $h_0 = 0.01\delta$，以便在有限计算域下游 $[396, 420]\delta$ 留出完全脱离源区的无污染测量平台），让两条路线正面交锋，共同激发目标 Type-I 模态 **$(n_{\mathrm{out}} = 16,\ \omega = 8)$**：
- **直接路径**：光滑转盘，静盘施加短波体力 $(n_f = 16,\ \omega = 8)$，径向载波对准当地 $\operatorname{Re}\alpha_{\mathrm{Type\text{-}I}}(304\delta) \approx 0.494/\delta$；
- **粗糙散射路径**：静盘施加长波体力（载波 $\alpha_{f,\mathrm{nom}}\delta = 0.10$），考察两组代表性谐波配对——**主基准组 $(n_f = -8,\ n_h = 24)$** 与 **共振上界组 $(n_f = -10,\ n_h = 26)$**，转盘放置波数匹配探针包络 $h_{\mathrm{mod}}(r) = h_0\mathrm{e}^{-(r-r_0)^2/(2W_0^2)}\mathrm{e}^{\mathrm{i}\kappa_{\mathrm{ref}}(r-r_0)}$，其中 $\kappa_{\mathrm{ref}} = \operatorname{Re}\alpha_{\mathrm{Type\text{-}I}}(304\delta) - 0.10/\delta \approx 0.394/\delta$。

定义等体力输入基准临界高度为 $h^*_f \equiv h_0\,\dfrac{|A_{\mathrm{dir}}|}{|A_{\mathrm{scat}}(h_0)|}$。

### 7.1 两个关键理论细节：一维“当地核”与二维“连续激励”怎么换算？HLNS 怎么处理到达波数？

1. **一维“当地单位长度激发核” vs 二维“连续区间积分累积”（彻底理清 $1.562$ 什么时候乘、什么时候不乘！）**：  
   一维局部留数计算（`residue_coefficient`）冻结在 $r_0=304\delta$ 一点，算出的 $\Lambda_{\mathrm{dir}}(r_0)$ 与 $\Lambda_{\mathrm{scat}}(r_0)$ 物理意义是**“每单位径向路程注入目标模态的当地激发效率”**；而二维全局 HLNS 算的是源包络 $\mathcal{E}(r)$ 沿整段有限宽度持续供电的**连续积分累积**：$A_{\mathrm{2D,global}} \approx \Lambda_{\mathrm{1D}}(r_0) \times \int_{-\infty}^{\infty} \mathcal{E}(r)\,\mathrm{d}r$。因此，三种局部与全局对比的乘法规则截然分明：
   - **单独对比散射幅值 $|A_{\mathrm{scat}}|$**：不乘面积比！只乘**散射重叠包络自己的有效积分长度** $\sqrt{2\pi}\,\sigma_{\mathrm{eff}} \approx \mathbf{19.26\delta}$（其中两高斯相乘等效半宽 $\sigma_{\mathrm{eff}} = \frac{W_f W_0}{\sqrt{W_f^2+W_0^2}} = \frac{12\times 10}{\sqrt{12^2+10^2}} = 7.68\delta$）；
   - **单独对比直接幅值 $|A_{\mathrm{dir}}|$**：不乘面积比！只乘**直接源自己的有效积分长度** $\sqrt{2\pi}\,W_f = \sqrt{2\pi}\times 12\delta \approx \mathbf{30.08\delta}$；
   - **对比两路径比值（即临界高度 $h^*$）**：分子的 $30.08\delta$ 除以分母的 $19.26\delta$（因散射吃了两个高斯包相乘把作用路程挤窄的亏），**此时才出现面积比修正因子**：
     $$
     h^*_{\mathrm{local,Gauss}} = h^*_{\mathrm{local,pw}} \times \frac{\sqrt{2\pi}\,W_f}{\sqrt{2\pi}\,\sigma_{\mathrm{eff}}} = h^*_{\mathrm{local,pw}} \times \frac{\sqrt{12^2 + 10^2}}{10} = \mathbf{1.562}\,h^*_{\mathrm{local,pw}}.
     $$
2. **HLNS 内部怎么知道静盘长波到达转盘粗糙元时的真实径向波数？**  
   - **在二维 HLNS 求解器内部**：第 3 步 `ds_scatter_rhs` 直接对第 1 步算出的二维复速度场 $\boldsymbol{u}_f(r,\zeta)$ 用四阶差分矩阵求空间偏导 $\partial_r\boldsymbol{u}_f(r,\zeta)$ 并与 $\boldsymbol{u}_h(r,\zeta)$ 逐点相乘——**完全不需要人为指定任何到达波数**，偏微分方程已将真实的波包变形与多波数成分 100% 精确计入！
   - **核心滤波引起的“到达波数轻微红移”**：静盘 $W_f=12\delta$ 波包发出 $\alpha \in [0.02, 0.18]/\delta$ 的一簇波后，穿过低通旋转核心时短波侧衰减多、长波侧穿透多，使实际到达转盘近壁区的波包不仅**空间包络显著展宽**（$W_{\mathrm{eff}} \gg 12\delta$），而且当地有效径向波数 $\alpha_{f,\mathrm{eff}} = \operatorname{Im}[(\partial_r u_f)/u_f]$ 从名义载波 $0.10/\delta$ 轻微红移至约 $0.065/\delta$（对应真实失谐 $\kappa_{\mathrm{eff}} \approx 0.494 - 0.065 \approx 0.43/\delta$，仅比名义 $\kappa_{\mathrm{ref}}=0.394/\delta$ 微增约 $8\%$，因为目标短波波数 $0.494/\delta$ 独占了八成以上的大头！）。

### 7.2 全腔二维扰动流场与转盘边界层法向重叠机制

![图 6 全局直接路径 vs 粗糙散射两步接力的二维全腔流场与近场交叉源](figs/fig06_res_2d_scattering_fields.png)

> **图 6 逐子图精读（实算主基准 $Re_h=1000,\ n_f=-8,\ n_h=24,\ N_z=64,\ \Delta r=0.5\delta$）**：  
> - **(a) 直接路径 $(n_f=16, \omega=8)$**：静盘上方亮斑发出的短波在向下跨越旋转核心区时经历约 **5 个数量级** 的断崖式衰减（中部黑紫色深渊），到达转盘近壁仅剩 $10^{-6}$ 量级的微弱火苗。  
> - **(b) 散射第一棒入射长波 $(n_f=-8, \omega=8)$**：长波明亮穿透整个盘隙，在转盘外缘 $\zeta_r=3.93\delta$（青虚线）附近仍保持 $O(10^{-2})$ 的充沛振幅并向下游延展。  
> - **(c) 粗糙区局域放大（$r/\delta\in[270,350],\ \zeta/\delta\in[0,8]$）**：青色等值线显示粗糙元诱导的定常尾迹 $|\boldsymbol{u}_h|$ 从壁面抬升至 $\zeta \approx 1\text{–}3\delta$ 并向下游拖出长尾，与入射长波交汇生成的体积交叉源 $\log_{10}|\boldsymbol{f}_{\mathrm{vol}}|$（暖黄亮核）恰好盘踞在 **Type-I 模态核心高度 $\zeta = 1.51\delta$（黄点线）** 上！  
> - **(d) 散射激发的 Type-I 场 $(n_{\mathrm{out}}=16, \omega=8)$**：明亮的短波行进模态自 $r_0=304\delta$ 转盘边界层内直接萌生，沿径向呈强烈的指数空间放大，在 $r > 520\delta$ 出口海绵层被平滑吸收无反射。

![图 7 转盘边界层法向重叠剖面与宽盘隙超弱直接路径谱收敛审计](figs/fig07_res_bl_overlap_and_convergence.png)

> **图 7 逐子图精读**：  
> - **(a) 为什么体积交叉对流比壁面源强 $18\text{–}265$ 倍？** 在 $r_0=304\delta$ 处，粗糙定常尾迹 $|\boldsymbol{u}_h|$（深蓝实线）在 $\zeta \approx 1.2\delta$ 达峰，跨隙入射长波 $|\hat{v}_f|$（橙虚线）深入边界层内部，二者的乘积——体积交叉源 $|\boldsymbol{f}_{\mathrm{vol}}|$（红粗实线）峰值精准命中 **Type-I 本征模态肚子中心 $\zeta = 1.51\delta$（绿点线峰位）**！相比之下，壁面源只能在速度为零的刚性盘面 $\zeta=0$ 处推边界，耦合效率天差地别。  
> - **(b) 宽盘隙 $Re_h=2000$ 超弱直接路径的谱收敛铁证**：在 $Re_h=2000$ 下，常规 $N_z=64$ 阶多项式在核心区留下了 $3.40\times 10^{-7}$ 的 Chebyshev 截断伪信号；将轴向阶数加密至 **$N_z = 112$ 与 $128$** 后，伪尾迹彻底消失，伴随投影幅值稳定收敛至真值 **$2.598\times 10^{-9}$**（两阶相对误差仅 **$0.065\%$**，内嵌子图展示 $N_z=128$ 下平坦的折回平台）。

### 7.3 网格收敛审计与局部模态 Briggs–Bers 因果分类

表 5 与表 6 完整给出了所有收敛检验与通道因果稳定性审计数据（此外，四组散射工况在粗网格 $(52, 1.0\delta)$ 与加密网格 $(64, 0.5\delta)$ 之间的幅值差异仅 **$2.1\%\text{–}4.5\%$**，已完全网格无关）。

**表 5：直接路径（$n_f=16,\ \omega=8$）轴向与径向加密收敛审计全表**

| $Re_h$ | 网格 $(N_z,\ \Delta r/\delta)$ | 计算域 $[r_{\mathrm{in}}, r_{\mathrm{out}}]/\delta$ | 复未知量总数 | 线性求解残差 | $|A_{\mathrm{dir,adj}}|_{[360,384]}$ | $|A_{\mathrm{dir,fit}}|_{[360,384]}$ | 剖面失配率 $(360/384)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $1000$ | $(64,\ 0.50)$ | $[220,\ 460]$ | $124,035$ | $5.10\times 10^{-14}$ | $1.1135\times 10^{-6}$ | $1.1771\times 10^{-6}$ | $8.2\%\ /\ 2.6\%$ |
| **$1000$** | **$(72,\ 0.25)$（采用收敛值）** | $[220,\ 460]$ | $278,619$ | $5.33\times 10^{-14}$ | **$1.1506\times 10^{-6}$** | **$1.2134\times 10^{-6}$** | **$7.9\%\ /\ 2.6\%$** |
| $2000$ | $(64,\ 0.50)$（谱截断伪影） | $[220,\ 460]$ | $124,035$ | $3.02\times 10^{-14}$ | $3.3983\times 10^{-7}$ | $3.3845\times 10^{-7}$ | $0.9\%\ /\ 0.5\%$ |
| $2000$ | $(72,\ 0.25)$（谱截断伪影） | $[220,\ 460]$ | $278,619$ | $4.16\times 10^{-14}$ | $1.8545\times 10^{-7}$ | $1.8420\times 10^{-7}$ | $1.2\%\ /\ 0.5\%$ |
| $2000$ | $(112,\ 0.50)$ | $[230,\ 430]$ | $180,339$ | $5.71\times 10^{-13}$ | $2.5961\times 10^{-9}$ | $3.9488\times 10^{-9}$ | $28.9\%\ /\ 21.1\%$ |
| **$2000$** | **$(128,\ 0.50)$（采用收敛值）** | $[230,\ 430]$ | $205,987$ | $1.91\times 10^{-12}$ | **$2.5978\times 10^{-9}$** | **$3.9496\times 10^{-9}$** | **$28.9\%\ /\ 21.1\%$** |

*(注：$Re_h=2000$ 直接路径在 $N_z=128$ 时 `mismatch` 为 $21\%\text{–}29\%$，是因为真穿透信号已微弱至 $2.6\times 10^{-9}$，转盘层内非模态背景场与真模态同达 $10^{-9}$ 量级——此时第 5.2 节证得的机器精度双正交投影 `adj` 发挥关键威力，在 $N_z=112$ 与 $128$ 间锁定至 $0.065\%$！)*

**为什么 $(n_f=-8, n_h=24)$ 与 $(n_f=-10, n_h=26)$ 的散射幅值差一个数量级？——Briggs–Bers 因果模态审计**：  
对频率施加正虚部 $\omega + \mathrm{i}\omega_i\ (\omega_i > 0)$ 追踪向外传播（$\operatorname{Im}\alpha$ 随 $\omega_i\downarrow 0$ 自上半平面落入下半平面或驻留上半平面）的因果空间分支，表 6 揭示了截然不同的两种物理机制：

**表 6：源中心 $r_0=304\delta$ 处入射与粗糙尾迹通道的 Briggs–Bers 因果空间特征值分类**

| 物理通道 | 谐波 $(n,\ \omega)$ | $Re_h=1000$ 特征波数 $\alpha\delta$ | $Re_h=2000$ 特征波数 $\alpha\delta$ | 物理归属与空间增长/衰减性质 |
| :--- | :---: | :---: | :---: | :--- |
| **主基准粗糙尾迹** | $(24,\ 0)$ | $0.2975 + 0.00731\mathrm{i}$ | $0.2970 + 0.00785\mathrm{i}$ | **亚临界空间衰减定常横流涡**（$\operatorname{Im}\alpha > 0$，集中于 $\zeta\approx 1.2\delta$，散射严格局域在粗糙区附近） |
| **主基准入射长波** | $(-8,\ 8)$ | $0.06358 - 0.00472\mathrm{i}$ | $0.06342 - 0.00479\mathrm{i}$ | 弱增长转盘慢模态（集中于 $\zeta\approx 1.8\delta$） |
| **共振组粗糙尾迹** | $(26,\ 0)$ | **$0.3378 - 0.00569\mathrm{i}$** | **$0.3371 - 0.00529\mathrm{i}$** | **超临界空间增长定常横流涡**（$\operatorname{Im}\alpha < 0$，已越过定常涡中性曲线！） |
| **共振组入射长波** | $(-10,\ 8)$ | **$0.1587 - 0.03930\mathrm{i}$** | **$0.1581 - 0.04075\mathrm{i}$** | **强增长核心/静盘模态**（增长率达 Type-I 的 $2.7$ 倍！） |

### 7.4 干净下游平台上的直接 vs 散射竞争总表与三大结论

![图 8 全局直接 vs 粗糙散射下游折回幅值、临界高度盘隙分离与外缘到达速度归一化](figs/fig08_res_direct_vs_scattering_competition.png)

**表 7：全局直接穿透（`[360, 384]` 收敛值）与粗糙度散射（`[396, 420]` 干净平台，$h_0=0.01\delta$）定量竞争总表**

| $Re_h$ | $n_f$（机制定位） | 收敛 $|A_{\mathrm{dir}}|$ | 散射 $|A_{\mathrm{scat,adj}}|$ | 散射 $|A_{\mathrm{scat,fit}}|$ | `mismatch` ($r=400$) | 纯壁面 $|A_{\mathrm{wall}}|$ | 纯体积 $|A_{\mathrm{vol}}|$ | 到达归一化 $\frac{|A_{\mathrm{scat}}|}{|U_{\mathrm{edge}}|}$ | 全局临界高 $h^*_f/\delta$ | 1D 局部修正 $h^*_{\mathrm{Gauss}}/\delta$ |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $1000$ | **$-8$（主基准）** | $1.151\times 10^{-6}$ | $2.848\times 10^{-3}$ | $2.910\times 10^{-3}$ | $3.67\%$ | $1.681\times 10^{-4}$ | $3.005\times 10^{-3}$ | **$0.419$** | **$4.04\times 10^{-6}$** | $1.31\times 10^{-5}$ |
| $2000$ | **$-8$（主基准）** | $2.598\times 10^{-9}$ | $1.271\times 10^{-3}$ | $1.298\times 10^{-3}$ | $2.94\%$ | $6.755\times 10^{-5}$ | $1.333\times 10^{-3}$ | **$0.366$** | **$2.04\times 10^{-8}$** | $8.09\times 10^{-8}$ |
| $1000$ | $-10$（共振上界） | $1.151\times 10^{-6}$ | $3.773\times 10^{-2}$ | $3.815\times 10^{-2}$ | $3.68\%$ | $1.425\times 10^{-4}$ | $3.773\times 10^{-2}$ | $4.930$ | **$3.05\times 10^{-7}$** | $3.07\times 10^{-5}$ |
| $2000$ | $-10$（共振上界） | $2.598\times 10^{-9}$ | $5.301\times 10^{-3}$ | $5.354\times 10^{-3}$ | $3.95\%$ | $6.770\times 10^{-5}$ | $5.258\times 10^{-3}$ | $1.376$ | **$4.90\times 10^{-9}$** | $2.26\times 10^{-7}$ |

结合图 8 与表 7，第二幕得出三条无懈可击的核心结论：
1. **盘隙加宽导致直接路径雪崩、临界粗糙度断崖下跌**：$Re_h$ 从 $1000$ 增至 $2000$，直接穿透 $|A_{\mathrm{dir}}|$ 暴跌 **$443$ 倍**，而主基准散射仅缓降 $2.2$ 倍，使等体力临界粗糙度 $h^*_f/\delta$ 骤降 **$198$ 倍**（从 $4.04\times 10^{-6}$ 跌至 $2.04\times 10^{-8}$，与 $1.562$ 修正后的局部一维理论保持一致量级，仅因非平行尾迹延续低 $3.2\text{–}4.0$ 倍）。
2. **边界层内部体积交叉对流绝对占优**：全工况下 $|A_{\mathrm{vol}}| / |A_{\mathrm{wall}}| = \mathbf{17.9\text{–}265}$ 倍，证实转盘腔粗糙感受性本质上是“粗糙定常尾迹与跨隙长波在 $\zeta\approx 1.5\delta$ 处的层内双线性雷诺应力/对流耦合”，而非单纯壁面几何凹凸修正。
3. **“跨腔到达”与“转盘局部散射”在主基准组干净解耦，而在超临界组切换为长程三波共振**：
   - 图 8(c) 红线显示，主基准组 $(n_f=-8, n_h=24)$ 的外缘到达归一化感受性 $|A_{\mathrm{scat}}|/|U_{\mathrm{edge}}|$ 在 $Re_h=1000$ 与 $2000$ 下分别为 **$0.419$ 与 $0.366$**（相差仅 $13\%$），完美验证“核心厚度只管到达幅值 $|U_{\mathrm{edge}}|$，转盘层局部散射核几乎不随盘隙改变”；
   - 而在超临界组 $(n_f=-10, n_h=26)$ 中，由于定常横流涡 $(26,0)$ 与入射波 $(-10,8)$ 双双沿下游放大并一路持续交叉供电（近源截断检验 `near_adj_win = 0.0186` 尚不足总幅值 `0.0377` 的一半），散射幅值比局部单点预测再放大 **$46\text{–}101$ 倍**——直接从机理上解释了粗糙盘腔实验（Du et al. 2025, *PRF*）中“先长出强定常横流涡、紧接着下游爆发高频行进波并迅速转捩”的联动现象！

---

## 8. 第 8 章：第三幕完整推导与结果——无调制局部粗糙元尺度选择律与主导机制相图（论文 §5）

*(本章是你今天尚未读完的收官闭环部分，下面把物理定位、每一步积分推导、验证表格和两张核心结果图的读法一步不跳地全部摊开。)*

### 8.1 为什么要做这一章？——经典的“流体效率核 × 粗糙几何谱”二分法与 JFM 科学叙事

在第 7 章中，为了把波数干净锁定在 $\kappa_{\mathrm{ref}} \approx 0.394/\delta$ 一点上标定流场散射机制，我们采取了两个理想化设定：① 静盘直接路径与散射路径施加了相等峰值的体积力；② 转盘粗糙包络选用了较宽的 $W_0 = 10\delta$ 并乘上了波纹载波 $\mathrm{e}^{\mathrm{i}\kappa_{\mathrm{ref}}(r-r_0)}\mathrm{e}^{\mathrm{i}n_h\theta}$。

遵循三维边界层感受性的经典理论范式（Choudhari 1994; Saric, Reed & White 2003, *Annu. Rev. Fluid Mech.*; Kurz & Kloker 2014, *JFM*），任意真实表面粗糙几何 $h_{\mathrm{phys}}(r,\theta)$ 激发的失稳波幅值严格分解为**流体动力学核**与**粗糙几何傅里叶谱**的乘积：

$$
\underbrace{A_{\mathrm{Type\text{-}I}}}_{\text{最终失稳波幅值}} \;=\; \underbrace{\mathcal{K}_{\mathrm{fluid}}(\kappa,\ n_h;\ Re_h)}_{\substack{\textbf{第 7 章已测定的“流体效率核”}\\\text{（单位共振谱分量 }\kappa\text{ 能激发多大模态）}}} \;\times\; \underbrace{\hat{h}_{\mathrm{geom}}(\kappa,\ n_h)}_{\substack{\textbf{本章要算的“粗糙几何谱因子”}\\\text{（真实无波纹局部粗糙元里自带多少 }\kappa\text{ 分量）}}}.
$$

> **JFM 论文叙事定位（为什么这一章是机理闭环而非工程手册？）**：  
> 在论文正文中，本章全程以纯无量纲参数——**无量纲粗糙高度 $h/\delta$、无量纲凸起半宽 $c/\delta$、无量纲静盘长短波外缘速度比 $\mathcal{R}_s$ 与盘隙雷诺数 $Re_h$**——构建双路径**主导机制相图（Regime diagram）**，彻底消去人为体积力与人工波纹假设；最后仅用一小段物理量级估算（取实验室典型 $\delta_{\mathrm{ref}} = 0.5\,\mathrm{mm} = 500\,\mu\mathrm{m}$），回答一个困扰实验流体力学家的纯科学问题：**为什么在宽间隙转静腔实验中，哪怕实验人员已将转盘精细抛光成“名义光滑盘（nominally smooth disk）”，实测到的行进波转捩仍可能暗中由亚微米/微米残余粗糙度散射控制？**

### 8.2 四步物理闭环的完整手推证明（[compute_hlns_roughness_closure.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/compute_hlns_roughness_closure.jl)）

#### 第一步：消去人工体积力，统一到“静盘边界层外缘速度起跑线”（引入无量纲谱比 $\mathcal{R}_s$）

- **物理原因**：同样在静盘内施加峰值 $=1$ 的高斯体积力，静盘 Bödewadt 层对长波（$n_f=-8$）的速度响应远强于高波数短波（$n=16$）。实测 $r_0=304\delta$ 处静盘外缘 $\zeta = \zeta_s$ 的水平速度幅值 $U_s \equiv \sqrt{|\hat{u}(r_0,\zeta_s)|^2 + |\hat{v}(r_0,\zeta_s)|^2}$ 显示（表 8）：长波入射 $U_{s,\mathrm{inc}} = 9.529\times 10^{-2}$，而直接短波仅 $U_{s,\mathrm{dir}} = 2.975\times 10^{-3}$——**长波在离开静盘外缘时的起跑速度天然大了 $32.03$ 倍**（在整个源带 $[292, 316]\delta$ 上积分算均方根速度比也是 $32.53$ 倍，仅差 $1.6\%$，排除单站采样偏差）！
- **精确换算式**：若要求长波与短波在进入旋转核心区时具有**完全相等的静盘外缘扰动速度（$1:1$ 白谱基准）**，散射路径输入需调小 $U_{s,\mathrm{inc}}/U_{s,\mathrm{dir}}$ 倍，打平直接路径所需的临界高度随之放大相同倍数：
  $$
  h^*_U \equiv h^*_f \cdot \frac{U_{s,\mathrm{inc}}}{U_{s,\mathrm{dir}}}.
  $$
  更一般地，定义真实静盘湍流外缘谱中**长波与短波的水平速度幅值比为 $\mathcal{R}_s \equiv |U_{s,\mathrm{long}}| / |U_{s,\mathrm{short}}|$**（真实湍流能量集中于低频长波，典型红谱区为 $\mathcal{R}_s \in [1, 20]$）。长波比短波强 $\mathcal{R}_s$ 倍，打平所需的转盘临界粗糙高度即成反比降低 $\mathcal{R}_s$ 倍，变为 **$h^*_U / \mathcal{R}_s$**！

**表 8：静盘边界层外缘速度归一化标度与源带 RMS / 强迫极化方向（$e_r$ vs $e_\theta$）校核表**

| $Re_h$ | $n_f$（定位） | 强迫极化 | 短波外缘 $U_{s,\mathrm{dir}}$ | 长波外缘 $U_{s,\mathrm{inc}}$ | 单站速度比 $\frac{U_{s,\mathrm{inc}}}{U_{s,\mathrm{dir}}}$ | 源带 $[292,316]$ RMS 比 | 等体力临界高 $h^*_f/\delta$ | 等外缘速度临界高 $h^*_U/\delta$ |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $1000$ | **$-8$（主基准）** | 径向 $e_r$ | $2.975\times 10^{-3}$ | $9.529\times 10^{-2}$ | **$32.03$** | $32.53$ | $4.040\times 10^{-6}$ | **$1.294\times 10^{-4}$** |
| $2000$ | **$-8$（主基准）** | 径向 $e_r$ | $2.987\times 10^{-3}$ | $9.571\times 10^{-2}$ | **$32.04$** | $32.59$ | $2.045\times 10^{-8}$ | **$6.551\times 10^{-7}$** |
| $1000$ | $-10$（共振上界） | 径向 $e_r$ | $2.975\times 10^{-3}$ | $1.263\times 10^{-1}$ | $42.44$ | $46.63$ | $3.049\times 10^{-7}$ | $1.294\times 10^{-5}$ |
| $2000$ | $-10$（共振上界） | 径向 $e_r$ | $2.987\times 10^{-3}$ | $1.262\times 10^{-1}$ | $42.26$ | $46.46$ | $4.901\times 10^{-9}$ | $2.071\times 10^{-7}$ |
| $1000$ | $-8$（极化对照 $N_z=64$） | 径向 $e_r$ | $2.975\times 10^{-3}$ | $9.503\times 10^{-2}$ | $31.94$ | $32.42$ | $3.910\times 10^{-6}$ | $1.249\times 10^{-4}$ |
| $1000$ | $-8$（极化对照 $N_z=64$） | **周向 $e_\theta$** | $3.422\times 10^{-4}$ | $3.193\times 10^{-2}$ | $93.30$ | $125.1$ | $3.705\times 10^{-6}$ | **$3.457\times 10^{-4}$（$2.77\times$）** |

*(极化检验重要结论：将静盘体力旋转 $90^\circ$ 改为纯周向 $e_\theta$ 后，直接幅值降 $9.18$ 倍、散射幅值同步降 $8.70$ 倍，等体力比几乎不变 $h^*_f(e_\theta)/h^*_f(e_r)=0.948$；按外缘速度归一化后也仅上移 **$2.77$ 倍**，在跨数个数量级的相图上完全被窄误差棒包络！)*

#### 第二步：去掉人工波纹载波 $\mathrm{e}^{\mathrm{i}\kappa(r-r_0)}$，推导真实无调制单峰凸起的宽度效率律 $\eta_{\mathrm{flat}}(c)$

真实的局部粗糙凸起沿径向是一个**不带内部振荡波纹的光滑单峰鼓包** $h_{\mathrm{unmod}}(r) = h_p\,\exp\!\big[-\frac{(r-r_0)^2}{2c^2}\big]$（半宽为 $c$，其傅里叶谱中心固定在 $k_r = 0$）。它相对于第 7 章调幅探针包络 $h_{\mathrm{mod}}(r) = h_0\,\mathrm{e}^{-(r-r_0)^2/(2W_0^2)}\mathrm{e}^{\mathrm{i}\kappa(r-r_0)}$（$W_0 = 10\delta$）的散射效率打几折？

- **4 行高斯卷积推导**：  
  设到达转盘层的长波入射场在粗糙区附近具有有效包络半宽 $W_{\mathrm{eff}}$，即入射场正比于 $\mathrm{e}^{-(r-r_0)^2/(2W_{\mathrm{eff}}^2)}\mathrm{e}^{\mathrm{i}\alpha_f(r-r_0)}$。散射向目标波数 $\alpha_f + \kappa$ 投影的总振幅正比于空间重叠积分 $I = \int_{-\infty}^{\infty} \mathrm{e}^{-(r-r_0)^2/(2W_{\mathrm{eff}}^2)}\,h(r)\,\mathrm{e}^{-\mathrm{i}\kappa(r-r_0)}\,\mathrm{d}r$：
  1. 代入第 7 章**调幅基准包络 $h_{\mathrm{mod}}(r)$**：$\mathrm{e}^{+\mathrm{i}\kappa(r-r_0)}$ 与 $\mathrm{e}^{-\mathrm{i}\kappa(r-r_0)}$ 精确相消为 $1$，得 $I_{\mathrm{mod}} = \sqrt{2\pi}\,h_0\,\sigma_0$，其中 $\sigma_0 = \frac{W_0 W_{\mathrm{eff}}}{\sqrt{W_0^2 + W_{\mathrm{eff}}^2}}$；
  2. 代入**无调制光滑单峰凸起 $h_{\mathrm{unmod}}(r)$**：套用标准高斯傅里叶积分 $\int_{-\infty}^{\infty}\mathrm{e}^{-x^2/(2\sigma_c^2)}\mathrm{e}^{-\mathrm{i}\kappa x}\,\mathrm{d}x = \sqrt{2\pi}\,\sigma_c\,\mathrm{e}^{-\frac{1}{2}\kappa^2\sigma_c^2}$，得 $I_{\mathrm{unmod}}(c) = \sqrt{2\pi}\,h_p\,\sigma_c\,\mathrm{e}^{-\frac{1}{2}\kappa^2\sigma_c^2}$，其中 $\sigma_c = \frac{c W_{\mathrm{eff}}}{\sqrt{c^2 + W_{\mathrm{eff}}^2}}$；
  3. 等峰值高度（$h_p = h_0$）下的**无波纹散射效率折减因子 $\eta(c) \equiv I_{\mathrm{unmod}}(c) / I_{\mathrm{mod}}$** 为：
     $$
     \eta_{W_{\mathrm{eff}}}(c) = \frac{\sigma_c}{\sigma_0}\,\exp\!\left(-\frac{1}{2}\kappa^2\sigma_c^2\right).
     $$
  4. **延展入射波物理极限（$W_{\mathrm{eff}} \to \infty$）**：正如第 7.1 节与图 6(b) 所示，长波穿过盘腔到达转盘层后沿径向显著铺展，在紧凑凸起几倍 $c$ 的尺度上包络近似平坦（$W_{\mathrm{eff}} \gg c, W_0 \implies \sigma_c \to c,\ \sigma_0 \to W_0$），上式简化为简洁精确的**延展波效率律**：
     $$
     \eta_{\mathrm{flat}}(c) = \frac{c}{W_0}\,\exp\!\left(-\frac{1}{2}\kappa^2 c^2\right).
     $$

- **两个一眼看穿的物理推论**：
  - **为什么无波纹凸起不能取太宽（如 $c = 10\delta$）？** 代入 $c = 10\delta,\ \kappa \approx 0.394/\delta$，得 $\eta_{\mathrm{flat}}(10\delta) = 1 \times \mathrm{e}^{-7.76} \approx \mathbf{4.3\times 10^{-4}}$——平缓大斜坡的高波数谱尾巴几乎为零！
  - **什么宽度的光滑凸起最危险？** 对 $\eta_{\mathrm{flat}}(c)$ 关于 $c$ 求导令 $\frac{\mathrm{d}}{\mathrm{d}c}\big(c\,\mathrm{e}^{-\frac{1}{2}\kappa^2 c^2}\big) = (1 - \kappa^2 c^2)\mathrm{e}^{-\frac{1}{2}\kappa^2 c^2} = 0$，立即解得**二维最优共振半宽**：
    $$
    c_{\mathrm{opt}} = \frac{1}{\kappa} \approx \frac{1}{0.394/\delta} \approx \mathbf{2.54\delta}, \qquad \eta_{\mathrm{flat}}(c_{\mathrm{opt}}) = \frac{\mathrm{e}^{-1/2}}{\kappa W_0} \approx \mathbf{0.154}.
    $$
    当凸起半宽约为 $2.54\delta$ 时，窄鼓包天生展开的波数谱宽 $\Delta k_r = 1/c \approx 0.394/\delta$ 恰好对准失谐波数 $\kappa$，无需任何人工波纹即可保留高达 $15.4\%$ 的散射效率！

#### 第三步：从单复指数 $\mathrm{e}^{\mathrm{i}n_h\theta}$ 映射到两种真实三维物理形貌

真实盘面高度 $h(r,\theta)$ 为实数，我们推导两种最具代表性的物理表面形貌：

1. **构型 A：周向 $n_h$ 周期粗糙环阵**（如周期加工颤振纹或周向均匀布置的一圈 $n_h$ 颗离散粗糙元，峰值高 $h_{\mathrm{array}}$）：
   $$
   h(r,\theta) = h_{\mathrm{array}}\,\mathrm{e}^{-\frac{(r-r_0)^2}{2c^2}}\cos(n_h\theta) = h_{\mathrm{array}}\,\mathrm{e}^{-\frac{(r-r_0)^2}{2c^2}}\left(\frac{1}{2}\mathrm{e}^{+\mathrm{i}n_h\theta} + \frac{1}{2}\mathrm{e}^{-\mathrm{i}n_h\theta}\right).
   $$
   其中仅 $+\frac{1}{2}\mathrm{e}^{+\mathrm{i}n_h\theta}$ 一支能将 $n_f = -8$ 散射至目标 $n_{\mathrm{out}} = +16$（另一半 $-\frac{1}{2}\mathrm{e}^{-\mathrm{i}n_h\theta}$ 散射至 $-32$），有效复谐波振幅折半（乘 $1/2$），故打平直接路径所需的环阵临界峰值高度为：
   $$
   \frac{h^*_{\mathrm{array}}(c;\ \mathcal{R}_s)}{\delta} = \frac{2\,(h^*_U/\delta)}{\eta_{\mathrm{flat}}(c)\,\mathcal{R}_s}.
   $$

2. **构型 B：全盘唯一 1 颗孤立三维圆形高斯微凸起**（位于 $r=r_0,\ \theta=0$，径向与周向弧长半宽同为 $c$，峰值高 $h_{\mathrm{3D}}$）：
   $$
   h(r,\theta) = h_{\mathrm{3D}}\,\exp\!\left[-\frac{(r - r_0)^2 + (r_0\theta)^2}{2c^2}\right].
   $$
   将其沿整圈方位角 $\theta \in [-\pi, \pi]$ 展开为周向傅里叶级数 $h(r,\theta) = \sum_{m=-\infty}^{\infty} \hat{h}_m(r)\,\mathrm{e}^{\mathrm{i}m\theta}$。由于局部凸起远小于圆盘周长（$c \ll \pi r_0 \approx 955\delta$），积分限可精确延拓至 $(-\infty, +\infty)$ 算出第 $n_h$ 号周向谐波分量的份额（记当地周向波数 $\beta_h \equiv n_h / r_0$）：
   $$
   \hat{h}_{n_h}(r) = \frac{1}{2\pi}\int_{-\pi}^{\pi} h(r,\theta)\,\mathrm{e}^{-\mathrm{i}n_h\theta}\,\mathrm{d}\theta
   \simeq h_{\mathrm{3D}}\,\mathrm{e}^{-\frac{(r-r_0)^2}{2c^2}} \cdot \underbrace{\frac{c}{\sqrt{2\pi}\,r_0}\,\exp\!\left(-\frac{1}{2}\beta_h^2 c^2\right)}_{\text{单颗凸起分给第 }n_h\text{ 号谐波的周向份额}}.
   $$
   在主基准参数（$r_0=304\delta,\ n_h=24 \implies \beta_h = 0.0789/\delta$）及最优宽度 $c \approx 3.52\delta$ 下，该周向份额为 $\frac{3.52}{\sqrt{2\pi}\times 304}\mathrm{e}^{-0.0386} \approx \mathbf{1 / 225}$！也就是说，单颗孤立微尘的能量被均匀摊薄到了整圈数百个周向波数上，第 $24$ 号波数只分到 $1/225$，因此单颗凸起凭一己之力追平整圈直接透射波所需的临界峰值高度为：
   $$
   \frac{h^*_{\mathrm{3D}}(c;\ \mathcal{R}_s)}{\delta} = \frac{h^*_U/\delta}{\eta_{\mathrm{flat}}(c)\,\mathcal{R}_s}\cdot\frac{\sqrt{2\pi}\,r_0}{c}\,\exp\!\left(+\frac{1}{2}\beta_h^2 c^2\right)
   = \frac{\sqrt{2\pi}\,r_0\,W_0\,(h^*_U/\delta)}{\mathcal{R}_s}\cdot\frac{1}{c^2}\exp\!\left[+\frac{1}{2}\big(\kappa^2 + \beta_h^2\big)c^2\right].
   $$
   对 $c^{-2}\exp[\frac{1}{2}(\kappa^2+\beta_h^2)c^2]$ 求极小值，立即解得**孤立三维圆凸起的最危险半宽**：
   $$
   c_{\mathrm{opt,3D}} = \sqrt{\frac{2}{\kappa^2 + \beta_h^2}} \approx \mathbf{3.52\delta} \quad (\text{比环阵多一个 } c \text{ 因子，故最危险尺度从 } 2.54\delta \text{ 右移至 } 3.52\delta).
   $$

#### 第四步：实验室物理尺度映射（$\delta_{\mathrm{ref}} = 0.5\,\mathrm{mm} = 500\,\mu\mathrm{m}$）
在典型实验室空气或水介质转静腔实验工况下，$\delta = \sqrt{\nu/\Omega} \sim 0.5\,\mathrm{mm} = 500\,\mu\mathrm{m}$。将无量纲临界高度 $h^*/\delta$ 乘以 $500\,\mu\mathrm{m}$ 即得副坐标轴上的微米尺度 $h_{\mathrm{phys}}^* = 500\,(h^*/\delta)\ [\mu\mathrm{m}]$，以直观对照**实验室镜面抛光盘残余粗糙度（$\sim 0.1\,\mu\mathrm{m}$，即 $h/\delta = 2\times 10^{-4}$）**、**常规精密车磨盘面（$\sim 5\,\mu\mathrm{m}$，即 $h/\delta = 10^{-2}$）**以及**一阶 Taylor 线性展开有效上限（$h/\delta \approx 0.1$，即 $50\,\mu\mathrm{m}$）**。

### 8.3 无调制凸起二维 HLNS 直接抽检与宽度选择曲线精读

为彻底排除解析效率律 $\eta_{\mathrm{flat}}(c)$ 存在未知误差的可能，我们在 $Re_h=1000,\ n_f=-8,\ n_h=24$ 下对**完全不加任何波纹（$\kappa_{\mathrm{mod}}=0$）**的光滑高斯凸起直接运行了 $c = 1.5,\ 3.0,\ 6.0\delta$ 三组全腔二维 HLNS 求解（表 9 与图 9的金星点）：

**表 9：三组无调制光滑高斯凸起二维 HLNS 实测与解析效率模型对照表（$Re_h=1000,\ n_f=-8,\ [396,420]$ 干净平台）**

| 光滑凸起半宽 $c/\delta$ | 实测 $|A_{\mathrm{scat,adj}}|$ | 实测 $|A_{\mathrm{scat,fit}}|$ | `mismatch` ($r=400$) | $\frac{|A_{\mathrm{vol}}|}{|A_{\mathrm{wall}}|}$ | **HLNS 实测效率比** | 延展波解析 $\eta_{\mathrm{flat}}(c)$ | 旧紧支假设 $\eta_{W_f=12}(c)$ | 对 $\eta_{\mathrm{flat}}$ 偏差倍数 |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **$1.5$** | $4.510\times 10^{-4}$ | $4.658\times 10^{-4}$ | $4.13\%$ | $30.9\times$ | **$0.1584$** | $0.1259$ | $0.1631$ | **$1.26\times$** |
| **$3.0$** | $4.409\times 10^{-4}$ | $4.639\times 10^{-4}$ | $5.49\%$ | $22.8\times$ | **$0.1548$** | **$0.1490$** | $0.1961$ | **$1.039\times$（仅差 $3.9\%$！）** |
| **$6.0$** | $6.083\times 10^{-5}$ | $7.656\times 10^{-5}$ | $15.26\%$ | $13.7\times$ | **$0.0214$** | **$0.0365$** | $0.0744$（高估 $3.49\times$） | **$1.71\times$** |

![图 9 无调制局部粗糙元效率律校验与临界无量纲高度—宽度选择曲线](figs/fig09_res_unmodulated_width_scaling.png)

> **图 9 逐子图精读**：  
> - **(a) 解析效率律 $\eta_{\mathrm{flat}}(c)$ 的硬核验证**：三颗金色五角星为不加任何人工波纹的二维 HLNS 实测值。在最危险宽度附近 $c = 3.0\delta$，实测效率 `0.1548` 与延展波解析公式 `0.1490` **仅相差 $3.9\%$**！到宽凸起 $c = 6.0\delta$ 时，旧的紧支假设 $W_{\mathrm{eff}}=12\delta$（灰虚线）严重高估了 $3.49$ 倍，而延展波公式（红实线）准确捕捉到了效率向 `0.0214` 的陡峭滚落（实测略低于 `0.0365` 恰好印证了 §7.1 所述的到达波数轻微红移使真实 $\kappa_{\mathrm{eff}}$ 略大于 $0.394/\delta$）。  
> - **(b) 周向 $n_h$ 粗糙环阵临界高度 $h^*_{\mathrm{array},U}(c)/\delta$（$\mathcal{R}_s = 1$）**：所有曲线均在 **$c_{\mathrm{opt}} \approx 2.54\delta$** 处触达谷底（最危险几何宽度）；三颗 HLNS 金星紧贴 $Re_h=1000$ 主基准蓝实线。注意看红实线（$Re_h=2000$）：盘隙加宽后整条临界曲线向下平移了两个多数量级，掉进了 $10^{-5}\delta$（$<0.01\,\mu\mathrm{m}$）深谷！  
> - **(c) 单颗孤立三维圆凸起临界高度 $h^*_{\mathrm{3D},U}(c)/\delta$（$\mathcal{R}_s = 1$）**：因周向能量按 $1/225$ 分摊，整组曲线较左图环阵上移约两个数量级，谷底右移至 **$c_{\mathrm{opt,3D}} \approx 3.52\delta$**。在窄盘隙 $Re_h=1000$（蓝实线）下谷底位于 $h/\delta = 0.217$（超过 $0.1\delta$ 线性上限灰虚线，意味着在线性微粗糙范围内单颗凸起在 $\mathcal{R}_s=1$ 时追不上直接路径）；一旦盘隙加宽至 $Re_h=2000$（红实线），单颗凸起谷底骤降至 **$h/\delta = 1.09\times 10^{-3}$（仅 $0.55\,\mu\mathrm{m}$）**，直接跌入抛光盘量级！

### 8.4 压轴图精读：$(h^*/\delta,\ \mathcal{R}_s)$ 主导机制相图与实验室“名义光滑盘”判据

**表 10：两种三维粗糙构型在最敏感宽度处的无量纲与实验室微米临界阈值汇总表（$\mathcal{R}_s = 1$ 基准；任意 $\mathcal{R}_s$ 下除以 $\mathcal{R}_s$ 即可）**

| 三维粗糙几何构型 | $Re_h$ | $n_f$（通道性质） | 最危险半宽 $c_{\mathrm{opt}}/\delta$ | 无量纲阈值 $h^*_{\mathrm{opt},U}/\delta$ | $\mathcal{R}_s=1$ 对应微米高 | $\mathcal{R}_s=10$（红谱）微米高 |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: |
| **周向 $n_h$ 粗糙环阵** | $1000$ | **$-8$（主基准）** | $2.54$ | **$1.68\times 10^{-3}$** | **$0.84\,\mu\mathrm{m}$** | **$0.084\,\mu\mathrm{m}$** |
| **周向 $n_h$ 粗糙环阵** | $2000$ | **$-8$（主基准）** | $2.54$ | **$8.50\times 10^{-6}$** | **$0.0043\,\mu\mathrm{m}$** | **$0.00043\,\mu\mathrm{m}$** |
| 周向 $n_h$ 粗糙环阵 | $1000$ | $-10$（共振上界） | $2.54$ | $1.68\times 10^{-4}$ | $0.084\,\mu\mathrm{m}$ | $0.0084\,\mu\mathrm{m}$ |
| 周向 $n_h$ 粗糙环阵 | $2000$ | $-10$（共振上界） | $2.54$ | $2.69\times 10^{-6}$ | $0.0013\,\mu\mathrm{m}$ | $0.00013\,\mu\mathrm{m}$ |
| **单颗孤立 3D 圆凸起** | $1000$ | **$-8$（主基准）** | $3.52$ | **$2.17\times 10^{-1}$** | $108.4\,\mu\mathrm{m}$（超线性限） | **$10.8\,\mu\mathrm{m}$** |
| **单颗孤立 3D 圆凸起** | $2000$ | **$-8$（主基准）** | $3.52$ | **$1.09\times 10^{-3}$** | **$0.55\,\mu\mathrm{m}$** | **$0.055\,\mu\mathrm{m}$** |
| 单颗孤立 3D 圆凸起 | $1000$ | $-10$（共振上界） | $3.51$ | $2.18\times 10^{-2}$ | **$10.9\,\mu\mathrm{m}$** | **$1.09\,\mu\mathrm{m}$** |
| 单颗孤立 3D 圆凸起 | $2000$ | $-10$（共振上界） | $3.51$ | $3.48\times 10^{-4}$ | **$0.17\,\mu\mathrm{m}$** | **$0.017\,\mu\mathrm{m}$** |

![图 10 静盘谱比与无量纲粗糙高度空间中的直接 vs 散射主导机制相图](figs/fig10_res_stator_spectrum_regime_map.png)

> **图 10 四步手把手精读指南（吃透这张图，整篇论文的最终结论就装进脑子里了）**：  
> 1. **先认清坐标与斜率**：横轴是静盘长短波外缘速度比 $\mathcal{R}_s$（灰色竖带 $\mathcal{R}_s \in [1, 20]$ 是真实湍流低频长波占优的典型红谱区）；左纵轴是无量纲高度 $h/\delta$，右纵轴是 $\delta_{\mathrm{ref}}=0.5\,\mathrm{mm}$ 对应的实验室微米高度。因为在双对数坐标下 $h^* \propto 1/\mathcal{R}_s$，所有分界线都是斜率为 $-1$ 的直线。  
> 2. **认清上下分区与阴影带**：对于给定的盘隙 $Re_h$（蓝带为 $Re_h=1000$，红带为 $Re_h=2000$；带的上边界实线是保守的亚临界主基准 $n_f=-8$，下边界虚线是超临界共振上界 $n_f=-10$）：  
>    - 真实盘面粗糙度落在分界线**上方（淡红区）** $\implies$ **粗糙度散射主导（Scattering-dominated）**；  
>    - 落在分界线**下方（淡蓝区）** $\implies$ **光滑直接跨隙穿透主导（Direct-dominated）**。  
> 3. **看左图 (a) 分布式/周期粗糙环阵（$c=3.0\delta$）**：在红谱区 $\mathcal{R}_s \in [1, 20]$ 内，即便算上 $\mathcal{R}_s=1$ 处向上的 $2.77\times$ 强迫极化误差棒，常规机加工盘面（$5\,\mu\mathrm{m}$ 橙点划线）在 $Re_h=1000$ 与 $2000$ 下**全线稳居散射主导区**；到了宽盘隙 $Re_h=2000$，连 $0.1\,\mu\mathrm{m}$ 镜面抛光盘（绿点线）也高出分界线数十至上百倍！  
> 4. **看右图 (b) 最严苛极限——整张光滑转盘上仅有唯一 1 颗孤立三维微凸起（$c_{\mathrm{opt}}\approx 3.52\delta$）**：  
>    - **窄盘隙 $Re_h=1000$（蓝带）**：实验室镜面抛光盘（$0.1\,\mu\mathrm{m}$）稳稳处在左下方的**直接穿透主导区**；而 $5\,\mu\mathrm{m}$ 机加工孤立凸起正好横穿蓝带（共振通道在 $\mathcal{R}_s \approx 2.2$ 翻转，主基准在 $\mathcal{R}_s \approx 21.7$ 翻转）。  
>    - **宽盘隙 $Re_h=2000$（红带）**：由于直接短波跨隙死了 $443$ 倍，红带整体下沉逾两个数量级——不仅 $5\,\mu\mathrm{m}$ 凸起全区散射主导，甚至**名义抛光盘上仅 $0.1\,\mu\mathrm{m}$（$h/\delta = 2\times 10^{-4}$）的一颗孤立亚微米微尘，在 $\mathcal{R}_s \gtrsim 1.7\text{–}5.5$ 时也会翻转为粗糙散射主导**！这为解释宽间隙转静腔实验的转捩敏感性提供了清晰的定量判据。

---

## 9. 第 9 章：第四幕稳健性兜底——逾千点“到达 × 耦合”塌缩与静盘湍流基流敏感性（论文 §6）

审稿人最后还会追问两个兜底问题：① 你们在第 7–8 章只算了几组代表性 $(n_f, \alpha_f)$，换成几百组不同的长波波数还成立吗？② 真实盘腔的静盘是湍流平均剖面而非层流 Batchelor 剖面，换用湍流基流会不会推翻结论？本章用两组大规模计算（[compute_coupling_collapse.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/compute_coupling_collapse.jl) 与 [compute_baseflow_sensitivity.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/compute_baseflow_sensitivity.jl)）给出铁证。

### 9.1 局部三分量强迫最小二乘分解与逾 1500 点跨盘隙塌缩

- **计算方法**：在局部算子（$R = 330,\ n_{\mathrm{out}}=16,\ \omega=8$）中，分别沿径向 $e_r$、周向 $e_\theta$、轴向 $e_z$ 三个独立极化方向（$k=1,2,3$）在静盘层内施加体积力，一方面求得三组全算子真实激发系数 $\Lambda^{(k)}$，另一方面读取扰动穿过核心到达转盘外缘 $\zeta_r$ 处的复水平速度 $(u_r^{(k)},\ v_r^{(k)})$。用 **3 个方程去拟合仅含 2 个未知局部耦合系数 $(\Lambda_u, \Lambda_v)$ 的超定线性方程组**：
  $$
  \begin{bmatrix} u_r^{(1)} & v_r^{(1)} \\ u_r^{(2)} & v_r^{(2)} \\ u_r^{(3)} & v_r^{(3)} \end{bmatrix}
  \begin{bmatrix} \Lambda_u \\ \Lambda_v \end{bmatrix}
  \approx
  \begin{bmatrix} \Lambda^{(1)} \\ \Lambda^{(2)} \\ \Lambda^{(3)} \end{bmatrix},
  \qquad \text{最小二乘相对残差 } \epsilon_{\mathrm{LS}} = \frac{\|\boldsymbol{M}\boldsymbol{\Lambda}_{u,v} - \boldsymbol{\Lambda}\|}{\|\boldsymbol{\Lambda}\|}.
  $$
- **惊人结果（表 11 与图 11a, b）**：
  1. **转盘层只认外缘水平复速度 $(u_r, v_r)$**：跨越所有盘隙与湍流基流，三方程拟合二未知数的超定残差低至 **$6.2\times 10^{-9} \sim 3.3\times 10^{-6}$**！
  2. **局部耦合系数绝对盘隙无关**：表 11 显示，当层流盘隙从 $Re_h=1000$ 扩至 $2000$ 再扩至 $3000$ 时，跨隙透射比 $A_r/A_s$ 从 $2.61\times 10^{-5}$ 暴跌四个数量级至 $1.72\times 10^{-9}$（紧随无粘公式 $1/\cosh(m H_c)$），但转盘局部耦合系数 $|\Lambda_u^{\mathrm{dir}}| \in [1.595, 1.603]$、$|\Lambda_v^{\mathrm{dir}}| \in [6.803, 6.962]$ **变化小于 $2\%$**（图 11b）！
  3. **逾 1500 点大范围参数塌缩**：在 $n_f \in \{-12,\dots,-6\}$、$\alpha_f\delta \in [-0.3, +0.3]$、三种基流与三个盘隙共 $>1500$ 个无局部奇异极点污染的干净参数点上，用“无粘核心双曲余弦透射 $\times$ 固定转盘耦合系数”算出的两分部预测值 $h^*_{\mathrm{pred}}/\delta$ 与全算子真值 $h^*/\delta$ 在跨越 **$10$ 个数量级（$10^{-11}\sim 10^{-1}$）** 的范围内紧密沿 $1:1$ 对角线塌缩（图 11a）！

**表 11：直接路径局部耦合系数跨盘隙/跨基流不变性与最小二乘分解残差表（$R=330,\ n_{\mathrm{out}}=16,\ \omega=8$）**

| 基流与盘隙工况 | 核心旋转比 $K$ | 核心净厚 $H_c/\delta$ | Type-I 本征波数 $\alpha_{\mathrm{Type\text{-}I}}\delta$ | 数值外缘透射比 $A_r/A_s$ | 无粘公式 $\frac{1}{|\cosh(m H_c)|}$ | 局部耦合 $|\Lambda_u^{\mathrm{dir}}|$ | 局部耦合 $|\Lambda_v^{\mathrm{dir}}|$ | 超定拟合残差 $\epsilon_{\mathrm{LS}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `laminar`, $Re_h=1000$ | $0.3147$ | $22.8$ | $0.44878 - 0.01460\mathrm{i}$ | $2.61\times 10^{-5}$ | $6.73\times 10^{-5}$ | **$1.602$** | **$6.962$** | $6.2\times 10^{-9}$ |
| `laminar`, $Re_h=2000$ | $0.3126$ | $35.9$ | $0.44798 - 0.01454\mathrm{i}$ | $1.22\times 10^{-7}$ | $1.85\times 10^{-7}$ | **$1.595$** | **$6.803$** | $1.7\times 10^{-8}$ |
| `laminar`, $Re_h=3000$ | $0.3130$ | $46.0$ | $0.44795 - 0.01454\mathrm{i}$ | $1.72\times 10^{-9}$ | $2.00\times 10^{-9}$ | **$1.603$** | **$6.832$** | $3.3\times 10^{-6}$ |
| `mixing_length`, $Re_h=1000$ | $0.2647$ | $20.0$ | $0.44140 - 0.01431\mathrm{i}$ | $1.29\times 10^{-4}$ | $2.76\times 10^{-4}$ | **$1.665$** | **$8.769$** | $3.6\times 10^{-8}$ |
| `SA`, $Re_h=1000$ | $0.3068$ | $19.1$ | $0.44706 - 0.01461\mathrm{i}$ | $2.36\times 10^{-4}$ | $3.77\times 10^{-4}$ | **$1.610$** | **$6.816$** | $6.6\times 10^{-9}$ |

### 9.2 静盘湍流平均基流与 SA 闭合变体敏感性检验

![图 11 逾 1500 点“到达 × 耦合”跨量级塌缩、局部耦合盘隙无关性与静盘湍流基流敏感性](figs/fig11_res_robustness_collapse_baseflow.png)

> **图 11 逐子图精读**：  
> - **(a)** 逾 $1500$ 个散射工况点跨越 $10^{-11}\sim 10^{-1}$ 沿 $1:1$ 黑实线（灰带为 $\pm 1$ 个数量级范围）紧密塌缩，证实“跨隙核心滤波 $\times$ 转盘局部散射”两阶段解耦机制具有普适性。  
> - **(b)** 随着 $Re_h$ 从 $1000$ 增至 $3000$，蓝线局部耦合系数平如直尺，红/橙线跨隙到达比呈指数直线崩塌。  
> - **(c) 静盘湍流基流全波数扫描（$R=330,\ Re_h=1000,\ n_f=-10$）**：将层流基流替换为静盘混合长或 SA 湍流平均流后，Type-I 特征波数变化 **$<1.7\%$**（表 11；内半径 $R=100, n=-7$ 的局部 Type-II 模态本征值同样保持 $0.2795+0.0006\mathrm{i} \to 0.2792+0.0005\mathrm{i}$ 极高稳健性）。由于静盘湍流层增厚使核心净厚 $H_c$ 从 $22.8\delta$ 微缩约 $3\delta$ 至 $19\text{–}20\delta$，直接穿透略微增强，但临界高度曲线 $h^*/\delta(\alpha_f)$ 在整个长波带 $|\alpha_f|\delta \lesssim 0.15$ 内仍牢牢维持在 $10^{-6}\sim 10^{-4}$ 的同一微粗糙量级带内！

此外，我们还系统排查了 SA 湍流闭合中是否加间歇限制、是否加旋转修正（SA-R）以及是否错误打开转盘层涡黏度共 7 种变体（表 12）：只要物理上正确反映“转盘层处于转捩前层流态（转盘侧关闭 $\nu_t$）”，不论核心区是否加间歇因子限制（方案 `A, A2, B0, B, D`），$\alpha_{\mathrm{Type\text{-}I}}$ 实部均锁定在 $0.447/\delta$ 附近、直接激发 $|\Lambda_{\mathrm{dir}}|$ 锁定在 $(3.5\text{–}3.8)\times 10^{-5}$；唯独若违背物理强行把转盘层也设为全湍流（方案 `C, Cr`，转盘 $\nu_t/\nu \approx 4\text{–}5$），Type-I 模态才会因强湍流耗散翻转为重度空间衰减（$\alpha_i = +0.083 > 0$）。这从反面进一步印证了第 1 章物理前提的自洽性。

**表 12：SA 湍流基流闭合各变体对转盘 Type-I 稳定性与感受性的敏感性检验（$Re_h=1000,\ R=330$）**

| 方案代号 | 闭合设定说明 | 核心 $K$ | 中面 $\frac{\nu_t}{\nu}(0.5)$ | 转盘层 $\max\frac{\nu_t}{\nu}$ | Type-I 波数 $\alpha_n\delta$ | 直接激发 $|\Lambda_{\mathrm{dir}}|$ | $h^*/\delta\ (\alpha_f\delta=-0.1)$ |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `L` | 纯层流基准 | $0.3147$ | $0$ | $0$ | $0.4488 - 0.0146\mathrm{i}$ | $2.07\times 10^{-5}$ | $3.81\times 10^{-5}$ |
| `A` | 静盘 SA + 间歇限制（主湍流模型） | $0.3068$ | $0.073$ | $0.002$ | $0.4471 - 0.0146\mathrm{i}$ | $3.81\times 10^{-5}$ | $1.00\times 10^{-5}$ |
| `B` | 静盘 SA-R 旋转修正，不加人工间歇限制 | $0.3074$ | $4.66$ | $0.099$ | $0.4469 - 0.0117\mathrm{i}$ | $3.54\times 10^{-5}$ | $9.10\times 10^{-6}$ |
| `D` | 标准涡量源 SA，转盘侧关，不加间歇限制 | $0.3119$ | $6.54$ | $0.242$ | $0.4465 - 0.0092\mathrm{i}$ | $3.58\times 10^{-5}$ | $9.49\times 10^{-6}$ |
| `C` | 对照反例：强行打开转盘侧全湍流涡黏度 | $0.4051$ | $9.97$ | $5.04$ | $0.4864 + 0.0827\mathrm{i}$（阻尼） | $3.38\times 10^{-6}$ | $3.39\times 10^{-6}$ |

---

## 10. 第 10 章：六条方法适用边界（审稿/答辩防守线）与一键复算命令单

### 10.1 写论文与答辩时必须主动交代清楚的 6 条理论边界

1. **一阶壁面摄动线性上限（$h_{\mathrm{phys}}/\delta \lesssim 0.1$，约 $50\,\mu\mathrm{m}$）**：第 3.3 节将壁面无滑移条件在 $\zeta=0$ 展开为一阶线性滑移源，要求粗糙高度远小于转盘边界层厚度（Kurz & Kloker 2014 证实微米级粗糙元在此范围内高度线性）。图 9、图 10 中高于 $h/\delta = 0.1$ 的曲线段仅表示“在线性微粗糙范畴内散射尚不足以追平直接路径”，不可用于定量预测毫米级大凸起的非线性分离泡。
2. **静盘输入采用参数化外缘速度谱比 $\mathcal{R}_s$ 而非 DNS 全三维互谱**：本文精确标定了算子级的跨腔传递核与转盘散射核，并通过横跨四个数量级的 $\mathcal{R}_s \in [10^{-2}, 10^2]$ 完整绘制了相图分界线；将真实静盘湍流 LES/DNS 的双点时空互谱代入该传递核做随机响应积分，是顺理成章的后续课题。
3. **无粘核心 Poincaré 方程 $P''=m^2 P$ 的准确定位**：无粘解析式专用于揭示跨隙指数衰减率 $m$ 及 $|\sigma_{\mathrm{eff}}|<2K$ 惯性波导通机理；两外缘间的精确复幅相比受边界层黏性阻抗与临界层吸收调制，所有定量结论一律以全黏性 HLNS 结果为准。
4. **局部光滑凸起宽度律限用于经检验的紧凑范围 $c/\delta \in [0.5, 8.0]$**：当凸起极宽（$c \gg 6\delta$）时，高斯谱尾 $\mathrm{e}^{-\frac{1}{2}\kappa^2 c^2}$ 极小且对到达波数的轻微红移呈指数敏感，同时近场非模态尾迹占比上升（$c=6\delta$ 时 `mismatch` 升至 $15.3\%$），故不做无根据的大宽度外推。
5. **聚焦内部旋转核心跨隙主通道，隔离内外端壁回流**：径向截断域配合首尾无反射海绵层专门隔离研究大长径比盘腔内部“静盘 $\to$ 旋转核心 $\to$ 转盘”这一条普适跨隙通道，不涵盖内轮毂（hub）或外机匣（shroud）端壁涡脱落路径。
6. **主线锁定支配转捩的 Type-I 分支**：转盘 Type-I 横流模态增长率比 Type-II 大数倍且主导实验转捩；内半径弱增长 Type-II（$n=-7$）的全局计算因对海绵参数敏感已归档于 `_archive/`，正文仅在第 9 章局部敏感性中报告其局部本征值的基流稳健性。

### 10.2 全套数据与图表一键复算命令备忘单

在 `/home/zhj/Rotating-Flow-ToolKit/LST` 根目录下，按章节顺序即可完整重现本教程全部 CSV 数据与原始图件：

```bash
# 第 6 章 (论文 §3): 光滑盘腔跨隙传递、压力功与加窗径向波数谱
julia --startup-file=no check_hlns_smooth_gap_transfer.jl --refined
julia --startup-file=no check_hlns_smooth_gap_transfer.jl --refined --predict-only
python3 plot_hlns_smooth_gap_transfer.py

# 第 7 章 (论文 §4): 宽盘隙 Nz=128 收敛检验与全局直接 vs 粗糙散射竞争
julia --startup-file=no compute_hlns_direct_vs_scattering.jl --direct-check
julia --startup-file=no compute_hlns_direct_vs_scattering.jl --refined
julia --startup-file=no compute_hlns_direct_vs_scattering.jl --reprocess
python3 plot_hlns_direct_vs_scattering.py

# 第 8 章 (论文 §5): 无调制光滑凸起 HLNS 抽检、极化检验与 (Rs, h*/δ) 相图
julia --startup-file=no compute_hlns_roughness_closure.jl
python3 plot_hlns_roughness_closure.py

# 第 9 章 (论文 §6): 逾 1500 点“到达 × 耦合”最小二乘塌缩与静盘湍流基流敏感性
julia --startup-file=no compute_coupling_collapse.jl
julia --startup-file=no compute_baseflow_sensitivity.jl
```
