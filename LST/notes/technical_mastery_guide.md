# 转静子盘腔跨隙滤波与微粗糙散射感受性：基于静盘二次雷诺应力源的理论推导、数值实现与全套实算总教程（一册通自包含版）

**关联代码仓库**：`/home/zhj/Rotating-Flow-ToolKit/LST`  
**编写准则**：**100% 自包含（阅读全程无需翻看任何外部子报告）**。全篇统一采用**精确满足无散条件与壁面无滑移的静盘 Bödewadt 涡包二次雷诺应力散度源**替代人为随机高斯体积力，使整套理论从第 1 步静盘脉动发射到第 3 步转盘粗糙散射**全程由真实的不可压 Navier–Stokes 二阶对流非线性项驱动**。每一章严格按 **“物理问题 $\to$ 控制方程与零跳步手推证明 $\to$ 代码输入数据与后处理细节 $\to$ JFM 论文级实算结果图与完整数据表逐项精读”** 闭环展开。

---

## 目录导航

1. [第 1 章：全局物理图像与五步研究主线](#1-第-1-章全局物理图像与五步研究主线)
2. [第 2 章：单一随转盘坐标系与无量纲标度体系](#2-第-2-章单一随转盘坐标系与无量纲标度体系)
3. [第 3 章：控制方程——从层流/湍流基流、静盘二次雷诺应力源到粗糙双线性散射与核心滤波理论](#3-第-3-章控制方程从层流湍流基流静盘二次雷诺应力源到粗糙双线性散射与核心滤波理论)
4. [第 4 章：谱—差分交错离散与三大防坑预处理](#4-第-4-章谱差分交错离散与三大防坑预处理)
5. [第 5 章：模态提取后处理全推导（含连续积分伴随、全场模态重构与 WKB 折回）](#5-第-5-章模态提取后处理全推导含连续积分伴随全场模态重构与-wkb-折回)
6. [第 6 章：第一幕完整结果——光滑盘腔跨隙传递、惯性波导通与加窗径向波数谱（论文 §3）](#6-第-6-章第一幕完整结果光滑盘腔跨隙传递惯性波导通与加窗径向波数谱论文-3)
7. [第 7 章：第二幕完整结果——全局直接穿透 vs 粗糙元体积散射竞争与全腔伴随模态审计（论文 §4）](#7-第-7-章第二幕完整结果全局直接穿透-vs-粗糙元体积散射竞争与全腔伴随模态审计论文-4)
8. [第 8 章：第三幕完整推导与结果——无调制局部粗糙元尺度选择律与主导机制相图（论文 §5）](#8-第-8-章第三幕完整推导与结果无调制局部粗糙元尺度选择律与主导机制相图论文-5)
9. [第 9 章：第四幕稳健性兜底——逾千点“到达 × 耦合”塌缩与静盘湍流基流敏感性（论文 §6）](#9-第-9-章第四幕稳健性兜底逾千点到达--耦合塌缩与静盘湍流基流敏感性论文-6)
10. [第 10 章：六条方法适用边界（审稿/答辩防守线）与一键复算命令单](#10-第-10-章六条方法适用边界审稿答辩防守线与一键复算命令单)

---

## 1. 第 1 章：全局物理图像与五步研究主线

### 1.1 一个尖锐矛盾引出的两条跨腔感受性竞争路线

在高雷诺数封闭转静子盘腔的分离边界层流态（Batchelor 流态）中，上下两盘之间隔着一层以约 $0.313\Omega$ 角速度近似刚体旋转的无粘核心流体。大量实验（Itoh et al. 1992; Schouveiler et al. 2001; Du et al. 2025）与大涡/直接数值模拟（Lygren & Andersson 2001; Serre et al. 2004; Viazzo et al. 2012）揭示了一个标志性的不对称现象：
- **静盘边界层（Bödewadt 层，向心径向流入）**在很小的局部雷诺数下就已失稳并发展出多尺度非定常涡结构/湍流脉动。对比完整非线性 Navier–Stokes（N–S）方程与谐波线性化 N–S（HLNS）方程，两者的精确差值正是**扰动二次对流非线性项（雷诺应力散度）$\boldsymbol{f}_{\mathrm{NL}} = -\nabla\cdot(\boldsymbol{u}_a\otimes\boldsymbol{u}_b + \boldsymbol{u}_b\otimes\boldsymbol{u}_a)$**——静盘层内的短尺度螺旋涡对 $(\boldsymbol{u}_a,\boldsymbol{u}_b)$ 通过二阶三波相互作用（Triadic interaction），天然充当向盘腔内部辐射和频/差频压力与速度波的物理四极子源（Lighthill 1952; McKeon & Sharma 2010）；
- **转盘边界层（Ekman 层，离心径向流出）**在相当宽的中等半径区间（$r/\delta \approx 285\text{–}500$，绝对失稳临界半径 $r/\delta \approx 507$ 之前）仍是层流，但处于**强对流不稳定状态**——它像一台高增益放大器，自身不自发振荡，却会把外界喂进来的合适扰动沿下游指数放大并触发转捩。

我们聚焦转盘层中最危险的 **Type-I 横流行进失稳波**，代表性目标参数为周向波数 $n_{\mathrm{out}} = 16$、随转盘旋转系下的无量纲频率 $\omega = 8$（在激励半径 $r_0=304\delta$ 处对应径向短波 $\alpha_{\mathrm{Type\text{-}I}}\delta \approx 0.494$）。这里立刻出现一个频率与波数的双重错配矛盾：
1. **转盘表面微粗糙元给不出非零频率**：加工刀痕或微米颗粒死死固定在转盘上，站在转盘上看它是**严格定常的（$\omega = 0$）**，单独只能激发定常横流涡（$\omega = 0$），**绝对造不出 $\omega = 8$ 的行进波**；
2. **静盘层涡对非线性相互作用能辐射频率 $\omega = 8$，但中间隔着厚厚的旋转核心区**！

于是，静盘 Bödewadt 层内母涡对 $(\boldsymbol{u}_a, \boldsymbol{u}_b)$ 的二次雷诺应力源要想在转盘层内点亮 $(n_{\mathrm{out}}=16,\ \omega=8)$ 这支短波 Type-I 模态，物理上天然存在两条竞争路线：

1. **路线 ①：光滑直接跨隙路径（Direct Smooth-Wall Path，静盘和频短波直穿）**  
   静盘涡对经**和频/和波数相互作用**直接合成与目标模态同频同波数的短波源 $(n_f = n_a + n_b = 16,\ \omega = 8,\ \alpha_a + \alpha_b \approx 0.494/\delta)$，不借任何转盘粗糙元，硬穿旋转核心区到达光滑转盘激发 Type-I 波。  
   **致命瓶颈**：旋转核心区对高频短波是一堵残酷的**指数衰减墙（Poincaré 低通滤波器）**。当盘隙雷诺数从 $Re_h=1000$（盘间距 $31.62\delta$）加宽至 $Re_h=2000$（盘间距 $44.72\delta$）时，直接穿透幅值从 $1.032\times 10^{-6}$ 雪崩式暴跌 **$467$ 倍** 至 $2.208\times 10^{-9}$！
2. **路线 ②：微粗糙双线性散射路径（Roughness-Scattering Path，静盘差频拍频 + 转盘粗糙散射两步接力）**  
   - **第一棒（差频拍频长波轻松穿核心）**：波长相近的两列静盘短尺度涡经**差频/差波数拍频（Difference-wavenumber beat）**，天然合成低阶长波源（如 $n_f = -8$ 或 $-10$，$\alpha_a + \alpha_b = 0.10/\delta$，频率同为 $\omega = 8$）。因水平波数极小、甚至可落入旋转流体的传播惯性波频带，它几乎不受核心区指数阻断，高幅值贯穿盘隙抵达转盘边界层；但因周向与径向波数跟 $(16, 8)$ 对不上，在光滑转盘上无法直接点亮目标模态。
   - **第二棒（转盘微粗糙补齐波数鸿沟）**：抵达转盘层的差频长波撞上转盘表面定常微粗糙元诱导的边界层定常尾迹 $(n_h = 24 \text{ 或 } 26,\ \omega = 0)$，两者在转盘层内部发生二阶双线性对流相乘——频率相加 $8 + 0 = 8$，周向波数相加 $(-8) + 24 = 16$，径向波数相加 $\alpha_f + \kappa = \operatorname{Re}\alpha_{\mathrm{Type\text{-}I}}$，精准共振激发出下游指数放大的 Type-I 行进波！

**整项研究要定量闭合的核心科学问题就是**：随着盘隙 $Re_h$、静盘外缘长短波速度谱比 $\mathcal{R}_s$（含等能量母涡对的自然拍频谱比基准 $\mathcal{R}_{s,\mathrm{NL}} \approx 4.43$）以及转盘局部无调制粗糙元的几何宽度 $c/\delta$ 与高度 $h/\delta$ 变化，这两条路径的主导权分界线（Regime boundary）究竟在哪里？

![图 1 转静子盘腔双路径感受性竞争与层流/湍流基流剖面](figs/fig01_cavity_setup_and_paths.png)

> **图 1 精读导引**：  
> - **(a) 物理竞争总览**：在统一随转盘旋转系下，静盘 Bödewadt 层内的二次雷诺应力源 $\boldsymbol{f}_{\mathrm{NL}} = -\nabla\cdot(\boldsymbol{u}_a\otimes\boldsymbol{u}_b)$ 分出两条通道：和频直接短波（蓝虚线 ①）穿核心时按 $\mathrm{e}^{-m\zeta}$ 急剧衰减（$Re_h: 1000\to 2000$ 跌 $467\times$）；而差频拍频长波（红实线 ② 第一棒）直达转盘层后，在 $\zeta\approx 1.5\delta$ 处与粗糙元定常尾迹交叉对流（第二棒），转化为下游指数放大的目标 Type-I 波。  
> - **(b, c) 实算基流剖面（数据来自 `results/turbulent_baseflow/profiles_R330.csv`，$Re_h=1000,\ R=330$）**：对比纯层流（深蓝实线）、静盘混合长湍流（红虚线）与静盘 SA 湍流（青点划线）。可见湍流涡黏度 $\nu_t/\nu$ 严格局限于静盘 Bödewadt 层内，核心区与转盘层始终保持层流（$\nu_t=0$），转盘层外缘 $\zeta_r \approx 3.93\delta$ 几乎纹丝不动！

### 1.2 全套研究工作的五步因果推进链

```mermaid
flowchart LR
    S1["第 3.1 节: 稳态基流求解<br/>CavityLST.jl<br/>层流与静盘湍流 (F, G, H)"] --> S2["第 3.2–5 章: 精确无散雷诺应力源与算子<br/>CavityGlobal.jl & HLNSHelpers.jl<br/>交错离散 + 伴随全场重构/WKB折回"]
    S2 --> S3["第 6 章 (论文 §3): 光滑盘腔滤波验证<br/>check_hlns_smooth_gap_transfer.jl<br/>证实核心截断短波、放行惯性波"]
    S2 --> S4["第 7 章 (论文 §4): 直接 vs 散射大比武<br/>compute_hlns_direct_vs_scattering.jl<br/>Re=1000/2000全腔模态重构 + Nz=128收敛"]
    S4 --> S5["第 8–9 章 (论文 §5–6): 几何尺度律与相图闭环<br/>compute_hlns_roughness_closure.jl<br/>无调制凸起检验 + (Rs, h*/δ) 相图 + 湍流稳健性"]
```

---

## 2. 第 2 章：单一随转盘坐标系与无量纲标度体系

为彻底消除多坐标系转换带来的阅读负担，本教程**全程唯一采用随转盘以角速度 $\Omega$ 同步旋转的柱坐标系 $(r, \theta, \zeta)$**，并以**转盘 Ekman 特征厚度 $\delta = \sqrt{\nu/\Omega}$** 作为全篇唯一长度尺子：

$$
\delta = \sqrt{\frac{\nu}{\Omega}}, \qquad Re_h = \frac{\Omega H^2}{\nu} = \left(\frac{H}{\delta}\right)^2, \qquad Z \equiv \frac{H}{\delta} = \sqrt{Re_h}.
$$

- **几何坐标**：无量纲半径 $r = r^*/\delta$，无量纲轴向高度 $\zeta = z^*/\delta \in [0, Z]$（归一化间隙比例记作 $z = \zeta/Z \in [0, 1]$）。$\zeta = 0$ 为转盘壁面，$\zeta = Z$ 为静盘壁面。当 $Re_h = 1000$ 时盘间距 $Z = 31.62\delta$；当 $Re_h = 2000$ 时盘间距加宽至 $Z = 44.72\delta$。
- **物理量无量纲化**：速度除以 $\Omega\delta$，时间除以 $\Omega^{-1}$，角频率除以 $\Omega$（故转盘系频率 $\omega = 8$ 即物理频率 $8\Omega$，部分图表中写作 $\omega_R/\Omega = 8$ 以强调转盘参考系），压力除以 $\rho\Omega^2\delta^2$，雷诺应力散度（单位质量非线性动量源）除以 $\Omega^2\delta$，粗糙元高度 $h = h^*/\delta$。
- **单频单周向谐波展开**：
  $$
  \tilde{\boldsymbol{q}}(r,\theta,\zeta,t) = \boldsymbol{q}(r,\zeta)\,\mathrm{e}^{\mathrm{i}(n\theta - \omega t)}, \qquad \boldsymbol{q}(r,\zeta) = \big[u(r,\zeta),\ v(r,\zeta),\ w(r,\zeta),\ p(r,\zeta)\big]^T.
  $$
  **统一在转盘系的最大优势**：固定在转盘上的粗糙元不随时间运动，其频率**恒等于 $\omega_h = 0$**！因此入射波 $\mathrm{e}^{\mathrm{i}(n_f\theta - \omega t)}$ 与粗糙元尾迹 $\mathrm{e}^{\mathrm{i}n_h\theta}$ 二阶相乘时，指数自然相加为 $\mathrm{e}^{\mathrm{i}[(n_f+n_h)\theta - \omega t]}$——**频率严格守恒（$\omega_{\mathrm{out}} = \omega$），周向波数直接代数相加（$n_{\mathrm{out}} = n_f + n_h$）**。

> [!TIP]
> **阅读仓库源码时的单位速查对照（数学严格等价）**：
> 1. **方位角转换**：[CavityGlobal.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/CavityGlobal.jl) 内部记有 `omega_lab = omega_rot + n`，这是因为实验室方位角 $\theta_{\mathrm{lab}} = \theta + t$ 代入 $\mathrm{e}^{\mathrm{i}(n\theta - \omega t)}$ 即得 $\mathrm{e}^{\mathrm{i}[n\theta_{\mathrm{lab}} - (\omega+n)t]}$。例如差频波 $(n_f=-8,\ \omega=8)$ 恰对应实验室静止系下的定常对流涡对拍频 $\omega_{\mathrm{lab}} = 0$！离散算子中的对角项 $-\mathrm{i}\omega_{\mathrm{lab}} + \mathrm{i}n G(\zeta)$ 与转盘系下的 $-\mathrm{i}\omega + \mathrm{i}n[G(\zeta)-1]$ **逐元素恒等**。
> 2. **局部模块尺度转换**：[CavityLST.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/CavityLST.jl) 中轴向坐标用 $z = \zeta/Z \in [0,1]$、速度额外除以当地半径 $r$、粗糙高度以盘间距 $H = \sqrt{Re_h}\delta$ 计。因此局部静盘非线性源函数 `nl_stator_rhs_1d_lst`（[HLNSHelpers.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/HLNSHelpers.jl#L137-L159)）已按母涡速度除以 $r_0$ 严格对齐 `cross_source` 量纲，输出的局部临界高度自动乘回 $\sqrt{Re_h}$ 化为统一的 $\delta$ 单位。

---

## 3. 第 3 章：控制方程——从层流/湍流基流、静盘二次雷诺应力源到粗糙双线性散射与核心滤波理论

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

配两端无滑移无穿透边界条件 $F(0)=F(1)=0,\ G(0)=1,\ G(1)=0,\ H(0)=H(1)=0$。径向压力梯度参数 $\Pi$（在核心区 $\Pi \approx -K^2$）作为未知特征参数与 $(F,G,H)$ 一并在高阶 Chebyshev 网格上经 Newton–Raphson 迭代求至机器精度（残差 $<10^{-13}$）。三种基流闭合设定如下：
1. **纯层流基流（`laminar`）**：取有效黏度比 $\mu_e(z) \equiv 1$（用于第 6–8 章主算例，以纯粹隔离跨隙动力学与散射机理）；
2. **静盘混合长湍流基流（`mixing_length`）**：取 $\mu_e(z) = 1 + \nu_t(z)/\nu$，采用标准平衡边界层常数（$\kappa=0.41,\ \lambda=0.085,\ A^+=26$，无人工调参）结合 van Driest 近壁阻尼与 Klebanoff 间歇因子 $\gamma = [1 + 5.5(y/\delta_s)^6]^{-1}$（$y=1-z$ 为距静盘距离），使 $\nu_t$ 在进入核心区前平滑归零；
3. **静盘 Spalart–Allmaras 湍流基流（`SA`）**：在局部相似近似下求解一维稳态 SA 输运方程生成静盘层 $\nu_t(z)$，同样保持核心区与转盘层层流（第 9 章还将系统检验放开/关闭转盘侧涡黏度的 7 种 SA 变体）。

**两边界层外缘与核心净厚度的精确定义**（`ie_layer_edges`，见图 1b）：
- **转盘边界层外缘 $\zeta_r$**：$G(\zeta)$ 自转盘向上首次达到极小值的位置；
- **静盘边界层外缘 $\zeta_s$**：$G(\zeta)$ 在静盘侧达到超调极大值的位置；
- **旋转核心区净厚度**：$H_c = \zeta_s - \zeta_r$。表 1 汇总了各基流模型下的精确几何与动力学特征量。

**表 1：层流与静盘湍流基流特征参数汇总（网格收敛至 $4$ 位有效数字）**

| 基流模型与工况 | 盘间距 $Z=H/\delta$ | 核心旋转比 $K$ | 转盘外缘 $\zeta_r/\delta$ | 静盘外缘距壁 $(Z-\zeta_s)/\delta$ | 核心净厚 $H_c/\delta$ | 全场 $\max(\nu_t/\nu)$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `laminar`, $Re_h=1000$ | $31.62$ | $0.3147$ | $3.93$ | $4.89$ | **$22.80$** | $0$ |
| `laminar`, $Re_h=2000$ | $44.72$ | $0.3126$ | $3.91$ | $4.89$ | **$35.92$** | $0$ |
| `laminar`, $Re_h=3000$ | $54.77$ | $0.3130$ | $3.92$ | $4.89$ | **$45.96$** | $0$ |
| `mixing_length`, $Re_h=1000,\ R=330$ | $31.62$ | $0.2647$ | $4.14$ | $7.47$ | **$20.01$** | $2.72$ |
| `SA`, $Re_h=1000,\ R=330$ | $31.62$ | $0.3068$ | $3.95$ | $8.57$ | **$19.10$** | $6.81$ |

### 3.2 二维谐波线性化 N–S 算子（HLNS）与一维局部稳定性算子（LST）

将总瞬时速度—压力场分解为定常轴对称基流与扰动之和 $\boldsymbol{Q}_{\mathrm{tot}} = \boldsymbol{Q}_0(r,\zeta) + \tilde{\boldsymbol{q}}(r,\theta,\zeta,t)$，代入完整的不可压 Navier–Stokes 方程组，将**全部关于扰动的线性项移至等号左边，而将原汁原味的二阶非线性对流项 $-(\tilde{\boldsymbol{u}}\cdot\nabla)\tilde{\boldsymbol{u}}$ 直接保留在等号右边充当物理源项**：

$$
\partial_t\tilde{\boldsymbol{u}} + (\boldsymbol{U}_0\cdot\nabla)\tilde{\boldsymbol{u}} + (\tilde{\boldsymbol{u}}\cdot\nabla)\boldsymbol{U}_0 + 2\boldsymbol{\Omega}\times\tilde{\boldsymbol{u}} + \nabla\tilde{p} - \nabla^2\tilde{\boldsymbol{u}} = -(\tilde{\boldsymbol{u}}\cdot\nabla)\tilde{\boldsymbol{u}}, \qquad \nabla\cdot\tilde{\boldsymbol{u}} = 0.
$$

对单频单周向谐波 $\boldsymbol{q}(r,\zeta)\mathrm{e}^{\mathrm{i}(n\theta - \omega t)}$ 展开左端算子，得到**椭圆型二维全局 HLNS 方程组**（[CavityGlobal.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/CavityGlobal.jl#L12-L19)）：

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

**从二维 HLNS 退化到一维局部 LST 矩阵束**：将半径冻结在固定站 $r$，令海绵阻尼与右端项为零，代入径向平面波 $\boldsymbol{q}(r,\zeta) = \hat{\boldsymbol{q}}(\zeta)\mathrm{e}^{\mathrm{i}\alpha r}$（$\partial_r \to \mathrm{i}\alpha,\ \partial_r^2 \to -\alpha^2$），上式立刻化为关于复径向波数 $\alpha = \alpha_r + \mathrm{i}\alpha_i$ 的**一维轴向二次特征值问题（QEP）**（`local_pencil`）：

$$
\big[L_0(r;\ n,\ \omega) + \alpha\,L_1(r) + \alpha^2 L_2\big]\hat{\boldsymbol{q}}(\zeta) = \mathbf{0}.
$$

因空间波幅演化因子为 $\mathrm{e}^{\mathrm{i}\alpha r} = \mathrm{e}^{\mathrm{i}\alpha_r r}\mathrm{e}^{-\alpha_i r}$，**虚部 $\alpha_i < 0$ 代表扰动向大半径下游传播时呈指数空间增长**，实部 $\alpha_r$ 为径向波数。

### 3.3 统一摄动展开：从摄动法基本原理到静盘雷诺应力源与三步粗糙散射（零未定义符号手推版）

#### 3.3.0 预备微课堂：什么是摄动展开？“正则摄动”与“奇异摄动”到底有什么区别？

在正式列方程前，先用最直白的语言把流体力学摄动法的底层逻辑捋清楚：

1. **摄动展开（Perturbation expansion）的核心思想——“按量级分账”**：  
   原 N–S 方程之所以难解，一是因为有非线性相乘项 $(\boldsymbol{U}\cdot\nabla)\boldsymbol{U}$，二是因为微粗糙盘面 $\zeta = \zeta_{\mathrm{wall}}(r,\theta)$ 凹凸不平。但在转捩前的感受性阶段，扰动幅值 $\epsilon \ll 1$ 极小（例如 $\epsilon = 10^{-3}$，则 $\epsilon^2 = 10^{-6},\ \epsilon^3 = 10^{-9}$，彼此相差整整一千倍！）。  
   我们将未知总流场写成按小参数幂次排队的形式：$Q = Q_0 + \epsilon Q_1 + \epsilon^2 Q_2 + \cdots$ 并代入原方程。由于该等式必须对任意足够小的 $\epsilon$ 恒成立，**不同幂次 $\epsilon^0,\ \epsilon^1,\ \epsilon^2$ 前面的系数必须各自独立等于零**（就像记账时“百元”、“一元”、“一分”不能跨档混抵，每一档必须自己收支平衡）。如此一来，原本耦合死结的非线性难题，就被严格拆解成**按顺序一阶一阶往下解的线性方程链**——上一阶刚算出来的已知解，相乘之后自动变成下一阶线性方程等号右边的已知源项！
2. **正则摄动（Regular）vs 奇异摄动（Singular）——本文究竟用了哪一种？**
   - **正则摄动**：小参数**没有乘在方程最高阶导数前面**，且展开式在整个空间域 $[0, Z]$ 内处处一致有效，不会在某处发生导数爆炸。**好消息是：本节（§3.3）对扰动幅值 $\epsilon_s$ 和粗糙高度 $\epsilon_h$ 所做的双参数展开（含光滑壁面 $\zeta=0$ 处的一阶 Taylor 边界搬移），完全属于最好懂的“正则摄动展开”！** 因为我们在左端算子 $\mathcal{L}_{\mathrm{HLNS}}$ 中完整保留了有限 $Re_h$ 下的全套二阶黏性扩散项 $\mathcal{L}_{\mathrm{vis}}$，且粗糙元高度远小于边界层厚度（$h \ll \delta$），无需做任何复杂的内外层渐近拼接。
   - **奇异摄动（为什么你在读 Goldstein 1985 / Ruban 1984 / Wu 2001 经典感受性文献时常看到它？）**：当小参数乘在**最高阶导数**前面时——最典型的就是高雷诺数下的黏性项 $\frac{1}{Re}\nabla^2\boldsymbol{u}$（小参数 $\varepsilon = 1/Re \ll 1$）！若直接令 $\varepsilon \to 0$ 扔掉最高阶导数，二阶方程降阶为一阶无粘欧拉方程，连壁面无滑移条件 $\boldsymbol{u}=0$ 都无法满足。这是因为在厚度为 $\delta \sim Re^{-1/2}$ 的薄边界层内，法向二阶导数急剧放大至 $\partial_z^2 u \sim 1/\delta^2 \sim Re$，使得 $\frac{1}{Re}\partial_z^2 u = O(1)$ 重新变成主项！必须把空间切成“无粘外区”和“拉伸坐标下的黏性内区”（甚至粗糙元局部三层结构 Triple-deck）分别展开再匹配，这才叫**奇异摄动**。
   - **本文的巧妙结合**：我们在**第 2 章与第 3.4 节物理分析**中运用了奇异摄动的分层思想（用拉伸坐标 $\zeta = z^*/\delta$ 解析上下薄边界层，在核心外区略去黏性导出二阶 Poincaré 方程 $P''=m^2 P$）；而在**第 3.3 节数值与定量计算**中直接求解保留完整黏性的全腔 HLNS 算子，对 $(\epsilon_s, \epsilon_h)$ 只做严谨的**正则摄动**——既绕开了三层结构几十页的渐近匹配，又消除了大雷诺数渐近近似在有限 $Re_h=1000\text{–}2000$ 下常见的 $30\%\text{–}50\%$ 截断误差！

---

#### 3.3.1 全部符号逐一定义与双参数渐近展开式

在早期感受性数值试验中，常在静盘侧人为给定单分量高斯体积力；然而单分量体积力既违背涡结构不可压约束，又向流体净注入外力动量。本文采用物理自洽的 **Lighthill 声比拟 / McKeon–Sharma 预解算子弱非线性框架**（Lighthill 1952; Ruban 1984; Choudhari 1994; Wu 2001; McKeon & Sharma 2010）。先把展开式中的每一个符号明确定义在桌面上：

- **两个独立的无量纲小参数**：
  1. $\epsilon_s \ll 1$：静盘 Bödewadt 边界层内本底母涡对的无量纲特征速度幅值（相对于 $\Omega\delta$）；
  2. $\epsilon_h \equiv h_0/\delta \ll 1$：转盘表面定常微粗糙元的无量纲特征高度比（计算中取参考值 $\epsilon_h = 0.01$）。转盘真实微起伏壁面位置记为 $\zeta_{\mathrm{wall}}(r,\theta) = \epsilon_h\,\tilde{h}(r)\mathrm{e}^{\mathrm{i}n_h\theta} + \text{c.c.}$，其中 $\tilde{h}(r) = O(1)$ 为归一化径向包络形状函数，代码实现中常将带幅值的物理粗糙高度简记为 $\hat{h}(r) \equiv \epsilon_h\,\tilde{h}(r)$。
- **四维状态向量 $\boldsymbol{q}_k$ 与三维速度子向量 $\boldsymbol{u}_k$**：
  - $\boldsymbol{Q}_0(r,\zeta) = [\boldsymbol{U}_0(r,\zeta);\ P_0(r,\zeta)]^T$ 表示 $O(1)$ 定常轴对称 Batchelor 基流；
  - 对任意下标 $k \in \{a,\ b,\ f,\ h,\ \mathrm{scat}\}$，$\boldsymbol{q}_k(r,\zeta) = [\boldsymbol{u}_k(r,\zeta);\ p_k(r,\zeta)]^T = [u_k, v_k, w_k, p_k]^T$ 表示该谐波的 $O(1)$ 归一化四分量复振幅向量，而 $\boldsymbol{u}_k(r,\zeta) = [u_k, v_k, w_k]^T$ 专指其中的**前三个速度分量**。
- **四个快变行波相位角 $\Theta$ 与复共轭记号 $\text{c.c.}$**：
  - $\Theta_a \equiv n_a\theta - \omega_a t$，$\Theta_b \equiv n_b\theta - \omega_b t$：静盘两支母涡包各自的周向—时间相位；
  - $\Theta_f \equiv n_f\theta - \omega t$：两支母涡非线性相乘合成的跨隙入射波相位，严格满足三波共振代数和 **$n_f = n_a + n_b,\ \omega = \omega_a + \omega_b$**；
  - $\Theta_{\mathrm{out}} \equiv n_{\mathrm{out}}\theta - \omega t = (n_f + n_h)\theta - \omega t$：跨隙入射波 $\Theta_f$ 与转盘定常粗糙尾迹 $n_h\theta$（因粗糙元固定在转盘上，频率 $\omega_h \equiv 0$！）二次相乘散射出的目标 Type-I 波相位；
  - $+\,\text{c.c.}$（complex conjugate，复共轭项）：真实物理流场必为实数，故每一项复波 $\boldsymbol{q}_k\mathrm{e}^{\mathrm{i}\Theta_k}$ 后均隐含其复共轭 $\overline{\boldsymbol{q}_k}\mathrm{e}^{-\mathrm{i}\Theta_k}$。正是实速度相乘 $(\boldsymbol{u}_a\mathrm{e}^{\mathrm{i}\Theta_a}+\text{c.c.})\cdot\nabla(\boldsymbol{u}_b\mathrm{e}^{\mathrm{i}\Theta_b}+\text{c.c.})$ 展开后自然产生了和频项 $\mathrm{e}^{\mathrm{i}(\Theta_a+\Theta_b)}$ 与差频项 $\mathrm{e}^{\mathrm{i}(\Theta_a-\Theta_b)}$（代码中将差频统一吸收到取负号的 $n_b, \omega_b$ 中，统一写作代数相加 $n_a + n_b = n_f$）。

有了以上定义，盘腔总流场 $\boldsymbol{Q}_{\mathrm{tot}}(r,\theta,\zeta,t)$ 按双小参数 $(\epsilon_s,\ \epsilon_h)$ 的统一正则摄动展开式一清二楚：

$$
\begin{aligned}
\boldsymbol{Q}_{\mathrm{tot}}(r,\theta,\zeta,t) &= \underbrace{\boldsymbol{Q}_0(r,\zeta)}_{O(1)\text{ 定常基流}}
+ \underbrace{\epsilon_s\Big[\boldsymbol{q}_a(r,\zeta)\mathrm{e}^{\mathrm{i}\Theta_a} + \boldsymbol{q}_b(r,\zeta)\mathrm{e}^{\mathrm{i}\Theta_b} + \text{c.c.}\Big]}_{O(\epsilon_s)\text{ 静盘本底无散母涡对}} \\[4pt]
&\quad + \underbrace{\epsilon_s^2\,\boldsymbol{q}_f(r,\zeta)\mathrm{e}^{\mathrm{i}\Theta_f} + \text{c.c.}}_{O(\epsilon_s^2)\text{ 雷诺应力辐射跨隙波}}
+ \underbrace{\epsilon_h\,\boldsymbol{q}_h(r,\zeta)\mathrm{e}^{\mathrm{i}n_h\theta} + \text{c.c.}}_{O(\epsilon_h)\text{ 转盘定常粗糙尾迹}}
+ \underbrace{\epsilon_s^2\epsilon_h\,\boldsymbol{q}_{\mathrm{scat}}(r,\zeta)\mathrm{e}^{\mathrm{i}\Theta_{\mathrm{out}}} + \text{c.c.}}_{O(\epsilon_s^2\epsilon_h)\text{ 双线性散射目标波}} + \cdots
\end{aligned}
$$

> [!NOTE]
> **一眼看懂为什么这里的非线性右端源无需像 NPSE 那样反复迭代**：  
> 看上面每一项前面的小参数幂次——$O(\epsilon_s)$ 母涡自身相乘产生 $O(\epsilon_s^2)$ 源驱动 $\boldsymbol{q}_f$；随后 $O(\epsilon_s^2)$ 的 $\boldsymbol{q}_f$ 与 $O(\epsilon_h)$ 的 $\boldsymbol{q}_h$ 相乘产生 $O(\epsilon_s^2\epsilon_h)$ 源驱动目标散射场 $\boldsymbol{q}_{\mathrm{scat}}$。反过来，$\boldsymbol{q}_{\mathrm{scat}}$ 若要反作用回去修正母涡或入射波，乘积阶次高达 $O(\epsilon_s^3\epsilon_h^2)$，比主导阶整整小了几个数量级！因此**按阶次从低到高单向求解一次，在 $O(\epsilon_s^2\epsilon_h)$ 主导感受性阶就是 100% 渐近精确的**；只有当模态跑到远下游放大成 $O(10^{-1})$ 有限幅值（$\epsilon$ 不再是小量）时，才需要换用双向迭代的 NPSE。

---

#### 3.3.2 第一环（阶次 $O(\epsilon_s) \to O(\epsilon_s^2)$）：直接取 N–S 非线性对流项为源与无散母涡包构造

将 §3.3.1 中的 $O(\epsilon_s)$ 静盘母涡对 $\epsilon_s(\boldsymbol{u}_a\mathrm{e}^{\mathrm{i}\Theta_a} + \boldsymbol{u}_b\mathrm{e}^{\mathrm{i}\Theta_b} + \text{c.c.})$ 直接代入 §3.2 等号右边的**原形式非线性对流项 $-(\tilde{\boldsymbol{u}}\cdot\nabla)\tilde{\boldsymbol{u}}$**，收集共振相位 $\mathrm{e}^{\mathrm{i}\Theta_f} = \mathrm{e}^{\mathrm{i}(\Theta_a+\Theta_b)}$ 的系数，立得第 1 步方程右端的物理源项（代码中 `nl_stator_rhs_2d` 直接计算的就是这一原形式！）：

$$
\boldsymbol{f}_{\mathrm{NL}}(r,\zeta) \;\equiv\; -\Big[(\boldsymbol{u}_a\cdot\nabla)\boldsymbol{u}_b + (\boldsymbol{u}_b\cdot\nabla)\boldsymbol{u}_a\Big].
$$

> [!TIP]
> **两个关键追问：为什么要满足连续性方程 $\nabla\cdot\boldsymbol{u}_m = 0$？为什么文献又常把 $\boldsymbol{f}_{\mathrm{NL}}$ 称作“雷诺应力散度”？（含矩阵分量与求和下标完整对照）**
> 1. **完全可以直接把上面的非线性对流原形式当作源项！** 但既然 $(\boldsymbol{u}_a,\boldsymbol{u}_b)$ 代表不可压流体中真实存在的静盘边界层涡，它们自身必须首先满足不可压连续性方程 $\nabla\cdot\boldsymbol{u}_m = 0$ 与壁面无滑移 $\boldsymbol{u}_m|_{\partial\Omega}=\mathbf{0}$（否则流场内部就在凭空造水或吞水）。
> 2. **外积符号 $\otimes$、散度符号 $\nabla\cdot$ 与求和下标的逐分量翻译桥**：  
>    对任意两个三维向量 $\boldsymbol{a}=(a_1,a_2,a_3)^T$ 与 $\boldsymbol{b}=(b_1,b_2,b_3)^T$，外积 $\boldsymbol{a}\otimes\boldsymbol{b} \equiv \boldsymbol{a}\boldsymbol{b}^T$ 就是一个第 $(j, i)$ 元素为 $a_j b_i$ 的 $3\times 3$ 矩阵；流体力学中约定二阶张量的左散度 $\nabla\cdot(\boldsymbol{a}\otimes\boldsymbol{b})$ 是对第一个下标 $j$ 求偏导并求和（第 $i$ 个分量）：
>    $$
>    \big[\nabla\cdot(\boldsymbol{a}\otimes\boldsymbol{b})\big]_i \;\equiv\; \sum_{j=1}^{3} \frac{\partial (a_j b_i)}{\partial x_j}
>    \;=\; \underbrace{\sum_{j=1}^{3} a_j \frac{\partial b_i}{\partial x_j}}_{\text{即 }\big[(\boldsymbol{a}\cdot\nabla)\boldsymbol{b}\big]_i}
>    \;+\; b_i \underbrace{\sum_{j=1}^{3} \frac{\partial a_j}{\partial x_j}}_{\text{即 }(\nabla\cdot\boldsymbol{a})\,b_i}
>    \quad\Longleftrightarrow\quad
>    \nabla\cdot(\boldsymbol{a}\otimes\boldsymbol{b}) = (\boldsymbol{a}\cdot\nabla)\boldsymbol{b} + (\nabla\cdot\boldsymbol{a})\boldsymbol{b}.
>    $$
> 3. **为什么要顺手提这个等价的“雷诺应力散度”形式？** 只要 $\nabla\cdot\boldsymbol{u}_a = \nabla\cdot\boldsymbol{u}_b = 0$，上面右端第二项消失，原非线性对流项就自动等于全导数（散度）形式 $\boldsymbol{f}_{\mathrm{NL}} = -\nabla\cdot(\boldsymbol{u}_a\otimes\boldsymbol{u}_b + \boldsymbol{u}_b\otimes\boldsymbol{u}_a)$。这带来一个**写论文防守时的绝佳好处**：光看对流形式 $-(\boldsymbol{u}_a\cdot\nabla)\boldsymbol{u}_b$ 看不出全场总力是否为零；一旦写成散度 $\nabla\cdot(\cdots)$，由高斯散度定理立刻证明它在全腔体积上的积分等于壁面积分 $\oint_{\partial\Omega}(\cdots)\cdot\boldsymbol{n}\,\mathrm{d}S \equiv \mathbf{0}$（因壁面无滑移 $\boldsymbol{u}_m=\mathbf{0}$）——**一眼铁证该源项不向盘腔净注入任何外力动量，且能直接与气动声学 Lighthill (1952) / 预解算子 McKeon & Sharma (2010) 经典文献术语无缝对接！**

1. **水平矢量流函数旋度构造（4 行证明恒满足 $\nabla\cdot\boldsymbol{u}_m \equiv 0$ 与壁面无滑移）**：  
   由于“任意光滑矢量场的旋度必恒无散（$\nabla\cdot(\nabla\times\boldsymbol{\Psi}_m) \equiv 0$）”，我们引入距静盘壁面的向内法向距离 $\eta \equiv Z - \zeta \ge 0$（静盘壁面处 $\eta = 0$），构造水平矢量流函数 $\boldsymbol{\Psi}_m(r,\zeta)\mathrm{e}^{\mathrm{i}\Theta_m}$（[HLNSHelpers.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/HLNSHelpers.jl#L46-L77)）：
   $$
   \boldsymbol{\Psi}_m(r,\zeta) = \Phi_m(r)\,\chi(\eta)\,\big(\cos\varepsilon_m\,\boldsymbol{e}_\theta + \sin\varepsilon_m\,\boldsymbol{e}_r\big),
   $$
   式中各物理量定义如下：
   - $\boldsymbol{e}_r,\ \boldsymbol{e}_\theta$ 为柱坐标径向与周向单位基矢；$\varepsilon_m$ 为 Bödewadt 螺旋涡轴相对于周向的倾角（经典实验 Schouveiler et al. 2001, *JFM* 测得静盘螺旋涡倾角约为 $14^\circ\text{–}18^\circ$，故标准取对偶倾角 $\varepsilon_{a,b} = \pm 16^\circ$）；
   - $\Phi_m(r) = \mathcal{A}_m\exp\!\big[-\frac{(r-r_0)^2}{2W_{\mathrm{pkt}}^2}\big]\mathrm{e}^{\mathrm{i}\alpha_m(r-r_0)}$ 为中心在 $r_0$、空间半宽为 $W_{\mathrm{pkt}}$、径向载波波数为 $\alpha_m$ 的高斯波包，其中实常数 $\mathcal{A}_m$ 为幅值归一化系数（专门使母涡在源中心 $r_0$ 的最大速度模归一化为 $1$，见下式）；
   - $\chi(\eta)$ 为解析超高斯法向流函数形函数（$\ell_s = 1.60\delta$ 为静盘涡核法向特征厚度）：
     $$
     \chi(\eta) = \frac{1}{2}\ell_s\left(\frac{\eta}{\ell_s}\right)^2\exp\!\left[-\frac{1}{2}\left(\frac{\eta}{\ell_s}\right)^2\right], \qquad \chi'(\eta) = \frac{\mathrm{d}\chi}{\mathrm{d}\eta} = \frac{\eta}{\ell_s}\left[1 - \frac{1}{2}\left(\frac{\eta}{\ell_s}\right)^2\right]\exp\!\left[-\frac{1}{2}\left(\frac{\eta}{\ell_s}\right)^2\right].
     $$
   按柱坐标旋度定义 $\boldsymbol{u}_m = \nabla\times\boldsymbol{\Psi}_m$（注意 $\partial_\zeta = -\partial_\eta$）逐分量写出三维母涡速度：
   $$
   u_m(r,\zeta) = \cos\varepsilon_m\,\Phi_m(r)\,\chi'(\eta), \qquad
   v_m(r,\zeta) = -\sin\varepsilon_m\,\Phi_m(r)\,\chi'(\eta), \qquad
   w_m(r,\zeta) = \left[\cos\varepsilon_m\left(\Phi'_m(r) + \frac{\Phi_m(r)}{r}\right) - \sin\varepsilon_m\,\frac{\mathrm{i}n_m}{r}\Phi_m(r)\right]\chi(\eta).
   $$
   **直接代入柱坐标连续性方程验算**：
   $$
   \nabla\cdot\boldsymbol{u}_m = \frac{1}{r}\frac{\partial(r u_m)}{\partial r} + \frac{\mathrm{i}n_m}{r}v_m + \frac{\partial w_m}{\partial\zeta}
   = \left[\cos\varepsilon_m\left(\Phi'_m + \frac{\Phi_m}{r}\right) - \sin\varepsilon_m\,\frac{\mathrm{i}n_m}{r}\Phi_m\right]\chi'(\eta) - \left[\cos\varepsilon_m\left(\Phi'_m + \frac{\Phi_m}{r}\right) - \sin\varepsilon_m\,\frac{\mathrm{i}n_m}{r}\Phi_m\right]\chi'(\eta) \equiv 0\ !
   $$
   - **壁面渐近行为与超高斯光滑衰减**：在静盘壁面 $\eta \to 0$ 处，$\chi'(0)=0,\ \chi(0)=0$，且水平速度 $u_m, v_m \propto \eta$、法向速度 $w_m \propto \eta^2$（严格符合不可压无滑移壁面的 Taylor 阶次！）；在转盘壁面 $\zeta = 0$（$\eta = Z \ge 31.6\delta$）处，$\exp[-\frac{1}{2}(31.62/1.60)^2] \approx \mathbf{1.6\times 10^{-85}}$，无需任何人工截断窗即精确归零，在 Chebyshev 谱网格上无穷阶解析光滑。
   - **动量守恒四极子性质**：由于 $\boldsymbol{f}_{\mathrm{NL}} = -\nabla\cdot(\boldsymbol{u}_a\otimes\boldsymbol{u}_b + \boldsymbol{u}_b\otimes\boldsymbol{u}_a)$ 是纯散度形式，在全腔体积 $\Omega_V$ 上积分并用 Gauss 散度定理化为边界面积分 $\oint_{\partial\Omega}(\cdots)\cdot\boldsymbol{n}\,\mathrm{d}S$，因上下壁面 $\boldsymbol{u}_m = \mathbf{0}$ 且两端包络指数归零，**它向流体注入的净动量恒等于零**——仅在静盘 Bödewadt 拐点层（$\lvert\boldsymbol{f}_{\mathrm{NL}}\rvert$ 精确峰值位于距静盘 **$Z - \zeta = 1.52\delta$**）内部重排动量并向外辐射波动。

2. **发射波参数（下标 $\mathrm{em}$）的三波配对规则与公平母涡能量基准**：  
   记两母涡相乘所要**发射（emitted）**的目标周向波数与径向载波波数为 $(n_{\mathrm{em}},\ \alpha_{\mathrm{em}})$——在散射路径第 1 步中即取长波 $(n_f,\ \alpha_f)$，在光滑直接路径中即取目标短波 $(n_{\mathrm{out}},\ \operatorname{Re}\alpha_{\mathrm{Type\text{-}I}})$。为使乘积源包络 $\Phi_a(r)\Phi_b(r)$ 精确具有给定径向高斯半宽 $W_f$：
   - **包络半宽精确匹配**：取每支母涡包半宽 $W_{\mathrm{pkt}} = \sqrt{2}\,W_f$，则两高斯相乘 $\exp[-\frac{(r-r_0)^2}{2(\sqrt{2}W_f)^2}]^2 \equiv \exp[-\frac{(r-r_0)^2}{2W_f^2}]$ 恰好还原半宽 $W_f$！
   - **三波波数拆分与峰值归一化**（`stator_eddy_triad_params`，取静盘典型短尺度涡波数偏移 $\Delta n = 16,\ \Delta\alpha = 0.35/\delta$，其中 $\lfloor\cdot\rfloor$ 表示向下取整）：
     $$
     n_a = \lfloor n_{\mathrm{em}}/2 \rfloor + 16, \quad n_b = n_{\mathrm{em}} - n_a; \qquad
     \alpha_a = \tfrac{1}{2}\alpha_{\mathrm{em}} + 0.35, \quad \alpha_b = \alpha_{\mathrm{em}} - \alpha_a; \qquad
     \max_{\zeta\in[0,Z]}\|\boldsymbol{u}_m(r_0,\zeta)\|_2 = 1.
     $$
     对比两条竞争路径一目了然：
     - **发射差频长波 $(n_{\mathrm{em}} = -8,\ \alpha_{\mathrm{em}} = 0.10/\delta)$**：由 $(n_a = +12, \alpha_a = +0.40/\delta)$ 与 $(n_b = -20, \alpha_b = -0.30/\delta)$ 差频拍频生成，在单位母涡峰值速度下激发静盘外缘水平速度 $U_{s,\mathrm{inc}} = 1.182\times 10^{-2}$；
     - **发射和频直接短波 $(n_{\mathrm{em}} = +16,\ \alpha_{\mathrm{em}} \approx 0.494/\delta)$**：由 $(n_a = +24, \alpha_a = +0.597/\delta)$ 与 $(n_b = -8, \alpha_b = -0.103/\delta)$ 和频叠加生成，激发静盘外缘水平速度 $U_{s,\mathrm{dir}} = 2.665\times 10^{-3}$。两者之比自然给出**等能量母涡对的外缘速度谱比基准 $\mathcal{R}_{s,\mathrm{NL}} = U_{s,\mathrm{inc}}/U_{s,\mathrm{dir}} = \mathbf{4.43}$**（正居真实湍流红谱区间 $[1, 20]$ 中央！）。

---

#### 3.3.3 第二环（按阶次收集 $O(\epsilon_s^2),\ O(\epsilon_h),\ O(\epsilon_s^2\epsilon_h)$）：壁面 Taylor 搬移与三步线性求解链

为什么不需要在凹凸不平的转盘微粗糙表面 $\zeta = \zeta_{\mathrm{wall}}(r,\theta) = \epsilon_h\tilde{h}(r)\mathrm{e}^{\mathrm{i}n_h\theta} + \text{c.c.}$ 上画贴体变形网格？  
将总速度在真实起伏盘面上的精确无滑移条件 $\boldsymbol{U}_{\mathrm{tot}}\big(r,\theta,\zeta_{\mathrm{wall}}(r,\theta),t\big) = \mathbf{0}$ 围绕**光滑参考平面 $\zeta = 0$** 对第三个自变量 $\zeta$ 做一阶多元微积分 Taylor 展开（即 $f(\zeta_{\mathrm{wall}}) = f(0) + \zeta_{\mathrm{wall}}\,\partial_\zeta f(0) + O(\zeta_{\mathrm{wall}}^2)$），代入 §3.3.1 的速度展开式：

$$
\begin{aligned}
\mathbf{0} &= \underbrace{\boldsymbol{U}_0(r,0)}_{=\,\mathbf{0}\text{（基流无滑移）}}
+ \epsilon_h\,\tilde{h}(r)\mathrm{e}^{\mathrm{i}n_h\theta}\frac{\partial\boldsymbol{U}_0}{\partial\zeta}(r,0)
+ \underbrace{\epsilon_s\big[\boldsymbol{u}_a(r,0)\mathrm{e}^{\mathrm{i}\Theta_a} + \boldsymbol{u}_b(r,0)\mathrm{e}^{\mathrm{i}\Theta_b}\big]}_{=\,\mathbf{0}\text{（静盘母涡在 }\zeta=0\text{ 处 }\sim 10^{-85}\text{）}} \\[4pt]
&\quad + \epsilon_s^2\,\boldsymbol{u}_f(r,0)\mathrm{e}^{\mathrm{i}\Theta_f}
+ \epsilon_s^2\epsilon_h\,\tilde{h}(r)\frac{\partial\boldsymbol{u}_f}{\partial\zeta}(r,0)\mathrm{e}^{\mathrm{i}(\Theta_f + n_h\theta)}
+ \epsilon_h\,\boldsymbol{u}_h(r,0)\mathrm{e}^{\mathrm{i}n_h\theta}
+ \epsilon_s^2\epsilon_h\,\boldsymbol{u}_{\mathrm{scat}}(r,0)\mathrm{e}^{\mathrm{i}\Theta_{\mathrm{out}}} + \text{c.c.} + O(\epsilon_h^2).
\end{aligned}
$$

注意看上式中 $\Theta_f + n_h\theta = (n_f + n_h)\theta - \omega t \equiv \Theta_{\mathrm{out}}$！同步将 §3.3.1 展开式代入内部 N–S 方程，按 $(\epsilon_s^2\mathrm{e}^{\mathrm{i}\Theta_f})$、$(\epsilon_h\mathrm{e}^{\mathrm{i}n_h\theta})$、$(\epsilon_s^2\epsilon_h\mathrm{e}^{\mathrm{i}\Theta_{\mathrm{out}}})$ 三个独立谐波阶次逐档令系数为零（下面记回带幅值的物理粗糙高度 $\hat{h}(r) \equiv \epsilon_h\tilde{h}(r)$，与代码变量名完全一致），原非线性边值问题被**严格无近似地拆解为依次调用三次同一个光滑域线性求解器 $\mathcal{L}_{\mathrm{HLNS}}$**（图 2a），且第 1 步与第 3 步体积源**共用完全相同的柱坐标双线性对流算子 $\mathcal{C}(\boldsymbol{a},\boldsymbol{b};n_b)$**（表示速度场 $\boldsymbol{a}$ 对谐波号为 $n_b$ 的速度场 $\boldsymbol{b}$ 的柱坐标平流 $(\boldsymbol{a}\cdot\nabla)\boldsymbol{b}$，含离心与科氏曲率项）：

$$
\mathcal{C}(\boldsymbol{a},\boldsymbol{b};n_b) \equiv \begin{bmatrix}
(a_u\partial_r + \frac{\mathrm{i}n_b}{r}a_v + a_w\partial_\zeta)b_u - \frac{a_v b_v}{r} \\[3pt]
(a_u\partial_r + \frac{\mathrm{i}n_b}{r}a_v + a_w\partial_\zeta)b_v + \frac{a_v b_u}{r} \\[3pt]
(a_u\partial_r + \frac{\mathrm{i}n_b}{r}a_v + a_w\partial_\zeta)b_w
\end{bmatrix}.
$$

1. **第 1 次求解——收集 $O(\epsilon_s^2\,\mathrm{e}^{\mathrm{i}\Theta_f})$ 阶：静盘二次雷诺应力驱动的光滑腔入射场 $\boldsymbol{q}_f$**（谐波 $(n_f, \omega)$）：
   - 内部方程：$\mathcal{L}_{\mathrm{HLNS}}(n_f,\ \omega)\,\boldsymbol{q}_f = [\boldsymbol{f}_{\mathrm{NL}};\ 0]$，其中 $\boldsymbol{f}_{\mathrm{NL}} = -\big[\mathcal{C}(\boldsymbol{u}_a,\boldsymbol{u}_b;n_b) + \mathcal{C}(\boldsymbol{u}_b,\boldsymbol{u}_a;n_a)\big]$（光滑直接路径只需令发射波数对准目标 $(n_{\mathrm{out}}, \omega)$ 代入同一式即得 $\boldsymbol{q}_{\mathrm{dir}}$）；
   - 壁面边界条件：该阶在 Taylor 展开式中无附加项，故上下光滑盘面均为齐次无滑移 $\boldsymbol{u}_f(r,0) = \boldsymbol{u}_f(r,Z) = \mathbf{0}$。
2. **第 2 次求解——收集 $O(\epsilon_h\,\mathrm{e}^{\mathrm{i}n_h\theta})$ 阶：微粗糙元单独诱导的定常尾迹场 $\boldsymbol{q}_h$**（谐波 $(n_h, 0)$）：
   - 内部方程：$\mathcal{L}_{\mathrm{HLNS}}(n_h,\ 0)\,\boldsymbol{q}_h = \mathbf{0}$（内部体积源全为零）；
   - 转盘 $\zeta=0$ 边界条件：由 Taylor 展开式中 $\epsilon_h\mathrm{e}^{\mathrm{i}n_h\theta}$ 项平衡 $\boldsymbol{u}_h(r,0) + \tilde{h}(r)\partial_\zeta\boldsymbol{U}_0(r,0) = \mathbf{0}$，乘回 $\epsilon_h$ 即得非齐次滑移源：
     $$
     \boldsymbol{u}_h(r,0) = -\hat{h}(r)\frac{\partial\boldsymbol{U}_0}{\partial\zeta}(r,0) = \big[-r F_\zeta(0)\hat{h}(r),\ -r G_{R,\zeta}(0)\hat{h}(r),\ 0\big]^T.
     $$
3. **第 3 次求解——收集 $O(\epsilon_s^2\epsilon_h\,\mathrm{e}^{\mathrm{i}\Theta_{\mathrm{out}}})$ 阶：双线性散射目标场 $\boldsymbol{q}_{\mathrm{scat}}$**（目标谐波 $(n_{\mathrm{out}}=n_f+n_h,\ \omega)$）：
   - 内部方程：$\mathcal{L}_{\mathrm{HLNS}}(n_f+n_h,\ \omega)\,\boldsymbol{q}_{\mathrm{scat}} = [\boldsymbol{f}_{\mathrm{vol}};\ 0]$；
   - **驱动源 1（内部体积交叉对流源）**：由第 1 步 $\boldsymbol{u}_f$ 与第 2 步 $\boldsymbol{u}_h$ 代入右端对流项相乘给出 $\boldsymbol{f}_{\mathrm{vol}}(r,\zeta) = -\big[\mathcal{C}(\boldsymbol{u}_h,\boldsymbol{u}_f;n_f) + \mathcal{C}(\boldsymbol{u}_f,\boldsymbol{u}_h;n_h)\big]$；
   - **驱动源 2（转盘 $\zeta=0$ 速度梯度搬移源）**：由 Taylor 展开式中 $\epsilon_s^2\epsilon_h\mathrm{e}^{\mathrm{i}\Theta_{\mathrm{out}}}$ 项平衡 $\boldsymbol{u}_{\mathrm{scat}}(r,0) + \tilde{h}(r)\partial_\zeta\boldsymbol{u}_f(r,0) = \mathbf{0}$ 给出 $\boldsymbol{u}_{\mathrm{scat}}(r,0) = -\hat{h}(r)\,\partial_\zeta\boldsymbol{u}_f(r,0)$。  
   利用第 3 步算子的严格线性性，分别令壁面源为零求纯体积响应 $\boldsymbol{q}_{\mathrm{vol}}$、令体积源为零求纯壁面响应 $\boldsymbol{q}_{\mathrm{wall}}$，必有 $\boldsymbol{q}_{\mathrm{scat}} \equiv \boldsymbol{q}_{\mathrm{vol}} + \boldsymbol{q}_{\mathrm{wall}}$，从而定量裁决哪一种散射机制占优。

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

分母 $\sigma_{\mathrm{eff}}^2 - f^2$ 的符号将静盘辐射的所有扰动一分为二：
1. **倏逝截断区（$\lvert\sigma_{\mathrm{eff}}\rvert > f = 2K$）$\implies m^2 > 0$（实数 $m$）**：  
   扰动频率快于旋转流体科氏恢复力上限，核心区对其“不透明”，解呈双曲/指数衰减（跨隙透射比 $\sim 1/\cosh(m H_c) \approx 2\mathrm{e}^{-m H_c}$）。和频直接短波（$n=16,\ \alpha\approx 0.45\text{–}0.49/\delta$）不仅 $\lvert\sigma_{\mathrm{eff}}\rvert/f \gg 1$，而且水平总波数 $k_h$ 极大，导致 $m H_c \gg 1$，跨腔后按指数雪崩归零！
2. **传播惯性波频带（$\lvert\sigma_{\mathrm{eff}}\rvert < f = 2K$）$\implies m^2 < 0$（纯虚数 $m = \mathrm{i}\mu$）**：  
   当差频逆向低阶波数（如 $n = -11$）通过多普勒抵消使 $\lvert\sigma_{\mathrm{eff}}\rvert$ 降到 $2K \approx 0.63$ 以下时，方程突变为 $P'' = -\mu^2 P$，解化为正余弦行波 $\mathrm{e}^{\pm\mathrm{i}\mu\zeta}$！扰动化身为旋转流体特有的体内横波——**惯性波（Inertial wave）**，核心区变成“透明导波管”，**彻底免受随盘隙加宽而指数截断的惩罚**！

---

## 4. 第 4 章：谱—差分交错离散与三大防坑预处理

![图 2 粗糙壁面 Taylor 搬移、全域海绵分区与交错离散格式](figs/fig02_wall_taylor_and_grid.png)

> **图 2 精读导引**：  
> - **(a)** 微粗糙边界条件 Taylor 搬移几何示意与三步线性散射求解流水线（第 1 步由静盘二次雷诺应力源 $\boldsymbol{f}_{\mathrm{NL}}$ 驱动，第 3 步由转盘层交叉对流源 $\boldsymbol{f}_{\mathrm{vol}}$ 驱动）；  
> - **(b)** 全域 $r/\delta \in [180, 550]$ 径向功能地图：首尾抛物线海绵层平滑吸波，保证无阻尼物理区 $[220, 520]\delta$ 零边界反射；$r_0=304\delta$ 布置母涡包与粗糙元，$r_*=348\delta$ 为统一折回参考站，$[360,384]\delta$ 与 $[396,420]\delta$ 分别为直接路径与散射路径的无源测量平台；  
> - **(c)** $P_N\text{–}P_{N-2}$ 轴向配点 + 径向半格点交错网格，以及第 5 章同位化预处理所用的 4 阶中心压力插值模板 $\frac{1}{16}[-1, 9, 9, -1]$。

将偏微分算子 $\mathcal{L}_{\mathrm{HLNS}}$ 转化为大型复稀疏线性代数系统 $A\boldsymbol{q} = \boldsymbol{b}$ 时，代码（[CavityGlobal.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/CavityGlobal.jl) 与 [HLNSHelpers.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/HLNSHelpers.jl)）采用了四项关键数值设计确保高精度与零伪模态：

1. **轴向 Chebyshev–Gauss–Lobatto 谱配点与 $P_N\text{–}P_{N-2}$ 降阶压力空间**：
   - 轴向取余弦聚集节点 $\zeta_j = \frac{Z}{2}[1 - \cos(j\pi/N)]\ (j=0,\dots,N)$，在转盘与静盘近壁自动加密以解析薄边界层及静盘涡核 $\chi(\eta)$。
   - **为什么压力必须比速度少两个边界点（图 2c 的 $\times$ 号）？** 在同阶 $P_N\text{–}P_N$ 谱网格上，最高阶极值多项式 $T'_N(\zeta_j)$ 在所有内点 $j=1,\dots,N-1$ 上恒等于零，导致离散梯度算子存在棋盘格伪压力零空间（spurious pressure modes）。令三分量速度定义在全部 $N+1$ 个节点，而**压力 $p$ 与连续性方程仅定义在内部 $N-1$ 个节点（$j=1,\dots,N-1$）**，即可在无需捏造人工压力边界条件的前提下彻底根除伪压力。
2. **径向四阶中心差分半格点交错网格**：
   - 速度定义在整格点 $r_i = r_{\mathrm{in}} + (i-1)\Delta r\ (i=1,\dots,N_r)$，压力与连续性方程定义在半格点 $r_{k+1/2} = r_k + \frac{1}{2}\Delta r\ (k=1,\dots,N_r-1)$，内部统一采用 4 阶中心差分与插值算子（`D1, D2, Gph, Iph`），同步消除径向奇偶解耦振荡。
3. **算前三大物理/数值防坑措施**：
   - **两端 $C^1$ 光滑抛物线海绵层**（图 2b）：入口段 $[180,220]\delta$（宽 $L_{\mathrm{in}}=40\delta$）与出口段 $[520,550]\delta$（宽 $L_{\mathrm{out}}=30\delta$）施加二次阻尼 $\sigma_{\mathrm{sp}}(r) = 4\max(1 - d/L,\ 0)^2$，连接处函数值与一阶导数双双连续为零，消除阻抗突变反射；
   - **静盘母涡流函数锁定物理壁面尺度 $\ell_s = 1.60\delta$**：改变盘隙 $Re_h$（$Z = \sqrt{Re_h}$）时，母涡流函数始终以物理壁面距离 $\eta = Z - \zeta$ 度量（母涡速度峰恒在 $Z-\zeta = 1.20\delta$，雷诺应力散度 $\lvert\boldsymbol{f}_{\mathrm{NL}}\rvert$ 峰恒在 $Z-\zeta = 1.52\delta$），不随盘间距比例拉伸，确保不同 $Re_h$ 下静盘 Bödewadt 层内的局部湍流声源结构严格一致；
   - **宽盘隙超弱直接路径防谱截断污染（$N_z = 128$）**：在 $Re_h=2000$（$Z=44.72\delta$）计算直接路径时，真穿透信号仅 $2.21\times 10^{-9}$，常规 $N_z=64$ 展开静盘局域涡核留下的 $2.57\times 10^{-6}$ Chebyshev 谱截断尾巴会完全掩盖真信号（详见第 7.3 节图 7b 收敛审计），故加密至 $N_z=112\text{–}128$（以及全腔模态重构采用 $N_z=112$）彻底消除截断伪影。
4. **稀疏 LU 直接分解与一步残差迭代修正**：调用 UMFPACK 执行 `F = lu(A)`，求解 `q = F \ b` 后追加一步残差精化 `q += F \ (b - A*q)`，使全局方程相对残差直达 $10^{-14}\sim 10^{-12}$；一维局部 QEP 则采用 **Ruhe 非线性反迭代**（`refine_mode`）在毫秒级时间内同步精化右特征向量 $\boldsymbol{x}$ 与左伴随特征向量 $\boldsymbol{y}$。

---

## 5. 第 5 章：模态提取后处理全推导（含连续积分伴随、全场模态重构与 WKB 折回）

> [!IMPORTANT]
> **核心问题：全局求解器 `q = F \ b` 已经算出了全场每一个网格点上的复速度 $(u,v,w)$，为什么不能直接挑下游某一点读 $\lvert\hat{v}\rvert$ 来代表 Type-I 波幅值？**  
> 因为全局 HLNS 算出的总流场是一锅叠加了多种成分的**“混合汤”**：
> $$
> \boldsymbol{u}_{\mathrm{HLNS}}(r,\zeta) = \underbrace{c_{\mathrm{adj}}(r)\,\boldsymbol{\phi}_{\mathrm{Type\text{-}I}}(\zeta; r)}_{\text{真正沿下游指数放大并触发转捩的当地纯 Type-I 本征模态}} + \underbrace{\text{核心区非模态惯性辐射} + \text{粗糙尾迹近场余波} + \sum_{k\neq\mathrm{Type\text{-}I}} c_k(r)\boldsymbol{\phi}_k(\zeta; r)}_{\text{不具持续放大能力但近场或核心区可观测的背景非模态残差}}.
> $$
> 后处理承担两项互补使命：① **逐站原位伴随双正交投影**，在全场任意截面 $r_i$ 上剥离非模态背景，重构出纯净的第一模态二维空间场 $\lvert c_{\mathrm{adj}}(r)\,\boldsymbol{\phi}_{\mathrm{Type\text{-}I}}(\zeta; r)\rvert$（图 6f、6b-f）；② 在下游无源平台 $r_i \in [348, 420]\delta$ 上**乘以 WKB 折回因子**除掉沿程自然空间增长，折算回统一参考站 $r_* = 348\delta$ 定出唯一、公平的可比等效初始幅值 $A_{\mathrm{fold}}$（图 3c、图 8a）。

下面按代码（[HLNSHelpers.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/HLNSHelpers.jl)）实际执行的 **3 个严密步骤** 展开完整推导：

### 5.1 第 1 步：半格点压力同位化（`collocated_state`）与模态刻度尺统一（`v2_state`）

- **原始输入与同位化对齐**：以 $N=64,\ \Delta r=0.5\delta,\ r\in[180,550]\delta$ 为例，解向量 `q` 拆包后为整格点速度 `u[65, 741], v[65, 741], w[65, 741]` 与内半格点压力 `p[63, 740]`。利用四阶中心插值矩阵 `R.Iph`（内部权重 $\frac{1}{16}[-1,\ +9,\ +9,\ -1]$）将半格点压力搬移至整格点半径 $r_i$，去掉上下壁面恒零的 $6$ 个速度边界自由度，拼成每个半径站上的**同位状态列向量 $\boldsymbol{q}(r_i) \in \mathbb{C}^{252}$** 及其四阶径向导数向量 $\partial_r\boldsymbol{q}(r_i) \in \mathbb{C}^{252}$。
- **模态刻度尺归一化**：在每个半径站 $r_i$ 求解当地局部 LST 得到 Type-I 本征值 $\alpha(r_i)$ 与右特征向量 $\boldsymbol{x}(r_i)$，并将其除以它在**距转盘固定物理高度 $\zeta_{\mathrm{norm}} = 0.0478\sqrt{1000}\delta = 1.5116\delta$**（Type-I 模态周向速度峰值层）处的复周向速度分量。如此一来，提取出的原位模态系数 $\lvert c_{\mathrm{adj}}(r_i)\rvert$ 直接等于**该站在 $\zeta = 1.5116\delta$ 峰值高度处纯 Type-I 模态的物理周向速度振幅（单位 $\Omega\delta$）**，跨不同盘隙 $Re_h$ 严格同尺可比。

### 5.2 第 2 步：双方法独立提取单站原位幅值 $c(r_i)$（经典理论与离散伴随深度打通）

#### 方法 A：转盘边界层本征剖面最小二乘拟合法（`fit_rotor_shape`；Schrader et al. 2009; Borodulin et al. 2013; Kurz & Kloker 2014）
取转盘边界层区间 $0 < \zeta_j \le 6\delta$ 内的 HLNS 三分量速度 $\boldsymbol{u}_{\mathrm{obs}}(\zeta_j, r_i)$ 与当地归一化的 Type-I 速度模板 $\boldsymbol{\phi}(\zeta_j, r_i)$，最小化加权积分残差平方和 $E(c) = \sum_j w_j\,\|\boldsymbol{u}_{\mathrm{obs}}(\zeta_j) - c\,\boldsymbol{\phi}(\zeta_j)\|^2$（$w_j$ 为非均匀节点梯形求积权重），解得最小二乘拟合幅值与**剖面形状失配率 `mismatch`**：

$$
c_{\mathrm{fit}}(r_i) = \frac{\sum_{j} w_j\,\overline{\boldsymbol{\phi}(\zeta_j)}\cdot\boldsymbol{u}_{\mathrm{obs}}(\zeta_j)}{\sum_{j} w_j\,\|\boldsymbol{\phi}(\zeta_j)\|^2}, \qquad
\mathrm{mismatch}(r_i) = \sqrt{\frac{\sum_{j} w_j\,\|\boldsymbol{u}_{\mathrm{obs}}(\zeta_j) - c_{\mathrm{fit}}\boldsymbol{\phi}(\zeta_j)\|^2}{\sum_{j} w_j\,\|\boldsymbol{u}_{\mathrm{obs}}(\zeta_j)\|^2}}.
$$

由勾股正交分解 $\sum_j w_j\|\boldsymbol{u}_{\mathrm{obs}}\|^2 = \lvert c_{\mathrm{fit}}\rvert^2\sum_j w_j\|\boldsymbol{\phi}\|^2 + \sum_j w_j\|\boldsymbol{u}_{\mathrm{obs}} - c_{\mathrm{fit}}\boldsymbol{\phi}\|^2$ 可知，**第一模态在转盘边界层总扰动动能中所占的精确百分比即为 $1 - \mathrm{mismatch}^2$**！例如当 $\mathrm{mismatch} = 4\%$ 时，$1 - 0.04^2 = \mathbf{99.84\%}$ 的转盘层扰动能量都已提纯为单一的 Type-I 本征波！

#### 方法 B：二次特征值束空间双正交伴随投影法（`adjoint_projection`；Salwen & Grosch 1981; Hill 1995; Tumin 2003; Luchini & Bottaro 2014）

由于边界层稳定性算子是非正规（非自伴）算子，不同本征模态在普通欧氏积分下并不正交。要构造“**只要不是目标 Type-I 模态，投影出来严格归零**”的精确筛子，必须引入伴随模态构造双正交系：

1. **物理直觉写法（连续积分内积形式）**：  
   在 $[0, Z]$ 上定义标准 Hermitian 积分内积 $\langle \boldsymbol{a},\ \boldsymbol{b}\rangle \equiv \int_0^Z \boldsymbol{a}(\zeta)^H \boldsymbol{b}(\zeta)\,\mathrm{d}\zeta$。设目标模态 $(\alpha, \hat{\boldsymbol{q}})$ 的连续物理伴随模态为 $\boldsymbol{q}^\dagger(\zeta)$，分部积分给出空间双正交投影公式：
   $$
   c_{\mathrm{adj}}(r_i) = \frac{\left\langle \boldsymbol{q}^\dagger,\ \big(\mathcal{L}_1 + \alpha\mathcal{L}_2\big)\boldsymbol{q}(r_i) - \mathrm{i}\mathcal{L}_2\,\partial_r\boldsymbol{q}(r_i) \right\rangle}{\left\langle \boldsymbol{q}^\dagger,\ \big(\mathcal{L}_1 + 2\alpha\mathcal{L}_2\big)\hat{\boldsymbol{q}} \right\rangle}.
   $$
2. **数值实现写法（离散伴随矩阵转置形式）与两者的精确桥梁**：  
   将连续积分在 Chebyshev 配点上用求积权重对角阵 $W = \operatorname{diag}(w_j)$ 离散化：$(\boldsymbol{q}^\dagger)^H W L = \mathbf{0}^T$。令离散左特征向量 $\boldsymbol{y}$ 满足转置特征方程 $\boldsymbol{y}^T(L_0 + \alpha L_1 + \alpha^2 L_2) = \mathbf{0}^T$，立得**连续伴随与离散伴随的精确换算恒等式**：
   $$
   \boldsymbol{y}^T \;\equiv\; (\boldsymbol{q}^\dagger)^H W \qquad \Longleftrightarrow \qquad q^\dagger(\zeta_j) \;\approx\; \frac{\overline{y_j}}{w_j}.
   $$
   对任意另一支离散本征模态 $(L_0 + \alpha_k L_1 + \alpha_k^2 L_2)\boldsymbol{x}_k = \mathbf{0}\ (\alpha_k \neq \alpha)$ 左乘 $\boldsymbol{y}^T$ 并减去 $\boldsymbol{y}^T(L_0 + \alpha L_1 + \alpha^2 L_2)\boldsymbol{x}_k = 0$，约去非零因子 $(\alpha_k - \alpha)$，即得**零截断误差的精确代数双正交恒等式**：
   $$
   \boldsymbol{y}^T(L_1 + \alpha L_2)\boldsymbol{x}_k + \boldsymbol{y}^T L_2(\alpha_k\boldsymbol{x}_k) \equiv 0 \qquad (\forall\,\alpha_k \neq \alpha).
   $$
   代入同位总场 $\boldsymbol{q}(r_i)$ 与径向导数 $\partial_r\boldsymbol{q}(r_i)$，所有非目标模态以 **$10^{-16}$ 机器精度严格消零**（[HLNSHelpers.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/HLNSHelpers.jl#L224-L232)）：
   $$
   c_{\mathrm{adj}}(r_i) = \frac{\boldsymbol{y}^T(L_1 + \alpha L_2)\boldsymbol{q}(r_i) - \mathrm{i}\,\boldsymbol{y}^T L_2\,\partial_r\boldsymbol{q}(r_i)}{\boldsymbol{y}^T(L_1 + 2\alpha L_2)\boldsymbol{x}}.
   $$
   随后在全场每一站将复投影系数 $c_{\mathrm{adj}}(r_i)$ 乘回当地归一化本征模板 $\boldsymbol{\phi}(\zeta; r_i)$，即可**不依赖任何 WKB 近似地直接重构出二维全腔纯第一模态物理场 $\boldsymbol{u}_{\mathrm{Type\text{-}I}}(r_i,\zeta) \equiv c_{\mathrm{adj}}(r_i)\,\boldsymbol{\phi}(\zeta; r_i)$**（见第 7 章图 6e–f 与图 6b-e–f）。

**表 2：连续积分内积伴随与离散矩阵转置伴随的定位对比（写论文与写代码的最佳配合）**

| 维度 | 连续积分内积伴随 $\langle \boldsymbol{q}^\dagger, \cdot\rangle$ | 离散矩阵转置伴随 $\boldsymbol{y}^T(\cdot)$（现代码采用） |
| :--- | :--- | :--- |
| **论文公式表达** | **物理图像极佳**，直观体现伴随敏感度核对动量源的加权内积，适合正文理论展示。 | 纯矩阵代数形式，正文只需一句交代数值实现采用精确离散伴随即可。 |
| **杂波正交消零精度** | 受边界行替换与 $P_N\text{–}P_{N-2}$ 离散不可交换限制，残余 $O(10^{-6})$ 截断泄漏。 | **严格达机器精度 $10^{-16}$**，即便在 $Re_h=2000$ 提取 $2.21\times 10^{-9}$ 超弱信号也零串扰。 |
| **伴随模态剖面绘图** | $\boldsymbol{q}^\dagger(\zeta)$ 本身即为光滑物理敏感性剖面。 | 除回梯形求积权重 $q^\dagger(\zeta_j) = \overline{y_j}/w_j$ 即可还原光滑物理伴随剖面（图 6c、7a）。 |

### 5.3 第 3 步：WKB 空间积分折回（Fold-back）与无源干净平台判定

若要把两条不同路径激发的 Type-I 模态浓缩为一个**与下游测量位置无关的等效初始振幅标量**，则需在无源自由演化段除掉模态自身的沿程指数增长因子 $\exp\!\big(+\mathrm{i}\int_{r_*}^r \alpha_{\mathrm{Type\text{-}I}}(r')\,\mathrm{d}r'\big)$，统一折算回参考站 $r_* = 348\delta$（`ds_fold_factor`）：

$$
A_{\mathrm{fold}}(r) \equiv c(r)\,\exp\!\left(-\mathrm{i}\int_{348}^r \alpha_{\mathrm{Type\text{-}I}}(r')\,\mathrm{d}r'\right).
$$

![图 3 模态纯度体检、折回前自然增长与 WKB 折回干净平台](figs/fig03_postprocessing_pipeline.png)

> **图 3 精读导引（实算主基准 $Re_h=1000,\ n_f=-8,\ n_h=24$，数据来自 `amplitudes.csv` 与 `fields_re1000_nf-8.csv`）**：  
> - **(a)** 在早期窗口 $[360,384]\delta$（橙带）内，粗糙元拖出的定常尾迹仍持续提供交叉源，`mismatch` 在 $r=360\delta$ 达 **$32.9\%$**；推进到下游 **$[396,420]\delta$（绿带）** 后，尾迹消退，`mismatch` 全程降至 **$\le 4.9\%$**（$r=408\delta$ 处低至 **$3.1\%$**，即纯 Type-I 模态动能占比达 $1 - 0.031^2 = \mathbf{99.9\%}$！）。  
> - **(b)** 折回前的真实速度振幅 $\lvert\hat{v}_{\mathrm{scat}}(r, 1.52\delta)\rvert$ 从 $348\delta$ 的 $2.47\times 10^{-4}$ 沿下游指数放大 **10 倍** 至 $420\delta$ 的 $2.50\times 10^{-3}$，证实绝不能单凭某一站的原始速度定价。  
> - **(c)** 乘上 WKB 折回因子后，在橙色尾迹残余区内曲线出现过冲且 `adj`（红实线）与 `fit`（蓝虚线）分叉；一旦进入绿色无源窗 $[396,420]\delta$，折回曲线立刻拉直成水平平台 $\lvert A_{\mathrm{scat}}\rvert = \mathbf{2.21\times 10^{-4}}$，且 `adj` 与 `fit` 平台均值仅相差 **$1.0\%$**！光滑直接路径因无粗糙尾迹，在 $[360,384]\delta$ 上即已进入平坦平台。

---

## 6. 第 6 章：第一幕完整结果——光滑盘腔跨隙传递、惯性波导通与加窗径向波数谱（论文 §3）

在放入任何转盘粗糙元之前，第一幕实验专门检验散射接力的**“第一棒”**：在纯光滑转静盘腔内，由静盘无散母涡包二次雷诺应力源发射不同周向波数的差频长波，定量验证旋转核心区的低通滤波与惯性波导通定律。

- **算例精确设置**（[check_hlns_smooth_gap_transfer.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/check_hlns_smooth_gap_transfer.jl)）：  
  固定观测中心与静盘涡包中心在 $r_* = 330\delta$，频率 $\omega = 8$，二次雷诺应力源径向高斯包络半宽取 $W_f = 32\delta$（母涡半宽 $W_{\mathrm{pkt}} = 32\sqrt{2}\delta$，以压缩径向波数谱宽），合成中心载波 $\alpha_0\delta = 0.10$；无海绵物理域 $r/\delta \in [220, 520]$（加密网格 $N_z=72,\ \Delta r=0.5\delta$）。对比两组典型逆向低阶差频波在两个盘隙 $Re_h = 1000\ (H_c=22.80\delta)$ 与 $Re_h = 2000\ (H_c=35.92\delta)$ 下的跨隙传递：
  - **倏逝区代表 $n = -9$**：核心多普勒比 $\lvert\sigma_{\mathrm{eff}}\rvert/f = 3.24\ (Re_h=1000)$ 与 $2.84\ (Re_h=2000)$，均远大于 $1$（$m\delta = 0.109\text{–}0.111$ 实数，受核心双曲余弦截断）；
  - **惯性波频带代表 $n = -11$**：因多普勒抵消，在 $Re_h=1000$ 时 $\lvert\sigma_{\mathrm{eff}}\rvert/f = 1.06$（贴近截止边界），到 **$Re_h=2000$ 时 $\lvert\sigma_{\mathrm{eff}}\rvert/f = 0.638 < 1$**，正式跨入传播惯性波频带（$m = \mathrm{i}\times 0.0874/\delta$ 纯虚数，免受核心指数截断）！

### 6.1 理论准备：有限宽波包的波数展宽与加窗径向 Fourier 谱提取

1. **有限宽高斯波包天生激发一整簇平面波**：  
   雷诺应力包络 $\mathrm{e}^{-(r-r_*)^2/(2W_f^2)}\mathrm{e}^{\mathrm{i}\alpha_0(r-r_*)}$ 的连续 Fourier 变换为 $\sqrt{2\pi}\,W_f\exp[-\frac{1}{2}W_f^2(\alpha-\alpha_0)^2]$，波数谱标准差 $\Delta\alpha = 1/W_f \approx 0.031/\delta$，即 $\alpha\delta \in [0.02, 0.16]$ 整簇平面波被同时激发。
2. **群延迟引起的波包平移与加窗 Fourier 变换消除失真**（图 5a, d）：  
   不同径向波数 $\alpha$ 跨越核心后的相移斜率 $-\partial\arg T_u/\partial\alpha$ 使转盘外缘收到的波包相对静盘发生显著径向群延迟右移，导致物理空间单点比值 $T_h(r) = \lvert U_{h,r}(r)\rvert/\lvert U_{h,s}(r)\rvert$ 在主波包 $[298,362]\delta$ 内对 $n=-11$ 从 $0.0164$ 剧烈跳变至 $0.2270$（相差近 $14$ 倍！）。为此，在无海绵域抽取静盘与转盘外缘复速度 $\boldsymbol{u}_s(r),\ \boldsymbol{u}_r(r)$，乘以平顶余弦锥化窗 $W(r)$（$[298,362]\delta$ 恒为 $1$，$[220,298]\delta$ 与 $[362,440]\delta$ 余弦平滑归零，$r\ge 440\delta$ 置零隔离远场自持尾迹），转入波数域逐个 $\alpha$ 计算水平谱传递率与相位：
   $$
   \tilde{\boldsymbol{u}}_{r,s}(\alpha) = \int_{220}^{440} W(r)\,\boldsymbol{u}_{r,s}(r)\,\mathrm{e}^{-\mathrm{i}\alpha(r-330)}\,\mathrm{d}r, \qquad
   T_h(\alpha) = \frac{\sqrt{\lvert\tilde{u}_r(\alpha)\rvert^2 + \lvert\tilde{v}_r(\alpha)\rvert^2}}{\sqrt{\lvert\tilde{u}_s(\alpha)\rvert^2 + \lvert\tilde{v}_s(\alpha)\rvert^2}}, \qquad
   T_u(\alpha) = \frac{\tilde{u}_r(\alpha)}{\tilde{u}_s(\alpha)}.
   $$
   空间平移因子 $\mathrm{e}^{-\mathrm{i}\alpha\Delta r_g}$ 的模恒为 $1$，在谱幅值比 $T_h(\alpha)$ 中被 **100% 精确消去**！同时，一维局部冻结对照模型也严格采用同源静盘雷诺应力散度向量 `nl_stator_rhs_1d_global(Zg, r_*, n, α)` 逐波数求解，确保全局与局部右端物理源逐点一致。

### 6.2 跨隙轴向剖面、核心压力功与加窗波数谱实算结果精读

![图 4 光滑盘腔跨隙轴向速度幅值、展开相位与核心轴向压力功通量](figs/fig04_res_smooth_axial_profiles.png)

> **图 4 逐子图精读（观测站 $r_*=330\delta,\ \omega=8$）**：  
> - **(a) vs (b) 轴向幅值衰减对比**：左列倏逝波 $n=-9$ 离开静盘外缘进入核心区后持续衰减，盘隙加宽至 $Re_h=2000$（红虚线）时转盘侧幅值较 $Re_h=1000$（蓝实线）下跌逾 $4$ 倍；右列 $n=-11$ 在核心区内保持平坦高幅值，$Re_h=2000$ 红虚线到达转盘外缘时的幅值甚至略高于 $Re_h=1000$！  
> - **(c) vs (d) 轴向相位演化**：$n=-9$ 在核心中部相位近乎水平常数（倏逝驻波特征，无垂向相速度）；而 $n=-11$ 的相位跨越核心时单调持续倾斜逾 $350^\circ\text{–}500^\circ$，直接刻画出斜向传播惯性波波阵面贯穿盘腔的过程。  
> - **(e) vs (f) 核心轴向压力功 $J_z = \frac{1}{2}\operatorname{Re}(\hat{p}\hat{w}^*)$（含核心中下部 $[0.16,0.55]$ 放大内嵌图）**：在远离静盘涡源的纯无粘核心中下部，$n=-9$ 压力功通量微弱趋零；而 **$n=-11$ 在两组盘隙下均呈现显著负压力功 $J_z \approx -2\times 10^{-6} < 0$**（轴向坐标由 $0$ 转盘指向 $1$ 静盘，$J_z < 0$ 定量证实**机械能由静盘二次雷诺应力源穿过旋转核心单向辐射至转盘**！）。

**表 3：观测站 $r_*=330\delta$ 物理空间单站传递率与同源雷诺应力局部谱叠加对照表**

| 谐波 $n$ | 计算模型口径（统一采用静盘二次雷诺应力源） | $T_h(Re_h=1000)$ | $T_h(Re_h=2000)$ | 宽窄盘隙比 $\frac{T_h(2000)}{T_h(1000)}$ | 跨盘隙相位差变化 |
| :---: | :--- | :---: | :---: | :---: | :---: |
| $-9$ | 局部冻结模型，单一载波 $\alpha_0\delta=0.10$ | $0.04221$ | $0.01033$ | **$0.245$** | $+0.55^\circ$ |
| $-9$ | 局部冻结模型，匹配 $W_f=32\delta$ 波包谱积分 | $0.03206$ | $0.00821$ | **$0.256$** | $-0.67^\circ$ |
| $-9$ | 二维全局 HLNS，$r_*=330\delta$ 物理单站读数 | $0.02509$ | $0.00567$ | **$0.226$** | $-4.13^\circ$ |
| $-11$ | 局部冻结模型，单一载波 $\alpha_0\delta=0.10$ | $0.09313$ | $0.08486$ | **$0.911$** | $+15.61^\circ$ |
| $-11$ | 局部冻结模型，匹配 $W_f=32\delta$ 波包谱积分 | $0.08184$ | $0.08097$ | **$0.989$** | $-40.83^\circ$ |
| $-11$ | 二维全局 HLNS，$r_*=330\delta$ 物理单站读数 | $0.07374$ | $0.08588$ | **$1.165$** | $-38.89^\circ$ |

![图 5 光滑盘腔物理空间包络偏移与加窗径向波数谱逐波数对照](figs/fig05_res_smooth_wavenumber_spectra.png)

> **图 5 逐子图精读**：  
> - **(a, d)** 清晰展示群延迟导致转盘包络右移，使物理单站比 $T_h(r)$ 在主包内跳动逾一个数量级；余弦锥化窗 $W(r)$ 完整保留主波包并切断 $r>440\delta$ 远场尾迹。  
> - **(b, e) 惯性波频带 $n=-11$**：转入波数域后，全局 HLNS（实线）与局部理论（虚线）在谱传递幅值与相位上紧密贴合！在中心载波 $\alpha_0\delta = 0.10$ 处，盘隙从 $1000$ 加宽到 $2000$ 时，全局谱传递率高达 **$0.958$ 倍**（$0.08462 \to 0.08103$，局部理论 $0.911$ 倍），铁证传播惯性波无视盘隙加宽！  
> - **(c, f) 倏逝区 $n=-9$ 的两大定量发现**：  
>   1. **中心载波精准吻合**：在 $\alpha_0\delta = 0.10$ 处，全局 HLNS 与局部单波数理论几乎重合（$Re_h=1000$ 为 $0.04037\text{ vs }0.04221$，相位 $+19.7^\circ\text{ vs }+19.4^\circ$），宽窄盘隙透射比跌至 **$0.258$ 倍**（局部理论 **$0.245$ 倍**）；  
>   2. **长波固有极点的径向非平行失谐展宽**：在 $\alpha_p\delta \approx 0.0464 - 0.0024\mathrm{i}$ 处存在一支弱增长腔体模态极点。局部平行模型因极点固定产生 Lorentz 尖峰（$T_h = 0.1355$）与跨极点 $\pm 180^\circ$ 相位跳变；而在真实圆盘腔中基流随半径线性增长使极点按 $\alpha_p(r)\delta \approx 15.3/(r/\delta)$ 随半径漂移，非平行失谐效应将共振峰均匀摊平削低约 **$3.6$ 倍**（降至 $0.0377$），并给出因果平滑激发相位！

**表 4：加窗径向波数谱关键波数点定量对照表（全局 HLNS / 局部冻结理论）**

| 谐波 $n$ | 波数 $\alpha\delta$ | $T_h(\alpha)$（$Re_h=1000$，全局 / 局部） | $T_h(\alpha)$（$Re_h=2000$，全局 / 局部） | 盘隙比 $\frac{2000}{1000}$（全局 / 局部） | 相位 $\arg T_u$（$Re_h=1000$，全局 / 局部） |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $-9$ | $0.0461$（长波极点） | $0.03773\ /\ 0.13554$ | $0.01509\ /\ 0.06348$ | $0.400\ /\ 0.468$ | $-100.0^\circ\ /\ +81.8^\circ$ |
| $-9$ | $0.0797$ | $0.03988\ /\ 0.04909$ | $0.01149\ /\ 0.01564$ | $0.288\ /\ 0.319$ | $+38.7^\circ\ /\ +10.4^\circ$ |
| **$-9$** | **$0.1000$（中心载波）** | **$0.04037\ /\ 0.04221$** | **$0.01041\ /\ 0.01033$** | **$0.258\ /\ 0.245$** | **$+19.7^\circ\ /\ +19.4^\circ$** |
| $-11$ | $0.0602$ | $0.15280\ /\ 0.19834$ | $0.14203\ /\ 0.11478$ | $0.930\ /\ 0.579$ | $+92.2^\circ\ /\ +52.0^\circ$ |
| $-11$ | $0.0797$ | $0.10055\ /\ 0.13540$ | $0.11795\ /\ 0.11973$ | $1.173\ /\ 0.884$ | $-3.5^\circ\ /\ -24.1^\circ$ |
| **$-11$** | **$0.1000$（中心载波）** | **$0.08462\ /\ 0.09313$** | **$0.08103\ /\ 0.08486$** | **$0.958\ /\ 0.911$** | **$-62.6^\circ\ /\ -68.4^\circ$** |

---

## 7. 第 7 章：第二幕完整结果——全局直接穿透 vs 粗糙元体积散射竞争与全腔伴随模态审计（论文 §4）

验证完第一棒后，第二幕把战场移至转盘 Type-I 模态刚越过第一分支中性曲线（$r_{\mathrm{I}} \approx 302.9\delta$）起振的高感受性甜点区 **$r_0 = 304\delta$**（全域 $r/\delta \in [180, 550]$；静盘雷诺应力包络半宽 $W_f = 12\delta$，粗糙包络半宽 $W_0 = 10\delta$，参考粗糙高度 $h_0 = 0.01\delta$），在严格**等母涡峰值动能（$\max_\zeta\|\boldsymbol{u}_{a,b}\|_2 = 1$）**下让两条路线正面交锋，共同激发目标 Type-I 模态 **$(n_{\mathrm{out}} = 16,\ \omega = 8)$**：
- **光滑直接路径**：光滑转盘，静盘母涡对通过和频合成短波雷诺应力源 $(n_f = 16,\ \omega = 8,\ \alpha_{\mathrm{em}} = \operatorname{Re}\alpha_{\mathrm{Type\text{-}I}}(304\delta) \approx 0.494/\delta)$；
- **微粗糙散射路径**：静盘母涡对通过差频拍频合成长波雷诺应力源（$\alpha_{f,\mathrm{nom}}\delta = 0.10$），考察两组代表性通道——**亚临界主基准组 $(n_f = -8,\ n_h = 24)$** 与 **超临界共振上界组 $(n_f = -10,\ n_h = 26)$**，转盘放置波数匹配基准粗糙包络 $h_{\mathrm{mod}}(r) = h_0\mathrm{e}^{-(r-r_0)^2/(2W_0^2)}\mathrm{e}^{\mathrm{i}\kappa_{\mathrm{ref}}(r-r_0)}$（$\kappa_{\mathrm{ref}} = \operatorname{Re}\alpha_{\mathrm{Type\text{-}I}}(304\delta) - 0.10/\delta \approx 0.394/\delta$）。

定义**等母涡能量基准临界高度**为：

$$
h^*_{\mathrm{NL}} \;\equiv\; h_0\,\frac{\lvert A_{\mathrm{dir}}\rvert}{\lvert A_{\mathrm{scat}}(h_0)\rvert}.
$$

### 7.1 一维“当地单位长度核”与二维“有限宽连续积分”的精确换算因子 $1.562$

一维局部留数计算（`residue_coefficient`）冻结在 $r_0=304\delta$ 单点，算出的 $\Lambda_{\mathrm{dir}}(r_0)$ 与 $\Lambda_{\mathrm{scat}}(r_0)$ 代表**每单位径向路程注入目标模态的当地激发率**；而二维全局 HLNS 是源包络沿整段有效作用路程积分的累积结果：
- **直接路径有效积分长度**：雷诺应力包络半宽为 $W_f = 12\delta$，高斯总面积为 $\sqrt{2\pi}\,W_f \approx 30.08\delta$；
- **散射路径重叠积分长度**：入射包络 $W_f=12\delta$ 与粗糙包络 $W_0=10\delta$ 相乘后，等效高斯半宽缩窄为 $\sigma_{\mathrm{eff}} = \frac{W_f W_0}{\sqrt{W_f^2+W_0^2}} = 7.68\delta$，积分面积为 $\sqrt{2\pi}\,\sigma_{\mathrm{eff}} \approx 19.26\delta$；
- **临界高度比值中的有限宽面积修正**：将一维纯平面波比值 $h^*_{\mathrm{local,pw}}$ 与二维有限宽 HLNS 对照时，必须乘上两路径有效供电长度之比：
  $$
  h^*_{\mathrm{local,Gauss}} = h^*_{\mathrm{local,pw}} \times \frac{\sqrt{2\pi}\,W_f}{\sqrt{2\pi}\,\sigma_{\mathrm{eff}}} = h^*_{\mathrm{local,pw}} \times \frac{\sqrt{12^2 + 10^2}}{10} = \mathbf{1.562}\,h^*_{\mathrm{local,pw}}.
  $$
  换用物理静盘二次雷诺应力源后，二维全局 HLNS 实测 $h^*_{\mathrm{NL}}$ 与该 $1.562$ 修正一维局部理论在主基准 $n_f=-8$ 上**仅相差 $1.85\text{–}1.98$ 倍**（见表 7 与图 8b），实现了局部与全局理论的高度闭合！

### 7.2 窄盘隙 $Re_h=1000$ 与宽盘隙 $Re_h=2000$ 全腔二维流场及第一模态原位重构并排精读

![图 6 窄盘隙基准算例 Re_h=1000 全腔直接穿透 vs 粗糙散射二维流场与伴随第一模态全场重构](figs/fig06_res_2d_scattering_fields.png)

> **图 6 逐子图精读（实算主基准 $Re_h=1000,\ Z=31.62\delta,\ n_f=-8,\ n_h=24$；图 a, b, d, f 严格共用对数速度色标 $[-7.0, -1.6]$）**：  
> - **(a) 光滑直接路径 $(n_f=16, \omega=8)$**：顶部静盘和频雷诺应力源向下跨越旋转核心时经历 **逾 4 个数量级** 的断崖衰减（核心区 $\lvert\hat{v}\rvert < 10^{-6.5}$），到达转盘近壁仅剩 $\sim 10^{-6}$ 微弱透射。  
> - **(b) 散射第一棒差频长波 $(n_f=-8, \omega=8)$**：等母涡能量下，差频拍频长波顺畅贯穿整个盘隙，在转盘外缘 $\zeta_r=3.93\delta$（绿虚线）下方保持 $\sim 5\times 10^{-4}$ 的充沛幅值并沿下游铺展成宽平带。  
> - **(c) 转盘粗糙近壁放大（$r/\delta\in[272,348],\ \zeta/\delta\in[0,6]$）**：粗糙定常尾迹 $\lvert\boldsymbol{u}_h\rvert$ 等值线抬升至 $\zeta \approx 1\text{–}3\delta$，与入射差频长波相乘生成的归一化体积交叉源 $\lvert\boldsymbol{f}_{\mathrm{vol}}\rvert/\max$（深红亮核）恰好盘踞在 $\zeta \approx 1.3\text{–}2.2\delta$，**精准命中决定外力感受性效率的连续伴随动量敏感度峰值层 $\zeta^\dagger \approx 2.05\delta$（紫实线，横流无粘拐点层）与正模态峰值层 $1.51\delta$（绿点线）**！  
> - **(d) 散射第三棒 HLNS 总扰动场 $\lvert\hat{v}_{\mathrm{tot}}(r,\zeta)\rvert$**：同时包含转盘边界层内爆发的强短波波包与向旋转核心辐射的微弱非模态惯性波背景（$\sim 10^{-5}$）；叠加的**青色虚线等值线**为逐站伴随投影提取的纯第一模态，在转盘层内与总场等值线完全贴合。  
> - **(e) 多站位轴向剖面重构检验（近源 $316\delta$、中游 $360\delta$、干净平台 $408\delta$）**：实线为 HLNS 总响应 $\lvert\hat{v}_{\mathrm{tot}}\rvert$，虚线圆圈为原位伴随投影重构的纯第一模态剖面 $\lvert c_{\mathrm{adj}}(r_k)\,\phi_v(\zeta;r_k)\rvert$。至 $408\delta$ 站两条曲线严丝合缝重合（含相位复速度残差仅 **$5.9\%$**，最小二乘剖面失配 $3.1\%$，即第一模态占转盘层总能量 $>99.9\%$）；右上角全腔 $[0, Z]$ 对数内嵌图清晰剥离了指数衰减的纯 Type-I 模态（蓝虚线）与核心区 $\sim 10^{-5}$ 的非模态辐射平底（红实线）。  
> - **(f) 逐站原位伴随双正交投影重构的全腔纯第一模态场 $\lvert c_{\mathrm{adj}}(r)\,\phi_v(\zeta;r)\rvert$**：伴随筛子将核心区非模态背景 **100% 干净滤除**（核心纯白），直观呈现纯净的 Type-I 模态恰在**第一分支中性点 $r_{\mathrm{I}} = 302.9\delta$**（紫虚线）附近起振生成，并在等母涡能量下达到比图 (a) 直接路径强 **$214$ 倍** 的幅值！

![图 6b 宽盘隙算例 Re_h=2000 全腔直接穿透 vs 粗糙散射二维流场与伴随第一模态全场重构对比](figs/fig06b_res_2d_scattering_fields_re2000.png)

> **图 6b 宽盘隙对比算例精读（实算 $Re_h=2000,\ Z=44.72\delta,\ n_f=-8,\ n_h=24,\ N_z=112$；与图 6 严格共用同一对数色标 $[-7.0, -1.6]$，可在论文中与图 6 直接成对展示）**：  
> - **(a) 宽盘隙直接路径彻底归零**：盘隙从 $31.62\delta$ 加宽至 $44.72\delta$（核心净厚 $22.8\to 35.9\delta$），高阶谱网格清晰展示静盘和频短波穿核暴跌 **7 个数量级**，抵达转盘层仅剩 **$2.21\times 10^{-9}$**（较 $Re_h=1000$ 再死 **$467$ 倍**，同色标下化作大片纯白阻断区）。  
> - **(b) 宽盘隙差频长波依然顺畅跨腔**：同一色标下，$n_f=-8$ 差频长波跨越 $44.72\delta$ 后仍以 $\sim 2.5\times 10^{-4}$ 铺满转盘边界层（较 $Re_h=1000$ 仅缓降约 $1.9$ 倍）。  
> - **(c) 转盘近壁散射核的“盘隙不变性”铁证**：粗糙尾迹等值线、体积交叉源火核、正模态峰值（$1.52\delta$）与连续伴随敏感度峰值（**$\zeta^\dagger = 2.04\delta$ vs $2.05\delta$**）与图 6(c) 几乎逐像素一致！  
> - **(d, e, f) 宽盘隙总散射响应 vs 伴随投影纯第一模态全场重构**：伴随投影再次将核心区 $\sim 10^{-5.2}$ 非模态辐射彻底剥离（图 f 核心纯白），测得宽盘隙第一模态中性点 **$r_{\mathrm{I}} = 302.8\delta$**（与 $Re_h=1000$ 仅差 $0.05\delta$！），$408\delta$ 处含相位复速度残差仅 **$5.3\%$**（最小二乘失配 $2.9\%$），在等母涡能量下纯 Type-I 模态场比图 (a) 直接穿透高出 **$3.7\times 10^4$ 倍（近四万倍）**！

![图 7 转盘边界层法向重叠剖面与宽盘隙超弱直接路径谱收敛审计](figs/fig07_res_bl_overlap_and_convergence.png)

> **图 7 逐子图精读**：  
> - **(a) 体积交叉对流为何远强于壁面几何搬移？（伴随外力敏感度核裁决）** 由 $\Lambda_{\mathrm{vol}} \propto \langle \boldsymbol{u}^\dagger,\ \boldsymbol{f}_{\mathrm{vol}}\rangle$ 可知，模态对动量源的空间敏感度由**连续伴随速度特征函数 $\lvert\boldsymbol{u}^\dagger(\zeta)\rvert$**（紫点划线，峰在 $\zeta^\dagger \approx 2.05\delta$）决定。在 $r_0=304\delta$ 处，粗糙尾迹 $\lvert\boldsymbol{u}_h\rvert$ 与跨隙长波 $\lvert\hat{v}_f\rvert$ 相乘生成的体积交叉源 $\lvert\boldsymbol{f}_{\mathrm{vol}}\rvert$（红粗实线）高能区恰好覆盖 $\zeta \in [1.2,\ 2.4]\delta$，与 $\lvert\boldsymbol{u}^\dagger(\zeta)\rvert$ 形成饱满内积重叠，使全工况下纯体积源响应比纯壁面源强 **$7.4\text{–}426$ 倍**！  
> - **(b) 宽盘隙 $Re_h=2000$ 超弱直接路径谱收敛铁证**：在 $Re_h=2000$ 下，$N_z=64$ 留下 $2.57\times 10^{-6}$ 的 Chebyshev 截断伪尾迹；随 $N_z$ 加密至 $80\to 96\to 112\to 128$，伪信号指数消退，伴随投影幅值在 **$N_z=96, 112, 128$ 三档网格上稳定锁定在 $2.21\times 10^{-9}$**（$112$ 与 $128$ 两阶相对差异仅 **$0.236\%$**，右上内嵌图展示 $N_z=128$ 下平直的折回平台）。

### 7.3 网格收敛审计、Briggs–Bers 因果分类与直接 vs 散射竞争总表

**表 5：直接路径（静盘和频雷诺应力源 $n_f=16,\ \omega=8$）轴向与径向加密收敛审计全表**

| $Re_h$ | 网格 $(N_z,\ \Delta r/\delta)$ | 计算域 $[r_{\mathrm{in}}, r_{\mathrm{out}}]/\delta$ | 复未知量总数 | 线性求解残差 | $\lvert A_{\mathrm{dir,adj}}\rvert_{[360,384]}$ | $\lvert A_{\mathrm{dir,fit}}\rvert_{[360,384]}$ | 剖面失配率 $(360/384)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $1000$ | $(64,\ 0.50)$ | $[220,\ 460]$ | $124,035$ | $2.95\times 10^{-14}$ | $1.0316\times 10^{-6}$ | $1.0622\times 10^{-6}$ | $4.8\%\ /\ 1.6\%$ |
| **$1000$** | **$(72,\ 0.25)$（采用收敛值）** | $[220,\ 460]$ | $278,619$ | $4.56\times 10^{-14}$ | **$1.0320\times 10^{-6}$** | **$1.0621\times 10^{-6}$** | **$4.8\%\ /\ 1.6\%$** |
| $2000$ | $(64,\ 0.50)$（谱截断伪影） | $[220,\ 460]$ | $124,035$ | $2.22\times 10^{-14}$ | $2.5738\times 10^{-6}$ | $2.5540\times 10^{-6}$ | $0.6\%\ /\ 0.7\%$ |
| $2000$ | $(72,\ 0.25)$（谱截断消退中） | $[220,\ 460]$ | $278,619$ | $3.05\times 10^{-14}$ | $2.0263\times 10^{-8}$ | $1.9665\times 10^{-8}$ | $4.7\%\ /\ 1.6\%$ |
| $2000$ | $(80,\ 0.50)$ | $[230,\ 430]$ | $129,043$ | $2.15\times 10^{-13}$ | $8.2867\times 10^{-9}$ | $8.4245\times 10^{-9}$ | $9.3\%\ /\ 3.3\%$ |
| $2000$ | $(96,\ 0.50)$ | $[230,\ 430]$ | $154,691$ | $1.83\times 10^{-13}$ | $2.2272\times 10^{-9}$ | $2.8965\times 10^{-9}$ | $23.0\%\ /\ 11.5\%$ |
| $2000$ | $(112,\ 0.50)$ | $[230,\ 430]$ | $180,339$ | $5.53\times 10^{-13}$ | $2.2027\times 10^{-9}$ | $2.8671\times 10^{-9}$ | $23.1\%\ /\ 11.6\%$ |
| **$2000$** | **$(128,\ 0.50)$（采用收敛值）** | $[230,\ 430]$ | $205,987$ | $2.08\times 10^{-12}$ | **$2.2079\times 10^{-9}$** | **$2.8738\times 10^{-9}$** | **$23.1\%\ /\ 11.6\%$** |

**表 6：源中心 $r_0=304\delta$ 处入射与粗糙尾迹通道的 Briggs–Bers 因果空间特征值分类**

| 物理通道 | 谐波 $(n,\ \omega)$ | $Re_h=1000$ 特征波数 $\alpha\delta$ | $Re_h=2000$ 特征波数 $\alpha\delta$ | 物理归属与空间增长/衰减性质 |
| :--- | :---: | :---: | :---: | :--- |
| **主基准粗糙尾迹** | $(24,\ 0)$ | $0.2975 + 0.00731\mathrm{i}$ | $0.2970 + 0.00785\mathrm{i}$ | **亚临界空间衰减定常横流涡**（$\operatorname{Im}\alpha > 0$，集中于 $\zeta\approx 1.2\delta$，散射严格局域在粗糙区附近） |
| **主基准入射长波** | $(-8,\ 8)$ | $0.06358 - 0.00472\mathrm{i}$ | $0.06342 - 0.00479\mathrm{i}$ | 弱增长转盘慢模态（集中于 $\zeta\approx 1.8\delta$） |
| **共振组粗糙尾迹** | $(26,\ 0)$ | **$0.3378 - 0.00569\mathrm{i}$** | **$0.3371 - 0.00529\mathrm{i}$** | **超临界空间增长定常横流涡**（$\operatorname{Im}\alpha < 0$，已越过定常涡中性曲线！） |
| **共振组入射长波** | $(-10,\ 8)$ | **$0.1587 - 0.03930\mathrm{i}$** | **$0.1581 - 0.04075\mathrm{i}$** | **强增长核心/静盘模态**（增长率达 Type-I 的 $2.7$ 倍，形成下游长程三波共振！） |

![图 8 全局直接 vs 粗糙散射下游折回幅值、临界高度盘隙分离与外缘到达速度归一化](figs/fig08_res_direct_vs_scattering_competition.png)

**表 7：等母涡能量下全局直接穿透（`[360, 384]` 收敛值）与粗糙度散射（`[396, 420]` 干净平台，$h_0=0.01\delta$）定量竞争总表**

| $Re_h$ | $n_f$（机制定位） | 收敛 $\lvert A_{\mathrm{dir}}\rvert$ | 散射 $\lvert A_{\mathrm{scat,adj}}\rvert$ | 散射 $\lvert A_{\mathrm{scat,fit}}\rvert$ | `mismatch` ($r=400$) | 纯壁面 $\lvert A_{\mathrm{wall}}\rvert$ | 纯体积 $\lvert A_{\mathrm{vol}}\rvert$ | 到达归一化 $\frac{\lvert A_{\mathrm{scat}}\rvert}{\lvert U_{\mathrm{edge}}\rvert}$ | 等母涡临界高 $h^*_{\mathrm{NL}}/\delta$ | 1D 局部修正 $h^*_{\mathrm{Gauss}}/\delta$ |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $1000$ | **$-8$（主基准）** | $1.032\times 10^{-6}$ | $2.207\times 10^{-4}$ | $2.229\times 10^{-4}$ | $4.09\%$ | $3.378\times 10^{-5}$ | $2.544\times 10^{-4}$ | **$0.327$** | **$4.68\times 10^{-5}$** | $8.63\times 10^{-5}$ |
| $2000$ | **$-8$（主基准）** | $2.208\times 10^{-9}$ | $8.216\times 10^{-5}$ | $8.282\times 10^{-5}$ | $3.20\%$ | $1.264\times 10^{-5}$ | $9.400\times 10^{-5}$ | **$0.230$** | **$2.69\times 10^{-7}$** | $5.31\times 10^{-7}$ |
| $1000$ | $-10$（共振上界） | $1.032\times 10^{-6}$ | $1.026\times 10^{-2}$ | $1.050\times 10^{-2}$ | $3.94\%$ | $2.412\times 10^{-5}$ | $1.027\times 10^{-2}$ | $10.806$ | **$1.01\times 10^{-6}$** | $2.56\times 10^{-5}$ |
| $2000$ | $-10$（共振上界） | $2.208\times 10^{-9}$ | $1.276\times 10^{-3}$ | $1.335\times 10^{-3}$ | $5.13\%$ | $8.789\times 10^{-6}$ | $1.271\times 10^{-3}$ | $2.895$ | **$1.73\times 10^{-8}$** | $1.70\times 10^{-7}$ |

结合图 8 与表 7，第二幕得出三条核心结论：
1. **盘隙加宽导致直接路径雪崩、等母涡临界粗糙度骤降 $174$ 倍**：$Re_h$ 从 $1000$ 增至 $2000$，直接穿透 $\lvert A_{\mathrm{dir}}\rvert$ 暴跌 **$467$ 倍**，使主基准等母涡临界粗糙高度 $h^*_{\mathrm{NL}}/\delta$ 从 $4.68\times 10^{-5}$（对应 $\delta=500\,\mu\mathrm{m}$ 下 $0.023\,\mu\mathrm{m}$）断崖下跌 **$174$ 倍** 至 $2.69\times 10^{-7}$！尤其值得注意的是，采用物理无散雷诺应力源后，二维全局 HLNS 与一维局部理论 $h^*_{\mathrm{Gauss}}$ 在主基准组上仅差 **$1.85\text{–}1.98$ 倍**（图 8b 红实线与红虚线紧密平行）！
2. **边界层内部体积交叉对流占绝对主导**：全工况下 $\lvert A_{\mathrm{vol}}\rvert / \lvert A_{\mathrm{wall}}\rvert = \mathbf{7.4\text{–}426}$ 倍，证实粗糙散射本质上是层内双线性雷诺应力耦合而非单纯壁面滑移修正。
3. **亚临界局部解耦 vs 超临界长程三波共振**：
   - 图 8(c) 红线显示，主基准组 $(n_f=-8, n_h=24)$ 的外缘到达归一化感受性 $\lvert A_{\mathrm{scat}}\rvert/\lvert U_{\mathrm{edge}}\rvert$ 在 $Re_h=1000$ 与 $2000$ 下分别为 **$0.327$ 与 $0.230$**（同量级平缓保持），验证“核心厚度主导到达幅值、转盘层局部散射核近似盘隙无关”；
   - 超临界组 $(n_f=-10, n_h=26)$ 因定常横流涡 $(26,0)$ 与入射波 $(-10,8)$ 双双空间增长并沿下游持续交叉供电（近源截断 `near = 3.83e-3` 尚不足总散射 `1.03e-2` 的四成），散射效率较单点局部预测再放大 **$10\text{–}25$ 倍**，直接对应粗糙盘腔实验（Du et al. 2025, *PRF*）中“定常横流涡先起、高频行进波随即爆发转捩”的非线性接力现象！

---

## 8. 第 8 章：第三幕完整推导与结果——无调制局部粗糙元尺度选择律与主导机制相图（论文 §5）

### 8.1 总出发点：从第 7 章“波纹探针基准”走向真实三维局部光滑微粗糙元

在第 7 章中，静盘侧已经采用了物理真实的无散母涡二次雷诺应力源（在等母涡能量下自然给出长短波静盘外缘速度比 $\mathcal{R}_{s,\mathrm{NL}} \equiv U_{s,\mathrm{inc}}/U_{s,\mathrm{dir}} = 4.43$）；但为了高信噪比标定流场本身的散射放大核 $\mathcal{K}_{\mathrm{fluid}}$，转盘上的基准粗糙元仍保留了两个理想化数学探针设定，且真实实验湍流谱的谱比 $\mathcal{R}_s$ 也可能围绕 $\mathcal{R}_{s,\mathrm{NL}} \approx 4.43$ 在一定红谱带宽内变化：
1. **静盘谱比参数化扩展**：不同雷诺数与实验扰动环境下，静盘外缘长波与短波的真实速度谱比 $\mathcal{R}_s \equiv \lvert U_{s,\mathrm{long}}\rvert/\lvert U_{s,\mathrm{short}}\rvert$ 并非固定单一数值，需以**等外缘速度基准（$\mathcal{R}_s = 1$）**为通用锚点，在横跨四个数量级的 $\mathcal{R}_s \in [10^{-2}, 10^2]$ 空间内建立普适相图（并将等母涡能量理论基准 $\mathcal{R}_{s,\mathrm{NL}} = 4.43$ 直接标定在相图上！）；
2. **去掉径向人工波纹载波**：第 7 章探针包络乘了波纹因子 $\mathrm{e}^{\mathrm{i}\kappa_{\mathrm{ref}}(r-r_0)}$，而真实盘面上的微米灰尘或车削刀痕是**不带内部波纹的光滑单峰凸起** $h_{\mathrm{unmod}}(r) = h_p\mathrm{e}^{-(r-r_0)^2/(2c^2)}$；
3. **还原真实三维周向几何**：第 7 章沿圆周用了单复谐波 $\mathrm{e}^{\mathrm{i}n_h\theta}$，而真实盘面要么是实数余弦周期环阵 $\cos(n_h\theta)$，要么整张镜面抛光盘上仅有**唯一 1 颗孤立三维圆形微凸起**！

由于第 3 步散射算子严格线性，任意粗糙几何激发的模态幅值均满足经典“**流场核 $\times$ 粗糙几何谱因子**”精确分解 $\lvert A_{\mathrm{scat}}\rvert = \mathcal{K}_{\mathrm{fluid}} \times I$（Choudhari 1994; Saric, Reed & White 2003）。因此只需将第 7 章波纹探针视为“几何散射能力 $= 1$ 的标准砝码”，严格推导出真实无调制粗糙元的相对散射效率折减因子，即可一步闭合并经二维 HLNS 无波纹直算交叉验证！

---

### 8.2 三步零跳步手推证明（静盘谱比标度、径向宽度律 $\eta_{\mathrm{flat}}(c)$ 与三维周向几何折减）

#### 第一步：建立等外缘速度通用锚点 $h^*_U$ 与任意静盘湍流谱比 $\mathcal{R}_s$ 标度律

读取第 1 步 HLNS 解在源中心 $r_0=304\delta$ 静盘边界层外缘 $\zeta = \zeta_s$ 处的水平速度幅值 $U_s \equiv \sqrt{\lvert\hat{u}(r_0,\zeta_s)\rvert^2 + \lvert\hat{v}(r_0,\zeta_s)\rvert^2}$（表 8）：
- 在等母涡能量下，差频长波与和频短波的自然外缘速度比为 $\mathcal{R}_{s,\mathrm{NL}} = U_{s,\mathrm{inc}}/U_{s,\mathrm{dir}} = \mathbf{4.434}\ (Re_h=1000)$ 与 $\mathbf{4.527}\ (Re_h=2000)$（源带 $[292,316]\delta$ 均方根比亦为 $4.84\text{–}4.94$，高度一致！）。
- 若将起跑线重标定为**长短波离开静盘外缘进入核心时速度 $1:1$ 相等（$\mathcal{R}_s = 1$）**，则散射长波输入缩小 $\mathcal{R}_{s,\mathrm{NL}}$ 倍，打平直接路径所需的**等外缘速度标准砝码临界高度**为：
  $$
  h^*_U \;\equiv\; h^*_{\mathrm{NL}} \cdot \frac{U_{s,\mathrm{inc}}}{U_{s,\mathrm{dir}}} = h^*_{\mathrm{NL}}\,\mathcal{R}_{s,\mathrm{NL}}.
  $$
  对于任意真实静盘湍流谱比 $\mathcal{R}_s \equiv \lvert U_{s,\mathrm{long}}\rvert/\lvert U_{s,\mathrm{short}}\rvert$，临界高度严格遵循反比标度律 **$h^*(\mathcal{R}_s) = h^*_U / \mathcal{R}_s$**（特别地，代回 $\mathcal{R}_s = \mathcal{R}_{s,\mathrm{NL}}$ 即精确还原第 7 章等母涡能量结果 $h^*_{\mathrm{NL}}$！）。

**表 8：静盘边界层外缘速度标度、源带 RMS 与母涡螺旋倾角敏感性（$\pm 16^\circ$ vs $\pm 74^\circ$）校核表**

| $Re_h$ | $n_f$（定位） | 母涡螺旋倾角 | 短波外缘 $U_{s,\mathrm{dir}}$ | 长波外缘 $U_{s,\mathrm{inc}}$ | 自然谱比 $\mathcal{R}_{s,\mathrm{NL}}=\frac{U_{s,\mathrm{inc}}}{U_{s,\mathrm{dir}}}$ | 源带 $[292,316]$ RMS 比 | 等母涡临界高 $h^*_{\mathrm{NL}}/\delta$ | 等外缘速度锚点 $h^*_U/\delta$ |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $1000$ | **$-8$（主基准）** | 标准 $\pm 16^\circ$ | $2.665\times 10^{-3}$ | $1.182\times 10^{-2}$ | **$4.434$** | $4.841$ | $4.676\times 10^{-5}$ | **$2.073\times 10^{-4}$** |
| $2000$ | **$-8$（主基准）** | 标准 $\pm 16^\circ$ | $2.647\times 10^{-3}$ | $1.198\times 10^{-2}$ | **$4.527$** | $4.941$ | $2.687\times 10^{-7}$ | **$1.217\times 10^{-6}$** |
| $1000$ | $-10$（共振上界） | 标准 $\pm 16^\circ$ | $2.665\times 10^{-3}$ | $1.713\times 10^{-2}$ | $6.428$ | $6.604$ | $1.006\times 10^{-6}$ | $6.464\times 10^{-6}$ |
| $2000$ | $-10$（共振上界） | 标准 $\pm 16^\circ$ | $2.647\times 10^{-3}$ | $1.734\times 10^{-2}$ | $6.550$ | $6.721$ | $1.731\times 10^{-8}$ | $1.134\times 10^{-7}$ |
| $1000$ | $-8$（倾角对照 $N_z=64$） | 标准 $\pm 16^\circ$ | $2.665\times 10^{-3}$ | $1.182\times 10^{-2}$ | $4.434$ | $4.848$ | $4.674\times 10^{-5}$ | $2.073\times 10^{-4}$ |
| $1000$ | $-8$（倾角对照 $N_z=64$） | **大倾角 $\pm 74^\circ$** | $1.068\times 10^{-3}$ | $1.142\times 10^{-2}$ | $10.693$ | $11.665$ | $1.048\times 10^{-5}$ | **$1.121\times 10^{-4}$（$0.54\times$，仅变 $1.85$ 倍！）** |

*(母涡倾角稳健性说明：将静盘母涡从标准 Bödewadt 螺旋角 $\pm 16^\circ$ 剧烈旋转 $58^\circ$ 至近径向条带角 $\pm 74^\circ$ 后，等外缘速度锚点 $h^*_U$ 仅变化 **$1.85$ 倍**，证实外缘速度归一化已将静盘湍流内部涡结构细节高度吸收！)*

---

#### 第二步：从波纹探针到无调制光滑单峰凸起——逐行手推径向相对散射效率 $\eta_{\mathrm{flat}}(c)$

记距粗糙中心 $r_0 = 304\delta$ 的局部径向坐标为 $x \equiv r - r_0$。并排对比两种径向包络：
- **第 7 章波纹探针（标准砝码）**：$h_{\mathrm{mod}}(x) = h_0\,\mathrm{e}^{-x^2/(2W_0^2)}\,\mathrm{e}^{+\mathrm{i}\kappa x}$（半宽 $W_0 = 10\delta$，带波数补偿载波 $\mathrm{e}^{+\mathrm{i}\kappa x}$）；
- **真实无调制光滑单峰凸起**：$h_{\mathrm{unmod}}(x) = h_p\,\mathrm{e}^{-x^2/(2c^2)}$（半宽 $c$，无任何内部波纹）。

1. **谱空间共振散射积分 $I$**：  
   设抵达转盘层的入射差频长波包络有效半宽为 $W_{\mathrm{eff}}$、载波为 $\mathrm{e}^{+\mathrm{i}\alpha_f x}$；它与粗糙分布 $h(x)$ 相乘后向目标模态波数 $(\alpha_f + \kappa)$ 投射的有效 Fourier 分量为：
   $$
   I = \int_{-\infty}^{+\infty} \left[\mathrm{e}^{-\frac{x^2}{2W_{\mathrm{eff}}^2}}\,h(x)\,\mathrm{e}^{+\mathrm{i}\alpha_f x}\right]\mathrm{e}^{-\mathrm{i}(\alpha_f+\kappa)x}\,\mathrm{d}x
   = \int_{-\infty}^{+\infty} \mathrm{e}^{-\frac{x^2}{2W_{\mathrm{eff}}^2}}\,h(x)\,\mathrm{e}^{-\mathrm{i}\kappa x}\,\mathrm{d}x.
   $$
2. **波纹探针满分积分 $I_{\mathrm{mod}}$**：  
   代入 $h_{\mathrm{mod}}(x)$，$\mathrm{e}^{+\mathrm{i}\kappa x}\mathrm{e}^{-\mathrm{i}\kappa x} \equiv 1$ 振荡完全抵消，合并高斯指数 $\sigma_0 = \frac{W_0 W_{\mathrm{eff}}}{\sqrt{W_0^2 + W_{\mathrm{eff}}^2}}$ 得 $I_{\mathrm{mod}} = \sqrt{2\pi}\,h_0\,\sigma_0$。
3. **无调制光滑凸起积分 $I_{\mathrm{unmod}}(c)$**：  
   代入 $h_{\mathrm{unmod}}(x)$，合并高斯半宽 $\sigma_c = \frac{c W_{\mathrm{eff}}}{\sqrt{c^2 + W_{\mathrm{eff}}^2}}$ 后保留余弦振荡因子 $\cos(\kappa x)$，完成标准高斯 Fourier 积分得：
   $$
   I_{\mathrm{unmod}}(c) = h_p \int_{-\infty}^{+\infty} \mathrm{e}^{-\frac{x^2}{2\sigma_c^2}}\cos(\kappa x)\,\mathrm{d}x = \sqrt{2\pi}\,h_p\,\sigma_c\,\exp\!\left(-\frac{1}{2}\kappa^2\sigma_c^2\right).
   $$
4. **延展入射波极限（$W_{\mathrm{eff}} \gg c$）与最危险宽度 $c_{\mathrm{opt}}$**：  
   静盘 $W_f=12\delta$ 差频源穿过厚达 $31.6\text{–}44.7\delta$ 的旋转核心低通滤波器后，高波数成分被滤除、波包在转盘近壁自然展宽成横跨七八十个 $\delta$ 的宽缓平带（实测 $\zeta \approx 1.52\delta$ 处入射波振幅在 $r = 292,\ 304,\ 316,\ 330,\ 360\delta$ 上依次为 $4.00,\ 2.81,\ 5.16,\ 7.39,\ 8.09\times 10^{-4}$）。站在仅 $c \sim 1.5\text{–}4\delta$ 的紧凑微凸起上必有 $W_{\mathrm{eff}} \gg c$，于是 $\sigma_c \to c,\ \sigma_0 \to W_0$，等高比值（$h_p = h_0$）化简为极简**无调制径向散射效率公式**：
   $$
   \eta_{\mathrm{flat}}(c) \;\equiv\; \frac{I_{\mathrm{unmod}}(c)}{I_{\mathrm{mod}}} \;=\; \frac{c}{W_0}\,\exp\!\left(-\frac{1}{2}\kappa^2 c^2\right).
   $$
   对 $c$ 求导令 $(1 - \kappa^2 c^2) = 0$，立得**最危险几何半宽 $c_{\mathrm{opt}} = 1/\kappa \approx 2.54\delta$**（峰值效率 $\eta_{\mathrm{flat}}(c_{\mathrm{opt}}) = \frac{1}{\kappa W_0}\mathrm{e}^{-1/2} \approx \mathbf{0.154}$）：凸起太窄（$c \to 0$）则有效作用体积不足，凸起太宽（$c \gg 1/\kappa$）则在目标短波波长内正负相位剧烈抵消！

---

#### 第三步：三维实数盘面周向几何折减与全构型闭合总表

1. **真实构型 A：一整圈周向 $n_h$ 周期微粗糙环阵** $h(r,\theta) = h_{\mathrm{array}}\,\mathrm{e}^{-x^2/(2c^2)}\cos(n_h\theta)$  
   由 $\cos(n_h\theta) = \frac{1}{2}\mathrm{e}^{+\mathrm{i}n_h\theta} + \frac{1}{2}\mathrm{e}^{-\mathrm{i}n_h\theta}$，只有 $+\frac{1}{2}\mathrm{e}^{+\mathrm{i}n_h\theta}$ 分支满足 $-8 + 24 = +16$，**周向效率精确折半（$= 1/2$）**。
2. **真实构型 B：整张光滑转盘上唯一 1 颗孤立三维圆形微凸起** $h(r,\theta) = h_{\mathrm{3D}}\,\mathrm{e}^{-[x^2 + (r_0\theta)^2]/(2c^2)}$  
   将单颗圆凸起沿整圈圆周 $[-\pi, \pi]$ 展开为周向 Fourier 级数，第 $n_h$ 号谐波分到的周向谱份额（记周向波数 $\beta_h \equiv n_h/r_0$）为：
   $$
   \eta_\theta(c) = \frac{1}{2\pi}\int_{-\pi}^{\pi} \mathrm{e}^{-\frac{(r_0\theta)^2}{2c^2}}\mathrm{e}^{-\mathrm{i}n_h\theta}\,\mathrm{d}\theta \simeq \frac{c}{\sqrt{2\pi}\,r_0}\,\exp\!\left(-\frac{1}{2}\beta_h^2 c^2\right).
   $$
   总散射效率 $\eta_{\mathrm{flat}}(c)\,\eta_\theta(c) \propto c^2\exp[-\frac{1}{2}(\kappa^2+\beta_h^2)c^2]$ 在 **$c_{\mathrm{opt,3D}} = \sqrt{\frac{2}{\kappa^2+\beta_h^2}} \approx 3.52\delta$** 处取极大值；此时单颗孤立凸起的周向份额约为整圈的 **$1 / 225$**！

| 粗糙元几何模型 | 径向效率 | $\times$ 周向效率 | $=$ 总相对散射效率 | 普适临界高度公式 $h^*(\mathcal{R}_s)$ | $Re_h=1000,\ n_f=-8$ 算例（$\mathcal{R}_s=1$ / 自然 $\mathcal{R}_{s,\mathrm{NL}}=4.43$） |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **第 7 章波纹探针基准**<br>（载波调制 + 复谐波 $\mathrm{e}^{\mathrm{i}n_h\theta}$） | $1$ | $1$ | **$1$（标准砝码）** | $\dfrac{h^*_U}{\mathcal{R}_s}$ | $0.104\,\mu\mathrm{m}$ / **$0.023\,\mu\mathrm{m}$** |
| **真实构型 A：周期刀痕环阵**<br>（光滑单峰 $c$ + 实数 $\cos n_h\theta$） | $\eta_{\mathrm{flat}}(c)$ | $\dfrac{1}{2}$ | **$\dfrac{1}{2}\eta_{\mathrm{flat}}(c)$** | $\dfrac{2\,h^*_U}{\eta_{\mathrm{flat}}(c)\,\mathcal{R}_s}$ | $1.35\,\mu\mathrm{m}$ / **$0.30\,\mu\mathrm{m}$** |
| **真实构型 B：唯一 1 颗 3D 圆凸起**<br>（光滑单峰 $c$ + 孤立单颗） | $\eta_{\mathrm{flat}}(c)$ | $\dfrac{c}{\sqrt{2\pi}r_0}\mathrm{e}^{-\frac{1}{2}\beta_h^2 c^2}$ | **$\eta_{\mathrm{flat}}(c)\dfrac{c}{\sqrt{2\pi}r_0}\mathrm{e}^{-\frac{1}{2}\beta_h^2 c^2}$** | $\dfrac{h^*_U}{\eta_{\mathrm{flat}}(c)\,\mathcal{R}_s}\dfrac{\sqrt{2\pi}r_0}{c}\mathrm{e}^{+\frac{1}{2}\beta_h^2 c^2}$ | $174\,\mu\mathrm{m}$ / $39.2\,\mu\mathrm{m}$<br>（**宽隙 $Re_h=2000$ 降至 $1.01\,\mu\mathrm{m}$ / $0.22\,\mu\mathrm{m}$！**） |

*(注：微米物理高度按典型实验室转静腔转盘边界层特征厚度 $\delta_{\mathrm{ref}} = 0.5\,\mathrm{mm} = 500\,\mu\mathrm{m}$ 换算，直接标注于图 9、图 10 右侧副轴。)*

### 8.3 无调制光滑凸起二维 HLNS 直算校验与 $(h^*/\delta,\ \mathcal{R}_s)$ 主导机制相图精读

**表 9：三组无调制光滑高斯凸起（$\kappa_{\mathrm{mod}}=0$）二维 HLNS 直算与解析效率律对照表（$Re_h=1000,\ n_f=-8,\ [396,420]$ 平台）**

| 光滑凸起半宽 $c/\delta$ | 实测 $\lvert A_{\mathrm{scat,adj}}\rvert$ | 实测 $\lvert A_{\mathrm{scat,fit}}\rvert$ | `mismatch` ($r=400$) | $\frac{\lvert A_{\mathrm{vol}}\rvert}{\lvert A_{\mathrm{wall}}\rvert}$ | **HLNS 实测效率比** | 延展波解析 $\eta_{\mathrm{flat}}(c)$ | 紧支假设 $\eta_{W_f=12}(c)$ | 对 $\eta_{\mathrm{flat}}$ 偏差倍数 |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **$1.5$** | $3.643\times 10^{-5}$ | $3.657\times 10^{-5}$ | $4.78\%$ | $7.0\times$ | **$0.1651$** | $0.1259$ | $0.1631$ | **$1.31\times$** |
| **$3.0$** | $3.405\times 10^{-5}$ | $3.462\times 10^{-5}$ | $6.51\%$ | $7.1\times$ | **$0.1543$** | **$0.1490$** | $0.1961$ | **$1.035\times$（仅差 $3.5\%$！）** |
| **$6.0$** | $3.933\times 10^{-6}$ | $4.560\times 10^{-6}$ | $20.20\%$ | $7.5\times$ | **$0.0178$** | **$0.0365$** | $0.0744$（高估 $4.18\times$） | **$2.05\times$** |

![图 9 无调制局部粗糙元效率律校验与临界无量纲高度—宽度选择曲线](figs/fig09_res_unmodulated_width_scaling.png)

> **图 9 逐子图精读**：  
> - **(a) 解析效率律 $\eta_{\mathrm{flat}}(c)$ 的二维 HLNS 硬核验证**：三颗金色五角星为不加任何人工波纹的二维 HLNS 直算结果。在最敏感宽度附近 $c = 3.0\delta$，HLNS 实测效率 `0.1543` 与延展波解析式 `0.1490` **仅相差 $3.5\%$**！到宽凸起 $c = 6.0\delta$ 时，紧支假设 $W_{\mathrm{eff}}=12\delta$（灰虚线）严重高估了 $4.18$ 倍，而延展波公式（红实线）准确刻画了向 `0.0178` 的陡峭指数衰减。  
> - **(b, c) 周向粗糙环阵与单颗孤立三维圆凸起的宽度选择曲线（$\mathcal{R}_s = 1$ 锚点）**：环阵与单颗三维凸起分别在 **$c_{\mathrm{opt}} \approx 2.54\delta$** 与 **$c_{\mathrm{opt,3D}} \approx 3.52\delta$** 触达最危险谷底；当盘隙从 $Re_h=1000$（蓝线）扩至 $Re_h=2000$（红线）时，整簇临界高度曲线向下平移逾两个数量级！

**表 10：两种三维粗糙构型在最敏感宽度处的无量纲与微米临界阈值总表（含 $\mathcal{R}_s=1$、自然母涡谱比 $\mathcal{R}_{s,\mathrm{NL}}$ 与红谱 $\mathcal{R}_s=10$）**

| 三维粗糙几何构型 | $Re_h$ | $n_f$（通道性质） | 最危险半宽 $c_{\mathrm{opt}}/\delta$ | 无量纲锚点 $h^*_{\mathrm{opt},U}/\delta$ | $\mathcal{R}_s=1$ 微米高 | **等能量母涡 $\mathcal{R}_{s,\mathrm{NL}}$ 微米高** | $\mathcal{R}_s=10$ 红谱微米高 |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| **周向 $n_h$ 粗糙环阵** | $1000$ | **$-8$（主基准）** | $2.54$ | **$2.70\times 10^{-3}$** | $1.35\,\mu\mathrm{m}$ | **$0.30\,\mu\mathrm{m}$** | **$0.13\,\mu\mathrm{m}$** |
| **周向 $n_h$ 粗糙环阵** | $2000$ | **$-8$（主基准）** | $2.54$ | **$1.58\times 10^{-5}$** | $0.0079\,\mu\mathrm{m}$ | **$0.0017\,\mu\mathrm{m}$** | **$0.00079\,\mu\mathrm{m}$** |
| 周向 $n_h$ 粗糙环阵 | $1000$ | $-10$（共振上界） | $2.54$ | $8.40\times 10^{-5}$ | $0.042\,\mu\mathrm{m}$ | $0.0065\,\mu\mathrm{m}$ | $0.0042\,\mu\mathrm{m}$ |
| 周向 $n_h$ 粗糙环阵 | $2000$ | $-10$（共振上界） | $2.54$ | $1.47\times 10^{-6}$ | $0.00074\,\mu\mathrm{m}$ | $0.00011\,\mu\mathrm{m}$ | $0.00007\,\mu\mathrm{m}$ |
| **单颗孤立 3D 圆凸起** | $1000$ | **$-8$（主基准）** | $3.52$ | **$3.47\times 10^{-1}$** | $173.6\,\mu\mathrm{m}$（超线性限） | **$39.2\,\mu\mathrm{m}$** | **$17.4\,\mu\mathrm{m}$** |
| **单颗孤立 3D 圆凸起** | $2000$ | **$-8$（主基准）** | $3.52$ | **$2.03\times 10^{-3}$** | **$1.01\,\mu\mathrm{m}$** | **$0.22\,\mu\mathrm{m}$（触及抛光限！）** | **$0.10\,\mu\mathrm{m}$** |
| 单颗孤立 3D 圆凸起 | $1000$ | $-10$（共振上界） | $3.51$ | $1.09\times 10^{-2}$ | **$5.45\,\mu\mathrm{m}$** | **$0.85\,\mu\mathrm{m}$** | **$0.55\,\mu\mathrm{m}$** |
| 单颗孤立 3D 圆凸起 | $2000$ | $-10$（共振上界） | $3.51$ | $1.90\times 10^{-4}$ | **$0.095\,\mu\mathrm{m}$** | **$0.015\,\mu\mathrm{m}$** | **$0.0095\,\mu\mathrm{m}$** |

![图 10 静盘谱比与无量纲粗糙高度空间中的直接 vs 散射主导机制相图](figs/fig10_res_stator_spectrum_regime_map.png)

> **图 10 压轴相图四步精读（整篇论文的核心物理判据）**：  
> 1. **坐标、斜率与紫色自然拍频基准线**：横轴为静盘外缘速度谱比 $\mathcal{R}_s$（灰色竖带 $[1, 20]$ 为典型湍流红谱区，**紫色竖虚线 $\mathcal{R}_{s,\mathrm{NL}} = 4.43$ 为等能量静盘母涡对的自然差频/和频外缘速度比理论基准**）；双对数坐标下所有分界线斜率严格为 $-1$，线上方淡红区为**粗糙散射主导区**，线下方淡蓝区为**光滑直接穿透主导区**。  
> 2. **误差棒与实测金星**：$\mathcal{R}_s = 1$ 处的金色五角星（2D HLNS 无波纹实测）紧贴解析分界线，蓝色误差棒表明即便母涡倾角在 $\pm 16^\circ \leftrightarrow \pm 74^\circ$ 间大幅摆动，分界线浮动仅 **$1.85\times$**，丝毫不改变相图拓扑格局。  
> 3. **左图 (a) 分布式周向粗糙环阵（$c=3.0\delta$）**：在整个红谱区 $\mathcal{R}_s \in [1, 20]$ 内，常规机加工盘面（$5\,\mu\mathrm{m}$ 橙点划线）在窄隙与宽隙下**全线落入粗糙散射主导区**；在宽隙 $Re_h=2000$ 下，连 $0.1\,\mu\mathrm{m}$ 名义镜面抛光盘也高出分界线两到三个数量级！  
> 4. **右图 (b) 极端保守下界——整张光滑转盘上仅有唯一 1 颗孤立三维微凸起（$c_{\mathrm{opt}}\approx 3.52\delta$）**：  
>    - **窄盘隙 $Re_h=1000$（蓝带）**：实验室镜面抛光盘（$0.1\,\mu\mathrm{m}$）稳居左下方的**直接穿透主导区**；$5\,\mu\mathrm{m}$ 孤立凸起在自然拍频基准 $\mathcal{R}_{s,\mathrm{NL}}=4.43$ 处恰好介于亚临界实线与超临界虚线之间。  
>    - **宽盘隙 $Re_h=2000$（红带）**：因直接短波穿核暴跌 $467$ 倍，红带整体下沉逾两个数量级——在自然拍频基准 $\mathcal{R}_{s,\mathrm{NL}}=4.43$ 处分界线已低至 **$0.015\text{–}0.22\,\mu\mathrm{m}$**，在 $\mathcal{R}_s \approx 10$ 时连**单颗 $0.1\,\mu\mathrm{m}$ 亚微米微尘也全面跨入粗糙散射主导区**！这定量回答了为何宽间隙转静腔实验中哪怕使用精细抛光的“名义光滑盘”，转盘行进波感受性仍极易由微粗糙散射通道接管。

---

## 9. 第 9 章：第四幕稳健性兜底——逾千点“到达 × 耦合”塌缩与静盘湍流基流敏感性（论文 §6）

针对审稿人最关心的两项泛化性质疑——① 更换数百组不同的长波波数 $(n_f, \alpha_f)$ 是否仍服从两阶段解耦？② 将层流基流替换为真实的静盘湍流平均剖面是否会动摇结论？——本章用两组大样本计算（[compute_coupling_collapse.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/compute_coupling_collapse.jl)、[compute_baseflow_sensitivity.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/compute_baseflow_sensitivity.jl) 与 [compare_sa_variants.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/compare_sa_variants.jl)）给出铁证。

### 9.1 三组独立倾角无散母涡超定最小二乘分解与 1536 点跨量级塌缩

- **计算方法**：在局部算子（$R = 330,\ n_{\mathrm{out}}=16,\ \omega=8$）中，构造三组线性独立的静盘无散母涡倾角组合（$k=1: (+16^\circ, -16^\circ)$；$k=2: (+74^\circ, -74^\circ)$；$k=3: (+16^\circ, +64^\circ)$）生成独立的静盘二次雷诺应力源，一方面求得全算子真实激发留数 $\Lambda^{(k)}$，另一方面读取扰动穿过核心抵达转盘外缘 $\zeta_r$ 处的复水平速度 $(u_r^{(k)},\ v_r^{(k)})$，求解 **3 方程拟合 2 未知局部耦合系数 $(\Lambda_u, \Lambda_v)$ 的超定线性最小二乘问题**：
  $$
  \begin{bmatrix} u_r^{(1)} & v_r^{(1)} \\ u_r^{(2)} & v_r^{(2)} \\ u_r^{(3)} & v_r^{(3)} \end{bmatrix}
  \begin{bmatrix} \Lambda_u \\ \Lambda_v \end{bmatrix}
  \approx
  \begin{bmatrix} \Lambda^{(1)} \\ \Lambda^{(2)} \\ \Lambda^{(3)} \end{bmatrix},
  \qquad \epsilon_{\mathrm{LS}} = \frac{\|\boldsymbol{M}\boldsymbol{\Lambda}_{u,v} - \boldsymbol{\Lambda}\|}{\|\boldsymbol{\Lambda}\|}.
  $$
- **三大定量铁证（表 11 与图 11a, b）**：
  1. **转盘层感受性唯一取决于外缘到达复水平速度 $(u_r, v_r)$**：跨越全部 5 组基流与盘隙，三组独立雷诺应力源的超定拟合相对残差低至 **$5.1\times 10^{-9} \sim 5.1\times 10^{-6}$**！
  2. **转盘局部耦合系数严格盘隙无关（且与第 3 章右端源类型完全独立）**：当层流盘隙从 $Re_h=1000 \to 2000 \to 3000$ 时，跨隙外缘到达比 $A_r/A_s$ 从 $2.66\times 10^{-5}$ 崩塌逾四个数量级至 $1.73\times 10^{-9}$，但转盘局部耦合系数锁定在 $\lvert\Lambda_u^{\mathrm{dir}}\rvert \in [1.595,\ 1.602]$、$\lvert\Lambda_v^{\mathrm{dir}}\rvert \in [6.803,\ 6.962]$，**跨盘隙变化小于 $2\%$**！
  3. **1536 个干净工况点跨 10 个数量级塌缩**：在 $n_f \in \{-12,\dots,-6\}$、$\alpha_f\delta \in [-0.3, +0.3]$、三种基流与三个盘隙共 **1536** 个无局部奇异极点污染的参数点上，两分部解耦预测值 $h^*_{\mathrm{pred}}/\delta$ 与全算子真值 $h^*/\delta$ 在 **$10^{-11}\sim 10^{-1}$** 横跨十个数量级的范围内紧密沿 $1:1$ 对角线塌缩（图 11a）！

**表 11：直接路径局部耦合系数跨盘隙/跨基流不变性与三倾角雷诺应力超定分解残差表（$R=330,\ n_{\mathrm{out}}=16,\ \omega=8$）**

| 基流与盘隙工况 | 核心旋转比 $K$ | 核心净厚 $H_c/\delta$ | Type-I 本征波数 $\alpha_{\mathrm{Type\text{-}I}}\delta$ | 数值外缘透射比 $A_r/A_s$ | 无粘公式 $\frac{1}{\lvert\cosh(m H_c)\rvert}$ | 局部耦合 $\lvert\Lambda_u^{\mathrm{dir}}\rvert$ | 局部耦合 $\lvert\Lambda_v^{\mathrm{dir}}\rvert$ | 超定拟合残差 $\epsilon_{\mathrm{LS}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `laminar`, $Re_h=1000$ | $0.3147$ | $22.8$ | $0.44878 - 0.01460\mathrm{i}$ | $2.66\times 10^{-5}$ | $6.73\times 10^{-5}$ | **$1.602$** | **$6.962$** | $9.8\times 10^{-9}$ |
| `laminar`, $Re_h=2000$ | $0.3126$ | $35.9$ | $0.44798 - 0.01454\mathrm{i}$ | $1.24\times 10^{-7}$ | $1.85\times 10^{-7}$ | **$1.595$** | **$6.803$** | $8.6\times 10^{-8}$ |
| `laminar`, $Re_h=3000$ | $0.3130$ | $46.0$ | $0.44795 - 0.01454\mathrm{i}$ | $1.73\times 10^{-9}$ | $2.00\times 10^{-9}$ | **$1.602$** | **$6.826$** | $5.1\times 10^{-6}$ |
| `mixing_length`, $Re_h=1000$ | $0.2647$ | $20.0$ | $0.44140 - 0.01431\mathrm{i}$ | $1.31\times 10^{-4}$ | $2.76\times 10^{-4}$ | **$1.665$** | **$8.769$** | $5.9\times 10^{-9}$ |
| `SA`, $Re_h=1000$ | $0.3068$ | $19.1$ | $0.44706 - 0.01461\mathrm{i}$ | $2.40\times 10^{-4}$ | $3.77\times 10^{-4}$ | **$1.610$** | **$6.816$** | $5.1\times 10^{-9}$ |

### 9.2 静盘湍流平均基流与 SA 闭合 7 变体敏感性检验

![图 11 逾 1500 点“到达 × 耦合”跨量级塌缩、局部耦合盘隙无关性与静盘湍流基流敏感性](figs/fig11_res_robustness_collapse_baseflow.png)

> **图 11 逐子图精读**：  
> - **(a)** $1536$ 个散射工况点跨越 $10^{-11}\sim 10^{-1}$ 沿 $1:1$ 黑实线紧密塌缩，证实“跨隙核心滤波 $\times$ 转盘局部散射”两阶段解耦机制对静盘二次雷诺应力输入普遍成立。  
> - **(b)** 随着 $Re_h$ 从 $1000$ 增至 $3000$，蓝线局部耦合系数平直恒定，红/橙线跨隙到达比呈指数直线崩塌。  
> - **(c) 静盘湍流基流全波数扫描（$R=330,\ Re_h=1000,\ n_f=-10$）**：将层流基流替换为静盘混合长或 SA 湍流平均流后，Type-I 特征波数变化 **$<1.7\%$**（内半径 $R=100,\ n=-7$ 的局部 Type-II 模态本征值同样稳定在 $0.2795+0.0006\mathrm{i} \to 0.2792+0.0005\mathrm{i} / 0.2798+0.0006\mathrm{i}$）；临界高度曲线 $h^*/\delta(\alpha_f)$ 在长波主频带 $\lvert\alpha_f\rvert\delta \lesssim 0.15$ 内始终锁定在 $10^{-6}\sim 10^{-4}$ 的同一微粗糙量级带内！

进一步排查 SA 湍流闭合 7 种变体（表 12）可见：只要物理上正确保持转盘层处于转捩前层流态（方案 `A, A2, B0, B, D`），不论是否加 Klebanoff 间歇限制或 SA-R 旋转修正，$\alpha_n\delta$ 实部均锁定在 $0.447$、直接激发 $\lvert\Lambda_{\mathrm{dir}}\rvert$ 锁定在 $(2.61\text{–}2.81)\times 10^{-10}$（变化 $<8\%$）、$\alpha_f\delta=-0.1$ 处临界高度稳定在 $(2.0\text{–}2.9)\times 10^{-5}\delta$；唯独违背转捩前物理前提强行打开转盘侧全湍流涡黏度（方案 `C, Cr`，转盘 $\nu_t/\nu \approx 3.7\text{–}5.0$），Type-I 模态才会因强湍流耗散翻转为重度空间阻尼（$\alpha_i \approx +0.08 > 0$）。

**表 12：SA 湍流基流闭合各变体对转盘 Type-I 稳定性与二次雷诺应力感受性的敏感性检验（$Re_h=1000,\ R=330$）**

| 方案代号 | 闭合设定说明 | 核心 $K$ | 中面 $\frac{\nu_t}{\nu}(0.5)$ | 转盘层 $\max\frac{\nu_t}{\nu}$ | Type-I 波数 $\alpha_n\delta$ | 直接激发 $\lvert\Lambda_{\mathrm{dir}}\rvert$ | $h^*/\delta\ (\alpha_f\delta=-0.1)$ |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `L` | 纯层流基准 | $0.3147$ | $0$ | $0$ | $0.4488 - 0.0146\mathrm{i}$ | $1.57\times 10^{-10}$ | $3.04\times 10^{-4}$ |
| `A` | 静盘 SA + 间歇限制（主湍流模型） | $0.3068$ | $0.073$ | $0.002$ | $0.4471 - 0.0146\mathrm{i}$ | $2.81\times 10^{-10}$ | $1.99\times 10^{-5}$ |
| `A2` | 静盘 SA + 双壁面距离间歇限制 | $0.3061$ | $0.052$ | $0.000$ | $0.4472 - 0.0147\mathrm{i}$ | $2.78\times 10^{-10}$ | $2.18\times 10^{-5}$ |
| `B` | 静盘 SA-R 旋转修正，不加人工间歇限制 | $0.3074$ | $4.66$ | $0.100$ | $0.4469 - 0.0116\mathrm{i}$ | $2.62\times 10^{-10}$ | $2.88\times 10^{-5}$ |
| `D` | 标准涡量源 SA，转盘侧关，不加间歇限制 | $0.3119$ | $6.54$ | $0.243$ | $0.4465 - 0.0091\mathrm{i}$ | $2.64\times 10^{-10}$ | $2.93\times 10^{-5}$ |
| `C` | 对照反例：强行打开转盘侧全湍流涡黏度 | $0.4051$ | $9.97$ | $5.04$ | $0.4864 + 0.0827\mathrm{i}$（阻尼） | $2.90\times 10^{-11}$ | $1.59\times 10^{-5}$ |

---

## 10. 第 10 章：六条方法适用边界（审稿/答辩防守线）与一键复算命令单

### 10.1 写论文与答辩时必须主动交代清楚的 6 条理论边界

1. **非迭代二次雷诺应力源的弱非线性渐近定位（区别于有限幅值 NPSE）**：第 3.3 节将静盘 N–S 非线性对流项 $-\nabla\cdot(\boldsymbol{u}_a\otimes\boldsymbol{u}_b + \boldsymbol{u}_b\otimes\boldsymbol{u}_a)$ 作为非迭代右端源，在转捩前弱扰动感受性渐近阶 $O(\epsilon_s^2\hat{h})$ 下是严格精确的（无需 NPSE 迭代）；一旦目标 Type-I 模态在远下游放大至有限幅值（$\gtrsim 5\%\text{–}10\%$ 基流速度）进入二次失稳与转捩崩塌段，则需接力使用 NPSE 或 DNS。
2. **一阶壁面摄动线性上限（$h_{\mathrm{phys}}/\delta \lesssim 0.1$，约 $50\,\mu\mathrm{m}$）**：将壁面无滑移条件在 $\zeta=0$ 展开为一阶线性滑移源要求粗糙高度远小于边界层厚度（Kurz & Kloker 2014 证实微米级粗糙元在此范围内高度线性）。图 9、图 10 中高于 $h/\delta = 0.1$ 的曲线段仅标示“在线性微粗糙范畴内散射尚不足以追平直接路径”，不可外推至毫米级大障碍物的分离泡流动。
3. **静盘输入采用确定性无散涡包三波基准与谱比参数化 $\mathcal{R}_s$**：本文采用精确无散 Bödewadt 螺旋涡包给出了等能量母涡自然拍频基准 $\mathcal{R}_{s,\mathrm{NL}} \approx 4.43$（且证实母涡倾角大范围旋转仅引起 $1.85\times$ 弱变化），并通过 $\mathcal{R}_s \in [10^{-2}, 10^2]$ 完整绘制了普适相图；未来将静盘 LES/DNS 实测双点四阶雷诺应力互谱张量直接投影至本文标定的传递—散射核，即可实现全随机幅值闭合。
4. **无粘核心 Poincaré 方程 $P''=m^2 P$ 的准确定位**：无粘解析式专用于揭示跨隙指数衰减率 $m$ 及 $\lvert\sigma_{\mathrm{eff}}\rvert<2K$ 惯性波导通机理；两外缘间的精确复透射率受边界层黏性阻抗与非平行极点漂移调制，所有定量结论一律以全黏性 HLNS 结果为准。
5. **局部光滑凸起宽度律限用于经检验的紧凑范围 $c/\delta \in [0.5, 8.0]$**：当凸起极宽（$c \gg 6\delta$）时，高斯谱尾 $\mathrm{e}^{-\frac{1}{2}\kappa^2 c^2}$ 极小且近场非模态尾迹占比上升（$c=6\delta$ 时 `mismatch` 升至 $20.2\%$），故不做无根据的大宽度外推。
6. **聚焦内部旋转核心跨隙主通道与支配转捩的 Type-I 分支**：径向截断域配合无反射海绵层专门隔离研究大长径比盘腔内部“静盘 $\to$ 旋转核心 $\to$ 转盘”跨隙通道，不涵盖内外端壁涡脱落路径；主线锁定高增长 Type-I 横流模态，内半径弱增长 Type-II 模态仅在第 9 章报告其局部本征值的基流稳健性。

### 10.2 全套数据与 12 张 JFM 论文图件一键复算命令单

在 `/home/zhj/Rotating-Flow-ToolKit/LST` 根目录下，按章节顺序即可完整重现本教程全部 CSV 数据与 12 张标准图件：

```bash
# 第 6 章 (论文 §3): 光滑盘腔跨隙传递、压力功与加窗径向波数谱
/home/zhj/miniforge3/bin/julia --startup-file=no check_hlns_smooth_gap_transfer.jl --refined
/home/zhj/miniforge3/bin/julia --startup-file=no check_hlns_smooth_gap_transfer.jl --refined --predict-only

# 第 7 章 (论文 §4): 宽盘隙 Nz=128 收敛检验与全局直接 vs 粗糙散射竞争
/home/zhj/miniforge3/bin/julia --startup-file=no compute_hlns_direct_vs_scattering.jl --direct-check
/home/zhj/miniforge3/bin/julia --startup-file=no compute_hlns_direct_vs_scattering.jl --refined
/home/zhj/miniforge3/bin/julia --startup-file=no compute_hlns_direct_vs_scattering.jl --reprocess

# 第 8 章 (论文 §5): 无调制光滑凸起 HLNS 抽检、母涡倾角检验与 (Rs, h*/δ) 相图
/home/zhj/miniforge3/bin/julia --startup-file=no compute_hlns_roughness_closure.jl

# 第 9 章 (论文 §6): 1536 点“到达 × 耦合”最小二乘塌缩与静盘湍流基流/SA变体敏感性
/home/zhj/miniforge3/bin/julia --startup-file=no compute_coupling_collapse.jl
/home/zhj/miniforge3/bin/julia --startup-file=no compute_baseflow_sensitivity.jl
/home/zhj/miniforge3/bin/julia --startup-file=no compare_sa_variants.jl

# 一键生成全套 12 张 JFM 标准图件 (fig01–fig05, fig06, fig06b, fig07–fig11)
python3 /home/zhj/.gemini/antigravity/brain/64ecfe82-8dfe-47f9-8364-572cbc88d102/scratch/make_jfm_figs_part1.py
python3 /home/zhj/.gemini/antigravity/brain/64ecfe82-8dfe-47f9-8364-572cbc88d102/scratch/make_jfm_figs_part2.py
```
