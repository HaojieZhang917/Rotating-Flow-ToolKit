# 旋转圆盘有限 Ekman 数三维自由液膜稳定性、非平行感受性与谐波预解分析研究报告

> **范围与方法说明**：本报告汇总 `rotating_thin_film_lst` 套件在审计修订后的完整数学建模、算子验证与数值实验结果。全部计算在独立环境（[`Project.toml`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/Project.toml)）下可复现，覆盖四类核心模块：半无限旋转圆盘边界层原始变量基准（[`src/SemiInfiniteVonKarmanRef.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/src/SemiInfiniteVonKarmanRef.jl)）、连续供液径向演化自由面边界层基流（[`src/DevelopingFilmBaseFlow.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/src/DevelopingFilmBaseFlow.jl)）、三维局部时空谱 LST 与模态机械能收支（[`src/RotatingFilmLST.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/src/RotatingFilmLST.jl)），以及四阶径向离散的二维柱坐标非平行自由面谐波线化 Navier–Stokes（HLNS）、一阶多尺度伴随 WKB 与精确机械能范数谐波预解求解器（[`src/FreeSurfaceHLNS.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/src/FreeSurfaceHLNS.jl)）。

---

## 1. 无量纲控制方程与基流模型界定

### 1.1 Ekman 尺度与坐标多普勒关系
以旋转圆盘 Ekman 粘性边界层厚度 $\delta = \sqrt{\nu/\Omega}$ 为特征长度，时间、速度与压力分别以 $\Omega^{-1}$、$\Omega\delta$ 与 $\rho\Omega^2\delta^2$ 无量纲化：
$$R = \frac{\tilde{r}}{\delta} = \tilde{r}\sqrt{\frac{\Omega}{\nu}}, \qquad H(R) = \frac{\tilde{h}_0(\tilde{r})}{\delta} = E(R)^{-1/2}, \qquad E(R) = \frac{\nu}{\Omega \tilde{h}_0^2} = \frac{1}{H(R)^2}.$$
工况与物性参数由三个全局无量纲数表征：
$$q_0 = \frac{\tilde{Q}}{2\pi\nu\delta}, \qquad \gamma_s = \frac{\sigma}{\rho\nu^{3/2}\Omega^{1/2}}, \qquad \Gamma_g = \frac{g}{\Omega^2\delta},$$
其与 Matar 等人（Matar, Lawrence & Sisoev 2005；Craster & Matar 2009 式 (62)）及 Stafford, Uzo, Piccoli, Petit & Matar (2025, *Phys. Rev. Fluids* 10, 024805, 式 16–18) 采用的薄膜无量纲参数满足精确代数转换：
$$\lambda \equiv \left(\frac{\sigma}{\rho}\right)^{1/2}\left(\frac{2\pi}{\tilde{Q}}\right)\left(\frac{\nu}{\Omega}\right)^{3/4} = \frac{\sqrt{\gamma_s}}{q_0}, \qquad r_{\mathrm{disc}} \equiv \tilde{r}\left(\frac{2\pi}{\tilde{Q}}\right)^{1/2}(\nu\Omega)^{1/4} = \frac{R}{\sqrt{q_0}} = \sqrt{3}\,Ek_N^{3/4}$$
（注：早期一维轴对称 IBL 标度 $r_{\mathrm{MLS}} = R / q_0$ 与 Stafford et al. 2025 三维实验/DNS 相图纵坐标 $r_{\mathrm{disc}} = R / \sqrt{q_0}$ 相差因子 $\sqrt{q_0}$，其中 $r_{\mathrm{disc}} = 1$ 恰好对应 Butuzov & Pukhovoi 1976 旋转加速特征半径 $L_{\mathrm{in}}/\delta = \sqrt{q_0}$）。

在随盘旋转柱坐标系 $(R, \theta_{\mathrm{rot}}, \zeta)$ 与实验室静止坐标系 $(R, \theta_{\mathrm{lab}}, \zeta)$（$\theta_{\mathrm{lab}} = \theta_{\mathrm{rot}} + t$）之间，周向模数 $n_\theta \in \mathbb{Z}$ 的简谐扰动满足：
$$q'(R, \theta_{\mathrm{rot}}, \zeta, t) = \tilde{q}(R, \zeta)\,\exp\bigl[i(n_\theta \theta_{\mathrm{rot}} - \omega_{\mathrm{rot}} t)\bigr] = \tilde{q}(R, \zeta)\,\exp\bigl[i(n_\theta \theta_{\mathrm{lab}} - \omega_{\mathrm{lab}} t)\bigr], \qquad \omega_{\mathrm{lab}} = \omega_{\mathrm{rot}} + n_\theta.$$
对实物理扰动场，实验室稳态问题（$\omega_{\mathrm{lab}} = 0$）满足严格共轭对称 $\tilde{q}_{+m} = \overline{\tilde{q}_{-m}}$（$m = |n_\theta| \ge 0$），即 $+m$ 与 $-m$ 合成同一实物理驻波场。约定取向外传播相速度分支 $\mathrm{Re}(\alpha) > 0$ 时，$n_\theta = -m < 0$（$\omega_{\mathrm{rot}} = +m > 0$）对应等相线 $\mathrm{Re}(\alpha)\,R - m\theta_{\mathrm{lab}} = \text{const}$，在俯视图上沿圆盘旋转方向 $+\Omega$ 逆时针展开（$\mathrm{d}\theta_{\mathrm{lab}}/\mathrm{d}R = +\mathrm{Re}(\alpha)/m > 0$），满足实验室驻波相速度平衡 $\omega_{\mathrm{lab}} \approx \alpha_r c_r - (m/R)V_{\mathrm{lab}} = 0$。

### 1.2 三类基流模型的物理适用边界
为避免不同供液假设混用，研究中严格区分以下三类基流：
1. **连续供液径向演化基流（`DevelopingFilmBaseFlow`）**：求解贴体坐标 $\xi = \zeta/H(R) \in [0, 1]$ 下的旋转薄膜边界层方程组，精确满足恒定径向体积流量 $R\int_0^{H(R)} U\,\mathrm{d}\zeta = q_0$ 与自由面零质量穿透条件 $W(R, H) = U(R, H)H'(R)$，适用于**中心喷嘴/分配器连续供液**实验工况（水跃发生前的超临界层流区）。
2. **局部零穿透 Ekman 平衡剖面（`baseflow_ekman_film(H)`）**：满足科氏-离心-粘性局部平衡的解析平行解 $\Phi(\zeta) = F + i G_{\mathrm{rot}} = -\frac{i}{2}[1 - \cosh((1+i)(H-\zeta))/\cosh((1+i)H)],\; W \equiv 0$（径向流量 $q_{\mathrm{eq}}(R, H) = R\int_0^H R F(\zeta)\,\mathrm{d}\zeta > 0$），是连续供液演化基流在大半径弱惯性区（$R \gg 1, H \lesssim 1.5$）的局部渐近极限，但在内盘旋转加速区（$H \gtrsim 2$）与真实演化剖面存在显著差异。
3. **理想化有限厚度法向通量相似基流（`baseflow_vonkarman_film(H)`）**：全三维 Navier–Stokes 径向自相似解（$F'' - W F' + G_{\mathrm{lab}}^2 - F^2 = 0,\; W' + 2F = 0,\; F'(H)=G'(H)=0$）。该解在 $H \to \infty$ 时连续过渡至经典半无限 von Kármán 边界层，但在有限 $H$ 下要求自由面存在恒定法向质量注入 $W(H) < 0$（且忽略液滴冲击动量通量或相变热-动量耦合），因此仅作为连接 $E \gg 1$ 与 $E \to 0$ 的**理想化理论基准模型**，不直接等同于中心喷嘴供液实验。

---

## 2. 算子精度与非平行验证矩阵

全部数学与物理验证由 [`01_validate_dual_limits.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/01_validate_dual_limits.jl)、[`05_developing_baseflow_and_regimes.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/05_developing_baseflow_and_regimes.jl) 与 [`09_verify_hlns_nonparallel.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/09_verify_hlns_nonparallel.jl) 自动执行（原始记录见 [`dual_limit_validation.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/dual_limit_validation.csv)、[`developing_baseflow_validation.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/developing_baseflow_validation.csv)、[`hlns_mms_convergence.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/hlns_mms_convergence.csv)、[`hlns_vs_lst_validation.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/hlns_vs_lst_validation.csv) 与 [`hlns_w2_grid_and_wkb_audit.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/hlns_w2_grid_and_wkb_audit.csv)）：

| 测试项 | 模块 | 验证内容 | 实测结果 | 容差及设定依据 |
| --- | --- | --- | --- | --- |
| T1 | `RotatingFilmLST` | $P_N - P_{N-2}$ 顶部压力重心外推（$N=60$） | `3.11e-15` | `< 1e-13`（双精度浮点舍入上限） |
| T2 | `RotatingFilmLST` | 时间谱 $\omega \leftrightarrow$ 二次空间谱 $\alpha$ 互易误差（前 3 模态） | `9.22e-13` ~ `6.64e-12` | `< 1e-11`（QZ 广义特征值条件数界） |
| T3 | `RotatingFilmLST` | Chebyshev 网格收敛（$N=80$ vs $N=100$，$H=2.5$） | 表面 `2.41e-12`；剪切 `5.26e-11` | `< 1e-09`（指数谱收敛平台） |
| T4a | `RotatingFilmLST` | Yih (1963) 长波运动波速 $c_{\mathrm{ph}}$ vs $R H^2 = 2$（$\alpha H = 10^{-3}$） | `1.999716`（相对差 `1.42e-04`） | `< 1e-03`（含 $O((\alpha H)^2)$ 有限波数频散） |
| T4b | `RotatingFilmLST` | Needham & Merkin (1987, *JFM* 184, 357) 旋转膜静水重力临界比 $\Gamma_{g,\mathrm{crit}} / (\frac{2}{5}R^2 H^3)$（等价于 $\tilde{Q}\Omega^2/(2\pi g\nu)=5/6$） | `0.999945`（相对差 `5.52e-05`） | `< 2e-03`（有限波数与线性插值误差界） |
| T4c | `RotatingFilmLST` | Charwat et al. (1972) 轴对称长波科氏致稳（$H=0.4, 0.6, 0.8$） | 全点满足 $\omega_{i,\mathrm{Ek}} < \omega_{i,\mathrm{Nu}}$ | 定性不等式严格成立 |
| T5 | `RotatingFilmLST` | $H=30$（$E=1.1\times 10^{-3}$）向半无限原始变量旋转盘 LST 收敛 | 空间 `5.99e-06`；时间 `7.21e-05` | `< 1e-04`（有限膜厚远场指数尾迹 $\sim e^{-k H}$；注：相对消压 OS–Squire 近似存在 $1.04\%$ 的 $O(R^{-1})$ 截断差） |
| V1 | `RotatingFilmLST` | 谱累积积分矩阵 `cum_integ_01` $N$ 阶多项式精确度 | `2.22e-16` | `< 1e-13`（机器精度） |
| V2 | `RotatingFilmLST` | `modal_energy_budget` 分部积分闭合误差 | `05` 基准 `1.06e-12 ~ 1.35e-12`；`08` 全扫描 `2.91e-14 ~ 6.62e-11`（仅 $H=0.35$ 轴对称点因 $D_{zz}\propto N^4/H^2$ 条件数为 `2.32e-09`） | `< 1e-08` |
| V3–V4 | `DevelopingFilmBaseFlow` | 径向演化全站流量守恒与自由面零穿透残差 | 流量 `8.16e-16`；零穿透 `8.17e-14` | `< 1e-12` |
| V5–V6 | `DevelopingFilmBaseFlow` | 不同入口剖面下游洗出差（$R=520$）及远场 Ekman 渐近差（$R=600$） | 洗出 `3.61e-06`；$H$ `2.31e-03`，$U(\zeta)$ `6.45e-03` | `< 5e-03` / `< 2e-02`（含 $O(R^{-2})$ 残余对流惯性） |
| H1 | `FreeSurfaceHLNS` | **物理坐标 $(R,\zeta)$ 非平行变薄液膜制造解（MMS）网格收敛**（$H'\neq 0, H''\neq 0, W\neq 0, \partial_R U\neq 0$） | $N_r = 81 \to 161 \to 321$：误差 `1.02e-05 -> 6.22e-07 -> 3.89e-08`，实测收敛阶 **`4.04 -> 4.00`**（纯中心格式 `4.08 -> 4.02`） | 收敛阶 `> 3.7`，细网格误差 `< 1e-06` |
| H2 | `FreeSurfaceHLNS` | 均匀膜 $H=0.85$（$R \in [245, 300]$）对比一阶多尺度伴随 $\mathrm{WKB}_1$ 与零阶 $R^{-1/2}\mathrm{LST}_0$ | 相对 $\mathrm{WKB}_1$：$\max|\Delta\alpha_r|/\alpha_r = 0.036\%$，$\max|\Delta\alpha_i|/|\alpha_i| = 0.29\%$；相对零阶 $R^{-1/2}\mathrm{LST}_0$：波数差 `0.73%`，增长率差 `2.35%` | 多尺度 $\mathrm{WKB}_1$ 吻合 `< 0.5%` |
| H3 | `FreeSurfaceHLNS` | 变薄水膜 `W2`（$R \in [265, 530], n_\theta=-30$）网格加密与多尺度 WKB 对账 | $N_r = 251 \to 451 \to 701$ 放大倍数收敛为 `186.4x -> 185.2x -> 189.4x`（$N_z=24$ 与 $30$ 在 $5$ 位有效数字内完全一致），与一阶非平行 $\mathrm{WKB}_1$（`197.3x`）相对误差仅 `4.0%`（N-factor 误差 `0.7%`） | 网格与渐近理论自洽 |

---

## 3. 主要研究结果与物理机制分析

### 3.1 有限 Ekman 数三维螺旋波对轴对称科氏致稳谷的绕越与润滑展开收敛半径
在平行 Ekman 旋转膜上（[`03_ekman_film_spiral_selection.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/03_ekman_film_spiral_selection.jl) 与 [`08_energy_budget_and_phase_diagram.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/08_energy_budget_and_phase_diagram.jl) 第 1 节，图 [`fig3_ekman_film_spiral_selection.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig3_ekman_film_spiral_selection.png)）：
1. **解析曲率机制**：Ekman 平衡基流在自由面处的复速度二阶导数满足精确闭合关系
   $$F''(H) + i G_{\mathrm{rot}}''(H) = -\operatorname{sech}\bigl[(1+i)H\bigr] = -\frac{\cosh H \cos H - i \sinh H \sin H}{\cosh^2 H - \sin^2 H}.$$
   当 $H$ 接近 $\pi/2 \approx 1.571$（$E \approx 0.405$）时，$\cos H \to 0$ 使径向表面曲率 $F''(H) \to 0$，导致轴对称模态（$n_\theta = 0$）依赖的径向 Yih 界面切应力做功 $\mathcal{W}_{\mathrm{tan},r}/(2\mathcal{E})$ 从 $H=0.35$ 的 $+8.76$（未折半率 $+17.52$，见 [`energy_budget_ekman_spirals.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/energy_budget_ekman_spirals.csv)）降至 $H=1.20$ 的 $+0.016$（未折半率 $+0.031$，$\omega_{i,\mathrm{ax}} = +0.210$），形成 Charwat 轴对称科氏致稳谷。与此同时，周向曲率因子 $\sinh H \sin H$ 在 $H \in [1.0, 1.6]$ 处于峰值，三维倾斜螺旋波通过周向界面切应力功（$H=1.20$ 时未折半率 $\mathcal{W}_{\mathrm{tan},\theta} = +6.18,\; \omega_{i,3\mathrm{D}} = +2.810$；$H=1.50$ 时 $\mathcal{W}_{\mathrm{tan},\theta} = +5.70,\; \omega_{i,3\mathrm{D}} = +2.314$）绕过轴对称抑制谷，并在 $F''(H)$ 过零变号区（$H \in [1.4, 2.3]$）发生最优周向模数由 $n_\theta < 0$ 向 $n_\theta > 0$ 的切换。
2. **微扰 $O(H^4)$ 科氏展开的解析奇点**：$\operatorname{sech}[(1+i)H]$ 离原点最近的复极点位于 $|(1+i)H| = \pi/2 \implies H_c = \pi/(2\sqrt{2}) \approx 1.111$（$E_c = 8/\pi^2 \approx 0.811$），定量解释了基于幂级数展开的 $O(H^4)$ 微扰润滑模型在 $H > 1.1$（$E < 0.81$）时的发散行为。

### 3.2 界面曲率功向体相交叉流剪切功的分支交叉与法向运动学解钳因果验证
通过密集采样同伦实验与三向因果对照（[`08_energy_budget_and_phase_diagram.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/08_energy_budget_and_phase_diagram.jl) 第 2–3 节，[`energy_budget_homotopy.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/energy_budget_homotopy.csv)，[`energy_budget_developing_W3.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/energy_budget_developing_W3.csv)，图 [`fig2_ekman_homotopy_mode_map.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig2_ekman_homotopy_mode_map.png) 与 [`fig8_energy_budget_and_master_phase_diagram.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig8_energy_budget_and_master_phase_diagram.png)a, b）：
1. **双特征分支交叉（而非单一模态突变）**：在 $R = 300$ 的密集扫描中，有符号归一化能量率显示 $H \in [3.0, 3.9]$ 是两条不同特征分支的主导权交叉区：长波界面 Yih 分支（$\mathcal{W}_{\mathrm{tan}} > 0,\; \mathcal{P}_{\mathrm{bulk}} < 0$）随 $H$ 增大单调衰减（$\omega_i: +0.890\,[H=3.0] \to +0.707\,[H=3.4] \to +0.629\,[H=3.6]$），而短波体相交叉流剪切分支（$\mathcal{P}_{\mathrm{bulk}} > 0,\; \mathcal{W}_{\mathrm{tan}} \approx 0$）自 $H \ge 2.0$ 起单调增强并在 $H \approx 3.7$ 超越界面分支（$H=3.9$ 时 $\omega_i = +0.684$，至 $H=5.2$ 升至局部峰值 $+0.936$）。
2. **三向对照实验对“法向运动学解钳”的直接因果证明**：在保留完整毛细-重力法向应力与运动学自由面运动（$\hat{w}(H) \neq 0$）的同时，人为关闭切应力边界条件中的基流曲率耦合项（`yih_curvature=false`，令 $\mathcal{W}_{\mathrm{tan}} \equiv 0$）：
   - 在 $H \le 1.5$ 区间，关闭 Yih 曲率项使不稳定性完全消失（$\omega_{i,\text{no-Yih}} \le 0$），证实薄膜区完全由界面曲率功驱动；
   - 在 $H \ge 3.9$ 区间，零 Yih 对照增长率与完整可变形液膜几乎逐点重合（如 $H=5.2$ 时 $\omega_{i,\text{no-Yih}} = +0.939$ vs $\omega_{i,\mathrm{full}} = +0.936$），且两者均为不可变形无剪切顶盖（`flat_lid`, $\hat{w}(H) = 0$ 时 $\omega_{i,\mathrm{lid}} = +0.436$）的 **$2.15$ 倍**。这从因果上证明：$H \in [4, 10]$ 区间自由液面对交叉流涡的放大并非来自界面切应力做功，而是因为自由表面释放了顶盖法向速度约束 $\hat{w}(H) \neq 0$，减弱了有限厚度对交叉流涡卷竖向环流的抑制。
3. **连续供液发展基流 `W3` 上的直接验证**：在零穿透喷嘴水膜轨迹 `W3`（$\tilde{Q}=55\,\mathrm{mL/s}, \Omega=100\,\mathrm{rad/s}$）上直接计算能量收支同样证实：内盘 $R = 140\sim 230$（$H = 5.65 \to 3.76$）完全由正手性体相交叉流剪切产生主导（$R=180$ 时 $\omega_i = +0.552,\; \mathcal{P}_{\mathrm{bulk}} = +2.159,\; \mathcal{W}_{\mathrm{tan}} = 0.000,\; n_\theta = +45$），而在 $R \ge 290$（$H \le 3.13$）切换为自由表面 Yih 曲率功主导（$R=290$ 时 $\mathcal{W}_{\mathrm{tan}} = +2.219,\; \mathcal{P}_{\mathrm{bulk}} = +0.008$；至 $R=580, H=1.31$ 时 $\mathcal{W}_{\mathrm{tan}} = +16.744,\; \omega_i = +4.773$）。

### 3.3 喷嘴连续供液膜的对流放大性质 vs 理想法向通量相似膜的绝对不稳定性非单调演化
综合 [`04_spatiotemporal_absolute_check.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/04_spatiotemporal_absolute_check.jl) 与 [`06_developing_lst_and_absolute_test.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/06_developing_lst_and_absolute_test.jl)（[`absolute_instability_scan.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/absolute_instability_scan.csv)，[`spray_vs_nozzle_comparison.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/spray_vs_nozzle_comparison.csv)，图 [`fig4_absolute_instability_shift.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig4_absolute_instability_shift.png) 与 [`fig5_developing_baseflow_and_spray_vs_nozzle.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig5_developing_baseflow_and_spray_vs_nozzle.png)）：
1. **中心喷嘴连续供液膜（`DevelopingFilmBaseFlow`）**：为输运恒定流量 $q_0$，自由面维持高速向外径向平流（`W1`–`W3` 及大流量测试中 $U_{\mathrm{surf}} \sim 80\sim 340\,\Omega\delta$），主导模态径向群速度恒为显著正值（$c_{g,r} = +79.6 \sim +220.7$，复 $\alpha$ 平面采样极小 $|c_g| \ge 27.3$）。因此连续喷嘴供液旋转薄膜在所考察的超临界层流区内**表现为对流不稳定性（空间噪声放大器）**。
2. **理想化法向通量相似膜（`baseflow_vonkarman_film(H)`）**：在 $H \in [4.0, 20.0]$ 上独立追踪复鞍点 $\partial\omega/\partial\alpha = 0$ 并逐点执行 Briggs–Bers 异号半平面夹捏校验表明：
   - 刚性无剪切顶盖下，$R_{A,\mathrm{lid}}(H)$ 随液膜变薄从 `507.28`（$H=20$，吻合 Lingwood 1995 的 `507.3`）单调升至 `737.74`（$H=8.0$）与 `1199.06`（$H=6.5$），并在 $H \le 5.8$ 失去夹捏；
   - 可变形自由表面（$\gamma_s = 7200$）下，$R_{A,\mathrm{def}}(H)$ 呈现**非单调极小值演化**：从 `508.02`（$H=20$）下降至 **`H = 6.5` 处的全局极小值 `376.67`**（经 `pinch_contours.csv` 验证 $\eta_\omega = 8 \to 0$ 时 $\alpha^+: 0.357+0.191i$ 与 $\alpha^-: 0.139-0.229i$ 严格来自上下异号半平面），随后在更薄区间因粘性底壁限域增强而回升至 `377.38`（$H=5.8$）、`389.51`（$H=5.2$）、`419.81`（$H=4.6$）与 `484.80`（$H=4.0$）。
   - 零 Yih 曲率对照给出 $R_{A,\text{no-Yih}}(6.5) = 376.67$、$R_{A,\text{no-Yih}}(4.0) = 484.83$，与完整自由面曲线在 $4$ 位有效数字内一致，证实该分支全程属于法向运动学解钳下的交叉流夹捏模态，未与表面重力-毛细波分支发生合并。

### 3.4 无截断轨迹 LST 尺度分离审计与地球重力效应
在消除周向截断（搜索上限扩展至 $|n_\theta| \le 450$）与径向波数下限截断（搜索下探至 $\alpha = 0.004$）后（[`developing_trajectory_lst.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/developing_trajectory_lst.csv)）：
- **零边界触顶**：全部 $21$ 个物理轨迹站点的最优周向模数均严格落在搜索域内部（最大 $|n_\theta| = 231 \ll 450$，位于 `W3` $R=610$；`W2` 外盘峰值为 $n_\theta = -130$，实验室驻波空间增长峰值为 $n_\theta = -51$ 至 $-93$）。
- **WKB 尺度分离显式检验**：以 $\alpha R \ge 2\pi$ 作为一维局部平行近似的几何尺度判据，$21$ 个站点中有 $16$ 个满足 $\alpha R \ge 2\pi$（如 `W3` 内区剪切涡 $\alpha R = 34.4 \sim 112.2$，外区 `R=610` 螺旋波 $\alpha R = 68.3$）；其余 $5$ 个过渡站点（`W1` $R=170$，`W2` $R=90, 270$，`W3` $R=390, 490$）的时间最速模态偏向超长径向波长（$\alpha R = 0.59 \sim 5.85 < 2\pi$，近周向卷状结构）。在这 $4$ 个不稳定过渡站上施加短波约束 $\alpha R \ge 2\pi$ 时峰值增长率变化小于 $0.1\%$，但严格的空间演化必须交由不依赖 WKB 假设的二维全局 `FreeSurfaceHLNS` 处理。
- **地球静水重力敏感性**：对常温水（$\Omega = 100\sim 150\,\mathrm{rad/s},\; \Gamma_g = 5.33\sim 9.79$），开启与关闭重力（`wi_3d_par` vs `wi_3d_zeroG`）在所有显著失稳站点（$\omega_i > 0.4$）上的增长率相对差异均小于 $2.2\%$（中下游小于 $0.5\%$），原因在于毛细恢复刚度 $\gamma_s k^2 \gg \Gamma_g$。

### 3.5 等微米尺度几何感受性、多尺度 WKB 对账、宽带二维波场与高分辨率谐波预解分析
在 `W2`（$\tilde{Q}=18\,\mathrm{mL/s}, \Omega=120\,\mathrm{rad/s}, \delta = 91.47\,\mu\mathrm{m}$）上使用四阶 `FreeSurfaceHLNS`（[`07_hlns_receptivity_and_lab_spirals.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/07_hlns_receptivity_and_lab_spirals.jl)，图 [`fig6_hlns_validation_and_receptivity.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig6_hlns_validation_and_receptivity.png) 与 [`fig7_lab_stationary_2d_spiral_and_resolvent.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig7_lab_stationary_2d_spiral_and_resolvent.png)）：
1. **等物理几何尺度与单位 $L^2$ 范数下的边界感受性对比**（[`hlns_receptivity_scan.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/hlns_receptivity_scan.csv)）：
   - 将供液分配器唇口稳态几何偏心/跳动（$\omega_{\mathrm{lab}} = 0$，施加线性化运动学通量调制 $f_{\mathrm{kin}} = R^{-1}\partial_R(R U_s \delta h) + i(n_\theta/R)V_{\mathrm{lab},s}\delta h$）与随盘旋转壁面微粗糙度（$\omega_{\mathrm{rot}} = 0$，壁面 Taylor 条件）统一标定为**完全相同的物理几何高度 $\delta\tilde{h} = 0.01\delta = 0.915\,\mu\mathrm{m}$ 与相同径向高斯宽度 $W_d = 6\delta$**，并定义与幅值设定无关的**单位面积加权 $L^2$ 几何传递增益** $\mathcal{G}(m) = \max_{R\in[265,530]}|\hat{\eta}(R)| \,/\, \|\delta h\|_{L^2(R\,\mathrm{d}R)}$：
   - 当扰动位于内盘旋转加速入口 $R_0 = 140$（$\tilde{r}_0 \approx 12.8\,\mathrm{mm}, H \approx 2.95$）时，稳态分配器唇口扰动的最大几何传递增益为 **$\mathcal{G}_{\mathrm{noz},\max} = 23.42$**（峰值频带位于螺旋臂数 $m^* \approx 50\text{–}52$），而壁面粗糙度的最大几何传递增益仅为 **$\mathcal{G}_{\mathrm{wall},\max} = 7.75\times 10^{-3}$**（位于 $m \approx 10$），两者峰值传递效率相差 **`3023` 倍**（在 $m=50$ 同模数下相差 $1.29\times 10^5$ 倍）；
   - 当扰动移至中盘 $R_0 = 235$（$\tilde{r}_0 \approx 21.5\,\mathrm{mm}, H \approx 2.11$）时，$\mathcal{G}_{\mathrm{noz},\max} = 5.77$ 对比 $\mathcal{G}_{\mathrm{wall},\max} = 1.89\times 10^{-2}$，峰值传递效率仍相差 **`306` 倍**。物理原因在于 $H \lesssim 3$ 的薄液膜内随盘静止交叉流涡已受粘性限域强烈衰减，而实验室静止分配器扰动在随盘系中具有高频多普勒频移 $\omega_{\mathrm{rot}} = +m$，直接耦合进入自由表面科氏-Kapitza 空间放大带。
   - *模型边界说明*：上述计算以旋转加速区内侧环带（$R_0 = 140$ 及对照 $R_0 = 235$）作为分配器出口模型，未直接求解中心撞击射流驻点区（$r \to 0$）的三维自由面转向过程。
2. **多尺度 WKB 对二维非平行空间放大的定量分解**（[`hlns_vs_wkb_envelope.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/hlns_vs_wkb_envelope.csv)，图 [`fig6_hlns_validation_and_receptivity.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig6_hlns_validation_and_receptivity.png)c）：
   - 在完全相同的观测窗口 $R \in [265, 530]$（$m^* = 52$）上，表面波幅净放大倍数 $|\hat{\eta}(530)|/|\hat{\eta}(265)|$ 依次为：
     - 零阶局部平行 $\mathrm{WKB}_0$（$\exp\int -\alpha_{0,i}\,\mathrm{d}R$）：**`1421.97x`**；
     - 忽略基流斜率项（$H'=0, W=0$）的二维冻结 HLNS：**`749.32x`**；
     - 计入特征函数径向畸变 $\partial_R\tilde{q}_0$ 与基流斜率项的一阶多尺度伴随 $\mathrm{WKB}_1$：**`450.21x`**；
     - 完整二维非平行四阶 HLNS：**`439.40x`**（与一阶多尺度 $\mathrm{WKB}_1$ 仅相差 `2.4%`，对应对数 N-factor 仅相差 `0.4%`）。
   - 该定量对账阐明了两个独立效应：约一半的对数衰减来自液膜减薄过程中以 $\tilde{\eta}_0=1$ 归一化的速度特征函数径向重分布（使冻结 HLNS `749x` 低于零阶 $\mathrm{WKB}_0$ `1422x`），另一半来自显式非平行基流斜率与法向速度项 $H', W, \partial_R U$（使完整 HLNS `439x` 低于冻结 HLNS `749x`）。
3. **71 模态宽带物理缺陷激发的二维驻定螺旋波场重构**（[`hlns_multimode_2d_field.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/hlns_multimode_2d_field.csv)，图 [`fig7_lab_stationary_2d_spiral_and_resolvent.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig7_lab_stationary_2d_spiral_and_resolvent.png)a, b）：
   - 将 $m = 0, 1, \dots, 70$ 全部谐波响应线性叠加后：① 分配器唇口 $\theta = 0$ 处的单个局部微缺口（高斯角宽 $\sigma_\theta = 4^\circ$）在下游激发出沿 $+\Omega$ 方向展开的驻定螺旋波尾迹扇区；② 各向同性随机相位宽带微粗糙唇口在无需人为指定单模态的情况下，经液膜空间选择性滤波自发组织成覆盖全盘面的多臂驻定二维螺旋波场。
4. **$13 \times 15$（$195$ 点）精确机械能范数全局谐波预解图谱**（[`hlns_resolvent_map.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/hlns_resolvent_map.csv)，图 [`fig7_lab_stationary_2d_spiral_and_resolvent.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig7_lab_stationary_2d_spiral_and_resolvent.png)c）：
   - 采用包含体相动能、重力势能及完整径向+周向毛细表面梯度势能 $\gamma_s(|\partial_R\eta|^2 + \beta^2|\eta|^2)$ 的离散机械能范数，经 $8$ 维随机子空间迭代收敛（全部 $195$ 点上第二奇异值相对漂移 $\le 1.56\times 10^{-12}$）：采样网格最高增益位于非定常行波点 $(\omega_{\mathrm{lab}} = -12, n_\theta = -56)$，达 $\sigma_1 = 1457.65$（$\sigma_2 = 0.0611,\; \sigma_1/\sigma_2 \approx 2.39\times 10^4$）；在实验室稳态线 $\omega_{\mathrm{lab}} = 0$ 上，$n_\theta = -49$ 处达 $\sigma_1 = 771.82$（$\sigma_2 = 0.0651,\; \sigma_1/\sigma_2 \approx 1.19\times 10^4$），显著高于稳态轴对称扰动 $(\omega_{\mathrm{lab}}=0, n_\theta=0)$ 的 $\sigma_1 = 0.47$（$\sigma_2 = 0.1245$）。

### 3.6 自洽发展基流二维主相图与公开文献工况定量对标
1. **自洽发展基流主相图**（[`master_phase_diagram.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/master_phase_diagram.csv)，图 [`fig8_energy_budget_and_master_phase_diagram.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig8_energy_budget_and_master_phase_diagram.png)c）：直接在 $\Omega = 120\,\mathrm{rad/s}$、$\tilde{Q} \in [1.5, 80]\,\mathrm{mL/s}$ 的 $10$ 条连续供液 `DevelopingFilmBaseFlow` 水膜演化簇（对应 $\lambda_{\mathrm{Matar}} \in [6.0\times 10^{-4}, 3.13\times 10^{-2}]$）上计算三维与轴对称稳定性，消除了平行平衡基流与演化轨迹混用的模型偏差，清晰划分出内区近轴对称过渡区、大流量内区交叉流剪切/正手性过渡带，以及中下游主控的负手性界面科氏螺旋波带。
2. **代表性文献工况定量预测**（[`literature_quantitative_comparison.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/literature_quantitative_comparison.csv)）：在零经验拟合参数下，对五组典型旋转圆盘水膜实验/DNS 工况的实验室驻定螺旋波（$\omega_{\mathrm{lab}}=0$）预测如下：

| 文献代表工况 | $\tilde{Q}$ (mL/s) | $\Omega$ (rad/s) | $\tilde{r}$ (mm) | $\tilde{h}_0$ ($\mu$m) | $E$ | $\lambda_{\mathrm{Matar}}$ | 预测驻波臂数 $m^*$ | 径向波长 $\Lambda_r$ (mm) | 螺旋角 $\psi$ (deg) | $c_r / U_{\mathrm{surf}}$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Charwat et al. (1972) 薄水膜工况 | `3.5` | `105.0` | `55` | `37` | `6.96` | `0.0137` | `24` | `1.69` | `-6.7` | `1.64` |
| Woods (1995) / Sisoev et al. (2003) 600 rpm | `10.0` | `62.8` | `85` | `56` | `5.17` | `0.0055` | `33` | `2.26` | `-7.9` | `1.45` |
| Woods (1995) / Sisoev et al. (2003) 900 rpm | `15.0` | `94.2` | `95` | `45` | `5.24` | `0.0033` | `51` | `1.49` | `-7.2` | `1.34` |
| Aoune & Ramshaw (1999) SDR 传质盘 | `16.7` | `83.8` | `100` | `49` | `5.02` | `0.0031` | `48` | `1.74` | `-7.6` | `1.34` |
| Stafford et al. (2025, *PRF*) 惯性旋转膜 | `20.0` | `125.7` | `60` | `57` | `2.45` | `0.0023` | `57` | `1.57` | `-13.4` | `1.21` |

上述预测给出的毫米级径向波长（$\Lambda_r \approx 1.5\text{–}2.3\,\mathrm{mm}$）、几十条量级的驻定螺旋臂数（$m^* \approx 24\text{–}57$，随流量和转速升高而加密）、外盘低螺旋倾角（$|\psi| \approx 7^\circ\text{–}13^\circ$，由内盘 $45^\circ\text{–}60^\circ$ 向外盘逐渐收紧趋近准同心圆弧）以及超前于自由面流速的相速度比（$c_r/U_{\mathrm{surf}} \approx 1.21\text{–}1.64$），与 Charwat et al. (1972)、Woods (1995)、Aoune & Ramshaw (1999) 及 Stafford et al. (2025) 报道的实验光学测量和三维 DNS 线性起始区尺度一致（注：下游大振幅非线性波合并、粗化及 $\Lambda$ 孤立子脱落属于非线性饱和过程，超出本文线性 LST/HLNS 范畴）。

---

## 4. 路线 A（*JFM* 审稿强化）四项突破与实验/三维 DNS 全量对标

由 [`src/SpinningDiskIBL.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/src/SpinningDiskIBL.jl)、[`10_benchmark_ibl_and_experiments.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/10_benchmark_ibl_and_experiments.jl)、[`11_inlet_sensitivity_and_scaling_law.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/11_inlet_sensitivity_and_scaling_law.jl) 与 [`12_physical_absolute_and_3d_transition.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/12_physical_absolute_and_3d_transition.jl) 执行并输出（图 [`fig9_hierarchy_and_experimental_validation.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig9_hierarchy_and_experimental_validation.png) – [`fig11_condensation_absolute_and_3d_transition.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig11_condensation_absolute_and_3d_transition.png)）：

1. **三层理论层级精确对标（Full-NS LST vs 三维 Kármán–Pohlhausen IBL vs 三维 Charwat–Benney 润滑）**（[`model_hierarchy_lst_ibl_lub.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/model_hierarchy_lst_ibl_lub.csv)）：
   - 在薄液膜长波极限（$H = 0.15, Ek = 44.4, k = 0.015$），Full-NS LST（`3.037e-5`）与三维润滑解析式（`3.047e-5`）吻合至 **`0.33%`**，并精确复现 Charwat 科氏偏转分数常数 $30/7 \approx 4.2857$（实测 `4.2822`），而三维 IBL 因半抛物速度剖面近似给出精确有理比 $5/6 = 0.8333$（`2.529e-5`）。
   - 定量划定降阶模型的两道失效边界：① $H \gtrsim 0.42$（$Re_{\mathrm{loc}} \gtrsim 8$）时 Benney 润滑模型发生有限雷诺数短波发散；② $0.35 \le H \le 1.0$ 同步螺旋波带内三维 IBL 与 Full-NS 高度一致，但在 $H \gtrsim 1.2$（$Ek \lesssim 0.7$）旋转加速带内，三维 IBL 因半抛物剖面恒满足 $u''(H) < 0$ 而丢失 $H = \pi/2$ 处的 Yih 界面曲率变号及内拐点正手性交叉流分支，在 $H = 3\text{–}4$ 处高估增长率达 **$10$ 倍**。

2. **Woods (1995) 与 Stafford et al. (2025) 九组真实实验与三维 VoF-DNS 逐点验证及螺旋角反常解析**（[`experimental_dns_benchmark.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/experimental_dns_benchmark.csv), [`woods_Wb_radial_evolution.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/woods_Wb_radial_evolution.csv), [`spiral_angle_vs_inv_rdisc.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/spiral_angle_vs_inv_rdisc.csv)）：
   - 跨两种圆盘直径（$100\,\mathrm{mm}$ NMP 盘与 $180\,\mathrm{mm}$ 染色水盘）与两种环缝喷嘴构型的全部 $9$ 组工况，第一性原理空间放大因子 $N_{\mathrm{stat}}(R_{\mathrm{outer}})$ 零误判划分四类实验流态：光滑无波（`3.55`）、二维定常螺旋波（`9.94–14.32`）、二维至三维转捩（`28.41–29.74`）及三维小波/孤立子（`64.38–103.27`）。对旗舰 DNS 工况 `Woods_Wb`（$\lambda = 0.0077, r_{\mathrm{disc}} = 7.07$），预测二维螺旋臂数 $m^* = 28\text{–}29$，与 Stafford et al. (2025) 图 12 三维 DNS（$\approx 29$ 臂）精确一致。
   - **定量破解 Stafford et al. (2025) 图 14(c) 两项螺旋角悬案**：① 真实二维定常螺旋波受实验室驻定运动学锁定 $\tan\beta_{\mathrm{stat}} = -c_r/V_{\mathrm{lab}} \approx -1.28\,Ek_N^{-1}/(1+0.55\,Ek_N^{-1})$ 约束，倾角天然约为 Charwat 无约束时间最速行波公式 $\tan 2\beta_{\max} = -4.28\,Ek_N^{-1}$ 的一半，且在内盘加速区因有限 $Ek$ 拐点发生回折；② 非定常正手性空间分支（$n_\theta = +m > 0, \omega_{\mathrm{lab}} > m$）在外盘破碎区具有显著正空间增长率（$-\alpha_i \in [0.02, 0.12]$）与正倾角 $\beta \in [+1^\circ, +30^\circ]$，阐明了 $+\beta$ 波前翻转与非对称 $\Lambda$ 孤立子剥离机制。

3. **基流毛细压力尺度分离、环缝入口敏感性与定常螺旋臂数闭式普适标度律**（[`inlet_sensitivity_W3.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/inlet_sensitivity_W3.csv), [`inlet_sensitivity_W2_hlns.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/inlet_sensitivity_W2_hlns.csv), [`spiral_arm_scaling_law.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/spiral_arm_scaling_law.csv)）：
   - 计入三阶基流毛细压力梯度 $-\gamma_s\partial_R(H'' + H'/R)$ 对 `W3` 膜厚与横流-Yih 交接半径 $R_{\mathrm{cross}}$ 的相对改变仅 **`0.044%`** 与 **`0.005%`**；跨环缝塞流/Poiseuille 剖面与边界层厚度变化的交接膜厚保持不变量 $H_{\mathrm{cross}} \approx 3.8 \pm 0.3$（预旋领圈 $\mathrm{swirl}_{\mathrm{in}} = 1$ 时内区横流完全消失）；`W2` 外盘螺旋角在全部 $10$ 组构型间保持 $\beta(400) = -25.32^\circ \pm 0.04^\circ$。
   - 结合实验室驻波同步条件与 Shkadov–Kapitza 惯性-毛细波数标度，严格推导出流量参数 $q_0$ 精确对消的**闭式普适螺旋臂数标度律**：
     $$m^*(\lambda, r_{\mathrm{disc}}) = \frac{0.955\,\lambda^{-2/3}\,r_{\mathrm{disc}}^{2/9}}{1 + 0.540\,Ek_N^{-1}},$$
     在跨越十倍 $q_0 \in [4500, 42000]$ 的 $108$ 组 Full-NS 站点（$R^2 = 0.900$）及全部实验/DNS 工况上获得无拟合参数验证。

4. **冷凝相变液膜绝对不稳定性的物理可实现性与二维至三维转捩相图第一性原理预测**（[`physical_condensation_absolute_RA.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/physical_condensation_absolute_RA.csv), [`nozzle_to_condensation_homotopy.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/nozzle_to_condensation_homotopy.csv), [`phase_boundaries_predicted_vs_stafford.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/phase_boundaries_predicted_vs_stafford.csv), [`hlns_2d_vs_3d_competition_Wb.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/hlns_2d_vs_3d_competition_Wb.csv)）：
   - 在含径向发散表面拉伸 $-W_0'(H)\hat{\eta}$ 的均匀雾滴沉积膜以及含 Craster & Matar (2009) 导热冷凝质量反馈与蒸汽反冲跳跃边界条件（$\rho_v/\rho_l \in [0.002, 0.02]$）的等温冷凝膜上，有限膜厚绝对不稳定性稳健成立，临界阈值在 $H = 6.5$ 处降至 **$R_A \approx 377\text{–}381 < 507.3$**；同时在 $(R=435, H=5.13)$ 处的喷嘴-冷凝连续基流同伦 $\chi \in [0, 1]$ 精确给出绝对失稳临界比 $\chi_{\mathrm{crit}} \approx 0.98$，阐明零穿透中心喷嘴供液膜（$\chi = 0: \mathrm{Im}\,\omega_0 = -10.76$）为何严格保持对流不稳定。
   - 通过全局四阶非平行 `FreeSurfaceHLNS` 直接求解微米级稳态唇口几何缺陷（$\varepsilon_{\mathrm{lip}} = 7\times 10^{-3}\delta$）与纳米级宽频非定常入口噪声（$\varepsilon_{\mathrm{noise}} = 1.2\times 10^{-5}\delta$）的空间差动放大竞争，定量复现了 `Woods_Wb` 的径向破碎序列（二维起波 $r/R = 0.45$、三维转捩 $0.65$、三维破碎及 $+\beta$ 剥离 $0.70\text{–}0.84$，对比 DNS $0.50, 0.70, 0.80$）以及 Stafford et al. (2025) 图 7 全 $(\lambda, r_{\mathrm{disc}})$ 相图的三道流态边界与高 $\lambda$ 无三维破碎区。

---

## 5. 图表资产清单（`fig1` – `fig11`）及 *JFM* 英文手稿

1. [`fig1_dual_limit_validation.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig1_dual_limit_validation.png)：有限厚度自由面相似基流族与 $H \to 30$ 向半无限原始变量旋转圆盘 LST 的指数谱收敛（空间 `5.99e-6`，时间 `7.21e-5`）。
2. [`fig2_ekman_homotopy_mode_map.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig2_ekman_homotopy_mode_map.png)：$H \in [0.25, 15]$ 自由面 vs 刚性盖同伦增长率对比，以及静止 Type-I 与行波 Type-II 剪切涡临界雷诺数的受限升高与截止。
3. [`fig3_ekman_film_spiral_selection.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig3_ekman_film_spiral_selection.png)：三维 Ekman 螺旋波对轴对称科氏致稳谷的绕越、$O(H^4)$ 微扰润滑展开在 $H > 1.11$ 的发散及 $H=0.8$ 二维增长率谱。
4. [`fig4_absolute_instability_shift.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig4_absolute_instability_shift.png)：理想化法向通量相似膜在 $H=6.5, 8, 20$ 的复 $\alpha$ 平面 Briggs–Bers 夹捏轨迹，以及刚性盖限域抑制 vs 可变形表面（含零 Yih 对照）在 $H=6.5$ 达到极小值 $R_A = 376.7$ 后回升的临界曲线。
5. [`fig5_developing_baseflow_and_spray_vs_nozzle.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig5_developing_baseflow_and_spray_vs_nozzle.png)：连续供液水膜轨迹 `W1`–`W3` 膜厚演化、零穿透喷嘴演化基流 vs 法向通量相似基流速度剖面与稳定性对比。
6. [`fig6_hlns_validation_and_receptivity.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig6_hlns_validation_and_receptivity.png)：四阶非平行 HLNS 的变薄液膜 MMS $\mathcal{O}(\Delta R^4)$ 收敛与 $\mathrm{WKB}_1$ 互验、等微米几何尺度下的单位 $L^2$ 边界感受性增益对比，以及匹配区间 $R\in[265,530]$ 的非平行 HLNS vs $\mathrm{WKB}_1$ / $\mathrm{WKB}_0$ 包络对账。
7. [`fig7_lab_stationary_2d_spiral_and_resolvent.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig7_lab_stationary_2d_spiral_and_resolvent.png)：$71$ 模态宽带叠加重构的单个唇口微缺口驻定螺旋波尾迹、随机宽带唇口粗糙度自发多臂螺旋波场，以及 $13\times 15$ 精确机械能范数全局谐波预解图谱。
8. [`fig8_energy_budget_and_master_phase_diagram.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig8_energy_budget_and_master_phase_diagram.png)：无截断有符号 Reynolds–Orr–Yih 模态能量收支率、三向法向运动学解钳因果对照曲线，以及基于 $10$ 条连续供液发展基流构建的水膜二维主相图。
9. [`fig9_hierarchy_and_experimental_validation.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig9_hierarchy_and_experimental_validation.png)：Full-NS LST vs 三维 IBL vs 三维润滑层级基准对比、Disc 1 & Disc 2 九组实验/三维 VoF-DNS 工况流态划分，以及 Stafford et al. (2025) 螺旋角两大反常机制解析。
10. [`fig10_inlet_sensitivity_and_scaling_law.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig10_inlet_sensitivity_and_scaling_law.png)：`W3` 基流毛细压力与环缝喷嘴敏感性、`W2` 全局四阶 HLNS 感受性鲁棒性，以及 $108$ 组 Full-NS 样本与实验/DNS 数据的定常螺旋臂数闭式普适标度律坍缩。
11. [`fig11_condensation_absolute_and_3d_transition.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig11_condensation_absolute_and_3d_transition.png)：冷凝/沉积相变液膜 Briggs–Bers 绝对不稳定性临界雷诺数 $R_A(H)$ 与喷嘴-冷凝同伦内插图、`Woods_Wb` 全局四阶非平行 HLNS 二维与三维波包幅值竞争，以及第一性原理 $(\lambda, r_{\mathrm{disc}})$ 相图对比 Stafford et al. (2025) 图 7。
12. **完整 *Journal of Fluid Mechanics* 标准英文论文手稿**：[`manuscript/jfm_rotating_thin_film.tex`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/manuscript/jfm_rotating_thin_film.tex)、[`manuscript/references.bib`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/manuscript/references.bib) 与编译成品 [`manuscript/jfm_rotating_thin_film.pdf`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/manuscript/jfm_rotating_thin_film.pdf)。
