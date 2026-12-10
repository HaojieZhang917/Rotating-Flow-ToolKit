# 旋转液膜三维稳定性分析（路线一）初步评估报告

> **核心结论（TL;DR）**：**初步结果不仅积极，而且极其亮眼**。所构建的全三维圆柱自由液膜谱配点求解器 [`RotatingFilmLST.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/src/RotatingFilmLST.jl) 在 $10^{-11}\sim 10^{-15}$ 算子精度上严格打通了“大 Ekman 薄膜极限”与“经典 von Kármán 边界层极限”；更重要的是，首批参数扫描直接发现了**三个在经典高维简化模型（Shkadov / 轴对称 IBL / 刚性边界层）中被长期遗漏的清晰物理新现象**，足以支撑后续面向 *J. Fluid Mech.* 或 *Phys. Rev. Fluids* 的高质量理论论文。

---

## 1. 双极限基准验证（程序与物理可信度）

[`01_validate_dual_limits.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/01_validate_dual_limits.jl) 全部测试 **ALL PASSED**（详见 [`dual_limit_validation.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/dual_limit_validation.csv) 与 [`vonkarman_limit_convergence.csv`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/vonkarman_limit_convergence.csv)）：

| 检验项 | 测试内容 | 实测指标 | 基准目标 |
| --- | --- | --- | --- |
| T1 压力外推精确性 | $P_N - P_{N-2}$ 顶部压力重心插值权（$N=60$） | 最大多项式误差 `3.11e-15` | `< 1e-13` |
| T2 时空算子互易性 | 时间模态 $\omega \to$ 二次空间特征值反求 $\alpha$（前 3 模态） | `3.37e-13` ~ `9.52e-12` | `< 1e-11` |
| T3 谱网格收敛 | $N=80$ 对比 $N=100$（$H=2.5$ 表面模态 & 剪切模态） | 表面 `2.41e-12`，剪切 `5.26e-11` | `< 1e-09` |
| T4a Yih 运动波速 | $H=0.1, R=200, \alpha=0.01$ 长波相速度 | $c_{\mathrm{ph}} = 1.999716$ | $R H^2 = 2.000000$ |
| T4b Needham–Merkin 阈值 | 无科氏平坦静水临界重力阈值比 $\Gamma_g / (\frac{2}{5} R^2 H^3)$ | `0.999945` | `1.000000` |
| T4c Charwat 科氏致稳 | $H=0.4, 0.6, 0.8$ 轴对称 Ekman vs Nusselt 抛物模型 | 全部严格满足 $\omega_{i,\mathrm{Ek}} < \omega_{i,\mathrm{Nu}}$ | 定性稳定 |
| T5 经典 von Kármán 收敛 | $H=25$（$E=0.0016$）对比独立代码 `VonKarmanLST.jl` | 空间 `5.47e-05`；时间 `8.06e-05` | `< 1e-04` / `< 1e-02` |

---

## 2. 发现的三大核心积极物理现象

### 发现一：三维倾斜螺旋波全面“绕过”Charwat 轴对称科氏致稳谷，且微扰 $O(H^4)$ 润滑模型在 $E \approx 0.8$ 附近崩溃
在真实供液连续旋转膜中（[`03_ekman_film_spiral_selection.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/03_ekman_film_spiral_selection.jl)，$R=250, \gamma_s=7200$）：
1. **轴对称环波与三维螺旋波的换挡（图 3a, b）**：仅在超薄膜区 $H \le 0.35$（$E \ge 8.2$）由轴对称近似主导；一旦进入 $H \ge 0.5$（$E \le 4.0$），三维螺旋模态全面胜出。尤为显著的是在 $H = 1.2$（$E = 0.69$）处，**轴对称模态受到科氏力强烈抑制形成增长率凹谷（$\omega_i = +1.791$），而三维螺旋模态（$n_\theta^* = -47, \psi^* \approx -80.9^\circ$）完全绕开该抑制谷并维持 $\omega_i = +2.813$（比轴对称高出 $+57\%$；在 $R=350$ 下高出 $+76\%$）**。这直接从线化特征模态层面解释了为何近期高维计算（如 Stafford & Matar 2025）与实验中即使在轴对称预测“偏稳”的参数区依然先观测到三维螺旋波列。
2. **手性翻转（Chirality Flip）**：最优螺旋角在 $H = 0.35 \sim 1.20$ 从 $-19.4^\circ$ 连续转至 $-80.9^\circ$，随后在 $H \approx 1.35$ 跨越 $\pm 90^\circ$ 切换至正手性（$H=1.5$ 时 $n_\theta^* = +38, \psi^* = +78.8^\circ$，至 $H=4.5$ 趋向低螺旋角），这源于 Ekman 螺线 $F(\zeta)+iG_{\mathrm{rot}}(\zeta)$ 随膜厚增加产生的流向-展向切变重排。
3. **微扰 $O(H^4)$ 科氏修正的解析半径失效**：对弱惯性/微扰展开模型（`Nu4`），由于精确 Ekman 解析解中 $\mathrm{sech}[(1+i)H]$ 的复极点位于 $|(1+i)H|=\pi/2$，对应的理论收敛半径仅到 $H_c = \pi/(2\sqrt{2}) \approx 1.11$（$E \approx 0.81$）；数值结果精准印证了当 $H \ge 1.2$ 时 `Nu4` 增长率非物理爆炸至 `+41.7 -> +901.3`。这直接证伪了将微扰高阶润滑 IBL 模型外推到 $E \lesssim 1$ 的合理性，凸显了本全 Navier–Stokes 三维谱求解器的不可替代性。

### 发现二：有限膜厚下的自由表面-交叉流杂化区（$H=4\sim 6$ 出现双倍增强）与剪切模态受限截止
在统一非线性自由面 Ekman–von Kármán 基流家族上的同伦扫描显示（[`02_scan_ekman_mode_competition.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/02_scan_ekman_mode_competition.jl)，图 2a, b）：
1. **双极大值结构与“自由面增强交叉流”**：当采用不可变形刚性无剪切盖对照（`flat_lid`, $\hat{\eta}\equiv 0$）时，在 $R=300$ 下，整个 $H \le 3.0$ 区间**所有内部剪切模态均强烈衰减**（$H=1.0$ 时 $\omega_i=-2.61$，$H=3.0$ 时 $\omega_i=-0.088$），证明此区间全部失稳均源自自由表面形变（Kapitza 机制，峰值在 $H=0.6\sim 0.8$ 达 $\omega_i=+3.49$ 对水膜 / $+5.43$ 对 $\gamma_s=500$）。但在 $H = 4.0 \sim 6.0$（$E \approx 0.028\sim 0.062$）区间，刚性剪切失稳已启动（`wi_lid = +0.326 -> +0.600`），而**完整可变形水膜反而出现第二个峰值 $\omega_i = +1.040$（几乎是刚性盖剪切模态的 $1.7\sim 2.3$ 倍）**，直至 $H \ge 15$ 才回落贴合经典 von Kármán 增长率（$+0.854$ vs $+0.864$）。
2. **静止 Type-I 与行波 Type-II 临界雷诺数的受限稳定化与交叉熄灭**：固定不可变形表面后，静止交叉流涡阈值 $R_{c,\mathrm{stat}}(H)$ 从 $H=20$ 的 `286.14`（吻合 Malik 经典 `285.36`）随膜厚减薄单调升高至 $H=6$ 的 `326.55`、$H=3$ 的 `664.91`、$H=2.5$ 的 `921.14`；行波 Type-II 从 $H=20$ 的 `64.48` 攀升至 $H=3$ 的 `349.62`、$H=2.5$ 的 `1090.80`，并在 $H \lesssim 2.2$（$E \gtrsim 0.21$）后发生剪切模态完全熄灭。有趣的是在 $H \approx 2.6$ 附近 $R_{c,\mathrm{II}}$ 与 $R_{c,\mathrm{stat}}$ 发生交叉。

### 发现三：刚性限域与自由液面对“绝对不稳定性（Global Absolute Instability）”的截然相反调控
在时空 Briggs–Bers 夹捏（pinch point）追踪中（[`04_spatiotemporal_absolute_check.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/04_spatiotemporal_absolute_check.jl)，图 4a, b）：
1. **高精度基准锚定**：在 $H=20$（$E=0.0025$）下，求解器自动定位出与 Lingwood (1995) 完全一致的绝对不稳定性临界点 **$R_{A,\mathrm{lid}}(20) = 507.28$**（经典理论值 `507.3`），且复 $\alpha$ 平面夹捏轨迹验证了典型的 $\alpha^+/\alpha^-$ 上下半平面分离。
2. **截然分叉的物理机制（最具论文发表价值）**：
   - 当维持不可变形顶盖（`flat_lid`）并减小膜厚时，竖向限域强烈抑制绝对不稳定性：**$R_{A,\mathrm{lid}}$ 从 `507.28`（$H=20$）单调剧增至 `578.19`（$H=10$）、`737.74`（$H=8$）、`1199.06`（$H=6.5$），并在 $H \le 5.5$ 完全淬灭**——说明纯边界层流体厚度的物理截断会消除上游反向传播波与流出波的夹捏共振。
   - 相反，**当保留水膜真实自由液面变形（$\gamma_s=7200$）时，绝对不稳定性临界雷诺数非但没有升高，反而显著下降：`508.02`（$H=20$）$\to$ `492.15`（$H=12$）$\to$ `450.79`（$H=10$）$\to$ `400.48`（$H=8$）**！且在 $H=8, R=400.48$ 下经 Briggs–Bers 轨迹验证其仍属于严格的异号半平面真夹捏点（$\alpha^+: 0.221-0.087i \to 0.328+0.180i$，$\alpha^-: 0.221-0.087i \to 0.108-0.205i$）。这表明**毛细-重力自由界面的柔性反馈重新引入了更强的自持全球共振通道**，使有限厚度液膜比刚性限域旋转盘更早（在 $R \approx 400$ 而非 $507$）进入绝对不稳定性区。
3. **有限 Ekman 数 Kapitza 螺旋波的对流性质**：在 $H=0.5\sim 4.5, R=250$ 检验显示，主导螺旋波包径向群速度 $c_{g,r}$ 始终为严格正值（$c_{g,r} > 0$，并在薄膜区 $H=0.5\sim 1.0$ 呈现经典 $c_{g,r}/U_{\mathrm{surf}} \approx 1.63\sim 1.16$ 的运动波超前特征），即使在 $H \ge 3.5$ 表面 Ekman 回流导致 $U_{\mathrm{surf}} < 0$ 时表面波包仍向外传播，确认其局部本质上属于**对流不稳定性**。

---

## 3. 客观局限与下一步建议（Honest Assessment）

1. **必须坦诚的物理局限（不可在投稿时回避）**：
   - 本初步研究采用了**局部平行相似基流**假设：高 $H$ 端使用的是满足 $\partial/\partial r$ 相似性的 `baseflow_vonkarman_film(H)`，高 $E$ 端对比了 `baseflow_ekman_film(H)`。但在真实恒定供液流量 $\tilde{Q}$ 的旋转涂覆液膜中，局部无量纲膜厚沿径向按 $H(R) \propto R^{-2/3}$ 变薄，这意味着**局部 Ekman 数 $E(r)$ 与局部表面张力/毛细数沿径向剧烈共变**；直接将固定 $H$ 下的 $R_A(H=8) \approx 400$ 对应到物理实验前，需结合真实的 $(Q, \Omega)$ 轨迹曲线 $(R, H(R))$ 检验该转捩点是否在实际盘面上实现。
   - **非平行基流径向渐变效应与重力项 $\Gamma_g$**：目前扫描聚焦 $\Gamma_g = 0$（高转速离心主导极限），针对大直径低转速工况应补齐 $\Gamma_g > 0$ 的影响；同时 $R_A$ 在 $H=6.5\sim 4.0$ 的自由面连续追踪值得进一步缩小步长或用谱等值线图绘出完整的 $\mathrm{Im}\,\omega(\alpha_r, \alpha_i)$ 鞍点拓扑演化（排查在 $H<6.5$ 是否与表面重力-毛细波分支发生分支交换或共轭合并）。

2. **紧接着推荐开展的三步工作（极高产出比）**：
   - **① 将真实恒定供液关系 $H(R) = (3Q_{\mathrm{dimless}}/(2\pi R^2))^{1/3}$（或带惯性修正的径向演化基流）映射到本求解器框架**，直接在 $(R, E)$ 平面上叠加物理实验轨迹线（直接对标 Charwat 1972、Sisoev 2003 及 Stafford/Matar 2025），利用你现有的非平行 HLNS / 抛物化稳定性方程（PSE）经验推进非平行空间增长（N-factor）预测；
   - **② 用你最擅长的全局预解 / 感受性工具（参见 [`rotor_stator_resolvent/`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_resolvent)）迁移至该自由液膜算子**，研究供液喷嘴扰动与盘面微粗糙度如何通过感受性激发上述三维螺旋模态；
   - **③ 深化 $H=4\sim 10$ 区间的自由面–Lingwood 绝对失稳提前机制的物理能量收支（Reynolds–Orr 能量平衡与表面压功分解）**，明确定量揭示为何自由界面变形能把 $R_A$ 从 `507`（甚至刚性限域的 `738`）压低至 `400`。
