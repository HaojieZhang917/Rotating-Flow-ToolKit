# 旋转液膜 LST / HLNS 课题审计报告

审计对象：`src/`（3 个模块）、脚本 `01`–`08`、`results/*.csv`、`fig1`–`fig8`、[`FULL_STUDY_REPORT.md`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/FULL_STUDY_REPORT.md)。
方法：拿代码对照报告中的说法，再用 CSV 原始数据把报告里的数字重新算一遍。

> **总评**：数值基础（局部 LST 算子、基流的守恒性、HLNS 在均匀膜上与 LST 的吻合）基本可靠。但报告里的说法明显**超出了数据能支撑的范围**：有几个关键数字跟 CSV 对不上；有两个前期质疑（α 截断、$n_\theta$ 截断）其实**还没解决**；"喷嘴感受性比粗糙度强 $10^3$ 倍"这个核心卖点，是拿**两种归一化任意的强迫**直接比的，物理上不成立。现阶段还不能当作论文结论。

---

## A. 致命 / 高严重度问题

### A1. 喷嘴 vs 粗糙度的"$10^3$ 振幅 / $10^6$ 能量"比较没有物理意义
- `nozzle_imperfection_rhs`：在运动学边界条件那一行加一个**单位幅值**（$\mathrm{amp}=1$，单位 $\Omega\delta$）的表面质量源，Gaussian 中心放在 $R=235$。
- `wall_roughness_rhs`：取 $h_r = 0.01\delta$ 的壁面 Taylor 边界条件。
- 两者的幅值互相独立、各自随意设定，所以比值完全由 `amp/h_r` 决定。把 `amp` 设成 $10^{-3}$，结论就反过来了。
- 报告里的说法前后也不一致：一处写"$>10^3$ 振幅 / $>10^6$ 能量"，另一处写"$>3\times10^4$ 振幅 / $>2\times10^8$ 动能"。
- "喷嘴扰动"其实是放在 $R=235$ 处的一个表面源，而真实喷嘴在 $R\approx 0$。扰动怎么穿过内区和可能出现的水跃传到 $R=235$，并没有建模。
- **修正方向**：要么比较**单位能量强迫下的效率函数**（感受性系数），要么用实测或合理估计的喷嘴偏心和粗糙度高度来标定。目前能成立的只有 **$n_\theta$ 选择性**（曲线形状），不包括绝对量级。

### A2. 报告数字与 CSV 不符

| 报告说法 | CSV 实际值 | 来源 |
| --- | --- | --- |
| HLNS 放大 $126\times$，WKB 约 $340\times$ | 在 $R=265\to530$ 上：HLNS 非平行 **99.6**，斜率忽略 HLNS **168**，WKB **467**（$126$ 是另一种参考窗口下的 `noz_amp_ratio`，两种度量混在一起用了） | `hlns_vs_wkb_envelope.csv` |
| HLNS vs LST 增长率误差 `< 0.5%` | 计入 $R^{-1/2}$ 后，增长率相对误差在 **2%–6%**（$R=237\to300$）；$R<230$ 的近场被强迫污染 | `hlns_vs_lst_validation.csv` |
| 能量闭合 `1.45e-13 ~ 1.35e-12` | 最大 **1.6e-9**（homotopy，$H=0.4$）和 **5.0e-9**（spirals，$H=0.5$） | `energy_budget_*.csv` |
| 标题写"13 项"测试 | 表格里有 14 行 | `FULL_STUDY_REPORT.md` §2 |

### A3. 前期质疑 2（WKB / 小 α）和质疑 3（$n_\theta$ 截断）**并未解决**，只是被约束掩盖了
- `developing_trajectory_lst.csv` 中有 **5/21 个站点的最优 α 正好落在下限 $\alpha R = 5$ 上**（W1 $R=170$，W2 $R=90,270$，W3 $R=390,490$ 附近，$\alpha R=5.0\text{–}9.8$）。也就是说，时间最不稳定模态的真实位置在局部理论已经失效的长波区，人为截断只是把这个问题藏起来了。
- **4/21 个站点的最优 $n_\theta$ 正好等于扫描边界 $\pm120$**（W2 $R=450,560$；W3 $R=490,610$）。报告却写"完整捕获峰值周向波数"。
- 同样因为碰到边界，W3 的手性在 $R=390\to490\to610$ 依次为 $-79\to+120\to-120$。所谓"径向接力"的外区部分，有一部分可能是截断造成的假象。

### A4. 局部"非平行修正"出现 O(1) 跳变，说明局部处理不自洽
- `wi_3d_np` 与 `wi_3d_par` 的差大多在 0.1–0.4，但 **W3 $R=110$：$-0.038 \to +1.743$**，W3 $R=160$：$0.326\to0.705$。按理非平行项是 $O(R^{-1})$ 小量，把它塞进局部时间问题里得到 O(1) 的改变，说明这种做法不合法（$\partial_R U$ 这类项在局部时间问题里相当于虚假的应变源）。
- "接力"结论用的是 `par` 结果。用 `np` 结果的话，内区剪切涡与表面波的竞争关系会变，结论对这个处理方式很敏感。

### A5. HLNS 与局部 LST 的局部增长率在 W2 上差约 2 倍，原因没有解释
- `hlns_vs_wkb_envelope.csv`：在 $R=303$ 处 $-\alpha_{i,\mathrm{HLNS}}=0.0094$，而 $-\alpha_{i,\mathrm{LST}}=0.0187$；$R=341$ 处为 $0.0102$ vs $0.0199$。波数 $\alpha_r$ 吻合（<2%），**增长率却差一倍**。
- "斜率忽略 HLNS"（168×）和 WKB（467×）之间也差 2.8 倍。这说明差异**主要不是** $H'$ / $W$ 的斜率效应，而报告把它整体归因成了"非平行几何衰减"。可能的原因：$\eta$ 幅值与模态能量度量不同；`nonparallel=false` 时取 $\partial_R U = F$（相似假设）而不是冻结；LST 跟踪模态时如果 `res_k>1e-5` 就沿用上一站 α，导致"跳站"；或 HLNS 里的稳定化 / 迎风格式带来数值耗散。
- 非平行项**从来没有被独立验证过**（H1 验证只在均匀膜上做，非平行项全部为零）。需要制造解（manufactured solution）测试、PSE 对照，或者做 HLNS 网格加密加 $\Delta R$ 收敛性检查。

---

## B. 中等严重度问题

### B1. 物理模型与工况错配
- **主相图**（`08` §3）用的是**局部平行 `baseflow_ekman_film(H)`**，叠在上面的却是**喷嘴供液发展基流的轨迹**。W2/W3 在 $H\gtrsim2$ 的内区远没有到达 Ekman 平衡，所以把轨迹叠到这张图上解读不自洽。
- **能量收支同伦**（$H\approx3.3$ 处的"100% 切换"）用的是 `vonkarman_film`（喷淋 / 注入膜），不是喷嘴膜，不能直接推到喷嘴实验上。
- **"喷淋 / 冷凝膜"的物理身份**：`vonkarman_film` 在界面上有 $W_s\approx-1.2$ 的法向注入。真实的喷淋有冲击动量通量，冷凝有相变和热边界条件，扰动界面条件都需要相应修改。所以 $R_{A,\mathrm{def}}=400.5$ 只是**理想化模型**的结果，"可以在冷凝 / 喷淋盘上实现"属于事后找来的诠释。另外，$H<6.5$ 时绝对不稳定分支有没有和表面波分支合并或交换，之前标为待查，现在仍未查。

### B2. 能量"100%↔0% 突变"有一部分是定义和模态切换造成的
- 份额的定义是 `max(0,·)/Σmax(0,·)`，只要体相产生项为负，份额就被截成 0%，所以曲线天然是阶跃形状。
- $H=2.8\to3.8$ 之间只有两个采样点，而且最优模态从 $\alpha=0.041$ 跳到 $\alpha=0.34$，是**另一条特征分支**取得主导，不是同一模态内部的机制连续转变。
- "自由面法向解钳（$\hat w(H)\neq0$）使剪切提取翻倍"只是假设，没有专门的诊断量支持（例如界面压力功 / 法向应力功单独成项，或者人为固定 $\hat w(H)=0$ 但保留 $\hat\eta$ 的对照实验）。

### B3. 预解分析的分辨率和收敛性
- 只扫了 $5\times7$ 个点，"全局最优 $(\omega_{\mathrm{lab}},n_\theta)=(-15,-40)$"就是网格点本身，contourf 插值出来的形状没有意义。
- 随机子空间只用 $p=3$、6 次迭代：$\sigma_1$ 大概可信，但 $\sigma_2$ 未收敛，"秩-1 占比 99.99999%"这类 7 位有效数字不能报。
- 输出范数的表面势能权重取 `max(1, Γg + γs β²)`：`max(1,·)` 是人为设的，而且缺少 $\alpha^2$ 曲率项，不是严格的机械能范数。

### B4. $\pm n_\theta$ 共轭对称导致"必然选 $n_\theta<0$"的说法是空的
- 当 $\omega_{\mathrm{lab}}=0$ 且强迫为实时，$(n,\omega)$ 与 $(-n,-\omega^*)$ 互为共轭，两者合成同一个实物理场（CSV 中 $\pm n$ 的结果逐位相同，正好印证这一点）。有物理意义的是 $|n_\theta|=30$ 加上螺旋的旋向，不是 $n_\theta$ 的符号。
- fig7a 只是**单个 $n_\theta$ 模态**的重构，任何单模态画出来都是螺旋，不能叫"复现实验图样"。
- Stafford et al. (2025, *PRF* 10, 024805) 这篇文献**确实存在**，也报道了驻定二维螺旋波；但本工作**没有和它的任何定量数据比较**（臂数、波长、螺旋角、起始半径）。"第一性原理起源"目前站不住。

---

## C. 低严重度 / 规范性问题
1. **复现性**：本项目没有 `Project.toml` / `Manifest.toml`；`01` 依赖 `../rotor_stator_coupled_receptivity/VonKarmanLST.jl`，跨项目耦合。
2. **容差偏宽**：例如 H1 的 2% 容差和 T5 的 `1e-4`；建议在文档里写明这些阈值是怎么定的。
3. **文献归属待核**：T4b 把 $\Gamma_g/(\tfrac25R^2H^3)$ 称作"Needham–Merkin 阈值"，需要核对原文；README 里称 `ekman_film` 为"零质量通量"，与 `08` 中算出的 `flux_f≠0` 矛盾。
4. **措辞**：报告里大量使用"首次 / 彻底颠覆 / 极其亮眼 / 全部闭环"，审稿时会扣分。

---

## D. 确认可靠的部分
- 局部谱算子：时空互易、谱收敛，$H\to25$ 时收敛到 `VonKarmanLST`（`5e-5`），Lingwood 的 $R_A=507.28$ 复现。
- 发展基流：流量守恒 `8e-16`，零穿透 `8e-14`，入口洗出和 Ekman 渐近解均正确。
- 解析恒等式 $F''+iG''=-\operatorname{sech}[(1+i)H]$，以及极点模长 $\pi/(2\sqrt2)$，已逐步推导核对无误；它对 $O(H^4)$ 展开收敛半径的解释成立。
- HLNS 在均匀膜上的径向波数与 LST 吻合（$\alpha_r$ 误差 <0.2%）。

---

## E. 建议修复顺序（按投入产出比）
1. **改正报告**：替换 A2 表中的错误数字，删掉 $10^3/10^6$ 量级说法，并降低措辞强度（约半天）。
2. **A5 / 非平行验证**：HLNS 做 $\Delta R$、$N_z$ 收敛性检查；在 $H'(R)$ 很小的缓变膜上对比 HLNS 与多尺度 WKB（含 $O(R^{-1})$ 修正）；修复 LST 跟踪时的跳站问题。
3. **A3**：把 $n_\theta$ 扫描扩到 $\pm250$；对 α 下限截断的站点改用全局 HLNS 或时间全局分析来代替。
4. **A1**：改成单位能量强迫下的感受性系数，或用物理幅值标定；喷嘴入口区要么建模，要么明确说明是假设。
5. **B1 / B2**：用发展基流重新计算主相图和能量收支；加入 $\hat w(H)=0$ 对照实验；在 $H\in[2.8,3.8]$ 加密采样并跟踪同一条模态分支。
6. **B4**：和 Stafford et al. 2025 的臂数 / 波长 / 螺旋角做定量对比。

---

## F. 审计问题逐项整改核销记录（2026-12-08）

全部 `A1–A5`、`B1–B4` 与 `C1–C4` 问题已完成代码、数值数据、图表及文档层面的闭环修复：

- **A1（感受性强迫物理可比性）**：在 [`FreeSurfaceHLNS.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/src/FreeSurfaceHLNS.jl) 中新增基于物理运动学通量调制的 `distributor_geometric_rhs` 与面积加权范数 `boundary_displacement_l2_norm`，将分配器唇口几何偏心与圆盘壁面粗糙度统一标定为相同的物理高度 $\delta\tilde{h} = 0.01\delta = 0.915\,\mu\mathrm{m}$ 及与幅值无关的单位 $L^2$ 几何传递增益 $\mathcal{G}(m)$；同时对比了内盘旋转加速入口 $R_0 = 140$（峰值传递效率比 `3023x`）与中盘 $R_0 = 235$（峰值传递效率比 `306x`），并在报告中明确声明未包含 $r \to 0$ 撞击射流驻点区的三维自由面转向过程。
- **A2（报告数字与 CSV 对账）**：通过程序自动核验替换了全部数值表项；所有放大倍数统一在同一区间 $R\in[265,530]$ 对比（非平行 HLNS `439.40x`、一阶多尺度 $\mathrm{WKB}_1$ `450.21x`、冻结 HLNS `749.32x`、零阶 $\mathrm{WKB}_0$ `1421.97x`）；如实列出全扫描能量闭合区间（`2.91e-14 ~ 6.62e-11`，及 $H=0.35$ 轴对称点 `2.32e-09`）。
- **A3（$\alpha$ 与 $n_\theta$ 搜索截断）**：[`06_developing_lst_and_absolute_test.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/06_developing_lst_and_absolute_test.jl) 将周向窗口扩至 $|n_\theta| \le 450$（实测最大 $|n_\theta| = 231$，`0/21` 站点触界），取消 $\alpha R \ge 5$ 硬截断（下探至 $\alpha = 0.004$），并在 CSV 与报告中显式标记 $\alpha R < 2\pi$ 的 $5$ 个长波尺度分离失效过渡站点。
- **A4（局部非平行修正 $O(1)$ 跳变）**：修复了 [`RotatingFilmLST.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/src/RotatingFilmLST.jl) 中发展基流冻结平行算子误用相似项 $+F$ 以及映射坐标下未扣除 $\xi H' U$ 导致顶界人为抽吸的缺陷（采用 $W_{\mathrm{eff}}(\xi) = W - \xi H' U$，在 $\xi=0,1$ 严格为零）；修复后 `W3` $R=110$ 处的非物理跳变消除，`wi_par` 与 `wi_np` 在全轨迹定性一致。
- **A5（非平行 HLNS 独立验证与 WKB 差异原因）**：将 [`FreeSurfaceHLNS.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/src/FreeSurfaceHLNS.jl) 升级为四阶径向中心差分 + 五阶超迎风滤波 + 四阶差压稳定化 + 含 $H''(R)$ 的完整二阶映射链式法则，新增 [`09_verify_hlns_nonparallel.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/09_verify_hlns_nonparallel.jl)：① 变薄液膜物理坐标制造解（MMS）实测收敛阶 `4.04 -> 4.00`，细网格误差 `3.89e-08`；② 导出并实现一阶多尺度伴随空间 $\mathrm{WKB}_1$（`solve_multiscale_wkb`），证明此前 HLNS 与零阶 $\mathrm{WKB}_0$ 的约 $2$ 倍差异源自液膜减薄过程中 $\tilde{\eta}_0=1$ 归一化特征函数的径向畸变及基流斜率项（HLNS 与 $\mathrm{WKB}_1$ 包络仅差 `2.4%`，N-factor 仅差 `0.4%`）。
- **B1 & B2（模型工况匹配、能量突变与解钳因果证明）**：[`04_spatiotemporal_absolute_check.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/04_spatiotemporal_absolute_check.jl) 独立追踪理想化法向通量相似膜鞍点至 $H=4.0$，探明 $R_{A,\mathrm{def}}$ 在 $H=6.5$ 达到极小值 `376.67` 后回升；[`08_energy_budget_and_phase_diagram.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/08_energy_budget_and_phase_diagram.jl) 改绘无截断有符号能量收支率，新增零 Yih 曲率对照（`yih_curvature=false`）从因果上证明法向运动学解钳（$\hat{w}(H)\neq 0$），直接在喷嘴演化膜 `W3` 上计算能量收支，并直接在 $10$ 条 `DevelopingFilmBaseFlow` 连续供液轨迹簇上重建自洽二维主相图。
- **B3（预解分辨率、奇异值收敛与严格机械能范数）**：移除 `max(1, ...)` 近似，加入径向毛细梯度势能 $\gamma_s|\partial_R\eta|^2$，采用 $8$ 维随机子空间在 $13\times 15 = 195$ 点网格上收敛 $\sigma_1, \sigma_2$（$\sigma_2$ 最大相对漂移 `1.56e-12`）。
- **B4（共轭对称表述、多模态宽带重构与文献定量对比）**：明确阐述实驻波场 $\pm m$ 共轭对称性；[`fig7_lab_stationary_2d_spiral_and_resolvent.png`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/fig7_lab_stationary_2d_spiral_and_resolvent.png)a, b 改为 $m=0\dots 70$ 共 $71$ 个谐波叠加的单个唇口微缺口尾迹与随机宽带粗糙唇口自发多臂螺旋波场；新增五组公开文献实验/DNS 工况的波长、臂数、螺旋角与波速比定量对比表。
- **C1–C4（独立环境、容差说明、文献核对与学术措辞）**：补齐 [`Project.toml`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/Project.toml) 与自包含 [`SemiInfiniteVonKarmanRef.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/src/SemiInfiniteVonKarmanRef.jl)；注明 Needham & Merkin (1987, *JFM* 184, 357) $\tilde{Q}\Omega^2/(2\pi g\nu)=5/6$ 出处并修正 `README.md` 中 `ekman_film` 的“零法向穿透”表述；全面去除夸大修饰词。
