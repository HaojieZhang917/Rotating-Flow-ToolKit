# JFM 引言撰写准备：全领域文献深度调研与叙事蓝图

**更新日期**：2026-11-23  
**目标期刊**：*Journal of Fluid Mechanics* (JFM)  
**文档用途**：为论文 **§1 Introduction** 提供完整的文献弹药库、逐段叙事逻辑链、前人工作边界对比、易混引文防错提醒及可直接复制的 BibTeX 条目。全部近三年（2024–2026）及经典核心文献均已联网核实准确标题、期刊卷期与 DOI。

---

## 1. JFM 引言“六段式漏斗”叙事蓝图

JFM 审稿人最看重引言能否把**“工程/基础流动背景 $\to$ 两条看似独立的经典分支（旋转盘腔波动力学 vs. 三维边界层双线性感受性）$\to$ 尖锐的机制断层 $\to$ 本文不可替代的物理闭合”**讲得紧凑且必然。建议采用以下 **6 段式（约 2.5–3 页）**结构：

```mermaid
flowchart TD
    P1["第 1 段：转静腔 Batchelor 流态与非对称转捩<br/>静盘 Bödewadt 层先湍流化、转盘 Ekman 层仍保持层流的宽雷诺数窗口"] --> P2["第 2 段：转盘失稳模态与粗糙盘行波之谜<br/>Type-I/II 失稳；定常粗糙元只激发 ωR=0 涡，粗糙腔实验却在定常涡后涌现行波"]
    P2 --> P3["第 3 段：第一道物理关卡——旋转核心跨盘传递<br/>惯性波/倏逝波频散与临界层；缺乏对宽谱静盘扰动跨隙低通滤波的定量刻画"]
    P3 --> P4["第 4 段：第二道物理关卡——双线性粗糙散射感受性<br/>后掠翼涡×粗糙散射已成熟，但圆盘/盘腔感受性仍停留在一阶直接强迫或单盘外流"]
    P4 --> P5["第 5 段：锁定三大科学问题<br/>① 跨隙滤波与非平行失谐；② 亚临界尾迹散射 vs 超临界三波共振；③ 真实微米粗糙与红谱分界"]
    P5 --> P6["第 6 段：本文方法框架与章节导览<br/>局部双正交伴随 + 二维全局 HLNS；§2–§6 路线图"]
```

### 逐段核心写点与引文挂载表

| 段落 | 核心论点（Topic Sentence） | 推荐挂载的核心引文 |
|---|---|---|
| **§1.1 流态与非对称转捩** | 封闭转静子盘腔在燃气轮机二次空气系统与旋转机械中至关重要；高间隙雷诺数下呈 Batchelor 分离边界层结构，且由于向内减速的静盘 Bödewadt 层比向外加速的转盘 Ekman/von Kármán 层不稳定得多，在很宽的工况范围内呈现**“静盘已湍流、转盘仍层流”**的共存态。 | Batchelor (1951); Stewartson (1953); Daily & Nece (1960); Itoh et al. (1992); Schouveiler et al. (2001); Serre et al. (2004); Randriamampianina & Poncet (2006); Launder et al. (2010); Viazzo et al. (2012); Bridel-Bertomeu et al. (2017) |
| **§1.2 转盘失稳与行波起源矛盾** | 转盘边界层转捩受无粘横流拐点驱动的 Type-I 与黏性科氏驱动的 Type-II 模态控制；在存在微米级机加工粗糙度的转盘上，定常粗糙元在转盘系中频率为零（$\omega_R=0$），线性阶段只能激发定常螺旋涡，但单盘与近期盘腔粗糙实验均观测到显著的非定常行进波包并主导转捩——在封闭盘腔中，早失稳的静盘非定常脉动正是最自然的内部频率源。 | Gregory et al. (1955); Malik (1986); Lingwood (1995, 1997a); Corke & Knasiak (1998); Imayama et al. (2014); Appelquist et al. (2018); Viaud et al. (2008, 2011); Xie et al. (2025); Du et al. (2025); Li et al. (2025, 2026) |
| **§1.3 跨隙传递与旋转核心滤波** | 静盘非定常扰动要作用于转盘，必须先穿越近似刚体旋转的核心区；旋转流体控制方程按多普勒内禀频率与科氏参数 $2\Omega_c$ 之比划分为传播惯性波与倏逝惯性波，并受平均剪切临界层与黏性修正。因此，核心区并非透明通道，而是对静盘宽谱实施严苛的空间–时间选择性滤波。 | Greenspan (1968); Booker & Bretherton (1967); Grimshaw (1975); Nosan et al. (2021) |
| **§1.4 粗糙度双线性散射感受性** | 当高频短波被旋转核心指数截断而低阶长波顺畅抵达转盘外缘时，必须借助波长转换机制匹配目标短波 Type-I 模态。后掠翼边界层中“自由流涡扰动 × 表面微粗糙”双线性散射理论、DNS 与实验已确立该范式；然而旋转圆盘与盘腔感受性研究迄今主要针对单盘一阶粗糙/行波激励或腔体局部壁面强迫，尚未闭合封闭腔体内的跨隙两路径竞争。 | Ruban (1984); Goldstein (1985); Crouch (1992, 1993); Choudhari (1994); Wu (2001); Saric et al. (2003); Schrader et al. (2009); Borodulin et al. (2013); Kurz & Kloker (2014); Guo & Kloker (2026); Wilkinson & Malik (1985); Thomas & Davies (2021); Thomas (2024); Zhang & Liu (2026) |
| **§1.5 科学问题与本文突破** | 明确提出本文回答的三个核心问题：核心滤波规律与全局非平行极点漂移/波包色散；转盘边界层内体积交叉对流主导的亚临界散射解耦 vs. 超临界定常横流涡三波共振放大；映射至真实三维凸起几何（微米级抛光 vs. 机加工）与静盘红谱比 $\mathcal{R}_s$ 的竞争相图。 | （无需堆砌新文献，精准点题） |

---

## 2. 五大主题文献深度调研库（含精确出处、核心发现与引用切入点）

### 主题一：转静子盘腔流态、静盘早湍流与跨腔扰动证据

1. **Batchelor, G. K. (1951)**, *Note on a class of solutions of the Navier–Stokes equations representing steady rotationally symmetric flow*, **Q. J. Mech. Appl. Math.** 4, 29–41.
   - **核心内容**：提出高雷诺数同轴双盘间存在两侧分离的薄边界层（转盘离心 Ekman 层、静盘向心 Bödewadt 层）及中间以恒定角速度 $K\Omega$ 刚体旋转并伴随微弱轴向抽吸流的无粘核心区。
   - **引言用点**：奠定本文平均基流（Batchelor 流态）的物理原型。
2. **Stewartson, K. (1953)**, *On the flow between two rotating coaxial disks*, **Proc. Camb. Phil. Soc.** 49, 333–341.
   - **核心内容**：提出开式或无外围约束极限下核心不旋转（$K=0$）的另一分支解，开启经典的 Batchelor–Stewartson 之争。
   - **引言用点**：与 Batchelor (1951) 并引，说明封闭盘腔实验与 DNS 在大雷诺数下普遍证实 Batchelor 核心旋转结构。
3. **Daily, J. W. & Nece, R. E. (1960)**, *Chamber dimension effects on induced flow and frictional resistance of enclosed rotating disks* (pp. 217–230) 及伴随篇 *Roughness effects on frictional resistance of enclosed rotating disks* (pp. 553–560), **ASME J. Basic Eng.** 82.
   - **核心内容**：按间隙比 $G=H/b$ 与旋转雷诺数划分封闭转静腔四大流态（Regime I 合并层流、II 分离层流、III 合并湍流、IV 分离湍流），并实验证明盘面粗糙度显著提前转捩、增大摩阻扭矩。
   - **引言用点**：既是分离边界层流态（Regime II $\to$ IV 过渡区）的经典出处，也是“封闭盘腔对表面粗糙度高度敏感”的工程先声。
4. **Itoh, M., Yamada, Y., Imao, S. & Gonda, M. (1992)**, *Experiments on turbulent flow due to an enclosed rotating disk*, **Exp. Therm. Fluid Sci.** 5(3), 359–368.
   - **核心内容**：热点风速仪实验直接测得封闭盘腔中静盘侧在局部雷诺数 $Re_r = \Omega r^2/\nu \approx 8\times 10^3$ 即已失稳，在 $Re_r \lesssim 2\times 10^5$ 全面湍流化；而转盘侧直到 $Re_r \simeq 3.1\times 10^5$（对应 $r/\delta \approx 550$）才发生湍流转捩。
   - **引言用点**：**支撑“静盘已湍流、转盘仍层流（如本文 $r/\delta \sim 300\text{–}420$）”工况真实存在的最硬核经典实验证据！**
5. **Lygren, M. & Andersson, H. I. (2001)**, *Turbulent flow between a rotating and a stationary disk*, **J. Fluid Mech.** 426, 297–326.
   - **核心内容**：局部窄域三维 DNS 研究两侧均湍流（局部间隙雷诺数对应较高转速）下的相干结构、核心旋转比 $K$ 及雷诺应力各向异性。
   - **引言用点**：盘腔湍流基流与核心区旋转比演化的权威 DNS 基准（亦用于本文前期湍流基流模型校核）。
6. **Randriamampianina, A. & Poncet, S. (2006)**, *Turbulence characteristics of the Bödewadt layer in a large enclosed rotor–stator system*, **Phys. Fluids** 18, 055104. DOI: `10.1063/1.2204049`.
   - **核心内容**：结合速度测量与数值模拟指出，在中等旋转雷诺数（如 $Re \sim 10^5$）下，向心减速的静盘 Bödewadt 层已充分发展出强三维湍流脉动，而对侧转盘边界层仍保持层流状态。
   - **引言用点**：直接证明本文所取物理机制窗口在封闭腔体中普遍存在。
7. **Launder, B. E., Poncet, S. & Serre, E. (2010)**, *Laminar, transitional, and turbulent flows in rotor–stator cavities*, **Annu. Rev. Fluid Mech.** 42, 229–248.
   - **核心内容**：全面综述转静腔层流、失稳模态（圆形波与螺旋波）、非对称转捩区间以及 RANS/LES 闭合在预测层流转盘 + 湍流静盘共存区时的挑战（标准涡黏模型常因核心旋转或输运过度预测转盘湍流化）。
   - **引言用点**：总括性权威综述，既支撑引言第 1 段，也呼应本文 §6 中 SA 湍流模型必须加剪切修正与间歇限制的物理依据。
8. **Viazzo, S., Poncet, S., Serre, E., Randriamampianina, A. & Bontoux, P. (2012)**, *High-order large eddy simulations of confined rotor–stator flows*, **Flow Turbul. Combust.** 88, 63–75.
   - **核心内容**：高阶谱消失黏性（SVV）LES 清晰解析出静盘侧完全湍流、核心区存在大尺度涡结构延伸、而转盘侧直到 $r/\delta \approx 386$ 附近才开始转捩。
   - **引言用点**：为本文全局计算域 $[180, 550]\delta$ 及核心观测区 $r/\delta \in [304, 420]$ 的参数合理性提供直接定量背书。
9. **Bridel-Bertomeu, T., Gicquel, L. Y. M. & Staffelbach, G. (2017)**, *Large scale motions of multiple limit-cycle high Reynolds number annular and toroidal rotor/stator cavities*, **Phys. Fluids** 29, 065115. DOI: `10.1063/1.4989861`.
   - **核心内容**：高雷诺数环形盘腔 LES 揭示静盘与核心区中存在低周向阶数大尺度非定常结构并跨过腔体与转盘侧发生动力交互。
   - **引言用点**：佐证静盘/核心区非定常扰动中富含低周向阶长波能量（呼应本文红谱比 $\mathcal{R}_s > 1$ 的物理前提）。
10. **Li, S., Zhu, Z., Xie, L., Xie, Y., Wang, R., Du, Q. & Zhu, J. (2025/2026)**,
    - (a) *Direct numerical simulation and linear stability analysis of circular waves in the stator boundary layer of rotor–stator cavity*, **Eur. J. Mech. B/Fluids** 117, 204440 (2025). DOI: `10.1016/j.euromechflu.2025.204440`.
    - (b) *Transient flow dynamics following impulsive rotor speed acceleration in laminar and turbulent rotor–stator cavities*, **Phys. Rev. Fluids** 11, 043902 (2026). DOI: `10.1103/gyvp-3j9b`.
    - **核心内容**：(a) 用三维 DNS 与线性稳定性揭示静盘 Bödewadt 层内向心传播圆形波的产生与经内轮毂附近的反馈回路；(b) 研究转速阶跃加速下层流与湍流盘腔中扰动跨腔调整与径向传播动力学。
    - **引言用点**：紧贴最新前沿，说明封闭盘腔内既存在轮毂/护罩边缘路径，也存在经核心区的跨盘耦合，从而明确界定本文聚焦于**无端壁干扰的核心区跨隙传递与局部粗糙散射机制**。

---

### 主题二：旋转圆盘与转静盘腔边界层的局部/全局不稳定性

11. **Gregory, N., Stuart, J. T. & Walker, W. S. (1955)**, *On the stability of three-dimensional boundary layers with application to the flow due to a rotating disk*, **Phil. Trans. R. Soc. Lond. A** 248, 155–199.
    - **核心内容**：首次用瓷土蒸发实验观测到旋转圆盘上的约 28–32 个定常螺旋涡，并建立无粘拐点横流失稳（Type-I）理论。
12. **Malik, M. R. (1986)**, *The neutral curve for stationary disturbances in rotating-disk flow*, **J. Fluid Mech.** 164, 275–287.
    - **核心内容**：在稳定性方程中完整计入科氏力与流线曲率项，首次算出自由圆盘定常扰动的完整中性曲线，揭示下支黏性–科氏失稳（Type-II）分支。
13. **Lingwood, R. J. (1995)**, *Absolute instability of the boundary layer on a rotating disk*, **J. Fluid Mech.** 299, 33–53；以及 **Lingwood, R. J. (1997a)**, *Absolute instability of the Ekman layer and related rotating flows*, **J. Fluid Mech.** 331, 405–428；**Lingwood, R. J. (1997b)**, *Absolute instability of the boundary-layer flow on a stationary disk*, **J. Fluid Mech.** 344, 317–334.
    - **核心内容**：运用 Briggs–Bers 捏合判据发现自由圆盘在 $R \approx 507$、Ekman 层在更低雷诺数、而静盘 Bödewadt 层在极低雷诺数（$R \approx 21.6$）即出现绝对不稳定性——从理论上解释了为何静盘远早于转盘崩溃为湍流，而转盘在 $285 \lesssim R \lesssim 500$ 这一宽广区间内处于**强对流不稳定（convectively unstable）放大器状态**！
    - **引言用点**：**极为关键的理论支点**——因为转盘在 $R \sim 300\text{–}450$ 是对流不稳定放大器而非自持绝对失稳振荡器，其行波幅值必然由**外部感受性（receptivity）**决定！
14. **Schouveiler, L., Le Gal, P. & Chauve, M. P. (2001)**, *Instabilities of the flow between a rotating and a stationary disk*, **J. Fluid Mech.** 443, 329–350；及 **Serre, E., Tuliska-Sznitko, E. & Bontoux, P. (2004)**, *Coupled numerical and theoretical study of the flow transition between a rotating and a stationary disk*, **Phys. Fluids** 16, 688–706.
    - **核心内容**：实验与三维谱方法 DNS 系统绘制了转静腔中的圆形滚涡（Type-II，主要首发于静盘层向内传播）与螺旋波（Type-I）共存相图。
15. **Viaud, B., Serre, E. & Chomaz, J.-M. (2008, 2011)**, *The elephant mode between two rotating disks*, **J. Fluid Mech.** 598, 451–464 (2008); *Transition to turbulence through steep global-modes cascade in an open rotating cavity*, **J. Fluid Mech.** 688, 493–506 (2011).
    - **核心内容**：证明开式盘腔在足够高局部雷诺数下可通过非线性“象鼻全局模态（elephant global mode）”级联转捩，而在对流不稳定区间内对上游扰动呈指数空间放大。
16. **Imayama, S., Alfredsson, P. H. & Lingwood, R. J. (2014)**, *On the laminar–turbulent transition of the rotating-disk flow: the role of absolute instability*, **J. Fluid Mech.** 745, 132–163；及 **Appelquist, E., Schlatter, P., Alfredsson, P. H. & Lingwood, R. J. (2018)**, *Transition to turbulence in the rotating-disk boundary-layer flow with stationary vortices*, **J. Fluid Mech.** 836, 43–71.
    - **核心内容**：实验与高精 DNS 阐明干净圆盘与含定常粗糙涡圆盘中定常模态、行波模态与二次失稳在转捩进程中的竞争角色。
17. **Xie, Y., Zhu, Z., et al. (2025)**, *Local and global instability of the rotating-disk boundary layer of a rotor–stator cavity*, **J. Fluid Mech.** 1021, A35. DOI: `10.1017/jfm.2025.10736`.
    - **核心内容**：系统研究封闭转静腔转盘边界层的局部线性、全局线性与全局非线性稳定性特征，厘清腔体约束对转盘失稳分支的影响。
    - **引言用点**：直接承接文献——Xie et al. (2025) 回答了转盘层“固有模态如何增长”，本文进一步回答“静盘非定常扰动如何跨隙并通过粗糙元赋予这些模态初始复幅值 $A_j(r_*)$”。
18. **Du, Q., Xie, Y., et al. (2025)**, *Instability characteristics induced by roughness elements in the rotating-disk boundary layer of a rotor–stator cavity*, **Phys. Rev. Fluids** 10, 013901. DOI: `10.1103/PhysRevFluids.10.013901`.
    - **核心内容**：在转静腔转盘上布置离散粗糙元，观察到粗糙元首先诱导定常螺旋涡，随后在其下游涌现出非定常行进波并触发转捩。
    - **引言用点**：**极佳的现象钩子！** 不仅引出亚临界定常粗糙尾迹散射行波（本文 $n_f=-8, n_h=24$ 主基准），还与本文发现的“超临界定常横流涡 $(n_h=26)$ 与非定常入射波持续三波共振放大（$n_f=-10$）”遥相呼应！

---

### 主题三：旋转核心区惯性波、倏逝惯性波与临界层吸收

19. **Greenspan, H. P. (1968)**, *The Theory of Rotating Fluids*, Cambridge University Press.
    - **核心内容**：刚体旋转流体线性波动经典著作，给出 Poincaré 方程、频率限 $|\sigma| < 2\Omega_c$ 的传播惯性波色散关系 $\cos\vartheta = |\sigma|/(2\Omega_c)$ 以及 Ekman 边界层抽吸阻尼理论。
20. **Nosan, Ž., Burmann, F., Davidson, P. A. & Noir, J. (2021)**, *Evanescent inertial waves*, **J. Fluid Mech.** 918, R2. DOI: `10.1017/jfm.2021.343`.
    - **核心内容**：专门研究强迫频率超出惯性波截止频率 $|\sigma| > 2\Omega_c$ 时的**倏逝惯性波（evanescent inertial waves）**空间指数衰减标度、旋转增强衰减效应及有限容器内的响应特征。
    - **引言与 §3 用点**：**为本文旋转核心跨隙倏逝滤波公式 $m^2 = k_h^2 \sigma_{\mathrm{eff}}^2 / (\sigma_{\mathrm{eff}}^2 - 4\Omega_c^2)$ 提供最直接的现代 JFM 理论共鸣！**
21. **Booker, J. R. & Bretherton, F. P. (1967)**, *The critical layer for internal gravity waves in a shear flow*, **J. Fluid Mech.** 27, 513–539；及 **Grimshaw, R. (1975)**, *Internal gravity waves: critical layer absorption in a rotating fluid*, **J. Fluid Mech.** 70, 287–304.
    - **核心内容**：证明内波/旋转惯性–重力波在遇到多普勒内禀频率趋零或匹配科氏频率的剪切临界层时，波动动量通量发生强烈衰减与吸收。
    - **引言与 §3 用点**：解释为何转静腔核心区中靠近静盘 Bödewadt 超调振荡区的惯性频带波（$\sigma(z)\to 0$）不能按无粘均匀 Taylor–Proudman 柱完全无损透射，而受剪切临界层吸收制约。

---

### 主题四：三维边界层“非定常涡扰动 × 表面粗糙度”双线性散射感受性

22. **Ruban, A. I. (1984)**, *On the generation of Tollmien–Schlichting waves by sound*, **Fluid Dyn.** 19, 709–716；及 **Goldstein, M. E. (1985)**, *Scattering of acoustic waves into Tollmien–Schlichting waves by small streamwise variations in surface geometry*, **J. Fluid Mech.** 154, 509–529.
    - **核心内容**：用三层（triple-deck）渐近理论首次阐明长波外部声扰动如何通过壁面短尺度几何起伏的双线性散射完成波长转换，激发边界层不稳定波。
23. **Crouch, J. D. (1992)**, *Localized receptivity of boundary layers*, **Phys. Fluids A** 4, 1408–1414；**Crouch, J. D. (1993)**, *Receptivity of three-dimensional boundary layers*, **AIAA Paper 93-0074**；及 **Choudhari, M. (1994)**, *Roughness-induced generation of crossflow vortices in three-dimensional boundary layers*, **Theor. Comput. Fluid Dyn.** 6, 1–30.
    - **核心内容**：建立有限雷诺数非齐次 Orr–Sommerfeld / 平行摄动双线性散射框架，将粗糙度诱导定常场 $O(h)$ 与外部非定常扰动 $O(\varepsilon)$ 在 $O(\varepsilon h)$ 阶耦合求解三维边界层行进横流波感受性。
    - **引言与 §2 用点**：本文局部与全局 $O(\varepsilon h)$ 混合阶展开（壁面 Taylor 展开项 + 体积交叉对流项）的经典方法论渊源。
24. **Wu, X. (2001)**, *Receptivity of boundary layers with distributed roughness to vortical and acoustic disturbances: a second-order asymptotic theory and comparison with experiments*, **J. Fluid Mech.** 431, 91–133（及局域粗糙伴随篇 **J. Fluid Mech.** 449, 373–393, 2001）.
    - **核心内容**：厳格证明自由流**涡扰动（vortical disturbances）**与壁面粗糙度耦合时，不同于声波主要局限在近壁 Stokes 层，涡扰动穿透边界层主区与粗糙尾迹发生的非线性体积对流耦合起决定性作用。
    - **引言与 §4 用点**：与本文 §4 发现的**“转盘边界层内体积交叉对流源 $|A_{\mathrm{vol}}|$ 强于壁面几何位移项 $|A_{\mathrm{wall}}|$ 达 $18\text{–}265\times$”**形成深刻物理呼应！
25. **Saric, W. S., Reed, H. L. & White, E. B. (2003)**, *Stability and transition of three-dimensional boundary layers*, **Annu. Rev. Fluid Mech.** 35, 413–440.
    - **核心内容**：系统总结三维横流边界层中低湍流度下定常涡主导、稍高非定常环境扰动下**行进横流波占主导**并受微米级表面光洁度强烈调制的实验规律。
26. **Schrader, L.-U., Brandt, L. & Henningson, D. S. (2009)**, *Receptivity mechanisms in three-dimensional boundary-layer flows*, **J. Fluid Mech.** 618, 209–241. DOI: `10.1017/S0022112008004345`.
    - **核心内容**：利用 DNS 与伴随分析对比后掠平板边界层对自由流涡、表面粗糙及二者双线性耦合的感受性，量化双线性涡–粗糙散射在激发不稳定行进横流模态中的高效性。
27. **Borodulin, V. I., Ivanov, A. V., Kachanov, Y. S. & Roschektayev, A. P. (2013)**, *Receptivity coefficients at excitation of cross-flow waves by free-stream vortices in the presence of surface roughness*, **J. Fluid Mech.** 716, 487–527. DOI: `10.1017/jfm.2012.555`.
    - **核心内容**：受控风洞实验精确测定自由流涡与微粗糙元散射激发非定常横流波的复感受性系数，证实波数共振选择规则与线性双参数标度律。
28. **Kurz, H. B. E. & Kloker, M. J. (2014)**, *Receptivity of a swept-wing boundary layer to micron-sized discrete roughness elements*, **J. Fluid Mechanics** 755, 62–82.
    - **核心内容**：后掠翼微米级离散粗糙元 DNS，揭示真实工程机加工/抛光尺度（微米量级）与横流模态激发幅值的定量映射。
    - **引言与 §5 用点**：支撑本文 §5 将无量纲临界高度 $h^*/\delta$ 换算为 $\delta_{\mathrm{ref}}=0.5\,\mathrm{mm}$ 下的抛光（$0.1\,\mu\mathrm{m}$）与机加工（$5\,\mu\mathrm{m}$）物理公差准则。
29. **Guo, Z. & Kloker, M. J. (2026)**, *Swept-wing boundary-layer receptivity to free-stream vortical disturbances*, **J. Fluid Mech.** 1041, A27. DOI: `10.1017/jfm.2026.11937`.
    - **核心内容**：最新三维 DNS 揭示自由流涡扰动在到达后掠翼边界层前经受无粘畸变/滤波演化，其到达边界层外缘时的局部幅相结构直接控制下游横流波激发效率。
    - **引言用点**：**绝佳的最新（2026 JFM）平行对照！** 后掠翼外流是“前缘无粘畸变改变来流涡 $\to$ 边界层接收”，而封闭转静腔则是**“旋转核心跨隙低通滤波筛选静盘湍流谱 $\to$ 转盘粗糙尾迹双线性散射”**。

---

### 主题五：旋转圆盘与转静盘腔感受性直接前作（精准定位本文创新增量）

30. **Wilkinson, S. P. & Malik, M. R. (1985)**, *Stability experiments in the flow over a rotating disk*, **AIAA J.** 23(4), 588–595；及 **Corke, T. C. & Knasiak, K. F. (1998)**, *Stationary travelling cross-flow mode interactions on a rotating disk*, **J. Fluid Mech.** 355, 285–315.
    - **核心内容**：早期圆盘单粗糙点与周期阵列粗糙度实验，揭示离散粗糙元点源尾迹扩展及定常横流涡与行进波之间的三波相位锁定耦合。
31. **Thomas, C. & Davies, C. (2021)**, *An adjoint approach for computing the receptivity of the rotating disc boundary layer to surface roughness*, **J. Fluid Mech.** 926, A16. DOI: `10.1017/jfm.2021.717`.
    - **核心内容**：建立柱坐标旋转圆盘边界层的局部与非平行伴随方法，系统量化一阶定常表面粗糙度对定常横流模态（$\omega_R=0$）的激发效率及非平行修正。
32. **Thomas, C. (2024)**, *Receptivity of the rotating disk boundary layer to traveling disturbances*, **Phys. Fluids** 36, 014114. DOI: `10.1063/5.0185086`.
    - **核心内容**：将旋转圆盘伴随感受性推广至**非定常行进波（$\omega_R \neq 0$）**，计算了动量体积力与非定常壁面运动的一阶直接感受性系数（本文局部算子已复现其图 2 中性曲线与增长率图作为基准验证）。
    - **与本文的关键分野**：Thomas (2024) 处理的是开放单盘的一阶非定常源直接激发；若无非定常壁面振动，定常粗糙元在一阶理论中无法激发行波，必须进入本文的二阶“外源波 × 定常粗糙”双线性散射。
33. **Zhang, H. & Liu, J. (2026)**, *Effects of surface mass flux on the stability and receptivity of the rotor boundary layer in a rotor–stator system*, **Phys. Fluids** 38, 104105. DOI: `10.1063/5.0350595`.
    - **核心内容**：作为本课题组的直接前期工作，建立了 Batchelor 流态转静腔转盘边界层（含壁面吹吸质量通量）的局部平行空间稳定性与一阶转盘壁面局域强迫感受性模型，对比了 Type-I 与 Type-II 对转盘直接壁面激励的响应。
    - **引言中如何体面拉升本文（JFM 级增量阐述）**：明确指出 Zhang & Liu (2026) 假设激励直接施加在转盘壁面上且限于局部平行一阶线性响应；而在真实无主动激励的盘腔中，非定常能量源自对侧**静盘边界层**。本文由此实现三重跨越：① 引入**跨旋转核心区的全腔传递与低通滤波机制**；② 建立**长波穿透 + 转盘粗糙元定常尾迹 $O(\varepsilon h)$ 双线性体积/壁面散射理论**；③ 构建**二维非平行全局 HLNS 求解与空间双正交伴随提取框架**，在全腔尺度定量闭合直接路径与散射路径的微米级临界粗糙度竞争图景。

---

## 3. 引文核查防错提醒（写初稿时务必避开的 4 个细节坑）

> [!CAUTION]
> 以下四处细节在此前草稿/笔记中容易混淆，撰写英文引言时请严格按核实后的准确事实表述：

1. **切勿混淆两篇 Li et al. (2025 / 2026) 的具体物理内容**：
   - `10.1016/j.euromechflu.2025.204440`（*Eur. J. Mech. B/Fluids* 117, 2025）研究的是定常转速下**静盘 Bödewadt 层圆形波（circular waves）的 DNS 与稳定性及内径/轮毂附近反馈**；
   - `10.1103/gyvp-3j9b`（*Phys. Rev. Fluids* 11, 2026）研究的是**转盘转速脉冲加速（impulsive acceleration）下层流与湍流盘腔的瞬态动力学演化**。引用时应准确概括为“近期封闭盘腔 DNS 揭示了静盘失稳波与瞬态扰动在腔体核心及端壁间的复杂跨区传播”。
2. **切勿混淆两篇 Itoh (1992) 实验**：
   - 证明“封闭盘腔内静盘在 $Re_r \sim 10^4$ 先湍流、转盘到 $Re_r \simeq 3.1\times 10^5$ 才湍流”的是 **Itoh, Yamada, Imao & Gonda (1992, *Exp. Therm. Fluid Sci.* 5, 359–368)**；另一篇 Itoh & Hasegawa (1992/1994) 测的是自由单盘湍流边界层雷诺应力。
3. **区分 Thomas & Davies (2021, *JFM*) 与 Thomas (2024, *PoF*) 的期刊出处**：
   - 2021 年定常粗糙度感受性发在 *J. Fluid Mech.* (926, A16)；2024 年行进波感受性发在 *Phys. Fluids* (36, 014114)。
4. **准确表述 Crouch 与 Choudhari 的年份与载体**：
   - 局部非渐近有限雷诺数感受性方法引 **Crouch (1992, *Phys. Fluids A* 4, 1408)**；三维横流粗糙度–声/涡散射引 **Choudhari (1994, *Theor. Comput. Fluid Dyn.* 6, 1–30)** 与 **Crouch (1993, AIAA Paper 93-0074 / 1994 *PoF*)**。

---

## 4. 可直接复制的 JFM 核心文献 BibTeX 库

以下 BibTeX 条目已按 JFM `jfm.bst` 标准格式整理，可直接粘入 `references.bib`：

```bibtex
@article{Batchelor1951,
  author  = {Batchelor, G. K.},
  title   = {Note on a class of solutions of the {Navier--Stokes} equations representing steady rotationally symmetric flow},
  journal = {Q. J. Mech. Appl. Math.},
  volume  = {4},
  pages   = {29--41},
  year    = {1951}
}

@article{Stewartson1953,
  author  = {Stewartson, K.},
  title   = {On the flow between two rotating coaxial disks},
  journal = {Proc. Camb. Phil. Soc.},
  volume  = {49},
  pages   = {333--341},
  year    = {1953}
}

@article{DailyNece1960,
  author  = {Daily, J. W. and Nece, R. E.},
  title   = {Chamber dimension effects on induced flow and frictional resistance of enclosed rotating disks},
  journal = { Trans. ASME J. Basic Eng.},
  volume  = {82},
  pages   = {217--230},
  year    = {1960}
}

@article{Gregory1955,
  author  = {Gregory, N. and Stuart, J. T. and Walker, W. S.},
  title   = {On the stability of three-dimensional boundary layers with application to the flow due to a rotating disk},
  journal = {Phil. Trans. R. Soc. Lond. A},
  volume  = {248},
  pages   = {155--199},
  year    = {1955}
}

@book{Greenspan1968,
  author    = {Greenspan, H. P.},
  title     = {The Theory of Rotating Fluids},
  publisher = {Cambridge University Press},
  year      = {1968}
}

@article{BookerBretherton1967,
  author  = {Booker, J. R. and Bretherton, F. P.},
  title   = {The critical layer for internal gravity waves in a shear flow},
  journal = {J. Fluid Mech.},
  volume  = {27},
  pages   = {513--539},
  year    = {1967}
}

@article{Grimshaw1975,
  author  = {Grimshaw, R.},
  title   = {Internal gravity waves: critical layer absorption in a rotating fluid},
  journal = {J. Fluid Mech.},
  volume  = {70},
  pages   = {287--304},
  year    = {1975}
}

@article{Goldstein1985,
  author  = {Goldstein, M. E.},
  title   = {Scattering of acoustic waves into {Tollmien--Schlichting} waves by small streamwise variations in surface geometry},
  journal = {J. Fluid Mech.},
  volume  = {154},
  pages   = {509--529},
  year    = {1985}
}

@article{WilkinsonMalik1985,
  author  = {Wilkinson, S. P. and Malik, M. R.},
  title   = {Stability experiments in the flow over a rotating disk},
  journal = {AIAA J.},
  volume  = {23},
  number  = {4},
  pages   = {588--595},
  year    = {1985}
}

@article{Malik1986,
  author  = {Malik, M. R.},
  title   = {The neutral curve for stationary disturbances in rotating-disk flow},
  journal = {J. Fluid Mech.},
  volume  = {164},
  pages   = {275--287},
  year    = {1986}
}

@article{Itoh1992,
  author  = {Itoh, M. and Yamada, Y. and Imao, S. and Gonda, M.},
  title   = {Experiments on turbulent flow due to an enclosed rotating disk},
  journal = {Exp. Therm. Fluid Sci.},
  volume  = {5},
  number  = {3},
  pages   = {359--368},
  year    = {1992}
}

@article{Crouch1992,
  author  = {Crouch, J. D.},
  title   = {Localized receptivity of boundary layers},
  journal = {Phys. Fluids A},
  volume  = {4},
  pages   = {1408--1414},
  year    = {1992}
}

@article{Choudhari1994,
  author  = {Choudhari, M.},
  title   = {Roughness-induced generation of crossflow vortices in three-dimensional boundary layers},
  journal = {Theor. Comput. Fluid Dyn.},
  volume  = {6},
  pages   = {1--30},
  year    = {1994}
}

@article{Lingwood1995,
  author  = {Lingwood, R. J.},
  title   = {Absolute instability of the boundary layer on a rotating disk},
  journal = {J. Fluid Mech.},
  volume  = {299},
  pages   = {33--53},
  year    = {1995}
}

@article{Lingwood1997,
  author  = {Lingwood, R. J.},
  title   = {Absolute instability of the {Ekman} layer and related rotating flows},
  journal = {J. Fluid Mech.},
  volume  = {331},
  pages   = {405--428},
  year    = {1997}
}

@article{CorkeKnasiak1998,
  author  = {Corke, T. C. and Knasiak, K. F.},
  title   = {Stationary travelling cross-flow mode interactions on a rotating disk},
  journal = {J. Fluid Mech.},
  volume  = {355},
  pages   = {285--315},
  year    = {1998}
}

@article{LygrenAndersson2001,
  author  = {Lygren, M. and Andersson, H. I.},
  title   = {Turbulent flow between a rotating and a stationary disk},
  journal = {J. Fluid Mech.},
  volume  = {426},
  pages   = {297--326},
  year    = {2001}
}

@article{Schouveiler2001,
  author  = {Schouveiler, L. and Le Gal, P. and Chauve, M. P.},
  title   = {Instabilities of the flow between a rotating and a stationary disk},
  journal = {J. Fluid Mech.},
  volume  = {443},
  pages   = {329--350},
  year    = {2001}
}

@article{Wu2001,
  author  = {Wu, X.},
  title   = {Receptivity of boundary layers with distributed roughness to vortical and acoustic disturbances: a second-order asymptotic theory and comparison with experiments},
  journal = {J. Fluid Mech.},
  volume  = {431},
  pages   = {91--133},
  year    = {2001}
}

@article{Saric2003,
  author  = {Saric, W. S. and Reed, H. L. and White, E. B.},
  title   = {Stability and transition of three-dimensional boundary layers},
  journal = {Annu. Rev. Fluid Mech.},
  volume  = {35},
  pages   = {413--440},
  year    = {2003}
}

@article{Serre2004,
  author  = {Serre, E. and Tuliska-Sznitko, E. and Bontoux, P.},
  title   = {Coupled numerical and theoretical study of the flow transition between a rotating and a stationary disk},
  journal = {Phys. Fluids},
  volume  = {16},
  pages   = {688--706},
  year    = {2004}
}

@article{Randriamampianina2006,
  author  = {Randriamampianina, A. and Poncet, S.},
  title   = {Turbulence characteristics of the {B\"odewadt} layer in a large enclosed rotor-stator system},
  journal = {Phys. Fluids},
  volume  = {18},
  pages   = {055104},
  year    = {2006},
  doi     = {10.1063/1.2204049}
}

@article{Schrader2009,
  author  = {Schrader, L.-U. and Brandt, L. and Henningson, D. S.},
  title   = {Receptivity mechanisms in three-dimensional boundary-layer flows},
  journal = {J. Fluid Mech.},
  volume  = {618},
  pages   = {209--241},
  year    = {2009},
  doi     = {10.1017/S0022112008004345}
}

@article{Launder2010,
  author  = {Launder, B. E. and Poncet, S. and Serre, E.},
  title   = {Laminar, transitional, and turbulent flows in rotor-stator cavities},
  journal = {Annu. Rev. Fluid Mech.},
  volume  = {42},
  pages   = {229--248},
  year    = {2010}
}

@article{Viaud2011,
  author  = {Viaud, B. and Serre, E. and Chomaz, J.-M.},
  title   = {Transition to turbulence through steep global-modes cascade in an open rotating cavity},
  journal = {J. Fluid Mech.},
  volume  = {688},
  pages   = {493--506},
  year    = {2011}
}

@article{Viazzo2012,
  author  = {Viazzo, S. and Poncet, S. and Serre, E. and Randriamampianina, A. and Bontoux, P.},
  title   = {High-order large eddy simulations of confined rotor--stator flows},
  journal = {Flow Turbul. Combust.},
  volume  = {88},
  pages   = {63--75},
  year    = {2012}
}

@article{Borodulin2013,
  author  = {Borodulin, V. I. and Ivanov, A. V. and Kachanov, Y. S. and Roschektayev, A. P.},
  title   = {Receptivity coefficients at excitation of cross-flow waves by free-stream vortices in the presence of surface roughness},
  journal = {J. Fluid Mech.},
  volume  = {716},
  pages   = {487--527},
  year    = {2013},
  doi     = {10.1017/jfm.2012.555}
}

@article{Imayama2014,
  author  = {Imayama, S. and Alfredsson, P. H. and Lingwood, R. J.},
  title   = {On the laminar--turbulent transition of the rotating-disk flow: the role of absolute instability},
  journal = {J. Fluid Mech.},
  volume  = {745},
  pages   = {132--163},
  year    = {2014}
}

@article{KurzKloker2014,
  author  = {Kurz, H. B. E. and Kloker, M. J.},
  title   = {Receptivity of a swept-wing boundary layer to micron-sized discrete roughness elements},
  journal = {J. Fluid Mech.},
  volume  = {755},
  pages   = {62--82},
  year    = {2014}
}

@article{BridelBertomeu2017,
  author  = {Bridel-Bertomeu, T. and Gicquel, L. Y. M. and Staffelbach, G.},
  title   = {Large scale motions of multiple limit-cycle high {Reynolds} number annular and toroidal rotor/stator cavities},
  journal = {Phys. Fluids},
  volume  = {29},
  pages   = {065115},
  year    = {2017},
  doi     = {10.1063/1.4989861}
}

@article{Appelquist2018,
  author  = {Appelquist, E. and Schlatter, P. and Alfredsson, P. H. and Lingwood, R. J.},
  title   = {Transition to turbulence in the rotating-disk boundary-layer flow with stationary vortices},
  journal = {J. Fluid Mech.},
  volume  = {836},
  pages   = {43--71},
  year    = {2018}
}

@article{Nosan2021,
  author  = {Nosan, {\v Z}. and Burmann, F. and Davidson, P. A. and Noir, J.},
  title   = {Evanescent inertial waves},
  journal = {J. Fluid Mech.},
  volume  = {918},
  pages   = {R2},
  year    = {2021},
  doi     = {10.1017/jfm.2021.343}
}

@article{ThomasDavies2021,
  author  = {Thomas, C. and Davies, C.},
  title   = {An adjoint approach for computing the receptivity of the rotating disc boundary layer to surface roughness},
  journal = {J. Fluid Mech.},
  volume  = {926},
  pages   = {A16},
  year    = {2021},
  doi     = {10.1017/jfm.2021.717}
}

@article{Thomas2024,
  author  = {Thomas, C.},
  title   = {Receptivity of the rotating disk boundary layer to traveling disturbances},
  journal = {Phys. Fluids},
  volume  = {36},
  pages   = {014114},
  year    = {2024}
}

@article{Du2025,
  author  = {Du, Q. and Xie, Y. and others},
  title   = {Instability characteristics induced by roughness elements in the rotating-disk boundary layer of a rotor-stator cavity},
  journal = {Phys. Rev. Fluids},
  volume  = {10},
  pages   = {013901},
  year    = {2025},
  doi     = {10.1103/PhysRevFluids.10.013901}
}

@article{Xie2025,
  author  = {Xie, Y. and Zhu, Z. and others},
  title   = {Local and global instability of the rotating-disk boundary layer of a rotor--stator cavity},
  journal = {J. Fluid Mech.},
  volume  = {1021},
  pages   = {A35},
  year    = {2025},
  doi     = {10.1017/jfm.2025.10736}
}

@article{Li2025EJMBF,
  author  = {Li, S. and Zhu, Z. and Xie, L. and Xie, Y. and Wang, R. and Du, Q. and Zhu, J.},
  title   = {Direct numerical simulation and linear stability analysis of circular waves in the stator boundary layer of rotor--stator cavity},
  journal = {Eur. J. Mech. B/Fluids},
  volume  = {117},
  pages   = {204440},
  year    = {2025},
  doi     = {10.1016/j.euromechflu.2025.204440}
}

@article{Li2026PRF,
  author  = {Li, S. and Zhu, Z. and Xie, L. and Xie, Y. and Wang, R. and Du, Q. and Zhu, J.},
  title   = {Transient flow dynamics following impulsive rotor speed acceleration in laminar and turbulent rotor-stator cavities},
  journal = {Phys. Rev. Fluids},
  volume  = {11},
  pages   = {043902},
  year    = {2026},
  doi     = {10.1103/gyvp-3j9b}
}

@article{GuoKloker2026,
  author  = {Guo, Z. and Kloker, M. J.},
  title   = {Swept-wing boundary-layer receptivity to free-stream vortical disturbances},
  journal = {J. Fluid Mech.},
  volume  = {1041},
  pages   = {A27},
  year    = {2026},
  doi     = {10.1017/jfm.2026.11937}
}

@article{ZhangLiu2026,
  author  = {Zhang, H. and Liu, J.},
  title   = {Effects of surface mass flux on the stability and receptivity of the rotor boundary layer in a rotor--stator system},
  journal = {Phys. Fluids},
  volume  = {38},
  pages   = {104105},
  year    = {2026},
  doi     = {10.1063/5.0350595}
}
```
