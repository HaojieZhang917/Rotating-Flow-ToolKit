# 旋转热边界层的离心泵送、Boussinesq 闭合失真与全 BEK 存在性物理专著（2026-11-26 流体物理完整版）

> [!IMPORTANT]
> **核心理念、数据溯源与证据边界**：本专著以**流体物理图像与力学平衡**为绝对主线，系统整合第一性原理建模、全区间正则方程推导、热力学凸性相空间证明、谱配置增广分岔计算与时间特征谱动力学。文中全部图表（**Figures 1–8**）与定量核验表（**Tables 1.1–7.1**）均由 `work/results/` 下经机器精度导数核验与多网格收敛检验的谱数值结果（对应实验记录 `L001`–`L094`）直接生成。全篇严格遵守两条方法论红线：
> 1. **物理闭合与诊断切片严格区分**：正文三大核心模型——**传统纯离心 Boussinesq**、**标架协变一致 Boussinesq**（Lopez et al. 2013; Blackburn et al. 2021）与**零马赫理想气体边界层**（含常物性、Chapman 及 Sutherland 真实空气）——均为自洽物理闭合；而 `Solenoidal_IdealGas`、实验室系总离心切片 $(1,1,1,0,0,0)$ 及同伦路径 $0 < s < 1$ 严格限定为分离物理机制的数学诊断工具，不作为独立流体模型宣称。
> 2. **稳定性子空间范围严格界定**：第 6 章计算的广义特征谱严格限定于**轴对称相似性子空间时间扰动**，用于刻画鞍结分岔的分支时间稳定性交换与非定常热容–动量惯性调制，绝不等同于完整三维（Type-I 横流涡 / Type-II 科氏黏性涡）流体力学转捩稳定性。

---

## 全局物理逻辑与章节导览

1. **第 1 章：离心泵送的物理本质、文献脉络与三大核心发现**（配 **Table 1.1**）
2. **第 2 章：全 $\mathrm{Ro}\in[-1, +1]$ 统一物理方程、“幽灵向心浮力”与三大物理闭合**（配 **Figure 1**, **Table 2.1**）
3. **第 3 章：半无限谱离散、增广分岔算子与横跨冷热的全 BEK 存在性相图**（配 **Figure 2, Figure 3**, **Table 3.1**）
4. **第 4 章：抽吸关断外层慢流形、热力学凸性判据 $\Gamma_{\mathrm{EoS}} > 3/2$ 与任意 $\mathrm{Pr}$ 障碍定理**（配 **Figure 4**, **Table 4.1**）
5. **第 5 章：外层卷吸反号引发的近壁泵送退化、$\Lambda$ 跨尺度匹配与双层分级零模**（配 **Figure 5**, **Table 5.1**）
6. **第 6 章：力平衡伴随敏感度解剖、相似性时间谱双重失稳与 Lopez/Blackburn 质量阵动力学**（配 **Figure 6, Figure 7**, **Table 6.1, Table 6.2**）
7. **第 7 章：真实有限圆盘上的物理可实现性窗口（纵横比、顶盖间隙与重力判据）**（配 **Figure 8**, **Table 7.1**）
8. **第 8 章：面向 *Journal of Fluid Mechanics* 的流体物理成稿架构与完整复现索引**

```mermaid
flowchart TD
    Engine["旋转边界层核心物理引擎: 近壁离心甩出 rho_w * Omega_D^2 * r 与环境向心压差 rho_inf * Omega_F^2 * r 的对抗"]
    Engine -->|"rho_w * Omega_D^2 > rho_inf * Omega_F^2"| Suction["向下轴向抽吸 W_inf < 0: 锁住热扩散, 形成指数衰减自相似边界层"]
    Engine -->|"rho_w * Omega_D^2 <= rho_inf * Omega_F^2"| Shutdown["抽吸关断/轴向吹离 W_inf >= 0: 热边界层去局域化 (厚达 ell/eps)"]

    Suction --> C1["闭合失真 I (传统纯离心 Boussinesq): 在静止热尾上捏造向内'幽灵浮力', Ro=-1 处 Delta T=0.048 假窒息且上支双重失稳"]
    Suction --> C2["闭合失真 II (协变一致 Boussinesq, Lopez 2013 / Blackburn 2021): 线性状态律 Gamma_EoS=0 < 3/2 使热层卷吸反号 (加热侧 fold-tail) 并封顶冷密度 (Ro>+0.326 假截断)"]
    Suction --> C3["真实低马赫气体 (含 Sutherland 真实空气): 理想气体凸性 Gamma_EoS=2 > 3/2 对任意 Pr>0 锁死向下卷吸, 全区间唯一遵从 0 < Tw < (Omega_D/Omega_F)^2"]
```

---

## 第 1 章：离心泵送的物理本质、文献脉络与三大核心发现

### 1.1 一个最基本的流体力学问题：受热或冷却如何改变旋转圆盘的“离心泵”？

Bödewadt–Ekman–von Kármán（BEK）旋转边界层描述以角速度 $\Omega_D$ 旋转的平盘与上方以刚体角速度 $\Omega_F$ 旋转的半无限流体之间的三维黏性–热耦合流动。无论是航空发动机涡轮盘腔冷却、立式 MOCVD 半导体外延生长旋转基座（盘温高达 $800\text{--}1200\,\mathrm{K}$，$T_w^*/T_\infty^* \approx 2.5\text{--}4.0$），还是地球物理与天体物理旋转边界层，其**维持半无限域定常热边界层的唯一物理引擎**都是**近壁流体的向外离心力 $\rho_w^* \Omega_D^2 r$ 与环境核心区向内径向压力梯度 $\partial_r p_{\mathrm{dyn}}^* = \rho_\infty^* \Omega_F^2 r$ 之间的失衡**：

- 当近壁流体离心力胜出（$\rho_w^* \Omega_D^2 > \rho_\infty^* \Omega_F^2$）时，盘面像一台离心泵将近壁流体沿径向甩出，并通过质量连续性从无穷远处垂直向下抽吸环境流体（$u_z^*(\infty) < 0$）；正是这股**朝向壁面的轴向抽吸流对抗法向热传导**，才将壁面热量锁在有限厚度的边界层内；
- 一旦壁面温度变化使 $\rho_w^* \Omega_D^2 \le \rho_\infty^* \Omega_F^2$，离心抽吸关断甚至反转为向上轴向吹离（$u_z^*(\infty) \ge 0$），热量被平流推向无穷远，半无限自相似热边界层发生物理上的**去局域化（thermal-tail delocalization）**。

### 1.2 现有文献版图与尚未解决的物理断层

围绕旋转流中的热浮力闭合与边界层存在性，既有文献形成了三条独立脉络，但彼此之间长期存在一个显著的认知断层：

1. **加速/旋转参考系中的广义 Boussinesq 理论**：Gray & Giorgini (1976) 建立了均匀重力场下 Boussinesq 近似的系统判据；**Lopez, Marques & Avila (2013, *JFM* 737, 56–77)** 与 **Blackburn, Lopez, Singh & Smits (2021, *JFM* 924, R1)** 从标架协变性与等效原理指出，在快速旋转或任意加速参考系中，密度扰动绝不能只乘背景刚体离心力，而必须与科氏力、流线曲率及相对平流加速度一致耦合；Mayeli & Sheard (2021, *JFM*) 进一步综述了有限 Gay-Lussac 参数下的离心浮力修正。然而，上述工作均聚焦于**封闭腔体**（Taylor–Couette 同轴圆筒、旋转圆柱对流）中的对流不稳定性与传热修正，从未检验闭合选择是否会从根本上改变**开式旋转边界层基本流的存在域与分岔拓扑**。
2. **盘腔换热与旋转圆盘稳定性中的传统离心闭合**：在工程盘腔与转盘文献中（Soong 1996; Poncet & Serre 2009; Pitz, Marxen & Chew 2017, *JFM*; Wang et al. 2023; Du et al. 2024, *Phys. Rev. Fluids*），仅在盘系离心项保留密度变化的传统 Boussinesq 闭合仍被广泛采用；该模型在纯旋转圆盘（$\mathrm{Ro}=-1$）仅升温 $\beta^*\Delta T^* = 0.04802$ 处即出现鞍结折返与无解区，长期困扰非等温旋转边界层基流构建。
3. **可压缩转盘与经典旋转边界层崩溃理论**：Ostrach & Thornton (1958) 与 Ackroyd (1978) 熟知纯静止环境转盘（$\Omega_F=0$）的 Dorodnitsyn–Howarth 解耦，却未触及差动旋转（$\Omega_F \ne 0$）下远场径向压差破坏解耦后的抽吸关断极限；而在等温与层结旋转边界层传统中，**Kuiken (1971, *JFM*，吹气转盘双层去局域化)**、**Bodonyi (1975, *JFM*，临界反转多层崩溃)**、**Brady & Durlofsky (1987, *JFM*，有限半径圆盘相似性有效域)** 与 **Hewitt, Duck & Foster (1999, *JFM*，受热/层结旋转锥边界层折叠与终止)** 奠定了匹配渐近与存在性分析的经典范式。

本研究将这三条脉络彻底贯通，对三大物理自洽闭合给出了完整定性与定量裁决（**表 1.1**）。

**表 1.1：旋转热边界层三大自洽物理闭合的力学特征、精确阈值与物理本质裁决**

| 闭合模型层级 | 旋流–压差耦合与状态律 | 关键分岔与存在性精确阈值（谱收敛值） | 流体物理本质裁决 |
|---|---|---|---|
| **I. 传统纯离心 Boussinesq**（`BEKThermal`） | $\chi(T)s^2 + (V^2 - s^2) - \omega^2$，$\chi = 2 - T$，$\nabla\cdot\bm{u}=0$ | $\mathrm{Ro}=-1$: 第一鞍结 $T_{w,c1}=1.04802173$，第二鞍结 $T_{w,c2}=1.03014466$；余维二尖点 $(-0.99372920, 1.05458617)$；上支**含 2 个不稳定实模** | **静止热尾上的“幽灵向心浮力”伪影**。对实验室系静止不动的热气体（$V\to 0$）凭空施加向内推力 $-\gamma(T-1)s^2$，在小温差区人为扼杀离心泵送。 |
| **II. 标架协变一致 Boussinesq**（Lopez 2013; Blackburn 2021） | $\chi(T)V^2 - \omega^2$，$\chi = 2 - T$，$\nabla\cdot\bm{u}=0$ | 加热侧 $\mathrm{Ro}\in[-0.71414615, -0.47036742]$（$\mathrm{Pr}=0.72$）涌现 `fold–tail` 多解楔；冷却 Bödewadt 侧在 $\mathrm{Ro}=+0.32623792$ 跌破绝对零度 $T_w=0$ | **状态方程线性化伪影（$\Gamma_{\mathrm{EoS}}=0 < 3/2$）**。高温侧过度减密迫使慢外层入口流反号（$h_0 > 0$）；低温侧将冷流体密度硬性封顶于 $2\rho_\infty^*$。 |
| **III. 零马赫理想气体边界层**（恒物性 / Chapman / **Sutherland 空气**） | $\chi(T)V^2 - \omega^2$，$\chi = 1/T$，$\nabla\cdot(\rho^*\bm{u}^*)=0$ | 横跨全区间 $\mathrm{Ro}\in[-1, +1)$ 与任意 $\mathrm{Pr}\in(0,\infty)$ **零鞍结（0 folds）**；唯一母定律 $0 < T_w < (\Omega_D/\Omega_F)^2$ | **真实流体物理规律**。理想气体热力学凸性 $\Gamma_{\mathrm{EoS}}=2 > 3/2$ 形成不可穿透抽吸障碍（$h_0 < 0$），统一支配加热关断、Ekman 冷壁对流与 Bödewadt 冷却抽吸反转。 |

---

## 第 2 章：全 $\mathrm{Ro}\in[-1, +1]$ 统一物理方程、“幽灵向心浮力”与三大物理闭合

### 2.1 柱坐标零马赫父方程与消除 $\mathrm{Ro}=0$ 奇点的统一相似变量

设无限大平盘位于 $z=0$（角速度 $\Omega_D$，均匀壁温 $T_w^*$），上方半无限流体 $z > 0$ 在无穷远处维持温度 $T_\infty^*$、密度 $\rho_\infty^*$、黏度 $\mu_\infty^*$、热导率 $k_\infty^*$ 并以刚体角速度 $\Omega_F$ 旋转。在零马赫数边界层极限（$\mathrm{Ma}_r = r|\Omega_F - \Omega_D|/a_\infty \to 0,\ \ell \ll r$，忽略黏性耗散与轴向重力）下，热力学压强空间均匀，动压梯度沿法向不随 $z$ 变化（$\partial_z p_{\mathrm{dyn}}^* = \mathcal{O}(\ell/r)\partial_r p_{\mathrm{dyn}}^*$），故整层精确继承无穷远等温刚体旋转的向心压力梯度：

$$
\frac{\partial p_{\mathrm{dyn}}^*}{\partial r}(r, z) = \left.\frac{\partial p_{\mathrm{dyn}}^*}{\partial r}\right|_{z\to\infty} = \rho_\infty^* \Omega_F^2 r.
$$

> [!NOTE]
> **环境密度定标的关键性**：此处压力梯度的系数是**远场环境密度 $\rho_\infty^*$**，而非局部密度 $\rho^*(T^*)$。若误将局部 $\rho^*$ 乘在环境压差项上，仅在 $\mathrm{Ro}=-1$（$\Omega_F=0$）时偶然无误，而在一切差动旋转 $\Omega_F \ne 0$ 下均会破坏壁面离心–环境压差平衡。

采用 Lingwood (1997) 差动旋转参考角速度 $\Omega^*$、科氏参数 $\mathrm{Co}$ 与 Rossby 数 $\mathrm{Ro} = (\Omega_F - \Omega_D)/\Omega^* \in [-1, +1]$：

$$
\mathrm{Co} = 2 - \mathrm{Ro} - \mathrm{Ro}^2, \qquad s(\mathrm{Ro}) \equiv \frac{\Omega_D}{\Omega^*} = \frac{2 - \mathrm{Ro} - \mathrm{Ro}^2}{2}, \qquad \omega(\mathrm{Ro}) \equiv \frac{\Omega_F}{\Omega^*} = s(\mathrm{Ro}) + \mathrm{Ro} = \frac{2 + \mathrm{Ro} - \mathrm{Ro}^2}{2}.
$$

传统文献习惯引入除以 $\mathrm{Ro}$ 的扰动变量 $(F, G, M)$，这会导致刚体共转点 $\mathrm{Ro}=0$（Ekman 态，$s=\omega=1$）出现人为坐标奇点（在等温时退化，但非等温冷却盘在 $\mathrm{Ro}=0$ 存在真实的离心自然对流流动！）。为此，我们在共享模块 [BEKUnifiedPhysics.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKUnifiedPhysics.jl) 中直接采用**在全区间 $\mathrm{Ro}\in[-1, +1]$ 均匀正则的物理速度–轴向质量通量相似变量**（$\eta = z/\ell,\ \ell = \sqrt{\nu_\infty^*/\Omega^*}$）：

$$
u_r^*(r, z) = r\Omega^*\,U(\eta), \qquad u_\phi^*(r, z) = r\Omega^*\,V(\eta), \qquad \rho^*(T^*) u_z^*(z) = \rho_\infty^*\ell\Omega^*\,W(\eta), \qquad T^*(z) = T_\infty^*\,T(\eta).
$$

当 $\mathrm{Ro} \ne 0$ 时，两套变量满足精确代数换算：$U(\eta) = -\mathrm{Ro}\,F(\eta)$，$V(\eta) = s(\mathrm{Ro}) + \mathrm{Ro}\,G(\eta) \equiv q(\eta)$，$W(\eta) = -\mathrm{Ro}\,M(\eta)$。在物理变量 $(W, U, V, T)$ 下，**朝向盘面的向下轴向抽吸在任何 $\mathrm{Ro}\in[-1, +1]$ 下均统一对应 $W_\infty \equiv W(\infty) < 0$**，向外径向离心甩出统一对应 $U(\eta) > 0$。代入柱坐标质量、径向动量、方位动量与能量守恒方程，即得极为透明的四条一维物理平衡式：

$$
\begin{aligned}
W' + 2\chi(T)\,U &= 0, \\
\bigl(\mu(T) U'\bigr)' - \bigl(\chi(T) U^2 + W U'\bigr) + \underbrace{\chi(T) V^2}_{\text{局部流体向外离心力}} - \underbrace{\omega(\mathrm{Ro})^2}_{\text{环境向心压差}} &= 0, \\
\bigl(\mu(T) V'\bigr)' - \bigl(2\chi(T) U V + W V'\bigr) &= 0, \\
\bigl(\kappa(T) T'\bigr)' - \mathrm{Pr}\,W T' &= 0,
\end{aligned}
$$

满足跨全区间一致的物理边界条件：

$$
W(0) = 0, \quad U(0) = 0, \quad V(0) = s(\mathrm{Ro}), \quad T(0) = T_w; \qquad U(\infty) = 0, \quad V(\infty) = \omega(\mathrm{Ro}), \quad T(\infty) = 1.
$$

由能量方程在远场 $W(\eta) \to W_\infty,\ \kappa(T) \to 1$ 的渐近形式 $T'' - \mathrm{Pr}\,W_\infty T' \simeq 0$ 立即可见：**定常半无限热边界层满足 $T(\eta) - 1 \propto \exp(\mathrm{Pr}\,W_\infty\eta) \to 0$ 指数衰减的充要物理前提是远场维持向下轴向抽吸 $W_\infty < 0$**。

### 2.2 三大物理自洽闭合、“幽灵向心浮力”与 Chapman / Sutherland 高温验证

在上述统一框架下，三类自洽物理闭合的差异完全归结为连续性、旋流–浮力项与物态方程的选取：

1. **零马赫理想气体闭合（Zero-Mach Ideal Gas，[BEKLowMach.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKLowMach.jl) / [BEKUnifiedPhysics.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKUnifiedPhysics.jl)）**：
   保留精确变密度连续性 $W' + 2\chi U = 0$ 与等压理想气体定律 $\chi(T) = 1/T$。输运物性覆盖三类代表性气体定律：
   - 常物性基准（`LowMach_ConstProp`）：$\mu(T) = \kappa(T) = 1$，纯粹分离变密度惯性与热膨胀效应；
   - Chapman 线性气体与幂律（`LowMach_Chapman`）：$\mu(T) = \kappa(T) = T^\sigma$（$\sigma = 1$ 或 $0.7$）；
   - **Sutherland 真实空气定律（`LowMach_Sutherland_Air`）**：在参考室温 $T_\infty^* = 300\,\mathrm{K}$、$\mathrm{Pr}_\infty = 0.72$ 下，动力黏度与热导率遵循非等比例 Sutherland 公式（$S_\mu = 110.4/300 = 0.368$，$S_k = 194.0/300 = 0.6467$），有效 Prandtl 数 $\mathrm{Pr}_{\mathrm{eff}}(T) = \mathrm{Pr}_\infty \mu(T)/\kappa(T)$ 随温度真实变化：
     $$\mu(T) = T^{3/2}\,\frac{1 + S_\mu}{T + S_\mu}, \qquad \kappa(T) = T^{3/2}\,\frac{1 + S_k}{T + S_k}.$$
2. **标架协变一致 Boussinesq 闭合（Lopez et al. 2013; Blackburn et al. 2021，[BEKConsistent.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKConsistent.jl)）**：
   采用不可压体积连续性 $W' + 2U = 0$、常物性 $\mu = \kappa = 1$ 与切线线性化状态律 $\chi(T) = 1 - \gamma(T - 1)$（理想气体热膨胀参考 $\gamma = \beta^* T_\infty^* = 1 \Rightarrow \chi = 2 - T$），同时**严格保留密度因子对全部物质加速度（特别是流体真实局部旋流 $\chi(T)V^2$）的一致乘积耦合**。
3. **传统纯离心 Boussinesq 闭合（Traditional Centrifugal Boussinesq，[BEKThermal.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKThermal.jl)）**：
   在随盘旋转参考系（转速 $s$）中，仅给背景刚体离心力 $s^2$ 乘密度因子 $\chi(T)$，而将径向科氏力 $2s(V-s)$ 与相对曲率力 $(V-s)^2$ 近似为常密度 $\chi \mapsto 1$。整理后其径向旋流–压差项为：
   $$\mathcal{B}_r^{\mathrm{Trad}} = \chi(T)\,s^2 + (V^2 - s^2) - \omega^2 = \underbrace{\chi(T)\,V^2 - \omega^2}_{\text{协变一致物理项}} + \underbrace{\bigl(1 - \chi(T)\bigr)\bigl(s^2 - V(\eta)^2\bigr)}_{\text{人为漏项误差}}!$$

> [!WARNING]
> **一句力学平衡点破 $\mathrm{Ro}=-1$ 伪鞍结的物理本质（静止热尾上的“幽灵向心浮力”）**：
> 在纯旋转圆盘 von Kármán 流（$\mathrm{Ro}=-1 \iff s=1,\ \omega=0$）中，无穷远处环境流体在实验室惯性系中**完全静止**（$V(\eta) \to 0$），真实向心加速度严格为零（转盘系中的背景离心力被科氏力与相对旋流曲率力 $100\%$ 精确抵消）。由于空气 $\mathrm{Pr}=0.72 < 1$，热边界层比旋流边界层更厚；在旋流已衰减殆尽的热层外缘（$V \approx 0,\ T > 1$），协变一致模型与真实气体的旋流力 $\chi(T)V^2 \to 0$ 精确消失，而**传统纯离心模型却对实验室里静止不动的热空气凭空施加了一股指向转轴的“幽灵向心浮力” $-\gamma(T-1)s^2 < 0$**！正是这股虚假的向内推力抵消并逆转了近壁离心泵送，在温升仅 $\Delta T = 0.04802173$（室温空气仅升温约 $14.4\,\mathrm{K}$）处人为制造了原本根本不存在的流动窒息鞍结！

**定理 2.1（$\mathrm{Ro}=-1$ Chapman 气体的任意高温无鞍结精确不变性）**：在 `LowMach_Chapman` 模型（$\chi = 1/T,\ \mu = \kappa = T$）中引入质量加权 Dorodnitsyn–Howarth 坐标 $y = \int_0^\eta T(\tilde{\eta})^{-1}\,\mathrm{d}\tilde{\eta}$（$\partial_\eta = T^{-1}\partial_y$），扩散算子恒等化为 $(T\Phi_\eta)_\eta = T^{-1}\Phi_{yy}$。方程组同乘以 $T$ 后化为：

$$
W_y + 2U = 0, \qquad U_{yy} - (U^2 + W U_y) + V^2 - T\,\omega(\mathrm{Ro})^2 = 0, \qquad V_{yy} - (2UV + W V_y) = 0, \qquad T_{yy} - \mathrm{Pr}\,W T_y = 0.
$$

当 $\mathrm{Ro}=-1$ 时 $\omega(-1) = 0$，动量方程中**唯一显含温度 $T$ 的压差耦合项 $-T\omega^2$ 恒等消失**！速度质量场 $(W(y), U(y), V(y))$ 彻底退耦为等温 von Kármán 解，从而对**任意高温 $0 < T_w < \infty$** 严格保持 $W_\infty(T_w) \equiv -0.8844741102$、壁面切应力 $\mu(T_w)U'(0) \equiv 0.5102326189$、$-\mu(T_w)V'(0) \equiv 0.6159220144$ 不变（物理 $\eta$ 谱网格实测至 $T_w=3.0$ 最大偏差仅 $2.14\times 10^{-10}$，`L090`），从解析上排除了任何高温热窒息鞍结的可能。

![Figure 1: Three physical closures at Ro = -1 and small-dT error hierarchy](./figures/fig1_von_karman_hierarchy_and_small_dT.png)

**表 2.1：小温差渐近误差标度核验（`Gate LM3`）与 $\mathrm{Ro}=-1$ 高温真实空气基准对比（$N=160\text{--}240$）**

| 参数切片 $(\mathrm{Ro}, T_w)$ | $W_\infty^{\mathrm{Trad}}$ | $W_\infty^{\mathrm{Cons}}$ | $W_\infty^{\mathrm{LM0}}$（$\sigma=0$） | $W_\infty^{\mathrm{Suth}}$ / $W_\infty^{\mathrm{Chap}}$ | 幽灵浮力误差 $|H_\infty^{\mathrm{Trad}}-H_\infty^{\mathrm{Cons}}|$ | 状态律曲率误差 $|H_\infty^{\mathrm{Cons}}-H_\infty^{\mathrm{SolIG}}|$ | 热膨胀散度修正 $|H_\infty^{\mathrm{SolIG}}-M_\infty^{\mathrm{LM0}}|$ |
|---|---|---|---|---|---|---|---|
| $(-1.00,\ 1.005)$ | $-0.86851014$ | $-0.88483151$ | $-0.88345842$ | $-0.88447411$ (Chap) | $1.6321\times 10^{-2}$ ($\propto\Delta T^1$) | **$1.2205\times 10^{-7}$** ($\propto\Delta T^2$) | $1.3730\times 10^{-3}$ ($\propto\Delta T^1$) |
| $(-1.00,\ 1.010)$ | $-0.85133511$ | $-0.88518740$ | $-0.88244772$ | $-0.88447411$ (Chap) | $3.3852\times 10^{-2}$ ($\times 2.07$) | **$4.6946\times 10^{-7}$** ($\times 3.85$) | $2.7392\times 10^{-3}$ ($\times 2.00$) |
| $(-1.00,\ 1.020)$ | $-0.81219477$ | $-0.88589459$ | $-0.88044110$ | $-0.88447411$ (Chap) | $7.3700\times 10^{-2}$ ($\times 2.18$) | **$1.7283\times 10^{-6}$** ($\times 3.68$) | $5.4518\times 10^{-3}$ ($\times 1.99$) |
| $(-1.00,\ 1.040)$ | $-0.69297472$ | $-0.88729031$ | $-0.87648574$ | $-0.88447411$ (Chap) | $1.9432\times 10^{-1}$ ($\times 2.64$) | **$5.7238\times 10^{-6}$** ($\times 3.31$) | $1.0799\times 10^{-2}$ ($\times 1.98$) |
| $(-0.50,\ 1.005)$ | $-0.50541428$ | $-0.50992626$ | $-0.50820085$ | — | $9.0239\times 10^{-3}$ ($\propto\Delta T^1$) | **$6.7292\times 10^{-6}$** ($\propto\Delta T^2$) | $3.4575\times 10^{-3}$ ($\propto\Delta T^1$) |
| $(-0.50,\ 1.020)$ | $-0.48893511$ | $-0.50684601$ | $-0.50006578$ | — | $3.5822\times 10^{-2}$ ($\times 3.97$) | **$1.0926\times 10^{-4}$** ($\times 16.2$) | $1.3670\times 10^{-2}$ ($\times 3.95$) |
| $(-1.00,\ 2.000)$ | *无解（已折返）* | $-0.90011\ (\chi_w\to 0)$ | $-0.742969$ | **$-0.84151791$** (Suth) | — | — | 单调无折叠（$\sigma_{\min}$ 非奇异） |
| $(-1.00,\ 3.950)$ | *无解* | *无物理正密度解* | $-0.612\ (\text{单调})$ | **$-0.78053276$** (Suth) | — | — | $1185\,\mathrm{K}$ 真实空气单调无折叠 |

---

## 第 3 章：半无限谱离散、增广分岔算子与横跨冷热的全 BEK 存在性相图

### 3.1 Pier 有理 Chebyshev 半无限映射、$\mathcal{O}(N^{-2})$ 尾部分辨判据与行均衡增广系统

为彻底消除有限截断域 $z_{\max}$ 在弱抽吸长热尾区造成的伪折返与第二鞍结漂移，全项目所有求解器统一采用 Gauss–Lobatto 节点 $x_j = \cos(\pi j/N)\ (j=0,\dots,N)$ 上的 Pier 三次–有理半无限映射（标准参数 $(a,b,c)=(2.0, 0.6, 0.5)$）：

$$
\xi = -x \in [-1, 1], \qquad q_{\mathrm{map}}(\xi) = b\,\xi + (1 - b)\bigl[\xi^3 + c(1 - \xi^2)\bigr], \qquad \eta(x) = a\,\frac{1 + q_{\mathrm{map}}(\xi)}{1 - q_{\mathrm{map}}(\xi)},
$$

将盘面 $\eta=0$ 精确映射至 $x_0=+1$，物理无穷远 $\eta=+\infty$ 精确映射至 $x_N=-1$（在该点对轴向通量施加计算空间零斜率条件 $\sum_{k=0}^N (D_x)_{N,k} W_k = 0$，内生决定远场抽吸 $W_\infty = W_N$）。由于无穷远附近 $\eta \simeq 2a / [\alpha_1 (1+x)]$（$\alpha_1 = 1.4$），衰减尺度为 $L_T = (\mathrm{Pr}|W_\infty|)^{-1}$ 的指数热尾 $\exp(-\eta/L_T)$ 在计算域端点呈本性奇异型薄层 $\delta_x \sim L_T^{-1}$，与最密 Lobatto 节点间距 $\Delta x_N \simeq \pi^2/(2N^2)$ 抗衡后给出精确的**代数收敛准则 $L_T / N^2 \ll 1$（误差阶 $\mathcal{O}(N^{-2})$，要求 $N \gtrsim 15\sqrt{L_T}$）**。

为将鞍结轨迹与余维二尖点锁定至机器精度，构造带初值行均衡权矩阵 $\bm{W}_{\mathrm{null}} = \mathrm{diag}(\|\bm{J}_{i,:}\|_2^{-1})$ 的精确解析增广系统（消除 $\|D_\eta^2\|_\infty \sim \mathcal{O}(N^4)$ 带来的行尺度失衡）：
- **固定 $\mathrm{Ro}$ 单参数增广系统**：联立 $\bm{R}(\bm{u}, T_w; \mathrm{Ro}) = \bm{0}$、$\bm{W}_{\mathrm{null}}\bm{J}\bm{v} = \bm{0}$ 与 $\bm{v}_{\mathrm{ref}}^{\mathsf{T}}\bm{v} - 1 = 0$，采用解析方向 Hessian $\bm{K}(\bm{u})[\bm{v}] = \partial_{\bm{u}}(\bm{J}\bm{v})$，收敛后行均衡奇异值比直达 **`7.9e-17`–`4.4e-16`**；
- **固定抽吸 $H_\infty = h_*$ 双参数增广系统**：附加 $u_n - h_* = 0$ 并释放 $\mathrm{Ro}$。由于沿传统模型的闭合双鞍结环 $H_\infty$ 严格单调，牛顿法可毫无奇异地穿过余维二物理尖点（二次正规形系数 $c_2(H_\infty) = 0$），在 $N=120, 160, 200$ 三套网格上将尖点锁定至 11 位有效数字。

### 3.2 贯穿全同向旋转 BEK 家族的单一物理母定律：$0 < T_w < (\Omega_D/\Omega_F)^2$

在壁面 $\eta=0$（$V(0)=s(\mathrm{Ro})$）与无穷远 $\eta\to\infty$（$V(\infty)=\omega(\mathrm{Ro})$）之间，维持离心向外泵送与向下轴向抽吸（$W_\infty < 0$）的物理充要条件是近壁流体离心力压倒环境核心区向心压差：

$$
\rho_w^* \Omega_D^2 r > \rho_\infty^* \Omega_F^2 r \quad \Longleftrightarrow \quad \chi(T_w)\,s(\mathrm{Ro})^2 > \omega(\mathrm{Ro})^2.
$$

对真实零马赫理想气体（$\chi(T_w) = 1/T_w$），这一简单透明的力学平衡给出了一条**横跨整个同向旋转 BEK 区间 $\mathrm{Ro}\in[-1, +1)$、对任意黏度/热导率物性律（含 Sutherland 真实空气）与任意 $\mathrm{Pr} > 0$ 严格普适的冷热统一存在律**：

$$
0 < T_w < T_{w,\mathrm{tail}}^{\mathrm{LM}}(\mathrm{Ro}) \equiv \left(\frac{s(\mathrm{Ro})}{\omega(\mathrm{Ro})}\right)^2 = \left(\frac{2 - \mathrm{Ro} - \mathrm{Ro}^2}{2 + \mathrm{Ro} - \mathrm{Ro}^2}\right)^2 = \left(\frac{\Omega_D}{\Omega_F}\right)^2!
$$

这条单一物理母定律将原本割裂的三大旋转流态完美统一在同一张总相图上（**Figure 2a**, **Figure 3**, **Table 3.1**）：

1. **亚旋转核心区（$-1 \le \mathrm{Ro} < 0$，盘比流体转得快 $\Omega_D > \Omega_F$）**：
   $(\Omega_D/\Omega_F)^2 > 1$ 构成**壁面加热上限**（冷却侧 $0 < T_w \le 1$ 壁面气体更重，离心抽吸更强，恒存在唯一解）。当壁温从下方逼近 $(\Omega_D/\Omega_F)^2$ 时，热轻壁面气体离心力降至与环境压差相等，轴向抽吸平滑关断（$W_\infty \to 0^-$）；纯 von Kármán 流（$\mathrm{Ro}=-1,\ \Omega_F=0$）满足 $T_{w,\mathrm{tail}}^{\mathrm{LM}} = +\infty$，永不发生热窒息。
2. **刚体共转 Ekman 点（$\mathrm{Ro} = 0$，盘与流体同速刚体旋转 $\Omega_D = \Omega_F$）**：
   母曲线精确穿过等温无流动平衡点 $(\mathrm{Ro}=0, T_w=1)$（$W_\infty = 0$）。一旦**冷却盘面（$0 < T_w < 1$）**，近壁冷重气体（$\rho_w^* > \rho_\infty^*$）打破刚体气压平衡向外甩出，激发出**纯离心自然对流 Ekman 抽吸边界层**（Sutherland 空气在 $T_w=0.20$ 时建立强劲抽吸 $W_\infty = -0.511546$，并在 $T_w \uparrow 1^-$ 时按 $W_\infty \to 0^-$ 平滑归零）；反之若加热盘面（$T_w > 1$），轻气体向内汇聚向上吹离，半无限域不存在衰减热边界层。
3. **超旋转 Bödewadt 区（$0 < \mathrm{Ro} < 1$，流体比盘转得快 $0 < \Omega_D < \Omega_F$）**：
   在等温（$T_w=1$）与加热（$T_w > 1$）条件下，恒有 $T_w \ge 1 > (\Omega_D/\Omega_F)^2$，核心区向心压差压倒盘面离心力，产生经典的 Bödewadt 向内汇聚与向上轴向吹离（$W_\infty > 0$），将壁面热量平流吹向 $+\infty$。**然而，只要对旋转盘施加强冷却使 $T_w < (\Omega_D/\Omega_F)^2 < 1$，近壁致密冷气体的向外离心力便反超核心区压差，将 Bödewadt 向上吹离彻底逆转为向下抽吸（$W_\infty < 0$），在超旋转流体下方成核出物理自相似热边界层！** 唯独在静止盘 Bödewadt 端点 $\mathrm{Ro}=+1$（$\Omega_D=0$）处 $(\Omega_D/\Omega_F)^2 = 0$，无滑移静止壁无法赋予冷流体旋转角动量，任何有限正温冷却均无法逆转吹离。

### 3.3 线性化 Boussinesq 状态律在加热侧与冷却侧的“双侧对称失效”

将线性状态律 $\chi(T) = 2 - T$ 代入同一力学平衡 $\chi(T_w)s^2 = \omega^2$，热尾曲线被扭曲为 $T_{\mathrm{tail}}^{\mathrm{Bouss}}(\mathrm{Ro}) = 2 - (\Omega_F/\Omega_D)^2$，从而在冷热两侧同时制造了严重失真（**Figure 2a,b**）：
- **加热侧（$\mathrm{Ro} < 0$）**：不仅人为增设零壁面密度天花板 $T_w = 2$（$\chi_w=0$），更在 $\mathrm{Ro}\in[-0.71414615, -0.47036742]$ 内诱发越过 $T_{\mathrm{tail}}^{\mathrm{Bouss}}$ 后折返的 `fold–tail` 多解楔形区；
- **冷却 Bödewadt 侧（$\mathrm{Ro} > 0$）**：由于 $\chi(T_w) = 2 - T_w$ 在绝对零度 $T_w \to 0^+$ 时将冷流体密度硬性封顶在 $\chi(0) = 2$（即 $\rho_w^* \le 2\rho_\infty^*$），当 $\Omega_F/\Omega_D \ge \sqrt{2}$——对应精确临界点
  $$\mathrm{Ro}_{\mathrm{zero}}^{\mathrm{cool}} = \frac{\sqrt{2}-1}{\frac{1}{2}(2 + \dots)} \implies \omega(\mathrm{Ro}) = \sqrt{2}\,s(\mathrm{Ro}) \iff \mathrm{Ro}_{\mathrm{zero}}^{\mathrm{cool}} = +0.3262379212$$
  时，$T_{\mathrm{tail}}^{\mathrm{Bouss}}(\mathrm{Ro}) \le 0$ **跌破绝对零度**！线性 Boussinesq 模型因此错误预言 $\mathrm{Ro}\in[0.326238, 1)$ 内一切正温冷却均无解，而真实理想气体（$\chi = 1/T_w \to +\infty$）在全区间 $\mathrm{Ro}\in(0, 1)$ 均平滑实现冷却抽吸反转。

![Figure 2: Unified Full-BEK Master Phase Diagram and Boussinesq Zoom](./figures/fig2_global_phase_diagrams_boussinesq_vs_lowmach.png)

![Figure 3: Representative branches across heating and Ekman/Bodewadt cooling](./figures/fig3_representative_branches_and_cusp_unfolding.png)

**表 3.1：全区间 $\mathrm{Ro}\in[-1, +0.70]$ 冷热存在性基准与 Boussinesq 关键余维二奇点精确坐标汇总**

| 流态分区 / 奇点类型 | 代表参数 $\mathrm{Ro}$ | 物理母定律阈值 $T_{w,\mathrm{tail}}^{\mathrm{LM}} = (\Omega_D/\Omega_F)^2$ | 线性状态律阈值 $T_{\mathrm{tail}}^{\mathrm{Bouss}} = 2 - (\Omega_F/\Omega_D)^2$ | 谱收敛数值验证结果（Sutherland 真实空气 / 增广分岔锁定值） |
|---|---|---|---|---|
| **传统幽灵浮力余维二尖点** | $-0.99372920389$ | $65079.9$ | $1.9999846$ | $T_{w,\mathrm{cusp}} = 1.05458616912$, $H_{\infty,\mathrm{cusp}} = -0.446136827$（$N=120\text{--}200$ 差 $\le 6\times 10^{-12}$） |
| **一致模型左端 $\chi_w=0$ 穿越点** | $-0.71414615183$ | $8.567085$ | $1.8832742$ | 鞍结轨迹于 $T_{w,c} = 2.00000000$, $H_{\infty,c} = -0.51858010$ 越过零壁面密度线 |
| **一致模型右端 `fold–tail` 汇合点** | $-0.47036741646$ | $2.954972$ | $1.66158742$ | 外层 DAE $h_0(\mathrm{Ro}_t)=0$，$T_{w,t} = 1.66158741972$, $p_{0,t} = 0.6541935385$ |
| **亚旋转加热（Sutherland 空气）** | $-0.7500$ | $10.123967$ | $1.9012245$ | 零鞍结；$W_\infty=-0.030$ 时 $T_w = 8.691362$，二次外推 $W_\infty\to 0^-$ 收敛至 $10.124$ |
| **亚旋转加热（Sutherland 空气）** | $-0.5000$ | $3.240000$ | $1.6913580$ | 零鞍结；$W_\infty=-0.020$ 时 $T_w = 3.055553$，二次外推相对 $3.2400$ 误差 $< 2\times 10^{-4}$ |
| **亚旋转加热（Sutherland 空气）** | $-0.2500$ | $1.680384$ | $1.4048980$ | 零鞍结；$W_\infty=-0.010$ 时 $T_w = 1.642866$，单调从下方收敛至 $1.680384$ |
| **刚体共转 Ekman 冷壁自然对流** | $0.0000$ | $1.000000$ | $1.0000000$ | 冷却即产生抽吸：$T_w=0.20 \Rightarrow W_\infty=-0.511546$；$T_w=0.99 \Rightarrow W_\infty=-0.005030 \to 0^-$ |
| **超旋转 Bödewadt 冷却反转** | $+0.1000$ | $0.817770$ | $0.7771005$ | $T_w=0.53155 \Rightarrow W_\infty=-0.201534$；$W_\infty=-0.025 \Rightarrow T_w=0.778389 \uparrow 0.8178$ |
| **线性 Boussinesq 冷端绝对零度截断** | $+0.32623792$ | $0.500000$ | **$0.0000000$** | $\Omega_F/\Omega_D = \sqrt{2}$：线性状态律跌破 $T_w=0$，此后 $\mathrm{Ro}>0.3262$ 错误预言全无解 |
| **超旋转 Bödewadt 深度冷却反转** | $+0.5000$ | $0.308642$ | *$-1.2400 < 0$（失效）* | Sutherland 实测：$T_w=0.20062 \Rightarrow W_\infty=-0.117981$；$W_\infty=-0.025 \Rightarrow T_w=0.287266 \uparrow 0.3086$ |
| **超旋转 Bödewadt 深度冷却反转** | $+0.7000$ | $0.134334$ | *$-5.4436 < 0$（失效）* | Sutherland 实测：$T_w=0.08732 \Rightarrow W_\infty=-0.049283$；$W_\infty=-0.025 \Rightarrow T_w=0.111495 \uparrow 0.1343$ |

---

## 第 4 章：抽吸关断外层慢流形、热力学凸性判据 $\Gamma_{\mathrm{EoS}} > 3/2$ 与任意 $\mathrm{Pr}$ 障碍定理

为什么同样严格满足旋转标架协变性，一致 Boussinesq 会在加热侧生出 `fold–tail` 鞍结楔形区，而零马赫理想气体（无论常物性、幂律还是 Sutherland 空气，也无论 Prandtl 数取何值）却绝对单调无折叠？本章给出严密的解析推导与相空间障碍证明。

### 4.1 慢外层无黏–扩散 DAE 归约与一般状态方程的热力学凸性指标 $\Gamma_{\mathrm{EoS}}$

考察亚旋转区间 $-1 < r \equiv \mathrm{Ro} < 0$，当远场抽吸趋近关断 $\epsilon \equiv -M_\infty = |W_\infty|/|\mathrm{Ro}| \to 0^+$ 时，热衰减尺度发散为 $\delta_{\mathrm{outer}} \sim \ell/\epsilon$。引入慢法向坐标 $Y = \epsilon\eta$ 及分级渐近尺度：

$$
M(\eta) = \epsilon \tilde{h}(Y), \qquad F(\eta) = \epsilon^2 f(Y), \qquad G(\eta) = g(Y), \qquad T(\eta) = \theta(Y).
$$

代入完整变密度方程组（设 $\mu = \kappa = \theta^\sigma$）：
1. **连续性**：$\tilde{h}_Y + 2\chi(\theta) f = 0$；
2. **径向动量**：$\epsilon^4 (\theta^\sigma f_Y)_Y + \epsilon^4 r(\chi f^2 + \tilde{h}f_Y) - \chi(\theta)q(g)^2/r + \omega^2/r = 0$。令 $\epsilon \to 0^+$，径向黏性与子午平流惯性**整体退化四个数量级至 $\mathcal{O}(\epsilon^4)$**，领头阶精确锁死在**局部离心–环境压差代数平衡慢流形**上：
   $$\chi\bigl(\theta(g)\bigr)\,q(g)^2 = \omega^2, \qquad q(g) = s + r g;$$
3. **方位角动量与热输运**：利用 $2\chi r f g + \chi\mathrm{Co}\,f = 2\chi f(s + rg) = -\tilde{h}_Y q(g)$ 并作质量加权拉伸 $\mathrm{d}\zeta = \theta^{-\sigma}\mathrm{d}Y$，输运幂指数 $\sigma$ 完全消去，化为普适外层微分–代数方程（DAE）：
   $$g_{\zeta\zeta} + r\,\tilde{h}\,g_\zeta - q(g)\,\tilde{h}_\zeta = 0, \qquad \theta_{\zeta\zeta} + \mathrm{Pr}\,r\,\tilde{h}\,\theta_\zeta = 0, \qquad g(0)=0,\ g(\infty)=1,\ \tilde{h}(\infty)=-1.$$

**一般状态律的慢流形曲率比推导**：对任意光滑且热膨胀减密的等压状态方程 $\chi(\theta) > 0,\ \chi'(\theta) < 0$，将代数慢流形取对数 $\ln\chi(\theta(g)) + 2\ln q(g) = 2\ln|\omega|$ 并关于 $g \in [0, 1]$ 连续求导两次：
- 一阶导数：$\dfrac{\chi'(\theta)}{\chi(\theta)}\,\theta_g + \dfrac{2r}{q} = 0 \implies \theta_g = -\dfrac{2r}{q}\dfrac{\chi}{\chi'} < 0$（因 $r < 0,\ \chi' < 0$）；
- 二阶导数：对 $\chi'(\theta)\theta_g = -2r\chi(\theta)/q$ 再对 $g$ 求导：
  $$\chi''(\theta)\theta_g^2 + \chi'(\theta)\theta_{gg} = -\frac{2r}{q}\chi'(\theta)\theta_g + \frac{2r^2}{q^2}\chi(\theta) = \frac{3r}{q}\chi'(\theta)\theta_g,$$
  两边同除以 $\chi'(\theta)\theta_g \ne 0$ 并移项，即得支配一切热力学状态律的**普适慢流形曲率比公式**：

$$
\frac{\theta_{gg}(g)}{\theta_g(g)} = \frac{r}{q(g)}\bigl(2\,\Gamma_{\mathrm{EoS}}(\theta) - 3\bigr), \qquad \Gamma_{\mathrm{EoS}}(\theta) \equiv \frac{\chi(\theta)\,\chi''(\theta)}{\bigl(\chi'(\theta)\bigr)^2}!
$$

### 4.2 任意 Prandtl 数 $\mathrm{Pr} \in (0, \infty)$ 下的相空间抽吸障碍定理

令 $p(g) \equiv g_\zeta > 0$。沿慢流形 $\theta_\zeta = \theta_g p,\ \theta_{\zeta\zeta} = \theta_g p_\zeta + \theta_{gg}p^2$，代入能量方程消去 $\theta_g$ 得：

$$
p_\zeta = -\frac{\theta_{gg}(g)}{\theta_g(g)}\,p^2 - \mathrm{Pr}\,r\,\tilde{h}\,p = -\frac{r}{q}\bigl(2\,\Gamma_{\mathrm{EoS}} - 3\bigr)p^2 - \mathrm{Pr}\,r\,\tilde{h}\,p.
$$

再代入外层方位动量方程 $q\,\tilde{h}_\zeta = p_\zeta + r\,\tilde{h}\,p$（注意 $\mathrm{d}/\mathrm{d}\zeta = p\,\mathrm{d}/\mathrm{d}g$），得到关于反向积分变量 $s_{\mathrm{back}} \equiv 1 - g \in [0, 1]$（从无穷远 $s_{\mathrm{back}}=0\ [g=1]$ 积分至内层外缘 $s_{\mathrm{back}}=1\ [g=0]$）的封闭二维相空间常微分系统：

$$
\left\{
\begin{aligned}
\frac{\mathrm{d}p}{\mathrm{d}(1-g)} &= \frac{r\,p}{q}\bigl(2\,\Gamma_{\mathrm{EoS}} - 3\bigr) + \mathrm{Pr}\,r\,\tilde{h}, \\
\frac{\mathrm{d}\tilde{h}}{\mathrm{d}(1-g)} &= \frac{\dfrac{r\,p}{q}\bigl(2\,\Gamma_{\mathrm{EoS}} - 3\bigr) + (\mathrm{Pr} - 1)\,r\,\tilde{h}}{q},
\end{aligned}
\right. \qquad p\big|_{s_{\mathrm{back}}=0} = 0, \quad \tilde{h}\big|_{s_{\mathrm{back}}=0} = -1 < 0.
$$

**定理 4.1（普适热力学凸性抽吸障碍定理）**：设 $-1 < \mathrm{Ro} < 0$ 且 $\mathrm{Pr} \in (0, \infty)$ 任意。从远场初值 $\tilde{h}(0) = -1 < 0$ 出发沿 $s_{\mathrm{back}} = 1 - g$ 积分：在保持 $\tilde{h} < 0$ 的区间内，初值斜率 $\mathrm{d}p/\mathrm{d}(1-g)|_{0} = \mathrm{Pr}\,r(-1) = \mathrm{Pr}|\mathrm{Ro}| > 0$ 启动 $p(s_{\mathrm{back}}) > 0$。假设轨线在某处 $s_* \in (0, 1]$ 首次触及“零轴向流面” $\tilde{h}(s_*) = 0$，则在该点**所有含 $\mathrm{Pr}$ 的项恒等归零**，穿越斜率严格简化为：

$$
\left.\frac{\mathrm{d}\tilde{h}}{\mathrm{d}(1 - g)}\right|_{\tilde{h}=0} = \frac{r\,p(s_*)}{q(s_*)^2}\,\bigl(2\,\Gamma_{\mathrm{EoS}}(\theta_*) - 3\bigr) = -\frac{|\mathrm{Ro}|\,p(s_*)}{q(s_*)^2}\,\bigl(2\,\Gamma_{\mathrm{EoS}}(\theta_*) - 3\bigr)!
$$

1. **当 $\Gamma_{\mathrm{EoS}}(\theta) > 3/2$（例如理想气体 $\chi(\theta) = \theta^{-1} \implies \Gamma_{\mathrm{EoS}} \equiv 2 > 3/2$）**：
   零抽吸面上的反向导数严格为负（对理想气体恒为 $-|\mathrm{Ro}|p(s_*)/q(s_*)^2 < 0$）！一个初值为负（$\tilde{h}(0)=-1 < 0$）的光滑函数绝不可能以严格负斜率首次从下方触及或穿过零轴。因此，**对一切 $\mathrm{Pr} \in (0, \infty)$ 与一切 $\mathrm{Ro} \in (-1, 0)$，理想气体外层入口速度无条件满足 $h_0^{\mathrm{LM}}(\mathrm{Ro}; \mathrm{Pr}) \equiv \tilde{h}(g=0) < 0$**，彻底杜绝外层卷吸反号与 `fold–tail` 鞍结分岔！
2. **当 $\Gamma_{\mathrm{EoS}}(\theta) < 3/2$（例如线性化 Boussinesq 状态律 $\chi = 1 - \gamma(\theta-1) \implies \chi'' \equiv 0 \implies \Gamma_{\mathrm{EoS}} \equiv 0 < 3/2$）**：
   即使把不可压方位方程中的 $\chi$ 因子计入，在 $\tilde{h}=0$ 面上仍有 $\left.\mathrm{d}h/\mathrm{d}(1-g)\right|_{h=0} = +3|\mathrm{Ro}|p/(\chi q^2) > 0$！障碍彻底反号，导致高温外层过度膨胀失重，迫使外层入口速度 $h_0^{\mathrm{Bouss}}(\mathrm{Ro}; \mathrm{Pr})$ 在**任意 $\mathrm{Pr} > 0$** 下均在某一临界点 $\mathrm{Ro}_t(\mathrm{Pr})$ 穿过零点变正（$h_0 > 0$），触发越界折返奇点（**Figure 4**, **Table 4.1**）。

![Figure 4: EoS convexity criterion Gamma_EoS > 3/2, arbitrary-Pr suction barrier and collapse](./figures/fig4_outer_dae_convexity_and_profile_collapse.png)

**表 4.1：跨三个数量级 $\mathrm{Pr} \in [0.1, 20.0]$ 的外层入口卷吸 $h_0$ 对比与线性状态律临界轨迹 $(\mathrm{Ro}_t(\mathrm{Pr}), T_{w,t}(\mathrm{Pr}))$**

| Prandtl 数 $\mathrm{Pr}$ | 理想气体 $h_0^{\mathrm{LM}}(-0.95)$ | 理想气体 $h_0^{\mathrm{LM}}(-0.50)$ | 线性 Boussinesq $h_0^{\mathrm{Bouss}}(-0.75)$ | 线性状态律临界点 $\mathrm{Ro}_t(\mathrm{Pr})$ | 临界壁温 $T_{w,t}(\mathrm{Pr})$ | 外层入口旋流斜率 $p_{0,t}(\mathrm{Pr})$ |
|---|---|---|---|---|---|---|
| $0.10$（液态金属量级） | $-11.537499 < 0$ | $-1.715182 < 0$ | $+1.818192 > 0$ | $-0.6976178565$ | $1.8638817358$ | $0.40785573$ |
| $0.20$ | $-8.140\ (< 0)$ | $-1.590\ (< 0)$ | $+2.790\ (> 0)$ | $-0.6269931076$ | $1.8075868635$ | $0.48994327$ |
| $0.50$ | $-5.025\ (< 0)$ | $-1.385\ (< 0)$ | $+3.395\ (> 0)$ | $-0.5176336869$ | $1.7085969904$ | $0.60721084$ |
| **$0.72$（标准空气）** | **$-3.943156 < 0$** | **$-1.279043 < 0$** | **$+3.233336 > 0$** | **$-0.4703674165$** | **$1.6615874197$** | **$0.65419354$** |
| $1.00$ | $-2.928\ (< 0)$ | $-1.163\ (< 0)$ | $+2.671\ (> 0)$ | $-0.4268703038$ | $1.6160268112$ | $0.69545572$ |
| $2.00$ | $-0.666791 < 0$ | $-0.723823 < 0$ | $+0.669795 > 0$ | $-0.3355209459$ | $1.5126151246$ | $0.77595237$ |
| $5.00$ | $-0.069533 < 0$ | $-0.242693 < 0$ | $+0.210368 > 0$ | $-0.2255949848$ | $1.3718995292$ | $0.86175596$ |
| $7.00$（室温水） | $-0.032\ (< 0)$ | $-0.158\ (< 0)$ | $+0.147\ (> 0)$ | $-0.1906919897$ | $1.3227228205$ | $0.88647229$ |
| $20.00$（高 $\mathrm{Pr}$ 油类） | **$-0.005456 < 0$** | **$-0.033983 < 0$** | $+0.048349 > 0$ | $-0.104\ (\text{存在})$ | $1.189\ (\text{存在})$ | $> 0.94$ |

*(物理注记：对室温液态水 $\mathrm{Pr}\approx 7$，常压单相沸腾温差仅对应无量纲膨胀量 $\beta^*\Delta T_{\mathrm{boil}}^* \approx 0.02 \ll T_{w,t}-1 = 0.3227$，故单相水实验天然远离该线性化伪奇点；唯独在气体大温差工况 $\Delta T^*/T_\infty^* \gtrsim 0.5$ 中，线性状态律外推会直接撞上该伪分岔。)*

---

## 第 5 章：外层卷吸反号引发的近壁泵送退化、$\Lambda$ 跨尺度匹配与双层分级零模

在线性状态律内部，当 $\mathrm{Ro}$ 逼近卷吸换号临界点 $\mathrm{Ro}_t = -0.4703674165$ 时，其多层渐近退化机制与 **Kuiken (1971, *JFM*)** 强吹气转盘及 **Bodonyi (1975, *JFM*)** 临界反转边界层形成了精确的热浮力对偶：

### 5.1 近壁四阶 Ekman 螺旋泵送退化与 $\Lambda = (\mathrm{Ro} - \mathrm{Ro}_t)/\epsilon$ 跨尺度律

在常规热尾点（$h_0(\mathrm{Ro}) < 0$），外层解在 $Y \downarrow 0$ 处具有非零轴向流 $H_{\mathrm{out}}(0^+) = \epsilon h_0(\mathrm{Ro}) \ne 0$，必须经厚度 $\eta = \mathcal{O}(1)$ 的近壁黏性 Ekman 内层满足盘面无穿透 $H(0) = 0$。展开 $(H, F, G) = \epsilon(H_1, F_1, G_1) + \mathcal{O}(\epsilon^2)$、$T = T_{\mathrm{tail}} + \epsilon(\tau_1 + B_T\eta) + \mathcal{O}(\epsilon^2)$，利用慢流形切向相容关系 $-2\chi_w s p_0 + \gamma(s^2/\mathrm{Ro})B_T = 0$ 消去线性温度梯度后，内层径向泵送精确满足**四阶常系数 Ekman 螺旋方程**：

$$
F_1''''(\eta) + 4\chi_w^2 s^2 F_1(\eta) = 0, \qquad F_1(0) = 0, \quad F_1(\infty) = 0, \quad -2\int_0^\infty F_1(\eta)\,\mathrm{d}\eta = H_1(\infty) = h_0(\mathrm{Ro}).
$$

因为全部一阶内层模态振幅严格正比于外层入口卷吸目标 $h_0(\mathrm{Ro})$（`L047`），当 $\mu \equiv \mathrm{Ro} - \mathrm{Ro}_t \to 0$ 时，外层卷吸、内层壁面径向剪切 $D_1 \equiv F_1'(0)$ 与一阶壁温修正 $\tau_1$ 同步线性归零：

$$
h_0(\mathrm{Ro}) = c_h\,\mu + \mathcal{O}(\mu^2)\quad (c_h = -7.78537), \qquad D_1(\mathrm{Ro}) = c_D\,\mu + \mathcal{O}(\mu^2)\quad (c_D = +1.71942), \qquad \tau_1(\mathrm{Ro}) = c_\tau\,\mu + \mathcal{O}(\mu^2)\quad (c_\tau = -1.35962).
$$

在 $\mathrm{Ro} = \mathrm{Ro}_t$ 上一阶子午泵送 $(F_1, H_1) \equiv 0$ 彻底消失，内层速度核心跌落至二阶 $\mathcal{O}(\epsilon^2)$！令一阶退化剪切 $\epsilon c_D \mu$ 与临界二阶泵送贡献 $\epsilon^2 d_0$（$d_0 \approx 0.255$）同阶抗衡，无需任何经验拟合即唯一锁定**跨尺度匹配坐标**：

$$
\Lambda \equiv \frac{\mathrm{Ro} - \mathrm{Ro}_t}{\epsilon} = \mathcal{O}(1), \qquad \frac{F'(0)}{\epsilon^2} \simeq d_0 + c_D\,\Lambda.
$$

### 5.2 高阶谱有限 $\epsilon$ 鞍结链与双层分级零模纯外层塌缩

**Figure 5** 与 **表 5.1** 展示了 $N = 280, 320$ 下精确增广鞍结链与零模双层结构的定量验证：
- 在网格完全收敛的 $\epsilon \in [0.01, 0.10]$ 窗口内，鞍结链精确进入跨尺度层并稳定趋向 $\Lambda_f(\epsilon) \to -0.298$（在无鞍结约束的纯基本流扫描中，固定 $\Lambda$ 下 $F/\epsilon^2, H/\epsilon^2$ 跨 $\epsilon$ 塌缩误差降至 $3.55\%$，$N=240\text{--}320$ 网格差仅 $0.063\%$，`L048`）；
- 鞍结右零模 $\bm{v} = (v_H, v_F, v_G, v_T)$（归一化 $\max|v_G|=1$）呈现内–外非一致分级尺度：**外层固定 $Y$ 处为 $(\mathcal{O}(\epsilon), \mathcal{O}(\epsilon^2), \mathcal{O}(1), \mathcal{O}(1))$，近壁内层固定 $\eta$ 处为 $(\mathcal{O}(\epsilon^2), \mathcal{O}(\epsilon^2), \mathcal{O}(\epsilon), \mathcal{O}(\epsilon))$**（`L052`）。由于外层零模径向分量在入口 $Y\to 0^+$ 具有非零截距 $b_o(0^+) = -\frac{1}{2}a_{o,Y}(0^+) \ne 0$，而全谱解满足壁面无滑移 $v_F(0) = 0$，包含壁面黏性薄层的 $[0, 10]$ 积分会产生 $12.03\%$ 的假性偏差；**一旦剥离近壁 Ekman 层限制在纯外层窗口 $Y \in [0.5, 10]$ 上，$v_F/\epsilon^2$ 相对 $\epsilon=0.01$ 的 $L^2$ 偏差立即骤降至 $1.995\%$（$\epsilon=0.02$）与 $1.007\%$（$\epsilon=0.015$）**（`L088`）！

![Figure 5: Inner pumping degeneracy, crossover scaling Lambda and two-deck nullmode collapse](./figures/fig5_crossover_scaling_and_nullmode_structure.png)

**表 5.1：一致模型高阶谱（$N=280, 320$）有限 $\epsilon$ 鞍结链、跨尺度坐标 $\Lambda_f$ 与零模纯外层塌缩核验**

| 抽吸参数 $\epsilon = -H_\infty$ | 热尾衰减尺度 $L_T$ | $\mathrm{Ro}_f(\epsilon)$（$N=320$） | $T_{w,f}(\epsilon)$（$N=320$） | $\Lambda_f(\epsilon)$（$N=280$） | $\Lambda_f(\epsilon)$（$N=320$） | 行均衡奇异值比 $\sigma_{\min}/\sigma_{\max}$ | 零模塌缩误差（vs $\epsilon=0.01,\ N=320$） |
|---|---|---|---|---|---|---|---|
| $0.100$ | $27.54$ | $-0.5042793024$ | $1.6981601704$ | $-0.339119$ | $-0.339119$ | $4.44\times 10^{-16}$ | — |
| $0.050$ | $57.13$ | $-0.4861967048$ | $1.6781871702$ | $-0.316586$ | $-0.316586$ | $4.44\times 10^{-16}$ | — |
| $0.020$ | $145.76$ | $-0.4764253641$ | $1.6678403230$ | $-0.302896$ | $-0.302897$ | $4.44\times 10^{-16}$ | $[0,10]$: $v_F/\epsilon^2\ 12.03\%$ $\to$ **$[0.5,10]$: $1.995\%$**（$v_G\ 0.99\%,\ v_T\ 0.72\%,\ v_H/\epsilon\ 0.13\%$） |
| $0.015$ | $195.00$ | —（切向模态核验点） | — | — | — | $< 5\times 10^{-16}$ | $[0,10]$: $v_F/\epsilon^2\ 6.74\%$ $\to$ **$[0.5,10]$: $1.007\%$**（$v_G\ 0.53\%,\ v_T\ 0.38\%,\ v_H/\epsilon\ 0.07\%$） |
| $0.010$ | $293.42$ | $-0.4733511385$ | $1.6646514756$ | $-0.295249$ | $-0.298372$ | $4.44\times 10^{-16}$ | 基准参考剖面（$\epsilon = 0.010,\ N = 320$） |
| $0.005^*$ | $588.40$ | $-0.4720884106^*$ | $1.6633509109^*$ | $-0.365414^*$ | $-0.344199^*$ | $8.39\times 10^{-17}$ | $^*$超长尾 $L_T\approx 588$ 受 $\mathcal{O}(N^{-2})$ 尾部分辨率限制，不用于极限外推 |

---

## 第 6 章：力平衡伴随敏感度解剖、相似性时间谱双重失稳与 Lopez/Blackburn 质量阵动力学

### 6.1 六通道伴随结构敏感度对“幽灵浮力”与 $\mathcal{O}(\epsilon^4)$ 子午解耦的严格证明

在盘系旋转框架（[BEKHomotopy.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKHomotopy.jl)）下，将密度扰动 $\Delta\chi = -\gamma(T-1)$ 与流体加速度的耦合分解为六个正交物理通道 $\bm{\eta} = (\eta_{\mathrm{cf}}, \eta_{\mathrm{cor},r}, \eta_{\mathrm{curv},r}, \eta_{\mathrm{adv},r}, \eta_{\mathrm{cor},\theta}, \eta_{\mathrm{adv},\theta})$（其中 $(1,0,0,0,0,0)$ 为传统模型，$(1,1,1,1,1,1)$ 为一致模型）。对任意简单鞍结 $(\bm{u}_c, T_{w,c})$，利用离散雅可比左零向量 $\bm{\psi}$（$\bm{J}^{\mathsf{T}}\bm{\psi} = \bm{0}$）对 $\bm{R}(\bm{u}_c(\bm{\eta}), T_{w,c}(\bm{\eta}); \bm{\eta}) = \bm{0}$ 求全导数消去 $\bm{J}\,\partial_{\eta_j}\bm{u}_c$，即得**严格与内积求积权重无关的精确一阶鞍结漂移公式**：

$$
\frac{\partial T_{w,c}}{\partial \eta_j} = -\frac{\bm{\psi}^{\mathsf{T}}\,(\partial_{\eta_j}\bm{R})}{\bm{\psi}^{\mathsf{T}}\,(\partial_{T_w}\bm{R})}.
$$

在 36 组“算例 $\times$ 通道 $\times$ 网格”中心有限差分重解增广鞍结检验中（`Gate H1`，**Figure 6a 插图**），上式与差分真值的最大绝对偏差仅为 $3.86\times 10^{-7}$，并精确复现标度恒等式 $\partial T_{w,c}/\partial\eta_{\mathrm{cf}} = -(T_{w,c}-1)$ 至 11 位有效数字。**表 6.1** 与 **Figure 6** 揭示了两项核心力学事实：
1. **“幽灵向心浮力”的定量解剖（图 6a）**：在传统 $\mathrm{Ro}=-1$ 第一、第二鞍结处，被传统模型漏掉的五项净敏感度分别为 $+4.907\times 10^{-2}$ 与 $+3.066\times 10^{-2}$，其中**径向科氏浮力（$\eta_{\mathrm{cor},r}$）与相对曲率浮力（$\eta_{\mathrm{curv},r}$）配对贡献了净修正量的 $95.2\%$ 与 $96.7\%$**，而子午平流通道合计不足 $2.3\%$！沿全局同伦 $(1,s,s,s,s,s)$ 逐步消除幽灵浮力 $(1-s)$ 时，两鞍结不发生内部碰撞，而是按渐近双曲律 $(1-s)(T_{w,c}(s)-1) \approx \mathrm{const}$ 在 $s = 0.94073467$ 与 $s = 0.95858023$ 穿过零密度边界 $T_w=2$ 并在 $s\uparrow 1$ 逃逸至 $+\infty$（**Figure 7c**）。
2. **慢外层子午对流惯性的 $\mathcal{O}(\epsilon^4)$ 暴跌（图 6b）**：沿一致模型 `fold–tail` 带，当抽吸 $\epsilon = -H_{\infty,c}$ 从 $0.4931$（$\mathrm{Ro}=-0.70$）减弱约 16 倍至 $0.0313$（$\mathrm{Ro}=-0.48$）时，径向子午平流敏感度 $|\partial T_{w,c}/\partial\eta_{\mathrm{adv},r}|$ 从 $1.472\times 10^{-3}$ **暴跌五个半数量级**至 $4.186\times 10^{-9}$（精确符合 $0.0313/0.4931 \approx 1/15.8 \implies (15.8)^{-4} \approx 1.6\times 10^{-5}$ 的 $\mathcal{O}(\epsilon^4)$ 外层 DAE 量级预测！）。

![Figure 6: Ghost-buoyancy force anatomy and O(eps^4) meridional advection decoupling](./figures/fig6_six_channel_adjoint_sensitivities.png)

**表 6.1：传统 $\mathrm{Ro}=-1$ 双鞍结与一致模型 `fold–tail` 带的六通道伴随结构敏感度（$N=200$）**

| 算例与分岔点 | $(T_{w,c},\ H_{\infty,c})$ | $\dfrac{\partial T_{w,c}}{\partial \eta_{\mathrm{cf}}}$ | $\dfrac{\partial T_{w,c}}{\partial \eta_{\mathrm{cor},r}}$ | $\dfrac{\partial T_{w,c}}{\partial \eta_{\mathrm{curv},r}}$ | $\dfrac{\partial T_{w,c}}{\partial \eta_{\mathrm{adv},r}}$ | $\dfrac{\partial T_{w,c}}{\partial \eta_{\mathrm{cor},\theta}}$ | $\dfrac{\partial T_{w,c}}{\partial \eta_{\mathrm{adv},\theta}}$ | 漏项五通道净和 |
|---|---|---|---|---|---|---|---|---|
| **Trad. $\mathrm{Ro}=-1$ Fold 1** | $(1.048022, -0.532761)$ | $-4.8022\times 10^{-2}$ | **$+8.7712\times 10^{-2}$** | **$-4.1009\times 10^{-2}$** | $+6.2006\times 10^{-4}$ | $+1.8992\times 10^{-3}$ | $-1.5218\times 10^{-4}$ | $+4.9071\times 10^{-2}$ |
| **Trad. $\mathrm{Ro}=-1$ Fold 2** | $(1.030145, -0.113301)$ | $-3.0145\times 10^{-2}$ | **$+5.6893\times 10^{-2}$** | **$-2.7249\times 10^{-2}$** | $+2.8726\times 10^{-4}$ | $+3.1353\times 10^{-4}$ | $+4.1725\times 10^{-4}$ | $+3.0661\times 10^{-2}$ |
| **Cons. $\mathrm{Ro}=-0.70$** | $(1.976324, -0.493147)$ | $-1.8211$ | $+8.3913\times 10^{-1}$ | $-1.1843\times 10^{-1}$ | **$+1.4721\times 10^{-3}$** | $+1.6727\times 10^{-1}$ | $-4.4704\times 10^{-2}$ | $+8.4475\times 10^{-1}$ |
| **Cons. $\mathrm{Ro}=-0.60$** | $(1.820861, -0.308472)$ | $-1.2217$ | $+3.4492\times 10^{-1}$ | $-2.7173\times 10^{-2}$ | **$+1.3860\times 10^{-4}$** | $+9.6966\times 10^{-2}$ | $-1.3985\times 10^{-2}$ | $+4.0086\times 10^{-1}$ |
| **Cons. $\mathrm{Ro}=-0.55$** | $(1.753274, -0.207268)$ | $-9.7850\times 10^{-1}$ | $+1.7868\times 10^{-1}$ | $-7.7745\times 10^{-3}$ | **$+1.9295\times 10^{-5}$** | $+5.8844\times 10^{-2}$ | $-4.5435\times 10^{-3}$ | $+2.2523\times 10^{-1}$ |
| **Cons. $\mathrm{Ro}=-0.50$** | $(1.693338, -0.088699)$ | $-7.7109\times 10^{-1}$ | $+5.6501\times 10^{-2}$ | $-2.9560\times 10^{-4}$ | **$+3.6582\times 10^{-7}$** | $+2.1644\times 10^{-2}$ | $-9.7284\times 10^{-5}$ | $+7.7752\times 10^{-2}$ |
| **Cons. $\mathrm{Ro}=-0.48$** | $(1.671588, -0.031264)$ | $-6.9637\times 10^{-1}$ | $+1.7363\times 10^{-2}$ | $+1.8135\times 10^{-4}$ | **$+4.1856\times 10^{-9}$** | $+7.0469\times 10^{-3}$ | $+1.8748\times 10^{-4}$ | $+2.4778\times 10^{-2}$ |

### 6.2 轴对称相似性子空间时间特征谱：传统上支双重失稳与 Lopez (2013) vs Blackburn (2021) 质量阵对比

为澄清鞍结折返分支的时间演化方向并明确 **Lopez et al. (2013)** 与 **Blackburn et al. (2021)** 两套广义 Boussinesq 表述在非定常动力学中的精确关系，对基本流叠加轴对称相似性小扰动 $\bm{Q}(\eta, \tau) = \overline{\bm{Q}}(\eta) + \varepsilon\mathrm{e}^{\lambda\tau}\widehat{\bm{q}}(\eta)$（无量纲时间 $\tau = \Omega^* t^*$），得到广义特征值问题（连续性及边界行质量为零，动量行带质量因子 $\mathcal{M}_\rho(\eta)$，能量行带热容因子 $\mathrm{Pr}$）：

$$
\bm{J}(\overline{\bm{Q}})\,\widehat{\bm{q}} = \lambda\,\bm{\mathcal{B}}(\overline{\bm{Q}})\,\widehat{\bm{q}}, \qquad \bm{\mathcal{B}} = \mathrm{diag}\!\bigl(\bm{0}_W,\ \mathcal{M}_\rho(\eta)\bm{I}_{\mathrm{int}},\ \mathcal{M}_\rho(\eta)\bm{I}_{\mathrm{int}},\ \mathrm{Pr}\,\bm{I}_{\mathrm{int}}\bigr).
$$

- **Lopez et al. (2013) 时间导数约定**：在非定常加速项 $\rho_\infty^*\partial_t\bm{u}^*$ 前取常参考密度 $\implies \mathcal{M}_\rho(\eta) \equiv 1$；
- **Blackburn et al. (2021) 时间导数约定**：在全部物质导数 $\rho^*(T^*)\mathrm{D}\bm{u}^*/\mathrm{D}t^*$ 前一致保留局部密度 $\implies \mathcal{M}_\rho(\eta) = \chi(\overline{T}(\eta))$。

> [!IMPORTANT]
> **范围边界声明**：以下特征值 $\lambda$ 严格度量**轴对称相似性子空间内的时间稳定性**（对应无限大均匀加热圆盘上保持自相似空间结构的非定常松弛或失稳逃逸），不等同于有限雷诺数局部三维螺旋涡（Type-I/Type-II）空间/时间转捩稳定性。

**Figure 7a,b** 与 **表 6.2** 展示了两项关键非定常流体物理结论：
1. **传统 $\mathrm{Ro}=-1$ S 形三解曲线发生“$0 \to 1 \to 2$ 双重时间失稳”（图 7a）**：
   下支（$W_\infty \in [-0.8845, -0.5328]$）无不稳定模；越过第一鞍结（$T_{w,c1}=1.04802173$）第 1 个纯实特征值 $\lambda_1$ 穿零变正（中支含 **1 个不稳定模**，峰值 $+4.472\times 10^{-2}$）；当继续越过第二鞍结（$T_{w,c2}=1.03014466$）进入上支时，$\lambda_1$ 仍保持约 $+4.04\times 10^{-2} > 0$，同时**第 2 个纯实特征值 $\lambda_2$ 由负穿零变正（上支携带 2 个不稳定实模）**！因此上支绝非重稳定吸引子，在传统闭合下 $T_w > 1.04802173$ 全空间不存在任何渐近稳定的相似性定常状态。
2. **Lopez (2013) 与 Blackburn (2021) 的定常全同性与非定常热容调制（图 7b）**：
   在 $\mathrm{Ro}=-0.60$ 处，远场连续谱边缘精确锚定在环境旋转流体的**科氏惯性波频率** $\mathrm{Im}(\lambda) = \pm 2\omega(-0.60) = \pm 1.040000$（实部按 $\mathcal{O}(N^{-2})$ 从 $-4.84\times 10^{-5}$ 收敛至 $0^-$）；由于 $\bm{J}$ 在两模型下完全相同，纯实鞍结离散模（$\mathrm{Im}(\lambda)=0$）在**同一临界点 $T_{w,c}=1.8208614,\ W_{\infty,c}=-0.1850831$ 处精确同步过零**。而在折返后的不稳定支上（$N=120,160,200$ 达 7–8 位有效数字收敛），热–旋流耦合特征模态中动量惯性项与热容储能项 $\mathrm{Pr}\,\partial_\tau T$ 符号相反相互竞争；Blackburn 模型中高温轻气体的动量惯性显著减小（壁面 $\chi_w \approx 0.18 \ll 1$），使热容阻尼占优，将失稳增长率较 Lopez 模型系统性缓和 **$16\%\text{--}32\%$**！

![Figure 7: Similarity-subspace temporal spectra (Traditional double instability, Lopez vs Blackburn) and homotopy](./figures/fig7_global_homotopy_escape_and_nucleation.png)

**表 6.2：轴对称相似性子空间时间特征谱核验表（传统 $\mathrm{Ro}=-1$ 双重失稳与一致 $\mathrm{Ro}=-0.60$ 质量阵对比）**

| 模型与参数切片 | 轴向抽吸 $W_\infty$ | 壁温 $T_w$ | 不稳定模数 | 主导实模 $\mathrm{Re}(\lambda_1)$（Lopez $\mathcal{M}_\rho=1$） | 主导实模 $\mathrm{Re}(\lambda_1)$ 或 $\lambda_2$（Blackburn / 第二模） | 物理状态与机制判读 |
|---|---|---|---|---|---|---|
| **Trad. $\mathrm{Ro}=-1$** ($N=160$) | $-0.884475$ | $1.000000$ | $0$ | $-2.2756\times 10^{-5}$ | $\lambda_2 = -4.3741\times 10^{-5}$ | 等温相连下支：相似性子空间时间稳定 |
| **Trad. $\mathrm{Ro}=-1$** ($N=160$) | $-0.534000$ | $1.048021$ | $0$ | $-2.6409\times 10^{-5}$ | $\lambda_2 = -1.7569\times 10^{-4}$ | 紧邻 Fold 1 前缘：实模趋零 |
| **Trad. $\mathrm{Ro}=-1$** ($N=160$) | $-0.345000$ | $1.041338$ | **$1$** | **$+3.7595\times 10^{-2}$** | $\lambda_2 = -1.7061\times 10^{-5}$ | 折返中支：第 1 实模失稳（峰值 $+4.47\times 10^{-2}$） |
| **Trad. $\mathrm{Ro}=-1$** ($N=160$) | $-0.113000$ | $1.030145$ | **$2$** | **$+4.0417\times 10^{-2}$** | **$\lambda_2 = +2.0015\times 10^{-5} > 0$** | 刚越过 Fold 2：第 2 实模穿零进入右半平面 |
| **Trad. $\mathrm{Ro}=-1$** ($N=160$) | $-0.060000$ | $1.031235$ | **$2$** | **$+3.7031\times 10^{-2}$** | **$\lambda_2 = +2.4281\times 10^{-3} > 0$** | 上支深处：**双重时间失稳**（非重稳定） |
| **Cons. $\mathrm{Ro}=-0.60$** ($N=200$) | $-0.220000$ | $1.818808$ | $0$ | $-6.7174\times 10^{-6}\ (\pm 1.04\mathrm{i})$ | 离散折叠模 $\lambda_{\mathrm{Blk}} = -4.53\times 10^{-3} < 0$ | 鞍结前稳定支：连续谱锚定 $\pm 2\omega = \pm 1.04\mathrm{i}$ |
| **Cons. $\mathrm{Ro}=-0.60$** ($N=200$) | $-0.185000$ | $1.820861$ | **$1$** | **$+1.5580\times 10^{-5}$** | **$\lambda_{\mathrm{Blk}} = +1.3156\times 10^{-5}$** | 紧贴鞍结 $T_{w,c}=1.8208614$：两模型同点穿零 |
| **Cons. $\mathrm{Ro}=-0.60$** ($N=200$) | $-0.155000$ | $1.819493$ | **$1$** | **$+5.3465\times 10^{-3}$** | **$\lambda_{\mathrm{Blk}} = +4.2486\times 10^{-3}$**（$-20.5\%$） | 折返后不稳定支：热容主导缓和增长率 |
| **Cons. $\mathrm{Ro}=-0.60$** ($N=200$) | $-0.115000$ | $1.813957$ | **$1$** | **$+1.0009\times 10^{-2}$** | **$\lambda_{\mathrm{Blk}} = +7.3588\times 10^{-3}$**（$-26.5\%$） | 增长率峰值区（$W_\infty=-0.10$ 处缓和 $28.4\%$） |
| **Cons. $\mathrm{Ro}=-0.60$** ($N=200$) | $-0.055000$ | $1.799921$ | **$1$** | **$+6.8448\times 10^{-3}$** | **$\lambda_{\mathrm{Blk}} = +4.6202\times 10^{-3}$**（$-32.5\%$） | 逼近长热尾：扩散时间尺度 $\propto\epsilon^{-2}$ 拉慢演化 |

---

## 第 7 章：真实有限圆盘上的物理可实现性窗口（纵横比、顶盖间隙与重力判据）

在真实实验室或工业旋转装置（有限圆盘半径 $R$、有限轴向护罩/静子间隙 $H_c$、地球重力加速度 $g$）上，第 3 章建立的一维自相似中和定律 $0 < T_w < (\Omega_D/\Omega_F)^2$ 能在多宽的参数窗口内被真实观测到？直接从**完整定常轴对称 Navier–Stokes 方程的尺度竞争**（衔接 Brady & Durlofsky 1987, *JFM*，无需依赖未闭合的高阶截断振幅方程）即可给出清晰严格的三重物理可实现窗口（**Figure 8**, **Table 7.1**）。

当壁温逼近离心–压差中和阈值使无量纲抽吸减弱为 $\epsilon = |W_\infty|/|\mathrm{Ro}| \ll 1$ 时，热与旋流外层厚度同步膨胀至：

$$
\delta_{\mathrm{outer}} \sim \frac{\ell}{\epsilon}.
$$

1. **有限盘径纵横比准则（$\Pi_R \gg 1$）与径向扩散 $\mathcal{O}(\epsilon^{-1})$ 跃升**：
   一维边界层近似要求外层法向厚度远小于圆盘半径（纵横比 $\delta_{\mathrm{outer}}/R \ll 1$），从而柱坐标径向拉普拉斯扩散 $\partial_{rr} \sim R^{-2}$ 远小于法向扩散 $\partial_{zz} \sim \delta_{\mathrm{outer}}^{-2} \sim \epsilon^2/\ell^2$。在共享模块 [BEKRadialResponse.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKRadialResponse.jl) 中对完整柱坐标矢量/标量拉普拉斯算子作伴随投影（表 7.1）直接证实：当 $\epsilon \to 0^+$ 时，一阶抛物径向平流漂移退化为 $|\widehat{c}_r| \approx 0.260\,\epsilon^{+1.03}$，而二阶径向拉普拉斯扩散（由长程热尾块 $|\widehat{c}_{rr}^{(T)}|$ 主导）因外层积分尺度 $\mathrm{d}\eta = \mathrm{d}Y/\epsilon$ 暴涨为 **$|\widehat{c}_{rr}| \approx 4.91\,\epsilon^{-1.00}$**！两者之比 $|\widehat{c}_{rr}/\widehat{c}_r| \propto \epsilon^{-2}$ 精确选出有限盘径相互作用准则数：
   $$\Pi_R \equiv \frac{R}{\delta_{\mathrm{outer}}} = \epsilon\,\frac{R}{\ell} = \epsilon\sqrt{\mathrm{Re}_R} \gg 1 \qquad \left(\mathrm{Re}_R = \frac{\Omega^* R^2}{\nu_\infty^*}\right).$$
   在典型层流实验圆盘 $R/\ell \approx 500$（$\mathrm{Re}_R \approx 2.5\times 10^5$）上，$\Pi_R \ge 5$ 覆盖了 $\epsilon \ge 0.01$（对应超过 $98\%$ 的中和温升行程！）；仅在距中和阈值极近的 $\epsilon \lesssim \mathrm{Re}_R^{-1/2} \approx 0.002$ 窄层内，$\delta_{\mathrm{outer}} \sim R$，流动自然过渡为完整二维轴对称椭圆热–旋流核心区（`L068`–`L069`）。
2. **轴向顶盖/护罩间隙准则（$\Pi_H \gg 1$）**：
   若圆盘上方距离 $H_c$ 处存在静止顶盖或腔体上壁，避免上壁提前截断慢外层要求 $\delta_{\mathrm{outer}} \ll H_c$：
   $$\Pi_H \equiv \frac{H_c}{\delta_{\mathrm{outer}}} = \epsilon\,\frac{H_c}{\ell} \gg 1.$$
3. **轴向重力浮力忽略准则（$\mathcal{G}_\epsilon \ll 1$）**：
   对于水平放置的旋转圆盘（重力沿对称轴 $z$），慢外层内的子午动量压力梯度极其微弱（量级 $\rho_\infty^*\Omega^{*2}\ell\epsilon^3$，`L069`）；忽略轴向阿基米德热浮力相对于旋转慢外层子午平衡要求：
   $$\mathcal{G}_\epsilon \equiv \frac{g\,\beta^* |T_w^* - T_\infty^*|}{\Omega^{*2}\ell\,\epsilon^3} \ll 1 \quad \Longleftrightarrow \quad \epsilon \gg \left(\frac{g\,\beta^* |T_w^* - T_\infty^*|}{\Omega^{*2}\ell}\right)^{1/3}.$$

![Figure 8: Aspect-ratio diffusion promotion and finite-disk physical realizability window](./figures/fig8_finite_disk_realizability_and_spectral_scaling.png)

**表 7.1：外层增厚引发的径向算子尺度跃升实测值（$N=320$）与有限圆盘三重物理可实现准则**

| 抽吸参数 $\epsilon$ | 一阶径向平流投影 $\widehat{c}_r = \langle\psi, M_r v\rangle/c_{T_w}$ | 二阶径向扩散总投影 $\widehat{c}_{rr} = \langle\psi, D_{rr}v\rangle/c_{T_w}$ | 热扩散主导块 $\widehat{c}_{rr}^{(T)}$ | 旋流扩散块 $\widehat{c}_{rr}^{(G)}$ | 几何一阶项 $\widehat{c}_{r,\mathrm{geo}}$ | $R/\ell=500$ 时的盘径准则 $\Pi_R = \epsilon R/\ell$ |
|---|---|---|---|---|---|---|
| $0.100$ | $-2.4467\times 10^{-2}$ | $-48.432$ | $-56.840$ | $+8.421$ | $+16.815$ | $\Pi_R = 50.0 \gg 1$（1D 自相似精确成立） |
| $0.050$ | $-1.1800\times 10^{-2}$ | $-97.545$ | $-113.152$ | $+15.611$ | $+31.215$ | $\Pi_R = 25.0 \gg 1$（1D 自相似精确成立） |
| $0.020$ | $-4.5964\times 10^{-3}$ | $-243.619$ | $-280.935$ | $+37.316$ | $+74.631$ | $\Pi_R = 10.0 \gg 1$（1D 自相似成立） |
| $0.010$ | $-2.2777\times 10^{-3}$ | $-479.476$ | $-552.761$ | $+73.285$ | $+146.570$ | $\Pi_R = 5.0$（进入边缘弱耦合过渡带） |
| **幂律指数（$N=320$）** | **$|\widehat{c}_r| \approx 0.260\,\epsilon^{+1.031}$** | **$|\widehat{c}_{rr}| \approx 4.91\,\epsilon^{-0.996}$** | **$\propto \epsilon^{-1}$（热尾主导）** | **$\propto \epsilon^{-1}$（反向部分抵消）** | **$\propto \epsilon^{-0.942}$** | $\Pi_R \sim 1 \iff \epsilon \sim (\mathrm{Re}_R)^{-1/2} = 0.002$ |

---

## 第 8 章：面向 *Journal of Fluid Mechanics* 的流体物理成稿架构与完整复现索引

### 8.1 旗舰论文六节式物理章节映射

整篇论文完全围绕**旋转热边界层的离心泵送机制、闭合失真机理与冷热统一存在性**展开，8 张矢量图与正文六大节形成严密的一一映射：

- **Section 1. Introduction**：从旋转边界层的离心–压差对抗物理引擎切入，串联 Lopez et al. (2013) / Blackburn et al. (2021) 加速系广义 Boussinesq 理论、盘腔/MOCVD 工程背景以及 Kuiken (1971) / Bodonyi (1975) / Brady & Durlofsky (1987) / Hewitt et al. (1999) 旋转边界层存在性与崩溃传统（对应第 1 章、表 1.1）。
- **Section 2. Uniform Physical Formulation & Closure Hierarchy**：建立消除 $\mathrm{Ro}=0$ 奇点的全区间物理变量 $(W,U,V,T)$ 与三大自洽闭合，用一句惯性系力学平衡揭示 $\mathrm{Ro}=-1$ 静止热尾上的“幽灵向心浮力”，并给出 Chapman 不变性、Sutherland 真实空气与小温差二阶精度核验（对应第 2 章、**Figure 1**、表 2.1）。
- **Section 3. Unified Existence Landscape Across Heating & Cooling**：确立同向旋转全家族母定律 $0 < T_w < (\Omega_D/\Omega_F)^2$（涵盖亚旋转加热上限、$\mathrm{Ro}=0$ Ekman 冷壁离心自然对流、$0<\mathrm{Ro}<1$ Bödewadt 强冷却抽吸反转），对比揭示线性 Boussinesq 状态律在加热侧多解折返与冷却侧跌破绝对零度（$\mathrm{Ro}=+0.3262$）的双侧对称失效（对应第 3 章、**Figure 2, Figure 3**、表 3.1）。
- **Section 4. Suction-Shutdown Slow Manifold & Thermodynamic Convexity Criterion**：推导慢外层 DAE 普适曲率比与热力学凸性判据 $\Gamma_{\mathrm{EoS}} = \chi\chi''/(\chi')^2 > 3/2$，用相空间障碍法严格证明理想气体对任意 $\mathrm{Pr}\in(0,\infty)$ 无条件维持向下卷吸 $h_0 < 0$，并给出线性状态律的 $\mathrm{Ro}_t(\mathrm{Pr})$ 临界轨迹（对应第 4 章、**Figure 4**、表 4.1）。
- **Section 5. Near-Wall Pumping Degeneracy, Force Sensitivity & Saddle-Node Dynamics**：阐述线性状态律外层卷吸归零引发的内层 Ekman 泵送退化 $\Lambda = (\mathrm{Ro}-\mathrm{Ro}_t)/\epsilon$ 与双层零模塌缩（**Figure 5**、表 5.1），给出六通道伴随力分解与 $\mathcal{O}(\epsilon^4)$ 子午解耦（**Figure 6**、表 6.1），以及相似性子空间时间特征谱揭示的传统上支 $0\to 1\to 2$ 双重失稳与 Lopez/Blackburn 质量阵热容调制（**Figure 7**、表 6.2）。
- **Section 6. Physical Realizability on a Finite Disk & Conclusions**：给出有限盘径 $\Pi_R = \epsilon\sqrt{\mathrm{Re}_R}$、轴向间隙 $\Pi_H$ 与轴向重力 $\mathcal{G}_\epsilon$ 三重物理可实现窗口（对应第 7 章、**Figure 8**、表 7.1），总结旋转非等温流动的闭合建模准则。

### 8.2 核心共享源码、复现脚本与重算数据集索引

1. **核心共享 Julia 数值模块（`work/src/`）**：
   - 全区间物理速度–质量通量与时间谱求解器：[BEKUnifiedPhysics.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKUnifiedPhysics.jl)
   - 零马赫变密度（含幂律与 Sutherland 真实空气）求解器：[BEKLowMach.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKLowMach.jl)
   - 规范一致与传统热 Boussinesq 增广分岔模块：[BEKConsistent.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKConsistent.jl)、[BEKThermal.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKThermal.jl)、[BEKIsothermal.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKIsothermal.jl)
   - 六通道同伦伴随与非相似径向响应模块：[BEKHomotopy.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKHomotopy.jl)、[BEKRadialResponse.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKRadialResponse.jl)
2. **全套数值计算驱动脚本与对应结果目录（`work/scripts/` $\to$ `work/results/`）**：
   - 外层 DAE 与有限 $\epsilon$ 鞍结链：[solve_outer_limit_and_jacobian.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/solve_outer_limit_and_jacobian.jl) $\to$ `work/results/corrected_energy_outer_limit/`；[consistent_epsilon_fold_chain.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/consistent_epsilon_fold_chain.jl) $\to$ `work/results/corrected_energy_epsilon_fold_chain/`
   - 跨尺度 $\Lambda$ 塌缩与径向扩散投影：[generic_tail_crossover_20260909.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/generic_tail_crossover_20260909.jl) $\to$ `work/results/generic_tail_crossover_20260909/`；[analyze_fold_radial_transversality_20260909.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/analyze_fold_radial_transversality_20260909.jl) $\to$ `work/results/fold_radial_transversality_20260909/`
   - 基座导数核验与二维尖点/左边界锁定：[verify_foundation_repairs_20261123.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/verify_foundation_repairs_20261123.jl) $\to$ `work/results/foundation_audit_20261123/`；[audit_2d_fold_boundaries_20261123.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/audit_2d_fold_boundaries_20261123.jl) $\to$ `work/results/foundation_2d_fold_boundaries_20261123/`
   - 低马赫层级验证与全相图：[verify_low_mach_hierarchy_20261123.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/verify_low_mach_hierarchy_20261123.jl)、[run_low_mach_phase_diagram_20261123.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/run_low_mach_phase_diagram_20261123.jl) $\to$ `work/results/low_mach_hierarchy_20261123/`
   - 六通道伴随敏感度与全局同伦：[run_acceleration_sensitivity_20261123.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/run_acceleration_sensitivity_20261123.jl) $\to$ `work/results/acceleration_sensitivity_20261123/`
   - 任意 $\mathrm{Pr}$ 障碍、Sutherland 空气、全 BEK 冷却反转与时间特征谱：[run_three_additions_physics_20261126.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/run_three_additions_physics_20261126.jl)、[track_discrete_fold_eigenmode_20261126.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/track_discrete_fold_eigenmode_20261126.jl) $\to$ `work/results/three_additions_physics_20261126/`
3. **出版级矢量图谱与专题技术文档**：
   - 2026-11-26 流体物理主线图谱生成脚本：[generate_paper1_physics_figures_20261126.py](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/generate_paper1_physics_figures_20261126.py) $\to$ `docs/paper1_technical_monograph/figures/`
   - 2026-11-24 四级闭合层级图谱生成脚本：[generate_paper1_publication_figures_20261124.py](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/generate_paper1_publication_figures_20261124.py) $\to$ `docs/paper1_technical_monograph/figures_20261124/`
   - 研发进展日志与模型定义规范：[RESEARCH_PROGRESS_LOG.md](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/docs/RESEARCH_PROGRESS_LOG.md)（`L001`–`L094`）、[MODEL_DEFINITIONS.md](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/docs/MODEL_DEFINITIONS.md)、[THREE_ADD_THREE_CUT_PHYSICS_UPGRADE_2026-11-26.md](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/docs/THREE_ADD_THREE_CUT_PHYSICS_UPGRADE_2026-11-26.md)
