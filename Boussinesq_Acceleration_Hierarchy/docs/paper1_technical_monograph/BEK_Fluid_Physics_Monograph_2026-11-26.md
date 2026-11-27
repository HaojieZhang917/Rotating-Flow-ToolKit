# 旋转热边界层的离心泵送、Boussinesq 闭合失真与全 BEK 存在性物理专著（2026-11-26 流体物理升级版）

> [!IMPORTANT]
> **核心理念与方法论准则**：本专著以**流体物理图像与力学平衡**为绝对主线，数学渐近与谱延拓仅作为精确刻画物理机制的工具。所有图表（**Figures 1–8**）均由经机器精度导数核验与多网格收敛检验的计算数据（`L001`–`L093`）直接生成。文中严格区分**三大自洽物理闭合模型**与机理诊断切片，并将相似性子空间时间特征谱严格区别于完整三维（Type-I/Type-II）流体力学转捩稳定性。

---

## 全局物理逻辑与章节导览

1. **第 1 章：离心泵送的物理本质、文献脉络与三大核心发现**
2. **第 2 章：全 $\mathrm{Ro}\in[-1, +1]$ 统一物理方程、“幽灵向心浮力”与三大物理闭合**（配 **Figure 1**）
3. **第 3 章：横跨加热与冷却的完整 BEK 存在性相图与 Boussinesq 双侧失效**（配 **Figure 2, Figure 3**）
4. **第 4 章：抽吸关断外层慢流形、热力学凸性判据 $\Gamma_{\mathrm{EoS}} > 3/2$ 与任意 $\mathrm{Pr}$ 障碍定理**（配 **Figure 4**）
5. **第 5 章：外层卷吸反号引发的近壁泵送退化与 $\Lambda$ 跨尺度匹配**（配 **Figure 5**）
6. **第 6 章：力平衡敏感度解剖、相似性时间谱双重失稳与 Lopez/Blackburn 质量阵动力学**（配 **Figure 6, Figure 7**）
7. **第 7 章：真实有限圆盘上的物理可实现性窗口（纵横比、顶盖间隙与重力判据）**（配 **Figure 8**）
8. **第 8 章：面向 *Journal of Fluid Mechanics* 的流体物理成稿架构**

```mermaid
flowchart TD
    Engine["旋转边界层核心物理引擎: 近壁离心甩出 rho_w * Omega_D^2 * r 与环境向心压差 rho_inf * Omega_F^2 * r 的对抗"]
    Engine -->|"rho_w * Omega_D^2 > rho_inf * Omega_F^2"| Suction["向下轴向抽吸 W_inf < 0: 锁住热扩散, 形成自相似边界层"]
    Engine -->|"rho_w * Omega_D^2 <= rho_inf * Omega_F^2"| Shutdown["抽吸关断/轴向吹离 W_inf >= 0: 热边界层去局域化 (厚达 ell/eps)"]

    Suction --> C1["闭合失真 I (传统纯离心 Boussinesq): 在静止热尾上捏造向内'幽灵浮力', Ro=-1 处 Delta T=0.048 假窒息且上支双重失稳"]
    Suction --> C2["闭合失真 II (协变一致 Boussinesq, Lopez 2013 / Blackburn 2021): 线性状态律 Gamma_EoS=0 < 3/2 使热层卷吸反号 (加热侧 fold-tail) 并封顶冷密度 (Ro>+0.326 假截断)"]
    Suction --> C3["真实低马赫气体 (含 Sutherland 真实空气): 理想气体凸性 Gamma_EoS=2 > 3/2 对任意 Pr>0 锁死向下卷吸, 全区间唯一遵从 0 < Tw < (Omega_D/Omega_F)^2"]
```

---

## 第 1 章：离心泵送的物理本质、文献脉络与三大核心发现

### 1.1 一个最基本的流体力学问题：受热或冷却如何改变旋转圆盘的“离心泵”？

Bödewadt–Ekman–von Kármán（BEK）旋转边界层描述以角速度 $\Omega_D$ 旋转的平盘与上方以刚体角速度 $\Omega_F$ 旋转的流体之间的三维黏性–热耦合流动。无论是航空发动机盘腔冷却、立式 MOCVD 半导体外延生长基座（盘温高达 $800\text{--}1200\,\mathrm{K}$），还是地球物理与天体旋转边界层，其**维持定常热边界层的唯一物理引擎**都是**近壁流体的向外离心力 $\rho_w^* \Omega_D^2 r$ 与环境核心区向内径向压力梯度 $\partial_r p_{\mathrm{dyn}}^* = \rho_\infty^* \Omega_F^2 r$ 之间的失衡**：

- 当近壁流体离心力胜出（$\rho_w^* \Omega_D^2 > \rho_\infty^* \Omega_F^2$）时，盘面像一台离心泵将近壁流体沿径向甩出，并通过连续性从无穷远处垂直向下抽吸冷流体（$u_z^*(\infty) < 0$），正是这股**轴向抽吸对抗法向热传导**，才将壁面热量锁在有限厚度的边界层内；
- 一旦壁面温度变化使 $\rho_w^* \Omega_D^2 \le \rho_\infty^* \Omega_F^2$，离心抽吸关断甚至反转为轴向吹离（$u_z^*(\infty) \ge 0$），热量被平流推向无穷远，半无限自相似热边界层发生物理上的**去局域化（delocalization）**。

### 1.2 现有文献版图与尚未解决的物理断层

围绕旋转流中的热浮力闭合与边界层存在性，文献形成了四条独立脉络，但彼此之间存在一个惊人的认知断层：

1. **加速/旋转参考系中的广义 Boussinesq 理论**：Gray & Giorgini (1976) 奠定了均匀重力场下 Boussinesq 近似的渐近判据；**Lopez, Marques & Avila (2013, *JFM* 737, 56–77)** 与 **Blackburn, Lopez, Singh & Smits (2021, *JFM* 924, R1)** 指出在快速旋转或任意加速参考系中，密度扰动不能只乘背景离心力，而必须与科氏力、流线曲率及相对平流加速度一致耦合；Mayeli & Sheard (2021, *JFM*) 进一步讨论了 Gay-Lussac 参数下的非 Boussinesq 效应。然而，上述研究均聚焦于**封闭腔体**（Taylor–Couette、旋转圆柱）中的定量传热或对流阈值修正，从未检验闭合选择是否会摧毁**开式旋转边界层基本流本身的存在性**。
2. **盘腔换热与转捩中的传统离心闭合**：在转盘与转静系盘腔文献中（Soong 1996; Poncet & Serre 2009; Pitz, Marxen & Chew 2017, *JFM*; Wang et al. 2023; Du et al. 2024, *Phys. Rev. Fluids*），仅在离心项保留密度变化的传统 Boussinesq 近似仍被广泛沿用；另一类稳定性研究（Miller, Griffiths, Hussain & Garrett 2020, *PoF*）则仅考虑变黏度而忽略密度浮力。
3. **可压缩转盘与经典旋转边界层崩溃理论**：Ostrach & Thornton (1958) 与 Ackroyd (1978) 熟知纯静止环境转盘（$\Omega_F=0$）的 Dorodnitsyn–Howarth 解耦，但未打通差动旋转（$\Omega_F \ne 0$）下环境压差破坏解耦的抽吸关断极限；而在等温旋转流传统中，Rogers & Lance (1960, *JFM*)、**Kuiken (1971, *JFM*，吹气双层去局域化)**、**Bodonyi (1975, *JFM*，临界反转多层崩溃)**、**Brady & Durlofsky (1987, *JFM*，有限盘相似性有效域)** 与 **Hewitt, Duck & Foster (1999, *JFM*，层结旋转锥边界层折叠与非存在性)** 构成了经典的流体物理分析范式。

本研究将这四条脉络彻底贯通，给出三层清晰的流体物理裁决（表 1）：

| 闭合模型层级 | 核心力学特征 | 关键物理现象与精确阈值 | 物理本质定性 |
|---|---|---|---|
| **I. 传统纯离心 Boussinesq** | 仅给刚体盘转速 $s^2$ 乘 $\chi(T)$，漏掉科氏与曲率浮力 | $\mathrm{Ro}=-1$ 仅升温 $\Delta T = 0.04802$ 即撞上伪鞍结；余维二尖点 $(-0.99373, 1.05459)$；上支**双重时间失稳** | **静止热尾上的“幽灵向心浮力”伪影**：对实验室系静止流体凭空施加向内浮力，扼杀离心泵送。 |
| **II. 标架协变一致 Boussinesq**（Lopez 2013 / Blackburn 2021） | 密度一致乘流体真实旋流 $\chi(T)V^2$，但采用线性状态律 $\chi = 2-T$ | 加热侧 $\mathrm{Ro}\in[-0.7141, -0.4704]$（$\mathrm{Pr}=0.72$）出现 `fold–tail` 多解楔；冷却 Bödewadt 侧在 $\mathrm{Ro}=+0.3262$ 跌破绝对零度 | **状态律线性化伪影（$\Gamma_{\mathrm{EoS}}=0 < 3/2$）**：高温侧高估浮力减密使外层卷吸反号（$h_0>0$），低温侧将冷流体密度封顶于 $2\rho_\infty^*$。 |
| **III. 零马赫理想气体边界层**（含恒物性、Chapman 与 **Sutherland 真实空气**） | 精确质量守恒 $\nabla\cdot(\rho^*\bm{u}^*)=0$ 与理想气体定律 $\chi = 1/T$ | 横跨全区间 $\mathrm{Ro}\in[-1, +1)$ 与任意 $\mathrm{Pr}>0$ **零鞍结（0 folds）**；唯一物理边界 $0 < T_w < (\Omega_D/\Omega_F)^2$ | **真实流体物理规律**：热力学凸性 $\Gamma_{\mathrm{EoS}}=2 > 3/2$ 形成不可穿透的向下卷吸障碍（$h_0<0$），统一支配差动加热与冷却抽吸反转。 |

---

## 第 2 章：全 $\mathrm{Ro}\in[-1, +1]$ 统一物理方程、“幽灵向心浮力”与三大物理闭合

### 2.1 消除 $\mathrm{Ro}=0$ 坐标奇点的统一物理速度–质量通量表述

设圆盘位于 $z=0$（角速度 $\Omega_D$，均匀壁温 $T_w^*$），半无限环境流体 $z\to\infty$ 维持温度 $T_\infty^*$、密度 $\rho_\infty^*$ 并以角速度 $\Omega_F$ 刚体旋转。在零马赫数边界层极限（$\mathrm{Ma}_r \to 0,\ \ell \ll r$）下，远场刚体旋转精确固定了整层内的向心径向压力梯度：

$$
\frac{\partial p_{\mathrm{dyn}}^*}{\partial r} = \rho_\infty^* \Omega_F^2 r.
$$

采用 Lingwood (1997) 差动旋转参考角速度 $\Omega^*$ 与 Rossby 数 $\mathrm{Ro} = (\Omega_F - \Omega_D)/\Omega^* \in [-1, +1]$，无量纲盘转速与环境流体转速分别为：

$$
s(\mathrm{Ro}) \equiv \frac{\Omega_D}{\Omega^*} = \frac{2 - \mathrm{Ro} - \mathrm{Ro}^2}{2}, \qquad \omega(\mathrm{Ro}) \equiv \frac{\Omega_F}{\Omega^*} = s(\mathrm{Ro}) + \mathrm{Ro} = \frac{2 + \mathrm{Ro} - \mathrm{Ro}^2}{2}.
$$

不同于以往在 $\mathrm{Ro}=0$ 处奇异的“除以 $\mathrm{Ro}$”扰动变量，我们在模块 [BEKUnifiedPhysics.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKUnifiedPhysics.jl) 中引入**在全区间 $\mathrm{Ro}\in[-1, +1]$（含精确 $\mathrm{Ro}=0$ Ekman 态）均匀正则的物理速度–质量通量相似变量**（$\eta = z/\ell,\ \ell = \sqrt{\nu_\infty^*/\Omega^*}$）：

$$
u_r^* = r\Omega^*\,U(\eta), \qquad u_\phi^* = r\Omega^*\,V(\eta), \qquad \rho^* u_z^* = \rho_\infty^*\ell\Omega^*\,W(\eta), \qquad T^* = T_\infty^*\,T(\eta).
$$

> [!TIP]
> **物理直观性优势**：在 $(W, U, V, T)$ 下（当 $\mathrm{Ro}\ne 0$ 时恒有 $U = -\mathrm{Ro}F,\ V = s + \mathrm{Ro}G,\ W = -\mathrm{Ro}M$），**朝向盘面的轴向抽吸在任何 $\mathrm{Ro}\in[-1, +1]$ 下均统一对应 $W_\infty \equiv W(\infty) < 0$**，向外径向泵送统一对应 $U(\eta) > 0$！

代入柱坐标守恒律，零马赫变密度父方程组化为极为简洁透明的四条物理平衡式：

$$
\begin{aligned}
W' + 2\chi(T)\,U &= 0, \\
\bigl(\mu(T) U'\bigr)' - \bigl(\chi(T) U^2 + W U'\bigr) + \underbrace{\chi(T) V^2}_{\text{局部流体向外离心力}} - \underbrace{\omega(\mathrm{Ro})^2}_{\text{环境向心压差}} &= 0, \\
\bigl(\mu(T) V'\bigr)' - \bigl(2\chi(T) U V + W V'\bigr) &= 0, \\
\bigl(\kappa(T) T'\bigr)' - \mathrm{Pr}\,W T' &= 0,
\end{aligned}
$$

满足全区间统一的物理边界条件：

$$
W(0) = 0, \quad U(0) = 0, \quad V(0) = s(\mathrm{Ro}), \quad T(0) = T_w; \qquad U(\infty) = 0, \quad V(\infty) = \omega(\mathrm{Ro}), \quad T(\infty) = 1.
$$

由能量方程立即可见：**定常半无限热边界层满足 $T(\infty)=1$ 指数衰减（$\propto \exp(\mathrm{Pr}\,W_\infty\eta)$）的充要物理前提是远场维持向下抽吸 $W_\infty < 0$**。

### 2.2 三大自洽物理闭合与“静止热尾上的幽灵向心浮力”

将上述父方程按近似层级排列，即可一眼看清三类物理闭合的力学差异：

1. **零马赫理想气体闭合（Zero-Mach Ideal Gas）**：保留精确质量连续性 $W' + 2\chi U = 0$ 与等压理想气体定律 $\chi(T) = 1/T$。物性涵盖常物性（$\mu=\kappa=1$）、Chapman 气体（$\mu=\kappa=T$）以及**真实空气非等比例 Sutherland 定律**（$T_\infty^*=300\,\mathrm{K}$ 下黏度 $S_\mu = 110.4/300 = 0.368$，热导率 $S_k = 194.0/300 = 0.6467$，局部 $\mathrm{Pr}(T) = \mathrm{Pr}_\infty \mu(T)/\kappa(T)$ 随温度真实变化）：
   $$f_{\mathrm{Suth}}(T; S) = T^{3/2}\,\frac{1 + S}{T + S}.$$
2. **标架协变一致 Boussinesq 闭合（Lopez, Marques & Avila 2013; Blackburn et al. 2021）**：采用不可压运动学 $W' + 2U = 0$、常物性 $\mu=\kappa=1$ 与线性状态律 $\chi(T) = 1 - \gamma(T - 1)$（理想气体热膨胀参考 $\gamma = \beta^* T_\infty^* = 1 \Rightarrow \chi = 2 - T$），但**严格保留密度对流体全部物质加速度（尤其真实旋流 $\chi(T)V^2$）的耦合**。
3. **传统纯离心 Boussinesq 闭合（Traditional Centrifugal Boussinesq）**：在随盘旋转参考系中只给背景刚体离心加速度 $s^2$ 乘密度因子 $\chi(T)$，而对科氏力与相对曲率力取常密度 $1$，其径向旋流–浮力项写为：
   $$\mathcal{B}_r^{\mathrm{Trad}} = \chi(T)\,s^2 + (V^2 - s^2) - \omega^2 = \underbrace{\chi(T)\,V^2 - \omega^2}_{\text{一致物理项}} + \underbrace{\bigl(1 - \chi(T)\bigr)(s^2 - V^2)}_{\text{人为漏项误差}}!$$

> [!WARNING]
> **一句物理话点破 $\mathrm{Ro}=-1$ 伪鞍结的本质（幽灵向心浮力）**：
> 在纯旋转圆盘 von Kármán 流（$\mathrm{Ro}=-1$，即 $s=1,\ \omega=0$）中，无穷远处环境流体在实验室惯性系中**完全静止**（$V(\eta) \to 0$），真实向心加速度严格为零（盘系离心力被科氏力与相对曲率力 $100\%$ 抵消）。由于空气 $\mathrm{Pr}=0.72 < 1$，热边界层比旋流层更厚；在旋流已衰减为零的热层外缘（$V \approx 0,\ T > 1$），一致与低马赫模型的浮力项 $\chi(T)\cdot 0^2 - 0 = 0$ 精确消失，而**传统模型却对实验室里静止不动的热空气凭空施加了一股向内的“幽灵浮力” $-\gamma(T-1)s^2 < 0$**！正是这股虚假的向内推力逆转了近壁离心外甩，在温升仅 $\Delta T = 0.04802$（室温空气仅升温约 $14\,\mathrm{K}$）处制造了原本根本不存在的流动窒息假象！

![Figure 1: Three physical closures at Ro = -1 and small-dT error hierarchy](./figures/fig1_von_karman_hierarchy_and_small_dT.png)

**Figure 1 物理判读**：
- **图 1(a)** 对比了 $\mathrm{Ro}=-1$ 下三大物理闭合直至 $T_w = 4.0$（$1200\,\mathrm{K}$ 高温基座）：传统模型（红线及插图）在 $T_{w,c1}=1.04802$ 处折返崩溃；一致模型（蓝线）平滑延伸至线性状态律零密度界 $T_w = 2$；零马赫 Chapman 气体（橙虚线）因 $\omega(-1)=0$ 满足 Dorodnitsyn–Howarth 精确不变性 $W_\infty(T_w) \equiv -0.884474$，而**真实空气 Sutherland 模型（深青实线）在变物性与变 Prandtl 数下同样全程单调无任何折叠**（$T_w=3.95$ 时 $W_\infty = -0.7805$）。
- **图 1(b)** 从小温差渐近标度证实：传统模型的“幽灵浮力”引入 $\mathcal{O}(\Delta T^1)$ 一阶主部误差，而标架一致 Boussinesq 相对不可压理想气体的动量误差严格达 $\mathcal{O}(\Delta T^2)$。

---

## 第 3 章：横跨加热与冷却的完整 BEK 存在性相图与 Boussinesq 双侧失效

### 3.1 贯穿全同向旋转 BEK 家族的单一物理母定律：$0 < T_w < (\Omega_D/\Omega_F)^2$

在壁面 $\eta = 0$（$V(0) = s(\mathrm{Ro}) = \Omega_D/\Omega^*$）与无穷远 $\eta \to \infty$（$V(\infty) = \omega(\mathrm{Ro}) = \Omega_F/\Omega^*$）之间，维持离心向外泵送与向下轴向抽吸（$W_\infty < 0$）的临界条件是壁面流体离心力与环境向心压差恰好中和：

$$
\rho_w^* \Omega_D^2 r = \rho_\infty^* \Omega_F^2 r \quad \Longleftrightarrow \quad \chi(T_{w,\mathrm{tail}})\,s(\mathrm{Ro})^2 = \omega(\mathrm{Ro})^2.
$$

对真实低马赫理想气体（$\chi(T_w) = 1/T_w$），这一力学平衡给出了一条**贯穿整个同向旋转 BEK 区间 $\mathrm{Ro}\in[-1, +1)$、与黏度/热导率物性律及 $\mathrm{Pr}$ 完全无关的普适存在性母曲线**：

$$
0 < T_w < T_{w,\mathrm{tail}}^{\mathrm{LM}}(\mathrm{Ro}) \equiv \left(\frac{s(\mathrm{Ro})}{\omega(\mathrm{Ro})}\right)^2 = \left(\frac{\Omega_D}{\Omega_F}\right)^2!
$$

这条单一物理定律将三大经典旋转流态完美统一在同一张相图上（**Figure 2a** 与 **Figure 3c**）：

1. **亚旋转核心区（$-1 \le \mathrm{Ro} < 0$，盘比流体转得快 $\Omega_D > \Omega_F$）**：
   $(\Omega_D/\Omega_F)^2 > 1$ 构成**壁面加热上限**（冷却侧 $0 < T_w \le 1$ 离心力更强，恒存在稳态解）。当加热趋近 $(\Omega_D/\Omega_F)^2$ 时，热轻气体离心力降至与环境压差相等，抽吸平滑关断（$W_\infty \to 0^-$）；纯 von Kármán 流（$\Omega_F=0$）下 $T_{w,\mathrm{tail}}^{\mathrm{LM}} = +\infty$，永不发生热窒息。
2. **刚体共转 Ekman 点（$\mathrm{Ro} = 0$，盘与流体同速旋转 $\Omega_D = \Omega_F$）**：
   母曲线精确穿过等温平衡点 $(\mathrm{Ro}=0, T_w=1)$（此时 $W_\infty = 0$）。一旦**冷却盘面（$0 < T_w < 1$）**，近壁冷重气体（$\rho_w^* > \rho_\infty^*$）打破刚体平衡向外甩出，驱动**纯离心自然对流 Ekman 抽吸层**（如 Sutherland 空气在 $T_w=0.20$ 时建立强劲抽吸 $W_\infty = -0.5115$，并在 $T_w \uparrow 1^-$ 时按 $W_\infty \to 0^-$ 平滑归零）；反之若加热盘面（$T_w > 1$），轻流体向内汇聚向上吹离，半无限域无指数衰减定常热层。
3. **超旋转 Bödewadt 区（$0 < \mathrm{Ro} < 1$，流体比盘转得快 $0 < \Omega_D < \Omega_F$）**：
   等温（$T_w=1$）及加热状态下 $T_w \ge 1 > (\Omega_D/\Omega_F)^2$，环境向心压差压倒盘面离心力，产生经典的 Bödewadt 向内汇聚与向上轴向吹离（$W_\infty > 0$），将壁面热量吹向无穷远而不存在半无限自相似热边界层。**然而，只要对旋转盘施加强冷却使 $T_w < (\Omega_D/\Omega_F)^2 < 1$，近壁致密冷气体的离心力便反超核心区压差，将 Bödewadt 向上吹离彻底逆转为向下抽吸（$W_\infty < 0$），在超旋转流体下方“成核”出物理自相似热边界层！** 唯独在静止盘端点 $\mathrm{Ro}=+1$（$\Omega_D=0$）处 $(\Omega_D/\Omega_F)^2 = 0$，静止壁无法赋予冷流体旋流，任何有限冷却均无法逆转吹离。

### 3.2 线性化 Boussinesq 状态律在加热侧与冷却侧的“双侧对称失效”

与理想气体母曲线对比，线性密度律 $\chi(T) = 2 - T$（$\gamma=1$）在冷热两侧同时暴露了物理失真（**Figure 2a,b**）：
- **加热侧（$\mathrm{Ro} < 0$）**：不仅将中和曲线压低至 $T_{\mathrm{tail}}^{\mathrm{Bouss}} = 2 - (\Omega_F/\Omega_D)^2 \le 2$，更在 $\mathrm{Ro}\in[-0.714146, -0.470367]$ 内诱发越界折返的 `fold–tail` 多解楔形区；
- **冷却 Bödewadt 侧（$\mathrm{Ro} > 0$）**：由于线性公式在绝对零度 $T_w \to 0^+$ 时把冷气体密度硬性封顶在 $\chi(0) = 2$（即 $\rho_w^* \le 2\rho_\infty^*$），当 $\Omega_F/\Omega_D \ge \sqrt{2}$（对应精确临界点 $\mathrm{Ro}_{\mathrm{zero}}^{\mathrm{cool}} = +0.32623792$）时，$T_{\mathrm{tail}}^{\mathrm{Bouss}}(\mathrm{Ro}) \le 0$ 跌破绝对零度！因此线性 Boussinesq 错误预言 $\mathrm{Ro} \in [0.3262, 1)$ 内一切正温冷却均无解，而真实理想气体（$\chi = 1/T_w \to +\infty$）在全区间 $(0, 1)$ 均平滑实现抽吸反转（**Figure 3c** 实测至 $\mathrm{Ro}=+0.70$）。

![Figure 2: Unified Full-BEK Master Phase Diagram and Boussinesq Zoom](./figures/fig2_global_phase_diagrams_boussinesq_vs_lowmach.png)

![Figure 3: Representative branches across heating and Ekman/Bodewadt cooling](./figures/fig3_representative_branches_and_cusp_unfolding.png)

---

## 第 4 章：抽吸关断外层慢流形、热力学凸性判据 $\Gamma_{\mathrm{EoS}} > 3/2$ 与任意 $\mathrm{Pr}$ 障碍定理

为什么同样满足旋转标架协变性，一致 Boussinesq 会在加热侧生出 `fold–tail` 鞍结，而零马赫理想气体（无论常物性、幂律还是 Sutherland 真实空气，也无论 Prandtl 数取何值）却绝对单调无折叠？答案藏在抽吸趋近关断（$\epsilon \equiv |W_\infty|/|\mathrm{Ro}| \to 0^+$）时的**厚外层慢流形卷吸机制**中。

### 4.1 慢外层无黏–扩散平衡与一般状态方程的热力学凸性指标 $\Gamma_{\mathrm{EoS}}$

当 $-1 < \mathrm{Ro} < 0$（记 $r \equiv \mathrm{Ro} < 0$）且抽吸减弱 $\epsilon = -M_\infty \to 0^+$ 时，热与旋流边界层厚度同步膨胀至 $\delta_{\mathrm{outer}} \sim \ell/\epsilon$。引入慢坐标 $Y = \epsilon\eta$（对幂律物性作质量拉伸 $\mathrm{d}\zeta = \theta^{-\sigma}\mathrm{d}Y$）及分级展开 $M = \epsilon\tilde{h},\ F = \epsilon^2 f,\ G = g,\ T = \theta$：
- 径向动量中黏性项与子午惯性项退化至 $\mathcal{O}(\epsilon^4)$，主部精确锁死在**局部离心–环境压差代数平衡慢流形**上：
  $$\chi\bigl(\theta(g)\bigr)\,q(g)^2 = \omega^2, \qquad q(g) = s + r g;$$
- 方位角动量输运与热扩散平衡化为外层微分–代数方程（DAE）：
  $$g_{\zeta\zeta} + r\,\tilde{h}\,g_\zeta - q(g)\,\tilde{h}_\zeta = 0, \qquad \theta_{\zeta\zeta} + \mathrm{Pr}\,r\,\tilde{h}\,\theta_\zeta = 0, \qquad g(1\leftarrow\infty)=1,\ \tilde{h}(\infty)=-1.$$

对**任意光滑单调减密的等压热力学状态方程** $\chi(\theta) > 0,\ \chi'(\theta) < 0$，对慢流形恒等式 $\ln\chi(\theta(g)) + 2\ln q(g) = 2\ln|\omega|$ 关于 $g$ 连续求导两次，可得普适曲率比公式：

$$
\frac{\theta_{gg}(g)}{\theta_g(g)} = \frac{r}{q(g)}\bigl(2\,\Gamma_{\mathrm{EoS}}(\theta) - 3\bigr), \qquad \Gamma_{\mathrm{EoS}}(\theta) \equiv \frac{\chi(\theta)\,\chi''(\theta)}{\bigl(\chi'(\theta)\bigr)^2}!
$$

这里无量纲数 $\Gamma_{\mathrm{EoS}}$ 度量等压密度–温度曲线的**热力学相对凸性**。令 $p(g) \equiv g_\zeta > 0$，代入能量方程消去 $\theta_g$ 得 $p_\zeta = -(\theta_{gg}/\theta_g)p^2 - \mathrm{Pr}\,r\tilde{h}p$。

### 4.2 任意 Prandtl 数 $\mathrm{Pr} \in (0, \infty)$ 下的相空间抽吸障碍定理

**定理 4.1（普适热力学凸性抽吸障碍定理）**：从远场边界 $g = 1$（$p(1)=0,\ \tilde{h}(1)=-1 < 0$，向下抽吸）沿反向变量 $s_{\mathrm{back}} = 1 - g \in [0, 1]$ 向内层外缘 $g = 0$ 积分外层相空间方程。在任何假设首次触及“零轴向流面” $\tilde{h}(s_*) = 0$（此前 $\tilde{h} < 0 \implies p(s_*) > 0$）的位置上，含 $\mathrm{Pr}$ 的热平流项精确归零，法向穿越斜率简化为：

$$
\left.\frac{\mathrm{d}\tilde{h}}{\mathrm{d}(1 - g)}\right|_{\tilde{h}=0} = \frac{r\,p(s_*)}{q(s_*)^2}\,\bigl(2\,\Gamma_{\mathrm{EoS}} - 3\bigr) = -\frac{|\mathrm{Ro}|\,p(s_*)}{q(s_*)^2}\,\bigl(2\,\Gamma_{\mathrm{EoS}} - 3\bigr)!
$$

由此立即导出两条截然相反的物理命运（**Figure 4a,b**）：

1. **理想气体（$\chi(\theta) = \theta^{-1} \implies \Gamma_{\mathrm{EoS}} \equiv 2 > 3/2$）**：
   零抽吸面上的反向斜率恒为 $\left.\mathrm{d}\tilde{h}/\mathrm{d}(1-g)\right|_{\tilde{h}=0} = -|\mathrm{Ro}|p/q^2 < 0$！负值函数 $\tilde{h}$ 绝不可能以严格负斜率从下方穿过零轴。因此，**对一切 $\mathrm{Pr} \in (0, \infty)$ 与一切 $\mathrm{Ro} \in (-1, 0)$，外层入口流恒满足 $h_0^{\mathrm{LM}}(\mathrm{Ro}; \mathrm{Pr}) \equiv \tilde{h}(0^+) < 0$**（当 $\mathrm{Pr} \le 1$ 时更有 $h_0^{\mathrm{LM}} < -1$；当 $\mathrm{Pr} > 1$ 如 $\mathrm{Pr}=5, 20$ 时曲线虽升入 $(-1, 0)$ 却被死死压在 $\tilde{h}=0$ 障碍下方）。外层始终维持向下卷吸，与近壁离心泵送完美衔接，**在任何 Prandtl 数下均彻底杜绝 `fold–tail` 鞍结**！
2. **线性化 Boussinesq 状态律（$\chi(\theta) = 1 - \gamma(\theta-1) \implies \Gamma_{\mathrm{EoS}} \equiv 0 < 3/2$）**：
   由于人为抹去了高温下密度衰减趋缓的凸性，零轴斜率反号为 $+3|\mathrm{Ro}|p/(\chi q^2) > 0$！高温外层过度膨胀失重，迫使外层入口速度 $h_0(\mathrm{Ro}; \mathrm{Pr})$ 在**任意 $\mathrm{Pr} > 0$** 下均穿过零点由向下卷吸（$h_0<0$）反转为向上喷吐（$h_0>0$）：
   - $\mathrm{Pr} = 0.20$: $(\mathrm{Ro}_t, T_{w,t}) = (-0.626993, 1.807587)$；
   - $\mathrm{Pr} = 0.72$: $(\mathrm{Ro}_t, T_{w,t}) = (-0.470367, 1.661587)$；
   - $\mathrm{Pr} = 2.00$: $(\mathrm{Ro}_t, T_{w,t}) = (-0.335521, 1.512615)$（全谱 BVP 实测 $\mathrm{Ro}=-0.44$ 越界折返于 $T_{w,c}=1.652488 > T_{\mathrm{tail}}=1.630017$）；
   - $\mathrm{Pr} = 7.00$: $(\mathrm{Ro}_t, T_{w,t}) = (-0.190692, 1.322723)$。
   *(注：对室温液态水，$\beta^*\Delta T_{\mathrm{boil}}^* \approx 0.02 \ll 0.3227$，故单相液体实验天然处于 `fold–tail` 伪影区下方，一致 Boussinesq 在液体单相区依然安全；唯独在大温差气体中线性外推会触发该伪奇点。)*

![Figure 4: EoS convexity criterion Gamma_EoS > 3/2, arbitrary-Pr suction barrier and collapse](./figures/fig4_outer_dae_convexity_and_profile_collapse.png)

---

## 第 5 章：外层卷吸反号引发的近壁泵送退化与 $\Lambda$ 跨尺度匹配

在线性状态律内部，当 $\mathrm{Ro}$ 逼近卷吸换号点 $\mathrm{Ro}_t$（$h_0(\mathrm{Ro}) = c_h(\mathrm{Ro}-\mathrm{Ro}_t) \to 0,\ c_h = -7.7854$）时，这一双层退化结构与 Kuiken (1971, *JFM*) 吹气转盘及 Bodonyi (1975, *JFM*) 反转转盘的多层渐近崩溃形成了精妙的热浮力对偶：

- 在厚度 $\eta = \mathcal{O}(1)$ 的近壁黏性 Ekman 内层中，一阶径向泵送流满足线性四阶 Ekman 螺旋方程 $F_1'''' + 4\chi_w^2 s^2 F_1 = 0$，其总径向泵出通量必须匹配外层入口卷吸 $-2\int_0^\infty F_1\,\mathrm{d}\eta = h_0(\mathrm{Ro})$；
- 当 $\mathrm{Ro} \to \mathrm{Ro}_t$ 时 $h_0(\mathrm{Ro}_t) = 0$，导致近壁一阶径向剪切 $F_1'(0) = c_D(\mathrm{Ro}-\mathrm{Ro}_t)$（$c_D = +1.7194$）同步退化为零，内层泵送跌落至 $\mathcal{O}(\epsilon^2)$ 二阶强度！
- 令一阶退化剪切 $\epsilon c_D(\mathrm{Ro}-\mathrm{Ro}_t)$ 与临界二阶内层泵送 $\epsilon^2 d_0$ 平衡，直接选出无需人为拟合的**跨尺度匹配参数**：
  $$\Lambda \equiv \frac{\mathrm{Ro} - \mathrm{Ro}_t}{\epsilon} = \mathcal{O}(1), \qquad \frac{F'(0)}{\epsilon^2} \sim d_0 + c_D \Lambda.$$

**Figure 5** 验证了 $N=320$ 鞍结链以 $\Lambda_f(\epsilon) \to -0.30$ 切向滑入该跨尺度层（图 5a,b），且鞍结零模呈现清晰的内–外双层分级结构 $(v_H, v_F, v_G, v_T)_{\mathrm{outer}} = (\mathcal{O}(\epsilon), \mathcal{O}(\epsilon^2), \mathcal{O}(1), \mathcal{O}(1))$——剔除 $v_F(0)=0 \ne b_o(0^+)$ 的 $Y=\mathcal{O}(\epsilon)$ 壁面黏性层后，$v_F/\epsilon^2$ 在纯外层 $[0.5, 10]$ 上的塌缩误差从 $12.03\%$ 骤降至 $1.01\%$（图 5c）。

![Figure 5: Inner pumping degeneracy, crossover scaling Lambda and two-deck nullmode collapse](./figures/fig5_crossover_scaling_and_nullmode_structure.png)

---

## 第 6 章：力平衡敏感度解剖、相似性时间谱双重失稳与 Lopez/Blackburn 质量阵动力学

### 6.1 伴随结构敏感度对“幽灵浮力”与 $\mathcal{O}(\epsilon^4)$ 子午解耦的定量证明

在任意简单鞍结点处利用左零向量 $\bm{\psi}$（$\bm{J}^{\mathsf{T}}\bm{\psi}=\bm{0}$）投影六通道加速度残差，得到严格求积权无关的一阶临界温度漂移公式 $\partial T_{w,c}/\partial\eta_j = -(\bm{\psi}^{\mathsf{T}}\partial_{\eta_j}\bm{R})/(\bm{\psi}^{\mathsf{T}}\partial_{T_w}\bm{R})$（经 36 组有限差分重解核验，最大偏差仅 $3.86\times 10^{-7}$，**Figure 6a 插图**）：
- **定量坐实第 2.2 节物理图像（图 6a）**：在传统 $\mathrm{Ro}=-1$ 第一、第二鞍结处，恢复径向科氏浮力（$+0.08771$）与相对曲率浮力（$-0.04101$）——即消除静止热尾上的“幽灵向心浮力”——贡献了全部漏项修正量的 **$95.2\%$ 与 $96.7\%$**；当按协变参数 $s\in[0,1]$ 逐步消除幽灵浮力 $(1-s)$ 时，两鞍结按 $(1-s)(T_{w,c}-1)\approx\mathrm{const}$ 在 $s=0.9407$ 与 $0.9586$ 逃逸出正密度域并在 $s\uparrow 1$ 发散至 $+\infty$（**Figure 7c**）。
- **子午对流惯性的 $\mathcal{O}(\epsilon^4)$ 高阶解耦（图 6b）**：沿一致模型 `fold–tail` 带随抽吸减弱（$\epsilon: 0.493 \to 0.031$），径向子午平流通道敏感度 $|\partial T_{w,c}/\partial\eta_{\mathrm{adv},r}|$ 暴跌五个数量级（$1.47\times 10^{-3} \to 4.19\times 10^{-9} \propto \epsilon^4$），直接印证慢外层中子午惯性相对旋流–压差平衡退化四个量级。

![Figure 6: Ghost-buoyancy force anatomy and O(eps^4) meridional advection decoupling](./figures/fig6_six_channel_adjoint_sensitivities.png)

### 6.2 相似性子空间时间特征谱：传统上支双重失稳与 Lopez (2013) vs Blackburn (2021) 质量阵对比

对轴对称相似性扰动 $\overline{\bm{Q}}(\eta) + \varepsilon\mathrm{e}^{\lambda\tau}\widehat{\bm{q}}(\eta)$（$\tau = \Omega^* t^*$，严格限定于相似性子空间，区别于三维螺旋涡稳定性），广义特征值问题 $\bm{J}\widehat{\bm{q}} = \lambda\bm{\mathcal{B}}\widehat{\bm{q}}$ 揭示了两项重要的非定常流体物理事实（**Figure 7a,b**）：

1. **传统模型 $\mathrm{Ro}=-1$ 上支并非重稳定吸引子，而是“双重失稳”（图 7a）**：
   - 等温相连下支（$W_\infty \in [-0.8845, -0.5328]$）：无不稳定模（$\mathrm{Re}(\lambda) < 0$）；
   - 穿过第一鞍结（$T_{w,c1}=1.04802173$）：第 1 个纯实离散模由负变正（中支含 **1 个不稳定模**，峰值 $\lambda_1 = +4.47\times 10^{-2}$）；
   - 穿过第二鞍结（$T_{w,c2}=1.03014466$）：第 1 个不稳定模并未退回左半平面，而是**第 2 个纯实离散模继续由负穿零变正，使上支携带 2 个不稳定实模**！因此在传统闭合下，一旦 $T_w > 1.04802173$，全相空间内不存在任何渐近稳定的相似性定常态。
2. **Lopez (2013) 与 Blackburn (2021) 的唯一物理分野体现在非定常热容–动量惯性比（图 7b）**：
   - 在无穷远处，连续谱边界精确锚定在环境刚体旋转的**科氏惯性波频率** $\mathrm{Im}(\lambda) = \pm 2\omega(\mathrm{Ro}) = \pm 2\Omega_F/\Omega^*$（$\mathrm{Ro}=-0.60$ 时为 $\pm 1.040000$）；
   - **Lopez et al. (2013)** 采用常参考密度时间导数 $\rho_\infty^*\partial_t\bm{u}^* \implies \mathcal{M}_\rho = 1$，而 **Blackburn et al. (2021)** 采用局部密度时间导数 $\rho^*(T^*)\partial_t\bm{u}^* \implies \mathcal{M}_\rho = \chi(\overline{T})$。两者拥有**完全相同的定常解与完全相同的鞍结过零点**（$T_{w,c}=1.8208614,\ \lambda=0$）；
   - 在折返后的不稳定支上（$N=120,160,200$ 达 7–8 位有效数字收敛），由于热–旋流耦合模态中动量惯性与热储能项 $\mathrm{Pr}\,\partial_\tau T$ 反向竞争，Blackburn 模型中高温轻气体的动量惯性减小（$\chi < 1$）凸显了热容阻尼的主导地位，使失稳增长率较 Lopez 模型系统性缓和 **$16\%\text{--}32\%$**（如 $W_\infty=-0.100$ 处为 $+7.514\times 10^{-3}$ 对比 $+1.050\times 10^{-2}$），随后两者均随外层增厚（扩散时间尺度 $\tau_{\mathrm{diff}} \sim \delta_{\mathrm{outer}}^2/\nu \propto \epsilon^{-2}$）回落趋零。

![Figure 7: Similarity-subspace temporal spectra (Traditional double instability, Lopez vs Blackburn) and homotopy](./figures/fig7_global_homotopy_escape_and_nucleation.png)

---

## 第 7 章：真实有限圆盘上的物理可实现性窗口（纵横比、顶盖间隙与重力判据）

在真实实验室或工业旋转圆盘（有限半径 $R$、有限顶盖间隙 $H_c$、地球重力加速度 $g$）上，第 3 章建立的一维自相似中和定律 $T_w \to (\Omega_D/\Omega_F)^2$ 能在多大范围内被真实观测到？无需借助未闭合的高阶截断振幅方程，直接从**完整轴对称 Navier–Stokes 方程的物理尺度竞争**即可给出清晰严格的三重可实现窗口（衔接 Brady & Durlofsky 1987, *JFM*；见 **Figure 8**）：

当壁温逼近中和阈值使无量纲抽吸减弱为 $\epsilon = |W_\infty|/|\mathrm{Ro}| \ll 1$ 时，热与旋流外层厚度膨胀至：

$$
\delta_{\mathrm{outer}} \sim \frac{\ell}{\epsilon}.
$$

1. **有限盘径纵横比准则（$\Pi_R \gg 1$）**：
   一维边界层近似成立的前提是外层厚度远小于圆盘半径（纵横比 $\delta_{\mathrm{outer}}/R \ll 1$，使径向拉普拉斯热/动量扩散 $\partial_{rr} \sim R^{-2}$ 远小于法向扩散 $\partial_{zz} \sim \delta_{\mathrm{outer}}^{-2}$；算子投影实测 $|\widehat{c}_{rr}/\widehat{c}_r| \propto \epsilon^{-2}$ 定量印证了这一尺度跃升，见图 8a）。由此定义有限圆盘相互作用准则数：
   $$\Pi_R \equiv \frac{R}{\delta_{\mathrm{outer}}} = \epsilon\,\frac{R}{\ell} = \epsilon\sqrt{\mathrm{Re}_R} \gg 1 \qquad \left(\mathrm{Re}_R = \frac{\Omega^* R^2}{\nu_\infty^*}\right).$$
   在典型层流实验盘径 $R/\ell \approx 500$（$\mathrm{Re}_R \approx 2.5\times 10^5$）上，$\Pi_R \gtrsim 5$ 覆盖了 $\epsilon \gtrsim 0.01$（对应约 $98\%$ 的温升行程！）；仅在距中和点极近的 $\epsilon \lesssim \mathrm{Re}_R^{-1/2} \approx 0.002$ 薄带内，$\delta_{\mathrm{outer}} \sim R$，流动过渡为完整二维轴对称椭圆热–旋流区（图 8b）。
2. **轴向顶盖/静子间隙准则（$\Pi_H \gg 1$）**：
   若上方距离 $H_c$ 处存在静止顶盖或腔体护罩，避免顶盖提前截断慢外层要求 $\delta_{\mathrm{outer}} \ll H_c \iff \Pi_H \equiv \epsilon H_c / \ell \gg 1$。
3. **轴向重力忽略准则（$\mathcal{G}_\epsilon \ll 1$）**：
   在水平放置的圆盘上，慢外层内的子午动量极其微弱（量级 $\Omega^{*2}\ell\epsilon^3$）；忽略轴向阿基米德重力浮力要求：
   $$\frac{g\,\beta^* |T_w^* - T_\infty^*|}{\Omega^{*2}\ell} \ll \epsilon^3.$$

![Figure 8: Aspect-ratio diffusion promotion and finite-disk physical realizability window](./figures/fig8_finite_disk_realizability_and_spectral_scaling.png)

---

## 第 8 章：面向 *Journal of Fluid Mechanics* 的流体物理成稿架构

经过“三加三减”锤炼后，整篇 JFM 论文主线摆脱了数值审计报告痕迹，完全围绕**旋转热边界层的物理机制**展开（8 张矢量图一一对应正文核心小节）：

- **Section 1. Introduction**：从离心泵送物理机制切入，串联 Lopez et al. (2013) / Blackburn et al. (2021) 加速系浮力理论、盘腔/MOCVD 应用与 Kuiken (1971) / Bodonyi (1975) / Hewitt et al. (1999) / Brady & Durlofsky (1987) 旋转边界层存在性传统。
- **Section 2. Uniform Physical Formulation & Closure Hierarchy**：建立全 $\mathrm{Ro}\in[-1, +1]$ 正则变量 $(W,U,V,T)$ 与三大物理闭合，用一句力学平衡揭示 $\mathrm{Ro}=-1$ 静止热尾上的“幽灵向心浮力”，并给出 Sutherland 真实空气与 Chapman 不变性验证（**Figure 1**）。
- **Section 3. Unified Existence Landscape Across Heating & Cooling**：确立同向旋转全家族母定律 $0 < T_w < (\Omega_D/\Omega_F)^2$（涵盖差动加热上限、$\mathrm{Ro}=0$ 冷壁离心对流、$0<\mathrm{Ro}<1$ Bödewadt 强冷却抽吸反转），对比线性 Boussinesq 在冷热两侧的对称失真（**Figure 2, Figure 3**）。
- **Section 4. Suction-Shutdown Slow Manifold & Thermodynamic Convexity Criterion**：导出普适曲率比与热力学凸性判据 $\Gamma_{\mathrm{EoS}} = \rho\rho_{TT}/\rho_T^2 > 3/2$，用四行相空间障碍法证明理想气体对任意 $\mathrm{Pr}\in(0,\infty)$ 无条件维持向下卷吸 $h_0 < 0$，并给出线性状态律的 $\mathrm{Ro}_t(\mathrm{Pr})$ 轨迹（**Figure 4**）。
- **Section 5. Near-Wall Pumping Degeneracy, Force Sensitivity & Saddle-Node Dynamics**：简明阐述线性状态律内层泵送退化 $\Lambda = (\mathrm{Ro}-\mathrm{Ro}_t)/\epsilon$（**Figure 5**）、六通道伴随力分解与 $\mathcal{O}(\epsilon^4)$ 子午解耦（**Figure 6**），以及相似性时间谱揭示的传统上支双重失稳与 Lopez/Blackburn 质量阵热容调制（**Figure 7**）。
- **Section 6. Physical Realizability on a Finite Disk & Conclusions**：给出有限盘径 $\Pi_R = \epsilon\sqrt{\mathrm{Re}_R}$、顶盖间隙 $\Pi_H$ 与轴向重力三重物理窗口（**Figure 8**），总结旋转非等温流动建模准则。

### 核心复现代码与数据索引
- 统一物理求解器与时间谱模块：[BEKUnifiedPhysics.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKUnifiedPhysics.jl)、[BEKLowMach.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKLowMach.jl)
- 三项物理补强计算脚本与数据：[run_three_additions_physics_20261126.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/run_three_additions_physics_20261126.jl)、[track_discrete_fold_eigenmode_20261126.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/track_discrete_fold_eigenmode_20261126.jl) $\to$ `work/results/three_additions_physics_20261126/`
- 出版级物理图谱生成脚本：[generate_paper1_physics_figures_20261126.py](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/generate_paper1_physics_figures_20261126.py)
- 研发日志与技术记录：[THREE_ADD_THREE_CUT_PHYSICS_UPGRADE_2026-11-26.md](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/docs/THREE_ADD_THREE_CUT_PHYSICS_UPGRADE_2026-11-26.md)、[RESEARCH_PROGRESS_LOG.md](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/docs/RESEARCH_PROGRESS_LOG.md)（`L088`–`L093`）
