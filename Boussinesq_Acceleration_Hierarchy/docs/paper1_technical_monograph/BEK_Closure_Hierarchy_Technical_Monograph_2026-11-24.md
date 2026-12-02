# 受热 BEK 旋转边界层：Boussinesq 闭合层级、奇异慢流形与低马赫变密度存在性完整技术专著

> [!IMPORTANT]
> **文档定位与证据边界说明**：本技术文档系统汇总了旗舰论文（目标期刊：*Physical Review Fluids* / *Journal of Fluid Mechanics*）从第一性原理建模、程序基座修复、边界奇点锁定、低马赫变密度基准裁决到六通道伴随敏感度与有限圆盘可实现性的**完整公式推导与论文级图表（Figures 1–8）**。所有展示曲线均直接由已验证的谱配置收敛数据（`L001`–`L092`）生成；文中严格区分**自洽物理端元模型**与**项切换/同伦诊断切片**，且所有关于相似性算子零模与特征值的陈述均限定于轴对称稳态相似性子空间，不等同于完整三维（Type-I/II）流体力学稳定性。

---

## 目录与全局逻辑导图

1. **第 1 章：核心科学问题与三层物理裁决全景**
2. **第 2 章：第一性原理父方程、Lingwood BEK 相似性归约与四级闭合严格推导**（配 **Figure 1**）
3. **第 3 章：有理 Chebyshev 谱离散、精确增广 Fold–Cusp 算子与全局相图**（配 **Figure 2, Figure 3**）
4. **第 4 章：抽吸关断极限（$\epsilon \to 0^+$）的外层慢流形 DAE 与凹凸性翻转定理**（配 **Figure 4**）
5. **第 5 章：奇异 `Fold–Tail` 汇合点的匹配渐近展开、$\Lambda$ 跨尺度律与分级零模**（配 **Figure 5**）
6. **第 6 章：六通道伴随结构敏感度理论、$\mathcal{O}(\epsilon^4)$ 退化与全局同伦机理**（配 **Figure 6, Figure 7**）
7. **第 7 章：非相似径向响应、径向热扩散提升与有限圆盘物理可实现性**（配 **Figure 8**）
8. **第 8 章：*Physical Review Fluids* 论文架构蓝图、公式–图表映射与复现索引**

```mermaid
flowchart TD
    P0["柱坐标零马赫数变密度父方程组 (Mr -> 0, dp/dr = rho_inf * Omega_F^2 * r)"]
    P0 --> LM["自洽低马赫变密度端元 (BEKLowMach.jl: chi = 1/T, div(rho u) = 0, mu = kappa = T^sigma)"]
    P0 --> CB["规范加速度一致 Boussinesq (BEKConsistent.jl: chi = 1 - gamma(T-1), 全惯性耦合, div u = 0)"]
    CB --> TB["传统离心 Boussinesq (BEKThermal.jl: 仅保留转盘系离心浮力, 丢弃科氏与相对曲率耦合)"]
    CB -.->|"项切换同伦诊断 eta in [0,1]"| HM["六通道盘系同伦与伴随敏感度 (BEKHomotopy.jl)"]

    TB --> R1["小温差区伪奇点: Ro in [-1, -0.99373] 出现伪鞍结 (Tw = 1.048) 与余维二 Cusp"]
    CB --> R2["大温差线性状态律奇点: Ro in [-0.71415, -0.47037] 出现 Fold-Tail 带与 Lambda 跨尺度层"]
    LM --> R3["真实气体普适物理边界: 全域无 Fold, 唯一受限于离心-压差中和律 Tw/T_inf = (Omega_D/Omega_F)^2"]
```

---

## 第 1 章：核心科学问题与三层物理裁决全景

### 1.1 研究动机：旋转热边界层中的“Boussinesq 存在性悖论”

Bödewadt–Ekman–von Kármán（BEK）旋转边界层家族描述以角速度 $\Omega_D$ 旋转的无限大受热平盘与上方以刚体角速度 $\Omega_F$ 旋转的流体之间的三维黏性–热耦合流动，是叶轮机械盘腔换热、地球物理流体与天体吸积盘的经典原型问题。

在旋转热对流文献中，最常见的“传统离心 Boussinesq 闭合”（Traditional Centrifugal Boussinesq）将常密度假设应用于连续性方程以及对流、流线曲率和科氏惯性项，仅在转盘参考系的表观离心力项 $-\rho \Omega_D^2 r$ 中保留密度随温度的线性变化 $\rho(T) = \rho_\infty [1 - \beta(T^* - T_\infty^*)]$。然而，这一看似标准的近似在纯旋转圆盘（von Kármán 流，$\Omega_F = 0,\ \mathrm{Ro} = -1$）中引发了一个尖锐的存在性反常：

- 仅需极微小的壁面温升 $\beta \Delta T^* \approx 0.04802$（对室温空气仅约 $14\,\mathrm{K}$，完全处于传统认为 Boussinesq 近似精确成立的 $|\beta\Delta T^*| \ll 1$ 区间内！），传统方程的稳态相似性分支就会撞上一个**鞍结分岔（saddle-node / fold bifurcation）**并失去等温相连解；
- 反之，若依据等效原理（Blackburn & Lopez 2002; Lopez, Marques & Avila 2013）在所有物质加速度（局部对流、流线曲率、科氏与离心）前一致保留密度扰动因子 $\chi(T) = \rho/\rho_\infty$，则 $\mathrm{Ro} = -1$ 处的鞍结彻底消失，但在中度差动旋转区间 $\mathrm{Ro} \in [-0.714146, -0.470367]$、大温差 $T_w \in [1.661587, 2.000000]$ 处却涌现出一个全新的**奇异鞍结–热尾（`fold–tail`）分岔带**。

这就向流体力学基础理论提出了三个必须回答的定量问题：
1. **小温差区的传统鞍结究竟是真实流动窒息，还是漏掉科氏/曲率密度耦合制造的数学伪影？**
2. **一致 Boussinesq 模型在 $\mathrm{Ro} \in [-0.714, -0.470]$ 涌现的 `fold–tail` 奇点究竟具有怎样的多尺度渐近结构？它在真实变密度低马赫气体（$\chi = 1/T$）中是否真实存在？**
3. **跨越所有模型闭合与物性幂律，受热旋转边界层真正鲁棒存留的稳态存在性物理极限是什么？在有限半径圆盘上需要多大的圆盘尺寸才能观测到该极限？**

### 1.2 三层物理裁决总表

通过构建统一谱网格上的四级精确求解器与外层微分–代数方程（DAE）理论，本研究给出了完全闭环的三层裁决：

| 物理温差与参数区 | 代表模型与现象 | 精确临界坐标（谱收敛值） | 最终物理定性与核心机制 |
|---|---|---|---|
| **第一层：小温差 Boussinesq 区**（$\Delta T \ll 1$） | 传统离心 Boussinesq（`BEKThermal`） | $\mathrm{Ro}=-1$: $T_{w,c1}=1.04802173$，$T_{w,c2}=1.03014466$；尖点 $(\mathrm{Ro}_{\mathrm{cusp}}, T_{w,\mathrm{cusp}}) = (-0.99372920, 1.05458617)$ | **纯惯性闭合伪影**。漏掉径向科氏与相对曲率密度耦合（占总敏感度 $95.2\%$）产生 $\mathcal{O}(\Delta T)$ 一阶误差，将抽吸斜率 $\mathrm{d}H_\infty/\mathrm{d}T_w$ 符号颠倒。 |
| **第二层：$\mathcal{O}(1)$ 温差线性状态律区** | 规范加速度一致 Boussinesq（`BEKConsistent`） | 左端越过 $\chi_w=0$ ($T_w=2$) 于 $\mathrm{Ro}=-0.71414615$；右端切触 `fold–tail` 奇点 $(\mathrm{Ro}_t, T_{w,t}) = (-0.47036742, 1.66158742)$ | **线性状态律 PDE 的精确组织奇点，但相对理想气体属于状态方程线性化伪影**。凹函数慢流形 $\theta = 2 - \omega^2/q^2$（$\theta_{gg}/\theta_g = -3r/q$）使外层入口轴向速度 $h_0(\mathrm{Ro})$ 在 $\mathrm{Ro}_t$ 换号变正，迫使分支越界折返。 |
| **第三层：任意温差真实低马赫气体**（$\mathrm{Ma}_r \to 0$） | 自洽变密度低马赫气体（`BEKLowMach`，任意 $\mu=\kappa=T^\sigma$） | 全区间 $-1 \le \mathrm{Ro} < 0$ **零鞍结（0 folds）**；存在上限 $T_{w,\mathrm{tail}}^{\mathrm{LM}}(\mathrm{Ro}) = (s/\omega)^2 = (\Omega_D/\Omega_F)^2$ | **真实普适物理存在边界：离心–环境压差中和热尾去局域化**。凸慢流形 $\theta = q^2/\omega^2$（$\theta_{gg}/\theta_g = +r/q$）保证 $\forall \mathrm{Ro}\in(-1,0),\, h_0(\mathrm{Ro}) < -1 < 0$；当 $\rho_w \Omega_D^2 = \rho_\infty \Omega_F^2$ 时离心泵送关断（$M_\infty \to 0^-$），热层向无穷远发散。 |

---

## 第 2 章：第一性原理父方程、Lingwood BEK 相似性归约与四级闭合严格推导

### 2.1 柱坐标零马赫数（$\mathrm{Ma}_r \to 0$）变密度父方程组

考虑柱坐标 $(r, \phi, z)$ 下半无限流体域 $z \ge 0$。平盘位于 $z = 0$，以恒定有量纲角速度 $\Omega_D$ 旋转并维持均匀壁温 $T_w^*$；无穷远处（$z \to \infty$）环境流体维持恒定温度 $T_\infty^*$、密度 $\rho_\infty^*$、动力黏度 $\mu_\infty^*$、热导率 $k_\infty^*$，并以刚体角速度 $\Omega_F$ 绕同一对称轴旋转。

在**零马赫数边界层极限**（旋转马赫数 $\mathrm{Ma}_r = r|\Omega_F - \Omega_D|/a_\infty \to 0$，且边界层厚度 $\ell \ll r$、忽略黏性耗散与轴向重力自然对流）下，热力学压强分解为背景静压与动压扰动 $p^*(r,z) = P_0^* + p_{\mathrm{dyn}}^*(r,z)$，状态方程简化为等压理想气体定律：

$$
\chi(T) \equiv \frac{\rho^*}{\rho_\infty^*} = \frac{T_\infty^*}{T^*}, \qquad T \equiv \frac{T^*}{T_\infty^*}.
$$

在定常轴对称条件下（$\partial_t = \partial_\phi = 0$），质量、径向动量、方位动量、轴向动量与能量守恒方程写为：

$$
\frac{1}{r}\frac{\partial (\rho^* r u_r^*)}{\partial r} + \frac{\partial (\rho^* u_z^*)}{\partial z} = 0,
$$

$$
\rho^* \left( u_r^* \frac{\partial u_r^*}{\partial r} + u_z^* \frac{\partial u_r^*}{\partial z} - \frac{u_\phi^{*2}}{r} \right) = -\frac{\partial p_{\mathrm{dyn}}^*}{\partial r} + \frac{\partial}{\partial z}\left( \mu^*(T^*) \frac{\partial u_r^*}{\partial z} \right),
$$

$$
\rho^* \left( u_r^* \frac{\partial u_\phi^*}{\partial r} + \frac{u_r^* u_\phi^*}{r} + u_z^* \frac{\partial u_\phi^*}{\partial z} \right) = \frac{\partial}{\partial z}\left( \mu^*(T^*) \frac{\partial u_\phi^*}{\partial z} \right),
$$

$$
\frac{\partial p_{\mathrm{dyn}}^*}{\partial z} = \mathcal{O}(\ell \Omega^2 \rho_\infty^*), \qquad c_p^* \rho^* \left( u_r^* \frac{\partial T^*}{\partial r} + u_z^* \frac{\partial T^*}{\partial z} \right) = \frac{\partial}{\partial z}\left( k^*(T^*) \frac{\partial T^*}{\partial z} \right).
$$

> [!WARNING]
> **远场径向压力梯度的关键定标（为什么不能把局部 $\rho^*$ 乘在压力梯度项上）**：
> 在无穷远处 $z \to \infty$，流体处于等温刚体旋转状态：$T^* \to T_\infty^*$，$\rho^* \to \rho_\infty^*$，$u_r^* \to 0$，$u_\phi^* \to r \Omega_F$。代入径向动量方程得远场径向压力平衡：
> $$\frac{\partial p_{\mathrm{dyn}}^*}{\partial r}\bigg|_{z\to\infty} = \rho_\infty^* \Omega_F^2 r.$$
> 由边界层轴向动量方程知 $\partial_z p_{\mathrm{dyn}}^* = \mathcal{O}(\ell/r)\,\partial_r p_{\mathrm{dyn}}^*$，故整个边界层内部沿法向继承远场径向压差 $\partial_r p_{\mathrm{dyn}}^*(r,z) = \rho_\infty^* \Omega_F^2 r$。注意这里的系数是**远场环境密度 $\rho_\infty^*$**，绝不是局部密度 $\rho^*(T^*)$！此前旧可压缩基流残差（[CompressibleBEKBaseflowResiduals.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/CompressibleBEKBaseflowResiduals.jl)）将局部 $\rho$ 乘在了整个 $(q^2 - \omega^2)/\mathrm{Ro}$ 上，这仅在 $\mathrm{Ro}=-1$（$\omega=0 \iff \Omega_F=0$）时偶然精确，对一切 $\mathrm{Ro} \ne -1$ 均漏掉了压差项的常系数定标。新建模块 [BEKLowMach.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKLowMach.jl) 已严格修复此项。

### 2.2 Lingwood 差动旋转相似性变换与校正能量方程推导

采用 Lingwood (1997) 统一旋转标度 $\Omega^*$、差动 Rossby 数 $\mathrm{Ro}$ 与科氏参数 $\mathrm{Co}$：

$$
\Delta \Omega = \Omega_F - \Omega_D, \qquad \mathrm{Ro} = \frac{\Delta \Omega}{\Omega^*}, \qquad \Omega^* = \frac{\Omega_D}{s(\mathrm{Ro})} = \frac{\Omega_F}{\omega(\mathrm{Ro})},
$$

其中无量纲盘转速 $s(\mathrm{Ro})$ 与无量纲远场流体转速 $\omega(\mathrm{Ro})$ 定义为：

$$
\mathrm{Co} = 2 - \mathrm{Ro} - \mathrm{Ro}^2 = (2 + \mathrm{Ro})(1 - \mathrm{Ro}), \qquad s(\mathrm{Ro}) = \frac{\mathrm{Co}}{2} = \frac{2 - \mathrm{Ro} - \mathrm{Ro}^2}{2}, \qquad \omega(\mathrm{Ro}) = s(\mathrm{Ro}) + \mathrm{Ro} = \frac{2 + \mathrm{Ro} - \mathrm{Ro}^2}{2}.
$$

容易核验三大经典极限：
1. **von Kármán 流（$\mathrm{Ro} = -1$）**：$\mathrm{Co} = 2,\ s = 1,\ \omega = 0 \implies \Omega_D = \Omega^*,\ \Omega_F = 0$（静止流体下方的旋转圆盘）；
2. **Ekman 极限（$\mathrm{Ro} \to 0$）**：$\mathrm{Co} \to 2,\ s \to 1,\ \omega \to 1 \implies \Omega_D \simeq \Omega_F$（微差动协同旋转）；
3. **Bödewadt 流（$\mathrm{Ro} = +1$）**：$\mathrm{Co} = 0,\ s = 0,\ \omega = 1 \implies \Omega_D = 0,\ \Omega_F = \Omega^*$（静止平盘上方的刚体旋转流体）。

引入参考黏性长度 $\ell = \sqrt{\nu_\infty^* / \Omega^*}$（$\nu_\infty^* = \mu_\infty^* / \rho_\infty^*$）、法向相似坐标 $\eta = z / \ell$ 以及 von Kármán 相似性速度与温度设解（$\mathrm{Ro} \ne 0$）：

$$
u_r^*(r,z) = -r \Omega^* \mathrm{Ro}\, F(\eta), \qquad u_\phi^*(r,z) = r \Omega^* \bigl[s(\mathrm{Ro}) + \mathrm{Ro}\, G(\eta)\bigr] \equiv r \Omega^* q(\eta), \qquad u_z^*(z) = -\ell \Omega^* \mathrm{Ro}\, H(\eta), \qquad T^*(z) = T_\infty^* T(\eta).
$$

**逐步代入四条守恒律**：

1. **连续性方程**：定义无量纲轴向质量通量函数 $M(\eta) \equiv \chi(T(\eta)) H(\eta)$（在无穷远处因 $\chi(T(\infty)) = \chi(1) = 1$，恒有 $M_\infty \equiv M(\infty) = H(\infty) = H_\infty$）。将 $u_r^*, u_z^*$ 代入柱坐标连续性方程：
   $$\frac{1}{r}\frac{\partial}{\partial r}\bigl[\rho_\infty^* \chi (-r^2 \Omega^* \mathrm{Ro}\, F)\bigr] + \frac{1}{\ell}\frac{\mathrm{d}}{\mathrm{d}\eta}\bigl[\rho_\infty^* \chi (-\ell \Omega^* \mathrm{Ro}\, H)\bigr] = -\rho_\infty^* \Omega^* \mathrm{Ro} \left( 2\chi F + M' \right) = 0 \implies M' + 2\chi(T) F = 0.$$

2. **径向动量方程**：计算各惯性项：
   - $u_r^* \partial_r u_r^* = (-r\Omega^*\mathrm{Ro}F)(-\Omega^*\mathrm{Ro}F) = r\Omega^{*2}\mathrm{Ro}^2 F^2$；
   - $\rho^* u_z^* \partial_z u_r^* = (\rho_\infty^* \chi)(-\ell\Omega^*\mathrm{Ro}H)(-r\Omega^*\mathrm{Ro}F'/\ell) = \rho_\infty^* r\Omega^{*2}\mathrm{Ro}^2 M F'$；
   - $-\rho^* u_\phi^{*2}/r + \partial_r p_{\mathrm{dyn}}^* = -\rho_\infty^* r\Omega^{*2} \bigl[\chi q(\eta)^2 - \omega(\mathrm{Ro})^2\bigr]$；
   - 黏性项：$\partial_z (\mu^* \partial_z u_r^*) = (\mu_\infty^*/\ell^2)(-r\Omega^*\mathrm{Ro})(\mu(T) F')' = -\rho_\infty^* r\Omega^{*2}\mathrm{Ro}\,(\mu(T) F')'$。
   全式同除以 $-\rho_\infty^* r\Omega^{*2}\mathrm{Ro}$，即得精确无量纲径向动量方程：
   $$\bigl(\mu(T) F'\bigr)' + \mathrm{Ro}\bigl(\chi(T) F^2 + M F'\bigr) - \chi(T)\frac{q(\eta)^2}{\mathrm{Ro}} + \frac{\omega(\mathrm{Ro})^2}{\mathrm{Ro}} = 0.$$

3. **方位动量方程**：注意到 $u_r^* \partial_r u_\phi^* + u_r^* u_\phi^*/r = \frac{u_r^*}{r}\partial_r(r u_\phi^*) = (-r\Omega^*\mathrm{Ro}F)(2\Omega^* q) = -2 r\Omega^{*2}\mathrm{Ro}\, F(s + \mathrm{Ro}G) = -r\Omega^{*2}\mathrm{Ro}\,(2\mathrm{Ro}FG + \mathrm{Co}F)$，且 $\rho^* u_z^* \partial_z u_\phi^* = -\rho_\infty^* r\Omega^{*2}\mathrm{Ro}^2 M G'$，黏性项为 $\rho_\infty^* r\Omega^{*2}\mathrm{Ro}\,(\mu(T)G')'$。同除以 $\rho_\infty^* r\Omega^{*2}\mathrm{Ro}$，得：
   $$\bigl(\mu(T) G'\bigr)' + \mathrm{Ro}\bigl(2\chi(T) F G + M G'\bigr) + \chi(T)\,\mathrm{Co}\, F = 0.$$

4. **能量方程（关键符号核正）**：由于 $T = T(\eta)$ 仅依赖 $\eta$，$u_r^* \partial_r T^* \equiv 0$，仅剩轴向热对流与热传导：
   $$c_p^* \rho_\infty^* \chi (-\ell\Omega^*\mathrm{Ro}H)\frac{T_\infty^*}{\ell} T' = \frac{k_\infty^* T_\infty^*}{\ell^2}\bigl(\kappa(T) T'\bigr)' \implies \bigl(\kappa(T) T'\bigr)' + \mathrm{Pr}\,\mathrm{Ro}\, M T' = 0,$$
   其中 $\mathrm{Pr} = c_p^* \mu_\infty^* / k_\infty^* = 0.72$，$\kappa(T) = k^*/k_\infty^*$。注意在 $\mathrm{Ro} = -1$ 时 $\mathrm{Pr}\,\mathrm{Ro}\,M T' = -\mathrm{Pr}\,M T'$，而在一般 $\mathrm{Ro}$ 下**必须保留显式因子 $\mathrm{Ro}$**（对吸引型边界层 $\mathrm{Ro} < 0,\ M_\infty < 0$，远场系数 $\mathrm{Pr}\,\mathrm{Ro}\,M_\infty > 0$，保证 $T(\eta) - 1 \propto \exp(-\mathrm{Pr}\,\mathrm{Ro}\,M_\infty \eta)$ 指数衰减！）。

边界条件统一为：

$$
M(0) = F(0) = G(0) = 0, \quad T(0) = T_w; \qquad F(\infty) = 0, \quad G(\infty) = 1, \quad T(\infty) = 1.
$$

### 2.3 四级模型层级与六通道同伦算子的统一表达

令无量纲物性采用幂律 $\mu(T) = \kappa(T) = T^\sigma$。由上述父方程出发，项目中的所有模型可精确嵌入同一个层级框架：

1. **自洽低马赫变密度层级（[BEKLowMach.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKLowMach.jl)）**：保留完整质量连续性 $M' + 2\chi F = 0$ 与理想气体状态律 $\chi(T) = 1/T$：
   - **`LowMach_ConstProp`（$\sigma = 0$）**：$\mu = \kappa = 1$，纯粹分离变密度惯性/浮力与热膨胀连续性效应；
   - **`LowMach_Chapman`（$\sigma = 1$）及幂律（$\sigma = 0.7$）**：包含真实气体的温度相关黏性与热导率 $\mu = \kappa = T^\sigma$。
2. **项隔离诊断 `Solenoidal_IdealGas`**：设 $\chi(T) = 1/T,\ \sigma = 0$，但将连续性替换为不可压形式 $H' + 2F = 0$（$M \mapsto H$），用于严格剥离**状态方程非线性**与**速度散度热膨胀**两类效应。
3. **规范加速度一致 Boussinesq 模型（[BEKConsistent.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKConsistent.jl)）**：取不可压连续性 $H' + 2F = 0$、常物性 $\sigma = 0$，并将密度因子线性化为 $\chi(T) = 1 - \gamma(T - 1)$（理想气体 Boussinesq 切线对应 $\gamma = \beta^* T_\infty^* = 1$）：
   $$H' + 2F = 0, \quad F'' + \chi(T) A_r + \frac{\omega^2}{\mathrm{Ro}} = 0, \quad G'' + \chi(T) A_\theta = 0, \quad T'' + \mathrm{Pr}\,\mathrm{Ro}\,H T' = 0,$$
   其中全物质加速度为 $A_r = \mathrm{Ro}(F^2 + HF') - q^2/\mathrm{Ro}$，$A_\theta = \mathrm{Ro}(2FG + HG') + \mathrm{Co}F$。
4. **盘系六通道分解与传统离心 Boussinesq 模型（[BEKHomotopy.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKHomotopy.jl) / [BEKThermal.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKThermal.jl)）**：
   令 $\Delta \chi = -\gamma(T - 1)$。将 $q^2 = (s + \mathrm{Ro}G)^2 = s^2 + 2s\mathrm{Ro}G + \mathrm{Ro}^2 G^2$ 代入 $A_r, A_\theta$，在**转盘随体旋转参考系**（转速 $\Omega_D = \Omega^* s$）中，密度扰动耦合 $\Delta\chi A$ 精确分解为六个互不重叠的物理通道 $\boldsymbol{\eta} = (\eta_{\mathrm{cf}}, \eta_{\mathrm{cor},r}, \eta_{\mathrm{curv},r}, \eta_{\mathrm{adv},r}, \eta_{\mathrm{cor},\theta}, \eta_{\mathrm{adv},\theta})$：

$$
\begin{aligned}
R_F &= F'' + \underbrace{\bigl[\mathrm{Ro}(F^2 + HF' - (G^2 - 1)) - \mathrm{Co}(G - 1)\bigr]}_{A_{r,\mathrm{iso}} + \omega^2/\mathrm{Ro}} + \Delta\chi \Bigl[ \eta_{\mathrm{cf}}\Bigl(-\frac{s^2}{\mathrm{Ro}}\Bigr) + \eta_{\mathrm{cor},r}(-\mathrm{Co}G) + \eta_{\mathrm{curv},r}(-\mathrm{Ro}G^2) + \eta_{\mathrm{adv},r}\mathrm{Ro}(F^2 + HF') \Bigr] = 0, \\
R_G &= G'' + \underbrace{\bigl[\mathrm{Ro}(2FG + HG') + \mathrm{Co}F\bigr]}_{A_{\theta,\mathrm{iso}}} + \Delta\chi \Bigl[ \eta_{\mathrm{cor},\theta}(\mathrm{Co}F) + \eta_{\mathrm{adv},\theta}\mathrm{Ro}(2FG + HG') \Bigr] = 0.
\end{aligned}
$$

- 当 $\boldsymbol{\eta} = (1, 1, 1, 1, 1, 1)$ 时，逐项恢复**规范加速度一致 Boussinesq 模型**；
- 当 $\boldsymbol{\eta} = (1, 1, 1, 0, 0, 0)$ 时，前三项之和 $-s^2/\mathrm{Ro} - 2sG - \mathrm{Ro}G^2 = -q^2/\mathrm{Ro}$，对应**实验室系总离心力诊断模型**；
- 当 $\boldsymbol{\eta} = (1, 0, 0, 0, 0, 0)$（且 $\gamma = 1$）时，$\Delta\chi (-s^2/\mathrm{Ro}) = +\frac{\mathrm{Co}^2}{4\mathrm{Ro}}(T - 1)$，逐位精确恢复**传统离心 Boussinesq 模型**！

### 2.4 `Ro = -1` Chapman–Dorodnitsyn–Howarth 精确不变性与小温差渐近验证

**定理 2.1（`Ro = -1` 任意高温无鞍结精确不变性）**：在 `LowMach_Chapman` 模型（$\chi = 1/T,\ \mu = \kappa = T$）中，引入质量加权 Dorodnitsyn–Howarth 坐标变换

$$
y(\eta) = \int_0^\eta \chi(T(\tilde{\eta}))\,\mathrm{d}\tilde{\eta} = \int_0^\eta \frac{\mathrm{d}\tilde{\eta}}{T(\tilde{\eta})}, \qquad \frac{\mathrm{d}}{\mathrm{d}\eta} = \frac{1}{T}\frac{\mathrm{d}}{\mathrm{d}y}.
$$

则对任意函数 $\Phi(\eta)$，扩散算子恒等地化为 $\bigl(T \Phi_\eta\bigr)_\eta = \Phi_{yy}/T$。将其代入低马赫方程组并同乘以 $T$，方程组精确变为：

$$
M_y + 2F = 0, \qquad F_{yy} + \mathrm{Ro}(F^2 + M F_y) - \frac{q^2}{\mathrm{Ro}} + T\frac{\omega(\mathrm{Ro})^2}{\mathrm{Ro}} = 0, \qquad G_{yy} + \mathrm{Ro}(2FG + M G_y) + \mathrm{Co}F = 0, \qquad T_{yy} + \mathrm{Pr}\,\mathrm{Ro}\,M T_y = 0.
$$

当 $\mathrm{Ro} = -1$（von Kármán 流）时，远场转速 $\omega(-1) = 0$，径向动量方程中**唯一显含温度 $T$ 的耦合项 $+T\omega^2/\mathrm{Ro}$ 恒等消失**！此时 $(M(y), F(y), G(y))$ 完全退耦为等温 von Kármán 边值问题，导致对**任意壁温 $0 < T_w < \infty$**：
1. 远场轴向抽吸质量通量严格保持等温常数 $M_\infty(T_w) \equiv M_{\infty,\mathrm{iso}} = -0.884474110212$，绝不可能出现任何鞍结分岔；
2. 无量纲壁面切应力 $\tau_{r,w} = \mu(T_w) F'(0) = F_y(0) = 0.510232618867$ 与 $\tau_{\phi,w} = \mu(T_w) G'(0) = G_y(0) = 0.615922014399$ 对 $T_w$ 严格不变；
3. 温度由线性对流–扩散方程 $T_{yy} - \mathrm{Pr}\,M(y) T_y = 0$ 唯一决定，无量纲壁面热流 $q_w = -\kappa(T_w) T'(0) = -T_y(0) = 0.32857340225\,(T_w - 1)$ 严格正比于 $T_w - 1$。

![Figure 1: Ro = -1 von Karman hierarchy and small-dT asymptotic scaling](figures_20261124/fig1_von_karman_hierarchy_and_small_dT.png)

**Figure 1 深度解读**：
- **图 1(a)** 在物理 $\eta$ 谱网格（$N = 160$）上直接对比了 $\mathrm{Ro} = -1,\ T_w \in [1, 3]$ 的六条分支：传统离心 Boussinesq（红线及插图放大）在 $T_{w,c1} = 1.04802$ 处过早折返形成伪 S 形曲线；而规范一致 Boussinesq（蓝线）、`LowMach_ConstProp`（绿线）、幂律 $\sigma=0.7$（紫点划线）与 `LowMach_Chapman`（橙色虚线，数值偏差 $|M_\infty(T_w) - M_\infty(1)| \le 2.14\times 10^{-10}$）全部平滑延伸无任何折返。
- **图 1(b)** 给出了小温差 $\Delta T = T_w - 1 \in \{0.005, 0.01, 0.02, 0.04\}$ 下的双对数渐近误差标度（`Gate LM3`）：
  1. 固定不可压运动学（$\nabla\cdot\mathbf{u}=0$）时，一致 Boussinesq 相对理想气体状态律 `Solenoidal_IdealGas` 的误差严格呈**二阶 $\mathcal{O}(\Delta T^2)$**（蓝线斜率为 $2$，$\Delta T = 0.005$ 时仅 $1.22\times 10^{-7}$），证明一致 Boussinesq 是不可压动量方程的精确一阶切算子；
  2. 传统模型相对一致模型的误差呈**一阶 $\mathcal{O}(\Delta T^1)$**（红线斜率为 $1$，$\mathrm{Ro}=-1$ 处把 $\mathrm{d}H_\infty/\mathrm{d}T_w$ 从 $-0.0713$ 错翻为 $+3.31$）；
  3. 理想气体中（$\gamma = \beta^* T_\infty^* = 1$），完整连续性 $M' = -2\chi F$ 相对 $H' = -2F$ 贡献一个正比于 $\int_0^\infty (1-\chi)F\,\mathrm{d}\eta = \mathcal{O}(\Delta T^1)$ 的热膨胀抽吸修正（绿线）。

---

## 第 3 章：有理 Chebyshev 谱离散、精确增广 Fold–Cusp 算子与全局相图

### 3.1 Pier 三次–有理半无限映射与 $\mathcal{O}(N^{-2})$ 热尾分辨率判据

为彻底消除人工有限截断域 $L_{\max}$ 对慢衰减模态与第二鞍结的伪污染，所有求解器（[BEKIsothermal.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKIsothermal.jl)）统一采用定义在 Gauss–Lobatto 节点 $x_j = \cos(\pi j / N)\ (j = 0, \dots, N)$ 上的 Pier 三次–有理映射（默认参数 $(a, b, c) = (2.0, 0.6, 0.5)$）：

$$
\xi = -x \in [-1, 1], \qquad q_{\mathrm{map}}(\xi) = b\,\xi + (1 - b)\bigl[\xi^3 + c(1 - \xi^2)\bigr], \qquad \eta(x) = a\,\frac{1 + q_{\mathrm{map}}(\xi)}{1 - q_{\mathrm{map}}(\xi)},
$$

其中 $x_0 = +1\ (\xi = -1, q_{\mathrm{map}} = -1)$ 精确对应盘面 $\eta = 0$，而 $x_N = -1\ (\xi = +1, q_{\mathrm{map}} = +1)$ 精确映射至物理无穷远 $\eta = +\infty$。物理一阶与二阶导数算子由链式法则精确构造为：

$$
D_\eta = -\mathrm{diag}\!\left(\frac{(1 - q_{\mathrm{map}})^2}{2a\,q_{\mathrm{map}}'(\xi)}\right) D_x, \qquad D_\eta^2 = (D_\eta)^2.
$$

在无穷远节点 $j = N$ 处施加 $F_N = 0,\ G_N = 1,\ T_N = 1$；对满足 $M'(\eta) = -2\chi F \to 0$ 的质量通量函数施加计算空间零斜率条件 $\sum_{k=0}^N (D_x)_{N,k} M_k = 0$，从而无截断地内生决定远场抽吸 $M_\infty = M_N$。

> [!TIP]
> **为什么接近热尾极限时谱收敛阶从指数级退化为代数 $\mathcal{O}(N^{-2})$？**
> 在无穷远端点附近令 $\delta = 1 - \xi = 1 + x \to 0^+$，由 $1 - q_{\mathrm{map}}(\xi) \simeq \alpha_1 \delta$（其中 $\alpha_1 = b + (1 - b)(3 - 2c) = 1.4 > 0$）可知物理坐标呈一阶极点发散 $\eta \simeq \frac{2a}{\alpha_1 \delta}$。对于远场指数衰减的热尾 $T(\eta) - 1 \sim \exp(-\eta / L_T)$（热衰减尺度 $L_T = (\mathrm{Pr}|\mathrm{Ro}||M_\infty|)^{-1} = (\mathrm{Pr}|\mathrm{Ro}|\epsilon)^{-1}$），变换回计算坐标后成为 $\exp\!\bigl(-\frac{2a}{\alpha_1 L_T \delta}\bigr)$。当 $L_T \gg 1$ 时，指数衰减发生于 $\delta \sim (L_T)^{-1}$ 的端点窄层内，而 Gauss–Lobatto 节点在端点处的最密网格间距恰为 $\Delta x_N = 1 - \cos(\pi/N) \simeq \frac{\pi^2}{2 N^2} = \mathcal{O}(N^{-2})$！有效分辨准则因此由比值 $L_T / N^2 \ll 1$ 控制，导致鞍结参数离散误差严格呈现 $\mathcal{O}(N^{-2})$ 代数收敛阶（`L025`, `L038`），要求 $N \gtrsim 15\sqrt{L_T}$。

### 3.2 精确解析增广鞍结（Fold）系统与基座缺陷修复

设离散四场状态向量为 $\mathbf{u} = [\mathbf{H}; \mathbf{F}; \mathbf{G}; \mathbf{T}] \in \mathbb{R}^{4n}$（$n = N + 1$，$m = 4n$）。为在不依赖数值微商的前提下将鞍结点锁定至机器精度，构造对称的行均衡增广鞍结方程组（分别实现于 `BEKThermal`、`BEKConsistent` 与 `BEKHomotopy`）：

1. **固定 $\mathrm{Ro}$ 的单参数增广系统**（未知量 $\mathbf{z} = [\mathbf{u}; T_w; \mathbf{v}] \in \mathbb{R}^{2m+1}$）：
   $$\mathcal{F}_{\mathrm{fold}}(\mathbf{u}, T_w, \mathbf{v}) = \begin{bmatrix} \mathbf{R}(\mathbf{u}, T_w; \mathrm{Ro}) \\ \mathbf{W}_{\mathrm{null}} \mathbf{J}(\mathbf{u}, T_w; \mathrm{Ro}) \mathbf{v} \\ \mathbf{v}_{\mathrm{ref}}^{\mathsf{T}} \mathbf{v} - 1 \end{bmatrix} = \mathbf{0}, \qquad \mathrm{D}\mathcal{F}_{\mathrm{fold}} = \begin{bmatrix} \mathbf{J} & \partial_{T_w}\mathbf{R} & \mathbf{0} \\ \mathbf{W}_{\mathrm{null}}\mathbf{K}(\mathbf{u})[\mathbf{v}] & \mathbf{0} & \mathbf{W}_{\mathrm{null}}\mathbf{J} \\ \mathbf{0}^{\mathsf{T}} & 0 & \mathbf{v}_{\mathrm{ref}}^{\mathsf{T}} \end{bmatrix}.$$
   其中 $\mathbf{K}(\mathbf{u})[\mathbf{v}] \equiv \partial_{\mathbf{u}}\bigl(\mathbf{J}(\mathbf{u})\mathbf{v}\bigr) \in \mathbb{R}^{m\times m}$ 为精确解析方向 Hessian（由于 $\partial_{T_w}\mathbf{R} = -\mathbf{e}_{3n+1}$ 为常向量，$\partial_{T_w}(\mathbf{J}\mathbf{v}) \equiv \mathbf{0}$！），$\mathbf{W}_{\mathrm{null}} = \mathrm{diag}(\|\mathbf{J}_{i,:}\|_2^{-1})$ 为固定初值行均衡权矩阵，用于消除谱二阶导数算子 $\|D_\eta^2\|_\infty \sim \mathcal{O}(N^4)$ 与代数边界行 $\mathcal{O}(1)$ 之间的条件数落差。
2. **固定 $H_\infty = h_*$ 的双参数增广系统**（未知量 $[\mathbf{u}; T_w; \mathbf{v}; \mathrm{Ro}] \in \mathbb{R}^{2m+2}$）：
   附加远场抽吸约束 $u_n - h_* = 0$ 并释放 $\mathrm{Ro}$，其增广雅可比额外包含精确解析列 $\partial_{\mathrm{Ro}}\mathbf{R}$ 与 $\partial_{\mathrm{Ro}}(\mathbf{J}\mathbf{v})$。该参数化的关键优势在于：**沿连接第一与第二鞍结的闭合曲线，$H_\infty$ 单调变化，故牛顿迭代可毫无奇异地直接穿过余维二尖点（cusp，$\mathrm{d}\mathrm{Ro}/\mathrm{d}H_\infty = 0 \iff c_2 = 0$）**！

> [!NOTE]
> **基座审计修复的两处关键隐患（`L088`–`L089`）**：
> 1. 修复前，`BEKIsothermal.jl`、`BEKThermal.jl` 与 `BEKTraditionalForcing.jl` 的方位动量块 `J[rG, rG]` 漏写了线性对角项 `+ 2 Ro * Diagonal(F)`，导致传统模型在真实鞍结点处的奇异值比停留在 $\sim 10^{-7}$；补齐后行均衡奇异值比直接降至机器精度 **`7.90e-17`–`4.44e-16`**。
> 2. 精确 $\mathrm{Ro} = -1$ 时 $\mathrm{Co} + 2\mathrm{Ro} = 0$，远端节点 $N-1$ 处存在一个振幅 $\mathcal{O}(N^{-4}) \sim 10^{-8}$ 的孤立数值伪奇异模；通过内点能量判据过滤后，增广鞍结求解器在全参数域一步锁定物理模态。

![Figure 2: Global phase diagrams in Boussinesq vs Low-Mach](figures_20261124/fig2_global_phase_diagrams_boussinesq_vs_lowmach.png)

![Figure 3: Representative branch unfoldings across models](figures_20261124/fig3_representative_branches_and_cusp_unfolding.png)

**Figure 2 与 Figure 3 深度解读（完整相图与分支演化）**：
- **传统模型的近 `Ro = -1` 尖点湮灭（图 2(a) 红线及左下插图，图 3(a)）**：在校正能量方程下，连接 $\mathrm{Ro}=-1$ 第一鞍结（$T_w = 1.04802173,\ c_2 > 0$）与第二鞍结（$T_w = 1.03014466,\ c_2 < 0$）的双鞍结环在余维二物理尖点
  $$\mathrm{Ro}_{\mathrm{cusp}} = -0.99372920389, \qquad T_{w,\mathrm{cusp}} = 1.05458616912, \qquad H_{\infty,\mathrm{cusp}} = -0.446136827$$
  处精确汇合并湮灭（跨 $N=120, 160, 200$ 误差 $\le 6\times 10^{-12}$）。越过尖点后（如图 3(a) 的 $\mathrm{Ro} = -0.99$ 橙线），分支仅保留一个正斜率拐点平台，随后单调递增趋向解析热尾线 $T_{\mathrm{tail}}^{\mathrm{Bouss}}(\mathrm{Ro}) = 2 - (\omega/s)^2$。
- **一致模型的有界多解楔形区与左边界真相（图 2(a) 蓝线阴影，图 3(b)）**：一致模型在 $\mathrm{Ro} = -1$ 无折返（图 3(b) 黑线）；其非退化鞍结轨迹向右切触奇异汇合点 $(\mathrm{Ro}_t, T_{w,t}) = (-0.4703674165, 1.6615874197)$，向左并非发生拓扑消失，而是在 $\mathrm{Ro} = -0.70819253$ 越过旧脚本人工上限 $1.99$，并在 **$\mathrm{Ro} = -0.714146152,\ H_\infty = -0.51858010$** 越过线性密度律的零壁面密度物理边界 $T_w = 2.0$（$\chi_w = 0$）。
- **低马赫变密度气体的无鞍结普适相图（图 2(b)，图 3(c)）**：当恢复理想气体状态律 $\chi = 1/T$ 后，跨 $N = 160, 240$ 的全部 60 组负 $\mathrm{Ro}$ 受热算例**彻底不存在任何鞍结（`0 folds`）**！图 3(c) 显示无论常物性（$\sigma = 0$ 实线）还是 Chapman 变物性（$\sigma = 1$ 虚线），归一化温升 $(T_w - 1)/(T_{w,\mathrm{tail}}^{\mathrm{LM}} - 1)$ 随 $M_\infty \to 0^-$ 均严格单调地从 $0$ 升至 $1$，外推极限（图 2(b) 圆点/三角）精确落在普适曲线 $(s/\omega)^2 = (\Omega_D/\Omega_F)^2$ 上（相对误差 $1.1\times 10^{-6}\text{–}3.4\times 10^{-4}$）。

---

## 第 4 章：抽吸关断极限（$\epsilon \to 0^+$）的外层慢流形 DAE 与凹凸性翻转定理

本章给出整篇论文最核心的解析物理理论：严格推导轴向抽吸关断极限 $\epsilon \equiv -M_\infty \to 0^+$（$-1 < \mathrm{Ro} < 0$）下的外层微分–代数慢流形（Outer DAE），并从数学上证明为什么线性状态律产生 `fold–tail` 折返，而理想气体状态律严格禁止折返。

### 4.1 慢外层尺度变换与离心–环境压差中和定律

当远场向心抽吸微弱（$\epsilon = -M_\infty \to 0^+$，对应热衰减长度 $L_T \sim \epsilon^{-1} \to \infty$）时，引入慢法向坐标与分级场展开：

$$
Y = \epsilon \eta, \qquad M(\eta) = \epsilon \tilde{h}(Y), \qquad F(\eta) = \epsilon^2 f(Y), \qquad G(\eta) = g(Y), \qquad T(\eta) = \theta(Y).
$$

将其代入第 2.2 节的完整低马赫方程组（$\mu = \kappa = \theta^\sigma$，$r \equiv \mathrm{Ro} < 0$）：

1. **连续性**：$\epsilon^2 \tilde{h}_Y + 2\epsilon^2 \chi(\theta) f = 0 \implies \tilde{h}_Y + 2\chi(\theta) f = 0$；
2. **径向动量**：$\epsilon^4 (\theta^\sigma f_Y)_Y + \epsilon^4 r(\chi f^2 + \tilde{h} f_Y) - \chi(\theta)\frac{q(g)^2}{r} + \frac{\omega^2}{r} = 0$。令 $\epsilon \to 0^+$，黏性与子午惯性项整体退化至 $\mathcal{O}(\epsilon^4)$，领头阶退化为**代数慢流形约束**：
   $$\chi\bigl(\theta(Y)\bigr)\,q\bigl(g(Y)\bigr)^2 = \omega^2, \qquad q(g) = s + r g;$$
3. **方位动量与能量**（同除以 $\epsilon^2$）：
   $$\bigl(\theta^\sigma g_Y\bigr)_Y + r\bigl(2\chi f g + \tilde{h} g_Y\bigr) + \chi\,\mathrm{Co}\,f = 0, \qquad \bigl(\theta^\sigma \theta_Y\bigr)_Y + \mathrm{Pr}\,r\,\tilde{h}\,\theta_Y = 0.$$

注意到 $\tilde{h}_Y = -2\chi f \implies 2\chi r f g + \chi\,\mathrm{Co}\,f = (2\chi f)(s + r g) = -\tilde{h}_Y q(g)$！再引入吸收变物性幂律的规范慢坐标 $\mathrm{d}\zeta = \theta(Y)^{-\sigma}\mathrm{d}Y$（即 $\partial_Y = \theta^{-\sigma}\partial_\zeta$），则对**任意输运幂指数 $\sigma \in \mathbb{R}$**，外层系统中的 $\theta^\sigma$ 完全消去，化为**与 $\sigma$ 严格无关的普适外层 DAE**：

$$
\chi(\theta)\,q(g)^2 = \omega^2, \qquad g_{\zeta\zeta} + r\,\tilde{h}\,g_\zeta - q(g)\,\tilde{h}_\zeta = 0, \qquad \theta_{\zeta\zeta} + \mathrm{Pr}\,r\,\tilde{h}\,\theta_\zeta = 0,
$$

边界条件为入口无滑移 $g(0) = 0$，以及远场渐近条件 $g(\infty) = 1,\ \tilde{h}(\infty) = -1$。

**物理推论（壁面离心–环境压差中和律）**：在慢流形入口 $\zeta \to 0^+$ 处，$g(0) = 0 \implies q(0) = s(\mathrm{Ro})$，代数约束直接锁死壁面热尾极限温度 $\theta(0) = T_{w,\mathrm{tail}}(\mathrm{Ro})$：

$$
\chi\bigl(T_{w,\mathrm{tail}}\bigr)\,s(\mathrm{Ro})^2 = \omega(\mathrm{Ro})^2 \quad \Longleftrightarrow \quad \rho_w^* \Omega_D^2 r = \rho_\infty^* \Omega_F^2 r.
$$

用物理语言表述：**当 $-1 < \mathrm{Ro} < 0$（转盘快于远场流体，$\Omega_D > \Omega_F > 0$）时，加热盘面使近壁气体密度 $\rho_w^*$ 下降；一旦壁温升至使近壁离心力 $\rho_w^* \Omega_D^2 r$ 恰好降至与远场环境向心气压梯度 $\rho_\infty^* \Omega_F^2 r$ 相等时，驱动 Ekman/von Kármán 边界层的径向离心泵送在壁面彻底中和关断（$F \to 0,\ M_\infty \to 0^-$），对流热约束消失，热层向无穷远去局域化！** 分别代入两种状态方程即得：
- **理想气体状态律**（$\chi = 1/T$）：
  $$T_{w,\mathrm{tail}}^{\mathrm{LM}}(\mathrm{Ro}) = \left(\frac{s(\mathrm{Ro})}{\omega(\mathrm{Ro})}\right)^2 = \left(\frac{2 - \mathrm{Ro} - \mathrm{Ro}^2}{2 + \mathrm{Ro} - \mathrm{Ro}^2}\right)^2 = \left(\frac{\Omega_D}{\Omega_F}\right)^2 \xrightarrow{\mathrm{Ro}\to -1^+} +\infty;$$
- **线性化 Boussinesq 状态律**（$\chi = 1 - \gamma(T-1)$，取 $\gamma = 1$）：
  $$T_{\mathrm{tail}}^{\mathrm{Bouss}}(\mathrm{Ro}) = 2 - \left(\frac{\omega(\mathrm{Ro})}{s(\mathrm{Ro})}\right)^2 = 2 - \left(\frac{\Omega_F}{\Omega_D}\right)^2 < 2.$$

### 4.2 外层 DAE 凹凸性翻转定理（为什么一致 Boussinesq 折返而真实气体不折返）

为了判定受热分支是从下方单调逼近 $T_{w,\mathrm{tail}}$（要求外层入口轴向流 $h_0(\mathrm{Ro}) \equiv \tilde{h}(0^+) < 0$，与 $M(0)=0$ 经近壁内层正则匹配），还是被迫越过 $T_{w,\mathrm{tail}}$ 后折返成鞍结（对应 $h_0(\mathrm{Ro}) > 0$，违反抽吸分支符号并触发匹配奇点），我们将外层方程严格投射到以 $g \in [0, 1]$ 为自变量的相空间。

**逐步推导**：令 $p(g) \equiv g_\zeta > 0$。沿慢流形 $\theta = \theta(g)$，由链式法则有：

$$
\theta_\zeta = \theta_g(g)\,p, \qquad \theta_{\zeta\zeta} = \theta_g(g)\,p_\zeta + \theta_{gg}(g)\,p^2.
$$

将其代入外层能量方程 $\theta_{\zeta\zeta} + \mathrm{Pr}\,r\,\tilde{h}\,\theta_\zeta = 0$（注意对 $-1 < r < 0$，$\theta_g \ne 0$），消去公因子 $\theta_g$ 得旋流剪切演化方程：

$$
p_\zeta = -\frac{\theta_{gg}(g)}{\theta_g(g)}\,p^2 - \mathrm{Pr}\,r\,\tilde{h}\,p.
$$

现在对比两种状态方程的**慢流形曲率比 $\theta_{gg}/\theta_g$**：

1. **规范一致 Boussinesq（线性状态律 $\chi = 2 - \theta$，$\nabla\cdot\mathbf{u}=0$）**：
   $$\theta(g) = 2 - \frac{\omega^2}{q(g)^2} \implies \theta_g = \frac{2\omega^2 r}{q^3} < 0, \quad \theta_{gg} = -\frac{6\omega^2 r^2}{q^4} < 0 \implies \frac{\theta_{gg}}{\theta_g} = -\frac{3r}{q} > 0\quad (\text{凹函数})!$$
   代入 $p_\zeta = 3rp^2/q - \mathrm{Pr}\,r h p$ 及不可压方位方程 $p_\zeta + \chi r h p - \chi q h_\zeta = 0$（并注意 $p_\zeta = p\,\mathrm{d}p/\mathrm{d}g,\ h_\zeta = p\,\mathrm{d}h/\mathrm{d}g$），得到 $g \in [0, 1]$ 上的封闭常微分系统：
   $$\frac{\mathrm{d}p}{\mathrm{d}g} = \frac{3 r p}{q} - \mathrm{Pr}\,r h, \qquad \frac{\mathrm{d}h}{\mathrm{d}g} = \frac{\dfrac{3 r p}{q} + r(\chi - \mathrm{Pr}) h}{\chi q}, \qquad p(1)=0,\ h(1)=-1.$$
   观察右端项 $3rp/q$：由于 $r < 0,\ p > 0$，**凹曲率项 $+3rp/q < 0$ 强烈拉负 $\mathrm{d}h/\mathrm{d}g$**！当从 $g = 1$（$h(1) = -1$）向壁面 $g = 0$ 反向积分（$\mathrm{d}g < 0$）时，$\mathrm{d}h/\mathrm{d}g < 0$ 使 $h(g)$ 不断上升；数值积分（精确至 10 位）证实：**$h_0(\mathrm{Ro}) = h(0)$ 在临界点 $\mathrm{Ro}_t = -0.4703674165$ 处精确穿过零点，并在 $\mathrm{Ro} < \mathrm{Ro}_t$ 全区间变为正值**（例如 $\mathrm{Ro}=-0.75$ 时高达 $+3.2333$）！正是 $h_0(\mathrm{Ro}) > 0$ 导致常规单调尾解在 $\mathrm{Ro} < \mathrm{Ro}_t$ 失去近壁匹配相容性，迫使分支越过 $T_{\mathrm{tail}}^{\mathrm{Bouss}}$ 后折返形成鞍结！

2. **自洽低马赫理想气体（$\chi = 1/\theta$，$\nabla\cdot(\rho\mathbf{u}) = 0$，任意 $\sigma$）**：
   $$\theta(g) = \frac{q(g)^2}{\omega^2} \implies \theta_g = \frac{2 r q}{\omega^2} < 0, \quad \theta_{gg} = \frac{2 r^2}{\omega^2} > 0 \implies \frac{\theta_{gg}}{\theta_g} = +\frac{r}{q} < 0\quad (\text{凸函数})!$$
   曲率比从 $-3r/q$ **翻转符号**为 $+r/q$！代入 $p_\zeta = -rp^2/q - \mathrm{Pr}\,r\tilde{h}p$ 与普适方位方程 $p_\zeta + r\tilde{h}p - q\tilde{h}_\zeta = 0$，立得：
   $$q\,\tilde{h}_\zeta = p_\zeta + r\,\tilde{h}\,p = -\frac{r p^2}{q} + (1 - \mathrm{Pr})\,r\,\tilde{h}\,p \implies \left\{ \begin{aligned} \frac{\mathrm{d}p}{\mathrm{d}g} &= -\frac{r p}{q} - \mathrm{Pr}\,r \tilde{h}, \\ \frac{\mathrm{d}\tilde{h}}{\mathrm{d}g} &= \frac{-\dfrac{r p}{q} + (1 - \mathrm{Pr}) r \tilde{h}}{q}, \end{aligned} \right. \quad p(1)=0,\ \tilde{h}(1)=-1.$$

   **严格定号证明**：对气体 $\mathrm{Pr} = 0.72 < 1$ 及任意 $-1 < r < 0$，在 $g \in (0, 1)$ 上 $q(g) > 0,\ p(g) > 0$。只要 $\tilde{h} \le 0$，分子中的两项满足 $-rp/q > 0$ 且 $(1 - \mathrm{Pr}) r \tilde{h} \ge 0$，故恒有
   $$\frac{\mathrm{d}\tilde{h}}{\mathrm{d}g} > 0 \quad (\text{等价于 }\tilde{h}_\zeta > 0)!$$
   由终值 $\tilde{h}(1) = -1$ 向 $g = 0$ 反向积分，必定严格递减，从而对**一切 $-1 < \mathrm{Ro} < 0$ 与任意输运指数 $\sigma$** 恒有：
   $$h_0^{\mathrm{LM}}(\mathrm{Ro}) \equiv \tilde{h}(0) < -1 < 0!$$
   **$h_0^{\mathrm{LM}}(\mathrm{Ro})$ 永远不可能变号为零**！这就从解析上彻底证明了：理想气体低马赫边界层在全负 $\mathrm{Ro}$ 区间不发生 `fold–tail` 换号，所有受热分支均从下方单调无折返收敛至 $(\Omega_D/\Omega_F)^2$。

![Figure 4: Outer DAE slow-manifold convexity flip and spatial profile collapse](figures_20261124/fig4_outer_dae_convexity_and_profile_collapse.png)

**Figure 4 深度解读**：
- **图 4(a)** 直观展示了 $\mathrm{Ro} = -0.50$ 时线性状态律的凹慢流形（蓝实线）与理想气体的凸慢流形（绿虚线）之间的曲率翻转。
- **图 4(b)** 绘制了四类模型的外层入口速度 $h_0(\mathrm{Ro})$：规范一致模型（蓝线）在 $\mathrm{Ro}_t = -0.4704$ 越零进入浅蓝阴影的折返区；实验室系离心诊断模型 $(1,1,1,0,0,0)$（棕点划线）因方位方程缺少 $\chi < 1$ 削弱因子，零点左移至 $\mathrm{Ro}_t^{\mathrm{lab}} = -0.6127$；而 `Solenoidal_IdealGas`（灰点线）与自洽低马赫模型（绿虚线，$h_0 < -1$）在全区间严格为负！
- **图 4(c)** 验证了完整边值问题向慢流形 DAE 的空间塌缩：$N = 320$ 的有限 $\epsilon \in \{0.10, 0.05, 0.01\}$ 剖面在 $Y = \epsilon \eta$ 坐标下精确收敛至外层 DAE 曲线；右上角插图进一步证实 `LowMach_ConstProp` 在 $Y \in [0.5, 10]$ 上的相对 $L^2$ 误差随 $\epsilon = 0.04 \to 0.02 \to 0.01$ 以精确一阶速率 $\mathcal{O}(\epsilon^1)$ 减半（$G$: $4.00\% \to 2.05\% \to 1.02\%$；$T$: $4.59\% \to 2.38\% \to 1.19\%$）。

---

## 第 5 章：奇异 `Fold–Tail` 汇合点的匹配渐近展开、$\Lambda$ 跨尺度律与分级零模

尽管第二层中的一致 Boussinesq `fold–tail` 带在理想气体中不出现，但作为常物性不可压 Boussinesq 偏微分方程本身的精确奇异扰动结构，阐明 $(\mathrm{Ro}_t, T_{w,t})$ 处的匹配退化机制是理解鞍结如何汇入零抽吸边界的关键数学环节。

### 5.1 近壁内层一阶匹配退化与跨尺度参数 $\Lambda = (\mathrm{Ro} - \mathrm{Ro}_t)/\epsilon$

在远离 $\mathrm{Ro}_t$ 的常规热尾点（$h_0(\mathrm{Ro}) < 0$），外层解在 $Y \downarrow 0$ 处满足 $g(Y) \sim p_0 Y$、$\theta(Y) \sim T_{\mathrm{tail}}(\mathrm{Ro}) + B_T Y$，但外层轴向速度 $H_{\mathrm{out}}(0^+) = \epsilon h_0(\mathrm{Ro}) \ne 0$ 违反盘面不穿透条件 $H(0) = 0$。因此在 $\eta = \mathcal{O}(1)$ 处必须引入近壁黏性 Ekman 内层：

$$
H(\eta) = \epsilon H_1(\eta) + \mathcal{O}(\epsilon^2), \quad F(\eta) = \epsilon F_1(\eta) + \mathcal{O}(\epsilon^2), \quad G(\eta) = \epsilon G_1(\eta) + \mathcal{O}(\epsilon^2), \quad T(\eta) = T_{\mathrm{tail}} + \epsilon T_1(\eta) + \mathcal{O}(\epsilon^2).
$$

代入内层方程组：$\mathcal{O}(1)$ 阶由壁面慢流形 $\chi_w s^2 = \omega^2$ 自动平衡；在 $\mathcal{O}(\epsilon)$ 阶，能量方程给出 $T_1'' = 0 \implies T_1(\eta) = \tau_1 + B_T \eta$（其中 $\tau_1$ 为一阶壁温修正），而连续性、径向与方位动量化为线性常系数耦合系统：

$$
H_1' + 2F_1 = 0, \qquad F_1'' - 2\chi_w s G_1 + \gamma\frac{s^2}{\mathrm{Ro}}(\tau_1 + B_T\eta) = 0, \qquad G_1'' + 2\chi_w s F_1 = 0.
$$

由于外层入口斜率满足慢流形切向恒等式 $-2\chi_w s p_0 + \gamma \frac{s^2}{\mathrm{Ro}} B_T \equiv 0$，对径向式求二阶导并消去 $G_1''$，立得**四阶常系数 Ekman 螺旋内层方程**：

$$
F_1''''(\eta) + 4\chi_w^2 s^2 F_1(\eta) = 0, \qquad F_1(0) = 0,\quad F_1(\infty) = 0,\quad -2\int_0^\infty F_1(\eta)\,\mathrm{d}\eta = H_1(\infty) = h_0(\mathrm{Ro}).
$$

由于全部近壁模态振幅严格线性正比于外层入口抽吸目标 $h_0(\mathrm{Ro})$（`L047`），在 $\mu \equiv \mathrm{Ro} - \mathrm{Ro}_t \to 0$ 附近一阶量满足线性消失律：

$$
h_0(\mathrm{Ro}) = c_h \mu + \mathcal{O}(\mu^2)\quad (c_h = -7.78537), \qquad D_1(\mathrm{Ro}) \equiv F_1'(0) = c_D \mu + \mathcal{O}(\mu^2)\quad (c_D = +1.71942), \qquad \tau_1(\mathrm{Ro}) = c_\tau \mu + \mathcal{O}(\mu^2)\quad (c_\tau = -1.35962).
$$

当 $\mu \to 0$ 时，一阶内层运动 $(F_1, H_1)$ 整体退化为零，径向与轴向速度核心降至二阶 $F, H = \mathcal{O}(\epsilon^2)$！令一阶线性退化项 $\epsilon c_D \mu$ 与临界点二阶贡献 $\epsilon^2 d_0$ 同阶抗衡：

$$
\epsilon \mu \sim \epsilon^2 \quad \Longrightarrow \quad \Lambda \equiv \frac{\mathrm{Ro} - \mathrm{Ro}_t}{\epsilon} = \mathcal{O}(1), \qquad \frac{D(\epsilon, \Lambda)}{\epsilon^2} \sim d_0 + c_D \Lambda \quad (d_0 \approx 0.255,\ c_D = 1.71942).
$$

### 5.2 分级鞍结零模尺度与近壁边界层剥离验证

在跨尺度层 $\Lambda = \mathcal{O}(1)$ 内跟踪有限 $\epsilon$ 的精确鞍结链 $\mathrm{Ro}_f(\epsilon)$（`L048`, `L049`, `L052`, `L088`），其右零向量 $\mathbf{v} = (v_H, v_F, v_G, v_T)$ 具有严格的内–外非一致分级幂次：

- **外层区域（固定 $Y = \epsilon \eta = \mathcal{O}(1)$，以 $\max|v_G| = 1$ 归一化）**：
  $$(v_H,\ v_F,\ v_G,\ v_T) = \bigl(\mathcal{O}(\epsilon),\ \mathcal{O}(\epsilon^2),\ \mathcal{O}(1),\ \mathcal{O}(1)\bigr);$$
  这是因为外层连续性 $\epsilon \partial_Y v_H + 2 v_F = 0$ 强制 $v_F \sim \epsilon \partial_Y v_H = \mathcal{O}(\epsilon^2)$。但外层极限模在入口具有非零截距 $b_o(0^+) = -\frac{1}{2}a_{o,Y}(0^+) \ne 0$，而精确 BVP 零模在壁面受无滑移约束 $v_F(0) = 0$！
- **近壁内层区域（固定 $\eta = \mathcal{O}(1)$）**：
  $$(v_H,\ v_F,\ v_G,\ v_T) = \bigl(\mathcal{O}(\epsilon^2),\ \mathcal{O}(\epsilon^2),\ \mathcal{O}(\epsilon),\ \mathcal{O}(\epsilon)\bigr),$$
  通过厚度 $\Delta Y = \mathcal{O}(\epsilon)$ 的内壁边界层完成从 $v_F(0) = 0$ 到外层入口 $b_o(0^+)$ 的过渡。

![Figure 5: Crossover scaling and graded null-mode collapse](figures_20261124/fig5_crossover_scaling_and_nullmode_structure.png)

**Figure 5 深度解读**：
- **图 5(a)** 证明 $N = 320$ 的精确鞍结链 $(\mathrm{Ro}_t - \mathrm{Ro}_f(\epsilon))$ 与 $(T_{w,f}(\epsilon) - T_{w,t})$ 随 $\epsilon \to 0^+$ 严格呈一阶线性收敛 $\propto \epsilon^1$，跨尺度坐标（左上插图）收敛至有限负常数 $\Lambda_f(\epsilon) \approx -0.30$，表明鞍结并非在外部消失，而是切向滑入 $\Lambda = \mathcal{O}(1)$ 跨尺度层。
- **图 5(b)** 展示**完全不施加任何 fold 条件**的双参数基本流扫描：固定 $\Lambda \in [-0.4, 2.0]$ 时，$F(\eta=5)/\epsilon^2$ 在 $\epsilon = 0.03 \to 0.01$ 下坍缩为同一族光滑曲线。
- **图 5(c)** 解决了早期关于径向零模 $v_F/\epsilon^2$ 是否收敛的疑团（`L088`）：若在包含壁面的 $[0, 10]$ 上积分（红柱），$Y = \mathcal{O}(\epsilon)$ 壁面过渡层制造了 $12.03\%$ 的表观偏差；一旦剔除内壁层、限制在纯外层区间 $Y \in [0.5, 10]$（蓝柱 $\epsilon=0.02$ 与绿柱 $\epsilon=0.015$），$v_F/\epsilon^2$ 相对 $\epsilon=0.01$ 的 $L^2$ 偏差立即骤降至 **`1.995%` 与 `1.007%`**，与其他三分量完全一致！

---

## 第 6 章：六通道伴随结构敏感度理论、$\mathcal{O}(\epsilon^4)$ 退化与全局同伦机理

### 6.1 离散约束鞍结的左零向量伴随敏感度公式推导

考虑第 2.3 节定义的六通道同伦系统 $\mathbf{R}(\mathbf{u}, T_w; \mathrm{Ro}, \boldsymbol{\eta}) = \mathbf{0}$。设在给定 $(\mathrm{Ro}, \boldsymbol{\eta})$ 下系统存在一个简单鞍结点 $(\mathbf{u}_c(\boldsymbol{\eta}), T_{w,c}(\boldsymbol{\eta}))$，此处雅可比矩阵 $\mathbf{J} = \partial_{\mathbf{u}}\mathbf{R}$ 具有一维零空间：

$$
\mathbf{J}\mathbf{v} = \mathbf{0}, \qquad \mathbf{J}^{\mathsf{T}}\boldsymbol{\psi} = \mathbf{0}, \qquad \langle \boldsymbol{\psi}, \partial_{T_w}\mathbf{R} \rangle \ne 0.
$$

数值上，对行均衡矩阵 $\widetilde{\mathbf{J}} = \mathbf{D}_{\mathrm{row}}\mathbf{J}$（$\mathbf{D}_{\mathrm{row}} = \mathrm{diag}(\|\mathbf{J}_{i,:}\|_2^{-1})$）作奇异值分解 $\widetilde{\mathbf{J}} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^{\mathsf{T}}$，对应最小奇异值 $\sigma_{\min} \sim 10^{-16}$ 的右奇异向量即 $\mathbf{v} = \mathbf{V}_{:,k}$，而代数左零向量由 $\boldsymbol{\psi} = \mathbf{D}_{\mathrm{row}}\mathbf{U}_{:,k}$ 精确给出（满足 $\mathbf{J}^{\mathsf{T}}\boldsymbol{\psi} = \widetilde{\mathbf{J}}^{\mathsf{T}}\mathbf{U}_{:,k} = \sigma_{\min}\mathbf{V}_{:,k} = \mathbf{0}$）。

**定理 6.1（鞍结壁温对通道权重的精确一阶结构敏感度）**：在固定 $\mathrm{Ro}$ 下将恒等式 $\mathbf{R}(\mathbf{u}_c(\boldsymbol{\eta}), T_{w,c}(\boldsymbol{\eta}); \mathrm{Ro}, \boldsymbol{\eta}) \equiv \mathbf{0}$ 对第 $j$ 个通道权重 $\eta_j$ 求全导数：

$$
\mathbf{J}\,\frac{\partial \mathbf{u}_c}{\partial \eta_j} + \frac{\partial \mathbf{R}}{\partial T_w}\,\frac{\partial T_{w,c}}{\partial \eta_j} + \frac{\partial \mathbf{R}}{\partial \eta_j} = \mathbf{0}.
$$

用代数左零向量 $\boldsymbol{\psi}^{\mathsf{T}}$ 左乘上式，第一项因 $\boldsymbol{\psi}^{\mathsf{T}}\mathbf{J} = \mathbf{0}^{\mathsf{T}}$ **恒等消去**（无需计算状态导数 $\partial \mathbf{u}_c / \partial \eta_j$！），直接解得：

$$
\frac{\partial T_{w,c}}{\partial \eta_j} = -\frac{\boldsymbol{\psi}^{\mathsf{T}} (\partial_{\eta_j}\mathbf{R})}{\boldsymbol{\psi}^{\mathsf{T}} (\partial_{T_w}\mathbf{R})} \qquad (j = 1, \dots, 6).
$$

**两个重要数学性质**：
1. **求积权与缩放严格不变性**：$\boldsymbol{\psi}$ 在分子与分母中同为一次线性齐次泛函；对任意正定对角离散求积权矩阵 $\mathbf{W}_q$，连续伴随表示 $\boldsymbol{\psi}_c = \mathbf{W}_q^{-1}\boldsymbol{\psi}$ 给出 $\langle \boldsymbol{\psi}_c, \mathbf{r} \rangle_{\mathbf{W}_q} = \boldsymbol{\psi}_c^{\mathsf{T}}\mathbf{W}_q\mathbf{r} \equiv \boldsymbol{\psi}^{\mathsf{T}}\mathbf{r}$，比值完全不依赖求积权选择！
2. **传统端点的精确解析标度检验**：在传统端点 $\boldsymbol{\eta}_{\mathrm{trad}} = (1, 0, 0, 0, 0, 0)$ 上，温度仅通过组合乘积 $B = \eta_{\mathrm{cf}}\frac{\mathrm{Co}^2}{4\mathrm{Ro}}(T_w - 1)$ 进入动量方程（归一化温度 $\Theta = (T - 1)/(T_w - 1)$ 满足独立边界条件 $\Theta(0)=1,\ \Theta(\infty)=0$）。因此鞍结临界强迫 $B_c$ 为绝对常数，即 $\eta_{\mathrm{cf}}(T_{w,c}(\eta_{\mathrm{cf}}) - 1) \equiv \mathrm{const}$，两边对 $\eta_{\mathrm{cf}}$ 求导立得精确解析恒等式：
   $$\left.\frac{\partial T_{w,c}}{\partial \eta_{\mathrm{cf}}}\right|_{\boldsymbol{\eta}_{\mathrm{trad}}} \equiv -(T_{w,c} - 1).$$
   在 `Gate H1` 中，单次伴随公式算出 `-0.048021731212`，与 `-(1.048021731212 - 1)` 达到 **12 位数字吻合**！

![Figure 6: Six-channel adjoint sensitivities and O(eps^4) meridional decay](figures_20261124/fig6_six_channel_adjoint_sensitivities.png)

**Figure 6 深度解读**：
- **图 6(a)** 展示了 $\mathrm{Ro} = -1$ 传统第一、第二鞍结的六通道敏感度柱状图及 36 组有限差分对角线核验插图（最大绝对差仅 $3.86\times 10^{-7}$）。在第一鞍结（$T_{w,c1}=1.04802$）处，漏掉的五项总和为 $+0.049071$，其中**径向科氏项 $\eta_{\mathrm{cor},r}$（$+0.087712$）与相对流线曲率项 $\eta_{\mathrm{curv},r}$（$-0.041009$）的旋转标架配对占净敏感度的 $95.2\%$**（第二鞍结占 $96.7\%$），而子午对流项 $\eta_{\mathrm{adv},r}, \eta_{\mathrm{adv},\theta}$ 合计不足 $2.3\%$！
- **图 6(b)** 揭示了一致模型 `fold–tail` 带（$\mathrm{Ro} \in [-0.70, -0.48]$）上各通道敏感度随抽吸小量 $\epsilon = -H_{\infty,c} \to 0^+$ 的幂律分化：盘系离心项 $|\partial_{\eta_{\mathrm{cf}}} T_{w,c}| = \mathcal{O}(1)$，径向与方位科氏项 $\propto \epsilon^1$，而**径向子午平流通道 $|\partial_{\eta_{\mathrm{adv},r}} T_{w,c}|$（绿十字实线）从 $1.47\times 10^{-3}$ 暴跌五个数量级至 $4.19\times 10^{-9}$，严格服从第 4.1 节外层 DAE 预言的 $\propto \epsilon^4$ 渐近退化律**！

### 6.2 跨模型全局同伦的两大拓扑演化机制

> [!CAUTION]
> **方法论声明**：以下同伦路径 $s \in (0, 1)$ 旨在回答《模型定义规范》提出的数学拓扑连接问题（“鞍结如何在两端点模型之间移动、湮灭或逃逸出有效域”）；任何 $0 < s < 1$ 的中间态均破坏旋转参考系协变性，不得作为独立流体力学模型使用。

1. **`Ro = -1` 伪鞍结的 $(1-s)^{-1}$ 逃逸律（非尖点碰撞）**：
   沿一致同伦 $\boldsymbol{\eta}(s) = (1, s, s, s, s, s)$，在 $\mathrm{Ro} = -1$（$s_{\mathrm{BEK}} = 1,\ \mathrm{Co} = 2$）处，径向旋转三通道组合为：
   $$A_{r,\mathrm{cf}} + s\bigl(A_{r,\mathrm{cor}} + A_{r,\mathrm{curv}}\bigr) = 1 + s(-2G + G^2) = (1 - s) + s(1 - G)^2.$$
   在远场 $G \to 1$ 处，物理旋转 $(1 - G)^2 \to 0$，但只要 $s < 1$，方程中始终残留未抵消的表观向心浮力缺陷 $(1 - s)(T - 1)$！因此有效强迫幅度保持 $(1 - s)(T_{w,c}(s) - 1) \approx \mathrm{const} \sim \mathcal{O}(0.03\text{–}0.06)$，导致鞍结壁温按反比律单调发散：
   $$T_{w,c}(s) - 1 \propto \frac{1}{1 - s} \xrightarrow{s \uparrow 1} +\infty.$$
   数值追踪（图 7(a)，$N=160, 200$ 达 10 位一致）证实：Fold 1 与 Fold 2 分别在 **$s = 0.9407346654$** 与 **$s = 0.9585802340$** 逃逸出正壁面密度物理域 $T_w \le 2.0$（$\chi_w \ge 0$），并在标架精确协变的端点 $s = 1$ 彻底推至无穷远。

2. **`Ro = -0.60` 一致鞍结的热尾奇点成核（方位耦合推移 $\mathrm{Ro}_t$）**：
   对实验室系离心诊断模型 $\boldsymbol{\eta}_{\mathrm{lab}} = (1, 1, 1, 0, 0, 0)$，其外层方位方程不含 $\chi(\theta)$ 因子：$p_Y + r h p - q h_Y = 0 \implies \mathrm{d}h/\mathrm{d}g = [3rp/q + (1-\mathrm{Pr})rh]/q$。数值二分求得其零点位于 **$\mathrm{Ro}_t^{\mathrm{lab}} = -0.6127388407$**！由于 $-0.60 > \mathrm{Ro}_t^{\mathrm{lab}}$，仅恢复径向总离心力在 $\mathrm{Ro} = -0.60$ 尚无鞍结；正是**恢复方位科氏与方位平流的密度耦合（$\eta_{\mathrm{cor},\theta}, \eta_{\mathrm{adv},\theta}: 0 \to 1$）削弱了外层高温低密流体的方位惯性，将临界点大幅右移 $+0.1424$ 至 $\mathrm{Ro}_t = -0.4703674165$**！图 7(b) 显示，从 $s = 1$ 反向减小同伦参数时，$H_{\infty,c} \to 0^-$ 且 $T_{w,c} \to 1.78446\text{–}1.78451$，精确汇入解析热尾值 $T_{\mathrm{tail}}^{\mathrm{Bouss}}(-0.60) = 1.784439$，直接展示了鞍结从 $H_\infty = 0^-$ 热尾奇点成核生出的全过程。

![Figure 7: Global homotopy escape at Ro=-1 and nucleation at Ro=-0.60](figures_20261124/fig7_global_homotopy_escape_and_nucleation.png)

---

## 第 7 章：非相似径向响应、径向热扩散提升与有限圆盘物理可实现性

半无限相似性解假定 $r/\ell \to \infty$。当流体逼近热尾去局域化极限（$\epsilon = -M_\infty \to 0^+$）时，轴向厚度膨胀至 $\ell/\epsilon$，此时在真实有限半径圆盘（半径 $R_0$，旋转雷诺数 $\mathrm{Re}_R = R_0^2 \Omega^* / \nu_\infty^* = (R_0/\ell)^2$）上，相似性假设何时失效、径向椭圆效应在何种尺度接管？

### 7.1 相似性子空间的径向横向响应算子与正规形

在保留径向平流与完整圆柱坐标径向扩散的轴对称稳态方程中，令对数径向坐标 $\xi = \ln(r/R_0)$、局部逆雷诺数小量 $\kappa_0 = (\ell / R_0)^2 = \mathrm{Re}_R^{-1} \ll 1$。注意矢量拉普拉斯算子作用于 $u_r^* = r A,\ u_\phi^* = r B$ 分别产生 $r(A_{rr} + \frac{3}{r}A_r + A_{zz})$ 与 $r(B_{rr} + \frac{3}{r}B_r + B_{zz})$，标量温度产生 $T_{rr} + \frac{1}{r}T_r + T_{zz}$（连续性行无二阶黏性项！）。在相似性基流上作冻结半径 Mellin 模态摄动 $\mathrm{e}^{\lambda \xi}\widehat{\mathbf{Q}}(\eta)$，得到空间算子束（`L063`–`L066`，[BEKRadialResponse.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKRadialResponse.jl)）：

$$
\Bigl[ \mathbf{J}_{\mathrm{sim}} + \lambda \mathbf{M}_r + \kappa_0 \bigl( \lambda^2 \mathbf{D}_{rr} + \lambda \mathbf{D}_{r,\mathrm{geo}} \bigr) \Bigr] \widehat{\mathbf{Q}} = \mathbf{0},
$$

其中一阶径向平流算子 $\mathbf{M}_r$ 在 $(H, F, G, T)$ 内点块的对角元分别为 $(1,\ \chi\mathrm{Ro}F_0,\ \chi\mathrm{Ro}F_0,\ \mathrm{Pr}\,\mathrm{Ro}F_0)$，二阶径向扩散算子 $\mathbf{D}_{rr}$ 在 $(F, G, T)$ 块为单位阵 $\mathbf{I}$，柱坐标几何一阶项 $\mathbf{D}_{r,\mathrm{geo}}$ 在 $(F, G)$ 块为 $2\mathbf{I}$。

在简单相似性鞍结点附近展开 $\mathbf{U}(\xi, \eta) = \mathbf{U}_f(\eta) + A(\xi)\mathbf{v}(\eta) + \cdots$ 并用左零向量 $\boldsymbol{\psi}$ 投影（除以壁温横截系数 $c_{T_w} = \langle \boldsymbol{\psi}, \partial_{T_w}\mathbf{R}\rangle$ 以保证绝对权无关性），得到含径向扩散提升的**折返点径向振幅正规形**：

$$
\kappa_0 \bigl( \widehat{c}_{rr} A_{\xi\xi} + \widehat{c}_{r,\mathrm{geo}} A_\xi \bigr) + \widehat{c}_r A_\xi + \Delta T_w(\xi) + \widehat{c}_2 A^2 = 0, \qquad \widehat{c}_r \equiv \frac{\langle \boldsymbol{\psi}, \mathbf{M}_r \mathbf{v}\rangle}{c_{T_w}}, \quad \widehat{c}_{rr} \equiv \frac{\langle \boldsymbol{\psi}, \mathbf{D}_{rr} \mathbf{v}\rangle}{c_{T_w}}.
$$

### 7.2 径向扩散提升标度与特异无量纲准则数 $\Pi_R = \epsilon \sqrt{\mathrm{Re}_R}$

在 $N = 240, 280, 320$ 及多组独立映射参数 $b \in \{0.55, 0.60, 0.65\}$ 上的实测投影（`L065`–`L067`，见图 8(a)）揭示了一个极为关键的反直觉幂律：

$$
|\widehat{c}_r| \simeq 0.260\,\epsilon^{+1.00} \xrightarrow{\epsilon \to 0^+} 0, \qquad |\widehat{c}_{rr}| \simeq 4.91\,\epsilon^{-1.00} \xrightarrow{\epsilon \to 0^+} +\infty!
$$

**物理与渐近根源**：
1. 随着 $\epsilon \to 0^+$，径向速度退化为 $F_0 = \mathcal{O}(\epsilon^2)$，而外层积分测度 $\mathrm{d}\eta = \epsilon^{-1}\mathrm{d}Y$ 提供 $\epsilon^{-1}$ 因子，两者相乘使一阶径向平流横截性 $\widehat{c}_r \sim \epsilon^{-1}\cdot \epsilon^2 = \mathcal{O}(\epsilon^{+1})$ 线性消失；
2. 反之，二阶径向热传导与方位扩散算子 $\mathbf{D}_{rr}$ 不含 $F_0$ 压制因子，在 $\mathcal{O}(1)$ 幅度的长程外层热模态 $v_T(Y), \psi_T(Y)$ 上直接获得外层厚度积分增强 $\int_0^\infty \psi_T v_T\,\mathrm{d}\eta = \epsilon^{-1}\int_0^\infty \psi_T v_T\,\mathrm{d}Y = \mathcal{O}(\epsilon^{-1})$（图 8(a) 橙色三角证实温度块主导了 $|\widehat{c}_{rr}|$ 的发散！）。

令对数径向尺度 $\xi = \mathcal{O}(1)$ 上的二阶径向热扩散项 $\kappa_0 \widehat{c}_{rr} A_{\xi\xi} \sim \kappa_0 \epsilon^{-1}$ 与一阶径向平流项 $\widehat{c}_r A_\xi \sim \epsilon^{+1}$ 同阶平衡：

$$
\kappa_0 \epsilon^{-1} \sim \epsilon^{+1} \quad \Longrightarrow \quad \kappa_0 = \left(\frac{\ell}{R_0}\right)^2 \sim \epsilon^2 \quad \Longleftrightarrow \quad \Pi_R \equiv \epsilon\,\frac{R_0}{\ell} = \epsilon\sqrt{\mathrm{Re}_R} = \mathcal{O}(1)!
$$

这一定标律（与从完整轴对称方程直接作各向同性慢外层缩放 $X = \epsilon r/\ell,\ Y = \epsilon z/\ell$ 导出的二维热–径向外层偏微分方程 `L068`–`L069` 完全吻合！）清晰界定了半无限相似性理论在实验室有限圆盘上的**物理可实现性相图（图 8(b)）**：
- **一维 BEK 相似性主导区（$\Pi_R = \epsilon \sqrt{\mathrm{Re}_R} \gg 1$）**：边界层厚度 $\ell/\epsilon \ll R_0$，径向边缘扩散可忽略，本文建立的一维相似性分支与离心–压差中和律定量成立；例如在典型层流实验最大雷诺数 $\sqrt{\mathrm{Re}_R} = R_0/\ell \approx 500$（$\mathrm{Re}_R \approx 2.5\times 10^5$）下，相似性理论可一直保持有效至 $\epsilon \gtrsim 0.01$（即达到热尾极限温差的 $98\%$ 以上！）；
- **二维热–径向椭圆外层接管区（$\Pi_R \lesssim 1 \iff \epsilon \lesssim \mathrm{Re}_R^{-1/2}$）**：外层热羽流厚度追上圆盘半径 $R_0$，一维去局域化奇点被二维外层径向热传导 $T_{XX} + X^{-1}T_X + T_{YY}$、径向旋流扩散 $G_{XX} + 3X^{-1}G_X + G_{YY}$ 以及圆盘外缘边界条件正则化。

![Figure 8: Radial diffusion promotion and finite-disk realizability map](figures_20261124/fig8_finite_disk_realizability_and_spectral_scaling.png)

---

## 第 8 章：*Physical Review Fluids* 论文架构蓝图、公式–图表映射与复现索引

读完上述第 1–7 章后，整篇论文（Paper 1）已经水到渠成。下面给出直接面向 *Physical Review Fluids*（或 *Journal of Fluid Mechanics*）的推荐章节编排与资产映射表。

### 8.1 推荐论文题目与章节–图表–公式映射表

- **候选英文标题**：
  *Existence, Closure-Induced Bifurcations, and Thermal-Tail Delocalization in Heated Bödewadt–Ekman–von Kármán Boundary Layers: From Boussinesq Closures to Low-Mach Variable-Density Flows*

| 论文推荐章节 | 核心物理与数学内容 | 对应本文档推导 | 对应论文级配图 |
|---|---|---|---|
| **I. Introduction** | 旋转盘腔与地球物理边界层背景；传统离心 Boussinesq 在 $\mathrm{Ro}=-1$ 微温差下的伪鞍结悖论；三层闭合层级研究路线。 | 第 1.1–1.2 节 | — |
| **II. Formulation & Closure Hierarchy** | $\mathrm{Ma}_r \to 0$ 变密度父方程（环境密度压差定标）；Lingwood BEK 相似性归约与校正能量方程；四级闭合层级与六通道盘系分解；`Ro=-1` Chapman 不变性与小 $\Delta T$ 渐近核验。 | 第 2.1–2.4 节 | **Figure 1** |
| **III. Numerical Method & Global Bifurcation Topology** | Pier 有理 Chebyshev 谱方法与 $\mathcal{O}(N^{-2})$ 判据；行均衡增广 Fold–Cusp 系统；传统模型近 `-1` 余维二尖点、一致模型多解楔形区与低马赫全域无 fold 相图。 | 第 3.1–3.2 节 | **Figure 2, Figure 3** |
| **IV. Outer Slow-Manifold DAE & Convexity-Flip Theorem** | $\epsilon = -M_\infty \to 0^+$ 普适外层 DAE；离心–压差中和律 $\rho_w\Omega_D^2 = \rho_\infty\Omega_F^2 \iff T_{w,\mathrm{tail}}^{\mathrm{LM}} = (\Omega_D/\Omega_F)^2$；凹/凸慢流形曲率翻转定理（$-3r/q$ vs $+r/q$）对 `fold–tail` 的最终裁决。 | 第 4.1–4.2 节 | **Figure 4** |
| **V. Singular Fold–Tail Crossover & Null-Mode Scaling** | $\mathrm{Ro}_t$ 处的一阶内层退化；跨尺度参数 $\Lambda = (\mathrm{Ro}-\mathrm{Ro}_t)/\epsilon$；分级零模非一致幂次与内壁边界层剥离塌缩。 | 第 5.1–5.2 节 | **Figure 5** |
| **VI. Structural Sensitivity & Homotopy Mechanisms** | 权无关左零向量伴随公式与有限差分验证；传统鞍结的科氏/曲率主导性（$95.2\%$）；一致带径向平流 $\mathcal{O}(\epsilon^4)$ 退化；`Ro=-1` 的 $(1-s)^{-1}$ 逃逸与 `Ro=-0.60` 的热尾成核。 | 第 6.1–6.2 节 | **Figure 6, Figure 7** |
| **VII. Finite-Disk Realizability & Conclusions** | Mellin 径向响应与二阶热扩散提升（$|\widehat{c}_r|\propto \epsilon^{+1},\ |\widehat{c}_{rr}|\propto \epsilon^{-1}$）；有限半径判据 $\Pi_R = \epsilon\sqrt{\mathrm{Re}_R} \sim 1$；总结与三维稳定性展望（留给 Paper 3）。 | 第 7.1–7.2 节 | **Figure 8** |

### 8.2 代码、结果与图片完整文件索引

1. **核心 Julia 数值求解器模块（`work/src/`）**：
   - [BEKIsothermal.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKIsothermal.jl)：Pier 有理 Chebyshev 算子与等温基流；
   - [BEKThermal.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKThermal.jl)：传统离心 Boussinesq 求解器及精确增广 Fold–Cusp 接口；
   - [BEKConsistent.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKConsistent.jl)：规范加速度一致 Boussinesq 求解器及增广 Fold 接口；
   - [BEKLowMach.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKLowMach.jl)：零马赫数变密度层级求解器（`LowMach_ConstProp`、`LowMach_Chapman`、幂律与 `Solenoidal_IdealGas`）；
   - [BEKHomotopy.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKHomotopy.jl)：盘系六通道同伦与左零向量伴随敏感度模块；
   - [BEKRadialResponse.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/src/BEKRadialResponse.jl)：非相似径向 Mellin 响应与圆柱径向扩散算子。
2. **关键验证与扫描脚本（`work/scripts/`）**：
   - 基座与边界锁定：[verify_foundation_repairs_20261123.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/verify_foundation_repairs_20261123.jl)、[audit_2d_fold_boundaries_20261123.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/audit_2d_fold_boundaries_20261123.jl)；
   - 低马赫验证与相图：[verify_low_mach_hierarchy_20261123.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/verify_low_mach_hierarchy_20261123.jl)、[run_low_mach_phase_diagram_20261123.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/run_low_mach_phase_diagram_20261123.jl)；
   - 六通道敏感度与同伦：[run_acceleration_sensitivity_20261123.jl](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/run_acceleration_sensitivity_20261123.jl)；
   - 论文级矢量图一键生成：[generate_paper1_publication_figures_20261124.py](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/work/scripts/generate_paper1_publication_figures_20261124.py)。
3. **高清矢量 PDF 与 320 DPI PNG 图表库**：
   - 全部存放在 [docs/paper1_technical_monograph/figures/](file:///home/zhj/Rotating-Flow-ToolKit/Boussinesq_Acceleration_Hierarchy/docs/paper1_technical_monograph/figures)，可直接导入 LaTeX 手稿编译。
