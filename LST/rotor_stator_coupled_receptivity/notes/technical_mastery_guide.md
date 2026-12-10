# 封闭转静子盘腔中的旋转核心波导、微粗糙体积散射与转盘行进横流波感受性

> **文档定位**：**正文第 1–7 节**只保留支撑主线论点的推导、图表与数据；求解器基准校核、后处理诊断、收敛表、湍流闭合变体、静盘外缘谱比明细与复现索引统一放在**附录 A、B**。全部定量数值的来源登记在 [jfm_claim_ledger.md](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/notes/jfm_claim_ledger.md)。

---

## 第 1 节 引言

### 1.1 Batchelor 流态与两盘的不对称失稳

考虑轴线重合、相距 $\tilde{H}$ 的两块大圆盘：下盘以角速度 $\Omega$ 旋转（转盘，rotor），上盘静止（静盘，stator）。当盘间距远大于 Ekman 厚度 $\delta \equiv \sqrt{\nu/\Omega}$（间隙雷诺数 $Re_h \equiv \Omega\tilde{H}^2/\nu \gg 1$）时，腔内定常轴对称基本流呈 **Batchelor 三层结构**（Batchelor 1951）：
1. **转盘 Ekman 层**：近壁流体随转盘高速旋转，离心力超过核心传下的径向压力梯度，形成厚约 $4\delta$ 的离心外流；
2. **无粘旋转核心**：两层之间的流体以角速度 $K\Omega$（层流 $K\approx 0.313$）近似刚体旋转，径向、轴向平均速度近似为零；
3. **静盘 Bödewadt 层**：壁面圆周速度为零，核心压力梯度驱动近壁流体向圆心回流。

实验（Itoh et al. 1992；Schouveiler et al. 2001；Du et al. 2025）与数值模拟（Serre et al. 2004；Viazzo et al. 2012）表明两盘失稳进程不对称：静盘 Bödewadt 层在低半径即失稳并发展为非定常螺旋涡乃至湍流；转盘 Ekman 层在较宽的中等半径区间（$r/\delta \approx 285\text{–}500$，位于绝对不稳定性临界半径 $r_{\mathrm{abs}}\approx 507\delta$ 上游，Lingwood 1995）仍保持层流平均剖面，但对短波长（$\alpha_r\delta\approx 0.44\text{–}0.51$）、在旋转系中具有非零频率的 **Type-I 行进横流波**呈对流不稳定。在对流不稳定区，转盘层下游扰动幅值由入口处的初始模态振幅决定，即由**感受性（receptivity）**决定。

### 1.2 运动学—动力学双重封锁与两条跨隙路径

以代表模态 $(n_{\mathrm{out}}=16,\ \omega/\Omega=8)$ 为基准，在旋转系中激发 Type-I 行进波需要越过两道限制：

1. **运动学封锁**：转盘表面的加工纹路或微凸起固连于转盘，在旋转系中频率为零（$\omega_h=0$）。线性阶下定常粗糙元只能激发 $\omega=0$ 的定常横流涡，不能单独产生 $\omega\neq 0$ 的行进波。
2. **动力学封锁**：提供 $\omega\neq 0$ 的扰动源主要是对岸处于非定常/湍流状态的静盘层，其螺旋涡通过二次雷诺应力向腔内辐射波动。但与目标模态同尺度的短波（$k_h\delta\approx 0.497$）在旋转核心中频率远高于科氏恢复频率 $2K$，受椭圆型 Poincaré 方程控制而按 $\mathrm{e}^{-mH_c}$ 衰减，盘隙越宽衰减越强。

![图 1 封闭转静子盘腔中运动学—动力学双重封锁与两条跨隙感受性竞争路径示意图](figs/fig01_cavity_schematic.png)

**图 1：封闭转静子盘腔中的双重封锁与两条跨隙感受性竞争路径示意图。** 上壁为静止盘（$\zeta=H=\sqrt{Re_h}\,\delta$），近壁为静盘 Bödewadt 层（红色阴影，外缘 $\zeta_s$），内含无散母涡产生的二次雷诺应力四极子源 $\boldsymbol{f}_{\mathrm{NL}}$；中段为以角速度 $K\Omega$ 旋转的无粘核心区（受 Poincaré 频率比 $\lvert\sigma_{\mathrm{eff}}\rvert/(2K)\gtrless 1$ 滤波）；下壁为旋转盘（$\zeta=0$，角速度 $\Omega$），近壁为转盘 Ekman 层（蓝色阴影，外缘 $\zeta_r\approx 3.93\delta$），壁面红段表示中心在 $r_0=304\delta$ 的微粗糙元 $\hat{h}(r)\mathrm{e}^{\mathrm{i}n_h\theta}$。蓝虚线（路径 1）示意和频短波 $(n_f=16,\ \omega=8)$ 穿核指数衰减后直接激励光滑转盘；红实线（路径 2）示意差频长波/惯性波 $(n_f=-8,-10,-11)$ 弱衰减或沿斜射线跨核到达转盘层，与微粗糙尾迹交叉散射并向下游激发放大的 Type-I 横流模态 $(n_{\mathrm{out}}=16,\ \omega=8)$。

由此产生两条均正比于静盘扰动强度平方 $\epsilon_s^2$ 的竞争路径（图 1）：
- **路径①：光滑直接路径**。静盘一对无散母涡 $(\boldsymbol{u}_a,\boldsymbol{u}_b)$ 经**和频、和波数**相互作用合成与目标模态匹配的短波源 $(n_f=n_{\mathrm{out}},\ \omega,\ \alpha_{\mathrm{em}}\approx\operatorname{Re}\alpha_{\mathrm{I}})$，穿过旋转核心直接驱动光滑转盘，阶次 $O(\epsilon_s^2)$。
- **路径②：长波穿核 + 近壁微粗糙散射路径**。同一对母涡经**差频、差波数**合成同频率 $\omega$ 而水平波数小得多的逆转长波（如 $n_f=-8$ 或 $-11$，载波 $\alpha_0\delta=0.10$）。长波以较小衰减（或无指数衰减）到达转盘层后，与粗糙元定常尾迹 $(n_h=n_{\mathrm{out}}-n_f,\ \omega_h=0)$ 在边界层内双线性相互作用：频率保持 $\omega+0=\omega$，周向波数补齐 $n_f+n_h=n_{\mathrm{out}}$，径向波数满足 $\alpha_f+\kappa\approx\operatorname{Re}\alpha_{\mathrm{I}}$，从而生成向下游放大的 Type-I 行进波，阶次 $O(\epsilon_s^2\epsilon_h)$。

两路径在同一参考站激发的纯 Type-I 振幅相等时，粗糙高度称为**打平临界高度**：

$$
h^* \;\equiv\; h_0\,\frac{\lvert A_{\mathrm{dir}}\rvert}{\lvert A_{\mathrm{scat}}(h_0)\rvert}.
$$

分子分母同阶正比于 $\epsilon_s^2$，因此 $h^*$ 不依赖未知的静盘扰动绝对强度。$h_{\mathrm{phys}}>h^*$ 时散射路径在行进波激发中占优。

### 1.3 科学问题与全文主线

盘隙加宽时短波衰减快于长波，单从一阶 Laplace 衰减即可估计两路径之比随核心厚度增加约 $\exp[(k_{\mathrm{short}}-k_{\mathrm{long}})\Delta H_c]$ 倍（第 4 节将看到亚临界通道的二维结果与此吻合）。本文关心的是这一估计之外的物理：在双重封锁下，旋转核心的波导特性、非平行二维边界层中的伴随散射、静盘湍流以及真实三维粗糙几何如何共同决定行进波的跨隙感受性及其适用边界。全文按四项机制展开：

```mermaid
flowchart LR
    S2["第 2 节：模型与方法<br/>HLNS/LST、三步摄动、Poincaré 理论"] --> S3["第 3 节：旋转核心三态波导<br/>椭圆阻带 / 倏逝长波 / 双曲惯性波"]
    S3 --> S4["第 4 节：二维伴随散射与三类耦合态<br/>体积源主导、射线对准、三波共振"]
    S4 --> S5["第 5 节：极化秩坍缩与静盘湍流<br/>秩-1 散射增益、二维 Boussinesq 检验"]
    S5 --> S6["第 6 节：真实三维粗糙与适用边界<br/>宽度律、开放 R_s 相图、两条物理边界"]
```

1. **旋转核心三态波导（第 3 节）**：同一旋转核心如何对短波、非带内长波与逆转惯性波呈现椭圆阻带、指数倏逝与无衰减波导三种截然不同的跨隙传递态。
2. **体积伴随散射与三类耦合态（第 4 节）**：粗糙散射为何由边界层内部体积交叉源主导而非壁面滑移，以及非平行二维下游演化如何分化为亚临界局域散射、惯性波射线效应与三波锁相共振三类。
3. **极化秩坍缩与静盘湍流检验（第 5 节）**：散射耦合为何在核心极化筛选下坍缩为盘隙无关的秩-1 标量，以及静盘湍流平均流与二维 Boussinesq 扰动涡黏是否改变竞争规律。
4. **真实三维粗糙与相图边界（第 6 节）**：无人工载波凸起的最危险宽度如何受核心低通滤波调控，以及在保持静盘谱比 $\mathcal{R}_s$ 开放的前提下，端到端绝对增益与 $O(\epsilon_h)$ 定常涡竞争如何界定相图适用域。

---

## 第 2 节 模型与方法

### 2.1 坐标、无量纲化与基本流

采用随转盘旋转的柱坐标 $(r,\theta,\zeta)$，$\zeta$ 自转盘（$\zeta=0$）指向静盘（$\zeta=\tilde{H}$）。长度、速度、时间、压力分别以 $\delta$、$\Omega\delta$、$\Omega^{-1}$、$\rho(\Omega\delta)^2$ 无量纲化：

$$
R \equiv \frac{\tilde{r}}{\delta}, \qquad
\zeta \equiv \frac{\tilde{\zeta}}{\delta}, \qquad
z \equiv \frac{\tilde{\zeta}}{\tilde{H}}\in[0,1], \qquad
Re_h \equiv \frac{\Omega\tilde{H}^2}{\nu}, \qquad
Z \equiv \frac{\tilde{H}}{\delta} = \sqrt{Re_h}.
$$

$Re_h=1000,\ 2000,\ 3000$ 对应 $Z=31.62,\ 44.72,\ 54.77$。单频谐波扰动写作 $\tilde{\boldsymbol{q}} = \boldsymbol{q}(r,\zeta)\mathrm{e}^{\mathrm{i}(n\theta-\omega t)}+\text{c.c.}$；局部行波 $\boldsymbol{q}\propto\hat{\boldsymbol{q}}(\zeta)\mathrm{e}^{\mathrm{i}\alpha r}$ 的空间增长率为 $\gamma\equiv-\operatorname{Im}\alpha$。由 $\theta_{\mathrm{lab}}=\theta+t$ 得多普勒关系

$$
\omega_{\mathrm{lab}} = \omega + n.
$$

因此目标模态 $(+16,8)$ 在静盘看来是高频波 $\omega_{\mathrm{lab}}=24$，而散射所需的逆转长波 $(n_f=-8,-10,-11;\ \omega=8)$ 在静盘看来是 $\omega_{\mathrm{lab}}=0,-2,-3$ 的准定常/低频波动。

基本流取 von Kármán–Batchelor 相似形式 $U_r=rF(z)$，$U_\theta^{\mathrm{rot}}=r[G(z)-1]$，$U_z=H(z)$，有效黏度比 $\mu_e(z)=1+\nu_t(z)/\nu$：

$$
\frac{1}{Re_h}\big(\mu_e F'\big)' - \frac{H}{\sqrt{Re_h}}F' + G^2 - F^2 + \Pi = 0, \qquad
\frac{1}{Re_h}\big(\mu_e G'\big)' - \frac{H}{\sqrt{Re_h}}G' - 2FG = 0, \qquad
H' + 2\sqrt{Re_h}\,F = 0,
$$

边界条件 $F(0)=F(1)=0,\ G(0)=1,\ G(1)=0,\ H(0)=H(1)=0$。转盘外缘 $\zeta_r$ 与静盘外缘 $\zeta_s$ 分别取 $G(z)$ 的转盘侧极小点与静盘侧极大点，核心净厚 $H_c\equiv(\zeta_s-\zeta_r)/\delta$，核心旋转比 $K\equiv G(0.5)$（图 2，表 1）。

![图 2 层流相似解与静盘湍流平均流闭合模型速度及涡黏度分布剖面](figs/fig02_baseflow_profiles.png)

**图 2：$Re_h=1000,\ R=330$ 处层流相似解与静盘湍流平均流闭合模型的轴向分布剖面。**（a）无量纲周向速度 $G(\zeta)$；（b）无量纲径向速度 $F(\zeta)$；（c）湍流涡黏度比 $\nu_t/\nu$。深蓝实线为层流相似解（$\nu_t\equiv 0$），青绿点划线为带间歇限制的静盘 `SA` 湍流闭合，琥珀虚线为静盘混合长（`ML`）闭合；水平点线标示层流转盘外缘 $\zeta_r\approx 3.93\delta$ 与静盘外缘 $\zeta_s=26.73\delta$，（c）中底部灰带表明转盘 Ekman 层与核心区保持层流（$\nu_t\approx 0$）。

两类基本流：
1. **层流相似解（`laminar`）**：不依赖 $R$ 的 N–S 精确相似解，第 3、4、6 节的机理计算均以此为基准；
2. **静盘湍流平均流（`mixing_length` 与 `SA`）**：转盘层与核心保持 $\nu_t\approx 0$，仅在静盘侧施加混合长（`ML`）或带间歇限制的 Spalart–Allmaras（`SA`）闭合，用于第 5 节检验。在 $R\in[304,400]$ 内 `SA` 平均流沿半径慢变仅使 $K$ 变化 $3.74\%\text{–}5.47\%$、转盘壁剪变化 $1.45\%\text{–}1.46\%$。双壁 `SA` 与 Lygren & Andersson (2001) DNS 的对比见附录 A.1。

**表 1：层流与静盘湍流基本流特征参数**

| 基本流与工况 | $Z$ | $K$ | $\zeta_r/\delta$ | $(Z-\zeta_s)/\delta$ | $H_c/\delta$ | $\max\nu_t/\nu$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `laminar`, $Re_h=1000$ | $31.62$ | $0.3147$ | $3.93$ | $4.89$ | **$22.80$** | $0$ |
| `laminar`, $Re_h=2000$ | $44.72$ | $0.3126$ | $3.91$ | $4.89$ | **$35.92$** | $0$ |
| `laminar`, $Re_h=3000$ | $54.77$ | $0.3130$ | $3.91$ | $4.89$ | **$45.97$** | $0$ |
| `mixing_length`, $Re_h=1000,\ R=330$ | $31.62$ | $0.2647$ | $4.14$ | $7.47$ | **$20.01$** | $2.72$ |
| `SA`, $Re_h=1000,\ R=330$ | $31.62$ | $0.3068$ | $3.91$ | $8.66$ | **$19.06$** | $6.81$ |
| `SA`, $Re_h=1000,\ R=304$ | $31.62$ | $0.3099$ | $3.89$ | $8.23$ | **$19.50$** | $5.95$ |

### 2.2 二维全局 HLNS 与一维 LST

将 $\boldsymbol{Q}_{\mathrm{tot}}=\boldsymbol{Q}_0+\tilde{\boldsymbol{q}}$ 代入旋转系不可压 N–S 方程，二次非线性项移至右端，得二维**谐波线性化 N–S 算子（HLNS）** $\mathcal{L}_{\mathrm{HLNS}}(n,\omega)\boldsymbol{q}=[\boldsymbol{f};0]$。计入线性化 Boussinesq 扰动涡黏 $-\boldsymbol{\nabla}\cdot[2\mu_e(\zeta)\mathbf{S}(\boldsymbol{u})]$ 后（$\mu_e\equiv 1$ 即层流/准层流算子）：

$$
\begin{aligned}
\mathcal{D}u + F u + r F_\zeta w - 2(1 + G_R)v + \partial_r p - \Big[\mu_e\big(\mathcal{L}_{\mathrm{vis}} u - r^{-2}u - 2\mathrm{i}n r^{-2}v\big) + \mu_e'\big(\partial_\zeta u + \partial_r w\big)\Big] &= f_u, \\
\mathcal{D}v + 2(1 + G_R)u + r G_{R,\zeta} w + F v + \mathrm{i}n r^{-1}p - \Big[\mu_e\big(\mathcal{L}_{\mathrm{vis}} v - r^{-2}v + 2\mathrm{i}n r^{-2}u\big) + \mu_e'\big(\partial_\zeta v + \mathrm{i}n r^{-1}w\big)\Big] &= f_v, \\
\mathcal{D}w + H_\zeta w + \partial_\zeta p - \Big[\mu_e\,\mathcal{L}_{\mathrm{vis}} w + 2\mu_e'\,\partial_\zeta w\Big] &= f_w, \\
\partial_r u + r^{-1}u + \mathrm{i}n r^{-1}v + \partial_\zeta w &= 0,
\end{aligned}
$$

其中 $G_R=G-1$，$\mathcal{D}=-\mathrm{i}\omega+\sigma_{\mathrm{sp}}(r)+\mathrm{i}nG_R+rF\partial_r+H\partial_\zeta$，$\mathcal{L}_{\mathrm{vis}}=\partial_r^2+r^{-1}\partial_r-n^2r^{-2}+\partial_\zeta^2$，海绵系数 $\sigma_{\mathrm{sp}}$ 在物理区为零，$\mu_e'\equiv\mathrm{d}\mu_e/\mathrm{d}\zeta$（与 [CavityGlobal.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/CavityGlobal.jl) 中 `eddy_visc=true` 分支逐项对应）。

盘腔内跨隙压力传递是椭圆的，惯性波沿斜射线传播，且静盘层向心（$U_r<0$）、转盘层离心（$U_r>0$），因此单向推进的 PSE 不适用，需求解保留径向二阶导数的二维全局问题。固定半径处令 $\partial_r\to\mathrm{i}\alpha$ 得一维二次特征值问题（LST）：

$$
\big[L_0 + \alpha L_1 + \alpha^2 L_2\big]\hat{\boldsymbol{q}}(\zeta) = \mathbf{0}, \qquad L_2=\mathrm{diag}(\mu_e,\mu_e,\mu_e,0).
$$

尽管 Ekman 厚度 $\delta$ 沿半径为常数，径向与周向平均速度随 $r$ 线性增大（$U_r=rF,\ U_\theta^{\mathrm{rot}}=rG_R$），且当地周向波数 $\beta=n/r$ 随 $r$ 减小、当地雷诺数 $R=r$ 随 $r$ 增大，因此局部特征波数 $\alpha(r)$ 及其空间增长率 $\gamma(r)=-\operatorname{Im}\alpha(r)$ 仍沿半径缓变：目标行进波越过第一分支中性点 $r_{\mathrm{I}}$ 后转入指数放大，定常横流涡则存在有限不稳定带 $[r_{\mathrm{I}},r_{\mathrm{II}}]$，入射长波极点亦沿半径缓慢漂移（第 3.3 节）。

### 2.3 双参数摄动与三步求解链

静盘母涡幅值记为 $\epsilon_s\ll 1$，转盘粗糙壁面 $\zeta_{\mathrm{wall}}=\hat{h}(r)\mathrm{e}^{\mathrm{i}n_h\theta}+\text{c.c.}$，$\epsilon_h\equiv h_0/\delta\ll 1$。展开

$$
\boldsymbol{Q}_{\mathrm{tot}} = \boldsymbol{Q}_0
+ \epsilon_s\big(\boldsymbol{q}_a\mathrm{e}^{\mathrm{i}\Theta_a} + \boldsymbol{q}_b\mathrm{e}^{\mathrm{i}\Theta_b}\big)
+ \epsilon_s^2\,\boldsymbol{q}_f\mathrm{e}^{\mathrm{i}\Theta_f}
+ \epsilon_h\,\boldsymbol{q}_h\mathrm{e}^{\mathrm{i}n_h\theta}
+ \epsilon_s^2\epsilon_h\,\boldsymbol{q}_{\mathrm{scat}}\mathrm{e}^{\mathrm{i}\Theta_{\mathrm{out}}}
+ \text{c.c.} + \cdots,
$$

并将转盘壁面无滑移条件在 $\zeta=0$ 做一阶 Taylor 展开：

$$
\boldsymbol{U}_{\mathrm{tot}}(r,\theta,0,t) + \zeta_{\mathrm{wall}}(r,\theta)\,\partial_\zeta\boldsymbol{U}_{\mathrm{tot}}(r,\theta,0,t) + O(\epsilon_h^2) = \mathbf{0}.
$$

在 $\epsilon_s\ll 1$、$\epsilon_h\lesssim 0.1$ 下，散射场对静盘源或粗糙尾迹的高阶反馈为 $O(\epsilon_s^3\epsilon_h^2)$ 与 $O(\epsilon_s^2\epsilon_h^2)$，逐阶匹配即得到无需迭代的三步线性求解链（图 3a, b）：

![图 3 双参数正则摄动三步线性求解链、径向海绵吸收域配置与轴向/径向高阶混合离散网格](figs/fig03_perturbation_and_domain.png)

**图 3：双参数摄动三步线性求解链、径向计算域与高阶混合离散网格示意。**（a）一阶壁面 Taylor 展开后的三步解耦线性求解链：依次求解 $O(\epsilon_s^2)$ 静盘源跨隙场 $\boldsymbol{q}_f$、$O(\epsilon_h)$ 粗糙定常尾迹 $\boldsymbol{q}_h$ 与 $O(\epsilon_s^2\epsilon_h)$ 散射场 $\boldsymbol{q}_{\mathrm{scat}}$；（b）标准径向计算域 $[180,550]\delta$ 上的海绵阻尼剖面 $\sigma_{\mathrm{sp}}$（灰实线及首尾 $[180,220]\delta$、$[520,550]\delta$ 深灰海绵吸收区）、置于 $r_0=304\delta$ 的静盘高斯源包络（红实线，$W_f=12\delta$）与转盘粗糙包络（蓝虚线，$W_0=10\delta$），以及 WKB 折回基准站 $r_*=348\delta$（蓝点线）与散射提取平台窗 $[396,420]\delta$（浅灰带）；（c）轴向 $P_N\text{–}P_{N-2}$ Chebyshev 配点与径向四阶半格交错网格示意，实心蓝点为速度整点 $(r_j,\zeta_k)$，空心红方块为内点压力半点 $(r_{j+1/2},\zeta_k)$，红线示出中心于 $r_j$ 的四阶压力插值模板 `Iph`。

1. **$O(\epsilon_s^2)$ 静盘雷诺应力四极子源与跨隙场 $\boldsymbol{q}_f$**：在无外部作动器的封闭盘腔中，若直接人为施加体积体力 $\boldsymbol{f}$，通常会引入非零净动量注入（$\int_V\boldsymbol{f}\,\mathrm{d}V\neq\mathbf{0}$，相当于单极子/偶极子源），从而人为夸大跨核压力传递。物理上，静盘 Bödewadt 层的非定常辐射来自不可压 N–S 方程二次对流项移至右端后的雷诺应力散度。对一对满足无散条件 $\nabla\cdot\boldsymbol{u}_m\equiv 0$（$m=a,b$）的静盘母涡，其交叉对流项可精确写为张量散度：
   $$
   \mathcal{L}_{\mathrm{HLNS}}(n_f,\omega)\,\boldsymbol{q}_f = \begin{bmatrix}\boldsymbol{f}_{\mathrm{NL}}\\0\end{bmatrix}, \qquad
   \boldsymbol{f}_{\mathrm{NL}} = -\big[(\boldsymbol{u}_a\cdot\nabla)\boldsymbol{u}_b + (\boldsymbol{u}_b\cdot\nabla)\boldsymbol{u}_a\big] = -\nabla\cdot(\boldsymbol{u}_a\otimes\boldsymbol{u}_b + \boldsymbol{u}_b\otimes\boldsymbol{u}_a).
   $$
   由 Gauss 散度定理，结合上下壁面无滑移（$\boldsymbol{u}_m|_{\zeta=0,Z}=\mathbf{0}$）与径向衰减波包，源项的全腔体积分恒为零：
   $$
   \int_V \boldsymbol{f}_{\mathrm{NL}}\,\mathrm{d}V = -\oint_{\partial V}(\boldsymbol{u}_a\otimes\boldsymbol{u}_b + \boldsymbol{u}_b\otimes\boldsymbol{u}_a)\cdot\boldsymbol{n}\,\mathrm{d}S = \mathbf{0},
   $$
   即 $\boldsymbol{f}_{\mathrm{NL}}$ 是严格守恒总动量的内部**四极子应力源**（与 Lighthill 气动声学雷诺应力源同构），确保直接短波与散射长波处于同一物理激励口径下。

   为在柱坐标中严格保证 $\nabla\cdot\boldsymbol{u}_m\equiv 0$ 与静盘壁面无滑移，静盘母涡由水平矢量流函数 $\boldsymbol{\Psi}_m=(\sin\psi_m\boldsymbol{e}_r+\cos\psi_m\boldsymbol{e}_\theta)\,\Phi_m(r)\,\chi(\eta)\,\mathrm{e}^{\mathrm{i}(n_m\theta-\omega_m t)}$（$\eta\equiv Z-\zeta$ 为距静盘距离）取旋度 $\boldsymbol{u}_m=\nabla\times\boldsymbol{\Psi}_m$ 构造（见 [HLNSHelpers.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/HLNSHelpers.jl)）：
   $$
   u_m = \cos\psi_m\,\Phi_m(r)\,\chi'(\eta), \quad
   v_m = -\sin\psi_m\,\Phi_m(r)\,\chi'(\eta), \quad
   w_m = \left[\cos\psi_m\left(\Phi_m'+\frac{\Phi_m}{r}\right) - \frac{\mathrm{i}n_m}{r}\sin\psi_m\,\Phi_m\right]\chi(\eta),
   $$
   其中轴向包络 $\chi(\eta)=\frac{1}{2}\ell_s s^2\mathrm{e}^{-s^2/2}$（$s=\eta/\ell_s$，$\ell_s=1.60\delta$，$\chi'(\eta)=s(1-\frac{1}{2}s^2)\mathrm{e}^{-s^2/2}$）满足 $\chi(0)=\chi'(0)=0$，自动保证静盘壁面 $\boldsymbol{u}_m|_{\zeta=Z}=\mathbf{0}$ 及 $\partial_\zeta w_m|_{\zeta=Z}=0$，且将 $\lvert\boldsymbol{f}_{\mathrm{NL}}\rvert$ 峰值局域在 Bödewadt 层内（$\eta\approx 1.52\delta$）。径向波包取 $\Phi_m(r)\propto\exp[-(r-r_0)^2/(2W_{\mathrm{pkt}}^2)]\mathrm{e}^{\mathrm{i}\alpha_m(r-r_0)}$，设 $W_{\mathrm{pkt}}=\sqrt{2}\,W_f$ 使二次乘积具有给定源宽 $W_f$，并在 $r_0$ 处将单母涡峰值速度归一为 $\max_\zeta\lVert\boldsymbol{u}_m(r_0,\zeta)\rVert_2=1$。基准 Bödewadt 螺旋涡倾角取 $\psi_{a,b}=\pm 16^\circ$（Schouveiler et al. 2001），母涡波数按偏移量 $\Delta n=16,\ \Delta\alpha=0.35/\delta$ 分配（$n_a=\lfloor n_{\mathrm{em}}/2\rfloor+\Delta n,\ n_b=n_{\mathrm{em}}-n_a$；$\alpha_a=\frac{1}{2}\alpha_{\mathrm{em}}+\Delta\alpha,\ \alpha_b=\alpha_{\mathrm{em}}-\alpha_a$）。和波数配对 $(n_{\mathrm{em}}=n_{\mathrm{out}},\ \alpha_{\mathrm{em}}=\operatorname{Re}\alpha_{\mathrm{I}})$ 产生直接短波源，差波数配对 $(n_{\mathrm{em}}=n_f,\ \alpha_{\mathrm{em}}=\alpha_0)$ 产生散射长波源。
2. **$O(\epsilon_h)$ 粗糙尾迹 $\boldsymbol{q}_h$**：
   $$
   \mathcal{L}_{\mathrm{HLNS}}(n_h,0)\,\boldsymbol{q}_h = \mathbf{0}, \qquad \boldsymbol{u}_h(r,0) = -\hat{h}(r)\,\partial_\zeta\boldsymbol{U}_0(r,0).
   $$
3. **$O(\epsilon_s^2\epsilon_h)$ 散射场 $\boldsymbol{q}_{\mathrm{scat}}$**：
   $$
   \mathcal{L}_{\mathrm{HLNS}}(n_{\mathrm{out}},\omega)\,\boldsymbol{q}_{\mathrm{scat}} = \begin{bmatrix}\boldsymbol{f}_{\mathrm{vol}}\\0\end{bmatrix}, \quad
   \boldsymbol{f}_{\mathrm{vol}} = -\big[(\boldsymbol{u}_h\cdot\nabla)\boldsymbol{u}_f + (\boldsymbol{u}_f\cdot\nabla)\boldsymbol{u}_h\big], \quad
   \boldsymbol{u}_{\mathrm{scat}}(r,0) = -\hat{h}(r)\,\partial_\zeta\boldsymbol{u}_f(r,0).
   $$
   由线性性可拆为纯体积响应与纯壁面滑移响应，$\boldsymbol{q}_{\mathrm{scat}}=\boldsymbol{q}_{\mathrm{vol}}+\boldsymbol{q}_{\mathrm{wall}}$。

### 2.4 旋转核心的 Poincaré 理论

无粘、大半径缓变近似下，核心压力扰动满足

$$
\frac{\mathrm{d}^2 P}{\mathrm{d}\zeta^2} = m^2 P, \qquad
m^2 = k_h^2\,\frac{\sigma_{\mathrm{eff}}^2}{\sigma_{\mathrm{eff}}^2 - 4K^2}, \qquad
k_h = \sqrt{\alpha^2 + n^2/r^2}, \qquad
\sigma_{\mathrm{eff}} = \omega + n(1-K) - \alpha\overline{U}_{r,c},
$$

$\sigma_{\mathrm{eff}}$ 为随核心旋转参考系中的内禀频率。

1. **椭圆型（$\lvert\sigma_{\mathrm{eff}}\rvert>2K$）**：跨核压力传递比 $\lvert P(\zeta_r)\rvert/\lvert P(\zeta_s)\rvert\approx 1/\cosh(mH_c)\approx 2\mathrm{e}^{-mH_c}$。目标短波 $m H_c\gg 1$；非带内长波 $m$ 小得多但仍为正。
2. **双曲型（$\lvert\sigma_{\mathrm{eff}}\rvert<2K$）**：扰动以惯性波形式传播，无指数衰减。由 $\lvert\omega+n_f(1-K)\rvert<2K$ 得逆转导通窗
   $$
   -\frac{\omega+2K}{1-K} < n_f < -\frac{\omega-2K}{1-K}, \qquad \Delta n_f = \frac{4K}{1-K}\approx 1.83.
   $$
   $\omega=8$ 时窗口为 $[-12.57,-10.74]$，包含 $n_f=-11,-12$。由色散关系 $\sigma_{\mathrm{eff}}^2=4K^2 m_z^2/(k_h^2+m_z^2)$ 对波数分量求偏导，得群速度轴向与径向分量：
   $$
   c_{g,z} = \frac{\partial\sigma_{\mathrm{eff}}}{\partial m_z} = \frac{4K^2 m_z k_h^2}{\sigma_{\mathrm{eff}}(k_h^2+m_z^2)^2}, \qquad
   c_{g,r} = \frac{\partial\sigma_{\mathrm{eff}}}{\partial\alpha} = -\frac{4K^2\alpha m_z^2}{\sigma_{\mathrm{eff}}(k_h^2+m_z^2)^2},
   $$
   两者之比给出射线斜率
   $$
   \left(\frac{\mathrm{d}r}{\mathrm{d}\zeta}\right)_{\mathrm{ray}} = \frac{c_{g,r}}{c_{g,z}} = -\frac{\alpha m_z}{k_h^2} \approx -\frac{m_z}{\alpha} = \left(\frac{\mathrm{d}r}{\mathrm{d}\zeta}\right)_{\mathrm{crest}},
   $$
   即群速度垂直于波矢（$\boldsymbol{c}_g\cdot\boldsymbol{k}=0$），能量射线与等相位线平行，形成圣安德鲁十字（St. Andrew's cross）斜射线（Mowbray & Rarity 1967）。特别地，对由静盘向转盘向下辐射能量的波包（$c_{g,z}<0$），当 $\sigma_{\mathrm{eff}}>0$ 且径向载波 $\alpha_0>0$ 时必有 $m_z<0$，从而 $c_{g,r}<0$、$(\mathrm{d}r/\mathrm{d}\zeta)_{\mathrm{ray}}>0$——即随 $\zeta$ 向下减小，惯性波束必然沿**向心方向**斜穿核心（第 4.3 节）。

Poincaré 模型只用于解释机理；所有定量结果均来自全黏性 HLNS 与一维算子。

### 2.5 数值离散与模态提取

轴向采用 $P_N\text{–}P_{N-2}$ Chebyshev 配点（压力置于内部节点以消除伪压力模），径向采用四阶中心差分与半格点交错压力网格（图 3c），两端设 $C^1$ 抛物线海绵层；物理观测区位于 $r_{\mathrm{abs}}\approx 507\delta$ 上游；稀疏带状 LU 直接求解（大网格用核外分块求解器 `banded_mmap_solve`），相对残差 $10^{-14}\text{–}10^{-10}$。

全腔二维解同时包含向下游指数放大的离散 Type-I 模态与来自静盘激励、旋转核心的非模态连续谱背景（在激励近场与宽盘隙直接穿透中尤为显著），不能直接用下游单点总速度幅值度量模态感受性。因此从全腔总场提取纯 Type-I 振幅分三步：
1. 逐站求 LST 右/左特征对 $(\alpha_{\mathrm{I}},\boldsymbol{x},\boldsymbol{y})$，右特征向量归一化为 $\lvert x_v(\zeta=1.51\delta)\rvert=1$；在内点上由离散左特征向量除以局部梯形积分权 $w_j=\frac{1}{2}(\zeta_{j+1}-\zeta_{j-1})$ 还原连续物理伴随场 $q^\dagger(\zeta_j)=\overline{y_j}/w_j$，直接给出外力感受性核 $\langle\boldsymbol{u}^\dagger,\boldsymbol{f}_{\mathrm{vol}}\rangle$（第 4.2 节）；
2. 离散左伴随双正交投影（Bridges & Morris 1984），并用转盘层内（$0<\zeta\le 6\delta$）最小二乘失配率独立检验模态纯度：
   $$
   c_{\mathrm{adj}}(r_i) = \frac{\boldsymbol{y}^T(L_1+\alpha_{\mathrm{I}}L_2)\boldsymbol{q}(r_i) - \mathrm{i}\,\boldsymbol{y}^T L_2\,\partial_r\boldsymbol{q}(r_i)}{\boldsymbol{y}^T(L_1+2\alpha_{\mathrm{I}}L_2)\boldsymbol{x}}, \qquad
   \mathrm{mismatch} = \frac{\lVert\boldsymbol{u}_{\mathrm{HLNS}} - c_{\mathrm{fit}}\boldsymbol{\phi}_u\rVert}{\lVert\boldsymbol{u}_{\mathrm{HLNS}}\rVert},
   $$
   由最小二乘残差正交性，纯 Type-I 模态占据转盘层总扰动能量的比例为 $1-\mathrm{mismatch}^2$（$\mathrm{mismatch}\le 5\%$ 对应 $>99.7\%$ 的模态能量纯度）；
3. WKB 逆向折回参考站 $r_*=348\delta$：
   $$
   A_{\mathrm{fold}}(r) = c(r)\exp\!\left(-\mathrm{i}\int_{r_*}^r\alpha_{\mathrm{I}}(\xi)\,\mathrm{d}\xi\right).
   $$

基准校核、折回平台诊断与网格/截断域收敛见附录 A。

---

## 第 3 节 旋转核心三态波导

本节在光滑盘腔中考察旋转核心对不同波数扰动的滤波，核心净厚从 $22.8\delta$ 增至 $46.0\delta$（$Re_h=1000\to 3000$）。

### 3.1 三态分野

图 4 与表 2 采用一维全黏性同源强迫模型（$R=330$，$\omega=8$，目标 $n_{\mathrm{out}}=16$，长波载波 $\alpha_f\delta=0.10$），比较五个通道的跨核到达比 $A_r/A_s$ 与模态激发留数。在一维平行流傅里叶逆变换中，求解 $[L_0+\alpha L_1+\alpha^2 L_2]\hat{\boldsymbol{q}}(\alpha)=\boldsymbol{b}(\alpha)$ 并在 Type-I 极点 $\alpha_{\mathrm{I}}$ 处用 Cauchy 留数定理拾取离散分支，激发出的初始模态幅值为

$$
A_{\mathrm{init}} = \mathrm{i}\,\Lambda\,\hat{g}(\alpha_{\mathrm{I}}), \qquad
\Lambda \equiv \frac{\boldsymbol{y}^T\boldsymbol{b}(\alpha_{\mathrm{I}})}{\boldsymbol{y}^T(L_1+2\alpha_{\mathrm{I}}L_2)\boldsymbol{x}},
$$

其中右特征向量按 $\max_{z\in[0,0.3]}\lvert v(z)\rvert=1$ 归一化，$\hat{g}(\alpha)$ 为强迫源或粗糙包络的径向傅里叶谱（点冲激下 $\hat{g}\equiv 1$，$\lvert A_{\mathrm{init}}\rvert=\lvert\Lambda\rvert$）。因此 $\Lambda$ 本质上是单位包络谱与单位激励强度下的**模态感受性传递系数**：当源包络宽度与激励幅值固定时，图 4(b) 纵轴给出的归一化留数比 $\lvert\Lambda_\delta(Re_h)\rvert/\lvert\Lambda_\delta(1000)\rvert$ 严格等于激发出 Type-I 初始模态幅值的相对变化。散射留数统一换算为固定物理粗糙高度 $h/\delta=1$：$\lvert\Lambda_{\mathrm{scat},\delta}\rvert\equiv\lvert\Lambda_{hf}\rvert/\sqrt{Re_h}$（一维代码默认以 $h/\tilde{H}=1$ 归一）。

![图 4 跨旋转核心厚度翻倍时椭圆阻带短波、倏逝长波与双曲惯性波的三态波导分野](figs/fig05b_core_waveguide_three_regimes.png)

**图 4：一维全黏性同源强迫模型在核心净厚翻倍（$Re_h=1000\to 2000\to 3000$，对应 $H_c/\delta=22.8,\ 35.9,\ 46.0$）时的三态波导分野（$R=330,\ \omega=8,\ n_{\mathrm{out}}=16,\ \alpha_f\delta=0.10$）。**（a）静盘外缘至转盘外缘的跨核到达速度比 $A_r/A_s$；（b）换算至固定物理粗糙高度 $h/\delta=1$ 后的相对模态激发留数 $\lvert\Lambda_\delta(Re_h)\rvert/\lvert\Lambda_\delta(1000)\rvert$（即固定包络下激发 Type-I 初始模态幅值的相对变化）。曲线依次对应双曲惯性波 $n_f=-11$（青绿方块实线，无指数衰减，保持 $O(1)$）、近带与非带内倏逝长波 $n_f=-10,-9,-8$（钢蓝三角虚线、琥珀菱形点线、深蓝圆点实线，均呈弱指数衰减，降 $11.4\text{–}15.7\times$）以及椭圆阻带直接短波 $n=+16$（暗红倒三角点划线，到达比降 $15{,}300\times$、留数降 $33{,}500\times$）。

**表 2：核心净厚翻倍时三类通道的到达比与激发留数（$R=330,\ \omega=8,\ \alpha_f\delta=0.10$）**

| 通道 | $\lvert\omega+n(1-K)\rvert/2K$ | 量 | $Re_h=1000$ | $Re_h=2000$ | $Re_h=3000$ | $1000\to 3000$ |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: |
| 直接短波 $n=+16$ | $30.1\text{–}30.4$ | $A_r/A_s$ | $2.655\times 10^{-5}$ | $1.235\times 10^{-7}$ | $1.736\times 10^{-9}$ | **降 $15{,}300\times$** |
| | | $\lvert\Lambda_{\mathrm{dir}}\rvert$ | $1.570\times 10^{-10}$ | $4.351\times 10^{-13}$ | $4.679\times 10^{-15}$ | **降 $33{,}500\times$** |
| 倏逝长波 $n_f=-8$ | $4.0$ | $A_r/A_s$ | $1.730\times 10^{-2}$ | $4.362\times 10^{-3}$ | $1.505\times 10^{-3}$ | 降 $11.5\times$ |
| | | $\lvert\Lambda_{\mathrm{scat},\delta}\rvert$ | $4.393\times 10^{-7}$ | $1.096\times 10^{-7}$ | $3.782\times 10^{-8}$ | 降 $11.6\times$ |
| 倏逝长波 $n_f=-9$ | $2.9$ | $A_r/A_s$ | $4.223\times 10^{-2}$ | $1.033\times 10^{-2}$ | $3.424\times 10^{-3}$ | 降 $12.3\times$ |
| | | $\lvert\Lambda_{\mathrm{scat},\delta}\rvert$ | $5.020\times 10^{-7}$ | $1.331\times 10^{-7}$ | $4.418\times 10^{-8}$ | 降 $11.4\times$ |
| 近带倏逝 $n_f=-10$ | $1.8$ | $A_r/A_s$ | $9.535\times 10^{-2}$ | $2.061\times 10^{-2}$ | $6.061\times 10^{-3}$ | 降 $15.7\times$ |
| | | $\lvert\Lambda_{\mathrm{scat},\delta}\rvert$ | $7.343\times 10^{-6}$ | $1.644\times 10^{-6}$ | $4.892\times 10^{-7}$ | 降 $15.0\times$ |
| **惯性波 $n_f=-11$** | **$0.70\text{–}0.73$** | $A_r/A_s$ | $9.294\times 10^{-2}$ | $8.461\times 10^{-2}$ | $8.419\times 10^{-2}$ | **$0.91\times$** |
| | | $\lvert\Lambda_{\mathrm{scat},\delta}\rvert$ | $8.813\times 10^{-6}$ | $5.787\times 10^{-6}$ | $5.668\times 10^{-6}$ | **$0.64\times$** |

*(注：第二列按 $\lvert\omega+n(1-K)\rvert/2K$ 计算，不计核心径向平流项 $\alpha\overline{U}_{r,c}$，$K$ 取各盘隙层流值。)*

读表 2 与图 4：
1. **短波**：$m\delta\approx 0.452$，核心厚度翻倍使 $A_r/A_s$ 下降 $15{,}300\times$，直接留数下降 $33{,}500\times$。
2. **非带内长波**（$n_f=-8,-9,-10$）：衰减比短波弱得多，但仍是指数型（$11.4\text{–}15.7\times$）；到达比与留数同比例下降，说明转盘局部转换效率基本不随盘隙变化（第 5 节定量讨论）。
3. **惯性波**（$n_f=-11$）：$A_r/A_s$ 基本不随核心厚度变化，留数在 $Re_h=2000\to 3000$ 仅变 $2.1\%$。相应地，一维临界高度 $h^*/\delta$ 在 $Re_h=1000\to 3000$ 间下降 $21{,}570\times$，而 $n_f=-8$ 下降 $2{,}887\times$。

### 3.2 二维光滑腔中的轴向剖面与压力功

在 $r_*=330\delta$ 施加静盘源（$W_f=32\delta$，$\alpha_0\delta=0.10$，$\omega=8$），比较 $n=-9$（倏逝区）与 $n=-11$（惯性波带）在 $Re_h=1000,2000$ 下的响应（图 5）。

![图 5 光滑二维盘腔在 r*=330δ 处的轴向速度幅值、展开相位演化与全腔对称对数轴向压力功通量](figs/fig05_smooth_axial_profiles.png)

**图 5：光滑二维盘腔在强迫中心 $r_*=330\delta$ 处的跨隙轴向结构对比（$W_f=32\delta,\ \alpha_0\delta=0.10,\ \omega=8$；左列为倏逝衰减区 $n=-9$，右列为双曲惯性波带 $n=-11$）。**（a, b）水平速度幅值 $\lvert\hat{\boldsymbol{u}}_h\rvert/(\Omega\delta)$ 沿归一化轴向坐标 $\zeta/H$ 的分布（0 为转盘、1 为静盘）；（c, d）相对于静盘外缘的展开相位 $\arg(\hat{u}/\hat{u}_s)$；（e, f）采用对称对数（`symlog`）纵轴完整呈现从静盘壁面 $\zeta/H=1$ 到转盘壁面 $\zeta/H=0$ 的轴向压力功通量 $J_z=\frac{1}{2}\operatorname{Re}(\hat{p}\hat{w}^*)$（$J_z<0$ 表示能量由静盘向下传向转盘），涵盖静盘源区局域注入（$-10^3\times 10^{-6}$ 量级）、$n=-11$ 上半核心斜射线壁面反射干涉瓣以及中下核心跨隙传能对比。深蓝实线为窄盘隙 $Re_h=1000$（$H_c=22.8\delta$），红虚线为宽盘隙 $Re_h=2000$（$H_c=35.9\delta$），竖直灰点线标示各盘隙下的转盘与静盘外缘 $\zeta_r,\ \zeta_s$。

1. **幅值（图 5a, b）**：$n=-9$ 在核心内指数衰减，$Re_h=2000$ 到达转盘外缘的幅值较 $1000$ 再降 4 倍以上；$n=-11$ 在核心内保持平坦，宽盘隙到达幅值与窄盘隙相当。
2. **相位（图 5c, d）**：$n=-9$ 在核心中下部相位近乎水平；$n=-11$ 相位跨核连续倾斜 $350^\circ\text{–}500^\circ$，对应斜向传播的波阵面。
3. **全腔压力功（图 5e, f）**：$J_z\equiv\frac{1}{2}\operatorname{Re}(\hat{p}\hat{w}^*)$，$J_z<0$ 表示能量由静盘向下传向转盘。静盘源区（$\zeta/H\in[0.85,1.0]$）内源项直接注入 $-785\times 10^{-6}$（$n=-9$）与 $-1295\times 10^{-6}$（$n=-11$）的局域压力功，大部分在静盘层内耗散或随向心回流横向带走；穿过 $\zeta_s$ 进入核心后，$n=-9$ 沿核心单调指数衰减，中下核心（$\zeta/H\approx 0.2\text{–}0.4$）随盘隙加宽再降 $6\text{–}9\times$（$-0.81\to -0.13\times 10^{-6}$）；而 $n=-11$ 在上半核心呈现单站切过斜射线壁面反射干涉瓣形成的正值峰（$+10.8\text{–}13.0\times 10^{-6}$），在中下核心则保持量级相当的向下压力功（$-2.6\to -2.0\times 10^{-6}$）。

### 3.3 加窗径向波数谱与极点漂移

惯性波斜穿核心造成径向群延迟（静盘侧 $330\delta$ 处的波包到达转盘外缘时峰值移至约 $365\delta$，见附录图 A2），使物理空间单站比值失真。在平顶余弦窗 $W(r)$（$[270,420]\delta$ 内为 $1$，两端在 $[220,270]\delta$ 与 $[420,465]\delta$ 光滑归零）下，先分别对转盘外缘（$\zeta_r$）与静盘外缘（$\zeta_s$）的复速度做加窗径向傅里叶变换：

$$
\tilde{u}_{r,s}(\alpha) = \int W(r)\,u(r,\zeta_{r,s})\,\mathrm{e}^{-\mathrm{i}\alpha(r-r_*)}\,\mathrm{d}r, \qquad
\tilde{v}_{r,s}(\alpha) = \int W(r)\,v(r,\zeta_{r,s})\,\mathrm{e}^{-\mathrm{i}\alpha(r-r_*)}\,\mathrm{d}r,
$$

再在相同径向波数 $\alpha$ 下定义波数域幅值传递率与相位传递函数：

$$
T_h(\alpha) = \frac{\sqrt{\lvert\tilde{u}_r(\alpha)\rvert^2+\lvert\tilde{v}_r(\alpha)\rvert^2}}{\sqrt{\lvert\tilde{u}_s(\alpha)\rvert^2+\lvert\tilde{v}_s(\alpha)\rvert^2}}, \qquad T_v(\alpha) = \frac{\tilde{v}_r(\alpha)}{\tilde{v}_s(\alpha)}.
$$

群延迟在波数域只是模长为 $1$ 的相位因子 $\mathrm{e}^{-\mathrm{i}\alpha\Delta r_g}$，在 $T_h(\alpha)$ 中严格消去，其斜率保留在 $\arg T_v(\alpha)$ 中（图 6，表 3）。

![图 6 光滑盘腔统一纵轴加窗波数传递率、宽/窄盘隙传递比与展开相位谱（二维全局 HLNS 与一维局部同源理论对比）](figs/fig07_smooth_wavenumber_spectra.png)

**图 6：光滑二维盘腔经平顶余弦窗提取的径向波数传递谱与一维局部同源理论对比（左列为惯性波带 $n=-11$，右列为倏逝区 $n=-9$）。**（a, b）统一对数纵轴 $[1.5\times 10^{-3},0.75]$ 下的幅值传递率 $T_h(\alpha)$（实线二维 HLNS，虚线固定于 $r_*=330\delta$ 的一维局部理论；深蓝 $Re_h=1000$，暗红 $Re_h=2000$；主载波区浅色阴影标示宽/窄盘隙分离度）；（c, d）统一纵轴下的宽/窄盘隙传递比 $T_h(2000)/T_h(1000)$（水平点线为无衰减基准 $1.0$），直观区分 $n=-11$ 主载波带的 $0.91\text{–}1.04$ 双曲波导平台（低波数起伏源于腔内驻波干涉）与 $n=-9$ 随 $\alpha\delta$ 单调下坠的椭圆指数衰减（$0.44\to 0.25\to 0.15$）；（e, f）周向速度展开传递相位 $\arg T_v(\alpha)=\arg[\tilde{v}_r(\alpha)/\tilde{v}_s(\alpha)]$。浅灰竖带标示主载波带 $\alpha\delta\in[0.08,0.12]$，竖直点线为载波中心 $\alpha_0\delta=0.10$；（b, d, f）中竖直点划线标示 $n=-9$ 长波弱增长极点 $\alpha_p\delta\approx 0.0464$。

**表 3：加窗波数传递谱代表点（二维全局 / 一维局部）**

| $n$ | $\alpha\delta$ | $T_h$（$Re_h=1000$） | $T_h$（$Re_h=2000$） | $T_h(2000)/T_h(1000)$ | $\arg T_v$（$Re_h=1000$） |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $-9$ | $0.0461$（极点） | $0.0754\ /\ 0.1355$ | $0.0290\ /\ 0.0635$ | $0.384\ /\ 0.468$ | $-268.1^\circ\ /\ -346.3^\circ$ |
| **$-9$** | **$0.1000$** | **$0.0428\ /\ 0.0422$** | **$0.0106\ /\ 0.0103$** | **$0.248\ /\ 0.245$** | **$-152.8^\circ\ /\ -149.5^\circ$** |
| $-11$ | $0.0602$ | $0.1990\ /\ 0.1983$ | $0.1457\ /\ 0.1148$ | $0.732\ /\ 0.579$ | $-104.7^\circ\ /\ -101.0^\circ$ |
| **$-11$** | **$0.1000$** | **$0.0855\ /\ 0.0931$** | **$0.0780\ /\ 0.0849$** | **$0.912\ /\ 0.911$** | **$-222.0^\circ\ /\ -211.7^\circ$** |

1. **主载波处二维与一维一致**：$\alpha_0\delta=0.10$ 处 $n=-11$ 的宽/窄盘隙传递比为 $0.912$（二维）与 $0.911$（一维），$n=-9$ 为 $0.248$ 与 $0.245$（相位差 $3.3^\circ$）。
2. **极点漂移与干涉谷**：$(n=-9,\omega=8)$ 存在一支长波弱增长极点，随半径由 $\alpha_p(330)\delta=0.0464-0.0024\mathrm{i}$ 漂移至 $\alpha_p(420)\delta=0.0359-0.0018\mathrm{i}$（$r\operatorname{Re}\alpha_p\in[15.09,15.30]$）。一维模型固定半径，给出尖峰 $0.1355$；二维中极点漂移把峰展宽到 $[0.02,0.045]$ 并降至 $0.0754$，并在 $\alpha\delta\approx 0.059$ 处与平滑穿核背景反相抵消，形成干涉谷与约 $174.5^\circ$ 的相位跃迁。

---

## 第 4 节 二维全局竞争与体积伴随散射

### 4.1 算例设置与全腔流场

目标模态 $(16,8)$ 的第一分支中性点 $r_{\mathrm{I}}\approx 302.9\delta$。静盘源（$W_f=12\delta$）与转盘波纹探针 $h_{\mathrm{mod}}=h_0\mathrm{e}^{-(r-r_0)^2/(2W_0^2)}\mathrm{e}^{\mathrm{i}\kappa_{\mathrm{ref}}(r-r_0)}$（$W_0=10\delta$，$h_0=0.01\delta$，$\kappa_{\mathrm{ref}}=\operatorname{Re}\alpha_{\mathrm{I}}(304\delta)-0.10/\delta\approx 0.394/\delta$）置于 $r_0=304\delta$；去掉人工载波的真实凸起在第 6 节讨论。标准计算域 $[180,550]\delta$。

一维平面波临界高度换算到有限高斯包络时，需乘两路径有效积分长度之比：散射重叠半宽 $W_{\mathrm{ov}}=W_fW_0/\sqrt{W_f^2+W_0^2}=7.68\delta$，故

$$
h^*_{\mathrm{local,Gauss}} = h^*_{\mathrm{local,pw}}\,\frac{W_f}{W_{\mathrm{ov}}} = \frac{\sqrt{12^2+10^2}}{10}\,h^*_{\mathrm{local,pw}} = 1.562\,h^*_{\mathrm{local,pw}}.
$$

![图 7 窄盘隙 Re_h=1000 与宽盘隙 Re_h=2000 路径①直接短波、路径②第 1 步入射长波与第 3 步散射目标波的对数幅值流场对比](figs/fig08_cavity_2d_benchmark.png)

**图 7：基准工况（目标 $(16,8)$，散射通道 $n_f=-8,\ n_h=24$，源与粗糙中心 $r_0=304\delta$）在窄盘隙 $Re_h=1000$（上行 a–c）与宽盘隙 $Re_h=2000$（下行 d–f）下三步流场的统一对数幅值 $\log_{10}\lvert\hat{v}/(\Omega\delta)\rvert$ 对比。**（a, d）路径①光滑直接短波（$n_f=+16$，色标 $[-10.5,-2.0]$），实线等值线标示 $-3$ 至 $-9$ 的跨核指数衰减层级与转盘层直接起振模态；（b, e）路径②第 1 步光滑腔入射差频长波（$n_f=-8$，色标 $[-5.0,-1.4]$），等值线（$-2.0$ 至 $-4.5$）展示其经静盘向心平流后跨核连续到达转盘与粗糙贴片（底壁红段）的过程；（c, f）路径②第 3 步散射目标波（$n_{\mathrm{out}}=+16$，非第二列局部放大而是经 $n_f+n_h=+16$ 散射生成的全新谐波场），取转盘 Ekman 层视图（$\zeta/\delta\in[0,7],\ r/\delta\in[280,460]$，色标 $[-5.5,-1.5]$），填色与细实线为完整 HLNS 散射总场，叠加黑虚线为伴随投影重构的纯 Type-I 模态等值线（$-4,-3,-2$）。青绿虚线为转盘外缘 $\zeta_r$，灰点线为静盘外缘 $\zeta_s$，竖点线为第一分支 $r_{\mathrm{I}}=302.9\delta$，（c, f）中琥珀点线为伴随敏感度峰 $\zeta^\dagger=2.04\delta$。

图 7 在统一的对数速度幅值口径下对比 $Re_h=1000$ 与 $2000$：
- **直接短波（图 7a, d）**：核心净厚由 $22.8\delta$ 增至 $35.9\delta$ 时，等幅值线（$-3\to-9$）直观给出跨核椭圆型指数衰减的加深；转盘层下游直接起振的 Type-I 模态随盘隙加宽由 $-5$ 量级退至 $-7$ 量级，提取幅值由 $1.032\times 10^{-6}$ 降至 $2.208\times 10^{-9}$（下降 $467.4\times$；统一 `[230,470]` 域、`[396,420]` 窗交检为 $468.7\times$）。
- **第 1 步入射长波（图 7b, e）**：$n_f=-8$ 长波在静盘层受向心回流平流后沿核心连续向下传递（$-2.0\to-3.5$），到达转盘外缘的幅值在两盘隙间降幅不到 $2\times$。
- **第 3 步散射目标波（图 7c, f）**：在粗糙贴片（$r_0=304\delta$）经 $n_f+n_h=+16$ 散射后，越过第一分支 $r_{\mathrm{I}}=302.9\delta$ 向下游指数放大；离开近场过渡区（$r\gtrsim 355\delta$）后，黑虚线所示的纯 Type-I 伴随重构等值线（$-4,-3,-2$）与细实线所示的完整 HLNS 散射总场贴合，说明下游扰动已由纯 Type-I 模态主导。

### 4.2 体积交叉源主导壁面滑移

在全部收敛通道中，纯体积散射比纯壁面滑移强 $\lvert A_{\mathrm{vol}}\rvert/\lvert A_{\mathrm{wall}}\rvert=6.6\text{–}426\times$（表 5）。原因见图 8：

![图 8 转盘微粗糙近壁体积交叉源分布、连续伴随速度敏感度重叠剖面与多站位轴向模态重构对比](figs/fig09_nearwall_and_modal_profiles.png)

**图 8：转盘微粗糙近壁体积散射机理与下游模态重构检验（$Re_h=1000,\ n_f=-8,\ n_h=24$）。**（a）粗糙元附近（$r/\delta\in[274,346],\ \zeta/\delta\in[0,6]$）归一化体积交叉对流源幅值 $\lvert\boldsymbol{f}_{\mathrm{vol}}\rvert/\max$（填色）与归一化定常粗糙尾迹幅值等值线（黑实线 $0.25,0.55,0.85$），琥珀虚线与青绿点线分别标示伴随速度峰 $\zeta^\dagger=2.04\delta$ 与转盘外缘 $\zeta_r=3.93\delta$，底壁红段为粗糙贴片；（b）粗糙中心 $r_0=304\delta$ 处边界层法向剖面重叠对比：体积交叉源 $\lvert\boldsymbol{f}_{\mathrm{vol}}\rvert$（红实线与阴影）、连续物理伴随核 $\lvert\boldsymbol{u}^\dagger\rvert$（紫虚线）、定常尾迹 $\lvert\boldsymbol{u}_h\rvert$（深蓝点划线）与到达长波 $\lvert\hat{v}_f\rvert$（灰点线）；（c）下游三站位（$r=316,360,408\delta$）二维 HLNS 散射总场周向速度剖面（实线）与伴随投影重构纯 Type-I 模态剖面（空心圆点）对比，至 $r=408\delta$ 两者高度重合（失配率 $3.0\%$）。

1. 粗糙尾迹把定常剪切抬升至 $\zeta\approx 1\text{–}3\delta$，体积源 $\boldsymbol{f}_{\mathrm{vol}}$ 集中在 $\zeta\approx 1.3\text{–}2.2\delta$（图 8a）；
2. 外力激发效率正比于其与连续伴随速度 $\boldsymbol{u}^\dagger(\zeta)$ 的内积。Type-I 伴随速度峰位于横流拐点附近 $\zeta^\dagger=2.04\delta$，与体积源重叠；而壁面上 $\boldsymbol{u}^\dagger(0)=\mathbf{0}$，限制了壁面滑移项的效率（图 8b）；
3. 在平台站 $r=408\delta$，转盘层内纯模态重构与总场的剖面失配率为 $2.4\%\text{–}3.0\%$（图 8c）。

### 4.3 三类下游耦合态

在弱非平行近似下，目标 Type-I 模态振幅 $c(r)$ 满足伴随投影强迫方程，用常数变易法积分为

$$
\frac{\mathrm{d}c}{\mathrm{d}r} - \mathrm{i}\alpha_{\mathrm{I}}(r)\,c(r) = S_{\mathrm{proj}}(r) \;\Longrightarrow\;
A_{\mathrm{fold}}(r) = \int_{r_{\mathrm{in}}}^{r} S_{\mathrm{proj}}(r')\,\exp\!\left(-\mathrm{i}\int_{r_*}^{r'}\alpha_{\mathrm{I}}(\xi)\,\mathrm{d}\xi\right)\mathrm{d}r',
$$

其中 $S_{\mathrm{proj}}(r')\propto\langle\boldsymbol{u}^\dagger,\boldsymbol{f}_{\mathrm{vol}}(r')\rangle$。离开粗糙贴片后（$r'>330\delta$），积分核可分解为

$$
\mathrm{Integrand}(r') \;\propto\;
\underbrace{\exp\!\left[\int^{r'}(\gamma_h+\gamma_f-\gamma_{\mathrm{I}})\,\mathrm{d}\xi\right]}_{\text{相对增长包络}}
\cdot
\underbrace{\exp\!\left[\mathrm{i}\int^{r'}(\alpha_{h,r}^{\mathrm{eig}}+\alpha_{f,r}^{\mathrm{eig}}-\alpha_{\mathrm{I},r})\,\mathrm{d}\xi\right]}_{\text{波数失谐}}.
$$

结合亲模态特征值（表 4），二维散射的下游演化分为三类（流场见图 9、10，汇总见图 11 与表 5）。

**表 4：$r_0=304\delta$ 处三组通道亲模态特征值**

| 通道 | $(n,\omega)$ | $\alpha\delta$（$Re_h=1000$） | $\alpha\delta$（$Re_h=2000$） | 特征 |
| :--- | :---: | :---: | :---: | :--- |
| ① 粗糙尾迹 | $(24,0)$ | $0.2975+0.00731\mathrm{i}$ | $0.2970+0.00785\mathrm{i}$ | 全盘位于定常中性曲线下方，衰减 |
| ① 入射长波 | $(-8,8)$ | $0.06358-0.00472\mathrm{i}$ | $0.06342-0.00479\mathrm{i}$ | 与目标波数失谐 $\approx-0.133/\delta$ |
| ② 粗糙尾迹 | $(27,0)$ | $0.3586-0.00905\mathrm{i}$ | $0.3578-0.00856\mathrm{i}$ | $r\in[282,395]\delta$ 增长，$r_{\mathrm{II}}\approx 395\delta$ 后衰减 |
| ② 入射长波 | $(-11,8)$ | $0.07752+0.05451\mathrm{i}$ | $0.07718+0.05432\mathrm{i}$ | 惯性波带，沿斜射线传播 |
| ③ 粗糙尾迹 | $(26,0)$ | $0.3378-0.00569\mathrm{i}$ | $0.3371-0.00529\mathrm{i}$ | 超临界，$r\in[275,382]\delta$ 增长 |
| ③ 入射长波 | $(-10,8)$ | $0.1587-0.03930\mathrm{i}$ | $0.1581-0.04075\mathrm{i}$ | $0.3378+0.1587=0.4965\approx 0.4941$，三波匹配 |

1. **① 亚临界局域散射（$n_f=-8,\ n_h=24$）**：$n_h=24$ 的当地周向波数 $24/R$ 全盘位于定常中性鼻尖（临界整模数约 25）以下，尾迹处处衰减且波数失谐，散射局限在贴片内。$h^*_{\mathrm{NL}}/\delta$ 由 $4.676\times 10^{-5}$ 降至 $2.835\times 10^{-7}$（$165.0\times$），与含 $1.562$ 换算的一维理论相差 $1.85\text{–}1.87\times$，也与 Laplace 估计 $\exp[(0.497-0.103)\times 13.1]\approx 174$ 一致。这一通道给出了一阶标度的基线。
2. **② 惯性波射线效应（$n_f=-11,\ n_h=27$）**：有限宽度源（$W_f=12\delta$）发出的惯性波束沿 $(\mathrm{d}r/\mathrm{d}\zeta)_{\mathrm{ray}}=+1.01$（$Re_h=1000$）与 $+0.92$（$Re_h=2000$）向内斜射，等相位线与射线平行（图 9c, f）。
   - 源与粗糙元同心（$r_s=r_0=304\delta$，图 9a, d）时，射线偏折叠加静盘向心平流使波束内移 $22\text{–}44\delta$，粗糙元落在波束外侧，跨隙下降比为 $116.1\times$；
   - 源沿射线外移至 $r_s=344\delta$（1000）/ $336\delta$（2000）（图 9b, e），或采用宽环带源 $W_f=45\delta$（图 10，可见上下壁反射形成的人字形干涉）时，宽盘隙临界高度降至 $(3.99\text{–}5.20)\times 10^{-8}\delta$，下降 $253.6\text{–}264.6\times$，超过倏逝通道的一阶标度。尾迹 $(27,0)$ 越过 $r_{\mathrm{II}}$ 后衰减，使 $[432,456]\delta$ 窗失配率降至 $1.48\%\text{–}3.32\%$。
3. **③ 三波锁相共振（$n_f=-10,\ n_h=26$）**：贴片下游 $(26,0)$ 与 $(-10,8)$ 均增长（$\gamma_h+\gamma_f=0.045\gg\gamma_{\mathrm{I}}$）且波数之和与目标匹配，持续同相激发，直到 $r>382\delta$ 尾迹越过第二分支后截止。二维散射幅值比一维点估计高 $10\text{–}25\times$，$h^*_{\mathrm{NL}}/\delta=1.006\times 10^{-6}\to 1.779\times 10^{-8}$。

需要说明，虽然通道②、③采用的周期粗糙波数 $n_h=27,26$ 略高于定常横流涡中性鼻尖（$\approx 25$），使一阶定常尾迹在 $r\lesssim 378\text{–}409\delta$ 内弱增长，但单一波数的周期环阵缺乏更高波数谐波接力，越过第二分支后其定常尾迹即衰减，而目标行进波 $(16,8)$ 仍继续增长并在下游反超（定量对比见第 6.3b 节）。

![图 9 惯性波导通带通道窄源圣安德鲁十字波束脱靶与射线对准二维流场及波峰线平行验证](figs/fig10_inertial_narrow_beams.png)

**图 9：双曲惯性波通道（$n_f=-11,\ n_h=27$）窄源（$W_f=12\delta$）圣安德鲁十字斜射线传播与对准效应二维流场（上行 a–c 为 $Re_h=1000$，下行 d–f 为 $Re_h=2000$）。**（a, d）源与粗糙元同站（$r_s=r_0=304\delta$）时的入射对数幅值 $\log_{10}\lvert\hat{v}_f/(\Omega\delta)\rvert$，可见斜向下向心射出的双瓣波束与中轴低谷导致粗糙贴片（底壁红段）脱靶；（b, e）将静盘源沿射线外移至 $r_s=344\delta$（1000）与 $336\delta$（2000）后主波束命中粗糙贴片，黑虚线与琥珀点线分别为由实算参数给出的 Poincaré 向下与对称理论特征射线（斜率 $(\mathrm{d}r/\mathrm{d}\zeta)_{\mathrm{ray}}\approx +1.01/+0.92$），实线等值线间隔 $0.5$ 量级；（c, f）射线对准工况的核心归一化瞬时波阵面 $\operatorname{Re}(\hat{v}_f)/\sigma_{\mathrm{core}}$ 与黑虚线特征射线对照，直接验证核心内等相位波峰线与能量射线平行。

![图 10 分布式宽环带静盘源（W_f=45δ）第 1 步惯性波幅值、人字形壁面反射波阵面与第 3 步转盘层散射目标波](figs/fig11_inertial_wide_ring.png)

**图 10：双曲惯性波通道（$n_f=-11,\ n_h=27$）分布式宽环带静盘源（$W_f=45\delta,\ r_s=304\delta$）的跨隙传播、反射干涉与第 3 步散射流场（上行 a–c 为 $Re_h=1000$，下行 d–f 为 $Re_h=2000$）。**（a, d）第 1 步入射惯性波对数幅值 $\log_{10}\lvert\hat{v}_f/(\Omega\delta)\rvert$ 及 $0.5$ 量级实线等值线，展示宽环带在旋转核心内形成的驻波干涉条纹与跨盘隙不衰减的转盘外缘到达幅值；（b, e）第 1 步核心归一化瞬时波阵面 $\operatorname{Re}(\hat{v}_f)/\sigma_{\mathrm{core}}$，黑虚线与琥珀点划线对照上下壁反射形成的“人字形”特征射线夹角；（c, f）第 3 步散射目标波（$n_{\mathrm{out}}=+16$）在转盘 Ekman 层（$\zeta/\delta\in[0,7],\ r/\delta\in[280,460]$）的对数幅值 $\log_{10}\lvert\hat{v}_{\mathrm{tot}}/(\Omega\delta)\rvert$（填色与细实线）及伴随重构纯 Type-I 模态等值线（黑虚线 $-4,-3,-2$），标题标注该算例对应临界粗糙高度 $h^*_{\mathrm{NL}}/\delta$。

![图 11 全局直接穿透与微粗糙散射三通道竞争、直接路径 Chebyshev 收敛及沿 Type-I 脊线多模态普遍性汇总](figs/fig12_competition_and_multimode.png)

**图 11：二维全局竞争定量汇总、宽盘隙轴向谱收敛与多模态/站位稳健性。**（a）主基准 $n_f=-8$ 折回至 $r_*=348\delta$ 处的模态幅值对比：散射总场（实线）、纯壁面滑移项（虚线）与光滑直接路径（点划线，深蓝 $Re_h=1000$，暗红 $Re_h=2000$；灰带为平台提取窗 $[396,420]\delta$）；（b）三类散射通道收敛临界粗糙高度 $h^*_{\mathrm{NL}}/\delta$ 随盘隙 $Re_h=1000\to 2000$ 的下降对比：$n_f=-8$ 亚临界二维结果（红圆实线）与一维高斯理论（灰圆虚线）、$n_f=-11$ 射线对准与宽环带（青绿方块/三角）、$n_f=-10$ 三波共振（琥珀菱形）；（c）宽盘隙 $Re_h=2000$ 轴向 Chebyshev 阶数 $N_z$ 收敛检验，以最高阶结果归一（深蓝圆为直接路径，$N_z\ge 96$ 趋稳；红方为散射路径，$N_z=72\text{–}96$ 差 $0.56\%$，灰带为 $\pm 5\%$）；（d）沿 Type-I 脊线 5 个目标模态 $(n_{\mathrm{out}},\omega_R/\Omega)$ 的跨隙下降比 $h^*(1000)/h^*(2000)$：一维局部脊线（灰空心圆虚线）、二维 HLNS 亚临界（红实心圆）与惯性波带（青绿实心方块）实算点，灰带为 $r_0\in[290,330]\delta$ 粗糙站位扫描区间。

**表 5：二维全局直接穿透与三类散射通道竞争（$r_0=304\delta$，$h_0=0.01\delta$；$Re_h=2000$ 主基准 $N_z=96$，$-10/-11$ 为 $N_z=72$）**

| 通道 | $Re_h$ | 窗 | $\lvert A_{\mathrm{dir}}\rvert$ | $\lvert A_{\mathrm{scat}}\rvert$ | mismatch | 体积/壁面 | $h^*_{\mathrm{NL}}/\delta$ | 一维高斯 $h^*/\delta$ | 下降比 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| ① $(-8,24)$ 同心 | $1000$<br>$2000$ | $[396,420]$ | $1.032\times 10^{-6}$<br>$2.208\times 10^{-9}$ | $2.207\times 10^{-4}$<br>$7.789\times 10^{-5}$ | $4.07\%$<br>$3.22\%$ | $7.53\times$<br>$6.62\times$ | **$4.676\times 10^{-5}$**<br>**$2.835\times 10^{-7}$** | $8.629\times 10^{-5}$<br>$5.309\times 10^{-7}$ | **$165.0\times$** |
| ②a $(-11,27)$ 同心 | $1000$<br>$2000$ | $[432,456]$ | $1.032\times 10^{-6}$<br>$2.208\times 10^{-9}$ | $3.680\times 10^{-4}$<br>$9.140\times 10^{-5}$ | $3.19\%$<br>$3.18\%$ | $13.67\times$<br>$6.75\times$ | $2.805\times 10^{-5}$<br>$2.416\times 10^{-7}$ | $1.29\times 10^{-5}$<br>$2.89\times 10^{-8}$ | $116.1\times$ |
| ②b 射线对准 $r_s=344/336\delta$ | $1000$<br>$2000$ | $[432,456]$ | $1.032\times 10^{-6}$<br>$2.208\times 10^{-9}$ | $1.019\times 10^{-3}$<br>$5.530\times 10^{-4}$ | $3.32\%$<br>$1.70\%$ | $41.79\times$<br>$135.95\times$ | **$1.013\times 10^{-5}$**<br>**$3.993\times 10^{-8}$** | $1.29\times 10^{-5}$<br>$2.89\times 10^{-8}$ | **$253.6\times$** |
| ②c 宽环带 $W_f=45\delta$ | $1000$<br>$2000$ | $[432,456]$ | $1.932\times 10^{-6}$<br>$3.689\times 10^{-9}$ | $1.405\times 10^{-3}$<br>$7.095\times 10^{-4}$ | $2.11\%$<br>$1.48\%$ | —<br>— | **$1.376\times 10^{-5}$**<br>**$5.200\times 10^{-8}$** | — | **$264.6\times$** |
| ③ $(-10,26)$ 同心 | $1000$<br>$2000$ | $[396,420]$ | $1.032\times 10^{-6}$<br>$2.208\times 10^{-9}$ | $1.026\times 10^{-2}$<br>$1.241\times 10^{-3}$ | $3.91\%$<br>$5.14\%$ | $426.4\times$<br>$183.0\times$ | **$1.006\times 10^{-6}$**<br>**$1.779\times 10^{-8}$** | $2.56\times 10^{-5}$<br>$1.70\times 10^{-7}$ | $56.5\times$ |

*(注：②c 取自 $N_z=64$ 射线扫描；$N_z=72$ 的图 10 算例宽盘隙临界高度为 $5.36\times 10^{-8}\delta$，差 $3.0\%$。)*

### 4.4 站位与多模态推广

1. **站位扫描**：主基准 $(-8,24)$ 下，静盘源固定、粗糙元中心在 $r_0\in[290,330]\delta$ 平移时，跨隙下降比为 $116.8\text{–}174.0\times$（$[300,316]\delta$ 内 $155.1\text{–}174.0\times$）；源与粗糙元同步平移时为 $113.7\text{–}240.1\times$。
2. **沿 Type-I 脊线**：一维扫描 $(22,4)\to(12,12)$ 五个模态（$n_h=24$），直接穿透降幅 $346.9\text{–}822.2\times$、临界高度降幅 $91.0\text{–}201.2\times$，均随频率单调增大。二维全局结果见表 6。

**表 6：多目标模态二维全局 HLNS（$Re_h=1000\to 2000$）**

| 目标模态 | $r_0/\delta$ | 通道 $(n_f,n_h)$ | 直接降幅 | $h^*_{\mathrm{NL}}/\delta$（1000） | $h^*_{\mathrm{NL}}/\delta$（2000） | 下降比（$h^*_U$） |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $(22,4)$ | $304$ | $(-2,24)$ 亚临界 | $259.2\times$ | $1.240\times 10^{-4}$ | $1.654\times 10^{-6}$ | **$74.9\times$**（$75.7\times$） |
| $(22,4)$ | $304$ | $(-6,28)$ 惯性波 + 超临界尾迹 | $259.2\times$ | $3.965\times 10^{-6}$ | $1.871\times 10^{-8}$ | **$211.9\times$**（$213.9\times$） |
| $(16,8)$ | $304$ | $(-8,24)$ 亚临界 | $467.4\times$ | $4.676\times 10^{-5}$ | $2.835\times 10^{-7}$ | **$165.0\times$**（$168.4\times$） |
| $(14,10)$ | $320$ | $(-10,24)$ 亚临界 | $543.8\times$ | $2.853\times 10^{-5}$ | $1.408\times 10^{-7}$ | **$202.6\times$**（$206.3\times$） |

目标频率升高时目标波数增大（$0.443\to 0.494\to 0.504$），核心对短波的衰减增强，直接降幅与亚临界临界高度降幅同步增大；$(22,4)$ 模态利用其自身的惯性波带 $n_f=-6$ 时，下降比同样达到 $211.9\times$。（注：表中 $h^*_U \equiv h^*_{\mathrm{NL}}\mathcal{R}_{s,\mathrm{NL}}$ 为换算至静盘外缘长短波等速 $\mathcal{R}_s=1$ 的锚点临界高度，详见第 6.2 节。）

---

## 第 5 节 极化秩坍缩与静盘湍流稳健性

### 5.1 两阶段结构：跨核到达 × 本地耦合

在 $R=330$ 局部框架下，记到达转盘外缘 $\zeta_r$ 的复水平速度为 $(u_r,v_r)$。用三组线性独立的母涡倾角（$\pm 16^\circ$；$\pm 74^\circ$；$+16^\circ/+64^\circ$）检验两路径的耦合秩：

1. **散射路径：秩-1**。给定椭圆长波 $(n_f,\alpha_f,\omega)$，其远离转盘特征模态且经旋转核心极化筛选，三组倾角到达转盘外缘的极化比 $v_r/u_r$ 前 4 位有效数字一致（如 $n_f=-8$ 到达矩阵条件数在 $Re_h=1000\to 2000$ 达 $7.7\times 10^3\to 1.2\times 10^6$）。散射耦合因此只有一个良态不变量：
   $$
   G_{\mathrm{scat},\delta} \equiv \frac{\lvert\Lambda_{\mathrm{scat}}\rvert}{\sqrt{Re_h}\,\sqrt{\lvert u_r\rvert^2+\lvert v_r\rvert^2}},
   $$
   主基准 $(n_f=-8,\ \alpha_f\delta=0.10)$ 下三倾角相差 $<0.05\%$，跨 $Re_h=1000\to 2000\to 3000$ 为 $0.612\to 0.605\to 0.604$（变化 $\le 1.3\%$）。
2. **直接路径：秩-2**。直接短波可直接在转盘边界层内激发增长的 Type-I 模态，外缘 $\zeta_r$ 处混入了该第一模态的特征函数分量，导致外缘速度极化随静盘母涡倾角与盘隙变化（行归一条件数 $179\text{–}918$；离开共振波数处短波外缘极化同样保持恒定），因此需用双分量耦合 $\Lambda_{\mathrm{dir}}\approx\Lambda_u^{\mathrm{dir}}u_r+\Lambda_v^{\mathrm{dir}}v_r$ 描述。三倾角拟合残差仅 $5.0\times 10^{-9}\text{–}7.1\times 10^{-6}$，且比值 $-\Lambda_u^{\mathrm{dir}}/\Lambda_v^{\mathrm{dir}}$ 与 Type-I 特征模态自身极化 $v_x(\zeta_r)/u_x(\zeta_r)$ 前 5 位一致（表明双分量组合自动滤除了混入的第一模态分量），两分量模长跨盘隙仅变 $0.5\%$ 与 $2.3\%$。

![图 12 两阶段解耦：冻结层流 Re_h=1000 阶段二耦合参数的样本外 O(1) 预测比值与局部耦合盘隙不变性](figs/fig15_two_stage_decoupling.png)

**图 12：两阶段解耦检验（跨核到达 $\times$ 转盘本地耦合）与局部耦合系数的盘隙不变性（$R=330,\ n_{\mathrm{out}}=16,\ \omega=8$）。**（a）仅用层流 $Re_h=1000$ 前两组母涡倾角标定并冻结阶段二耦合系数 $(\Lambda_u^{\mathrm{dir}},\Lambda_v^{\mathrm{dir}},G_{\mathrm{scat},\delta})$，代入真实阶段一到达速度后在 $N=1330$ 组样本外工况上得到的预测临界高度比值 $h^*_{\mathrm{pred}}/h^*_{\mathrm{exact}}$ 随入射波数 $\alpha_f\delta$ 分布（涵盖第 3 倾角、$Re_h=2000/3000$、`SA` 与 `ML` 基流；灰带为 $\pm 15\%$ 误差带，图例括号内为中位误差）；（b）层流 $Re_h=1000\to 3000$ 下转盘本地耦合系数 $\lvert\Lambda_v^{\mathrm{dir}}\rvert$（深蓝圆）、$4G_{\mathrm{scat},\delta}$（青绿方）、$\lvert\Lambda_u^{\mathrm{dir}}\rvert$（钢蓝菱形，左轴，变化均 $\le 2.3\%$）与短波跨核数值到达比 $A_r/A_s$（红三角）及无粘理论 $1/\lvert\cosh(mH_c)\rvert$（灰倒三角，右对数轴，降 4 个以上量级）的对比。

**表 7：耦合秩结构与阶段二样本外检验（$R=330$，$n_{\mathrm{out}}=16$，$\omega=8$）**

| 基本流 | $K$ | $H_c/\delta$ | 短波 $A_r/A_s$ | $\lvert\Lambda_u^{\mathrm{dir}}\rvert,\ \lvert\Lambda_v^{\mathrm{dir}}\rvert$ | $G_{\mathrm{scat},\delta}$ | 拟合残差 | 冻结耦合 $h^*$ 中位误差 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `laminar` 1000 | $0.3147$ | $22.8$ | $2.66\times 10^{-5}$ | $1.602,\ 6.962$ | $0.612$ | $9.5\times 10^{-9}$ | $0.39\%$（第 3 倾角，$N=103$） |
| `laminar` 2000 | $0.3126$ | $35.9$ | $1.23\times 10^{-7}$ | $1.595,\ 6.803$ | $0.605$ | $5.2\times 10^{-8}$ | $11.4\%$（$N=309$） |
| `laminar` 3000 | $0.3130$ | $46.0$ | $1.74\times 10^{-9}$ | $1.603,\ 6.830$ | $0.604$ | $7.1\times 10^{-6}$ | $15.2\%$（$N=309$） |
| `SA` 1000 | $0.3068$ | $19.1$ | $2.40\times 10^{-4}$ | $1.610,\ 6.816$ | $0.592$ | $5.0\times 10^{-9}$ | $13.0\%$（$N=306$） |
| `ML` 1000 | $0.2647$ | $20.0$ | $1.31\times 10^{-4}$ | $1.665,\ 8.769$ | $0.218$ | $5.9\times 10^{-9}$ | $62.1\%$（$N=303$） |

图 12(a) 的检验方式：阶段一的真实到达速度 $(u_r,v_r)$ 作为已知输入（多量级的盘隙衰减全部在这一步），只用 `laminar, 1000` 前两组倾角标定并冻结阶段二系数 $(\Lambda_u^{\mathrm{dir}},\Lambda_v^{\mathrm{dir}},G_{\mathrm{scat},\delta})$，在 1330 组样本外工况上比较 $h^*_{\mathrm{pred}}/h^*_{\mathrm{exact}}$。跨盘隙与 `SA` 基流的中位误差为 $11.4\%\text{–}15.2\%$；`ML` 的 $K$ 明显偏低（$0.2647$），$G_{\mathrm{scat},\delta}$ 降为 $0.218$，比值整体偏移（中位误差 $62.1\%$）。结论：在 $K$ 相近的基本流之间，转盘本地转换系数随盘隙的变化在约 $15\%$ 以内，临界高度的多量级变化来自核心波导。

### 5.2 静盘湍流平均流与二维 Boussinesq 扰动涡黏

一维检验（细节见附录 B.1）：换用 `SA` 或 `ML` 平均流后 Type-I 波数变化 $<1.7\%$；在扰动算子中开启一维涡黏扩散项，Type-I 特征值变化 $<0.02\%$，$h^*_U$ 变化 $+2.0\%$（`SA`）与 $-3.6\%$（`ML`）；保持转盘层流的 7 种 `SA` 变体间激发留数差 $<8\%$。

二维检验：在 [CavityGlobal.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/CavityGlobal.jl) 中实现第 2.2 节的 Boussinesq 扰动涡黏项（自检精度见附录表 A1），在 $R_0=304\delta$（`SA`、`ML`）与 $400\delta$（`SA`）冻结静盘湍流平均流与 $\nu_t(\zeta)$，对比开启（$+\nu_t'$）与关闭（准层流 $\nu_t'=0$）扰动涡黏的竞争结果（图 13，表 8；逐盘隙明细见附录表 B4）。

![图 13 静盘湍流平均流一维全波数临界高度对比与含二维 Boussinesq 扰动涡黏全局 HLNS 检验](figs/fig16_turbulent_baseflow_check.png)

**图 13：静盘湍流平均流与二维 Boussinesq 扰动涡黏对双路径竞争的影响检验。**（a）$Re_h=1000,\ R=330,\ n_f=-10$ 下的一维全波数临界高度 $h^*/\delta$ 扫描，对比纯层流（深蓝实线，$K=0.315$）、静盘 `SA` 湍流（青绿点划线，$K=0.307$）与静盘混合长 `ML`（琥珀虚线，$K=0.265$），灰带标示长波主带 $\lvert\alpha_f\rvert\delta\le 0.15$；（b）含完整二维 Boussinesq 扰动涡黏项的全局 HLNS 结果（$n_f=-8,\ n_h=24$），并列对比层流（深蓝圆）、`SA` 冻结于 $R_0=304\delta$（青绿方）与 $400\delta$（钢蓝三角）以及 `ML` $R_0=304\delta$（琥珀菱形）在 $Re_h=1000$（实心标记）与 $Re_h=2000$（空心标记）下的直接幅值 $\lvert A_{\mathrm{dir}}\rvert$、散射幅值 $\lvert A_{\mathrm{scat}}\rvert$ 及临界高度 $h^*_{\mathrm{NL}}/\delta$（竖线标注跨隙下降倍数）。

**表 8：静盘湍流平均流二维全局 HLNS 跨隙变化（$Re_h=1000\to 2000$，$(16,8)$，$n_f=-8,\ n_h=24$；括号内为准层流 $\nu_t'=0$）**

| 基流与站位 | $K$（1000 / 2000） | $\max\nu_t/\nu$ | 直接降幅 | $\lvert A_{\mathrm{scat}}\rvert$ 变化 | $h^*_{\mathrm{NL}}$ 降幅 | $h^*_U$ 降幅 | 入射峰值（2000） |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 层流参照 | $0.3147\ /\ 0.3126$ | $0$ | $467.4\times$ | 降 $2.83\times$ | $165.0\times$ | $168.4\times$ | — |
| `SA`, $R_0=304\delta$ | $0.3099\ /\ 0.3174$ | $5.95\ /\ 6.30$ | $493.3\times$（$487.0\times$） | 降 $3.25\times$（$3.37\times$） | **$151.9\times$**（$144.4\times$） | $309.3\times$（$296.9\times$） | $0.0404$ |
| `SA`, $R_0=400\delta$ | $0.2983\ /\ 0.3000$ | $8.96\ /\ 9.97$ | $451.7\times$（$466.4\times$） | 降 $3.05\times$（$3.11\times$） | **$147.9\times$**（$150.0\times$） | $142.8\times$（$129.7\times$） | $0.0375$ |
| `ML`, $R_0=304\delta$ | $0.2704\ /\ 0.2807$ | $2.47\ /\ 2.46$ | $392.0\times$ | $+7.8\%$（准层流升 $4.6\times$） | **$422.4\times$** | $275.2\times$ | $29.85$（准层流 $90.26$） |

*(注：层流参照行的散射变化由表 5 计算，$2.207\times 10^{-4}/7.789\times 10^{-5}$。)*

1. **`SA`**：两处站位的直接降幅为 $493.3\times$、$451.7\times$，$h^*_{\mathrm{NL}}$ 降幅为 $151.9\times$、$147.9\times$，与层流基准 $165.0\times$ 及准层流对照接近；静盘侧无向心增长（入射峰值 $0.0375\text{–}0.0405$，位于源附近 $296\text{–}298\delta$）；$Re_h=2000$ 的 $h^*_U/\delta$ 在两站位相差 $1.0\%$（$7.233$ 与 $7.157\times 10^{-7}$）。
2. **`ML`**：两模型的静盘 99% 外缘位置几乎相同（$\zeta_{s99}$：$Re_h=1000$ 为 $28.45\text{–}28.46\delta$，$2000$ 为 $41.13\text{–}41.17\delta$），但 `ML` 的峰值涡黏更低（$2.46$ vs `SA` $6.0\text{–}10.0$）、$K$ 更低（$0.270\text{–}0.281$）。该剖面上 $(n_f=-8,\omega=8)$（$\omega_{\mathrm{lab}}=0$）支持一支沿静盘向心放大的定常 Bödewadt 模，在源上游 $r\approx 259.5\text{–}264.5\delta$ 形成局部峰值；这一径向增长无法在固定波数的一维检验中出现。准层流算子下 $Re_h=2000$ 峰值为 $90.26$；开启二维扰动涡黏后降至 $29.85$（$3.0\times$），散射幅值跨盘隙仅变 $+7.8\%$，$h^*_{\mathrm{NL}}$ 与 $h^*_U$ 分别下降 $422.4\times$ 与 $275.2\times$，转盘提取窗失配率 $6.36\%\text{–}6.50\%$。

---

## 第 6 节 真实三维微粗糙与相图的物理边界

### 6.1 核心滤波下的粗糙宽度律

考察无人工载波的光滑高斯凸起 $h_{\mathrm{unmod}}(x)=h_p\mathrm{e}^{-x^2/(2c^2)}$（$x=r-r_0$，$r_0=304\delta$）。静盘波包（半宽 $W_f$，载波 $\alpha_0=0.10/\delta$）穿过核心后的到达谱为

$$
\hat{S}_{\mathrm{arr}}(\alpha;W_f,Re_h) = \exp\!\left(-\tfrac{1}{2}W_f^2(\alpha-\alpha_0)^2\right)\operatorname{sech}[m(\alpha)H_c], \qquad
m(\alpha) = \sqrt{\alpha^2+n_f^2/r_0^2}\,\frac{\lvert\sigma_{\mathrm{eff}}\rvert}{\sqrt{\sigma_{\mathrm{eff}}^2-4K^2}}.
$$

按线性感受性理论（Choudhari 1994；Saric et al. 2003），凸起相对第 4 节调制探针的效率比为

$$
\eta_{\mathrm{core}}(c;W_f,Re_h) =
\frac{\displaystyle\int\hat{S}_{\mathrm{arr}}\,c\,\exp\!\left(-\tfrac{1}{2}[\alpha_{\mathrm{I}}-\alpha]^2c^2\right)\mathrm{d}\alpha}
{\displaystyle\int\hat{S}_{\mathrm{arr}}\,W_0\,\exp\!\left(-\tfrac{1}{2}[\alpha_{\mathrm{I}}-\alpha-\kappa_{\mathrm{ref}}]^2W_0^2\right)\mathrm{d}\alpha}.
$$

三类宽度选择律：
1. **宽环带亚临界基准（$n_f=-8,\ W_f=45\delta$）**：源谱窄，核心滤波不改变到达载波，退化为
   $$
   \eta_{\mathrm{flat}}(c) = \frac{c}{W_0}\exp\!\left(-\tfrac{1}{2}\kappa^2c^2\right), \qquad c_{\mathrm{opt}} = \kappa^{-1}\approx 2.54\delta, \qquad \eta_{\mathrm{flat}}(c_{\mathrm{opt}})\approx 0.154.
   $$
   凸起过窄则截面积不足，过宽则缺少 $\kappa\approx 0.394/\delta$ 的傅里叶分量。
2. **窄波包核心低通左移（$n_f=-8,\ W_f=12\delta$）**：源谱宽，核心对高 $\lvert\alpha\rvert$ 分量衰减更强，到达载波降至 $\alpha_{f,\mathrm{arr}}\approx 0.024/\delta$（1000）与 $0.013/\delta$（2000），所需波数跳跃增至 $0.47\text{–}0.48/\delta$，最敏感半宽左移至约 $2.0\delta$。
3. **三波共振尾迹右移（$n_f=-10,\ n_h=26$）**：下游共振散射由增长的超临界定常尾迹特征模态 $(26,0)$ 主导（特征波数 $\alpha_h\approx 0.3378/\delta$ 与 $0.3371/\delta$，表 4），无调制凸起的效率取决于其在 $\alpha_h$ 处激发该尾迹模态的相对能力：
   $$
   \eta_{\mathrm{res}}(c) = \frac{c\,\exp\!\left(-\tfrac{1}{2}\alpha_h^2 c^2\right)}{W_0\,\exp\!\left(-\tfrac{1}{2}(\alpha_h-\kappa_{\mathrm{ref}})^2 W_0^2\right)}, \qquad c_{\mathrm{opt,res}} = \alpha_h^{-1}\approx 2.96\delta.
   $$
   因 $\alpha_h<\kappa_{\mathrm{ref}}$，峰值右移至 $2.96\delta$ 且宽凸起衰减更缓。

计入周向几何（$\beta_h=n_h/r_0$）：
- **周向周期环阵** $h=h_{\mathrm{array}}\mathrm{e}^{-x^2/(2c^2)}\cos(n_h\theta)$：只有一个分支满足 $n_f+n_h=n_{\mathrm{out}}$（因子 $1/2$），$c_{\mathrm{opt}}=2.54\delta$（$-8$）与 $2.96\delta$（$-10$）；
- **单颗孤立三维凸起** $h=h_{\mathrm{3D}}\mathrm{e}^{-[x^2+(r_0\theta)^2]/(2c^2)}$：分到单一 $n_h$ 的周向份额 $\simeq\frac{c}{\sqrt{2\pi}r_0}\mathrm{e}^{-\beta_h^2c^2/2}$，最敏感半宽 $c_{\mathrm{opt,3D}}=\sqrt{2/(\kappa^2+\beta_h^2)}\approx 3.52\delta$（$-8$）与 $\sqrt{2/(\alpha_h^2+\beta_h^2)}\approx 4.06\delta$（$-10$）。在一阶线性展开下，单颗凸起分到单个 $n_h$ 的径向解与周期环阵完全同构，仅差上述解析周向傅里叶系数。

72 组二维 HLNS（$n_f=-8$ 双源宽 48 组与 $n_f=-10$ 基准窄源 24 组，均取 12 个半宽 $c/\delta\in[0.75,6.0]$、两盘隙、$N_z=72$；另含 $n_f=-10$ 宽源 24 组对照）验证了上述三类宽度律（图 14，表 9）：$-8$ 宽环带峰值在 $c=2.54\delta$（$0.1545/0.1547$，与 $\eta_{\mathrm{flat}}$ 差 $0.4\%$）；$-8$ 窄波包峰值左移至 $c=2.0\delta$（$0.1800\to 0.1951$，$\eta_{\mathrm{core}}$ 在 $Re_h=2000$ 全部 12 点偏差 $+2.3\%\text{–}+11.1\%$）；$-10$ 峰值右移至 $c=3.0\delta$（$0.1990/0.2050$），全 12 点与零调参 $\eta_{\mathrm{res}}$ 的平均偏差仅 $5.8\%$（1000）与 $3.3\%$（2000，全段失配率 $3.9\%\text{–}5.2\%$）。

![图 14 无调制光滑微粗糙元三态宽度选择律的 72 组二维 HLNS 验证与三维临界高度曲线](figs/fig13_unmodulated_width_scaling.png)

**图 14：无人工载波光滑高斯凸起三态宽度选择律的 72 组二维 HLNS 验证与两类三维粗糙临界高度曲线。**（a）相对径向散射效率 $\eta(c)$ 随高斯半宽 $c/\delta$ 的变化：灰虚线为 $-8$ 平面波基准 $\eta_{\mathrm{flat}}$（$2.54\delta$），深蓝实线与红点划线为 $-8$ 核心低通滤波解 $\eta_{\mathrm{core}}$（左移至 $2.0\delta$），青绿实线为 $-10$ 尾迹共振解 $\eta_{\mathrm{res}}$（右移至 $2.96\delta$）；对应 72 组二维 HLNS 实测点（$-8$ 宽源空心方/菱形、$-8$ 窄源实心圆/三角、$-10$ 窄源空心方/实心菱形）分别贴合三条零调参理论曲线；（b）等静盘外缘速度基准（$\mathcal{R}_s=1$）下周向周期粗糙环阵的临界高度 $h^*_U/\delta$ 随宽度 $c/\delta$ 变化，包含 $Re_h=1000$（深蓝）与 $2000$（暗红）的 $n_f=-8$（实线）及 $n_f=-10$（虚线，按 $\eta_{\mathrm{res}}$）四条曲线及全部对应的 12 点二维 HLNS 实测空心点（总计 48 点）；（c）单颗孤立三维圆凸起的临界高度 $h^*_U/\delta$（右轴微米尺度，$\delta=500\,\mu\mathrm{m}$），空心点为（b）中二维 HLNS 径向实测点按精确单模周向傅里叶份额投影结果，竖点线示出 $-8$（$3.52\delta$）与 $-10$（$4.06\delta$）最敏感半宽，顶部灰区为 $h/\delta>0.1$ 非线性区（点线外延）。

**表 9：无调制高斯凸起代表宽度二维 HLNS 与三态解析宽度律（$N_z=72$，$[396,420]\delta$；全部 12 点见图 14）**

| $c/\delta$ | $-8$ 宽环带（1000 / 2000） | $\eta_{\mathrm{flat}}$ | $-8$ 窄波包（1000 / 2000 / $\eta_{\mathrm{core}}$） | $-10$ 共振（1000 / 2000 / $\eta_{\mathrm{res}}$） |
| :---: | :---: | :---: | :---: | :---: |
| $0.75$ | $0.0775\ /\ 0.0774$ | $0.0718$ | $0.1004\ /\ 0.1109\ /\ 0.0946\text{–}0.0998$ | $0.0818\ /\ 0.0812\ /\ 0.0852$ |
| **$2.00$** | $0.1516\ /\ 0.1517$ | $0.1466$ | **$0.1800\ /\ 0.1951$** / $0.1755\text{–}0.1814$ | $0.1781\ /\ 0.1800\ /\ 0.1868$ |
| **$2.54$** | **$0.1545\ /\ 0.1547$** | **$0.1538\text{–}0.1541$** | $0.1733\ /\ 0.1856\ /\ 0.1729\text{–}0.1756$ | $0.1958\ /\ 0.1999\ /\ 0.2063$ |
| **$3.00$** | $0.1453\ /\ 0.1457$ | $0.1490\text{–}0.1494$ | $0.1543\ /\ 0.1634\ /\ 0.1568\text{–}0.1573$ | **$0.1990\ /\ 0.2050$** / **$0.2108$** |
| $4.00$ | $0.1041\ /\ 0.1048$ | $0.1153\text{–}0.1159$ | $0.0966\ /\ 0.1004\ /\ 0.0981\text{–}0.1043$ | $0.1756\ /\ 0.1846\ /\ 0.1887$ |
| $6.00$ | $0.0276\ /\ 0.0283$ | $0.0365\text{–}0.0369$ | $0.0178\ /\ 0.0200\ /\ 0.0187\text{–}0.0247$ | $0.0817\ /\ 0.0887\ /\ 0.0906$ |

### 6.2 开放谱比 $\mathcal{R}_s$ 与竞争相图

记静盘外缘长、短波水平速度之比为 $\mathcal{R}_s\equiv U_{s,\mathrm{long}}/U_{s,\mathrm{short}}$；等母涡动能下的自然值记为 $\mathcal{R}_{s,\mathrm{NL}}$（主基准 $n_f=-8$ 为 $4.43\text{–}4.53$，明细见附录表 B3）。定义 $\mathcal{R}_s=1$ 时的锚点高度

$$
h^*_U \equiv h^*_{\mathrm{NL}}\,\mathcal{R}_{s,\mathrm{NL}}, \qquad h^*(\mathcal{R}_s) = \frac{h^*_U}{\mathcal{R}_s}.
$$

母涡构型的差异主要进入 $\mathcal{R}_s$：倾角由 $\pm 16^\circ$ 转至 $\pm 74^\circ$、或 27 组母涡参数扫描中，$\mathcal{R}_{s,\mathrm{NL}}\in[4.35,7.14]$，而 $h^*_U$ 只变化 $1.38\text{–}1.85\times$（附录 B.2）。

确定真实湍流静盘中的 $\mathcal{R}_s$ 需要三维湍流边界层的多点四阶时空统计，超出层流转捩与感受性理论的范畴；正如经典边界层感受性研究只提供“外场输入 $\to$ 本征模态幅值”的传递函数，本文不引入额外的唯象湍流频谱闭合，而是将 $\mathcal{R}_s\in[10^{-2},10^2]$ 保留为开放横坐标轴。从运动学上看，多普勒关系 $\omega_{\mathrm{lab}}=\omega+n$ 决定了散射长波在静止静盘系中属低频大尺度扰动（$\omega_{\mathrm{lab}}=0\text{–}-3$），而直接短波属高频小尺度扰动（$\omega_{\mathrm{lab}}=+24$），即便在等动能母涡基准下，各通道亦自然给出 $\mathcal{R}_{s,\mathrm{NL}}\in[4.4,10.1]$（主基准 $4.43\text{–}4.53$）。图 15 仅以灰带标出该等母涡自然谱比区，给出从任意静盘外缘谱比到临界粗糙高度的通用分界相图；表 10 按 $\delta_{\mathrm{ref}}=500\,\mu\mathrm{m}$ 给出物理尺寸。

![图 15 静盘外缘长短波谱比与临界粗糙高度平面中的行进波激发通道竞争分界相图](figs/fig14_dominance_regime_map.png)

**图 15：以开放静盘外缘谱比 $\mathcal{R}_s=\lvert U_{s,\mathrm{long}}\rvert/\lvert U_{s,\mathrm{short}}\rvert$ 为横轴、实际表面粗糙高度 $h/\delta$（右轴对应 $\delta=500\,\mu\mathrm{m}$ 微米高度）为纵轴的行进波激发通道竞争分界相图。**（a）周向周期环阵（$c=3.0\delta$）；（b）单颗孤立三维圆凸起（最敏感半宽 $c_{\mathrm{opt}}$）。斜线给出两路径打平的临界分界线 $h=h^*(\mathcal{R}_s)=h^*_U/\mathcal{R}_s$，斜线上方（$h>h^*$，实际凸起高于门槛）为“微粗糙散射行进波占优”区，下方（$h<h^*$，实际表面更光滑）为“光滑直接穿透占优”区；分别绘出 $Re_h=1000$（冷色）与 $2000$（暖色）下的 $n_f=-8$ 亚临界（实线）、$n_f=-11$ 惯性波对准（点划线）及 $n_f=-10$ 三波共振（虚线）三条通道；竖向浅灰带标示等动能母涡自然谱比区 $\mathcal{R}_{s,\mathrm{NL}}\in[4.4,10.1]$（竖点线为主基准 $4.43$），顶部深灰区为线性微粗糙上限 $h/\delta>0.1$，水平琥珀/青绿点线分别为机加工（$5\,\mu\mathrm{m}$）与抛光（$0.1\,\mu\mathrm{m}$）工程参考粗糙度。该相图仅比较两条行进波通道，不含 $O(\epsilon_h)$ 定常涡竞争（边界见第 6.3 节）。

**表 10：两类三维粗糙在最敏感宽度处的代表通道临界高度（$\delta_{\mathrm{ref}}=500\,\mu\mathrm{m}$）**

| 构型 | $Re_h$ | 通道 | $c_{\mathrm{opt}}/\delta$ | $h^*_U/\delta$ | $\mathcal{R}_s=1$ | $\mathcal{R}_{s,\mathrm{NL}}$ | $\mathcal{R}_s=10$ |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| 周期环阵 | $1000$ | $-8$ | $2.54$ | $2.696\times 10^{-3}$ | $1.35\,\mu\mathrm{m}$ | $0.30\,\mu\mathrm{m}$ | $0.13\,\mu\mathrm{m}$ |
| 周期环阵 | $2000$ | $-8$ | $2.54$ | $1.665\times 10^{-5}$ | $0.0083\,\mu\mathrm{m}$ | $0.0018\,\mu\mathrm{m}$ | $<1\,\mathrm{nm}$ |
| 周期环阵 | $1000$ | $-11$ | $2.54$ | $1.015\text{–}1.772\times 10^{-3}$ | $0.51\text{–}0.89\,\mu\mathrm{m}$ | $0.066\text{–}0.089\,\mu\mathrm{m}$ | $0.051\text{–}0.089\,\mu\mathrm{m}$ |
| 周期环阵 | $2000$ | $-11$ | $2.54$ | $4.127\text{–}6.797\times 10^{-6}$ | $0.0021\text{–}0.0034\,\mu\mathrm{m}$ | $<1\,\mathrm{nm}$ | $<1\,\mathrm{nm}$ |
| 孤立 3D 凸起 | $1000$ | $-8$ | $3.52$ | $3.473\times 10^{-1}$ | $173.6\,\mu\mathrm{m}$（超线性区） | $39.2\,\mu\mathrm{m}$ | $17.4\,\mu\mathrm{m}$ |
| 孤立 3D 凸起 | $2000$ | $-8$ | $3.52$ | $2.141\times 10^{-3}$ | $1.07\,\mu\mathrm{m}$ | $0.24\,\mu\mathrm{m}$ | $0.11\,\mu\mathrm{m}$ |
| 孤立 3D 凸起 | $1000$ | $-11$ | $3.50$ | $1.320\text{–}2.306\times 10^{-1}$ | $66.0\text{–}115.3\,\mu\mathrm{m}$ | $8.6\text{–}11.6\,\mu\mathrm{m}$ | $6.6\text{–}11.5\,\mu\mathrm{m}$ |
| 孤立 3D 凸起 | $2000$ | $-11$ | $3.51$ | $5.361\text{–}8.829\times 10^{-4}$ | $0.27\text{–}0.44\,\mu\mathrm{m}$ | $0.034\text{–}0.044\,\mu\mathrm{m}$ | $0.027\text{–}0.044\,\mu\mathrm{m}$ |

*(注：三波锁相共振通道 $n_f=-10$ 受超临界尾迹波数 $\alpha_h\approx 0.338/\delta$ 控制，给出更低的临界高度上界：在 $Re_h=1000/2000$ 下，周期环阵 $c_{\mathrm{opt}}=2.96\delta$ 对应 $h^*_U/\delta=6.137\times 10^{-5}\ /\ 1.104\times 10^{-6}$（二维 HLNS $c=3.0\delta$ 实测为 $6.497\times 10^{-5}\ /\ 1.137\times 10^{-6}$，$\mathcal{R}_{s,\mathrm{NL}}$ 处 $5.1\,\mathrm{nm}\ /\ <1\,\mathrm{nm}$），孤立 3D 凸起 $c_{\mathrm{opt}}=4.06\delta$ 对应 $h^*_U/\delta=6.929\times 10^{-3}\ /\ 1.244\times 10^{-4}$（$\mathcal{R}_{s,\mathrm{NL}}$ 处 $0.54\,\mu\mathrm{m}\ /\ 0.0095\,\mu\mathrm{m}$；$c=4.0\delta$ 实测投影 $0.58\,\mu\mathrm{m}\ /\ 0.0097\,\mu\mathrm{m}$）。一阶壁面展开适用于 $h/\delta\lesssim 0.1$，图 14、15 以灰影标出其外区域。$<1\,\mathrm{nm}$ 条目表示直接穿透已弱至 $2.21\times 10^{-9}$，只要表面存在相应周期起伏分量，散射即超过直接穿透；不表示把连续介质模型用于亚纳米尺度。)*

### 6.3 相图的两条物理边界

相图只比较两条**行进波**通道。下面两项计算给出它的适用边界。

**（a）端到端绝对增益：直接路径何时可单独起作用。** 将局部增长率从 $r_*=348\delta$ 积分到 $r=500\delta<r_{\mathrm{abs}}$，得 $\mathrm{e}^{\Delta N}\approx 337\text{–}360$，进而得到从静盘外缘速度 $U_s$ 到下游模态峰速的线性增益（表 11）。

**表 11：目标模态 $(16,8)$ 至 $r=500\delta$ 的端到端线性增益（粗糙 $h/\delta=10^{-3}$）**

| $Re_h$ | $H_c/\delta$ | $\Delta N_{348\to 500}$（$N_{\mathrm{tot}}$） | 光滑直接增益 | 环阵散射（$c=2.54\delta$）$n_f=-8$ / $-11$ 宽环带 | 孤立 3D 凸起（$c=3.52\delta$，$n_f=-8$） |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $1000$（2D） | $22.8$ | $5.89\ (6.43)$，$\mathrm{e}^{\Delta N}=360.3$ | **$1.395\times 10^{-1}$** | $5.176\times 10^{-2}\ /\ 1.446\times 10^{-1}$ | $4.019\times 10^{-4}$ |
| $2000$（2D） | $35.9$ | $5.82\ (6.36)$，$\mathrm{e}^{\Delta N}=337.7$ | **$2.817\times 10^{-4}$** | $1.692\times 10^{-2}\ /\ 6.797\times 10^{-2}$ | $1.316\times 10^{-4}$ |
| $3000$（由 2000 按 1D 标度） | $46.0$ | $5.82\ (6.36)$，$\mathrm{e}^{\Delta N}=337.1$ | **$3.173\times 10^{-6}$** | $1.444\times 10^{-2}\ /\ \text{—}$ | $1.123\times 10^{-4}$ |

- **窄盘隙（$Re_h\le 1000$）**：直接增益 $0.140$，静盘外缘短波分量足够时，光滑转盘（$h=0$）也能在下游放大出有限幅值行进波。
- **宽盘隙（$Re_h\ge 2000$）**：直接增益降至 $2.82\times 10^{-4}$（2000）与 $3.17\times 10^{-6}$（3000）。对 Itoh et al. (1992) 的 $G=0.08,\ Re_R=10^6$ 工况（$Re_h=G^2Re_R=6400$，$H_c\approx 71\delta$），Poincaré 因子 $\operatorname{sech}(mH_c)\sim 10^{-15}$。此时若行进波来自对岸静盘扰动的跨核传递（而非端壁回流等其他途径），长波穿核加近壁散射是唯一量级可观的通道。

**（b）一阶 $O(\epsilon_h)$ 定常横流涡竞争：单波数第二分支衰减 vs 宽谱多模接力。** 第 4 节最强的两个散射通道需要 $n_h=26$（$-10$ 共振）与 $n_h=27$（$-11$ 惯性波），两者均略高于定常中性鼻尖（$\approx 25$）。为厘清超临界定常尾迹是否掩盖散射行进波，我们对周期粗糙环阵（$c=2.54\delta$，$n_h=24,26,27$，$N_z=72$；数据 [periodic_ring_stat_vs_trav.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/jfm_audit_supplements/periodic_ring_stat_vs_trav.csv)）与孤立三维凸起（$c=3.52\delta$，$n_h\in[20,44]$）分别直算一阶定常涡并与二阶散射行进波 $(16,8)$ 对比（表 12）。

**表 12：周期环阵（$c=2.54\delta,\ N_z=72$）与孤立 3D 凸起（$c=3.52\delta$）一阶定常涡 vs 二阶散射行进波（$Re_h=1000$，统一 WKB 口径）**

| 粗糙构型与通道 | 站位 $r/\delta$ | $n_h$（峰值模数） | 定常峰速 / $(h/\delta)$ | $(16,8)$ 幅值 / $[(h/\delta)U_{s,\mathrm{long}}]$ | 追平所需 $U_{s,\mathrm{long}}^{\mathrm{crit}}$（占 $\Omega r$） |
| :--- | :---: | :---: | :---: | :---: | :---: |
| 周期环阵（亚临界，$-8$） | $348\to 400\to 450\to 500$ | $24$（单波数） | $42.41\to 4.23\to 2.69\to 1.40$ | $0.16\to 0.83\to 6.80\to 58.27$ | $262.1\ (75.3\%)\to 5.07\ (1.27\%)\to 0.40\ (0.088\%)\to \mathbf{0.024\ (0.0048\%)}$ |
| 周期环阵（共振，$-10$） | $348\to 400\to 450\to 500$ | $26$（峰值 $74.09 @ 378\delta$） | $68.66\to 68.25\to 28.93\to 13.34$ | $5.65\to 29.07\to 237.4\to 2033.3$ | $12.16\ (3.49\%)\to 2.35\ (0.59\%)\to 0.12\ (0.027\%)\to \mathbf{0.0066\ (0.0013\%)}$ |
| 周期环阵（惯性对准，$-11$） | $348\to 400\to 450\to 500$ | $27$（峰值 $144.7 @ 408.5\delta$） | $81.65\to 142.9\to 109.3\to 50.37$ | $0.61\to 3.12\to 25.46\to 218.1$ | $134.8\ (38.7\%)\to 45.8\ (11.5\%)\to 4.29\ (0.95\%)\to \mathbf{0.231\ (0.046\%)}$ |
| 周期环阵（惯性宽环，$-11$） | $348\to 400\to 450\to 500$ | $27$（峰值 $144.7 @ 408.5\delta$） | $81.65\to 142.9\to 109.3\to 50.37$ | $0.42\to 2.17\to 17.74\to 152.0$ | $193.4\ (55.6\%)\to 65.8\ (16.4\%)\to 6.16\ (1.37\%)\to \mathbf{0.331\ (0.066\%)}$ |
| 孤立 3D 凸起（$-8$ / $-11$） | $348\to 400\to 450\to 500$ | $28\to 31\to 34\to 37$（宽谱） | $0.708\to 4.17\to 42.35\to \mathbf{635.9}$ | $-8$: $1.1\times 10^{-3}\to 0.402$<br>$-11$: $3.1\times 10^{-3}\to 1.122$ | $-8$: $634.6\ (182\%)\to \mathbf{1584\ (317\%)}$<br>$-11$: $227.1\ (65.3\%)\to \mathbf{566.8\ (113\%)}$ |

*(注：周期环阵表中 $(16,8)$ 幅值为 WKB 口径，与直接读取二维流场转盘层 $\lvert v\rvert$ 峰值在 $450\text{–}500\delta$ 相差不超过 $7\%$，如惯性波通道在 $500\delta$ 直接二维读取为 $0.045\%\text{–}0.064\%\,\Omega r$；在 $Re_h=2000$ 宽盘隙下，周期环阵于 $r=500\delta$ 的追平阈值同样保持在 $0.014\%$（$n_h=24$）、$0.011\%$（$n_h=26$）与 $0.103\%\text{–}0.136\%\,\Omega r$（$n_h=27$）。)*

表 12 给出三类粗糙机制的分界：
1. **周向亚临界粗糙（$n_h\le 24$）**：一阶定常尾迹在离开凸起（$r>323\delta$）后全盘单调衰减，$r=500\delta$ 时增益仅 $1.40$，追平阈值低至 $0.0048\%\,\Omega r$（$Re_h=2000$ 为 $0.014\%\,\Omega r$）；粗糙元起纯保频波数转换作用，二阶散射行进波是唯一向下游指数放大的不稳定模态。
2. **弱超临界但受第二分支截止的周期环阵（$n_h=26,27$）**：由于惯性波导通窗要求 $n_h\approx n_{\mathrm{out}}+\omega/(1-K)\approx 27.6$，此类通道天然匹配略超临界的单波数环阵。但它**只含单一谐波 $n_h$，没有更高波数谐波接力**：定常涡仅在中游有限区间微弱放大（$n_h=26$ 在 $378\delta$ 达峰 $74.09$，$n_h=27$ 在 $408.5\delta$ 达峰 $144.7$），越过第二分支后即转入空间衰减（至 $500\delta$ 分别回落至 $13.34$ 与 $50.37$）。按当地盘缘速度 $\Omega r$ 换算，$n_h=27$ 在 $r=408.5\delta$ 处的定常峰值对应 $\lvert v_{\mathrm{stat,pk}}\rvert/(\Omega r)=(144.7/408.5)(h_{\mathrm{array}}/\delta)\approx 0.354\,(h_{\mathrm{array}}/\delta)$——对 $h_{\mathrm{array}}/\delta=10^{-3}$ 的微粗糙仅为 $0.035\%\,\Omega r$，在线性区中远不足以提前触发非线性二次失稳。与此同时散射行进波 $(16,8)$ 持续放大 $360\times$，形成**“中游共存 $\to$ 下游反超”**的交接——在惯性波通道 $n_h=27$ 中，追平所需静盘长波速度由 $r=400\delta$ 的 $11.5\%\text{–}16.4\%\,\Omega r$ 迅速降至 $r=450\delta$ 的 $0.95\%\text{–}1.37\%\,\Omega r$ 及 $r=500\delta$ 的 $0.046\%\text{–}0.066\%\,\Omega r$（$Re_h=2000$ 为 $0.103\%\text{–}0.136\%\,\Omega r$），下游线性幅值仍可由散射行进波主导。
3. **宽谱孤立三维凸起（$c=3.52\delta$，覆盖 $n_h\in[20,44]$）**：宽周向谱使不同波数定常涡沿半径接力接管峰值（$n_{h,\mathrm{peak}}=28\to 31\to 34\to 37$），至 $r=500\delta$ 单模增益达 $635.9$；而单颗凸起分给单个行进波的周向谱份额很小，追平所需 $U_{s,\mathrm{long}}^{\mathrm{crit}}>113\%\,\Omega r$ 超出物理上限。因此存在显著离散三维凸起时，线性阶段总幅值由一阶定常涡主导（Corke & Knasiak 1998；Imayama et al. 2014）。

---

## 第 7 节 结论与适用范围

### 7.1 主要结论

1. **旋转核心三态波导**：核心净厚翻倍（$22.8\to 46.0\delta$）时，直接短波在椭圆阻带内到达比下降 $15{,}300\times$（留数 $33{,}500\times$），非带内倏逝长波下降 $11.4\text{–}15.7\times$；落入逆转频带 $\lvert\sigma_{\mathrm{eff}}\rvert<2K$（$\Delta n_f=4K/(1-K)\approx 1.83$，$\omega=8$ 时为 $n_f=-11,-12$）的惯性波依靠 $J_z<0$ 的压力功跨核传能，到达比基本不变（$0.91\times$）。二维加窗波数谱在主载波处与一维理论一致，并显示非平行极点漂移造成的干涉谷。
2. **体积伴随散射与三类耦合态**：体积交叉源与 Type-I 伴随速度峰（$\zeta^\dagger=2.04\delta$）重叠，强于壁面滑移 $6.6\text{–}426\times$。亚临界局域散射（$165.0\times$）给出一阶标度基线；惯性波射线对准或宽环带源使下降比达 $253.6\text{–}264.6\times$；第二分支截断的三波共振给出最低临界高度。规律在站位扫描（$114\text{–}240\times$）与沿 Type-I 脊线的模态（$(22,4)$：$74.9\text{–}211.9\times$；$(14,10)$：$202.6\times$）中成立。
3. **极化秩坍缩与静盘湍流**：散射路径因核心极化筛选坍缩为盘隙无关的秩-1 标量增益（变化 $\le 1.3\%$）；直接路径因外缘混入增长的 Type-I 模态分量导致速度极化变化，需由秩-2 双分量矢量耦合描述（模长变化 $\le 2.3\%$）；冻结阶段二系数的样本外误差为 $11.4\%\text{–}15.2\%$。二维 Boussinesq 扰动涡黏下，`SA` 的 $h^*_{\mathrm{NL}}$ 降幅为 $147.9\text{–}151.9\times$；`ML` 中的向心定常 Bödewadt 模被扰动涡黏抑制 $3.0\times$ 后，降幅为 $422.4\times$。
4. **真实三维粗糙与边界**：72 组 HLNS 验证三态宽度律——$\eta_{\mathrm{flat}}$（$-8$ 宽源 $c_{\mathrm{opt}}=2.54\delta$ 环阵、$3.52\delta$ 孤立凸起）、$\eta_{\mathrm{core}}$（$-8$ 窄源左移至 $2.0\delta$）与 $\eta_{\mathrm{res}}$（$-10$ 尾迹共振右移至 $2.96\delta$ / $4.06\delta$）；保留静盘外缘谱比 $\mathcal{R}_s$ 为开放输入参数（等母涡自然基准 $\mathcal{R}_{s,\mathrm{NL}}\in[4.4,10.1]$）；端到端增益区分窄盘隙直接路径可行区与宽盘隙屏蔽区，定常涡计算区分亚临界纯转换（$n_h\le 24$）、第二分支截止的单波数环阵下游反超（$n_h=26,27$）以及宽谱孤立凸起多模接力定常涡主导（$c=3.52\delta$）三类工况边界。

### 7.2 适用范围

1. **渐近阶**：本文为线性感受性与对流起振阶段；$h^*$ 只比较两条行进波通道，不是绝对转捩判据。模态放大至基本流速度 $5\%\text{–}10\%$ 以上后需 NPSE 或 DNS。
2. **粗糙高度**：一阶壁面展开适用于 $h/\delta\lesssim 0.1$（Kurz & Kloker 2014），更高的凸起涉及局部分离与旁路转捩。
3. **静盘谱比**：$\mathcal{R}_s$ 未封闭；获得静盘双点四阶互谱后可与本文传递核卷积。
4. **几何与流态**：观测区位于 $r_{\mathrm{abs}}\approx 507\delta$ 上游；假设内区与外端壁回流隔离，且转盘层在激励与放大段保持层流。
5. **宽度律**：$\eta_{\mathrm{flat}}$、$\eta_{\mathrm{core}}$ 在 $c/\delta\in[0.75,6.0]$ 验证；更宽缓或非高斯粗糙需直接求解。

---

## 附录 A：基准校核、后处理诊断与收敛检验

### A.1 求解器与文献基准

**表 A1：基准校核汇总**

| 编号 | 内容 | 结果 | 脚本 / 报告 |
| :--- | :--- | :--- | :--- |
| B1 | $Re_h=1000$ 层流基流 vs `baseflow_Res1000.npz` | Newton 残差 $1.3\times 10^{-10}$；$G_c=0.31467$，$\Pi=-0.09792$；逐点差 $\le 7.3\times 10^{-11}$ | [validate_cavity_port.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/validate_cavity_port.jl)<br>[cavity_port_validation.md](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/cavity_port_validation/cavity_port_validation.md) |
| E1 / E5 | Zhang & Liu (2026) Table I（$Re_h=2000,R=330,\beta=0.0503,\bar\omega=8$）；$n=30$ 下中性点 $R_l=287.822$ | E1：$0.457945250-0.013718725\mathrm{i}$ vs $0.457945238-0.013718727\mathrm{i}$（差 $1.2\times 10^{-8}$）；E5：$\operatorname{Im}\alpha=-2.71\times 10^{-7}$ | 同上 |
| V1–V3 | 一维散射：双线性项一致性、复失谐收敛、网格收敛 | V1 $2.59\times 10^{-14}$；V2 $2.04\times 10^{-1}\to 2.30\times 10^{-4}$（$\lvert\delta\rvert=10^{-2}\to 10^{-5}$，一阶收敛）；V3 $N=99\to 249$ 一致至 6–7 位 | [validate_cavity_scattering.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/validate_cavity_scattering.jl)<br>[report.md](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/cavity_scattering_validation/report.md) |
| T1–T3 | 二维算子：局部极限 vs 一维、径向差分阶数、矩阵 vs 离散符号 | T1 $1.7\text{–}2.8\times 10^{-14}$；T2 阶数 $3.98\text{–}4.00$；T3 $2.2\text{–}5.8\times 10^{-15}$ | [validate_global_operator.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/validate_global_operator.jl)<br>[step1_consistency.md](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/global_check/step1_consistency.md) |
| Boussinesq | 二维扰动涡黏项：零涡黏恒等、非零 `SA` 涡黏 2D vs 离散符号 | $5.68\times 10^{-14}$；$2.44\times 10^{-13}$（动量）/ $1.23\times 10^{-14}$（连续） | [run_turb_2d_boussinesq_hlns.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/run_turb_2d_boussinesq_hlns.jl) |
| DNS | 双壁 `SA` vs Lygren & Andersson (2001)（$Re_h=160,R=632.5$） | $K=0.448$（DNS $0.432$）；周向摩擦速度比 $1.239$（$1.244$）；$F=0$ 于 $z=0.478$（$0.469$） | [compare_lygren2001.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/compare_lygren2001.jl)<br>[report.md](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/lygren2001_comparison/report.md) |

### A.2 折回平台与群延迟诊断

图 A1：越过激励近场后失配率降至 $1.5\%\text{–}5\%$，折回至 $r_*=348\delta$ 后伴随投影 $A_{\mathrm{adj}}$ 与最小二乘 $A_{\mathrm{fit}}$ 形成重合的平台。

![图 A1 目标 Type-I 模态纯度失配率检验、下游指数放大曲线与 WKB 逆向折回平坦提取平台](figs/fig04_postprocessing_pipeline.png)

**图 A1：二维全局 HLNS 目标 Type-I 模态后处理验证链（$Re_h=1000,\ n_f=-8,\ n_h=24$，灰带标示提取平台窗 $[396,420]\delta$）。**（a）转盘层内（$0<\zeta\le 6\delta$）最小二乘剖面失配率随半径演化：散射路径（红实线）与直接路径（蓝虚线）进入提取窗后均降至 $5\%$（水平点线）以下，在 $r=408\delta$ 处散射失配率为 $3.0\%$；（b）折回前下游指数放大对比：转盘层参考高度速度幅值 $\lvert\hat{v}_{\mathrm{scat}}\rvert$（蓝实线）与离散左伴随投影幅值 $\lvert c_{\mathrm{adj}}(r)\rvert$（红虚线）在平台窗内重合；（c）WKB 逆向折回至参考站 $r_*=348\delta$ 后的等效幅值，伴随投影 $\lvert A_{\mathrm{adj}}\rvert$（红实线）与最小二乘拟合 $\lvert A_{\mathrm{fit}}\rvert$（蓝虚线）在 $[396,420]\delta$ 内形成平坦重合平台（均值为 $2.21\times 10^{-4}$）。

图 A2：$n=-11$ 波包峰值由静盘侧 $r_{\mathrm{pk}}\approx 312\delta$ 移至转盘侧 $365\delta$（$Re_h=1000$）与 $328\delta$（$2000$），使 $r_*=330\delta$ 处单站比值 $T_h(2000)/T_h(1000)=1.165$，偏离一维的 $0.911$；在平顶窗下转入波数域后恢复为 $0.912$（图 6）。

![图 A2 光滑盘腔 n=-11 跨隙包络群延迟偏移、平顶余弦窗配置与单站物理传递比起伏诊断](figs/fig06_smooth_group_shift.png)

**图 A2：光滑盘腔惯性波包群延迟偏移与物理空间单站传递比起伏诊断（$r_*=330\delta,\ W_f=32\delta,\ \alpha_0\delta=0.10$）。**（a）$n=-11$ 通道归一化水平速度包络沿半径分布：静盘外缘包络峰值在 $r_{\mathrm{pk}}\approx 312\delta$（灰点线），斜穿核心后转盘外缘峰值偏移至 $365\delta$（$Re_h=1000$，深蓝实线）与 $328\delta$（$Re_h=2000$，红虚线），青绿点划线为波数谱分析所用平顶余弦窗 $W(r)$（浅灰带为平顶区 $[270,420]\delta$）；（b）物理空间单站幅值比 $T_h(r)=\lvert U_{h,r}\rvert/\lvert U_{h,s}\rvert$ 沿半径起伏（青绿为 $n=-11$，深蓝/暗红为 $n=-9$；实线 1000，虚线 2000），表明群延迟会扭曲单站比值，须通过加窗傅里叶变换转入波数域（图 6）测量真实跨隙传递率。

### A.3 网格与截断域收敛

**表 A2：直接路径 Chebyshev 收敛与统一窗交检**

| $Re_h$ | $(N_z,\Delta r/\delta)$ | 域 | 未知量 | 残差 | $\lvert A_{\mathrm{adj}}\rvert$ | $\lvert A_{\mathrm{fit}}\rvert$ | mismatch（窗首 / 尾） |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $1000$ | $(64,0.50)$ | $[220,460]$ | $124{,}035$ | $2.95\times 10^{-14}$ | $1.0316\times 10^{-6}$ | $1.0622\times 10^{-6}$ | $4.8\%\ /\ 1.6\%$ |
| **$1000$** | **$(72,0.25)$** | $[220,460]$ | $278{,}619$ | $4.56\times 10^{-14}$ | **$1.0320\times 10^{-6}$** | $1.0621\times 10^{-6}$ | $4.8\%\ /\ 1.6\%$ |
| $2000$ | $(64,0.50)$ | $[220,460]$ | $124{,}035$ | $2.22\times 10^{-14}$ | $2.5738\times 10^{-6}$ | $2.5540\times 10^{-6}$ | $0.6\%\ /\ 0.7\%$ |
| $2000$ | $(72,0.25)$ | $[220,460]$ | $278{,}619$ | $3.05\times 10^{-14}$ | $2.0263\times 10^{-8}$ | $1.9665\times 10^{-8}$ | $4.7\%\ /\ 1.6\%$ |
| $2000$ | $(80,0.50)$ | $[230,430]$ | $129{,}043$ | $2.15\times 10^{-13}$ | $8.2867\times 10^{-9}$ | $8.4245\times 10^{-9}$ | $9.3\%\ /\ 3.3\%$ |
| $2000$ | $(96,0.50)$ | $[230,430]$ | $154{,}691$ | $1.83\times 10^{-13}$ | $2.2272\times 10^{-9}$ | $2.8965\times 10^{-9}$ | $23.0\%\ /\ 11.5\%$ |
| $2000$ | $(112,0.50)$ | $[230,430]$ | $180{,}339$ | $5.53\times 10^{-13}$ | $2.2027\times 10^{-9}$ | $2.8671\times 10^{-9}$ | $23.1\%\ /\ 11.6\%$ |
| **$2000$** | **$(128,0.50)$** | $[230,430]$ | $205{,}987$ | $2.08\times 10^{-12}$ | **$2.2079\times 10^{-9}$** | $2.8738\times 10^{-9}$ | $23.1\%\ /\ 11.6\%$ |
| $1000$（窗 `[396,420]`） | $(72,0.50)$ | $[230,470]$ | $139{,}419$ | $4.58\times 10^{-14}$ | $1.0650\times 10^{-6}$ | $1.0539\times 10^{-6}$ | $1.1\%\ /\ 0.6\%$ |
| $2000$（窗 `[396,420]`） | $(112,0.50)$ | $[230,470]$ | $216{,}339$ | $4.85\times 10^{-13}$ | $2.2720\times 10^{-9}$ | $2.2219\times 10^{-9}$ | $5.4\%\ /\ 0.7\%$ |

$Re_h=2000$ 直接信号仅 $10^{-9}$ 量级，$N_z=64$ 时被 Chebyshev 截断余项掩盖，$N_z\ge 96$ 后收敛（112 与 128 差 $0.24\%$）。在 `[360,384]` 窗中模态刚起振，最小二乘失配率较高；扩域并在 `[396,420]` 窗提取后失配率降至 $5.4\%\to 0.7\%$，伴随与拟合差 $2.2\%$，降幅 $468.7\times$（与 $467.4\times$ 差 $0.3\%$）。

**表 A3：散射路径网格、海绵与亚 $507\delta$ 截断域检验（$\Delta r=0.5\delta$ 除注明）**

| 检验项 | $Re_h$ | $(N_z,\Delta r)$ | 域（无海绵上限） | $\lvert A_{\mathrm{scat}}\rvert$ | $h^*_{\mathrm{NL}}/\delta$ | 变化 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $n_f=-8$ 标准 | $1000$ | $(64,0.50)$ | $[180,550]\ (520)$ | $2.2071\times 10^{-4}$ | $4.6757\times 10^{-5}$ | $N_z=72$ 差 $0.008\%$ |
| 加宽出口海绵 | $1000$ | $(64,0.50)$ | $[180,550]\ (490)$ | $2.1980\times 10^{-4}$ | — | $-0.41\%$ |
| 亚绝对不稳定截断 | $1000$ | $(64,0.50)$ | $[180,490]\ (450)$ | $2.1789\times 10^{-4}$ | — | $-1.28\%$ |
| 同域轴向加密 | $1000$ | $(80,0.50)$ | $[180,490]\ (450)$ | $2.1788\times 10^{-4}$ | — | $-0.009\%$ |
| 同域径向加密 | $1000$ | $(64,0.25)$ | $[180,490]\ (450)$ | $2.1752\times 10^{-4}$ | — | $-0.17\%$ |
| $n_f=-11$ 截断 | $1000$ | $(64,0.50)$ | $[180,490]\ (450)$ | $4.0626\times 10^{-4}$ | — | $-0.16\%$ |
| $n_f=-8$ | $2000$ | $(64,0.50)$ | $[180,550]\ (520)$ | $8.2156\times 10^{-5}$ | $2.6875\times 10^{-7}$ | 粗网格 |
| $n_f=-8$ | $2000$ | $(72,0.50)$ | $[180,550]\ (520)$ | $7.7458\times 10^{-5}$ | $2.8505\times 10^{-7}$ | $6.07\%$ |
| $n_f=-8$ | $2000$ | $(84,0.50)$ | $[180,550]\ (520)$ | $7.8514\times 10^{-5}$ | $2.8122\times 10^{-7}$ | $1.35\%$ |
| **$n_f=-8$ 收敛值** | **$2000$** | **$(96,0.50)$** | $[180,550]\ (520)$ | **$7.7894\times 10^{-5}$** | **$2.8345\times 10^{-7}$** | $0.80\%$ |
| 四通道亚 $507\delta$ | $2000$ | $(72\to 84,0.50)$ | $[180,490]\ (450)$ | $7.7241\to 7.8294\times 10^{-5}$ | — | 与 $[180,550]$ 差 $0.05\%\text{–}0.28\%$ |

无海绵上限前移至 $450\delta$ 仅引起 $0.05\%\text{–}1.28\%$ 差异，结果不受绝对不稳定区与出口海绵影响；内边界需保持 $r_{\mathrm{in}}\le 180\delta$，以免截断静盘向心输运后再下穿核心的路径。

---

## 附录 B：湍流闭合、静盘外缘谱比与复现索引

### B.1 一维扰动涡黏开关与 `SA` 变体

**表 B1：一维准层流 vs Boussinesq 扰动算子（$Re_h=1000,\ R=330,\ n_f=-8$）**

| 基本流 | 扰动涡黏 | $\alpha_{\mathrm{I}}\delta$ | $K$ | $h^*_{\mathrm{NL}}/\delta$ | $h^*_U/\delta$ | $h^*_U$ 变化 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `laminar` | 否 | $0.4488-0.01460\mathrm{i}$ | $0.3147$ | $3.656\times 10^{-4}$ | $1.880\times 10^{-3}$ | — |
| `mixing_length` | 否 | $0.4414-0.01431\mathrm{i}$ | $0.2647$ | $8.942\times 10^{-4}$ | $7.834\times 10^{-3}$ | — |
| `mixing_length` | 是 | $0.4415-0.01423\mathrm{i}$ | $0.2647$ | $9.621\times 10^{-4}$ | $7.554\times 10^{-3}$ | $-3.6\%$ |
| `SA` | 否 | $0.4471-0.01461\mathrm{i}$ | $0.3068$ | $2.499\times 10^{-4}$ | $2.199\times 10^{-3}$ | — |
| `SA` | 是 | $0.4471-0.01459\mathrm{i}$ | $0.3068$ | $2.589\times 10^{-4}$ | $2.242\times 10^{-3}$ | $+2.0\%$ |

**表 B2：`SA` 闭合变体（$Re_h=1000,\ R=330$，单位径向体力）**

| 方案 | 设定 | $K$ | $\nu_t/\nu(0.5)$ | 转盘层 $\max\nu_t/\nu$ | $\alpha_n\delta$ | $\lvert\Lambda_{\mathrm{dir}}\rvert$ | $h^*/\delta\ (\alpha_f\delta=-0.1)$ |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `L` | 层流 | $0.3147$ | $0$ | $0$ | $0.4488-0.0146\mathrm{i}$ | $1.57\times 10^{-10}$ | $3.04\times 10^{-4}$ |
| `A` | 静盘 `SA` + 间歇限制（主闭合） | $0.3068$ | $0.073$ | $0.002$ | $0.4471-0.0146\mathrm{i}$ | $2.81\times 10^{-10}$ | $1.99\times 10^{-5}$ |
| `A2` | 双壁面间歇限制 | $0.3061$ | $0.052$ | $0.000$ | $0.4472-0.0147\mathrm{i}$ | $2.78\times 10^{-10}$ | $2.18\times 10^{-5}$ |
| `B0` | 标准剪切 `SA`，转盘侧关 | $0.3091$ | $5.547$ | $0.146$ | $0.4471-0.0109\mathrm{i}$ | $2.61\times 10^{-10}$ | $2.80\times 10^{-5}$ |
| `B` | `SA-R` 旋转修正，转盘侧关 | $0.3074$ | $4.663$ | $0.100$ | $0.4469-0.0116\mathrm{i}$ | $2.62\times 10^{-10}$ | $2.88\times 10^{-5}$ |
| `D` | 涡量源 `SA`，转盘侧关 | $0.3119$ | $6.536$ | $0.243$ | $0.4465-0.0091\mathrm{i}$ | $2.64\times 10^{-10}$ | $2.93\times 10^{-5}$ |
| `C` | 反例：转盘侧也开全湍流 | $0.4051$ | $9.966$ | $5.037$ | $0.4864+0.0827\mathrm{i}$（衰减） | $2.90\times 10^{-11}$ | $1.59\times 10^{-5}$ |

转盘保持层流的五个变体（`A, A2, B0, B, D`）激发留数差 $<8\%$；反例 `C` 的转盘层涡黏抹平横流拐点，Type-I 变为衰减模态。

### B.2 静盘外缘谱比与母涡参数扫描

**表 B3：静盘外缘速度与自然谱比（$N_z=96/72$）**

| $Re_h$ | 通道 | 倾角 | $U_{s,\mathrm{dir}}$ | $U_{s,\mathrm{inc}}$ | $\mathcal{R}_{s,\mathrm{NL}}$ | 源带 RMS 比 | $h^*_{\mathrm{NL}}/\delta$ | $h^*_U/\delta$ |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $1000$ | $-8$ | $\pm 16^\circ$ | $2.665\times 10^{-3}$ | $1.182\times 10^{-2}$ | $4.434$ | $4.841$ | $4.676\times 10^{-5}$ | $2.073\times 10^{-4}$ |
| $2000$ | $-8$ | $\pm 16^\circ$ | $2.647\times 10^{-3}$ | $1.198\times 10^{-2}$ | $4.527$ | $4.941$ | $2.835\times 10^{-7}$ | $1.283\times 10^{-6}$ |
| $1000$ | $-10$ | $\pm 16^\circ$ | $2.665\times 10^{-3}$ | $1.713\times 10^{-2}$ | $6.428$ | $6.604$ | $1.006\times 10^{-6}$ | $6.464\times 10^{-6}$ |
| $2000$ | $-10$ | $\pm 16^\circ$ | $2.647\times 10^{-3}$ | $1.734\times 10^{-2}$ | $6.550$ | $6.721$ | $1.779\times 10^{-8}$ | $1.165\times 10^{-7}$ |
| $1000$ | $-11$ 射线对准 | $\pm 16^\circ$ | $2.665\times 10^{-3}$ | $2.054\times 10^{-2}$ | $7.706$ | — | $1.013\times 10^{-5}$ | $7.803\times 10^{-5}$ |
| $2000$ | $-11$ 射线对准 | $\pm 16^\circ$ | $2.647\times 10^{-3}$ | $2.108\times 10^{-2}$ | $7.965$ | — | $3.993\times 10^{-8}$ | $3.180\times 10^{-7}$ |
| $1000$ | $-11$ 宽环带 | $\pm 16^\circ$ | $2.716\times 10^{-3}$ | $2.692\times 10^{-2}$ | $9.909$ | — | $1.376\times 10^{-5}$ | $1.363\times 10^{-4}$ |
| $2000$ | $-11$ 宽环带 | $\pm 16^\circ$ | $2.698\times 10^{-3}$ | $2.717\times 10^{-2}$ | $10.073$ | — | $5.200\times 10^{-8}$ | $5.237\times 10^{-7}$ |
| $1000$ | $-8$ | $\pm 74^\circ$ | $1.068\times 10^{-3}$ | $1.142\times 10^{-2}$ | $10.693$ | $11.665$ | $1.048\times 10^{-5}$ | $1.121\times 10^{-4}$ |

27 组母涡全因子扫描（周向波数偏移、径向波数偏移、涡核厚度 $\ell_s$；[supplement_jfm_audits.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/supplement_jfm_audits.jl) `--part2`，数据 [operator_and_triad_sensitivity.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/jfm_audit_supplements/operator_and_triad_sensitivity.csv)）给出 $\mathcal{R}_{s,\mathrm{NL}}\in[4.35,7.14]$；$\ell_s\le 1.6\delta$ 的 18 组中 $h^*_U$ 极差比 $1.38\times$；倾角 $\pm 16^\circ\to\pm 74^\circ$ 时 $h^*_U$ 变化 $1.85\times$。

### B.3 静盘湍流二维 HLNS 明细

**表 B4：静盘湍流平均流二维全局 HLNS 逐盘隙结果（$(16,8)$，$n_f=-8$，$n_h=24$）**

| 基流 / 站位 | 算子 / $Re_h$ | $K$ / $\max\nu_t/\nu$ | $\lvert A_{\mathrm{dir}}\rvert$ | $\lvert A_{\mathrm{scat}}\rvert$ | 体积/壁面 | $h^*_{\mathrm{NL}}/\delta$ | $h^*_U/\delta$ | 入射峰值（站位） |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `SA` $304$ | $+\nu_t'$ / $1000$ | $0.3099$ / $5.95$ | $1.745\times 10^{-6}$ | $3.150\times 10^{-4}$ | $11.38\times$ | $5.539\times 10^{-5}$ | $2.237\times 10^{-4}$ | $0.0405$（$296.0\delta$） |
| `SA` $304$ | $+\nu_t'$ / $2000$ | $0.3174$ / $6.30$ | $3.537\times 10^{-9}$ | $9.699\times 10^{-5}$ | $9.61\times$ | $3.646\times 10^{-7}$ | $7.233\times 10^{-7}$ | $0.0404$（$296.5\delta$） |
| `SA` $400$ | $+\nu_t'$ / $1000$ | $0.2983$ / $8.96$ | $1.950\times 10^{-6}$ | $3.240\times 10^{-4}$ | $12.28\times$ | $6.019\times 10^{-5}$ | $1.022\times 10^{-4}$ | $0.0378$（$298.0\delta$） |
| `SA` $400$ | $+\nu_t'$ / $2000$ | $0.3000$ / $9.97$ | $4.317\times 10^{-9}$ | $1.061\times 10^{-4}$ | $10.71\times$ | $4.069\times 10^{-7}$ | $7.157\times 10^{-7}$ | $0.0375$（$298.0\delta$） |
| `ML` $304$ | $\nu_t'=0$ / $1000$ | $0.2704$ / $2.47$ | $1.768\times 10^{-6}$ | $5.033\times 10^{-4}$ | $11.29\times$ | $3.514\times 10^{-5}$ | $1.325\times 10^{-2}$ | $4.377$（$259.5\delta$） |
| `ML` $304$ | $\nu_t'=0$ / $2000$ | $0.2807$ / $2.46$ | $3.818\times 10^{-9}$ | $2.330\times 10^{-3}$ | $10.27\times$ | $1.638\times 10^{-8}$ | $8.403\times 10^{-5}$ | $90.26$（$259.5\delta$） |
| `ML` $304$ | $+\nu_t'$ / $1000$ | $0.2704$ / $2.47$ | $1.784\times 10^{-6}$ | $1.298\times 10^{-3}$ | $9.81\times$ | $1.374\times 10^{-5}$ | $2.444\times 10^{-2}$ | $11.25$（$264.0\delta$） |
| `ML` $304$ | $+\nu_t'$ / $2000$ | $0.2807$ / $2.46$ | $4.551\times 10^{-9}$ | $1.399\times 10^{-3}$ | $9.96\times$ | $3.253\times 10^{-8}$ | $8.880\times 10^{-5}$ | $29.85$（$264.5\delta$） |

`SA` 准层流对照（$\nu_t'=0$）的逐盘隙数值见 [turbulent_2d_boussinesq_check.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/jfm_audit_supplements/turbulent_2d_boussinesq_check.csv)，其跨隙比值已列入正文表 8 括号内。

### B.4 复现命令

在 `/home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/rotor_stator_coupled_receptivity` 下依次运行：

```bash
# 0. 基准校核（表 A1）
/home/zhj/.juliaup/bin/julia --startup-file=no validate_cavity_port.jl
/home/zhj/.juliaup/bin/julia --startup-file=no validate_cavity_scattering.jl
/home/zhj/.juliaup/bin/julia --startup-file=no validate_global_operator.jl
/home/zhj/.juliaup/bin/julia --startup-file=no compare_lygren2001.jl

# 1. 基本流（图 2、表 1）
/home/zhj/.juliaup/bin/julia --startup-file=no validate_turbulent_baseflow.jl

# 2. 核心三态波导与光滑腔传递（第 3 节；图 4–6、A2；表 2–3；第 5.1 节表 7）
/home/zhj/.juliaup/bin/julia --startup-file=no compute_coupling_collapse.jl
/home/zhj/.juliaup/bin/julia --startup-file=no check_hlns_smooth_gap_transfer.jl --refined
/home/zhj/.juliaup/bin/julia --startup-file=no check_hlns_smooth_gap_transfer.jl --refined --predict-only

# 3. 二维全局竞争、收敛、多模态与边界（第 4、6.3 节；图 7–11、A1；表 4–6、11–12、A2–A3）
/home/zhj/.juliaup/bin/julia --startup-file=no compute_hlns_direct_vs_scattering.jl --direct-check
/home/zhj/.juliaup/bin/julia --startup-file=no compute_hlns_direct_vs_scattering.jl --refined
/home/zhj/.juliaup/bin/julia --startup-file=no compute_hlns_direct_vs_scattering.jl --reprocess
/home/zhj/.juliaup/bin/julia --startup-file=no run_re2000_nz_and_r0_audit.jl
/home/zhj/.juliaup/bin/julia --startup-file=no run_re2000_all_channels_nz72.jl
/home/zhj/.juliaup/bin/julia --startup-file=no run_jfm_multimode_supplement.jl
/home/zhj/.juliaup/bin/julia --startup-file=no run_rigorous_claims_supplement.jl
/home/zhj/.juliaup/bin/julia --startup-file=no run_periodic_ring_stat_vs_trav.jl --re 1000 --reset
/home/zhj/.juliaup/bin/julia --startup-file=no run_periodic_ring_stat_vs_trav.jl --re 2000
/home/zhj/.juliaup/bin/julia --startup-file=no export_jfm_modal_fields.jl
/home/zhj/.juliaup/bin/julia --startup-file=no export_inertial_2d_fields.jl

# 4. 静盘湍流（第 5.2 节、附录 B；图 13；表 8、B1–B4）
/home/zhj/.juliaup/bin/julia --startup-file=no compute_baseflow_sensitivity.jl
/home/zhj/.juliaup/bin/julia --startup-file=no compare_sa_variants.jl
/home/zhj/.juliaup/bin/julia --startup-file=no supplement_jfm_audits.jl
/home/zhj/.juliaup/bin/julia --startup-file=no supplement_jfm_audits.jl --part2
/home/zhj/.juliaup/bin/julia --startup-file=no run_turb_2d_boussinesq_hlns.jl

# 5. 三维粗糙宽度律与等外缘速度锚点（第 6.1–6.2 节；图 14–15；表 9–10）
/home/zhj/.juliaup/bin/julia --startup-file=no compute_hlns_roughness_closure.jl
/home/zhj/.juliaup/bin/julia --startup-file=no run_dense_bump_width_scan.jl

# 6. 全部图件（notes/figs/，共 17 张）
/home/zhj/miniforge3/envs/petsc-env/bin/python3 make_jfm_figs_part1.py
/home/zhj/miniforge3/envs/petsc-env/bin/python3 make_jfm_figs_part2.py
/home/zhj/miniforge3/envs/petsc-env/bin/python3 plot_inertial_2d_fields.py
```

**表 B5：图件、脚本与数据索引**

| 图号 | 章节 | 脚本 | 数据 | 图件文件 |
| :--- | :---: | :--- | :--- | :--- |
| 图 1–2 | 1.2、2.1 | [validate_turbulent_baseflow.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/validate_turbulent_baseflow.jl)<br>[make_jfm_figs_part1.py](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/make_jfm_figs_part1.py) | [table1_summary.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/turbulent_baseflow/table1_summary.csv)<br>[profiles_R330.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/turbulent_baseflow/profiles_R330.csv) | [fig01_cavity_schematic.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/notes/figs/fig01_cavity_schematic.png)<br>[fig02_baseflow_profiles.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/notes/figs/fig02_baseflow_profiles.png) |
| 图 3 | 2.3、2.5 | [CavityGlobal.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/CavityGlobal.jl)<br>[HLNSHelpers.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/HLNSHelpers.jl) | — | [fig03_perturbation_and_domain.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/notes/figs/fig03_perturbation_and_domain.png) |
| 图 4 | 3.1 | [compute_coupling_collapse.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/compute_coupling_collapse.jl)<br>[make_jfm_figs_part1.py](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/make_jfm_figs_part1.py) | [direct.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/coupling_collapse/direct.csv)<br>[scatter.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/coupling_collapse/scatter.csv) | [fig05b_core_waveguide_three_regimes.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/notes/figs/fig05b_core_waveguide_three_regimes.png) |
| 图 5–6 | 3.2–3.3 | [check_hlns_smooth_gap_transfer.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/check_hlns_smooth_gap_transfer.jl) | [prediction.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/hlns_smooth_gap/fine/prediction.csv)<br>[local_spectrum.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/hlns_smooth_gap/local/local_spectrum.csv)<br>[wavenumber_comparison.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/hlns_smooth_gap/wavenumber_comparison.csv) | [fig05_smooth_axial_profiles.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/notes/figs/fig05_smooth_axial_profiles.png)<br>[fig07_smooth_wavenumber_spectra.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/notes/figs/fig07_smooth_wavenumber_spectra.png) |
| 图 7–8 | 4.1–4.2 | [export_jfm_modal_fields.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/export_jfm_modal_fields.jl)<br>[make_jfm_figs_part2.py](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/make_jfm_figs_part2.py) | [re1000_n64_nf-8_2d_fields.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/hlns_direct_vs_scattering/modal_audit/re1000_n64_nf-8_2d_fields.csv)<br>[re2000_n96_nf-8_2d_fields.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/hlns_direct_vs_scattering/modal_audit/re2000_n96_nf-8_2d_fields.csv) | [fig08_cavity_2d_benchmark.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/notes/figs/fig08_cavity_2d_benchmark.png)<br>[fig09_nearwall_and_modal_profiles.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/notes/figs/fig09_nearwall_and_modal_profiles.png) |
| 图 9–10 | 4.3 | [export_inertial_2d_fields.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/export_inertial_2d_fields.jl)<br>[plot_inertial_2d_fields.py](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/plot_inertial_2d_fields.py) | [re1000_n64_nf-11_2d_fields.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/hlns_direct_vs_scattering/modal_audit/re1000_n64_nf-11_2d_fields.csv)<br>[re2000_n72_nf-11_2d_fields.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/hlns_direct_vs_scattering/modal_audit/re2000_n72_nf-11_2d_fields.csv) | [fig10_inertial_narrow_beams.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/notes/figs/fig10_inertial_narrow_beams.png)<br>[fig11_inertial_wide_ring.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/notes/figs/fig11_inertial_wide_ring.png) |
| 图 11 | 4.3–4.4 | [run_re2000_all_channels_nz72.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/run_re2000_all_channels_nz72.jl)<br>[run_jfm_multimode_supplement.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/run_jfm_multimode_supplement.jl) | [re2000_all_channels_converged.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/jfm_audit_supplements/re2000_all_channels_converged.csv)<br>[second_mode_2d_hlns.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/jfm_audit_supplements/second_mode_2d_hlns.csv)<br>[multimode_1d_ridge.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/jfm_audit_supplements/multimode_1d_ridge.csv)<br>[roughness_position_scan.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/jfm_audit_supplements/roughness_position_scan.csv) | [fig12_competition_and_multimode.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/notes/figs/fig12_competition_and_multimode.png) |
| 图 12–13 | 5.1–5.2 | [compute_coupling_collapse.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/compute_coupling_collapse.jl)<br>[compute_baseflow_sensitivity.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/compute_baseflow_sensitivity.jl)<br>[run_turb_2d_boussinesq_hlns.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/run_turb_2d_boussinesq_hlns.jl) | [scan.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/baseflow_sensitivity/scan.csv)<br>[turbulent_2d_boussinesq_check.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/jfm_audit_supplements/turbulent_2d_boussinesq_check.csv)<br>[turbulent_operator_audit.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/jfm_audit_supplements/turbulent_operator_audit.csv) | [fig15_two_stage_decoupling.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/notes/figs/fig15_two_stage_decoupling.png)<br>[fig16_turbulent_baseflow_check.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/notes/figs/fig16_turbulent_baseflow_check.png) |
| 图 14–15 | 6.1–6.3 | [run_dense_bump_width_scan.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/run_dense_bump_width_scan.jl)<br>[run_nf10_bump_width_scan.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/run_nf10_bump_width_scan.jl)<br>[compute_hlns_roughness_closure.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/compute_hlns_roughness_closure.jl)<br>[run_rigorous_claims_supplement.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/run_rigorous_claims_supplement.jl)<br>[run_periodic_ring_stat_vs_trav.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/run_periodic_ring_stat_vs_trav.jl) | [bump_dense_scan.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/hlns_roughness_closure/bump_dense_scan.csv)<br>[bump_dense_scan_nf-10.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/hlns_roughness_closure/bump_dense_scan_nf-10.csv)<br>[stator_edge_scaling.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/hlns_roughness_closure/stator_edge_scaling.csv)<br>[inertial_closure_nf-11.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/hlns_roughness_closure/inertial_closure_nf-11.csv)<br>[absolute_amplification_budget.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/jfm_audit_supplements/absolute_amplification_budget.csv)<br>[stationary_vs_travelling_3dbump.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/jfm_audit_supplements/stationary_vs_travelling_3dbump.csv)<br>[periodic_ring_stat_vs_trav.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/jfm_audit_supplements/periodic_ring_stat_vs_trav.csv) | [fig13_unmodulated_width_scaling.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/notes/figs/fig13_unmodulated_width_scaling.png)<br>[fig14_dominance_regime_map.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/notes/figs/fig14_dominance_regime_map.png) |
| 图 A1–A2 | 附录 A.2 | [export_jfm_modal_fields.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/export_jfm_modal_fields.jl)<br>[check_hlns_smooth_gap_transfer.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/check_hlns_smooth_gap_transfer.jl) | [direct_convergence.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/hlns_direct_vs_scattering/direct_convergence.csv)<br>[direct_re2000_extended_window.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/results/jfm_audit_supplements/direct_re2000_extended_window.csv) | [fig04_postprocessing_pipeline.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/notes/figs/fig04_postprocessing_pipeline.png)<br>[fig06_smooth_group_shift.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/notes/figs/fig06_smooth_group_shift.png) |
