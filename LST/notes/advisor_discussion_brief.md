# 转静子盘腔跨隙滤波与微粗糙散射感受性研究汇报稿（导师讨论详版）

> **使用说明（“主讲主线 + 追问备查”双层结构）**：  
> - **正文各节**：完整保留物理建模、核心控制方程、推导主干、全套 14 张结果图与 6 张定量汇总表（已剔除代码实现、网格差分模板与复算命令等程序细节），讨论时可按 **“一 $\to$ 二（概览）$\to$ 三至六（看图讲结果）$\to$ 七（敲定论文大纲）”** 选择性主讲（约 20–25 分钟）；  
> - **蓝色框注 `[!NOTE] 导师追问备查`**：专门汇集了每一章最可能被导师深入追问的**物理机制细节、假设合理性、参数敏感性与收敛性硬数据**，讨论现场遇到提问可随时低头查阅。

---

## 一、研究背景、核心物理悖论与主要贡献

### 1.1 科学问题：封闭转静子盘腔中行进横流波感受性的“双锁死悖论”
在高雷诺数封闭转静子盘腔的分离边界层流态（Batchelor 流态）中，上下两盘之间隔着一层以约 $0.313\Omega$ 角速度近似刚体旋转的无粘核心区。实验（Itoh et al. 1992; Schouveiler et al. 2001; Du et al. 2025）与模拟（Serre et al. 2004; Viazzo et al. 2012）揭示了一个显著的不对称失稳格局：
- **静盘边界层（Bödewadt 层，向心径向流入）**在较低半径处即已失稳并发展出多尺度非定常螺旋涡与湍流脉动，通过扰动二次对流非线性项（雷诺应力散度）持续向腔内辐射压力与速度波动；
- **转盘边界层（Ekman 层，离心径向流出）**在相当宽的中等半径区间（$r/\delta \approx 285\text{–}500$，位于绝对失稳临界半径 $R_c \approx 507$ 上游）仍保持层流，但对 **Type-I 高频行进横流波**（本文代表性目标模态：周向整波数 $n_{\mathrm{out}}=16$、随转盘旋转系无量纲频率 $\omega/\Omega = 8$）呈强对流不稳定，起振后沿下游指数放大并主导转捩。

由此引出一个关于转盘行进波初始激发（感受性，Receptivity）的尖锐矛盾：
1. **单靠转盘表面微粗糙元给不出非零频率**：加工车削纹理或孤立微尘颗粒固连在转盘上，在随转盘旋转系下严格定常（$\omega_h \equiv 0$），单独只能激发定常横流涡，**绝无可能产生 $\omega \neq 0$ 的行进波**；
2. **单靠静盘高频短波穿不过旋转核心区**：静盘层涡对虽能产生 $\omega = 8$ 的脉动，但上下两盘被厚达数十倍边界层尺度的旋转核心区隔开。

![图 1 转静子盘腔双路径感受性竞争与层流/静盘湍流基流剖面](figs/fig01_cavity_setup_and_paths.png)

### 1.2 两条跨隙感受性竞争路径（图 1a）
静盘 Bödewadt 层内的无散母涡对 $(\boldsymbol{u}_a,\boldsymbol{u}_b)$ 通过二阶雷诺应力源 $\boldsymbol{f}_{\mathrm{NL}} = -\nabla\cdot(\boldsymbol{u}_a\otimes\boldsymbol{u}_b + \boldsymbol{u}_b\otimes\boldsymbol{u}_a)$ 点亮转盘目标模态 $(n_{\mathrm{out}}=16,\ \omega=8)$，天然存在两条竞争通道：
1. **通道 ①：光滑直接跨隙路径（Direct smooth-wall path）**  
   静盘母涡对经**和频/和波数相互作用**直接合成同频同波数短波源 $(n_f = 16,\ \omega = 8,\ \alpha\delta \approx 0.494)$，不借助任何转盘粗糙元，硬穿旋转核心区直驱光滑转盘。**物理瓶颈**：旋转核心区对高频高波数扰动是一道严酷的指数衰减滤波器（$\propto \mathrm{e}^{-m H_c}$）。
2. **通道 ②：微粗糙双线性散射路径（Roughness-scattering path，两步接力旁路）**  
   - **第一棒（差频长波 / 惯性波低损穿核）**：静盘相近尺度涡对经**差频拍频**合成低阶长波（如弱倏逝慢波 $n_f=-8$ 或传播惯性波 $n_f=-11$，$\alpha_0\delta = 0.10$，频率同为 $\omega=8$），因水平波数极小乃至落入旋转流体惯性波导通带，高幅值贯穿整个盘隙抵达转盘层；
   - **第二棒（转盘层内双线性体积散射补齐波数）**：抵达转盘层的长波与转盘定常微粗糙元诱导的边界层定常尾迹 $(n_h = n_{\mathrm{out}}-n_f,\ \omega_h=0)$ 在转盘层内部发生二阶双线性对流相乘——频率守恒 $8+0=8$，周向波数相加 $n_f + n_h = 16$，径向波数相加 $\alpha_f + \kappa = \operatorname{Re}\alpha_{\mathrm{Type\text{-}I}}$，精准共振激发出下游指数放大的 Type-I 行进波。

### 1.3 研究推进主线与三大核心结论

```mermaid
flowchart LR
    M["第 二 部分：理论与数值框架<br/>旋转系 HLNS/LST + 无散雷诺应力源<br/>三步正则摄动 + 离散伴随折回"] --> A1["第一幕（论文 §3）：光滑腔跨隙滤波<br/>证实核心指数阻断短波、无损导通惯性波<br/>加窗波数谱消除群延迟失真"]
    M --> A2["第二幕（论文 §4）：2D 全局正面竞争<br/>Re_h=1000 vs 2000 全腔模态重构<br/>局部散射 / 圣安德鲁惯性波对准 / 三波共振"]
    A2 --> A3["第三幕（论文 §5）：真实 3D 光滑微粗糙元<br/>窄/宽双盘隙 HLNS 校验宽度律 c_opt<br/>(R_s, h*/δ) 主导相图与亚微米接管"]
    A3 --> A4["第四幕（论文 §6）：泛化性与湍流稳健性<br/>冻结 Re_h=1000 耦合的 1330 点样本外盲测<br/>静盘混合长/SA 基流与涡黏算子检验"]
```

- **结论 1（盘隙微增引发百倍级主导权翻转）**：盘隙雷诺数从 $Re_h=1000$（盘间距 $31.6\delta$）增至 $Re_h=2000$（$44.7\delta$，仅加宽 $41\%$），直接穿透幅值雪崩暴跌 **$467$ 倍**，使等母涡能量临界粗糙高度 $h^*_{\mathrm{NL}}/\delta$ 断崖下跌 **$174\text{–}265$ 倍**。
- **结论 2（无调制粗糙元最危险宽度与普适主导相图）**：导出并在 $Re_h=1000, 2000$ 双盘隙下经二维 HLNS 校验光滑单峰凸起的宽度选择律，给出周期环阵与单颗孤立三维圆凸起的最危险半宽分别为 **$2.54\delta$** 与 **$3.52\delta$**；在 $(\mathcal{R}_s, h^*/\delta)$ 相图上证明（按单周向模态 $n_{\mathrm{out}}=16$ 保守口径计）：**窄盘隙抛光盘可维持直接穿透主导，而宽盘隙下哪怕整张镜面盘上仅有唯一 1 颗 $0.03\text{–}0.22\,\mu\mathrm{m}$ 的亚微米孤立微凸起，也会全面跨入粗糙散射主导区**。
- **结论 3（跨隙到达 $\times$ 局部耦合严格样本外迁移与湍流闭合检验）**：揭示散射路径因旋转核心锁定到达极化而服从**秩-1 标量耦合**（跨 $Re_h=1000\to 3000$ 变化 $\le 1.3\%$），直接路径服从**秩-2 两分量耦合**（模长变化 $0.5\%\text{–}2.3\%$）；仅用层流 $Re_h=1000$ 标定并冻结耦合系数，对跨盘隙与跨基流共 **1330 组样本外工况在 10 个数量级跨度内实现零重拟合预测**（`Re_h=2000/3000/SA` 中位误差仅 **$11.4\%\text{–}15.2\%$**；`mixing_length` 基流下有效散射耦合存在 $O(2\text{–}3)$ 倍中等变化、样本外中位偏移 $62\%$，相对 $10^2\text{–}10^4$ 倍的跨隙到达量分离仍属次要因素）。

> [!NOTE]
> **导师追问备查 1：粗糙元本身在 $O(\epsilon_h)$ 阶就能直接激发定常横流涡（$\omega=0$），为什么本文专门对比 $O(\epsilon_s^2\epsilon_h)$ 散射行进波与 $O(\epsilon_s^2)$ 直接行进波？**  
> 1. **同阶无偏比较**：对于**行进波感受性问题（$\omega \neq 0$）**，直接路径与散射路径同阶正比于静盘脉动强度平方 $O(\epsilon_s^2)$，两者的打平临界高度 $h^*$ 与未知的静盘绝对湍流幅值 $\epsilon_s$ 严格无关，仅由盘腔内禀传递算子决定；  
> 2. **转静盘腔的高脉动环境与增长率优势**：不同于高空低湍流度后掠翼（定常涡常主导转捩），封闭转静腔内静盘已处于强非定常/湍流态（背景脉动 $\epsilon_s$ 显著），且旋转盘上行进 Type-I 波的最大空间增长率远高于定常横流涡；在亚临界微粗糙（如 $n_h=24$ 或亚微米抛光盘）下定常涡自身空间衰减或幅值极微，行进波直接主导转捩；而在超临界粗糙（如 $n_h=26$）下，本文揭示的 Craik 三波锁相共振恰好刻画了“定常涡先放大、随即向行进波非线性输能爆发”的接力过程。

---

## 二、理论建模与数值后处理方法

### 2.1 随转盘旋转系无量纲标度与基流闭合
全程统一采用随转盘以角速度 $\Omega$ 同步旋转的柱坐标系 $(r,\theta,\zeta)$，唯一特征长度取转盘 Ekman 层厚度 $\delta = \sqrt{\nu/\Omega}$，间隙雷诺数与无量纲盘间距满足：

$$
\delta = \sqrt{\frac{\nu}{\Omega}}, \qquad Re_h = \frac{\Omega\tilde{H}^2}{\nu}, \qquad Z \equiv \frac{\tilde{H}}{\delta} = \sqrt{Re_h}, \qquad R \equiv \frac{\tilde{r}}{\delta}.
$$

速度以 $\Omega\delta$ 无量纲化，频率以 $\Omega$ 无量纲化，单频单周向谐波记为 $\tilde{\boldsymbol{q}}(r,\theta,\zeta,t) = \boldsymbol{q}(r,\zeta)\mathrm{e}^{\mathrm{i}(n\theta - \omega t)}$。在大长径比盘腔内部，定常轴对称基流满足冯·卡门—Batchelor 相似形式 $U_r = r F(z),\ U_\theta = r G_R(z) \equiv r[G(z)-1],\ U_z = H(z)$（$z = \zeta/Z \in [0,1]$）：

$$
\frac{1}{Re_h}(\mu_e F')' - \frac{H}{\sqrt{Re_h}}F' + G^2 - F^2 + \Pi = 0, \qquad
\frac{1}{Re_h}(\mu_e G')' - \frac{H}{\sqrt{Re_h}}G' - 2FG = 0, \qquad
H' + 2\sqrt{Re_h}\,F = 0,
$$

配无滑移无穿透边界 $F(0)=F(1)=0,\ G(0)=1,\ G(1)=0,\ H(0)=H(1)=0$（图 1b, c，表 1）：
- **纯层流基流（`laminar`，$\mu_e \equiv 1$）**：无穷盘三维不可压 N–S 方程的**精确相似解**，用于全部二维全局 HLNS 主算例以纯粹隔离跨隙滤波与散射物理；
- **静盘湍流平均基流（`mixing_length` 与 `SA`，$\mu_e = 1 + \nu_t/\nu$）**：零人工调参求解静盘层涡黏分布（保持核心与转捩前转盘层 $\nu_t=0$）。因 $\nu_t/\nu \propto R$ 引入约 $16.7\%$ 的径向非相似慢变项，严格定位用于第四幕一维局部冻结敏感性检验。

**表 1：层流与静盘湍流基流几何及动力学特征量（转盘外缘 $\zeta_r$ 与静盘外缘 $\zeta_s$ 由角速度极值精确定义）**

| 基流模型与工况 | 盘间距 $Z=\tilde{H}/\delta$ | 核心旋转比 $K$ | 转盘外缘 $\zeta_r/\delta$ | 静盘外缘距壁 $(Z-\zeta_s)/\delta$ | 核心净厚 $H_c = (\zeta_s-\zeta_r)/\delta$ | 全场 $\max(\nu_t/\nu)$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `laminar`, $Re_h=1000$ | $31.62$ | $0.3147$ | $3.93$ | $4.89$ | **$22.80$** | $0$ |
| `laminar`, $Re_h=2000$ | $44.72$ | $0.3126$ | $3.91$ | $4.89$ | **$35.92$** | $0$ |
| `laminar`, $Re_h=3000$ | $54.77$ | $0.3130$ | $3.92$ | $4.89$ | **$45.96$** | $0$ |
| `mixing_length`, $Re_h=1000,\ R=330$ | $31.62$ | $0.2647$ | $4.14$ | $7.47$ | **$20.01$** | $2.72$ |
| `SA`, $Re_h=1000,\ R=330$ | $31.62$ | $0.3068$ | $3.95$ | $8.57$ | **$19.10$** | $6.81$ |

### 2.2 二维谐波线性化 N–S 算子（HLNS）与一维局部稳定性矩阵束（LST）
将总瞬时场拆为基流与扰动 $\boldsymbol{Q}_{\mathrm{tot}} = \boldsymbol{Q}_0 + \tilde{\boldsymbol{q}}$ 代入不可压 N–S 方程，将全部线性项置于左端、精确二阶非线性对流项 $-(\tilde{\boldsymbol{u}}\cdot\nabla)\tilde{\boldsymbol{u}}$ 置于右端，对谐波 $(n,\omega)$ 得到椭圆型二维全局 HLNS 算子 $\mathcal{L}_{\mathrm{HLNS}}(n,\omega)\boldsymbol{q} = [\boldsymbol{f}; 0]$：

$$
\begin{aligned}
\mathcal{D}u + F u + r F_\zeta w - 2(1 + G_R)v + \partial_r p - \big(\mathcal{L}_{\mathrm{vis}} u - r^{-2}u - 2\mathrm{i}n r^{-2}v\big) &= f_u, \\
\mathcal{D}v + 2(1 + G_R)u + r G_{R,\zeta} w + F v + \mathrm{i}n r^{-1}p - \big(\mathcal{L}_{\mathrm{vis}} v - r^{-2}v + 2\mathrm{i}n r^{-2}u\big) &= f_v, \\
\mathcal{D}w + H_\zeta w + \partial_\zeta p - \mathcal{L}_{\mathrm{vis}} w &= f_w, \qquad
\partial_r u + r^{-1}u + \mathrm{i}n r^{-1}v + \partial_\zeta w = 0,
\end{aligned}
$$

其中平流算子 $\mathcal{D} = -\mathrm{i}\omega + \sigma_{\mathrm{sp}}(r) + \mathrm{i}n G_R(\zeta) + r F(\zeta)\partial_r + H(\zeta)\partial_\zeta$，扩散算子 $\mathcal{L}_{\mathrm{vis}} = \partial_r^2 + r^{-1}\partial_r - n^2 r^{-2} + \partial_\zeta^2$。在固定半径 $r$ 处令 $\partial_r \to \mathrm{i}\alpha$，即退化为一维局部二次特征值问题 $[L_0(r;n,\omega) + \alpha L_1(r) + \alpha^2 L_2]\hat{\boldsymbol{q}}(\zeta) = \mathbf{0}$（因波因子为 $\mathrm{e}^{\mathrm{i}\alpha r}$，空间增长率为 $\gamma \equiv -\operatorname{Im}\alpha > 0$）。
- *(注：尽管边界层厚度 $\delta$ 全盘恒定，但因 ① 径向基流速度 $r F(\zeta)$ 随 $r$ 线性增大迫使临界层匹配波数 $\alpha_r \propto 1/r$ 减小、② 固定整模数 $n$ 下当地周向波数 $\beta = n/r$ 双曲线展宽、③ 当地雷诺数 $R=r$ 决定惯性剪切与黏性比值，本征值 $\alpha(r)$ 随半径显著演化。)*

### 2.3 双参数 $(\epsilon_s, \epsilon_h)$ 正则摄动展开与三步单向散射链（图 2a）
设静盘本底母涡特征幅值为 $\epsilon_s \ll 1$，转盘微粗糙元壁面 $\zeta_{\mathrm{wall}}(r,\theta) = \hat{h}(r)\mathrm{e}^{\mathrm{i}n_h\theta} + \text{c.c.}$（$\hat{h}(r) = \epsilon_h\tilde{h}(r),\ \epsilon_h = h_0/\delta \ll 1$）。由于左端完整保留有限 $Re_h$ 黏性项且 $h_0 \ll \delta$，总流场做双参数**正则摄动展开**：

$$
\boldsymbol{Q}_{\mathrm{tot}} = \boldsymbol{Q}_0 + \epsilon_s(\boldsymbol{q}_a\mathrm{e}^{\mathrm{i}\Theta_a} + \boldsymbol{q}_b\mathrm{e}^{\mathrm{i}\Theta_b}) + \epsilon_s^2\boldsymbol{q}_f\mathrm{e}^{\mathrm{i}\Theta_f} + \epsilon_h\boldsymbol{q}_h\mathrm{e}^{\mathrm{i}n_h\theta} + \epsilon_s^2\epsilon_h\boldsymbol{q}_{\mathrm{scat}}\mathrm{e}^{\mathrm{i}\Theta_{\mathrm{out}}} + \text{c.c.} + \cdots
$$

将真实起伏盘面无滑移条件 $\boldsymbol{U}_{\mathrm{tot}}(r,\theta,\zeta_{\mathrm{wall}},t)=\mathbf{0}$ 围绕光滑参考面 $\zeta=0$ 做一阶 Taylor 展开，按谐波阶次严格分离为三次调用同一光滑域求解器 $\mathcal{L}_{\mathrm{HLNS}}$（无需双向迭代，因反作用项高达 $O(\epsilon_s^3\epsilon_h^2)$）：

![图 2 粗糙壁面一阶 Taylor 搬移、三步单向求解链、全域海绵分区与谱—差分交错网格](figs/fig02_wall_taylor_and_grid.png)

1. **第 1 步 $O(\epsilon_s^2)$（静盘二次雷诺应力驱动跨隙场 $\boldsymbol{q}_f$，上下光滑无滑移）**：  
   由水平矢量流函数旋度 $\boldsymbol{u}_m = \nabla\times\boldsymbol{\Psi}_m$ 构造静盘 Bödewadt 层母涡波包对（自动恒满足不可压 $\nabla\cdot\boldsymbol{u}_m \equiv 0$、静盘无滑移且在转盘处衰减至 $10^{-85}$；标准螺旋倾角取实验值 $\pm 16^\circ$，涡核法向尺度固定为物理厚度 $\ell_s = 1.60\delta$），代入二阶对流源：
   $$
   \mathcal{L}_{\mathrm{HLNS}}(n_f,\ \omega)\,\boldsymbol{q}_f = \begin{bmatrix}\boldsymbol{f}_{\mathrm{NL}} \\ 0\end{bmatrix}, \qquad
   \boldsymbol{f}_{\mathrm{NL}} = -\big[(\boldsymbol{u}_a\cdot\nabla)\boldsymbol{u}_b + (\boldsymbol{u}_b\cdot\nabla)\boldsymbol{u}_a\big] = -\nabla\cdot(\boldsymbol{u}_a\otimes\boldsymbol{u}_b + \boldsymbol{u}_b\otimes\boldsymbol{u}_a).
   $$
   由 Gauss 散度定理可知该四极子源向腔内净注入动量恒为零；在**等母涡峰值动能（$\max_\zeta\|\boldsymbol{u}_{a,b}\|_2 = 1$）**下分别合成和频直接短波与差频拍频长波。
2. **第 2 步 $O(\epsilon_h)$（转盘微粗糙定常尾迹场 $\boldsymbol{q}_h$，内部无体积源）**：  
   $\mathcal{L}_{\mathrm{HLNS}}(n_h,\ 0)\,\boldsymbol{q}_h = \mathbf{0}$，由转盘基流剪切的一阶滑移边界驱动：$\boldsymbol{u}_h(r,0) = -\hat{h}(r)\,\partial_\zeta\boldsymbol{U}_0(r,0)$（物理上即为粗糙元对定常基本流的 $O(\epsilon_h)$ 一阶三维修正）。
3. **第 3 步 $O(\epsilon_s^2\epsilon_h)$（双线性散射目标场 $\boldsymbol{q}_{\mathrm{scat}}$，谐波 $n_{\mathrm{out}}=n_f+n_h,\ \omega$）**：  
   $$
   \mathcal{L}_{\mathrm{HLNS}}(n_f+n_h,\ \omega)\,\boldsymbol{q}_{\mathrm{scat}} = \begin{bmatrix}\boldsymbol{f}_{\mathrm{vol}} \\ 0\end{bmatrix}, \quad
   \boldsymbol{f}_{\mathrm{vol}} = -\big[(\boldsymbol{u}_h\cdot\nabla)\boldsymbol{u}_f + (\boldsymbol{u}_f\cdot\nabla)\boldsymbol{u}_h\big], \quad
   \boldsymbol{u}_{\mathrm{scat}}(r,0) = -\hat{h}(r)\,\partial_\zeta\boldsymbol{u}_f(r,0).
   $$
   利用算子线性性精确拆分为纯体积响应与纯壁面滑移响应 $\boldsymbol{q}_{\mathrm{scat}} \equiv \boldsymbol{q}_{\mathrm{vol}} + \boldsymbol{q}_{\mathrm{wall}}$。

### 2.4 旋转核心区的 Poincaré 低通滤波与圣安德鲁十字惯性波导通理论
在两边界层外缘之间的旋转核心区（$\zeta_r < \zeta < \zeta_s$，厚 $H_c$，刚体角速度比 $K$，科氏频率 $f = 2K$），定义核心平均多普勒内禀频率 $\sigma_{\mathrm{eff}} = \omega + n(1-K) - \alpha\overline{U}_{r,c}$。略去黏性与高阶曲率项后消去速度，核心压力满足二阶 **Poincaré 方程**：

$$
\frac{\mathrm{d}^2 P}{\mathrm{d}\zeta^2} = m^2 P, \qquad m^2 = k_h^2\,\frac{\sigma_{\mathrm{eff}}^2}{\sigma_{\mathrm{eff}}^2 - 4K^2}, \qquad k_h = \sqrt{\alpha^2 + \frac{n^2}{r^2}}.
$$

- **倏逝阻断区（$|\sigma_{\mathrm{eff}}| > 2K \implies m^2 > 0$，空间椭圆型方程）**：快于科氏恢复上限，满足转盘外缘近似不穿透条件 $P'(\zeta_r)\approx 0$ 的解为 $P(\zeta)=P(\zeta_r)\cosh[m(\zeta-\zeta_r)]$，跨隙透射比 $1/\cosh(m H_c) \approx 2\mathrm{e}^{-m H_c}$ 随核心加厚指数衰减（和频短波 $k_h$ 大，$m H_c \gg 1$ 雪崩归零；差频慢波 $k_h$ 小，衰减缓和）。
- **传播惯性波频带（$|\sigma_{\mathrm{eff}}| < 2K \implies m = \mathrm{i}\mu$ 纯虚数，空间双曲型波动方程）**：对任意行进波频率 $\omega>0$，恒存在中心在 $n_f\approx -\omega/(1-K)$、带宽为 **$\Delta n_f = \frac{4K}{1-K} \approx 1.83$** 的逆向整数周向模导通窗（$\omega=8$ 时为 $n_f=-11,-12$）。此时色散关系 $\sigma_{\mathrm{eff}}^2 = 4K^2 m_z^2/(k_h^2+m_z^2) = 4K^2\sin^2\theta_k$ 只锁定波矢倾角 $\theta_k$，扰动沿**圣安德鲁十字（St. Andrew's cross）实特征锥**斜向无损穿过核心，且群速度严格垂直于波矢（$\boldsymbol{c}_g \perp \boldsymbol{k}$，能流射线与等相位波峰线平行）：
  $$
  \left(\frac{\mathrm{d}r}{\mathrm{d}\zeta}\right)_{\mathrm{ray}} = \frac{c_{g,r}}{c_{g,z}} = -\frac{\alpha\,m_z}{k_h^2} \;\approx\; -\frac{m_z}{\alpha} = \left(\frac{\mathrm{d}r}{\mathrm{d}\zeta}\right)_{\mathrm{crest}}.
  $$

### 2.5 逐站离散伴随双正交提纯与 WKB 逆向折回定价（图 3）
全局 HLNS 解包含目标 Type-I 模态、核心区非模态长波谱尾背景与近场尾迹余波。在每一半径站 $r_i$ 将速度归一化于固定物理峰值高度 $\zeta_{\mathrm{norm}} = 1.51\delta$ 后，同步采用两种独立方法提取复模态幅值 $c(r_i)$：
1. **离散左伴随双正交投影（主方法）**：求解转置特征束 $\boldsymbol{y}^T(L_0 + \alpha L_1 + \alpha^2 L_2) = \mathbf{0}^T$（与连续物理伴随满足 $q^\dagger(\zeta_j) = \overline{y_j}/w_j$），利用精确双正交恒等式将一切非目标模态以 $10^{-16}$ 机器精度消零：
   $$
   c_{\mathrm{adj}}(r_i) = \frac{\boldsymbol{y}^T(L_1 + \alpha L_2)\boldsymbol{q}(r_i) - \mathrm{i}\,\boldsymbol{y}^T L_2\,\partial_r\boldsymbol{q}(r_i)}{\boldsymbol{y}^T(L_1 + 2\alpha L_2)\boldsymbol{x}}.
   $$
   逐站回乘当地归一化特征向量即可原位重构全腔纯 Type-I 二维物理场 $\boldsymbol{u}_{\mathrm{Type\text{-}I}}(r,\zeta) = c_{\mathrm{adj}}(r)\boldsymbol{\phi}(\zeta;r)$。
2. **转盘层最小二乘剖面拟合与纯度指标（校核方法）**：在 $0 < \zeta \le 6\delta$ 内拟合速度形状得 $c_{\mathrm{fit}}(r_i)$ 与残差失配率 `mismatch`（纯 Type-I 模态占转盘层总扰动动能百分比即为 $1 - \mathrm{mismatch}^2$）。
3. **WKB 空间积分折回平台**：在下游无源区乘回逆向因子除掉沿程指数增长，统一折算回参考站 $r_* = 348\delta$：
   $$
   A_{\mathrm{fold}}(r) \equiv c(r)\,\exp\!\left(-\mathrm{i}\int_{348}^r \alpha_{\mathrm{Type\text{-}I}}(r')\,\mathrm{d}r'\right).
   $$

![图 3 模态纯度失配率检验、折回前自然增长与 WKB 逆向折回干净平台](figs/fig03_postprocessing_pipeline.png)

> [!NOTE]
> **导师追问备查 2：网格收敛性、海绵无反射、Lingwood ($R_c \approx 507$) 排除与选点敏感性如何？**  
> 1. **离散格式**：轴向采用 $P_N\text{–}P_{N-2}$ Chebyshev 配点彻底根除伪压力零空间；径向采用四阶半格点交错差分，首尾配 $C^1$ 抛物线海绵阻尼层，复稀疏带状 LU 直接求解器相对残差达 $10^{-14}\sim 10^{-10}$；  
> 2. **散射路径双盘隙收敛、海绵截断与径向位置扫描**：① 窄盘隙 $Re_h=1000$ 在固定域 $[180,490]\delta$（无海绵上限 $450\delta < R_c\approx 507\delta$）中加密 $N_z: 64\to 80$ 幅值仅变 **$0.009\%$**，径向加密 $\Delta r: 0.50\to 0.25\delta$ 仅变 **$0.17\%$**；② 宽盘隙 $Re_h=2000$ 散射路径从常规 $N_z=64$（$8.22\times 10^{-5}$）加密至 $N_z=72,\ 84,\ 96$ 稳定收敛于 **$7.79\times 10^{-5}$**（$N_z\ge 72$ 各档差异 **$\le 0.80\%$**，$64\to 96$ 修正仅 $5.5\%$，对应盘隙骤降比由 $174\times$ 微调为 **$165\times$**）；③ 将标准域出口 $550\delta$ 前移截断至 $490\delta$ 或加宽海绵一倍，幅值仅变 **$0.007\%\text{–}1.28\%$**；④ 在 $r_0\in[290,330]\delta$ 跨度 $40\delta$ 范围内单独平移粗糙元贴片或同移源站，盘隙骤降比始终稳居 **$114\text{–}240$ 倍**（粗糙贴片跨过 $r\approx 301\delta$ 层内局部干涉节点时在 $[300,316]\delta$ 内稳定在 **$155\text{–}174$ 倍**），排除单站选点巧合；  
> 3. **宽盘隙超弱直接路径谱截断排雷**：在 $Re_h=2000$ 直接路径中，真穿透信号仅 $2.21\times 10^{-9}$，常规 $N_z=64$ 会残留 $2.57\times 10^{-6}$ 的 Chebyshev 谱截断伪尾迹；加密至 $N_z=96, 112, 128$ 后稳定收敛于 **$2.208\times 10^{-9}$**（$112$ 与 $128$ 仅差 $0.24\%$，见图 7b）。

---

## 三、第一幕结果：光滑盘腔跨隙传递、惯性波导通与加窗波数谱（论文 §3）

在光滑盘腔 $r_*=330\delta$（源半宽 $W_f=32\delta,\ \alpha_0\delta=0.10,\ \omega=8$）对比倏逝波代表 **$n=-9$**（核心平均多普勒比 $|\overline{\sigma}_{\mathrm{eff}}|/f = 2.59,\ 2.70 > 1$）与惯性波代表 **$n=-11$**（$|\overline{\sigma}_{\mathrm{eff}}|/f = 0.41,\ 0.50 < 1$）在 $Re_h=1000, 2000$ 下的跨隙响应（图 4、图 5、表 2）：

![图 4 光滑盘腔跨隙轴向速度幅值、展开相位与核心轴向压力功通量](figs/fig04_res_smooth_axial_profiles.png)

1. **轴向幅值、相位与负压力功铁证（图 4）**：
   - 倏逝波 $n=-9$ 穿核呈指数衰减且核心相位近乎水平锁定（无垂向行波分量），$Re_h=2000$ 较 $1000$ 再跌逾 $4$ 倍；
   - 惯性波 $n=-11$ 核心幅值平坦高企，$Re_h=2000$ 到达转盘外缘的幅值与 $1000$ 持平，相位跨越核心持续斜向偏转 $350^\circ\text{–}500^\circ$，且核心中下部呈现显著**负轴向压力功通量 $J_z = \frac{1}{2}\operatorname{Re}(\hat{p}\hat{w}^*) \approx -2\times 10^{-6} < 0$**（轴向由 $0$ 转盘指向 $1$ 静盘，$J_z<0$ 定量证实机械能由静盘穿过旋转核心单向辐射至转盘）。
2. **加窗径向波数谱消除群延迟失真（图 5 与表 2）**：
   - 因惯性波斜穿核心存在显著径向群延迟偏移，物理空间单站比值 $T_h(r) = |U_{h,r}(r)|/|U_{h,s}(r)|$ 在波包区内跳变逾 $20$ 倍（图 5a, d）；
   - 引入顺应群延迟右移的非对称平顶余弦窗 $W(r)$（$[270,420]\delta\equiv 1$，$r\ge 465\delta$ 归零隔离远场增长模），转入波数域计算谱传递率 $T_h(\alpha) = |\tilde{\boldsymbol{u}}_{h,r}(\alpha)|/|\tilde{\boldsymbol{u}}_{h,s}(\alpha)|$ 与展开相位 $\arg T_v(\alpha)$ 后，空间平移因子 $\mathrm{e}^{-\mathrm{i}\alpha\Delta r_g}$ 模为 $1$ 被精确消去，二维全局 HLNS 与同源一维局部理论在主波数带严丝合缝贴合！

![图 5 光滑盘腔群延迟波包偏移与非对称平顶加窗径向波数传递谱](figs/fig05_res_smooth_wavenumber_spectra.png)

**表 2：加窗径向波数谱代表性波数点定量对照表（二维全局 HLNS / 一维局部冻结理论）**

| 谐波 $n$ | 波数点 $\alpha\delta$ | $T_h(\alpha)\ (Re_h=1000)$ | $T_h(\alpha)\ (Re_h=2000)$ | **宽窄盘隙比 $\frac{T_h(2000)}{T_h(1000)}$** | 展开相位 $\arg T_v\ (Re_h=1000)$ |
| :---: | :--- | :---: | :---: | :---: | :---: |
| $-9$ | $0.0461$（长波腔体极点） | $0.0754\ /\ 0.1355$ | $0.0290\ /\ 0.0635$ | $0.384\ /\ 0.468$ | $-268.1^\circ\ /\ -346.3^\circ$ |
| **$-9$** | **$0.1000$（中心载波）** | **$0.0428\ /\ 0.0422$** | **$0.0106\ /\ 0.0103$** | **$0.248\ /\ 0.245$** | **$-152.8^\circ\ /\ -149.5^\circ$** |
| $-11$ | $0.0602$ | **$0.1990\ /\ 0.1983$** | $0.1457\ /\ 0.1148$ | $0.732\ /\ 0.579$ | **$-104.7^\circ\ /\ -101.0^\circ$** |
| **$-11$** | **$0.1000$（中心载波）** | **$0.0855\ /\ 0.0931$** | **$0.0780\ /\ 0.0849$** | **$0.912\ /\ 0.911$** | **$-222.0^\circ\ /\ -211.7^\circ$** |

> [!NOTE]
> **导师追问备查 3：图 5(c) 中 $\alpha\delta\approx 0.0464$ 处局部理论为什么有个尖峰而二维全局解变平了？右侧 $\alpha\delta\approx 0.059$ 的凹坑又是什么？**  
> 在 $(n=-9,\ \omega=8)$ 下存在一支长波弱增长腔体模态极点。逐站 LST 实测追踪证实：从源中心 $r=330\delta$ 到平顶窗下游 $r=420\delta$，径向基流加速将该极点从 $\alpha_p(330)\delta = 0.0464 - 0.0024\mathrm{i}$ 单向拉低至 **$\alpha_p(420)\delta = 0.0359 - 0.0018\mathrm{i}$**（精确满足 $r\,\operatorname{Re}\alpha_p \in [15.09, 15.30]$）。一维局部模型将半径死锁在 $R=330$ 故打出 Lorentz 尖峰（$0.1355$），而二维圆盘中的极点向下游低波数漂移将能量左移摊平至 $[0.02, 0.045]$（削低约 $2$ 倍至 $0.0754$）。在极点漂移带右侧 $\alpha\delta\approx 0.059$ 处，极点色散谱尾呈 $180^\circ$ 反相并与平滑 Poincaré 穿核背景幅值相等、反相对冲，砸出经典的 **Fano 反共振凹坑**（实测周向传递相位在此处发生 $174.5^\circ$ 跳变，图 5f；此外图 5 已截除 $\alpha\delta > 0.135$ 处受有限余弦窗旁瓣支配的高波数弱尾区）。

---

## 四、第二幕结果：二维全局直接穿透 vs 粗糙散射竞争与三态耦合机制（论文 §4）

### 4.1 竞争算例设置与局部—全局有限宽面积换算因子 $1.562$
将激励中心置于目标模态 $(n_{\mathrm{out}}=16,\ \omega=8)$ 紧邻第一分支中性点（$r_{\mathrm{I}}\approx 302.9\delta$）的高感受性区 **$r_0 = 304\delta$**（标准静盘源半宽 $W_f=12\delta$，转盘波纹粗糙探针 $h_{\mathrm{mod}}(r)=h_0\mathrm{e}^{-(r-r_0)^2/(2W_0^2)}\mathrm{e}^{\mathrm{i}\kappa_{\mathrm{ref}}(r-r_0)}$，$W_0=10\delta,\ h_0=0.01\delta,\ \kappa_{\mathrm{ref}}=\operatorname{Re}\alpha_{\mathrm{I}}(304\delta)-0.10/\delta \approx 0.394/\delta$）。定义等母涡能量临界平价高度 $h^*_{\mathrm{NL}} \equiv h_0|A_{\mathrm{dir}}|/|A_{\mathrm{scat}}(h_0)|$（注意线性性保证 $h_0$ 在比值中精确约消）。
- **有限包络重叠面积修正**：直接路径有效作用长度为 $\sqrt{2\pi}W_f$，散射路径因入射包络 $W_f=12\delta$ 与粗糙包络 $W_0=10\delta$ 相乘收窄为重叠半宽 $W_{\mathrm{ov}} = \frac{W_f W_0}{\sqrt{W_f^2+W_0^2}} = 7.68\delta$，故将一维单点平面波预测换算为二维高斯波包预测须乘面积比 **$W_f / W_{\mathrm{ov}} = \sqrt{12^2+10^2}/10 = 1.562$**。

### 4.2 窄盘隙 $Re_h=1000$ 与宽盘隙 $Re_h=2000$ 全腔流场、伴随敏感度重叠及原位重构（图 6、图 6b、图 7）

![图 6 窄盘隙基准算例 Re_h=1000 全腔直接穿透 vs 粗糙散射二维流场与伴随第一模态全场重构](figs/fig06_res_2d_scattering_fields.png)

![图 6b 宽盘隙算例 Re_h=2000 全腔直接穿透 vs 粗糙散射二维流场对比](figs/fig06b_res_2d_scattering_fields_re2000.png)

![图 7 转盘边界层法向伴随重叠剖面与宽盘隙超弱直接路径谱收敛审计](figs/fig07_res_bl_overlap_and_convergence.png)

- **直接穿透跨隙雪崩 vs 差频长波顺畅跨腔（图 6a, b vs 图 6b-a, b）**：同一对数色标 `[-7.0, -1.6]` 下，$Re_h: 1000\to 2000$ 时光滑直接路径穿核衰减从 $4$ 个量级恶化至 **$7$ 个量级**（幅值跌 **$467$ 倍**，化作大片纯白阻断区）；而差频长波 $n_f=-8$ 抵达转盘外缘仅缓降 $1.9$ 倍，近壁散射核结构（图 6c vs 6b-c）几乎逐像素保持盘隙不变！
- **为什么内部体积交叉对流远强于壁面几何滑移？（图 6c 与图 7a 伴随裁决）**：外力激发模态的效率取决于与连续伴随速度剖面 $|\boldsymbol{u}^\dagger(\zeta)|$ 的内积重叠 $\langle\boldsymbol{u}^\dagger,\boldsymbol{f}_{\mathrm{vol}}\rangle$。粗糙尾迹将定常剪切抬升至层内，使体积交叉源 $|\boldsymbol{f}_{\mathrm{vol}}|$ 火核集中于 **$\zeta\approx 1.3\text{–}2.2\delta$**，**正面命中伴随敏感度最高峰 $\zeta^\dagger = 2.04\delta$（横流无粘拐点层）**；而壁面二阶滑移受制于 $\boldsymbol{u}^\dagger(0)=\mathbf{0}$，故全工况下纯体积散射比纯壁面滑移强 **$7.4\text{–}426$ 倍**。
- **伴随筛子零串扰提纯（图 6d–f）**：伴随投影将总场核心区 $\sim 10^{-5}$ 的非模态长波连续谱尾背景 100% 滤净（图 6f 核心纯白），在 $408\delta$ 站与总场剖面失配仅 $2.4\%\text{–}3.0\%$（纯 Type-I 能量占比 $>99.9\%$）。

### 4.3 三类散射通道定量竞争总表与圣安德鲁十字惯性波二维验证（表 3、图 8、图 6c、图 6d）

![图 8 全局直接 vs 粗糙散射下游折回幅值、临界高度盘隙分离与外缘到达速度归一化](figs/fig08_res_direct_vs_scattering_competition.png)

**表 3：三类散射通道的 Briggs–Bers 特征值属性与二维全局竞争结果总表（$r_0=304\delta,\ h_0=0.01\delta$）**

| 通道定位与源配置 | $Re_h$ | 粗糙尾迹 $\alpha_h\delta$<br>入射长波 $\alpha_f\delta$ ($r_0$) | 直接穿透 $\lvert A_{\mathrm{dir}}\rvert$ | 散射幅值 $\lvert A_{\mathrm{scat}}\rvert$ | 体积/壁面比 $\frac{\lvert A_{\mathrm{vol}}\rvert}{\lvert A_{\mathrm{wall}}\rvert}$ | 稳态窗 `mismatch` | **等母涡临界高 $h^*_{\mathrm{NL}}/\delta$** | 1D 高斯理论 $h^*_{\mathrm{Gauss}}/\delta$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **① 亚临界局部散射基准**<br>$(n_f=-8,\ n_h=24)$<br>同心窄源 $W_f=12\delta$ | $1000$<br>$2000$ | $0.298 + 0.0073\mathrm{i}$（衰减）<br>$0.064 - 0.0047\mathrm{i}$（慢模） | $1.03\times 10^{-6}$<br>$2.21\times 10^{-9}$ | $2.21\times 10^{-4}$<br>$8.22\times 10^{-5}$ | $7.5\times$<br>$7.4\times$ | $4.1\%$<br>$3.2\%$ | **$4.68\times 10^{-5}$**<br>**$2.69\times 10^{-7}$（降 $174\times$）** | $8.63\times 10^{-5}$<br>$5.31\times 10^{-7}$ |
| **②a 惯性波：同心窄源**<br>$(n_f=-11,\ n_h=27)$<br>$r_s=304\delta,\ W_f=12\delta$ | $1000$<br>$2000$ | $0.359 - 0.0091\mathrm{i}$（弱增）<br>$0.078 + 0.0545\mathrm{i}$（惯性波） | $1.03\times 10^{-6}$<br>$2.21\times 10^{-9}$ | $3.68\times 10^{-4}$<br>$9.45\times 10^{-5}$ | $15.6\times$<br>$6.6\times$ | $3.2\%$<br>$3.2\%$ | $2.80\times 10^{-5}$<br>$2.34\times 10^{-7}$（斜射脱靶） | $1.29\times 10^{-5}$<br>$2.89\times 10^{-8}$ |
| **②b 惯性波：射线对准窄源**<br>$(n_f=-11,\ n_h=27)$<br>$r_s=344/336\delta,\ W_f=12\delta$ | $1000$<br>$2000$ | 同上（圣安德鲁射线正中 $r_0=304\delta$） | $1.03\times 10^{-6}$<br>$2.21\times 10^{-9}$ | **$1.02\times 10^{-3}$**<br>**$5.71\times 10^{-4}$** | —<br>— | **$3.3\%$**<br>**$1.7\%$** | **$1.01\times 10^{-5}$**<br>**$3.87\times 10^{-8}$（降 $262\times$）** | $1.29\times 10^{-5}$<br>$2.89\times 10^{-8}$<br>*（仅差 $21\%\text{–}34\%$！）* |
| **②c 惯性波：分布式宽环带**<br>$(n_f=-11,\ n_h=27)$<br>$r_s=304\delta,\ W_f=45\delta$ | $1000$<br>$2000$ | 同上（免人工瞄准自然覆盖斜射线） | $1.93\times 10^{-6}$<br>$3.69\times 10^{-9}$ | **$1.40\times 10^{-3}$**<br>**$7.10\times 10^{-4}$** | —<br>— | **$2.1\%$**<br>**$1.5\%$** | **$1.38\times 10^{-5}$**<br>**$5.20\times 10^{-8}$（降 $265\times$）** | 同宽环带 $n_f=-8$ 为 $2.59\times 10^{-7}$<br>*（惯性波强 $5.0\times$！）* |
| **③ 超临界三波共振上界**<br>$(n_f=-10,\ n_h=26)$<br>同心窄源 $W_f=12\delta$ | $1000$<br>$2000$ | $0.338 - 0.0057\mathrm{i}$（超临界）<br>$0.159 - 0.0393\mathrm{i}$（强增长） | $1.03\times 10^{-6}$<br>$2.21\times 10^{-9}$ | **$1.03\times 10^{-2}$**<br>**$1.28\times 10^{-3}$** | $426\times$<br>$145\times$ | $3.9\%$<br>$5.1\%$ | **$1.01\times 10^{-6}$**<br>**$1.73\times 10^{-8}$** | $2.56\times 10^{-5}$<br>$1.70\times 10^{-7}$ |

*(口径注：光滑直接路径取紧邻源后的 $[360,384]\delta$ 干净平台；散射路径 ①、③ 取 $[396,420]\delta$ 干净平台；惯性波通道 ② 因粗糙尾迹 $(27,0)$ 在 $r_{\mathrm{II}}\approx 395\delta$ 才走出第二分支，统一取走出第二分支后的 $[432,456]\delta$ 稳态平台以彻底避开近场拍频过渡区。)*

![图 6c 惯性波导通带通道二维全腔圣安德鲁十字波束、瞬时波阵面与粗糙散射流场](figs/fig06c_res_2d_inertial_wave_fields.png)

![图 6d 分布式静盘湍流宽环带惯性波跨隙无损传播、上下盘人字形反射干涉与散射二维流场](figs/fig06d_res_2d_inertial_ring_wf45.png)

- **惯性波二维云图的四重物理印证（图 6c、图 6d）**：
  1. **$\boldsymbol{c}_g \perp \boldsymbol{k}$ 图像铁证（图 6c-c, g）**：核心瞬时实部 $\operatorname{Re}(\hat{v}_f)$ 呈现贯穿全腔的红蓝倾斜行波列，左侧内射主支的**等相位波峰线与黑色虚线理论群速度射线（斜率 $+1.01\ /\ +0.92$）严格平行**；
  2. **同心窄源脱靶与对准解锁（图 6c-a vs b，e vs f）**：由单程射线公式 $\Delta r_{\mathrm{tot}} = \Delta r_{\mathrm{BL,stator}}(-7.5\delta) - H_c|c_{g,r}/c_{g,z}|$ 可定量算出窄波束向心内移约 $31\text{–}41\delta$（一维全黏性谱合成对 $Re_h=2000$ 给出峰值偏移 $-22.0\delta$，与二维 HLNS 实测逐位相等）。将窄源外移至 $r_s=344/336\delta$ 对准后，斜射线正中 $r_0=304\delta$ 粗糙元，宽盘隙核心维持深红零指数衰减，$h^*_{\mathrm{NL}}/\delta$ 直降至 **$3.87\times 10^{-8}$**；
  3. **分布式宽环带免对准解锁与腔内“人字形”硬壁反射（图 6d）**：在贴近真实静盘大片湍流的宽环带（$W_f=45\delta$）下，无需人工对准即比同环带倏逝波强 **$5.0$ 倍**；且图 6d(b, e) 清晰拍到下传惯性波（上半腔 `/` 斜纹，$m_z<0$）撞击底部实心转盘反弹（法向速度归零迫使 $m_z \to -m_z > 0$，下半腔折转为 `\` 斜纹）叠加形成的横向 **`<` 人字形（Chevron）** 波导干涉图样。

### 4.4 常数变易法折回积分与三维边界层下游耦合的“三态分类”
将伴随投影后的一阶模态振幅方程 $\frac{\mathrm{d}c}{\mathrm{d}r} - \mathrm{i}\alpha_{\mathrm{I}}(r)c = S_{\mathrm{proj}}(r)$ 乘以折回积分因子积分，在离开粗糙元贴片后的下游光滑盘面区（$r' > 330\delta$，壁面人工波纹 $\hat{h}\to 0$，仅剩自由本征尾迹 $\alpha_h^{\mathrm{eig}}$ 与自由入射波 $\alpha_f^{\mathrm{eig}}$，记增长率 $\gamma \equiv -\operatorname{Im}\alpha$），被积核精确分解为：

$$
A_{\mathrm{fold}}(r) = \int_{r_{\mathrm{in}}}^r S_{\mathrm{proj}}(r')\,\mathrm{e}^{-\mathrm{i}\int_{r_*}^{r'}\alpha_{\mathrm{I}}(\xi)\,\mathrm{d}\xi}\,\mathrm{d}r', \qquad
\mathrm{Integrand}(r')\big|_{r'>330\delta} \;\propto\; \underbrace{\exp\!\left[\int^{r'}(\gamma_h + \gamma_f - \gamma_{\mathrm{I}})\,\mathrm{d}\xi\right]}_{\text{判据②：相对增长率包络权重}} \cdot \underbrace{\exp\!\left[\mathrm{i}\int^{r'}(\alpha_{h,r}^{\mathrm{eig}} + \alpha_{f,r}^{\mathrm{eig}} - \alpha_{\mathrm{I},r})\,\mathrm{d}\xi\right]}_{\text{判据①：自由本征模态径向波数锁相因子}}.
$$

由此将三组通道严格归入三维非平行边界层散射的**全部三种下游耦合形态**：
1. **纯局部激发态 $(n_f=-8, n_h=24)$**：圆盘固定整数模 $n_h=24$ 时，当地周向波数轨迹 $\beta\delta = 24/R$ 恒位于定常横流涡中性曲线鼻尖（$n_{h,\mathrm{crit}}\approx 25$）下方，故 $(24,0)$ 在全盘任意半径处均亚临界衰减（$\gamma_h < 0\ \forall R$），离开粗糙元即死，下游零耦合，激发后直接平滑放大（图 6d）；
2. **近场失谐拍频态 $(n_f=-11, n_h=27)$**：$(27,0)$ 在第一分支 $282\delta$ 与**第二分支 $r_{\mathrm{II}}\approx 395\delta$** 之间处于不稳定放大口袋内；离开粗糙元贴片后失去人工波纹 $\kappa_{\mathrm{ref}}$，切换回固有本征波数 $\alpha_{h,r}^{\mathrm{eig}}$ 并与目标模态失谐（$|\Delta\alpha_r|\approx 0.14/\delta$，空间拍周期 $\Lambda_{\mathrm{beat}} = 2\pi/|\Delta\alpha_r| \approx 45\delta$），在近中场 $[304,395]\delta$ 把包络“顺推—倒拽”捏成两节椭圆形拍频起伏（图 6c-d），正负大体相消；越过 $395\delta$ 尾迹走出第二分支熄火后，恢复纯净单调放大（在 $[432,456]\delta$ 稳态窗 `mismatch` 低至 $1.5\%\text{–}3.3\%$）；
3. **长程锁相共振态 $(n_f=-10, n_h=26)$**：离开粗糙元后不仅双亲模态超临界增长（$\gamma_h+\gamma_f = 0.045 \gg \gamma_{\mathrm{I}}$），且**自由本征波数之和天生对齐**（$0.3378+0.1587 = 0.4965 \approx \alpha_{\mathrm{I},r}=0.4941$，$\Delta\alpha_r^{\mathrm{eig}} \approx 0$），沿下游持续同相顺推累加，使总散射较局部预测再放大 **$10\text{–}25$ 倍**（近源仅占总幅值 $37\%$；直至 $r > 382\delta$ 越过第二分支自然失谐自截止，形成下游干净平台）。

---

## 五、第三幕结果：真实三维无调制微粗糙元尺度律与主导机制相图（论文 §5）

### 5.1 静盘外缘速度锚点 $h^*_U$ 与任意湍流谱比标度律
在第 7 章等母涡能量（下标 `NL` = NonLinear 雷诺应力源）下，静盘外缘长波与短波速度之比自然为 $\mathcal{R}_{s,\mathrm{NL}} \equiv U_{s,\mathrm{inc}}/U_{s,\mathrm{dir}} = 4.43\ (Re_h=1000)$ 与 $4.53\ (Re_h=2000)$（源带 $[292,316]\delta$ 均方根比亦为 $4.84\text{–}4.94$）。若将起跑线改标定为**长短波在静盘外缘速度 1:1 相等（下标 `U`，即 $\mathcal{R}_s = 1$）**，定义标准锚点 $h^*_U \equiv h^*_{\mathrm{NL}}\,\mathcal{R}_{s,\mathrm{NL}}$，则对任意实验静盘外缘速度谱比 $\mathcal{R}_s \equiv |U_{s,\mathrm{long}}|/|U_{s,\mathrm{short}}|$，临界高度严格服从反比律：

$$
h^*(\mathcal{R}_s) = \frac{h^*_U}{\mathcal{R}_s}.
$$

### 5.2 光滑单峰凸起宽度选择律与三维周向几何折减（图 9、表 4a）
去掉人工波纹载波，考察真实盘面上的**无调制光滑单峰凸起** $h_{\mathrm{unmod}}(x) = h_p\mathrm{e}^{-x^2/(2c^2)}$（$x = r - r_0$）。在局部平行流假设下（粗糙尾迹线性传递函数在等高比值中约消），设入射长波包络参考半宽为 $W_{\mathrm{eff}}$，相乘合并高斯半宽 $\sigma_c = \frac{c W_{\mathrm{eff}}}{\sqrt{c^2+W_{\mathrm{eff}}^2}}$ 并完成傅里叶投影积分 $\int \mathrm{e}^{-x^2/(2\sigma_c^2)}\mathrm{e}^{-\mathrm{i}\kappa x}\,\mathrm{d}x = \sqrt{2\pi}\sigma_c\mathrm{e}^{-\frac{1}{2}\kappa^2\sigma_c^2}$，可得**同高度（$h_p=h_0$）下光滑凸起相对于第 7 章波纹探针的散射效率解析参考式**：

$$
\eta(c;\ W_{\mathrm{eff}}) = \frac{c}{W_0}\sqrt{\frac{W_0^2 + W_{\mathrm{eff}}^2}{c^2 + W_{\mathrm{eff}}^2}}\,\exp\!\left(-\frac{1}{2}\kappa^2\,\frac{c^2 W_{\mathrm{eff}}^2}{c^2 + W_{\mathrm{eff}}^2}\right)
\quad\Longrightarrow\quad
\begin{cases}
\eta_{W_f=12}(c) = \eta(c;\ 12\delta) & \text{（有限源宽高斯卷积参考式）}, \\[4pt]
\eta_{\mathrm{flat}}(c) = \dfrac{c}{W_0}\mathrm{e}^{-\frac{1}{2}\kappa^2 c^2} & \text{（平面波平行流主基准式）}.
\end{cases}
$$

- **三维周向几何折减**：① **构型 A（实数周期刀痕环阵 $\cos n_h\theta$）**：仅 $+\frac{1}{2}\mathrm{e}^{+\mathrm{i}n_h\theta}$ 分支匹配，周向效率精确折半（$=1/2$），对 $\eta_{\mathrm{flat}}(c)$ 求极值立得**最危险半宽 $c_{\mathrm{opt}} = 1/\kappa \approx 2.54\delta$**；② **构型 B（整张光滑盘上唯一 1 颗孤立三维圆凸起 $\mathrm{e}^{-[x^2+(r_0\theta)^2]/(2c^2)}$，按单周向模态 $n_{\mathrm{out}}=16$ 口径比较）**：第 $n_h$ 谐波周向傅里叶份额为 $\eta_\theta(c) \simeq \frac{c}{\sqrt{2\pi}r_0}\mathrm{e}^{-\frac{1}{2}\beta_h^2 c^2}$（$\beta_h = n_h/r_0$），总效率在 **$c_{\mathrm{opt,3D}} = \sqrt{2/(\kappa^2+\beta_h^2)} \approx 3.50\text{–}3.52\delta$** 取极大值（单凸起单一 $n_h$ 份额约为整圈的 **$1/225$**；注：孤立凸起还会同步散射一整带相邻不稳定周向模并在下游楔形区内相干叠加出更大的局部物理幅值，故单模打平判据给出的是 $h^*$ 的**严格保守上界**）。

![图 9 无调制局部光滑粗糙元效率律二维 HLNS 校验与最危险几何宽度选择曲线](figs/fig09_res_unmodulated_width_scaling.png)

**表 4a：不带任何波纹的光滑高斯凸起（$\kappa_{\mathrm{mod}}=0$）窄/宽双盘隙二维 HLNS 直算与解析模型对照表（$n_f=-8$）**

| 光滑凸起半宽 $c/\delta$ | $Re_h=1000$ 实测效率比 | **$Re_h=2000$ 实测效率比** | 有限源宽卷积 $\eta_{W_f=12}(c)$ | 平面波基准 $\eta_{\mathrm{flat}}(c)$ | 双盘隙物理印证说明 |
| :---: | :---: | :---: | :---: | :---: | :--- |
| **$1.5$** | **$0.1651$** | **$0.1806$** | **$0.1631\ /\ 0.1632$** | $0.1259\ /\ 0.1260$ | 窄凸起受有限源宽因子 $\sqrt{1+W_0^2/W_f^2}$ 抬升，较 $\eta_{\mathrm{flat}}$ 高 $31\%\text{–}43\%$ |
| **$3.0$（近峰值）** | **$0.1543$** | **$0.1634$** | $0.1961\ /\ 0.1966$ | **$0.1490\ /\ 0.1494$** | 双盘隙实测均略高于 $\eta_{\mathrm{flat}}$（高出 **$3.5\%$ 与 $9.3\%$**），用 $\eta_{\mathrm{flat}}$ 估 $h^*$ 偏保守 |
| **$6.0$** | **$0.0178$** | **$0.0200$** | $0.0744\ /\ 0.0751$ | $0.0365\ /\ 0.0369$ | 双盘隙变化仅 $6\%\text{–}12\%$；基流非平行波数漂移啁啾相消使宽凸起更安全 |

### 5.3 $(\mathcal{R}_s,\ h^*/\delta)$ 普适主导机制相图与全通道微米阈值（图 10、表 4b）

![图 10 静盘谱比与无量纲粗糙高度空间中的直接穿透 vs 粗糙散射主导机制相图](figs/fig10_res_stator_spectrum_regime_map.png)

**表 4b：两类真实三维光滑粗糙构型在最敏感宽度处的临界平价高度全通道总表（按典型参考 $\delta_{\mathrm{ref}}=500\,\mu\mathrm{m}$ 折算微米值）**

| 三维真实粗糙构型 | 散射通道与物理机制定位（图 10 线型） | 最危险半宽 $c_{\mathrm{opt}}/\delta$ | 窄盘隙 $Re_h=1000$<br>（等母涡能量 $\mathcal{R}_{s,\mathrm{NL}}$） | **宽盘隙 $Re_h=2000$**<br>**（等母涡能量 $\mathcal{R}_{s,\mathrm{NL}}$）** | 宽盘隙红谱 $\mathcal{R}_s=10$ |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **构型 A：周向周期刀痕环阵** | ① 倏逝慢波基准 $(n_f=-8)$（实线）<br>**② 惯性波导通带 $(n_f=-11)$（点划线）**<br>③ 三波锁相共振 $(n_f=-10)$（虚线） | $2.54$<br>**$2.54$**<br>$2.54$ | $0.30\,\mu\mathrm{m}$<br>**$0.066\,\mu\mathrm{m}$（宽环带 $0.089\,\mu\mathrm{m}$）**<br>$6.5\,\mathrm{nm}$ | **$1.7\,\mathrm{nm}$**<br>**$< 1\,\mathrm{nm}$（全域散射主导）**<br>**$< 1\,\mathrm{nm}$（全域散射主导）** | **$< 1\,\mathrm{nm}$（全域散射主导）**<br>**$< 1\,\mathrm{nm}$（全域散射主导）**<br>**$< 1\,\mathrm{nm}$（全域散射主导）** |
| **构型 B：唯一 1 颗孤立 3D 圆凸起**<br>*（单周向模 $n_{\mathrm{out}}=16$ 保守口径）* | ① 倏逝慢波基准 $(n_f=-8)$（实线）<br>**② 惯性波导通带 $(n_f=-11)$（点划线）**<br>③ 三波锁相共振 $(n_f=-10)$（虚线） | $3.52$<br>**$3.50$**<br>$3.51$ | $39.2\,\mu\mathrm{m}$<br>**$8.6\,\mu\mathrm{m}$（宽环带 $11.6\,\mu\mathrm{m}$）**<br>$0.85\,\mu\mathrm{m}$ | **$0.22\,\mu\mathrm{m}$（触及抛光限）**<br>**$0.033\,\mu\mathrm{m}$（宽环带 $0.044\,\mu\mathrm{m}$）**<br>**$0.015\,\mu\mathrm{m}$** | **$0.10\,\mu\mathrm{m}$**<br>**$0.026\,\mu\mathrm{m}$（宽环带 $0.044\,\mu\mathrm{m}$）**<br>$0.010\,\mu\mathrm{m}$ |

*(读图注：图 10 中紫色竖虚线标示基准通道 $n_f=-8$ 的自然等母涡外缘速度比 $\mathcal{R}_{s,\mathrm{NL}}=4.43$；共振组 $n_f=-10$ 与惯性波 $n_f=-11$ 因长波在静盘层内相干累积更强，各自对应的自然等母涡谱比分别为 $\mathcal{R}_{s,\mathrm{NL}}\approx 6.4\text{–}6.6$ 与 $7.7\text{–}10.1$，均落在灰色湍流红谱带 $[1,20]$ 中央。)*

> [!NOTE]
> **导师追问备查 4：关于第 8 章相图的三个必答关键问题**  
> 1. **如果改变人为构造的静盘母涡形状/倾角，相图分界线会不会大变？**  
>    不会！① 将母涡螺旋角从近周向 $\pm 16^\circ$ 暴力扭转 $58^\circ$ 至近径向 $\pm 74^\circ$，分界线锚点 $h^*_U$ 仅微变 **$1.85$ 倍**（即图 10 金星上的极短蓝误差棒），长短波辐射效率的变化完全被横坐标 $\mathcal{R}_s$ 自动吸收；② 对母涡波数偏移与涡核厚度做 $3\times 3\times 3 = 27$ 组全因子扫描，自然谱比稳居红谱带 $\mathcal{R}_{s,\mathrm{NL}} \in [4.35, 7.14]$，$\ell_s\le 1.6\delta$ 全部 18 组工况下 $h^*_U$ 最大最小比仅 **$1.38$ 倍**。  
> 2. **粗糙元高度过高会对基本流产生非线性影响，怎么处理？**  
>    粗糙元对基本流的 $O(h/\delta)$ 一阶三维修正已精确包含在第 2 步尾迹 $\boldsymbol{q}_h$ 中；更高阶的 $O((h/\delta)^2)$ 轴对称平均流畸变（MFD）与局部回流泡仅在 $h/\delta \gtrsim 0.05\text{–}0.1$ 时显著（Kurz & Kloker 2014, *JFM*）。图 9、图 10 顶部已将 $h/\delta > 0.1$（$>50\,\mu\mathrm{m}$）划为灰色斜线非线性阴影区；而宽盘隙核心结论对应的 $h^*/\delta \sim 10^{-8}\text{–}10^{-3}$ 二阶畸变小于百万分之一，处于绝对精确的渐近线性区。  
> 3. **表 4b 中周期环阵出现 $< 1\,\mathrm{nm}$ 是不是低于分子尺度了？**  
>    $h^* = |A_{\mathrm{dir}}|/\mathcal{S}$ 是“把散射压低到与直接穿透相等所需的理论打平门槛”。算术比值跌破 $1\,\mathrm{nm}$ 绝非在分子尺度用连续介质方程，而是说明分子 $|A_{\mathrm{dir}}| = 2.21\times 10^{-9}$ 已近似归零——现实中任何超抛光固体盘面（$R_a \gtrsim 10\text{–}100\,\mathrm{nm}$）均恒满足 $h_{\mathrm{real}} \gg h^*$，即光滑直接穿透主导区在宽盘隙周期粗糙下已彻底消失。

---

## 六、第四幕结果：核心极化锁定、严格样本外迁移检验与静盘湍流敏感性（论文 §6）

### 6.1 散射秩-1 极化锁定 vs 直接秩-2 耦合与 1330 点零重拟合盲测（图 11a, b、表 5）
在局部算子（$R=330,\ n_{\mathrm{out}}=16,\ \omega=8$）中构造三组线性独立的无散母涡倾角组合（$k=1:\pm 16^\circ,\ k=2:\pm 74^\circ,\ k=3:(+16^\circ,+64^\circ)$），检验抵达转盘外缘 $\zeta_r$ 处的复水平速度 $(u_r^{(k)}, v_r^{(k)})$ 与激发留数 $\Lambda^{(k)}$ 的传递结构：
- **散射路径（旋转核心极化锁定 $\implies$ 秩-1 标量耦合）**：对给定长波 $(n_f,\alpha_f,\omega)$，旋转核心只放行唯一确定的外缘极化比 $v_r/u_r$（三组不同倾角到达外缘的 $v_r/u_r$ 前 4 位有效数字完全一致，矩阵条件数达 $10^4\sim 10^9$），故单独拆分 $(\Lambda_u,\Lambda_v)$ 无独立物理意义；条件良态的物理不变量为**标量外缘散射增益** $G_{\mathrm{scat},\delta} \equiv \frac{|\Lambda_{\mathrm{scat}}|}{\sqrt{Re_h}\sqrt{|u_r|^2+|v_r|^2}}$（除以 $\sqrt{Re_h}$ 还原为单位物理粗糙高 $h/\delta$）。
- **直接路径（秩-2 两分量矢量耦合）**：高频短波穿核超指数衰减，外缘极化比随倾角与盘隙发生转动（单标量比 $|\Lambda_{\mathrm{dir}}|/|U_{\mathrm{edge}}|$ 从 $0.73$ 变至 $0.34$，条件数约 $180\text{–}510$），需保留两分量复矢量耦合 $\Lambda_{\mathrm{dir}} \approx \Lambda_u^{\mathrm{dir}}u_r + \Lambda_v^{\mathrm{dir}}v_r$。

![图 11 严格非循环样本外跨盘隙/跨基流迁移检验、局部耦合盘隙无关性与静盘湍流敏感性](figs/fig11_res_robustness_collapse_baseflow.png)

**表 5：直接两分量耦合、散射标量耦合跨盘隙/跨基流对比与样本外盲测误差表（$R=330,\ n_{\mathrm{out}}=16,\ \omega=8$）**

| 基流与盘隙工况 | 核心净厚 $H_c/\delta$ | 跨隙外缘到达比 $A_r/A_s$ | 直接两分量耦合 $\lvert\Lambda_u^{\mathrm{dir}}\rvert,\ \lvert\Lambda_v^{\mathrm{dir}}\rvert$ | 散射标量增益 $G_{\mathrm{scat},\delta}$<br>$(n_f=-8,\ \alpha_f=0.1)$ | 直接 3 倾角残差 $\epsilon_{\mathrm{LS}}$ | **冻结层流 $Re_h=1000$ 耦合**<br>**样本外预测 $h^*$ 中位误差** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `laminar`, $Re_h=1000$ | $22.8$ | $2.66\times 10^{-5}$ | **$1.602,\ 6.962$** | **$0.612$**（3 倾角差 $<0.03\%$） | $9.5\times 10^{-9}$ | **$0.39\%$**（第 3 倾角盲测） |
| `laminar`, $Re_h=2000$ | $35.9$ | $1.23\times 10^{-7}$ | **$1.595,\ 6.803$（$-2.3\%$）** | **$0.605$（$-1.2\%$）** | $5.2\times 10^{-8}$ | **$11.4\%$**（$N=309$ 跨隙外推） |
| `laminar`, $Re_h=3000$ | $46.0$ | $1.74\times 10^{-9}$ | **$1.603,\ 6.830$（$-1.9\%$）** | **$0.604$（$-1.3\%$）** | $7.1\times 10^{-6}$ | **$15.2\%$**（$N=309$ 跨隙外推） |
| `SA`, $Re_h=1000$ | $19.1$ | $2.40\times 10^{-4}$ | **$1.610,\ 6.816$（$-2.1\%$）** | **$0.592$（$-3.3\%$）** | $5.0\times 10^{-9}$ | **$13.0\%$**（$N=306$ 跨基流外推） |
| `mixing_length`, $Re_h=1000$ | $20.0$ | $1.31\times 10^{-4}$ | $1.665,\ 8.769$（$+26\%$） | $0.218$（降 $2.8\times$，全带中位 $-12\%$） | $5.9\times 10^{-9}$ | **$62.1\%$**（$N=303$ 跨基流外推） |

- **零病态样本外迁移结论（图 11a, b）**：仅在层流 $Re_h=1000$ 标定直接两分量耦合与散射标量增益并彻底冻结，直接盲测其余盘隙与湍流基流共 **1330 个样本外工况**——在 $10^{-11}\sim 10^{0}$ 十个数量级跨度内，`Re_h=2000/3000/SA` 中位误差仅 **$11.4\%\text{–}15.2\%$**；`mixing_length` 基流下耦合系数存在 $O(2\text{–}3)$ 倍中等变化（样本外预测中位偏移 $62.1\%$），但相比 $10^2\text{–}10^4$ 倍的外缘到达量变化仍属次要修正。

### 6.2 静盘湍流基流替换 vs 线性扰动算子开启涡黏耗散的区分检验（图 11c）
严格区分两类物理效应：① **替换平均基流（保持准层流扰动算子，图 11c）**：换用静盘混合长或 SA 湍流平均流后，转盘 Type-I 特征波数变化 **$< 1.7\%$**，长波主频带临界高度曲线仍落在同一微粗糙量级带内（其中 `SA` 耦合变化仅 $3.3\%$，`mixing_length` 存在 $O(2\text{–}3)$ 倍偏移）；② **在同一湍流基流上开启线性扰动算子的完整 Boussinesq 涡黏耗散项 $\frac{1}{R\,Re_h}\partial_z[\mu_e(z)\partial_z(\cdot)]$**：因转捩前转盘层保持层流（$\nu_t=0$），Type-I 特征值变化 **$< 0.02\%$**，等外缘速度锚点 $h^*_U$ 较准层流算子仅微变 **$2.0\%$（`SA`）与 $3.6\%$（`mixing_length`）**；遍历 7 种 SA 闭合变体，只要保持转盘层层流态，激发留数变化均 **$< 8\%$**。

---

## 七、拟投 *Journal of Fluid Mechanics* 篇章预算与待导师拍板议题

### 1. 拟投 *JFM* 篇章与版面预算（目标总篇幅 **32–34 页**，严守 40 页红线以内）

| 章节安排 | 核心内容与主图/主表配置 | 预计页数 |
| :--- | :--- | :---: |
| **Title + Abstract + §1 Introduction** | 封闭盘腔感受性双锁死悖论、与开放圆盘及 $O(\epsilon_h)$ 定常涡转捩路线的关系 + **Fig. 1** | **3.0 页** |
| **§2 Formulation & methodology** | 控制方程、双参数正则摄动三步链、无散雷诺应力源、Poincaré 滤波与离散伴随折回 + **Table 1** + **Fig. 2** | **5.0 页** |
| **§3 Smooth-cavity core filtering** | 倏逝波 vs 惯性波轴向剖面、负压力功 $J_z<0$、加窗波数谱与非平行极点去谐 + **Fig. 3–4**（原图 4–5） | **4.0 页** |
| **§4 Direct vs scattering in 2D HLNS** | $Re_h=1000/2000$ 全腔模态重构、伴随敏感度重叠、圣安德鲁十字惯性波对准与下游三态耦合 + **Fig. 5–7** + **Table 2** | **6.5 页** |
| **§5 Unmodulated 3D roughness & regime map** | 光滑凸起宽度律 $\eta(c)$、最危险宽度 $c_{\mathrm{opt}}$、三维环阵与单凸起 $(\mathcal{R}_s, h^*/\delta)$ 主导相图 + **Fig. 8–9** + **Table 3** | **4.5 页** |
| **§6 Decoupling & stator turbulence** | 散射极化锁定与直接两分量耦合、1330 点样本外盲测、混合长/SA 基流与涡黏算子检验 + **Fig. 10**（原图 11） | **3.0 页** |
| **§7 Conclusions** | 核心物理发现与理论适用边界总结 | **1.5 页** |
| **Appendix A & B + References** | **App. A**：网格/亚 $507\delta$ 海绵/$N_z=128$ 收敛；**App. B**：SA 7 变体与母涡 27 组参数扫描；参考文献（~55 篇） | **5.0 页** |

### 2. 讨论现场拟请导师重点拍板的 3 个问题
1. **研究边界与下篇工作切分**：本文严格聚焦**“跨旋转核心线性/弱非线性感受性通道竞争与主导相图”**（将 $(n_f=-10, n_h=26)$ 定位为线性锁相共振上界，而把粗糙盘腔中有限幅值定常涡饱和与二次三波转捩留作后续独立 NPSE/DNS 论文），这一切分是否认可？
2. **边写初稿边补的两个轻量级加分项（约 1 天工作量，提前封堵一审高频追问）**：
   - **频带普适性抽检**：在 §5 补一组跨不同目标行进波 $(n_{\mathrm{out}}, \omega)$ 的快速扫描（加 1 组第二目标模态 2D HLNS 验证），证明百倍盘隙骤降在整条 Type-I 不稳定带上普适成立，而非 $(16,8)$ 单点特例；
   - **实验文献落点投图**：将 4–5 篇经典转静腔实验文献（如 Itoh et al. 1992; Schouveiler et al. 2001; Du et al. 2025）的 $(Re_h, R_a/\delta)$ 参数直接标到图 10 相图上。
3. **启动英文初稿撰写**：若上述四幕逻辑与图表布局确认无误，讨论后即正式按 `§2 → §3–§6 → §1 & §7` 顺序启动剑桥 `JFM-FLM_Au.cls` 英文初稿撰写。
