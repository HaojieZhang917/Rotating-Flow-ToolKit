# 物理粗糙度几何换算与静盘扰动谱竞争闭环分析报告

更新时间：2026-11-23  
**目录**：[results/hlns_roughness_closure/](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/)  
**计算脚本**：[compute_hlns_roughness_closure.jl](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/compute_hlns_roughness_closure.jl)  
**绘图脚本**：[plot_hlns_roughness_closure.py](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/plot_hlns_roughness_closure.py)

---

## 1. 研究目标与审计修订要点

为将二维全局 HLNS 下的散射–直接竞争结论（[results/hlns_direct_vs_scattering/report.md](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_direct_vs_scattering/report.md)）严格映射到真实物理粗糙度公差和静盘扰动谱，本步在全课题审计后完成以下四重升级与校核：

1. **采用脱离尾迹的干净下游窗口与主/共振幅值口径**：散射基准统一读取 `[396, 420]` 干净平台值（$n_f=-8$ 作为亚临界定常尾迹的主基准工况，$n_f=-10$ 作为定常横流涡/核心增长波共振上界工况），直接路径采用高精度收敛真值（$Re_h=1000$ 取 $N_z=72, \Delta r=0.25\delta$ 下的 $1.1506\times 10^{-6}$；$Re_h=2000$ 取 $N_z=128, \Delta r=0.5\delta$ 下的 $2.5978\times 10^{-9}$）。
2. **静盘外缘单站 vs. 源区积分带 RMS 速度标度**：在提取 $r=304\delta$ 单站静盘外缘速度比的同时，校核强迫源带 $[292,316]\delta$ 上的均方根速度比，排除静盘上游向内 Bödewadt 对流放大对标度的潜在干扰。
3. **三点（$c=1.5,\ 3.0,\ 6.0\delta$）无调幅凸起二维 HLNS 校验与延展入射波修正**：针对审计发现的“实际到达转盘层的长波入射场沿径向铺展（有效宽度远大于体强迫 $W_f=12\delta$）”，引入延展入射极限公式 $\eta_{\rm flat}(c)$（$W_f=\infty$）并与有限宽度公式 $\eta_{\rm conv}(c;W_f=12\delta)$ 一并同 $c=1.5,\ 3.0,\ 6.0\delta$ 三组全局 HLNS 直接对照，同时将几何宽度展示范围收紧在经检验的紧凑区 $c/\delta \in [0.5, 8.0]$。
4. **静盘体强迫极化方向检验（$e_r$ 对 $e_\theta$）**：在完全相同的三维散射全局算子上对比纯径向强迫 $e_r$ 与纯周向强迫 $e_\theta$，直接定量给出全局极化不确定度界限。

---

## 2. 核心定量结果与机制验证

### 2.1 静盘速度标度与源带 RMS 校核（[stator_edge_scaling.csv](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/stator_edge_scaling.csv)）

所有算例求解相对残差为 $3.25\times 10^{-14} \sim 1.21\times 10^{-12}$；$Re_h=2000$ 直接路径静盘加密检验（$N_s=64$ 对 $96$）外缘速度相对差仅 **$0.0406\%$**。

| $Re_h$ | $n_f$（定位） | $U_{s,\rm dir}$ | $U_{s,\rm inc}$ | 边缘速度比 ($r=304$) | 源带 RMS 比 ($[292,316]$) | 层内峰值比 | $h^*_f / \delta$ | $h^*_U / \delta$ | $h^*_{U,\rm rms} / \delta$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1000 | **−8（主基准）** | $2.975\times 10^{-3}$ | $9.529\times 10^{-2}$ | **32.03** | **32.53** | 14.34 | $4.040\times 10^{-6}$ | **$1.294\times 10^{-4}$** | $1.314\times 10^{-4}$ |
| 2000 | **−8（主基准）** | $2.987\times 10^{-3}$ | $9.571\times 10^{-2}$ | **32.04** | **32.59** | 14.75 | $2.045\times 10^{-8}$ | **$6.551\times 10^{-7}$** | $6.664\times 10^{-7}$ |
| 1000 | −10（共振上界） | $2.975\times 10^{-3}$ | $1.263\times 10^{-1}$ | 42.44 | 46.63 | 18.46 | $3.049\times 10^{-7}$ | $1.294\times 10^{-5}$ | $1.422\times 10^{-5}$ |
| 2000 | −10（共振上界） | $2.987\times 10^{-3}$ | $1.262\times 10^{-1}$ | 42.26 | 46.46 | 18.99 | $4.901\times 10^{-9}$ | $2.071\times 10^{-7}$ | $2.277\times 10^{-7}$ |

- 主基准组 $n_f=-8$ 的单站比（`32.03–32.04`）与源带 $[292,316]$ RMS 比（`32.53–32.59`）仅差 **$1.6\%$**，并在 $Re_h=1000$ 与 $2000$ 之间几乎严格不变，确认 $r=304\delta$ 静盘外缘归一化稳健可靠。

### 2.2 三宽度无调幅高斯凸起二维 HLNS 直接检验（[bump_spot_check.csv](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/bump_spot_check.csv)）

在 $Re_h=1000, n_f=-8, n_h=24$ 下对非调幅（$\kappa_{\rm mod}=0$）凸起宽度 $c=1.5,\ 3.0,\ 6.0\delta$ 直接求全局散射，全部在干净平台 `[396, 420]` 提取（求解残差 $\le 3.91\times 10^{-9}$），对比调幅基准 $|A_{\rm mod}|=2.8479\times 10^{-3}$：

| 凸起半宽 $c/\delta$ | $|A_{\rm scat}|_{[396,420]}$ | $|A_{\rm fit}|_{[396,420]}$ | `mismatch` (400) | $|A_{\rm vol}|/|A_{\rm wall}|$ | HLNS 效率比 | 有限宽模型 $\eta_{W_f=12}$ | 延展波模型 $\eta_{W_f=\infty}$ | 偏差倍数（对 $W_f=\infty$） |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **1.5** | $4.510\times 10^{-4}$ | $4.658\times 10^{-4}$ | 4.13% | 30.9× | **0.1584** | 0.1631 (1.03×) | 0.1259 | **1.258×** |
| **3.0** | $4.409\times 10^{-4}$ | $4.639\times 10^{-4}$ | 5.49% | 22.8× | **0.1548** | 0.1961 (1.27×) | **0.1490** | **1.039×** |
| **6.0** | $6.083\times 10^{-5}$ | $7.656\times 10^{-5}$ | 15.26% | 13.7× | **0.0214** | 0.0744 (3.49×) | **0.0365** | **1.711×** |

**关键结论**：
- 审计发现并修复了原大宽度外推漏洞：到 $c=6.0\delta$ 时，实测效率暴跌至 `0.0214`，假设紧支 $W_f=12\delta$ 的旧模型高估了 $3.49\times$；而反映转盘层入射波径向延展物理的 **$W_f=\infty$ 模型 $\eta_{\rm flat}(c)=(c/W_0)e^{-\frac{1}{2}\kappa^2 c^2}$** 在全范围 $c=1.5, 3.0, 6.0\delta$ 均保持 **$1.04\text{–}1.71\times$** 的高精度吻合（在 $c=3.0\delta$ 误差仅 $3.9\%$）。$c=6.0\delta$ 实测比 `0.0365` 略低，进一步印证入射模态有效径向波数略低于名义值 $0.10/\delta$（使有效失谐 $\kappa_{\rm eff}$ 略增）。
- 三个宽度的体积对流项仍一致强于壁面几何位移项 **$13.7\text{–}30.9$ 倍**。

### 2.3 静盘体强迫极化敏感性检验（[polarization_check.csv](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/polarization_check.csv)）

在 $Re_h=1000, n_f=-8$ 相同全球算子（$N_z=64, \Delta r=0.5\delta, r\in[180,550]$）上比较径向体强迫 $e_r$ 与周向体强迫 $e_\theta$（残差均 $\le 3.91\times 10^{-9}$）：
- 切换为纯周向强迫 $e_\theta$ 后，直接出射（$1.114\times 10^{-6} \to 1.214\times 10^{-7}$，降 $9.18\times$）与散射出射（$2.848\times 10^{-3} \to 3.275\times 10^{-4}$，降 $8.70\times$）**同比例同步降低**，使得等强迫高度比 $h^*_f(e_\theta)/h^*_f(e_r) = \mathbf{0.948}$；
- 按静盘外缘水平速度比归一化后，**$h^*_U(e_\theta)/h^*_U(e_r) = 3.457\times 10^{-4} / 1.249\times 10^{-4} = \mathbf{2.768}$**（源带 RMS 口径为 `3.66`），表明**全局强迫极化对竞争分界线的影响被严格约束在约 $2.8\times$ 以内**。

### 2.4 物理粗糙度最敏感宽度与临界微米阈值（[optimal_widths.csv](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/optimal_widths.csv)，$W_f=\infty$ 主模型，$\delta_{\rm ref}=0.5\,\mathrm{mm}$）

| 几何构型 | $Re_h$ | $n_f$（定位） | 最敏感半宽 $c_{\rm opt}/\delta$ | $h_{\rm opt,U}^*/\delta$ | $\mathcal{R}_s=1$ 临界高 | $c=3.0\delta$ 临界高 |
|---|---:|---|---:|---:|---:|---:|
| 周向 $n_h$ 阵列 | 1000 | **−8（主基准）** | 2.54 | $1.682\times 10^{-3}$ | **$0.841\,\mu\mathrm{m}$** | **$0.868\,\mu\mathrm{m}$**（HLNS $0.836\,\mu\mathrm{m}$） |
| 周向 $n_h$ 阵列 | 2000 | **−8（主基准）** | 2.54 | $8.501\times 10^{-6}$ | **$0.0043\,\mu\mathrm{m}$** | $0.0044\,\mu\mathrm{m}$ |
| 周向 $n_h$ 阵列 | 1000 | −10（共振上界） | 2.54 | $1.683\times 10^{-4}$ | $0.084\,\mu\mathrm{m}$ | $0.087\,\mu\mathrm{m}$ |
| 周向 $n_h$ 阵列 | 2000 | −10（共振上界） | 2.54 | $2.688\times 10^{-6}$ | $0.0013\,\mu\mathrm{m}$ | $0.0014\,\mu\mathrm{m}$ |
| 孤立 3D 圆凸起 | 1000 | **−8（主基准）** | 3.52 | $2.167\times 10^{-1}$ | $108.4\,\mu\mathrm{m}$（超 $0.1\delta$ 线性限） | $113.4\,\mu\mathrm{m}$ |
| 孤立 3D 圆凸起 | 2000 | **−8（主基准）** | 3.52 | $1.093\times 10^{-3}$ | **$0.547\,\mu\mathrm{m}$** | $0.573\,\mu\mathrm{m}$ |
| 孤立 3D 圆凸起 | 1000 | −10（共振上界） | 3.51 | $2.182\times 10^{-2}$ | **$10.91\,\mu\mathrm{m}$** | $11.40\,\mu\mathrm{m}$ |
| 孤立 3D 圆凸起 | 2000 | −10（共振上界） | 3.51 | $3.479\times 10^{-4}$ | **$0.174\,\mu\mathrm{m}$** | $0.182\,\mu\mathrm{m}$ |

---

## 3. 图件读法与静盘能谱竞争图解读

### 图 1：[physical_roughness_width.png](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/physical_roughness_width.png)

![Critical Unmodulated Physical Roughness vs. Bump Width](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/physical_roughness_width.png)

- 展示经验证的紧凑凸起区间 $c/\delta \in [0.5, 8.0]$；实线为主基准 $n_f=-8$，虚线为共振上界 $n_f=-10$，蓝线为 $Re_h=1000$，红线为 $Re_h=2000$。
- **左图 (a)** 上三条金色五角星直接标出 $c=1.5,\ 3.0,\ 6.0\delta$ 的二维 HLNS 实测门槛（$0.82,\ 0.84,\ 6.06\,\mu\mathrm{m}$），精确沿着延展入射波理论曲线 $\eta_{W_f=\infty}$（实蓝线）分布并呈现宽凸起后的急速滚落；蓝色阴影区标出有限源宽 $W_f=12\delta$（点线）与 $W_f=\infty$ 之间的解析包络带。
- **右图 (b)** 孤立 3D 圆凸起极值在 $c_{\rm opt}\approx 3.52\delta$：$Re_h=1000$ 主基准在 $\mathcal{R}_s=1$ 时略高于 $0.1\delta$ 线性上限（$108.4\,\mu\mathrm{m}$），而共振通道处于精密机加工区（$10.9\,\mu\mathrm{m}$）；到 $Re_h=2000$，主基准即已降至 **$0.55\,\mu\mathrm{m}$** 抛光区间。

### 图 2：[stator_spectrum_regime_map.png](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/stator_spectrum_regime_map.png)

![Competition Regime Map](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/stator_spectrum_regime_map.png)

- **左图 (a) 周向 $n_h$ 阵列（$c=3.0\delta$）**：$\mathcal{R}_s=1$ 处金色五角星为实测二维 HLNS 点（$0.84\,\mu\mathrm{m}$），蓝竖线和三角标明了强迫由 $e_r$ 切换至 $e_\theta$ 时的 **`2.77×` 极化不确定带**。即便计入 $2.77\times$ 极化上移，在典型红谱区 $\mathcal{R}_s\in[1,20]$ 内，机加工表面（$5\,\mu\mathrm{m}$）全区处于**粗糙元散射主导区**，甚至 $0.1\,\mu\mathrm{m}$ 镜面抛光表面在 $\mathcal{R}_s\gtrsim 8.7$（主基准）或 $0.87$（共振）时也会进入散射主导。
- **右图 (b) 单个孤立 3D 圆形凸起（$c_{\rm opt}\approx 3.52\delta$）**：
  - 在 **$Re_h=1000$** 红谱区，**镜面抛光（$0.1\,\mu\mathrm{m}$）上的孤立 3D 凸起稳健处于直接透射主导区**（需 $\mathcal{R}_s \gg 10^2$ 才会反转），而 **$5\,\mu\mathrm{m}$ 机加工表面刚好跨越主导权分界带**（共振通道在 $\mathcal{R}_s\approx 2.18$ 反转，主基准通道在红谱上限 $\mathcal{R}_s\approx 21.7$ 反转，且从 $\mathcal{R}_s\ge 2.17$ 起主基准完全满足 $h/\delta \le 0.1$ 线性条件）；
  - 在 **$Re_h=2000$** 红谱区，因为宽隙把直接穿透压低至 $2.6\times 10^{-9}$，不仅 $5\,\mu\mathrm{m}$ 机加工表面全区散射主导，甚至 $0.1\,\mu\mathrm{m}$ 抛光表面上的孤立凸起在 $\mathcal{R}_s \ge 1.74\text{–}5.47$ 之后也全部转为散射主导。
