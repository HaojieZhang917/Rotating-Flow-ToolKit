# JFM 论文最终物理故事主线、审计修复记录与验证汇总

**更新日期**：2026-11-23  
**目标期刊**：*Journal of Fluid Mechanics*（转静子盘腔流动稳定性与感受性机理）  
**关联闭环报告**：
- [光滑盘腔跨隙传递报告](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_smooth_gap/report.md)
- [直接路径 vs. 粗糙元散射竞争报告](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_direct_vs_scattering/report.md)
- [物理粗糙度闭环与静盘谱竞争报告](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/report.md)

---

## 1. 审计后的最终核心科学论点（Hardened JFM Thesis）

### 题目候选
1. **Cross-gap filtering and roughness-mediated stator-to-rotor receptivity in a rotor–stator cavity**
2. **Wave-filtering and roughness-scattering competition from stator disturbances to rotor Type-I instability**

### 最终物理主线（经审计修正）
在封闭转静子盘腔中，旋转核心区对静盘侧非定常扰动充当**频率–径向波数低通滤波器**：
1. **第一阶段（跨隙筛选）**：能够直接激发转盘 Type-I 行波（$n_{\rm out}=16,\ \omega_R/\Omega=8$）的静盘短波在穿透旋转核心时经历强指数截断，盘隙由 $Re_h=1000$ 增至 $2000$ 时收敛幅值骤降 **$443\times$**；而低阶长波/近惯性频带扰动能够以高得多的效率穿过核心区到达转盘边界层外缘。
2. **第二阶段（转盘局部与共振尾迹双重散射机理）**：
   - 在**亚临界定常尾迹主基准**（$n_f=-8,\ n_h=24$，脱离活跃尾迹区的干净平台 $r\in[396,420]$）下，散射由**粗糙元定常尾迹与长波在转盘层内部的体积交叉对流**主导（强于壁面几何位移项 $18\text{–}20\times$），到达速度归一化散射感受性 $|A_{\rm scat}|/|U_{\rm edge}|$ 跨越两个盘隙高度解耦保持 **$0.419$ 对 $0.366$**，并将全局临界高度 $h^*/\delta$ 推低 **$198\times$**。
   - 在**超临界定常横流涡/核心增长波共振上界**（$n_f=-10,\ n_h=26$，Briggs–Bers 审计揭示其激发了线性不稳定定常横流涡 $\alpha\delta=0.338-0.0057\mathrm{i}$ 与强增长核心入射模态 $\alpha\delta=0.159-0.039\mathrm{i}$）下，长距离三波耦合使散射响应进一步放大一个数量级。
3. **物理尺度与工程竞争分区**：按等静盘外缘速度（及源带 `[292,316]` RMS）与延展入射波（$W_f=\infty$，经 $c=1.5, 3.0, 6.0\delta$ 二维 HLNS 在 $1.04\text{–}1.71\times$ 内验证，且 $e_r\to e_\theta$ 极化差异受控在 $2.77\times$ 内）闭合后：在典型长波占优红谱区 $\mathcal{R}_s\in[1,20]$ 内，较宽盘隙（$Re_h=2000$）或精密机加工表面（$5\,\mu\mathrm{m}$）上的周期粗糙阵列乃至共振孤立凸起均进入**散射主导区**；仅在窄隙（$Re_h=1000$）且转盘保持镜面抛光（$0.1\,\mu\mathrm{m}$）无周期阵列缺陷时，孤立微凸起才停留在直接穿透主导区。

---

## 2. 全链路漏洞审计修正清单（已落实至代码、数据与报告）

| 审计发现的问题 | 最终处置与修正结果 | 验证状态 |
|---|---|---|
| **漏洞 1**：$n_f=-10\ (n_h=26)$ 实际含线性不稳定定常横流涡与强增长核心模态，且 `[360,384]` 窗口仍处 $n_f=-8$ 尾迹源区内部（拟合误差 24%） | 将 **$n_f=-8$ 提升为亚临界尾迹主基准**、将 $n_f=-10$ 精准定位于 **共振三波放大上界**；散射观测窗推后至脱离活跃源区的 **`[396, 420]` 干净平台**（四组 `mismatch_400` 降至 $2.94\%\text{–}3.95\%$，`adj` 与 `fit` 吻合 $1\%\text{–}2\%$） | 已重算写入 `refined/case_summary.csv` 并重绘 [direct_vs_scattering_gap.png](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_direct_vs_scattering/direct_vs_scattering_gap.png) |
| **漏洞 2**：到达转盘的长波入射场沿径向铺展，致使紧支 $W_f=12\delta$ 卷积公式在 $c=6\delta$ 高估 $3.49\times$、$c=14\delta$ 外推失真 | 改用延展入射极限 **$W_f=\infty$ 主模型**并叠加 `[W_f=12δ, W_f=∞]` 包络带，横轴收紧到实测紧凑区 $c/\delta\in[0.5,8.0]$；新增 $c=1.5,\ 3.0,\ 6.0\delta$ 三点 HLNS 抽检全部与 $W_f=\infty$ 吻合至 **$1.04\text{–}1.71\times$** | 已重算 [bump_spot_check.csv](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/bump_spot_check.csv) 并重绘 [physical_roughness_width.png](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/physical_roughness_width.png) |
| **漏洞 3**：仅用纯 $e_r$ 体强迫、单点 $r=304\delta$ 静盘标度，缺少极化敏感性与源带积分核对 | 完成 `[292,316]` 源带 RMS 校验（与 $r=304\delta$ 单站比 `32.03` 对 `32.53` 仅差 **1.6%**）；同算子验证 $e_r\to e_\theta$ 使 $h^*_f$ 几乎不变（`0.948`）且 **$h^*_U$ 仅漂移 `2.77×`**，已在图 2 显式标示不确定棒 | 已验证 [polarization_check.csv](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/polarization_check.csv) 与 [stator_spectrum_regime_map.png](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/stator_spectrum_regime_map.png) |
| **漏洞 4**：`ds_local_hstar` 漏乘高斯有限宽度因子 $1.562$；`refined/case_summary.csv` 存有 `Re_h=2000` `N=64` 脏直接值；Type-II 全局算例失败 | 补乘 $\sqrt{12^2+10^2}/10=1.562$；`refined/case_summary.csv` 统一替换并锁定 `N=128` 收敛真值 `2.5978e-9`；将失败的 `hlns_type_ii_scattering` 整夹隔离归档至 [\_archive/](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/_archive/)，正文仅引用局部 Type-II 结果 | 已校验 `--reprocess` 与归档完整 |

---

## 3. 最终论文结构（6 节主线）与跨节一致性说明

### 参数桥接说明（避免评审觉得参数跳跃）
- **§3 光滑盘腔滤波**选用 $R=330\delta,\ W_f=32\delta,\ n=-9,-11$ 的物理动机是：**需要较窄径向源谱（$\sigma_\alpha\approx 0.031/\delta$）和远离临界点下游的高稳定核心平台，以将单一倏逝/惯性波频带响应从转盘不稳定增长尾迹中剥离出来，从而在波数域严格对齐局部理论与均匀核心解析模型**（全局 vs 局部传递率仅差 $5\%\text{–}7\%$，盘隙倍率 $0.248$ 对 $0.244$、$0.861$ 对 $0.894$）。
- **§4–§5 粗糙元散射竞争**切换至 $r_0=304\delta,\ W_f=12\delta$ 的物理动机是：**$r=304\delta$ 位于目标 Type-I（$n_{\rm out}=16, \omega_R=8$）下支中性曲线内侧刚起振的强感受性区，适合在有限径向计算域 $[180,550]\delta$ 内激发并在下游 $[396,420]\delta$ 形成信噪比极佳的出射平台**（同时包含局部理论全在 $R=330\delta$ 的塌缩和基流稳健性相互补充）。

### 逐节正文框架与最终图件清单（约 8 张）

1. **§1 Introduction**：静盘早失稳引发外源扰动 $\to$ 盘腔跨隙感受性的两路径科学问题。
2. **§2 Formulation & Global Linear Framework**：Batchelor 基流、局部 LST/伴随理论、二维非平行 HLNS 与空间正交伴随投影折叠法。
   - **Fig. 1**：双路径竞争与几何坐标系示意图（在 [stator_body_force_schematic.png](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_smooth_gap/stator_body_force_schematic.png) 基础上增补粗糙元散射支路）。
3. **§3 Cross-Gap Filtering by the Rotating Core**：含多普勒修正有效频率的无粘核心滤波机理与光滑盘腔二维 HLNS–局部波数谱定量对照。
   - **Fig. 2**：[gap_filter_verification.png](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/gap_filter/gap_filter_verification.png)（局部滤波频段/指数衰减检验）
   - **Fig. 3**：[inviscid_core.png](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_smooth_gap/inviscid_core.png) + [wavenumber_spectrum.png](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_smooth_gap/wavenumber_spectrum.png)（注：文中严守口径——无粘理论准确揭示指数衰减趋势与惯性带穿透切换，对轴向速度复剖面仅作定性核心尺度基准）。
4. **§4 Direct vs. Roughness-Scattering Competition in Global HLNS**：$N_z=128$ 直接路径高阶收敛（$443\times$ 跨隙截断）、干净平台 `[396,420]`、体积交叉对流主导（$18\text{–}265\times$）、主基准 $n_f=-8$ 跨隙解耦（`0.419` vs `0.366`）与共振 $n_f=-10$（定常横流涡 $n_h=26$ 协同增长）的机制对比。
   - **Fig. 4**：[mechanism_2d_fields.png](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_direct_vs_scattering/mechanism_2d_fields.png)
   - **Fig. 5**：[direct_vs_scattering_gap.png](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_direct_vs_scattering/direct_vs_scattering_gap.png) + [boundary_layer_source_profiles.png](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_direct_vs_scattering/boundary_layer_source_profiles.png)
5. **§5 Physical Roughness Scaling & Stator-Spectrum Competition Map**：静盘外缘速度标度与源带 RMS 一致性、三宽度（$1.5,3.0,6.0\delta$）无调幅 HLNS 验证 $\eta_{W_f=\infty}$、$e_r/e_\theta$ 极化界（$2.77\times$）、阵列与孤立 3D 凸起微米阈值及 $\mathcal{R}_s\in[1,20]$ 分区。
   - **Fig. 6**：[physical_roughness_width.png](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/physical_roughness_width.png)
   - **Fig. 7**：[stator_spectrum_regime_map.png](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/stator_spectrum_regime_map.png)
6. **§6 Robustness, Scope & Conclusions**：
   - 转盘层局部耦合普适性（[collapse.png](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/coupling_collapse/collapse.png)，注意严格区分：**转盘耦合系数 $|\Lambda_{u,v}^{\rm dir}|$ 跨 $Re_h=1000\text{–}3000$ 塌缩偏差 $<2\%$，而用无粘刚性盖代替全局传播预测 $h^*$ 的分布仍存在 3–4 量级离散**）；
   - 静盘混合长/SA 湍流基流局部稳健性（[baseflow_sensitivity.png](file:////wsl.localhost/Ubuntu-24.04/home/zhj/Rotating-Flow-ToolKit/LST/results/baseflow_sensitivity/baseflow_sensitivity.png)，包含局部 Type-I 与 Type-II 稳健性对比）；
   - 适用边界：线性小粗糙度（$h/\delta\lesssim 0.1$）、合成红谱比 $\mathcal{R}_s$、无轮毂/机匣端壁与时域非线性项；全球 Type-II 与真实静盘 DNS 互谱明确列为未来工作。

---

## 4. 下周导师讨论聚焦清单（更新后仅剩 3 个决策项）

1. **§6 稳健性是否全量进正文**：是否将局部“转盘耦合系数 `<2%` 塌缩”和“静盘混合长/SA 湍流基流敏感性”并入 §6，增强物理普适性论证？
2. **冲击 JFM 前是否微补两组纯补充算例**：例如将 Fig. 1 绘成统一的转静腔机理总图（可直接重绘），以及探讨是否有必要在投稿前再补 1 组**更高频率 $\omega_R$ 或亚临界更上游 $r_h$** 的快速对照。
3. **主/共振双视角叙事定调**：与导师确认是否采用本次审计提出的叙事亮点——**同时报道 $n_f=-8$ 亚临界干净散射与 $n_f=-10$ 超临界定常横流涡共振放大**（把原先的模态干扰变成有深度的旋转盘稳定性发现）。
