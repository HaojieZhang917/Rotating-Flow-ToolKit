# 定转子腔体跨隙感受性源无关输入–输出分析（Audited Paper-2 Resolvent Suite）

本目录包含严格遵照 2026-12-08 审计报告重构与收窄后的 **Paper 2 源无关输入–输出与复合粗糙散射预解分析（Source-Agnostic Input–Output & Composite Roughness-Scattering Analysis）** 模块化代码、完整审计验证表与出版级图表。

> **隔离约定**：本目录仅通过相对路径只读复用 `../rotor_stator_coupled_receptivity/HLNSHelpers.jl` 提供的底层 Chebyshev–FD 网格与局部模态算子，**不修改 `rotor_stator_coupled_receptivity/`（Paper 1）中的任何文件**。

---

## 核心选题定位（收窄后单主轴）

继承 Paper 1 已建立的旋转核三态波导机制（C0.1）与冻结涡黏 Boussinesq 框架（C4.2），Paper 2 聚焦回答一个独立的核心问题：

> **在不依赖任何人为构造涡包源与特定静盘湍流谱假设的前提下，微粗糙散射通道在何种静盘短/长波强迫谱比 $\Upsilon_\tau$ 范围内主导转盘 Type-I 横流波感受性？**

核心显式定律（对称输入窗口 $\mathcal{W}_{\mathrm{stat}}$ 下，目标模态 $n_{\mathrm{out}}=+16,\ \omega_R/\Omega=8$）：
$$h^*(n_f;\, \Upsilon_\tau) = h^*_{\mathrm{iso}}(n_f)\,\Upsilon_\tau, \qquad \Upsilon_\tau \equiv \sqrt{\frac{E_\tau(n_{\mathrm{out}},\,\omega_R + n_{\mathrm{out}})}{E_\tau(n_f,\,\omega_R + n_f)}}$$
其中 $h^*_{\mathrm{iso}}(n_f)$ 为等谐波强迫能量（$\Upsilon_\tau = 1$）下的纯算子路径平局高度，同时给出确定性最坏空间相干（$\sigma_1$）与 $u_\tau(r)^4$ 加权空间非相干（$G_{\mathrm{inc}}$）两种口径。

---

## 目录结构

### 1. 审计后正式主线代码（`results/paper2_audited/`）

- `src/RotorStatorResolvent.jl`：审计修复后的核心算子与统计输入–输出库
  - **R1 轴对称连续方程精确满足**：对径向插值局部相似 SA/ML 基流 $(U_r, U_\theta)$，采用 Chebyshev 谱原函数积分重建 $U_z(r,\zeta)$（严格满足双壁无穿透 $U_z(r,0)=U_z(r,Z)=0$，实测非冻结基流相对散度残差由修复前的 $18.1\%$ 降至 $1.0\times 10^{-7}\text{–}3.6\times 10^{-7}$）。
  - **Y5 准确物理表述**：基流为局部相似 SA/ML 剖面径向插值（辅以 $C^2$ 光滑海绵区边界延拓），扰动耗散项为冻结涡黏线性化 Boussinesq 应力 $-\nabla\cdot[2(1+\nu_t(r,\zeta))\mathbf{S}(\mathbf{u})]$（$\nu_t'=0$）。
  - **R4 严格对称静盘输入窗口**：直接路径与粗糙散射路径强制共享完全一致的静盘雷诺应力径向窗（基准窗 $W_2 = [236, 248, 360, 372]\delta$，下游双正交模态提取截面 $r_{\mathrm{eval}} = 410\delta$ 折叠至 $r_{\mathrm{ref}} = 348\delta$）。
  - **Y1 解析 $C^\infty$ 核心涡黏约束掩膜**：支持 $\alpha_{\mathrm{core}} \in [0, 1]$ 连续缩放旋转核残余涡黏（采用无 Gibbs 振铃的有理 Klebanoff 形式），严格分离静盘层涡黏与核心区涡黏效应。
  - **R2 边界层内对流采样与谱尾敏感性核**：在静盘边界层内部 $\eta/\delta_{s,99} \in \{0.25, 0.50, 0.75\}$（均满足 $U_{\theta,c}/r < K$）提取对流速度，并提供 `Lorentzian`、`Exponential`、`Gaussian` 三种频率展宽谱尾作为示例谱敏感性检验。
- `audit_01_validation_and_independence.jl`：全面数值与物理审计脚本
  - `[1]` 冻结算子恒等校验（`8.45e-16`）与非冻结基流连续性自检（`a1_continuity_verification.csv`）；
  - `[2]` 轴向阶数 $N_z \in [56, 104]$ 与径向步长 $\Delta r \in \{1.0, 0.5\}\delta$ 收敛性检验（`a1_grid_convergence.csv`）；
  - `[3]` 对称窗口宽度（$W_1/W_2/W_3$）、Paper 1 全域 `[180, 550]` 与软化海绵层无关性审计，定量标记内部收敛射线与贴边模态（`a1_window_domain_independence.csv`）；
  - `[4]` 核心区 vs 静盘层冻结涡黏敏感性扫描（`a1_core_nut_sensitivity.csv`）；
  - `[5]` 与 Paper 1 论断 C4.2（冻结 SA $R_0=304\delta$ 确定性涡对源）的一对一定量对账（`a1_paper1_reconciliation.csv`）。
- `audit_02_source_agnostic_and_appendix_kl.jl`：核心结果与附录随机粗糙度计算脚本
  - 相干（$\sigma_1$）与空间非相干（$G_{\mathrm{inc}}$）等谱算子增益及平局高度谱（`a2_operator_harmonic_gains.csv`）；
  - 示例有色谱在 3 处边界层内高度 × 3 种谱尾函数下的投影谱比 $\Upsilon_{\tau,\mathrm{eff}}$ 敏感性矩阵（`a2_colored_tail_sensitivity.csv`）；
  - 附录：二维各向同性随机粗糙表面的等谱路径平局均方根 $R_{q,\mathrm{parity,iso}}/\delta$ 与归一化模态感受性效率 $\mathcal{K}_{R_q}(\ell_h)$（`a2_appendix_kl_parity.csv`，严格定义为路径主导平局值而非绝对转捩阈值）。
- `plot_paper2_audited.py`：生成 4 张 300 DPI 审计合规出版级图表（`fig_a01_*.png`–`fig_a04_*.png`）。

### 2. 早期历史存档（已废止，请勿引用其数值）

- `run_resolvent_poc.jl`、`01_audit_sa_and_type2_relay.jl`、`02_three_level_forcing_hierarchy.jl`、`03_2d_transition_spectrum_map.jl` 及 `results/paper2_resolvent/`：审计前探索阶段留存，已被上述 `audit_01`、`audit_02` 与 `results/paper2_audited/` 全面替代。

---

## 运行方式

```bash
# 1. 运行连续性、网格收敛性、窗口/域/海绵层无关性、核心涡黏与 Paper-1 对账审计
/home/zhj/.juliaup/bin/julia audit_01_validation_and_independence.jl

# 2. 运行源无关谱比定律、示例谱尾敏感性与附录 KL 随机粗糙度路径平局诊断
/home/zhj/.juliaup/bin/julia audit_02_source_agnostic_and_appendix_kl.jl

# 3. 生成 4 张 300 DPI 审计后正式图表
/home/zhj/miniforge3/envs/petsc-env/bin/python plot_paper2_audited.py
```

---

## 审计后核心收敛基准数值（对称窗口 $W_2=[236,248,360,372]\delta$）

| 定量指标（目标 Type-I 模态 $n_{\mathrm{out}}=+16,\ \omega_R/\Omega=8$） | $Re_h = 1000$ | $Re_h = 2000$ | 审计核查状态 |
| :--- | :---: | :---: | :--- |
| 非冻结 SA 基流连续方程相对残差 $\max\lvert\nabla\cdot\mathbf{U}\rvert / \max\lvert 2F\rvert$ | $3.58\times 10^{-7}$ | $3.18\times 10^{-7}$ | R1 通过（壁面穿透 $<10^{-15}$） |
| 光滑直接模态增益：相干 $\sigma_1^{\mathrm{dir}}$ / 非相干 $G_{\mathrm{inc}}^{\mathrm{dir}}$ | $3.76\times 10^{-7}$ / $8.07\times 10^{-9}$ | $1.69\times 10^{-9}$ / $3.75\times 10^{-11}$ | R4 对称窗口下宽间隙衰减逾 200 倍 |
| 惯性波导散射增益（$n_f=-11\to 16,\ h_{\mathrm{ref}}=0.01\delta$）：$\sigma_1^{\mathrm{sc}}$ / $G_{\mathrm{inc}}^{\mathrm{sc}}$ | $1.16\times 10^{-4}$ / $2.77\times 10^{-6}$ | $9.24\times 10^{-5}$ / $2.18\times 10^{-6}$ | 内部收敛（$r^*=330\text{–}343\delta$，贴边率 $\le 11.1\%$） |
| 等谱（$\Upsilon_\tau=1$）相干平局高度 $h^*_{\mathrm{iso,coh}}(-11)/\delta$ | $3.23\times 10^{-5}$ | $1.83\times 10^{-7}$ | 域扩至 `[180,550]` 偏差 $<0.1\%$ |
| 等谱（$\Upsilon_\tau=1$）非相干平局高度 $h^*_{\mathrm{iso,inc}}(-11)/\delta$ | $2.91\times 10^{-5}$ | $1.72\times 10^{-7}$ | 非相干/相干比 $0.90\text{–}0.94$（高度稳健） |
| 全层流核心（$\alpha_{\mathrm{core}}=0$）散射增益 $\sigma_1^{\mathrm{sc}}(-11)$ 相对变化 | $+10.8\%$ | $+9.3\%$ | Y1 通过（波导透射不依赖核心区 $\nu_t$） |
| 示例有色谱有效谱比范围 $\Upsilon_{\tau,\mathrm{eff}}(-11)$（3 高度 × 3 谱尾） | $[5.2\times 10^{-3},\ 0.20]$ | $[5.0\times 10^{-3},\ 0.19]$ | R2 通过（所有谱尾下均满足 $\Upsilon_{\tau,\mathrm{eff}} < 1$） |
| 附录二维随机粗糙度等谱路径平局值 $R_{q,\mathrm{parity,iso}}(-11,\ \ell_h=5\delta)/\delta$ | $1.31\times 10^{-4}$ | $7.64\times 10^{-7}$ | R6 合规（严格定义为等谱路径平局值） |
