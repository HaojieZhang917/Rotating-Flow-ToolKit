# 光滑盘腔复传递率检验报告（基于静盘无散母涡二次雷诺应力源）

更新时间：2026-11-28  
**目录**：[results/hlns_smooth_gap/](file:///home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_smooth_gap/)  
**计算脚本**：[check_hlns_smooth_gap_transfer.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/check_hlns_smooth_gap_transfer.jl)  
**绘图脚本**：[plot_hlns_smooth_gap_transfer.py](file:///home/zhj/Rotating-Flow-ToolKit/LST/plot_hlns_smooth_gap_transfer.py)

---

## 1. 工况与无散二次雷诺应力源设置

使用层流 Batchelor 相似基流与二维全局 HLNS，比较差频逆向波 $n=-9,-11$ 在 $Re_h=1000\ (H_c=22.80\delta)$ 与 $Re_h=2000\ (H_c=35.92\delta)$ 下的跨隙传递。转盘系频率均为 $\omega_R/\Omega=8$，径向全域为 $[180,550]\delta$（两端抛物线海绵宽 $40\delta,\ 30\delta$，无阻尼物理区 $[220,520]\delta$），加密网格为 $N_z=72,\ \Delta r/\delta=0.5$。

静盘侧统一采用精确无散 Bödewadt 螺旋母涡包对 $(\boldsymbol{u}_a,\boldsymbol{u}_b)$ 的二次雷诺应力散度源 $\boldsymbol{f}_{\mathrm{NL}} = -\nabla\cdot(\boldsymbol{u}_a\otimes\boldsymbol{u}_b + \boldsymbol{u}_b\otimes\boldsymbol{u}_a)$（`nl_stator_rhs_2d` 与局部同源谱 `nl_stator_rhs_1d_global`），中心在 $r_*/\delta=330$，合成雷诺应力高斯半宽 $W_f=32\delta$，中心载波 $\alpha_0\delta=0.10$。

| $n$ | $Re_h$ | $H_c/\delta$ | 中心 $\lvert\sigma_{\rm eff}\rvert/(2K)$ | 源谱区间 $(\pm 2\sigma_\alpha)$ | 频段属性 |
|---:|---:|---:|---:|---:|---|
| $-9$ | $1000$ | $22.80$ | $3.241$ | $[3.035,\ 3.447]$ | 倏逝截断区（$m\delta\approx 0.111$） |
| $-9$ | $2000$ | $35.92$ | $2.838$ | $[2.799,\ 2.877]$ | 倏逝截断区（$m\delta\approx 0.109$） |
| $-11$ | $1000$ | $22.80$ | $1.063$ | $[0.857,\ 1.269]$ | 贴近惯性波截止边界 |
| $-11$ | $2000$ | $35.92$ | **$0.638$** | $[0.599,\ 0.677]$ | **传播惯性波导通带（$m=\mathrm{i}\times 0.0874/\delta$）** |

---

## 2. 物理空间观测站（$r_*=330\delta$）与局部谱积分对照

| $n$ | 模型口径 | $T_h(1000)$ | $T_h(2000)$ | 盘隙比 $2000/1000$ | $\arg T_u$ 跨盘隙变化 |
|---:|---|---:|---:|---:|---:|
| $-9$ | 局部单载波 $\alpha_0\delta=0.10$ | $0.04221$ | $0.01033$ | **$0.245$** | $+0.55^\circ$ |
| $-9$ | 局部匹配 $W_f=32\delta$ 波包谱积分 | $0.03206$ | $0.00821$ | **$0.256$** | $-0.67^\circ$ |
| $-9$ | 全局 HLNS，$r_*=330\delta$ 单站 | $0.02509$ | $0.00567$ | **$0.226$** | $-4.13^\circ$ |
| $-11$ | 局部单载波 $\alpha_0\delta=0.10$ | $0.09313$ | $0.08486$ | **$0.911$** | $+15.61^\circ$ |
| $-11$ | 局部匹配 $W_f=32\delta$ 波包谱积分 | $0.08184$ | $0.08097$ | **$0.989$** | $-40.84^\circ$ |
| $-11$ | 全局 HLNS，$r_*=330\delta$ 单站 | $0.07374$ | $0.08588$ | **$1.165$** | $-38.89^\circ$ |

全部求解相对残差为 $4.03\times 10^{-14} \sim 2.46\times 10^{-13}$；在无粘核心中下部 $[0.16, 0.55]H$，$n=-11$ 呈现显著负轴向压力功 $J_z = \frac{1}{2}\operatorname{Re}(\hat p\hat w^*) \approx -2\times 10^{-6} < 0$，证实机械能由静盘穿过旋转核心向转盘辐射。

---

## 3. 加窗径向波数谱逐波数对照（[wavenumber_comparison.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_smooth_gap/wavenumber_comparison.csv)）

在 $[220,465]\delta$ 施加顺应群延迟右移的非对称平顶余弦窗（$[270,420]\delta$ 平顶恒为 $1$，$[420,465]\delta$ 波谷处归零）消除群延迟波包右移失真后：

| $n$ | $\alpha\delta$ | $T_h(\alpha)$（$Re_h=1000$，HLNS / 局部） | $T_h(\alpha)$（$Re_h=2000$，HLNS / 局部） | 盘隙比 $2000/1000$（HLNS / 局部） | 展开相位 $\arg T_v$（$Re_h=1000$，HLNS / 局部） |
|---:|---:|---:|---:|---:|---:|
| $-9$ | $0.0461$（长波极点） | $0.07536\ /\ 0.13554$ | $0.02896\ /\ 0.06348$ | $0.384\ /\ 0.468$ | $-268.1^\circ\ /\ -346.3^\circ$ |
| $-9$ | $0.0797$ | $0.04779\ /\ 0.04909$ | $0.01490\ /\ 0.01564$ | $0.312\ /\ 0.319$ | $-133.5^\circ\ /\ -147.7^\circ$ |
| **$-9$** | **$0.1000$（载波）** | **$0.04277\ /\ 0.04221$** | **$0.01060\ /\ 0.01033$** | **$0.248\ /\ 0.245$** | **$-152.8^\circ\ /\ -149.5^\circ$** |
| $-11$ | $0.0602$ | $0.19902\ /\ 0.19834$ | $0.14570\ /\ 0.11478$ | $0.732\ /\ 0.579$ | $-104.7^\circ\ /\ -101.0^\circ$ |
| $-11$ | $0.0797$ | $0.12191\ /\ 0.13540$ | $0.12711\ /\ 0.11973$ | $1.043\ /\ 0.884$ | $-180.4^\circ\ /\ -169.6^\circ$ |
| **$-11$** | **$0.1000$（载波）** | **$0.08550\ /\ 0.09313$** | **$0.07800\ /\ 0.08486$** | **$0.912\ /\ 0.911$** | **$-222.0^\circ\ /\ -211.7^\circ$** |

图件见：[transfer_profiles.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_smooth_gap/transfer_profiles.png) · [inviscid_core.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_smooth_gap/inviscid_core.png) · [wavenumber_spectrum.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_smooth_gap/wavenumber_spectrum.png) 以及总教程图 4、图 5。
