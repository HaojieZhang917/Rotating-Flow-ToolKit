# 物理粗糙度几何换算与静盘扰动谱竞争闭环报告（静盘无散雷诺应力源版）

更新时间：2026-11-28  
**目录**：[results/hlns_roughness_closure/](file:///home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/)  
**计算脚本**：[compute_hlns_roughness_closure.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/compute_hlns_roughness_closure.jl)  
**绘图脚本**：[plot_hlns_roughness_closure.py](file:///home/zhj/Rotating-Flow-ToolKit/LST/plot_hlns_roughness_closure.py)

---

## 1. 静盘边界层外缘速度标度与母涡倾角敏感性（[stator_edge_scaling.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/stator_edge_scaling.csv) · [polarization_check.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/polarization_check.csv)）

| $Re_h$ | $n_f$（定位） | 母涡倾角 | $U_{s,\rm dir}$ | $U_{s,\rm inc}$ | 自然谱比 $\mathcal{R}_{s,\rm NL}$ | 源带 RMS 比 | 等母涡 $h^*_{\rm NL}/\delta$ | 等外缘锚点 $h^*_U/\delta$ |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| $1000$ | **$-8$（主基准）** | $\pm 16^\circ$ | $2.665\times 10^{-3}$ | $1.182\times 10^{-2}$ | **$4.434$** | $4.841$ | $4.676\times 10^{-5}$ | **$2.073\times 10^{-4}$** |
| $2000$ | **$-8$（主基准）** | $\pm 16^\circ$ | $2.647\times 10^{-3}$ | $1.198\times 10^{-2}$ | **$4.527$** | $4.941$ | $2.687\times 10^{-7}$ | **$1.217\times 10^{-6}$** |
| $1000$ | $-10$（共振上界） | $\pm 16^\circ$ | $2.665\times 10^{-3}$ | $1.713\times 10^{-2}$ | $6.428$ | $6.604$ | $1.006\times 10^{-6}$ | $6.464\times 10^{-6}$ |
| $2000$ | $-10$（共振上界） | $\pm 16^\circ$ | $2.647\times 10^{-3}$ | $1.734\times 10^{-2}$ | $6.550$ | $6.721$ | $1.731\times 10^{-8}$ | $1.134\times 10^{-7}$ |
| $1000$ | $-8$（倾角对照） | $\pm 74^\circ$ | $1.068\times 10^{-3}$ | $1.142\times 10^{-2}$ | $10.693$ | $11.665$ | $1.048\times 10^{-5}$ | **$1.121\times 10^{-4}$（$0.541\times$）** |

---

## 2. 无调制光滑高斯凸起二维 HLNS 直算校验（[bump_spot_check.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/bump_spot_check.csv)）

| 半宽 $c/\delta$ | $\lvert A_{\rm scat,adj}\rvert_{[396,420]}$ | $\lvert A_{\rm scat,fit}\rvert_{[396,420]}$ | `mismatch` (400) | $\lvert A_{\rm vol}\rvert/\lvert A_{\rm wall}\rvert$ | HLNS 实测效率比 | 延展波 $\eta_{\rm flat}(c)$ | 紧支 $\eta_{W_f=12}(c)$ | 对 $\eta_{\rm flat}$ 倍数 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **$1.5$** | $3.643\times 10^{-5}$ | $3.657\times 10^{-5}$ | $4.78\%$ | $7.0\times$ | **$0.1651$** | $0.1259$ | $0.1631$ | **$1.311\times$** |
| **$3.0$** | $3.405\times 10^{-5}$ | $3.462\times 10^{-5}$ | $6.51\%$ | $7.1\times$ | **$0.1543$** | **$0.1490$** | $0.1961$ | **$1.035\times$** |
| **$6.0$** | $3.933\times 10^{-6}$ | $4.560\times 10^{-6}$ | $20.20\%$ | $7.5\times$ | **$0.0178$** | **$0.0365$** | $0.0744$ | **$2.050\times$** |

---

## 3. 最敏感宽度与微米级临界粗糙度汇总（[optimal_widths.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/optimal_widths.csv)，$\delta_{\rm ref}=0.5\,\mathrm{mm}$）

| 构型 | $Re_h$ | $n_f$ | $c_{\rm opt}/\delta$ | $h^*_{\mathrm{opt},U}/\delta$ | $\mathcal{R}_s=1$ 微米高 | 自然母涡 $\mathcal{R}_{s,\rm NL}$ 微米高 |
|---|---:|---|---:|---:|---:|---:|
| 周向 $n_h$ 阵列 | $1000$ | $-8$ | $2.54$ | $2.70\times 10^{-3}$ | $1.35\,\mu\mathrm{m}$ | **$0.30\,\mu\mathrm{m}$** |
| 周向 $n_h$ 阵列 | $2000$ | $-8$ | $2.54$ | $1.58\times 10^{-5}$ | $0.0079\,\mu\mathrm{m}$ | **$0.0017\,\mu\mathrm{m}$** |
| 周向 $n_h$ 阵列 | $1000$ | $-10$ | $2.54$ | $8.40\times 10^{-5}$ | $0.042\,\mu\mathrm{m}$ | $0.0065\,\mu\mathrm{m}$ |
| 周向 $n_h$ 阵列 | $2000$ | $-10$ | $2.54$ | $1.47\times 10^{-6}$ | $0.00074\,\mu\mathrm{m}$ | $0.00011\,\mu\mathrm{m}$ |
| 单颗 3D 圆凸起 | $1000$ | $-8$ | $3.52$ | $3.47\times 10^{-1}$ | $173.6\,\mu\mathrm{m}$ | $39.2\,\mu\mathrm{m}$ |
| 单颗 3D 圆凸起 | $2000$ | $-8$ | $3.52$ | $2.03\times 10^{-3}$ | **$1.01\,\mu\mathrm{m}$** | **$0.22\,\mu\mathrm{m}$** |
| 单颗 3D 圆凸起 | $1000$ | $-10$ | $3.51$ | $1.09\times 10^{-2}$ | $5.45\,\mu\mathrm{m}$ | $0.85\,\mu\mathrm{m}$ |
| 单颗 3D 圆凸起 | $2000$ | $-10$ | $3.51$ | $1.90\times 10^{-4}$ | $0.095\,\mu\mathrm{m}$ | $0.015\,\mu\mathrm{m}$ |

图件见：[physical_roughness_width.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/physical_roughness_width.png) · [stator_spectrum_regime_map.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_roughness_closure/stator_spectrum_regime_map.png) 以及总教程图 9、图 10。
