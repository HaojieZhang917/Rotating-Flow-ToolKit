# 二维全局 HLNS 下的直接激发与粗糙元散射竞争报告（静盘无散雷诺应力源版）

更新时间：2026-11-28  
**目录**：[results/hlns_direct_vs_scattering/](file:///home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_direct_vs_scattering/)  
**计算脚本**：[compute_hlns_direct_vs_scattering.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/compute_hlns_direct_vs_scattering.jl) · [export_jfm_modal_fields.jl](file:///home/zhj/Rotating-Flow-ToolKit/LST/export_jfm_modal_fields.jl)  
**绘图脚本**：[plot_hlns_direct_vs_scattering.py](file:///home/zhj/Rotating-Flow-ToolKit/LST/plot_hlns_direct_vs_scattering.py)

---

## 1. 算例设置与后处理口径

全域为 $180\le r/\delta\le 550$，目标模态为转盘 Type-I 分支 $(n_{\rm out}=16,\ \omega_R/\Omega=8)$，源与粗糙元中心固定于 $r_0=304\delta$（雷诺应力高斯半宽 $W_f=12\delta$，粗糙包络半宽 $W_0=10\delta$，参考粗糙高度 $h_0=0.01\delta$）。所有特征模态统一在 $\zeta_{\rm norm}=1.5116\delta$ 归一化，并经 WKB 积分折回至统一参考站 $r_*=348\delta$。直接路径取无源窗 $[360,384]\delta$，散射路径取脱离粗糙尾迹后的干净平台 $[396,420]\delta$。

---

## 2. 直接路径高阶谱收敛审计（[direct_convergence.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_direct_vs_scattering/direct_convergence.csv)）

| $Re_h$ | 网格 $(N_z,\Delta r/\delta)$ | 域 $[r_{\rm in},r_{\rm out}]/\delta$ | 未知量 | 求解残差 | $\lvert A_{\rm dir,adj}\rvert_{[360,384]}$ | $\lvert A_{\rm dir,fit}\rvert_{[360,384]}$ | 剖面失配 $(360/384)$ |
|---:|---|---|---:|---:|---:|---:|---:|
| $1000$ | $(64,\ 0.50)$ | $[220,460]$ | $124,035$ | $3.14\times 10^{-14}$ | $1.0316\times 10^{-6}$ | $1.0622\times 10^{-6}$ | $4.8\%\ /\ 1.6\%$ |
| **$1000$** | **$(72,\ 0.25)$** | $[220,460]$ | $278,619$ | $4.44\times 10^{-14}$ | **$1.0320\times 10^{-6}$** | **$1.0621\times 10^{-6}$** | **$4.8\%\ /\ 1.6\%$** |
| $2000$ | $(64,\ 0.50)$ | $[220,460]$ | $124,035$ | $2.30\times 10^{-14}$ | $2.5738\times 10^{-6}$ | $2.5540\times 10^{-6}$ | $0.6\%\ /\ 0.7\%$ |
| $2000$ | $(72,\ 0.25)$ | $[220,460]$ | $278,619$ | $3.11\times 10^{-14}$ | $2.0263\times 10^{-8}$ | $1.9665\times 10^{-8}$ | $4.7\%\ /\ 1.6\%$ |
| $2000$ | $(80,\ 0.50)$ | $[230,430]$ | $129,043$ | $2.23\times 10^{-13}$ | $8.2867\times 10^{-9}$ | $8.4245\times 10^{-9}$ | $9.3\%\ /\ 3.3\%$ |
| $2000$ | $(96,\ 0.50)$ | $[230,430]$ | $154,691$ | $1.73\times 10^{-13}$ | $2.2272\times 10^{-9}$ | $2.8965\times 10^{-9}$ | $23.0\%\ /\ 11.5\%$ |
| $2000$ | $(112,\ 0.50)$ | $[230,430]$ | $180,339$ | $4.55\times 10^{-13}$ | $2.2027\times 10^{-9}$ | $2.8671\times 10^{-9}$ | $23.1\%\ /\ 11.6\%$ |
| **$2000$** | **$(128,\ 0.50)$** | $[230,430]$ | $205,987$ | $2.38\times 10^{-12}$ | **$2.2079\times 10^{-9}$** | **$2.8738\times 10^{-9}$** | **$23.1\%\ /\ 11.6\%$** |

---

## 3. 等母涡能量下直接 vs 散射竞争总表（[refined/case_summary.csv](file:///home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_direct_vs_scattering/refined/case_summary.csv)）

| $Re_h$ | $n_f$（类型） | 收敛 $\lvert A_{\rm dir}\rvert$ | $\lvert A_{\rm scat,adj}\rvert_{[396,420]}$ | $\lvert A_{\rm scat,fit}\rvert_{[396,420]}$ | `mismatch` (400) | $\lvert A_{\rm wall}\rvert$ | $\lvert A_{\rm vol}\rvert$ | $\frac{\lvert A_{\rm scat}\rvert}{\lvert U_{\rm edge}\rvert}$ | 等母涡 $h^*_{\rm NL}/\delta$ | 局部 1D $h^*_{\rm Gauss}/\delta$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $1000$ | **$-8$（主基准）** | $1.032\times 10^{-6}$ | $2.207\times 10^{-4}$ | $2.229\times 10^{-4}$ | $4.09\%$ | $3.378\times 10^{-5}$ | $2.543\times 10^{-4}$ | **$0.327$** | **$4.68\times 10^{-5}$** | $8.63\times 10^{-5}$ |
| $2000$ | **$-8$（主基准）** | $2.208\times 10^{-9}$ | $8.216\times 10^{-5}$ | $8.282\times 10^{-5}$ | $3.20\%$ | $1.264\times 10^{-5}$ | $9.400\times 10^{-5}$ | **$0.230$** | **$2.69\times 10^{-7}$** | $5.31\times 10^{-7}$ |
| $1000$ | $-11$（惯性波导通带） | $1.032\times 10^{-6}$ | $4.069\times 10^{-4}$ | $5.279\times 10^{-4}$ | $18.56\%$ | $2.698\times 10^{-5}$ | $4.196\times 10^{-4}$ | $0.277$ | **$2.54\times 10^{-5}$** | $1.29\times 10^{-5}$ |
| $2000$ | $-11$（惯性波导通带） | $2.208\times 10^{-9}$ | $1.023\times 10^{-4}$ | $9.990\times 10^{-5}$ | $8.16\%$ | $1.367\times 10^{-5}$ | $9.086\times 10^{-5}$ | $0.170$ | **$2.16\times 10^{-7}$** | $2.89\times 10^{-8}$ |
| $1000$ | $-10$（共振上界） | $1.032\times 10^{-6}$ | $1.026\times 10^{-2}$ | $1.050\times 10^{-2}$ | $3.94\%$ | $2.412\times 10^{-5}$ | $1.027\times 10^{-2}$ | $10.806$ | **$1.01\times 10^{-6}$** | $2.56\times 10^{-5}$ |
| $2000$ | $-10$（共振上界） | $2.208\times 10^{-9}$ | $1.276\times 10^{-3}$ | $1.335\times 10^{-3}$ | $5.13\%$ | $8.788\times 10^{-6}$ | $1.270\times 10^{-3}$ | $2.895$ | **$1.73\times 10^{-8}$** | $1.70\times 10^{-7}$ |

图件见：[mechanism_2d_fields.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_direct_vs_scattering/mechanism_2d_fields.png) · [direct_vs_scattering_gap.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_direct_vs_scattering/direct_vs_scattering_gap.png) · [boundary_layer_source_profiles.png](file:///home/zhj/Rotating-Flow-ToolKit/LST/results/hlns_direct_vs_scattering/boundary_layer_source_profiles.png) 以及总教程图 6、6b、7、8。
