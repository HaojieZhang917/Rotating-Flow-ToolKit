# Rotating-Flow-ToolKit / LST

本目录包含面向旋转圆盘与定转子腔体流动稳定性研究的三个独立项目模块：

1. [`rotor_stator_coupled_receptivity/`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity)
   - **研究主题**：定转子（Rotor–Stator）系统中的耦合模态感受性、壁面粗糙元散射、局部不稳定性及腔体端口传播验证。
   - **主要入口与验证脚本**：
     - [`VonKarmanLST.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/VonKarmanLST.jl) / [`CavityLST.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/CavityLST.jl)
     - [`validate_global_operator.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/validate_global_operator.jl)
     - [`validate_cavity_scattering.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/validate_cavity_scattering.jl)
     - [`validate_cavity_port.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/validate_cavity_port.jl)
   - **说明文档**：[`rotor_stator_coupled_receptivity/README.md`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_coupled_receptivity/README.md)

2. [`rotor_stator_resolvent/`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_resolvent)
   - **研究主题**：基于有限雷诺数定转子腔体线性算子的全局预解（Resolvent）增益分析与强迫-响应模态特征。
   - **主要脚本与结果**：
     - [`run_resolvent_poc.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_resolvent/run_resolvent_poc.jl)
     - [`plot_resolvent_poc.py`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_resolvent/plot_resolvent_poc.py)
     - [`results/summary.md`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_resolvent/results/summary.md)
   - **说明文档**：[`rotor_stator_resolvent/README.md`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotor_stator_resolvent/README.md)

3. [`rotating_thin_film_lst/`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst)
   - **研究主题**：旋转圆盘有限 Ekman 数三维自由液膜全局稳定性、径向演化基流、非平行 HLNS 感受性与谐波预解分析——统一架接薄膜 Kapitza–Shkadov 表面波（$E \gg 1$）与经典 von Kármán 边界层交叉流螺旋涡及 Lingwood 绝对不稳定性（$E \to 0$）。
   - **三大核心模块与主要报告**：
     - 核心求解器套件：[`src/RotatingFilmLST.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/src/RotatingFilmLST.jl)、[`src/DevelopingFilmBaseFlow.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/src/DevelopingFilmBaseFlow.jl)、[`src/FreeSurfaceHLNS.jl`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/src/FreeSurfaceHLNS.jl)
     - 完整数值实验套件：`01_validate_dual_limits.jl` ~ `08_energy_budget_and_phase_diagram.jl`（详见 [`rotating_thin_film_lst/README.md`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/README.md)）
     - 完整研究总报告与论文蓝本：[`results/FULL_STUDY_REPORT.md`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/FULL_STUDY_REPORT.md)（前期评估：[`results/PRELIMINARY_ASSESSMENT.md`](file:///home/zhj/Rotating-Flow-ToolKit/LST/rotating_thin_film_lst/results/PRELIMINARY_ASSESSMENT.md)）
