# LST：定转子腔转盘边界层行进波的感受性

研究问题：定转子腔中，静盘侧已经湍流化而转盘层仍是层流。静盘侧的非定常扰动与转盘上的粗糙元共同作用，怎样激发转盘层中的**行进**失稳波？（粗糙元单独只能激发定常模态。）

完整的物理主线、推导和结果解读见学习讲义 [`notes/rotor_stator_lecture/lecture.pdf`](notes/rotor_stator_lecture/lecture.pdf)（源文件 `lecture.md`，HTML 版 `lecture.html`）。

## 主线与对应代码

| 环节 | 内容 | 代码 | 结果目录 `results/` |
|---|---|---|---|
| 工具 | 单盘 von Kármán LST（验证算例），已修正二阶双线性项的 1/R 错误 | `VonKarmanLST.jl`、`solve_six_state_lns.jl`、`lab_stationary_core.jl`、`traveling_map_core.jl`、`local_mode_tracking.jl` | — |
| 工具 | 腔体模块：Batchelor 基流（含湍流静盘层的混合长 / SA 闭合）、转盘系空间算子（P_N–P_{N−2} 压力格式）、留数、二阶散射 | `CavityLST.jl` | — |
| 单盘验证 | 复现 Thomas (2024) 图 2：行进波中性曲线与增长率图 | `compute_traveling_growth_maps.jl`、`plot_traveling_growth_maps.py` | `traveling_growth_maps/` |
| 单盘验证 | 涡波 × 粗糙元的行进波感受性（复数 α 留数） | `compute_traveling_receptivity.jl`、`plot_traveling_receptivity.py` | `traveling_receptivity/` |
| 腔体验证 | 基流与算子移植验证（对照论文表 1） | `validate_cavity_port.jl` | `cavity_port_validation/` |
| 腔体验证 | 二阶散射：双线性项恒等式、复数失谐、网格收敛 | `validate_cavity_scattering.jl` | `cavity_scattering_validation/` |
| 初步探索 | 静盘扰动模型与穿透 | `demo_stator_forcing.jl`、`plot_stator_forcing_demo.py` | `stator_forcing_demo/` |
| 初步探索 | 直接路径 vs 粗糙元散射路径（平价粗糙元高度） | `compute_cavity_scattering_scan.jl`、`plot_cavity_scattering_scan.py` | `cavity_scattering_scan/` |
| 敏感性 | 湍流静盘层基流（混合长）及其验证 | `validate_turbulent_baseflow.jl`、`plot_turbulent_baseflow.py` | `turbulent_baseflow/` |
| 敏感性 | 两种闭合模型（混合长、SA）的 K(R) 对比 | `compare_turbulence_closures.jl`、`plot_turbulence_closures.py` | `turbulent_baseflow/closures.*` |
| 敏感性 | 三种基流下目标模态与两条路径的变化 | `compute_baseflow_sensitivity.jl`、`plot_baseflow_sensitivity.py` | `baseflow_sensitivity/` |
| **间隙滤波** | 推导文档、核心区检验、Λ_dir = 0.62·exp(−mΔζ)、惯性区与临界层 | `analyze_gap_filter.jl`、`analyze_gap_filter_core.jl`、`export_gap_filter_profiles.jl`、`plot_gap_filter.py` | `gap_filter/`（含 `gap_filter_theory.md`） |
| 对接转盘失稳 | 转盘层增长率图与间隙透过窗口 | `compute_cavity_rotor_map.jl`、`plot_cavity_rotor_map.py` | `cavity_rotor_map/` |
| **长波转换** | 到达 × 耦合分解（Λ_u、Λ_v）与平价高度塌缩（讲义 15.6 节、图 13） | `compute_coupling_collapse.jl`、`plot_coupling_collapse.py` | `coupling_collapse/` |
| 敏感性 | 混合长 / SA 基流的 (R, z) 云图（局部相似） | `compute_turbulent_baseflow_rz.jl`、`plot_turbulent_baseflow_rz.py`、`plot_turbulent_baseflow_rz_ppt.py` | `turbulent_baseflow/rz_*`、`turbulent_baseflow/ppt/` |
| 敏感性 | SA 七组人为限制的对照（核心区、转盘层、旋转修正） | `compare_sa_variants.jl`、`plot_sa_variants_ppt.py` | `sa_variants/` |
| 敏感性 | 自由旋转圆盘上的 SA 检验（对照 Appelquist et al. 2018 DNS、Imayama et al. 2014 实验） | `free_disk_sa.jl` | `free_disk_sa/` |
| 敏感性 | 与转静腔 DNS 对比（Lygren & Andersson 2001，Re_h = 160，两侧湍流；讲义 9.4 节） | `compare_lygren2001.jl` | `lygren2001_comparison/` |

## 二维 HLNS 受迫响应

`CavityGlobal.jl` 在实验室系组装层流 Batchelor 基流的二维频域算子。长度、时间和速度分别以 `δ = sqrt(ν/Ω)`、`1/Ω` 和 `Ωδ` 为单位，扰动取 `exp(i(nθ - ω_lab t))`，其中 `ω_lab = ω_rot + n`。

后续全局 HLNS 计算默认取 `r_out/δ = 550`，由 `CavityGlobal.HLNS_OUTLET` 统一定义。使用 `rops(r_in, Δr)` 构造默认网格，外海绵原有宽度和峰值阻尼保持不变。Step 2 验证、Type-I 剖面验证和两组边界敏感性脚本使用各自明示的半径，以复现对应的对照。

从本目录运行 `julia validate_global_operator.jl` 检查局部极限、差分精度和矩阵组装。运行 `julia validate_hlns.jl` 计算 Type-I 入口传播和静盘局域体力响应，对照局部 LST，并检查加密网格及改变下游截断与海绵层位置的影响。结果写入 `results/global_check/step2_hlns_response.md` 和 `step2_hlns_profiles.csv`。也可把输出目录作为脚本的唯一参数传入。

运行 `julia validate_hlns.jl --high-resolution` 可在原有验证后增加轴向 88 阶、径向步长 `0.125δ` 的算例。验证脚本保存本次运行中最细网格的周向速度场 `step2_hlns_azimuthal_fields.csv`。随后运行 `python3 plot_hlns_validation.py`，在同一目录生成二维流场、Type-I 传播对照和误差诊断，格式为 450 DPI PNG 和 PDF。如果验证脚本指定了输出目录，也把该目录传给绘图脚本。

运行 `julia check_hlns_type_i_shape.jl`，在 Step 2 的 Type-I 入口传播算例中对照 HLNS 与当地 LST 的三分量复速度剖面。两组剖面各用自身在 `ζ/Z=0.0478` 处的复周向速度归一化，保留三个速度分量和各高度之间的相对幅值与相位。脚本输出网格与出口位置对照误差，以及最高分辨率的剖面。随后运行 `python3 plot_hlns_type_i_shape.py` 生成 450 DPI 对照图。两条命令可传入相同的输出目录。

求解其他谐波或强迫时，调用 `global_operator` 组装矩阵，`hlns_rhs` 写入体力和各边界的速度，随后用 `lu(A) \ rhs` 求解。固定 `(n, ω_lab)`、网格和缓冲区时，同一分解可以服务于多组强迫。`velocity_field` 返回按轴向和径向排列的复速度。当前算例使用非零周向阶数、截取的环形计算域和分子黏性。

运行 `julia check_hlns_modal_windows.jl --high-resolution`，用空间伴随投影和转盘层速度形状拟合两种方法提取 Type-I 复幅值。各截面通过积分局部复波数折算至 `r/δ=330`，再对长度为 `8δ` 的滑动窗口取复数平均。运行 `python3 plot_hlns_modal_windows.py` 生成 `results/global_check/step3_type_i_modal_windows.png`。省略 `--high-resolution` 可在轴向 64 阶、径向步长 `0.25δ` 的网格上运行。

运行 `julia compute_hlns_direct_fields.jl`，用与 Step 2 相同的静盘体力在 `180 ≤ r/δ ≤ 550` 的扩域上重算直接响应，输出三分量复速度与测量区内的 Type-I 周向速度重构。随后运行 `python3 plot_hlns_direct_fields.py`，对照实际源区、转盘层原始周向速度和 Type-I 重构。若指定输出目录，两条命令使用相同目录。

运行 `julia compute_hlns_scattering.jl --refined`，计算静盘入射波与转盘粗糙元的全局混合阶响应。程序在转盘系以 `(n, ω/Ω)=(-10, 8)` 和 `(26, 0)` 为输入，组合体积交叉对流与无滑移条件的壁面修正，求解 `(16, 8)` 散射分量。对照组只改变粗糙带的径向波数。输出目录默认为 `results/hlns_scattering`，可传入其它目录。省略 `--refined` 时使用较粗网格。运行 `python3 plot_hlns_scattering.py` 生成幅值和原始速度场对照图，指定输出目录时，两条命令使用同一目录。

散射源对照将完整交叉源与两组局部化求解比较。一组仅保留粗糙带附近 `266 < r/δ < 342` 的源项，用于观察下游自由传播。另一组在 `405 ≤ r/δ ≤ 420` 将体积交叉源平滑衰减至零，保持与原出口算例相同的径向源区，用于检查更下游的源项对测量区幅值的影响。`phase_control.csv` 保存近匹配组只改变近区散射源径向相位坡度的对照。

运行 `julia scan_hlns_scattering.jl`，在 `0.10 ≤ κδ ≤ 0.72` 先按 0.01 步长扫描，再在所测幅值峰值和预测匹配值附近按 0.002 加密。每个粗糙波数都输出三个下游半径的完整源和近区源响应。运行 `julia scan_hlns_scattering.jl --coarse results/hlns_scattering_scan/coarse` 可复算较粗网格。运行 `python3 plot_hlns_scattering_scan.py` 绘制扫描结果。

运行 `julia scan_hlns_scattering.jl --wide-buffer`，用内边界 `r/δ=90`、宽度 `130δ`、峰值阻尼 `8Ω` 的内海绵重算入射、粗糙与散射场。结果写入 `results/hlns_scattering_scan/wide_buffer`，包括固定近区散射源强度、只改变径向相位的 `phase_scan.csv`。运行 `python3 plot_hlns_scattering_initial_match.py` 比较旧、新设置下近区源结束后的 Type-I 幅值和名义匹配值。

运行 `julia scan_hlns_scattering.jl --width-study`，在相同入射场、粗糙峰值高度和中心半径下，比较粗糙包络标准差 `σ_h/δ = 5, 10, 15`。三组近区源采用同一径向截断。运行 `python3 plot_hlns_scattering_widths.py` 绘制峰位和失谐对照。运行 `python3 plot_hlns_incident_transfer.py` 可从原始散射算例的 `fields.csv` 重画跨隙入射场和壁法向剖面。

运行 `julia compare_hlns_incident_fields.jl` 交叉对照直接强迫与散射母波所用的周向谐波、径向载波和源包络宽度。所有算例使用同一光滑盘腔算子网格和相同的强迫峰值。运行 `python3 plot_hlns_incident_comparison.py`，在同一色标上显示两种谐波与原始两种源包的响应。

运行 `julia check_hlns_incident_growth.jl`，检查 `n=-10` 入射场的径向增长、内外边界敏感性和源外动能收支。通过 `--sponge-split` 分别改变内外海绵强度，通过 `--inner-sweep` 固定内海绵起点并改变宽度。运行 `python3 plot_hlns_incident_growth.py` 绘制基准算例与主要边界对照。

## 运行说明

* Julia 只用到标准库（`LinearAlgebra`、`Printf`、`Distributed`）；Python 需要 `numpy`、`matplotlib`。
* 计算脚本把结果写入 `results/<目录>/`，对应的 `plot_*.py` 从同一目录读数据画图。大多数脚本几分钟内跑完；`compute_cavity_rotor_map.jl` 和 `compute_traveling_growth_maps.jl` 使用 `Distributed`（多进程，避免 BLAS 线程争用），约 10 分钟。
* 注意：`.gitignore` 忽略 `*.csv`、`*.png`、`*.pdf`，所以结果数据和图片只保存在本地磁盘上，不进 git。
* 腔体中所有受迫问题都必须用 `cavity_pencil(...; pressure=:PN2)`。默认的 `:PN` 格式只保留来对照原代码，它带有伪压力模态。

## 整理记录（2026-11-08）

* 从工作区 `hello-ce41a1` 同步了上表中的全部代码和结果，从 `laughing-booth-264191` 同步了讲义。
* 删除了 10 月底单盘"定常涡波 × 粗糙元"阶段的约 30 个探索脚本和结果，以及定常方案 A、β 扫描、smoke 测试、日志、修正前备份等过程文件。
  * 原先已提交的文件可以从提交 `3f05324` 恢复，例如 `git checkout 3f05324 -- LST/run_spatial_lst_receptivity.jl`。
  * 未提交的过程文件已打包备份到 `~/Rotating-Flow-ToolKit_archive/LST_untracked_backup_2026-11-08.tar.gz`。
* `LST_BEK.jl`、`ALST_BEK.jl`、`Vonkarmen.txt`、`test.ipynb` 是原有文件，未改动。

## 同步记录（2026-11-09）

* 从工作区 `pressure-velocity-perturbation-bc-068b3a` 同步：长波转换分解与塌缩、SA 变体对照、自由圆盘 SA 检验、湍流基流 (R, z) 云图与 PPT 图，以及讲义 15.6 节和第 8.2 节的修正。
* `CavityLST.jl`：`stator_sa_viscosity` 新增 `production`（`:shear`/`:vorticity`/`:sar`）、`rotor_off`、`wall` 选项，默认值与原模型完全一致；`confine` 始终按到静盘的距离计算。
* 2026-11-09（续）：讲义新增 9.4 节（与 Lygren & Andersson 2001 DNS 对比，原 9.4 改为 9.5）；`cavity_baseflow_turb` 在 SA 模式下调用混合长求初值时，现在会传入 `relax` 和 `maxouter`（默认值不变）。
