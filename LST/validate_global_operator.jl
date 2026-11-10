#=
validate_global_operator.jl
===========================
Step 1 of the 2-D global check: consistency of the 2-D (r, zeta) operator (CavityGlobal.jl).
 T1  local limit: freezing r = R and d/dr -> i alpha, the LAB-frame operator without viscous curvature terms
     (full = false) must give the same Type-I eigenvalue as CavityLST.cavity_pencil (rotor frame, Lingwood form,
     omega_lab = omega_rot + n). With the curvature terms (full = true) the difference is the O(1/R^2) effect.
 T2  order of the radial finite-difference operators (smooth test function, grid refinement).
 T3  assembly: the sparse 2-D matrix applied to q^(zeta) exp(i alpha r) must equal, row by row, the local
     operator at each r_i with d/dr replaced by the discrete symbols of the FD operators (round-off level).
Output: results/global_check/step1_consistency.md
=#
include(joinpath(@__DIR__, "CavityLST.jl")); using .CavityLST
include(joinpath(@__DIR__, "CavityGlobal.jl")); using .CavityGlobal
include(joinpath(@__DIR__, "local_mode_tracking.jl"))
using LinearAlgebra, SparseArrays, Printf, Random
const OUT = joinpath(@__DIR__, "results", "global_check"); mkpath(OUT)
io = open(joinpath(OUT, "step1_consistency.md"), "w"); say(s) = (print(s); print(io, s); flush(io))
say("# 二维算子一致性检验（第 1 步）\n\nRe_h = 1000，层流 Batchelor；Type-I：R = 330，n = 16，转盘系 ω̄ = 8（实验室系 ω = 24）。\n\n")

b = cavity_baseflow(1000.0; N=300)
const R0, n_t, wrot = 330.0, 16, 8.0

# ---------------------------------------------------------------- T1
say("## T1 局部极限与 cavity_pencil 的特征值\n\n| N | cavity_pencil α_n（转盘系） | 本算子 full=false（实验室系） | 差 | 本算子 full=true | full 与 false 之差 |\n|---|---|---|---|---|---|\n")
for N in (99, 149, 199)
    op = cavity_pencil(b, R0, n_t/R0, wrot/R0; N=N, pressure=:PN2)
    a_ref = refine_mode(op.L0, op.L1, op.L2, 0.448780 - 0.014605im).alpha
    Zg = zgrid(b, N)
    lp = local_pencil(Zg, R0, n_t, wrot + n_t; full=false)
    a_f = refine_mode(lp.L0, lp.L1, lp.L2, a_ref).alpha
    lpf = local_pencil(Zg, R0, n_t, wrot + n_t; full=true)
    a_t = refine_mode(lpf.L0, lpf.L1, lpf.L2, a_ref).alpha
    say(@sprintf("| %d | %.12f %+.12fi | %.12f %+.12fi | %.1e | %.10f %+.10fi | %.2e |\n", N, real(a_ref), imag(a_ref),
                 real(a_f), imag(a_f), abs(a_f - a_ref), real(a_t), imag(a_t), abs(a_t - a_f)))
end

# ---------------------------------------------------------------- T2
say("\n## T2 径向差分格式的精度阶（f = sin(0.45 r)·e^{0.01 r}，内部点最大误差）\n\n| Δr | D1 | D2 | Gph | Iph | Dhp | Iip |\n|---|---|---|---|---|---|---|\n")
fr(x) = sin(0.45x)*exp(0.01x); f1(x) = (0.45cos(0.45x) + 0.01sin(0.45x))*exp(0.01x)
f2(x) = ((0.01^2 - 0.45^2)*sin(0.45x) + 2*0.01*0.45*cos(0.45x))*exp(0.01x)
errs = []
for dr in (1.0, 0.5, 0.25)
    Nr = round(Int, 60/dr) + 1; Rg = rops(300.0, dr, Nr); r = Rg.r; rh = Rg.rh
    inn = 5:Nr-4; inh = 5:Rg.Nh-4
    e = (maximum(abs.((Rg.D1*fr.(r) .- f1.(r))[inn])), maximum(abs.((Rg.D2*fr.(r) .- f2.(r))[inn])),
         maximum(abs.((Rg.Gph*fr.(rh) .- f1.(r))[inn])), maximum(abs.((Rg.Iph*fr.(rh) .- fr.(r))[inn])),
         maximum(abs.((Rg.Dhp*fr.(r) .- f1.(rh))[inh])), maximum(abs.((Rg.Iip*fr.(r) .- fr.(rh))[inh])))
    push!(errs, e)
    say(@sprintf("| %.2f | %.2e | %.2e | %.2e | %.2e | %.2e | %.2e |\n", dr, e...))
end
ords = [log2(errs[2][k]/errs[3][k]) for k in 1:6]
say(@sprintf("| 阶数（0.5→0.25） | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f |\n", ords...))

# ---------------------------------------------------------------- T3
say("\n## T3 二维矩阵 vs 逐点局部算子（离散符号），q = q̂(ζ)e^{iαr}\n\n| full | α | 动量行最大相对差 | 连续行最大相对差 | 行数 |\n|---|---|---|---|---|\n")
Random.seed!(1)
Zg = zgrid(b, 40); nz = Zg.n
Rg = rops(300.0, 0.6, 40)
for full in (false, true), α in (0.45 - 0.0146im, 0.05 + 0.0im)
    A, bc, ix = global_operator(Zg, Rg, n_t, wrot + n_t; full=full)
    uh = randn(ComplexF64, nz); vh = randn(ComplexF64, nz); wh = randn(ComplexF64, nz); ph = randn(ComplexF64, nz - 2)
    e = exp.(im*α .* Rg.r); eh = exp.(im*α .* Rg.rh)
    q = zeros(ComplexF64, ix.Ntot)
    for i in 1:Rg.Nr, j in 1:nz
        q[ix.vel(1, i, j)] = uh[j]*e[i]; q[ix.vel(2, i, j)] = vh[j]*e[i]; q[ix.vel(3, i, j)] = wh[j]*e[i]
    end
    for k in 1:Rg.Nh, j in 2:nz-1; q[ix.pre(k, j)] = ph[j-1]*eh[k]; end
    Aq = A*q; x = vcat(uh, vh, wh, ph)
    d1 = (Rg.D1*e) ./ e; d2 = (Rg.D2*e) ./ e; gph = (Rg.Gph*eh) ./ e; iph = (Rg.Iph*eh) ./ e
    dhp = (Rg.Dhp*e) ./ eh; iip = (Rg.Iip*e) ./ eh
    em = 0.0; ec = 0.0; cnt = 0
    for i in 2:Rg.Nr-1
        s = (d1=d1[i], d2=d2[i], gph=gph[i], iph=iph[i], dhp=0.0, iip=0.0)
        Lm = local_symbol_operator(Zg, Rg.r[i], Rg.r[i], n_t, wrot + n_t, s; full=full)
        y = Lm*x
        for c in 1:3, j in 2:nz-1
            ref = e[i]*y[(c-1)*nz + j]; val = Aq[ix.vel(c, i, j)]
            em = max(em, abs(val - ref)/max(abs(ref), 1e-12)); cnt += 1
        end
    end
    for k in 1:Rg.Nh
        s = (d1=0.0, d2=0.0, gph=0.0, iph=0.0, dhp=dhp[k], iip=iip[k])
        Lc = local_symbol_operator(Zg, Rg.rh[k], Rg.rh[k], n_t, wrot + n_t, s; full=full)
        y = Lc*x
        for j in 2:nz-1
            ref = eh[k]*y[3nz + j - 1]; val = Aq[ix.pre(k, j)]
            ec = max(ec, abs(val - ref)/max(abs(ref), 1e-12)); cnt += 1
        end
    end
    say(@sprintf("| %s | %.3f%+.4fi | %.1e | %.1e | %d |\n", full, real(α), imag(α), em, ec, cnt))
end
say("\nT3 只比较非边界行（边界行已替换为 Dirichlet 条件）。\n")
close(io)
