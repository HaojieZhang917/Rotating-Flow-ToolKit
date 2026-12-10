#=
check_gap_filter_lid.jl
=======================
Rigid-lid test of the core-decay outliers (results/gap_filter/core_test.csv).
Hypothesis: where the computed core decay ln|u(0.5)/u(0.2)| falls far below the inviscid rigid-lid theory
(n > 0, alpha >~ 0.3, i.e. inside the rotor Type-I wavenumber band), the laminar rotor layer is near resonance
and no longer acts as a passive lid.
Test: remove the rotor layer. Same base flow, same forcing, same (alpha, n, c), but the domain is truncated at the
rotor-layer edge z_r (first G minimum, the lid position used by the theory) and a lid is imposed there:
  :noslip    u = v = w = 0 at z_r
  :freeslip  w = 0, du/dz = dv/dz = 0 at z_r   (closest to the inviscid w = 0 lid of the theory)
If the outliers move onto the 1:1 line with the lid, the deviation comes from the rotor layer (resonance);
if they stay, it comes from the core equations themselves.
Check C0: the truncated solver with z_w = 0 and no-slip reproduces lnratio_num of core_test.csv.
Output: results/gap_filter/lid_test.csv, lid_test.md
=#
include(joinpath(@__DIR__, "CavityLST.jl")); using .CavityLST
using LinearAlgebra, Printf, Statistics
BLAS.set_num_threads(min(8, Sys.CPU_THREADS))
const OUT = joinpath(@__DIR__, "results", "gap_filter")

"""Raw pencil of cavity_pencil (rotor frame, P_N-P_{N-2}) on the truncated domain [zw, 1]."""
function pencil_trunc(b, R, beta, omega, zw; N=199)
    z01, D01, D201 = cheb01(N); Lz = 1 - zw; n = N + 1
    z = zw .+ Lz .* z01; D = D01 ./ Lz; D2 = D201 ./ Lz^2
    F, Gl, H = sample_base(b, z); G = Gl .- 1.0
    s = sqrt(b.Re_h); Id = Matrix{Float64}(I, n, n); Z = zeros(n, n); dg(v) = Diagonal(v)
    DF = D*F; DG = D*G; DH = D*H
    Ta = [Id Z Z Z; Z Id Z Z; Z Z Id Z; Z Z Z Z]
    A = [dg(F) Z Z Id; Z dg(F) Z Z; Z Z dg(F) Z; Id Z Z Z]
    B = [dg(G/R) Z Z Z; Z dg(G/R) Z Id/R; Z Z dg(G/R) Z; Z Id/R Z Z]
    C = [dg(H/(R*s)) Z Z Z; Z dg(H/(R*s)) Z Z; Z Z dg(H/(R*s)) Id/s; Z Z Id/s Z]
    D1 = [dg(F/R) dg(-2(G .+ 1)/R) dg(DF/s) Z; dg(2(G .+ 1)/R) dg(F/R) dg(DG/s) Z; Z Z dg(DH/(R*s)) Z; Id/R Z Z Z]
    Vxx = [-Id/R Z Z Z; Z -Id/R Z Z; Z Z -Id/R Z; Z Z Z Z]
    Vyy = [-Id/R^3 Z Z Z; Z -Id/R^3 Z Z; Z Z -Id/R^3 Z; Z Z Z Z]
    Vzz = [-Id/(R*b.Re_h) Z Z Z; Z -Id/(R*b.Re_h) Z Z; Z Z -Id/(R*b.Re_h) Z; Z Z Z Z]
    K1 = kron(Matrix{Float64}(I, 4, 4), D); K2 = kron(Matrix{Float64}(I, 4, 4), D2)
    K1[3n+1:4n, 3n+1:4n] .= interior_diff(N) ./ Lz
    L0 = ComplexF64.(D1) + im*R*beta*B - im*omega*Ta - beta^2*R^2*Vyy + C*K1 + Vzz*K2
    return (L0=L0, L1=ComplexF64.(im*A), L2=ComplexF64.(-Vxx), z=z, D=D, n=n)
end

"""Forced response (stator Gaussian e_r at z = 0.955, sigma_z = 0.02, omega = -c beta) with a lid at zw."""
function forced_lid(b, R, alpha, n_az, c, zw, lid; N=199)
    beta = n_az/R; op = pencil_trunc(b, R, beta, -c*beta, zw; N=N); n = op.n
    P = op.L0 + alpha*op.L1 + alpha^2*op.L2
    f = zeros(ComplexF64, 4n); f[1:n] .= exp.(-((op.z .- 0.955).^2) ./ (2*0.02^2))
    row(j) = (P[j, :] .= 0; P[j, j] = 1; f[j] = 0)
    for j in (n, 2n, 3n, 3n+1, 4n); row(j); end               # stator no-slip; pressure end nodes unused (PN2)
    if lid == :noslip
        for j in (1, n+1, 2n+1); row(j); end
    else                                                       # free slip: du/dz = dv/dz = 0, w = 0
        for (j, off) in ((1, 0), (n+1, n))
            P[j, :] .= 0; P[j, off+1:off+n] .= op.D[1, :]; f[j] = 0
        end
        row(2n+1)
    end
    return op, P \ f
end
lnratio(op, q; za=0.2, zb=0.5) = log(abs(bary_interp(op.z, q[1:op.n], zb))/abs(bary_interp(op.z, q[1:op.n], za)))

function rotor_edge(b)
    zq = range(0, 0.5, length=5001); Gq = [bary_interp(b.z, b.G, t) for t in zq]
    k = findfirst(i -> Gq[i] <= Gq[i-1] && Gq[i] <= Gq[i+1], 2:length(Gq)-1); zq[k+1]
end

b0 = cavity_baseflow(1000.0; N=300); R0 = 330.0; zr = rotor_edge(b0)
rows = [split(l, ',') for l in readlines(joinpath(OUT, "core_test.csv"))[2:end]]
res = []
for r in rows
    a, n_az, c = parse(Float64, r[1]), parse(Int, r[2]), parse(Float64, r[3])
    sf = parse(Float64, r[4]); num0 = parse(Float64, r[9]); thi = parse(Float64, r[10]); the = parse(Float64, r[11])
    c0 = lnratio(forced_lid(b0, R0, a, n_az, c, 0.0, :noslip)...)
    ns = lnratio(forced_lid(b0, R0, a, n_az, c, zr, :noslip)...)
    fs = lnratio(forced_lid(b0, R0, a, n_az, c, zr, :freeslip)...)
    push!(res, (a=a, n=n_az, c=c, sf=sf, num=num0, c0=c0, ns=ns, fs=fs, thi=thi, the=the))
end
open(joinpath(OUT, "lid_test.csv"), "w") do fh
    println(fh, "alpha,n,c,sig_over_f,lnratio_num,lnratio_C0,lnratio_noslip_lid,lnratio_freeslip_lid,lnratio_inviscid,lnratio_exact")
    for x in res; println(fh, join((x.a, x.n, x.c, x.sf, x.num, x.c0, x.ns, x.fs, x.thi, x.the), ",")); end
end

ev = [x for x in res if abs(x.sf) > 2]
out(x, v) = abs(v - x.thi) > 0.25*abs(x.thi) + 0.3
grpA = [x for x in ev if x.n > 0 && x.a >= 0.3 && out(x, x.num)]
grpB = [x for x in ev if x.a <= 0.14 && out(x, x.num)]
relerr(v, t) = median(abs.(v .- t) ./ abs.(t))
io = open(joinpath(OUT, "lid_test.md"), "w"); say(s) = (print(s); print(io, s))
say("# 刚性壁面检验（核心区衰减的偏离点）\n\nRe_h = 1000，R = 330，层流 Batchelor；壁面放在转盘层外缘 z_r = $(round(zr, digits=4))（理论中刚性盖的位置）。\n")
say("核心区衰减量 = ln|u(0.5)/u(0.2)|，u 为径向速度。理论 = 带刚性盖的无粘公式（lnratio_inviscid）。\n\n")
say(@sprintf("C0（截断求解器 z_w = 0、无滑移，对照原计算）：max |Δ| = %.1e，%d 个工况。\n\n", maximum(abs(x.c0 - x.num) for x in res), length(res)))
say("## 衰减区（|σ/f| > 2，$(length(ev)) 个工况）相对误差中位数\n\n| | 完整空腔（含转盘层） | 无滑移壁面 | 自由滑移壁面 |\n|---|---|---|---|\n")
for (nm, g) in (("全部", ev), ("A 组：n>0、α≥0.3 的偏离点（$(length(grpA)) 个）", grpA), ("B 组：α≤0.14 的偏离点（$(length(grpB)) 个）", grpB))
    isempty(g) && continue
    t = [x.thi for x in g]
    say(@sprintf("| %s | %.1f%% | %.1f%% | %.1f%% |\n", nm, 100relerr([x.num for x in g], t), 100relerr([x.ns for x in g], t), 100relerr([x.fs for x in g], t)))
end
say(@sprintf("\n偏离点个数（判据 |计算 − 理论| > 0.25|理论| + 0.3）：完整空腔 %d，无滑移壁面 %d，自由滑移壁面 %d。\n\n",
    count(x -> out(x, x.num), ev), count(x -> out(x, x.ns), ev), count(x -> out(x, x.fs), ev)))
say("## A 组逐点\n\n| n | c | α | 理论 | 完整空腔 | 无滑移壁面 | 自由滑移壁面 |\n|---|---|---|---|---|---|---|\n")
for x in grpA; say(@sprintf("| %d | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f |\n", x.n, x.c, x.a, x.thi, x.num, x.ns, x.fs)); end
say("\n## B 组逐点\n\n| n | c | α | 理论 | 完整空腔 | 无滑移壁面 | 自由滑移壁面 |\n|---|---|---|---|---|---|---|\n")
for x in grpB; say(@sprintf("| %d | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f |\n", x.n, x.c, x.a, x.thi, x.num, x.ns, x.fs)); end
close(io)
