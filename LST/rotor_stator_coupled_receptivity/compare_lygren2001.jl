#=
compare_lygren2001.jl
=====================
Our local-similarity rotor–stator base flows against the DNS of Lygren & Andersson (2001), J. Fluid Mech. 426:297-326:
local Re_r = r^2 omega/nu = 4e5, gap ratio s/r = 0.02  ->  Re_h = s^2 omega/nu = 160, R = r/delta = sqrt(4e5) = 632.5,
R sqrt(Re_h) = omega r s/nu = 8000. Both boundary layers turbulent (merged-type crossflow, Ur = 0 at z/s = 0.469).
DNS targets (paper text and table 1):
  K = U_theta(s/2)/(omega r) = 0.432;
  u_theta_tau s/nu: rotor 265.7, stator 213.5;  u_r_tau s/nu: rotor 182.1, stator 125.9
    -> |G'| = (u_theta_tau s/nu)^2/(R sqrt(Re_h)) = 8.82 (rotor), 5.70 (stator);  |F'| = 4.15 (rotor), 1.98 (stator);
  peak crossflow ~16% of the velocity relative to each disk.
Models: laminar Batchelor; mixing length and SA with the rotor half laminar (our receptivity setting);
SA with production everywhere and no confinement (C), with SA-R (Cr) - both layers turbulent, as in the DNS.
Output: results/lygren2001_comparison/{report.md, profiles.csv}
=#
include(joinpath(@__DIR__, "CavityLST.jl")); using .CavityLST
using Printf
const OUT = joinpath(@__DIR__, "results", "lygren2001_comparison"); mkpath(OUT)
const Re_h, R, NB = 160.0, sqrt(4e5), 200
const TGT = (K=0.432, Gr=265.7^2/(R*sqrt(Re_h)), Gs=213.5^2/(R*sqrt(Re_h)), Fr=182.1^2/(R*sqrt(Re_h)), Fs=125.9^2/(R*sqrt(Re_h)), z0=0.469)

lam = cavity_baseflow(Re_h; N=NB); z = lam.z
seed_both = [(t < 0.3 ? 20t*(0.3 - t)/0.0225 : 0.0) + (t > 0.7 ? 20(1-t)*(t - 0.7)/0.0225 : 0.0) for t in z]
CASES = Any[("laminar", "层流 Batchelor", () -> (base=lam, nut=zeros(length(z))))]
push!(CASES, ("ML", "混合长（转盘层流）", () -> cavity_baseflow_turb(Re_h, R; N=NB, relax=0.2, maxouter=2000)))
push!(CASES, ("SA_A", "SA 原模型（转盘层流）", () -> cavity_baseflow_turb(Re_h, R; N=NB, relax=0.2, maxouter=2000, model=:sa)))
push!(CASES, ("SA_C", "SA 两侧湍流（剪切生成，不限制）", () -> cavity_baseflow_turb(Re_h, R; N=NB, relax=0.2, maxouter=2000, model=:sa, chi0=seed_both,
                 sa_production=:shear, sa_rotor_off=false, confine=false, sa_wall=:both)))
push!(CASES, ("SA_Cr", "SA-R 两侧湍流（不限制）", () -> cavity_baseflow_turb(Re_h, R; N=NB, relax=0.2, maxouter=2000, model=:sa, chi0=seed_both,
                 sa_production=:sar, sa_rotor_off=false, confine=false, sa_wall=:both)))

io = open(joinpath(OUT, "report.md"), "w"); say(s) = (print(s); print(io, s); flush(io))
say("# 与 Lygren & Andersson (2001) DNS 的对比（Re_h = 160，R = 632.5）\n\n")
say(@sprintf("DNS：K = %.3f；转盘 |G'(0)| = %.2f、|F'(0)| = %.2f；静盘 |G'(1)| = %.2f、|F'(1)| = %.2f；F = 0 于 z = %.3f；转盘/静盘周向摩擦速度比 %.3f。\n\n",
             TGT.K, TGT.Gr, TGT.Fr, TGT.Gs, TGT.Fs, TGT.z0, 265.7/213.5))
say("| 基流 | K | 转盘 \\|G'\\| | 静盘 \\|G'\\| | 转盘 \\|F'\\| | 静盘 \\|F'\\| | u_θτ 比（转/静） | F = 0 的位置 | 转盘侧 F_max/(1−K) | 静盘侧 \\|F_min\\|/K | max ν_t/ν |\n|---|---|---|---|---|---|---|---|---|---|---|\n")
say(@sprintf("| **DNS** | **%.3f** | **%.2f** | **%.2f** | **%.2f** | **%.2f** | **%.3f** | **%.3f** | **≈0.16** | **≈0.16** | — |\n",
             TGT.K, TGT.Gr, TGT.Gs, TGT.Fr, TGT.Fs, 265.7/213.5, TGT.z0))
pf = open(joinpath(OUT, "profiles.csv"), "w"); println(pf, "case,z,F,G,H,nut")
for (name, desc, f) in CASES
    r = try f() catch e; say("| $(desc) | 未收敛：$(sprint(showerror, e)[1:min(end, 60)]) |||||||||| \n"); continue end
    b = r.base; nut = r.nut; D = b.D; DF = D*b.F; DG = D*b.G
    K = bary_interp(b.z, b.G, 0.5)
    zq = range(0.05, 0.95, length=9001); Fq = [bary_interp(b.z, b.F, t) for t in zq]
    k0 = findfirst(i -> Fq[i] > 0 && Fq[i+1] <= 0, 1:length(Fq)-1)   # outward (rotor) -> inward (stator) crossing
    z0 = k0 === nothing ? NaN : zq[k0]
    Fmax = maximum(Fq[zq .< 0.5]); Fmin = minimum(Fq[zq .> 0.5])
    say(@sprintf("| %s | %.3f | %.2f | %.2f | %.2f | %.2f | %.3f | %.3f | %.3f | %.3f | %.1f |\n", desc, K, abs(DG[1]), abs(DG[end]),
                 abs(DF[1]), abs(DF[end]), sqrt(abs(DG[1])/abs(DG[end])), z0, max(Fmax, 0)/(1 - K), abs(min(Fmin, 0))/K, maximum(nut)))
    for j in eachindex(b.z); println(pf, "$(name),$(b.z[j]),$(b.F[j]),$(b.G[j]),$(b.H[j]),$(nut[j])"); end
end
close(pf)
say("\n摩擦速度换算：(u_θτ s/ν)² = (ωrs/ν)|G'| = R√Re_h |G'|，z 以间隙 s 为单位，G 为实验室系周向速度/ωr。DNS 的转盘层也是湍流（两层几乎合并），与本文受感受性分析的工况（转盘层流、Re_h = 1000）不同。\n")
close(io)
