#=
compare_sa_variants.jl
======================
Which of the hand-made restrictions of the cavity SA closure matter? Re_h = 1000, R = 330 (Type-I target),
local similarity. Restrictions of the original model (variant A):
  (1) production from boundary-layer shear only (not vorticity),
  (2) m(z): no production in the rotor half,
  (3) confine: nu_t multiplied by a Klebanoff factor on the stator-layer thickness,
  wall distance measured from the stator only.
Variants (wall distance min(z,1-z) unless stated):
  A   shear, rotor off, confined, d from stator          (original)
  A2  shear, rotor off, confined                          (wall-distance check)
  B0  shear, rotor off, free                              (core state decided by transport)
  B   SA-R (rotation-corrected), rotor off, free          (core free + rotation correction)
  C   shear, rotor on,  free                              (everything free; seed on both walls)
  Cr  SA-R,  rotor on,  free                              (everything free + rotation correction)
  D   vorticity (standard SA), rotor off, free            (counter-example: spurious core production)
For each: K, nu_t/nu at mid-gap, max nu_t/nu in the rotor layer (z<0.15) and overall, Type-I alpha_n
(homotopy from the laminar mode), |Lambda_dir| and h*/delta at a few alpha_f (n_f=-10, e_r).
Output: results/sa_variants/{report.md, profiles.csv}
=#
include(joinpath(@__DIR__, "CavityLST.jl")); using .CavityLST
include(joinpath(@__DIR__, "local_mode_tracking.jl"))
using LinearAlgebra, Printf
BLAS.set_num_threads(1)
const OUT = joinpath(@__DIR__, "results", "sa_variants"); mkpath(OUT)
const Re_h, R, NB, N = 1000.0, 330.0, 160, 149
const n_t, wbar, a0 = 16, 8.0, 0.448780 - 0.014605im
const ZS, SIG = 0.955, 0.02
const AFS = (-0.2, -0.1, 0.2, 0.3); const NF = -10

lam = cavity_baseflow(Re_h; N=NB)
zb = lam.z; y = 1 .- zb
seed_st = [t < 0.3 ? 20t*(0.3 - t)/0.0225 : 0.0 for t in y]
seed_both = seed_st .+ [t < 0.15 ? 20t*(0.15 - t)/0.005625 : 0.0 for t in zb]
VARIANTS = [
    (name="A",  desc="剪切，转盘侧关，限制，d 只取静盘（原模型）", kw=(sa_production=:shear, sa_rotor_off=true,  confine=true,  sa_wall=:stator), seed=nothing),
    (name="A2", desc="剪切，转盘侧关，限制",                     kw=(sa_production=:shear, sa_rotor_off=true,  confine=true,  sa_wall=:both),   seed=nothing),
    (name="B0", desc="剪切，转盘侧关，不限制",                   kw=(sa_production=:shear, sa_rotor_off=true,  confine=false, sa_wall=:both),   seed=nothing),
    (name="B",  desc="SA-R 旋转修正，转盘侧关，不限制",          kw=(sa_production=:sar,   sa_rotor_off=true,  confine=false, sa_wall=:both),   seed=nothing),
    (name="C",  desc="剪切，转盘侧开，不限制",                   kw=(sa_production=:shear, sa_rotor_off=false, confine=false, sa_wall=:both),   seed=seed_both),
    (name="Cr", desc="SA-R，转盘侧开，不限制",                   kw=(sa_production=:sar,   sa_rotor_off=false, confine=false, sa_wall=:both),   seed=seed_both),
    (name="D",  desc="涡量（标准 SA），转盘侧关，不限制",        kw=(sa_production=:vorticity, sa_rotor_off=true, confine=false, sa_wall=:both), seed=nothing),
]

blend(a, b, t) = CavityBase(a.Re_h, a.a_s, a.z, (1-t).*a.F .+ t.*b.F, (1-t).*a.G .+ t.*b.G, (1-t).*a.H .+ t.*b.H,
                            (1-t)*a.Pi + t*b.Pi, a.D, 0.0, 0)
function nl_forcing_lst(op, alpha_em; ell_s=1.60, tilt_deg=16.0)
    r0 = op.R; n_em = round(Int, op.beta * r0)
    na = fld(n_em, 2) + 16; nb = n_em - na
    aa = 0.5 * real(alpha_em) + 0.35; ab = real(alpha_em) - aa
    nz = op.n; Z = sqrt(op.Re_h); zv = Z .* op.z
    function eddy_lst(nm, am, td)
        ct = cosd(td); cr = sind(td)
        chi = zeros(Float64, nz); dchi = zeros(Float64, nz)
        for j in 2:nz-1
            s = (Z - zv[j]) / ell_s; ex = exp(-0.5 * s^2)
            chi[j] = 0.5 * ell_s * s^2 * ex
            dchi[j] = s * (1.0 - 0.5 * s^2) * ex
        end
        u0 = ct .* dchi; v0 = -cr .* dchi
        w0 = (ct * (im * am + 1.0 / r0) - cr * (im * nm / r0)) .* chi
        sc = (1.0 / maximum(sqrt.(abs2.(u0) .+ abs2.(v0) .+ abs2.(w0)))) / r0
        return vcat(ComplexF64.(sc .* u0), ComplexF64.(sc .* v0), ComplexF64.(sc .* w0), zeros(ComplexF64, nz))
    end
    return cross_source(op, eddy_lst(na, aa, +tilt_deg), aa, na / r0, eddy_lst(nb, ab, -tilt_deg), ab, nb / r0)
end
function solve_full(op, α, rhs)
    q = zeros(ComplexF64, 4op.n); P = op.raw[1] + α*op.raw[2] + α^2*op.raw[3]
    q[op.keep] .= P[op.keep, op.keep] \ rhs; q
end
function stability(b)
    om = wbar/R; bt = n_t/R; α = a0; jump = 0.0; x = nothing; opt = nothing
    for t in range(0, 1, length=21)
        opt = cavity_pencil(blend(lam, b, t), R, bt, om; N=N, pressure=:PN2)
        m = refine_mode(opt.L0, opt.L1, opt.L2, α); jump = max(jump, abs(m.alpha - α)); α = m.alpha; x = m.vector
    end
    yv = refine_mode(transpose(opt.L0), transpose(opt.L1), transpose(opt.L2), α).vector
    xf = full_state(opt, x); n = opt.n
    zz = range(0, 0.3, length=3001); vz(t) = bary_interp(opt.z, xf[n+1:2n], t)
    x = x ./ vz(zz[argmax(abs.(vz.(zz)))])
    Λdir = residue_coefficient(opt, α, x, yv, nl_forcing_lst(opt, real(α))[opt.keep])
    bf = NF/R; bh = (n_t - NF)/R
    opf = cavity_pencil(b, R, bf, om; N=N, pressure=:PN2); oph = cavity_pencil(b, R, bh, 0.0; N=N, pressure=:PN2)
    hs = map(AFS) do af
        κ = α - af; qh = roughness_response(oph, κ); qf = solve_full(opf, af, nl_forcing_lst(opf, af)[opf.keep])
        Λ = residue_coefficient(opt, α, x, yv, scattering_rhs(opt, α, qh, κ, bh, qf, af, bf).total)
        abs(Λdir)/abs(Λ)*sqrt(Re_h)
    end
    return (alpha=α, jump=jump, Ldir=abs(Λdir), hstar=hs)
end

io = open(joinpath(OUT, "report.md"), "w"); say(s) = (print(s); print(io, s); flush(io))
say("# SA 闭合中人为限制的影响（Re_h = 1000，R = 330，Type-I n_t = 16，ω̄ = 8）\n\n")
say("| 方案 | 设定 | K | ν_t/ν(z=0.5) | 转盘层 max ν_t/ν (z<0.15) | 全场 max ν_t/ν | α_n | 延拓跳跃 | \\|Λ_dir\\| | h*/δ @ α_f = −0.2 / −0.1 / 0.2 / 0.3 |\n|---|---|---|---|---|---|---|---|---|---|\n")
pf = open(joinpath(OUT, "profiles.csv"), "w"); println(pf, "variant,z,F,G,H,nut")
for j in eachindex(zb); println(pf, "laminar,$(zb[j]),$(lam.F[j]),$(lam.G[j]),$(lam.H[j]),0"); end
st = stability(lam)
say(@sprintf("| L | 层流 | %.4f | 0 | 0 | 0 | %.5f %+.5fi | — | %.3e | %s |\n", bary_interp(zb, lam.G, 0.5), real(st.alpha), imag(st.alpha), st.Ldir,
             join((@sprintf("%.2e", h) for h in st.hstar), " / ")))
for V in VARIANTS
    t0 = time()
    r = try
        cavity_baseflow_turb(Re_h, R; N=NB, model=:sa, chi0=V.seed, V.kw...)
    catch e
        say("| $(V.name) | $(V.desc) | 未收敛：$(sprint(showerror, e)[1:min(end,60)]) |||||||| \n"); continue
    end
    b = r.base; nut = r.nut
    nmid = bary_interp(b.z, nut, 0.5); nrot = maximum(nut[b.z .< 0.15])
    for j in eachindex(b.z); println(pf, "$(V.name),$(b.z[j]),$(b.F[j]),$(b.G[j]),$(b.H[j]),$(nut[j])"); end; flush(pf)
    st = stability(b)
    say(@sprintf("| %s | %s | %.4f | %.3f | %.3f | %.2f | %.5f %+.5fi | %.3f | %.3e | %s |\n", V.name, V.desc, r.K, nmid, nrot, maximum(nut),
                 real(st.alpha), imag(st.alpha), st.jump, st.Ldir, join((@sprintf("%.2e", h) for h in st.hstar), " / ")))
    @printf("  %s done (%.0f s)\n", V.name, time() - t0)
end
close(pf); close(io)
