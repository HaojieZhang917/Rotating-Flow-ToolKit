#=
free_disk_sa.jl
===============
Validation of the SA closure (as used in CavityLST.jl) on the FREE rotating disk, local similarity.
von Kármán variables, lengths in delta = sqrt(nu/Omega), zeta in [0, L], lab frame, R = r/delta:
    (mu F')' - H F' - F^2 + G^2 = 0,   (mu G')' - H G' - 2 F G = 0,   H' + 2F = 0,   mu = 1 + nu_t/nu,
    F(0) = 0, G(0) = 1, H(0) = 0;  F(L) = G(L) = 0.
SA (units nu*Omega), chi = nu~/nu, d = zeta:
    H chi' = cb1 S~ chi - cw1 fw chi^2/zeta^2 + [((1+chi) chi')' + cb2 chi'^2]/sigma,  chi(0) = 0, chi(L) = chi_inf,
    S~ = S + chi fv2/(kappa zeta)^2,  S = R sqrt(F'^2+G'^2) (:shear) | |omega| (:vorticity) | SA-R (:sar).
Local similarity drops the radial-growth terms r d/dr of the turbulent layer (a second error source).
Targets (r ~ 668, DNS of Appelquist et al. 2018 EJMB 70:6-18 and experiment T01 of Imayama et al. 2014
EJMB 48:245-253): R_theta = 1704 (T01), wall flow angle -> ~17 deg (decreasing with R), log law kappa=0.41, B=5,
no wake; c_f,theta similar to the 2D TBL at Re_theta = 1420 (~4e-3, Schlatter & Orlu 2010; value not checked here).
Output: results/free_disk_sa/{report.md, profiles.csv}
=#
include(joinpath(@__DIR__, "CavityLST.jl")); using .CavityLST: cheb01, bary_interp
using LinearAlgebra, Printf
const OUT = joinpath(@__DIR__, "results", "free_disk_sa"); mkpath(OUT)

function grid(N, L)
    z, D, D2 = cheb01(N)                # on [0,1]
    return L .* z, D ./ L, D2 ./ L^2
end

"Newton for (F, G, H) with frozen mu."
function vk_solve(z, D, D2, mu; guess=nothing, tol=1e-12)
    n = length(z); dmu = D*mu
    F, G, H = guess === nothing ? (0.5 .* z .* exp.(-z), exp.(-z), -0.88 .* (1 .- exp.(-z))) : map(copy, guess)
    for it in 1:80
        r = zeros(3n); J = zeros(3n, 3n); iF = 1:n; iG = n+1:2n; iH = 2n+1:3n
        DF = D*F; DG = D*G; DH = D*H; D2F = D2*F; D2G = D2*G
        for i in 2:n-1
            r[i] = mu[i]*D2F[i] + dmu[i]*DF[i] - H[i]*DF[i] - F[i]^2 + G[i]^2
            J[i, iF] .= mu[i] .* D2[i, :] .+ (dmu[i] - H[i]) .* D[i, :]; J[i, iF[i]] -= 2F[i]
            J[i, iG[i]] = 2G[i]; J[i, iH[i]] = -DF[i]
            k = n + i
            r[k] = mu[i]*D2G[i] + dmu[i]*DG[i] - H[i]*DG[i] - 2F[i]*G[i]
            J[k, iG] .= mu[i] .* D2[i, :] .+ (dmu[i] - H[i]) .* D[i, :]; J[k, iG[i]] -= 2F[i]
            J[k, iF[i]] = -2G[i]; J[k, iH[i]] = -DG[i]
        end
        for i in 2:n
            k = 2n + i; r[k] = DH[i] + 2F[i]; J[k, iH] .= D[i, :]; J[k, iF[i]] = 2
        end
        r[1] = F[1];      J[1, 1] = 1
        r[n] = F[n];      J[n, n] = 1
        r[n+1] = G[1]-1;  J[n+1, n+1] = 1
        r[2n] = G[n];     J[2n, 2n] = 1
        r[2n+1] = H[1];   J[2n+1, 2n+1] = 1
        dx = J \ (-r); F .+= dx[iF]; G .+= dx[iG]; H .+= dx[iH]
        norm(dx, Inf) < tol && return (F=F, G=G, H=H)
    end
    error("von Kármán Newton did not converge")
end

const cb1, sig, cb2, ka, cw2, cw3, cv1 = 0.1355, 2/3, 0.622, 0.41, 0.3, 2.0, 7.1
const cw1 = cb1/ka^2 + (1 + cb2)/sig

"SA for chi with frozen (F,G,H); pseudo-transient Newton, FD Jacobian."
function sa_solve(z, D, R, F, G, H; chi0, chi_inf=0.0, production=:shear, tol=1e-10, maxit=600)
    n = length(z); DF = D*F; DG = D*G
    Sh = R .* sqrt.(DF.^2 .+ DG.^2); Vo = sqrt.(Sh.^2 .+ 4 .* G.^2); St_ = sqrt.(Sh.^2 .+ 12 .* F.^2)
    Om = production == :shear ? Sh : production == :vorticity ? Vo : Vo .+ 2 .* min.(0.0, St_ .- Vo)
    function resid(c)
        cp = max.(c, 0.0); dc = D*c
        fv1 = cp.^3 ./ (cp.^3 .+ cv1^3); fv2 = 1 .- cp ./ (1 .+ cp .* fv1)
        dif = D*((1 .+ cp) .* dc); r = zeros(n)
        for i in 2:n-1
            St = max(Om[i] + cp[i]*fv2[i]/(ka*z[i])^2, 0.3*max(Om[i], 0.0))
            rr = St > 0 ? min(cp[i]/(St*(ka*z[i])^2), 10.0) : 10.0
            g = rr + cw2*(rr^6 - rr); fw = g*((1 + cw3^6)/(g^6 + cw3^6))^(1/6)
            r[i] = -H[i]*dc[i] + cb1*max(St, 0.0)*cp[i] - cw1*fw*(cp[i]/z[i])^2 + (dif[i] + cb2*dc[i]^2)/sig
        end
        r[1] = c[1]; r[n] = c[n] - chi_inf
        return r
    end
    c = copy(chi0); c[1] = 0; c[n] = chi_inf
    scale = max(1.0, maximum(Om)); dt = 1/scale; r0n = NaN; res = Inf
    for k in 1:maxit
        r0 = resid(c); rn = norm(r0, Inf); res = rn/scale
        res < tol && break
        isnan(r0n) && (r0n = rn)
        J = zeros(n, n)
        for j in 1:n
            h = 1e-7*max(1.0, abs(c[j])); cj = copy(c); cj[j] += h; J[:, j] .= (resid(cj) .- r0) ./ h
        end
        M = -J; for i in 2:n-1; M[i, i] += 1/dt; end
        c .+= M \ r0
        dt = min(1e12, (1/scale)*(r0n/max(rn, 1e-300))^1.5)
    end
    res < 1e-7 || error("SA did not converge (res $(res))")
    cp = max.(c, 0.0)
    return (chi=c, nut=cp.^4 ./ (cp.^3 .+ cv1^3))
end

"Coupled solve at radius R (Picard on nu_t)."
function free_disk(R; N=220, L=60.0, chi_inf=0.0, production=:shear, chi_seed=nothing, base=nothing, relax=0.5)
    z, D, D2 = grid(N, L)
    lam = vk_solve(z, D, D2, ones(length(z)))
    b = base === nothing ? lam : base
    chi = chi_seed === nothing ? [30*t*exp(-t/4) for t in z] : copy(chi_seed)
    nut = zeros(length(z)); ch = Inf
    for k in 1:300
        s = sa_solve(z, D, R, b.F, b.G, b.H; chi0=chi, chi_inf=chi_inf, production=production); chi = s.chi
        new = (1 - relax) .* nut .+ relax .* s.nut; ch = norm(new - nut, Inf)/max(1, norm(new, Inf)); nut = new
        b = vk_solve(z, D, D2, 1 .+ nut; guess=(b.F, b.G, b.H))
        ch < 1e-9 && break
    end
    ch < 1e-7 || error("Picard did not converge ($(ch))")
    return (z=z, D=D, F=b.F, G=b.G, H=b.H, nut=nut, chi=chi, lam=lam)
end

"Integral and wall quantities (definitions of Appelquist et al. 2018: VN = G, thicknesses to VN = 0.05)."
function diagnostics(s, R)
    z = s.z; DF = s.D*s.F; DG = s.D*s.G
    zq = range(0, z[end], length=20001); Gq = [bary_interp(z, s.G, t) for t in zq]
    k95 = findfirst(<(0.05), Gq); d95 = zq[k95]
    w = step(zq); m = 1:k95
    d1 = sum(Gq[m])*w; d2 = sum(Gq[m] .* (1 .- Gq[m]))*w
    cf = 2*abs(DG[1])/R; phi = atand(DF[1]/(-DG[1]))
    return (cf=cf, phi=phi, d95=d95, Rtheta=d2*R, H95=d1/d2, Hinf=s.H[end], maxnut=maximum(s.nut))
end

io = open(joinpath(OUT, "report.md"), "w"); say(x) = (print(x); print(io, x); flush(io))
say("# 自由旋转圆盘上的 SA 检验（局部相似）\n\n长度单位 δ = √(ν/Ω)，R = r/δ；c_fθ = 2(v_τ/V_w)² = 2|G'(0)|/R；壁面流动角 φ_w = atan(F'(0)/(−G'(0)))；δ₉₅ 处 G = 0.05，R_θ = δ₂,₉₅ R。\n\n")
lamd = let s0 = free_disk(300.0; chi_inf=0.0)  # only for laminar reference
    l = s0.lam; (z=s0.z, D=s0.D, F=l.F, G=l.G, H=l.H, nut=zeros(length(s0.z)))
end
say("## 网格 / 外边界检验（R = 668，剪切生成，χ∞ = 0）\n\n| N | L | c_fθ | φ_w (°) | R_θ | H₉₅ | max ν_t/ν |\n|---|---|---|---|---|---|---|\n")
for (N, L) in ((160, 60.0), (220, 60.0), (300, 60.0), (220, 90.0))
    s = free_disk(668.0; N=N, L=L); d = diagnostics(s, 668.0)
    say(@sprintf("| %d | %.0f | %.4e | %.2f | %.0f | %.3f | %.2f |\n", N, L, d.cf, d.phi, d.Rtheta, d.H95, d.maxnut))
end
say("\n## R 扫描（N = 220，L = 60）\n\n| R | 模型 | χ∞ | c_fθ | φ_w (°) | R_θ | H₉₅ | δ₉₅ | H(∞) | max ν_t/ν |\n|---|---|---|---|---|---|---|---|---|---|\n")
pf = open(joinpath(OUT, "profiles.csv"), "w"); println(pf, "case,R,zeta,F,G,H,nut")
for R in (300.0, 400.0, 500.0, 600.0, 668.0, 800.0, 1000.0)
    dl = diagnostics(lamd, R)
    say(@sprintf("| %.0f | 层流 | — | %.4e | %.2f | %.0f | %.3f | %.2f | %.4f | 0 |\n", R, dl.cf, dl.phi, dl.Rtheta, dl.H95, dl.d95, dl.Hinf))
    for (prod, cinf) in ((:shear, 0.0), (:shear, 3.0), (:vorticity, 0.0), (:sar, 0.0))
        s = try free_disk(R; production=prod, chi_inf=cinf) catch e; nothing end
        if s === nothing
            say(@sprintf("| %.0f | %s | %.0f | 未收敛 |||||||\n", R, prod, cinf)); continue
        end
        d = diagnostics(s, R)
        say(@sprintf("| %.0f | %s | %.0f | %.4e | %.2f | %.0f | %.3f | %.2f | %.4f | %.2f |\n", R, prod, cinf, d.cf, d.phi, d.Rtheta, d.H95, d.d95, d.Hinf, d.maxnut))
        if cinf == 0.0
            for j in eachindex(s.z); println(pf, "$(prod),$(R),$(s.z[j]),$(s.F[j]),$(s.G[j]),$(s.H[j]),$(s.nut[j])"); end
        end
    end
end
for j in eachindex(lamd.z); println(pf, "laminar,0,$(lamd.z[j]),$(lamd.F[j]),$(lamd.G[j]),$(lamd.H[j]),0"); end
close(pf)
say("\n目标值（r ≈ 668）：R_θ ≈ 1704（实验 T01）；壁面流动角随 R 减小、趋于约 17°（DNS）；内区满足 κ = 0.41、B = 5 的对数律且无尾迹区；c_fθ 与 Re_θ = 1420 的平板湍流边界层相近。\n")
close(io)
