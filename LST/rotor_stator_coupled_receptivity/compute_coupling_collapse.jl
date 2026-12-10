#=
compute_coupling_collapse.jl
============================
Decomposition of both excitation paths into  (arrival at the rotor-layer edge) x (rotor-layer coupling),
and the collapse test of the parity height (lecture ch. 15).  Type-I target R = 330, n_t = 16, omega_bar = 8.

Arrival: complex edge velocities (u_s, v_s) = (u, v) of the incident field at z_r (first G minimum).
  scattering path: forced solve at (alpha_f, n_f, omega_t);
  direct path:     regular part of the forced solve at alpha_n (pole x*Lambda/(alpha-alpha_n) removed,
                   Richardson on two offsets delta, 2 delta).
Coupling (lecture eq. 15.2): Lambda ~= Lambda_u u_s + Lambda_v v_s. Three forcing directions (e_r, e_theta,
  e_z) give three equations for the two unknowns -> least squares; the residual measures how well the
  arriving field is characterised by (u_s, v_s) alone.
Filter: A_r = |(u_s,v_s)| compared with A_s/|cosh(m Dzeta)| (A_s = |u_h| at the stator-layer edge z_s).
Collapse: h*/delta = |Lambda_dir|/|Lambda_hf| sqrt(Re_h) versus the prediction built from the filter
  theory and the coupling coefficients.
Cases: Re_h = 1000 laminar / mixing-length / SA stator layer; Re_h = 2000, 3000 laminar. The source is fixed in
  delta units (1 - 0.045 sqrt(1000/Re_h), width 0.02 sqrt(1000/Re_h)), as in analyze_gap_filter.jl part E.
Output: results/coupling_collapse/{report.md, scatter.csv, direct.csv}
=#
include(joinpath(@__DIR__, "CavityLST.jl")); using .CavityLST
include(joinpath(@__DIR__, "local_mode_tracking.jl"))
using LinearAlgebra, Printf, Statistics
BLAS.set_num_threads(min(8, Sys.CPU_THREADS))
const OUT = joinpath(@__DIR__, "results", "coupling_collapse"); mkpath(OUT)
const R, n_t, wbar = 330.0, 16, 8.0
const NF = (-8, -9, -10, -11)
const AF = collect(-0.30:0.02:0.40)

pmat(op, a) = op.raw[1] + a*op.raw[2] + a^2*op.raw[3]
comp(op, q, j) = q[(j-1)*op.n+1:j*op.n]
at(op, q, j, z) = bary_interp(op.z, comp(op, q, j), z)
uh(op, q, z) = sqrt(abs2(at(op, q, 1, z)) + abs2(at(op, q, 2, z)))
function edges(b)
    zq = range(0, 0.5, length=5001); Gq = [bary_interp(b.z, b.G, t) for t in zq]
    k = findfirst(i -> Gq[i] <= Gq[i-1] && Gq[i] <= Gq[i+1], 2:length(Gq)-1)
    yq = range(0, 0.5, length=5001); ys = yq[argmax([bary_interp(b.z, b.G, 1 - t) for t in yq])]
    return zq[k+1], 1 - ys
end
m_inviscid(alpha, beta, omega, K) = (sig = omega + beta*(1 - K); f = 2K/R; sqrt(complex((alpha^2 + beta^2)*sig^2/(sig^2 - f^2))))
function forcings(op, alpha_em)
    r0 = op.R; n_em = round(Int, op.beta * r0)
    na = fld(n_em, 2) + 16; nb = n_em - na
    aa = 0.5 * real(alpha_em) + 0.35; ab = real(alpha_em) - aa
    nz = op.n; Z = sqrt(op.Re_h); zv = Z .* op.z
    function eddy_lst(nm, am, td)
        ct = cosd(td); cr = sind(td)
        chi = zeros(Float64, nz); dchi = zeros(Float64, nz)
        for j in 2:nz-1
            s = (Z - zv[j]) / 1.60; ex = exp(-0.5 * s^2)
            chi[j] = 0.5 * 1.60 * s^2 * ex
            dchi[j] = s * (1.0 - 0.5 * s^2) * ex
        end
        u0 = ct .* dchi; v0 = -cr .* dchi
        w0 = (ct * (im * am + 1.0 / r0) - cr * (im * nm / r0)) .* chi
        sc = (1.0 / maximum(sqrt.(abs2.(u0) .+ abs2.(v0) .+ abs2.(w0)))) / r0
        return vcat(ComplexF64.(sc .* u0), ComplexF64.(sc .* v0), ComplexF64.(sc .* w0), zeros(ComplexF64, nz))
    end
    f1 = cross_source(op, eddy_lst(na, aa, +16.0), aa, na / r0, eddy_lst(nb, ab, -16.0), ab, nb / r0)[op.keep]
    f2 = cross_source(op, eddy_lst(na, aa, +74.0), aa, na / r0, eddy_lst(nb, ab, -74.0), ab, nb / r0)[op.keep]
    f3 = cross_source(op, eddy_lst(na, aa, +16.0), aa, na / r0, eddy_lst(nb, ab, +64.0), ab, nb / r0)[op.keep]
    return [f1, f2, f3]
end
embed(op, x) = (f = zeros(ComplexF64, 4op.n); f[op.keep] .= x; f)
blend(a, b, t) = CavityBase(a.Re_h, a.a_s, a.z, (1-t).*a.F .+ t.*b.F, (1-t).*a.G .+ t.*b.G, (1-t).*a.H .+ t.*b.H,
                            (1-t)*a.Pi + t*b.Pi, a.D, 0.0, 0)

# ------------------------------------------------------------------ base flows and target modes
CASES = Any[]
let a_prev = 0.448780 - 0.014605im
    for (Re, N, NB) in ((1000.0, 149, 300), (1500.0, 179, 350), (2000.0, 199, 400), (3000.0, 249, 400))
        lam = cavity_baseflow(Re; N=NB)
        op = cavity_pencil(lam, R, n_t/R, wbar/R; N=N, pressure=:PN2)
        a_prev = refine_mode(op.L0, op.L1, op.L2, a_prev).alpha
        Re == 1500.0 && continue                                   # continuation step only
        push!(CASES, (name="lam_Re$(Int(Re))", label="laminar, Re_h=$(Int(Re))", Re=Re, N=N, b=lam, a0=a_prev, lam=lam))
        if Re == 1000.0
            ml = cavity_baseflow_turb(Re, R; N=NB).base
            sa = cavity_baseflow_turb(Re, R; N=NB, model=:sa).base
            push!(CASES, (name="ML_Re1000", label="mixing length, Re_h=1000", Re=Re, N=N, b=ml, a0=a_prev, lam=lam))
            push!(CASES, (name="SA_Re1000", label="SA, Re_h=1000", Re=Re, N=N, b=sa, a0=a_prev, lam=lam))
        end
    end
end

io = open(joinpath(OUT, "report.md"), "w"); say(s) = (print(s); print(io, s); flush(io))
say("# 耦合系数分解与平价高度的塌缩检验（Type-I，R = 330，n_t = 16，ω̄ = 8）\n\n")
sc = open(joinpath(OUT, "scatter.csv"), "w")
println(sc, "case,Re,K,Dzeta,n_f,c,alpha_f,clean,us_r,us_i,vs_r,vs_i,Ar,As,m_r,m_i,Tth,Lhf_r,Lhf_i,Lu_r,Lu_i,Lv_r,Lv_i,ls_res,Ldir,hstar,hstar_pred,d_f,d_h")
dc = open(joinpath(OUT, "direct.csv"), "w")
println(dc, "case,Re,K,Dzeta,alpha_n_r,alpha_n_i,dir,Ldir_r,Ldir_i,us_r,us_i,vs_r,vs_i,Ar,As,m_r,Tth,Lu_r,Lu_i,Lv_r,Lv_i,ls_res,richardson_err")
say("| 基流 | K | Δζ | α_n | \\|Λ_dir\\|（e_r） | A_r/A_s 数值 | 1/\\|cosh mΔζ\\| | \\|Λ_u^dir\\| | \\|Λ_v^dir\\| | 最小二乘残差 |\n|---|---|---|---|---|---|---|---|---|---|\n")

for C in CASES
    t0 = time(); Re = C.Re; N = C.N; b = C.b; s = sqrt(Re)
    K = bary_interp(b.z, b.G, 0.5); zr, zs = edges(b); Dz = (zs - zr)*s
    om = wbar/R; bt = n_t/R
    # target mode (homotopy from the laminar mode of the same Re_h)
    α = C.a0; opt = nothing; x = nothing
    for t in (C.b === C.lam ? (1.0,) : range(0, 1, length=21))
        opt = cavity_pencil(blend(C.lam, b, t), R, bt, om; N=N, pressure=:PN2)
        m = refine_mode(opt.L0, opt.L1, opt.L2, α); α = m.alpha; x = m.vector
    end
    y = refine_mode(transpose(opt.L0), transpose(opt.L1), transpose(opt.L2), α).vector
    xf = embed(opt, x); n = opt.n
    zz = range(0, 0.3, length=3001); vz(t) = bary_interp(opt.z, xf[n+1:2n], t)
    x = x ./ vz(zz[argmax(abs.(vz.(zz)))]); xf = embed(opt, x)
    Q = transpose(y)*(opt.L1 + 2α*opt.L2)*x
    F = forcings(opt, real(α))
    # ---------------- direct path: regular part at alpha_n, per forcing direction
    Ldir = [(transpose(y)*f)/Q for f in F]
    function qreg(f, L, d)
        q1 = embed(opt, pmat(opt, α + d)[opt.keep, opt.keep] \ f) .- xf .* (L/d)
        q2 = embed(opt, pmat(opt, α + 2d)[opt.keep, opt.keep] \ f) .- xf .* (L/(2d))
        return 2 .* q1 .- q2, q1
    end
    mn = m_inviscid(real(α), bt, om, K); Tn = 1/abs(cosh(mn*Dz))
    Ud = ComplexF64[]; Vd = ComplexF64[]; Ad = Float64[]; Asd = Float64[]; rich = Float64[]
    for (k, f) in enumerate(F)
        qa, qb = qreg(f, Ldir[k], 1e-4); qc, _ = qreg(f, Ldir[k], 5e-5)
        push!(Ud, at(opt, qa, 1, zr)); push!(Vd, at(opt, qa, 2, zr)); push!(Ad, uh(opt, qa, zr)); push!(Asd, uh(opt, qa, zs))
        push!(rich, abs(at(opt, qa, 2, zr) - at(opt, qc, 2, zr))/max(abs(at(opt, qa, 2, zr)), 1e-300))
    end
    Md = hcat(Ud, Vd); cd = Md \ Ldir; resd = norm(Md*cd - Ldir)/norm(Ldir)
    for k in 1:3
        println(dc, join((C.name, Re, K, Dz, real(α), imag(α), ("r", "theta", "z")[k], real(Ldir[k]), imag(Ldir[k]),
                          real(Ud[k]), imag(Ud[k]), real(Vd[k]), imag(Vd[k]), Ad[k], Asd[k], real(mn), Tn,
                          real(cd[1]), imag(cd[1]), real(cd[2]), imag(cd[2]), resd, rich[k]), ","))
    end
    say(@sprintf("| %s | %.4f | %.1f | %.5f %+.5fi | %.3e | %.3e | %.3e | %.3e | %.3e | %.1e |\n", C.label, K, Dz, real(α), imag(α),
                 abs(Ldir[1]), Ad[1]/Asd[1], Tn, abs(cd[1]), abs(cd[2]), resd))
    # ---------------- scattering path
    for nf in NF
        nh = n_t - nf; bf = nf/R; bh = nh/R; c = -wbar/nf
        opf = cavity_pencil(b, R, bf, om; N=N, pressure=:PN2); oph = cavity_pencil(b, R, bh, 0.0; N=N, pressure=:PN2)
        ef = [m.alpha for m in cavity_spectrum(opf; shift=0.2+0im, maxabs=3.0)]
        eh = [m.alpha for m in cavity_spectrum(oph; shift=0.3+0im, maxabs=3.0)]
        for af in AF
            Ff = forcings(opf, af)
            κ = α - af; qh = roughness_response(oph, κ)
            lu = lu!(Matrix(pmat(opf, af)[opf.keep, opf.keep]))
            U = ComplexF64[]; V = ComplexF64[]; L = ComplexF64[]; Ar = Float64[]; As = Float64[]
            for f in Ff
                qf = embed(opf, lu \ f)
                push!(U, at(opf, qf, 1, zr)); push!(V, at(opf, qf, 2, zr)); push!(Ar, uh(opf, qf, zr)); push!(As, uh(opf, qf, zs))
                push!(L, residue_coefficient(opt, α, x, y, scattering_rhs(opt, α, qh, κ, bh, qf, af, bf).total))
            end
            M = hcat(U, V); cf = M \ L; res = norm(M*cf - L)/norm(L)
            mf = m_inviscid(af, bf, om, K); Tf = 1/abs(cosh(mf*Dz))
            df = minimum(abs.(ef .- af)); dh = minimum(abs.(eh .- κ))
            clean = df > 0.02 && dh > 0.02 && abs(af)*R >= 30
            for k in 1:3
                hs = abs(Ldir[k])/abs(L[k])*s
                # prediction: arrival from the filter theory (A_s * T, same edge-velocity direction as computed),
                # coupling from the fitted (Lambda_u, Lambda_v) of each path
                ar_f = As[k]*Tf; ar_d = Asd[k]*Tn
                ef_ = M[k, :]/norm(M[k, :]); ed_ = Md[k, :]/norm(Md[k, :])
                Lhf_p = ar_f*(cf[1]*ef_[1] + cf[2]*ef_[2]); Ld_p = ar_d*(cd[1]*ed_[1] + cd[2]*ed_[2])
                hp = abs(Ld_p)/abs(Lhf_p)*s
                println(sc, join((C.name, Re, K, Dz, nf, c, af, clean, real(U[k]), imag(U[k]), real(V[k]), imag(V[k]), Ar[k], As[k],
                                  real(mf), imag(mf), Tf, real(L[k]), imag(L[k]), real(cf[1]), imag(cf[1]), real(cf[2]), imag(cf[2]), res,
                                  abs(Ldir[k]), hs, hp, df, dh), ","))
            end
        end
        flush(sc)
    end
    @printf("  %s done (%.0f s)\n", C.name, time() - t0)
end
close(sc); close(dc)
say("\n列说明：A_r/A_s 为直接路径正则部分在两层外缘的水平速度之比；Λ_u^dir、Λ_v^dir 为三个强迫方向联合最小二乘得到的耦合系数，残差为 ‖MΛ−Λ‖/‖Λ‖。散射路径的逐点数据见 scatter.csv，汇总由 plot_coupling_collapse.py 给出。\n")
close(io)
