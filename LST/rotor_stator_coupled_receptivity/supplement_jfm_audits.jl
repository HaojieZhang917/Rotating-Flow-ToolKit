# Supplementary JFM physics, operator-consistency, ray-alignment, and grid/sponge convergence audits.
# Addresses diagnostic items C1, C2, C3, C4, M1, M2, M3, and m4 with exact reproducible CSV outputs.

include(joinpath(@__DIR__, "compute_hlns_direct_vs_scattering.jl"))

const SUPP_OUT = joinpath(@__DIR__, "results", "jfm_audit_supplements")

function clenshaw_curtis_weights_01(N::Int)
    theta = range(0, π; length=N + 1)
    w = zeros(Float64, N + 1)
    v = ones(Float64, N - 1)
    for ii in 1:N-1
        ang = theta[ii + 1]
        s = 0.0
        maxk = div(N, 2)
        for k in 1:maxk
            c = (2 * k == N) ? 1.0 : 2.0
            s += c * cos(2 * k * ang) / (4 * k^2 - 1)
        end
        v[ii] = 1.0 - s
    end
    if iseven(N)
        w[1] = 1.0 / (N^2 - 1)
        w[N + 1] = w[1]
        for ii in 1:N-1
            ang = theta[ii + 1]
            w[ii + 1] = (2.0 / N) * (v[ii] - (-1)^div(N, 2) * cos(N * ang) / (N^2 - 1)) # exact CC on [-1,1]
        end
    else
        w[1] = 1.0 / N^2
        w[N + 1] = w[1]
        for ii in 1:N-1
            w[ii + 1] = (2.0 / N) * v[ii]
        end
    end
    # Simpler exact Fejer/CC verification via spectral integration matrix:
    # Integral of interpolant on [0, 1] is 0.5 * w_[-1,1]; let's verify sum(w_01) == 1.0
    z, D, _ = cheb01(N)
    # Exact spectral quadrature weights on [0, 1] by inverting D on interior or cosine moments:
    w_exact = zeros(Float64, N + 1)
    for j in 0:N
        c_j = (j == 0 || j == N) ? 0.5 : 1.0
        acc = 0.0
        for k in 0:div(N, 2)
            b_k = (k == 0 || 2 * k == N) ? 1.0 : 2.0
            acc += b_k / (1.0 - 4.0 * k^2) * cos(2.0 * k * j * π / N)
        end
        w_exact[j + 1] = (c_j / N) * acc
    end
    return w_exact
end

"""
1D LST pencil with optional turbulent eddy viscosity `nut` included in the perturbation viscous terms:
`visc_z = [(1 + nut) d^2/dz^2 + (d nut/dz) d/dz] / (R * Re_h)` and isotropic horizontal `(1 + nut)`.
"""
function cavity_pencil_eddy(b::CavityBase, nut_base::AbstractVector, R, beta, omega; N=149, include_eddy::Bool=true)
    z, D, D2 = cheb01(N); n = N + 1
    F, Gl, H = sample_base(b, z); G = Gl .- 1.0
    nut = include_eddy ? [bary_interp(b.z, nut_base, t) for t in z] : zeros(Float64, n)
    mu = 1.0 .+ nut
    dmu = D * mu
    s = sqrt(b.Re_h); Id = Matrix{Float64}(I, n, n); Z = zeros(n, n)
    dg(v) = Diagonal(v)
    DF = D * F; DG = D * G; DH = D * H
    Ta = [Id Z Z Z; Z Id Z Z; Z Z Id Z; Z Z Z Z]
    A  = [dg(F) Z Z Id; Z dg(F) Z Z; Z Z dg(F) Z; Id Z Z Z]
    B  = [dg(G / R) Z Z Z; Z dg(G / R) Z Id / R; Z Z dg(G / R) Z; Z Id / R Z Z]
    C  = [dg(H / (R * s)) Z Z Z; Z dg(H / (R * s)) Z Z; Z Z dg(H / (R * s)) Id / s; Z Z Id / s Z]
    D1 = [dg(F / R) dg(-2 * (G .+ 1) / R) dg(DF / s) Z;
          dg(2 * (G .+ 1) / R) dg(F / R) dg(DG / s) Z;
          Z Z dg(DH / (R * s)) Z;
          Id / R Z Z Z]
    Vxx = [-dg(mu) ./ R Z Z Z; Z -dg(mu) ./ R Z Z; Z Z -dg(mu) ./ R Z; Z Z Z Z]
    Vyy = [-dg(mu) ./ R^3 Z Z Z; Z -dg(mu) ./ R^3 Z Z; Z Z -dg(mu) ./ R^3 Z; Z Z Z Z]
    Vz_blk = -(dg(mu) * D2 + dg(dmu) * D) ./ (R * b.Re_h)
    Vzz = [Vz_blk Z Z Z; Z Vz_blk Z Z; Z Z Vz_blk Z; Z Z Z Z]
    K1 = kron(Matrix{Float64}(I, 4, 4), D)
    K1[3n+1:4n, 3n+1:4n] .= interior_diff(N)
    L0 = ComplexF64.(D1) + im * R * beta * B - im * omega * Ta - beta^2 * R^2 * Vyy + C * K1 + Vzz
    L1 = ComplexF64.(im * A)
    L2 = ComplexF64.(-Vxx)
    bc = [1, n, n + 1, 2n, 2n + 1, 3n, 3n + 1, 4n]
    keep = setdiff(1:4n, bc)
    return (L0=L0[keep, keep], L1=L1[keep, keep], L2=L2[keep, keep], raw=(L0, L1, L2), keep=keep, bc=bc,
            z=z, D=D, F=F, G=Gl, H=H, n=n, N=N, R=R, beta=beta, omega=omega, Re_h=b.Re_h)
end

function run_audit_1_turbulent_consistency()
    println("\n=== [Audit 1] Turbulent Baseflow Similarity & Perturbation Eddy-Viscosity Check ===")
    Re = 1000.0; R0 = 330.0; dR = 5.0; NB = 200; N = 149
    lam = cavity_baseflow(Re; N=NB)

    ml_lo = cavity_baseflow_turb(Re, R0 - dR; N=NB, model=:mixing_length)
    ml_0  = cavity_baseflow_turb(Re, R0;      N=NB, model=:mixing_length)
    ml_hi = cavity_baseflow_turb(Re, R0 + dR; N=NB, model=:mixing_length)

    sa_lo = cavity_baseflow_turb(Re, R0 - dR; N=NB, model=:sa)
    sa_0  = cavity_baseflow_turb(Re, R0;      N=NB, model=:sa, chi0=sa_lo.chi)
    sa_hi = cavity_baseflow_turb(Re, R0 + dR; N=NB, model=:sa, chi0=sa_0.chi)

    zb = lam.z; y = 1.0 .- zb
    seed_both = [t < 0.3 ? 20t * (0.3 - t) / 0.0225 : 0.0 for t in y] .+
                [t < 0.15 ? 20t * (0.15 - t) / 0.005625 : 0.0 for t in zb]
    sa_C  = cavity_baseflow_turb(Re, R0; N=NB, model=:sa, chi0=seed_both,
                                 sa_production=:shear, sa_rotor_off=false, confine=false, sa_wall=:both)

    rows = NamedTuple[]
    for (mname, b_lo, b0, b_hi) in (
        ("laminar", (base=lam, nut=zeros(NB+1), K=bary_interp(lam.z, lam.G, 0.5)),
                    (base=lam, nut=zeros(NB+1), K=bary_interp(lam.z, lam.G, 0.5)),
                    (base=lam, nut=zeros(NB+1), K=bary_interp(lam.z, lam.G, 0.5))),
        ("mixing_length", ml_lo, ml_0, ml_hi),
        ("SA_stator", sa_lo, sa_0, sa_hi),
        ("SA_variant_C_both_walls", sa_C, sa_C, sa_C),
    )
        nonsim_F = maximum(abs.(R0 .* (b_hi.base.F .- b_lo.base.F) ./ (2dR))) / maximum(abs.(2.0 .* b0.base.F))
        nonsim_K = abs(R0 * (b_hi.K - b_lo.K) / (2dR)) / b0.K

        for inc_eddy in (false, true)
            (mname == "laminar" && inc_eddy) && continue
            # Homotopy from laminar
            α = 0.448780 - 0.014605im
            x = nothing; opt = nothing
            for t in range(0.0, 1.0; length=25)
                bt = CavityBase(Re, 0.0, lam.z,
                                (1 - t) .* lam.F .+ t .* b0.base.F,
                                (1 - t) .* lam.G .+ t .* b0.base.G,
                                (1 - t) .* lam.H .+ t .* b0.base.H,
                                (1 - t) * lam.Pi + t * b0.base.Pi, lam.D, 0.0, 0)
                nt_t = t .* b0.nut
                opt = cavity_pencil_eddy(bt, nt_t, R0, 16.0 / R0, 8.0 / R0; N=N, include_eddy=inc_eddy)
                mr = refine_mode(opt.L0, opt.L1, opt.L2, α)
                α = mr.alpha; x = mr.vector
            end
            y_left = refine_mode(transpose(opt.L0), transpose(opt.L1), transpose(opt.L2), α).vector
            xf = full_state(opt, x); n = opt.n
            zz = range(0, 0.3; length=2001)
            vz(t) = bary_interp(opt.z, xf[n+1:2n], t)
            x = x ./ vz(zz[argmax(abs.(vz.(zz)))])

            f_dir = nl_stator_rhs_1d_lst(opt; r0=R0, n_em=16, alpha_em=real(α))
            Ldir = residue_coefficient(opt, α, x, y_left, f_dir[opt.keep])

            # Stator-edge velocity ratio & nf=-8 scattering
            zr_e, zs_e = ie_layer_edges(b0.base)
            # Regular part of direct at zs_e (offset 1e-4)
            d_off = 1e-4
            P_d1 = opt.raw[1] + (α + d_off) * opt.raw[2] + (α + d_off)^2 * opt.raw[3]
            qd1 = full_state(opt, P_d1[opt.keep, opt.keep] \ f_dir[opt.keep]) .- full_state(opt, x) .* (Ldir / d_off)
            Us_dir = hypot(abs(bary_interp(opt.z, qd1[1:n], zs_e)), abs(bary_interp(opt.z, qd1[n+1:2n], zs_e)))

            opf = cavity_pencil_eddy(b0.base, b0.nut, R0, -8.0 / R0, 8.0 / R0; N=N, include_eddy=inc_eddy)
            oph = cavity_pencil_eddy(b0.base, b0.nut, R0, 24.0 / R0, 0.0;      N=N, include_eddy=inc_eddy)
            P_f = opf.raw[1] + 0.10 * opf.raw[2] + 0.10^2 * opf.raw[3]
            f_inc = nl_stator_rhs_1d_lst(opf; r0=R0, n_em=-8, alpha_em=0.10)
            qf = full_state(opf, P_f[opf.keep, opf.keep] \ f_inc[opf.keep])
            Us_inc = hypot(abs(bary_interp(opf.z, qf[1:n], zs_e)), abs(bary_interp(opf.z, qf[n+1:2n], zs_e)))
            Ur_inc = hypot(abs(bary_interp(opf.z, qf[1:n], zr_e)), abs(bary_interp(opf.z, qf[n+1:2n], zr_e)))

            κ = real(α) - 0.10
            qh = roughness_response(oph, κ)
            Lhf = residue_coefficient(opt, α, x, y_left, scattering_rhs(opt, α, qh, κ, 24.0 / R0, qf, 0.10, -8.0 / R0).total)
            hstar_pw = abs(Ldir) / abs(Lhf) * sqrt(Re)
            Rs_nl = Us_inc / Us_dir
            hstar_U = hstar_pw * Rs_nl

            @printf("  %-24s eddy=%-5s: nonsimF=%.3f%% | alpha=%+.5f%+.5fi | Rs=%.3f | h*_pw=%.3e | h*_U=%.3e\n",
                    mname, string(inc_eddy), 100 * nonsim_F, real(α), imag(α), Rs_nl, hstar_pw, hstar_U)
            push!(rows, (
                model=mname, pert_eddy=inc_eddy, K=b0.K, max_nut=maximum(b0.nut),
                nonsim_rF_over_2F=nonsim_F, nonsim_rK_over_K=nonsim_K,
                alpha_re=real(α), alpha_im=imag(α),
                Us_dir=Us_dir, Us_inc=Us_inc, Rs_NL=Rs_nl, Ur_inc=Ur_inc,
                abs_Ldir=abs(Ldir), abs_Lscat=abs(Lhf), hstar_pw=hstar_pw, hstar_U_pw=hstar_U
            ))
        end
    end

    open(joinpath(SUPP_OUT, "turbulent_operator_audit.csv"), "w") do io
        hdr = ("model,pert_eddy,K,max_nut,nonsim_rF_over_2F,nonsim_rK_over_K,alpha_re,alpha_im," *
               "Us_dir,Us_inc,Rs_NL,Ur_inc,abs_Ldir,abs_Lscat,hstar_pw,hstar_U_pw")
        println(io, hdr)
        for r in rows
            println(io, join(Tuple(r), ','))
        end
    end
end

function run_audit_2_operator_and_triad_sensitivity()
    println("\n=== [Audit 2] Operator Curvature, Real/Complex Kappa, Adjoint Weights & Triad Parameter Spread ===")
    base = cavity_baseflow(1000.0; N=300)
    # 2a. Adjoint weight check: trapezoidal vs exact Clenshaw-Curtis
    for Nz in (64, 96, 128)
        Zg = zgrid(base, Nz)
        op = local_pencil(Zg, 304.0, 16, 24.0; full=true)
        α, mode = v2_state(op, Zg, ALPHA_SEED)
        ml = refine_mode(transpose(op.L0), transpose(op.L1), transpose(op.L2), α + 1e-5)
        yf = zeros(ComplexF64, 4Zg.n - 2); yf[op.keep] .= ml.vector
        w_cc = clenshaw_curtis_weights_01(Nz) .* Zg.Z
        u_tr = zeros(ComplexF64, Zg.n); v_tr = zeros(ComplexF64, Zg.n); w_tr = zeros(ComplexF64, Zg.n)
        u_cc = zeros(ComplexF64, Zg.n); v_cc = zeros(ComplexF64, Zg.n); w_cc_v = zeros(ComplexF64, Zg.n)
        for j in 2:Zg.n-1
            wt = 0.5 * (Zg.ζ[j+1] - Zg.ζ[j-1])
            u_tr[j] = conj(yf[j]) / wt;     v_tr[j] = conj(yf[Zg.n+j]) / wt;     w_tr[j] = conj(yf[2Zg.n+j]) / wt
            u_cc[j] = conj(yf[j]) / w_cc[j]; v_cc[j] = conj(yf[Zg.n+j]) / w_cc[j]; w_cc_v[j] = conj(yf[2Zg.n+j]) / w_cc[j]
        end
        η = Zg.ζ ./ Zg.Z; zf = range(0.2, 5.0; length=2401)
        m_tr = [hypot(hypot(abs(bary_interp(η, u_tr, z/Zg.Z)), abs(bary_interp(η, v_tr, z/Zg.Z))), abs(bary_interp(η, w_tr, z/Zg.Z))) for z in zf]
        m_cc = [hypot(hypot(abs(bary_interp(η, u_cc, z/Zg.Z)), abs(bary_interp(η, v_cc, z/Zg.Z))), abs(bary_interp(η, w_cc_v, z/Zg.Z))) for z in zf]
        @printf("  Adjoint peak Nz=%3d: trap zeta_dag=%.4f vs exact CC zeta_dag=%.4f (diff=%.4e)\n",
                Nz, zf[argmax(m_tr)], zf[argmax(m_cc)], abs(zf[argmax(m_tr)] - zf[argmax(m_cc)]))
    end

    # 2b. full=true vs full=false & real vs complex kappa at r=304 and r=330
    Zg149 = zgrid(base, 149)
    for r_eval in (304.0, 330.0)
        op_full = local_pencil(Zg149, r_eval, 16, 24.0; full=true)
        op_ling = local_pencil(Zg149, r_eval, 16, 24.0; full=false)
        op_lst  = cavity_pencil(base, r_eval, 16.0 / r_eval, 8.0 / r_eval; N=149, pressure=:PN2)
        af, _ = v2_state(op_full, Zg149, ALPHA_SEED)
        al, _ = v2_state(op_ling, Zg149, ALPHA_SEED)
        am = refine_mode(op_lst.L0, op_lst.L1, op_lst.L2, al).alpha

        # Real vs complex kappa in CavityLST at nf=-8
        x = refine_mode(op_lst.L0, op_lst.L1, op_lst.L2, am).vector
        y = refine_mode(transpose(op_lst.L0), transpose(op_lst.L1), transpose(op_lst.L2), am).vector
        Ldir = residue_coefficient(op_lst, am, x, y, nl_stator_rhs_1d_lst(op_lst; r0=r_eval, n_em=16, alpha_em=real(am))[op_lst.keep])
        opf = cavity_pencil(base, r_eval, -8.0 / r_eval, 8.0 / r_eval; N=149, pressure=:PN2)
        oph = cavity_pencil(base, r_eval, 24.0 / r_eval, 0.0;          N=149, pressure=:PN2)
        Pf = opf.raw[1] + 0.10 * opf.raw[2] + 0.10^2 * opf.raw[3]
        qf = full_state(opf, Pf[opf.keep, opf.keep] \ nl_stator_rhs_1d_lst(opf; r0=r_eval, n_em=-8, alpha_em=0.10)[opf.keep])

        kr = real(am) - 0.10
        kc = am - 0.10
        Lr = residue_coefficient(op_lst, am, x, y, scattering_rhs(op_lst, real(am), roughness_response(oph, kr), kr, 24.0/r_eval, qf, 0.10, -8.0/r_eval).total)
        Lc = residue_coefficient(op_lst, am, x, y, scattering_rhs(op_lst, am,       roughness_response(oph, kc), kc, 24.0/r_eval, qf, 0.10, -8.0/r_eval).total)
        hr = abs(Ldir) / abs(Lr) * sqrt(1000.0)
        hc = abs(Ldir) / abs(Lc) * sqrt(1000.0)
        @printf("  r=%.0f: alpha(full)=%.6f%+.6fi vs alpha(Lingwood)=%.6f%+.6fi (rel=%.3e) | h*(real κ)=%.4e vs h*(cplx κ)=%.4e (rel=%.2f%%)\n",
                r_eval, real(af), imag(af), real(am), imag(am), abs(af - am) / abs(af), hr, hc, 100 * abs(hr - hc) / hr)
    end

    # 2c. Stator parent-eddy triad parameter sensitivity (dn, da, ell_s) at r0=304, Re=1000, nf=-8
    r0 = 304.0; Re = 1000.0; N = 149
    opt = cavity_pencil(base, r0, 16.0 / r0, 8.0 / r0; N=N, pressure=:PN2)
    am = refine_mode(opt.L0, opt.L1, opt.L2, 0.4943 - 0.0007im).alpha
    x = refine_mode(opt.L0, opt.L1, opt.L2, am).vector
    y = refine_mode(transpose(opt.L0), transpose(opt.L1), transpose(opt.L2), am).vector
    xf = full_state(opt, x); n = opt.n
    zz = range(0, 0.3; length=2001); vz(t) = bary_interp(opt.z, xf[n+1:2n], t)
    x = x ./ vz(zz[argmax(abs.(vz.(zz)))])
    opf = cavity_pencil(base, r0, -8.0 / r0, 8.0 / r0; N=N, pressure=:PN2)
    oph = cavity_pencil(base, r0, 24.0 / r0, 0.0;      N=N, pressure=:PN2)
    Pf = opf.raw[1] + 0.10 * opf.raw[2] + 0.10^2 * opf.raw[3]
    kr = real(am) - 0.10
    qh = roughness_response(oph, kr)
    _, zs_e = ie_layer_edges(base)
    d_off = 1e-4
    Pd1 = opt.raw[1] + (am + d_off) * opt.raw[2] + (am + d_off)^2 * opt.raw[3]

    function custom_nl_lst(op_cur, n_em, a_em, dn, da, ell_s, td)
        na, aa, nb, ab = stator_eddy_triad_params(n_em, a_em; dn=dn, da=da)
        nz = op_cur.n; Z = sqrt(op_cur.Re_h); zv = Z .* op_cur.z
        function ed(nm, am_v, tdeg)
            ct = cosd(tdeg); cr = sind(tdeg)
            chi = zeros(Float64, nz); dchi = zeros(Float64, nz)
            for j in 2:nz-1
                s = (Z - zv[j]) / ell_s; ex = exp(-0.5 * s^2)
                chi[j] = 0.5 * ell_s * s^2 * ex; dchi[j] = s * (1.0 - 0.5 * s^2) * ex
            end
            u0 = ct .* dchi; v0 = -cr .* dchi
            w0 = (ct * (im * am_v + 1.0 / r0) - cr * (im * nm / r0)) .* chi
            sc = (1.0 / maximum(sqrt.(abs2.(u0) .+ abs2.(v0) .+ abs2.(w0)))) / r0
            return vcat(ComplexF64.(sc .* u0), ComplexF64.(sc .* v0), ComplexF64.(sc .* w0), zeros(ComplexF64, nz))
        end
        return cross_source(op_cur, ed(na, aa, +td), aa, na / r0, ed(nb, ab, -td), ab, nb / r0)
    end

    triad_rows = NamedTuple[]
    for dn in (12, 16, 20), da in (0.25, 0.35, 0.45), ell_s in (1.30, 1.60, 2.00)
        fd = custom_nl_lst(opt, 16, real(am), dn, da, ell_s, 16.0)
        Ld = residue_coefficient(opt, am, x, y, fd[opt.keep])
        qd = full_state(opt, Pd1[opt.keep, opt.keep] \ fd[opt.keep]) .- full_state(opt, x) .* (Ld / d_off)
        Usd = hypot(abs(bary_interp(opt.z, qd[1:n], zs_e)), abs(bary_interp(opt.z, qd[n+1:2n], zs_e)))

        fi = custom_nl_lst(opf, -8, 0.10, dn, da, ell_s, 16.0)
        qf = full_state(opf, Pf[opf.keep, opf.keep] \ fi[opf.keep])
        Usi = hypot(abs(bary_interp(opf.z, qf[1:n], zs_e)), abs(bary_interp(opf.z, qf[n+1:2n], zs_e)))
        Lhf = residue_coefficient(opt, am, x, y, scattering_rhs(opt, am, qh, kr, 24.0 / r0, qf, 0.10, -8.0 / r0).total)
        Rs_val = Usi / Usd
        h_nl = abs(Ld) / abs(Lhf) * sqrt(Re) * (hypot(12.0, 10.0) / 10.0)
        h_u  = h_nl * Rs_val
        push!(triad_rows, (dn=dn, da=da, ell_s=ell_s, Us_dir=Usd, Us_inc=Usi, Rs_NL=Rs_val, hstar_NL_gauss=h_nl, hstar_U_gauss=h_u))
    end
    Rs_ext = extrema(x.Rs_NL for x in triad_rows)
    hU_ext = extrema(x.hstar_U_gauss for x in triad_rows)
    @printf("  27-combo parent-eddy sweep: Rs_NL in [%.2f, %.2f], h*_U/delta in [%.3e, %.3e] (max/min = %.2fx)\n",
            Rs_ext[1], Rs_ext[2], hU_ext[1], hU_ext[2], hU_ext[2] / hU_ext[1])

    open(joinpath(SUPP_OUT, "operator_and_triad_sensitivity.csv"), "w") do io
        println(io, "dn,da,ell_s,Us_dir,Us_inc,Rs_NL,hstar_NL_gauss,hstar_U_gauss")
        for r in triad_rows
            println(io, join(Tuple(r), ','))
        end
    end
end

function run_audit_3_inertial_ray_alignment()
    println("\n=== [Audit 3] 2D HLNS Inertial-Wave Ray Alignment & Extended Stator Ring (nf=-11 vs nf=-8) ===")
    radii_ext = 348.0:1.0:460.0
    rows = NamedTuple[]
    for re in (1000, 2000)
        base = cavity_baseflow(Float64(re); N=300)
        Zg = zgrid(base, 64)
        R = rops(180.0, 0.5; outer=550.0)
        sig = sponge_profile(R; inner_width=40.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
        sections = ds_sections(Zg, R; radii=radii_ext)
        rgrid = getproperty.(sections, :r)
        fold = ds_fold_factor(sections)
        at304, _ = v2_state(local_pencil(Zg, DS_CENTER, DS_NT, OMEGA_LAB), Zg, ALPHA_SEED)
        κ = real(at304) - DS_CARRIER
        zr_rel = ie_layer_edges(base)[1] * Zg.Z

        op_t, tF = ie_factored_operator(Zg, R, DS_NT, DS_OM, sig)
        # Direct for Wf=12 (converged) and Wf=45 (matched extended ring; for Re=2000 also check Nz=96 below if needed, or ratio)
        conv_dir = ds_load_converged_direct()[re].adj_win
        dir_w45_val = if re == 1000
            qdir_w45, _ = ie_solve(tF, op_t, first(nl_stator_rhs_2d(Zg, R; r0=DS_CENTER, W_f=45.0, n_em=DS_NT, alpha_em=real(at304))), "dir Wf45 Re=$re")
            d_w45 = ds_extract_all(qdir_w45, Zg, R, sections, fold)
            abs(ds_window_mean(rgrid, d_w45.adj, 396.0, 420.0))
        else
            Zg96 = zgrid(base, 96)
            R96 = rops(200.0, 0.5; outer=460.0)
            sig96 = sponge_profile(R96; inner_width=35.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
            sec96 = ds_sections(Zg96, R96; radii=348.0:1.0:420.0)
            rg96 = getproperty.(sec96, :r)
            at96, _ = v2_state(local_pencil(Zg96, DS_CENTER, DS_NT, OMEGA_LAB), Zg96, ALPHA_SEED)
            op96, F96 = ie_factored_operator(Zg96, R96, DS_NT, DS_OM, sig96)
            qd96, _ = ie_solve(F96, op96, first(nl_stator_rhs_2d(Zg96, R96; r0=DS_CENTER, W_f=45.0, n_em=DS_NT, alpha_em=real(at96))), "dir Wf45 Re=2000 N96")
            d96 = ds_extract_all(qd96, Zg96, R96, sec96, ds_fold_factor(sec96))
            val96 = abs(ds_window_mean(rg96, d96.adj, 396.0, 420.0))
            op96 = nothing; F96 = nothing; qd96 = nothing; GC.gc()
            val96
        end

        height = ds_rough_height(R, κ)
        for nf in (-11, -8)
            nh = DS_NT - nf
            op_in, iF = ie_factored_operator(Zg, R, nf, DS_OM, sig)
            op_h, hF  = ie_factored_operator(Zg, R, nh, 0.0, sig)
            qh, _ = ie_solve(hF, op_h, ds_rough_rhs(Zg, R, height), "rough Re=$re nh=$nh")
            rough = velocity_field(qh, Zg, R)
            op_h = nothing; hF = nothing; GC.gc()

            # 1) Collocated Wf=12 at rs = 304
            qi_col, _ = ie_solve(iF, op_in, first(nl_stator_rhs_2d(Zg, R; r0=304.0, W_f=12.0, n_em=nf, alpha_em=DS_CARRIER)), "inc col")
            inc_col = velocity_field(qi_col, Zg, R)
            # Find rotor-edge peak radius of incident wave in [260, 420]
            ir_band = findall(r -> 260.0 <= r <= 420.0, R.r)
            u_edge_prof = [hypot(abs(bary_interp(Zg.ζ, view(inc_col.u, :, j), zr_rel)),
                                 abs(bary_interp(Zg.ζ, view(inc_col.v, :, j), zr_rel))) for j in ir_band]
            r_peak = R.r[ir_band[argmax(u_edge_prof)]]
            walkoff = r_peak - 304.0
            rs_aligned = clamp(304.0 - walkoff, 245.0, 310.0)

            for (cfg, rs_val, wf_val) in (
                ("collocated_Wf12", 304.0, 12.0),
                ("ray_aligned_Wf12", rs_aligned, 12.0),
                ("extended_ring_Wf45", 304.0, 45.0),
            )
                qi_c = if cfg == "collocated_Wf12"
                    qi_col
                else
                    first(ie_solve(iF, op_in, first(nl_stator_rhs_2d(Zg, R; r0=rs_val, W_f=wf_val, n_em=nf, alpha_em=DS_CARRIER)), "inc $cfg"))
                end
                inc_c = velocity_field(qi_c, Zg, R)
                e304 = ds_edge(inc_c, Zg, R, base, 304.0)
                edge_304 = hypot(abs(e304[1]), abs(e304[2]))
                tot_rhs, _, _ = ds_scatter_rhs(Zg, R, inc_c, rough, height, nf, nh)
                qt, _ = ie_solve(tF, op_t, tot_rhs, "scat $cfg")
                ext = ds_extract_all(qt, Zg, R, sections, fold)

                a_396_420 = abs(ds_window_mean(rgrid, ext.adj, 396.0, 420.0))
                a_432_456 = abs(ds_window_mean(rgrid, ext.adj, 432.0, 456.0))
                i408 = searchsortedfirst(rgrid, 408.0)
                i444 = searchsortedfirst(rgrid, 444.0)
                mm408 = ext.mismatch[i408]
                mm444 = ext.mismatch[i444]

                d_ref = (wf_val == 12.0) ? conv_dir : dir_w45_val
                h_420 = DS_ROUGH_HEIGHT * d_ref / a_396_420
                h_456 = DS_ROUGH_HEIGHT * d_ref / a_432_456

                @printf("  Re=%d nf=%3d %-18s (rs=%.1f, walkoff=%+.1f): edge(304)=%.3e | A[396..420]=%.3e (mm=%.3f) A[432..456]=%.3e (mm=%.3f) | h*[432..456]=%.3e\n",
                        re, nf, cfg, rs_val, walkoff, edge_304, a_396_420, mm408, a_432_456, mm444, h_456)
                push!(rows, (
                    re=re, nf=nf, config=cfg, rs=rs_val, wf=wf_val, beam_peak_r=r_peak, beam_walkoff=walkoff,
                    edge_at_304=edge_304, A_scat_396_420=a_396_420, mm_408=mm408,
                    A_scat_432_456=a_432_456, mm_444=mm444, A_dir_ref=d_ref,
                    hstar_396_420=h_420, hstar_432_456=h_456
                ))
            end
            op_in = nothing; iF = nothing; GC.gc()
        end
        op_t = nothing; tF = nothing; GC.gc()
    end

    open(joinpath(SUPP_OUT, "inertial_ray_alignment.csv"), "w") do io
        hdr = ("re,nf,config,rs,wf,beam_peak_r,beam_walkoff,edge_at_304,A_scat_396_420,mm_408," *
               "A_scat_432_456,mm_444,A_dir_ref,hstar_396_420,hstar_432_456")
        println(io, hdr)
        for r in rows
            println(io, join(Tuple(r), ','))
        end
    end
end

function run_audit_4_scattering_and_sponge_convergence()
    println("\n=== [Audit 4] Scattering Grid (Nz, dr) & Sub-Absolute-Instability Sponge Convergence ===")
    rows = NamedTuple[]
    # Specs: (label, re, Nz, dr, r_in, r_out, L_in, L_out, nfs)
    specs = [
        ("baseline_N64_dr050_rout550",    1000, 64, 0.50, 180.0, 550.0, 40.0, 30.0, (-8, -11)),
        ("sub_abs_rout490_Lout40",        1000, 64, 0.50, 180.0, 490.0, 40.0, 40.0, (-8, -11)),
        ("wide_sponge_Lout60_unsp490",    1000, 64, 0.50, 180.0, 550.0, 40.0, 60.0, (-8, -11)),
        ("axial_refined_N80_dr050",       1000, 80, 0.50, 200.0, 490.0, 35.0, 35.0, (-8,)),
        ("radial_refined_N64_dr025",      1000, 64, 0.25, 230.0, 460.0, 30.0, 30.0, (-8,)),
    ]

    for (lbl, re, Nz, dr, rin, rout, lin, lout, nfs) in specs
        base = cavity_baseflow(Float64(re); N=300)
        Zg = zgrid(base, Nz)
        R = rops(rin, dr; outer=rout)
        sig = sponge_profile(R; inner_width=lin, inner_strength=4.0, outer_width=lout, outer_strength=4.0)
        sections = ds_sections(Zg, R; radii=348.0:1.0:420.0)
        rgrid = getproperty.(sections, :r)
        fold = ds_fold_factor(sections)
        at304, _ = v2_state(local_pencil(Zg, DS_CENTER, DS_NT, OMEGA_LAB), Zg, ALPHA_SEED)
        κ = real(at304) - DS_CARRIER

        op_t, tF = ie_factored_operator(Zg, R, DS_NT, DS_OM, sig)
        for nf in nfs
            nh = DS_NT - nf
            op_in, iF = ie_factored_operator(Zg, R, nf, DS_OM, sig)
            qi, eri = ie_solve(iF, op_in, first(nl_stator_rhs_2d(Zg, R; r0=DS_CENTER, W_f=12.0, n_em=nf, alpha_em=DS_CARRIER)), "inc $lbl")
            inc = velocity_field(qi, Zg, R)
            op_in = nothing; iF = nothing; GC.gc()

            op_h, hF = ie_factored_operator(Zg, R, nh, 0.0, sig)
            # Modulated W0=10
            h_mod = ds_rough_height(R, κ)
            qh_m, erh = ie_solve(hF, op_h, ds_rough_rhs(Zg, R, h_mod), "rough mod $lbl")
            tot_m, _, _ = ds_scatter_rhs(Zg, R, inc, velocity_field(qh_m, Zg, R), h_mod, nf, nh)
            qt_m, ert = ie_solve(tF, op_t, tot_m, "scat mod $lbl")
            ext_m = ds_extract_all(qt_m, Zg, R, sections, fold)
            a_mod = abs(ds_window_mean(rgrid, ext_m.adj, 396.0, 420.0))
            mm_mod = ext_m.mismatch[searchsortedfirst(rgrid, 400.0)]

            # Also test compact unmodulated bump c=1.5 for nf=-8!
            a_c15 = NaN; ratio_c15 = NaN
            if nf == -8
                h_c15 = DS_ROUGH_HEIGHT .* exp.(-0.5 .* ((R.r .- DS_CENTER) ./ 1.5).^2) .+ 0im
                qh_15, _ = ie_solve(hF, op_h, ds_rough_rhs(Zg, R, h_c15), "rough c1.5 $lbl")
                tot_15, _, _ = ds_scatter_rhs(Zg, R, inc, velocity_field(qh_15, Zg, R), h_c15, nf, nh)
                qt_15, _ = ie_solve(tF, op_t, tot_15, "scat c1.5 $lbl")
                ext_15 = ds_extract_all(qt_15, Zg, R, sections, fold)
                a_c15 = abs(ds_window_mean(rgrid, ext_15.adj, 396.0, 420.0))
                ratio_c15 = a_c15 / a_mod
            end
            op_h = nothing; hF = nothing; GC.gc()

            @printf("  %-28s nf=%3d: unknowns=%6d | A_mod[396..420]=%.5e (mm=%.3f) | A_c1.5=%.5e (eta=%.5f)\n",
                    lbl, nf, size(op_t, 1), a_mod, mm_mod, a_c15, ratio_c15)
            push!(rows, (
                label=lbl, re=re, nf=nf, Nz=Nz, dr=dr, r_in=rin, r_out=rout,
                r_unsponged_max=rout - lout, unknowns=size(op_t, 1), resid=ert,
                A_scat_mod_396_420=a_mod, mm_400=mm_mod, A_scat_c15_396_420=a_c15, eta_c15=ratio_c15
            ))
        end
        op_t = nothing; tF = nothing; GC.gc()
    end

    # Also append Re=2000 Nz=64 vs Nz=112 comparison from modal_audit CSV
    rm_path = joinpath(DS_OUT, "modal_audit", "re2000_n112_nf-8_radial_modes.csv")
    if isfile(rm_path)
        lines = readlines(rm_path)
        hdr = split(strip(lines[1]), ','); col = Dict(h => i for (i, h) in enumerate(hdr))
        rs_v = Float64[]; sa_v = Float64[]; mm_v = Float64[]
        for l in lines[2:end]
            isempty(strip(l)) && continue
            f = split(strip(l), ',')
            rr = parse(Float64, f[col["r"]])
            if 396.0 <= rr <= 420.0
                push!(rs_v, rr)
                push!(sa_v, parse(Float64, f[col["scat_fold_adj_abs"]]))
                abs(rr - 400.0) < 1e-6 && push!(mm_v, parse(Float64, f[col["scat_mismatch"]]))
            end
        end
        a_n112 = window_average(rs_v, sa_v, 396.0, 420.0)
        @printf("  %-28s nf= -8: unknowns=333339 | A_mod[396..420]=%.5e (mm=%.3f)\n",
                "Re2000_modal_audit_N112_dr050", a_n112, isempty(mm_v) ? NaN : mm_v[1])
        push!(rows, (
            label="Re2000_modal_audit_N112_dr050", re=2000, nf=-8, Nz=112, dr=0.50, r_in=180.0, r_out=550.0,
            r_unsponged_max=520.0, unknowns=333339, resid=2.64e-10,
            A_scat_mod_396_420=a_n112, mm_400=isempty(mm_v) ? NaN : mm_v[1],
            A_scat_c15_396_420=NaN, eta_c15=NaN
        ))
    end

    open(joinpath(SUPP_OUT, "scattering_sponge_convergence.csv"), "w") do io
        hdr = ("label,re,nf,Nz,dr,r_in,r_out,r_unsponged_max,unknowns,resid," *
               "A_scat_mod_396_420,mm_400,A_scat_c15_396_420,eta_c15")
        println(io, hdr)
        for r in rows
            println(io, join(Tuple(r), ','))
        end
    end
end

function run_clean_fixed_domain_grid_and_rays()
    println("\n=== [Part 2A] Fixed-Domain ([180, 490], Lin=40, Lout=40) Pure Grid Convergence (Nz & dr) ===")
    base = cavity_baseflow(1000.0; N=300)
    fixed_rows = NamedTuple[]
    for (lbl, Nz, dr) in (
        ("fixed_dom_N64_dr050", 64, 0.50),
        ("fixed_dom_N80_dr050", 80, 0.50),
        ("fixed_dom_N64_dr025", 64, 0.25),
    )
        Zg = zgrid(base, Nz)
        R = rops(180.0, dr; outer=490.0)
        sig = sponge_profile(R; inner_width=40.0, inner_strength=4.0, outer_width=40.0, outer_strength=4.0)
        sections = ds_sections(Zg, R; radii=348.0:1.0:420.0)
        rgrid = getproperty.(sections, :r)
        fold = ds_fold_factor(sections)
        at304, _ = v2_state(local_pencil(Zg, DS_CENTER, DS_NT, OMEGA_LAB), Zg, ALPHA_SEED)
        κ = real(at304) - DS_CARRIER

        op_in, iF = ie_factored_operator(Zg, R, -8, DS_OM, sig)
        qi, _ = ie_solve(iF, op_in, first(nl_stator_rhs_2d(Zg, R; r0=DS_CENTER, W_f=12.0, n_em=-8, alpha_em=DS_CARRIER)), "inc $lbl")
        inc = velocity_field(qi, Zg, R)
        op_in = nothing; iF = nothing; GC.gc(true)

        op_h, hF = ie_factored_operator(Zg, R, 24, 0.0, sig)
        h_mod = ds_rough_height(R, κ)
        h_c15 = DS_ROUGH_HEIGHT .* exp.(-0.5 .* ((R.r .- DS_CENTER) ./ 1.5).^2) .+ 0im
        qh_m, _ = ie_solve(hF, op_h, ds_rough_rhs(Zg, R, h_mod), "rmod $lbl")
        qh_15, _ = ie_solve(hF, op_h, ds_rough_rhs(Zg, R, h_c15), "rc15 $lbl")
        tot_m, _, _  = ds_scatter_rhs(Zg, R, inc, velocity_field(qh_m, Zg, R), h_mod, -8, 24)
        tot_15, _, _ = ds_scatter_rhs(Zg, R, inc, velocity_field(qh_15, Zg, R), h_c15, -8, 24)
        op_h = nothing; hF = nothing; GC.gc(true)

        op_t, tF = ie_factored_operator(Zg, R, DS_NT, DS_OM, sig)
        qt_m, ert = ie_solve(tF, op_t, tot_m, "smod $lbl")
        qt_15, _  = ie_solve(tF, op_t, tot_15, "sc15 $lbl")
        n_unk = size(op_t, 1)
        op_t = nothing; tF = nothing; GC.gc(true)

        ext_m  = ds_extract_all(qt_m, Zg, R, sections, fold)
        ext_15 = ds_extract_all(qt_15, Zg, R, sections, fold)
        a_mod = abs(ds_window_mean(rgrid, ext_m.adj, 396.0, 420.0))
        a_c15 = abs(ds_window_mean(rgrid, ext_15.adj, 396.0, 420.0))
        eta15 = a_c15 / a_mod
        mm400 = ext_m.mismatch[searchsortedfirst(rgrid, 400.0)]
        @printf("  %-22s (unk=%6d): A_mod=%.5e (mm=%.3f) | A_c1.5=%.5e | eta_c1.5=%.5f\n",
                lbl, n_unk, a_mod, mm400, a_c15, eta15)
        push!(fixed_rows, (label=lbl, Nz=Nz, dr=dr, unknowns=n_unk, resid=ert,
                           A_mod=a_mod, mm_400=mm400, A_c15=a_c15, eta_c15=eta15))
    end
    open(joinpath(SUPP_OUT, "fixed_domain_grid_convergence.csv"), "w") do io
        println(io, "label,Nz,dr,unknowns,resid,A_mod,mm_400,A_c15,eta_c15")
        for r in fixed_rows; println(io, join(Tuple(r), ',')); end
    end

    println("\n=== [Part 2B] St. Andrew's Cross Two-Branch Ray Alignment Scan for nf=-11 ===")
    ray_rows = NamedTuple[]
    radii_ext = 348.0:1.0:456.0
    for re in (1000, 2000)
        b = cavity_baseflow(Float64(re); N=300)
        Zg = zgrid(b, 64)
        R = rops(180.0, 0.5; outer=550.0)
        sig = sponge_profile(R; inner_width=40.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
        sections = ds_sections(Zg, R; radii=radii_ext)
        rgrid = getproperty.(sections, :r); fold = ds_fold_factor(sections)
        at304, _ = v2_state(local_pencil(Zg, DS_CENTER, DS_NT, OMEGA_LAB), Zg, ALPHA_SEED)
        height = ds_rough_height(R, real(at304) - DS_CARRIER)
        conv_dir = ds_load_converged_direct()[re].adj_win

        op_h, hF = ie_factored_operator(Zg, R, 27, 0.0, sig)
        qh, _ = ie_solve(hF, op_h, ds_rough_rhs(Zg, R, height), "r27")
        rough = velocity_field(qh, Zg, R); op_h = nothing; hF = nothing; GC.gc(true)

        op_in, iF = ie_factored_operator(Zg, R, -11, DS_OM, sig)
        op_t, tF  = ie_factored_operator(Zg, R, DS_NT, DS_OM, sig)

        rs_candidates = re == 1000 ? (268.0, 304.0, 344.0) : (252.0, 304.0, 336.0)
        for rs_val in rs_candidates
            qi, _ = ie_solve(iF, op_in, first(nl_stator_rhs_2d(Zg, R; r0=rs_val, W_f=12.0, n_em=-11, alpha_em=DS_CARRIER)), "inc rs=$rs_val")
            inc = velocity_field(qi, Zg, R)
            e304 = ds_edge(inc, Zg, R, b, 304.0); edge_304 = hypot(abs(e304[1]), abs(e304[2]))
            tot, _, _ = ds_scatter_rhs(Zg, R, inc, rough, height, -11, 27)
            qt, _ = ie_solve(tF, op_t, tot, "scat rs=$rs_val")
            ext = ds_extract_all(qt, Zg, R, sections, fold)
            a_444 = abs(ds_window_mean(rgrid, ext.adj, 432.0, 456.0))
            mm444 = ext.mismatch[searchsortedfirst(rgrid, 444.0)]
            h_444 = DS_ROUGH_HEIGHT * conv_dir / a_444
            @printf("  Re=%d nf=-11 rs=%5.1f: edge(304)=%.3e | A[432..456]=%.4e (mm=%.3f) | h*=%.3e\n",
                    re, rs_val, edge_304, a_444, mm444, h_444)
            push!(ray_rows, (re=re, rs=rs_val, edge_304=edge_304, A_432_456=a_444, mm_444=mm444, hstar=h_444))
        end
        op_in = nothing; iF = nothing; op_t = nothing; tF = nothing; GC.gc(true)
    end
    open(joinpath(SUPP_OUT, "st_andrews_ray_scan.csv"), "w") do io
        println(io, "re,rs,edge_304,A_432_456,mm_444,hstar")
        for r in ray_rows; println(io, join(Tuple(r), ',')); end
    end
end

function main()
    BLAS.set_num_threads(2)
    mkpath(SUPP_OUT)
    if "--part2" in ARGS
        run_clean_fixed_domain_grid_and_rays()
        return
    end
    run_audit_1_turbulent_consistency()
    run_audit_2_operator_and_triad_sensitivity()
    run_audit_3_inertial_ray_alignment()
    run_audit_4_scattering_and_sponge_convergence()
    run_clean_fixed_domain_grid_and_rays()
    println("\nAll supplementary JFM audit CSVs written to $SUPP_OUT")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
