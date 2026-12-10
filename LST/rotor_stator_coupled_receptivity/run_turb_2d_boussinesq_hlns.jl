#!/usr/bin/env julia
# ==============================================================================
# run_turb_2d_boussinesq_hlns.jl
# Complete 2D global HLNS across SA (R0=304, R0=400) and ML (R0=304) at
# Re_h in {1000, 2000} WITH the full linearized Boussinesq perturbation
# eddy-viscosity operator -div(2 mu_e(zeta) S(u)), compared directly against
# the quasi-laminar (eddy_visc=false) baseline in turbulent_2d_envelope_check.csv.
#
# Output:
#   results/jfm_audit_supplements/turbulent_2d_boussinesq_check.csv (12 rows)
# ==============================================================================
include(joinpath(@__DIR__, "run_rigorous_claims_supplement.jl"))

function _verify_eddy_operators()
    println("=== Operator Verification: Zero-nut Identity & 2D-vs-Symbol Consistency ===")
    Re = 1000.0; R0 = 304.0
    lam = cavity_baseflow(Re; N=200)
    R = rops(280.0, 0.5; outer=320.0)

    # 1. Zero-nut exact identity
    Zg0 = zgrid(lam, 40; nut=zeros(length(lam.z)))
    Zg_none = zgrid(lam, 40)
    A_ql, _, _ = global_operator(Zg_none, R, -8, 0.0; eddy_visc=false)
    A_ed0, _, _ = global_operator(Zg0, R, -8, 0.0; eddy_visc=true)
    op_ql = local_pencil(Zg_none, R0, DS_NT, OMEGA_LAB; eddy_visc=false)
    op_ed0 = local_pencil(Zg0, R0, DS_NT, OMEGA_LAB; eddy_visc=true)
    diff_A0 = norm(A_ed0 - A_ql, Inf)
    diff_L0 = max(norm(op_ed0.L0 - op_ql.L0, Inf), norm(op_ed0.L1 - op_ql.L1, Inf), norm(op_ed0.L2 - op_ql.L2, Inf))
    @printf("  Zero-nut identity diff: |dA|_inf=%.3e, |dL|_inf=%.3e\n", diff_A0, diff_L0)
    (diff_A0 < 1e-13 && diff_L0 < 1e-13) || error("Zero-nut identity failed!")

    # 2. Non-zero SA eddy viscosity: 2D discrete operator vs discrete symbol operator
    tb = cavity_baseflow_turb(Re, R0; N=200, model=:sa)
    Zg = zgrid(tb.base, 48; nut=tb.nut)
    nz = Zg.n; ix = gindex(R, Zg)
    A_ed, _, _ = global_operator(Zg, R, -8, 0.0; eddy_visc=true)

    α = 0.23
    dr = R.dr
    sym = (
        d1  = (cis(-2α*dr) - 8cis(-α*dr) + 8cis(α*dr) - cis(2α*dr)) / (12dr),
        d2  = (-cis(-2α*dr) + 16cis(-α*dr) - 30 + 16cis(α*dr) - cis(2α*dr)) / (12dr^2),
        gph = (cis(-1.5α*dr) - 27cis(-0.5α*dr) + 27cis(0.5α*dr) - cis(1.5α*dr)) / (24dr),
        iph = (-cis(-1.5α*dr) + 9cis(-0.5α*dr) + 9cis(0.5α*dr) - cis(1.5α*dr)) / 16,
        dhp = (cis(-1.5α*dr) - 27cis(-0.5α*dr) + 27cis(0.5α*dr) - cis(1.5α*dr)) / (24dr),
        iip = (-cis(-1.5α*dr) + 9cis(-0.5α*dr) + 9cis(0.5α*dr) - cis(1.5α*dr)) / 16,
    )
    u_z = sin.(π .* Zg.ζ ./ Zg.Z) .+ 0.3im .* sin.(2π .* Zg.ζ ./ Zg.Z)
    v_z = 0.7 .* sin.(π .* Zg.ζ ./ Zg.Z) .- 0.2im .* sin.(3π .* Zg.ζ ./ Zg.Z)
    w_z = 0.4 .* sin.(2π .* Zg.ζ ./ Zg.Z)
    p_z = cos.(π .* Zg.ζ[2:nz-1] ./ Zg.Z) .+ 0.5im .* sin.(π .* Zg.ζ[2:nz-1] ./ Zg.Z)
    q_mode = vcat(u_z, v_z, w_z, p_z)

    q2d = zeros(ComplexF64, ix.Ntot)
    for c in 1:3, i in 1:R.Nr, j in 1:nz
        val = c == 1 ? u_z[j] : c == 2 ? v_z[j] : w_z[j]
        q2d[ix.vel(c, i, j)] = val * cis(α * R.r[i])
    end
    for k in 1:R.Nh, j in 2:nz-1
        q2d[ix.pre(k, j)] = p_z[j - 1] * cis(α * R.rh[k])
    end

    idx = div(R.Nr, 2)
    r_at = R.r[idx]; rc_at = R.rh[idx]
    y2d = A_ed * q2d
    Lsym = local_symbol_operator(Zg, r_at, rc_at, -8, 0.0, sym; eddy_visc=true)
    ysym = Lsym * q_mode

    # Compare interior z rows of momentum at r_at and continuity at rc_at
    err_mom = 0.0
    for c in 1:3, j in 2:nz-1
        err_mom = max(err_mom, abs(y2d[ix.vel(c, idx, j)] - ysym[(c - 1) * nz + j] * cis(α * r_at)))
    end
    err_con = 0.0
    for j in 2:nz-1
        err_con = max(err_con, abs(y2d[ix.pre(idx, j)] - ysym[3nz + (j - 1)] * cis(α * rc_at)))
    end
    @printf("  2D vs discrete-symbol diff (SA nut, alpha=%.2f): mom=%.3e, cont=%.3e\n", α, err_mom, err_con)
    (err_mom < 1e-11 && err_con < 1e-11) || error("2D vs symbol eddy operator mismatch!")
end

function _base_sections_eddy(base::CavityBase, Zg, R; radii=DS_RADII, guess=ALPHA_SEED, eddy_visc::Bool=true)
    rotor = findall(z -> 0 < z <= DS_ROTOR_FIT_ZMAX, Zg.ζ)
    weights = (Zg.ζ[rotor .+ 1] .- Zg.ζ[rotor .- 1]) ./ 2
    g = guess
    map(radii) do r
        i = round(Int, (r - first(R.r)) / R.dr) + 1
        @assert isapprox(R.r[i], r)
        op = local_pencil(Zg, r, DS_NT, OMEGA_LAB; eddy_visc=eddy_visc)
        α, mode = v2_state(op, Zg, g)
        g = α
        project = adjoint_projection(op, α, mode[op.keep])
        shape = reshape(mode[1:3 * Zg.n], Zg.n, 3)[rotor, :]
        (; r, i, α, keep=op.keep, project, shape, rotor, weights)
    end
end

function _get_turb_base(m_sym, re, R0_b)
    if m_sym == :sa && R0_b > 310.0
        tb1 = cavity_baseflow_turb(Float64(re), 304.0; N=300, model=:sa)
        tb2 = cavity_baseflow_turb(Float64(re), 340.0; N=300, model=:sa, chi0=tb1.chi)
        return cavity_baseflow_turb(Float64(re), R0_b; N=300, model=:sa, chi0=tb2.chi)
    else
        return cavity_baseflow_turb(Float64(re), R0_b; N=300, model=m_sym)
    end
end

function main()
    out_dir = joinpath(@__DIR__, "results", "jfm_audit_supplements")
    mkpath(out_dir)
    _verify_eddy_operators()

    lam_ref = Dict(1000 => (dir=1.0319909587448027e-6, scat=2.2071184532850965e-4, hstar=4.67573889026562e-5),
                   2000 => (dir=2.207931681998005e-9,  scat=7.789390116190232e-5,  hstar=2.8345372988943297e-7))

    Rdir = rops(230.0, 0.5; outer=430.0)
    sig_dir = sponge_profile(Rdir; inner_width=30.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
    Rsc = rops(180.0, 0.5; outer=550.0)
    sig_sc = sponge_profile(Rsc; inner_width=40.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
    radii_dir = 348.0:1.0:390.0
    rgrid_dir = collect(radii_dir)
    rgrid_sc = collect(DS_RADII)
    i372 = findfirst(==(372.0), rgrid_dir)
    i400 = findfirst(==(400.0), rgrid_sc)

    rows = NamedTuple[]

    # First load the 6 quasi-laminar (eddy_visc=false) rows and populate max_nut, inc_peak_uh, inc_peak_r
    ql_path = joinpath(out_dir, "turbulent_2d_envelope_check.csv")
    ql_map = Dict{Tuple{String, Float64, Int}, Dict{String, String}}()
    if isfile(ql_path)
        lines = readlines(ql_path)
        hdr = split(strip(lines[1]), ",")
        for ln in lines[2:end]
            isempty(strip(ln)) && continue
            vals = split(strip(ln), ",")
            d = Dict(hdr[k] => vals[k] for k in eachindex(hdr))
            ql_map[(d["model"], parse(Float64, d["R0_base"]), parse(Int, d["re"]))] = d
        end
    end

    println("\n=== Computing 2D Boussinesq (eddy_visc=true) & Quasi-Laminar Incident Peak Diagnostics ===")
    for (m_sym, m_str, R0_b) in ((:sa, "SA", 304.0), (:sa, "SA", 400.0), (:mixing_length, "ML", 304.0))
        for re in (1000, 2000)
            tb = _get_turb_base(m_sym, re, R0_b)
            b = tb.base
            max_nut = maximum(tb.nut)
            e99 = stator_eddy_viscosity(b, R0_b; edge=:first99)
            zeta_s99 = sqrt(Float64(re)) * (1.0 - e99.delta_s)
            r_edge_frac, _ = ie_layer_edges(b)
            zeta_r = sqrt(Float64(re)) * r_edge_frac

            # Record cached quasi-laminar row + solve single incident (-8,8) at Nz=72 for inc_peak_uh/r
            key = (m_str, R0_b, re)
            if haskey(ql_map, key)
                d = ql_map[key]
                Zgs_ql = zgrid(b, 72)
                op_in_ql, iF_ql = ie_factored_operator(Zgs_ql, Rsc, -8, DS_OM, sig_sc; eddy_visc=false)
                qi_ql, _ = ie_solve(iF_ql, op_in_ql, v2_source_rhs(Zgs_ql, Rsc, :radial, DS_D1; n_em=-8, alpha_em=DS_CARRIER), "$m_str R0=$R0_b ql inc Re=$re")
                vi_ql = velocity_field(qi_ql, Zgs_ql, Rsc)
                uh_ql = hypot.(abs.(vi_ql.u), abs.(vi_ql.v))
                idx_ql = argmax(uh_ql)
                pk_uh_ql = uh_ql[idx_ql]
                pk_r_ql = Rsc.r[idx_ql[2]]
                op_in_ql = nothing; iF_ql = nothing; qi_ql = nothing; vi_ql = nothing; free_c_heap!()

                push!(rows, (
                    model=m_str, R0_base=R0_b, re=re, eddy_visc=false,
                    Nz_dir=parse(Int, d["Nz_dir"]), Nz_scat=parse(Int, d["Nz_scat"]),
                    K=parse(Float64, d["K"]), max_nut=max_nut,
                    zeta_r_delta=parse(Float64, d["zeta_r_delta"]), zeta_s99_delta=parse(Float64, d["zeta_s99_delta"]),
                    resid_dir=parse(Float64, d["resid_dir"]), resid_scat=parse(Float64, d["resid_scat"]),
                    A_dir=parse(Float64, d["A_dir"]), A_dir_fit=parse(Float64, d["A_dir_fit"]), mm_dir=parse(Float64, d["mm_dir"]),
                    A_scat=parse(Float64, d["A_scat"]), A_scat_fit=parse(Float64, d["A_scat_fit"]), mm_scat=parse(Float64, d["mm_scat"]),
                    vol_over_wall=parse(Float64, d["vol_over_wall"]),
                    Us_dir_99=parse(Float64, d["Us_dir_99"]), Us_inc_99=parse(Float64, d["Us_inc_99"]), Us_ratio=parse(Float64, d["Us_ratio"]),
                    hstar_NL=parse(Float64, d["hstar_NL"]), hstar_U=parse(Float64, d["hstar_U"]),
                    A_dir_vs_lam=parse(Float64, d["A_dir_vs_lam"]), A_scat_vs_lam=parse(Float64, d["A_scat_vs_lam"]),
                    hstar_NL_vs_lam=parse(Float64, d["hstar_NL_vs_lam"]),
                    inc_peak_uh=pk_uh_ql, inc_peak_r=pk_r_ql,
                ))
            end

            # Full 2D Boussinesq eddy_visc = true run
            Nz_dir = re == 1000 ? 72 : 112
            Zgd = zgrid(b, Nz_dir; nut=tb.nut)
            seed0 = _find_type1_seed(b, DS_CENTER, DS_NT, OMEGA_LAB)
            secd = _base_sections_eddy(b, Zgd, Rdir; radii=radii_dir, guess=seed0, eddy_visc=true)
            foldd = ds_fold_factor(secd)
            at304_d, _ = v2_state(local_pencil(Zgd, DS_CENTER, DS_NT, OMEGA_LAB; eddy_visc=true), Zgd, seed0)
            op_td, tFd = ie_factored_operator(Zgd, Rdir, DS_NT, DS_OM, sig_dir; eddy_visc=true)
            qdir, res_dir = ie_solve(tFd, op_td, ds_direct_rhs(Zgd, Rdir, real(at304_d)), "$m_str R0=$R0_b eddy dir Re=$re")
            vdir = velocity_field(qdir, Zgd, Rdir)
            Us_dir_99 = _stator_edge_vel(vdir, Zgd, Rdir, zeta_s99, DS_CENTER)
            ext_d = ds_extract_all(qdir, Zgd, Rdir, secd, foldd)
            A_dir = abs(ds_window_mean(rgrid_dir, ext_d.adj, 360.0, 384.0))
            A_dir_fit = abs(ds_window_mean(rgrid_dir, ext_d.fit, 360.0, 384.0))
            mm_dir = ext_d.mismatch[i372]
            op_td = nothing; tFd = nothing; qdir = nothing; vdir = nothing; free_c_heap!()

            Nz_sc = 72
            Zgs = zgrid(b, Nz_sc; nut=tb.nut)
            secs = _base_sections_eddy(b, Zgs, Rsc; radii=DS_RADII, guess=seed0, eddy_visc=true)
            folds = ds_fold_factor(secs)
            at304_s, _ = v2_state(local_pencil(Zgs, DS_CENTER, DS_NT, OMEGA_LAB; eddy_visc=true), Zgs, seed0)
            kap = real(at304_s) - DS_CARRIER
            h_mod = ds_rough_height(Rsc, kap)

            op_in, iF = ie_factored_operator(Zgs, Rsc, -8, DS_OM, sig_sc; eddy_visc=true)
            qi, _ = ie_solve(iF, op_in, v2_source_rhs(Zgs, Rsc, :radial, DS_D1; n_em=-8, alpha_em=DS_CARRIER), "$m_str R0=$R0_b eddy inc Re=$re")
            inc = velocity_field(qi, Zgs, Rsc)
            inc_c = (u=copy(inc.u), v=copy(inc.v), w=copy(inc.w))
            uh_ed = hypot.(abs.(inc_c.u), abs.(inc_c.v))
            idx_ed = argmax(uh_ed)
            pk_uh_ed = uh_ed[idx_ed]
            pk_r_ed = Rsc.r[idx_ed[2]]
            Us_inc_99 = _stator_edge_vel(inc_c, Zgs, Rsc, zeta_s99, DS_CENTER)
            op_in = nothing; iF = nothing; qi = nothing; inc = nothing; free_c_heap!()

            op_h, hF = ie_factored_operator(Zgs, Rsc, 24, 0.0, sig_sc; eddy_visc=true)
            qh, _ = ie_solve(hF, op_h, ds_rough_rhs(Zgs, Rsc, h_mod), "$m_str R0=$R0_b eddy rough Re=$re")
            rough = velocity_field(qh, Zgs, Rsc)
            tot_rhs, wall_rhs, vol_rhs = ds_scatter_rhs(Zgs, Rsc, inc_c, rough, h_mod, -8, 24)
            op_h = nothing; hF = nothing; qh = nothing; rough = nothing; inc_c = nothing; free_c_heap!()

            op_ts, tFs = ie_factored_operator(Zgs, Rsc, DS_NT, DS_OM, sig_sc; eddy_visc=true)
            qt, res_sc = ie_solve(tFs, op_ts, tot_rhs, "$m_str R0=$R0_b eddy scat tot Re=$re")
            qw, _ = ie_solve(tFs, op_ts, wall_rhs, "$m_str R0=$R0_b eddy scat wall Re=$re")
            qv, _ = ie_solve(tFs, op_ts, vol_rhs, "$m_str R0=$R0_b eddy scat vol Re=$re")
            ext_t = ds_extract_all(qt, Zgs, Rsc, secs, folds)
            ext_w = ds_extract_all(qw, Zgs, Rsc, secs, folds)
            ext_v = ds_extract_all(qv, Zgs, Rsc, secs, folds)
            op_ts = nothing; tFs = nothing; qt = nothing; qw = nothing; qv = nothing; free_c_heap!()

            A_sc  = abs(ds_window_mean(rgrid_sc, ext_t.adj, 396.0, 420.0))
            A_sf  = abs(ds_window_mean(rgrid_sc, ext_t.fit, 396.0, 420.0))
            A_w   = abs(ds_window_mean(rgrid_sc, ext_w.adj, 396.0, 420.0))
            A_v   = abs(ds_window_mean(rgrid_sc, ext_v.adj, 396.0, 420.0))
            mm_sc = ext_t.mismatch[i400]

            h_NL = DS_ROUGH_HEIGHT * A_dir / A_sc
            Us_rat = Us_inc_99 / Us_dir_99
            h_U = h_NL * Us_rat
            lr = lam_ref[re]

            push!(rows, (
                model=m_str, R0_base=R0_b, re=re, eddy_visc=true,
                Nz_dir=Nz_dir, Nz_scat=Nz_sc, K=tb.K, max_nut=max_nut,
                zeta_r_delta=zeta_r, zeta_s99_delta=zeta_s99,
                resid_dir=res_dir, resid_scat=res_sc,
                A_dir=A_dir, A_dir_fit=A_dir_fit, mm_dir=mm_dir,
                A_scat=A_sc, A_scat_fit=A_sf, mm_scat=mm_sc,
                vol_over_wall=A_v / A_w,
                Us_dir_99=Us_dir_99, Us_inc_99=Us_inc_99, Us_ratio=Us_rat,
                hstar_NL=h_NL, hstar_U=h_U,
                A_dir_vs_lam=A_dir / lr.dir, A_scat_vs_lam=A_sc / lr.scat, hstar_NL_vs_lam=h_NL / lr.hstar,
                inc_peak_uh=pk_uh_ed, inc_peak_r=pk_r_ed,
            ))
            @printf("  %-2s R0=%.0f Re=%d [EDDY]: A_dir=%.3e (%.2fx lam) | A_scat=%.3e (%.2fx lam, mm=%.3f) | h*_NL=%.3e (%.2fx lam) | h*_U=%.3e | inc_pk=%.3e @ r=%.0f\n",
                    m_str, R0_b, re, A_dir, A_dir / lr.dir, A_sc, A_sc / lr.scat, mm_sc, h_NL, h_NL / lr.hstar, h_U, pk_uh_ed, pk_r_ed)
        end
    end

    _write_csv(joinpath(out_dir, "turbulent_2d_boussinesq_check.csv"),
               ["model", "R0_base", "re", "eddy_visc", "Nz_dir", "Nz_scat", "K", "max_nut",
                "zeta_r_delta", "zeta_s99_delta", "resid_dir", "resid_scat",
                "A_dir", "A_dir_fit", "mm_dir", "A_scat", "A_scat_fit", "mm_scat",
                "vol_over_wall", "Us_dir_99", "Us_inc_99", "Us_ratio",
                "hstar_NL", "hstar_U", "A_dir_vs_lam", "A_scat_vs_lam", "hstar_NL_vs_lam",
                "inc_peak_uh", "inc_peak_r"], rows)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
