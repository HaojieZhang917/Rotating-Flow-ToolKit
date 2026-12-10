#!/usr/bin/env julia
# ==============================================================================
# run_sa_turbulent_2d_check.jl
# Phase 2C:
#   1) Export turbulent stator BL parameters for laminar / SA / ML at
#      Re_h in {1000, 2000} and R0 in {304, 340, 400}
#      -> results/jfm_audit_supplements/stator_turb_bl_params.csv
#   2) Frozen-R0=304 SA turbulent-stator 2D global HLNS spot check for (16, 8)
#      direct vs nf=-8 scattering at Re_h=1000 and Re_h=2000
#      -> results/jfm_audit_supplements/sa_turbulent_2d_check.csv
# ==============================================================================
include(joinpath(@__DIR__, "compute_hlns_direct_vs_scattering.jl"))

free_c_heap!() = (GC.gc(true); try ccall(:malloc_trim, Cint, (Csize_t,), 0) catch end; nothing)

function sample_sa_bl_params(out_dir)
    println("=== Part A: Exporting turbulent stator BL parameters (laminar / SA / ML) ===")
    rows = NamedTuple[]
    for re in (1000, 2000)
        lam = cavity_baseflow(Float64(re); N=300)
        s = sqrt(Float64(re))
        chi_prev = nothing
        for R0 in (304.0, 340.0, 400.0)
            # Laminar reference
            elam = stator_eddy_viscosity(lam, R0; lam=0.0, edge=:first99)
            elam_pk = stator_eddy_viscosity(lam, R0; lam=0.0, edge=:peak)
            r_edge_lam, _ = ie_layer_edges(lam)
            Dlam = lam.D
            Gz_r_lam = abs((Dlam * lam.G)[1])
            Gz_s_lam = abs((Dlam * lam.G)[end])
            push!(rows, (
                re=re, R0=R0, model="laminar",
                K=elam.K, Pi=lam.Pi,
                delta_r_delta=s * r_edge_lam,
                delta_s99_delta=s * elam.delta_s,
                delta_speak_delta=s * elam_pk.delta_s,
                utau_Om_delta=R0 * sqrt(elam.Sw / (R0 * s)),
                ell_plus_delta=1.0 / (R0 * sqrt(elam.Sw / (R0 * s))),
                delta_s99_plus=s * elam.delta_s * R0 * sqrt(elam.Sw / (R0 * s)),
                max_nut=0.0, max_nut_rotor=0.0,
                Gz_rotor_wall=Gz_r_lam, Gz_stator_wall=Gz_s_lam,
                Ur_y15=NaN, Uth_y15=NaN, Ur_y30=NaN, Uth_y30=NaN, Ur_y50=NaN, Uth_y50=NaN,
                Ur_half99=R0 * bary_interp(lam.z, lam.F, 1.0 - 0.5 * elam.delta_s),
                Uth_half99=R0 * bary_interp(lam.z, lam.G, 1.0 - 0.5 * elam.delta_s),
            ))

            # ML & SA
            ml = cavity_baseflow_turb(Float64(re), R0; N=300, model=:mixing_length)
            sa = cavity_baseflow_turb(Float64(re), R0; N=300, model=:sa, chi0=chi_prev)
            chi_prev = sa.chi
            for (mname, res) in (("ML", ml), ("SA", sa))
                b = res.base
                e99 = stator_eddy_viscosity(b, R0; edge=:first99)
                r_edge, _ = ie_layer_edges(b)
                utau_omd = R0 * res.utau
                ell_p = 1.0 / utau_omd
                ds99_d = s * e99.delta_s
                ds99_p = ds99_d * utau_omd
                max_nut = maximum(res.nut)
                max_nut_rot = maximum(res.nut[b.z .<= 0.25])
                Db = b.D
                Gz_r = abs((Db * b.G)[1])
                Gz_s = abs((Db * b.G)[end])

                samp_y(yp) = begin
                    z_loc = clamp(1.0 - (yp * ell_p) / s, 0.5, 1.0)
                    (R0 * bary_interp(b.z, b.F, z_loc), R0 * bary_interp(b.z, b.G, z_loc))
                end
                u15 = samp_y(15.0); u30 = samp_y(30.0); u50 = samp_y(50.0)
                uhalf = (R0 * bary_interp(b.z, b.F, 1.0 - 0.5 * e99.delta_s),
                         R0 * bary_interp(b.z, b.G, 1.0 - 0.5 * e99.delta_s))
                push!(rows, (
                    re=re, R0=R0, model=mname,
                    K=res.K, Pi=b.Pi,
                    delta_r_delta=s * r_edge,
                    delta_s99_delta=ds99_d,
                    delta_speak_delta=s * res.delta_s_peak,
                    utau_Om_delta=utau_omd,
                    ell_plus_delta=ell_p,
                    delta_s99_plus=ds99_p,
                    max_nut=max_nut, max_nut_rotor=max_nut_rot,
                    Gz_rotor_wall=Gz_r, Gz_stator_wall=Gz_s,
                    Ur_y15=u15[1], Uth_y15=u15[2],
                    Ur_y30=u30[1], Uth_y30=u30[2],
                    Ur_y50=u50[1], Uth_y50=u50[2],
                    Ur_half99=uhalf[1], Uth_half99=uhalf[2],
                ))
                @printf("  Re=%d R=%.0f %-7s: K=%.4f ds99=%.2fδ (ds+=%.1f) utau=%.3fΩδ max_nut=%.2f max_nut_rot=%.3e Gz_r=%.3f\n",
                        re, R0, mname, res.K, ds99_d, ds99_p, utau_omd, max_nut, max_nut_rot, Gz_r)
            end
        end
    end

    out_csv = joinpath(out_dir, "stator_turb_bl_params.csv")
    open(out_csv, "w") do io
        cols = keys(rows[1])
        println(io, join(string.(cols), ","))
        for r in rows
            println(io, join([getproperty(r, k) for k in cols], ","))
        end
    end
    println("Wrote $out_csv")
    return rows
end

function find_sa_type1_seed(sa_base::CavityBase, r::Real, nt::Int, omega_lab::Real)
    op = cavity_pencil(sa_base, r, nt / r, (omega_lab - nt) / r; N=99, pressure=:PN2)
    sp = cavity_spectrum(op; shift=0.44 - 0.015im, maxabs=1.5)
    cand = filter(m -> 0.30 < real(m.alpha) < 0.62 && -0.08 < imag(m.alpha) < 0.02, sp)
    sort!(cand, by = m -> imag(m.alpha))
    return cand[1].alpha
end

function sa_sections(sa_base::CavityBase, Zg, R; radii=DS_RADII)
    rotor = findall(z -> 0 < z <= DS_ROTOR_FIT_ZMAX, Zg.ζ)
    weights = (Zg.ζ[rotor .+ 1] .- Zg.ζ[rotor .- 1]) ./ 2
    guess = find_sa_type1_seed(sa_base, first(radii), DS_NT, OMEGA_LAB)
    map(radii) do r
        i = round(Int, (r - first(R.r)) / R.dr) + 1
        @assert isapprox(R.r[i], r)
        op = local_pencil(Zg, r, DS_NT, OMEGA_LAB)
        α, mode = v2_state(op, Zg, guess)
        guess = α
        project = adjoint_projection(op, α, mode[op.keep])
        shape = reshape(mode[1:3 * Zg.n], Zg.n, 3)[rotor, :]
        (; r, i, α, keep=op.keep, project, shape, rotor, weights)
    end
end

function stator_edge_at_zeta(v, Zg, R, zeta_s::Real, r::Real=DS_CENTER)
    j = argmin(abs.(R.r .- r))
    @assert abs(R.r[j] - r) < 1e-10
    vals = ntuple(c -> bary_interp(Zg.ζ, view(c == 1 ? v.u : c == 2 ? v.v : v.w, :, j), zeta_s), 3)
    return hypot(abs(vals[1]), abs(vals[2]))
end

function run_part_b_sa_2d(out_dir, bl_rows)
    println("\n=== Part B: Frozen-R0=304 SA turbulent-stator 2D global HLNS spot check ===")
    lam_ref = Dict(1000 => (dir=1.0319909587448027e-6, scat=2.2071184532850965e-4, hstar=4.665677644032177e-5),
                   2000 => (dir=2.207931681998005e-9,  scat=7.789390116190232e-5,  hstar=2.8345372988943297e-7))

    Rdir = rops(230.0, 0.5; outer=430.0)
    sig_dir = sponge_profile(Rdir; inner_width=30.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
    Rsc = rops(180.0, 0.5; outer=550.0)
    sig_sc = sponge_profile(Rsc; inner_width=40.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
    radii_dir = 348.0:1.0:390.0
    rgrid_dir = collect(radii_dir)
    rgrid_sc = collect(DS_RADII)
    i400 = findfirst(==(400.0), rgrid_sc)

    out_csv = joinpath(out_dir, "sa_turbulent_2d_check.csv")
    col_names = [
        "re", "R0_base", "Nz_dir", "Nz_scat", "K_SA", "zeta_r_delta", "zeta_s99_delta",
        "dK_304_400_rel", "dGz_rotor_304_400_rel", "alpha_target_re", "alpha_target_im", "kappa",
        "resid_dir", "resid_scat", "A_dir", "A_dir_fit", "mm_dir",
        "A_scat", "A_scat_fit", "mm_scat", "A_wall", "A_vol", "vol_over_wall",
        "edge_norm", "Us_dir_99", "Us_inc_99", "Us_ratio", "hstar_NL", "hstar_U",
        "A_dir_vs_lam", "A_scat_vs_lam", "hstar_NL_vs_lam",
    ]
    open(out_csv, "w") do io
        println(io, join(col_names, ","))
    end

    rows = NamedTuple[]
    for re in (1000, 2000)
        sa = cavity_baseflow_turb(Float64(re), 304.0; N=300, model=:sa)
        sa_base = sa.base
        e99 = stator_eddy_viscosity(sa_base, 304.0; edge=:first99)
        zeta_s99 = sqrt(Float64(re)) * (1.0 - e99.delta_s)
        r_edge_frac, _ = ie_layer_edges(sa_base)
        zeta_r = sqrt(Float64(re)) * r_edge_frac

        sa304_p = only(filter(x -> x.re == re && x.R0 == 304.0 && x.model == "SA", bl_rows))
        sa400_p = only(filter(x -> x.re == re && x.R0 == 400.0 && x.model == "SA", bl_rows))
        dK_rel = abs(sa400_p.K - sa304_p.K) / sa304_p.K
        dGz_rel = abs(sa400_p.Gz_rotor_wall - sa304_p.Gz_rotor_wall) / sa304_p.Gz_rotor_wall

        # Direct path
        Nz_dir = re == 1000 ? 72 : 112
        Zgd = zgrid(sa_base, Nz_dir)
        secd = sa_sections(sa_base, Zgd, Rdir; radii=radii_dir)
        foldd = ds_fold_factor(secd)
        seed304_d = find_sa_type1_seed(sa_base, DS_CENTER, DS_NT, OMEGA_LAB)
        at304_d, _ = v2_state(local_pencil(Zgd, DS_CENTER, DS_NT, OMEGA_LAB), Zgd, seed304_d)
        op_td, tFd = ie_factored_operator(Zgd, Rdir, DS_NT, DS_OM, sig_dir)
        qdir, res_dir = ie_solve(tFd, op_td, ds_direct_rhs(Zgd, Rdir, real(at304_d)), "SA direct Re=$re")
        vdir = velocity_field(qdir, Zgd, Rdir)
        Us_dir_99 = stator_edge_at_zeta(vdir, Zgd, Rdir, zeta_s99, DS_CENTER)
        ext_d = ds_extract_all(qdir, Zgd, Rdir, secd, foldd)
        A_dir = abs(ds_window_mean(rgrid_dir, ext_d.adj, 360.0, 384.0))
        A_dir_fit = abs(ds_window_mean(rgrid_dir, ext_d.fit, 360.0, 384.0))
        i372 = findfirst(==(372.0), rgrid_dir)
        mm_dir = ext_d.mismatch[i372]
        op_td = nothing; tFd = nothing; qdir = nothing; vdir = nothing; free_c_heap!()

        # Scattering path (nf=-8, nh=24) at Nz=72
        Nz_sc = 72
        Zgs = zgrid(sa_base, Nz_sc)
        secs = sa_sections(sa_base, Zgs, Rsc; radii=DS_RADII)
        folds = ds_fold_factor(secs)
        seed304_s = seed304_d
        at304_s, _ = v2_state(local_pencil(Zgs, DS_CENTER, DS_NT, OMEGA_LAB), Zgs, seed304_s)
        kap = real(at304_s) - DS_CARRIER
        h_mod = ds_rough_height(Rsc, kap)

        op_in, iF = ie_factored_operator(Zgs, Rsc, -8, DS_OM, sig_sc)
        qi, res_inc = ie_solve(iF, op_in, v2_source_rhs(Zgs, Rsc, :radial, DS_D1; n_em=-8, alpha_em=DS_CARRIER), "SA inc Re=$re")
        inc = velocity_field(qi, Zgs, Rsc)
        inc_copy = (u=copy(inc.u), v=copy(inc.v), w=copy(inc.w))
        Us_inc_99 = stator_edge_at_zeta(inc_copy, Zgs, Rsc, zeta_s99, DS_CENTER)
        edge_norm = stator_edge_at_zeta(inc_copy, Zgs, Rsc, zeta_r, DS_CENTER)
        op_in = nothing; iF = nothing; qi = nothing; inc = nothing; free_c_heap!()

        op_h, hF = ie_factored_operator(Zgs, Rsc, 24, 0.0, sig_sc)
        qh, res_r = ie_solve(hF, op_h, ds_rough_rhs(Zgs, Rsc, h_mod), "SA rough Re=$re")
        rough = velocity_field(qh, Zgs, Rsc)
        tot_rhs, wall_rhs, vol_rhs = ds_scatter_rhs(Zgs, Rsc, inc_copy, rough, h_mod, -8, 24)
        op_h = nothing; hF = nothing; qh = nothing; rough = nothing; inc_copy = nothing; free_c_heap!()

        op_ts, tFs = ie_factored_operator(Zgs, Rsc, DS_NT, DS_OM, sig_sc)
        qt, res_sc = ie_solve(tFs, op_ts, tot_rhs, "SA scat tot Re=$re")
        qw, _ = ie_solve(tFs, op_ts, wall_rhs, "SA scat wall Re=$re")
        qv, _ = ie_solve(tFs, op_ts, vol_rhs, "SA scat vol Re=$re")
        ext_t = ds_extract_all(qt, Zgs, Rsc, secs, folds)
        ext_w = ds_extract_all(qw, Zgs, Rsc, secs, folds)
        ext_v = ds_extract_all(qv, Zgs, Rsc, secs, folds)
        op_ts = nothing; tFs = nothing; qt = nothing; qw = nothing; qv = nothing; free_c_heap!()

        A_sc = abs(ds_window_mean(rgrid_sc, ext_t.adj, 396.0, 420.0))
        A_sf = abs(ds_window_mean(rgrid_sc, ext_t.fit, 396.0, 420.0))
        A_w  = abs(ds_window_mean(rgrid_sc, ext_w.adj, 396.0, 420.0))
        A_v  = abs(ds_window_mean(rgrid_sc, ext_v.adj, 396.0, 420.0))
        mm_sc = ext_t.mismatch[i400]

        h_NL = DS_ROUGH_HEIGHT * A_dir / A_sc
        Us_rat = Us_inc_99 / Us_dir_99
        h_U = h_NL * Us_rat

        lr = lam_ref[re]
        row_obj = (
            re=re, R0_base=304.0, Nz_dir=Nz_dir, Nz_scat=Nz_sc,
            K_SA=sa.K, zeta_r_delta=zeta_r, zeta_s99_delta=zeta_s99,
            dK_304_400_rel=dK_rel, dGz_rotor_304_400_rel=dGz_rel,
            alpha_target_re=real(at304_s), alpha_target_im=imag(at304_s), kappa=kap,
            resid_dir=res_dir, resid_scat=res_sc,
            A_dir=A_dir, A_dir_fit=A_dir_fit, mm_dir=mm_dir,
            A_scat=A_sc, A_scat_fit=A_sf, mm_scat=mm_sc,
            A_wall=A_w, A_vol=A_v, vol_over_wall=A_v/A_w,
            edge_norm=edge_norm, Us_dir_99=Us_dir_99, Us_inc_99=Us_inc_99, Us_ratio=Us_rat,
            hstar_NL=h_NL, hstar_U=h_U,
            A_dir_vs_lam=A_dir/lr.dir, A_scat_vs_lam=A_sc/lr.scat, hstar_NL_vs_lam=h_NL/lr.hstar,
        )
        push!(rows, row_obj)
        open(out_csv, "a") do io
            println(io, join([getproperty(row_obj, Symbol(k)) for k in col_names], ","))
        end
        @printf("  SA Re=%d: A_dir=%.4e (%.2fx lam, mm=%.3f) | A_scat=%.4e (%.2fx lam, mm=%.3f) v/w=%.2f | h*_NL=%.3e (%.2fx lam) | h*_U=%.3e | dK=%.2f%% dGz=%.2f%%\n",
                re, A_dir, A_dir/lr.dir, mm_dir, A_sc, A_sc/lr.scat, mm_sc, A_v/A_w, h_NL, h_NL/lr.hstar, h_U, 100*dK_rel, 100*dGz_rel)
        flush(stdout)
    end

    @printf("SA CROSS-GAP DROP: dir_drop=%.1fx | h*_NL_drop=%.1fx | h*_U_drop=%.1fx\n",
            rows[1].A_dir / rows[2].A_dir, rows[1].hstar_NL / rows[2].hstar_NL, rows[1].hstar_U / rows[2].hstar_U)
    println("Wrote $out_csv")
end

function run_sa_2d_main()
    BLAS.set_num_threads(2)
    out_dir = joinpath(@__DIR__, "results", "jfm_audit_supplements")
    mkpath(out_dir)
    bl_rows = sample_sa_bl_params(out_dir)
    run_part_b_sa_2d(out_dir, bl_rows)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_sa_2d_main()
end
