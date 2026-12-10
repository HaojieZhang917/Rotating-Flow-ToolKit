#!/usr/bin/env julia
# ==============================================================================
# run_periodic_ring_stat_vs_trav.jl
# Converged (Nz = 72, dr = 0.5) 2D global HLNS comparison between 1st-order
# O(eps_h) stationary crossflow wakes and 2nd-order O(eps_s^2 eps_h) scattered
# (16, 8) travelling waves for unmodulated periodic roughness rings
# (Configuration A, c_opt = 2.54 delta) across nh in {24, 26, 27} at Re_h = 1000
# and Re_h = 2000.
#
# CLI: --re <int> [--reset]
# Output: results/jfm_audit_supplements/periodic_ring_stat_vs_trav.csv
# ==============================================================================
include(joinpath(@__DIR__, "compute_hlns_direct_vs_scattering.jl"))

free_c_heap!() = (GC.gc(true); try ccall(:malloc_trim, Cint, (Csize_t,), 0) catch end; nothing)

function parse_cli()
    re_val = nothing
    reset = false
    i = 1
    while i <= length(ARGS)
        if ARGS[i] == "--re" && i < length(ARGS)
            re_val = parse(Int, ARGS[i + 1])
            i += 2
        elseif ARGS[i] == "--reset"
            reset = true
            i += 1
        else
            i += 1
        end
    end
    return (; re_val, reset)
end

function run_one_re(re::Int, Zg_N::Int=72)
    c_opt = 2.54
    h_arr = 0.01
    base = cavity_baseflow(Float64(re); N=400)
    Zg = zgrid(base, Zg_N)
    R = rops(180.0, 0.5; outer=550.0)
    sig = sponge_profile(R; inner_width=40.0, inner_strength=4.0,
                         outer_width=30.0, outer_strength=4.0)
    rotor_idx = findall(z -> 0.0 < z <= 6.0, Zg.ζ)
    _, z_s_frac = ie_layer_edges(base)
    zeta_s = z_s_frac * Zg.Z

    j304 = argmin(abs.(R.r .- DS_CENTER))
    @assert abs(R.r[j304] - DS_CENTER) < 1e-10
    j_pk_range = findall(r -> 320.0 <= r <= 500.0, R.r)

    radii = 348.0:1.0:500.0
    rgrid = collect(radii)
    sections = ds_sections(Zg, R; radii=radii)
    fold = ds_fold_factor(sections)
    α_I = getproperty.(sections, :α)
    g_I = -imag.(α_I)

    # Unmodulated periodic ring: h(r, theta) = h_arr * exp(-0.5*((r-r0)/c_opt)^2) * cos(nh * theta)
    # -> +i*nh*theta complex coefficient has factor 0.5 * h_arr
    h_vec = ComplexF64.((0.5 * h_arr) .* exp.(-0.5 .* ((R.r .- DS_CENTER) ./ c_opt) .^ 2))

    rs_al = re == 1000 ? 344.0 : 336.0
    cases = [
        (cfg="subcrit_nf-8_nh24",     nf=-8,  nh=24, rs=304.0, Wf=12.0, wlo=396.0, whi=420.0),
        (cfg="triad_nf-10_nh26",      nf=-10, nh=26, rs=304.0, Wf=12.0, wlo=396.0, whi=420.0),
        (cfg="inert_align_nf-11_nh27", nf=-11, nh=27, rs=rs_al, Wf=12.0, wlo=432.0, whi=456.0),
        (cfg="inert_wide_nf-11_nh27",  nf=-11, nh=27, rs=304.0, Wf=45.0, wlo=432.0, whi=456.0),
    ]

    println("\n=== Periodic Ring Stationary vs Scattered (Re_h = $re, Nz = $Zg_N, dr = 0.5) ===")

    # Phase A: Stationary wakes (one LU factorization at a time)
    vh_map = Dict{Int,NamedTuple}()
    for nh in (24, 26, 27)
        op_h, hF = ie_factored_operator(Zg, R, nh, 0.0, sig)
        qh, res_h = ie_solve(hF, op_h, ds_rough_rhs(Zg, R, h_vec), "stat Re=$re nh=$nh")
        @printf("  Stationary nh=%d residual = %.3e\n", nh, res_h)
        vh = velocity_field(qh, Zg, R)
        vh_map[nh] = (u=copy(vh.u), v=copy(vh.v), w=copy(vh.w))
        op_h = nothing; hF = nothing; qh = nothing; vh = nothing
        free_c_heap!()
    end

    # Phase B: Incident waves & scattering RHS (grouped by nf, one LU at a time)
    rhs_list = Any[]
    for nf in (-8, -10, -11)
        matching = filter(c -> c.nf == nf, cases)
        isempty(matching) && continue
        op_f, fF = ie_factored_operator(Zg, R, nf, DS_OM, sig)
        for c in matching
            rhs_f = first(nl_stator_rhs_2d(Zg, R; r0=c.rs, W_f=c.Wf, n_em=nf, alpha_em=DS_CARRIER))
            qf, res_f = ie_solve(fF, op_f, rhs_f, "inc Re=$re $(c.cfg)")
            @printf("  Incident %s residual = %.3e\n", c.cfg, res_f)
            vf = velocity_field(qf, Zg, R)
            j_rs = argmin(abs.(R.r .- c.rs))
            @assert abs(R.r[j_rs] - c.rs) < 1e-10
            Us_inc = hypot(abs(bary_interp(Zg.ζ, view(vf.u, :, j_rs), zeta_s)),
                           abs(bary_interp(Zg.ζ, view(vf.v, :, j_rs), zeta_s)))
            tot_rhs, _, _ = ds_scatter_rhs(Zg, R, vf, vh_map[c.nh], h_vec, nf, c.nh)
            push!(rhs_list, (c..., Us_inc=Us_inc, tot_rhs=tot_rhs))
            qf = nothing; vf = nothing
            free_c_heap!()
        end
        op_f = nothing; fF = nothing
        free_c_heap!()
    end

    # Maintain canonical case ordering
    order = Dict(c.cfg => idx for (idx, c) in enumerate(cases))
    sort!(rhs_list, by=x -> order[x.cfg])

    # Phase C: Scattered target (16, 8) (factored once)
    rows = NamedTuple[]
    stations = (348.0, 385.0, 400.0, 450.0, 500.0)
    op_t, tF = ie_factored_operator(Zg, R, DS_NT, DS_OM, sig)
    for item in rhs_list
        q_sc, res_sc = ie_solve(tF, op_t, item.tot_rhs, "scat Re=$re $(item.cfg)")
        @printf("  Scattered %s residual = %.3e\n", item.cfg, res_sc)
        d = ds_extract_all(q_sc, Zg, R, sections, fold)
        v_sc = velocity_field(q_sc, Zg, R)
        A348_unmod = abs(ds_window_mean(rgrid, d.adj, item.wlo, item.whi))

        vh = vh_map[item.nh]
        G_stat_304 = maximum(abs, view(vh.v, rotor_idx, j304)) / h_arr
        stat_prof = [maximum(abs, view(vh.v, rotor_idx, j)) / h_arr for j in j_pk_range]
        G_stat_pk, pk_idx = findmax(stat_prof)
        r_stat_pk = R.r[j_pk_range[pk_idx]]

        println("  -> $(item.cfg): Us_inc=$(round(item.Us_inc, sigdigits=4)), A348_unmod=$(round(A348_unmod, sigdigits=4)), G_stat_304=$(round(G_stat_304, sigdigits=4)), G_stat_pk=$(round(G_stat_pk, sigdigits=4)) @ r=$(r_stat_pk)")
        for rst in stations
            j_r = argmin(abs.(R.r .- rst))
            @assert abs(R.r[j_r] - rst) < 1e-10
            idx = searchsortedfirst(rgrid, rst)
            @assert rgrid[idx] == rst
            dN_348 = idx > 1 ? sum((g_I[1:idx-1] .+ g_I[2:idx]) ./ 2) : 0.0
            exp_dN_348 = exp(dN_348)

            G_stat = maximum(abs, view(vh.v, rotor_idx, j_r)) / h_arr
            G_trav_wkb = (A348_unmod / (h_arr * item.Us_inc)) * exp_dN_348
            G_trav_2d = maximum(abs, view(v_sc.v, rotor_idx, j_r)) / (h_arr * item.Us_inc)

            Us_crit_wkb = G_stat / G_trav_wkb
            Us_crit_wkb_pct_Ur = 100.0 * Us_crit_wkb / rst
            Us_crit_2d = G_stat / G_trav_2d
            Us_crit_2d_pct_Ur = 100.0 * Us_crit_2d / rst

            push!(rows, (
                re=re, Nz=Zg_N, config=item.cfg, nf=item.nf, nh=item.nh,
                rs=item.rs, Wf=item.Wf, c_opt=c_opt,
                Us_inc=item.Us_inc, A348_unmod=A348_unmod,
                G_stat_304=G_stat_304, r_stat_pk=r_stat_pk, G_stat_pk=G_stat_pk,
                r=rst, exp_dN_348=exp_dN_348,
                G_stat=G_stat, G_trav_wkb=G_trav_wkb, G_trav_2d=G_trav_2d,
                Us_crit_wkb=Us_crit_wkb, Us_crit_wkb_pct_Ur=Us_crit_wkb_pct_Ur,
                Us_crit_2d=Us_crit_2d, Us_crit_2d_pct_Ur=Us_crit_2d_pct_Ur,
            ))
            @printf("     r=%5.1f: G_stat=%.4e | G_trav_wkb=%.4e (2D=%.4e) | Us_crit_wkb=%.4f (%.4f%% Or)\n",
                    rst, G_stat, G_trav_wkb, G_trav_2d, Us_crit_wkb, Us_crit_wkb_pct_Ur)
        end
        q_sc = nothing; v_sc = nothing
        free_c_heap!()
    end
    op_t = nothing; tF = nothing
    free_c_heap!()
    return rows
end

function main()
    BLAS.set_num_threads(2)
    cli = parse_cli()
    out_dir = joinpath(@__DIR__, "results", "jfm_audit_supplements")
    mkpath(out_dir)
    out_csv = joinpath(out_dir, "periodic_ring_stat_vs_trav.csv")

    headers = [
        "re", "Nz", "config", "nf", "nh", "rs", "Wf", "c_opt",
        "Us_inc", "A348_unmod", "G_stat_304", "r_stat_pk", "G_stat_pk",
        "r", "exp_dN_348", "G_stat", "G_trav_wkb", "G_trav_2d",
        "Us_crit_wkb", "Us_crit_wkb_pct_Ur", "Us_crit_2d", "Us_crit_2d_pct_Ur",
    ]

    if cli.reset || !isfile(out_csv) || filesize(out_csv) == 0
        open(out_csv, "w") do io
            println(io, join(headers, ","))
        end
    end

    re_list = cli.re_val === nothing ? (1000, 2000) : (cli.re_val,)
    for re in re_list
        rows = run_one_re(re, 72)
        open(out_csv, "a") do io
            for row in rows
                println(io, join([getproperty(row, Symbol(h)) for h in headers], ","))
            end
        end
        println("Appended $(length(rows)) rows for Re_h = $re to $out_csv")
    end
end

main()
