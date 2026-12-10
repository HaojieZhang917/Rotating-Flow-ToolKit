#!/usr/bin/env julia
# ==============================================================================
# run_re2000_all_channels_nz72.jl
# Phase 1A: All-channel (nf in {-8, -10, -11}, plus ray-aligned nf=-11)
# axial Chebyshev convergence unification across Nz at Re_h=1000 and Re_h=2000.
# Supports isolated CLI runs: --re <int> --nz <int> [--reset]
# Output: results/jfm_audit_supplements/re2000_all_channels_converged.csv
# ==============================================================================
include(joinpath(@__DIR__, "compute_hlns_direct_vs_scattering.jl"))

free_c_heap!() = (GC.gc(true); try ccall(:malloc_trim, Cint, (Csize_t,), 0) catch end; nothing)

function load_converged_dir_ref()
    d = ds_load_converged_direct()
    @assert haskey(d, 1000) && haskey(d, 2000)
    return Dict(1000 => d[1000].adj_win, 2000 => d[2000].adj_win)
end

function parse_cli_args()
    re_filter = nothing
    nz_filter = nothing
    reset = false
    box180_490 = false
    i = 1
    while i <= length(ARGS)
        if ARGS[i] == "--re" && i < length(ARGS)
            re_filter = parse(Int, ARGS[i + 1]); i += 2
        elseif ARGS[i] == "--nz" && i < length(ARGS)
            nz_filter = parse(Int, ARGS[i + 1]); i += 2
        elseif ARGS[i] == "--reset"
            reset = true; i += 1
        elseif ARGS[i] == "--box180_490"
            box180_490 = true; i += 1
        else
            i += 1
        end
    end
    return (; re_filter, nz_filter, reset, box180_490)
end

function run_re2000_all_channels()
    BLAS.set_num_threads(2)
    cli = parse_cli_args()
    out_dir = joinpath(@__DIR__, "results", "jfm_audit_supplements")
    mkpath(out_dir)
    out_csv = joinpath(out_dir, cli.box180_490 ? "re2000_nz72_84_box180_490.csv" : "re2000_all_channels_converged.csv")

    dir_ref = load_converged_dir_ref()
    R550 = cli.box180_490 ? rops(180.0, 0.5; outer=490.0) : rops(180.0, 0.5; outer=550.0)
    sig550 = sponge_profile(R550; inner_width=40.0, inner_strength=4.0,
                            outer_width=30.0, outer_strength=4.0)
    radii_ext = cli.box180_490 ? (348.0:1.0:458.0) : (348.0:1.0:460.0)
    rgrid = collect(radii_ext)
    i400 = findfirst(==(400.0), rgrid)
    i444 = findfirst(==(444.0), rgrid)

    run_grid = if cli.re_filter !== nothing && cli.nz_filter !== nothing
        ((cli.re_filter, (cli.nz_filter,)),)
    else
        ((1000, (64, 72)), (2000, (64, 72, 84)))
    end

    col_names = [
        "re", "nf", "nh", "config", "rs", "Nz", "dr",
        "alpha_target", "kappa", "edge_norm", "A_dir_ref",
        "A_scat_396_420", "A_fit_396_420", "mm_400",
        "A_wall_396_420", "A_vol_396_420", "vol_over_wall_396",
        "A_scat_432_456", "A_fit_432_456", "mm_444",
        "A_wall_432_456", "A_vol_432_456", "vol_over_wall_432",
        "hstar_NL_396_420", "hstar_NL_432_456",
    ]
    write_header = cli.reset || !isfile(out_csv) || filesize(out_csv) == 0
    if write_header
        open(out_csv, "w") do io
            println(io, join(col_names, ","))
        end
    end

    for (re, nzs) in run_grid
        base = cavity_baseflow(Float64(re); N=400)
        rs_al = re == 1000 ? 344.0 : 336.0
        cases = (
            (nf = -8,  cfg = "r0_304",      rs = 304.0),
            (nf = -10, cfg = "r0_304",      rs = 304.0),
            (nf = -11, cfg = "r0_304",      rs = 304.0),
            (nf = -11, cfg = "ray_aligned", rs = rs_al),
        )
        for Nz in nzs
            println("\n=== Re_h=$re, Nz=$Nz, dr=0.5 ===")
            Zg = zgrid(base, Nz)
            sections = ds_sections(Zg, R550; radii=radii_ext)
            fold = ds_fold_factor(sections)
            at304, _ = v2_state(local_pencil(Zg, DS_CENTER, DS_NT, OMEGA_LAB), Zg, ALPHA_SEED)
            kap = real(at304) - DS_CARRIER
            h_mod = ds_rough_height(R550, kap)

            # 1) Solve incident fields (one nf operator at a time)
            inc_map = Dict{Tuple{Int,String},Any}()
            edge_map = Dict{Tuple{Int,String},Float64}()
            for nf in (-8, -10, -11)
                op_in, iF = ie_factored_operator(Zg, R550, nf, DS_OM, sig550)
                for c in cases
                    c.nf == nf || continue
                    rhs_i = v2_source_rhs(Zg, R550, :radial, DS_D1; n_em=nf, alpha_em=DS_CARRIER, r0=c.rs)
                    qi, _ = ie_solve(iF, op_in, rhs_i, "inc Re=$re nf=$nf cfg=$(c.cfg) Nz=$Nz")
                    inc = velocity_field(qi, Zg, R550)
                    inc_copy = (u=copy(inc.u), v=copy(inc.v), w=copy(inc.w))
                    ed = ds_edge(inc_copy, Zg, R550, base, DS_CENTER)
                    edge_map[(nf, c.cfg)] = hypot(abs(ed[1]), abs(ed[2]))
                    inc_map[(nf, c.cfg)] = inc_copy
                    qi = nothing
                end
                op_in = nothing; iF = nothing; free_c_heap!()
            end

            # 2) Solve roughness wakes (one nh operator at a time) and build scatter RHS
            rhs_map = Dict{Tuple{Int,String},Any}()
            for nh_u in unique(DS_NT .- [c.nf for c in cases])
                op_h, hF = ie_factored_operator(Zg, R550, nh_u, 0.0, sig550)
                qh, _ = ie_solve(hF, op_h, ds_rough_rhs(Zg, R550, h_mod), "rough Re=$re nh=$nh_u Nz=$Nz")
                rough = velocity_field(qh, Zg, R550)
                for c in cases
                    (DS_NT - c.nf) == nh_u || continue
                    tot_rhs, wall_rhs, vol_rhs = ds_scatter_rhs(Zg, R550, inc_map[(c.nf, c.cfg)], rough, h_mod, c.nf, nh_u)
                    rhs_map[(c.nf, c.cfg)] = (tot=tot_rhs, wall=wall_rhs, vol=vol_rhs)
                end
                op_h = nothing; hF = nothing; qh = nothing; rough = nothing; free_c_heap!()
            end
            inc_map = nothing; free_c_heap!()

            # 3) Factor target (16, 8.0) ONCE for this (re, Nz) and solve all channels
            op_t, tF = ie_factored_operator(Zg, R550, DS_NT, DS_OM, sig550)
            for c in cases
                rv = rhs_map[(c.nf, c.cfg)]
                qt, _ = ie_solve(tF, op_t, rv.tot, "tot Re=$re nf=$(c.nf) $(c.cfg) Nz=$Nz")
                qw, _ = ie_solve(tF, op_t, rv.wall, "wall Re=$re nf=$(c.nf) $(c.cfg) Nz=$Nz")
                qv, _ = ie_solve(tF, op_t, rv.vol, "vol Re=$re nf=$(c.nf) $(c.cfg) Nz=$Nz")

                ext_t = ds_extract_all(qt, Zg, R550, sections, fold)
                ext_w = ds_extract_all(qw, Zg, R550, sections, fold)
                ext_v = ds_extract_all(qv, Zg, R550, sections, fold)
                qt = nothing; qw = nothing; qv = nothing

                A_sc_396 = abs(ds_window_mean(rgrid, ext_t.adj, 396.0, 420.0))
                A_fit_396 = abs(ds_window_mean(rgrid, ext_t.fit, 396.0, 420.0))
                A_w_396 = abs(ds_window_mean(rgrid, ext_w.adj, 396.0, 420.0))
                A_v_396 = abs(ds_window_mean(rgrid, ext_v.adj, 396.0, 420.0))
                A_sc_432 = abs(ds_window_mean(rgrid, ext_t.adj, 432.0, 456.0))
                A_fit_432 = abs(ds_window_mean(rgrid, ext_t.fit, 432.0, 456.0))
                A_w_432 = abs(ds_window_mean(rgrid, ext_w.adj, 432.0, 456.0))
                A_v_432 = abs(ds_window_mean(rgrid, ext_v.adj, 432.0, 456.0))

                mm400 = ext_t.mismatch[i400]
                mm444 = ext_t.mismatch[i444]
                h_396 = DS_ROUGH_HEIGHT * dir_ref[re] / A_sc_396
                h_432 = DS_ROUGH_HEIGHT * dir_ref[re] / A_sc_432

                row = (
                    re, c.nf, DS_NT - c.nf, c.cfg, c.rs, Nz, 0.5,
                    real(at304), kap, edge_map[(c.nf, c.cfg)], dir_ref[re],
                    A_sc_396, A_fit_396, mm400,
                    A_w_396, A_v_396, A_v_396 / A_w_396,
                    A_sc_432, A_fit_432, mm444,
                    A_w_432, A_v_432, A_v_432 / A_w_432,
                    h_396, h_432,
                )
                open(out_csv, "a") do io
                    println(io, join(row, ","))
                end
                @printf("  Re=%d nf=%3d %-11s Nz=%2d: A[396..420]=%.4e (mm400=%.3f) A[432..456]=%.4e (mm444=%.3f) v/w=%.2f h*396=%.3e h*432=%.3e\n",
                        re, c.nf, c.cfg, Nz, A_sc_396, mm400, A_sc_432, mm444, A_v_396 / A_w_396, h_396, h_432)
                flush(stdout)
            end
            op_t = nothing; tF = nothing; rhs_map = nothing; free_c_heap!()
        end
    end
    println("\nAppended results to $out_csv")
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_re2000_all_channels()
end
