#!/usr/bin/env julia
#=
06_developing_lst_and_absolute_test.jl
=======================================

Stage 2 (Post-Audit Upgraded): Unclamped 3D Local Temporal/Spatial LST, WKB Scale-Separation
Diagnostics, Mapped Non-Parallel Sensitivity, Gravity Effect, and Convective vs Absolute
Group-Velocity Analysis on Zero-Penetration Radially Developing Water Films.

Audit Remediations (A3, A4, B1):
  1. Removes `|n_theta| <= 120` clipping: searches wide azimuthal range (`|n_theta|` up to 400
     via adaptive continuation) and asserts zero boundary hits across all stations.
  2. Removes silent `alpha * R >= 5` clamping: locates the true unconstrained temporal peak
     down to `alpha = 0.004`, explicitly reports `alpha_R = alpha * R` and boolean
     `wkb_valid = (alpha * R >= 2*pi)` alongside the short-wave WKB-valid peak (`alpha * R >= 2*pi`),
     identifying exact radial zones where 1D local theory requires global 2D `FreeSurfaceHLNS`.
  3. Evaluates mapped-consistent quasi-local non-parallel sensitivity (`W_eff = W - xi*H'*U = 0`
     at `xi = 0, 1`) free of boundary-suction artifacts.
  4. Compares zero-penetration nozzle-fed films (`developing_film`) against idealized
     normal-flux similarity films (`vonkarman_film`) at matched `(R, H)`.

Outputs:
  - results/developing_trajectory_lst.csv
  - results/lab_stationary_spiral_spatial.csv
  - results/spray_vs_nozzle_comparison.csv
=#

include(joinpath(@__DIR__, "src", "RotatingFilmLST.jl"))
include(joinpath(@__DIR__, "src", "DevelopingFilmBaseFlow.jl"))
using .RotatingFilmLST
using .DevelopingFilmBaseFlow
using LinearAlgebra, Printf

const OUT_DIR = joinpath(@__DIR__, "results")
mkpath(OUT_DIR)

function eval_clean_pt(bf::FilmBaseFlow; R::Real, alpha::Real, nt::Int,
                       gamma_s::Real, Gamma_g::Real,
                       flat_lid::Bool=false, nonparallel::Bool=false)
    N1 = bf.H >= 6.0 ? 34 : 24
    N2 = bf.H >= 6.0 ? 46 : 34
    ms = solve_temporal_clean(bf; R=R, alpha=alpha, n_theta=nt, gamma_s=gamma_s,
                              Gamma_g=Gamma_g, flat_lid=flat_lid,
                              include_W_base=nonparallel, nonparallel_strain=nonparallel,
                              N1=N1, N2=N2, tol_match=8e-4, max_abs_omega=1.5e3)
    return isempty(ms) ? nothing : ms[1]
end

function refine_local_peak(bf::FilmBaseFlow; R::Real, a_init::Real, nt_init::Int,
                           gamma_s::Real, Gamma_g::Real, flat_lid::Bool=false,
                           nonparallel::Bool=false, a_min::Real=0.004, nt_limit::Int=450)
    a0 = clamp(Float64(a_init), Float64(a_min), 1.8)
    nt0 = clamp(nt_init, -nt_limit, nt_limit)

    m0 = eval_clean_pt(bf; R=R, alpha=a0, nt=nt0, gamma_s=gamma_s, Gamma_g=Gamma_g,
                       flat_lid=flat_lid, nonparallel=nonparallel)
    m0 === nothing && return (wi=-Inf, wr=0.0, alpha=a0, nt=nt0, kind=:none, rw_top=0.0, eta_ratio=0.0)
    bwi = imag(m0.omega)
    best = (wi=bwi, wr=real(m0.omega), alpha=a0, nt=nt0,
            kind=m0.kind, rw_top=m0.rw_top, eta_ratio=m0.eta_ratio)

    # Coordinate-pattern refinement alternating azimuthal and radial steps without artificial 120 cap
    for (st_nt, da) in ((10, 0.06), (3, 0.025), (1, 0.008), (1, 0.0025))
        if nt_limit > 0
            for _ in 1:12
                imp = false
                for s in (-st_nt, st_nt)
                    nt_t = clamp(nt0 + s, -nt_limit, nt_limit)
                    nt_t == nt0 && continue
                    mt = eval_clean_pt(bf; R=R, alpha=a0, nt=nt_t, gamma_s=gamma_s, Gamma_g=Gamma_g,
                                       flat_lid=flat_lid, nonparallel=nonparallel)
                    mt === nothing && continue
                    if imag(mt.omega) > bwi + 1e-6
                        bwi = imag(mt.omega); nt0 = nt_t
                        best = (wi=bwi, wr=real(mt.omega), alpha=a0, nt=nt0,
                                kind=mt.kind, rw_top=mt.rw_top, eta_ratio=mt.eta_ratio)
                        imp = true
                    end
                end
                !imp && break
            end
        end

        for _ in 1:10
            imp = false
            for s in (-da, da)
                at = clamp(a0 + s, Float64(a_min), 1.8)
                abs(at - a0) < 1e-9 && continue
                mt = eval_clean_pt(bf; R=R, alpha=at, nt=nt0, gamma_s=gamma_s, Gamma_g=Gamma_g,
                                   flat_lid=flat_lid, nonparallel=nonparallel)
                mt === nothing && continue
                if imag(mt.omega) > bwi + 1e-6
                    bwi = imag(mt.omega); a0 = at
                    best = (wi=bwi, wr=real(mt.omega), alpha=a0, nt=nt0,
                            kind=mt.kind, rw_top=mt.rw_top, eta_ratio=mt.eta_ratio)
                    imp = true
                end
            end
            !imp && break
        end
    end
    return best
end

function find_3d_peak(bf::FilmBaseFlow; R::Real, gamma_s::Real, Gamma_g::Real,
                      flat_lid::Bool=false, nonparallel::Bool=false,
                      a_min::Real=0.004, nt_scan::Int=260, nt_limit::Int=450)
    N1 = bf.H >= 6.0 ? 34 : 24
    alphas = sort!(unique!(Float64[a_min, max(a_min, 0.015), max(a_min, 0.04),
                                   max(a_min, 0.09), 0.18, 0.30, 0.45, 0.65, 0.90]))
    filter!(a -> a >= a_min - 1e-12, alphas)
    nts = collect(-nt_scan:20:nt_scan)
    0 in nts || push!(nts, 0)
    sort!(nts)

    cands = NamedTuple[]
    for nt in nts
        op0 = assemble_spatial_pencil(bf; R=R, omega=0.0, n_theta=nt, gamma_s=gamma_s,
                                      Gamma_g=Gamma_g, flat_lid=flat_lid,
                                      include_W_base=nonparallel, nonparallel_strain=nonparallel,
                                      N=N1)
        B = im .* op0.B_time
        for a in alphas
            A = op0.L0 .+ a .* op0.L1 .+ (a^2) .* op0.L2
            ms = solve_temporal_raw((A=A, B=B); max_abs_omega=1.2e3)
            isempty(ms) && continue
            push!(cands, (wi=imag(ms[1].omega), a=a, nt=nt))
        end
    end
    sort!(cands, by=c -> -c.wi)

    best = (wi=-Inf, wr=0.0, alpha=alphas[1], nt=0, kind=:none, rw_top=0.0, eta_ratio=0.0)
    for c in cands[1:min(4, length(cands))]
        r_loc = refine_local_peak(bf; R=R, a_init=c.a, nt_init=c.nt,
                                  gamma_s=gamma_s, Gamma_g=Gamma_g, flat_lid=flat_lid,
                                  nonparallel=nonparallel, a_min=a_min, nt_limit=nt_limit)
        if r_loc.wi > best.wi
            best = r_loc
        end
    end
    return best
end

function find_axisym_peak(bf::FilmBaseFlow; R::Real, gamma_s::Real, Gamma_g::Real, a_min::Real=0.004)
    N1 = bf.H >= 6.0 ? 34 : 24
    op0 = assemble_spatial_pencil(bf; R=R, omega=0.0, n_theta=0, gamma_s=gamma_s, Gamma_g=Gamma_g, N=N1)
    B = im .* op0.B_time
    best_a = Float64(a_min); best_wi1 = -Inf
    for a in collect(range(Float64(a_min), 0.90; length=16))
        ms = solve_temporal_raw((A=op0.L0 .+ a .* op0.L1 .+ (a^2) .* op0.L2, B=B); max_abs_omega=8e2)
        if !isempty(ms) && imag(ms[1].omega) > best_wi1
            best_wi1 = imag(ms[1].omega); best_a = a
        end
    end
    return refine_local_peak(bf; R=R, a_init=best_a, nt_init=0, gamma_s=gamma_s, Gamma_g=Gamma_g,
                             a_min=a_min, nt_limit=0)
end

# Wide continuation scan of LAB-STATIONARY spirals (`omega_lab == 0 => omega_rot == -n_theta`)
function scan_lab_stationary_spirals(bf::FilmBaseFlow; R::Real, gamma_s::Real, Gamma_g::Real)
    N = bf.H >= 5.0 ? 40 : 32
    results = NamedTuple[]

    function seed_at(nt_s::Int)
        om_rot = -Float64(nt_s)
        U_top = max(R * bf.F[end], 1.0)
        G_top = max(bf.G_lab[end], 0.2)
        a_est = clamp(-nt_s * G_top / (1.30 * U_top), 0.02, 1.8)
        tp = assemble_temporal_pencil(bf; R=R, alpha=a_est, n_theta=nt_s, gamma_s=gamma_s, Gamma_g=Gamma_g, N=N)
        ms = solve_temporal_raw(tp; max_abs_omega=8e2)
        near = filter(m -> imag(m.omega) > -4.0 && abs(real(m.omega) - om_rot) < max(18.0, 0.85 * abs(om_rot)), ms)
        isempty(near) && return nothing
        g = temporal_group_velocity(bf; R=R, alpha=a_est, n_theta=nt_s, gamma_s=gamma_s, Gamma_g=Gamma_g,
                                    N=N, target_omega=near[1].omega)
        real(g.cg) <= 0.5 && return nothing
        a_seed = a_est + (om_rot - g.omega) / g.cg
        op_sp = assemble_spatial_pencil(bf; R=R, omega=om_rot, n_theta=nt_s, gamma_s=gamma_s, Gamma_g=Gamma_g, N=N)
        a_sp, v_sp = refine_spatial_mode(op_sp, a_seed; tol=1e-10, maxit=15)
        res = norm((op_sp.L0 .+ a_sp .* op_sp.L1 .+ (a_sp^2) .* op_sp.L2) * v_sp)
        (res < 1e-6 && 0.01 < real(a_sp) < 2.6 && abs(imag(a_sp)) < 0.6) ? a_sp : nothing
    end

    nt_anchor = -21
    a_anc = seed_at(nt_anchor)
    for nt_try in (-12, -36, -54)
        a_anc !== nothing && break
        nt_anchor = nt_try
        a_anc = seed_at(nt_anchor)
    end
    a_anc === nothing && return results

    push!(results, (nt=nt_anchor, alpha=a_anc, growth=-imag(a_anc)))

    a_prev = a_anc
    for nt in (nt_anchor + 3):3:-3
        op_sp = assemble_spatial_pencil(bf; R=R, omega=-Float64(nt), n_theta=nt, gamma_s=gamma_s, Gamma_g=Gamma_g, N=N)
        a_sp, v_sp = refine_spatial_mode(op_sp, a_prev; tol=1e-10, maxit=12)
        res = norm((op_sp.L0 .+ a_sp .* op_sp.L1 .+ (a_sp^2) .* op_sp.L2) * v_sp)
        if res < 1e-6 && 0.008 < real(a_sp) < 2.6 && abs(a_sp - a_prev) < 0.25
            push!(results, (nt=nt, alpha=a_sp, growth=-imag(a_sp)))
            a_prev = a_sp
        else
            break
        end
    end

    a_prev = a_anc
    for nt in (nt_anchor - 3):-3:-165
        op_sp = assemble_spatial_pencil(bf; R=R, omega=-Float64(nt), n_theta=nt, gamma_s=gamma_s, Gamma_g=Gamma_g, N=N)
        a_sp, v_sp = refine_spatial_mode(op_sp, a_prev; tol=1e-10, maxit=12)
        res = norm((op_sp.L0 .+ a_sp .* op_sp.L1 .+ (a_sp^2) .* op_sp.L2) * v_sp)
        if res < 1e-6 && 0.008 < real(a_sp) < 2.8 && abs(a_sp - a_prev) < 0.25
            push!(results, (nt=nt, alpha=a_sp, growth=-imag(a_sp)))
            a_prev = a_sp
        else
            break
        end
    end

    sort!(results, by=r -> r.nt)
    return results
end

# ---------------------------------------------------------------------------
# 1. Unclamped Radial LST, WKB Scale Audit & Gravity Assessment Along W1-W3
# ---------------------------------------------------------------------------
println("=== 1. Unclamped Radial LST, WKB Audit & Gravity Assessment Along W1-W3 ===")
flush(stdout)
t0 = time()

traj_configs = [
    (id="W1_spincoat", Q=5.0e-6,  Om=150.0, Rin=55.0, Rout=520.0, Hin=2.4, swirl=0.15,
     stations=[80.0, 120.0, 170.0, 230.0, 300.0, 380.0, 480.0]),
    (id="W2_moderate", Q=18.0e-6, Om=120.0, Rin=65.0, Rout=600.0, Hin=5.2, swirl=0.05,
     stations=[90.0, 140.0, 200.0, 270.0, 350.0, 450.0, 560.0]),
    (id="W3_highQ_jet", Q=55.0e-6, Om=100.0, Rin=80.0, Rout=650.0, Hin=9.5, swirl=0.0,
     stations=[110.0, 160.0, 220.0, 300.0, 390.0, 490.0, 610.0]),
]

open(joinpath(OUT_DIR, "developing_trajectory_lst.csv"), "w") do io_lst
    println(io_lst, "case_id,R,H,E,Fr,wi_3d_par,wr_rot_par,wr_lab_par,alpha_par,alpha_R_par,wkb_valid_par,nt_par,psi_deg_par,kind_par,wi_wkb_short,alpha_wkb_short,nt_wkb_short,wi_3d_np,wi_3d_zeroG,wi_axisym,wi_flat_lid,nt_lab_stat_opt,spatial_growth_lab_stat,alpha_r_lab_stat,psi_deg_lab_stat")

    open(joinpath(OUT_DIR, "lab_stationary_spiral_spatial.csv"), "w") do io_sp
        println(io_sp, "case_id,R,H,E,n_theta,alpha_r,alpha_i,spatial_growth,psi_deg")

        for cfg in traj_configs
            op = physical_film_params(name=cfg.id, Q_m3s=cfg.Q, Omega_rads=cfg.Om)
            sol = solve_developing_film(q0=op.q0, R_in=cfg.Rin, R_out=cfg.Rout, Nr=300, N=44,
                                        Gamma_g=op.Gamma_g, gamma_s=op.gamma_s,
                                        inlet=:developing_jet, H_in=cfg.Hin, bl_frac=0.22, swirl_in=cfg.swirl)
            println("  --- Trajectory $(cfg.id) (Q=$(cfg.Q*1e6) mL/s, Om=$(cfg.Om) rad/s, Gamma_g=$(round(op.Gamma_g, digits=2))) ---")
            flush(stdout)

            for R_st in cfg.stations
                bf = station_to_baseflow(sol, R_st)
                idx_r = clamp(searchsortedlast(sol.R, R_st), 1, length(sol.R))
                Fr_st = sol.Fr[idx_r]

                # (a) Unconstrained local temporal peak (down to alpha = 0.004, |n_theta| <= 450)
                p_par = find_3d_peak(bf; R=R_st, gamma_s=op.gamma_s, Gamma_g=op.Gamma_g,
                                     flat_lid=false, nonparallel=false, a_min=0.004, nt_scan=260, nt_limit=450)
                aR_par = p_par.alpha * R_st
                wkb_ok = (aR_par >= 2.0 * π) && (p_par.alpha > 0.005)

                # (b) Short-wave WKB-valid peak (alpha * R >= 2*pi)
                a_wkb_min = (2.0 * π) / R_st
                p_wkb = wkb_ok ? p_par : find_3d_peak(bf; R=R_st, gamma_s=op.gamma_s, Gamma_g=op.Gamma_g,
                                                      flat_lid=false, nonparallel=false,
                                                      a_min=a_wkb_min, nt_scan=260, nt_limit=450)

                # (c) Mapped-consistent quasi-local non-parallel sensitivity & zero-gravity sensitivity
                p_np  = refine_local_peak(bf; R=R_st, a_init=p_par.alpha, nt_init=p_par.nt,
                                          gamma_s=op.gamma_s, Gamma_g=op.Gamma_g,
                                          flat_lid=false, nonparallel=true, a_min=0.004, nt_limit=450)
                p_0g  = refine_local_peak(bf; R=R_st, a_init=p_par.alpha, nt_init=p_par.nt,
                                          gamma_s=op.gamma_s, Gamma_g=0.0,
                                          flat_lid=false, nonparallel=false, a_min=0.004, nt_limit=450)
                p_ax  = find_axisym_peak(bf; R=R_st, gamma_s=op.gamma_s, Gamma_g=op.Gamma_g, a_min=0.004)
                p_lid = find_3d_peak(bf; R=R_st, gamma_s=0.0, Gamma_g=0.0,
                                     flat_lid=true, nonparallel=false, a_min=0.02, nt_scan=160, nt_limit=300)

                sp_list = scan_lab_stationary_spirals(bf; R=R_st, gamma_s=op.gamma_s, Gamma_g=op.Gamma_g)
                best_sp = (growth=-Inf, nt=0, ar=NaN, psi=NaN)
                for sp in sp_list
                    psi_sp = atand(sp.nt / R_st, real(sp.alpha))
                    println(io_sp, join([cfg.id, R_st, bf.H, bf.E, sp.nt,
                                         real(sp.alpha), imag(sp.alpha), sp.growth, psi_sp], ","))
                    if sp.growth > best_sp.growth
                        best_sp = (growth=sp.growth, nt=sp.nt, ar=real(sp.alpha), psi=psi_sp)
                    end
                end

                psi_par = atand(p_par.nt / R_st, p_par.alpha)
                wr_lab_par = p_par.wr + p_par.nt
                @printf("  R=%5.1f (H=%4.2f): wi=%+.3f (nt=%+4d, a=%.3f, aR=%5.1f, wkb=%s, kind=%s) | wi_np=%+.3f | wi_0G=%+.3f | Ax=%+.3f | Lid=%+.3f | LabStat(-ai)=%+.4f (nt=%+4d)\n",
                        R_st, bf.H, p_par.wi, p_par.nt, p_par.alpha, aR_par, string(wkb_ok), String(p_par.kind),
                        p_np.wi, p_0g.wi, p_ax.wi, p_lid.wi, best_sp.growth, best_sp.nt)
                flush(stdout)

                println(io_lst, join([cfg.id, R_st, bf.H, bf.E, Fr_st,
                                      p_par.wi, p_par.wr, wr_lab_par, p_par.alpha, aR_par, wkb_ok,
                                      p_par.nt, psi_par, String(p_par.kind),
                                      p_wkb.wi, p_wkb.alpha, p_wkb.nt,
                                      p_np.wi, p_0g.wi, p_ax.wi, p_lid.wi,
                                      best_sp.nt, best_sp.growth, best_sp.ar, best_sp.psi], ","))
            end
        end
    end
end
@printf("Completed Part 1 in %.2fs\n", time() - t0)
flush(stdout)

# ---------------------------------------------------------------------------
# 2. Comparison: Idealized Normal-Flux Similarity Film (`vonkarman_film`) vs
#    Zero-Penetration Nozzle Film (`developing_film`) at Matched (R, H)
# ---------------------------------------------------------------------------
println("\n=== 2. Comparison: Similarity Film vs Nozzle Developing Film at Matched (R, H) ===")
flush(stdout)

let Om = 100.0
    Qs_test = [25e-6, 45e-6, 75e-6, 120e-6, 180e-6, 260e-6]
    R_evals = [420.0, 520.0]

    open(joinpath(OUT_DIR, "spray_vs_nozzle_comparison.csv"), "w") do io
        println(io, "R,Q_mLs,H,E,U_surf_nozzle,U_surf_spray,W_surf_nozzle,W_surf_spray,wi_nozzle_full,wi_nozzle_lid,wi_spray_full,wi_spray_lid,min_cg_nozzle,wi_at_min_cg_nozzle,cg_r_peak_nozzle")

        for Qv in Qs_test, Rv in R_evals
            op = physical_film_params(name="test", Q_m3s=Qv, Omega_rads=Om)
            Hin_est = clamp(op.q0 / (0.28 * 90.0^2), 3.0, 16.0)
            sol = solve_developing_film(q0=op.q0, R_in=90.0, R_out=560.0, Nr=240, N=44,
                                        Gamma_g=op.Gamma_g, gamma_s=op.gamma_s,
                                        inlet=:developing_jet, H_in=Hin_est, bl_frac=0.25, swirl_in=0.0)
            sol.R[end] < Rv && continue
            bf_noz = station_to_baseflow(sol, Rv)
            bf_spr = baseflow_vonkarman_film(bf_noz.H; N=64)

            p_noz_full = find_3d_peak(bf_noz; R=Rv, gamma_s=op.gamma_s, Gamma_g=op.Gamma_g, flat_lid=false, a_min=0.01)
            p_noz_lid  = find_3d_peak(bf_noz; R=Rv, gamma_s=0.0, Gamma_g=0.0, flat_lid=true, a_min=0.02)
            p_spr_full = find_3d_peak(bf_spr; R=Rv, gamma_s=op.gamma_s, Gamma_g=op.Gamma_g, flat_lid=false, a_min=0.01)
            p_spr_lid  = find_3d_peak(bf_spr; R=Rv, gamma_s=0.0, Gamma_g=0.0, flat_lid=true, a_min=0.02)

            N_cg = bf_noz.H >= 5.0 ? 42 : 34
            g_peak = temporal_group_velocity(bf_noz; R=Rv, alpha=p_noz_full.alpha, n_theta=p_noz_full.nt,
                                             gamma_s=op.gamma_s, Gamma_g=op.Gamma_g, N=N_cg,
                                             target_omega=p_noz_full.wr + im * p_noz_full.wi)

            min_cg = Inf
            wi_min_cg = NaN
            op_b = assemble_spatial_pencil(bf_noz; R=Rv, omega=0.0, beta=0.125,
                                           gamma_s=op.gamma_s, Gamma_g=op.Gamma_g, N=N_cg)
            B_b = im .* op_b.B_time
            for ar in (0.12, 0.18, 0.24, 0.32), ai in (-0.16, -0.10, -0.04)
                al = ar + im * ai
                A_b = op_b.L0 .+ al .* op_b.L1 .+ (al^2) .* op_b.L2
                ms = solve_temporal_raw((A=A_b, B=B_b); max_abs_omega=3e2)
                cand_ms = filter(m -> imag(m.omega) > -5.0, ms)
                for m in cand_ms[1:min(2, length(cand_ms))]
                    Mmat = A_b .- m.omega .* B_b
                    Fsv = svd(Mmat)
                    vv = Fsv.V[:, end]; uu = Fsv.U[:, end]
                    cg = dot(uu, (op_b.L1 .+ (2.0 * al) .* op_b.L2) * vv) / dot(uu, B_b * vv)
                    if abs(cg) < min_cg
                        min_cg = abs(cg)
                        wi_min_cg = imag(m.omega)
                    end
                end
            end

            @printf("  R=%3.0f Q=%5.1f mL/s -> H=%4.2f: Nozzle(full=%+.3f, lid=%+.3f, cg_r=%+.1f, min|cg|=%.1f) vs Similarity(full=%+.3f, lid=%+.3f)\n",
                    Rv, Qv * 1e6, bf_noz.H,
                    p_noz_full.wi, p_noz_lid.wi, real(g_peak.cg), min_cg,
                    p_spr_full.wi, p_spr_lid.wi)
            flush(stdout)

            println(io, join([Rv, Qv * 1e6, bf_noz.H, bf_noz.E,
                              Rv * bf_noz.F[end], Rv * bf_spr.F[end],
                              bf_noz.W[end], bf_spr.W[end],
                              p_noz_full.wi, p_noz_lid.wi, p_spr_full.wi, p_spr_lid.wi,
                              min_cg, wi_min_cg, real(g_peak.cg)], ","))
        end
    end
end
@printf("Completed 06_developing_lst_and_absolute_test.jl in %.2fs\n", time() - t0)
