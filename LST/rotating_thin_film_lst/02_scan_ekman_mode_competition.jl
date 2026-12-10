#!/usr/bin/env julia
#=
02_scan_ekman_mode_competition.jl
=================================

Task 2, Experiment 1: Ekman-number homotopy on `baseflow_vonkarman_film(H)`
bridging finite-E rotating thin films (`H = 0.25 .. 1.5`) and thick von Karman
boundary layers (`H = 4 .. 20`).

Computes:
  1. `results/baseflow_ekman_homotopy.csv`: comparison of base-flow surface slip,
     wall shear, and Ekman suction across `vonkarman_film`, `ekman_film`, and
     `nusselt_parabolic`.
  2. `results/ekman_homotopy_scan.csv`: maximum temporal growth rates across
     H in [0.25, 15] at R = 300 for deformable free surface (gamma_s = 7200 and
     gamma_s = 500) vs flat stress-free lid control (`eta == 0`), mapping the
     Kapitza-to-crossflow (Type-I / Type-II) transition.
  3. `results/critical_R_vs_H.csv`: finite-depth critical Reynolds numbers
     Rc_II(H) (overall shear / Coriolis Type-II onset) and Rc_stat(H)
     (stationary Type-I crossflow vortex onset).
=#

include(joinpath(@__DIR__, "src", "RotatingFilmLST.jl"))
using .RotatingFilmLST
using LinearAlgebra, Printf

const OUT_DIR = joinpath(@__DIR__, "results")
mkpath(OUT_DIR)

# ---------------------------------------------------------------------------
# Helper: coordinate refinement of max_{alpha, beta} omega_i
# ---------------------------------------------------------------------------
function eval_max_growth(bf::FilmBaseFlow; R::Real, alpha::Real, beta::Real,
                         gamma_s::Real, flat_lid::Bool, N1::Int, N2::Int,
                         kind_filter::Union{Nothing,Symbol}=nothing)
    ms = solve_temporal_clean(bf; R=R, alpha=alpha, beta=beta, gamma_s=gamma_s,
                              flat_lid=flat_lid, N1=N1, N2=N2, tol_match=2e-4,
                              max_abs_omega=1e3)
    if kind_filter !== nothing
        ms = filter(m -> m.kind == kind_filter, ms)
    end
    isempty(ms) && return (wi=-Inf, wr=0.0, kind=:none, rw_top=0.0, eta_ratio=0.0, z_peak_xi=0.0)
    m = ms[1]
    return (wi=imag(m.omega), wr=real(m.omega), kind=m.kind,
            rw_top=m.rw_top, eta_ratio=m.eta_ratio, z_peak_xi=m.z_peak_xi)
end

function maximize_growth_2d(bf::FilmBaseFlow; R::Real, gamma_s::Real, flat_lid::Bool,
                            alphas::Vector{Float64}, betas::Vector{Float64},
                            N1::Int, N2::Int, kind_filter::Union{Nothing,Symbol}=nothing,
                            refine::Bool=true)
    best_wi = -Inf
    best_res = (wi=-Inf, wr=0.0, alpha=alphas[1], beta=betas[1],
                kind=:none, rw_top=0.0, eta_ratio=0.0, z_peak_xi=0.0)
    # Coarse 2D grid
    for b in betas, a in alphas
        ev = eval_max_growth(bf; R=R, alpha=a, beta=b, gamma_s=gamma_s,
                             flat_lid=flat_lid, N1=N1, N2=N2, kind_filter=kind_filter)
        if ev.wi > best_wi
            best_wi = ev.wi
            best_res = (wi=ev.wi, wr=ev.wr, alpha=a, beta=b,
                        kind=ev.kind, rw_top=ev.rw_top, eta_ratio=ev.eta_ratio,
                        z_peak_xi=ev.z_peak_xi)
        end
    end
    (!refine || !isfinite(best_wi)) && return best_res

    # Local 2-level bounded pattern-search refinement
    a0, b0 = best_res.alpha, best_res.beta
    da = length(alphas) > 1 ? 0.5 * (maximum(alphas) - minimum(alphas)) / (length(alphas) - 1) : 0.04
    db = length(betas) > 1 ? 0.5 * (maximum(betas) - minimum(betas)) / (length(betas) - 1) : 0.02
    for level in 1:2
        for _step in 1:8
            improved = false
            for (sa, sb) in ((da, 0.0), (-da, 0.0), (0.0, db), (0.0, -db))
                at = clamp(a0 + sa, 0.015, 1.2)
                bt = clamp(b0 + sb, -0.30, 0.30)
                (at == a0 && bt == b0) && continue
                ev = eval_max_growth(bf; R=R, alpha=at, beta=bt, gamma_s=gamma_s,
                                     flat_lid=flat_lid, N1=N1, N2=N2, kind_filter=kind_filter)
                if ev.wi > best_wi + 1e-6
                    best_wi = ev.wi
                    a0, b0 = at, bt
                    best_res = (wi=ev.wi, wr=ev.wr, alpha=at, beta=bt,
                                kind=ev.kind, rw_top=ev.rw_top, eta_ratio=ev.eta_ratio,
                                z_peak_xi=ev.z_peak_xi)
                    improved = true
                end
            end
            !improved && break
        end
        da *= 0.4
        db *= 0.4
    end
    return best_res
end

if !("--only-crit" in ARGS)
# ---------------------------------------------------------------------------
# 1. Base-flow Ekman homotopy table
# ---------------------------------------------------------------------------
println("=== 1. Generating Base-Flow Ekman Homotopy Table ===")
t0 = time()
Hs_bf = [0.2, 0.3, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 10.0, 15.0, 25.0]
open(joinpath(OUT_DIR, "baseflow_ekman_homotopy.csv"), "w") do io
    println(io, "H,E,F_surf_vk,G_rot_surf_vk,W_surf_vk,dF_wall_vk,dG_wall_vk,F_surf_ek,G_rot_surf_ek,dF_wall_ek,dG_wall_ek,F_surf_nu")
    for H in Hs_bf
        vk = baseflow_vonkarman_film(H; N=120)
        ek = baseflow_ekman_film(H; N=120)
        nu = baseflow_nusselt_parabolic(H; N=120)
        println(io, join([H, 1/H^2,
                          vk.F[end], vk.G_rot[end], vk.W[end], vk.dF[1], vk.dG[1],
                          ek.F[end], ek.G_rot[end], ek.dF[1], ek.dG[1],
                          nu.F[end]], ","))
    end
end
@printf("Saved baseflow_ekman_homotopy.csv in %.2fs\n", time() - t0)

# ---------------------------------------------------------------------------
# 2. Mode competition across H at R = 300.0
# ---------------------------------------------------------------------------
println("\n=== 2. Mode Competition Across H (Deformable Film vs Flat Lid at R=300) ===")
t1 = time()
R_scan = 300.0
Hs_scan = [0.25, 0.4, 0.6, 0.8, 1.0, 1.3, 1.6, 2.0, 2.5, 3.0, 4.0, 6.0, 10.0, 15.0]
alphas_c = [0.04, 0.10, 0.18, 0.28, 0.38, 0.50, 0.65]
betas_c = [-0.15, -0.10, -0.05, 0.0, 0.05, 0.10, 0.15]

# Precompute flat_lid maximum shear mode once per H
flat_lid_cache = Dict{Float64, NamedTuple}()
bfs_cache = Dict{Float64, FilmBaseFlow}()

for H in Hs_scan
    bf = baseflow_vonkarman_film(H; N=120)
    bfs_cache[H] = bf
    N1 = H >= 10.0 ? 44 : (H >= 5.0 ? 36 : 30)
    N2 = H >= 10.0 ? 56 : (H >= 5.0 ? 48 : 40)
    res_lid = maximize_growth_2d(bf; R=R_scan, gamma_s=0.0, flat_lid=true,
                                 alphas=alphas_c, betas=betas_c, N1=N1, N2=N2, refine=true)
    flat_lid_cache[H] = res_lid
    @printf("  [flat_lid] H=%5.2f (E=%6.3f): wi=%+.5f, wr=%+.4f at (a=%.3f, b=%.3f, psi=%+.1f deg)\n",
            H, 1/H^2, res_lid.wi, res_lid.wr, res_lid.alpha, res_lid.beta,
            atand(res_lid.beta, res_lid.alpha))
    flush(stdout)
end

open(joinpath(OUT_DIR, "ekman_homotopy_scan.csv"), "w") do io
    println(io, "H,E,R,gamma_s,wi_full,wr_full,alpha_full,beta_full,n_theta_full,psi_deg_full,kind_full,rw_top_full,eta_ratio_full,wi_surf_peak,wi_shear_peak,wi_flat_lid,wr_flat_lid,alpha_lid,beta_lid,psi_deg_lid")
    for gamma_s in (7200.0, 500.0)
        println("  --- Scanning deformable surface gamma_s = $(gamma_s) ---")
        flush(stdout)
        for H in Hs_scan
            bf = bfs_cache[H]
            N1 = H >= 10.0 ? 44 : (H >= 5.0 ? 36 : 30)
            N2 = H >= 10.0 ? 56 : (H >= 5.0 ? 48 : 40)

            # Evaluate full coarse grid once per (H, gamma_s) and track overall, surface, and shear peaks
            best_all = (wi=-Inf, wr=0.0, alpha=0.04, beta=0.0, kind=:none, rw_top=0.0, eta_ratio=0.0, z_peak_xi=0.0)
            best_surf = (wi=-Inf, alpha=alphas_c[1], beta=betas_c[1])
            best_shear = (wi=-Inf, alpha=alphas_c[1], beta=betas_c[1])

            for b in betas_c, a in alphas_c
                ms = solve_temporal_clean(bf; R=R_scan, alpha=a, beta=b, gamma_s=gamma_s,
                                          flat_lid=false, N1=N1, N2=N2, tol_match=2e-4, max_abs_omega=1e3)
                isempty(ms) && continue
                m0 = ms[1]
                if imag(m0.omega) > best_all.wi
                    best_all = (wi=imag(m0.omega), wr=real(m0.omega), alpha=a, beta=b,
                                kind=m0.kind, rw_top=m0.rw_top, eta_ratio=m0.eta_ratio, z_peak_xi=m0.z_peak_xi)
                end
                ms_s = filter(m -> m.kind == :surface, ms)
                if !isempty(ms_s) && imag(ms_s[1].omega) > best_surf.wi
                    best_surf = (wi=imag(ms_s[1].omega), alpha=a, beta=b)
                end
                ms_h = filter(m -> m.kind == :shear, ms)
                if !isempty(ms_h) && imag(ms_h[1].omega) > best_shear.wi
                    best_shear = (wi=imag(ms_h[1].omega), alpha=a, beta=b)
                end
            end

            # Refine dominant overall mode and separate surface/shear peaks locally
            a_ref = [clamp(best_all.alpha + d, 0.015, 1.2) for d in (-0.03, 0.0, 0.03)]
            b_ref = [clamp(best_all.beta + d, -0.25, 0.25) for d in (-0.02, 0.0, 0.02)]
            best_refined = maximize_growth_2d(bf; R=R_scan, gamma_s=gamma_s, flat_lid=false,
                                              alphas=a_ref, betas=b_ref, N1=N1, N2=N2, refine=true)

            surf_peak = isfinite(best_surf.wi) ? maximize_growth_2d(bf; R=R_scan, gamma_s=gamma_s, flat_lid=false,
                                              alphas=[clamp(best_surf.alpha + d, 0.015, 1.2) for d in (-0.03, 0.0, 0.03)],
                                              betas=[clamp(best_surf.beta + d, -0.25, 0.25) for d in (-0.02, 0.0, 0.02)],
                                              N1=N1, N2=N2, kind_filter=:surface, refine=false).wi : -Inf
            shear_peak = isfinite(best_shear.wi) ? maximize_growth_2d(bf; R=R_scan, gamma_s=gamma_s, flat_lid=false,
                                                alphas=[clamp(best_shear.alpha + d, 0.015, 1.2) for d in (-0.03, 0.0, 0.03)],
                                                betas=[clamp(best_shear.beta + d, -0.25, 0.25) for d in (-0.02, 0.0, 0.02)],
                                                N1=N1, N2=N2, kind_filter=:shear, refine=false).wi : -Inf

            lid = flat_lid_cache[H]
            psi_full = atand(best_refined.beta, best_refined.alpha)
            psi_lid = atand(lid.beta, lid.alpha)
            nt_full = best_refined.beta * R_scan

            @printf("  H=%5.2f: wi_full=%+.5f (%-7s, psi=%+5.1f deg, rw=%.2f, eta=%.3f) | surf=%+.4f | shear=%+.4f | lid=%+.4f\n",
                    H, best_refined.wi, String(best_refined.kind), psi_full,
                    best_refined.rw_top, best_refined.eta_ratio, surf_peak, shear_peak, lid.wi)
            flush(stdout)

            println(io, join([H, 1/H^2, R_scan, gamma_s,
                              best_refined.wi, best_refined.wr, best_refined.alpha, best_refined.beta,
                              nt_full, psi_full, String(best_refined.kind),
                              best_refined.rw_top, best_refined.eta_ratio,
                              surf_peak, shear_peak,
                              lid.wi, lid.wr, lid.alpha, lid.beta, psi_lid], ","))
        end
    end
end
@printf("Saved ekman_homotopy_scan.csv in %.2fs\n", time() - t1)
end # if !("--only-crit" in ARGS)

# ---------------------------------------------------------------------------
# 3. Critical Reynolds numbers Rc_II(H) & Rc_stat(H) vs film depth H
# ---------------------------------------------------------------------------
println("\n=== 3. Computing Critical Reynolds Numbers Rc_II(H) and Rc_stat(H) ===")
flush(stdout)
t2 = time()

# Helper: stationary spatial growth (-imag(alpha)) minimized over beta > 0 at omega=0
function min_alpha_i_stat(bf::FilmBaseFlow, R::Real, a_guess::ComplexF64, b_guess::Float64, N::Int)
    b_cur = clamp(b_guess, 0.015, 0.25)
    op0 = assemble_spatial_pencil(bf; R=R, omega=0.0, beta=b_cur, gamma_s=7200.0, flat_lid=true, N=N)
    a0, _ = refine_spatial_mode(op0, a_guess; tol=1e-10, maxit=15)
    best_ai = imag(a0); best_a = a0; best_b = b_cur
    db = 0.01
    for _ in 1:3
        for _step in 1:6
            improved = false
            for s in (-db, db)
                bt = clamp(best_b + s, 0.01, 0.30)
                bt == best_b && continue
                op = assemble_spatial_pencil(bf; R=R, omega=0.0, beta=bt, gamma_s=7200.0, flat_lid=true, N=N)
                at, _ = refine_spatial_mode(op, best_a; tol=1e-10, maxit=12)
                if imag(at) < best_ai - 1e-6 && real(at) > 0.12 && real(at) < 0.8
                    best_ai = imag(at)
                    best_a = at
                    best_b = bt
                    improved = true
                end
            end
            !improved && break
        end
        db *= 0.4
    end
    return (alpha_i=best_ai, alpha_r=real(best_a), beta=best_b, a=best_a)
end

function find_Rc_stat(bf::FilmBaseFlow, R_init::Float64, a_seed::ComplexF64, b_seed::Float64, N::Int)
    f(Rval, ag, bg) = min_alpha_i_stat(bf, Rval, ag, bg, N)
    # Start directly from R_init (known near-critical seed) and step gently to bracket
    R_cur = R_init
    r_cur = f(R_cur, a_seed, b_seed)
    a_cur, b_cur = r_cur.a, r_cur.beta

    local R_lo, R_hi
    if r_cur.alpha_i > 0
        # Stable at R_init -> march upward gently (1.12x steps to preserve branch)
        R_lo = R_cur
        R_hi = R_cur
        while r_cur.alpha_i > 0 && R_hi < 1800.0
            R_lo = R_hi
            R_hi = R_lo * 1.12
            r_cur = f(R_hi, a_cur, b_cur)
            a_cur, b_cur = r_cur.a, r_cur.beta
        end
        r_cur.alpha_i > 0 && return (Rc=NaN, alpha=NaN, beta=NaN, seed_a=a_seed, seed_b=b_seed)
    else
        # Unstable at R_init -> march downward gently
        R_hi = R_cur
        R_lo = R_cur
        while r_cur.alpha_i < 0 && R_lo > 40.0
            R_hi = R_lo
            R_lo = R_hi * 0.88
            r_cur = f(R_lo, a_cur, b_cur)
            a_cur, b_cur = r_cur.a, r_cur.beta
        end
        r_cur.alpha_i < 0 && return (Rc=NaN, alpha=NaN, beta=NaN, seed_a=a_seed, seed_b=b_seed)
    end

    for _ in 1:11
        Rm = 0.5 * (R_lo + R_hi)
        rm = f(Rm, a_cur, b_cur)
        a_cur, b_cur = rm.a, rm.beta
        if rm.alpha_i > 0
            R_lo = Rm
        else
            R_hi = Rm
        end
        (R_hi - R_lo) < 0.1 && break
    end
    Rc = 0.5 * (R_lo + R_hi)
    rf = f(Rc, a_cur, b_cur)
    return (Rc=Rc, alpha=rf.alpha_r, beta=rf.beta, seed_a=rf.a, seed_b=rf.beta)
end

function find_Rc_typeII(bf::FilmBaseFlow, R_init::Float64, a_seed::Float64, b_seed::Float64, N1::Int, N2::Int; flat_lid::Bool=true, gamma_s::Real=7200.0)
    function max_wi_at(Rval, ac, bc; fast::Bool=true)
        # Fast pattern search around (ac, bc) using single-grid N1 during bracketing/bisection
        best_a, best_b = clamp(ac, 0.05, 0.8), clamp(bc, -0.25, 0.20)
        ev0 = if fast
            tp = assemble_temporal_pencil(bf; R=Rval, alpha=best_a, beta=best_b, gamma_s=gamma_s, flat_lid=flat_lid, N=N1)
            ms = solve_temporal_raw(tp; max_abs_omega=3e2)
            isempty(ms) ? (wi=-Inf, wr=0.0) : (wi=imag(ms[1].omega), wr=real(ms[1].omega))
        else
            r = eval_max_growth(bf; R=Rval, alpha=best_a, beta=best_b, gamma_s=gamma_s, flat_lid=flat_lid, N1=N1, N2=N2)
            (wi=r.wi, wr=r.wr)
        end
        best_wi, best_wr = ev0.wi, ev0.wr
        da, db = 0.03, 0.015
        for _ in 1:2
            for _step in 1:4
                improved = false
                for (sa, sb) in ((da, 0.0), (-da, 0.0), (0.0, db), (0.0, -db))
                    at = clamp(best_a + sa, 0.04, 0.85)
                    bt = clamp(best_b + sb, -0.25, 0.20)
                    (at == best_a && bt == best_b) && continue
                    ev = if fast
                        tp = assemble_temporal_pencil(bf; R=Rval, alpha=at, beta=bt, gamma_s=gamma_s, flat_lid=flat_lid, N=N1)
                        ms = solve_temporal_raw(tp; max_abs_omega=3e2)
                        isempty(ms) ? (wi=-Inf, wr=0.0) : (wi=imag(ms[1].omega), wr=real(ms[1].omega))
                    else
                        r = eval_max_growth(bf; R=Rval, alpha=at, beta=bt, gamma_s=gamma_s, flat_lid=flat_lid, N1=N1, N2=N2)
                        (wi=r.wi, wr=r.wr)
                    end
                    if ev.wi > best_wi + 1e-6
                        best_wi, best_wr = ev.wi, ev.wr
                        best_a, best_b = at, bt
                        improved = true
                    end
                end
                !improved && break
            end
            da *= 0.45; db *= 0.45
        end
        return (wi=best_wi, wr=best_wr, alpha=best_a, beta=best_b)
    end

    R_cur = max(R_init, 65.0)
    r_cur = max_wi_at(R_cur, a_seed, b_seed; fast=true)
    ac, bc = r_cur.alpha, r_cur.beta
    local R_lo, R_hi
    if r_cur.wi < 0
        R_lo = R_cur
        R_hi = R_cur
        while r_cur.wi < 0 && R_hi < 3200.0
            R_lo = R_hi
            R_hi = R_lo * 1.25
            r_cur = max_wi_at(R_hi, ac, bc; fast=true)
            ac, bc = r_cur.alpha, r_cur.beta
        end
        r_cur.wi < 0 && return (Rc=NaN, alpha=NaN, beta=NaN, wr=NaN)
    else
        R_hi = R_cur
        R_lo = R_cur
        while r_cur.wi > 0 && R_lo > 20.0
            R_hi = R_lo
            R_lo = R_hi * 0.80
            r_cur = max_wi_at(R_lo, ac, bc; fast=true)
            ac, bc = r_cur.alpha, r_cur.beta
        end
        r_cur.wi > 0 && return (Rc=NaN, alpha=NaN, beta=NaN, wr=NaN)
    end
    for _ in 1:10
        Rm = 0.5 * (R_lo + R_hi)
        rm = max_wi_at(Rm, ac, bc; fast=true)
        ac, bc = rm.alpha, rm.beta
        if rm.wi < 0
            R_lo = Rm
        else
            R_hi = Rm
        end
        (R_hi - R_lo) < 0.25 && break
    end
    Rc = 0.5 * (R_lo + R_hi)
    # Final two-grid confirmation
    rf = max_wi_at(Rc, ac, bc; fast=false)
    return (Rc=Rc, alpha=rf.alpha, beta=rf.beta, wr=rf.wr)
end

let
    Hs_crit = [20.0, 12.0, 8.0, 6.0, 5.0, 4.0, 3.5, 3.0, 2.5, 2.0, 1.5]
    crit_rows = NamedTuple[]
    a_stat_seed = 0.38505 + 0.00035im
    b_stat_seed = 0.07759
    R_stat_seed = 285.5
    # Initialize Type-II seed cleanly at H = 20, R = 95
    bf20 = baseflow_vonkarman_film(20.0; N=120)
    init2 = maximize_growth_2d(bf20; R=95.0, gamma_s=0.0, flat_lid=true,
                               alphas=[0.20, 0.26, 0.32],
                               betas=[-0.12, -0.08, -0.04],
                               N1=38, N2=50, refine=true)
    a_ii_seed = init2.alpha
    b_ii_seed = init2.beta
    R_ii_seed = 65.0
    @printf("  Initial Type-II seed at H=20, R=95: wi=%+.4f at (a=%.3f, b=%+.3f)\n",
            init2.wi, a_ii_seed, b_ii_seed)
    flush(stdout)

    for H in Hs_crit
        bf = H == 20.0 ? bf20 : baseflow_vonkarman_film(H; N=120)
        N_stat = H >= 12.0 ? 64 : 48
        N1 = H >= 12.0 ? 40 : 32
        N2 = H >= 12.0 ? 52 : 42

        # Stationary Type-I threshold
        st = find_Rc_stat(bf, R_stat_seed, a_stat_seed, b_stat_seed, N_stat)
        if isfinite(st.Rc)
            R_stat_seed = st.Rc
            a_stat_seed = st.seed_a
            b_stat_seed = st.seed_b
        end
        # Also cross-check deformable free surface (gamma_s=7200) at st.Rc
        stat_deform_wi = isfinite(st.Rc) ? eval_max_growth(bf; R=st.Rc, alpha=st.alpha, beta=st.beta,
                                                           gamma_s=7200.0, flat_lid=false, N1=N1, N2=N2,
                                                           kind_filter=:shear).wi : NaN

        # Traveling Type-II (overall shear onset, flat_lid=true)
        t2 = find_Rc_typeII(bf, R_ii_seed, a_ii_seed, b_ii_seed, N1, N2; flat_lid=true)
        if isfinite(t2.Rc)
            R_ii_seed = t2.Rc
            a_ii_seed = t2.alpha
            b_ii_seed = t2.beta
        end

        # Deformable shear growth at t2.Rc for comparison (gamma_s=7200)
        ii_deform_wi = isfinite(t2.Rc) ? eval_max_growth(bf; R=t2.Rc, alpha=t2.alpha, beta=t2.beta,
                                                         gamma_s=7200.0, flat_lid=false, N1=N1, N2=N2,
                                                         kind_filter=:shear).wi : NaN

        @printf("  H=%5.1f (E=%6.4f): Rc_stat=%7.2f (a=%.3f, b=%.3f) | Rc_II_lid=%6.2f (a=%.3f, b=%+.3f, wr=%+.2f)\n",
                H, 1/H^2, st.Rc, st.alpha, st.beta, t2.Rc, t2.alpha, t2.beta, t2.wr)
        flush(stdout)
        push!(crit_rows, (H=H, E=1/H^2,
                          Rc_stat=st.Rc, alpha_stat=st.alpha, beta_stat=st.beta,
                          psi_stat_deg=isfinite(st.Rc) ? atand(st.beta, st.alpha) : NaN,
                          wi_deform_at_Rc_stat=stat_deform_wi,
                          Rc_II_lid=t2.Rc, alpha_II=t2.alpha, beta_II=t2.beta,
                          wr_II=t2.wr, psi_II_deg=isfinite(t2.Rc) ? atand(t2.beta, t2.alpha) : NaN,
                          wi_deform_at_Rc_II=ii_deform_wi))
    end

    sort!(crit_rows, by=r -> r.H)
    open(joinpath(OUT_DIR, "critical_R_vs_H.csv"), "w") do io
        println(io, "H,E,Rc_stat,alpha_stat,beta_stat,psi_stat_deg,wi_deform_at_Rc_stat,Rc_II_lid,alpha_II,beta_II,wr_II,psi_II_deg,wi_deform_at_Rc_II")
        for r in crit_rows
            println(io, join([r.H, r.E, r.Rc_stat, r.alpha_stat, r.beta_stat, r.psi_stat_deg,
                              r.wi_deform_at_Rc_stat, r.Rc_II_lid, r.alpha_II, r.beta_II, r.wr_II,
                              r.psi_II_deg, r.wi_deform_at_Rc_II], ","))
        end
    end
end
@printf("Saved critical_R_vs_H.csv in %.2fs\n", time() - t2)
