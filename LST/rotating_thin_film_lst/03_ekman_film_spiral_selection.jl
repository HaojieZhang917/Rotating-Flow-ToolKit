#!/usr/bin/env julia
#=
03_ekman_film_spiral_selection.jl
==================================

Task 2, Experiment 2: Full 3D Rotating Ekman Film Spiral Selection vs
Axisymmetric Reduction & Classical Shkadov/Nusselt Closures.

Compares across H in [0.2, 4.5] (E = 1/H^2 in [0.049, 25]) at gamma_s = 7200:
  - Model A: Exact 3D Ekman film (`baseflow_ekman_film`, full Coriolis)
  - Model B: Axisymmetric restriction (`n_theta = 0` only)
  - Model C1: Shkadov/Nusselt parabolic (`coriolis=false`)
  - Model C2: Perturbative O(H^4) Coriolis Nusselt (`include_quartic_coriolis=true, coriolis=true`)

Outputs:
  - results/ekman_film_spiral_scan.csv
  - results/ekman_film_2d_spectrum_H0p8.csv
=#

include(joinpath(@__DIR__, "src", "RotatingFilmLST.jl"))
using .RotatingFilmLST
using LinearAlgebra, Printf

const OUT_DIR = joinpath(@__DIR__, "results")
mkpath(OUT_DIR)

function eval_mode_fast(bf::FilmBaseFlow; R::Real, alpha::Real, n_theta::Real, gamma_s::Real,
                        coriolis::Bool, N::Int)
    tp = assemble_temporal_pencil(bf; R=R, alpha=alpha, n_theta=n_theta, gamma_s=gamma_s,
                                  coriolis=coriolis, N=N)
    ms = solve_temporal_raw(tp; max_abs_omega=3e2)
    isempty(ms) && return (wi=-Inf, wr=0.0, kind=:none, rw_top=0.0, eta_ratio=0.0)
    m = ms[1]
    cls = classify_eigenmode(tp.op, m.vector)
    return (wi=imag(m.omega), wr=real(m.omega), kind=cls.kind,
            rw_top=cls.rw_top, eta_ratio=cls.eta_ratio)
end

function eval_mode(bf::FilmBaseFlow; R::Real, alpha::Real, n_theta::Real, gamma_s::Real,
                   coriolis::Bool, N1::Int, N2::Int)
    ms = solve_temporal_clean(bf; R=R, alpha=alpha, n_theta=n_theta, gamma_s=gamma_s,
                              coriolis=coriolis, N1=N1, N2=N2, tol_match=2e-4, max_abs_omega=1e3)
    isempty(ms) && return (wi=-Inf, wr=0.0, kind=:none, rw_top=0.0, eta_ratio=0.0)
    m = ms[1]
    return (wi=imag(m.omega), wr=real(m.omega), kind=m.kind,
            rw_top=m.rw_top, eta_ratio=m.eta_ratio)
end

function maximize_film_3d(bf::FilmBaseFlow; R::Real, gamma_s::Real, coriolis::Bool,
                          n_thetas::Vector{Int}, alphas::Vector{Float64},
                          N1::Int, N2::Int)
    # Fast coarse screen at N1, then confirm top 3 candidates with two-grid (N1, N2)
    cands = NamedTuple[]
    for nt in n_thetas, a in alphas
        ev = eval_mode_fast(bf; R=R, alpha=a, n_theta=nt, gamma_s=gamma_s, coriolis=coriolis, N=N1)
        isfinite(ev.wi) && push!(cands, (wi=ev.wi, alpha=a, n_theta=nt))
    end
    isempty(cands) && return (wi=-Inf, wr=0.0, alpha=alphas[1], n_theta=0, kind=:none, rw_top=0.0, eta_ratio=0.0)
    sort!(cands, by=c -> -c.wi)

    best_wi = -Inf
    best = (wi=-Inf, wr=0.0, alpha=alphas[1], n_theta=0, kind=:none, rw_top=0.0, eta_ratio=0.0)
    for c in cands[1:min(3, length(cands))]
        ev = eval_mode(bf; R=R, alpha=c.alpha, n_theta=c.n_theta, gamma_s=gamma_s, coriolis=coriolis, N1=N1, N2=N2)
        if ev.wi > best_wi
            best_wi = ev.wi
            best = (wi=ev.wi, wr=ev.wr, alpha=c.alpha, n_theta=c.n_theta, kind=ev.kind,
                    rw_top=ev.rw_top, eta_ratio=ev.eta_ratio)
        end
    end
    !isfinite(best_wi) && return best

    # Refine integer n_theta (+/- 2, +/- 1) and continuous alpha with two-grid check
    nt0 = best.n_theta
    a0 = best.alpha
    for step_nt in (2, 1)
        for _ in 1:6
            improved = false
            for s in (-step_nt, step_nt)
                nt_try = nt0 + s
                abs(nt_try) > 60 && continue
                ev = eval_mode(bf; R=R, alpha=a0, n_theta=nt_try, gamma_s=gamma_s, coriolis=coriolis, N1=N1, N2=N2)
                if ev.wi > best_wi + 1e-6
                    best_wi = ev.wi; nt0 = nt_try
                    best = (wi=ev.wi, wr=ev.wr, alpha=a0, n_theta=nt_try, kind=ev.kind,
                            rw_top=ev.rw_top, eta_ratio=ev.eta_ratio)
                    improved = true
                end
            end
            !improved && break
        end
    end

    da = 0.08
    for _ in 1:3
        for _ in 1:6
            improved = false
            for s in (-da, da)
                a_try = clamp(a0 + s, 0.01, 1.5)
                a_try == a0 && continue
                ev = eval_mode(bf; R=R, alpha=a_try, n_theta=nt0, gamma_s=gamma_s, coriolis=coriolis, N1=N1, N2=N2)
                if ev.wi > best_wi + 1e-6
                    best_wi = ev.wi; a0 = a_try
                    best = (wi=ev.wi, wr=ev.wr, alpha=a_try, n_theta=nt0, kind=ev.kind,
                            rw_top=ev.rw_top, eta_ratio=ev.eta_ratio)
                    improved = true
                end
            end
            !improved && break
        end
        da *= 0.45
    end
    for s in (-1, 1)
        nt_try = nt0 + s
        ev = eval_mode(bf; R=R, alpha=a0, n_theta=nt_try, gamma_s=gamma_s, coriolis=coriolis, N1=N1, N2=N2)
        if ev.wi > best_wi + 1e-6
            best_wi = ev.wi; nt0 = nt_try
            best = (wi=ev.wi, wr=ev.wr, alpha=a0, n_theta=nt_try, kind=ev.kind,
                    rw_top=ev.rw_top, eta_ratio=ev.eta_ratio)
        end
    end
    return best
end

function maximize_film_axisym(bf::FilmBaseFlow; R::Real, gamma_s::Real, coriolis::Bool,
                              alphas::Vector{Float64}, N1::Int, N2::Int)
    return maximize_film_3d(bf; R=R, gamma_s=gamma_s, coriolis=coriolis,
                            n_thetas=[0], alphas=alphas, N1=N1, N2=N2)
end

println("=== 1. Rotating Ekman Film Spiral Selection vs Axisymmetric & Lubrication Models ===")
t0 = time()
gamma_s = 7200.0
Hs_main = [0.2, 0.35, 0.5, 0.65, 0.8, 1.0, 1.2, 1.5, 1.8, 2.2, 2.8, 3.5, 4.5]
n_thetas_grid = collect(-32:4:32)
alphas_grid = [0.03, 0.08, 0.16, 0.26, 0.40, 0.60, 0.82]

open(joinpath(OUT_DIR, "ekman_film_spiral_scan.csv"), "w") do io
    println(io, "R,gamma_s,H,E,wi_3d_ek,wr_rot_ek,wr_lab_ek,alpha_ek,n_theta_ek,beta_ek,psi_deg_ek,kind_ek,wi_axisym_ek,wr_axisym_ek,alpha_axisym,wi_nusselt_nocor,nt_nusselt_nocor,wi_nusselt_qcor,nt_nusselt_qcor")

    # Main R = 250 comparison across all models
    R_main = 250.0
    println("  --- Main R = $(R_main) ---")
    for H in Hs_main
        N1 = H >= 3.0 ? 32 : 26
        N2 = H >= 3.0 ? 44 : 36
        bf_ek = baseflow_ekman_film(H; N=60)
        bf_nu0 = baseflow_nusselt_parabolic(H; N=60, include_quartic_coriolis=false)
        bf_nu4 = baseflow_nusselt_parabolic(H; N=60, include_quartic_coriolis=true)

        m3d = maximize_film_3d(bf_ek; R=R_main, gamma_s=gamma_s, coriolis=true,
                               n_thetas=n_thetas_grid, alphas=alphas_grid, N1=N1, N2=N2)
        max_ax = maximize_film_axisym(bf_ek; R=R_main, gamma_s=gamma_s, coriolis=true,
                                      alphas=alphas_grid, N1=N1, N2=N2)
        mnu0 = maximize_film_3d(bf_nu0; R=R_main, gamma_s=gamma_s, coriolis=false,
                                n_thetas=n_thetas_grid, alphas=alphas_grid, N1=N1, N2=N2)
        mnu4 = maximize_film_3d(bf_nu4; R=R_main, gamma_s=gamma_s, coriolis=true,
                                n_thetas=n_thetas_grid, alphas=alphas_grid, N1=N1, N2=N2)

        beta_ek = m3d.n_theta / R_main
        psi_ek = atand(beta_ek, m3d.alpha)
        wr_lab_ek = m3d.wr + m3d.n_theta

        @printf("  H=%4.2f (E=%5.2f): 3D_Ek wi=%+.4f (nt=%+3d, a=%.3f, psi=%+5.1f deg, w_lab=%+.2f) | Ax wi=%+.4f | Nu0 wi=%+.4f | Nu4 wi=%+.4f\n",
                H, 1/H^2, m3d.wi, m3d.n_theta, m3d.alpha, psi_ek, wr_lab_ek, max_ax.wi, mnu0.wi, mnu4.wi)

        println(io, join([R_main, gamma_s, H, 1/H^2,
                          m3d.wi, m3d.wr, wr_lab_ek, m3d.alpha, m3d.n_theta, beta_ek, psi_ek, String(m3d.kind),
                          max_ax.wi, max_ax.wr, max_ax.alpha,
                          mnu0.wi, mnu0.n_theta, mnu4.wi, mnu4.n_theta], ","))
    end

    # Additional R = 150 and R = 350 for exact 3D Ekman vs Axisymmetric Ekman
    Hs_sub = [0.4, 0.65, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0, 4.5]
    for R_val in (150.0, 350.0)
        println("  --- Exact Ekman sensitivity R = $(R_val) ---")
        for H in Hs_sub
            N1 = H >= 3.0 ? 32 : 26
            N2 = H >= 3.0 ? 44 : 36
            bf_ek = baseflow_ekman_film(H; N=60)
            m3d = maximize_film_3d(bf_ek; R=R_val, gamma_s=gamma_s, coriolis=true,
                                   n_thetas=n_thetas_grid, alphas=alphas_grid, N1=N1, N2=N2)
            max_ax = maximize_film_axisym(bf_ek; R=R_val, gamma_s=gamma_s, coriolis=true,
                                          alphas=alphas_grid, N1=N1, N2=N2)
            beta_ek = m3d.n_theta / R_val
            psi_ek = atand(beta_ek, m3d.alpha)
            wr_lab_ek = m3d.wr + m3d.n_theta
            @printf("  R=%3.0f H=%4.2f: 3D_Ek wi=%+.4f (nt=%+3d, psi=%+5.1f deg) | Ax wi=%+.4f\n",
                    R_val, H, m3d.wi, m3d.n_theta, psi_ek, max_ax.wi)
            println(io, join([R_val, gamma_s, H, 1/H^2,
                              m3d.wi, m3d.wr, wr_lab_ek, m3d.alpha, m3d.n_theta, beta_ek, psi_ek, String(m3d.kind),
                              max_ax.wi, max_ax.wr, max_ax.alpha,
                              NaN, 0, NaN, 0], ","))
        end
    end
end

println("\n=== 2. Computing 2D Growth-Rate Spectrum Map at H = 0.8 (E = 1.5625), R = 250 ===")
let H = 0.8, R = 250.0
    bf_ek = baseflow_ekman_film(H; N=60)
    alphas_map = collect(range(0.02, 0.70; length=20))
    nts_map = collect(-30:2:30)
    open(joinpath(OUT_DIR, "ekman_film_2d_spectrum_H0p8.csv"), "w") do io
        println(io, "alpha,n_theta,beta,omega_i,omega_r_rot,omega_r_lab,kind")
        for nt in nts_map, a in alphas_map
            ev = eval_mode(bf_ek; R=R, alpha=a, n_theta=nt, gamma_s=gamma_s, coriolis=true, N1=26, N2=36)
            println(io, join([a, nt, nt / R, ev.wi, ev.wr, ev.wr + nt, String(ev.kind)], ","))
        end
    end
end
@printf("Completed 03_ekman_film_spiral_selection.jl in %.2fs\n", time() - t0)
