#!/usr/bin/env julia
#=
04_spatiotemporal_absolute_check.jl
====================================

Task 2, Experiment 3: Spatiotemporal Briggs-Bers Saddle-Point & Absolute
Instability Analysis across Finite-Ekman Films.

Computes:
  1. `results/absolute_instability_scan.csv`: tracks Lingwood's complex saddle
     point `d(omega)/d(alpha) = 0` and critical absolute instability Reynolds
     number `R_A(H)` from H = 20 (classical von Karman limit R_A ~ 507) down to
     finite film depth, comparing `flat_lid = true` vs deformable free surface
     (`gamma_s = 7200`).
  2. `results/pinch_contours.csv`: explicit Briggs-Bers spatial branch
     trajectories `alpha^+(omega_0 + i*eta)` and `alpha^-(omega_0 + i*eta)` at
     H = 20 and finite H = 6.5 confirming genuine opposite-half-plane pinching.
  3. `results/ekman_film_convective_check.csv`: group velocities `cg = d(omega)/d(alpha)`
     and convective propagation check for finite-E rotating Ekman film spirals.
=#

include(joinpath(@__DIR__, "src", "RotatingFilmLST.jl"))
using .RotatingFilmLST
using LinearAlgebra, Printf

const OUT_DIR = joinpath(@__DIR__, "results")
mkpath(OUT_DIR)

# ---------------------------------------------------------------------------
# Complex Newton saddle-point solver: d(omega)/d(alpha) = 0
# ---------------------------------------------------------------------------
function find_saddle_point(bf::FilmBaseFlow; R::Real, beta::Real,
                           alpha_init::ComplexF64, omega_init::ComplexF64,
                           gamma_s::Real=7200.0, flat_lid::Bool=true,
                           yih_curvature::Bool=true,
                           N::Int=52, tol::Real=1e-8, maxit::Int=14)
    a = alpha_init
    om = omega_init
    da_fd = 2e-4
    g = temporal_group_velocity(bf; R=R, alpha=a, beta=beta, gamma_s=gamma_s,
                                flat_lid=flat_lid, yih_curvature=yih_curvature, N=N, target_omega=om)
    om = g.omega
    for it in 1:maxit
        abs(g.cg) < tol && return (converged=true, alpha=a, omega=om, cg=g.cg)
        gp = temporal_group_velocity(bf; R=R, alpha=a + da_fd, beta=beta, gamma_s=gamma_s,
                                     flat_lid=flat_lid, yih_curvature=yih_curvature, N=N, target_omega=om + g.cg * da_fd)
        dcg_da = (gp.cg - g.cg) / da_fd
        abs(dcg_da) < 1e-10 && break
        step = -g.cg / dcg_da
        if abs(step) > 0.035
            step *= 0.035 / abs(step)
        end
        # Backtracking line search on |cg|
        accepted = false
        for ls in 0:4
            tr_step = step * (0.5^ls)
            a_try = a + tr_step
            om_pred = om + g.cg * tr_step
            g_try = temporal_group_velocity(bf; R=R, alpha=a_try, beta=beta, gamma_s=gamma_s,
                                            flat_lid=flat_lid, yih_curvature=yih_curvature, N=N, target_omega=om_pred)
            if abs(g_try.cg) < 1.15 * abs(g.cg)
                a = a_try
                om = g_try.omega
                g = g_try
                accepted = true
                break
            end
        end
        !accepted && break
    end
    return (converged=(abs(g.cg) < 1e-4), alpha=a, omega=om, cg=g.cg)
end

function maximize_saddle_beta(bf::FilmBaseFlow; R::Real, beta_init::Float64,
                              alpha_init::ComplexF64, omega_init::ComplexF64,
                              gamma_s::Real=7200.0, flat_lid::Bool=true,
                              yih_curvature::Bool=true, N::Int=52)
    b0 = beta_init
    a0 = alpha_init
    om0 = omega_init
    db = 0.008
    for _ in 1:2
        s_m = find_saddle_point(bf; R=R, beta=b0 - db, alpha_init=a0, omega_init=om0,
                                gamma_s=gamma_s, flat_lid=flat_lid, yih_curvature=yih_curvature, N=N)
        s_0 = find_saddle_point(bf; R=R, beta=b0, alpha_init=a0, omega_init=om0,
                                gamma_s=gamma_s, flat_lid=flat_lid, yih_curvature=yih_curvature, N=N)
        s_p = find_saddle_point(bf; R=R, beta=b0 + db, alpha_init=s_0.alpha, omega_init=s_0.omega,
                                gamma_s=gamma_s, flat_lid=flat_lid, yih_curvature=yih_curvature, N=N)
        (!s_m.converged || !s_0.converged || !s_p.converged) && return (ok=false, beta=b0, alpha=a0, omega=om0)

        ym, y0, yp = imag(s_m.omega), imag(s_0.omega), imag(s_p.omega)
        denom = ym - 2.0 * y0 + yp
        if denom < -1e-10
            b_opt = b0 + clamp(0.5 * db * (ym - yp) / denom, -1.5 * db, 1.5 * db)
            s_opt = find_saddle_point(bf; R=R, beta=b_opt, alpha_init=s_0.alpha, omega_init=s_0.omega,
                                      gamma_s=gamma_s, flat_lid=flat_lid, yih_curvature=yih_curvature, N=N)
            if s_opt.converged && imag(s_opt.omega) >= max(ym, y0, yp) - 1e-6
                b0 = b_opt; a0 = s_opt.alpha; om0 = s_opt.omega
            else
                idx = argmax([ym, y0, yp])
                sel = (s_m, s_0, s_p)[idx]
                b0 = (b0 - db, b0, b0 + db)[idx]; a0 = sel.alpha; om0 = sel.omega
            end
        else
            idx = argmax([ym, y0, yp])
            sel = (s_m, s_0, s_p)[idx]
            b0 = (b0 - db, b0, b0 + db)[idx]; a0 = sel.alpha; om0 = sel.omega
        end
        db *= 0.45
    end
    return (ok=true, beta=b0, alpha=a0, omega=om0)
end

function find_RA_at_H(bf::FilmBaseFlow; R_init::Float64, beta_init::Float64,
                      alpha_init::ComplexF64, omega_init::ComplexF64,
                      gamma_s::Real=7200.0, flat_lid::Bool=true,
                      yih_curvature::Bool=true, N::Int=52)
    R0 = R_init
    r0 = maximize_saddle_beta(bf; R=R0, beta_init=beta_init, alpha_init=alpha_init,
                              omega_init=omega_init, gamma_s=gamma_s, flat_lid=flat_lid,
                              yih_curvature=yih_curvature, N=N)
    !r0.ok && return (ok=false, R=NaN, beta=NaN, alpha=NaN + 0im, omega=NaN + 0im)

    R1 = R0 * (imag(r0.omega) < 0 ? 1.03 : 0.97)
    r1 = maximize_saddle_beta(bf; R=R1, beta_init=r0.beta, alpha_init=r0.alpha,
                              omega_init=r0.omega, gamma_s=gamma_s, flat_lid=flat_lid,
                              yih_curvature=yih_curvature, N=N)
    !r1.ok && return (ok=false, R=NaN, beta=NaN, alpha=NaN + 0im, omega=NaN + 0im)

    y0, y1 = imag(r0.omega), imag(r1.omega)
    cur = r1
    R_cur = R1
    for _ in 1:10
        abs(y1) < 2e-4 && break
        dy = y1 - y0
        abs(dy) < 1e-12 && break
        dR = clamp(-y1 * (R1 - R0) / dy, -70.0, 90.0)
        R_next = clamp(R1 + dR, 90.0, 1800.0)
        rn = maximize_saddle_beta(bf; R=R_next, beta_init=cur.beta, alpha_init=cur.alpha,
                                  omega_init=cur.omega, gamma_s=gamma_s, flat_lid=flat_lid,
                                  yih_curvature=yih_curvature, N=N)
        !rn.ok && break
        R0, y0 = R1, y1
        R1, y1 = R_next, imag(rn.omega)
        cur = rn
        R_cur = R_next
    end
    return (ok=(abs(imag(cur.omega)) < 5e-3), R=R_cur, beta=cur.beta, alpha=cur.alpha, omega=cur.omega)
end

function verify_briggs_bers_pinch(bf::FilmBaseFlow, pt; gamma_s::Real=7200.0, flat_lid::Bool=false,
                                  yih_curvature::Bool=true, N::Int=46)
    etas = [0.02, 0.08, 0.25, 0.75, 2.0, 4.5, 8.0]
    op_split = assemble_spatial_pencil(bf; R=pt.R, omega=pt.omega + im * etas[1], beta=pt.beta,
                                       gamma_s=gamma_s, flat_lid=flat_lid, yih_curvature=yih_curvature, N=N)
    sp = solve_spatial_spectrum(op_split; shift=pt.alpha, maxabs=3.0)
    length(sp) < 2 && return (is_pinch=false, ai_plus_top=NaN, ai_minus_top=NaN)
    a1, a2 = sp[1].alpha, sp[2].alpha
    ap, am = imag(a1) >= imag(a2) ? (a1, a2) : (a2, a1)
    for eta in etas[2:end]
        op_e = assemble_spatial_pencil(bf; R=pt.R, omega=pt.omega + im * eta, beta=pt.beta,
                                       gamma_s=gamma_s, flat_lid=flat_lid, yih_curvature=yih_curvature, N=N)
        ap, _ = refine_spatial_mode(op_e, ap; tol=1e-10, maxit=15)
        am, _ = refine_spatial_mode(op_e, am; tol=1e-10, maxit=15)
    end
    return (is_pinch=(imag(ap) > 0.01 && imag(am) < -0.01), ai_plus_top=imag(ap), ai_minus_top=imag(am))
end

# ---------------------------------------------------------------------------
# 1. Track R_A(H) across finite film thickness
# ---------------------------------------------------------------------------
println("=== 1. Tracking Absolute Instability Critical R_A(H) Across Film Depth ===")
flush(stdout)
t0 = time()

let
    Hs_abs = [20.0, 15.0, 12.0, 10.0, 8.0, 7.2, 6.5, 5.8, 5.2, 4.6, 4.0]
    lid_seed = (ok=true, R=509.0, beta=0.126, alpha=0.215 - 0.121im, omega=-15.81 + 0.0im)
    def_seed = (ok=true, R=509.0, beta=0.126, alpha=0.215 - 0.121im, omega=-15.81 + 0.0im)
    nyh_seed = (ok=true, R=509.0, beta=0.126, alpha=0.215 - 0.121im, omega=-15.81 + 0.0im)

    abs_rows = NamedTuple[]
    pinch_targets = Dict{Float64, NamedTuple}()

    for H in Hs_abs
        bf = baseflow_vonkarman_film(H; N=120)
        N_use = H >= 12.0 ? 54 : 46

        res_lid = if lid_seed.ok
            rl = find_RA_at_H(bf; R_init=lid_seed.R, beta_init=lid_seed.beta,
                              alpha_init=lid_seed.alpha, omega_init=lid_seed.omega,
                              flat_lid=true, N=N_use)
            rl.ok && (lid_seed = rl)
            rl.ok || (lid_seed = (ok=false, R=NaN, beta=NaN, alpha=NaN+0im, omega=NaN+0im))
            rl
        else
            (ok=false, R=NaN, beta=NaN, alpha=NaN+0im, omega=NaN+0im)
        end

        res_def = if def_seed.ok
            rd = find_RA_at_H(bf; R_init=def_seed.R, beta_init=def_seed.beta,
                              alpha_init=def_seed.alpha, omega_init=def_seed.omega,
                              gamma_s=7200.0, flat_lid=false, yih_curvature=true, N=N_use)
            if rd.ok
                pchk = verify_briggs_bers_pinch(bf, rd; gamma_s=7200.0, flat_lid=false, yih_curvature=true, N=N_use)
                if pchk.is_pinch
                    def_seed = rd
                    (ok=true, R=rd.R, beta=rd.beta, alpha=rd.alpha, omega=rd.omega, is_pinch=true)
                else
                    def_seed = (ok=false, R=NaN, beta=NaN, alpha=NaN+0im, omega=NaN+0im)
                    (ok=false, R=rd.R, beta=rd.beta, alpha=rd.alpha, omega=rd.omega, is_pinch=false)
                end
            else
                def_seed = (ok=false, R=NaN, beta=NaN, alpha=NaN+0im, omega=NaN+0im)
                (ok=false, R=NaN, beta=NaN, alpha=NaN+0im, omega=NaN+0im, is_pinch=false)
            end
        else
            (ok=false, R=NaN, beta=NaN, alpha=NaN+0im, omega=NaN+0im, is_pinch=false)
        end

        res_nyh = if nyh_seed.ok
            rn = find_RA_at_H(bf; R_init=nyh_seed.R, beta_init=nyh_seed.beta,
                              alpha_init=nyh_seed.alpha, omega_init=nyh_seed.omega,
                              gamma_s=7200.0, flat_lid=false, yih_curvature=false, N=N_use)
            if rn.ok
                pchk_n = verify_briggs_bers_pinch(bf, rn; gamma_s=7200.0, flat_lid=false, yih_curvature=false, N=N_use)
                if pchk_n.is_pinch
                    nyh_seed = rn
                else
                    nyh_seed = (ok=false, R=NaN, beta=NaN, alpha=NaN+0im, omega=NaN+0im)
                    rn = (ok=false, R=NaN, beta=NaN, alpha=NaN+0im, omega=NaN+0im)
                end
            else
                nyh_seed = (ok=false, R=NaN, beta=NaN, alpha=NaN+0im, omega=NaN+0im)
            end
            rn
        else
            (ok=false, R=NaN, beta=NaN, alpha=NaN+0im, omega=NaN+0im)
        end

        (!res_lid.ok && !res_def.ok && !res_nyh.ok) && break

        @printf("  H=%5.1f (E=%6.4f): RA_lid=%7.2f | RA_def(pinch)=%7.2f | RA_noYih=%7.2f\n",
                H, 1/H^2,
                res_lid.ok ? res_lid.R : NaN,
                res_def.ok ? res_def.R : NaN,
                res_nyh.ok ? res_nyh.R : NaN)
        flush(stdout)

        push!(abs_rows, (H=H, E=1/H^2,
                         RA_lid=(res_lid.ok ? res_lid.R : NaN),
                         beta_lid=(res_lid.ok ? res_lid.beta : NaN),
                         ar_lid=(res_lid.ok ? real(res_lid.alpha) : NaN),
                         ai_lid=(res_lid.ok ? imag(res_lid.alpha) : NaN),
                         wr_lid=(res_lid.ok ? real(res_lid.omega) : NaN),
                         RA_def=(res_def.ok ? res_def.R : NaN),
                         beta_def=(res_def.ok ? res_def.beta : NaN),
                         ar_def=(res_def.ok ? real(res_def.alpha) : NaN),
                         ai_def=(res_def.ok ? imag(res_def.alpha) : NaN),
                         wr_def=(res_def.ok ? real(res_def.omega) : NaN),
                         RA_noYih=(res_nyh.ok ? res_nyh.R : NaN)))
        if H in (20.0, 8.0, 6.5) && res_def.ok
            pinch_targets[H] = res_def
        end
    end

    open(joinpath(OUT_DIR, "absolute_instability_scan.csv"), "w") do io
        println(io, "H,E,RA_lid,beta_A_lid,alpha_r_lid,alpha_i_lid,omega_r_lid,RA_deform,beta_A_deform,alpha_r_deform,alpha_i_deform,omega_r_deform,RA_no_yih")
        for r in abs_rows
            println(io, join([r.H, r.E, r.RA_lid, r.beta_lid, r.ar_lid, r.ai_lid, r.wr_lid,
                              r.RA_def, r.beta_def, r.ar_def, r.ai_def, r.wr_def, r.RA_noYih], ","))
        end
    end
    @printf("Saved absolute_instability_scan.csv in %.2fs\n", time() - t0)

    # ---------------------------------------------------------------------------
    # 2. Briggs-Bers spatial pinch verification contours (H = 20 and H = 6.5)
    # ---------------------------------------------------------------------------
    println("\n=== 2. Briggs-Bers Spatial Pinch Contours ===")
    flush(stdout)
    t1 = time()
    etas = [0.0, 0.02, 0.06, 0.15, 0.35, 0.75, 1.5, 3.0, 5.5, 8.0]

    open(joinpath(OUT_DIR, "pinch_contours.csv"), "w") do io
        println(io, "H,R,beta,eta_omega,alpha_plus_r,alpha_plus_i,alpha_minus_r,alpha_minus_i")
        for H in sort(collect(keys(pinch_targets)))
            pt = pinch_targets[H]
            bf = baseflow_vonkarman_film(H; N=120)
            N_sp = H >= 12.0 ? 52 : 44

            # Split initial branches cleanly just above pinch at eta = 0.02 via full spectrum
            om_split = pt.omega + 0.02im
            op_split = assemble_spatial_pencil(bf; R=pt.R, omega=om_split, beta=pt.beta,
                                               gamma_s=7200.0, flat_lid=false, N=N_sp)
            sp_split = solve_spatial_spectrum(op_split; shift=pt.alpha, maxabs=3.0)
            a1, a2 = sp_split[1].alpha, sp_split[2].alpha
            # Upper-moving root as eta increases is alpha^+ (larger imag(alpha)), lower-moving is alpha^-
            a_plus_prev, a_minus_prev = imag(a1) >= imag(a2) ? (a1, a2) : (a2, a1)

            println(io, join([H, pt.R, pt.beta, 0.0, real(pt.alpha), imag(pt.alpha), real(pt.alpha), imag(pt.alpha)], ","))
            @printf("  H=%4.1f eta=0.00: a+=%.4f%+.4fi, a-=%.4f%+.4fi\n",
                    H, real(pt.alpha), imag(pt.alpha), real(pt.alpha), imag(pt.alpha))

            for eta in etas[2:end]
                op_e = assemble_spatial_pencil(bf; R=pt.R, omega=pt.omega + im * eta, beta=pt.beta,
                                               gamma_s=7200.0, flat_lid=false, N=N_sp)
                a_p, _ = refine_spatial_mode(op_e, a_plus_prev; tol=1e-10, maxit=15)
                a_m, _ = refine_spatial_mode(op_e, a_minus_prev; tol=1e-10, maxit=15)
                a_plus_prev, a_minus_prev = a_p, a_m
                println(io, join([H, pt.R, pt.beta, eta, real(a_p), imag(a_p), real(a_m), imag(a_m)], ","))
                @printf("  H=%4.1f eta=%.2f: a+=%.4f%+.4fi, a-=%.4f%+.4fi\n",
                        H, eta, real(a_p), imag(a_p), real(a_m), imag(a_m))
            end
            flush(stdout)
        end
    end
    @printf("Saved pinch_contours.csv in %.2fs\n", time() - t1)
end

# ---------------------------------------------------------------------------
# 3. Finite-E Ekman Film Convective vs Absolute Check (Group Velocity)
# ---------------------------------------------------------------------------
println("\n=== 3. Finite-E Ekman Film Wavepacket Group Velocity Check ===")
flush(stdout)
t2 = time()

# Read peak (alpha, n_theta) from ekman_film_spiral_scan.csv for R = 250
spiral_csv = readlines(joinpath(OUT_DIR, "ekman_film_spiral_scan.csv"))
open(joinpath(OUT_DIR, "ekman_film_convective_check.csv"), "w") do io
    println(io, "H,E,R,alpha,n_theta,omega_r,omega_i,cg_r,cg_i,U_surf_r,cg_r_over_Usurf")
    for line in spiral_csv[2:end]
        cols = split(line, ",")
        R_val = parse(Float64, cols[1])
        H = parse(Float64, cols[3])
        E = parse(Float64, cols[4])
        abs(R_val - 250.0) < 1e-6 || continue
        H in (0.5, 0.8, 1.0, 1.2, 1.5, 2.2, 3.5, 4.5) || continue
        wi_ref = parse(Float64, cols[5])
        wr_ref = parse(Float64, cols[6])
        a = parse(Float64, cols[8])
        nt = parse(Int, cols[9])

        bf = baseflow_ekman_film(H; N=60)
        g = temporal_group_velocity(bf; R=R_val, alpha=a, n_theta=nt, gamma_s=7200.0,
                                    N=40, target_omega=wr_ref + im * wi_ref)
        U_surf_r = R_val * bf.F[end]
        ratio = real(g.cg) / max(U_surf_r, 1e-12)
        @printf("  H=%4.2f (E=%5.2f, nt=%+3d, a=%.3f): wi=%+.4f | cg=%+.2f%+.2fi | U_surf=%.2f (cg_r/U=%.2f)\n",
                H, E, nt, a, imag(g.omega), real(g.cg), imag(g.cg), U_surf_r, ratio)
        println(io, join([H, E, R_val, a, nt, real(g.omega), imag(g.omega),
                          real(g.cg), imag(g.cg), U_surf_r, ratio], ","))
    end
end
@printf("Saved ekman_film_convective_check.csv in %.2fs\n", time() - t2)
