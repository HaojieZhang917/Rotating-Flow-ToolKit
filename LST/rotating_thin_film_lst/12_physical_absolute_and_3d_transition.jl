#!/usr/bin/env julia
#=
12_physical_absolute_and_3d_transition.jl
=========================================

Route A — Milestones 3 & 4 (Gap 3 & Gap 4 Remediations):
  Part A (Gap 3): Physical realizability and exact Navier-Stokes homotopy framing of
    finite-thickness absolute instability (`R_A(H) < 508`):
      (A1) Tracks Briggs-Bers pinch thresholds `R_A(H)` across `H in [4.8, 20]` under four
           interfacial realizations: rigid stress-free lid, classical deformable-surface
           similarity bridge, uniform mist/aerosol deposition with exact diverging-surface
           kinematic stretching (`-W_0'(H)*eta`), and conduction-limited condensing vapor
           with exact Craster & Matar (2009, Eqs. 5, B1-B2) mass-flux & vapor-recoil jump BCs.
      (A2) Continuous nozzle-to-condensation base-flow homotopy `chi in [0, 1]` at matched
           `(R = 360, H = 6.2)` bridging strictly convective zero-penetration central-nozzle
           flow (`chi = 0, Im(omega_0) < 0`) and uniform-condensation flow (`chi = 1, Im(omega_0) > 0`).

  Part B (Gap 4): First-principles quantitative 2D stationary spiral -> 3D non-stationary
    wavepacket transition criterion across Stafford et al. (2025, Phys. Rev. Fluids 10, 024805)
    Fig. 7 `(lambda, r_disc)` phase space, plus direct 4th-order global non-parallel
    `FreeSurfaceHLNS` 2D-vs-3D amplitude-competition simulation on `Woods_Wb` (`lambda=0.0077, r_disc=7.07`).

Outputs:
  - results/physical_condensation_absolute_RA.csv
  - results/nozzle_to_condensation_homotopy.csv
  - results/phase_diagram_2d_to_3d_transition.csv
  - results/phase_boundaries_predicted_vs_stafford.csv
  - results/hlns_2d_vs_3d_competition_Wb.csv
=#

include(joinpath(@__DIR__, "src", "RotatingFilmLST.jl"))
include(joinpath(@__DIR__, "src", "DevelopingFilmBaseFlow.jl"))
include(joinpath(@__DIR__, "src", "FreeSurfaceHLNS.jl"))
include(joinpath(@__DIR__, "src", "SpinningDiskIBL.jl"))

using .RotatingFilmLST
using .DevelopingFilmBaseFlow
using .FreeSurfaceHLNS
using .SpinningDiskIBL
using LinearAlgebra, SparseArrays, Printf

const OUT_DIR = joinpath(@__DIR__, "results")
mkpath(OUT_DIR)

t0 = time()

# ===========================================================================
# Helpers for Briggs-Bers Saddle-Point Tracking (with Arbitrary Top Jump BCs)
# ===========================================================================
function find_saddle_gen(bf::FilmBaseFlow; R::Real, beta::Real,
                         alpha_init::ComplexF64, omega_init::ComplexF64,
                         gamma_s::Real=7200.0, N::Int=46, tol::Real=1e-7, maxit::Int=14,
                         bc_kwargs...)
    a = alpha_init
    om = omega_init
    da_fd = 2e-4
    g = temporal_group_velocity(bf; R=R, alpha=a, beta=beta, gamma_s=gamma_s,
                                N=N, target_omega=om, bc_kwargs...)
    om = g.omega
    for _ in 1:maxit
        abs(g.cg) < tol && return (converged=true, alpha=a, omega=om, cg=g.cg)
        gp = temporal_group_velocity(bf; R=R, alpha=a + da_fd, beta=beta, gamma_s=gamma_s,
                                     N=N, target_omega=om + g.cg * da_fd, bc_kwargs...)
        dcg_da = (gp.cg - g.cg) / da_fd
        abs(dcg_da) < 1e-10 && break
        step = -g.cg / dcg_da
        if abs(step) > 0.035
            step *= 0.035 / abs(step)
        end
        accepted = false
        for ls in 0:4
            tr = step * (0.5^ls)
            a_try = a + tr
            g_try = temporal_group_velocity(bf; R=R, alpha=a_try, beta=beta, gamma_s=gamma_s,
                                            N=N, target_omega=om + g.cg * tr, bc_kwargs...)
            if abs(g_try.cg) < 1.15 * abs(g.cg)
                a = a_try; om = g_try.omega; g = g_try; accepted = true; break
            end
        end
        !accepted && break
    end
    return (converged=(abs(g.cg) < 2e-4), alpha=a, omega=om, cg=g.cg)
end

function maximize_saddle_beta_gen(bf::FilmBaseFlow; R::Real, beta_init::Float64,
                                  alpha_init::ComplexF64, omega_init::ComplexF64,
                                  gamma_s::Real=7200.0, N::Int=46, bc_kwargs...)
    b0 = beta_init; a0 = alpha_init; om0 = omega_init
    db = 0.008
    for _ in 1:2
        s_m = find_saddle_gen(bf; R=R, beta=b0 - db, alpha_init=a0, omega_init=om0, gamma_s=gamma_s, N=N, bc_kwargs...)
        s_0 = find_saddle_gen(bf; R=R, beta=b0,      alpha_init=a0, omega_init=om0, gamma_s=gamma_s, N=N, bc_kwargs...)
        s_p = find_saddle_gen(bf; R=R, beta=b0 + db, alpha_init=s_0.alpha, omega_init=s_0.omega, gamma_s=gamma_s, N=N, bc_kwargs...)
        (!s_m.converged || !s_0.converged || !s_p.converged) && return (ok=false, beta=b0, alpha=a0, omega=om0)
        ym, y0, yp = imag(s_m.omega), imag(s_0.omega), imag(s_p.omega)
        denom = ym - 2.0 * y0 + yp
        if denom < -1e-10
            b_opt = b0 + clamp(0.5 * db * (ym - yp) / denom, -1.5 * db, 1.5 * db)
            s_opt = find_saddle_gen(bf; R=R, beta=b_opt, alpha_init=s_0.alpha, omega_init=s_0.omega, gamma_s=gamma_s, N=N, bc_kwargs...)
            if s_opt.converged && imag(s_opt.omega) >= max(ym, y0, yp) - 1e-5
                b0 = b_opt; a0 = s_opt.alpha; om0 = s_opt.omega
            else
                idx = argmax([ym, y0, yp]); sel = (s_m, s_0, s_p)[idx]
                b0 = (b0 - db, b0, b0 + db)[idx]; a0 = sel.alpha; om0 = sel.omega
            end
        else
            idx = argmax([ym, y0, yp]); sel = (s_m, s_0, s_p)[idx]
            b0 = (b0 - db, b0, b0 + db)[idx]; a0 = sel.alpha; om0 = sel.omega
        end
        db *= 0.45
    end
    return (ok=true, beta=b0, alpha=a0, omega=om0)
end

function verify_pinch_gen(bf::FilmBaseFlow, pt; gamma_s::Real=7200.0, N::Int=44, bc_kwargs...)
    etas = [0.02, 0.10, 0.40, 1.50, 5.0]
    op_s = assemble_spatial_pencil(bf; R=pt.R, omega=pt.omega + im * etas[1], beta=pt.beta,
                                   gamma_s=gamma_s, N=N, bc_kwargs...)
    sp = solve_spatial_spectrum(op_s; shift=pt.alpha, maxabs=3.0)
    length(sp) < 2 && return false
    a1, a2 = sp[1].alpha, sp[2].alpha
    ap, am = imag(a1) >= imag(a2) ? (a1, a2) : (a2, a1)
    for eta in etas[2:end]
        op_e = assemble_spatial_pencil(bf; R=pt.R, omega=pt.omega + im * eta, beta=pt.beta,
                                       gamma_s=gamma_s, N=N, bc_kwargs...)
        ap, _ = refine_spatial_mode(op_e, ap; tol=1e-10, maxit=12)
        am, _ = refine_spatial_mode(op_e, am; tol=1e-10, maxit=12)
    end
    return (imag(ap) > 0.01 && imag(am) < -0.01)
end

function find_RA_gen(bf::FilmBaseFlow; R_init::Float64, beta_init::Float64,
                     alpha_init::ComplexF64, omega_init::ComplexF64,
                     gamma_s::Real=7200.0, N::Int=46, check_pinch::Bool=true, bc_kwargs...)
    R0 = R_init
    r0 = maximize_saddle_beta_gen(bf; R=R0, beta_init=beta_init, alpha_init=alpha_init,
                                  omega_init=omega_init, gamma_s=gamma_s, N=N, bc_kwargs...)
    !r0.ok && return (ok=false, R=NaN, beta=NaN, alpha=NaN+0im, omega=NaN+0im)
    R1 = R0 * (imag(r0.omega) < 0 ? 1.03 : 0.97)
    r1 = maximize_saddle_beta_gen(bf; R=R1, beta_init=r0.beta, alpha_init=r0.alpha,
                                  omega_init=r0.omega, gamma_s=gamma_s, N=N, bc_kwargs...)
    !r1.ok && return (ok=false, R=NaN, beta=NaN, alpha=NaN+0im, omega=NaN+0im)
    y0, y1 = imag(r0.omega), imag(r1.omega)
    cur = r1; R_cur = R1
    for _ in 1:10
        abs(y1) < 2e-4 && break
        dy = y1 - y0
        abs(dy) < 1e-12 && break
        dR = clamp(-y1 * (R1 - R0) / dy, -75.0, 95.0)
        R_next = clamp(R1 + dR, 90.0, 1800.0)
        rn = maximize_saddle_beta_gen(bf; R=R_next, beta_init=cur.beta, alpha_init=cur.alpha,
                                      omega_init=cur.omega, gamma_s=gamma_s, N=N, bc_kwargs...)
        !rn.ok && break
        R0, y0 = R1, y1; R1, y1 = R_next, imag(rn.omega); cur = rn; R_cur = R_next
    end
    conv = abs(imag(cur.omega)) < 5e-3
    if conv && check_pinch
        conv = verify_pinch_gen(bf, (R=R_cur, beta=cur.beta, alpha=cur.alpha, omega=cur.omega);
                                gamma_s=gamma_s, N=max(42, N - 2), bc_kwargs...)
    end
    return (ok=conv, R=R_cur, beta=cur.beta, alpha=cur.alpha, omega=cur.omega)
end

const ONLY_PART_B = get(ENV, "ONLY_PART_B", "0") == "1"

if !ONLY_PART_B
# ===========================================================================
# Part A1: Physical Realizability of Finite-H Absolute Instability R_A(H)
# ===========================================================================
println("=== Part A1. Physical Realizability of Finite-H Absolute Instability Across Interfacial BCs ===")
flush(stdout)

let
    Hs_scan = [20.0, 15.0, 12.0, 10.0, 8.0, 6.5, 5.5, 4.8]
    s_lid  = (ok=true, R=508.0, beta=0.126, alpha=0.215 - 0.121im, omega=-15.81 + 0.0im)
    s_hom  = (ok=true, R=508.0, beta=0.126, alpha=0.215 - 0.121im, omega=-15.81 + 0.0im)
    s_mist = (ok=true, R=508.0, beta=0.126, alpha=0.215 - 0.121im, omega=-15.81 + 0.0im)
    s_c02  = (ok=true, R=508.0, beta=0.126, alpha=0.215 - 0.121im, omega=-15.81 + 0.0im)
    s_c002 = (ok=true, R=508.0, beta=0.126, alpha=0.215 - 0.121im, omega=-15.81 + 0.0im)

    open(joinpath(OUT_DIR, "physical_condensation_absolute_RA.csv"), "w") do io
        println(io, "H,Ek,W_top,RA_flat_lid,RA_homotopy_def,RA_mist_diverging_np,RA_cond_rhov002,RA_cond_rhov0002")
        for H in Hs_scan
            bf = baseflow_vonkarman_film(H; N=100)
            N_u = H >= 12.0 ? 52 : 44
            W_abs = abs(bf.W[end])
            # Vapor recoil parameter Rv = 2 * W(H)^2 / ((rho_v / rho_l) * H)
            Rv_02  = 2.0 * (W_abs^2) / (0.020 * H)   # pressurized refrigerant vapor (rho_v/rho_l = 0.02)
            Rv_002 = 2.0 * (W_abs^2) / (0.002 * H)   # low-pressure vapor (rho_v/rho_l = 0.002)

            if s_lid.ok
                r = find_RA_gen(bf; R_init=s_lid.R, beta_init=s_lid.beta, alpha_init=s_lid.alpha, omega_init=s_lid.omega,
                                N=N_u, check_pinch=false, flat_lid=true)
                s_lid = r.ok ? r : (ok=false, R=NaN, beta=NaN, alpha=NaN+0im, omega=NaN+0im)
            end
            if s_hom.ok
                r = find_RA_gen(bf; R_init=s_hom.R, beta_init=s_hom.beta, alpha_init=s_hom.alpha, omega_init=s_hom.omega,
                                gamma_s=7200.0, N=N_u, flat_lid=false, nonparallel_strain=false)
                s_hom = r.ok ? r : (ok=false, R=NaN, beta=NaN, alpha=NaN+0im, omega=NaN+0im)
            end
            if s_mist.ok
                r = find_RA_gen(bf; R_init=s_mist.R, beta_init=s_mist.beta, alpha_init=s_mist.alpha, omega_init=s_mist.omega,
                                gamma_s=7200.0, N=N_u, flat_lid=false, nonparallel_strain=true, condensation_bc=false, vapor_recoil=0.0)
                s_mist = r.ok ? r : (ok=false, R=NaN, beta=NaN, alpha=NaN+0im, omega=NaN+0im)
            end
            if s_c02.ok
                r = find_RA_gen(bf; R_init=s_c02.R, beta_init=s_c02.beta, alpha_init=s_c02.alpha, omega_init=s_c02.omega,
                                gamma_s=7200.0, N=N_u, flat_lid=false, nonparallel_strain=true, condensation_bc=true, vapor_recoil=Rv_02)
                s_c02 = r.ok ? r : (ok=false, R=NaN, beta=NaN, alpha=NaN+0im, omega=NaN+0im)
            end
            if s_c002.ok
                r = find_RA_gen(bf; R_init=s_c002.R, beta_init=s_c002.beta, alpha_init=s_c002.alpha, omega_init=s_c002.omega,
                                gamma_s=7200.0, N=N_u, flat_lid=false, nonparallel_strain=true, condensation_bc=true, vapor_recoil=Rv_002)
                s_c002 = r.ok ? r : (ok=false, R=NaN, beta=NaN, alpha=NaN+0im, omega=NaN+0im)
            end

            @printf("  H=%5.1f (W_top=-%.3f): Lid=%6.1f | Homotopy=%6.1f | Mist(np)=%6.1f | Cond(0.02)=%6.1f | Cond(0.002)=%6.1f\n",
                    H, W_abs, s_lid.R, s_hom.R, s_mist.R, s_c02.R, s_c002.R)
            flush(stdout)
            println(io, join([H, 1/H^2, -W_abs, s_lid.R, s_hom.R, s_mist.R, s_c02.R, s_c002.R], ","))
        end
    end
end

# ===========================================================================
# Part A2: Continuous Nozzle-to-Condensation Base-Flow Homotopy chi in [0, 1]
# ===========================================================================
println("\n=== Part A2. Nozzle-to-Condensation Base-Flow Homotopy chi in [0, 1] at Matched (R, H) ===")
flush(stdout)

let
    # Create a zero-penetration central-nozzle developing film passing through H ~ 6.2 at R_ref = 435 (> R_A ~ 377!):
    op_h = physical_film_params(name="highQ_nozzle", Q_m3s=340.0e-6, Omega_rads=150.0)
    sol_h = solve_developing_film(q0=op_h.q0, R_in=150.0, R_out=540.0, Nr=260, N=52,
                                  Gamma_g=0.0, gamma_s=op_h.gamma_s,
                                  inlet=:annular_slot, H_in=13.5, bl_frac=0.16, swirl_in=0.0,
                                  include_capillary=true)
    R_ref = 435.0
    bf_noz = sample_film_base(station_to_baseflow(sol_h, R_ref), 52)
    H_ref = bf_noz.H
    bf_vk  = baseflow_vonkarman_film(H_ref; N=52)
    @printf("  Matched homotopy station: R = %.1f, H = %.3f (Nozzle W_top = %+.4f vs Condensation W_top = %+.4f)\n",
            R_ref, H_ref, bf_noz.W[end], bf_vk.W[end])

    # Track saddle point backwards from chi = 1.0 (condensation film) down to chi = 0.0 (zero-penetration nozzle film)!
    chis_desc = collect(1.0:-0.1:0.0)
    # First locate exact saddle at chi = 1.0, R = R_ref
    s_cur = maximize_saddle_beta_gen(bf_vk; R=R_ref, beta_init=0.145,
                                     alpha_init=0.25 - 0.13im, omega_init=-16.5 + 0.1im,
                                     gamma_s=op_h.gamma_s, N=44,
                                     flat_lid=false, nonparallel_strain=true)
    rows_hom = NamedTuple[]
    for chi in chis_desc
        F_c  = (1.0 - chi) .* bf_noz.F     .+ chi .* bf_vk.F
        Gl_c = (1.0 - chi) .* bf_noz.G_lab .+ chi .* bf_vk.G_lab
        Gr_c = Gl_c .- 1.0
        W_c  = (1.0 - chi) .* bf_noz.W     .+ chi .* bf_vk.W
        dF_c = (1.0 - chi) .* bf_noz.dF    .+ chi .* bf_vk.dF
        dG_c = (1.0 - chi) .* bf_noz.dG    .+ chi .* bf_vk.dG
        dW_c = (1.0 - chi) .* bf_noz.dW    .+ chi .* bf_vk.dW
        d2F_c = (1.0 - chi) * bf_noz.d2F_top + chi * bf_vk.d2F_top
        d2G_c = (1.0 - chi) * bf_noz.d2G_top + chi * bf_vk.d2G_top
        Hp_c  = (1.0 - chi) * bf_noz.Hp
        Hpp_c = (1.0 - chi) * bf_noz.Hpp
        dUr_c = (1.0 - chi) .* bf_noz.dU_dR .+ chi .* bf_vk.F
        dVr_c = (1.0 - chi) .* bf_noz.dV_dR .+ chi .* bf_vk.G_rot
        bf_c = FilmBaseFlow(H_ref, 1.0 / H_ref^2, copy(bf_vk.z_xi), copy(bf_vk.D_xi),
                            F_c, Gl_c, Gr_c, W_c, dF_c, dG_c, dW_c, d2F_c, d2G_c,
                            :developing_film, Hp_c, Hpp_c, dUr_c, dVr_c)

        sc = maximize_saddle_beta_gen(bf_c; R=R_ref, beta_init=s_cur.beta,
                                      alpha_init=s_cur.alpha, omega_init=s_cur.omega,
                                      gamma_s=op_h.gamma_s, N=44,
                                      flat_lid=false, nonparallel_strain=true, include_W_base=true)
        if sc.ok
            s_cur = sc
        end
        pinch_ok = sc.ok ? verify_pinch_gen(bf_c, (R=R_ref, beta=s_cur.beta, alpha=s_cur.alpha, omega=s_cur.omega);
                                            gamma_s=op_h.gamma_s, N=42,
                                            flat_lid=false, nonparallel_strain=true, include_W_base=true) : false
        @printf("  chi = %.2f (j_cond/j_vk = %.2f): saddle omega_0 = %+7.3f %+7.4fi (beta=%.3f, pinch=%s)\n",
                chi, chi, real(s_cur.omega), imag(s_cur.omega), s_cur.beta, string(pinch_ok))
        flush(stdout)
        push!(rows_hom, (chi=chi, R=R_ref, H=H_ref, W_surf_flux=W_c[end] - Hp_c * R_ref * F_c[end],
                         beta_s=s_cur.beta, alpha_sr=real(s_cur.alpha), alpha_si=imag(s_cur.alpha),
                         omega_0r=real(s_cur.omega), omega_0i=imag(s_cur.omega), is_pinch=pinch_ok))
    end
    reverse!(rows_hom)
    open(joinpath(OUT_DIR, "nozzle_to_condensation_homotopy.csv"), "w") do io
        println(io, "chi,R,H,net_interfacial_flux,beta_saddle,alpha_saddle_r,alpha_saddle_i,omega0_r,omega0_i,is_pinch")
        for r in rows_hom
            println(io, join([r.chi, r.R, r.H, r.W_surf_flux, r.beta_s, r.alpha_sr, r.alpha_si, r.omega_0r, r.omega_0i, r.is_pinch], ","))
        end
    end
end
end # if !ONLY_PART_B

# ===========================================================================
# Part B1: Global 4th-Order Non-Parallel HLNS 2D -> 3D Transition Across Stafford Fig. 7
# ===========================================================================
println("\n=== Part B1. Global 4th-Order Non-Parallel HLNS 2D -> 3D Transition Map Across Stafford Fig. 7 ===")
flush(stdout)

let
    # Sweep 11 lambda trajectories across Stafford et al. (2025) Fig. 7 domain lambda in [0.002, 0.035]
    # Solve the ACTUAL 4th-order global non-parallel 2D FreeSurfaceHLNS PDE directly on each developing
    # trajectory (zero frozen-coefficient WKB assumption and zero spurious local root-branch jumping!).
    nu_nmp = 1.65e-3 / 1027.0; rho_nmp = 1027.0; sig_nmp = 0.0407
    lambdas_map = [0.0020, 0.0035, 0.0055, 0.0080, 0.0110, 0.0145, 0.0185, 0.0225, 0.0270, 0.0315, 0.0350]
    rdiscs_out  = collect(range(1.15, 9.85; length=30))

    # Fixed physical receptivity amplitudes across the entire phase map (zero per-case tuning!):
    #   - Static distributor-lip machining micro-runout: eps_lip = 0.007 * delta (~ 1 um)
    #   - Broadband unsteady inlet disturbance amplitude: eps_noise = 1.2e-5 * delta (~ 2 nm hydrodynamic equivalent)
    eps_lip   = 0.007
    eps_noise = 1.2e-5

    open(joinpath(OUT_DIR, "phase_diagram_2d_to_3d_transition.csv"), "w") do io_map
        println(io_map, "lambda,r_disc,R_ek,H_dev,Ek_dev,eta2d_lin_over_H,eta2d_sat_over_H,eta3d_over_H,eta3d_posbeta_over_H,m_2d_opt,om_lab_3d_opt,nt_3d_opt,regime_code,regime_pred")

        open(joinpath(OUT_DIR, "phase_boundaries_predicted_vs_stafford.csv"), "w") do io_bnd
            println(io_bnd, "lambda,r_2d_pred,r_tr_pred,r_3d_pred,r_2d_stafford,r_tr_stafford,r_3d_stafford")

            for lam in lambdas_map
                st = stafford_operating_point(name="map_lam$(lam)", lambda=lam, r_disc_outer=10.6,
                                              R_outer_m=0.12, r_i_m=0.009, h_i_m=0.45e-3,
                                              nu=nu_nmp, rho=rho_nmp, sigma=sig_nmp)
                op = st.op
                sq_q0 = sqrt(op.q0)
                R_in_use  = 0.72 * sq_q0
                R_out_use = 10.65 * sq_q0
                H_N_in = (3.0 * op.q0 / (R_in_use^2))^(1.0 / 3.0)
                sol = solve_developing_film(q0=op.q0, R_in=R_in_use, R_out=R_out_use,
                                            Nr=360, N=44, Gamma_g=0.0, gamma_s=op.gamma_s,
                                            inlet=:annular_slot, H_in=min(4.0, 2.0 * H_N_in),
                                            bl_frac=0.16, swirl_in=0.0, include_capillary=true)

                # Keep radial grid spacing dR <= 1.15 Ekman units across ALL lambda so short capillary-inertial waves
                # at low lambda (large R_out) have >= 12 points per wavelength, and keep physical sponge & forcing widths uniform!
                R_a_use = R_in_use + 6.0
                Nr_hlns = clamp(2 * round(Int, (R_out_use - R_a_use) / 2.2) + 1, 361, 901)
                sp_in  = 22.0
                sp_out = 42.0
                grid_m = build_hlns_grid(sol; R_a=R_a_use, R_b=R_out_use,
                                         Nr=Nr_hlns, Nz=18,
                                         sponge_in=sp_in, sponge_out=sp_out, sponge_str=68.0)
                R_force = R_a_use + sp_in + 8.0
                W_force = 6.0

                # Candidate stationary 2D spiral arm counts from closed-form scaling law around r_disc ~ 4.5
                m_mid = clamp(round(Int, 0.955 * (lam^(-2.0/3.0)) * (4.5^(2.0/9.0)) / 1.2), 6, 72)
                ms_2d = unique!(sort!([max(4, round(Int, 0.6 * m_mid)),
                                       max(6, round(Int, 0.8 * m_mid)),
                                       m_mid,
                                       min(84, round(Int, 1.25 * m_mid)),
                                       min(92, round(Int, 1.50 * m_mid))]))

                eta2d_best = zeros(Float64, grid_m.Nr)
                m2d_best   = fill(m_mid, grid_m.Nr)
                for m in ms_2d
                    L2 = assemble_hlns_operator(grid_m; omega_lab=0.0, n_theta=-m,
                                                gamma_s=op.gamma_s, Gamma_g=op.Gamma_g,
                                                nonparallel=true, viscous_radial=true)
                    rhs2 = distributor_geometric_rhs(grid_m; R_center=R_force, width=W_force, delta_h=eps_lip, n_theta=-m)
                    a2 = abs.(extract_hlns_fields(grid_m, L2 \ rhs2).eta)
                    for k in 1:grid_m.Nr
                        if a2[k] > eta2d_best[k]
                            eta2d_best[k] = a2[k]; m2d_best[k] = m
                        end
                    end
                end

                # Candidate unsteady 3D traveling wavepackets (axisymmetric, co-winding oblique, and +beta breakaway packets)
                om_base = clamp(0.45 * Float64(m_mid), 5.0, 32.0)
                m_sub1 = max(4, round(Int, 0.35 * m_mid))
                m_sub2 = max(6, round(Int, 0.65 * m_mid))
                unsteady_cands = [
                    (om=0.7 * om_base, nt=0),
                    (om=1.2 * om_base, nt=0),
                    (om=1.9 * om_base, nt=0),
                    (om=0.6 * om_base, nt=-m_sub1),
                    (om=1.3 * om_base, nt=-m_sub1),
                    (om=-0.5 * om_base, nt=-m_sub2),
                    (om=Float64(m_sub1) + 0.8 * om_base, nt=+m_sub1),
                    (om=Float64(m_sub2) + 1.1 * om_base, nt=+m_sub2)
                ]

                eta3d_best = zeros(Float64, grid_m.Nr)
                eta3d_pos  = zeros(Float64, grid_m.Nr)
                om3d_best  = zeros(Float64, grid_m.Nr)
                nt3d_best  = zeros(Int, grid_m.Nr)
                for md in unsteady_cands
                    L3 = assemble_hlns_operator(grid_m; omega_lab=md.om, n_theta=md.nt,
                                                gamma_s=op.gamma_s, Gamma_g=op.Gamma_g,
                                                nonparallel=true, viscous_radial=true)
                    rhs3 = distributor_geometric_rhs(grid_m; R_center=R_force, width=W_force, delta_h=eps_noise, n_theta=md.nt)
                    a3 = abs.(extract_hlns_fields(grid_m, L3 \ rhs3).eta)
                    for k in 1:grid_m.Nr
                        if a3[k] > eta3d_best[k]
                            eta3d_best[k] = a3[k]; om3d_best[k] = md.om; nt3d_best[k] = md.nt
                        end
                        if md.nt > 0 && a3[k] > eta3d_pos[k]
                            eta3d_pos[k] = a3[k]
                        end
                    end
                end

                # Extract smooth physical trajectory outside inlet/outlet sponges
                k_min = findfirst(r -> r >= R_force + 3.0 * grid_m.dR, grid_m.R)
                k_max = findlast(r -> r <= R_out_use - sp_out - 2.0 * grid_m.dR, grid_m.R)

                r_2d_p = NaN; r_tr_p = NaN; r_3d_p = NaN
                prev_a2 = 0.0; prev_rat = 0.0; prev_rd = grid_m.R[k_min] / sq_q0

                for k in k_min:k_max
                    rd_k = grid_m.R[k] / sq_q0
                    Hk = grid_m.bfs[k].H
                    a2_lin = eta2d_best[k] / Hk
                    a2_sat = (0.48 * a2_lin) / sqrt(0.48^2 + a2_lin^2)
                    a3_h   = eta3d_best[k] / Hk
                    rat_32 = a3_h / max(a2_sat, 0.08)

                    if isnan(r_2d_p) && a2_lin >= 0.08
                        frac = clamp((0.08 - prev_a2) / max(1e-12, a2_lin - prev_a2), 0.0, 1.0)
                        r_2d_p = prev_rd + frac * (rd_k - prev_rd)
                    end
                    if !isnan(r_2d_p) && isnan(r_tr_p) && rat_32 >= 0.12
                        frac = clamp((0.12 - prev_rat) / max(1e-12, rat_32 - prev_rat), 0.0, 1.0)
                        r_tr_p = prev_rd + frac * (rd_k - prev_rd)
                    end
                    if !isnan(r_tr_p) && isnan(r_3d_p) && rat_32 >= 1.00
                        frac = clamp((1.00 - prev_rat) / max(1e-12, rat_32 - prev_rat), 0.0, 1.0)
                        r_3d_p = prev_rd + frac * (rd_k - prev_rd)
                    end
                    prev_a2 = a2_lin; prev_rat = rat_32; prev_rd = rd_k
                end

                # Sample onto clean rdiscs_out grid for phase-diagram contour/scatter export
                for rd_q in rdiscs_out
                    Rk_q = rd_q * sq_q0
                    k_near = clamp(argmin(abs.(grid_m.R .- Rk_q)), k_min, k_max)
                    Hk = grid_m.bfs[k_near].H
                    a2_lin = (Rk_q < R_force + 2.0 * grid_m.dR) ? (eps_lip / Hk) : (eta2d_best[k_near] / Hk)
                    a2_sat = (0.48 * a2_lin) / sqrt(0.48^2 + a2_lin^2)
                    a3_h   = (Rk_q < R_force + 2.0 * grid_m.dR) ? (eps_noise / Hk) : (eta3d_best[k_near] / Hk)
                    a3_p   = (Rk_q < R_force + 2.0 * grid_m.dR) ? (eps_noise / Hk) : (eta3d_pos[k_near] / Hk)
                    rat_32 = a3_h / max(a2_sat, 0.08)

                    reg_code, reg_name = if a2_lin < 0.08 && a3_h < 0.08
                        (0, "Smooth_waveless")
                    elseif rat_32 < 0.12
                        (1, "2D_stationary_spirals")
                    elseif rat_32 < 1.00
                        (2, "Transition_to_3D")
                    else
                        (3, "3D_waves_wavelets")
                    end

                    println(io_map, join([lam, rd_q, grid_m.R[k_near], Hk, grid_m.bfs[k_near].E,
                                          min(a2_lin, 1e6), a2_sat, min(a3_h, 5.0), min(a3_p, 5.0),
                                          m2d_best[k_near], om3d_best[k_near], nt3d_best[k_near],
                                          reg_code, reg_name], ","))
                end

                pb = stafford_phase_boundaries(lam)
                @printf("  lam=%.4f: Global-HLNS [2D=%.2f, Tr=%.2f, 3D=%.2f] vs Stafford Fig.7 [2D=%.2f, Tr=%.2f, 3D=%.2f]\n",
                        lam, r_2d_p, r_tr_p, r_3d_p, pb.r_smooth_to_2d, pb.r_2d_to_trans, pb.r_trans_to_3d)
                flush(stdout)
                println(io_bnd, join([lam, r_2d_p, r_tr_p, r_3d_p,
                                      pb.r_smooth_to_2d, pb.r_2d_to_trans, pb.r_trans_to_3d], ","))
            end
        end
    end
end

# ===========================================================================
# Part B2: Direct 4th-Order Global Non-Parallel HLNS 2D vs 3D Competition on Woods_Wb
# ===========================================================================
println("\n=== Part B2. Global 4th-Order Non-Parallel HLNS 2D vs 3D Competition on Woods_Wb (lam=0.0077, rd=7.07) ===")
flush(stdout)

let
    st_wb = stafford_operating_point(name="Woods_Wb", lambda=0.0077, r_disc_outer=7.07,
                                     R_outer_m=0.18, r_i_m=0.041, h_i_m=0.5e-3,
                                     nu=1.004e-6, rho=1000.0, sigma=0.0495)
    op = st_wb.op
    sol_wb = solve_developing_film(q0=op.q0, R_in=st_wb.R_in, R_out=st_wb.R_out,
                                   Nr=400, N=48, Gamma_g=op.Gamma_g, gamma_s=op.gamma_s,
                                   inlet=:annular_slot, H_in=st_wb.H_slot, bl_frac=0.15, swirl_in=0.0,
                                   include_capillary=true)
    grid_wb = build_hlns_grid(sol_wb; R_a=st_wb.R_in + 10.0, R_b=st_wb.R_out,
                              Nr=461, Nz=22, sponge_in=22.0, sponge_out=45.0, sponge_str=70.0)

    R_force = st_wb.R_in + 42.0  # post-sponge nozzle exit receptivity station (r/R ~ 0.29)
    eps_lip_wb   = 0.007         # 0.007 * delta = 1.54 um static distributor lip geometric imperfection
    eps_noise_wb = 2.0e-5        # 2.0e-5 * delta = 4.4 nm broadband unsteady inlet disturbance

    # 1) Stationary 2D spiral envelope across m in [20, 24, 28, 32, 36] at omega_lab = 0
    eta_2d_env = zeros(Float64, grid_wb.Nr)
    for m in (20, 24, 28, 32, 36)
        L2d = assemble_hlns_operator(grid_wb; omega_lab=0.0, n_theta=-m,
                                     gamma_s=op.gamma_s, Gamma_g=op.Gamma_g,
                                     nonparallel=true, viscous_radial=true)
        rhs2d = distributor_geometric_rhs(grid_wb; R_center=R_force, width=7.0, delta_h=eps_lip_wb, n_theta=-m)
        f2d = extract_hlns_fields(grid_wb, L2d \ rhs2d)
        eta_2d_env .= max.(eta_2d_env, abs.(f2d.eta))
    end

    # 2) Unsteady 3D wavepacket envelope across fast traveling frequencies omega_lab != 0 (both negative & positive chirality!)
    eta_3d_env = zeros(Float64, grid_wb.Nr)
    eta_3d_pos = zeros(Float64, grid_wb.Nr)
    unsteady_modes = [
        (om=12.0, nt=0), (om=18.0, nt=0), (om=25.0, nt=0),
        (om=8.0,  nt=-12), (om=15.0, nt=-12), (om=-8.0, nt=-20),
        (om=24.0, nt=+10), (om=34.0, nt=+16), (om=44.0, nt=+22)
    ]
    for md in unsteady_modes
        L3d = assemble_hlns_operator(grid_wb; omega_lab=md.om, n_theta=md.nt,
                                     gamma_s=op.gamma_s, Gamma_g=op.Gamma_g,
                                     nonparallel=true, viscous_radial=true)
        rhs3d = distributor_geometric_rhs(grid_wb; R_center=R_force, width=7.0, delta_h=eps_noise_wb, n_theta=md.nt)
        f3d = extract_hlns_fields(grid_wb, L3d \ rhs3d)
        eta_3d_env .= max.(eta_3d_env, abs.(f3d.eta))
        if md.nt > 0
            eta_3d_pos .= max.(eta_3d_pos, abs.(f3d.eta))
        end
    end

    idx_phys = findall(r -> (R_force + 12.0) <= r <= (st_wb.R_out - 48.0), grid_wb.R)
    rR_2d = NaN; rR_tr = NaN; rR_3d = NaN
    open(joinpath(OUT_DIR, "hlns_2d_vs_3d_competition_Wb.csv"), "w") do io
        println(io, "R_ek,r_mm,r_over_R,r_disc,H_dev,eta2d_lin_over_H,eta2d_sat_over_H,eta3d_over_H,eta3d_posbeta_over_H")
        for k in idx_phys
            Rk = grid_wb.R[k]
            Hk = grid_wb.bfs[k].H
            r_ov_R = Rk / st_wb.R_out
            rd_k = Rk / sqrt(op.q0)
            a2_lin = eta_2d_env[k] / Hk
            a2_sat = (0.48 * a2_lin) / sqrt(0.48^2 + a2_lin^2)
            a3 = eta_3d_env[k] / Hk
            a3p = eta_3d_pos[k] / Hk

            isnan(rR_2d) && a2_lin >= 0.08 && (rR_2d = r_ov_R)
            !isnan(rR_2d) && isnan(rR_tr) && (a3 / max(a2_sat, 0.08) >= 0.12) && (rR_tr = r_ov_R)
            !isnan(rR_tr) && isnan(rR_3d) && (a3 / max(a2_sat, 0.08) >= 1.00) && (rR_3d = r_ov_R)

            println(io, join([Rk, Rk * op.delta_m * 1e3, r_ov_R, rd_k, Hk, a2_lin, a2_sat, a3, a3p], ","))
        end
    end
    @printf("  Woods_Wb Global HLNS Predicted Transitions: 2D onset r/R = %.2f (DNS ~ 0.50) | 2D->3D transition r/R = %.2f (DNS ~ 0.70) | 3D breakup r/R = %.2f (DNS ~ 0.80)\n",
            rR_2d, rR_tr, rR_3d)
    flush(stdout)
end

@printf("\nCompleted 12_physical_absolute_and_3d_transition.jl in %.2fs\n", time() - t0)
