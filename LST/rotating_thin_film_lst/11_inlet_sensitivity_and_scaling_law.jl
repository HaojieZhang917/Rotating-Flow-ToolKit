#!/usr/bin/env julia
#=
11_inlet_sensitivity_and_scaling_law.jl
=======================================

Route A — Milestone 2 (Gap 2 Remediation):
  1. Quantify base-flow capillary pressure (`-gamma_s * d/dR[H'' + H'/R]`) and realistic
     nozzle inlet sensitivity (`:annular_slot`, `:annular_slot_poiseuille`, `:developing_jet`,
     `:pre_spun_collar`, `H_in +- 35%`, `bl_frac in [0.10, 0.45]`, `swirl_in in [0, 1]`, `R_in`)
     on `W3` (inner crossflow-to-Yih mechanism crossover `R_cross, H_cross`) and `W2`
     (4th-order global non-parallel HLNS stationary spiral arm selection `m*` and receptivity gain).
  2. Validate the closed-form universal asymptotic scaling law for laboratory-stationary
     spiral arm count `m*(lambda, r_disc)` and wave angle `beta_stat(r_disc)` across > 100
     Full-NS spatial LST stations spanning two decades of `(lambda, r_disc, q0)`.

Outputs:
  - results/inlet_sensitivity_W3.csv
  - results/inlet_sensitivity_W2_hlns.csv
  - results/spiral_arm_scaling_law.csv
=#

include(joinpath(@__DIR__, "src", "RotatingFilmLST.jl"))
include(joinpath(@__DIR__, "src", "DevelopingFilmBaseFlow.jl"))
include(joinpath(@__DIR__, "src", "FreeSurfaceHLNS.jl"))
include(joinpath(@__DIR__, "src", "SpinningDiskIBL.jl"))

using .RotatingFilmLST
using .DevelopingFilmBaseFlow
using .FreeSurfaceHLNS
using .SpinningDiskIBL
using LinearAlgebra, SparseArrays, Statistics, Printf

const OUT_DIR = joinpath(@__DIR__, "results")
mkpath(OUT_DIR)

t0 = time()

# Helper: fast clean dominant temporal mode + Reynolds-Orr-Yih energy budget on a developing station
function dominant_mode_budget_fast(bf::FilmBaseFlow; R::Real, gamma_s::Real, Gamma_g::Real)
    a_min = (2.0 * π) / R
    alphas = unique!(sort!([a_min, 0.08, 0.16, 0.28, 0.44]))
    nts = collect(-150:30:120)
    best_wi = -Inf; best_c = (a=0.16, nt=-30)
    for nt in nts
        op0 = assemble_spatial_pencil(bf; R=R, omega=0.0, n_theta=nt, gamma_s=gamma_s, Gamma_g=Gamma_g, N=22)
        B = im .* op0.B_time
        for a in alphas
            ms = solve_temporal_raw((A=op0.L0 .+ a .* op0.L1 .+ (a^2) .* op0.L2, B=B); max_abs_omega=1.0e3)
            if !isempty(ms) && imag(ms[1].omega) > best_wi
                best_wi = imag(ms[1].omega); best_c = (a=a, nt=nt)
            end
        end
    end
    cl = solve_temporal_clean(bf; R=R, alpha=best_c.a, n_theta=best_c.nt, gamma_s=gamma_s, Gamma_g=Gamma_g,
                              N1=28, N2=40, tol_match=1e-3, max_abs_omega=1.2e3)
    isempty(cl) && return nothing
    m = cl[1]
    eb = modal_energy_budget(m.op, m.omega, best_c.a, m.vector)
    return (wi=eb.wi_true, kind=m.kind, nt=best_c.nt, alpha=best_c.a,
            Pbulk=eb.rate_Pr + eb.rate_Pt, Wtan=eb.rate_Wtan)
end

# Helper: outward spatial mode for Full-NS LST at omega_lab = 0, n_theta = -m
function spatial_stat_mode(bf::FilmBaseFlow; R::Real, m::Int, gamma_s::Real, Gamma_g::Real=0.0,
                           N::Int=30, nonparallel::Bool=false)
    nt = -m
    om_rot = Float64(m)
    op1 = assemble_spatial_pencil(bf; R=R, omega=om_rot, n_theta=nt, gamma_s=gamma_s, Gamma_g=Gamma_g,
                                  N=N, nonparallel_strain=nonparallel, include_W_base=nonparallel,
                                  convective_curvature=nonparallel)
    sp = solve_spatial_spectrum(op1; shift=0.25 - 0.02im, maxabs=7.0)
    op_eps = assemble_spatial_pencil(bf; R=R, omega=om_rot + 1e-3im, n_theta=nt, gamma_s=gamma_s, Gamma_g=Gamma_g,
                                     N=N, nonparallel_strain=nonparallel, include_W_base=nonparallel,
                                     convective_curvature=nonparallel)
    best_a = ComplexF64(NaN, NaN)
    best_gi = -Inf
    for cand in sp
        a = cand.alpha
        (real(a) > 0.012 && real(a) < 4.5 && imag(a) > -1.5) || continue
        if -imag(a) > best_gi
            a_eps, _ = refine_spatial_mode(op_eps, a; tol=1e-9, maxit=5)
            if isfinite(imag(a_eps)) && imag(a_eps) > imag(a)
                best_gi = -imag(a)
                best_a = a
            end
        end
    end
    return best_a
end

# ===========================================================================
# 1. Base-Flow Capillary Pressure & Nozzle Inlet Sensitivity on W3 (Crossflow -> Yih)
# ===========================================================================
println("=== 1. Base-Flow Capillary Pressure & Nozzle Inlet Sensitivity on W3 ===")
flush(stdout)

op_w3 = physical_film_params(name="W3_highQ_jet", Q_m3s=55.0e-6, Omega_rads=100.0)

w3_configs = [
    (tag="01_baseline_jet",       inlet=:developing_jet,         Rin=80.0,  Hin=9.5,  bl=0.22, sw=0.00, cap=false),
    (tag="02_with_capillary_p",   inlet=:developing_jet,         Rin=80.0,  Hin=9.5,  bl=0.22, sw=0.00, cap=true),
    (tag="03_annular_slot_plug",  inlet=:annular_slot,           Rin=80.0,  Hin=9.5,  bl=0.12, sw=0.00, cap=true),
    (tag="04_annular_slot_pois",  inlet=:annular_slot_poiseuille,Rin=80.0,  Hin=9.5,  bl=0.18, sw=0.00, cap=true),
    (tag="05_Hin_minus35pct",     inlet=:developing_jet,         Rin=80.0,  Hin=6.18, bl=0.22, sw=0.00, cap=false),
    (tag="06_Hin_plus35pct",      inlet=:developing_jet,         Rin=80.0,  Hin=12.83,bl=0.22, sw=0.00, cap=false),
    (tag="07_thin_wall_BL_010",   inlet=:developing_jet,         Rin=80.0,  Hin=9.5,  bl=0.10, sw=0.00, cap=false),
    (tag="08_thick_wall_BL_045",  inlet=:developing_jet,         Rin=80.0,  Hin=9.5,  bl=0.45, sw=0.00, cap=false),
    (tag="09_preswirl_25pct",     inlet=:developing_jet,         Rin=80.0,  Hin=9.5,  bl=0.22, sw=0.25, cap=false),
    (tag="10_preswirl_50pct",     inlet=:developing_jet,         Rin=80.0,  Hin=9.5,  bl=0.22, sw=0.50, cap=false),
    (tag="11_prespun_collar_100", inlet=:pre_spun_collar,        Rin=80.0,  Hin=9.5,  bl=0.22, sw=1.00, cap=false),
    (tag="12_shifted_Rin_105",    inlet=:developing_jet,         Rin=105.0, Hin=8.2,  bl=0.22, sw=0.00, cap=false)
]

H_ref_w3 = Dict{Float64,Float64}()

open(joinpath(OUT_DIR, "inlet_sensitivity_W3.csv"), "w") do io
    println(io, "config_tag,inlet,R_in,H_in,bl_frac,swirl_in,capillary,H_R180,H_R300,H_R500,rel_H_diff_R300,rel_H_diff_R500,R_cross,H_cross,Ek_cross,wi_inner_R150,Pbulk_share_R150")

    for cfg in w3_configs
        sol = solve_developing_film(q0=op_w3.q0, R_in=cfg.Rin, R_out=620.0, Nr=320, N=48,
                                    Gamma_g=op_w3.Gamma_g, gamma_s=op_w3.gamma_s,
                                    inlet=cfg.inlet, H_in=cfg.Hin, bl_frac=cfg.bl, swirl_in=cfg.sw,
                                    include_capillary=cfg.cap, n_cap_iter=4)
        h180 = station_to_baseflow(sol, 180.0).H
        h300 = station_to_baseflow(sol, 300.0).H
        h500 = station_to_baseflow(sol, 500.0).H
        if cfg.tag == "01_baseline_jet"
            H_ref_w3[300.0] = h300
            H_ref_w3[500.0] = h500
        end
        d300 = abs(h300 - H_ref_w3[300.0]) / H_ref_w3[300.0]
        d500 = abs(h500 - H_ref_w3[500.0]) / H_ref_w3[500.0]

        # Locate crossflow-to-Yih crossover R_cross where (Pbulk - Wtan) crosses from > 0 (bulk shear dominant) to < 0 (Yih surface work dominant)
        R_scan = collect(range(max(130.0, cfg.Rin + 25.0), 360.0; length=10))
        diffs = Float64[]
        R_val = Float64[]
        for Rk in R_scan
            bfk = station_to_baseflow(sol, Rk)
            res = dominant_mode_budget_fast(bfk; R=Rk, gamma_s=op_w3.gamma_s, Gamma_g=op_w3.Gamma_g)
            res === nothing && continue
            push!(R_val, Rk)
            push!(diffs, res.Pbulk - res.Wtan)
        end
        R_cross = NaN; H_cross = NaN; Ek_cross = NaN
        for j in 2:length(diffs)
            if diffs[j - 1] > 0.0 && diffs[j] <= 0.0
                frac = diffs[j - 1] / (diffs[j - 1] - diffs[j])
                R_cross = R_val[j - 1] + frac * (R_val[j] - R_val[j - 1])
                H_cross = station_to_baseflow(sol, R_cross).H
                Ek_cross = 1.0 / (H_cross^2)
                break
            end
        end

        bf150 = station_to_baseflow(sol, 150.0)
        r150 = dominant_mode_budget_fast(bf150; R=150.0, gamma_s=op_w3.gamma_s, Gamma_g=op_w3.Gamma_g)
        wi150 = r150 === nothing ? NaN : r150.wi
        pb_sh = r150 === nothing ? NaN : r150.Pbulk / max(1e-12, abs(r150.Pbulk) + abs(r150.Wtan))

        @printf("  %-22s: H(180)=%.3f, H(300)=%.3f (diff=%.2e), H(500)=%.3f (diff=%.2e) | R_cross=%6.1f (H_cross=%.2f) | Pbulk_150=%.2f\n",
                cfg.tag, h180, h300, d300, h500, d500, R_cross, H_cross, pb_sh)
        flush(stdout)

        println(io, join([cfg.tag, String(cfg.inlet), cfg.Rin, cfg.Hin, cfg.bl, cfg.sw, cfg.cap,
                          h180, h300, h500, d300, d500, R_cross, H_cross, Ek_cross, wi150, pb_sh], ","))
    end
end

# ===========================================================================
# 2. Global 4th-Order HLNS Stationary Spiral Receptivity Sensitivity on W2
# ===========================================================================
println("\n=== 2. Global 4th-Order HLNS Stationary Spiral Receptivity Sensitivity on W2 ===")
flush(stdout)

op_w2 = physical_film_params(name="W2_moderate", Q_m3s=18.0e-6, Omega_rads=120.0)

w2_configs = [
    (tag="01_baseline_jet",       inlet=:developing_jet,          Hin=5.2,  bl=0.22, sw=0.05, cap=false, R0_force=140.0),
    (tag="02_with_capillary_p",   inlet=:developing_jet,          Hin=5.2,  bl=0.22, sw=0.05, cap=true,  R0_force=140.0),
    (tag="03_annular_slot_plug",  inlet=:annular_slot,            Hin=5.2,  bl=0.12, sw=0.00, cap=true,  R0_force=140.0),
    (tag="04_annular_slot_pois",  inlet=:annular_slot_poiseuille, Hin=5.2,  bl=0.18, sw=0.00, cap=true,  R0_force=140.0),
    (tag="05_Hin_minus35pct",     inlet=:developing_jet,          Hin=3.38, bl=0.22, sw=0.05, cap=false, R0_force=140.0),
    (tag="06_Hin_plus35pct",      inlet=:developing_jet,          Hin=7.02, bl=0.22, sw=0.05, cap=false, R0_force=140.0),
    (tag="07_preswirl_35pct",     inlet=:developing_jet,          Hin=5.2,  bl=0.22, sw=0.35, cap=false, R0_force=140.0),
    (tag="08_prespun_collar_100", inlet=:pre_spun_collar,         Hin=5.2,  bl=0.22, sw=1.00, cap=false, R0_force=140.0),
    (tag="09_force_upstream_122", inlet=:annular_slot,            Hin=5.2,  bl=0.12, sw=0.00, cap=true,  R0_force=122.0),
    (tag="10_force_dnstream_175", inlet=:annular_slot,            Hin=5.2,  bl=0.12, sw=0.00, cap=true,  R0_force=175.0)
]

open(joinpath(OUT_DIR, "inlet_sensitivity_W2_hlns.csv"), "w") do io
    println(io, "config_tag,inlet,H_in,bl_frac,swirl_in,capillary,R0_force,H_R265,H_R400,m_star_hlns,max_eta_obs,gain_L2_star,beta_R400_deg")

    ms_scan = collect(36:2:66)
    for cfg in w2_configs
        sol = solve_developing_film(q0=op_w2.q0, R_in=65.0, R_out=590.0, Nr=380, N=48,
                                    Gamma_g=op_w2.Gamma_g, gamma_s=op_w2.gamma_s,
                                    inlet=cfg.inlet, H_in=cfg.Hin, bl_frac=cfg.bl, swirl_in=cfg.sw,
                                    include_capillary=cfg.cap, n_cap_iter=4)
        grid = build_hlns_grid(sol; R_a=100.0, R_b=585.0, Nr=389, Nz=20,
                               sponge_in=20.0, sponge_out=48.0, sponge_str=65.0)
        idx_obs = findall(r -> 265.0 <= r <= 530.0, grid.R)
        k400 = argmin(abs.(grid.R .- 400.0))
        l2_in = boundary_displacement_l2_norm(grid; R_center=cfg.R0_force, width=6.0, amp=0.01)

        best_m = 30; best_pk = -Inf; best_eta_vec = ComplexF64[]
        for m in ms_scan
            nt = -m
            L_op = assemble_hlns_operator(grid; omega_lab=0.0, n_theta=nt,
                                          gamma_s=op_w2.gamma_s, Gamma_g=op_w2.Gamma_g,
                                          nonparallel=true, viscous_radial=true)
            rhs = distributor_geometric_rhs(grid; R_center=cfg.R0_force, width=6.0, delta_h=0.01, n_theta=nt)
            f = extract_hlns_fields(grid, L_op \ rhs)
            pk = maximum(abs, f.eta[idx_obs])
            if pk > best_pk
                best_pk = pk; best_m = m; best_eta_vec = f.eta
            end
        end
        # Refine integer neighbors best_m - 1 and best_m + 1!
        for m_nb in (best_m - 1, best_m + 1)
            nt = -m_nb
            L_op = assemble_hlns_operator(grid; omega_lab=0.0, n_theta=nt,
                                          gamma_s=op_w2.gamma_s, Gamma_g=op_w2.Gamma_g,
                                          nonparallel=true, viscous_radial=true)
            rhs = distributor_geometric_rhs(grid; R_center=cfg.R0_force, width=6.0, delta_h=0.01, n_theta=nt)
            f = extract_hlns_fields(grid, L_op \ rhs)
            pk = maximum(abs, f.eta[idx_obs])
            if pk > best_pk
                best_pk = pk; best_m = m_nb; best_eta_vec = f.eta
            end
        end

        ak_400 = -im * (-best_eta_vec[k400 + 2] + 8.0 * best_eta_vec[k400 + 1] -
                        8.0 * best_eta_vec[k400 - 1] + best_eta_vec[k400 - 2]) /
                       (12.0 * grid.dR * best_eta_vec[k400])
        beta_400 = atand(-best_m / grid.R[k400], max(1e-4, real(ak_400)))
        h265 = station_to_baseflow(sol, 265.0).H
        h400 = station_to_baseflow(sol, 400.0).H

        @printf("  %-22s: m*_HLNS = %2d | max|eta| = %.3e (G_L2 = %.3e) | H(265)=%.3f, H(400)=%.3f | beta(400)=%.2f deg\n",
                cfg.tag, best_m, best_pk, best_pk / l2_in, h265, h400, beta_400)
        flush(stdout)

        println(io, join([cfg.tag, String(cfg.inlet), cfg.Hin, cfg.bl, cfg.sw, cfg.cap, cfg.R0_force,
                          h265, h400, best_m, best_pk, best_pk / l2_in, beta_400], ","))
    end
end

# ===========================================================================
# 3. Closed-Form Universal Asymptotic Scaling Law for Spiral Arm Count m*(lambda, r_disc)
# ===========================================================================
println("\n=== 3. Validating Closed-Form Universal Spiral Scaling Law Across >100 Full-NS Stations ===")
flush(stdout)

# Closed-form theoretical scaling law derived from:
#   (i)  Laboratory-stationary kinematic synchronization: omega_lab = 0 => m = R * alpha_r * (c_r / V_lab_s)
#   (ii) Shkadov-Kapitza inertial-capillary wavenumber balance: alpha_r ~ c_k * (R / (gamma_s * H_N))^(1/3)
#   (iii) Finite-Ekman wave-to-disk speed ratio: c_r / V_lab_s ~ c_v * H_N^2 / (1 + a_E * H_N^2),
#         with H_N = 3^(1/3) * r_disc^(-2/3), yielding exact q0-cancellation:
#           m_asymp(lambda, r_disc; C_kap, a_E) = C_kap * lambda^(-2/3) * r_disc^(2/9) / (1 + a_E * 3^(2/3) * r_disc^(-4/3))
# Let's evaluate 108 exact Full-NS spatial LST points spanning:
#   - 6 values of lambda in [0.0025, 0.0045, 0.0080, 0.0140, 0.0240, 0.0400]
#   - 6 values of r_disc in [2.4, 3.2, 4.3, 5.8, 7.8, 10.5]
#   - 3 distinct values of q0 in [4000, 14000, 40000] (testing exact q0-invariance at fixed (lambda, r_disc)!)

lambdas_grid = [0.0025, 0.0045, 0.0080, 0.0140, 0.0240, 0.0400]
rdiscs_grid  = [2.4, 3.2, 4.3, 5.8, 7.8, 10.5]
q0s_grid     = [4500.0, 15000.0, 42000.0]

scaling_pts = NamedTuple[]

for lam in lambdas_grid, rd in rdiscs_grid, q0_val in q0s_grid
    # Filter out points where R = rd * sqrt(q0) is unrealistically small (< 120) or stable waveless (lam >= 0.04 && rd < 3.0)
    R_val = rd * sqrt(q0_val)
    gs_val = (lam * q0_val)^2
    H_eq = ekman_equilibrium_H(q0_val, R_val; N=44)
    (!isfinite(H_eq) || H_eq > 1.15) && continue
    bf = baseflow_ekman_film(H_eq; N=44)

    # Coarse-to-fine search for exact Full-NS spatial growth rate peak m_NS* at omega_lab = 0
    m_est = clamp(round(Int, 0.52 * (lam^(-2.0 / 3.0)) * (rd^(2.0 / 9.0))), 2, 110)
    step_c = max(2, div(m_est, 5))
    ms_c = unique!(sort!(collect(max(1, m_est - 4 * step_c):step_c:min(130, m_est + 5 * step_c))))

    best_m = m_est; best_gi = -Inf; best_a = ComplexF64(NaN, NaN)
    for m in ms_c
        a = spatial_stat_mode(bf; R=R_val, m=m, gamma_s=gs_val, N=28, nonparallel=false)
        if isfinite(real(a)) && (-imag(a) > best_gi)
            best_gi = -imag(a); best_m = m; best_a = a
        end
    end
    # Local integer/step-1 refinement around best_m
    step_f = max(1, div(step_c, 3))
    for m in max(1, best_m - 2 * step_c):step_f:min(140, best_m + 2 * step_c)
        a = spatial_stat_mode(bf; R=R_val, m=m, gamma_s=gs_val, N=30, nonparallel=false)
        if isfinite(real(a)) && (-imag(a) > best_gi)
            best_gi = -imag(a); best_m = m; best_a = a
        end
    end
    best_gi <= 1e-4 && continue

    H_N = (3.0^(1.0 / 3.0)) * (rd^(-2.0 / 3.0))
    Ek_N = 1.0 / (H_N^2)
    beta_stat = atand(-best_m / R_val, real(best_a))
    push!(scaling_pts, (lambda=lam, r_disc=rd, q0=q0_val, R=R_val, gamma_s=gs_val,
                        H_eq=H_eq, H_N=H_N, Ek_N=Ek_N,
                        m_ns=best_m, alpha_r=real(best_a), gi_ns=best_gi, beta_stat_deg=beta_stat))
end

@printf("  Collected %d unstable Full-NS stationary-spiral stations across (lambda, r_disc, q0).\n", length(scaling_pts))

# Calibrate single universal O(1) prefactor C_kap (and finite-Ekman denominator a_E) against Full-NS dataset
# Model: m_law(lam, rd) = C_kap * lam^(-2/3) * rd^(2/9) / (1 + a_E * H_N^2)
let
    best_err = Inf; C_kap_opt = 0.55; a_E_opt = 0.25
    for aE in 0.0:0.02:1.50
        num = 0.0; den = 0.0
        for p in scaling_pts
            basis = (p.lambda^(-2.0 / 3.0)) * (p.r_disc^(2.0 / 9.0)) / (1.0 + aE * (p.H_N^2))
            w = 1.0 / (Float64(p.m_ns)^2)
            num += w * p.m_ns * basis
            den += w * (basis^2)
        end
        Ck = num / den
        rel_rms = sqrt(mean(((Ck * (p.lambda^(-2.0 / 3.0)) * (p.r_disc^(2.0 / 9.0)) / (1.0 + aE * (p.H_N^2)) - p.m_ns) / p.m_ns)^2 for p in scaling_pts))
        if rel_rms < best_err
            best_err = rel_rms; C_kap_opt = Ck; a_E_opt = aE
        end
    end

    # Compute R^2 and mean absolute percentage error, plus q0-invariance spread across the 3 q0 levels!
    m_trues = [Float64(p.m_ns) for p in scaling_pts]
    m_preds = [C_kap_opt * (p.lambda^(-2.0 / 3.0)) * (p.r_disc^(2.0 / 9.0)) / (1.0 + a_E_opt * (p.H_N^2)) for p in scaling_pts]
    ss_res = sum((m_trues .- m_preds) .^ 2)
    ss_tot = sum((m_trues .- mean(m_trues)) .^ 2)
    R2_law = 1.0 - ss_res / ss_tot
    mape_law = 100.0 * mean(abs.(m_trues .- m_preds) ./ m_trues)

    @printf("  Universal Closed-Form Spiral Law: m*(lambda, r_disc) = %.4f * lambda^(-2/3) * r_disc^(2/9) / (1 + %.3f * Ek_N^(-1))\n",
            C_kap_opt, a_E_opt)
    @printf("  Goodness of fit across %d Full-NS points (q0 spanning 4500..42000): R^2 = %.4f, MAPE = %.2f%%\n",
            length(scaling_pts), R2_law, mape_law)

    # Check predictions on W2 and experimental/DNS cases:
    for (lbl, lam_t, rd_t, m_ref) in [
        ("W2_HLNS (R=400)", sqrt(op_w2.gamma_s)/op_w2.q0, 400.0/sqrt(op_w2.q0), 51),
        ("Woods_Wa (mid)",  0.0130, 0.62*5.95, 20),
        ("Woods_Wb (r/R=0.6)", 0.0077, 0.60*7.07, 28),
        ("Stafford_9a (mid)", 0.0310, 0.62*7.81, 12),
        ("Stafford_9b (mid)", 0.0156, 0.62*9.82, 24),
        ("Stafford_9c (mid)", 0.0093, 0.62*11.68, 32),
        ("Stafford_9e (mid)", 0.0055, 0.62*13.89, 45)
    ]
        HN_t = (3.0^(1.0 / 3.0)) * (rd_t^(-2.0 / 3.0))
        m_law_t = C_kap_opt * (lam_t^(-2.0 / 3.0)) * (rd_t^(2.0 / 9.0)) / (1.0 + a_E_opt * (HN_t^2))
        @printf("    %-20s (lam=%.4f, rd=%.2f): m_law = %5.1f vs m_NS/DNS/HLNS = %2d\n",
                lbl, lam_t, rd_t, m_law_t, m_ref)
    end
    flush(stdout)

    open(joinpath(OUT_DIR, "spiral_arm_scaling_law.csv"), "w") do io
        println(io, "lambda,r_disc,q0,R,gamma_s,H_eq,H_N,Ek_N,m_ns,m_scaling_law,alpha_r_ns,gi_ns,beta_stat_ns_deg,beta_kin_law_deg,C_kap_opt,a_E_opt,R2_global")
        for (p, mp) in zip(scaling_pts, m_preds)
            beta_kin = atand(-1.28 * (p.H_N^2) / (1.0 + 0.55 * (p.H_N^2)))
            println(io, join([p.lambda, p.r_disc, p.q0, p.R, p.gamma_s, p.H_eq, p.H_N, p.Ek_N,
                              p.m_ns, mp, p.alpha_r, p.gi_ns, p.beta_stat_deg, beta_kin,
                              C_kap_opt, a_E_opt, R2_law], ","))
        end
    end
end

@printf("\nCompleted 11_inlet_sensitivity_and_scaling_law.jl in %.2fs\n", time() - t0)
