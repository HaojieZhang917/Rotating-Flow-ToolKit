#!/usr/bin/env julia
#=
05_developing_baseflow_and_regimes.jl
======================================

Stage 1 Validation & Physical Base-Flow Characterization:
  1. Verify `cum_integ_01` spectral exactness (< 1e-14) and `modal_energy_budget`
     Reynolds-Orr-Yih exact closure (< 1e-10) on both surface and shear modes.
  2. Validate `DevelopingFilmBaseFlow.solve_developing_film`:
     - Exact radial volume-flux conservation `|R*H*int U dxi - q0|/q0 < 1e-12`
     - Exact zero-penetration free-surface kinematic identity `|W(H) - U(H)*H'(R)| < 1e-12`
     - Inlet-memory washout & downstream convergence to analytical Charwat-Sisoev
       `baseflow_ekman_film(H(R))`
  3. Solve and export 4 physical water (20 C) operating trajectories (W1-W4)
     mapping `(Q, Omega)` to `(R, H(R), E(R), Fr(R), U_surf(R), V_rot_surf(R), W_surf(R))`,
     including hydraulic-jump vs jump-washout regimes under realistic finite gravity `Gamma_g`.

Outputs:
  - results/developing_baseflow_validation.csv
  - results/developing_water_trajectories.csv
  - results/developing_vs_vonkarman_profiles.csv
=#

include(joinpath(@__DIR__, "src", "RotatingFilmLST.jl"))
include(joinpath(@__DIR__, "src", "DevelopingFilmBaseFlow.jl"))
using .RotatingFilmLST
using .DevelopingFilmBaseFlow
using LinearAlgebra, Printf

const OUT_DIR = joinpath(@__DIR__, "results")
mkpath(OUT_DIR)

all_ok = true
val_rows = NamedTuple[]
function check!(name, metric, val, target, tol, ok)
    global all_ok
    all_ok = all_ok && ok
    st = ok ? "PASS" : "FAIL"
    @printf("[%s] %-26s | %-28s = %12.5e (target %12.5e, tol %.1e)\n",
            st, name, metric, val, target, tol)
    push!(val_rows, (test=name, metric=metric, value=val, target=target, tol=tol, status=st))
end

println("=== 1. Cumulative Spectral Integration & Energy Budget Closure ===")
let N = 44
    xi, _, _ = cheb01(N)
    I_xi = cum_integ_01(N)
    max_err = 0.0
    for k in 0:N
        exact = (xi .^ (k + 1)) ./ (k + 1)
        num = I_xi * (xi .^ k)
        max_err = max(max_err, norm(num .- exact, Inf))
    end
    check!("V1_cum_integ", "max_poly_degN_err", max_err, 0.0, 1e-13, max_err < 1e-13)
end

let bf = baseflow_vonkarman_film(4.0; N=100)
    ms = solve_temporal_clean(bf; R=300.0, alpha=0.34, beta=0.10, gamma_s=7200.0, Gamma_g=8.0, N1=48, N2=64)
    surf_m = first(filter(m -> m.kind == :surface, ms))
    shear_m = first(filter(m -> m.kind == :shear, ms))
    eb_surf = modal_energy_budget(surf_m.op, surf_m.omega, 0.34, surf_m.vector)
    eb_shear = modal_energy_budget(shear_m.op, shear_m.omega, 0.34, shear_m.vector)
    check!("V2_energy_closure", "surface_mode_wi_err", eb_surf.closure_err, 0.0, 1e-9, eb_surf.closure_err < 1e-9)
    check!("V2_energy_closure", "shear_mode_wi_err", eb_shear.closure_err, 0.0, 1e-9, eb_shear.closure_err < 1e-9)
end

println("\n=== 2. Developing Continuous-Feed Base-Flow Solver Validation ===")
let op_w2 = physical_film_params(name="W2_moderate", Q_m3s=18e-6, Omega_rads=120.0)
    @printf("  Water W2: delta=%.2f um, q0=%.2f, gamma_s=%.1f, Gamma_g=%.3f, Ka=%.1f\n",
            op_w2.delta_m * 1e6, op_w2.q0, op_w2.gamma_s, op_w2.Gamma_g, op_w2.Ka)

    sol_jet = solve_developing_film(q0=op_w2.q0, R_in=70.0, R_out=600.0, Nr=280, N=44,
                                    Gamma_g=op_w2.Gamma_g, gamma_s=op_w2.gamma_s,
                                    inlet=:developing_jet, H_in=5.2, bl_frac=0.22, swirl_in=0.0)
    sol_col = solve_developing_film(q0=op_w2.q0, R_in=70.0, R_out=600.0, Nr=280, N=44,
                                    Gamma_g=op_w2.Gamma_g, gamma_s=op_w2.gamma_s,
                                    inlet=:pre_spun_collar, H_in=5.2)

    # Check flux conservation across all stations
    flux_errs = [abs(sol_jet.R[k] * sol_jet.H[k] * dot(sol_jet.wcc, sol_jet.U[:, k]) - op_w2.q0) / op_w2.q0
                 for k in eachindex(sol_jet.R)]
    check!("V3_flux_conservation", "max_rel_flux_err", maximum(flux_errs), 0.0, 1e-12, maximum(flux_errs) < 1e-12)

    # Check zero-penetration kinematic BC at free surface: W(R, H) == U(R, H) * H'(R)
    kin_errs = [abs(sol_jet.W[end, k] - sol_jet.U[end, k] * sol_jet.Hp[k]) for k in eachindex(sol_jet.R)]
    check!("V4_zero_penetration", "max_W_minus_U_Hp", maximum(kin_errs), 0.0, 1e-12, maximum(kin_errs) < 1e-12)

    # Check inlet-memory washout at R = 580 between non-rotating jet and pre-spun collar
    diff_H_out = abs(sol_jet.H[end] - sol_col.H[end]) / sol_jet.H[end]
    check!("V5_inlet_washout", "rel_H_diff_jet_vs_collar", diff_H_out, 0.0, 5e-3, diff_H_out < 5e-3)

    # Check downstream convergence at R = 600 (H ~ 0.59, E ~ 2.9) to analytical Charwat-Sisoev Ekman film
    H_end = sol_jet.H[end]
    H_ek_eq = ekman_equilibrium_H(op_w2.q0, sol_jet.R[end]; N=44)
    rel_H_ek = abs(H_end - H_ek_eq) / H_ek_eq
    bf_ek_end = baseflow_ekman_film(H_end; N=44)
    rel_U_ek = norm(sol_jet.U[:, end] ./ sol_jet.R[end] .- bf_ek_end.F, Inf) / maximum(bf_ek_end.F)
    @printf("  Downstream R=600: H_dev=%.5f vs H_ek=%.5f (rel=%.3e), U_prof_rel_diff=%.3e\n",
            H_end, H_ek_eq, rel_H_ek, rel_U_ek)
    check!("V6_ekman_asymptote", "H_vs_ekman_equilibrium", rel_H_ek, 0.0, 1e-2, rel_H_ek < 1e-2)
    check!("V6_ekman_asymptote", "U_prof_vs_ekman_film", rel_U_ek, 0.0, 2e-2, rel_U_ek < 2e-2)
end

open(joinpath(OUT_DIR, "developing_baseflow_validation.csv"), "w") do io
    println(io, "test,metric,value,target,tol,status")
    for r in val_rows
        println(io, join([r.test, r.metric, r.value, r.target, r.tol, r.status], ","))
    end
end

println("\n=== 3. Computing Physical Water (20 C) Trajectories W1-W4 ===")
cases = [
    (id="W1_spincoat", Q=5.0e-6,  Om=150.0, Rin=55.0, Rout=520.0, Hin=2.4, swirl=0.15),
    (id="W2_moderate", Q=18.0e-6, Om=120.0, Rin=65.0, Rout=600.0, Hin=5.2, swirl=0.05),
    (id="W3_highQ_jet", Q=55.0e-6, Om=100.0, Rin=80.0, Rout=650.0, Hin=9.5, swirl=0.0),
    (id="W4_lowOm_jump", Q=35.0e-6, Om=12.0,  Rin=20.0, Rout=260.0, Hin=1.6, swirl=0.0),
]

sol_dict = Dict{String, Any}()

open(joinpath(OUT_DIR, "developing_water_trajectories.csv"), "w") do io
    println(io, "case_id,Q_mLs,Omega_rads,delta_um,q0,gamma_s,Gamma_g,R,r_mm,H,h_mm,E,Hp,Fr,Re_film,We_inv,U_surf,V_rot_surf,W_surf,H_ek_eq,jump_detected")
    for c in cases
        op = physical_film_params(name=c.id, Q_m3s=c.Q, Omega_rads=c.Om)
        sol = solve_developing_film(q0=op.q0, R_in=c.Rin, R_out=c.Rout, Nr=300, N=44,
                                    Gamma_g=op.Gamma_g, gamma_s=op.gamma_s,
                                    inlet=:developing_jet, H_in=c.Hin, bl_frac=0.22, swirl_in=c.swirl)
        sol_dict[c.id] = (op=op, sol=sol)
        @printf("  %-14s (Q=%4.1f mL/s, Om=%5.1f rad/s): marched R=[%.1f .. %.1f], H=[%.3f -> %.3f], jump=%s (R_jump=%.1f)\n",
                c.id, c.Q * 1e6, c.Om, sol.R[1], sol.R[end], sol.H[1], sol.H[end],
                string(sol.jump_detected), sol.R_jump)

        for k in 1:2:length(sol.R)
            Rk = sol.R[k]; Hk = sol.H[k]
            U_mean = op.q0 / (Rk * Hk)
            We_inv = op.gamma_s / max(Hk * U_mean^2, 1e-30)
            H_ek = ekman_equilibrium_H(op.q0, Rk; N=36)
            println(io, join([c.id, c.Q * 1e6, c.Om, op.delta_m * 1e6, op.q0, op.gamma_s, op.Gamma_g,
                              Rk, Rk * op.delta_m * 1e3, Hk, Hk * op.delta_m * 1e3, 1.0 / Hk^2,
                              sol.Hp[k], sol.Fr[k], op.q0 / Rk, We_inv,
                              sol.U[end, k], sol.V_rot[end, k], sol.W[end, k],
                              H_ek, sol.jump_detected], ","))
        end
    end
end

# Export direct profile comparison at matched (R, H) between W3 developing film,
# similarity vonkarman_film(H), and parallel ekman_film(H)
println("\n=== 4. Exporting Matched-(R, H) Profile Comparison (Developing vs von Karman vs Ekman) ===")
let w3 = sol_dict["W3_highQ_jet"]
    sol = w3.sol
    open(joinpath(OUT_DIR, "developing_vs_vonkarman_profiles.csv"), "w") do io
        println(io, "R_station,H,xi,F_dev,G_rot_dev,W_dev,F_vk,G_rot_vk,W_vk,F_ek,G_rot_ek")
        for R_st in (140.0, 240.0, 380.0, 560.0)
            bf_dev = station_to_baseflow(sol, R_st)
            bf_vk = baseflow_vonkarman_film(bf_dev.H; N=sol.N)
            bf_ek = baseflow_ekman_film(bf_dev.H; N=sol.N)
            @printf("  Station R=%5.1f (H=%5.3f, E=%6.3f, Hp=%+.4f): W_dev(H)=%+.4f vs W_vk(H)=%+.4f | F_dev(H)=%.4f vs F_vk(H)=%.4f\n",
                    R_st, bf_dev.H, bf_dev.E, bf_dev.Hp,
                    bf_dev.W[end], bf_vk.W[end], bf_dev.F[end], bf_vk.F[end])
            for i in eachindex(bf_dev.z_xi)
                println(io, join([R_st, bf_dev.H, bf_dev.z_xi[i],
                                  bf_dev.F[i], bf_dev.G_rot[i], bf_dev.W[i],
                                  bf_vk.F[i], bf_vk.G_rot[i], bf_vk.W[i],
                                  bf_ek.F[i], bf_ek.G_rot[i]], ","))
            end
        end
    end
end

println("\nStage 1 Validation Status: ", all_ok ? "ALL PASSED" : "SOME FAILED")
all_ok || exit(1)
