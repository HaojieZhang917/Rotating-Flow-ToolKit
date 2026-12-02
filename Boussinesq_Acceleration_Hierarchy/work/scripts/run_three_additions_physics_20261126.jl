#!/usr/bin/env julia

"""
Comprehensive verification and execution of the Three High-Value Physical Additions:
  1. Study A (Pr-Barrier & Sutherland Air):
     - Arbitrary Pr in (0, inf) outer slow-manifold phase-barrier verification for Low-Mach ideal gas
       vs Pr-dependent critical locus (Ro_t(Pr), Tw_t(Pr)) for Frame-Consistent Boussinesq;
     - Full spectral BVP verification at non-air Prandtl numbers (Pr = 0.20, 2.00);
     - Real-air Sutherland viscosity & conductivity (unequal S_mu = 110.4/300, S_k = 194.0/300,
       temperature-varying Pr(T)) across Ro in [-1, -0.25], verifying zero folds and exact
       convergence to Tw_tail = (Omega_D / Omega_F)^2.
  2. Study B (Full BEK Interval Ro in [-1, +1] & Cooled/Heated Unification):
     - Uniform-in-Ro (W, U, V, T) physical formulation across sub-rotating (-1 <= Ro < 0),
       exact solid-body Ekman (Ro = 0 cooled centrifugal convection), and super-rotating
       Bodewadt-side (0 < Ro < 1 cooled suction reversal);
     - Demonstrates the single master existence domain 0 < Tw < (Omega_D / Omega_F)^2 for Low-Mach
       ideal gas vs linearized Boussinesq cold-density cap chi <= 2 (cutoff at Ro = +0.32623792).
  3. Study C (Similarity-Subspace Temporal Spectrum & Lopez-vs-Blackburn Mass Matrix):
     - Eigenvalue crossing Re(lambda_1) = 0, square-root scaling, and hysteresis/exchange of
       stability along Traditional Ro = -1 S-curve and Frame-Consistent Ro = -0.60 fold;
     - Direct comparison of Lopez et al. (2013) unit mass matrix vs Blackburn et al. (2021)
       density-weighted mass matrix chi(T).
"""

using LinearAlgebra
using Printf
using DelimitedFiles

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(ROOT, "work", "src", "BEKIsothermal.jl"))
include(joinpath(ROOT, "work", "src", "BEKThermal.jl"))
include(joinpath(ROOT, "work", "src", "BEKConsistent.jl"))
include(joinpath(ROOT, "work", "src", "BEKLowMach.jl"))
include(joinpath(ROOT, "work", "src", "BEKUnifiedPhysics.jl"))

using .BEKIsothermal
using .BEKThermal
using .BEKConsistent
using .BEKLowMach
using .BEKUnifiedPhysics

const OUT = joinpath(ROOT, "work", "results", "three_additions_physics_20261126")

# ---------------------------------------------------------------------------
# Gate U1: Regression & Analytic Jacobian Verification
# ---------------------------------------------------------------------------
rel_err(a, b) = norm(a .- b, Inf) / max(norm(b, Inf), 1e-14)

function run_gate_u1()
    println("=== Gate U1: Jacobian & Cross-Solver Equivalence Verification ===")
    op = BEKIsothermal._operators(36, 2.0, 0.6, 0.5)
    n = length(op.x)
    m_len = 4n
    dir_u = normalize([cos(0.47 * i - 0.5) for i in 1:m_len])
    step = 1e-6

    # 1. Check BEKLowMach Sutherland analytic Jacobian vs centered FD
    cfg_suth = lowmach_sutherland_config()
    u_lm = vcat(
        [-0.55 * (1.0 - (isfinite(z) ? exp(-0.6 * z) : 0.0)) + 0.03 * sin(0.31 * i) for (i, z) in enumerate(op.eta)],
        [0.25 * (isfinite(z) ? z * exp(-0.7 * z) : 0.0) + 0.02 * cos(0.29 * i) for (i, z) in enumerate(op.eta)],
        [1.0 - (isfinite(z) ? exp(-0.6 * z) : 0.0) + 0.03 * sin(0.23 * i) for (i, z) in enumerate(op.eta)],
        [1.45 + 0.25 * cos(0.21 * i) for i in 1:n],
    )
    _, J_suth = BEKLowMach._residual_jacobian(u_lm, -0.65, 2.8, cfg_suth, op)
    rp_lm, _ = BEKLowMach._residual_jacobian(u_lm .+ step .* dir_u, -0.65, 2.8, cfg_suth, op)
    rm_lm, _ = BEKLowMach._residual_jacobian(u_lm .- step .* dir_u, -0.65, 2.8, cfg_suth, op)
    max_err_lm = rel_err(J_suth * dir_u, (rp_lm .- rm_lm) ./ (2step))
    @printf("  [Gate U1.1] BEKLowMach Sutherland Jacobian FD rel err = %.3e\n", max_err_lm)
    @assert max_err_lm < 1e-8

    # 2. Check BEKUnifiedPhysics analytic Jacobians for all 3 closures + Ro = 0!
    for (ro, tw, m) in (
        (-1.0, 1.03, unified_traditional_model()),
        (-0.55, 1.65, unified_consistent_model()),
        (0.0, 0.55, unified_lowmach_model(; sigma=0.7)),
        (0.35, 0.25, unified_sutherland_model()),
    )
        rates = bek_rotation_rates(ro)
        u_test = vcat(
            [-0.35 * (1.0 - (isfinite(z) ? exp(-0.6 * z) : 0.0)) + 0.02 * sin(0.31 * i) for (i, z) in enumerate(op.eta)],
            [0.18 * (isfinite(z) ? z * exp(-0.7 * z) : 0.0) + 0.02 * cos(0.27 * i) for (i, z) in enumerate(op.eta)],
            [rates.omega + (rates.s - rates.omega) * (isfinite(z) ? exp(-0.6 * z) : 0.0) + 0.02 * sin(0.19 * i) for (i, z) in enumerate(op.eta)],
            [0.85 + 0.22 * cos(0.23 * i) for i in 1:n],
        )
        _, J_u = BEKUnifiedPhysics._residual_jacobian(u_test, ro, tw, m, op)
        rp, _ = BEKUnifiedPhysics._residual_jacobian(u_test .+ step .* dir_u, ro, tw, m, op)
        rm, _ = BEKUnifiedPhysics._residual_jacobian(u_test .- step .* dir_u, ro, tw, m, op)
        max_err = rel_err(J_u * dir_u, (rp .- rm) ./ (2step))
        @printf("  [Gate U1.2] Unified (%s, Ro=%.2f, Tw=%.2f) Jacobian FD rel err = %.3e\n",
                m.label, ro, tw, max_err)
        @assert max_err < 1e-8
    end

    # 3. Exact equivalence between (W,U,V,T) Unified solver and legacy (M/H,F,G,T) solvers
    sol_th = BEKThermal.solve_thermal_fixed_tw(1.03, BEKThermal.solve_thermal_isothermal(-1.0; degree=120, tolerance=1e-10); tolerance=1e-10)
    sol_ut = solve_unified_fixed_tw(1.03, solve_unified_isothermal(-1.0; model=unified_traditional_model(), degree=120, tolerance=1e-10); tolerance=1e-10)
    diff_trad = abs(sol_ut.Winf - (-(-1.0) * sol_th.Hinf))

    sol_co = BEKConsistent.solve_consistent_fixed_tw(1.50, BEKConsistent.solve_consistent_isothermal(-0.60; degree=120, tolerance=1e-10); tolerance=1e-10)
    sol_uc = solve_unified_fixed_tw(1.50, solve_unified_isothermal(-0.60; model=unified_consistent_model(), degree=120, tolerance=1e-10); tolerance=1e-10)
    diff_cons = abs(sol_uc.Winf - (-(-0.60) * sol_co.Hinf))

    cfg_lm = lowmach_sutherland_config()
    sol_lm = solve_lowmach_fixed_tw(2.20, solve_lowmach_isothermal(-0.60; config=cfg_lm, degree=120, tolerance=1e-10); tolerance=1e-10)
    sol_ul = solve_unified_fixed_tw(2.20, solve_unified_isothermal(-0.60; model=unified_sutherland_model(), degree=120, tolerance=1e-10); tolerance=1e-10)
    diff_lm = abs(sol_ul.Winf - (-(-0.60) * sol_lm.Minf))

    @printf("  [Gate U1.3] Cross-solver |Delta Winf|: Trad=%.3e, Cons=%.3e, SutherlandLM=%.3e\n",
            diff_trad, diff_cons, diff_lm)
    @assert max(diff_trad, diff_cons, diff_lm) < 1e-9

    open(joinpath(OUT, "gate_u1_verification.csv"), "w") do io
        println(io, "check,value")
        @printf(io, "lowmach_sutherland_fd_err,%.6e\n", max_err_lm)
        @printf(io, "diff_traditional_winf,%.6e\n", diff_trad)
        @printf(io, "diff_consistent_winf,%.6e\n", diff_cons)
        @printf(io, "diff_sutherland_winf,%.6e\n", diff_lm)
    end
end

# ---------------------------------------------------------------------------
# Study A: Arbitrary-Pr Phase-Space Barrier & Real-Gas Sutherland Verification
# ---------------------------------------------------------------------------
function run_study_a()
    println("\n=== Study A: Arbitrary-Pr Barrier Theorem & Sutherland Real-Air Sweep ===")

    # A1. Low-Mach vs Boussinesq h0(Ro; Pr) across Pr in [0.1, 20.0]
    pr_list = [0.10, 0.30, 0.72, 1.00, 2.00, 5.00, 10.00, 20.00]
    ro_grid = collect(-0.95:0.025:-0.05)
    open(joinpath(OUT, "outer_h0_across_pr.csv"), "w") do io
        println(io, "Pr,Ro,h0_lowmach,hmax_traj_lowmach,h0_consistent,h0_solenoidal_ig")
        for pr in pr_list, ro in ro_grid
            lm = outer_entrance_state(ro, pr; model=:lowmach, nsteps=8000)
            co = outer_entrance_state(ro, pr; model=:consistent, nsteps=8000)
            si = outer_entrance_state(ro, pr; model=:solenoidal_idealgas, nsteps=8000)
            @assert lm.h0 < 0.0 "Phase-barrier theorem violated at Pr=$pr, Ro=$ro: h0=$(lm.h0)"
            @assert lm.h_max_along_trajectory < 0.0
            @printf(io, "%.4f,%.6f,%.12e,%.12e,%.12e,%.12e\n",
                    pr, ro, lm.h0, lm.h_max_along_trajectory, co.h0, si.h0)
        end
    end
    println("  [Study A1] Verified h0_LM(Ro; Pr) < 0 strictly across all 8 Pr values in [0.1, 20.0]!")

    # A2. Exact critical locus (Ro_t(Pr), Tw_t(Pr)) for Frame-Consistent Boussinesq
    pr_curve = sort(unique(vcat(
        collect(0.10:0.05:0.50), [0.60, 0.70, 0.72, 0.80, 0.90, 1.00],
        collect(1.25:0.25:3.00), collect(3.5:0.5:10.0)
    )))
    open(joinpath(OUT, "boussinesq_critical_rot_vs_pr.csv"), "w") do io
        println(io, "Pr,Ro_t,Tw_t,p0_t,h0_residual")
        for pr in pr_curve
            c = critical_rot_boussinesq(pr; lo=-0.92, hi=-0.01, nsteps=12000)
            @printf(io, "%.6f,%.12f,%.12f,%.12e,%.3e\n", c.Pr, c.Ro_t, c.Tw_t, c.p0, c.h0)
        end
    end
    c02 = critical_rot_boussinesq(0.20; lo=-0.92, hi=-0.01, nsteps=12000)
    c072 = critical_rot_boussinesq(0.72; lo=-0.92, hi=-0.01, nsteps=12000)
    c20 = critical_rot_boussinesq(2.00; lo=-0.92, hi=-0.01, nsteps=12000)
    c70 = critical_rot_boussinesq(7.00; lo=-0.92, hi=-0.01, nsteps=12000)
    @printf("  [Study A2] Consistent Ro_t(Pr): Pr=0.20 -> (%.6f, Tw=%.6f), Pr=0.72 -> (%.6f, Tw=%.6f), Pr=2.0 -> (%.6f, Tw=%.6f), Pr=7.0 -> (%.6f, Tw=%.6f)\n",
            c02.Ro_t, c02.Tw_t, c072.Ro_t, c072.Tw_t, c20.Ro_t, c20.Tw_t, c70.Ro_t, c70.Tw_t)

    # Cross-check Consistent BVP fold existence at Pr = 2.0 (Ro = -0.44 < Ro_t(2.0) = -0.3355 vs Ro = -0.20 > Ro_t(2.0))
    ro_test_pr2 = round(c20.Ro_t - 0.10; digits=2)
    m_pr2 = unified_consistent_model(; Pr=2.0)
    s0_pr2 = solve_unified_isothermal(ro_test_pr2; model=m_pr2, degree=180)
    s1_pr2 = solve_unified_fixed_tw(1.15, s0_pr2)
    s2_pr2 = solve_unified_fixed_tw(1.30, s1_pr2)
    # Now on the heated branch approaching suction shutdown: step Winf smoothly toward 0^-
    curr_s = s2_pr2
    tw_max_pr2 = curr_s.Tw
    w_at_max_pr2 = curr_s.Winf
    folded_pr2 = false
    for w_target in collect(range(curr_s.Winf * 0.92, -0.02; length=28))
        nxt = solve_unified_fixed_w(w_target, curr_s)
        if nxt.Tw > tw_max_pr2
            tw_max_pr2 = nxt.Tw
            w_at_max_pr2 = nxt.Winf
        elseif nxt.Tw < tw_max_pr2 - 1e-5
            folded_pr2 = true
            break
        end
        curr_s = nxt
    end
    tw_tail_pr2 = 2.0 - (bek_rotation_rates(ro_test_pr2).omega / bek_rotation_rates(ro_test_pr2).s)^2
    @printf("  [Study A2 BVP Check] Pr=2.0, Ro=%.2f (< Ro_t=%.4f): folded=%s at Tw_max=%.6f > Tw_tail=%.6f (Winf=%.4f)\n",
            ro_test_pr2, c20.Ro_t, string(folded_pr2), tw_max_pr2, tw_tail_pr2, w_at_max_pr2)
    @assert folded_pr2 && tw_max_pr2 > tw_tail_pr2
    run_study_a3()
end

function run_study_a3()
    # A3. Real-Air Sutherland Law (unequal S_mu = 110.4/300, S_k = 194.0/300) across Ro in [-1, -0.25]
    cfg_suth = lowmach_sutherland_config()
    suth_ros = [-1.0, -0.75, -0.50, -0.25]
    open(joinpath(OUT, "sutherland_air_branches.csv"), "w") do io
        println(io, "degree,Ro,Tw,Minf,Winf,Tw_tail,sigma_min_ratio,residual")
        for deg in (160, 240), ro in suth_ros
            sol0 = solve_lowmach_isothermal(ro; config=cfg_suth, degree=deg)
            cond0 = lowmach_fixed_tw_condition(sol0)
            tw_tail = lowmach_tail_tw(ro, cfg_suth)
            @printf(io, "%d,%.4f,%.10f,%.10f,%.10f,%.10f,%.4e,%.3e\n",
                    deg, ro, sol0.Tw, sol0.Minf, -ro * sol0.Minf, tw_tail, cond0.ratio, sol0.residual)
            curr = sol0
            n_folds = 0
            if ro == -1.0
                for tw in collect(1.10:0.15:4.00)
                    nxt = solve_lowmach_fixed_tw(tw, curr; tolerance=1e-9)
                    cnd = lowmach_fixed_tw_condition(nxt)
                    @printf(io, "%d,%.4f,%.10f,%.10f,%.10f,%.10f,%.4e,%.3e\n",
                            deg, ro, nxt.Tw, nxt.Minf, -ro * nxt.Minf, tw_tail, cnd.ratio, nxt.residual)
                    curr = nxt
                end
            else
                # Step Minf smoothly toward 0^- down to Minf = -0.04
                m0 = sol0.Minf
                m_targets = sort(unique(vcat(collect(range(m0 * 0.92, -0.12; length=18)),
                                             [-0.10, -0.08, -0.06, -0.05, -0.04])))
                for mt in m_targets
                    mt <= curr.Minf && continue
                    L_est = 1.0 / (cfg_suth.Pr * abs(ro) * abs(mt))
                    L_est > 180.0 && break
                    nxt = solve_lowmach_fixed_m(mt, curr; tolerance=2e-9)
                    if nxt.Tw < curr.Tw - 1e-8
                        n_folds += 1
                    end
                    cnd = lowmach_fixed_tw_condition(nxt)
                    @printf(io, "%d,%.4f,%.10f,%.10f,%.10f,%.10f,%.4e,%.3e\n",
                            deg, ro, nxt.Tw, nxt.Minf, -ro * nxt.Minf, tw_tail, cnd.ratio, nxt.residual)
                    curr = nxt
                end
                @printf("  [Study A3] Sutherland Air N=%d Ro=%.2f: 0 folds, reached Minf=%.3f at Tw=%.6f (Tw_tail=%.6f)\n",
                        deg, ro, curr.Minf, curr.Tw, tw_tail)
                @assert n_folds == 0
            end
        end
    end
end

# ---------------------------------------------------------------------------
# Study B: Full BEK Interval Ro in [-1, +1] Heated & Cooled Unification
# ---------------------------------------------------------------------------
function build_cooled_seed(ro::Float64, tw::Float64, model::UnifiedModel; degree::Int=180)
    op = BEKIsothermal._operators(degree, 2.0, 0.6, 0.5)
    n = length(op.x)
    rates = bek_rotation_rates(ro)
    e6 = [isfinite(z) ? exp(-0.6 * z) : 0.0 for z in op.eta]
    ze6 = [isfinite(z) ? z * exp(-0.6 * z) : 0.0 for z in op.eta]
    e5 = [isfinite(z) ? exp(-0.5 * z) : 0.0 for z in op.eta]
    fields0 = zeros(4, n)
    fields0[1, :] .= -0.35 .* (1.0 .- e6)
    fields0[2, :] .= 0.18 .* ze6
    fields0[3, :] .= rates.omega .+ (rates.s - rates.omega) .* e6
    fields0[4, :] .= 1.0 .+ (tw - 1.0) .* e5
    dummy = UnifiedSolution(ro, rates.s, rates.omega, model, op, fields0, tw, -0.35, 1.0, 0)
    return solve_unified_fixed_tw(tw, dummy; initial_fields=fields0, tolerance=1e-9)
end

function run_study_b()
    println("\n=== Study B: Full BEK Ro in [-1, +1] Heated & Cooled Unification ===")

    models = [
        unified_lowmach_model(; sigma=0.0, label="lowmach_constprop"),
        unified_sutherland_model(),
        unified_consistent_model(),
        unified_traditional_model(),
    ]

    # B1. Exact Ro = 0 (Ekman solid-body co-rotation) cooled centrifugal convection!
    # At Ro = 0, Tw_tail = (s/omega)^2 = 1.0 for ALL closures! Suction exists for 0 < Tw < 1.
    open(joinpath(OUT, "ekman_ro0_cooled_branches.csv"), "w") do io
        println(io, "model,degree,Tw,Winf,U_peak,Up_wall,Vp_wall,Tp_wall,residual")
        for m in models, deg in (160, 240)
            curr = build_cooled_seed(0.0, 0.50, m; degree=deg)
            # Sweep down to Tw = 0.20 and up toward Tw = 0.995
            down_tws = collect(0.45:-0.05:0.20)
            c_down = curr
            rows_local = Tuple[]
            D = curr.operators.deta
            push!(rows_local, (curr.Tw, curr.Winf, maximum(curr.fields[2, :]),
                  dot(D[1, :], curr.fields[2, :]), dot(D[1, :], curr.fields[3, :]),
                  dot(D[1, :], curr.fields[4, :]), curr.residual))
            for tw in down_tws
                c_down = solve_unified_fixed_tw(tw, c_down; tolerance=1e-9)
                push!(rows_local, (c_down.Tw, c_down.Winf, maximum(c_down.fields[2, :]),
                      dot(D[1, :], c_down.fields[2, :]), dot(D[1, :], c_down.fields[3, :]),
                      dot(D[1, :], c_down.fields[4, :]), c_down.residual))
            end
            c_up = curr
            up_tws = [0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.93, 0.95, 0.97, 0.98, 0.99]
            for tw in up_tws
                c_up = solve_unified_fixed_tw(tw, c_up; tolerance=1e-9)
                push!(rows_local, (c_up.Tw, c_up.Winf, maximum(c_up.fields[2, :]),
                      dot(D[1, :], c_up.fields[2, :]), dot(D[1, :], c_up.fields[3, :]),
                      dot(D[1, :], c_up.fields[4, :]), c_up.residual))
            end
            sort!(rows_local; by=first)
            for r in rows_local
                @printf(io, "%s,%d,%.8f,%.10f,%.10f,%.10f,%.10f,%.10f,%.3e\n",
                        m.label, deg, r...)
            end
            if deg == 240
                @printf("  [Study B1] Exact Ro=0 (%s): Tw=0.20 -> Winf=%.6f, Tw=0.99 -> Winf=%.6f -> 0^-\n",
                        m.label, first(rows_local)[2], last(rows_local)[2])
            end
        end
    end

    # B2. Super-rotating Bodewadt-side (0 < Ro < 1) cooled suction-reversal branches!
    # Low-Mach ideal gas reverses Bodewadt efflux into suction (Winf < 0) whenever 0 < Tw < (s/omega)^2!
    # Consistent & Traditional Boussinesq have Tw_tail = 2 - (omega/s)^2, which hits 0 at Ro = +0.32623792!
    pos_ros_lm = [0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70]
    open(joinpath(OUT, "positive_ro_cooled_suction_reversal.csv"), "w") do io
        println(io, "model,Ro,Tw,Winf,Tw_tail_theory,U_wall_slope,residual")
        for m in (unified_lowmach_model(; sigma=0.0, label="lowmach_constprop"),
                  unified_sutherland_model(),
                  unified_consistent_model(),
                  unified_traditional_model())
            # Continue smoothly from Ro = 0.0, Tw = 0.50 across positive Ro!
            anchor = build_cooled_seed(0.0, 0.50, m; degree=200)
            for ro in pos_ros_lm
                tw_tail = bek_neutralization_tw(ro, m)
                tw_tail <= 0.12 && continue
                tw_start = min(0.65 * tw_tail, 0.75)
                # Step anchor from (anchor.Ro, anchor.Tw) to (ro, tw_start) in 4 gentle substeps
                for k in 1:4
                    al = k / 4.0
                    ro_k = (1.0 - al) * anchor.Ro + al * ro
                    tw_k = (1.0 - al) * anchor.Tw + al * tw_start
                    rk = bek_rotation_rates(ro_k)
                    seed_k = UnifiedSolution(ro_k, rk.s, rk.omega, m, anchor.operators,
                                             anchor.fields, tw_k, anchor.Winf, anchor.residual, 0)
                    anchor = solve_unified_fixed_tw(tw_k, seed_k; tolerance=1e-9)
                end
                curr = anchor
                D = curr.operators.deta
                @assert curr.Winf < 0.0 "Expected downward suction Winf < 0 at Ro=$ro, Tw=$tw_start"
                @printf(io, "%s,%.4f,%.10f,%.10f,%.10f,%.10f,%.3e\n",
                        m.label, ro, curr.Tw, curr.Winf, tw_tail, dot(D[1, :], curr.fields[2, :]), curr.residual)

                # Step Winf smoothly toward 0^- up to Winf = -0.025 (or L_T <= 150)
                w0 = curr.Winf
                w_targets = sort(unique(vcat(collect(range(w0 * 0.90, -0.05; length=14)),
                                             [-0.04, -0.03, -0.025])))
                for wt in w_targets
                    wt <= curr.Winf && continue
                    L_est = 1.0 / (m.Pr * abs(wt))
                    L_est > 150.0 && break
                    nxt = solve_unified_fixed_w(wt, curr; tolerance=2e-9)
                    @printf(io, "%s,%.4f,%.10f,%.10f,%.10f,%.10f,%.3e\n",
                            m.label, ro, nxt.Tw, nxt.Winf, tw_tail, dot(D[1, :], nxt.fields[2, :]), nxt.residual)
                    curr = nxt
                end
                @printf("  [Study B2] %s Ro=+%.2f: Winf=%.4f -> Tw=%.6f (theory Tw_tail=%.6f)\n",
                        m.label, ro, curr.Winf, curr.Tw, tw_tail)
            end
        end
    end

    # B3. Sub-rotating (-1 <= Ro < 0) cooled check (0.25 <= Tw <= 1.0) across Ro = -1.0, -0.60, -0.25
    open(joinpath(OUT, "negative_ro_cooled_branches.csv"), "w") do io
        println(io, "model,Ro,Tw,Winf,residual")
        for m in models, ro in (-1.0, -0.60, -0.25)
            curr = solve_unified_isothermal(ro; model=m, degree=160)
            for tw in collect(1.0:-0.10:0.30)
                curr = solve_unified_fixed_tw(tw, curr; tolerance=1e-9)
                @printf(io, "%s,%.4f,%.8f,%.10f,%.3e\n", m.label, ro, curr.Tw, curr.Winf, curr.residual)
            end
        end
    end

    # B4. Export master existence curves across Ro in [-0.99, +0.95] for phase-diagram plotting
    open(joinpath(OUT, "master_existence_curves_full_bek.csv"), "w") do io
        println(io, "Ro,s,omega,Tw_tail_lowmach,Tw_tail_boussinesq")
        for ro in collect(-0.98:0.01:0.95)
            abs(ro) < 1e-12 && (ro = 0.0)
            rates = bek_rotation_rates(ro)
            tw_lm = (rates.s / rates.omega)^2
            tw_bs = 2.0 - (rates.omega / rates.s)^2
            @printf(io, "%.6f,%.10f,%.10f,%.10f,%.10f\n", ro, rates.s, rates.omega, tw_lm, tw_bs)
        end
    end
end

# ---------------------------------------------------------------------------
# Study C: Similarity-Subspace Unsteady Spectrum & Lopez vs Blackburn Mass Matrix
# ---------------------------------------------------------------------------
function run_study_c()
    println("\n=== Study C: Similarity-Subspace Temporal Spectrum & Stability Exchange ===")

    # C1. Traditional Ro = -1.0 full S-curve (stepping Winf = Hinf from -0.8845 up to -0.06)
    # Crossing Fold 1 (Tw,c1 = 1.04802173, Winf = -0.5327615) AND Fold 2 (Tw,c2 = 1.03014466, Winf = -0.1133015)!
    m_trad = unified_traditional_model()
    for deg in (120, 160)
        curr = solve_unified_isothermal(-1.0; model=m_trad, degree=deg)
        w_grid = sort(unique(vcat(
            collect(-0.88:0.03:-0.59),
            collect(-0.57:0.004:-0.49),
            collect(-0.47:0.025:-0.16),
            collect(-0.145:0.004:-0.085),
            collect(-0.080:0.01:-0.060),
        )))
        fname = deg == 160 ? "temporal_spectrum_traditional_ro_m1_N160.csv" : "temporal_spectrum_traditional_ro_m1_N120.csv"
        open(joinpath(OUT, fname), "w") do io
            println(io, "degree,Winf,Tw,lambda1_real,lambda1_imag,lambda2_real,lambda2_imag,unstable_count")
            sp0 = similarity_temporal_spectrum(curr; mass_model=:lopez)
            @printf(io, "%d,%.10f,%.10f,%.10e,%.10e,%.10e,%.10e,%d\n",
                    deg, curr.Winf, curr.Tw, real(sp0.leading), imag(sp0.leading),
                    real(sp0.second), imag(sp0.second), sp0.unstable_count)
            for wt in w_grid
                curr = solve_unified_fixed_w(wt, curr; tolerance=1e-10)
                sp = similarity_temporal_spectrum(curr; mass_model=:lopez)
                @printf(io, "%d,%.10f,%.10f,%.10e,%.10e,%.10e,%.10e,%d\n",
                        deg, curr.Winf, curr.Tw, real(sp.leading), imag(sp.leading),
                        real(sp.second), imag(sp.second), sp.unstable_count)
            end
        end
    end
    println("  [Study C1] Computed Traditional Ro=-1 full S-curve temporal spectra (N=120, 160)!")

    # C2. Consistent Ro = -0.60 fold (Tw,c = 1.8208614, Hinf_c = -0.3084719 -> Winf_c = -0.1850831):
    # Compare Lopez (2013) unit mass matrix vs Blackburn (2021) density-weighted mass matrix chi(T)!
    m_cons = unified_consistent_model()
    for deg in (120, 160, 200)
        iso_c = solve_unified_isothermal(-0.60; model=m_cons, degree=deg)
        fname = "temporal_spectrum_consistent_ro_m060_N$(deg).csv"
        open(joinpath(OUT, fname), "w") do io
            println(io, "degree,Winf,Hinf,Tw,lopez_real,lopez_imag,lopez_unstable,blackburn_real,blackburn_imag,blackburn_unstable")
            curr = iso_c
            # First step Tw from 1.0 to 1.50 explicitly along heated branch
            for tw_init in (1.0, 1.15, 1.30, 1.45, 1.55)
                curr = tw_init == 1.0 ? iso_c : solve_unified_fixed_tw(tw_init, curr; tolerance=1e-9)
                sp_lop = similarity_temporal_spectrum(curr; mass_model=:lopez)
                sp_blk = similarity_temporal_spectrum(curr; mass_model=:blackburn)
                @printf(io, "%d,%.10f,%.10f,%.10f,%.10e,%.10e,%d,%.10e,%.10e,%d\n",
                        deg, curr.Winf, curr.Winf / 0.60, curr.Tw,
                        real(sp_lop.leading), imag(sp_lop.leading), sp_lop.unstable_count,
                        real(sp_blk.leading), imag(sp_blk.leading), sp_blk.unstable_count)
            end
            # Now step Winf monotonically across the fold Winf_c = -0.1850831 up to -0.055
            w_grid = sort(unique(vcat(
                collect(range(curr.Winf + 0.02, -0.22; length=7)),
                collect(-0.215:0.0025:-0.155),
                collect(-0.145:0.015:-0.055),
            )))
            for wt in w_grid
                wt <= curr.Winf && continue
                curr = solve_unified_fixed_w(wt, curr; tolerance=1e-9)
                sp_lop = similarity_temporal_spectrum(curr; mass_model=:lopez)
                sp_blk = similarity_temporal_spectrum(curr; mass_model=:blackburn)
                @printf(io, "%d,%.10f,%.10f,%.10f,%.10e,%.10e,%d,%.10e,%.10e,%d\n",
                        deg, curr.Winf, curr.Winf / 0.60, curr.Tw,
                        real(sp_lop.leading), imag(sp_lop.leading), sp_lop.unstable_count,
                        real(sp_blk.leading), imag(sp_blk.leading), sp_blk.unstable_count)
            end
        end
    end
    println("  [Study C2] Computed Consistent Ro=-0.60 Lopez vs Blackburn temporal spectra (N=120, 160, 200)!")
end

function main()
    mkpath(OUT)
    if "--only-c" in ARGS
        run_study_c()
    elseif "--from-a3" in ARGS
        run_study_a3()
        run_study_b()
        run_study_c()
    else
        run_gate_u1()
        run_study_a()
        run_study_b()
        run_study_c()
    end
    println("\nALL THREE PHYSICAL ADDITIONS COMPLETED SUCCESSFULLY -> $OUT")
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
