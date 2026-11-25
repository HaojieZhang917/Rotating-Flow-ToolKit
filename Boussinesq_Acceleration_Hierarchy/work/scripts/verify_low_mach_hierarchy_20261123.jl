#!/usr/bin/env julia

include(joinpath(@__DIR__, "..", "src", "BEKIsothermal.jl"))
include(joinpath(@__DIR__, "..", "src", "BEKThermal.jl"))
include(joinpath(@__DIR__, "..", "src", "BEKConsistent.jl"))
include(joinpath(@__DIR__, "..", "src", "BEKLowMach.jl"))
using .BEKIsothermal, .BEKThermal, .BEKConsistent, .BEKLowMach
using LinearAlgebra, Printf, DelimitedFiles

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const OUTDIR = joinpath(ROOT, "work", "results", "low_mach_hierarchy_20261123", "verification")

rel_err(a, b) = norm(a - b, Inf) / max(norm(b, Inf), 1e-14)

function run_gate_lm1_derivatives()
    degree = 36
    op = BEKIsothermal._operators(degree, 2.0, 0.6, 0.5)
    n = length(op.x)
    m = 4n
    Ro = -0.55
    tw = 1.45

    base = solve_consistent_isothermal(Ro; degree=degree)
    state0 = BEKConsistent.pack(base.fields)
    # Positive temperature perturbation + non-zero boundary defects on all 4 fields
    pert = [0.06 * sin(0.31 * i + 0.3) for i in 1:m]
    state = copy(state0) .+ pert
    # Ensure T > 0.5 everywhere
    for i in 3n+1:4n
        state[i] = 1.15 + 0.12 * cos(0.23 * i)
    end
    dir_u = normalize([cos(0.47 * i - 0.5) for i in 1:m])

    configs = [
        lowmach_constprop_config(),
        lowmach_powerlaw_config(0.7),
        lowmach_chapman_config(),
        solenoidal_idealgas_config(),
        consistent_boussinesq_config(),
    ]

    rows = NamedTuple[]
    for cfg in configs, step in (1e-4, 1e-5, 1e-6)
        _, J = BEKLowMach._residual_jacobian(state, Ro, tw, cfg, op)
        rp, _ = BEKLowMach._residual_jacobian(state .+ step .* dir_u, Ro, tw, cfg, op)
        rm, _ = BEKLowMach._residual_jacobian(state .- step .* dir_u, Ro, tw, cfg, op)
        err_J = rel_err(J * dir_u, (rp .- rm) ./ (2step))

        dro = BEKLowMach._residual_ro_derivative(state, Ro, tw, cfg, op)
        r_rop, _ = BEKLowMach._residual_jacobian(state, Ro + step, tw, cfg, op)
        r_rom, _ = BEKLowMach._residual_jacobian(state, Ro - step, tw, cfg, op)
        err_dro = rel_err(dro, (r_rop .- r_rom) ./ (2step))

        push!(rows, (label=cfg.label, step=step, err_J=err_J, err_dro=err_dro))
    end

    # Exact bit-level / machine-precision equivalence of consistent_boussinesq_config() with BEKConsistent
    cfg_cb = consistent_boussinesq_config()
    r1, J1 = BEKLowMach._residual_jacobian(state, Ro, tw, cfg_cb, op)
    r2, J2 = BEKConsistent._residual_jacobian(state, Ro, tw, 1.0, 0.72, op)
    dro1 = BEKLowMach._residual_ro_derivative(state, Ro, tw, cfg_cb, op)
    dro2 = BEKConsistent._residual_ro_derivative(state, Ro, tw, 1.0, 0.72, op)
    equiv = (res_diff=norm(r1 - r2, Inf), jac_diff=norm(J1 - J2, Inf), dro_diff=norm(dro1 - dro2, Inf))
    rows, equiv
end

function run_gate_lm2_dh_invariance()
    # At Ro=-1 (omega=0), LowMach_Chapman (chi=1/T, mu=kappa=T) must keep
    # Minf(Tw) == Minf(1.0) identically for ALL Tw > 0!
    cfg = lowmach_chapman_config()
    tw_targets = [1.0, 1.05, 1.1, 1.2, 1.5, 2.0, 2.5, 3.0]
    rows = NamedTuple[]
    for degree in (120, 160)
        sol = solve_lowmach_isothermal(-1.0; config=cfg, degree=degree, tolerance=1e-11)
        m_iso = sol.Minf
        for tw in tw_targets
            if tw > 1.0
                # step in 0.1 increments for large jumps so physical eta stretching stays smooth
                while sol.Tw < tw - 1e-12
                    t_next = min(tw, sol.Tw + 0.1)
                    sol = solve_lowmach_fixed_tw(t_next, sol; tolerance=1e-10)
                end
            end
            cond = lowmach_fixed_tw_condition(sol)
            push!(rows, (N=degree, Tw=sol.Tw, Minf=sol.Minf,
                abs_diff_from_isothermal=abs(sol.Minf - m_iso),
                sigma_ratio=cond.ratio, residual=sol.residual))
        end
    end
    rows
end

function run_gate_lm3_small_dt_hierarchy()
    dts = [0.005, 0.01, 0.02, 0.04]
    rows = NamedTuple[]
    for Ro in (-1.0, -0.5, -0.2)
        s_trad = solve_thermal_isothermal(Ro; degree=120, tolerance=1e-10)
        s_cons = solve_consistent_isothermal(Ro; degree=120, tolerance=1e-10)
        s_sol  = solve_lowmach_isothermal(Ro; config=solenoidal_idealgas_config(), degree=120, tolerance=1e-10)
        s_lm0  = solve_lowmach_isothermal(Ro; config=lowmach_constprop_config(), degree=120, tolerance=1e-10)
        for dt in dts
            tw = 1.0 + dt
            s_trad = solve_thermal_fixed_tw(tw, s_trad; tolerance=1e-10)
            s_cons = solve_consistent_fixed_tw(tw, s_cons; tolerance=1e-10)
            s_sol  = solve_lowmach_fixed_tw(tw, s_sol; tolerance=1e-10)
            s_lm0  = solve_lowmach_fixed_tw(tw, s_lm0; tolerance=1e-10)
            push!(rows, (
                Ro=Ro, dT=dt,
                Hinf_trad=s_trad.Hinf,
                Hinf_cons=s_cons.Hinf,
                Hinf_sol_ig=s_sol.Minf,
                Minf_lm_const=s_lm0.Minf,
                diff_trad_vs_cons=abs(s_trad.Hinf - s_cons.Hinf),
                diff_cons_vs_sol_ig=abs(s_cons.Hinf - s_sol.Minf),
                diff_sol_ig_vs_lm_const=abs(s_sol.Minf - s_lm0.Minf),
                diff_trad_vs_lm_const=abs(s_trad.Hinf - s_lm0.Minf),
                diff_cons_vs_lm_const=abs(s_cons.Hinf - s_lm0.Minf),
            ))
        end
    end
    rows
end

function main()
    mkpath(OUTDIR)

    println("=== Gate LM1: Analytic Jacobian & Ro-derivative checks ===")
    drows, equiv = run_gate_lm1_derivatives()
    open(joinpath(OUTDIR, "gate_lm1_derivatives.csv"), "w") do io
        println(io, "model,step,err_J,err_dRo")
        for r in drows
            @printf(io, "%s,%.1e,%.4e,%.4e\n", r.label, r.step, r.err_J, r.err_dro)
        end
    end
    for r in filter(x -> x.step == 1e-5, drows)
        @printf("  %-26s err_J=%.3e err_dRo=%.3e\n", r.label, r.err_J, r.err_dro)
    end
    @printf("  BEKConsistent exact operator diff: res=%.2e J=%.2e dRo=%.2e\n",
        equiv.res_diff, equiv.jac_diff, equiv.dro_diff)

    println("\n=== Gate LM2: Ro=-1 Chapman Dorodnitsyn-Howarth invariance (Tw=1 -> 3) ===")
    dhrows = run_gate_lm2_dh_invariance()
    open(joinpath(OUTDIR, "gate_lm2_dh_invariance.csv"), "w") do io
        println(io, "N,Tw,Minf,abs_diff_from_isothermal,sigma_ratio,residual")
        for r in dhrows
            @printf(io, "%d,%.4f,%.14f,%.4e,%.4e,%.4e\n",
                r.N, r.Tw, r.Minf, r.abs_diff_from_isothermal, r.sigma_ratio, r.residual)
        end
    end
    for r in filter(x -> x.N == 160, dhrows)
        @printf("  N=160 Tw=%.2f Minf=%+.12f |dMinf|=%.3e sig_ratio=%.3e\n",
            r.Tw, r.Minf, r.abs_diff_from_isothermal, r.sigma_ratio)
    end

    println("\n=== Gate LM3: Small-dT asymptotic error decomposition ===")
    srows = run_gate_lm3_small_dt_hierarchy()
    open(joinpath(OUTDIR, "gate_lm3_small_dt_hierarchy.csv"), "w") do io
        println(io, "Ro,dT,Hinf_trad,Hinf_cons,Hinf_sol_ig,Minf_lm_const,diff_trad_vs_cons,diff_cons_vs_sol_ig,diff_sol_ig_vs_lm_const,diff_trad_vs_lm_const,diff_cons_vs_lm_const")
        for r in srows
            @printf(io, "%.2f,%.4f,%.12f,%.12f,%.12f,%.12f,%.4e,%.4e,%.4e,%.4e,%.4e\n",
                r.Ro, r.dT, r.Hinf_trad, r.Hinf_cons, r.Hinf_sol_ig, r.Minf_lm_const,
                r.diff_trad_vs_cons, r.diff_cons_vs_sol_ig, r.diff_sol_ig_vs_lm_const,
                r.diff_trad_vs_lm_const, r.diff_cons_vs_lm_const)
        end
    end
    for r in srows
        @printf("  Ro=%+.1f dT=%.3f |Trad-Cons|=%.3e |Cons-SolIG|=%.3e(O(dT^2)) |SolIG-LM0|=%.3e\n",
            r.Ro, r.dT, r.diff_trad_vs_cons, r.diff_cons_vs_sol_ig, r.diff_sol_ig_vs_lm_const)
    end
    println("Outputs written to: $OUTDIR")
end

main()
