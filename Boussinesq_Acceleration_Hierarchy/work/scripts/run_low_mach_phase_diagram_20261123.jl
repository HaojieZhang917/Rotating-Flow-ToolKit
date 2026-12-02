#!/usr/bin/env julia

include(joinpath(@__DIR__, "..", "src", "BEKIsothermal.jl"))
include(joinpath(@__DIR__, "..", "src", "BEKThermal.jl"))
include(joinpath(@__DIR__, "..", "src", "BEKConsistent.jl"))
include(joinpath(@__DIR__, "..", "src", "BEKLowMach.jl"))
using .BEKIsothermal, .BEKThermal, .BEKConsistent, .BEKLowMach
using LinearAlgebra, Printf, DelimitedFiles

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const OUTDIR = joinpath(ROOT, "work", "results", "low_mach_hierarchy_20261123", "phase_diagram")
const PR = 0.72

# ---------------------------------------------------------------------------
# Experiment 1: Ro = -1.0 von Karman full-branch comparison (Tw in [1.0, 3.0])
# ---------------------------------------------------------------------------
function run_ro_minus1_comparison(degree=160)
    tw_grid = vcat(collect(1.0:0.02:1.20), collect(1.25:0.05:2.00), collect(2.10:0.10:3.00))
    configs = [
        solenoidal_idealgas_config(),
        lowmach_constprop_config(),
        lowmach_powerlaw_config(0.7),
        lowmach_chapman_config(),
    ]
    rows = NamedTuple[]
    for cfg in configs
        sol = solve_lowmach_isothermal(-1.0; config=cfg, degree=degree, tolerance=1e-10)
        for tw in tw_grid
            if tw > 1.0
                while sol.Tw < tw - 1e-12
                    tnext = min(tw, sol.Tw + 0.05)
                    sol = solve_lowmach_fixed_tw(tnext, sol; tolerance=1e-9)
                end
            end
            D = sol.operators.deta
            Fp0 = dot(D[1, :], view(sol.fields, 2, :))
            Gp0 = dot(D[1, :], view(sol.fields, 3, :))
            Tp0 = dot(D[1, :], view(sol.fields, 4, :))
            mu_w = tw ^ cfg.sigma
            cond = lowmach_fixed_tw_condition(sol)
            push!(rows, (model=cfg.label, Tw=sol.Tw, Minf=sol.Minf,
                tau_r_wall=mu_w * Fp0, tau_phi_wall=mu_w * Gp0,
                q_wall=-mu_w * Tp0, sigma_ratio=cond.ratio, residual=sol.residual))
        end
    end
    # Also include Consistent Boussinesq up to Tw = 1.98
    csol = solve_consistent_isothermal(-1.0; degree=degree, tolerance=1e-10)
    for tw in filter(t -> t <= 1.981, tw_grid)
        if tw > 1.0
            while csol.Tw < tw - 1e-12
                tnext = min(tw, csol.Tw + 0.02)
                csol = solve_consistent_fixed_tw(tnext, csol; tolerance=1e-9)
            end
        end
        D = csol.operators.deta
        Fp0 = dot(D[1, :], view(csol.fields, 2, :))
        Gp0 = dot(D[1, :], view(csol.fields, 3, :))
        Tp0 = dot(D[1, :], view(csol.fields, 4, :))
        cond = fixed_tw_condition(csol)
        push!(rows, (model="consistent_boussinesq", Tw=csol.Tw, Minf=csol.Hinf,
            tau_r_wall=Fp0, tau_phi_wall=Gp0, q_wall=-Tp0,
            sigma_ratio=cond.ratio, residual=csol.residual))
    end
    rows
end

# ---------------------------------------------------------------------------
# Experiment 2: Multi-Ro BEK branch monotonicity & tail limit across models
# ---------------------------------------------------------------------------
function step_heated_branch(ro, cfg, degree; m_stop=-0.01)
    sol = solve_lowmach_isothermal(ro; config=cfg, degree=degree, tolerance=1e-10)
    states = LowMachSolution[sol]
    # Step explicitly into the heated regime (Tw > 1) first so models with
    # dMinf/dTw < 0 at Tw=1 (e.g. solenoidal_idealgas_diag near Ro=-1) never
    # jump onto the cooled Tw < 1 branch.
    s1 = solve_lowmach_fixed_tw(1.02, sol; tolerance=1e-9)
    push!(states, s1)
    while states[end].Minf <= states[end-1].Minf + 1e-8 || states[end].Minf <= sol.Minf + 0.01
        dt = states[end].Tw < 2.0 ? 0.10 : 0.25
        cand = solve_lowmach_fixed_tw(states[end].Tw + dt, states[end]; tolerance=1e-9)
        push!(states, cand)
        cand.Minf >= m_stop - 1e-8 && return states
    end

    targets = vcat(
        collect(states[end].Minf + 0.05 : 0.05 : -0.15),
        [-0.12, -0.10, -0.08, -0.06, -0.05, -0.04, -0.03, -0.02, -0.015, -0.01],
    )
    filter!(m -> m > states[end].Minf + 1e-6 && m <= m_stop + 1e-12, targets)
    for m_target in targets
        while states[end].Minf < m_target - 1e-12
            step = min(0.05, m_target - states[end].Minf)
            ok = false
            while step >= 1e-5
                try
                    cand = solve_lowmach_fixed_m(states[end].Minf + step, states[end]; tolerance=1e-9)
                    push!(states, cand)
                    ok = true
                    break
                catch
                    step *= 0.5
                end
            end
            ok || break
        end
    end
    states
end

function quadratic_zero_extrap(ms, tws)
    k = min(4, length(ms))
    m_sel = ms[end-k+1:end]
    t_sel = tws[end-k+1:end]
    coef = hcat(ones(k), m_sel, m_sel .^ 2) \ t_sel
    lin = hcat(ones(2), m_sel[end-1:end]) \ t_sel[end-1:end]
    coef[1], lin[1]
end

function run_multi_ro_phase_scan()
    ros = [-0.85, -0.75, -0.70, -0.60, -0.50, -0.4703674165, -0.40, -0.30, -0.20, -0.10]
    configs = [
        solenoidal_idealgas_config(),
        lowmach_constprop_config(),
        lowmach_chapman_config(),
    ]
    summary = NamedTuple[]
    branches = NamedTuple[]
    for degree in (160, 240), cfg in configs, ro in ros
        # At Ro=-0.85, (s/omega)^2 = (1.06375 / 0.21375)^2 = 24.77 (huge Tw -> large thermal stretching);
        # stop at m_stop = -0.02 for Ro <= -0.80 and -0.01 otherwise.
        m_stop = ro <= -0.80 ? -0.02 : -0.01
        states = step_heated_branch(ro, cfg, degree; m_stop=m_stop)
        tws = getfield.(states, :Tw)
        ms = getfield.(states, :Minf)
        dtw = diff(tws)
        dm = diff(ms)
        decreases = count(i -> dtw[i] < -1e-8, eachindex(dtw))
        minf_dips = count(i -> dm[i] < -1e-8, eachindex(dm))
        tw_quad, tw_lin = quadratic_zero_extrap(ms, tws)
        tw_exact = lowmach_tail_tw(ro, cfg)
        for s in states
            push!(branches, (N=degree, model=cfg.label, Ro=ro, Minf=s.Minf,
                Tw=s.Tw, Tw_tail_analytic=tw_exact, residual=s.residual))
        end
        push!(summary, (
            N=degree, model=cfg.label, Ro=ro,
            Minf_min=minimum(ms),
            Minf_last=ms[end], Tw_last=tws[end],
            Tw_extrap_quad=tw_quad, Tw_extrap_lin=tw_lin,
            Tw_tail_analytic=tw_exact,
            rel_err_quad=abs(tw_quad - tw_exact) / tw_exact,
            dTw_decreases=decreases,
            dMinf_decreases=minf_dips,
        ))
    end
    summary, branches
end

# ---------------------------------------------------------------------------
# Experiment 3: Generic outer DAE family (h0(Ro) across models) & profile check
# ---------------------------------------------------------------------------
function outer_rhs_g(g, u, r, mode::Symbol)
    p, h = u
    s = (2.0 - r - r^2) / 2.0
    omega = s + r
    q = s + r * g
    chi = omega^2 / q^2
    if mode === :boussinesq_consistent
        # theta = 2 - omega^2/q^2 => theta_gg/theta_g = -3r/q
        dp = 3.0 * r * p / q - PR * r * h
        dh = (3.0 * r * p / q + r * (chi - PR) * h) / (chi * q)
        return [dp, dh]
    elseif mode === :solenoidal_idealgas
        # theta = q^2/omega^2 => theta_gg/theta_g = +r/q, solenoidal div(u)=0
        dp = -r * p / q - PR * r * h
        dh = (-r * p / q + r * (chi - PR) * h) / (chi * q)
        return [dp, dh]
    elseif mode === :lowmach_selfconsistent
        # theta = q^2/omega^2, div(rho*u)=0 (valid for any mu=kappa=T^sigma in zeta coord)
        dp = -r * p / q - PR * r * h
        dh = (-r * p / q + (1.0 - PR) * r * h) / q
        return [dp, dh]
    else
        error("unknown outer mode $mode")
    end
end

function solve_generic_outer_at_ro(r, mode::Symbol; nsteps=4000)
    # Integrate backwards from g = 1 (far field: p(1) = 0, h(1) = -1) to g = 0 (entrance)
    u = [0.0, -1.0]
    dg = -1.0 / nsteps
    for k in 0:nsteps-1
        g = 1.0 + k * dg
        k1 = outer_rhs_g(g, u, r, mode)
        k2 = outer_rhs_g(g + 0.5dg, u .+ 0.5dg .* k1, r, mode)
        k3 = outer_rhs_g(g + 0.5dg, u .+ 0.5dg .* k2, r, mode)
        k4 = outer_rhs_g(g + dg, u .+ dg .* k3, r, mode)
        u .+= (dg / 6.0) .* (k1 .+ 2.0 .* k2 .+ 2.0 .* k3 .+ k4)
    end
    # u is now [p(0), h(0)]!
    s = (2.0 - r - r^2) / 2.0
    omega = s + r
    tw_tail = mode === :boussinesq_consistent ? (2.0 - (omega / s)^2) : (s / omega)^2
    (Ro=r, mode=String(mode), p0=u[1], h0=u[2], Tw_tail=tw_tail)
end

function integrate_lowmach_outer_y(r, p0, h0; ymax=12.0, dy=0.0025)
    # Forward RK4 in Y = eps*eta for LowMach_ConstProp (sigma = 0):
    # g' = p, p' = -r*p^2/q - Pr*r*h*p, h' = (-r*p^2/q + (1-Pr)*r*h*p)/q
    nsteps = round(Int, ymax / dy)
    s = (2.0 - r - r^2) / 2.0
    omega = s + r
    u = [0.0, p0, h0]
    prof = Matrix{Float64}(undef, nsteps + 1, 5)
    prof[1, :] .= (0.0, 0.0, p0, h0, (s / omega)^2)
    function f(st)
        g, p, h = st
        q = s + r * g
        pp = -r * p^2 / q - PR * r * h * p
        hp = (-r * p^2 / q + (1.0 - PR) * r * h * p) / q
        [p, pp, hp]
    end
    for k in 1:nsteps
        k1 = f(u)
        k2 = f(u .+ 0.5dy .* k1)
        k3 = f(u .+ 0.5dy .* k2)
        k4 = f(u .+ dy .* k3)
        u .+= (dy / 6.0) .* (k1 .+ 2k2 .+ 2k3 .+ k4)
        q = s + r * u[1]
        prof[k+1, :] .= (k * dy, u[1], u[2], u[3], (q / omega)^2)
    end
    prof
end

function interp_1d(x, y, xq)
    keep = isfinite.(x) .& isfinite.(y)
    p = sortperm(x[keep])
    xx = x[keep][p]; yy = y[keep][p]
    out = similar(xq)
    for (i, q) in enumerate(xq)
        j = clamp(searchsortedlast(xx, q), 1, length(xx) - 1)
        a = (q - xx[j]) / (xx[j+1] - xx[j])
        out[i] = (1 - a) * yy[j] + a * yy[j+1]
    end
    out
end

function verify_lowmach_outer_profile_collapse()
    ro = -0.50
    cfg = lowmach_constprop_config()
    outer_data = solve_generic_outer_at_ro(ro, :lowmach_selfconsistent; nsteps=8000)
    outer_prof = integrate_lowmach_outer_y(ro, outer_data.p0, outer_data.h0; ymax=10.5, dy=0.002)
    grid = collect(range(0.5, 10.0; length=761)) # exclude Y=O(eps) inner wall layer where M(0)=0 != eps*h0
    g_target = interp_1d(outer_prof[:, 1], outer_prof[:, 2], grid)
    t_target = interp_1d(outer_prof[:, 1], outer_prof[:, 5], grid)
    m_target = interp_1d(outer_prof[:, 1], outer_prof[:, 4], grid)

    states = step_heated_branch(ro, cfg, 240; m_stop=-0.01)
    rows = NamedTuple[]
    for eps in (0.04, 0.02, 0.01)
        sol = only(filter(s -> isapprox(s.Minf, -eps; atol=1e-12), states))
        Y = eps .* sol.operators.eta
        g_num = interp_1d(Y, sol.fields[3, :], grid)
        t_num = interp_1d(Y, sol.fields[4, :], grid)
        m_num = interp_1d(Y, sol.fields[1, :] ./ eps, grid)
        eg = norm(g_num - g_target) / norm(g_target)
        et = norm(t_num - t_target) / norm(t_target)
        em = norm(m_num - m_target) / norm(m_target)
        push!(rows, (Ro=ro, N=240, epsilon=eps, Tw=sol.Tw, Tw_outer=outer_data.Tw_tail,
            h0_outer=outer_data.h0, rel_l2_G=eg, rel_l2_T=et, rel_l2_M_over_eps=em))
    end
    rows
end

function main()
    mkpath(OUTDIR)

    if !("--skip-exp1" in ARGS)
        println("=== Experiment 1: Ro=-1 full-branch comparison (Tw in [1, 3]) ===")
        r1 = run_ro_minus1_comparison(160)
        open(joinpath(OUTDIR, "ro_minus1_hierarchy_branches.csv"), "w") do io
            println(io, "model,Tw,Minf_or_Hinf,tau_r_wall,tau_phi_wall,q_wall,sigma_ratio,residual")
            for r in r1
                @printf(io, "%s,%.6f,%.12f,%.12f,%.12f,%.12f,%.4e,%.4e\n",
                    r.model, r.Tw, r.Minf, r.tau_r_wall, r.tau_phi_wall, r.q_wall, r.sigma_ratio, r.residual)
            end
        end
        for m in ("consistent_boussinesq", "solenoidal_idealgas_diag", "lowmach_constprop", "lowmach_sigma_0.7", "lowmach_chapman")
            sub = filter(x -> x.model == m, r1)
            last_r = sub[end]
            @printf("  %-26s reached Tw=%.2f Minf=%+.8f min(sig_ratio)=%.3e\n",
                m, last_r.Tw, last_r.Minf, minimum(getfield.(sub, :sigma_ratio)))
        end
    end

    println("\n=== Experiment 2: Multi-Ro heated-branch phase-diagram & monotonicity audit (N=160, 240) ===")
    summary, branches = run_multi_ro_phase_scan()
    open(joinpath(OUTDIR, "multi_ro_lowmach_summary.csv"), "w") do io
        println(io, "N,model,Ro,Minf_min,Minf_last,Tw_last,Tw_extrap_quad,Tw_extrap_lin,Tw_tail_analytic,rel_err_quad,dTw_decreases,dMinf_decreases")
        for r in summary
            @printf(io, "%d,%s,%.10f,%.6f,%.6f,%.10f,%.10f,%.10f,%.10f,%.4e,%d,%d\n",
                r.N, r.model, r.Ro, r.Minf_min, r.Minf_last, r.Tw_last,
                r.Tw_extrap_quad, r.Tw_extrap_lin, r.Tw_tail_analytic,
                r.rel_err_quad, r.dTw_decreases, r.dMinf_decreases)
        end
    end
    open(joinpath(OUTDIR, "multi_ro_lowmach_branches.csv"), "w") do io
        println(io, "N,model,Ro,Minf,Tw,Tw_tail_analytic,residual")
        for r in branches
            @printf(io, "%d,%s,%.10f,%.8f,%.10f,%.10f,%.4e\n",
                r.N, r.model, r.Ro, r.Minf, r.Tw, r.Tw_tail_analytic, r.residual)
        end
    end
    total_folds = sum(getfield.(summary, :dTw_decreases))
    println("  Total Tw-fold reversals (dTw < 0) across all 60 heated ideal-gas runs (N=160,240): $total_folds")
    for m in ("solenoidal_idealgas_diag", "lowmach_constprop", "lowmach_chapman")
        sub = filter(x -> x.N == 240 && x.model == m, summary)
        @printf("  Model %-26s (N=240): max(Minf_last)=%+.3f Tw_folds=%d runs_with_Minf_dip=%d\n",
            m, maximum(getfield.(sub, :Minf_last)), sum(getfield.(sub, :dTw_decreases)),
            count(x -> x.dMinf_decreases > 0, sub))
    end
    for r in filter(x -> x.N == 240 && x.model == "lowmach_constprop", summary)
        @printf("  N=240 LowMach_ConstProp Ro=%+.4f: Tw(M=%+.3f)=%.6f extrap=%.6f exact=(s/om)^2=%.6f rel_err=%.2e dec=%d\n",
            r.Ro, r.Minf_last, r.Tw_last, r.Tw_extrap_quad, r.Tw_tail_analytic, r.rel_err_quad, r.dTw_decreases)
    end

    println("\n=== Experiment 3: Generic Outer DAE h0(Ro) comparison & BVP outer collapse ===")
    ro_dae = collect(-0.95:0.025:-0.05)
    dae_rows = NamedTuple[]
    for ro in ro_dae, mode in (:boussinesq_consistent, :solenoidal_idealgas, :lowmach_selfconsistent)
        push!(dae_rows, solve_generic_outer_at_ro(ro, mode))
    end
    open(joinpath(OUTDIR, "generic_outer_dae_h0_comparison.csv"), "w") do io
        println(io, "Ro,mode,p0,h0,Tw_tail")
        for r in dae_rows
            @printf(io, "%.6f,%s,%.12f,%.12f,%.12f\n", r.Ro, r.mode, r.p0, r.h0, r.Tw_tail)
        end
    end
    for mode in ("boussinesq_consistent", "solenoidal_idealgas", "lowmach_selfconsistent")
        sub = filter(x -> x.mode == mode, dae_rows)
        hmin, hmax = extrema(getfield.(sub, :h0))
        @printf("  Outer DAE %-24s h0(Ro) range on [-0.95,-0.05]: [%+.6f, %+.6f]\n",
            mode, hmin, hmax)
    end

    crows = verify_lowmach_outer_profile_collapse()
    open(joinpath(OUTDIR, "lowmach_outer_profile_collapse_Ro_m0p5.csv"), "w") do io
        println(io, "Ro,N,epsilon,Tw,Tw_outer,h0_outer,rel_l2_G,rel_l2_T,rel_l2_M_over_eps")
        for r in crows
            @printf(io, "%.4f,%d,%.4f,%.10f,%.10f,%.10f,%.6e,%.6e,%.6e\n",
                r.Ro, r.N, r.epsilon, r.Tw, r.Tw_outer, r.h0_outer,
                r.rel_l2_G, r.rel_l2_T, r.rel_l2_M_over_eps)
            @printf("  Ro=-0.50 eps=%.3f: Tw=%.6f (outer %.6f) rel-L2 on [0.5,10]: G=%.3f%% T=%.3f%% M/eps=%.3f%%\n",
                r.epsilon, r.Tw, r.Tw_outer, 100*r.rel_l2_G, 100*r.rel_l2_T, 100*r.rel_l2_M_over_eps)
        end
    end
    println("Outputs written to: $OUTDIR")
end

main()
