#!/usr/bin/env julia

include(joinpath(@__DIR__, "..", "src", "BEKIsothermal.jl"))
include(joinpath(@__DIR__, "..", "src", "BEKThermal.jl"))
include(joinpath(@__DIR__, "..", "src", "BEKConsistent.jl"))
using .BEKIsothermal, .BEKThermal, .BEKConsistent
using LinearAlgebra, Printf, DelimitedFiles

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const OUTDIR = joinpath(ROOT, "work", "results", "foundation_2d_fold_boundaries_20261123")

analytic_tail_tw(r; gamma=1.0) = begin
    s = (2 - r - r^2) / 2
    omega = s + r
    1 + (1 - (omega / s)^2) / gamma
end

# ---------------------------------------------------------------------------
# 1. Traditional BEK near-Ro=-1 fold loop & exact codimension-two cusp audit
# ---------------------------------------------------------------------------
function seed_traditional_fold1(degree)
    sol = solve_thermal_isothermal(-1.0; degree=degree)
    for h in -0.85:0.05:-0.55
        sol = solve_thermal_fixed_h(h, sol)
    end
    cands = [sol]
    for h in -0.545:0.005:-0.515
        sol = solve_thermal_fixed_h(h, sol)
        push!(cands, sol)
    end
    idx = argmax(getfield.(cands, :Tw))
    hs = getfield.(cands[idx-1:idx+1], :Hinf)
    tws = getfield.(cands[idx-1:idx+1], :Tw)
    coef = hcat(ones(3), hs, hs.^2) \ tws
    hstar = -coef[2] / (2coef[3])
    center = solve_thermal_fixed_h(hstar, cands[idx])
    left = solve_thermal_fixed_h(hstar - 1e-4, center)
    right = solve_thermal_fixed_h(hstar + 1e-4, center)
    v0 = normalize(BEKThermal.pack(right.fields) .- BEKThermal.pack(left.fields))
    solve_thermal_fold(center; null_seed=v0)
end

function advance_thermal_fold(fold, target; max_step=0.012)
    cur = fold
    while abs(cur.solution.Hinf - target) > 1e-12
        gap = target - cur.solution.Hinf
        dir = sign(gap)
        step = min(abs(gap), max_step)
        ok = false
        while step >= 1e-5
            hnext = cur.solution.Hinf + dir * step
            try
                cur = solve_thermal_fold_at_h(hnext, cur; tolerance=1e-9)
                ok = true
                break
            catch
                step *= 0.5
            end
        end
        ok || error("advance_thermal_fold stalled at Hinf=$(cur.solution.Hinf) toward $target")
    end
    cur
end

function advance_consistent_fold(fold, target; max_step=0.02)
    cur = fold
    while abs(cur.solution.Hinf - target) > 1e-12
        gap = target - cur.solution.Hinf
        dir = sign(gap)
        step = min(abs(gap), max_step)
        ok = false
        while step >= 1e-5
            hnext = cur.solution.Hinf + dir * step
            try
                cur = solve_consistent_fold_at_h(hnext, cur; tolerance=1e-9)
                ok = true
                break
            catch
                step *= 0.5
            end
        end
        ok || error("advance_consistent_fold stalled at Hinf=$(cur.solution.Hinf) toward $target")
    end
    cur
end

function trace_traditional_cusp_loop(degree)
    fold = seed_traditional_fold1(degree)
    targets = vcat(
        collect(-0.525:0.012:-0.465),
        collect(-0.456:0.004:-0.428),
        collect(-0.415:0.020:-0.135),
        [-0.1133129],
    )
    chain = ThermalFold[fold]
    for h in targets
        h <= fold.solution.Hinf && continue
        fold = advance_thermal_fold(fold, h)
        push!(chain, fold)
    end

    rows = NamedTuple[]
    for (idx, f) in enumerate(chain)
        d = thermal_fold_diagnostics(f)
        push!(rows, (N=degree, point=idx, Ro=f.solution.Ro, Tw=f.solution.Tw,
            Hinf=f.solution.Hinf, residual=f.residual,
            sigma_ratio=d.sigma_ratio, second_sigma_ratio=d.second_sigma_ratio,
            c2_unit=d.c2_unit, tw_trans=d.tw_transversality))
    end

    # Bracket c2_unit = 0 along the chain and bisect Hinf to machine precision
    k = findfirst(i -> rows[i].c2_unit * rows[i+1].c2_unit <= 0, 1:length(rows)-1)
    k === nothing && error("c2_unit sign change not bracketed on traditional fold loop")
    flo = chain[k]
    h_lo, c_lo = rows[k].Hinf, rows[k].c2_unit
    h_hi, c_hi = rows[k+1].Hinf, rows[k+1].c2_unit
    f_mid = flo
    for _ in 1:38
        h_mid = 0.5 * (h_lo + h_hi)
        f_mid = solve_thermal_fold_at_h(h_mid, f_mid; tolerance=1e-9)
        c_mid = thermal_fold_diagnostics(f_mid).c2_unit
        if c_mid * c_lo > 0
            h_lo, c_lo = h_mid, c_mid
        else
            h_hi, c_hi = h_mid, c_mid
        end
    end
    dc = thermal_fold_diagnostics(f_mid)
    cusp = (N=degree, Ro_cusp=f_mid.solution.Ro, Tw_cusp=f_mid.solution.Tw,
            Hinf_cusp=f_mid.solution.Hinf, residual=f_mid.residual,
            sigma_ratio=dc.sigma_ratio, second_sigma_ratio=dc.second_sigma_ratio,
            c2_unit=dc.c2_unit)
    rows, cusp
end

# ---------------------------------------------------------------------------
# 2. Consistent BEK leftward fold continuation across Tw=1.99 to Tw=2.0 (chi_w=0)
# ---------------------------------------------------------------------------
function seed_consistent_ro_m0p5_fold(degree)
    sol = solve_consistent_isothermal(-0.5; degree=degree, tolerance=1e-9)
    for h in -0.55:0.05:-0.10
        sol = solve_consistent_fixed_h(h, sol; tolerance=1e-9)
    end
    cands = [sol]
    for h in -0.098:0.002:-0.074
        sol = solve_consistent_fixed_h(h, sol; tolerance=1e-9)
        push!(cands, sol)
    end
    solve_consistent_fold(cands[argmax(getfield.(cands, :Tw))]; tolerance=1e-9)
end

function bisect_consistent_fold_tw(target_tw, f_a, f_b)
    h_lo, t_lo = f_a.solution.Hinf, f_a.solution.Tw - target_tw
    h_hi, t_hi = f_b.solution.Hinf, f_b.solution.Tw - target_tw
    t_lo * t_hi <= 0 || error("Tw=$target_tw not bracketed")
    f_cur = f_a
    for _ in 1:36
        h_mid = 0.5 * (h_lo + h_hi)
        f_cur = solve_consistent_fold_at_h(h_mid, f_cur; tolerance=1e-9)
        t_mid = f_cur.solution.Tw - target_tw
        if t_mid * t_lo > 0
            h_lo, t_lo = h_mid, t_mid
        else
            h_hi, t_hi = h_mid, t_mid
        end
    end
    d = consistent_fold_diagnostics(f_cur)
    (Ro=f_cur.solution.Ro, Tw=f_cur.solution.Tw, Hinf=f_cur.solution.Hinf,
     chi_wall=2.0 - f_cur.solution.Tw, residual=f_cur.residual,
     sigma_ratio=d.sigma_ratio, second_sigma_ratio=d.second_sigma_ratio,
     c2_unit=d.c2_unit)
end

function trace_consistent_left_arm(degree)
    f0 = seed_consistent_ro_m0p5_fold(degree)
    # Step Hinf more negative from -0.0887 down to -0.53 (which carries Ro from -0.50 past -0.715 and Tw past 2.0)
    targets = vcat(collect(-0.10:-0.025:-0.475), collect(-0.485:-0.005:-0.530))
    chain = ConsistentFold[f0]
    cur = f0
    for h in targets
        h >= cur.solution.Hinf && continue
        cur = advance_consistent_fold(cur, h)
        push!(chain, cur)
        cur.solution.Tw >= 2.015 && break
    end

    rows = NamedTuple[]
    for (idx, f) in enumerate(chain)
        d = consistent_fold_diagnostics(f)
        push!(rows, (N=degree, point=idx, Ro=f.solution.Ro, Tw=f.solution.Tw,
            Hinf=f.solution.Hinf, chi_wall=2.0 - f.solution.Tw, residual=f.residual,
            sigma_ratio=d.sigma_ratio, second_sigma_ratio=d.second_sigma_ratio,
            c2_unit=d.c2_unit))
    end

    k199 = findfirst(i -> (chain[i].solution.Tw - 1.99) * (chain[i+1].solution.Tw - 1.99) <= 0, 1:length(chain)-1)
    k200 = findfirst(i -> (chain[i].solution.Tw - 2.00) * (chain[i+1].solution.Tw - 2.00) <= 0, 1:length(chain)-1)
    cross199 = bisect_consistent_fold_tw(1.99, chain[k199], chain[k199+1])
    cross200 = bisect_consistent_fold_tw(2.00, chain[k200], chain[k200+1])
    rows, cross199, cross200
end

# ---------------------------------------------------------------------------
# 3. Traditional high-Tw fixed-Hinf sweep for Ro in (-0.99, -0.95, -0.90)
# ---------------------------------------------------------------------------
function audit_traditional_tail_slices()
    summary = NamedTuple[]
    detail = NamedTuple[]
    for ro in (-0.99, -0.95, -0.90), degree in (120, 160, 240)
        sol = solve_thermal_isothermal(ro; degree=degree)
        h_targets = vcat(
            collect(sol.Hinf + 0.04 : 0.04 : -0.06),
            [-0.04, -0.03, -0.02, -0.015, -0.010, -0.007, -0.005, -0.0035, -0.0025],
        )
        filter!(h -> h > sol.Hinf + 1e-6, h_targets)
        states = ThermalSolution[sol]
        for h in h_targets
            # step adaptively if needed
            while states[end].Hinf < h - 1e-12
                step = min(0.04, h - states[end].Hinf)
                ok = false
                while step >= 1e-5
                    try
                        cand = solve_thermal_fixed_h(states[end].Hinf + step, states[end]; tolerance=1e-9)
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
        tws = getfield.(states, :Tw)
        hs = getfield.(states, :Hinf)
        dtw = diff(tws)
        sign_reversals = count(i -> dtw[i] < -1e-8, eachindex(dtw))
        tw_max, idx_max = findmax(tws)
        t_analytic = analytic_tail_tw(ro)
        for s in states
            push!(detail, (Ro=ro, N=degree, Hinf=s.Hinf, Tw=s.Tw,
                Tw_analytic_tail=t_analytic, residual=s.residual,
                thermal_length=thermal_tail_length(s)))
        end
        push!(summary, (Ro=ro, N=degree, Hinf_last=hs[end], Tw_last=tws[end],
            Tw_max=tw_max, Hinf_at_Tw_max=hs[idx_max],
            Tw_analytic_tail=t_analytic, dTw_decreases=sign_reversals))
    end
    summary, detail
end

function main()
    mkpath(OUTDIR)

    println("=== Sub-study B1: Traditional BEK near-Ro=-1 fold loop & cusp ===")
    trad_loops = NamedTuple[]
    trad_cusps = NamedTuple[]
    for degree in (120, 160, 200)
        rows, cusp = trace_traditional_cusp_loop(degree)
        append!(trad_loops, rows)
        push!(trad_cusps, cusp)
        @printf("  N=%3d cusp: Ro=%+.12f Tw=%.12f Hinf=%+.12f c2=%.2e sig2/sigmax=%.3e\n",
            degree, cusp.Ro_cusp, cusp.Tw_cusp, cusp.Hinf_cusp, cusp.c2_unit, cusp.second_sigma_ratio)
    end
    open(joinpath(OUTDIR, "traditional_fold_loop.csv"), "w") do io
        println(io, "N,point,Ro,Tw,Hinf,residual,sigma_ratio,second_sigma_ratio,c2_unit,tw_transversality")
        for r in trad_loops
            @printf(io, "%d,%d,%.12f,%.12f,%.12f,%.4e,%.4e,%.4e,%.8e,%.8e\n",
                r.N, r.point, r.Ro, r.Tw, r.Hinf, r.residual,
                r.sigma_ratio, r.second_sigma_ratio, r.c2_unit, r.tw_trans)
        end
    end
    open(joinpath(OUTDIR, "traditional_cusp_convergence.csv"), "w") do io
        println(io, "N,Ro_cusp,Tw_cusp,Hinf_cusp,residual,sigma_ratio,second_sigma_ratio,c2_unit")
        for c in trad_cusps
            @printf(io, "%d,%.12f,%.12f,%.12f,%.4e,%.4e,%.4e,%.4e\n",
                c.N, c.Ro_cusp, c.Tw_cusp, c.Hinf_cusp, c.residual,
                c.sigma_ratio, c.second_sigma_ratio, c.c2_unit)
        end
    end

    println("\n=== Sub-study B2: Consistent BEK leftward fold locus across Tw=1.99 to chi_w=0 (Tw=2.0) ===")
    cons_arms = NamedTuple[]
    cons_crossings = NamedTuple[]
    for degree in (120, 160, 200)
        rows, c199, c200 = trace_consistent_left_arm(degree)
        append!(cons_arms, rows)
        push!(cons_crossings, (N=degree, target_Tw=1.99, c199...))
        push!(cons_crossings, (N=degree, target_Tw=2.00, c200...))
        @printf("  N=%3d Tw=1.99 crossing: Ro=%+.12f Hinf=%+.12f c2=%+.4e\n",
            degree, c199.Ro, c199.Hinf, c199.c2_unit)
        @printf("  N=%3d Tw=2.00 (chi_w=0): Ro=%+.12f Hinf=%+.12f c2=%+.4e\n",
            degree, c200.Ro, c200.Hinf, c200.c2_unit)
    end
    open(joinpath(OUTDIR, "consistent_left_fold_locus.csv"), "w") do io
        println(io, "N,point,Ro,Tw,Hinf,chi_wall,residual,sigma_ratio,second_sigma_ratio,c2_unit")
        for r in cons_arms
            @printf(io, "%d,%d,%.12f,%.12f,%.12f,%.12f,%.4e,%.4e,%.4e,%.8e\n",
                r.N, r.point, r.Ro, r.Tw, r.Hinf, r.chi_wall, r.residual,
                r.sigma_ratio, r.second_sigma_ratio, r.c2_unit)
        end
    end
    open(joinpath(OUTDIR, "consistent_left_boundary_crossings.csv"), "w") do io
        println(io, "N,target_Tw,Ro,Tw,Hinf,chi_wall,residual,sigma_ratio,second_sigma_ratio,c2_unit")
        for c in cons_crossings
            @printf(io, "%d,%.2f,%.12f,%.12f,%.12f,%.12f,%.4e,%.4e,%.4e,%.8e\n",
                c.N, c.target_Tw, c.Ro, c.Tw, c.Hinf, c.chi_wall, c.residual,
                c.sigma_ratio, c.second_sigma_ratio, c.c2_unit)
        end
    end

    println("\n=== Sub-study B3: Traditional BEK fixed-Hinf tail audit (Ro=-0.99, -0.95, -0.90) ===")
    tsum, tdet = audit_traditional_tail_slices()
    open(joinpath(OUTDIR, "traditional_tail_resolution_summary.csv"), "w") do io
        println(io, "Ro,N,Hinf_last,Tw_last,Tw_max,Hinf_at_Tw_max,Tw_analytic_tail,dTw_decreases")
        for r in tsum
            @printf(io, "%.4f,%d,%.10f,%.10f,%.10f,%.10f,%.10f,%d\n",
                r.Ro, r.N, r.Hinf_last, r.Tw_last, r.Tw_max,
                r.Hinf_at_Tw_max, r.Tw_analytic_tail, r.dTw_decreases)
            @printf("  Ro=%+.2f N=%3d Tw(H=%+.4f)=%.8f Tw_max=%.8f (at H=%+.4f) T_tail=%.8f dec=%d\n",
                r.Ro, r.N, r.Hinf_last, r.Tw_last, r.Tw_max,
                r.Hinf_at_Tw_max, r.Tw_analytic_tail, r.dTw_decreases)
        end
    end
    open(joinpath(OUTDIR, "traditional_tail_profiles_h_tw.csv"), "w") do io
        println(io, "Ro,N,Hinf,Tw,Tw_analytic_tail,residual,thermal_length")
        for r in tdet
            @printf(io, "%.4f,%d,%.12f,%.12f,%.12f,%.4e,%.8e\n",
                r.Ro, r.N, r.Hinf, r.Tw, r.Tw_analytic_tail, r.residual, r.thermal_length)
        end
    end
    println("Outputs written to: $OUTDIR")
end

main()
