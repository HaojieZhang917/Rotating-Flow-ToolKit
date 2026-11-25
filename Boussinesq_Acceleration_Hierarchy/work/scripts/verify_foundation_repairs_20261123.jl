#!/usr/bin/env julia

include(joinpath(@__DIR__, "..", "src", "BEKIsothermal.jl"))
include(joinpath(@__DIR__, "..", "src", "BEKThermal.jl"))
include(joinpath(@__DIR__, "..", "src", "BEKConsistent.jl"))
using .BEKIsothermal, .BEKThermal, .BEKConsistent
using LinearAlgebra, Printf, DelimitedFiles

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const OUTDIR = joinpath(ROOT, "work", "results", "foundation_audit_20261123")

function rel_err(a, b)
    norm(a - b, Inf) / max(norm(b, Inf), 1e-14)
end

function run_derivative_gates()
    degree = 36
    op = BEKIsothermal._operators(degree, 2.0, 0.6, 0.5)
    n = length(op.x)
    m = 4n
    Ro = -0.55
    tw = 1.35
    gamma = 1.0
    Pr = 0.72

    # Construct a smooth non-equilibrium state with NON-ZERO boundary defects
    # (including H(0) != 0 and T(0) != Tw) so all boundary rows are tested.
    base = solve_consistent_isothermal(Ro; degree=degree, a=2.0, b=0.6, c=0.5)
    pert = [0.07 * sin(0.37 * i + 0.4) for i in 1:m]
    state = BEKConsistent.pack(base.fields) .+ pert
    vec_v = normalize([cos(0.29 * i - 0.2) for i in 1:m])
    dir_u = normalize([sin(0.53 * i + 1.1) for i in 1:m])

    rows = NamedTuple[]
    for step in (1e-4, 1e-5, 1e-6)
        # 1. BEKThermal checks
        _, Jt = BEKThermal._residual_jacobian(state, Ro, tw, op)
        rt_p, Jt_p = BEKThermal._residual_jacobian(state .+ step .* dir_u, Ro, tw, op)
        rt_m, Jt_m = BEKThermal._residual_jacobian(state .- step .* dir_u, Ro, tw, op)
        err_Jt = rel_err(Jt * dir_u, (rt_p .- rt_m) ./ (2step))

        Kt = BEKThermal._jacobian_directional_derivative(state, Ro, tw, op, vec_v)
        err_Kt = rel_err(Kt * dir_u, ((Jt_p .- Jt_m) * vec_v) ./ (2step))

        drot = BEKThermal._residual_ro_derivative(state, Ro, tw, op)
        rt_rop, Jt_rop = BEKThermal._residual_jacobian(state, Ro + step, tw, op)
        rt_rom, Jt_rom = BEKThermal._residual_jacobian(state, Ro - step, tw, op)
        err_drot = rel_err(drot, (rt_rop .- rt_rom) ./ (2step))

        jrov_t = BEKThermal._jacobian_ro_derivative_times_v(state, vec_v, Ro, op)
        err_jrov_t = rel_err(jrov_t, ((Jt_rop .- Jt_rom) * vec_v) ./ (2step))

        # 2. BEKConsistent checks
        _, Jc = BEKConsistent._residual_jacobian(state, Ro, tw, gamma, Pr, op)
        rc_p, Jc_p = BEKConsistent._residual_jacobian(state .+ step .* dir_u, Ro, tw, gamma, Pr, op)
        rc_m, Jc_m = BEKConsistent._residual_jacobian(state .- step .* dir_u, Ro, tw, gamma, Pr, op)
        err_Jc = rel_err(Jc * dir_u, (rc_p .- rc_m) ./ (2step))

        Kc = BEKConsistent._jacobian_directional_derivative(state, Ro, tw, gamma, Pr, op, vec_v)
        err_Kc = rel_err(Kc * dir_u, ((Jc_p .- Jc_m) * vec_v) ./ (2step))

        droc = BEKConsistent._residual_ro_derivative(state, Ro, tw, gamma, Pr, op)
        rc_rop, Jc_rop = BEKConsistent._residual_jacobian(state, Ro + step, tw, gamma, Pr, op)
        rc_rom, Jc_rom = BEKConsistent._residual_jacobian(state, Ro - step, tw, gamma, Pr, op)
        err_droc = rel_err(droc, (rc_rop .- rc_rom) ./ (2step))

        rocol_c = BEKConsistent._fold_ro_column(state, tw, vec_v, Ro, gamma, Pr, op)
        err_jrov_c = rel_err(rocol_c[m+1:2m], ((Jc_rop .- Jc_rom) * vec_v) ./ (2step))

        push!(rows, (; step, err_Jt, err_Kt, err_drot, err_jrov_t,
                       err_Jc, err_Kc, err_droc, err_jrov_c))
    end
    rows
end

function run_isothermal_equivalence()
    rows = NamedTuple[]
    for Ro in (-1.0, -0.5, -0.1, 0.5, 1.0)
        s_iso = solve_isothermal(Ro; degree=80, tolerance=1e-11)
        s_trad = solve_thermal_isothermal(Ro; degree=80, tolerance=1e-11)
        s_cons = solve_consistent_isothermal(Ro; degree=80, tolerance=1e-11)
        diff_trad = maximum(abs, s_iso.fields .- s_trad.fields[1:3, :])
        diff_cons = maximum(abs, s_iso.fields .- s_cons.fields[1:3, :])
        diff_temp = max(maximum(abs, s_trad.fields[4, :] .- 1.0),
                        maximum(abs, s_cons.fields[4, :] .- 1.0))
        push!(rows, (; Ro, Hinf=s_iso.fields[1, end], diff_trad, diff_cons, diff_temp))
    end
    rows
end

function polish_thermal_fold_from_bracket(cands, is_max::Bool)
    idx = is_max ? argmax(getfield.(cands, :Tw)) : argmin(getfield.(cands, :Tw))
    triplet = cands[idx-1:idx+1]
    hs = getfield.(triplet, :Hinf)
    tws = getfield.(triplet, :Tw)
    coef = hcat(ones(3), hs, hs.^2) \ tws
    hstar = -coef[2] / (2coef[3])
    center = solve_thermal_fixed_h(hstar, cands[idx])
    left = solve_thermal_fixed_h(hstar - 1e-4, center)
    right = solve_thermal_fixed_h(hstar + 1e-4, center)
    v0 = normalize(BEKThermal.pack(right.fields) .- BEKThermal.pack(left.fields))
    solve_thermal_fold(center; null_seed=v0)
end

function run_augmented_fold_regression()
    rows = NamedTuple[]
    # 1. Traditional Ro=-1 first and second folds (N=120)
    sol = solve_thermal_isothermal(-1.0; degree=120)
    for h in -0.85:0.05:-0.55
        sol = solve_thermal_fixed_h(h, sol)
    end
    cands1 = [sol]
    for h in -0.545:0.005:-0.515
        sol = solve_thermal_fixed_h(h, sol)
        push!(cands1, sol)
    end
    f1 = polish_thermal_fold_from_bracket(cands1, true)
    d1 = thermal_fold_diagnostics(f1)
    push!(rows, (label="traditional_Ro_m1_fold1", Ro=f1.solution.Ro,
        Tw=f1.solution.Tw, Hinf=f1.solution.Hinf, residual=f1.residual,
        sigma_ratio=d1.sigma_ratio, second_sigma_ratio=d1.second_sigma_ratio,
        c2_unit=d1.c2_unit))

    for h in -0.50:0.04:-0.14
        sol = solve_thermal_fixed_h(h, sol)
    end
    cands2 = [sol]
    for h in -0.130:0.005:-0.095
        sol = solve_thermal_fixed_h(h, sol)
        push!(cands2, sol)
    end
    f2 = polish_thermal_fold_from_bracket(cands2, false)
    d2 = thermal_fold_diagnostics(f2)
    push!(rows, (label="traditional_Ro_m1_fold2", Ro=f2.solution.Ro,
        Tw=f2.solution.Tw, Hinf=f2.solution.Hinf, residual=f2.residual,
        sigma_ratio=d2.sigma_ratio, second_sigma_ratio=d2.second_sigma_ratio,
        c2_unit=d2.c2_unit))

    # 2. Consistent Ro=-0.5 fold (N=120)
    csol = solve_consistent_isothermal(-0.5; degree=120)
    for h in -0.55:0.05:-0.10
        csol = solve_consistent_fixed_h(h, csol)
    end
    ccands = [csol]
    for h in -0.098:0.002:-0.074
        csol = solve_consistent_fixed_h(h, csol)
        push!(ccands, csol)
    end
    cf = solve_consistent_fold(ccands[argmax(getfield.(ccands, :Tw))])
    cd = consistent_fold_diagnostics(cf)
    push!(rows, (label="consistent_Ro_m0p5_fold", Ro=cf.solution.Ro,
        Tw=cf.solution.Tw, Hinf=cf.solution.Hinf, residual=cf.residual,
        sigma_ratio=cd.sigma_ratio, second_sigma_ratio=cd.second_sigma_ratio,
        c2_unit=cd.c2_unit))
    rows
end

function interp_sorted(x, y, grid)
    keep = isfinite.(x) .& isfinite.(y)
    p = sortperm(x[keep])
    xx = x[keep][p]
    yy = y[keep][p]
    out = similar(grid)
    for (i, q) in enumerate(grid)
        j = clamp(searchsortedlast(xx, q), 1, length(xx) - 1)
        a = (q - xx[j]) / (xx[j+1] - xx[j])
        out[i] = (1 - a) * yy[j] + a * yy[j+1]
    end
    out
end

function run_zeromode_outer_reaudit()
    moderoot = joinpath(ROOT, "work", "results",
        "presentation_evidence_audit_20260908", "tangent")
    col_map = Dict("vH_scaled"=>3, "vF_scaled"=>4, "vG_scaled"=>5, "vT_scaled"=>6)
    rows = NamedTuple[]
    for N in (240, 280, 320)
        ref = readdlm(joinpath(moderoot, "N$(N)", "mode_epsilon_0p01.csv"), ',', Float64; skipstart=1)
        for (eps, tok) in ((0.02, "0p02"), (0.015, "0p015"))
            cur = readdlm(joinpath(moderoot, "N$(N)", "mode_epsilon_$(tok).csv"), ',', Float64; skipstart=1)
            for (ymin, ymax) in ((0.0, 10.0), (0.25, 10.0), (0.50, 10.0))
                grid = collect(range(ymin, ymax; length=801))
                for fname in ("vG_scaled", "vT_scaled", "vH_scaled", "vF_scaled")
                    c = col_map[fname]
                    a = interp_sorted(cur[:, 2], cur[:, c], grid)
                    b = interp_sorted(ref[:, 2], ref[:, c], grid)
                    dot(a, b) < 0 && (a .*= -1)
                    rel_l2 = norm(a - b) / max(norm(b), 1e-14)
                    max_abs = maximum(abs, a - b)
                    push!(rows, (; N, epsilon=eps, ymin, ymax, field=fname, rel_l2, max_abs))
                end
            end
        end
    end
    rows
end

function main()
    mkpath(OUTDIR)

    println("=== Gate F1: Analytic derivative & boundary-row checks ===")
    drows = run_derivative_gates()
    open(joinpath(OUTDIR, "derivative_gate.csv"), "w") do io
        println(io, "step,err_Jt,err_Kt,err_drot,err_jrov_t,err_Jc,err_Kc,err_droc,err_jrov_c")
        for r in drows
            @printf(io, "%.1e,%.4e,%.4e,%.4e,%.4e,%.4e,%.4e,%.4e,%.4e\n",
                r.step, r.err_Jt, r.err_Kt, r.err_drot, r.err_jrov_t,
                r.err_Jc, r.err_Kc, r.err_droc, r.err_jrov_c)
        end
    end
    best = drows[2] # step = 1e-5
    @printf("  step=1e-5 max Thermal derivative error   = %.3e\n",
        max(best.err_Jt, best.err_Kt, best.err_drot, best.err_jrov_t))
    @printf("  step=1e-5 max Consistent derivative error= %.3e\n",
        max(best.err_Jc, best.err_Kc, best.err_droc, best.err_jrov_c))

    println("\n=== Gate F2: Isothermal cross-module equivalence ===")
    irows = run_isothermal_equivalence()
    open(joinpath(OUTDIR, "isothermal_equivalence.csv"), "w") do io
        println(io, "Ro,Hinf,max_diff_traditional,max_diff_consistent,max_diff_T_minus_1")
        for r in irows
            @printf(io, "%.4f,%.12f,%.4e,%.4e,%.4e\n",
                r.Ro, r.Hinf, r.diff_trad, r.diff_cons, r.diff_temp)
        end
    end
    @printf("  max cross-module difference across Ro in [-1,1] = %.3e\n",
        maximum(r -> max(r.diff_trad, r.diff_cons, r.diff_temp), irows))

    println("\n=== Gate F3: Exact augmented fold & 1D-kernel diagnostics ===")
    frows = run_augmented_fold_regression()
    open(joinpath(OUTDIR, "augmented_fold_regression.csv"), "w") do io
        println(io, "label,Ro,Tw,Hinf,residual,sigma_ratio,second_sigma_ratio,c2_unit")
        for r in frows
            @printf(io, "%s,%.8f,%.12f,%.12f,%.4e,%.4e,%.4e,%.6e\n",
                r.label, r.Ro, r.Tw, r.Hinf, r.residual,
                r.sigma_ratio, r.second_sigma_ratio, r.c2_unit)
            @printf("  %-26s Tw=%.10f Hinf=%+.9f sig1/sigmax=%.2e sig2/sigmax=%.2e c2=%+.4e\n",
                r.label, r.Tw, r.Hinf, r.sigma_ratio, r.second_sigma_ratio, r.c2_unit)
        end
    end

    println("\n=== Gate F4: Zero-mode outer-interval collapse re-audit ===")
    zrows = run_zeromode_outer_reaudit()
    open(joinpath(OUTDIR, "zero_mode_outer_window_reaudit.csv"), "w") do io
        println(io, "N,epsilon,Y_min,Y_max,field,relative_l2,max_abs")
        for r in zrows
            @printf(io, "%d,%.4f,%.2f,%.2f,%s,%.8e,%.8e\n",
                r.N, r.epsilon, r.ymin, r.ymax, r.field, r.rel_l2, r.max_abs)
        end
    end
    for r in filter(x -> x.N == 320 && x.field == "vF_scaled", zrows)
        @printf("  N=320 vF_scaled eps=%.3f on [%.2f, %.1f]: rel_L2=%.4f%% max_abs=%.4e\n",
            r.epsilon, r.ymin, r.ymax, 100 * r.rel_l2, r.max_abs)
    end
    println("Outputs written to: $OUTDIR")
end

main()
