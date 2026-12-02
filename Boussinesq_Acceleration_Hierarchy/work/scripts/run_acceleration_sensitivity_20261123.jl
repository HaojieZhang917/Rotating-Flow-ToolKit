#!/usr/bin/env julia

include(joinpath(@__DIR__, "..", "src", "BEKIsothermal.jl"))
include(joinpath(@__DIR__, "..", "src", "BEKThermal.jl"))
include(joinpath(@__DIR__, "..", "src", "BEKConsistent.jl"))
include(joinpath(@__DIR__, "..", "src", "BEKHomotopy.jl"))
using .BEKIsothermal, .BEKThermal, .BEKConsistent, .BEKHomotopy
using LinearAlgebra, Printf, DelimitedFiles

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const OUTDIR = joinpath(ROOT, "work", "results", "acceleration_sensitivity_20261123")

rel_err(a, b) = norm(a - b, Inf) / max(norm(b, Inf), 1e-14)

# ---------------------------------------------------------------------------
# Helpers to seed Traditional & Consistent folds cleanly at arbitrary N
# ---------------------------------------------------------------------------
function seed_traditional_ro_m1_folds(degree)
    w_trad = traditional_weights()
    s0 = solve_homotopy_isothermal(-1.0; weights=w_trad, degree=degree, tolerance=1e-10)
    # Fold 1 near Hinf = -0.53276, Fold 2 near Hinf = -0.11331
    s_cur = s0
    for h in (-0.80, -0.70, -0.60, -0.55, -0.535)
        s_cur = solve_homotopy_fixed_h(h, s_cur; tolerance=1e-9)
    end
    s_left1 = solve_homotopy_fixed_h(-0.535, s_cur; tolerance=1e-9)
    s_mid1  = solve_homotopy_fixed_h(-0.53276, s_left1; tolerance=1e-9)
    s_right1 = solve_homotopy_fixed_h(-0.530, s_mid1; tolerance=1e-9)
    v0_1 = normalize(BEKHomotopy.pack(s_right1.fields) .- BEKHomotopy.pack(s_left1.fields))
    fold1 = solve_homotopy_fold(s_mid1; nullvector=v0_1, tolerance=1e-9)

    s_cur = s_right1
    for h in (-0.45, -0.35, -0.25, -0.18, -0.13, -0.116)
        s_cur = solve_homotopy_fixed_h(h, s_cur; tolerance=1e-9)
    end
    s_left2 = s_cur
    s_mid2  = solve_homotopy_fixed_h(-0.11331, s_left2; tolerance=1e-9)
    s_right2 = solve_homotopy_fixed_h(-0.110, s_mid2; tolerance=1e-9)
    v0_2 = normalize(BEKHomotopy.pack(s_right2.fields) .- BEKHomotopy.pack(s_left2.fields))
    fold2 = solve_homotopy_fold(s_mid2; nullvector=v0_2, tolerance=1e-9)
    fold1, fold2
end

function seed_consistent_fold_at_ro(ro, degree)
    w_cons = consistent_weights()
    s_cur = solve_homotopy_isothermal(ro; weights=w_cons, degree=degree, tolerance=1e-10)
    states = HomotopySolution[s_cur]
    for h in collect(s_cur.Hinf + 0.04 : 0.04 : -0.02)
        s_cur = solve_homotopy_fixed_h(h, s_cur; tolerance=1e-9)
        push!(states, s_cur)
    end
    tws = getfield.(states, :Tw)
    idx = argmax(tws)
    (idx == 1 || idx == length(states)) && error("no interior Tw maximum at Ro=$ro")
    # Refine around peak
    h_lo = states[idx - 1].Hinf
    h_hi = states[idx + 1].Hinf
    s_lo = states[idx - 1]
    fine = HomotopySolution[s_lo]
    for h in range(h_lo, h_hi; length=13)[2:end]
        push!(fine, solve_homotopy_fixed_h(h, fine[end]; tolerance=1e-9))
    end
    k = argmax(getfield.(fine, :Tw))
    v0 = normalize(BEKHomotopy.pack(fine[min(k+1, length(fine))].fields) .-
                   BEKHomotopy.pack(fine[max(k-1, 1)].fields))
    solve_homotopy_fold(fine[k]; nullvector=v0, tolerance=1e-9)
end

# ---------------------------------------------------------------------------
# Gate H1: Operator derivatives, endpoint identity, and FD fold-shift check
# ---------------------------------------------------------------------------
function run_gate_h1()
    degree = 36
    op = BEKIsothermal._operators(degree, 2.0, 0.6, 0.5)
    n = length(op.x); m = 4n
    Ro = -0.58; tw = 1.42; gamma = 1.0; Pr = 0.72
    base = solve_homotopy_isothermal(Ro; degree=degree)
    state = BEKHomotopy.pack(base.fields) .+ [0.05 * sin(0.29 * i + 0.2) for i in 1:m]
    v = normalize([cos(0.41 * i - 0.3) for i in 1:m])
    dir_u = normalize([sin(0.53 * i + 0.7) for i in 1:m])

    # 1. Endpoint exact equivalence
    r_ht, J_ht = BEKHomotopy._residual_jacobian(state, Ro, tw, 1.0, Pr, traditional_weights(), op)
    r_th, J_th = BEKThermal._residual_jacobian(state, Ro, tw, op)
    r_hc, J_hc = BEKHomotopy._residual_jacobian(state, Ro, tw, 1.0, Pr, consistent_weights(), op)
    r_co, J_co = BEKConsistent._residual_jacobian(state, Ro, tw, 1.0, Pr, op)
    eq_trad = max(norm(r_ht - r_th, Inf), norm(J_ht - J_th, Inf))
    eq_cons = max(norm(r_hc - r_co, Inf), norm(J_hc - J_co, Inf))

    # 2. General weights derivative check
    w_gen = HomotopyWeights(0.92, 0.37, 0.61, 0.44, 0.78, 0.53)
    step = 1e-5
    _, J = BEKHomotopy._residual_jacobian(state, Ro, tw, gamma, Pr, w_gen, op)
    rp, Jp = BEKHomotopy._residual_jacobian(state .+ step .* dir_u, Ro, tw, gamma, Pr, w_gen, op)
    rm, Jm = BEKHomotopy._residual_jacobian(state .- step .* dir_u, Ro, tw, gamma, Pr, w_gen, op)
    K = BEKHomotopy._jacobian_directional_derivative(state, Ro, tw, gamma, Pr, w_gen, op, v)
    err_J = rel_err(J * dir_u, (rp .- rm) ./ (2step))
    err_K = rel_err(K * dir_u, ((Jp * v) .- (Jm * v)) ./ (2step))

    dro = BEKHomotopy._residual_ro_derivative(state, Ro, tw, gamma, Pr, w_gen, op)
    jrov = BEKHomotopy._jacobian_ro_derivative_times_v(state, Ro, tw, gamma, Pr, w_gen, op, v)
    r_rop, J_rop = BEKHomotopy._residual_jacobian(state, Ro + step, tw, gamma, Pr, w_gen, op)
    r_rom, J_rom = BEKHomotopy._residual_jacobian(state, Ro - step, tw, gamma, Pr, w_gen, op)
    err_dro = rel_err(dro, (r_rop .- r_rom) ./ (2step))
    err_jrov = rel_err(jrov, ((J_rop * v) .- (J_rom * v)) ./ (2step))

    M_eta = BEKHomotopy._residual_eta_derivatives(state, Ro, gamma, op)
    N_eta = BEKHomotopy._jacobian_eta_derivatives_times_v(state, Ro, gamma, op, v)
    err_meta = 0.0; err_neta = 0.0
    step_eta = 1e-3
    for j in 1:6
        wp = perturb_weight(w_gen, j, step_eta)
        wm = perturb_weight(w_gen, j, -step_eta)
        rep, Jep = BEKHomotopy._residual_jacobian(state, Ro, tw, gamma, Pr, wp, op)
        rem, Jem = BEKHomotopy._residual_jacobian(state, Ro, tw, gamma, Pr, wm, op)
        err_meta = max(err_meta, rel_err(view(M_eta, :, j), (rep .- rem) ./ (2step_eta)))
        err_neta = max(err_neta, rel_err(view(N_eta, :, j), ((Jep * v) .- (Jem * v)) ./ (2step_eta)))
    end

    deriv_summary = (; eq_trad, eq_cons, err_J, err_K, err_dro, err_jrov, err_meta, err_neta)

    # 3. Direct finite-perturbation fold-shift validation of adjoint dTw_c / deta_j
    fd_rows = NamedTuple[]
    delta = 1e-4
    for degree_fd in (120, 160)
        f1, f2 = seed_traditional_ro_m1_folds(degree_fd)
        fc = seed_consistent_fold_at_ro(-0.55, degree_fd)
        for (case_label, fold) in (
            ("Traditional_Ro_-1_Fold1", f1),
            ("Traditional_Ro_-1_Fold2", f2),
            ("Consistent_Ro_-0.55_Fold", fc),
        )
            sens = homotopy_fold_sensitivities(fold)
            w_base = fold.solution.weights
            for j in 1:6
                fp = solve_homotopy_fold(fold.solution; weights=perturb_weight(w_base, j, delta),
                    nullvector=fold.nullvector, tolerance=1e-10)
                fm = solve_homotopy_fold(fold.solution; weights=perturb_weight(w_base, j, -delta),
                    nullvector=fold.nullvector, tolerance=1e-10)
                fd_val = (fp.solution.Tw - fm.solution.Tw) / (2delta)
                adj_val = sens.dTw_deta[j]
                abs_diff = abs(adj_val - fd_val)
                rel_diff = abs_diff / max(abs(fd_val), 1e-12)
                push!(fd_rows, (N=degree_fd, case=case_label, Ro=fold.solution.Ro,
                    Tw_c=fold.solution.Tw, channel=String(CHANNEL_NAMES[j]),
                    adjoint=adj_val, centered_fd=fd_val,
                    abs_diff=abs_diff, rel_diff=rel_diff))
            end
        end
    end
    deriv_summary, fd_rows
end

# ---------------------------------------------------------------------------
# Experiment S1: Traditional fold sensitivity anatomy across N = 120, 160, 200
# ---------------------------------------------------------------------------
function run_traditional_sensitivities()
    rows = NamedTuple[]
    for degree in (120, 160, 200)
        f1, f2 = seed_traditional_ro_m1_folds(degree)
        # Also step both folds to Ro = -0.995 (near Ro_cusp = -0.9937292)
        f1_995 = f1
        f2_995 = f2
        for r in (-0.999, -0.997, -0.995)
            f1_995 = solve_homotopy_fold(f1_995.solution; Ro=r, nullvector=f1_995.nullvector, tolerance=1e-9)
            f2_995 = solve_homotopy_fold(f2_995.solution; Ro=r, nullvector=f2_995.nullvector, tolerance=1e-9)
        end
        for (lbl, fld) in (
            ("Fold1_primary", f1),
            ("Fold2_secondary", f2),
            ("Fold1_near_cusp", f1_995),
            ("Fold2_near_cusp", f2_995),
        )
            s = homotopy_fold_sensitivities(fld)
            push!(rows, (
                N=degree, label=lbl, Ro=s.Ro, Tw=s.Tw, Hinf=s.Hinf,
                sigma_ratio=s.sigma_ratio, c2_over_ctw_g=s.c2_over_ctw_g,
                dTw_dRo=s.dTw_dRo,
                d_eta_cf=s.dTw_deta[1],
                d_eta_cor_r=s.dTw_deta[2],
                d_eta_curv_r=s.dTw_deta[3],
                d_eta_adv_r=s.dTw_deta[4],
                d_eta_cor_t=s.dTw_deta[5],
                d_eta_adv_t=s.dTw_deta[6],
                d_omitted_sum=s.dTw_d_omitted_sum,
                d_rotational_r=s.dTw_d_rotational_r,
                d_coriolis_all=s.dTw_d_coriolis_all,
                d_advection_all=s.dTw_d_advection_all,
            ))
        end
    end
    rows
end

# ---------------------------------------------------------------------------
# Experiment S2: Consistent fold-tail band sensitivity anatomy (N = 160, 200)
# ---------------------------------------------------------------------------
function run_consistent_band_sensitivities()
    ros = [-0.70, -0.65, -0.60, -0.55, -0.50, -0.48]
    rows = NamedTuple[]
    for degree in (160, 200)
        fld = seed_consistent_fold_at_ro(-0.55, degree)
        # Continue upward to -0.48 and downward to -0.70
        fold_map = Dict{Float64, HomotopyFold}(-0.55 => fld)
        cur = fld
        for r in (-0.575, -0.60, -0.625, -0.65, -0.675, -0.70)
            cur = solve_homotopy_fold(cur.solution; Ro=r, nullvector=cur.nullvector, tolerance=1e-9)
            r in ros && (fold_map[r] = cur)
        end
        cur = fld
        for r in (-0.525, -0.50, -0.49, -0.48)
            cur = solve_homotopy_fold(cur.solution; Ro=r, nullvector=cur.nullvector, tolerance=1e-9)
            r in ros && (fold_map[r] = cur)
        end
        for r in ros
            s = homotopy_fold_sensitivities(fold_map[r])
            push!(rows, (
                N=degree, Ro=s.Ro, Tw=s.Tw, Hinf=s.Hinf, epsilon=-s.Hinf,
                sigma_ratio=s.sigma_ratio, c2_over_ctw_g=s.c2_over_ctw_g,
                dTw_dRo=s.dTw_dRo,
                d_eta_cf=s.dTw_deta[1],
                d_eta_cor_r=s.dTw_deta[2],
                d_eta_curv_r=s.dTw_deta[3],
                d_eta_adv_r=s.dTw_deta[4],
                d_eta_cor_t=s.dTw_deta[5],
                d_eta_adv_t=s.dTw_deta[6],
                d_omitted_sum=s.dTw_d_omitted_sum,
                d_rotational_r=s.dTw_d_rotational_r,
                d_coriolis_all=s.dTw_d_coriolis_all,
                d_advection_all=s.dTw_d_advection_all,
            ))
        end
    end
    rows
end

# ---------------------------------------------------------------------------
# Experiment S3: Global homotopy paths s in [0, 1] at Ro = -1.0 and Ro = -0.60
# ---------------------------------------------------------------------------
function step_fold_in_s(fold_start::HomotopyFold, s_start::Float64, s_targets::Vector{Float64},
                        w0::HomotopyWeights, w1::HomotopyWeights, degree::Int, path_label::String;
                        tw_max=2.25, h_max=-0.015)
    rows = NamedTuple[]
    cur = fold_start
    s_cur = s_start
    d0 = homotopy_fold_sensitivities(cur)
    push!(rows, (N=degree, path=path_label, s=s_cur, Hinf=cur.solution.Hinf,
        Tw=cur.solution.Tw, scaled_defect=(1.0 - s_cur)*(cur.solution.Tw - 1.0),
        c2_over_ctw_g=d0.c2_over_ctw_g, sigma_ratio=d0.sigma_ratio))

    ds_cap = 0.05
    for s_tgt in s_targets
        while abs(s_tgt - s_cur) > 1e-9
            dir = sign(s_tgt - s_cur)
            ds = min(abs(s_tgt - s_cur), ds_cap)
            ok = false
            while ds >= 5e-4
                s_try = s_cur + dir * ds
                try
                    cand = solve_homotopy_fold(cur.solution;
                        weights=affine_weights(w0, w1, s_try),
                        nullvector=cur.nullvector, tolerance=1e-9)
                    cur = cand; s_cur = s_try
                    ds_cap = min(0.05, 1.25 * ds)
                    d = homotopy_fold_sensitivities(cur)
                    push!(rows, (N=degree, path=path_label, s=s_cur, Hinf=cur.solution.Hinf,
                        Tw=cur.solution.Tw, scaled_defect=(1.0 - s_cur)*(cur.solution.Tw - 1.0),
                        c2_over_ctw_g=d.c2_over_ctw_g, sigma_ratio=d.sigma_ratio))
                    ok = true
                    break
                catch
                    ds *= 0.5
                end
            end
            (!ok || cur.solution.Tw > tw_max || cur.solution.Hinf > h_max) && return rows
        end
    end
    rows
end

function bisect_s_at_tw2(f_start::HomotopyFold, rows, w0::HomotopyWeights, w1::HomotopyWeights,
                         degree::Int, path_label::String)
    k = findfirst(i -> (rows[i].Tw - 2.0) * (rows[i+1].Tw - 2.0) <= 0.0, 1:length(rows)-1)
    isnothing(k) && return nothing
    # Advance cleanly to rows[k]
    cur = f_start
    for r in rows[2:k]
        cur = solve_homotopy_fold(cur.solution; weights=affine_weights(w0, w1, r.s),
            nullvector=cur.nullvector, tolerance=1e-9)
    end
    fa = cur; sa = rows[k].s; ta = fa.solution.Tw - 2.0
    fb = solve_homotopy_fold(fa.solution; weights=affine_weights(w0, w1, rows[k+1].s),
        nullvector=fa.nullvector, tolerance=1e-9)
    sb = rows[k+1].s
    fm = fa; sm = sa
    for _ in 1:40
        sm = 0.5 * (sa + sb)
        fm = solve_homotopy_fold(fa.solution; weights=affine_weights(w0, w1, sm),
            nullvector=fa.nullvector, tolerance=1e-9)
        tm = fm.solution.Tw - 2.0
        if abs(tm) < 1e-12 || abs(sb - sa) < 1e-12
            break
        elseif ta * tm <= 0.0
            sb = sm; fb = fm
        else
            sa = sm; fa = fm; ta = tm
        end
    end
    dm = homotopy_fold_sensitivities(fm)
    (N=degree, path=path_label, Ro=fm.solution.Ro, s_at_Tw2=sm,
     Tw=fm.solution.Tw, Hinf=fm.solution.Hinf,
     c2_over_ctw_g=dm.c2_over_ctw_g, sigma_ratio=dm.sigma_ratio)
end

function solve_lab_centrifugal_outer_h0(r; nsteps=4000)
    # Outer DAE for Lab-Frame Centrifugal (1,1,1,0,0,0):
    # Radial: chi * q^2 = omega^2 => theta = 2 - omega^2/q^2 => p_Y = 3*r*p^2/q - Pr*r*h*p
    # Azimuthal (no chi factor): p_Y + r*h*p - q*h_Y = 0 => dh/dg = (3*r*p/q + (1 - Pr)*r*h) / q
    Pr = 0.72
    s = (2.0 - r - r^2) / 2.0
    u = [0.0, -1.0]
    dg = -1.0 / nsteps
    function rhs(g, st)
        p, h = st
        q = s + r * g
        [3.0 * r * p / q - Pr * r * h,
         (3.0 * r * p / q + (1.0 - Pr) * r * h) / q]
    end
    for k in 0:nsteps-1
        g = 1.0 + k * dg
        k1 = rhs(g, u)
        k2 = rhs(g + 0.5dg, u .+ 0.5dg .* k1)
        k3 = rhs(g + 0.5dg, u .+ 0.5dg .* k2)
        k4 = rhs(g + dg, u .+ dg .* k3)
        u .+= (dg / 6.0) .* (k1 .+ 2k2 .+ 2k3 .+ k4)
    end
    u[2] # h0(r)
end

function find_lab_centrifugal_ro_t()
    ra = -0.80; rb = -0.45
    ha = solve_lab_centrifugal_outer_h0(ra)
    hb = solve_lab_centrifugal_outer_h0(rb)
    ha * hb <= 0.0 || return (Ro_t=NaN, h0_a=ha, h0_b=hb)
    rm = 0.5 * (ra + rb)
    for _ in 1:45
        rm = 0.5 * (ra + rb)
        hm = solve_lab_centrifugal_outer_h0(rm; nsteps=8000)
        if abs(hm) < 1e-13 || abs(rb - ra) < 1e-12
            break
        elseif ha * hm <= 0.0
            rb = rm; hb = hm
        else
            ra = rm; ha = hm
        end
    end
    (Ro_t=rm, h0_a=ha, h0_b=hb)
end

function main()
    mkpath(OUTDIR)

    if !("--only-s3" in ARGS)
    println("=== Gate H1: Operator equivalence, analytic derivatives & FD fold-shift check ===")
    dsum, fd_rows = run_gate_h1()
    @printf("  Endpoint diff: Traditional=%.2e Consistent=%.2e\n", dsum.eq_trad, dsum.eq_cons)
    @printf("  Analytic derivs (step=1e-5): J=%.2e K=%.2e dRo=%.2e d(Jv)/dRo=%.2e M_eta=%.2e N_eta=%.2e\n",
        dsum.err_J, dsum.err_K, dsum.err_dro, dsum.err_jrov, dsum.err_meta, dsum.err_neta)
    open(joinpath(OUTDIR, "gate_h1_fd_fold_validation.csv"), "w") do io
        println(io, "N,case,Ro,Tw_c,channel,adjoint_dTw_deta,centered_fd_dTw_deta,abs_diff,rel_diff")
        for r in fd_rows
            @printf(io, "%d,%s,%.6f,%.10f,%s,%+.12e,%+.12e,%.4e,%.4e\n",
                r.N, r.case, r.Ro, r.Tw_c, r.channel, r.adjoint, r.centered_fd, r.abs_diff, r.rel_diff)
        end
    end
    max_abs_fd = maximum(getfield.(fd_rows, :abs_diff))
    max_rel_fd = maximum(r.rel_diff for r in fd_rows if abs(r.centered_fd) > 1e-6)
    @printf("  FD fold-shift check across 36 (case, channel, N) pairs: max |adj - FD| = %.3e, max rel_err = %.3e\n",
        max_abs_fd, max_rel_fd)
    @assert max(dsum.eq_trad, dsum.eq_cons) < 1e-14
    @assert max(dsum.err_J, dsum.err_K, dsum.err_dro, dsum.err_jrov, dsum.err_meta, dsum.err_neta) < 1e-7
    @assert max_abs_fd < 1e-6

    println("\n=== Experiment S1: Traditional fold 6-channel sensitivities (N=120, 160, 200) ===")
    s1_rows = run_traditional_sensitivities()
    open(joinpath(OUTDIR, "traditional_fold_sensitivities.csv"), "w") do io
        println(io, "N,label,Ro,Tw,Hinf,sigma_ratio,c2_over_ctw_g,dTw_dRo,d_eta_cf,d_eta_cor_r,d_eta_curv_r,d_eta_adv_r,d_eta_cor_t,d_eta_adv_t,d_omitted_sum,d_rotational_r,d_coriolis_all,d_advection_all")
        for r in s1_rows
            @printf(io, "%d,%s,%.6f,%.10f,%.10f,%.4e,%+.8e,%+.8e,%+.10e,%+.10e,%+.10e,%+.10e,%+.10e,%+.10e,%+.10e,%+.10e,%+.10e,%+.10e\n",
                r.N, r.label, r.Ro, r.Tw, r.Hinf, r.sigma_ratio, r.c2_over_ctw_g, r.dTw_dRo,
                r.d_eta_cf, r.d_eta_cor_r, r.d_eta_curv_r, r.d_eta_adv_r, r.d_eta_cor_t, r.d_eta_adv_t,
                r.d_omitted_sum, r.d_rotational_r, r.d_coriolis_all, r.d_advection_all)
        end
    end
    for r in filter(x -> x.N == 200, s1_rows)
        @printf("  N=200 %-16s Ro=%.3f Tw=%.8f: cor_r=%+.5f curv_r=%+.5f adv_r=%+.5f cor_t=%+.5f adv_t=%+.5f (sum_omit=%+.5f)\n",
            r.label, r.Ro, r.Tw, r.d_eta_cor_r, r.d_eta_curv_r, r.d_eta_adv_r, r.d_eta_cor_t, r.d_eta_adv_t, r.d_omitted_sum)
    end

    println("\n=== Experiment S2: Consistent fold-tail band 6-channel sensitivities (N=160, 200) ===")
    s2_rows = run_consistent_band_sensitivities()
    open(joinpath(OUTDIR, "consistent_fold_band_sensitivities.csv"), "w") do io
        println(io, "N,Ro,Tw,Hinf,epsilon,sigma_ratio,c2_over_ctw_g,dTw_dRo,d_eta_cf,d_eta_cor_r,d_eta_curv_r,d_eta_adv_r,d_eta_cor_t,d_eta_adv_t,d_omitted_sum,d_rotational_r,d_coriolis_all,d_advection_all")
        for r in s2_rows
            @printf(io, "%d,%.6f,%.10f,%.10f,%.10f,%.4e,%+.8e,%+.8e,%+.10e,%+.10e,%+.10e,%+.10e,%+.10e,%+.10e,%+.10e,%+.10e,%+.10e,%+.10e\n",
                r.N, r.Ro, r.Tw, r.Hinf, r.epsilon, r.sigma_ratio, r.c2_over_ctw_g, r.dTw_dRo,
                r.d_eta_cf, r.d_eta_cor_r, r.d_eta_curv_r, r.d_eta_adv_r, r.d_eta_cor_t, r.d_eta_adv_t,
                r.d_omitted_sum, r.d_rotational_r, r.d_coriolis_all, r.d_advection_all)
        end
    end
    for r in filter(x -> x.N == 200, s2_rows)
        @printf("  N=200 Ro=%+.2f eps=%.4f Tw=%.6f: cf=%+.4f cor_r=%+.4f curv_r=%+.4f adv_r=%+.3e cor_t=%+.4f adv_t=%+.4f\n",
            r.Ro, r.epsilon, r.Tw, r.d_eta_cf, r.d_eta_cor_r, r.d_eta_curv_r, r.d_eta_adv_r, r.d_eta_cor_t, r.d_eta_adv_t)
    end
    end

    println("\n=== Experiment S3: Global homotopy paths s in [0, 1] at Ro=-1.0 and Ro=-0.60 ===")
    s_grid_m1 = vcat(collect(0.05:0.05:0.85), [0.88, 0.90, 0.92, 0.94, 0.95, 0.96, 0.97, 0.975, 0.98, 0.985, 0.99])
    m1_rows = NamedTuple[]
    tw2_rows = NamedTuple[]
    for degree in (160, 200)
        f1, f2 = seed_traditional_ro_m1_folds(degree)
        ru1 = step_fold_in_s(f1, 0.0, s_grid_m1, traditional_weights(), consistent_weights(), degree, "Ro_-1_Fold1_uniform")
        rr1 = step_fold_in_s(f1, 0.0, s_grid_m1, traditional_weights(), lab_centrifugal_weights(), degree, "Ro_-1_Fold1_rotational")
        ru2 = step_fold_in_s(f2, 0.0, s_grid_m1, traditional_weights(), consistent_weights(), degree, "Ro_-1_Fold2_uniform")
        append!(m1_rows, ru1); append!(m1_rows, rr1); append!(m1_rows, ru2)

        for (fstart, rlist, w0, w1, lbl) in (
            (f1, ru1, traditional_weights(), consistent_weights(), "Ro_-1_Fold1_uniform"),
            (f1, rr1, traditional_weights(), lab_centrifugal_weights(), "Ro_-1_Fold1_rotational"),
            (f2, ru2, traditional_weights(), consistent_weights(), "Ro_-1_Fold2_uniform"),
        )
            b = bisect_s_at_tw2(fstart, rlist, w0, w1, degree, lbl)
            !isnothing(b) && push!(tw2_rows, b)
        end
    end
    open(joinpath(OUTDIR, "homotopy_ro_m1_paths.csv"), "w") do io
        println(io, "N,path,s,Hinf,Tw,scaled_defect,c2_over_ctw_g,sigma_ratio")
        for r in m1_rows
            @printf(io, "%d,%s,%.10f,%.10f,%.10f,%.10f,%+.8e,%.4e\n",
                r.N, r.path, r.s, r.Hinf, r.Tw, r.scaled_defect, r.c2_over_ctw_g, r.sigma_ratio)
        end
    end

    m60_rows = NamedTuple[]
    s_down_u = collect(0.95:-0.05:0.0)
    s_down_l = vcat(collect(0.95:-0.05:0.10), collect(0.08:-0.02:0.0))
    for degree in (160, 200)
        fc = seed_consistent_fold_at_ro(-0.60, degree)
        r60_u = step_fold_in_s(fc, 1.0, s_down_u, traditional_weights(), consistent_weights(), degree, "Ro_-0.60_uniform_backward")
        r60_l = step_fold_in_s(fc, 1.0, s_down_l, lab_centrifugal_weights(), consistent_weights(), degree, "Ro_-0.60_lab_cf_to_consistent"; h_max=-0.008)
        append!(m60_rows, r60_u); append!(m60_rows, r60_l)
        b60 = bisect_s_at_tw2(fc, r60_u, traditional_weights(), consistent_weights(), degree, "Ro_-0.60_uniform_backward")
        !isnothing(b60) && push!(tw2_rows, b60)
    end
    open(joinpath(OUTDIR, "homotopy_ro_m060_paths.csv"), "w") do io
        println(io, "N,path,s,Hinf,Tw,scaled_defect,c2_over_ctw_g,sigma_ratio")
        for r in m60_rows
            @printf(io, "%d,%s,%.10f,%.10f,%.10f,%.10f,%+.8e,%.4e\n",
                r.N, r.path, r.s, r.Hinf, r.Tw, r.scaled_defect, r.c2_over_ctw_g, r.sigma_ratio)
        end
    end
    open(joinpath(OUTDIR, "homotopy_zero_density_crossings.csv"), "w") do io
        println(io, "N,path,Ro,s_at_Tw2,Tw,Hinf,c2_over_ctw_g,sigma_ratio")
        for b in tw2_rows
            @printf(io, "%d,%s,%.4f,%.12f,%.12f,%.10f,%+.8e,%.4e\n",
                b.N, b.path, b.Ro, b.s_at_Tw2, b.Tw, b.Hinf, b.c2_over_ctw_g, b.sigma_ratio)
            @printf("  chi_w=0 (Tw=2) crossing (N=%d %-28s): s=%.10f Hinf=%.8f\n",
                b.N, b.path, b.s_at_Tw2, b.Hinf)
        end
    end

    lab_rot = find_lab_centrifugal_ro_t()
    @printf("  Lab-Frame Centrifugal (1,1,1,0,0,0) outer DAE critical Ro_t = %.10f (vs Consistent Ro_t = -0.4703674165)\n",
        lab_rot.Ro_t)
    for p in ("Ro_-0.60_uniform_backward", "Ro_-0.60_lab_cf_to_consistent")
        sub = filter(x -> x.N == 200 && x.path == p, m60_rows)
        @printf("  Ro=-0.60 %-30s: s=%.3f (Tw=%.6f, Hinf=%.6f) -> s=%.3f (Tw=%.6f, Hinf=%.6f)\n",
            p, sub[1].s, sub[1].Tw, sub[1].Hinf, sub[end].s, sub[end].Tw, sub[end].Hinf)
    end
    println("Outputs written to: $OUTDIR")
end

main()
