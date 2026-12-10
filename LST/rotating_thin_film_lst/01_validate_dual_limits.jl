#!/usr/bin/env julia
#=
01_validate_dual_limits.jl
==========================

Comprehensive benchmark and dual-limit verification for RotatingFilmLST.jl:
  Test 1: P_N - P_{N-2} barycentric pressure extrapolation exactness.
  Test 2: Temporal <-> Spatial eigenvalue reciprocity (< 1e-11).
  Test 3: Spectral grid convergence (N = 40, 60, 80, 100) for surface & shear modes.
  Test 4: Large-E thin-film benchmark (Yih 1963 kinematic wave speed,
          Needham-Merkin 1987 hydrostatic threshold Gamma_g,crit = (2/5) R^2 H^3,
          and Charwat 1972 / Sisoev 2003 Coriolis stabilization).
  Test 5: Small-E thick-film convergence to classical semi-infinite von Karman LST
          (comparing against VonKarmanLST.jl at R=285.36, alpha=0.38482, beta=0.07759).

Outputs:
  results/dual_limit_validation.csv
=#

include(joinpath(@__DIR__, "src", "RotatingFilmLST.jl"))
include(joinpath(@__DIR__, "src", "SemiInfiniteVonKarmanRef.jl"))
using .RotatingFilmLST
using .SemiInfiniteVonKarmanRef

using LinearAlgebra, Printf

const OUT_DIR = joinpath(@__DIR__, "results")
mkpath(OUT_DIR)

rows = NamedTuple[]
all_passed = true
function record!(test_name, metric, value, target, tol, passed)
    global all_passed
    all_passed = all_passed && passed
    status = passed ? "PASS" : "FAIL"
    @printf("[%s] %-22s | %-28s = %12.6e (target %12.6e, tol %.1e)\n",
            status, test_name, metric, value, target, tol)
    push!(rows, (test=test_name, metric=metric, value=value, target=target, tol=tol, status=status))
end

println("=== 1. P_N - P_{N-2} Pressure Extrapolation Polynomial Exactness ===")
let N = 60
    etop = p_top_weights(N)
    x_int = -cos.((1:N-1) .* (π / N))
    max_err = 0.0
    for k in 0:(N - 2)
        val = dot(etop, x_int .^ k)
        max_err = max(max_err, abs(val - 1.0))
    end
    record!("T1_poly_exact", "max_deg_N-2_err", max_err, 0.0, 1e-13, max_err < 1e-13)
end

println("\n=== 2. Temporal <-> Spatial Reciprocity ===")
let H = 1.5, R = 300.0, alpha0 = 0.4, n_theta = 15, gamma_s = 5000.0
    bf = baseflow_vonkarman_film(H; N=120)
    modes = solve_temporal_clean(bf; R=R, alpha=alpha0, n_theta=n_theta,
                                 gamma_s=gamma_s, N1=48, N2=64, tol_match=1e-4)
    println("  Found $(length(modes)) clean temporal modes; testing top 3:")
    for idx in 1:min(3, length(modes))
        om = modes[idx].omega
        op_sp = assemble_spatial_pencil(bf; R=R, omega=om, n_theta=n_theta,
                                        gamma_s=gamma_s, N=64)
        sp = solve_spatial_spectrum(op_sp; shift=alpha0, maxabs=10.0)
        dmin = minimum(abs(m.alpha - alpha0) for m in sp)
        @printf("    Mode %d (%s): omega = %.10f %+.10fi -> min|alpha - %.2f| = %.3e\n",
                idx, modes[idx].kind, real(om), imag(om), alpha0, dmin)
        record!("T2_reciprocity", "mode$(idx)_alpha_err", dmin, 0.0, 1e-11, dmin < 1e-11)
    end
end

println("\n=== 3. Spectral Grid Convergence (Surface & Shear Modes) ===")
let H = 2.5, R = 300.0, alpha0 = 0.38, n_theta = 20, gamma_s = 3000.0
    bf = baseflow_vonkarman_film(H; N=160)
    Ns = (40, 60, 80, 100)
    # Identify a surface mode and a shear mode at N=100 (using N1=80, N2=100)
    ref_modes = solve_temporal_clean(bf; R=R, alpha=alpha0, n_theta=n_theta,
                                     gamma_s=gamma_s, N1=80, N2=100, tol_match=1e-6)
    surf_ref = first(filter(m -> m.kind == :surface, ref_modes))
    shear_ref = first(filter(m -> m.kind == :shear, ref_modes))
    @printf("  Reference N=100 surface: %.12f %+.12fi (eta_ratio=%.3f)\n",
            real(surf_ref.omega), imag(surf_ref.omega), surf_ref.eta_ratio)
    @printf("  Reference N=100 shear  : %.12f %+.12fi (eta_ratio=%.3e)\n",
            real(shear_ref.omega), imag(shear_ref.omega), shear_ref.eta_ratio)

    for (label, om_ref) in (("surface", surf_ref.omega), ("shear", shear_ref.omega))
        errs = Float64[]
        for N in Ns
            tp = assemble_temporal_pencil(bf; R=R, alpha=alpha0, n_theta=n_theta,
                                          gamma_s=gamma_s, N=N)
            ms = solve_temporal_raw(tp; max_abs_omega=1e3)
            best = ms[argmin([abs(m.omega - om_ref) for m in ms])]
            err = abs(best.omega - om_ref) / max(1.0, abs(om_ref))
            push!(errs, err)
            @printf("    %-7s N=%3d: rel_err = %.3e\n", label, N, err)
            if N == 80
                record!("T3_grid_conv", "$(label)_N80_vs_N100", err, 0.0, 1e-9, err < 1e-9)
            end
        end
    end
end

println("\n=== 4. Large-E Thin-Film Benchmark (Yih / Needham-Merkin / Charwat) ===")
# 4a) Kinematic wave speed c_ph = omega_r / alpha -> R * H^2 at H=0.1, n_theta=0
let H = 0.1, R = 200.0, alpha0 = 0.01  # alpha*H = 1e-3
    bf = baseflow_ekman_film(H; N=60)
    modes = solve_temporal_clean(bf; R=R, alpha=alpha0, n_theta=0.0,
                                 gamma_s=0.0, Gamma_g=0.0, N1=36, N2=48, tol_match=1e-6)
    surf = first(filter(m -> m.kind == :surface, modes))
    c_num = real(surf.omega) / alpha0
    c_ana = R * H^2
    rel = abs(c_num - c_ana) / c_ana
    record!("T4a_kinematic_speed", "c_ph_vs_RH2", c_num, c_ana, 1e-3, rel < 1e-3)
end

# 4b) Needham-Merkin hydrostatic threshold Gamma_g,crit = (2/5) R^2 H^3 (no Coriolis)
let H = 0.2, R = 200.0, alpha0 = 0.02
    bf = baseflow_nusselt_parabolic(H; N=60, include_quartic_coriolis=false)
    Gg_crit_ana = (2.0 / 5.0) * R^2 * H^3  # = 128.0
    # Scan Gamma_g around 1.0 * Gg_crit_ana to locate zero crossing of imag(omega)
    # Needham & Merkin (1987, J. Fluid Mech. 184, 357-379; cf. Craster & Matar 2009 p. 1151):
    # long-wave lubrication threshold Q*Omega^2/(2*pi*g*nu) = 5/6 <=> Gamma_g,crit = (2/5)*R^2*H^3.
    # Tolerance 2e-3 accounts for finite wavenumber dispersion O((alpha*H)^2) ~ 1.6e-5 and linear bracket interpolation.
    function wi_at(Gg_ratio)
        ms = solve_temporal_clean(bf; R=R, alpha=alpha0, n_theta=0.0,
                                  gamma_s=0.0, Gamma_g=Gg_ratio * Gg_crit_ana,
                                  N1=36, N2=48, tol_match=1e-6,
                                  coriolis=false, convective_curvature=false)
        return imag(first(filter(m -> m.kind == :surface, ms)).omega)
    end
    wi_low = wi_at(0.99)
    wi_high = wi_at(1.01)
    # Linear interpolation for exact crossing ratio
    ratio_crit = 0.99 + 0.02 * wi_low / (wi_low - wi_high)
    @printf("  Needham-Merkin: wi(0.99*crit)=%.4e, wi(1.01*crit)=%.4e -> crit_ratio=%.6f\n",
            wi_low, wi_high, ratio_crit)
    record!("T4b_needham_merkin", "Gamma_g_crit_ratio", ratio_crit, 1.0, 2e-3, abs(ratio_crit - 1.0) < 2e-3)
end

# 4c) Charwat / Sisoev Coriolis stabilization for axisymmetric long waves
let R = 200.0, gamma_s = 1000.0, alpha0 = 0.05
    for H in (0.4, 0.6, 0.8)
        bf_ek = baseflow_ekman_film(H; N=60)
        bf_nu = baseflow_nusselt_parabolic(H; N=60, include_quartic_coriolis=false)
        m_ek = first(filter(m -> m.kind == :surface,
                     solve_temporal_clean(bf_ek; R=R, alpha=alpha0, n_theta=0, gamma_s=gamma_s,
                                          N1=40, N2=54, coriolis=true)))
        m_nu = first(filter(m -> m.kind == :surface,
                     solve_temporal_clean(bf_nu; R=R, alpha=alpha0, n_theta=0, gamma_s=gamma_s,
                                          N1=40, N2=54, coriolis=false)))
        wi_ek = imag(m_ek.omega)
        wi_nu = imag(m_nu.omega)
        stabilized = wi_ek < wi_nu
        @printf("  Charwat Coriolis check H=%.1f (E=%.2f): wi_ekman=%.5e < wi_nusselt=%.5e\n",
                H, 1/H^2, wi_ek, wi_nu)
        record!("T4c_coriolis_stab", "H$(H)_wi_ek_lt_nu", wi_ek, wi_nu, 0.0, stabilized)
    end
end

println("\n=== 5. Small-E Thick-Film Convergence to Classical Semi-Infinite von Karman LST ===")
let R = 285.36, alpha0 = 0.38482, beta0 = 0.07759
    vk_base = solve_vk_semi_infinite_base()

    # Reference 1: Semi-infinite Orr-Sommerfeld-Squire temporal spectrum at R_t=350, filtered across N=79 & N=99
    # Note: OS-Squire neglects O(1/R^2) viscous curvature terms whereas primitive-variable LST retains exact cylindrical operators,
    # and finite film depth H=25 introduces physical exponential tail truncation ~ exp(-sqrt(alpha^2+beta^2)*H) ~ 6e-5 (hence tol 1e-4 / 1e-3).
    R_t, alpha_t, beta_t = 350.0, 0.38, 0.08
    ms_vk1 = solve_vk_temporal_os(vk_base; R=R_t, alpha=alpha_t, beta=beta_t, N=79, zmax=40.0)
    ms_vk2 = solve_vk_temporal_os(vk_base; R=R_t, alpha=alpha_t, beta=beta_t, N=99, zmax=40.0)
    vk_clean = [w2 for w2 in ms_vk2 if any(abs(w2 - w1) < 1e-6 for w1 in ms_vk1)]
    sort!(vk_clean, by=w -> -imag(w))
    om_vk_os_ref = R_t * vk_clean[1]  # Reduced OS-Squire approximation (Ekman units, O(1/R) truncation)
    om_vk_ref    = solve_vk_temporal_primitive(vk_base; R=R_t, alpha=alpha_t, beta=beta_t, N=99, target_omega=om_vk_os_ref)

    # Reference 2: Semi-infinite primitive-variable spatial eigenvalue at stationary frequency omega = 0
    alpha_vk_sp = solve_vk_spatial_primitive(vk_base; R=R, beta=beta0, omega=0.0, N=99, shift=alpha0)
    @printf("  Semi-infinite temporal primitive ref (R=350, Ekman): omega = %.10f %+.10fi (OS-Squire approx: %.6f %+.6fi)\n",
            real(om_vk_ref), imag(om_vk_ref), real(om_vk_os_ref), imag(om_vk_os_ref))
    @printf("  Semi-infinite spatial primitive ref  (R=285.36, om=0): alpha = %.10f %+.10fi\n",
            real(alpha_vk_sp), imag(alpha_vk_sp))

    # Continue spatial eigenvalue downward from H=25 -> H=4 for fast & branch-consistent tracking
    Hs_desc = (30.0, 25.0, 20.0, 15.0, 10.0, 8.0, 6.0, 4.0)
    t5_rows = NamedTuple[]
    a_seed = alpha_vk_sp
    for H in Hs_desc
        bf = baseflow_vonkarman_film(H; N=140)
        N_use = H >= 25.0 ? 88 : (H >= 15.0 ? 72 : 56)
        # Spatial primitive-variable check at (R=285.36, omega=0)
        op_film_sp = assemble_spatial_pencil(bf; R=R, omega=0.0, beta=beta0, gamma_s=7200.0, N=N_use)
        a_film, _ = refine_spatial_mode(op_film_sp, a_seed; tol=1e-12, maxit=20)
        a_seed = a_film
        rel_sp = abs(a_film - alpha_vk_sp) / abs(alpha_vk_sp)

        # Temporal check at (R_t=350, alpha_t=0.38, beta_t=0.08)
        ms = solve_temporal_clean(bf; R=R_t, alpha=alpha_t, beta=beta_t, gamma_s=7200.0,
                                  N1=max(40, N_use - 16), N2=N_use, tol_match=1e-4)
        shear_ms = filter(m -> m.kind == :shear, ms)
        best = isempty(shear_ms) ? ms[1] : shear_ms[argmin([abs(m.omega - om_vk_ref) for m in shear_ms])]
        rel_os = abs(best.omega - om_vk_ref) / abs(om_vk_ref)
        push!(t5_rows, (H=H, E=1/H^2, om=best.omega, rel_os=rel_os, a=a_film, rel_sp=rel_sp, eta_ratio=best.eta_ratio))
    end
    sort!(t5_rows, by=r -> r.H)
    open(joinpath(OUT_DIR, "vonkarman_limit_convergence.csv"), "w") do io
        println(io, "H,E,omega_r,omega_i,omega_vk_os_r,omega_vk_os_i,rel_diff_os,alpha_film_r,alpha_film_i,alpha_vk_prim_r,alpha_vk_prim_i,rel_diff_spatial_prim,eta_ratio")
        for r in t5_rows
            @printf("  H=%5.1f (E=%7.4f): omega=%.6f%+.6fi (diff_OS=%.2e) | alpha=%.8f%+.8fi (diff_prim=%.2e)\n",
                    r.H, r.E, real(r.om), imag(r.om), r.rel_os,
                    real(r.a), imag(r.a), r.rel_sp)
            println(io, join([r.H, r.E, real(r.om), imag(r.om),
                              real(om_vk_ref), imag(om_vk_ref), r.rel_os,
                              real(r.a), imag(r.a),
                              real(alpha_vk_sp), imag(alpha_vk_sp), r.rel_sp,
                              r.eta_ratio], ","))
            if r.H == 30.0
                record!("T5_vk_convergence", "H30_rel_diff_spatial_prim", r.rel_sp, 0.0, 1e-4, r.rel_sp < 1e-4)
                record!("T5_vk_convergence", "H30_rel_diff_temporal_prim", r.rel_os, 0.0, 1e-4, r.rel_os < 1e-4)
            end
        end
    end
end

# Write summary CSV
open(joinpath(OUT_DIR, "dual_limit_validation.csv"), "w") do io
    println(io, "test,metric,value,target,tol,status")
    for r in rows
        println(io, join([r.test, r.metric, r.value, r.target, r.tol, r.status], ","))
    end
end

println("\nOverall Dual-Limit Validation: ", all_passed ? "ALL PASSED" : "SOME FAILED")
all_passed || exit(1)
