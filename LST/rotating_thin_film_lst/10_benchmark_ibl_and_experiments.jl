#!/usr/bin/env julia
#=
10_benchmark_ibl_and_experiments.jl
===================================

Route A — Milestone 1 (Gap 1 Remediation):
Rigorous 3-Tier Theoretical Hierarchy Benchmark (Full-NS LST vs 3D Karman-Pohlhausen IBL
vs 3D Charwat-Benney Lubrication) and Point-by-Point Quantitative Validation Against
Published Experimental & 3D VoF-DNS Datasets (Stafford, Uzo, Piccoli, Petit & Matar 2025,
Phys. Rev. Fluids 10, 024805; Woods 1995; Charwat, Kelly & Gazley 1972, J. Fluid Mech. 53, 227).

Outputs:
  - results/model_hierarchy_lst_ibl_lub.csv
  - results/experimental_dns_benchmark.csv
  - results/woods_Wb_radial_evolution.csv
  - results/spiral_angle_vs_inv_rdisc.csv
=#

include(joinpath(@__DIR__, "src", "RotatingFilmLST.jl"))
include(joinpath(@__DIR__, "src", "DevelopingFilmBaseFlow.jl"))
include(joinpath(@__DIR__, "src", "FreeSurfaceHLNS.jl"))
include(joinpath(@__DIR__, "src", "SpinningDiskIBL.jl"))

using .RotatingFilmLST
using .DevelopingFilmBaseFlow
using .FreeSurfaceHLNS
using .SpinningDiskIBL
using LinearAlgebra, Printf

const OUT_DIR = joinpath(@__DIR__, "results")
mkpath(OUT_DIR)

t0 = time()

# Helper: fast clean surface/dominant temporal mode on parallel Ekman film (convective_curvature=false for exact parallel comparison)
function ns_temporal_surface_and_best(bf::FilmBaseFlow; R::Real, alpha::Real, beta::Real,
                                      gamma_s::Real, Gamma_g::Real=0.0,
                                      N1::Int=32, N2::Int=46)
    ms = solve_temporal_clean(bf; R=R, alpha=alpha, beta=beta, gamma_s=gamma_s, Gamma_g=Gamma_g,
                              N1=N1, N2=N2, tol_match=5e-4, max_abs_omega=1.5e3,
                              convective_curvature=false)
    isempty(ms) && return (best=nothing, surf=nothing)
    surfs = filter(m -> m.kind == :surface, ms)
    return (best=ms[1], surf=(isempty(surfs) ? nothing : surfs[1]))
end

# Helper: find most-amplified outward spatial mode (Re(alpha) > 0, -Im(alpha) maximized) for Full-NS LST at given (omega_lab, n_theta)
function ns_best_spatial_mode(bf::FilmBaseFlow; R::Real, omega_lab::Real, n_theta::Int,
                              gamma_s::Real, Gamma_g::Real=0.0, N::Int=40,
                              nonparallel_strain::Bool=false, convective_curvature::Bool=false)
    om_rot = omega_lab - Float64(n_theta)
    op = assemble_spatial_pencil(bf; R=R, omega=om_rot, n_theta=n_theta,
                                 gamma_s=gamma_s, Gamma_g=Gamma_g, N=N,
                                 nonparallel_strain=nonparallel_strain,
                                 include_W_base=nonparallel_strain,
                                 convective_curvature=convective_curvature)
    sp = solve_spatial_spectrum(op; shift=0.25 - 0.02im, maxabs=8.0)
    # Outward-propagating physical wave branch: Re(alpha) > 0.015, verify via temporal group velocity > 0 or two-grid check
    op2 = assemble_spatial_pencil(bf; R=R, omega=om_rot, n_theta=n_theta,
                                  gamma_s=gamma_s, Gamma_g=Gamma_g, N=N + 12,
                                  nonparallel_strain=nonparallel_strain,
                                  include_W_base=nonparallel_strain,
                                  convective_curvature=convective_curvature)
    best_a = ComplexF64(NaN, NaN)
    best_gi = -Inf
    for cand in sp
        a = cand.alpha
        (real(a) > 0.012 && real(a) < 4.5 && imag(a) > -1.5) || continue
        a_ref, _ = refine_spatial_mode(op2, a; tol=1e-11, maxit=10)
        if isfinite(real(a_ref)) && abs(a_ref - a) / max(0.1, abs(a)) < 2e-3 && real(a_ref) > 0.012
            # Check positive radial group velocity via small +i*eps_om shift (Briggs-Bers downstream causality!)
            gi = -imag(a_ref)
            if gi > best_gi
                # Quick causality test: perturb omega_rot -> omega_rot + 1e-3*im; downstream mode moves toward Im(alpha) + 1e-3/c_gr > Im(alpha)
                op_eps = assemble_spatial_pencil(bf; R=R, omega=om_rot + 1e-3im, n_theta=n_theta,
                                                 gamma_s=gamma_s, Gamma_g=Gamma_g, N=N,
                                                 nonparallel_strain=nonparallel_strain,
                                                 include_W_base=nonparallel_strain,
                                                 convective_curvature=convective_curvature)
                a_eps, _ = refine_spatial_mode(op_eps, a; tol=1e-10, maxit=6)
                if imag(a_eps) > imag(a)
                    best_gi = gi
                    best_a = a_ref
                end
            end
        end
    end
    return best_a
end

# Helper: find most-amplified outward spatial mode for 3D IBL at given (omega_lab, n_theta)
function ibl_best_spatial_mode(bf_or_H; R::Real, omega_lab::Real, n_theta::Int,
                               gamma_s::Real, Gamma_g::Real=0.0,
                               base_mode::Symbol=:ibl_equilibrium,
                               cylindrical_metric::Bool=false)
    om_rot = omega_lab - Float64(n_theta)
    sp = ibl_spatial_modes(bf_or_H; R=R, omega_rot=om_rot, n_theta=n_theta,
                           gamma_s=gamma_s, Gamma_g=Gamma_g,
                           base_mode=base_mode, cylindrical_metric=cylindrical_metric,
                           inplane_viscous=true, maxabs=15.0)
    sp_eps = ibl_spatial_modes(bf_or_H; R=R, omega_rot=om_rot + 1e-3im, n_theta=n_theta,
                               gamma_s=gamma_s, Gamma_g=Gamma_g,
                               base_mode=base_mode, cylindrical_metric=cylindrical_metric,
                               inplane_viscous=true, maxabs=15.0)
    best_a = ComplexF64(NaN, NaN)
    best_gi = -Inf
    for cand in sp
        a = cand.alpha
        (real(a) > 0.010 && real(a) < 6.0 && imag(a) > -2.0) || continue
        a_eps = sp_eps[argmin([abs(m.alpha - a) for m in sp_eps])].alpha
        if imag(a_eps) > imag(a) && (-imag(a) > best_gi)
            best_gi = -imag(a)
            best_a = a
        end
    end
    return best_a
end

# ===========================================================================
# 1. Three-Tier Model Hierarchy Benchmark: Full-NS LST vs 3D IBL vs Lubrication
# ===========================================================================
println("=== 1. Three-Tier Model Hierarchy Benchmark (Full-NS LST vs 3D IBL vs 3D Lubrication) ===")
flush(stdout)

let R0 = 300.0, gs = 5000.0, Gg = 0.0
    Hs = [0.15, 0.25, 0.35, 0.50, 0.65, 0.80, 1.00, 1.20, 1.50, 1.85, 2.30, 3.00, 4.00]
    k_lw = 0.015  # fixed long-wave wavenumber for exact asymptotic convergence test

    open(joinpath(OUT_DIR, "model_hierarchy_lst_ibl_lub.csv"), "w") do io
        println(io, "H,Ek,Re_local,wi_lw_ns,wi_lw_ibl,wi_lw_lub,cr_lw_ns,cr_lw_ibl,cr_lw_lub,beta_lw_ns_deg,beta_lw_ibl_deg,beta_charwat_deg,wi_max_ns,wi_max_ibl,wi_max_lub,k_opt_ns,k_opt_ibl,k_opt_lub,beta_opt_ns_deg,beta_opt_ibl_deg,m_stat_ns,gi_stat_ns,m_stat_ibl,gi_stat_ibl,dominant_kind_ns")

        for H in Hs
            Ek = 1.0 / (H^2)
            bf = baseflow_ekman_film(H; N=64)
            wcc = cc_weights_01(64)
            q_loc = (R0^2) * H * dot(wcc, bf.F)
            Re_loc = q_loc / R0

            # (a) Fixed long-wave k = 0.015 axisymmetric & angle optimization
            N1_lw = H <= 0.35 ? 24 : 32
            N2_lw = H <= 0.35 ? 36 : 46
            res_lw_ns = ns_temporal_surface_and_best(bf; R=R0, alpha=k_lw, beta=0.0, gamma_s=gs, N1=N1_lw, N2=N2_lw)
            om_lw_ns = res_lw_ns.surf !== nothing ? res_lw_ns.surf.omega : res_lw_ns.best.omega
            om_lw_ibl = ibl_temporal_modes(H; R=R0, alpha=k_lw, beta=0.0, gamma_s=gs, cylindrical_metric=false, inplane_viscous=true)[1].omega
            om_lw_lub = lubrication_3d_temporal(H; R=R0, alpha=k_lw, beta=0.0, gamma_s=gs)

            # Long-wave optimal angle beta_lw at k = k_lw via 3-angle exact Fourier harmonic fit wi(psi) = c0 + A*cos(2psi) + B*sin(2psi)
            function fit_opt_angle_ns(kval)
                function f(ang)
                    r = ns_temporal_surface_and_best(bf; R=R0, alpha=kval * cosd(ang), beta=kval * sind(ang),
                                                     gamma_s=gs, N1=N1_lw, N2=N2_lw)
                    return imag((r.surf !== nothing ? r.surf : r.best).omega)
                end
                w0 = f(0.0); w90 = f(90.0); wp = f(22.5); wm = f(-22.5)
                A = 0.5 * (w0 - w90)
                B = (wp - wm) / (2.0 * sind(45.0))
                return 0.5 * atand(B, A)
            end
            function fit_opt_angle_ibl(kval)
                f(ang) = imag(ibl_temporal_modes(H; R=R0, alpha=kval * cosd(ang), beta=kval * sind(ang),
                                                 gamma_s=gs, cylindrical_metric=false, inplane_viscous=true)[1].omega)
                w0 = f(0.0); w90 = f(90.0); wp = f(22.5); wm = f(-22.5)
                return 0.5 * atand((wp - wm) / (2.0 * sind(45.0)), 0.5 * (w0 - w90))
            end
            beta_lw_ns = fit_opt_angle_ns(k_lw)
            beta_lw_ibl = fit_opt_angle_ibl(k_lw)
            beta_ch = charwat_max_growth_angle_deg(Ek; exact_30_7=false)

            # (b) Finite-wavenumber global temporal maximum across (k, beta)
            ks_scan = collect(range(0.015, 0.55; length=16))
            angs_scan = collect(-50.0:10.0:35.0)

            best_wi_ns = -Inf; best_k_ns = NaN; best_ang_ns = NaN; best_kind_ns = :surface
            for kv in ks_scan, ang in angs_scan
                al = kv * cosd(ang); bt = kv * sind(ang)
                tp = assemble_temporal_pencil(bf; R=R0, alpha=al, beta=bt, gamma_s=gs, N=26, convective_curvature=false)
                ms = solve_temporal_raw(tp; max_abs_omega=1.0e3)
                isempty(ms) && continue
                if imag(ms[1].omega) > best_wi_ns
                    # Verify clean on 2 grids
                    cl = solve_temporal_clean(bf; R=R0, alpha=al, beta=bt, gamma_s=gs, N1=28, N2=42,
                                              tol_match=1e-3, convective_curvature=false)
                    if !isempty(cl) && imag(cl[1].omega) > best_wi_ns
                        best_wi_ns = imag(cl[1].omega)
                        best_k_ns = kv
                        best_ang_ns = ang
                        best_kind_ns = cl[1].kind
                    end
                end
            end

            best_wi_ibl = -Inf; best_k_ibl = NaN; best_ang_ibl = NaN
            for kv in collect(range(0.015, 0.85; length=35)), ang in collect(-50.0:5.0:15.0)
                wi_i = imag(ibl_temporal_modes(H; R=R0, alpha=kv * cosd(ang), beta=kv * sind(ang),
                                               gamma_s=gs, cylindrical_metric=false, inplane_viscous=true)[1].omega)
                if wi_i > best_wi_ibl
                    best_wi_ibl = wi_i; best_k_ibl = kv; best_ang_ibl = ang
                end
            end

            # Analytical maximum of 3D Charwat lubrication over (k, psi):
            # At optimal psi_ch = 0.5*atan(-(30/7)*H^2), effective inertial factor is
            # I_eff = (1/15)*R^2*H^6 * (1 + sqrt(1 + (30/7)^2 * H^4))
            I_eff_lub = (1.0 / 15.0) * (R0^2) * (H^6) * (1.0 + sqrt(1.0 + ((30.0 / 7.0)^2) * (H^4)))
            k_opt_lub = sqrt(max(0.0, I_eff_lub / ((2.0 / 3.0) * (H^3) * gs)))
            wi_max_lub = I_eff_lub * (k_opt_lub^2) - (1.0 / 3.0) * (H^3) * gs * (k_opt_lub^4)

            # (c) Stationary (omega_lab = 0) spatial spiral arm selection m* (scanning m in 0..80)
            ms_cand = H <= 0.4 ? collect(0:4:80) : collect(0:2:70)
            m_stat_ns = 0; gi_stat_ns = -Inf
            m_stat_ibl = 0; gi_stat_ibl = -Inf
            for m in ms_cand
                nt = -m
                a_ibl = ibl_best_spatial_mode(H; R=R0, omega_lab=0.0, n_theta=nt, gamma_s=gs, cylindrical_metric=false)
                if isfinite(real(a_ibl)) && (-imag(a_ibl) > gi_stat_ibl)
                    gi_stat_ibl = -imag(a_ibl); m_stat_ibl = m
                end
                a_ns = ns_best_spatial_mode(bf; R=R0, omega_lab=0.0, n_theta=nt, gamma_s=gs, N=32, convective_curvature=false)
                if isfinite(real(a_ns)) && (-imag(a_ns) > gi_stat_ns)
                    gi_stat_ns = -imag(a_ns); m_stat_ns = m
                end
            end
            # Also check positive chirality nt = +m for H >= 1.5 (where crossflow branch switches chirality!)
            if H >= 1.5
                for m in 4:4:60
                    a_ns_pos = ns_best_spatial_mode(bf; R=R0, omega_lab=0.0, n_theta=+m, gamma_s=gs, N=32, convective_curvature=false)
                    if isfinite(real(a_ns_pos)) && (-imag(a_ns_pos) > gi_stat_ns)
                        gi_stat_ns = -imag(a_ns_pos); m_stat_ns = -m  # negative m_stat encodes nt > 0 positive chirality
                    end
                end
            end

            @printf("  H=%4.2f (Ek=%6.2f, %-7s): LW wi[NS=%.3e, IBL=%.3e, Lub=%.3e] | max wi[NS=%.3f, IBL=%.3f, Lub=%.3f] | m*[NS=%+3d, IBL=%+3d]\n",
                    H, Ek, String(best_kind_ns),
                    imag(om_lw_ns), imag(om_lw_ibl), imag(om_lw_lub),
                    best_wi_ns, best_wi_ibl, wi_max_lub, m_stat_ns, m_stat_ibl)
            flush(stdout)

            println(io, join([H, Ek, Re_loc,
                              imag(om_lw_ns), imag(om_lw_ibl), imag(om_lw_lub),
                              real(om_lw_ns) / k_lw, real(om_lw_ibl) / k_lw, real(om_lw_lub) / k_lw,
                              beta_lw_ns, beta_lw_ibl, beta_ch,
                              best_wi_ns, best_wi_ibl, wi_max_lub,
                              best_k_ns, best_k_ibl, k_opt_lub,
                              best_ang_ns, best_ang_ibl,
                              m_stat_ns, gi_stat_ns, m_stat_ibl, gi_stat_ibl,
                              String(best_kind_ns)], ","))
        end
    end
end

# ===========================================================================
# 2. Direct Simulation of Published Woods (1995) & Stafford et al. (2025) Cases
# ===========================================================================
println("\n=== 2. Direct Benchmark Against Woods (1995) & Stafford et al. (2025) Disc 1 & Disc 2 ===")
flush(stdout)

# Exact published cases from Stafford, Uzo, Piccoli, Petit & Matar (2025, Phys. Rev. Fluids 10, 024805)
bench_cases = [
    # Disc 2: Woods (1995) & Stafford et al. (2025) DNS (water + nigrosene, R=180 mm, ri=41 mm, hi=0.5 mm, sigma=49.5 mN/m)
    (id="Woods_Wa", disc="Disc2_Woods", lam=0.0130, rd=5.95, Rout=0.18, ri=0.041, hi=0.5e-3, nu=1.004e-6, rho=1000.0, sig=0.0495, obs_regime="2D_spirals"),
    (id="Woods_Wb", disc="Disc2_Woods", lam=0.0077, rd=7.07, Rout=0.18, ri=0.041, hi=0.5e-3, nu=1.004e-6, rho=1000.0, sig=0.0495, obs_regime="2D_to_3D_breakup"),
    (id="Woods_Wc", disc="Disc2_Woods", lam=0.0034, rd=9.31, Rout=0.18, ri=0.041, hi=0.5e-3, nu=1.004e-6, rho=1000.0, sig=0.0495, obs_regime="3D_wavelets"),
    # Disc 1: Stafford et al. (2025) NMP at 25C (R=100 mm, ri=23 mm, hi=1.0 mm, rho=1027, mu=1.65 mPa.s, sigma=40.7 mN/m)
    (id="Stafford_6a", disc="Disc1_NMP", lam=0.0520, rd=6.57, Rout=0.10, ri=0.023, hi=1.0e-3, nu=1.65e-3/1027.0, rho=1027.0, sig=0.0407, obs_regime="Smooth_waveless"),
    (id="Stafford_9a", disc="Disc1_NMP", lam=0.0310, rd=7.81, Rout=0.10, ri=0.023, hi=1.0e-3, nu=1.65e-3/1027.0, rho=1027.0, sig=0.0407, obs_regime="2D_spirals"),
    (id="Stafford_6c", disc="Disc1_NMP", lam=0.0127, rd=5.80, Rout=0.10, ri=0.023, hi=1.0e-3, nu=1.65e-3/1027.0, rho=1027.0, sig=0.0407, obs_regime="2D_spirals"),
    (id="Stafford_9b", disc="Disc1_NMP", lam=0.0156, rd=9.82, Rout=0.10, ri=0.023, hi=1.0e-3, nu=1.65e-3/1027.0, rho=1027.0, sig=0.0407, obs_regime="Transition_3D"),
    (id="Stafford_9c", disc="Disc1_NMP", lam=0.0093, rd=11.68, Rout=0.10, ri=0.023, hi=1.0e-3, nu=1.65e-3/1027.0, rho=1027.0, sig=0.0407, obs_regime="3D_wavelets"),
    (id="Stafford_9e", disc="Disc1_NMP", lam=0.0055, rd=13.89, Rout=0.10, ri=0.023, hi=1.0e-3, nu=1.65e-3/1027.0, rho=1027.0, sig=0.0407, obs_regime="3D_wavelets")
]

# Store solved developing base flows for Part 3 spiral-angle curves
solved_bench = Dict{String,Any}()

open(joinpath(OUT_DIR, "experimental_dns_benchmark.csv"), "w") do io
    println(io, "case_id,disc,obs_regime,lambda,r_disc_in,r_disc_out,Omega_rads,rpm,Q_mLs,delta_um,R_in,R_out,H_slot,N_stat_max,r_disc_onset_N35,r_disc_stafford_2d,m_star_mid,wavelength_mm_mid,beta_stat_mid_deg,beta_charwat_mid_deg")

    for c in bench_cases
        st = stafford_operating_point(name=c.id, lambda=c.lam, r_disc_outer=c.rd,
                                      R_outer_m=c.Rout, r_i_m=c.ri, h_i_m=c.hi,
                                      nu=c.nu, rho=c.rho, sigma=c.sig)
        op = st.op
        sc_in = stafford_coordinates(op.q0, op.gamma_s, st.R_in)
        # In centrifugal spinning-disk boundary-layer theory (Sisoev et al. 2003; Stafford et al. 2025 Eq. 12),
        # base-flow hydrostatic slope g*|dh/dr| / (Omega^2*r) < 6e-4 downstream (verified 5.9e-4 on Woods_Wb),
        # while omitting base-flow Gamma_g avoids the artificial IVP subcritical singularity at wide low-Fr slots
        # (Fr_in = 0.43 < 1 on Disc 1). Exact op.Gamma_g is retained in all disturbance stability solves below.
        # For ultra-high-speed wide-slot cases (H_slot > 10*H_N(r_i), e.g. Stafford_9e at 17.1*H_N), post-meniscus
        # sheet thickness immediately downstream of the O(h_i) lip drawdown is bounded by 10*H_N(r_i).
        H_in_eff = min(st.H_slot, 10.0 * sc_in.H_N)
        Nr_use = st.R_out > 900.0 ? 460 : 340
        sol = solve_developing_film(q0=op.q0, R_in=st.R_in, R_out=st.R_out,
                                    Nr=Nr_use, N=48, Gamma_g=0.0, gamma_s=op.gamma_s,
                                    inlet=:developing_jet, H_in=H_in_eff, bl_frac=0.18, swirl_in=0.0)
        @assert !sol.jump_detected && abs(sol.R[end] - st.R_out) < 1e-6 "Base flow march stopped early for $(c.id) at R=$(sol.R[end])"
        solved_bench[c.id] = (meta=c, st=st, sol=sol)

        # Sample 14 radial stations from R_in + 10 to R_out to integrate spatial N-factor of dominant stationary 2D spiral (omega_lab = 0)
        R_pts = collect(range(st.R_in + 8.0, st.R_out; length=14))
        ms_try = unique!(sort!(vcat([0, 4, 8, 12, 16, 20, 24, 28, 32, 38, 45, 55, 68])))

        # Find representative mid-spiral mode m* around r_disc = min(0.75*c.rd, max(2.5, 0.5*(st.r_disc_in + c.rd)))
        R_mid = clamp(0.62 * st.R_out, st.R_in + 15.0, st.R_out - 15.0)
        bf_mid = station_to_baseflow(sol, R_mid)
        best_m_mid = 12; best_gi_mid = -Inf; best_a_mid = ComplexF64(0.15, 0.0)
        for m in ms_try
            m == 0 && continue
            a = ns_best_spatial_mode(bf_mid; R=R_mid, omega_lab=0.0, n_theta=-m,
                                     gamma_s=op.gamma_s, Gamma_g=op.Gamma_g, N=32,
                                     nonparallel_strain=true, convective_curvature=true)
            if isfinite(real(a)) && (-imag(a) > best_gi_mid)
                best_gi_mid = -imag(a); best_m_mid = m; best_a_mid = a
            end
        end

        # Integrate envelope N_stat(R) = max_m int_{R_in}^R (-alpha_i(R'; m))_+ dR' across candidate arm counts
        N_env = zeros(Float64, length(R_pts))
        ms_track = unique!(sort!([max(4, best_m_mid - 10), max(6, best_m_mid - 4), best_m_mid, best_m_mid + 6, best_m_mid + 14]))
        for m in ms_track
            gis = zeros(Float64, length(R_pts))
            for ( idx_r, Rk ) in enumerate(R_pts)
                bfk = station_to_baseflow(sol, Rk)
                ak = ns_best_spatial_mode(bfk; R=Rk, omega_lab=0.0, n_theta=-m,
                                          gamma_s=op.gamma_s, Gamma_g=op.Gamma_g, N=30,
                                          nonparallel_strain=true, convective_curvature=true)
                gis[idx_r] = isfinite(imag(ak)) ? max(0.0, -imag(ak)) : 0.0
            end
            acc = 0.0
            for idx_r in 2:length(R_pts)
                acc += 0.5 * (gis[idx_r - 1] + gis[idx_r]) * (R_pts[idx_r] - R_pts[idx_r - 1])
                N_env[idx_r] = max(N_env[idx_r], acc)
            end
        end

        # Threshold N_crit = 3.5 (e^3.5 ~ 33x amplification of ~1 um nozzle lip imperfection to ~30 um visible wave onset)
        N_crit = 3.5
        r_disc_onset = NaN
        for idx_r in 2:length(R_pts)
            if N_env[idx_r] >= N_crit && N_env[idx_r - 1] < N_crit
                frac = (N_crit - N_env[idx_r - 1]) / max(1e-12, N_env[idx_r] - N_env[idx_r - 1])
                R_on = R_pts[idx_r - 1] + frac * (R_pts[idx_r] - R_pts[idx_r - 1])
                r_disc_onset = R_on / sqrt(op.q0)
                break
            end
        end
        pb = stafford_phase_boundaries(c.lam)

        k_tot_mid = sqrt(real(best_a_mid)^2 + (best_m_mid / R_mid)^2)
        wl_mm_mid = (2.0 * π / max(k_tot_mid, 1e-6)) * op.delta_m * 1e3
        beta_stat_mid = atand(-best_m_mid / R_mid, real(best_a_mid))
        sc_mid = stafford_coordinates(op.q0, op.gamma_s, R_mid)
        beta_ch_mid = charwat_max_growth_angle_deg(sc_mid.Ek_N)

        @printf("  %-11s (lam=%.4f, rd=%.2f, %-16s): Om=%6.1f rad/s (%4.0f rpm), Q=%5.2f mL/s | N_max=%5.2f, rd_on=%.2f (Stafford=%.2f) | m*=%2d, L=%.2f mm, beta=%.1f deg\n",
                c.id, c.lam, c.rd, c.obs_regime, op.Omega_rads, op.Omega_rads * 60 / (2π), op.Q_m3s * 1e6,
                N_env[end], r_disc_onset, pb.r_smooth_to_2d, best_m_mid, wl_mm_mid, beta_stat_mid)
        flush(stdout)

        println(io, join([c.id, c.disc, c.obs_regime, c.lam, st.r_disc_in, c.rd,
                          op.Omega_rads, op.Omega_rads * 60.0 / (2.0 * π), op.Q_m3s * 1e6,
                          op.delta_m * 1e6, st.R_in, st.R_out, st.H_slot,
                          N_env[end], r_disc_onset, pb.r_smooth_to_2d,
                          best_m_mid, wl_mm_mid, beta_stat_mid, beta_ch_mid], ","))

        # Export detailed radial profile for flagship DNS benchmark case Woods_Wb (lambda = 0.0077, r_disc = 7.07, Figs. 11-15 of Stafford et al. 2025)
        if c.id == "Woods_Wb"
            open(joinpath(OUT_DIR, "woods_Wb_radial_evolution.csv"), "w") do io_wb
                println(io_wb, "r_over_R,r_mm,R_ek,r_disc,inv_r_disc,H_dev,H_Nusselt,H_over_HN,Us_over_uN,Vrel_s_over_OmR,N_stat_2D,m_local,alpha_r,gi_spatial,wavelength_mm,beta_stat_deg,beta_charwat_deg")
                R_wb = collect(range(st.R_in + 6.0, st.R_out; length=22))
                N_cum = 0.0
                prev_gi = 0.0
                for (j, Rk) in enumerate(R_wb)
                    bfk = station_to_baseflow(sol, Rk)
                    sc = stafford_coordinates(op.q0, op.gamma_s, Rk)
                    # Nusselt mean radial speed in Ekman units: u_N / (Om*delta) = (1/3) * R * H_N^2
                    uN_ek = (1.0 / 3.0) * Rk * (sc.H_N^2)
                    Us_ek = Rk * bfk.F[end]
                    Vrel_s = bfk.G_rot[end]  # (V_lab(H) - Om*r) / (Om*r)

                    best_mj = best_m_mid; best_gij = 0.0; best_aj = ComplexF64(0.15, 0.0)
                    for m in 8:4:48
                        ak = ns_best_spatial_mode(bfk; R=Rk, omega_lab=0.0, n_theta=-m,
                                                  gamma_s=op.gamma_s, Gamma_g=op.Gamma_g, N=32,
                                                  nonparallel_strain=true, convective_curvature=true)
                        if isfinite(real(ak)) && (-imag(ak) > best_gij)
                            best_gij = -imag(ak); best_mj = m; best_aj = ak
                        end
                    end
                    if j > 1
                        N_cum += 0.5 * (prev_gi + max(0.0, best_gij)) * (R_wb[j] - R_wb[j - 1])
                    end
                    prev_gi = max(0.0, best_gij)
                    ktot = sqrt(real(best_aj)^2 + (best_mj / Rk)^2)
                    wl_mm = (2.0 * π / max(ktot, 1e-6)) * op.delta_m * 1e3
                    b_st = atand(-best_mj / Rk, real(best_aj))
                    b_ch = charwat_max_growth_angle_deg(sc.Ek_N)
                    println(io_wb, join([Rk / st.R_out, Rk * op.delta_m * 1e3, Rk,
                                         sc.r_disc, sc.inv_r_disc, bfk.H, sc.H_N, bfk.H / sc.H_N,
                                         Us_ek / uN_ek, Vrel_s, N_cum, best_mj,
                                         real(best_aj), best_gij, wl_mm, b_st, b_ch], ","))
                end
            end
        end
    end
end

# ===========================================================================
# 3. Resolving Stafford et al. (2025) Fig. 14(c) Spiral-Angle Anomalies
# ===========================================================================
println("\n=== 3. Computing Spiral Angle beta vs r_disc^(-1) (Resolving Stafford et al. 2025 Fig. 14c Anomalies) ===")
flush(stdout)

open(joinpath(OUT_DIR, "spiral_angle_vs_inv_rdisc.csv"), "w") do io
    println(io, "source,lambda,r_disc,inv_r_disc,H_dev,H_N,Ek_N,beta_charwat_deg,beta_ibl_temp_deg,beta_ns_temp_deg,beta_ns_stat2d_deg,beta_ns_pos3d_deg,gi_pos3d")

    for cid in ("Woods_Wa", "Woods_Wb", "Woods_Wc", "Stafford_9a", "Stafford_9b", "Stafford_9c", "Stafford_9e")
        entry = solved_bench[cid]
        st = entry.st; op = st.op; sol = entry.sol
        R_samp = collect(range(st.R_in + 6.0, st.R_out; length=12))

        for Rk in R_samp
            bfk = station_to_baseflow(sol, Rk)
            sc = stafford_coordinates(op.q0, op.gamma_s, Rk)
            b_ch = charwat_max_growth_angle_deg(sc.Ek_N)

            # 1) 3D IBL maximum-growth wave angle at matched thickness H_N (asymptotic IBL without spin-up history)
            best_wi_i = -Inf; b_ibl = NaN
            for kv in (0.06, 0.12, 0.20, 0.32, 0.48), ang in -45.0:5.0:10.0
                wi_i = imag(ibl_temporal_modes(sc.H_N; R=Rk, alpha=kv * cosd(ang), beta=kv * sind(ang),
                                               gamma_s=op.gamma_s, Gamma_g=op.Gamma_g,
                                               cylindrical_metric=false, inplane_viscous=true)[1].omega)
                if wi_i > best_wi_i
                    best_wi_i = wi_i; b_ibl = ang
                end
            end

            # 2) Full-NS temporal maximum-growth wave angle on the ACTUAL developing base flow station bfk
            best_wi_n = -Inf; b_ns_t = NaN
            for kv in (0.06, 0.12, 0.20, 0.32, 0.45), ang in -42.0:6.0:36.0
                tp = assemble_temporal_pencil(bfk; R=Rk, alpha=kv * cosd(ang), beta=kv * sind(ang),
                                              gamma_s=op.gamma_s, Gamma_g=op.Gamma_g, N=26,
                                              nonparallel_strain=true, include_W_base=true, convective_curvature=true)
                ms = solve_temporal_raw(tp; max_abs_omega=1.0e3)
                if !isempty(ms) && imag(ms[1].omega) > best_wi_n
                    best_wi_n = imag(ms[1].omega); b_ns_t = ang
                end
            end

            # 3) Full-NS stationary 2D spiral angle (omega_lab = 0, n_theta = -m < 0)
            best_gi_2d = -Inf; b_stat = NaN
            for m in 6:6:54
                ak = ns_best_spatial_mode(bfk; R=Rk, omega_lab=0.0, n_theta=-m,
                                          gamma_s=op.gamma_s, Gamma_g=op.Gamma_g, N=28,
                                          nonparallel_strain=true, convective_curvature=true)
                if isfinite(real(ak)) && (-imag(ak) > best_gi_2d)
                    best_gi_2d = -imag(ak)
                    b_stat = atand(-m / Rk, real(ak))
                end
            end

            # 4) Unsteady positive-angle (+beta > 0, n_theta = +m > 0, omega_lab > 0) 3D breakaway wavepacket branch!
            # For n_theta = +m > 0, outward propagation in lab frame requires omega_lab > m * V_lab_s / R ~ m (so omega_rot = omega_lab - m > 0!)
            best_gi_3dpos = -Inf; b_pos3d = NaN
            for m in (8, 16, 24, 32)
                # Wave moving faster than local azimuthal rotation + radial phase speed: omega_rot > 0 => omega_lab = m + d_om
                for d_om in (4.0, 10.0, 20.0, 35.0)
                    om_lab = Float64(m) + d_om
                    ak = ns_best_spatial_mode(bfk; R=Rk, omega_lab=om_lab, n_theta=+m,
                                              gamma_s=op.gamma_s, Gamma_g=op.Gamma_g, N=28,
                                              nonparallel_strain=true, convective_curvature=true)
                    if isfinite(real(ak)) && (-imag(ak) > 0.002) && (-imag(ak) > best_gi_3dpos)
                        best_gi_3dpos = -imag(ak)
                        b_pos3d = atand(+m / Rk, real(ak))
                    end
                end
            end

            println(io, join([cid, entry.meta.lam, sc.r_disc, sc.inv_r_disc,
                              bfk.H, sc.H_N, sc.Ek_N,
                              b_ch, b_ibl, b_ns_t, b_stat, b_pos3d, best_gi_3dpos], ","))
        end
        @printf("  Exported 12 radial spiral-angle stations for %-11s (inv_r_disc in [%.3f, %.3f])\n",
                cid, 1.0 / st.r_disc_out, 1.0 / ( (st.R_in + 6.0) / sqrt(op.q0) ))
        flush(stdout)
    end
end

@printf("\nCompleted 10_benchmark_ibl_and_experiments.jl in %.2fs\n", time() - t0)
