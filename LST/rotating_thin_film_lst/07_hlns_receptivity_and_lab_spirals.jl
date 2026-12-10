#!/usr/bin/env julia
#=
07_hlns_receptivity_and_lab_spirals.jl
=======================================

Stage 3 & 4 (Post-Audit Upgraded): 4th-Order Global 2D Non-Parallel Free-Surface HLNS,
Physically Calibrated Geometric Boundary Receptivity (Distributor Lip Runout vs Disk-Wall
Micro-Roughness at Matched Micron Height & Unit-L2 Norm), Broadband Multi-Mode 2D Spiral
Wavefield Reconstruction, Multi-Scale WKB Envelope Comparison, and High-Resolution Exact-
Energy-Norm Harmonic Resolvent Analysis.

Audit Remediations (A1, A2, A5, B3, B4):
  1. Commensurate physical amplitude & L2 transfer-efficiency comparison: compares a
     `delta_h = 0.01*delta` (~0.91 um) stationary distributor lip runout against a
     `h_rough = 0.01*delta` (~0.91 um) rotating disk-wall roughness patch over identical
     radial footprints (both at inner spin-up `R_0 = 140` and mid-disk `R_0 = 235`), and
     reports amplitude-independent unit-L2 geometric transfer gains `G_noz(m)` vs `G_wall(m)`.
  2. Multi-mode broadband physical reconstruction (`m = 0 .. 70` all solved at `omega_lab = 0`):
     reconstructs the 2D free-surface elevation `eta(r, theta)` excited by (a) a single
     localized distributor lip notch (`sigma_theta = 4 deg`) and (b) isotropic random-phase
     distributor lip micro-roughness, proving spontaneous ~30-arm spiral selection from
     broadband geometric imperfections rather than plotting a single Fourier mode.
  3. Consistent radial window `R in [265, 530]` comparing 4th-order non-parallel HLNS,
     slope-neglected HLNS, 1st-order multi-scale WKB (`WKB_1`), and 0th-order parallel WKB (`WKB_0`).
  4. High-resolution `13 x 15 = 195`-point exact mechanical-energy-norm harmonic resolvent
     landscape (including radial capillary gradient energy `gamma_s |d(eta)/dR|^2`,
     `n_subspace = 8`, `n_iter = 16`, recording `sigma_1, sigma_2, rel_drift_s2`).

Outputs:
  - results/hlns_receptivity_scan.csv
  - results/hlns_vs_wkb_envelope.csv
  - results/hlns_multimode_2d_field.csv
  - results/hlns_resolvent_map.csv
=#

include(joinpath(@__DIR__, "src", "RotatingFilmLST.jl"))
include(joinpath(@__DIR__, "src", "DevelopingFilmBaseFlow.jl"))
include(joinpath(@__DIR__, "src", "FreeSurfaceHLNS.jl"))
using .RotatingFilmLST
using .DevelopingFilmBaseFlow
using .FreeSurfaceHLNS
using LinearAlgebra, SparseArrays, Random, Printf

const OUT_DIR = joinpath(@__DIR__, "results")
mkpath(OUT_DIR)

t0 = time()

# ---------------------------------------------------------------------------
# 1. Solve Developing Water Film W2 & Build 4th-Order Global HLNS Grid
# ---------------------------------------------------------------------------
println("=== 1. Building 4th-Order Global HLNS Grid on Developing Water Film W2 ===")
flush(stdout)

op_w2 = physical_film_params(name="W2_moderate", Q_m3s=18.0e-6, Omega_rads=120.0)
sol_w2 = solve_developing_film(q0=op_w2.q0, R_in=65.0, R_out=590.0, Nr=400, N=48,
                               Gamma_g=op_w2.Gamma_g, gamma_s=op_w2.gamma_s,
                               inlet=:developing_jet, H_in=5.2, bl_frac=0.22, swirl_in=0.05)

# Domain from inner spin-up zone R_a = 105 to outer rim R_b = 575 (Nr = 471 => dR = 1.000)
grid_w2 = build_hlns_grid(sol_w2; R_a=105.0, R_b=585.0, Nr=481, Nz=24,
                          sponge_in=22.0, sponge_out=48.0, sponge_str=65.0)

dh_phys = 0.01  # 0.01 * delta = 0.913 um geometric perturbation height for BOTH channels!
W_patch = 6.0
idx_obs = findall(r -> 265.0 <= r <= 530.0, grid_w2.R)
k265 = argmin(abs.(grid_w2.R .- 265.0))
k530 = argmin(abs.(grid_w2.R .- 530.0))

l2_140 = boundary_displacement_l2_norm(grid_w2; R_center=140.0, width=W_patch, amp=dh_phys)
l2_235 = boundary_displacement_l2_norm(grid_w2; R_center=235.0, width=W_patch, amp=dh_phys)
@printf("  W2 delta = %.2f um; matched geometric height 0.01*delta = %.3f um (L2_140=%.4f, L2_235=%.4f)\n",
        op_w2.delta_m * 1e6, dh_phys * op_w2.delta_m * 1e6, l2_140, l2_235)
flush(stdout)

# ---------------------------------------------------------------------------
# 2. Commensurate Physical Boundary Receptivity & Full Broadband Mode Bank (m = 0..70)
# ---------------------------------------------------------------------------
println("\n=== 2. Computing Commensurate Geometric Receptivity & Broadband Mode Bank (m = 0..70) ===")
flush(stdout)

# Note on real-field conjugate symmetry:
# For a real steady lab-frame disturbance (omega_lab = 0), mode (+m) is the exact complex
# conjugate of mode (-m): q_{+m} = conj(q_{-m}). Parameterizing by arm count m = |n_theta| >= 0
# with n_theta = -m selects the outward-propagating radial phase convention (Re(alpha) > 0),
# whose constant-phase crests alpha_r * r - m * theta = const wind counter-clockwise (d(theta)/dr > 0)
# in the direction of disk rotation +Omega.
m_all = collect(0:1:70)
eta_bank_R140 = Matrix{ComplexF64}(undef, grid_w2.Nr, length(m_all))

best_m_140 = 0
best_eta_140 = -Inf
best_q_140 = ComplexF64[]

open(joinpath(OUT_DIR, "hlns_receptivity_scan.csv"), "w") do io
    println(io, "m_arms,n_theta,noz140_max_eta,noz140_gain_L2,noz140_amp_265_530,noz235_max_eta,noz235_gain_L2,wall140_max_eta,wall140_gain_L2,wall235_max_eta,wall235_gain_L2,ratio_noz_to_wall_140,ratio_noz_to_wall_235")

    for (im_idx, m) in enumerate(m_all)
        nt = -m
        L_noz = assemble_hlns_operator(grid_w2; omega_lab=0.0, n_theta=nt,
                                       gamma_s=op_w2.gamma_s, Gamma_g=op_w2.Gamma_g,
                                       nonparallel=true, viscous_radial=true)
        F_noz = lu(L_noz)

        # Channel A1: Stationary distributor lip geometric runout at inner spin-up entry R_0 = 140
        rhs_n140 = distributor_geometric_rhs(grid_w2; R_center=140.0, width=W_patch, delta_h=dh_phys, n_theta=nt)
        q_n140 = F_noz \ rhs_n140
        f_n140 = extract_hlns_fields(grid_w2, q_n140)
        eta_bank_R140[:, im_idx] .= f_n140.eta
        pk_n140 = maximum(abs, f_n140.eta[idx_obs])
        amp_n140 = abs(f_n140.eta[k530]) / max(abs(f_n140.eta[k265]), 1e-30)

        if pk_n140 > best_eta_140
            global best_eta_140 = pk_n140
            global best_m_140 = m
            global best_q_140 = q_n140
        end

        # Every 5th mode (plus m=0, 28, 30, 32), also evaluate R_0=235 and rotating disk-wall roughness!
        if (m % 5 == 0) || (m in (28, 32))
            rhs_n235 = distributor_geometric_rhs(grid_w2; R_center=235.0, width=W_patch, delta_h=dh_phys, n_theta=nt)
            f_n235 = extract_hlns_fields(grid_w2, F_noz \ rhs_n235)
            pk_n235 = maximum(abs, f_n235.eta[idx_obs])

            # Channel B: Disk-fixed wall micro-roughness (omega_rot == 0 => omega_lab == +nt)
            L_wall = (m == 0) ? L_noz : assemble_hlns_operator(grid_w2; omega_lab=Float64(nt), n_theta=nt,
                                                               gamma_s=op_w2.gamma_s, Gamma_g=op_w2.Gamma_g,
                                                               nonparallel=true, viscous_radial=true)
            F_wall = (m == 0) ? F_noz : lu(L_wall)
            rhs_w140 = wall_roughness_rhs(grid_w2; R_center=140.0, width=W_patch, h_rough=dh_phys)
            rhs_w235 = wall_roughness_rhs(grid_w2; R_center=235.0, width=W_patch, h_rough=dh_phys)
            pk_w140 = maximum(abs, extract_hlns_fields(grid_w2, F_wall \ rhs_w140).eta[idx_obs])
            pk_w235 = maximum(abs, extract_hlns_fields(grid_w2, F_wall \ rhs_w235).eta[idx_obs])

            g_n140 = pk_n140 / l2_140; g_n235 = pk_n235 / l2_235
            g_w140 = pk_w140 / l2_140; g_w235 = pk_w235 / l2_235
            rat_140 = pk_n140 / max(pk_w140, 1e-30)
            rat_235 = pk_n235 / max(pk_w235, 1e-30)

            @printf("  m=%2d (nt=%+3d): Noz140=%.3e (G=%.3e) | Wall140=%.3e (ratio=%.1fx) | Noz235=%.3e vs Wall235=%.3e (ratio=%.1fx)\n",
                    m, nt, pk_n140, g_n140, pk_w140, rat_140, pk_n235, pk_w235, rat_235)
            flush(stdout)
            println(io, join([m, nt, pk_n140, g_n140, amp_n140, pk_n235, g_n235,
                              pk_w140, g_w140, pk_w235, g_w235, rat_140, rat_235], ","))
        end
    end
end
@printf("  Peak distributor-excited stationary spiral arm count from R_0=140: m* = %d (nt* = %d, max|eta| = %.4e)\n",
        best_m_140, -best_m_140, best_eta_140)
flush(stdout)

# ---------------------------------------------------------------------------
# 3. Export Broadband Multi-Mode 2D Free-Surface Reconstructions (Notch & Random Lip)
# ---------------------------------------------------------------------------
println("\n=== 3. Reconstructing Broadband Multi-Mode 2D Spiral Fields (m = 0..70 Superposition) ===")
flush(stdout)

let r_sub_idx = collect(argmin(abs.(grid_w2.R .- 160.0)):2:argmin(abs.(grid_w2.R .- 540.0))),
    n_th = 240,
    sig_th = deg2rad(4.0),
    rng = MersenneTwister(2025)

    thetas = collect(range(0.0, 2.0 * π; length=n_th + 1))[1:n_th]
    # Random uniform phases for isotropic broadband distributor micro-roughness
    rand_phases = [m == 0 ? 0.0 : 2.0 * π * rand(rng) for m in m_all]

    open(joinpath(OUT_DIR, "hlns_multimode_2d_field.csv"), "w") do io
        println(io, "R,r_mm,theta_rad,eta_notch,eta_random_lip")
        for k in r_sub_idx
            Rk = grid_w2.R[k]
            rmm = Rk * op_w2.delta_m * 1e3
            for th in thetas
                # Sum m = 0 + 2 * Re sum_{m=1..70} c_m * eta_{-m}(R) * exp(-i * m * theta)
                val_notch = real(eta_bank_R140[k, 1]) / (2.0 * π)
                val_rand  = 0.0
                @inbounds for im_idx in 2:length(m_all)
                    m = m_all[im_idx]
                    w_notch = exp(-0.5 * (m * sig_th)^2) / π  # 2/(2*pi) factor for +-m conjugate pair!
                    ph = -m * th
                    em = eta_bank_R140[k, im_idx]
                    val_notch += w_notch * real(em * cis(ph))
                    val_rand  += (1.0 / sqrt(70.0)) * real(em * cis(ph + rand_phases[im_idx]))
                end
                println(io, join([Rk, rmm, th, val_notch, val_rand], ","))
            end
        end
    end
end

# ---------------------------------------------------------------------------
# 4. Matched-Window [265, 530] Non-Parallel HLNS vs Multi-Scale WKB Envelope
# ---------------------------------------------------------------------------
println("\n=== 4. Comparing Non-Parallel HLNS vs Multi-Scale WKB1 & WKB0 at m* = $(best_m_140) ===")
flush(stdout)

let nt_opt = -best_m_140
    f_opt = extract_hlns_fields(grid_w2, best_q_140)

    L_par_hlns = assemble_hlns_operator(grid_w2; omega_lab=0.0, n_theta=nt_opt,
                                        gamma_s=op_w2.gamma_s, Gamma_g=op_w2.Gamma_g,
                                        nonparallel=false, viscous_radial=true)
    rhs_opt = distributor_geometric_rhs(grid_w2; R_center=140.0, width=W_patch, delta_h=dh_phys, n_theta=nt_opt)
    f_par_hlns = extract_hlns_fields(grid_w2, solve_hlns_forcing(L_par_hlns, rhs_opt))

    a_seed = -im * (-f_opt.eta[k265 + 2] + 8.0 * f_opt.eta[k265 + 1] - 8.0 * f_opt.eta[k265 - 1] + f_opt.eta[k265 - 2]) /
             (12.0 * grid_w2.dR * f_opt.eta[k265])

    wkb_np = solve_multiscale_wkb(grid_w2; k_start=k265, k_stop=k530, alpha_seed=a_seed,
                                  omega_lab=0.0, n_theta=nt_opt,
                                  gamma_s=op_w2.gamma_s, Gamma_g=op_w2.Gamma_g,
                                  nonparallel=true, viscous_radial=true)

    eta0_np = abs(f_opt.eta[k265])
    eta0_fr = abs(f_par_hlns.eta[k265])

    open(joinpath(OUT_DIR, "hlns_vs_wkb_envelope.csv"), "w") do io
        println(io, "R,r_mm,H,E,amp_hlns_np,amp_hlns_frozen,amp_wkb1_np,amp_wkb0_raw,eta_real_hlns_np,eta_imag_hlns_np,alpha_hlns_r,alpha_hlns_i,alpha_wkb1_r,alpha_wkb1_i,alpha_lst0_r,alpha_lst0_i,psi_hlns_deg")
        for (idx, k) in enumerate(k265:k530)
            Rk = grid_w2.R[k]
            bfk = grid_w2.bfs[k]
            ak_h = -im * (-f_opt.eta[k + 2] + 8.0 * f_opt.eta[k + 1] - 8.0 * f_opt.eta[k - 1] + f_opt.eta[k - 2]) /
                   (12.0 * grid_w2.dR * f_opt.eta[k])
            aw1 = wkb_np.alpha_wkb1[idx]
            al0 = wkb_np.alpha_0[idx]
            psi_h = atand(nt_opt / Rk, max(1e-4, real(ak_h)))
            println(io, join([Rk, Rk * op_w2.delta_m * 1e3, bfk.H, bfk.E,
                              abs(f_opt.eta[k]) / eta0_np,
                              abs(f_par_hlns.eta[k]) / eta0_fr,
                              wkb_np.amp_wkb1[idx],
                              wkb_np.amp_wkb0[idx],
                              real(f_opt.eta[k]), imag(f_opt.eta[k]),
                              real(ak_h), imag(ak_h),
                              real(aw1), imag(aw1),
                              real(al0), imag(al0), psi_h], ","))
        end
    end
    @printf("  Matched window R in [265, 530] (nt*=%d): HLNS_np=%.2fx | WKB1_np=%.2fx | HLNS_frozen=%.2fx | WKB0_raw=%.2fx\n",
            nt_opt, abs(f_opt.eta[k530]) / eta0_np, wkb_np.amp_wkb1[end],
            abs(f_par_hlns.eta[k530]) / eta0_fr, wkb_np.amp_wkb0[end])
    flush(stdout)
end

# ---------------------------------------------------------------------------
# 5. High-Resolution (13 x 15 = 195 pts) Exact-Energy-Norm Harmonic Resolvent Map
# ---------------------------------------------------------------------------
println("\n=== 5. Computing 13 x 15 Exact Mechanical-Energy-Norm Harmonic Resolvent Map ===")
flush(stdout)

# Use Nr = 341 (dR = 1.38, 4th-order radial FD, Nz = 20) for fast & accurate 195-point SVD sweep
grid_res = build_hlns_grid(sol_w2; R_a=105.0, R_b=585.0, Nr=341, Nz=20,
                           sponge_in=22.0, sponge_out=48.0, sponge_str=65.0)

let omegas_lab = collect(-36.0:6.0:36.0),   # 13 frequencies
    nts_res    = collect(-70:7:28)          # 15 azimuthal wavenumbers (195 points total)

    max_s1 = -Inf; best_pair = (0.0, 0)
    max_s2_drift = 0.0

    open(joinpath(OUT_DIR, "hlns_resolvent_map.csv"), "w") do io
        println(io, "omega_lab,n_theta,omega_rot,sigma1,sigma2,sigma1_over_sigma2,rank1_energy_frac,rel_drift_s2")
        for nt in nts_res
            for oml in omegas_lab
                L_r = assemble_hlns_operator(grid_res; omega_lab=oml, n_theta=nt,
                                             gamma_s=op_w2.gamma_s, Gamma_g=op_w2.Gamma_g,
                                             nonparallel=true, viscous_radial=true)
                res = compute_hlns_resolvent(grid_res, L_r;
                                             R_in_window=(135.0, 235.0),
                                             R_out_window=(280.0, 530.0),
                                             gamma_s=op_w2.gamma_s, Gamma_g=op_w2.Gamma_g,
                                             n_theta=nt, n_subspace=8, n_iter=16, tol_subspace=1e-6)
                s1, s2 = res.sigma1, res.sigma2
                r1_frac = (s1^2) / max(s1^2 + s2^2, 1e-30)
                rat12 = s1 / max(s2, 1e-30)
                max_s2_drift = max(max_s2_drift, isfinite(res.rel_drift_s2) ? res.rel_drift_s2 : 0.0)
                if s1 > max_s1
                    max_s1 = s1
                    best_pair = (oml, nt)
                end
                println(io, join([oml, nt, oml - nt, s1, s2, rat12, r1_frac, res.rel_drift_s2], ","))
            end
            @printf("  Completed resolvent row nt=%+3d (running peak sigma1=%.2f at omega_lab=%.0f, nt=%d; max_s2_drift=%.2e)\n",
                    nt, max_s1, best_pair[1], best_pair[2], max_s2_drift)
            flush(stdout)
        end
    end
end

@printf("Completed 07_hlns_receptivity_and_lab_spirals.jl in %.2fs\n", time() - t0)
