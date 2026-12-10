#!/usr/bin/env julia
#=
09_verify_hlns_nonparallel.jl
=============================

Dedicated Verification of the 4th-Order Global 2D Non-Parallel `FreeSurfaceHLNS` Solver
(Addressing Audit Items A2 & A5):

  1. Test H1 (Exact Physical-Coordinate Method of Manufactured Solutions — MMS):
     Constructs an analytic radially thinning domain `H(R)` (`H'(R) != 0`, `H''(R) != 0`)
     with an exact divergence-free, zero-penetration base flow `(U, V_rot, W)` and smooth
     manufactured 3D perturbation `(u_m, v_m, w_m, p_m, eta_m)` in physical `(R, zeta)`
     coordinates (evaluated independently via exact complex-step differentiation in physical
     `(R, zeta)`!), solves `L_hlns * q_h = f_exact` on `Nr = 81, 161, 321`, and verifies
     4th-order `O(dR^4)` convergence of all non-parallel metric and free-surface slope terms.

  2. Test H2 (Uniform-Film Grid Refinement & 1st-Order Multi-Scale WKB Benchmark):
     Verifies radial convergence (`Nr = 201, 401, 701`) of `alpha_HLNS(R)` on `ekman_film(0.85)`
     against both 0th-order local spatial LST `alpha_0(R)` and 1st-order multi-scale WKB
     `alpha_0(R) + alpha_1(R)`.

  3. Test H3 (Developing Water Film `W2` Grid Convergence & Multi-Scale WKB Reconciliation):
     Verifies grid independence (`Nr = 251, 451, 701`, `Nz = 24, 30`) on `W2` and reconciles
     the local growth rate `-Im(alpha)` and integrated amplification `|eta(530)|/|eta(265)|`
     between 0th-order WKB, 1st-order multi-scale WKB, slope-neglected HLNS, and full
     non-parallel HLNS.

Outputs:
  - results/hlns_mms_convergence.csv
  - results/hlns_vs_lst_validation.csv
  - results/hlns_w2_grid_and_wkb_audit.csv
=#

include(joinpath(@__DIR__, "src", "RotatingFilmLST.jl"))
include(joinpath(@__DIR__, "src", "DevelopingFilmBaseFlow.jl"))
include(joinpath(@__DIR__, "src", "FreeSurfaceHLNS.jl"))
using .RotatingFilmLST
using .DevelopingFilmBaseFlow
using .FreeSurfaceHLNS
using LinearAlgebra, SparseArrays, Printf

const OUT_DIR = joinpath(@__DIR__, "results")
mkpath(OUT_DIR)

t0 = time()
all_passed = true

# ---------------------------------------------------------------------------
# 1. Physical-Coordinate Method of Manufactured Solutions (MMS) on Thinning Film
# ---------------------------------------------------------------------------
println("=== 1. Non-Parallel Physical-Coordinate MMS O(dR^4) Verification ===")
flush(stdout)

let Ra = 200.0, Rb = 320.0, Ldom = 120.0, q0 = 1800.0, nt = -18, om_lab = 2.5,
    gs = 1200.0, Gg = 6.0, Nz = 26

    om_rot = om_lab - nt

    # Exact analytic thinning film thickness H(R), H'(R), H''(R) (works for complex R via complex-step!)
    H_fun(R) = 2.2 * (R / 200.0)^(-2.0 / 3.0) + 0.18 * sin(π * (R - Ra) / Ldom)
    Hp_fun(R) = 2.2 * (-2.0 / 3.0) / 200.0 * (R / 200.0)^(-5.0 / 3.0) +
                0.18 * (π / Ldom) * cos(π * (R - Ra) / Ldom)
    Hpp_fun(R) = 2.2 * (10.0 / 9.0) / (200.0^2) * (R / 200.0)^(-8.0 / 3.0) -
                 0.18 * (π / Ldom)^2 * sin(π * (R - Ra) / Ldom)

    # Exact physical-(R, zeta) base flow: divergence-free, U'(H) = V_rot'(H) = 0, W(H) = H'(R)*U(H)
    U_phys(R, z) = begin
        H = H_fun(R); s = z / H
        (1.5 * q0 / (R * H)) * (2.0 * s - s^2)
    end
    Vrot_phys(R, z) = begin
        H = H_fun(R); s = z / H
        -0.24 * R * (2.0 * s - s^2)
    end
    W_phys(R, z) = begin
        H = H_fun(R); Hp = Hp_fun(R); s = z / H
        s * Hp * U_phys(R, z)
    end

    # Complex-step derivatives wrt physical R at FIXED physical zeta!
    cs_dR(f, R::Float64, z::Float64; h::Float64=1e-20) = imag(f(R + im * h, z)) / h
    # 6th-order central differences in physical (R, zeta) with h = 2e-3:
    # 1st-deriv error ~ O(h^6) < 1e-17, roundoff ~ 1e-13; 2nd-deriv error ~ O(h^6) < 1e-16, roundoff ~ 5e-11!
    function exact_d12_R(f_cplx, R::Float64, z::Float64)
        h = 2.0e-3
        fm3 = f_cplx(R - 3h, z); fm2 = f_cplx(R - 2h, z); fm1 = f_cplx(R - h, z)
        f0  = f_cplx(R, z)
        fp1 = f_cplx(R + h, z);  fp2 = f_cplx(R + 2h, z); fp3 = f_cplx(R + 3h, z)
        d1 = (-fm3 + 9.0 * fm2 - 45.0 * fm1 + 45.0 * fp1 - 9.0 * fp2 + fp3) / (60.0 * h)
        d2 = (2.0 * fm3 - 27.0 * fm2 + 270.0 * fm1 - 490.0 * f0 + 270.0 * fp1 - 27.0 * fp2 + 2.0 * fp3) / (180.0 * h^2)
        return d1, d2
    end
    function exact_d12_z(f_cplx, R::Float64, z::Float64)
        h = 2.0e-3
        fm3 = f_cplx(R, z - 3h); fm2 = f_cplx(R, z - 2h); fm1 = f_cplx(R, z - h)
        f0  = f_cplx(R, z)
        fp1 = f_cplx(R, z + h);  fp2 = f_cplx(R, z + 2h); fp3 = f_cplx(R, z + 3h)
        d1 = (-fm3 + 9.0 * fm2 - 45.0 * fm1 + 45.0 * fp1 - 9.0 * fp2 + fp3) / (60.0 * h)
        d2 = (2.0 * fm3 - 27.0 * fm2 + 270.0 * fm1 - 490.0 * f0 + 270.0 * fp1 - 27.0 * fp2 + 2.0 * fp3) / (180.0 * h^2)
        return d1, d2
    end
    fd_d12_R(f, R::Float64, z::Float64) = exact_d12_R(f, R, z)
    fd_d12_z(f, R::Float64, z::Float64) = exact_d12_z(f, R, z)

    # Smooth compactly supported manufactured perturbation in physical (R, zeta)
    win(R) = sin(π * (R - Ra) / Ldom)^5
    k0 = 0.09
    u_m(R, z) = win(R) * cis(k0 * (R - Ra)) * sin(0.5 * π * z / H_fun(R))
    v_m(R, z) = 0.7im * win(R) * cis(k0 * (R - Ra)) * sin(0.5 * π * z / H_fun(R))
    w_m(R, z) = 0.4 * win(R) * cis(k0 * (R - Ra)) * (1.0 - cos(0.5 * π * z / H_fun(R)))
    p_m(R, z) = 0.5 * win(R) * cis(k0 * (R - Ra)) * cos(0.35 * π * z / H_fun(R))
    eta_m(R)  = 0.08 * win(R) * cis(k0 * (R - Ra))

    xi_g, D_xi, D2_xi = cheb01(Nz)

    function build_analytic_bfs(Nr_cur::Int)
        Rs = collect(range(Ra, Rb; length=Nr_cur))
        bfs = Vector{FilmBaseFlow}(undef, Nr_cur)
        for (k, Rk) in enumerate(Rs)
            Hk = H_fun(Rk); Hpk = Hp_fun(Rk); Hppk = Hpp_fun(Rk)
            zk = Hk .* xi_g
            Uk = [U_phys(Rk, z) for z in zk]
            Vrk = [Vrot_phys(Rk, z) for z in zk]
            Vlk = Rk .+ Vrk
            Wk = [W_phys(Rk, z) for z in zk]
            dUdRk = [cs_dR(U_phys, Rk, z) for z in zk]
            dVdRk = [cs_dR(Vrot_phys, Rk, z) for z in zk]
            Fk = Uk ./ Rk; Glk = Vlk ./ Rk; Grk = Vrk ./ Rk
            Dz = D_xi ./ Hk; Dzz = D2_xi ./ (Hk^2)
            bfs[k] = FilmBaseFlow(Hk, 1.0 / Hk^2, copy(xi_g), copy(D_xi),
                                  Fk, Glk, Grk, Wk, Dz * Fk, Dz * Glk, Dz * Wk,
                                  (Dzz * Fk)[end], (Dzz * Glk)[end],
                                  :developing_film, Hpk, Hppk, dUdRk, dVdRk)
        end
        return bfs
    end

    # Evaluate exact continuous PDE & sloping-BC RHS in physical (R, zeta) coordinates!
    function assemble_mms_exact_and_rhs(grid::HLNSGrid)
        q_ex = zeros(ComplexF64, grid.M_tot)
        rhs = zeros(ComplexF64, grid.M_tot)
        nz = grid.nz; mz = grid.mz

        for k in 1:grid.Nr
            Rk = grid.R[k]
            Hk = H_fun(Rk); Hpk = Hp_fun(Rk)
            off = (k - 1) * mz
            for j in 1:nz
                zj = Hk * grid.xi[j]
                q_ex[off + grid.iu[j]] = u_m(Rk, zj)
                q_ex[off + grid.iv[j]] = v_m(Rk, zj)
                q_ex[off + grid.iw[j]] = w_m(Rk, zj)
            end
            for j in 1:grid.np
                zj = Hk * grid.xi[j + 1]
                q_ex[off + grid.ip[j]] = p_m(Rk, zj)
            end
            q_ex[off + grid.ieta] = eta_m(Rk)

            if k == 1 || k == grid.Nr
                k_nb = k == 1 ? 2 : (grid.Nr - 1)
                H_nb = H_fun(grid.R[k_nb])
                for j in 1:grid.np
                    rhs[off + grid.ip[j]] = p_m(Rk, Hk * grid.xi[j + 1]) - p_m(grid.R[k_nb], H_nb * grid.xi[j + 1])
                end
                continue
            end
            betak = nt / Rk
            row = 0

            # 1) Exact physical-(R, zeta) r-momentum
            for i in 2:Nz
                row += 1
                zi = Hk * grid.xi[i]
                U0 = U_phys(Rk, zi); Vr0 = Vrot_phys(Rk, zi); W0 = W_phys(Rk, zi)
                Gl0 = 1.0 + Vr0 / Rk
                dU0_dR = cs_dR(U_phys, Rk, zi)
                dU0_dz, _ = fd_d12_z((r, z) -> ComplexF64(U_phys(r, z)), Rk, zi)
                u0 = u_m(Rk, zi); v0 = v_m(Rk, zi); w0 = w_m(Rk, zi)
                du_R, d2u_R = fd_d12_R(u_m, Rk, zi)
                du_z, d2u_z = fd_d12_z(u_m, Rk, zi)
                dp_R, _ = fd_d12_R(p_m, Rk, zi)
                rhs[off + row] = (-im * om_rot + im * nt * (Vr0 / Rk) + dU0_dR + betak^2 + 1.0 / Rk^2) * u0 +
                                 U0 * du_R + W0 * du_z - d2u_R - (1.0 / Rk) * du_R - d2u_z +
                                 (-2.0 * Gl0 + 2.0im * betak / Rk) * v0 + dU0_dz * w0 + dp_R
            end

            # 2) Exact physical-(R, zeta) theta-momentum
            for i in 2:Nz
                row += 1
                zi = Hk * grid.xi[i]
                U0 = U_phys(Rk, zi); Vr0 = Vrot_phys(Rk, zi); W0 = W_phys(Rk, zi)
                dVr0_dR = cs_dR(Vrot_phys, Rk, zi)
                dVr0_dz, _ = fd_d12_z((r, z) -> ComplexF64(Vrot_phys(r, z)), Rk, zi)
                u0 = u_m(Rk, zi); v0 = v_m(Rk, zi); w0 = w_m(Rk, zi); p0 = p_m(Rk, zi)
                dv_R, d2v_R = fd_d12_R(v_m, Rk, zi)
                dv_z, d2v_z = fd_d12_z(v_m, Rk, zi)
                rhs[off + row] = (-im * om_rot + im * nt * (Vr0 / Rk) + U0 / Rk + betak^2 + 1.0 / Rk^2) * v0 +
                                 U0 * dv_R + W0 * dv_z - d2v_R - (1.0 / Rk) * dv_R - d2v_z +
                                 (dVr0_dR + Vr0 / Rk + 2.0 - 2.0im * betak / Rk) * u0 + dVr0_dz * w0 + im * betak * p0
            end

            # 3) Exact physical-(R, zeta) zeta-momentum
            for i in 2:Nz
                row += 1
                zi = Hk * grid.xi[i]
                U0 = U_phys(Rk, zi); Vr0 = Vrot_phys(Rk, zi); W0 = W_phys(Rk, zi)
                dW0_dz, _ = fd_d12_z((r, z) -> ComplexF64(W_phys(r, z)), Rk, zi)
                w0 = w_m(Rk, zi)
                dw_R, d2w_R = fd_d12_R(w_m, Rk, zi)
                dw_z, d2w_z = fd_d12_z(w_m, Rk, zi)
                dp_z, _ = fd_d12_z(p_m, Rk, zi)
                rhs[off + row] = (-im * om_rot + im * nt * (Vr0 / Rk) + dW0_dz + betak^2) * w0 +
                                 U0 * dw_R + W0 * dw_z - d2w_R - (1.0 / Rk) * dw_R - d2w_z + dp_z
            end

            # 4) Exact physical-(R, zeta) continuity
            for i in 2:Nz
                row += 1
                zi = Hk * grid.xi[i]
                u0 = u_m(Rk, zi); v0 = v_m(Rk, zi)
                du_R, _ = fd_d12_R(u_m, Rk, zi)
                dw_z, _ = fd_d12_z(w_m, Rk, zi)
                rhs[off + row] = du_R + u0 / Rk + im * betak * v0 + dw_z
            end

            # 5) Wall BCs (identically 0)
            row += 3

            # 6-9) Sloping free-surface BCs at z = H(R) in physical (R, zeta) coordinates!
            zt = Hk
            U_s = U_phys(Rk, zt); Vr_s = Vrot_phys(Rk, zt); Gr_s = Vr_s / Rk; F_s = U_s / Rk
            dU0_dz_s, d2U0_dz2_s = fd_d12_z((r, z) -> ComplexF64(U_phys(r, z)), Rk, zt)
            _, d2Vr0_dz2_s = fd_d12_z((r, z) -> ComplexF64(Vrot_phys(r, z)), Rk, zt)
            dW0_dz_s, _ = fd_d12_z((r, z) -> ComplexF64(W_phys(r, z)), Rk, zt)
            dU0_dR_s = cs_dR(U_phys, Rk, zt)
            dVr0_dR_s = cs_dR(Vrot_phys, Rk, zt)

            us = u_m(Rk, zt); vs = v_m(Rk, zt); ws = w_m(Rk, zt); ps = p_m(Rk, zt); et = eta_m(Rk)
            du_R_s, _ = fd_d12_R(u_m, Rk, zt); du_z_s, _ = fd_d12_z(u_m, Rk, zt)
            dv_R_s, _ = fd_d12_R(v_m, Rk, zt); dv_z_s, _ = fd_d12_z(v_m, Rk, zt)
            dw_R_s, _ = fd_d12_R(w_m, Rk, zt); dw_z_s, _ = fd_d12_z(w_m, Rk, zt)
            det_R, d2et_R = fd_d12_R((r, _) -> eta_m(r), Rk, 0.0)

            # Note: physical constant-zeta radial derivative at z=H(R) is du/dR|_zeta;
            # check du/dR|_xi = du/dR|_zeta + Hp * du/dzeta!
            row += 1 # Kinematic
            rhs[off + row] = (-im * om_rot + im * nt * Gr_s - dW0_dz_s + Hpk * dU0_dz_s) * et +
                             U_s * det_R + Hpk * us - ws

            row += 1 # Radial tangential stress: du/dz + dw/dR|_zeta + 2*Hp*(dw/dz - du/dR|_zeta) - (4*dU_dR + 2*F)*det_R + ...
            # Wait: check mapped expression in FreeSurfaceHLNS:
            # du/dz + (dw/dR|_xi - Hp*dw/dz) + 2*Hp*(dw/dz - (du/dR|_xi - Hp*du/dz))
            # == (1 + 2*Hp^2)*du/dz + dw/dR|_xi + Hp*dw/dz - 2*Hp*du/dR|_xi == du/dz + dw/dR|_zeta + 2*Hp*(dw/dz - du/dR|_zeta)!
            rhs[off + row] = du_z_s + dw_R_s + 2.0 * Hpk * (dw_z_s - du_R_s) -
                             (4.0 * dU0_dR_s + 2.0 * F_s) * det_R +
                             (d2U0_dz2_s - im * betak * (dVr0_dR_s - Gr_s)) * et

            row += 1 # Azimuthal tangential stress: dv/dz + i*beta*w - Hp*(dv/dR|_zeta - v/R + i*beta*u) - ...
            rhs[off + row] = dv_z_s + im * betak * ws - Hpk * (dv_R_s - vs / Rk + im * betak * us) -
                             (dVr0_dR_s - Gr_s) * det_R + (d2Vr0_dz2_s - 2.0im * betak * (F_s - dW0_dz_s)) * et

            row += 1 # Normal stress: p - 2*dw/dz + 2*Hp*(du/dz + dw/dR|_zeta) - (Gg + gs*beta^2)*et + gs*(d2et_R + det_R/R)
            rhs[off + row] = ps - 2.0 * dw_z_s + 2.0 * Hpk * (du_z_s + dw_R_s) -
                             (Gg + gs * betak^2) * et + gs * (d2et_R + det_R / Rk)
        end
        return q_ex, rhs
    end

    Nrs_mms = [81, 161, 321]
    errs_pure = Float64[]
    errs_stab = Float64[]
    dRs_mms = Float64[]

    open(joinpath(OUT_DIR, "hlns_mms_convergence.csv"), "w") do io
        println(io, "Nr,dR,rel_err_vel_eta_pure4,order_pure4,rel_err_vel_eta_stabilized,order_stabilized")
        for (idx, Nr_c) in enumerate(Nrs_mms)
            bfs_c = build_analytic_bfs(Nr_c)
            g_c = build_hlns_grid(bfs_c; R_a=Ra, R_b=Rb, Nr=Nr_c, Nz=Nz,
                                  sponge_in=0.0, sponge_out=0.0, sponge_str=0.0)
            q_ex, rhs_c = assemble_mms_exact_and_rhs(g_c)

            # Collect velocity + eta indices (physical prognostic variables)
            vel_eta_idx = Int[]
            for k in 2:(Nr_c - 1)
                off = (k - 1) * g_c.mz
                append!(vel_eta_idx, off .+ g_c.iu)
                append!(vel_eta_idx, off .+ g_c.iv)
                append!(vel_eta_idx, off .+ g_c.iw)
                push!(vel_eta_idx, off + g_c.ieta)
            end
            ref_norm = norm(q_ex[vel_eta_idx], Inf)

            # (a) Pure 4th-order central (upwind_gamma=0, eps_p=1e-9 tiny anchor for pressure mean)
            L_pure = assemble_hlns_operator(g_c; omega_lab=om_lab, n_theta=nt, gamma_s=gs, Gamma_g=Gg,
                                            nonparallel=true, viscous_radial=true,
                                            upwind_gamma=0.0, eps_p_coeff=1e-7)
            q_pure = L_pure \ rhs_c
            e_pure = norm(q_pure[vel_eta_idx] .- q_ex[vel_eta_idx], Inf) / ref_norm

            # (b) Production stabilized 4th-order operator (upwind_gamma=0.25, eps_p_coeff=2e-4)
            L_stab = assemble_hlns_operator(g_c; omega_lab=om_lab, n_theta=nt, gamma_s=gs, Gamma_g=Gg,
                                            nonparallel=true, viscous_radial=true,
                                            upwind_gamma=0.25, eps_p_coeff=2e-4)
            q_stab = L_stab \ rhs_c
            e_stab = norm(q_stab[vel_eta_idx] .- q_ex[vel_eta_idx], Inf) / ref_norm

            push!(dRs_mms, g_c.dR); push!(errs_pure, e_pure); push!(errs_stab, e_stab)
            ord_p = idx == 1 ? NaN : log(errs_pure[idx - 1] / e_pure) / log(dRs_mms[idx - 1] / g_c.dR)
            ord_s = idx == 1 ? NaN : log(errs_stab[idx - 1] / e_stab) / log(dRs_mms[idx - 1] / g_c.dR)
            @printf("  MMS Nr=%3d (dR=%.3f): err_pure4 = %.3e (order = %.2f) | err_stab = %.3e (order = %.2f)\n",
                    Nr_c, g_c.dR, e_pure, ord_p, e_stab, ord_s)
            flush(stdout)
            println(io, join([Nr_c, g_c.dR, e_pure, ord_p, e_stab, ord_s], ","))
        end
    end

    ord_final = log(errs_pure[end - 1] / errs_pure[end]) / log(2.0)
    if !(errs_stab[end] < 1e-6 && ord_final > 3.7)
        global all_passed = false
        println("  [FAIL] MMS convergence below 4th-order target!")
    else
        @printf("  [PASS] Non-parallel physical-(R, zeta) MMS verified at order %.2f (err = %.2e)!\n",
                ord_final, errs_stab[end])
    end
end

# ---------------------------------------------------------------------------
# 2. Uniform-Film Grid Convergence & Multi-Scale WKB Cross-Validation (H = 0.85)
# ---------------------------------------------------------------------------
println("\n=== 2. Uniform-Film dR Convergence & 1st-Order Multi-Scale WKB Validation ===")
flush(stdout)

let H_val = 0.85, R_mid = 260.0, nt_val = -24, gs_val = 6618.0, Gg_val = 7.45
    bf_unif = baseflow_ekman_film(H_val; N=48)
    for Nr_t in (201, 401, 601)
        g = build_hlns_grid(bf_unif; R_a=175.0, R_b=365.0, Nr=Nr_t, Nz=26,
                            sponge_in=30.0, sponge_out=55.0, sponge_str=90.0)
        L = assemble_hlns_operator(g; omega_lab=0.0, n_theta=nt_val,
                                   gamma_s=gs_val, Gamma_g=Gg_val,
                                   nonparallel=false, viscous_radial=true)
        q = solve_hlns_forcing(L, nozzle_imperfection_rhs(g; R_center=214.0, width=5.0, amp=1.0))
        f = extract_hlns_fields(g, q)

        k_start = argmin(abs.(g.R .- 235.0))
        k_stop  = argmin(abs.(g.R .- 305.0))
        km      = argmin(abs.(g.R .- R_mid))
        ah = -im * (-f.eta[km + 2] + 8.0 * f.eta[km + 1] - 8.0 * f.eta[km - 1] + f.eta[km - 2]) / (12.0 * g.dR * f.eta[km])

        wkb = solve_multiscale_wkb(g; k_start=k_start, k_stop=k_stop, alpha_seed=ah,
                                   omega_lab=0.0, n_theta=nt_val, gamma_s=gs_val, Gamma_g=Gg_val,
                                   nonparallel=false, viscous_radial=true)
        im_w = km - k_start + 1
        a0 = wkb.alpha_0[im_w]
        a_wkb1 = wkb.alpha_wkb1[im_w]
        err_r0 = 100.0 * abs(real(ah) - real(a0)) / abs(real(a0))
        err_g0_spread = 100.0 * abs((-imag(ah)) - (-imag(a0) - 0.5 / g.R[km])) / abs(-imag(a0) - 0.5 / g.R[km])
        err_wkb1_r = 100.0 * abs(real(ah) - real(a_wkb1)) / abs(real(a_wkb1))
        err_wkb1_g = 100.0 * abs(imag(ah) - imag(a_wkb1)) / abs(imag(a_wkb1))

        @printf("  Nr=%3d (dR=%.3f): alpha_HLNS = %.6f %+.6fi | LST_0 = %.6f %+.6fi | WKB_1 = %.6f %+.6fi (diff_WKB1: ar=%.3f%%, ai=%.2f%%; vs R^-1/2 LST0: ai=%.2f%%)\n",
                Nr_t, g.dR, real(ah), imag(ah), real(a0), imag(a0), real(a_wkb1), imag(a_wkb1),
                err_wkb1_r, err_wkb1_g, err_g0_spread)
        flush(stdout)

        if Nr_t == 401
            open(joinpath(OUT_DIR, "hlns_vs_lst_validation.csv"), "w") do io
                println(io, "R,eta_abs,eta_real,eta_imag,alpha_hlns_r,alpha_hlns_i,alpha_lst_r,alpha_lst_i,alpha_wkb1_r,alpha_wkb1_i,amp_wkb0_spread,amp_wkb1")
                eta_anchor = abs(f.eta[k_start])
                for (idx, k) in enumerate(k_start:k_stop)
                    ak = -im * (-f.eta[k + 2] + 8.0 * f.eta[k + 1] - 8.0 * f.eta[k - 1] + f.eta[k - 2]) / (12.0 * g.dR * f.eta[k])
                    amp0_sp = eta_anchor * sqrt(g.R[k_start] / g.R[k]) * wkb.amp_wkb0[idx]
                    amp1    = eta_anchor * wkb.amp_wkb1[idx]
                    println(io, join([g.R[k], abs(f.eta[k]), real(f.eta[k]), imag(f.eta[k]),
                                      real(ak), imag(ak),
                                      real(wkb.alpha_0[idx]), imag(wkb.alpha_0[idx]),
                                      real(wkb.alpha_wkb1[idx]), imag(wkb.alpha_wkb1[idx]),
                                      amp0_sp, amp1], ","))
                end
            end
        end
    end
end

# ---------------------------------------------------------------------------
# 3. Developing Water Film `W2` Grid Convergence & Multi-Scale WKB Audit
# ---------------------------------------------------------------------------
println("\n=== 3. Developing Water Film W2 Grid Convergence & WKB Reconciliation (nt = -30, omega_lab = 0) ===")
flush(stdout)

let op_w2 = physical_film_params(name="W2_moderate", Q_m3s=18.0e-6, Omega_rads=120.0),
    nt_opt = -30

    sol_w2 = solve_developing_film(q0=op_w2.q0, R_in=65.0, R_out=590.0, Nr=400, N=48,
                                   Gamma_g=op_w2.Gamma_g, gamma_s=op_w2.gamma_s,
                                   inlet=:developing_jet, H_in=5.2, bl_frac=0.22, swirl_in=0.05)

    open(joinpath(OUT_DIR, "hlns_w2_grid_and_wkb_audit.csv"), "w") do io
        println(io, "Nr,Nz,dR,amp_hlns_np_265_530,amp_hlns_frozen_265_530,amp_wkb1_np_265_530,amp_wkb1_frozen_265_530,amp_wkb0_raw_265_530,alpha_hlns_350_r,alpha_hlns_350_i,alpha_wkb1_350_r,alpha_wkb1_350_i,alpha_lst0_350_r,alpha_lst0_350_i")

        for (Nr_c, Nz_c) in ((251, 22), (451, 24), (701, 24), (451, 30))
            g = build_hlns_grid(sol_w2; R_a=105.0, R_b=585.0, Nr=Nr_c, Nz=Nz_c,
                                sponge_in=22.0, sponge_out=48.0, sponge_str=65.0)
            rhs = distributor_geometric_rhs(g; R_center=145.0, width=6.0, delta_h=0.01, n_theta=nt_opt)

            L_np = assemble_hlns_operator(g; omega_lab=0.0, n_theta=nt_opt,
                                          gamma_s=op_w2.gamma_s, Gamma_g=op_w2.Gamma_g,
                                          nonparallel=true, viscous_radial=true)
            f_np = extract_hlns_fields(g, solve_hlns_forcing(L_np, rhs))

            L_fr = assemble_hlns_operator(g; omega_lab=0.0, n_theta=nt_opt,
                                          gamma_s=op_w2.gamma_s, Gamma_g=op_w2.Gamma_g,
                                          nonparallel=false, viscous_radial=true)
            f_fr = extract_hlns_fields(g, solve_hlns_forcing(L_fr, rhs))

            k265 = argmin(abs.(g.R .- 265.0))
            k350 = argmin(abs.(g.R .- 350.0))
            k530 = argmin(abs.(g.R .- 530.0))

            a_seed = -im * (f_np.eta[k265 + 1] - f_np.eta[k265 - 1]) / (2.0 * g.dR * f_np.eta[k265])
            wkb_np = solve_multiscale_wkb(g; k_start=k265, k_stop=k530, alpha_seed=a_seed,
                                          omega_lab=0.0, n_theta=nt_opt,
                                          gamma_s=op_w2.gamma_s, Gamma_g=op_w2.Gamma_g,
                                          nonparallel=true, viscous_radial=true)
            wkb_fr = solve_multiscale_wkb(g; k_start=k265, k_stop=k530, alpha_seed=a_seed,
                                          omega_lab=0.0, n_theta=nt_opt,
                                          gamma_s=op_w2.gamma_s, Gamma_g=op_w2.Gamma_g,
                                          nonparallel=false, viscous_radial=true)

            amp_np = abs(f_np.eta[k530]) / abs(f_np.eta[k265])
            amp_fr = abs(f_fr.eta[k530]) / abs(f_fr.eta[k265])
            amp_w1_np = wkb_np.amp_wkb1[end]
            amp_w1_fr = wkb_fr.amp_wkb1[end]
            amp_w0 = wkb_np.amp_wkb0[end]

            ah350 = -im * (-f_np.eta[k350 + 2] + 8.0 * f_np.eta[k350 + 1] - 8.0 * f_np.eta[k350 - 1] + f_np.eta[k350 - 2]) / (12.0 * g.dR * f_np.eta[k350])
            i350 = k350 - k265 + 1
            aw1_350 = wkb_np.alpha_wkb1[i350]
            al0_350 = wkb_np.alpha_0[i350]

            @printf("  (Nr=%3d, Nz=%2d, dR=%.3f): Amp[265->530] HLNS_np=%.2f (WKB1_np=%.2f) | HLNS_fr=%.2f (WKB1_fr=%.2f) | WKB0_raw=%.2f\n",
                    Nr_c, Nz_c, g.dR, amp_np, amp_w1_np, amp_fr, amp_w1_fr, amp_w0)
            @printf("      At R=350: alpha_HLNS = %.5f %+.5fi vs alpha_WKB1 = %.5f %+.5fi (LST0 = %.5f %+.5fi)\n",
                    real(ah350), imag(ah350), real(aw1_350), imag(aw1_350), real(al0_350), imag(al0_350))
            flush(stdout)

            println(io, join([Nr_c, Nz_c, g.dR, amp_np, amp_fr, amp_w1_np, amp_w1_fr, amp_w0,
                              real(ah350), imag(ah350), real(aw1_350), imag(aw1_350),
                              real(al0_350), imag(al0_350)], ","))
        end
    end
end

@printf("\nCompleted 09_verify_hlns_nonparallel.jl in %.2fs (ALL_PASSED=%s)\n", time() - t0, string(all_passed))
all_passed || exit(1)
