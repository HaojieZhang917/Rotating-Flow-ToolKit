# ==============================================================================
# 02_three_level_forcing_hierarchy.jl
# Phase 2:
#   (1) Three-Level Stator Forcing Hierarchy on 2D Full SA-Boussinesq Operator:
#       - Level 1: Operator Worst-Case Coherent Bound (σ_1)
#       - Level 2: SA-Intensity-Weighted Spatially White Stochastic RMS (H_2)
#       - Level 3: SA Kraichnan-Corcos Convective-Ridge Colored Stochastic RMS
#   (2) Generalization from Single Bump at r_0=304δ to 2D Isotropic Distributed
#       Random Surface Roughness (RMS R_q / δ, correlation length ℓ_h / δ) via
#       Karhunen-Loève (Mercer) Expansion over r ∈ [272, 344]δ!
# ==============================================================================

include(joinpath(@__DIR__, "src", "RotorStatorResolvent.jl"))

"""
Karhunen-Loève (Mercer) eigenmodes of radial Gaussian roughness covariance
`C_r(r_1, r_2) = w_win(r_1) exp(-(r_1 - r_2)^2 / ℓ_h^2) w_win(r_2)` on `R.r`,
normalized so `sum_m h_kl[:, m].^2` reproduces the pointwise roughness variance `1.0`
inside `[r_b, r_c]`!
"""
function build_kl_roughness_modes(R, ell_h::Real; r_a=268.0, r_b=278.0, r_c=336.0, r_d=346.0, tol_share=0.992)
    Nr = R.Nr
    wr = trap_weights(R.r)
    win = [smooth_box(r, r_a, r_b, r_c, r_d) for r in R.r]
    act = findall(>(0.0), win)
    na = length(act)

    # Symmetric quadrature-weighted covariance matrix K_ij = sqrt(wr_i) C(r_i, r_j) sqrt(wr_j)
    Kmat = zeros(Float64, na, na)
    for b in 1:na, a in 1:na
        ia = act[a]; ib = act[b]
        dr = R.r[ia] - R.r[ib]
        Kmat[a, b] = sqrt(wr[ia] * wr[ib]) * win[ia] * win[ib] * exp(-(dr / ell_h)^2)
    end
    eig = eigen(Symmetric(Kmat))
    perm = sortperm(eig.values; rev=true)
    vals = max.(eig.values[perm], 0.0)
    vecs = eig.vectors[:, perm]

    tot_tr = sum(vals)
    cum = 0.0; m_keep = 1
    for m in eachindex(vals)
        cum += vals[m]
        m_keep = m
        cum / tot_tr >= tol_share && break
    end
    m_keep = min(m_keep, 14)

    modes = zeros(Float64, Nr, m_keep)
    for m in 1:m_keep
        lam = vals[m]
        for a in 1:na
            ia = act[a]
            modes[ia, m] = sqrt(lam / wr[ia]) * vecs[a, m]
        end
    end
    return modes, cum / tot_tr, m_keep
end

"""Azimuthal Fourier energy share of 2D isotropic Gaussian surface roughness (RMS = R_q, scale = ℓ_h)."""
function azimuthal_roughness_weight(nh::Integer, ell_h::Real, r_ref::Real=304.0)
    beta = nh / r_ref
    return (ell_h / (2.0 * sqrt(π) * r_ref)) * exp(-0.25 * (beta * ell_h)^2)
end

function run_phase2()
    t0 = time()
    println("======================================================================")
    println("  Phase 2: Three-Level Forcing Hierarchy & Distributed Random R_q")
    println("======================================================================")

    R_grid = rops(230.0, 1.0; outer=440.0)
    sig_sp = sponge_profile(R_grid; inner_width=25.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
    h_unmod = 0.01 .* exp.(-0.5 .* ((R_grid.r .- 304.0) ./ 2.54).^2)

    nf_list = [-14, -13, -12, -11, -10, -9, -8, -7, -6]
    hier_rows = NamedTuple[]
    kl_rows   = NamedTuple[]

    for (re, nz_ord) in ((1000, 72), (2000, 88))
        println("\n  === Re_h = $re (2D SA-Boussinesq, N_z = $nz_ord) ===")
        GC.gc()
        tb_loc = cavity_baseflow_turb(Float64(re), 304.0; N=200, model=:sa)
        Zg = zgrid(tb_loc.base, nz_ord; nut=tb_loc.nut)
        bf = build_2d_cavity_state(Float64(re), Zg, R_grid; model=:sa_boussinesq)

        ell_I, _, _ = build_modal_functional_fast(Zg, R_grid, 16, 8.0; r_eval=390.0, r_ref=348.0, eddy_visc=true)
        A_16, _, _ = assemble_global_boussinesq(Zg, R_grid, bf, 16, 24.0; sigma=sig_sp)
        F_16 = lu(A_16); A_16 = nothing
        q_adj_16 = F_16' \ ell_I

        # --- Direct Smooth Three-Level Gains (stator belt [256, 350]δ) ---
        inp_dir = build_stator_reynolds_input(Zg, R_grid, 16; r_lo0=256.0, r_lo1=268.0, r_hi1=338.0, r_hi0=350.0)
        g_dir = inp_dir.B_in' * q_adj_16
        d_L2_dir  = build_level2_sa_weights(inp_dir, R_grid, bf)
        l3_dir    = build_level3_convective_factor(inp_dir, R_grid, bf, 16, 24.0)

        G_dir_L1 = norm(g_dir)
        G_dir_L2 = sqrt(sum(abs2.(g_dir) .* d_L2_dir))
        G_dir_L3 = sqrt(eval_level3_modal_variance(g_dir, l3_dir, inp_dir.Nmode))

        @printf("    [DIRECT  16->16] L1(worst)=%.3e | L2(white-SA)=%.3e | L3(colored-SA)=%.3e\n",
                G_dir_L1, G_dir_L2, G_dir_L3)
        push!(hier_rows, (Re_h=re, pathway="direct_smooth", nf=16, nh=0,
                          G_L1=G_dir_L1, G_L2=G_dir_L2, G_L3=G_dir_L3,
                          hstar_L1=NaN, hstar_L2=NaN, hstar_L3=NaN,
                          L3_to_L2_boost=NaN))

        # Cache `F_in`, `inp_f`, `d_L2`, `l3_fac` ONLY for key harmonics (-12, -11, -10, -9, -8) one-by-one during KL check
        for nf in nf_list
            GC.gc()
            nh = 16 - nf
            ω_lab = 8.0 + nf
            rough_vel = solve_roughness_wake(Zg, R_grid, bf, nh, h_unmod, sig_sp)
            S_mat = assemble_scattering_matrix(Zg, R_grid, rough_vel, h_unmod, nf, nh)

            inp_f = build_stator_reynolds_input(Zg, R_grid, nf)
            A_in, _, _ = assemble_global_boussinesq(Zg, R_grid, bf, nf, ω_lab; sigma=sig_sp)
            F_in = lu(A_in); A_in = nothing

            g_sc = inp_f.B_in' * (F_in' \ (S_mat' * q_adj_16))
            d_L2_f = build_level2_sa_weights(inp_f, R_grid, bf)
            l3_f   = build_level3_convective_factor(inp_f, R_grid, bf, nf, ω_lab)

            G_sc_L1 = norm(g_sc)
            G_sc_L2 = sqrt(sum(abs2.(g_sc) .* d_L2_f))
            G_sc_L3 = sqrt(eval_level3_modal_variance(g_sc, l3_f, inp_f.Nmode))

            hs_L1 = 0.01 * (G_dir_L1 / G_sc_L1)
            hs_L2 = 0.01 * (G_dir_L2 / G_sc_L2)
            hs_L3 = 0.01 * (G_dir_L3 / G_sc_L3)
            boost = hs_L2 / hs_L3   # Convective-ridge coloring enhancement factor (> 1 means colored favors scattering MORE!)

            push!(hier_rows, (Re_h=re, pathway="rough_scatter", nf=nf, nh=nh,
                              G_L1=G_sc_L1, G_L2=G_sc_L2, G_L3=G_sc_L3,
                              hstar_L1=hs_L1, hstar_L2=hs_L2, hstar_L3=hs_L3,
                              L3_to_L2_boost=boost))
            @printf("    [SCATTER %3d->16] h*_L1=%.3eδ | h*_L2=%.3eδ | h*_L3(colored)=%.3eδ (ridge boost=%.2fx)\n",
                    nf, hs_L1, hs_L2, hs_L3, boost)

            # --- Part 2B: Distributed Random Surface Roughness KL Expectation for key channels (-12, -11, -8) ---
            if nf in (-12, -11, -8)
                # Factor steady roughness operator `A_h` ONCE for this `nh` and reuse across all `(ell_h, m)`!
                A_h_kl, _, _ = assemble_global_boussinesq(Zg, R_grid, bf, nh, Float64(nh); sigma=sig_sp)
                F_h_kl = lu(A_h_kl); A_h_kl = nothing
                Ur_zw = (Zg.Dz * bf.Ur)[1, :]
                Ut_zw = (Zg.Dz * bf.Ut)[1, :]

                for ell_h in (2.0, 3.5, 5.0, 8.0, 12.0)
                    kl_modes, cap_share, m_kl = build_kl_roughness_modes(R_grid, ell_h)
                    w_az = azimuthal_roughness_weight(nh, ell_h, 304.0)

                    var_L2_per_Rq2 = 0.0
                    var_L3_per_Rq2 = 0.0
                    for m in 1:m_kl
                        hm_prof = view(kl_modes, :, m)
                        rhs_hm = hlns_rhs(Zg, R_grid; rotor = r -> begin
                            j = searchsortedfirst(R_grid.r, r)
                            (-Ur_zw[j] * hm_prof[j], -Ut_zw[j] * hm_prof[j], 0.0)
                        end)
                        rw_m = velocity_field(F_h_kl \ rhs_hm, Zg, R_grid)
                        Sm = assemble_scattering_matrix(Zg, R_grid, rw_m, hm_prof, nf, nh)
                        gm = inp_f.B_in' * (F_in' \ (Sm' * q_adj_16))
                        var_L2_per_Rq2 += w_az * sum(abs2.(gm) .* d_L2_f)
                        var_L3_per_Rq2 += w_az * eval_level3_modal_variance(gm, l3_f, inp_f.Nmode)
                    end
                    Rq_star_L2 = G_dir_L2 / sqrt(max(var_L2_per_Rq2, 1e-300))
                    Rq_star_L3 = G_dir_L3 / sqrt(max(var_L3_per_Rq2, 1e-300))
                    push!(kl_rows, (Re_h=re, nf=nf, nh=nh, ell_h=ell_h, m_kl=m_kl, kl_share=cap_share,
                                    rms_scat_L2=sqrt(var_L2_per_Rq2), rms_scat_L3=sqrt(var_L3_per_Rq2),
                                    Rq_star_L2=Rq_star_L2, Rq_star_L3=Rq_star_L3))
                    @printf("      [Random 2D Roughness nf=%3d, ℓ_h=%4.1fδ (%2d KL, %.1f%%)] Rq*_L2=%.3eδ | Rq*_L3=%.3eδ (%.3f μm @ δ=500μm)\n",
                            nf, ell_h, m_kl, 100*cap_share, Rq_star_L2, Rq_star_L3, 500.0 * Rq_star_L3)
                end
                F_h_kl = nothing
            end
            F_in = nothing
        end
        F_16 = nothing
    end

    open(joinpath(RSR_RESULTS_DIR, "p2_three_level_hierarchy.csv"), "w") do io
        csv_row(io, "Re_h,pathway,nf,nh,G_L1,G_L2,G_L3,hstar_L1,hstar_L2,hstar_L3,L3_to_L2_boost")
        for r in hier_rows
            csv_row(io, r.Re_h, r.pathway, r.nf, r.nh, r.G_L1, r.G_L2, r.G_L3,
                    r.hstar_L1, r.hstar_L2, r.hstar_L3, r.L3_to_L2_boost)
        end
    end

    open(joinpath(RSR_RESULTS_DIR, "p2_distributed_random_roughness_Rq.csv"), "w") do io
        csv_row(io, "Re_h,nf,nh,ell_h,m_kl,kl_share,rms_scat_L2,rms_scat_L3,Rq_star_L2,Rq_star_L3")
        for r in kl_rows
            csv_row(io, r.Re_h, r.nf, r.nh, r.ell_h, r.m_kl, r.kl_share,
                    r.rms_scat_L2, r.rms_scat_L3, r.Rq_star_L2, r.Rq_star_L3)
        end
    end

    @printf("\nPhase 2 finished cleanly in %.1f s!\n", time() - t0)
end

run_phase2()
