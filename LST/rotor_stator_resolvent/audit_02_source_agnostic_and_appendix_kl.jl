# ==============================================================================
# audit_02_source_agnostic_and_appendix_kl.jl
# Narrowed & Audited Paper-2 Core Production Script (Addressing R1-R6, Y5, Y6):
#   1. Coherent (σ_1) & Spatially Incoherent (G_inc) Equal-Spectrum Parity
#      Heights `h*_iso(n_f)` on strictly symmetric stator window W2=[236,248,360,372]
#      and mass-conserving 2D interpolated SA baseflow (`r ∈ [180, 480]δ`).
#   2. R2 Sensitivity Audit of Illustrative Colored Stator Spectrum across:
#        - Interior boundary-layer convection heights `η/δ_{s,99} ∈ {0.25, 0.50, 0.75}`
#        - Frequency-broadening tail laws `(:lorentzian, :exponential, :gaussian)`
#      mapping their effective short-to-long harmonic ratio `Υ_τ,eff` onto the
#      universal source-agnostic law `h*(n_f; Υ_τ) = h*_iso(n_f) * Υ_τ`.
#   3. Compact Appendix Diagnostic (R6 compliant): 2D isotropic distributed
#      random roughness equal-spectrum pathway-parity RMS `R_{q,parity,iso} / δ`
#      and normalized Type-I receptivity efficiency `K_{Rq}(ℓ_h)` via exact KL expansion.
# ==============================================================================

include(joinpath(@__DIR__, "src", "RotorStatorResolvent.jl"))

function build_kl_roughness_modes_exact(R, ell_h::Real; r_a=268.0, r_b=276.0, r_c=332.0, r_d=340.0,
                                        tol_share=0.985, m_max=24)
    Nr = R.Nr
    wr = trap_weights(R.r)
    win = [smooth_box(r, r_a, r_b, r_c, r_d) for r in R.r]
    act = findall(>(0.0), win)
    na = length(act)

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
    m_keep = 1
    cum = 0.0
    for m in eachindex(vals)
        cum += vals[m]
        m_keep = m
        (cum / tot_tr >= tol_share || m >= m_max) && break
    end
    exact_share = sum(vals[1:m_keep]) / tot_tr

    modes = zeros(Float64, Nr, m_keep)
    for m in 1:m_keep
        lam = vals[m]
        for a in 1:na
            ia = act[a]
            modes[ia, m] = sqrt(lam / wr[ia]) * vecs[a, m]
        end
    end
    return modes, exact_share, m_keep
end

function azimuthal_roughness_weight(nh::Integer, ell_h::Real, r_ref::Real=304.0)
    beta = nh / r_ref
    return (ell_h / (2.0 * sqrt(π) * r_ref)) * exp(-0.25 * (beta * ell_h)^2)
end

function run_audit_02()
    t0 = time()
    println("======================================================================")
    println("  Audited Step 4-5: Source-Agnostic Parity Law, Tail Bounds & KL Parity")
    println("======================================================================")

    R_grid = rops(180.0, 1.0; outer=490.0)
    sig_sp = sponge_profile(R_grid; inner_width=40.0, inner_strength=4.0, outer_width=40.0, outer_strength=4.0)
    # Strictly identical symmetric stator input belt W2 for BOTH direct and scatter (R4)!
    W_lo0, W_lo1, W_hi1, W_hi0 = (236.0, 248.0, 360.0, 372.0)
    h_ref = 0.01
    h_bump = h_ref .* exp.(-0.5 .* ((R_grid.r .- 304.0) ./ 2.54).^2)

    nf_list = [-16, -15, -14, -13, -12, -11, -10, -9, -8, -7, -6, -4]
    gain_rows = NamedTuple[]
    tail_rows = NamedTuple[]
    kl_rows   = NamedTuple[]

    for (re, nz_dir, nz_ord) in ((1000, 72, 72), (2000, 96, 72))
        println("\n  === Re_h = $re (Mass-conserving interpolated SA + frozen Boussinesq, Nz_dir=$nz_dir, Nz_sc=$nz_ord) ===")
        GC.gc()
        lam_g = cavity_baseflow(Float64(re); N=200)
        Zg_d = zgrid(lam_g, nz_dir)
        bf_d = build_2d_cavity_state(Float64(re), Zg_d, R_grid; model=:sa_boussinesq)
        Zg = (nz_ord == nz_dir) ? Zg_d : zgrid(lam_g, nz_ord)
        bf = (nz_ord == nz_dir) ? bf_d : build_2d_cavity_state(Float64(re), Zg, R_grid; model=:sa_boussinesq)
        i304 = argmin(abs.(R_grid.r .- 304.0))
        K304 = bf.K_r[i304]

        @printf("    Continuity rel_div = %.3e | K(304)=%.4f | Uth/r @ (0.25,0.50,0.75)δs99 = (%.4f, %.4f, %.4f)\n",
                bf.cont_check.rel_div, K304,
                bf.Uthc_25[i304]/304.0, bf.Uthc_50[i304]/304.0, bf.Uthc_75[i304]/304.0)

        ell_d, _, _ = build_modal_functional_fast(Zg_d, R_grid, bf_d, 16, 8.0; r_eval=410.0, r_ref=348.0)
        A_16d, _, _ = assemble_global_boussinesq(Zg_d, R_grid, bf_d, 16, 24.0; sigma=sig_sp)
        F_16d = lu(A_16d); A_16d = nothing
        q_adj_16d = F_16d' \ ell_d
        F_16d = nothing

        q_adj_16 = if nz_ord == nz_dir
            q_adj_16d
        else
            ell_I, _, _ = build_modal_functional_fast(Zg, R_grid, bf, 16, 8.0; r_eval=410.0, r_ref=348.0)
            A_16, _, _ = assemble_global_boussinesq(Zg, R_grid, bf, 16, 24.0; sigma=sig_sp)
            F_16 = lu(A_16); A_16 = nothing
            qa = F_16' \ ell_I
            F_16 = nothing
            qa
        end

        # --- Direct Smooth Pathway on W2 (using converged Nz_dir!) ---
        inp_dir = build_stator_reynolds_input(Zg_d, R_grid, 16; r_lo0=W_lo0, r_lo1=W_lo1, r_hi1=W_hi1, r_hi0=W_hi0)
        d_dir   = build_incoherent_sa_weights(inp_dir, R_grid, bf_d)
        g_dir   = inp_dir.B_in' * q_adj_16d
        sig_dir = norm(g_dir)
        inc_dir = sqrt(sum(abs2.(g_dir) .* d_dir))
        _, pdf_dir = unpack_stator_tau(g_dir ./ sig_dir, inp_dir, Zg_d, R_grid)
        rpk_dir = R_grid.r[argmax(pdf_dir)]
        edg_dir = sum(pdf_dir[i] * inp_dir.wr[i] for i in 1:R_grid.Nr if (R_grid.r[i] <= W_lo1 + 4.0 || R_grid.r[i] >= W_hi1 - 4.0)) /
                  max(sum(pdf_dir .* inp_dir.wr), eps())

        @printf("    [DIRECT  16->16] σ1_coh=%.4e | G_inc=%.4e | r*=%.0fδ (edge=%.1f%%)\n",
                sig_dir, inc_dir, rpk_dir, 100*edg_dir)
        push!(gain_rows, (Re_h=re, pathway="direct", nf=16, nh=0,
                          doppler_over_2K=abs(24.0 - 16.0 * K304) / (2.0 * K304),
                          sigma1_coh=sig_dir, G_inc=inc_dir,
                          hstar_iso_coh=NaN, hstar_iso_inc=NaN, coh_to_inc_ratio=NaN,
                          r_peak=rpk_dir, edge_share=edg_dir))

        # Precompute direct colored responses across the 3x3 (conv_loc, tail_shape) matrix
        col_dir_cache = Dict{Tuple{Symbol, Symbol}, NamedTuple}()
        for cloc in (:eta_025, :eta_050, :eta_075), tshape in (:lorentzian, :exponential, :gaussian)
            cf = build_example_colored_factor(inp_dir, R_grid, bf_d, 16, 24.0; conv_loc=cloc, tail_shape=tshape)
            gcol_d = sqrt(eval_colored_modal_variance(g_dir, cf, inp_dir.Nmode))
            col_dir_cache[(cloc, tshape)] = (G_col=gcol_d, tr_pow=cf.trace_power, Uthc_over_r=cf.Uthc/304.0)
        end

        for nf in nf_list
            GC.gc()
            nh = 16 - nf
            ω_lab = 8.0 + nf
            dop_2K = abs(ω_lab - nf * K304) / (2.0 * K304)

            rw = solve_roughness_wake(Zg, R_grid, bf, nh, h_bump, sig_sp)
            S_mat = assemble_scattering_matrix(Zg, R_grid, rw, h_bump, nf, nh)

            inp_f = build_stator_reynolds_input(Zg, R_grid, nf; r_lo0=W_lo0, r_lo1=W_lo1, r_hi1=W_hi1, r_hi0=W_hi0)
            d_f   = build_incoherent_sa_weights(inp_f, R_grid, bf)
            A_in, _, _ = assemble_global_boussinesq(Zg, R_grid, bf, nf, ω_lab; sigma=sig_sp)
            F_in = lu(A_in); A_in = nothing

            g_sc = inp_f.B_in' * (F_in' \ (S_mat' * q_adj_16))
            sig_sc = norm(g_sc)
            inc_sc = sqrt(sum(abs2.(g_sc) .* d_f))
            hs_coh = h_ref * (sig_dir / sig_sc)
            hs_inc = h_ref * (inc_dir / inc_sc)

            _, pdf_sc = unpack_stator_tau(g_sc ./ sig_sc, inp_f, Zg, R_grid)
            rpk_sc = R_grid.r[argmax(pdf_sc)]
            edg_sc = sum(pdf_sc[i] * inp_f.wr[i] for i in 1:R_grid.Nr if (R_grid.r[i] <= W_lo1 + 4.0 || R_grid.r[i] >= W_hi1 - 4.0)) /
                     max(sum(pdf_sc .* inp_f.wr), eps())

            push!(gain_rows, (Re_h=re, pathway="scatter", nf=nf, nh=nh,
                              doppler_over_2K=dop_2K,
                              sigma1_coh=sig_sc, G_inc=inc_sc,
                              hstar_iso_coh=hs_coh, hstar_iso_inc=hs_inc,
                              coh_to_inc_ratio=hs_inc / hs_coh,
                              r_peak=rpk_sc, edge_share=edg_sc))
            @printf("    [SCATTER %3d->16] |σ|/2K=%.2f | h*_iso,coh=%.3eδ | h*_iso,inc=%.3eδ (inc/coh=%.2f) | r*=%.0fδ (edge=%.1f%%)\n",
                    nf, dop_2K, hs_coh, hs_inc, hs_inc / hs_coh, rpk_sc, 100*edg_sc); flush(stdout)

            # --- R2 Sensitivity Matrix for Representative Channels (-12, -11, -9, -8) ---
            if nf in (-12, -11, -9, -8)
                for cloc in (:eta_025, :eta_050, :eta_075), tshape in (:lorentzian, :exponential, :gaussian)
                    cf_s = build_example_colored_factor(inp_f, R_grid, bf, nf, ω_lab; conv_loc=cloc, tail_shape=tshape)
                    gcol_s = sqrt(eval_colored_modal_variance(g_sc, cf_s, inp_f.Nmode))
                    dc = col_dir_cache[(cloc, tshape)]
                    ups_trace = sqrt(dc.tr_pow / max(cf_s.trace_power, 1e-300))
                    hs_col = h_ref * (dc.G_col / max(gcol_s, 1e-300))
                    ups_eff = hs_col / hs_inc
                    push!(tail_rows, (Re_h=re, nf=nf, conv_loc=string(cloc), Uthc_over_r=dc.Uthc_over_r,
                                      tail_shape=string(tshape),
                                      G_col_dir=dc.G_col, G_col_sc=gcol_s,
                                      Upsilon_trace=ups_trace, Upsilon_eff=ups_eff,
                                      hstar_iso_inc=hs_inc, hstar_colored=hs_col))
                end
            end

            # --- R6 Appendix Diagnostic: Exact KL Distributed Random Roughness Equal-Spectrum Parity ---
            if nf in (-12, -11, -8)
                A_h_kl, _, _ = assemble_global_boussinesq(Zg, R_grid, bf, nh, Float64(nh); sigma=sig_sp)
                F_h_kl = lu(A_h_kl); A_h_kl = nothing
                Ur_zw = (Zg.Dz * bf.Ur)[1, :]
                Ut_zw = (Zg.Dz * bf.Ut)[1, :]

                for ell_h in (2.0, 3.5, 5.0, 8.0, 12.0)
                    kl_modes, cap_share, m_kl = build_kl_roughness_modes_exact(R_grid, ell_h)
                    w_az = azimuthal_roughness_weight(nh, ell_h, 304.0)

                    # Batch all `m_kl` right-hand sides into one BLAS-3 multi-column backsolve!
                    RHS_all = zeros(ComplexF64, size(inp_f.B_in, 1), m_kl)
                    for m in 1:m_kl
                        hm_prof = view(kl_modes, :, m)
                        RHS_all[:, m] .= hlns_rhs(Zg, R_grid; rotor = r -> begin
                            j = searchsortedfirst(R_grid.r, r)
                            (-Ur_zw[j] * hm_prof[j], -Ut_zw[j] * hm_prof[j], 0.0)
                        end)
                    end
                    QH_all = F_h_kl \ RHS_all

                    Sq_all = zeros(ComplexF64, size(inp_f.B_in, 1), m_kl)
                    for m in 1:m_kl
                        hm_prof = view(kl_modes, :, m)
                        rw_m = velocity_field(view(QH_all, :, m), Zg, R_grid)
                        Sm = assemble_scattering_matrix(Zg, R_grid, rw_m, hm_prof, nf, nh)
                        Sq_all[:, m] .= Sm' * q_adj_16
                    end
                    G_all = inp_f.B_in' * (F_in' \ Sq_all)
                    var_inc_per_Rq2 = 0.0
                    for m in 1:m_kl
                        gm = view(G_all, :, m)
                        var_inc_per_Rq2 += w_az * sum(abs2.(gm) .* d_f)
                    end
                    K_Rq_inc = sqrt(max(var_inc_per_Rq2, 1e-300))
                    Rq_parity_iso = inc_dir / K_Rq_inc
                    push!(kl_rows, (Re_h=re, nf=nf, nh=nh, ell_h=ell_h, m_kl=m_kl, kl_share=cap_share,
                                    K_Rq_inc=K_Rq_inc, Rq_parity_iso=Rq_parity_iso))
                    @printf("      [Appendix KL Parity nf=%3d, ℓ_h=%4.1fδ (%2d KL, %.1f%%)] K_Rq=%.3e | Rq_parity,iso=%.3eδ\n",
                            nf, ell_h, m_kl, 100*cap_share, K_Rq_inc, Rq_parity_iso)
                end
                F_h_kl = nothing
            end
            F_in = nothing
        end
    end

    open(joinpath(RSR_RESULTS_DIR, "a2_operator_harmonic_gains.csv"), "w") do io
        csv_row(io, "Re_h,pathway,nf,nh,doppler_over_2K,sigma1_coh,G_inc,hstar_iso_coh,hstar_iso_inc,coh_to_inc_ratio,r_peak,edge_share")
        for r in gain_rows
            csv_row(io, r.Re_h, r.pathway, r.nf, r.nh, r.doppler_over_2K,
                    r.sigma1_coh, r.G_inc, r.hstar_iso_coh, r.hstar_iso_inc, r.coh_to_inc_ratio,
                    r.r_peak, r.edge_share)
        end
    end

    open(joinpath(RSR_RESULTS_DIR, "a2_colored_tail_sensitivity.csv"), "w") do io
        csv_row(io, "Re_h,nf,conv_loc,Uthc_over_r,tail_shape,G_col_dir,G_col_sc,Upsilon_trace,Upsilon_eff,hstar_iso_inc,hstar_colored")
        for r in tail_rows
            csv_row(io, r.Re_h, r.nf, r.conv_loc, r.Uthc_over_r, r.tail_shape,
                    r.G_col_dir, r.G_col_sc, r.Upsilon_trace, r.Upsilon_eff,
                    r.hstar_iso_inc, r.hstar_colored)
        end
    end

    open(joinpath(RSR_RESULTS_DIR, "a2_appendix_kl_parity.csv"), "w") do io
        csv_row(io, "Re_h,nf,nh,ell_h,m_kl,kl_share,K_Rq_inc,Rq_parity_iso")
        for r in kl_rows
            csv_row(io, r.Re_h, r.nf, r.nh, r.ell_h, r.m_kl, r.kl_share, r.K_Rq_inc, r.Rq_parity_iso)
        end
    end

    @printf("\naudit_02 finished cleanly in %.1f s!\n", time() - t0)
end

run_audit_02()
