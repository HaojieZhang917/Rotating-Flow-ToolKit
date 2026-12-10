# ==============================================================================
# 01_audit_sa_and_type2_relay.jl
# Phase 1:
#   (1) Machine-precision verification of 2D SA-Boussinesq operator against
#       `CavityGlobal.global_operator(..., eddy_visc=true)`
#   (2) Closure comparison (`:sa_boussinesq` vs `:sa_nonsim_ql` vs `:ml_boussinesq`)
#       on smooth cross-gap spectrum — checking outer-stator shear wave suppression
#   (3) Quantitative anatomy of the `n_f = -9 -> 16` relay peak vs `n_f = -11 -> 16`
#       inertial waveguide & `n_f = -8 -> 16` evanescent channel under full SA-Boussinesq!
# ==============================================================================

include(joinpath(@__DIR__, "src", "RotorStatorResolvent.jl"))

function find_rotor_type2_growth(Zg, r::Real, n::Integer, ω_rot::Real)
    op = local_pencil(Zg, r, n, ω_rot + n; eddy_visc=true)
    # Solve quadratic eigenvalue problem (L0 + α L1 + α^2 L2) q = 0 via companion linearization
    m = size(op.L0, 1)
    Z = zeros(ComplexF64, m, m); Id = Matrix{ComplexF64}(I, m, m)
    M_lhs = [op.L0 Z; Z Id]
    M_rhs = [-op.L1 -op.L2; Id Z]
    vals, vecs = eigen(M_lhs, M_rhs)
    nz = Zg.n
    best_alpha = NaN + NaN*im
    best_growth = -Inf
    for k in eachindex(vals)
        α = vals[k]
        isfinite(α) || continue
        # Physical outward-propagating spatial rotor branch: 0.02 < Re(α) < 0.8, |Im(α)| < 0.15
        (0.03 <= real(α) <= 0.75 && -0.12 <= imag(α) <= 0.08) || continue
        qfull = zeros(ComplexF64, 4 * nz)
        qfull[op.keep] .= view(vecs, 1:m, k)
        e_rot = sum(abs2, view(qfull, 1:nz)[Zg.ζ .<= 8.0]) + sum(abs2, view(qfull, nz+1:2nz)[Zg.ζ .<= 8.0])
        e_tot = sum(abs2, view(qfull, 1:3nz))
        # Rotor-localized mode (> 60% kinetic energy in rotor layer ζ <= 8δ)
        if e_rot / max(e_tot, eps()) > 0.60
            gr = -imag(α)
            if gr > best_growth
                best_growth = gr
                best_alpha = α
            end
        end
    end
    return best_alpha
end

function run_phase1()
    t0 = time()
    println("======================================================================")
    println("  Phase 1: 2D SA-Boussinesq Operator & Type-II Relay Mechanism Audit")
    println("======================================================================")

    # 1. Exact Machine-Precision Verification against CavityGlobal (eddy_visc=true)
    println("\n[1.1] Verifying 2D SA-Boussinesq operator against CavityGlobal(eddy_visc=true)...")
    R_chk = rops(260.0, 1.0; outer=340.0)
    sig_chk = sponge_profile(R_chk; inner_width=15.0, inner_strength=4.0, outer_width=15.0, outer_strength=4.0)
    tb_304 = cavity_baseflow_turb(1000.0, 304.0; N=200, model=:sa)
    Zg_ref = zgrid(tb_304.base, 48; nut=tb_304.nut)
    A_orig, _, _ = global_operator(Zg_ref, R_chk, -9, -1.0; sigma=sig_chk, eddy_visc=true)

    bf_frz = build_2d_cavity_state(1000.0, Zg_ref, R_chk; model=:sa_frozen, R0_freeze=304.0, N_base=200)
    A_ours, _, _ = assemble_global_boussinesq(Zg_ref, R_chk, bf_frz, -9, -1.0; sigma=sig_chk)
    rel_diff = norm(A_ours - A_orig, Inf) / norm(A_orig, Inf)
    @printf("  Relative operator diff (SA Boussinesq, n=-9) = %.3e\n", rel_diff)
    @assert rel_diff < 1e-13

    # 2. Closure Audit on Cross-Gap Transfer (`Re_h = 1000`, `Nz = 72`, `r in [230, 440]`)
    println("\n[1.2] Comparing `:sa_boussinesq` vs `:sa_nonsim_ql` vs `:ml_boussinesq` on Cross-Gap Spectrum...")
    R_grid = rops(230.0, 1.0; outer=440.0)
    sig_sp = sponge_profile(R_grid; inner_width=25.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
    lam_1000 = cavity_baseflow(1000.0; N=200)
    Zg_72 = zgrid(lam_1000, 72)
    C_patch = build_rotor_energy_output(Zg_72, R_grid; r_lo0=297.0, r_lo1=300.0, r_hi1=308.0, r_hi0=311.0)

    nf_audit = [-16, -14, -12, -11, -10, -9, -8, -6, 0, 8, 16]
    closure_rows = NamedTuple[]
    bf_cache_1000 = Dict{Symbol, Any}()
    for msym in (:sa_boussinesq, :sa_nonsim_ql, :ml_boussinesq)
        println("  Building 2D baseflow for $msym (Re_h=1000)...")
        bf_m = build_2d_cavity_state(1000.0, Zg_72, R_grid; model=msym)
        msym == :sa_boussinesq && (bf_cache_1000[msym] = bf_m)
        for nf in nf_audit
            GC.gc()
            inp = build_stator_reynolds_input(Zg_72, R_grid, nf)
            A_m, _, _ = assemble_global_boussinesq(Zg_72, R_grid, bf_m, nf, 8.0 + nf; sigma=sig_sp)
            F_m = lu(A_m); A_m = nothing
            res = subspace_svd(X -> C_patch * (F_m \ (inp.B_in * X)),
                               Y -> Matrix(inp.B_in' * (F_m' \ Matrix(C_patch' * Y))),
                               size(C_patch, 1), size(inp.B_in, 2); k=4, p=7, q_iter=2)
            _, rad_pdf = unpack_stator_tau(res.V[:, 1], inp, Zg_72, R_grid)
            r_pk = R_grid.r[argmax(rad_pdf)]
            frob = sqrt(sum(abs2, res.S))
            r1 = abs2(res.S[1]) / sum(abs2, res.S)
            outer_sh = sum(rad_pdf[i] * inp.wr[i] for i in 1:R_grid.Nr if R_grid.r[i] >= 350.0) /
                       max(sum(rad_pdf .* inp.wr), eps())
            push!(closure_rows, (model=string(msym), nf=nf, sigma1=res.S[1], frob=frob,
                                 rank1=r1, r_peak=r_pk, outer_share=outer_sh))
            @printf("    %-14s n_f=%3d: σ1=%.4e, rank1=%.1f%%, r_s*=%.1fδ, E(r>=350δ)=%.1f%%\n",
                    string(msym), nf, res.S[1], 100*r1, r_pk, 100*outer_sh)
            F_m = nothing
        end
    end

    open(joinpath(RSR_RESULTS_DIR, "p1_closure_gap_audit.csv"), "w") do io
        csv_row(io, "model,nf,sigma1,frob,rank1,r_peak,outer_share")
        for r in closure_rows
            csv_row(io, r.model, r.nf, r.sigma1, r.frob, r.rank1, r.r_peak, r.outer_share)
        end
    end

    # 3. Full SA-Boussinesq Composite Scattering Scan & Type-II Relay Anatomy (Re_h = 1000 & 2000)
    println("\n[1.3] Auditing Composite Roughness Scattering & `n_f = -9 -> 16` Relay under Full SA-Boussinesq...")
    h_unmod = 0.01 .* exp.(-0.5 .* ((R_grid.r .- 304.0) ./ 2.54).^2)
    nf_scat = [-14, -13, -12, -11, -10, -9, -8, -7, -6, -4]
    relay_rows = NamedTuple[]

    for (re, nz_ord) in ((1000, 72), (2000, 88))
        println("\n  --- Full SA-Boussinesq Composite Scattering: Re_h = $re (N_z = $nz_ord) ---")
        GC.gc()
        tb_loc = cavity_baseflow_turb(Float64(re), 304.0; N=200, model=:sa)
        Zg_sa = zgrid(tb_loc.base, nz_ord; nut=tb_loc.nut)
        wz_sa = Zg_sa.Z .* cc_weights_01(nz_ord)
        bf_sa = (re == 1000 && nz_ord == 72) ? build_2d_cavity_state(Float64(re), Zg_sa, R_grid; model=:sa_boussinesq) :
                                               build_2d_cavity_state(Float64(re), Zg_sa, R_grid; model=:sa_boussinesq)

        # Build exact Modal Type-I functional on SA baseflow
        ell_I, _, _ = build_modal_functional_fast(Zg_sa, R_grid, 16, 8.0; r_eval=390.0, r_ref=348.0, eddy_visc=true)
        C_ds = build_rotor_energy_output(Zg_sa, R_grid; r_lo0=355.0, r_lo1=362.0, r_hi1=388.0, r_hi0=395.0)

        A_16, _, _ = assemble_global_boussinesq(Zg_sa, R_grid, bf_sa, 16, 24.0; sigma=sig_sp)
        F_16 = lu(A_16); A_16 = nothing
        q_adj_16 = F_16' \ ell_I

        # Direct smooth baseline (stator belt [256, 350]δ cleanly upstream of r_eval=390δ)
        inp_dir = build_stator_reynolds_input(Zg_sa, R_grid, 16; r_lo0=256.0, r_lo1=268.0, r_hi1=338.0, r_hi0=350.0)
        g_dir = inp_dir.B_in' * q_adj_16
        sig_dir_I = norm(g_dir)
        res_dir_E = subspace_svd(X -> C_ds * (F_16 \ (inp_dir.B_in * X)),
                                 Y -> Matrix(inp_dir.B_in' * (F_16' \ Matrix(C_ds' * Y))),
                                 size(C_ds, 1), size(inp_dir.B_in, 2); k=4, p=7, q_iter=2)
        @printf("    [Re=%d SA DIRECT 16->16] Modal_σ=%.4e | Energy_σ1=%.4e\n", re, sig_dir_I, res_dir_E.S[1])
        push!(relay_rows, (Re_h=re, nf=16, nh=0, pathway="direct_smooth",
                           sigma_modal=sig_dir_I, sigma1_E=res_dir_E.S[1],
                           h_star_modal=NaN, r_peak=304.0, rotor_amp_ratio_304_272=NaN))

        for nf in nf_scat
            GC.gc()
            nh = 16 - nf
            rough_vel = solve_roughness_wake(Zg_sa, R_grid, bf_sa, nh, h_unmod, sig_sp)
            S_mat = assemble_scattering_matrix(Zg_sa, R_grid, rough_vel, h_unmod, nf, nh)

            inp_f = build_stator_reynolds_input(Zg_sa, R_grid, nf)
            A_in, _, _ = assemble_global_boussinesq(Zg_sa, R_grid, bf_sa, nf, 8.0 + nf; sigma=sig_sp)
            F_in = lu(A_in); A_in = nothing

            g_sc = inp_f.B_in' * (F_in' \ (S_mat' * q_adj_16))
            sig_sc_I = norm(g_sc)
            v1_sc = g_sc ./ sig_sc_I
            _, rad_sc = unpack_stator_tau(v1_sc, inp_f, Zg_sa, R_grid)
            r_pk = R_grid.r[argmax(rad_sc)]

            res_sc_E = subspace_svd(X -> C_ds * (F_16 \ (S_mat * (F_in \ (inp_f.B_in * X)))),
                                    Y -> Matrix(inp_f.B_in' * (F_in' \ Matrix(S_mat' * (F_16' \ Matrix(C_ds' * Y))))),
                                    size(C_ds, 1), size(inp_f.B_in, 2); k=4, p=7, q_iter=2)

            # Inspect intermediate incident field `q_f = F_in \ (B_in * v1_sc)` slab energies!
            qf_opt = F_in \ (inp_f.B_in * v1_sc)
            vf_opt = velocity_field(qf_opt, Zg_sa, R_grid)
            rot_mask  = Zg_sa.ζ .<= 6.0
            core_mask = (Zg_sa.ζ .> 6.0) .& (Zg_sa.ζ .< Zg_sa.Z - 6.0)
            stat_mask = Zg_sa.ζ .>= Zg_sa.Z - 6.0

            e_rot_r  = [sqrt(sum(wz_sa[rot_mask]  .* (abs2.(vf_opt.u[rot_mask, i])  .+ abs2.(vf_opt.v[rot_mask, i])  .+ abs2.(vf_opt.w[rot_mask, i])))) for i in 1:R_grid.Nr]
            e_core_r = [sqrt(sum(wz_sa[core_mask] .* (abs2.(vf_opt.u[core_mask, i]) .+ abs2.(vf_opt.v[core_mask, i]) .+ abs2.(vf_opt.w[core_mask, i])))) for i in 1:R_grid.Nr]
            e_stat_r = [sqrt(sum(wz_sa[stat_mask] .* (abs2.(vf_opt.u[stat_mask, i]) .+ abs2.(vf_opt.v[stat_mask, i]) .+ abs2.(vf_opt.w[stat_mask, i])))) for i in 1:R_grid.Nr]

            i272 = searchsortedfirst(R_grid.r, 272.0)
            i304 = searchsortedfirst(R_grid.r, 304.0)
            amp_ratio = e_rot_r[i304] / max(e_rot_r[i272], eps())
            h_mod = 0.01 * (sig_dir_I / sig_sc_I)

            push!(relay_rows, (Re_h=re, nf=nf, nh=nh, pathway="rough_scatter",
                               sigma_modal=sig_sc_I, sigma1_E=res_sc_E.S[1],
                               h_star_modal=h_mod, r_peak=r_pk, rotor_amp_ratio_304_272=amp_ratio))
            @printf("    [Re=%d SA SCAT %3d->16] Modal_σ=%.4e | h*_modal=%.3eδ | r_s*=%.1fδ | Rotor |u_f|(304)/|u_f|(272)=%.2fx\n",
                    re, nf, sig_sc_I, h_mod, r_pk, amp_ratio)

            # Export radial slab anatomy + local Type-II WKB prediction for n_f in (-9, -11, -8) at Re_h = 1000 & 2000
            if nf in (-9, -11, -8)
                # Compute local rotor Type-II spatial growth curve for comparison
                r_wkb = collect(265.0:5.0:335.0)
                alphas_ii = [find_rotor_type2_growth(Zg_sa, rr, nf, 8.0) for rr in r_wkb]
                open(joinpath(RSR_RESULTS_DIR, "p1_relay_anatomy_Re$(re)_nf$(nf).csv"), "w") do io_a
                    csv_row(io_a, "r,stator_tau_pdf,u_stator_rms,u_core_rms,u_rotor_rms,alpha_II_re,alpha_II_im")
                    for i in 1:R_grid.Nr
                        rr = R_grid.r[i]
                        # nearest local eigenvalue check if within [265, 335]
                        k_near = argmin(abs.(r_wkb .- rr))
                        al_loc = abs(r_wkb[k_near] - rr) <= 2.6 ? alphas_ii[k_near] : (NaN + NaN*im)
                        csv_row(io_a, rr, rad_sc[i], e_stat_r[i], e_core_r[i], e_rot_r[i],
                                real(al_loc), imag(al_loc))
                    end
                end
            end
            F_in = nothing
        end
        F_16 = nothing
    end

    open(joinpath(RSR_RESULTS_DIR, "p1_sa_scattering_and_relay.csv"), "w") do io
        csv_row(io, "Re_h,nf,nh,pathway,sigma_modal,sigma1_E,h_star_modal,r_peak,rotor_amp_ratio_304_272")
        for r in relay_rows
            csv_row(io, r.Re_h, r.nf, r.nh, r.pathway, r.sigma_modal, r.sigma1_E,
                    r.h_star_modal, r.r_peak, r.rotor_amp_ratio_304_272)
        end
    end

    @printf("\nPhase 1 finished cleanly in %.1f s!\n", time() - t0)
end

run_phase1()
