# ==============================================================================
# 03_2d_transition_spectrum_map.jl
# Phase 3:
#   2D Frequency-Azimuthal-Wavenumber `(n_out, ω_R)` Downstream Rotor Response
#   Spectrum on the Full 2D SA-Boussinesq Operator (`Re_h = 1000` & `2000`):
#   - Compares Smooth-Disk Direct Stator-Turbulence Excitation against
#     Inertial-Waveguide-Assisted Micro-Roughness Scattering across
#     `ω_R / Ω ∈ {2, 4, 6, 8, 10, 12}` and `n_out ∈ [-16, +24]`!
#   - Computes BOTH Level-1 Worst-Case Gain `σ_1(n_out, ω_R)` AND Level-3
#     SA Convective-Ridge Colored Rotor Power `E_L3(n_out, ω_R)`!
# ==============================================================================

include(joinpath(@__DIR__, "src", "RotorStatorResolvent.jl"))

function eval_energy_level3_rms(fwd::Function, adj::Function, l3_fac, n_out_dim::Int, Nmode::Int;
                                k::Int=3, p::Int=4, q_iter::Int=1)
    # Leading singular subspace of H * L3_block via randomized subspace iteration:
    # Apply L3_block: for x of size (6*Nrad_k, p), (L_mode * x_c) for c=1..6
    Lm = l3_fac.L_mode
    nk_c = size(Lm, 2)
    n_in_col = 6 * nk_c

    function mul_L3(X::AbstractMatrix)
        p_cols = size(X, 2)
        Y = zeros(ComplexF64, 6 * Nmode, p_cols)
        for c in 1:6
            Xc = view(X, (c - 1)*nk_c + 1 : c*nk_c, :)
            Y[(c - 1)*Nmode + 1 : c*Nmode, :] .= Lm * Xc
        end
        return Y
    end
    function mul_L3_adj(Y::AbstractMatrix)
        p_cols = size(Y, 2)
        X = zeros(ComplexF64, 6 * nk_c, p_cols)
        for c in 1:6
            Yc = view(Y, (c - 1)*Nmode + 1 : c*Nmode, :)
            X[(c - 1)*nk_c + 1 : c*nk_c, :] .= Lm' * Yc
        end
        return X
    end

    res_col = subspace_svd(X -> fwd(mul_L3(X)), Y -> mul_L3_adj(adj(Y)), n_out_dim, n_in_col;
                           k=k, p=p, q_iter=q_iter)
    return sqrt(sum(abs2, res_col.S)), res_col.S[1]
end

function run_phase3()
    t0 = time()
    println("======================================================================")
    println("  Phase 3: 2D (n_out, ω_R) Rotor Transition Spectrum Crossover Map")
    println("======================================================================")

    R_grid = rops(230.0, 1.0; outer=440.0)
    sig_sp = sponge_profile(R_grid; inner_width=25.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
    h_ref = 0.01 .* exp.(-0.5 .* ((R_grid.r .- 304.0) ./ 2.54).^2)   # Reference h_0 = 0.01δ (scales linearly to any h_0!)

    omegas_R  = [3.0, 5.0, 8.0, 11.0, 14.0]
    nouts_all = [-16, -12, -9, -6, 0, 8, 12, 16, 20, 24]
    spec_rows = NamedTuple[]

    for (re, nz_ord) in ((1000, 56), (2000, 64))
        println("\n  === 2D Spectrum Scan: Re_h = $re (SA-Boussinesq, N_z = $nz_ord) ===")
        GC.gc()
        tb_loc = cavity_baseflow_turb(Float64(re), 304.0; N=200, model=:sa)
        Zg = zgrid(tb_loc.base, nz_ord; nut=tb_loc.nut)
        bf = build_2d_cavity_state(Float64(re), Zg, R_grid; model=:sa_boussinesq)
        C_ds = build_rotor_energy_output(Zg, R_grid; r_lo0=355.0, r_lo1=362.0, r_hi1=388.0, r_hi0=395.0)
        K_mid = tb_loc.K

        # Precompute steady roughness wakes `q_h` once per `nh` needed across `(n_out, nf_inertial)`!
        wake_cache = Dict{Int, Any}()

        for omR in omegas_R
            # Optimal inertial-waveguide harmonic `nf_iw` minimizing `|omR + nf*(1 - K_mid)|`!
            nf_iw = round(Int, -omR / (1.0 - K_mid))
            sig_iw_over_2K = abs(omR + nf_iw * (1.0 - K_mid)) / (2.0 * K_mid)

            GC.gc()
            inp_iw = build_stator_reynolds_input(Zg, R_grid, nf_iw)
            A_iw, _, _ = assemble_global_boussinesq(Zg, R_grid, bf, nf_iw, omR + nf_iw; sigma=sig_sp)
            F_iw = lu(A_iw); A_iw = nothing
            l3_iw = build_level3_convective_factor(inp_iw, R_grid, bf, nf_iw, omR + nf_iw; nk_conv=61, nk_rad=71)

            @printf("  -- ω_R = %4.1f (Inertial carrier n_f* = %3d, |σ|/2K = %.2f) --\n",
                    omR, nf_iw, sig_iw_over_2K)

            for nout in nouts_all
                GC.gc()
                # Smooth direct input (cleanly upstream of C_ds [355, 395]δ so non-overlapping!)
                inp_sm = build_stator_reynolds_input(Zg, R_grid, nout; r_lo0=256.0, r_lo1=268.0, r_hi1=338.0, r_hi0=350.0)
                A_o, _, _ = assemble_global_boussinesq(Zg, R_grid, bf, nout, omR + nout; sigma=sig_sp)
                F_o = lu(A_o); A_o = nothing
                l3_sm = build_level3_convective_factor(inp_sm, R_grid, bf, nout, omR + nout; nk_conv=61, nk_rad=71)

                fwd_sm = X -> C_ds * (F_o \ (inp_sm.B_in * X))
                adj_sm = Y -> Matrix(inp_sm.B_in' * (F_o' \ Matrix(C_ds' * Y)))
                res_sm = subspace_svd(fwd_sm, adj_sm, size(C_ds, 1), size(inp_sm.B_in, 2); k=3, p=5, q_iter=1)
                rms_L3_sm, _ = eval_energy_level3_rms(fwd_sm, adj_sm, l3_sm, size(C_ds, 1), inp_sm.Nmode)

                sig1_sc = NaN; frob_sc = NaN; rms_L3_sc = NaN
                # Roughness-scattered bridge into prograde crossflow quadrant `nout >= 6`
                if nout >= 6
                    nh = nout - nf_iw
                    rough_w = if haskey(wake_cache, nh)
                        wake_cache[nh]
                    else
                        w_tmp = solve_roughness_wake(Zg, R_grid, bf, nh, h_ref, sig_sp)
                        wake_cache[nh] = w_tmp
                        w_tmp
                    end
                    S_b = assemble_scattering_matrix(Zg, R_grid, rough_w, h_ref, nf_iw, nh)
                    fwd_sc = X -> C_ds * (F_o \ (S_b * (F_iw \ (inp_iw.B_in * X))))
                    adj_sc = Y -> Matrix(inp_iw.B_in' * (F_iw' \ Matrix(S_b' * (F_o' \ Matrix(C_ds' * Y)))))
                    res_sc = subspace_svd(fwd_sc, adj_sc, size(C_ds, 1), size(inp_iw.B_in, 2); k=3, p=5, q_iter=1)
                    sig1_sc = res_sc.S[1]
                    frob_sc = sqrt(sum(abs2, res_sc.S))
                    rms_L3_sc, _ = eval_energy_level3_rms(fwd_sc, adj_sc, l3_iw, size(C_ds, 1), inp_iw.Nmode)
                end

                push!(spec_rows, (Re_h=re, omega_R=omR, n_out=nout, nf_inertial=nf_iw,
                                  sigma1_smooth=res_sm.S[1], frob_smooth=sqrt(sum(abs2, res_sm.S)),
                                  rms_L3_smooth=rms_L3_sm,
                                  sigma1_scat_h001=sig1_sc, frob_scat_h001=frob_sc,
                                  rms_L3_scat_h001=rms_L3_sc))
                @printf("    n_out=%3d: Smooth(σ1=%.2e, L3=%.2e) | Scat@0.01δ(σ1=%s, L3=%s)\n",
                        nout, res_sm.S[1], rms_L3_sm,
                        isnan(sig1_sc) ? "—" : @sprintf("%.2e", sig1_sc),
                        isnan(rms_L3_sc) ? "—" : @sprintf("%.2e", rms_L3_sc))
                F_o = nothing
            end
            F_iw = nothing
        end
        wake_cache = nothing
    end

    open(joinpath(RSR_RESULTS_DIR, "p3_2d_transition_spectrum.csv"), "w") do io
        csv_row(io, "Re_h,omega_R,n_out,nf_inertial,sigma1_smooth,frob_smooth,rms_L3_smooth,sigma1_scat_h001,frob_scat_h001,rms_L3_scat_h001")
        for r in spec_rows
            csv_row(io, r.Re_h, r.omega_R, r.n_out, r.nf_inertial,
                    r.sigma1_smooth, r.frob_smooth, r.rms_L3_smooth,
                    r.sigma1_scat_h001, r.frob_scat_h001, r.rms_L3_scat_h001)
        end
    end

    @printf("\nPhase 3 finished cleanly in %.1f s!\n", time() - t0)
end

run_phase3()
