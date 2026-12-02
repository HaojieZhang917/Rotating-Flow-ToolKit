using LinearAlgebra
using Printf
using Statistics

include(joinpath(@__DIR__, "compute_hlns_direct_vs_scattering.jl"))

const RC_OUT = joinpath(@__DIR__, "results", "hlns_roughness_closure")
const RC_DELTA_UM = 500.0 # reference rotor BL thickness delta = 0.5 mm = 500 um
const RC_WF = 12.0        # incident body-force Gaussian half-width (in delta)
const RC_W0 = 10.0        # benchmark modulated roughness Gaussian half-width (in delta)
const RC_SPOT_WIDTHS = (1.5, 3.0, 6.0)

"""
    rc_load_direct_converged(path)

Read converged direct Type-I amplitudes (`N=72, dr=0.25` for `Re_h=1000`; `N=128, dr=0.5` for `Re_h=2000`) from `direct_convergence.csv`.
"""
function rc_load_direct_converged(path=joinpath(DS_OUT, "direct_convergence.csv"))
    targets = Dict(1000 => (72, 0.25), 2000 => (128, 0.5))
    out = Dict{Int,Float64}()
    lines = readlines(path)
    hdr = split(strip(lines[1]), ',')
    col = Dict(h => i for (i, h) in enumerate(hdr))
    for line in lines[2:end]
        isempty(strip(line)) && continue
        f = split(strip(line), ',')
        re = parse(Int, f[col["re"]])
        N = parse(Int, f[col["N"]])
        dr = parse(Float64, f[col["dr"]])
        if haskey(targets, re) && (N, dr) == targets[re]
            out[re] = parse(Float64, f[col["adj_win360_384"]])
        end
    end
    @assert haskey(out, 1000) && haskey(out, 2000) "Missing converged direct entries in $path"
    return out
end

"""
    rc_load_refined_summary(path)

Read clean `[396, 420]` scattering benchmarks (`scat_adj_win`, `alpha_target`, `kappa`) from `refined/case_summary.csv`.
"""
function rc_load_refined_summary(path=joinpath(DS_OUT, "refined", "case_summary.csv"))
    out = Dict{Tuple{Int,Int},NamedTuple{(:scat_adj_win, :alpha_target, :kappa),Tuple{Float64,Float64,Float64}}}()
    lines = readlines(path)
    hdr = split(strip(lines[1]), ',')
    col = Dict(h => i for (i, h) in enumerate(hdr))
    for line in lines[2:end]
        isempty(strip(line)) && continue
        f = split(strip(line), ',')
        re = parse(Int, f[col["re"]])
        nf = parse(Int, f[col["nf"]])
        out[(re, nf)] = (
            scat_adj_win = parse(Float64, f[col["scat_adj_win"]]),
            alpha_target = parse(Float64, f[col["alpha_target"]]),
            kappa = parse(Float64, f[col["kappa"]]),
        )
    end
    for re in DS_RNAMES, nf in DS_NFS
        @assert haskey(out, (re, nf)) "Missing refined summary row for Re=$re, nf=$nf"
    end
    return out
end

"""
    ds_stator_edge(v, Zg, R, base, r=DS_CENTER)

Interpolate `(u, v, w)` at the stator boundary-layer edge `zeta_s = ie_layer_edges(base)[2] * Zg.Z` at radius `r`.
"""
function ds_stator_edge(v, Zg, R, base, r=DS_CENTER)
    j = argmin(abs.(R.r .- r))
    @assert abs(R.r[j] - r) < 1e-10 "Expected radial grid point at r=$r, got $(R.r[j])"
    zeta_s = ie_layer_edges(base)[2] * Zg.Z
    vals = ntuple(c -> bary_interp(Zg.ζ, view(c == 1 ? v.u : c == 2 ? v.v : v.w, :, j), zeta_s), 3)
    return zeta_s, vals
end

"""
    ds_stator_edge_band_rms(v, Zg, R, zeta_s; lo=292.0, hi=316.0)

Compute the RMS horizontal velocity `sqrt(mean(|u|^2 + |v|^2))` along the stator edge `zeta_s` over the forcing band `[lo, hi]`.
"""
function ds_stator_edge_band_rms(v, Zg, R, zeta_s; lo=292.0, hi=316.0)
    idx = findall(r -> lo - 1e-9 <= r <= hi + 1e-9, R.r)
    @assert !isempty(idx) "No radial grid points in [$lo, $hi]"
    s2 = [abs2(bary_interp(Zg.ζ, view(v.u, :, j), zeta_s)) +
          abs2(bary_interp(Zg.ζ, view(v.v, :, j), zeta_s)) for j in idx]
    return sqrt(mean(s2))
end

"""
    ds_stator_layer_peak(v, Zg, R, zeta_s, r=DS_CENTER)

Evaluate the peak horizontal velocity `hypot(|u|, |v|)` within the stator boundary layer (`Zg.ζ >= zeta_s`) at radius `r`.
"""
function ds_stator_layer_peak(v, Zg, R, zeta_s, r=DS_CENTER)
    j = argmin(abs.(R.r .- r))
    @assert abs(R.r[j] - r) < 1e-10 "Expected radial grid point at r=$r, got $(R.r[j])"
    idx = findall(z -> z >= zeta_s - 1e-12, Zg.ζ)
    return maximum(i -> hypot(abs(v.u[i, j]), abs(v.v[i, j])), idx)
end

"""
    ds_direct_rhs_dir(Zg, R, carrier, kind=:radial)

Direct (`n_t=16`) stator body-force vector with either `:radial` or `:azimuthal` polarization.
"""
function ds_direct_rhs_dir(Zg, R, carrier, kind=:radial)
    return v2_source_rhs(Zg, R, kind, DS_D1; n_em=DS_NT, alpha_em=carrier)
end

"""
    rc_solve_stator_direct(base, Zg, R, sig, re, N_label)

Solve the direct (`n_t=16`) stator body-force problem using `carrier = real(at304)` matching `compute_hlns_direct_vs_scattering.jl`, returning single-station and band-RMS stator metrics.
"""
function rc_solve_stator_direct(base, Zg, R, sig, re, N_label)
    at304, _ = v2_state(local_pencil(Zg, DS_CENTER, DS_NT, OMEGA_LAB), Zg, ALPHA_SEED)
    carrier_dir = real(at304)
    op_dir, dF = ie_factored_operator(Zg, R, DS_NT, DS_OM, sig)
    rhs_dir = ds_direct_rhs_dir(Zg, R, carrier_dir, :radial)
    qd, resid_dir = ie_solve(dF, op_dir, rhs_dir, "stator-edge direct Re=$re $N_label nt=$DS_NT")
    vd = velocity_field(qd, Zg, R)
    zeta_s, ud_tup = ds_stator_edge(vd, Zg, R, base, DS_CENTER)
    Us_dir = hypot(abs(ud_tup[1]), abs(ud_tup[2]))
    Us_dir_rms = ds_stator_edge_band_rms(vd, Zg, R, zeta_s)
    Us_dir_max = ds_stator_layer_peak(vd, Zg, R, zeta_s, DS_CENTER)
    edge_dist_s = Zg.Z - zeta_s
    op_dir = nothing; dF = nothing; qd = nothing; vd = nothing
    GC.gc()
    return (; carrier_dir, zeta_s, edge_dist_s, Us_dir, Us_dir_rms, Us_dir_max, resid_dir)
end

"""
    rc_compute_stator_scaling(direct_conv, scat_ref)

Compute stator-edge (`r=304` and `[292, 316]` band-RMS) and stator-layer-peak velocity scaling for all `(Re_h, n_f)` cases.
"""
function rc_compute_stator_scaling(direct_conv, scat_ref)
    rows = NamedTuple[]
    N_s = 64
    dr_s = 0.5
    R = rops(230.0, dr_s; outer=430.0)
    sig = sponge_profile(R; inner_width=30.0, inner_strength=4.0,
                         outer_width=30.0, outer_strength=4.0)

    for re in DS_RNAMES
        base = cavity_baseflow(re)
        Zg = zgrid(base, N_s)

        dir_res = rc_solve_stator_direct(base, Zg, R, sig, re, "N=$N_s")
        dir_rel_diff = 0.0
        if re == 2000
            Zg96 = zgrid(base, 96)
            dir_96 = rc_solve_stator_direct(base, Zg96, R, sig, re, "N=96")
            dir_rel_diff = abs(dir_96.Us_dir - dir_res.Us_dir) / dir_96.Us_dir
            @printf("Re=2000 direct grid check N=64 vs N=96: Us_dir %.6e vs %.6e (rel=%.4f%%), resid96=%.2e\n",
                    dir_res.Us_dir, dir_96.Us_dir, 100 * dir_rel_diff, dir_96.resid_dir)
            if dir_rel_diff > 0.01
                println("  -> Using N=96 direct stator metrics for Re=2000 since rel diff > 1%")
                dir_res = dir_96
            end
        end

        for nf in DS_NFS
            op_inc, iF = ie_factored_operator(Zg, R, nf, DS_OM, sig)
            rhs_inc = v2_source_rhs(Zg, R, :radial, DS_D1; n_em=nf, alpha_em=DS_CARRIER)
            qi, resid_inc = ie_solve(iF, op_inc, rhs_inc, "stator-edge incident Re=$re nf=$nf")
            vi = velocity_field(qi, Zg, R)
            _, ui_tup = ds_stator_edge(vi, Zg, R, base, DS_CENTER)
            Us_inc = hypot(abs(ui_tup[1]), abs(ui_tup[2]))
            Us_inc_rms = ds_stator_edge_band_rms(vi, Zg, R, dir_res.zeta_s)
            Us_inc_max = ds_stator_layer_peak(vi, Zg, R, dir_res.zeta_s, DS_CENTER)
            op_inc = nothing; iF = nothing; qi = nothing; vi = nothing; GC.gc()

            Us_ratio = Us_inc / dir_res.Us_dir
            Us_rms_ratio = Us_inc_rms / dir_res.Us_dir_rms
            Us_max_ratio = Us_inc_max / dir_res.Us_dir_max
            A_dir = direct_conv[re]
            ref = scat_ref[(re, nf)]
            A_scat = ref.scat_adj_win
            hstar_f = DS_ROUGH_HEIGHT * (A_dir / A_scat)
            hstar_U = hstar_f * Us_ratio
            hstar_U_rms = hstar_f * Us_rms_ratio

            @printf("Stator edge Re=%d nf=%3d: Us_dir=%.4e Us_inc=%.4e ratio=%.3f (bandRMS=%.3f, peak=%.3f) | h*_f=%.3e h*_U=%.3e\n",
                    re, nf, dir_res.Us_dir, Us_inc, Us_ratio, Us_rms_ratio, Us_max_ratio, hstar_f, hstar_U)

            push!(rows, (
                re = re,
                nf = nf,
                carrier_dir = dir_res.carrier_dir,
                alpha_target = ref.alpha_target,
                kappa = ref.kappa,
                zeta_s = dir_res.zeta_s,
                edge_dist_s = dir_res.edge_dist_s,
                Us_dir = dir_res.Us_dir,
                Us_inc = Us_inc,
                Us_ratio = Us_ratio,
                Us_dir_rms = dir_res.Us_dir_rms,
                Us_inc_rms = Us_inc_rms,
                Us_rms_ratio = Us_rms_ratio,
                Us_dir_max = dir_res.Us_dir_max,
                Us_inc_max = Us_inc_max,
                Us_max_ratio = Us_max_ratio,
                dir_N64_N96_rel = dir_rel_diff,
                A_dir = A_dir,
                A_scat = A_scat,
                hstar_f = hstar_f,
                hstar_U = hstar_U,
                hstar_U_rms = hstar_U_rms,
                resid_dir = dir_res.resid_dir,
                resid_inc = resid_inc,
            ))
        end
    end
    return rows
end

"""
    rc_eta_conv(c, kappa; Wf=RC_WF, W0=RC_W0)

Analytical overlap ratio assuming the rotor-arriving incident field retains the finite forcing envelope `Wf`.
"""
function rc_eta_conv(c, kappa; Wf=RC_WF, W0=RC_W0)
    isfinite(Wf) || return rc_eta_flat(c, kappa; W0=W0)
    sigma_c = (c * Wf) / hypot(c, Wf)
    sigma_0 = (W0 * Wf) / hypot(W0, Wf)
    return (sigma_c / sigma_0) * exp(-0.5 * kappa^2 * sigma_c^2)
end

"""
    rc_eta_flat(c, kappa; W0=RC_W0)

Analytical overlap ratio in the extended-incident limit (`Wf -> Inf`) appropriate when the rotor-arriving wave spreads across the roughness patch.
"""
rc_eta_flat(c, kappa; W0=RC_W0) = (c / W0) * exp(-0.5 * (kappa * c)^2)

"""
    rc_spot_checks_and_polarization(scat_ref, direct_conv)

Using a single set of `N=64, dr=0.5, r in [180, 550]` factorizations at `Re_h=1000, n_f=-8`:
1. Evaluate unmodulated (`kappa_mod=0`) Gaussian bump scattering across `c = (1.5, 3.0, 6.0) delta` on the clean `[396, 420]` plateau vs both `Wf=12 delta` and `Wf=Inf` analytical curves;
2. Evaluate radial (`e_r`) vs azimuthal (`e_theta`) stator body-force polarization sensitivity on identical operators.
"""
function rc_spot_checks_and_polarization(scat_ref, direct_conv)
    re = 1000
    nf = -8
    nh = DS_NT - nf # 24
    base = cavity_baseflow(re)
    Zg = zgrid(base, 64)
    R = rops(180.0, 0.5; outer=550.0)
    sig = sponge_profile(R; inner_width=40.0, inner_strength=4.0,
                         outer_width=30.0, outer_strength=4.0)

    sections = ds_sections(Zg, R; radii=DS_RADII)
    fold = ds_fold_factor(sections)
    ref = scat_ref[(re, nf)]
    i400 = findfirst(==(400.0), DS_RADII)
    i360 = findfirst(==(360.0), DS_RADII)

    op_in, iF = ie_factored_operator(Zg, R, nf, DS_OM, sig)
    qi_r, resid_inc_r = ie_solve(iF, op_in, v2_source_rhs(Zg, R, :radial, DS_D1; n_em=nf, alpha_em=DS_CARRIER), "inc e_r Re=$re nf=$nf")
    qi_t, resid_inc_t = ie_solve(iF, op_in, v2_source_rhs(Zg, R, :azimuthal, DS_D1; n_em=nf, alpha_em=DS_CARRIER), "inc e_theta Re=$re nf=$nf")
    inc_r = velocity_field(qi_r, Zg, R)
    inc_t = velocity_field(qi_t, Zg, R)
    op_in = nothing; iF = nothing; qi_r = nothing; qi_t = nothing; GC.gc()

    op_h, hF = ie_factored_operator(Zg, R, nh, 0.0, sig)
    op_t, tF = ie_factored_operator(Zg, R, DS_NT, DS_OM, sig)

    # Modulated reference c=10, kappa=ref.kappa
    h_mod = ds_rough_height(R, ref.kappa)
    qh_mod, resid_rough_mod = ie_solve(hF, op_h, ds_rough_rhs(Zg, R, h_mod), "roughness mod c=10")
    rough_mod = velocity_field(qh_mod, Zg, R)
    mod_rhs_r, _, _ = ds_scatter_rhs(Zg, R, inc_r, rough_mod, h_mod, nf, nh)
    qt_mod_r, resid_scat_mod_r = ie_solve(tF, op_t, mod_rhs_r, "scat mod e_r")
    ext_mod_r = ds_extract_all(qt_mod_r, Zg, R, sections, fold)
    A_scat_mod_400 = abs(ds_window_mean(DS_RADII, ext_mod_r.adj, 396.0, 420.0))
    A_scat_mod_360 = abs(ds_window_mean(DS_RADII, ext_mod_r.adj, 360.0, 384.0))
    A_scat_mod_ref = ref.scat_adj_win

    # 1. Multi-width unmodulated Gaussian bump checks
    spot_rows = NamedTuple[]
    for c_val in RC_SPOT_WIDTHS
        h_unmod = DS_ROUGH_HEIGHT .* exp.(-0.5 .* ((R.r .- DS_CENTER) ./ c_val) .^ 2) .+ 0im
        qh_u, resid_r_u = ie_solve(hF, op_h, ds_rough_rhs(Zg, R, h_unmod), "roughness unmod c=$c_val")
        rough_u = velocity_field(qh_u, Zg, R)
        tot_rhs, wall_rhs, vol_rhs = ds_scatter_rhs(Zg, R, inc_r, rough_u, h_unmod, nf, nh)

        qt_tot, resid_s_u = ie_solve(tF, op_t, tot_rhs, "scat unmod c=$c_val")
        qt_wall, resid_w_u = ie_solve(tF, op_t, wall_rhs, "wall unmod c=$c_val")
        qt_vol, resid_v_u = ie_solve(tF, op_t, vol_rhs, "vol unmod c=$c_val")

        ext_tot = ds_extract_all(qt_tot, Zg, R, sections, fold)
        ext_wall = ds_extract_all(qt_wall, Zg, R, sections, fold)
        ext_vol = ds_extract_all(qt_vol, Zg, R, sections, fold)

        A_unmod_400 = abs(ds_window_mean(DS_RADII, ext_tot.adj, 396.0, 420.0))
        A_fit_400 = abs(ds_window_mean(DS_RADII, ext_tot.fit, 396.0, 420.0))
        A_wall_400 = abs(ds_window_mean(DS_RADII, ext_wall.adj, 396.0, 420.0))
        A_vol_400 = abs(ds_window_mean(DS_RADII, ext_vol.adj, 396.0, 420.0))
        A_unmod_360 = abs(ds_window_mean(DS_RADII, ext_tot.adj, 360.0, 384.0))

        ratio_hlns = A_unmod_400 / A_scat_mod_400
        eta_wf12 = rc_eta_conv(c_val, ref.kappa)
        eta_flat = rc_eta_flat(c_val, ref.kappa)
        fac_wf12 = max(ratio_hlns / eta_wf12, eta_wf12 / ratio_hlns)
        fac_flat = max(ratio_hlns / eta_flat, eta_flat / ratio_hlns)

        @printf("Spot c=%.1f: A[396..420]=%.5e (fit=%.5e, mm400=%.3f, wall=%.2e, vol=%.2e) | ratio=%.5f vs eta_wf12=%.5f (%.3fx) / eta_flat=%.5f (%.3fx)\n",
                c_val, A_unmod_400, A_fit_400, ext_tot.mismatch[i400], A_wall_400, A_vol_400,
                ratio_hlns, eta_wf12, fac_wf12, eta_flat, fac_flat)

        push!(spot_rows, (
            re = re, nf = nf, nh = nh, c = Float64(c_val), kappa_ref = ref.kappa,
            A_scat_unmod = A_unmod_400,
            A_fit_unmod = A_fit_400,
            A_wall_unmod = A_wall_400,
            A_vol_unmod = A_vol_400,
            mismatch_400 = ext_tot.mismatch[i400],
            A_scat_unmod_360 = A_unmod_360,
            mismatch_360 = ext_tot.mismatch[i360],
            A_scat_mod_ref = A_scat_mod_ref,
            A_scat_mod_check = A_scat_mod_400,
            ratio_hlns = ratio_hlns,
            eta_wf12 = eta_wf12,
            eta_flat = eta_flat,
            factor_wf12 = fac_wf12,
            factor_flat = fac_flat,
            resid_inc = resid_inc_r,
            resid_rough_unmod = resid_r_u,
            resid_scat_unmod = resid_s_u,
            resid_wall_unmod = resid_w_u,
            resid_vol_unmod = resid_v_u,
            resid_rough_mod = resid_rough_mod,
            resid_scat_mod = resid_scat_mod_r,
        ))
    end

    # 2. Polarization sensitivity check: radial (e_r) vs azimuthal (e_theta) body forcing
    at304, _ = v2_state(local_pencil(Zg, DS_CENTER, DS_NT, OMEGA_LAB), Zg, ALPHA_SEED)
    carrier_dir = real(at304)

    mod_rhs_t, _, _ = ds_scatter_rhs(Zg, R, inc_t, rough_mod, h_mod, nf, nh)
    qt_mod_t, resid_scat_mod_t = ie_solve(tF, op_t, mod_rhs_t, "scat mod e_theta")
    ext_mod_t = ds_extract_all(qt_mod_t, Zg, R, sections, fold)
    A_scat_mod_t_400 = abs(ds_window_mean(DS_RADII, ext_mod_t.adj, 396.0, 420.0))

    qd_r, resid_dir_r = ie_solve(tF, op_t, ds_direct_rhs_dir(Zg, R, carrier_dir, :radial), "direct e_r")
    qd_t, resid_dir_t = ie_solve(tF, op_t, ds_direct_rhs_dir(Zg, R, carrier_dir, :azimuthal), "direct e_theta")
    ext_dir_r = ds_extract_all(qd_r, Zg, R, sections, fold)
    ext_dir_t = ds_extract_all(qd_t, Zg, R, sections, fold)
    A_dir_r_360 = abs(ds_window_mean(DS_RADII, ext_dir_r.adj, 360.0, 384.0))
    A_dir_t_360 = abs(ds_window_mean(DS_RADII, ext_dir_t.adj, 360.0, 384.0))

    vd_r = velocity_field(qd_r, Zg, R)
    vd_t = velocity_field(qd_t, Zg, R)

    pol_rows = NamedTuple[]
    zeta_s, _ = ds_stator_edge(inc_r, Zg, R, base, DS_CENTER)
    for (label, inc_v, dir_v, A_dir_val, A_scat_val, res_d, res_i, res_s) in (
        ("e_r", inc_r, vd_r, A_dir_r_360, A_scat_mod_400, resid_dir_r, resid_inc_r, resid_scat_mod_r),
        ("e_theta", inc_t, vd_t, A_dir_t_360, A_scat_mod_t_400, resid_dir_t, resid_inc_t, resid_scat_mod_t),
    )
        _, ud_tup = ds_stator_edge(dir_v, Zg, R, base, DS_CENTER)
        _, ui_tup = ds_stator_edge(inc_v, Zg, R, base, DS_CENTER)
        Us_dir = hypot(abs(ud_tup[1]), abs(ud_tup[2]))
        Us_inc = hypot(abs(ui_tup[1]), abs(ui_tup[2]))
        Us_dir_rms = ds_stator_edge_band_rms(dir_v, Zg, R, zeta_s)
        Us_inc_rms = ds_stator_edge_band_rms(inc_v, Zg, R, zeta_s)
        Us_ratio = Us_inc / Us_dir
        Us_rms_ratio = Us_inc_rms / Us_dir_rms
        hstar_f = DS_ROUGH_HEIGHT * (A_dir_val / A_scat_val)
        hstar_U = hstar_f * Us_ratio
        hstar_U_rms = hstar_f * Us_rms_ratio
        @printf("Polarization %-7s: A_dir=%.4e A_scat=%.4e | Us_dir=%.4e Us_inc=%.4e (ratio=%.3f, rms=%.3f) | h*_f=%.3e h*_U=%.3e\n",
                label, A_dir_val, A_scat_val, Us_dir, Us_inc, Us_ratio, Us_rms_ratio, hstar_f, hstar_U)
        push!(pol_rows, (
            re = re, nf = nf, polarization = label,
            A_dir_n64 = A_dir_val, A_scat_400 = A_scat_val,
            Us_dir = Us_dir, Us_inc = Us_inc, Us_ratio = Us_ratio,
            Us_dir_rms = Us_dir_rms, Us_inc_rms = Us_inc_rms, Us_rms_ratio = Us_rms_ratio,
            hstar_f = hstar_f, hstar_U = hstar_U, hstar_U_rms = hstar_U_rms,
            resid_dir = res_d, resid_inc = res_i, resid_scat = res_s,
        ))
    end
    pol_ratio = pol_rows[2].hstar_U / pol_rows[1].hstar_U
    @printf("Polarization h*_U(e_theta) / h*_U(e_r) = %.3f (h*_f ratio = %.3f)\n",
            pol_ratio, pol_rows[2].hstar_f / pol_rows[1].hstar_f)

    return spot_rows, pol_rows
end

"""
    rc_width_heights(c, row)

Evaluate both `Wf -> Inf` (`*_flat`) and `Wf = 12 delta` (`*_wf12`) overlap factors and physical critical heights (`h_array`, `h_3d`).
"""
function rc_width_heights(c, row)
    nh = DS_NT - row.nf
    beta_h = nh / DS_CENTER
    eta_flat = rc_eta_flat(c, row.kappa)
    eta_wf12 = rc_eta_conv(c, row.kappa)
    proj_3d = (sqrt(2 * pi) * DS_CENTER / c) * exp(0.5 * (beta_h * c)^2)

    h_arr_U_flat = 2.0 * row.hstar_U / eta_flat
    h_arr_U_wf12 = 2.0 * row.hstar_U / eta_wf12
    h_arr_f_flat = 2.0 * row.hstar_f / eta_flat
    h_arr_f_wf12 = 2.0 * row.hstar_f / eta_wf12

    h_3d_U_flat = (row.hstar_U / eta_flat) * proj_3d
    h_3d_U_wf12 = (row.hstar_U / eta_wf12) * proj_3d
    h_3d_f_flat = (row.hstar_f / eta_flat) * proj_3d
    h_3d_f_wf12 = (row.hstar_f / eta_wf12) * proj_3d
    return (; eta_flat, eta_wf12, beta_h,
            h_arr_U_flat, h_arr_U_wf12, h_arr_f_flat, h_arr_f_wf12,
            h_3d_U_flat, h_3d_U_wf12, h_3d_f_flat, h_3d_f_wf12)
end

function rc_write_csv(path, headers, rows)
    open(path, "w") do io
        println(io, join(headers, ','))
        for r in rows
            vals = [getproperty(r, Symbol(h)) for h in headers]
            println(io, join(string.(vals), ','))
        end
    end
end

function rc_main(args=ARGS)
    mkpath(RC_OUT)

    direct_conv = rc_load_direct_converged()
    scat_ref = rc_load_refined_summary()

    # 1. Stator-edge velocity scaling (single-station r=304 and [292,316] band-RMS)
    scaling_rows = rc_compute_stator_scaling(direct_conv, scat_ref)
    rc_write_csv(
        joinpath(RC_OUT, "stator_edge_scaling.csv"),
        ["re", "nf", "carrier_dir", "alpha_target", "kappa", "zeta_s", "edge_dist_s",
         "Us_dir", "Us_inc", "Us_ratio", "Us_dir_rms", "Us_inc_rms", "Us_rms_ratio",
         "Us_dir_max", "Us_inc_max", "Us_max_ratio", "dir_N64_N96_rel",
         "A_dir", "A_scat", "hstar_f", "hstar_U", "hstar_U_rms", "resid_dir", "resid_inc"],
        scaling_rows,
    )

    # 2. Multi-width 2D HLNS unmodulated bump checks (c=1.5, 3.0, 6.0) + polarization check
    spot_rows, pol_rows = rc_spot_checks_and_polarization(scat_ref, direct_conv)
    rc_write_csv(
        joinpath(RC_OUT, "bump_spot_check.csv"),
        ["re", "nf", "nh", "c", "kappa_ref",
         "A_scat_unmod", "A_fit_unmod", "A_wall_unmod", "A_vol_unmod", "mismatch_400",
         "A_scat_unmod_360", "mismatch_360", "A_scat_mod_ref", "A_scat_mod_check",
         "ratio_hlns", "eta_wf12", "eta_flat", "factor_wf12", "factor_flat",
         "resid_inc", "resid_rough_unmod", "resid_scat_unmod",
         "resid_wall_unmod", "resid_vol_unmod", "resid_rough_mod", "resid_scat_mod"],
        spot_rows,
    )
    rc_write_csv(
        joinpath(RC_OUT, "polarization_check.csv"),
        ["re", "nf", "polarization", "A_dir_n64", "A_scat_400",
         "Us_dir", "Us_inc", "Us_ratio", "Us_dir_rms", "Us_inc_rms", "Us_rms_ratio",
         "hstar_f", "hstar_U", "hstar_U_rms", "resid_dir", "resid_inc", "resid_scat"],
        pol_rows,
    )

    # 3. Width sweep restricted to validated compact domain c in 0.5:0.25:8.0
    sweep_rows = NamedTuple[]
    opt_rows = NamedTuple[]
    c_grid = 0.5:0.25:8.0
    c_fine = 0.5:0.01:8.0

    for row in scaling_rows
        for c in c_grid
            v = rc_width_heights(c, row)
            push!(sweep_rows, (
                re = row.re,
                nf = row.nf,
                c = Float64(c),
                eta_flat = v.eta_flat,
                eta_wf12 = v.eta_wf12,
                h_array_U_flat = v.h_arr_U_flat,
                h_array_U_wf12 = v.h_arr_U_wf12,
                h_array_U_flat_um = v.h_arr_U_flat * RC_DELTA_UM,
                h_array_U_wf12_um = v.h_arr_U_wf12 * RC_DELTA_UM,
                h_array_f_flat = v.h_arr_f_flat,
                h_3d_U_flat = v.h_3d_U_flat,
                h_3d_U_wf12 = v.h_3d_U_wf12,
                h_3d_U_flat_um = v.h_3d_U_flat * RC_DELTA_UM,
                h_3d_U_wf12_um = v.h_3d_U_wf12 * RC_DELTA_UM,
                h_3d_f_flat = v.h_3d_f_flat,
            ))
        end

        vals_fine = [rc_width_heights(c, row) for c in c_fine]
        i_arr_fl = argmin([v.h_arr_U_flat for v in vals_fine])
        i_3d_fl = argmin([v.h_3d_U_flat for v in vals_fine])
        i_arr_12 = argmin([v.h_arr_U_wf12 for v in vals_fine])
        i_3d_12 = argmin([v.h_3d_U_wf12 for v in vals_fine])

        v_arr_fl = vals_fine[i_arr_fl]
        v_3d_fl = vals_fine[i_3d_fl]
        v_arr_12 = vals_fine[i_arr_12]
        v_3d_12 = vals_fine[i_3d_12]
        v_c3 = rc_width_heights(3.0, row)

        @printf("Optima (Wf=Inf) Re=%d nf=%3d: array c_opt=%.2f (%.3f um), 3D c_opt=%.2f (%.2f um)\n",
                row.re, row.nf,
                Float64(c_fine[i_arr_fl]), v_arr_fl.h_arr_U_flat * RC_DELTA_UM,
                Float64(c_fine[i_3d_fl]), v_3d_fl.h_3d_U_flat * RC_DELTA_UM)

        push!(opt_rows, (
            re = row.re,
            nf = row.nf,
            nh = DS_NT - row.nf,
            beta_h = v_c3.beta_h,
            c_arr_opt_flat = Float64(c_fine[i_arr_fl]),
            h_arr_opt_U_flat = v_arr_fl.h_arr_U_flat,
            h_arr_opt_U_flat_um = v_arr_fl.h_arr_U_flat * RC_DELTA_UM,
            c_3d_opt_flat = Float64(c_fine[i_3d_fl]),
            h_3d_opt_U_flat = v_3d_fl.h_3d_U_flat,
            h_3d_opt_U_flat_um = v_3d_fl.h_3d_U_flat * RC_DELTA_UM,
            c_arr_opt_wf12 = Float64(c_fine[i_arr_12]),
            h_arr_opt_U_wf12 = v_arr_12.h_arr_U_wf12,
            h_arr_opt_U_wf12_um = v_arr_12.h_arr_U_wf12 * RC_DELTA_UM,
            c_3d_opt_wf12 = Float64(c_fine[i_3d_12]),
            h_3d_opt_U_wf12 = v_3d_12.h_3d_U_wf12,
            h_3d_opt_U_wf12_um = v_3d_12.h_3d_U_wf12 * RC_DELTA_UM,
            h_arr_c3_U_flat = v_c3.h_arr_U_flat,
            h_arr_c3_U_flat_um = v_c3.h_arr_U_flat * RC_DELTA_UM,
            h_arr_c3_U_wf12 = v_c3.h_arr_U_wf12,
            h_arr_c3_U_wf12_um = v_c3.h_arr_U_wf12 * RC_DELTA_UM,
            h_3d_c3_U_flat = v_c3.h_3d_U_flat,
            h_3d_c3_U_flat_um = v_c3.h_3d_U_flat * RC_DELTA_UM,
        ))
    end

    rc_write_csv(
        joinpath(RC_OUT, "width_conversion.csv"),
        ["re", "nf", "c", "eta_flat", "eta_wf12",
         "h_array_U_flat", "h_array_U_wf12", "h_array_U_flat_um", "h_array_U_wf12_um", "h_array_f_flat",
         "h_3d_U_flat", "h_3d_U_wf12", "h_3d_U_flat_um", "h_3d_U_wf12_um", "h_3d_f_flat"],
        sweep_rows,
    )
        rc_write_csv(
        joinpath(RC_OUT, "optimal_widths.csv"),
        ["re", "nf", "nh", "beta_h",
         "c_arr_opt_flat", "h_arr_opt_U_flat", "h_arr_opt_U_flat_um",
         "c_3d_opt_flat", "h_3d_opt_U_flat", "h_3d_opt_U_flat_um",
         "c_arr_opt_wf12", "h_arr_opt_U_wf12", "h_arr_opt_U_wf12_um",
         "c_3d_opt_wf12", "h_3d_opt_U_wf12", "h_3d_opt_U_wf12_um",
         "h_arr_c3_U_flat", "h_arr_c3_U_flat_um", "h_arr_c3_U_wf12", "h_arr_c3_U_wf12_um",
         "h_3d_c3_U_flat", "h_3d_c3_U_flat_um"],
        opt_rows,
    )
    rc_spot_checks_re2000(scat_ref)
    rc_inertial_closure()
    println("Wrote updated closure CSVs to $RC_OUT")
end

"""
    rc_spot_checks_re2000(scat_ref)

Evaluate unmodulated (`kappa_mod=0`) 2D HLNS Gaussian bump scattering at wide gap `Re_h=2000, n_f=-8`
across `c = (1.5, 3.0, 6.0) delta` on `N=72, dr=0.5, r in [180, 550]` (sequentially factoring one operator
at a time to minimize peak RAM), and measure local arriving wavenumber `alpha_arr` and envelope half-width `W_eff`.
"""
function rc_spot_checks_re2000(scat_ref=rc_load_refined_summary())
    re = 2000
    nf = -8
    nh = DS_NT - nf # 24
    base = cavity_baseflow(re)
    Zg = zgrid(base, 72)
    R = rops(180.0, 0.5; outer=550.0)
    sig = sponge_profile(R; inner_width=40.0, inner_strength=4.0,
                         outer_width=30.0, outer_strength=4.0)
    sections = ds_sections(Zg, R; radii=DS_RADII)
    fold = ds_fold_factor(sections)
    ref = scat_ref[(re, nf)]
    i400 = findfirst(==(400.0), DS_RADII)

    # Step 1: Incident field (factor -> solve -> free)
    op_in, iF = ie_factored_operator(Zg, R, nf, DS_OM, sig)
    qi_r, resid_inc = ie_solve(iF, op_in, v2_source_rhs(Zg, R, :radial, DS_D1; n_em=nf, alpha_em=DS_CARRIER), "inc e_r Re=2000 nf=-8")
    inc_r = velocity_field(qi_r, Zg, R)
    op_in = nothing; iF = nothing; qi_r = nothing; GC.gc()

    # Step 2: Roughness wakes for modulated ref + 3 unmodulated widths (factor -> solve -> free)
    op_h, hF = ie_factored_operator(Zg, R, nh, 0.0, sig)
    h_mod = ds_rough_height(R, ref.kappa)
    qh_mod, resid_rm = ie_solve(hF, op_h, ds_rough_rhs(Zg, R, h_mod), "rough mod Re=2000")
    rough_mod = velocity_field(qh_mod, Zg, R)
    mod_rhs, _, _ = ds_scatter_rhs(Zg, R, inc_r, rough_mod, h_mod, nf, nh)
    qh_mod = nothing; rough_mod = nothing

    unmod_rhs_list = NamedTuple[]
    for c_val in RC_SPOT_WIDTHS
        h_u = DS_ROUGH_HEIGHT .* exp.(-0.5 .* ((R.r .- DS_CENTER) ./ c_val) .^ 2) .+ 0im
        qh_u, res_ru = ie_solve(hF, op_h, ds_rough_rhs(Zg, R, h_u), "rough unmod Re=2000 c=$c_val")
        ru = velocity_field(qh_u, Zg, R)
        tot_rhs, wall_rhs, vol_rhs = ds_scatter_rhs(Zg, R, inc_r, ru, h_u, nf, nh)
        push!(unmod_rhs_list, (; c_val=Float64(c_val), tot_rhs, wall_rhs, vol_rhs, res_ru))
    end
    op_h = nothing; hF = nothing; inc_r = nothing; GC.gc()

    # Step 3: Scattered target solves (factor -> solve -> free)
    op_t, tF = ie_factored_operator(Zg, R, DS_NT, DS_OM, sig)
    qt_mod, resid_sm = ie_solve(tF, op_t, mod_rhs, "scat mod Re=2000")
    ext_mod = ds_extract_all(qt_mod, Zg, R, sections, fold)
    A_mod_400 = abs(ds_window_mean(DS_RADII, ext_mod.adj, 396.0, 420.0))

    rows = NamedTuple[]
    for item in unmod_rhs_list
        c_val = item.c_val
        qt_tot, res_su = ie_solve(tF, op_t, item.tot_rhs, "scat unmod Re=2000 c=$c_val")
        qt_wall, _ = ie_solve(tF, op_t, item.wall_rhs, "wall unmod Re=2000 c=$c_val")
        qt_vol, _  = ie_solve(tF, op_t, item.vol_rhs, "vol unmod Re=2000 c=$c_val")
        ext_tot  = ds_extract_all(qt_tot, Zg, R, sections, fold)
        ext_wall = ds_extract_all(qt_wall, Zg, R, sections, fold)
        ext_vol  = ds_extract_all(qt_vol, Zg, R, sections, fold)

        A_u = abs(ds_window_mean(DS_RADII, ext_tot.adj, 396.0, 420.0))
        A_f = abs(ds_window_mean(DS_RADII, ext_tot.fit, 396.0, 420.0))
        A_w = abs(ds_window_mean(DS_RADII, ext_wall.adj, 396.0, 420.0))
        A_v = abs(ds_window_mean(DS_RADII, ext_vol.adj, 396.0, 420.0))
        ratio_hlns = A_u / A_mod_400
        eta_wf12 = rc_eta_conv(c_val, ref.kappa)
        eta_flat = rc_eta_flat(c_val, ref.kappa)
        @printf("Re=2000 Spot c=%.1f: A=%.5e (fit=%.5e, mm400=%.3f) | ratio=%.5f vs eta_flat=%.5f (%.1f%%), eta_wf12=%.5f\n",
                c_val, A_u, A_f, ext_tot.mismatch[i400], ratio_hlns, eta_flat, 100*abs(ratio_hlns-eta_flat)/eta_flat, eta_wf12)
        push!(rows, (
            re=re, nf=nf, nh=nh, c=c_val, kappa_ref=ref.kappa,
            A_scat_unmod=A_u, A_fit_unmod=A_f, A_wall_unmod=A_w, A_vol_unmod=A_v,
            mismatch_400=ext_tot.mismatch[i400], A_scat_mod_check=A_mod_400,
            ratio_hlns=ratio_hlns, eta_wf12=eta_wf12, eta_flat=eta_flat,
            resid_inc=resid_inc, resid_rough_unmod=item.res_ru, resid_scat_unmod=res_su,
        ))
    end
    op_t = nothing; tF = nothing; GC.gc()
    rc_write_csv(
        joinpath(RC_OUT, "bump_spot_check_re2000.csv"),
        ["re", "nf", "nh", "c", "kappa_ref",
         "A_scat_unmod", "A_fit_unmod", "A_wall_unmod", "A_vol_unmod", "mismatch_400", "A_scat_mod_check",
         "ratio_hlns", "eta_wf12", "eta_flat", "resid_inc", "resid_rough_unmod", "resid_scat_unmod"],
        rows,
    )
    return rows
end

"""
    rc_inertial_closure()

Reproducibly generate `results/hlns_roughness_closure/inertial_closure_nf-11.csv` from saved audit CSVs
(`st_andrews_ray_scan.csv`, `inertial_ray_alignment.csv`, `stator_edge_scaling.csv`) and exact 2D HLNS stator-edge solves.
"""
function rc_inertial_closure()
    # Read converged Us_dir (N=72/96) and kappa from stator_edge_scaling.csv
    sc_lines = readlines(joinpath(RC_OUT, "stator_edge_scaling.csv"))
    shdr = split(strip(sc_lines[1]), ','); scol = Dict(h => i for (i, h) in enumerate(shdr))
    us_dir12_map = Dict{Int,Float64}(); kappa_map = Dict{Int,Float64}()
    for l in sc_lines[2:end]
        isempty(strip(l)) && continue
        f = split(strip(l), ',')
        re = parse(Int, f[scol["re"]])
        if parse(Int, f[scol["nf"]]) == -8
            us_dir12_map[re] = parse(Float64, f[scol["Us_dir"]])
            kappa_map[re] = parse(Float64, f[scol["kappa"]])
        end
    end

    # Select optimal ray-aligned source radius automatically by minimum hstar per Re_h
    ray_hstar = Dict{Int,Tuple{Float64,Float64}}()
    rlines = readlines(joinpath(@__DIR__, "results", "jfm_audit_supplements", "st_andrews_ray_scan.csv"))
    rhdr = split(strip(rlines[1]), ','); rcol = Dict(h => i for (i, h) in enumerate(rhdr))
    for l in rlines[2:end]
        isempty(strip(l)) && continue
        f = split(strip(l), ',')
        re = parse(Int, f[rcol["re"]]); rs = parse(Float64, f[rcol["rs"]]); hs = parse(Float64, f[rcol["hstar"]])
        if !haskey(ray_hstar, re) || hs < ray_hstar[re][2]
            ray_hstar[re] = (rs, hs)
        end
    end

    ring_hstar = Dict{Int,Float64}()
    ilines = readlines(joinpath(@__DIR__, "results", "jfm_audit_supplements", "inertial_ray_alignment.csv"))
    ihdr = split(strip(ilines[1]), ','); icol = Dict(h => i for (i, h) in enumerate(ihdr))
    for l in ilines[2:end]
        isempty(strip(l)) && continue
        f = split(strip(l), ',')
        re = parse(Int, f[icol["re"]]); nf = parse(Int, f[icol["nf"]]); cfg = f[icol["config"]]
        if nf == -11 && cfg == "extended_ring_Wf45"
            ring_hstar[re] = parse(Float64, f[icol["hstar_432_456"]])
        end
    end

    R = rops(230.0, 0.5; outer=430.0)
    sig = sponge_profile(R; inner_width=30.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
    rows = NamedTuple[]
    for re in (1000, 2000)
        base = cavity_baseflow(re)
        Zg = zgrid(base, 64)
        at304, _ = v2_state(local_pencil(Zg, DS_CENTER, DS_NT, OMEGA_LAB), Zg, ALPHA_SEED)
        carrier_dir = real(at304)

        op_dir, dF = ie_factored_operator(Zg, R, DS_NT, DS_OM, sig)
        qd12, _ = ie_solve(dF, op_dir, first(nl_stator_rhs_2d(Zg, R; r0=304.0, W_f=12.0, n_em=DS_NT, alpha_em=carrier_dir)), "dir12")
        qd45, _ = ie_solve(dF, op_dir, first(nl_stator_rhs_2d(Zg, R; r0=304.0, W_f=45.0, n_em=DS_NT, alpha_em=carrier_dir)), "dir45")
        vd12 = velocity_field(qd12, Zg, R); vd45 = velocity_field(qd45, Zg, R)
        _, ud12 = ds_stator_edge(vd12, Zg, R, base, 304.0)
        _, ud45 = ds_stator_edge(vd45, Zg, R, base, 304.0)
        us_dir12_n64 = hypot(abs(ud12[1]), abs(ud12[2]))
        us_dir45_n64 = hypot(abs(ud45[1]), abs(ud45[2]))
        # Apply N=96/64 refinement ratio from stator_edge_scaling.csv for consistency
        us_dir12 = us_dir12_map[re]
        us_dir45 = us_dir45_n64 * (us_dir12 / us_dir12_n64)
        op_dir = nothing; dF = nothing; qd12 = nothing; qd45 = nothing; vd12 = nothing; vd45 = nothing; GC.gc()

        rs_al, hNL_al = ray_hstar[re]
        hNL_45 = ring_hstar[re]
        op_in, iF = ie_factored_operator(Zg, R, -11, DS_OM, sig)
        qial, _ = ie_solve(iF, op_in, first(nl_stator_rhs_2d(Zg, R; r0=rs_al, W_f=12.0, n_em=-11, alpha_em=DS_CARRIER)), "inc_al")
        qi45, _ = ie_solve(iF, op_in, first(nl_stator_rhs_2d(Zg, R; r0=304.0, W_f=45.0, n_em=-11, alpha_em=DS_CARRIER)), "inc45")
        vial = velocity_field(qial, Zg, R); vi45 = velocity_field(qi45, Zg, R)
        _, uial = ds_stator_edge(vial, Zg, R, base, rs_al)
        _, ui45 = ds_stator_edge(vi45, Zg, R, base, 304.0)
        us_inc_al = hypot(abs(uial[1]), abs(uial[2]))
        us_inc45  = hypot(abs(ui45[1]), abs(ui45[2]))
        op_in = nothing; iF = nothing; qial = nothing; qi45 = nothing; vial = nothing; vi45 = nothing; GC.gc()

        nh = 27
        beta_h = nh / DS_CENTER
        kap = kappa_map[re]
        c_arr = 1.0 / kap
        eta_arr = rc_eta_flat(c_arr, kap)
        eta_c3  = rc_eta_flat(3.0, kap)
        c_3d = sqrt(2.0 / (kap^2 + beta_h^2))
        eta_3d = rc_eta_flat(c_3d, kap)
        proj_3d = (sqrt(2 * pi) * DS_CENTER / c_3d) * exp(0.5 * (beta_h * c_3d)^2)

        for (cfg, wf, rs_v, usd, usi, hNL) in (
            ("ray_aligned_Wf12", 12.0, rs_al, us_dir12, us_inc_al, hNL_al),
            ("extended_ring_Wf45", 45.0, 304.0, us_dir45, us_inc45, hNL_45),
        )
            ratio = usi / usd
            hU = hNL * ratio
            h_arr_opt = 2.0 * hU / eta_arr
            h_arr_c3  = 2.0 * hU / eta_c3
            h_3d_opt  = (hU / eta_3d) * proj_3d
            push!(rows, (
                re=re, nf=-11, nh=nh, config=cfg, wf=wf, rs=rs_v,
                Us_dir=usd, Us_inc=usi, Us_ratio=ratio, hstar_NL=hNL, hstar_U=hU,
                c_arr_opt_flat=c_arr, h_arr_opt_U_flat=h_arr_opt, h_arr_c3_U_flat=h_arr_c3,
                c_3d_opt_flat=c_3d, h_3d_opt_U_flat=h_3d_opt,
                h_3d_NL_flat_um=(h_3d_opt / ratio) * RC_DELTA_UM,
                h_3d_Rs10_flat_um=(h_3d_opt / 10.0) * RC_DELTA_UM,
            ))
        end
    end
    # Sort to keep ray_aligned_Wf12 first, then extended_ring_Wf45
    sort!(rows, by = r -> (r.config == "ray_aligned_Wf12" ? 0 : 1, r.re))
    rc_write_csv(
        joinpath(RC_OUT, "inertial_closure_nf-11.csv"),
        ["re", "nf", "nh", "config", "wf", "rs", "Us_dir", "Us_inc", "Us_ratio", "hstar_NL", "hstar_U",
         "c_arr_opt_flat", "h_arr_opt_U_flat", "h_arr_c3_U_flat", "c_3d_opt_flat", "h_3d_opt_U_flat",
         "h_3d_NL_flat_um", "h_3d_Rs10_flat_um"],
        rows,
    )
    println("Wrote reproducibly generated inertial_closure_nf-11.csv")
    return rows
end

if abspath(PROGRAM_FILE) == @__FILE__
    if "--supplements-only" in ARGS
        rc_spot_checks_re2000()
        rc_inertial_closure()
    else
        rc_main()
    end
end
