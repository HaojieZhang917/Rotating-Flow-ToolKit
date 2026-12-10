using LinearAlgebra
using Printf
using Statistics

include(joinpath(@__DIR__, "compute_hlns_roughness_closure.jl"))

const DENSE_WIDTHS = (0.75, 1.00, 1.25, 1.50, 2.00, 2.54, 3.00, 3.50, 4.00, 4.50, 5.00, 6.00)
const DENSE_WFS    = (12.0, 45.0)
const DENSE_NZ     = 72

"""
    eta_core_filtered(c, alpha_I, kappa_ref, K, Hc; Wf=12.0, W0=10.0, alpha0=0.10, r0=304.0, nf=-8, om=8.0)

Zero-parameter analytical scattering efficiency ratio comparing an unmodulated Gaussian bump
of half-width `c` against the modulated reference probe (`W0`, `kappa_ref`), accounting for
Poincare core low-pass filtering `sech(m(alpha) * Hc)` acting on the incident stator wavepacket
of radial width `Wf`. Returns `(eta_core, alpha_arr_peak)`.
"""
function eta_core_filtered(c::Real, alpha_I::Real, kappa_ref::Real, K::Real, Hc::Real;
                           Wf::Real=12.0, W0::Real=10.0, alpha0::Real=0.10,
                           r0::Real=304.0, nf::Int=-8, om::Real=8.0)
    alphas = range(-0.5, 0.7; length=12001)
    da = step(alphas)
    sig_eff = om + nf * (1.0 - K)
    fac_m = abs(sig_eff) / sqrt(sig_eff^2 - 4.0 * K^2)
    beta_f = nf / r0

    spec_arr = Vector{Float64}(undef, length(alphas))
    i_mod = Vector{Float64}(undef, length(alphas))
    i_unm = Vector{Float64}(undef, length(alphas))
    @inbounds for i in eachindex(alphas)
        a = alphas[i]
        m = hypot(a, beta_f) * fac_m
        sa = exp(-0.5 * Wf^2 * (a - alpha0)^2) / cosh(m * Hc)
        spec_arr[i] = sa
        k_need = alpha_I - a
        i_mod[i] = sa * W0 * exp(-0.5 * W0^2 * (k_need - kappa_ref)^2)
        i_unm[i] = sa * c  * exp(-0.5 * c^2  * k_need^2)
    end

    trapz(v) = (sum(v) - 0.5 * (v[1] + v[end])) * da
    eta_c = trapz(i_unm) / trapz(i_mod)
    alpha_arr_pk = alphas[argmax(spec_arr)]
    return eta_c, alpha_arr_pk
end

function dense_reclaim!()
    GC.gc(true)
    ccall(:malloc_trim, Cint, (Csize_t,), 0)
end

function run_dense_scan()
    nf = -8
    nh = DS_NT - nf # 24
    i400 = findfirst(==(400.0), DS_RADII)
    scan_rows = NamedTuple[]
    curve_rows = NamedTuple[]

    for re in (1000, 2000)
        @printf("\n================ Running dense width scan: Re_h = %d (Nz = %d) ================\n", re, DENSE_NZ)
        flush(stdout)
        base = cavity_baseflow(Float64(re); N=300)
        Zg = zgrid(base, DENSE_NZ)
        R = rops(180.0, 0.5; outer=550.0)
        sig = sponge_profile(R; inner_width=40.0, inner_strength=4.0,
                             outer_width=30.0, outer_strength=4.0)
        sections = ds_sections(Zg, R; radii=DS_RADII)
        fold = ds_fold_factor(sections)

        at304, _ = v2_state(local_pencil(Zg, DS_CENTER, DS_NT, OMEGA_LAB), Zg, ALPHA_SEED)
        alpha_I = real(at304)
        kappa_ref = alpha_I - DS_CARRIER
        K = bary_interp(base.z, base.G, 0.5)
        edges = ie_layer_edges(base)
        Hc = (edges[2] - edges[1]) * Zg.Z
        @printf("Re_h=%d: alpha_I=%.5f, kappa_ref=%.5f, K=%.4f, Hc=%.2f\n",
                re, alpha_I, kappa_ref, K, Hc)
        flush(stdout)

        # Fine theory curves c in [0.50, 8.00]
        for c_fine in 0.50:0.05:8.00
            ef = rc_eta_flat(c_fine, kappa_ref)
            ec12, _ = eta_core_filtered(c_fine, alpha_I, kappa_ref, K, Hc; Wf=12.0)
            ec45, _ = eta_core_filtered(c_fine, alpha_I, kappa_ref, K, Hc; Wf=45.0)
            push!(curve_rows, (re=re, c=round(c_fine; digits=3), eta_flat=ef, eta_core_wf12=ec12, eta_core_wf45=ec45))
        end

        # Stage A: Factor incident operator once, solve Wf = 12 and Wf = 45, then free
        op_in, iF = ie_factored_operator(Zg, R, nf, DS_OM, sig)
        inc_fields = Dict{Float64,Any}()
        for wf in DENSE_WFS
            qi, res_i = ie_solve(iF, op_in,
                v2_source_rhs(Zg, R, :radial, DS_D1; n_em=nf, alpha_em=DS_CARRIER, W_f=wf),
                "inc Re=$re nf=$nf Wf=$wf")
            inc_fields[wf] = velocity_field(qi, Zg, R)
            @printf("  incident Wf=%.0f solved (resid=%.2e)\n", wf, res_i)
        end
        op_in = nothing; iF = nothing; dense_reclaim!()

        # Stage B: Factor roughness operator once, assemble all modulated & unmodulated RHS vectors, then free
        op_h, hF = ie_factored_operator(Zg, R, nh, 0.0, sig)
        h_mod = ds_rough_height(R, kappa_ref)
        qh_mod, _ = ie_solve(hF, op_h, ds_rough_rhs(Zg, R, h_mod), "rough mod Re=$re")
        rough_mod = velocity_field(qh_mod, Zg, R)
        mod_rhs = Dict{Float64,Vector{ComplexF64}}()
        for wf in DENSE_WFS
            tot_m, _, _ = ds_scatter_rhs(Zg, R, inc_fields[wf], rough_mod, h_mod, nf, nh)
            mod_rhs[wf] = tot_m
        end
        qh_mod = nothing; rough_mod = nothing

        unmod_jobs = NamedTuple[]
        for c_val in DENSE_WIDTHS
            h_u = DS_ROUGH_HEIGHT .* exp.(-0.5 .* ((R.r .- DS_CENTER) ./ c_val) .^ 2) .+ 0im
            qh_u, res_h = ie_solve(hF, op_h, ds_rough_rhs(Zg, R, h_u), "rough Re=$re c=$c_val")
            rough_u = velocity_field(qh_u, Zg, R)
            for wf in DENSE_WFS
                tot_r, wall_r, vol_r = ds_scatter_rhs(Zg, R, inc_fields[wf], rough_u, h_u, nf, nh)
                push!(unmod_jobs, (; wf=Float64(wf), c_val=Float64(c_val), tot_r, wall_r, vol_r, res_h))
            end
            qh_u = nothing; rough_u = nothing
        end
        op_h = nothing; hF = nothing; empty!(inc_fields); dense_reclaim!()
        flush(stdout)

        # Stage C: Factor target operator once, solve all modulated refs + 24 unmodulated widths, then free
        op_t, tF = ie_factored_operator(Zg, R, DS_NT, DS_OM, sig)
        A_mod_map = Dict{Float64,Float64}()
        for wf in DENSE_WFS
            qt_m, res_m = ie_solve(tF, op_t, mod_rhs[wf], "scat mod Re=$re Wf=$wf")
            ext_m = ds_extract_all(qt_m, Zg, R, sections, fold)
            A_mod_map[wf] = abs(ds_window_mean(DS_RADII, ext_m.adj, 396.0, 420.0))
            @printf("  mod ref Wf=%.0f: A_mod=%.5e (resid=%.2e)\n", wf, A_mod_map[wf], res_m)
        end
        empty!(mod_rhs)

        for job in unmod_jobs
            wf = job.wf
            c_val = job.c_val
            qt_tot, res_t = ie_solve(tF, op_t, job.tot_r, "scat tot Re=$re Wf=$wf c=$c_val")
            qt_wall, _    = ie_solve(tF, op_t, job.wall_r, "scat wall Re=$re Wf=$wf c=$c_val")
            qt_vol, _     = ie_solve(tF, op_t, job.vol_r, "scat vol Re=$re Wf=$wf c=$c_val")

            ext_tot  = ds_extract_all(qt_tot, Zg, R, sections, fold)
            ext_wall = ds_extract_all(qt_wall, Zg, R, sections, fold)
            ext_vol  = ds_extract_all(qt_vol, Zg, R, sections, fold)

            A_u    = abs(ds_window_mean(DS_RADII, ext_tot.adj, 396.0, 420.0))
            A_fit  = abs(ds_window_mean(DS_RADII, ext_tot.fit, 396.0, 420.0))
            A_wall = abs(ds_window_mean(DS_RADII, ext_wall.adj, 396.0, 420.0))
            A_vol  = abs(ds_window_mean(DS_RADII, ext_vol.adj, 396.0, 420.0))
            vow    = A_vol / A_wall
            mm400  = ext_tot.mismatch[i400]

            A_mod = A_mod_map[wf]
            ratio = A_u / A_mod
            eta_c, alpha_arr_pk = eta_core_filtered(c_val, alpha_I, kappa_ref, K, Hc; Wf=wf)
            eta_f = rc_eta_flat(c_val, kappa_ref)
            rel_c = (ratio - eta_c) / eta_c
            rel_f = (ratio - eta_f) / eta_f

            @printf("  Re=%d Wf=%2.0f c=%4.2f: ratio=%.5f | eta_core=%.5f (%+5.1f%%) | eta_flat=%.5f (%+5.1f%%) | mm=%.3f\n",
                    re, wf, c_val, ratio, eta_c, 100*rel_c, eta_f, 100*rel_f, mm400)

            push!(scan_rows, (
                re=re, wf=wf, nf=nf, nh=nh, Nz=DENSE_NZ, c=c_val,
                kappa_ref=kappa_ref, alpha_arr_pred=alpha_arr_pk,
                A_scat_mod=A_mod, A_scat_unmod=A_u, A_fit_unmod=A_fit,
                mismatch_400=mm400, vol_over_wall=vow,
                ratio_hlns=ratio, eta_core=eta_c, eta_flat=eta_f,
                rel_diff_core=rel_c, rel_diff_flat=rel_f,
            ))
        end

        op_t = nothing; tF = nothing; empty!(unmod_jobs); dense_reclaim!()
        flush(stdout)
    end

    rc_write_csv(
        joinpath(RC_OUT, "bump_dense_scan.csv"),
        ["re", "wf", "nf", "nh", "Nz", "c", "kappa_ref", "alpha_arr_pred",
         "A_scat_mod", "A_scat_unmod", "A_fit_unmod", "mismatch_400", "vol_over_wall",
         "ratio_hlns", "eta_core", "eta_flat", "rel_diff_core", "rel_diff_flat"],
        scan_rows,
    )
    rc_write_csv(
        joinpath(RC_OUT, "bump_theory_curves.csv"),
        ["re", "c", "eta_flat", "eta_core_wf12", "eta_core_wf45"],
        curve_rows,
    )
    println("Wrote bump_dense_scan.csv and bump_theory_curves.csv to $RC_OUT")
end

run_dense_scan()
