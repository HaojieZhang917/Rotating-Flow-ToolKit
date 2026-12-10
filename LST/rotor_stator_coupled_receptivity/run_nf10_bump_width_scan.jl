using LinearAlgebra
using Printf
using Statistics

BLAS.set_num_threads(min(4, Sys.CPU_THREADS))

include(joinpath(@__DIR__, "compute_hlns_roughness_closure.jl"))

const NF10_WIDTHS = (0.75, 1.00, 1.25, 1.50, 2.00, 2.54, 3.00, 3.50, 4.00, 4.50, 5.00, 6.00)
const NF10_WFS    = (12.0, 45.0)
const NF10_NZ     = 72

function nf10_reclaim!()
    GC.gc(true)
    ccall(:malloc_trim, Cint, (Csize_t,), 0)
end

function run_nf10_width_scan()
    nf = -10
    nh = DS_NT - nf # 26
    i400 = findfirst(==(400.0), DS_RADII)
    scan_rows = NamedTuple[]

    for re in (1000, 2000)
        @printf("\n================ Running nf=-10 dense width scan: Re_h = %d (Nz = %d) ================\n", re, NF10_NZ)
        flush(stdout)
        base = cavity_baseflow(Float64(re); N=300)
        Zg = zgrid(base, NF10_NZ)
        R = rops(180.0, 0.5; outer=550.0)
        sig = sponge_profile(R; inner_width=40.0, inner_strength=4.0,
                             outer_width=30.0, outer_strength=4.0)
        sections = ds_sections(Zg, R; radii=DS_RADII)
        fold = ds_fold_factor(sections)

        at304, _ = v2_state(local_pencil(Zg, DS_CENTER, DS_NT, OMEGA_LAB), Zg, ALPHA_SEED)
        alpha_I = real(at304)
        kappa_ref = alpha_I - DS_CARRIER
        @printf("Re_h=%d: alpha_I=%.5f, kappa_ref=%.5f\n", re, alpha_I, kappa_ref)
        flush(stdout)

        # Stage A: Factor incident operator (nf=-10) once, solve Wf = 12 and Wf = 45, then free
        op_in, iF = ie_factored_operator(Zg, R, nf, DS_OM, sig)
        inc_fields = Dict{Float64,Any}()
        for wf in NF10_WFS
            qi, res_i = ie_solve(iF, op_in,
                v2_source_rhs(Zg, R, :radial, DS_D1; n_em=nf, alpha_em=DS_CARRIER, W_f=wf),
                "inc Re=$re nf=$nf Wf=$wf")
            inc_fields[wf] = velocity_field(qi, Zg, R)
            @printf("  incident Wf=%.0f solved (resid=%.2e)\n", wf, res_i)
        end
        op_in = nothing; iF = nothing; nf10_reclaim!()

        # Stage B: Factor roughness operator (nh=26) once, assemble all modulated & unmodulated RHS vectors
        op_h, hF = ie_factored_operator(Zg, R, nh, 0.0, sig)
        h_mod = ds_rough_height(R, kappa_ref)
        qh_mod, _ = ie_solve(hF, op_h, ds_rough_rhs(Zg, R, h_mod), "rough mod Re=$re nh=$nh")
        rough_mod = velocity_field(qh_mod, Zg, R)
        mod_rhs = Dict{Float64,Vector{ComplexF64}}()
        for wf in NF10_WFS
            tot_m, _, _ = ds_scatter_rhs(Zg, R, inc_fields[wf], rough_mod, h_mod, nf, nh)
            mod_rhs[wf] = tot_m
        end
        qh_mod = nothing; rough_mod = nothing

        unmod_jobs = NamedTuple[]
        for c_val in NF10_WIDTHS
            h_u = DS_ROUGH_HEIGHT .* exp.(-0.5 .* ((R.r .- DS_CENTER) ./ c_val) .^ 2) .+ 0im
            qh_u, res_h = ie_solve(hF, op_h, ds_rough_rhs(Zg, R, h_u), "rough Re=$re nh=$nh c=$c_val")
            rough_u = velocity_field(qh_u, Zg, R)
            for wf in NF10_WFS
                tot_r, wall_r, vol_r = ds_scatter_rhs(Zg, R, inc_fields[wf], rough_u, h_u, nf, nh)
                push!(unmod_jobs, (; wf=Float64(wf), c_val=Float64(c_val), tot_r, wall_r, vol_r, res_h))
            end
            qh_u = nothing; rough_u = nothing
        end
        op_h = nothing; hF = nothing; empty!(inc_fields); nf10_reclaim!()
        flush(stdout)

        # Stage C: Factor target operator (n_out=16) once, solve modulated refs + all unmodulated widths
        op_t, tF = ie_factored_operator(Zg, R, DS_NT, DS_OM, sig)
        A_mod_map = Dict{Float64,Float64}()
        for wf in NF10_WFS
            qt_m, res_m = ie_solve(tF, op_t, mod_rhs[wf], "scat mod Re=$re nf=$nf Wf=$wf")
            ext_m = ds_extract_all(qt_m, Zg, R, sections, fold)
            A_mod_map[wf] = abs(ds_window_mean(DS_RADII, ext_m.adj, 396.0, 420.0))
            @printf("  mod ref Wf=%.0f: A_mod=%.5e (resid=%.2e)\n", wf, A_mod_map[wf], res_m)
        end
        empty!(mod_rhs)

        for job in unmod_jobs
            wf = job.wf
            c_val = job.c_val
            qt_tot, _  = ie_solve(tF, op_t, job.tot_r, "scat tot Re=$re nf=$nf Wf=$wf c=$c_val")
            qt_wall, _ = ie_solve(tF, op_t, job.wall_r, "scat wall Re=$re nf=$nf Wf=$wf c=$c_val")
            qt_vol, _  = ie_solve(tF, op_t, job.vol_r, "scat vol Re=$re nf=$nf Wf=$wf c=$c_val")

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
            eta_f = rc_eta_flat(c_val, kappa_ref)
            rel_f = (ratio - eta_f) / eta_f

            @printf("  Re=%d nf=%d Wf=%2.0f c=%4.2f: A_u=%.4e | ratio=%.5f | eta_flat=%.5f (%+6.1f%%) | mm=%.3f\n",
                    re, nf, wf, c_val, A_u, ratio, eta_f, 100*rel_f, mm400)

            push!(scan_rows, (
                re=re, wf=wf, nf=nf, nh=nh, Nz=NF10_NZ, c=c_val,
                kappa_ref=kappa_ref,
                A_scat_mod=A_mod, A_scat_unmod=A_u, A_fit_unmod=A_fit,
                mismatch_400=mm400, vol_over_wall=vow,
                ratio_hlns=ratio, eta_flat=eta_f, rel_diff_flat=rel_f,
            ))
        end

        op_t = nothing; tF = nothing; empty!(unmod_jobs); nf10_reclaim!()
        flush(stdout)
    end

    out_csv = joinpath(RC_OUT, "bump_dense_scan_nf-10.csv")
    rc_write_csv(
        out_csv,
        ["re", "wf", "nf", "nh", "Nz", "c", "kappa_ref",
         "A_scat_mod", "A_scat_unmod", "A_fit_unmod", "mismatch_400", "vol_over_wall",
         "ratio_hlns", "eta_flat", "rel_diff_flat"],
        scan_rows,
    )
    println("Wrote $out_csv ($(length(scan_rows)) rows)")
end

run_nf10_width_scan()
