#!/usr/bin/env julia
# ==============================================================================
# run_re2000_nz_and_r0_audit.jl
# 补充审稿防御审计：
#   1) 宽盘隙 Re_h = 2000 散射路径轴向谱收敛检验 (N_z = 64, 72, 84, 96)
#      输出: results/jfm_audit_supplements/re2000_scattering_nz_convergence.csv
#   2) 粗糙元贴片偏置扫描 & 激励站同移扫描 r_0 in {290, 300, 304, 316, 330} delta
#      输出: results/jfm_audit_supplements/roughness_position_scan.csv
# ==============================================================================
include(joinpath(@__DIR__, "compute_hlns_direct_vs_scattering.jl"))

function run_re2000_nz_and_r0_audit()
    out_dir = joinpath(@__DIR__, "results", "jfm_audit_supplements")
    mkpath(out_dir)

    println("=== Part A: Re_h = 2000 scattering N_z convergence (nf=-8, [180, 550], dr=0.5) ===")
    R550 = rops(180.0, 0.5; outer=550.0)
    sig550 = sponge_profile(R550; inner_width=40.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
    base2000 = cavity_baseflow(2000.0; N=400)
    conv_dir2000 = 2.207931681998005e-9

    open(joinpath(out_dir, "re2000_scattering_nz_convergence.csv"), "w") do io
        println(io, "re,nf,Nz,dr,A_scat_396_420,A_fit_396_420,mm_400,hstar_NL,rel_to_prev")
        prev_A = NaN
        for Nz in (64, 72, 84, 96)
            Zg = zgrid(base2000, Nz)
            sections = ds_sections(Zg, R550; radii=DS_RADII)
            fold = ds_fold_factor(sections)
            at304, _ = v2_state(local_pencil(Zg, DS_CENTER, DS_NT, OMEGA_LAB), Zg, ALPHA_SEED)
            kap = real(at304) - DS_CARRIER
            h_mod = ds_rough_height(R550, kap)

            op_in, iF = ie_factored_operator(Zg, R550, -8, DS_OM, sig550)
            qi, _ = ie_solve(iF, op_in, v2_source_rhs(Zg, R550, :radial, DS_D1; n_em=-8, alpha_em=DS_CARRIER), "inc Nz=$Nz")
            inc = velocity_field(qi, Zg, R550)
            op_in = nothing; iF = nothing; qi = nothing; GC.gc()

            op_h, hF = ie_factored_operator(Zg, R550, 24, 0.0, sig550)
            qh, _ = ie_solve(hF, op_h, ds_rough_rhs(Zg, R550, h_mod), "rough Nz=$Nz")
            rough = velocity_field(qh, Zg, R550)
            tot_rhs, _, _ = ds_scatter_rhs(Zg, R550, inc, rough, h_mod, -8, 24)
            op_h = nothing; hF = nothing; qh = nothing; rough = nothing; inc = nothing; GC.gc()

            op_t, tF = ie_factored_operator(Zg, R550, DS_NT, DS_OM, sig550)
            qt, _ = ie_solve(tF, op_t, tot_rhs, "scat Nz=$Nz")
            ext = ds_extract_all(qt, Zg, R550, sections, fold)
            op_t = nothing; tF = nothing; qt = nothing; tot_rhs = nothing; GC.gc()

            A_adj = abs(ds_window_mean(DS_RADII, ext.adj, 396.0, 420.0))
            A_fit = abs(ds_window_mean(DS_RADII, ext.fit, 396.0, 420.0))
            i400 = findfirst(==(400.0), DS_RADII)
            mm400 = ext.mismatch[i400]
            hs = DS_ROUGH_HEIGHT * conv_dir2000 / A_adj
            rel = isnan(prev_A) ? 0.0 : abs(A_adj - prev_A) / A_adj
            prev_A = A_adj
            @printf("  Nz=%3d: A_scat=%.6e (fit=%.6e, mm=%.4f) h*_NL=%.4e rel_step=%.3f%%\n", Nz, A_adj, A_fit, mm400, hs, 100 * rel)
            println(io, join((2000, -8, Nz, 0.5, A_adj, A_fit, mm400, hs, rel), ","))
            flush(io)
        end
    end

    println("=== Part B: Roughness & co-moving station scan ===")
    open(joinpath(out_dir, "roughness_position_scan.csv"), "w") do io
        println(io, "mode,r0,A_dir_1000,A_scat_1000,hstar_1000,A_dir_2000,A_scat_2000,hstar_2000,gap_drop_ratio")
        res_map = Dict{Tuple{String,Float64,Int},Tuple{Float64,Float64,Float64}}()
        for (re, Nz_sc, Nz_dir) in ((1000, 64, 72), (2000, 72, 112))
            base = cavity_baseflow(Float64(re); N=400)
            Rd = rops(220.0, 0.5; outer=460.0)
            sigd = sponge_profile(Rd; inner_width=40.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
            Zgd = zgrid(base, Nz_dir)
            secd = ds_sections(Zgd, Rd; radii=348.0:1.0:420.0)
            foldd = ds_fold_factor(secd)
            rgridd = collect(348.0:1.0:420.0)
            op_td, tFd = ie_factored_operator(Zgd, Rd, DS_NT, DS_OM, sigd)
            dir_by_r0 = Dict{Float64,Float64}()
            for r0 in (290.0, 300.0, 304.0, 316.0, 330.0)
                atr, _ = v2_state(local_pencil(Zgd, r0, DS_NT, OMEGA_LAB), Zgd, ALPHA_SEED)
                qd, _ = ie_solve(tFd, op_td, first(nl_stator_rhs_2d(Zgd, Rd; r0=r0, W_f=12.0, n_em=DS_NT, alpha_em=real(atr))), "dir r0=$r0")
                extd = ds_extract_all(qd, Zgd, Rd, secd, foldd)
                wlo = max(360.0, r0 + 44.0); whi = wlo + 20.0
                dir_by_r0[r0] = abs(ds_window_mean(rgridd, extd.adj, wlo, whi))
            end
            op_td = nothing; tFd = nothing; GC.gc()

            Zg = zgrid(base, Nz_sc)
            sections = ds_sections(Zg, R550; radii=DS_RADII)
            fold = ds_fold_factor(sections)

            op_in, iF = ie_factored_operator(Zg, R550, -8, DS_OM, sig550)
            inc_by_rs = Dict{Float64,Any}()
            for rs in (290.0, 300.0, 304.0, 316.0, 330.0)
                qi, _ = ie_solve(iF, op_in, first(nl_stator_rhs_2d(Zg, R550; r0=rs, W_f=12.0, n_em=-8, alpha_em=DS_CARRIER)), "inc rs=$rs")
                inc_by_rs[rs] = velocity_field(qi, Zg, R550)
            end
            op_in = nothing; iF = nothing; GC.gc()

            op_h, hF = ie_factored_operator(Zg, R550, 24, 0.0, sig550)
            rhs_list = Tuple{String,Float64,Vector{ComplexF64}}[]
            for r0 in (290.0, 300.0, 304.0, 316.0, 330.0)
                atr, _ = v2_state(local_pencil(Zg, r0, DS_NT, OMEGA_LAB), Zg, ALPHA_SEED)
                kap = real(atr) - DS_CARRIER
                h_r0 = DS_ROUGH_HEIGHT .* exp.(-0.5 .* ((R550.r .- r0) ./ 10.0) .^ 2) .* cis.(kap .* (R550.r .- r0))
                qh, _ = ie_solve(hF, op_h, ds_rough_rhs(Zg, R550, h_r0), "rough r0=$r0")
                rough = velocity_field(qh, Zg, R550)
                tr1, _, _ = ds_scatter_rhs(Zg, R550, inc_by_rs[304.0], rough, h_r0, -8, 24)
                push!(rhs_list, ("shift_rough_only", r0, tr1))
                tr2, _, _ = ds_scatter_rhs(Zg, R550, inc_by_rs[r0], rough, h_r0, -8, 24)
                push!(rhs_list, ("comoving", r0, tr2))
            end
            op_h = nothing; hF = nothing; inc_by_rs = nothing; GC.gc()

            op_t, tF = ie_factored_operator(Zg, R550, DS_NT, DS_OM, sig550)
            for (md, r0, rhs_v) in rhs_list
                qt, _ = ie_solve(tF, op_t, rhs_v, "scat $md r0=$r0")
                ext = ds_extract_all(qt, Zg, R550, sections, fold)
                A_sc = abs(ds_window_mean(DS_RADII, ext.adj, 396.0, 420.0))
                A_dr = md == "shift_rough_only" ? dir_by_r0[304.0] : dir_by_r0[r0]
                res_map[(md, r0, re)] = (A_dr, A_sc, DS_ROUGH_HEIGHT * A_dr / A_sc)
            end
            op_t = nothing; tF = nothing; rhs_list = nothing; GC.gc()
        end

        for md in ("shift_rough_only", "comoving"), r0 in (290.0, 300.0, 304.0, 316.0, 330.0)
            d1, s1, h1 = res_map[(md, r0, 1000)]
            d2, s2, h2 = res_map[(md, r0, 2000)]
            drop = h1 / h2
            @printf("  %-16s r0=%5.1f: h*(1000)=%.3e h*(2000)=%.3e => gap drop = %.1fx\n", md, r0, h1, h2, drop)
            println(io, join((md, r0, d1, s1, h1, d2, s2, h2, drop), ","))
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_re2000_nz_and_r0_audit()
end
