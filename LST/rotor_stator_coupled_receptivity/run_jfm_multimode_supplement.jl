#!/usr/bin/env julia
# ==============================================================================
# run_jfm_multimode_supplement.jl
# Phase 2A: Multi-mode Type-I universality supplement:
#   Part A: 5-mode 1D local competition scan along the Type-I ridge
#           -> results/jfm_audit_supplements/multimode_1d_ridge.csv
#   Part B: Converged 2D global HLNS on bracketing modes (22, 4.0) & (14, 10.0)
#           -> results/jfm_audit_supplements/second_mode_2d_hlns.csv
# ==============================================================================
include(joinpath(@__DIR__, "compute_hlns_direct_vs_scattering.jl"))

free_c_heap!() = (GC.gc(true); try ccall(:malloc_trim, Cint, (Csize_t,), 0) catch end; nothing)

function mm_stator_edge_norm(v, Zg, R, base, r::Real)
    j = argmin(abs.(R.r .- r))
    @assert abs(R.r[j] - r) < 1e-10 "Expected radial grid point at r=$r, got $(R.r[j])"
    zeta_s = ie_layer_edges(base)[2] * Zg.Z
    u_s = bary_interp(Zg.ζ, view(v.u, :, j), zeta_s)
    v_s = bary_interp(Zg.ζ, view(v.v, :, j), zeta_s)
    return hypot(abs(u_s), abs(v_s))
end

function march_mode_alpha(Zg_or_base, r_start::Real, r_end::Real, nt::Int, omR::Real, seed; is_lst::Bool=false)
    α = seed
    if isapprox(r_start, r_end; atol=1e-10)
        if is_lst
            op = cavity_pencil(Zg_or_base, r_end, nt / r_end, omR / r_end; N=149, pressure=:PN2)
            m = refine_mode(op.L0, op.L1, op.L2, α)
            return m.alpha
        else
            op = local_pencil(Zg_or_base, r_end, nt, omR + nt)
            α, _ = v2_state(op, Zg_or_base, α)
            return α
        end
    end
    step = r_end > r_start ? 2.0 : -2.0
    r = Float64(r_start)
    while (step > 0 && r < r_end - 1e-9) || (step < 0 && r > r_end + 1e-9)
        r_next = step > 0 ? min(r + step, Float64(r_end)) : max(r + step, Float64(r_end))
        if is_lst
            op = cavity_pencil(Zg_or_base, r_next, nt / r_next, omR / r_next; N=149, pressure=:PN2)
            m = refine_mode(op.L0, op.L1, op.L2, α)
            m.converged || error("LST mode tracking lost at r=$r_next for ($nt,$omR)")
            α = m.alpha
        else
            op = local_pencil(Zg_or_base, r_next, nt, omR + nt)
            α, _ = v2_state(op, Zg_or_base, α)
        end
        r = r_next
    end
    return α
end

function find_neutral_radius(base, nt::Int, omR::Real, r_start::Real, seed)
    α = seed
    r_prev = Float64(r_start)
    im_prev = imag(α)
    for r in (r_start - 0.5):-0.5:220.0
        op = cavity_pencil(base, r, nt / r, omR / r; N=149, pressure=:PN2)
        m = refine_mode(op.L0, op.L1, op.L2, α)
        m.converged || break
        im_curr = imag(m.alpha)
        if im_prev <= 0.0 && im_curr >= 0.0
            frac = abs(im_prev) / max(abs(im_prev) + abs(im_curr), eps())
            return r_prev - 0.5 * frac
        end
        α = m.alpha
        r_prev = r
        im_prev = im_curr
    end
    return NaN
end

function run_part_a_1d_ridge(out_dir)
    println("=== Part A: 5-mode 1D Type-I ridge scan ===")
    modes = (
        (22,  4.0, 304.0, 0.4426 - 0.0088im),
        (18,  6.0, 304.0, 0.4519 - 0.0067im),
        (16,  8.0, 304.0, 0.4942 - 0.0007im),
        (14, 10.0, 320.0, 0.5044 - 0.0029im),
        (12, 12.0, 336.0, 0.5131 - 0.0042im),
    )
    N = 149
    nh = 24
    gauss_factor = hypot(12.0, DS_ROUGH_WIDTH) / DS_ROUGH_WIDTH
    rows = NamedTuple[]

    base1000 = cavity_baseflow(1000.0; N=300)
    base2000 = cavity_baseflow(2000.0; N=300)
    K1 = bary_interp(base1000.z, base1000.G, 0.5)

    for (nt, omR, r0, seed0) in modes
        nf = nt - nh
        sig_over_2Kc = (omR + nf * (1.0 - K1)) / (2.0 * K1)
        nf_inertial = round(Int, -omR / (1.0 - K1))
        r_neut = find_neutral_radius(base1000, nt, omR, r0, seed0)

        pair = Dict{Int,NamedTuple}()
        for (re, base) in ((1000, base1000), (2000, base2000))
            ω = omR / r0
            target = cavity_pencil(base, r0, nt / r0, ω; N, pressure=:PN2)
            m = refine_mode(target.L0, target.L1, target.L2, seed0)
            m.converged || error("target failed at ($nt,$omR) r0=$r0 Re=$re")
            αt = m.alpha
            y = refine_mode(transpose(target.L0), transpose(target.L1), transpose(target.L2), αt).vector
            xf = full_state(target, m.vector)
            nn = target.n
            zz = range(0.0, 0.3; length=2001)
            vz(t) = bary_interp(target.z, xf[nn + 1:2nn], t)
            x = m.vector ./ vz(zz[argmax(abs.(vz.(zz)))])

            f_dir = nl_stator_rhs_1d_lst(target; r0=r0, n_em=nt, alpha_em=real(αt))
            Ldir = residue_coefficient(target, αt, x, y, f_dir[target.keep])

            opf = cavity_pencil(base, r0, nf / r0, ω; N, pressure=:PN2)
            oph = cavity_pencil(base, r0, nh / r0, 0.0; N, pressure=:PN2)
            qf = zeros(ComplexF64, 4 * opf.n)
            P = opf.raw[1] + DS_CARRIER * opf.raw[2] + DS_CARRIER^2 * opf.raw[3]
            f_inc = nl_stator_rhs_1d_lst(opf; r0=r0, n_em=nf, alpha_em=DS_CARRIER)
            qf[opf.keep] .= P[opf.keep, opf.keep] \ f_inc[opf.keep]
            κ = real(αt) - DS_CARRIER
            qh = roughness_response(oph, κ)
            src = scattering_rhs(target, αt, qh, κ, nh / r0, qf, DS_CARRIER, nf / r0)
            Lhf = residue_coefficient(target, αt, x, y, src.total)
            h_pw = abs(Ldir) / abs(Lhf) * sqrt(Float64(re))
            pair[re] = (; αt, Ldir=abs(Ldir), Lhf=abs(Lhf), h_gauss=h_pw * gauss_factor)
        end

        d_drop = pair[1000].Ldir / pair[2000].Ldir
        h_drop = pair[1000].h_gauss / pair[2000].h_gauss
        push!(rows, (
            nt=nt, omR=omR, r0=r0, r_neutral_1000=r_neut,
            alpha_r0_re=real(pair[1000].αt), alpha_r0_im=imag(pair[1000].αt),
            nh=nh, nf=nf, sigma_over_2Kc=sig_over_2Kc, nf_inertial=nf_inertial,
            Ldir_1000=pair[1000].Ldir, Ldir_2000=pair[2000].Ldir, dir_drop_1d=d_drop,
            hstar_1d_1000=pair[1000].h_gauss, hstar_1d_2000=pair[2000].h_gauss, hstar_drop_1d=h_drop,
        ))
        @printf("  mode=(%2d,%4.1f) r0=%.0f rI=%.1f α=%.4f%+.4fi nf=%3d (σ/2Kc=%.2f, nf_in=%3d): dir_drop=%.1fx h*_drop=%.1fx\n",
                nt, omR, r0, r_neut, real(pair[1000].αt), imag(pair[1000].αt),
                nf, sig_over_2Kc, nf_inertial, d_drop, h_drop)
    end

    out_csv = joinpath(out_dir, "multimode_1d_ridge.csv")
    open(out_csv, "w") do io
        cols = keys(rows[1])
        println(io, join(string.(cols), ","))
        for r in rows
            println(io, join([getproperty(r, k) for k in cols], ","))
        end
    end
    println("Wrote $out_csv")
end

function mode_sections(Zg, R, nt::Int, omR::Real, r0::Real, seed0; radii)
    omega_lab = omR + nt
    rotor = findall(z -> 0 < z <= DS_ROTOR_FIT_ZMAX, Zg.ζ)
    weights = (Zg.ζ[rotor .+ 1] .- Zg.ζ[rotor .- 1]) ./ 2
    α_start = march_mode_alpha(Zg, r0, first(radii), nt, omR, seed0; is_lst=false)
    guess = α_start
    map(radii) do r
        i = round(Int, (r - first(R.r)) / R.dr) + 1
        @assert isapprox(R.r[i], r)
        op = local_pencil(Zg, r, nt, omega_lab)
        α, mode = v2_state(op, Zg, guess)
        guess = α
        project = adjoint_projection(op, α, mode[op.keep])
        shape = reshape(mode[1:3 * Zg.n], Zg.n, 3)[rotor, :]
        (; r, i, α, keep=op.keep, project, shape, rotor, weights)
    end
end

function run_part_b_2d_hlns(out_dir)
    println("\n=== Part B: Converged 2D global HLNS on bracketing modes (22, 4.0) & (14, 10.0) ===")
    modes = (
        (nt = 22, omR = 4.0, r0 = 304.0, seed0 = 0.4426 - 0.0088im,
         dir_inner = 230.0, dir_outer = 430.0, dir_radii = 348.0:1.0:392.0,
         dir_win = (360.0, 384.0), scat_win = (396.0, 420.0), scat_win_ext = (432.0, 456.0),
         channels = ((-2, 24, "subcritical"), (-6, 28, "inertial_band"))),
        (nt = 14, omR = 10.0, r0 = 320.0, seed0 = 0.5044 - 0.0029im,
         dir_inner = 246.0, dir_outer = 446.0, dir_radii = 364.0:1.0:408.0,
         dir_win = (376.0, 400.0), scat_win = (412.0, 436.0), scat_win_ext = (448.0, 472.0),
         channels = ((-10, 24, "subcritical"),)),
    )

    Rsc = rops(180.0, 0.5; outer=550.0)
    sig_sc = sponge_profile(Rsc; inner_width=40.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)

    out_csv = joinpath(out_dir, "second_mode_2d_hlns.csv")
    col_names = [
        "nt", "omR", "r0", "re", "nf", "nh", "regime", "im_alpha_h_1000",
        "Nz_dir", "Nz_scat", "alpha_target", "kappa", "dir_win", "scat_win",
        "A_dir", "A_dir_fit", "mm_dir", "A_scat", "A_scat_fit", "mm_scat",
        "A_scat_ext", "mm_scat_ext", "A_wall", "A_vol", "vol_over_wall",
        "edge_norm", "Us_dir", "Us_inc", "Us_ratio", "hstar_NL", "hstar_U",
    ]
    open(out_csv, "w") do io
        println(io, join(col_names, ","))
    end

    # First check stationary wake Im(alpha_h) at r0 for all channels
    base1000_chk = cavity_baseflow(1000.0; N=300)
    wake_im = Dict{Tuple{Float64,Int},Float64}()
    for m in modes, (_, nh, _) in m.channels
        oph = cavity_pencil(base1000_chk, m.r0, nh / m.r0, 0.0; N=129, pressure=:PN2)
        sph = filter(x -> 0.15 < real(x.alpha) < 0.65 && -0.06 < imag(x.alpha) < 0.06,
                     cavity_spectrum(oph; shift=0.38 + 0.01im, maxabs=2.0))
        sort!(sph, by = x -> imag(x.alpha))
        wake_im[(m.r0, nh)] = isempty(sph) ? NaN : imag(sph[1].alpha)
        @printf("  Roughness wake check r0=%.0f nh=%d: Im(alpha_h)=%+.5f\n", m.r0, nh, wake_im[(m.r0, nh)])
    end

    rows = NamedTuple[]
    for m in modes
        omega_lab = m.omR + m.nt
        Rdir = rops(m.dir_inner, 0.5; outer=m.dir_outer)
        sig_dir = sponge_profile(Rdir; inner_width=30.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
        radii_dir = m.dir_radii
        radii_sc  = (m.dir_win[1] - 12.0):1.0:(m.scat_win_ext[2] + 4.0)

        for re in (1000, 2000)
            base = cavity_baseflow(Float64(re); N=400)
            Nz_dir = re == 1000 ? 72 : 112
            Nz_sc  = re == 1000 ? 64 : 72

            # Direct path (401-point proven grid)
            Zgd = zgrid(base, Nz_dir)
            secd = mode_sections(Zgd, Rdir, m.nt, m.omR, m.r0, m.seed0; radii=radii_dir)
            rgridd = collect(radii_dir)
            foldd = ds_fold_factor(secd)
            at_d, _ = v2_state(local_pencil(Zgd, m.r0, m.nt, omega_lab), Zgd, m.seed0)
            op_td, tFd = ie_factored_operator(Zgd, Rdir, m.nt, m.omR, sig_dir)
            rhs_dir = first(nl_stator_rhs_2d(Zgd, Rdir; r0=m.r0, W_f=12.0, n_em=m.nt, alpha_em=real(at_d)))
            qdir, _ = ie_solve(tFd, op_td, rhs_dir, "dir ($(m.nt),$(m.omR)) Re=$re")
            vdir = velocity_field(qdir, Zgd, Rdir)
            Us_dir = mm_stator_edge_norm(vdir, Zgd, Rdir, base, m.r0)
            ext_d = ds_extract_all(qdir, Zgd, Rdir, secd, foldd)
            A_dir = abs(ds_window_mean(rgridd, ext_d.adj, m.dir_win[1], m.dir_win[2]))
            A_dir_fit = abs(ds_window_mean(rgridd, ext_d.fit, m.dir_win[1], m.dir_win[2]))
            i_dmid = argmin(abs.(rgridd .- 0.5 * (m.dir_win[1] + m.dir_win[2])))
            mm_dir = ext_d.mismatch[i_dmid]
            op_td = nothing; tFd = nothing; qdir = nothing; vdir = nothing; free_c_heap!()
            @printf("  Direct (%d,%.1f) Re=%d Nz=%d: A_dir=%.4e (fit=%.4e, mm=%.3f) Us_dir=%.4e\n",
                    m.nt, m.omR, re, Nz_dir, A_dir, A_dir_fit, mm_dir, Us_dir)

            # Scattering channels
            Zgs = zgrid(base, Nz_sc)
            secs = mode_sections(Zgs, Rsc, m.nt, m.omR, m.r0, m.seed0; radii=radii_sc)
            rgrids = collect(radii_sc)
            folds = ds_fold_factor(secs)
            at_s, _ = v2_state(local_pencil(Zgs, m.r0, m.nt, omega_lab), Zgs, m.seed0)
            kap = real(at_s) - DS_CARRIER
            h_mod = DS_ROUGH_HEIGHT .* exp.(-0.5 .* ((Rsc.r .- m.r0) ./ DS_ROUGH_WIDTH) .^ 2) .* cis.(kap .* (Rsc.r .- m.r0))

            for (nf, nh, regime) in m.channels
                op_in, iF = ie_factored_operator(Zgs, Rsc, nf, m.omR, sig_sc)
                rhs_i = v2_source_rhs(Zgs, Rsc, :radial, DS_D1; n_em=nf, alpha_em=DS_CARRIER, r0=m.r0)
                qi, _ = ie_solve(iF, op_in, rhs_i, "inc ($(m.nt),$(m.omR)) nf=$nf Re=$re")
                inc = velocity_field(qi, Zgs, Rsc)
                inc_copy = (u=copy(inc.u), v=copy(inc.v), w=copy(inc.w))
                Us_inc = mm_stator_edge_norm(inc_copy, Zgs, Rsc, base, m.r0)
                ed_r = ds_edge(inc_copy, Zgs, Rsc, base, m.r0)
                edge_norm = hypot(abs(ed_r[1]), abs(ed_r[2]))
                op_in = nothing; iF = nothing; qi = nothing; inc = nothing; free_c_heap!()

                op_h, hF = ie_factored_operator(Zgs, Rsc, nh, 0.0, sig_sc)
                qh, _ = ie_solve(hF, op_h, ds_rough_rhs(Zgs, Rsc, h_mod), "rough nh=$nh Re=$re")
                rough = velocity_field(qh, Zgs, Rsc)
                tot_rhs, wall_rhs, vol_rhs = ds_scatter_rhs(Zgs, Rsc, inc_copy, rough, h_mod, nf, nh)
                op_h = nothing; hF = nothing; qh = nothing; rough = nothing; inc_copy = nothing; free_c_heap!()

                op_ts, tFs = ie_factored_operator(Zgs, Rsc, m.nt, m.omR, sig_sc)
                qt, _ = ie_solve(tFs, op_ts, tot_rhs, "tot ($(m.nt),$(m.omR)) nf=$nf Re=$re")
                qw, _ = ie_solve(tFs, op_ts, wall_rhs, "wall ($(m.nt),$(m.omR)) nf=$nf Re=$re")
                qv, _ = ie_solve(tFs, op_ts, vol_rhs, "vol ($(m.nt),$(m.omR)) nf=$nf Re=$re")
                ext_t = ds_extract_all(qt, Zgs, Rsc, secs, folds)
                ext_w = ds_extract_all(qw, Zgs, Rsc, secs, folds)
                ext_v = ds_extract_all(qv, Zgs, Rsc, secs, folds)
                op_ts = nothing; tFs = nothing; qt = nothing; qw = nothing; qv = nothing; free_c_heap!()

                wlo, whi = m.scat_win
                A_sc = abs(ds_window_mean(rgrids, ext_t.adj, wlo, whi))
                A_sf = abs(ds_window_mean(rgrids, ext_t.fit, wlo, whi))
                A_w  = abs(ds_window_mean(rgrids, ext_w.adj, wlo, whi))
                A_v  = abs(ds_window_mean(rgrids, ext_v.adj, wlo, whi))
                i_mid = argmin(abs.(rgrids .- 0.5 * (wlo + whi)))
                mm_sc = ext_t.mismatch[i_mid]

                wlo2, whi2 = m.scat_win_ext
                A_sc2 = abs(ds_window_mean(rgrids, ext_t.adj, wlo2, whi2))
                i_mid2 = argmin(abs.(rgrids .- 0.5 * (wlo2 + whi2)))
                mm_sc2 = ext_t.mismatch[i_mid2]

                h_NL = DS_ROUGH_HEIGHT * A_dir / A_sc
                Us_rat = Us_inc / Us_dir
                h_U = h_NL * Us_rat

                row_obj = (
                    nt=m.nt, omR=m.omR, r0=m.r0, re=re, nf=nf, nh=nh, regime=regime,
                    im_alpha_h_1000=wake_im[(m.r0, nh)],
                    Nz_dir=Nz_dir, Nz_scat=Nz_sc,
                    alpha_target=real(at_s), kappa=kap,
                    dir_win="$(Int(m.dir_win[1]))_$(Int(m.dir_win[2]))",
                    scat_win="$(Int(wlo))_$(Int(whi))",
                    A_dir=A_dir, A_dir_fit=A_dir_fit, mm_dir=mm_dir,
                    A_scat=A_sc, A_scat_fit=A_sf, mm_scat=mm_sc,
                    A_scat_ext=A_sc2, mm_scat_ext=mm_sc2,
                    A_wall=A_w, A_vol=A_v, vol_over_wall=A_v/A_w,
                    edge_norm=edge_norm, Us_dir=Us_dir, Us_inc=Us_inc, Us_ratio=Us_rat,
                    hstar_NL=h_NL, hstar_U=h_U,
                )
                push!(rows, row_obj)
                open(out_csv, "a") do io
                    println(io, join([getproperty(row_obj, Symbol(k)) for k in col_names], ","))
                end
                @printf("  Scat (%d,%.1f) Re=%d nf=%3d nh=%2d: A_sc=%.4e (mm=%.3f, ext_mm=%.3f) v/w=%.1f h*_NL=%.3e h*_U=%.3e\n",
                        m.nt, m.omR, re, nf, nh, A_sc, mm_sc, mm_sc2, A_v/A_w, h_NL, h_U)
                flush(stdout)
            end
        end
    end

    # Print cross-gap drop summary
    for m in modes, (nf, nh, regime) in m.channels
        r1 = only(filter(x -> x.nt == m.nt && x.nf == nf && x.re == 1000, rows))
        r2 = only(filter(x -> x.nt == m.nt && x.nf == nf && x.re == 2000, rows))
        @printf("SUMMARY (%2d, %4.1f) nf=%3d (%s): dir_drop=%.1fx | h*_NL_drop=%.1fx | h*_U_drop=%.1fx\n",
                m.nt, m.omR, nf, regime, r1.A_dir / r2.A_dir, r1.hstar_NL / r2.hstar_NL, r1.hstar_U / r2.hstar_U)
    end
    println("Wrote $out_csv")
end

function run_multimode_main()
    BLAS.set_num_threads(2)
    out_dir = joinpath(@__DIR__, "results", "jfm_audit_supplements")
    mkpath(out_dir)
    run_part_a_1d_ridge(out_dir)
    ("--part-a-only" in ARGS) || run_part_b_2d_hlns(out_dir)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_multimode_main()
end
