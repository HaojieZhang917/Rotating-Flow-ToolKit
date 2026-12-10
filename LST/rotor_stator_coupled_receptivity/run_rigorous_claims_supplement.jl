#!/usr/bin/env julia
# ==============================================================================
# run_rigorous_claims_supplement.jl
# Rigorous supplementary HLNS / LST checks for JFM manuscript consistency:
#   1) direct_re2000_extended_window.csv :
#      Direct (16, 8) path on extended domain [230, 470] (sponge-free <= 430)
#      reporting both [360, 384] and unified [396, 420] windows & mismatch(r).
#   2) absolute_amplification_budget.csv :
#      Downstream WKB N-factor & end-to-end gain |c_I(r)| / U_s across
#      Re_h in {1000, 2000, 3000, 6400} up to r = 500 delta.
#   3) stationary_vs_travelling_3dbump.csv :
#      1st-order O(eps_h) stationary crossflow harmonics (nh = 20..44) and
#      coherent wave wedge for an isolated 3D bump (c = 3.52 delta) vs
#      O(eps_s^2 eps_h) scattered travelling mode (16, 8).
#   4) turbulent_2d_envelope_check.csv & stator_1d_operator_gain.csv :
#      2D global HLNS across SA (R0=304, R0=400) & ML (R0=304) at Re_h=1000,2000,
#      plus 1D stator-BL operator transfer gain |U_s(zeta_s99)| per unit forcing.
# ==============================================================================
include(joinpath(@__DIR__, "compute_hlns_direct_vs_scattering.jl"))

free_c_heap!() = (GC.gc(true); try ccall(:malloc_trim, Cint, (Csize_t,), 0) catch end; nothing)

function _write_csv(path, headers, rows)
    open(path, "w") do io
        println(io, join(headers, ","))
        for r in rows
            println(io, join([getproperty(r, Symbol(h)) for h in headers], ","))
        end
    end
    println("Wrote $path ($(length(rows)) rows)")
end

function _find_type1_seed(base::CavityBase, r::Real, nt::Int, om_lab::Real; guess=ALPHA_SEED)
    op = cavity_pencil(base, r, nt / r, (om_lab - nt) / r; N=99, pressure=:PN2)
    sp = cavity_spectrum(op; shift=real(guess) - 0.015im, maxabs=1.5)
    cand = filter(m -> 0.28 < real(m.alpha) < 0.65 && -0.08 < imag(m.alpha) < 0.03, sp)
    sort!(cand, by=m -> imag(m.alpha))
    return cand[1].alpha
end

function _base_sections(base::CavityBase, Zg, R; radii=DS_RADII, guess=ALPHA_SEED)
    rotor = findall(z -> 0 < z <= DS_ROTOR_FIT_ZMAX, Zg.ζ)
    weights = (Zg.ζ[rotor .+ 1] .- Zg.ζ[rotor .- 1]) ./ 2
    g = guess
    map(radii) do r
        i = round(Int, (r - first(R.r)) / R.dr) + 1
        @assert isapprox(R.r[i], r)
        op = local_pencil(Zg, r, DS_NT, OMEGA_LAB)
        α, mode = v2_state(op, Zg, g)
        g = α
        project = adjoint_projection(op, α, mode[op.keep])
        shape = reshape(mode[1:3 * Zg.n], Zg.n, 3)[rotor, :]
        (; r, i, α, keep=op.keep, project, shape, rotor, weights)
    end
end

function _stator_edge_vel(v, Zg, R, zeta_s::Real, r::Real=DS_CENTER)
    j = argmin(abs.(R.r .- r))
    @assert abs(R.r[j] - r) < 1e-10
    vals = ntuple(c -> bary_interp(Zg.ζ, view(c == 1 ? v.u : c == 2 ? v.v : v.w, :, j), zeta_s), 3)
    return hypot(abs(vals[1]), abs(vals[2]))
end

# ------------------------------------------------------------------------------
# Task 1: Direct smooth pathway on extended domain [230, 470] (unified [396,420])
# ------------------------------------------------------------------------------
function run_task1_direct_extended(out_dir)
    println("\n=== Task 1: Direct smooth (16, 8) extended domain [230, 470] ===")
    R = rops(230.0, 0.5; outer=470.0)
    sig = sponge_profile(R; inner_width=30.0, inner_strength=4.0,
                         outer_width=40.0, outer_strength=4.0)
    radii = 348.0:1.0:425.0
    rgrid = collect(radii)
    i348 = 1
    i360 = searchsortedfirst(rgrid, 360.0)
    i384 = searchsortedfirst(rgrid, 384.0)
    i396 = searchsortedfirst(rgrid, 396.0)
    i408 = searchsortedfirst(rgrid, 408.0)
    i420 = searchsortedfirst(rgrid, 420.0)

    specs = [(1000, 72), (2000, 96), (2000, 112)]
    rows = NamedTuple[]
    for (re, Nz) in specs
        base = cavity_baseflow(Float64(re); N=300)
        Zg = zgrid(base, Nz)
        sections = _base_sections(base, Zg, R; radii=radii)
        fold = ds_fold_factor(sections)
        at304, _ = v2_state(local_pencil(Zg, DS_CENTER, DS_NT, OMEGA_LAB), Zg, ALPHA_SEED)
        op_t, tF = ie_factored_operator(Zg, R, DS_NT, DS_OM, sig)
        qdir, res = ie_solve(tF, op_t, ds_direct_rhs(Zg, R, real(at304)), "dir ext Re=$re Nz=$Nz")
        d = ds_extract_all(qdir, Zg, R, sections, fold)

        a348 = abs(d.adj[i348])
        aw360 = abs(ds_window_mean(rgrid, d.adj, 360.0, 384.0))
        fw360 = abs(ds_window_mean(rgrid, d.fit, 360.0, 384.0))
        aw396 = abs(ds_window_mean(rgrid, d.adj, 396.0, 420.0))
        fw396 = abs(ds_window_mean(rgrid, d.fit, 396.0, 420.0))

        push!(rows, (
            re=re, Nz=Nz, dr=0.5, r_in=230.0, r_out=470.0, sponge_free_hi=430.0,
            unknowns=size(op_t, 1), residual=res,
            adj_348=a348, adj_win360_384=aw360, fit_win360_384=fw360,
            mm_360=d.mismatch[i360], mm_384=d.mismatch[i384],
            adj_win396_420=aw396, fit_win396_420=fw396,
            mm_396=d.mismatch[i396], mm_408=d.mismatch[i408], mm_420=d.mismatch[i420],
        ))
        @printf("  Re=%d Nz=%3d: adj[360..384]=%.4e (fit %.4e, mm=%.3f/%.3f) | adj[396..420]=%.4e (fit %.4e, mm=%.3f/%.3f/%.3f)\n",
                re, Nz, aw360, fw360, d.mismatch[i360], d.mismatch[i384],
                aw396, fw396, d.mismatch[i396], d.mismatch[i408], d.mismatch[i420])
        op_t = nothing; tF = nothing; qdir = nothing; free_c_heap!()
    end
    _write_csv(joinpath(out_dir, "direct_re2000_extended_window.csv"),
               ["re", "Nz", "dr", "r_in", "r_out", "sponge_free_hi", "unknowns", "residual",
                "adj_348", "adj_win360_384", "fit_win360_384", "mm_360", "mm_384",
                "adj_win396_420", "fit_win396_420", "mm_396", "mm_408", "mm_420"], rows)
    return rows
end

# ------------------------------------------------------------------------------
# Task 2: Absolute amplification budget up to r = 500 delta
# ------------------------------------------------------------------------------
function _load_stator_edge_map()
    path = joinpath(@__DIR__, "results", "hlns_roughness_closure", "stator_edge_scaling.csv")
    lines = readlines(path)
    hdr = split(strip(lines[1]), ",")
    col = Dict(h => i for (i, h) in enumerate(hdr))
    out = Dict{Tuple{Int,Int},NamedTuple}()
    for ln in lines[2:end]
        isempty(strip(ln)) && continue
        f = split(strip(ln), ",")
        re = parse(Int, f[col["re"]]); nf = parse(Int, f[col["nf"]])
        out[(re, nf)] = (
            Us_dir = parse(Float64, f[col["Us_dir"]]),
            Us_inc = parse(Float64, f[col["Us_inc"]]),
        )
    end
    return out
end

function run_task2_abs_budget(out_dir)
    println("\n=== Task 2: Absolute downstream amplification budget (r = 300..500) ===")
    se_map = _load_stator_edge_map()
    # Anchor converged 2D amplitudes at r_* = 348 delta
    A_dir_2d = Dict(1000 => 1.0319909587448027e-6, 2000 => 2.207931681998005e-9)
    A_scat_mod_2d = Dict(
        (1000, -8)  => 2.2071184532850965e-4,
        (2000, -8)  => 7.789390116190232e-5,
        (1000, -11) => 1.4048543281887358e-3, # Wf=45 wide ring converged/benchmark
        (2000, -11) => 7.094711044699513e-4,
    )
    # Also compute exact 1D transfer ratios at r0=304 for Re_h in {1000, 2000, 3000, 6400}
    r0 = 304.0
    N1d = 149
    rgrid = collect(300.0:1.0:500.0)
    rows = NamedTuple[]

    # 1D direct/scat ratios at Re_h=2000 used as reference to extrapolate Re_h=3000, 6400
    g1d_dir = Dict{Int,Float64}()
    g1d_scat = Dict{Int,Float64}()
    Us_dir_1d = Dict{Int,Float64}()
    Us_inc8_1d = Dict{Int,Float64}()

    for re in (1000, 2000, 3000, 6400)
        base = cavity_baseflow(Float64(re); N=400)
        # Track Type-I branch of (16, 8)
        αr = zeros(ComplexF64, length(rgrid))
        i330 = findfirst(==(330.0), rgrid)
        seed330 = _find_type1_seed(base, 330.0, DS_NT, OMEGA_LAB)
        g = seed330
        for idx in i330:length(rgrid)
            rr = rgrid[idx]
            op = cavity_pencil(base, rr, DS_NT / rr, DS_OM / rr; N=N1d, pressure=:PN2)
            m = refine_mode(op.L0, op.L1, op.L2, g)
            αr[idx] = m.alpha; g = m.alpha
        end
        g = seed330
        for idx in (i330-1):-1:1
            rr = rgrid[idx]
            op = cavity_pencil(base, rr, DS_NT / rr, DS_OM / rr; N=N1d, pressure=:PN2)
            m = refine_mode(op.L0, op.L1, op.L2, g)
            αr[idx] = m.alpha; g = m.alpha
        end
        # First neutral point r_I where -imag(alpha) crosses 0
        growth = -imag.(αr)
        r_I = rgrid[findfirst(>=(0.0), growth)]

        # 1D coupling at r0 = 304
        op304 = cavity_pencil(base, r0, DS_NT / r0, DS_OM / r0; N=N1d, pressure=:PN2)
        αt = αr[findfirst(==(r0), rgrid)]
        m304 = refine_mode(op304.L0, op304.L1, op304.L2, αt)
        y304 = refine_mode(transpose(op304.L0), transpose(op304.L1), transpose(op304.L2), m304.alpha).vector
        fd = nl_stator_rhs_1d_lst(op304; r0=r0, n_em=DS_NT, alpha_em=real(m304.alpha))
        Ld = residue_coefficient(op304, m304.alpha, m304.vector, y304, fd[op304.keep])
        Pd = op304.raw[1] + real(m304.alpha) * op304.raw[2] + real(m304.alpha)^2 * op304.raw[3]
        qd1d = zeros(ComplexF64, 4op304.n)
        qd1d[op304.keep] .= Pd[op304.keep, op304.keep] \ fd[op304.keep]
        _, z_s_frac = ie_layer_edges(base)
        j_zs = argmin(abs.(op304.z .- z_s_frac))
        Us_d_1d = r0 * hypot(abs(qd1d[j_zs]), abs(qd1d[op304.n + j_zs]))

        nf = -8; nh = 24
        opf = cavity_pencil(base, r0, nf / r0, DS_OM / r0; N=N1d, pressure=:PN2)
        oph = cavity_pencil(base, r0, nh / r0, 0.0; N=N1d, pressure=:PN2)
        Pf = opf.raw[1] + DS_CARRIER * opf.raw[2] + DS_CARRIER^2 * opf.raw[3]
        fi = nl_stator_rhs_1d_lst(opf; r0=r0, n_em=nf, alpha_em=DS_CARRIER)
        qf1d = zeros(ComplexF64, 4opf.n)
        qf1d[opf.keep] .= Pf[opf.keep, opf.keep] \ fi[opf.keep]
        Us_i_1d = r0 * hypot(abs(qf1d[j_zs]), abs(qf1d[opf.n + j_zs]))
        kap = real(m304.alpha) - DS_CARRIER
        qh1d = roughness_response(oph, kap)
        src1d = scattering_rhs(op304, m304.alpha, qh1d, kap, nh / r0, qf1d, DS_CARRIER, nf / r0)
        Ls = residue_coefficient(op304, m304.alpha, m304.vector, y304, src1d.total) * sqrt(Float64(re))

        g1d_dir[re] = abs(Ld) / Us_d_1d
        g1d_scat[re] = abs(Ls) / Us_i_1d
        Us_dir_1d[re] = Us_d_1d
        Us_inc8_1d[re] = Us_i_1d

        # Reference gains at r_* = 348 delta per unit outer-edge stator velocity
        if re in (1000, 2000)
            gain_dir_348 = A_dir_2d[re] / se_map[(re, -8)].Us_dir
            gain_mod8_348 = A_scat_mod_2d[(re, -8)] / (se_map[(re, -8)].Us_inc * DS_ROUGH_HEIGHT)
            # Wide-ring Wf=45 nf=-11 Us_inc from Table 8: 0.02692 (1000) / 0.02717 (2000)
            Us_w45 = re == 1000 ? 0.02692 : 0.02717
            gain_mod11_348 = A_scat_mod_2d[(re, -11)] / (Us_w45 * DS_ROUGH_HEIGHT)
            source_tag = "2D_HLNS_converged"
        else
            # Extrapolate cleanly from Re_h=2000 2D HLNS via exact 1D transfer ratio
            gain_dir_348 = (A_dir_2d[2000] / se_map[(2000, -8)].Us_dir) * (g1d_dir[re] / g1d_dir[2000])
            gain_mod8_348 = (A_scat_mod_2d[(2000, -8)] / (se_map[(2000, -8)].Us_inc * DS_ROUGH_HEIGHT)) * (g1d_scat[re] / g1d_scat[2000])
            gain_mod11_348 = NaN
            source_tag = "1D_scaled_from_Re2000"
        end

        # Geometric factors for h/delta = 1e-3 (c_arr=2.54, c_3d=3.52)
        eta_arr_254 = (2.54 / DS_ROUGH_WIDTH) * exp(-0.5 * (kap * 2.54)^2) / 2.0
        beta_24 = 24.0 / r0
        eta_3d_352 = ((3.52 / DS_ROUGH_WIDTH) * exp(-0.5 * (kap * 3.52)^2)) *
                     ((3.52 / (sqrt(2π) * r0)) * exp(-0.5 * (beta_24 * 3.52)^2))

        i348 = findfirst(==(348.0), rgrid)
        i_rI = findfirst(==(r_I), rgrid)
        for r_st in (348.0, 400.0, 450.0, 500.0)
            ist = findfirst(==(r_st), rgrid)
            dN_348 = ist > i348 ? sum((growth[i348:ist-1] .+ growth[i348+1:ist]) ./ 2) : 0.0
            N_tot  = ist > i_rI ? sum((growth[i_rI:ist-1] .+ growth[i_rI+1:ist]) ./ 2) : 0.0
            amp_f = exp(dN_348)
            gd = gain_dir_348 * amp_f
            gs8_arr = gain_mod8_348 * eta_arr_254 * 1e-3 * amp_f
            gs8_3d  = gain_mod8_348 * eta_3d_352  * 1e-3 * amp_f
            gs11_arr = isnan(gain_mod11_348) ? NaN : gain_mod11_348 * eta_arr_254 * 1e-3 * amp_f
            push!(rows, (
                re=re, source=source_tag, r_I=r_I, r=r_st,
                N_tot=N_tot, dN_348=dN_348, exp_dN=amp_f,
                G_dir_end2end=gd,
                G_scat_arr_nf8_h1e3=gs8_arr,
                G_scat_3d_nf8_h1e3=gs8_3d,
                G_scat_arr_nf11_h1e3=gs11_arr,
            ))
        end
        @printf("  Re=%4d (r_I=%.1f): 1D G_dir=%.3e, 1D G_scat=%.3e | at r=500 dN=%.2f (%.1fx): G_dir=%.3e, G_arr_nf8(1e-3)=%.3e\n",
                re, r_I, g1d_dir[re], g1d_scat[re], rows[end].dN_348, rows[end].exp_dN,
                rows[end].G_dir_end2end, rows[end].G_scat_arr_nf8_h1e3)
    end
    _write_csv(joinpath(out_dir, "absolute_amplification_budget.csv"),
               ["re", "source", "r_I", "r", "N_tot", "dN_348", "exp_dN",
                "G_dir_end2end", "G_scat_arr_nf8_h1e3", "G_scat_3d_nf8_h1e3", "G_scat_arr_nf11_h1e3"], rows)
    return rows
end

# ------------------------------------------------------------------------------
# Task 3: Stationary O(eps_h) crossflow harmonics (nh=20..44) vs travelling (16,8)
# ------------------------------------------------------------------------------
function run_task3_stationary_vs_travelling(out_dir)
    println("\n=== Task 3: 3D bump (c=3.52 delta) O(eps_h) stationary vortices vs scattered (16,8) ===")
    c3d = 3.52
    h3d = 0.01
    R = rops(180.0, 0.5; outer=550.0)
    sig = sponge_profile(R; inner_width=40.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
    stations = [348.0, 400.0, 450.0, 500.0]
    j_st = [argmin(abs.(R.r .- r)) for r in stations]
    r_env = exp.(-0.5 .* ((R.r .- DS_CENTER) ./ c3d) .^ 2)
    thetas = collect(range(-0.35, 0.35; length=351))
    se_map = _load_stator_edge_map()

    # Exact converged scattered (16, 8) amplitude at r*=348 per unit (h_3D * Us_long)
    # Note: for unmodulated c=3.52 Gaussian at nf=-8, eta_flat(3.52)/A_scat_mod calibration:
    # From bump_dense_scan.csv or analytic eta_flat(3.52, kappa_ref):
    kap_ref = 0.39431349581363084
    eta_flat_352 = (c3d / DS_ROUGH_WIDTH) * exp(-0.5 * (kap_ref * c3d)^2)
    proj_3d = (sqrt(2π) * DS_CENTER / c3d) * exp(0.5 * ((24.0 / DS_CENTER) * c3d)^2)
    A_scat_mod = Dict(1000 => 2.2071184532850965e-4, 2000 => 7.789390116190232e-5)

    rows = NamedTuple[]
    for (re, Nz, nh_list) in ((1000, 64, collect(20:44)), (2000, 72, [24, 28, 32, 36]))
        base = cavity_baseflow(Float64(re); N=300)
        Zg = zgrid(base, Nz)
        rotor_idx = findall(z -> 0.0 < z <= 6.0, Zg.ζ)
        # Track Type-I WKB growth of (16, 8) from 348 to 500
        sections = _base_sections(base, Zg, R; radii=348.0:1.0:500.0)
        α_I = getproperty.(sections, :α)
        g_I = -imag.(α_I)
        exp_dN_st = Dict{Float64,Float64}()
        for rst in stations
            idx = round(Int, rst - 348.0) + 1
            dN = idx > 1 ? sum((g_I[1:idx-1] .+ g_I[2:idx]) ./ 2) : 0.0
            exp_dN_st[rst] = exp(dN)
        end

        # Store azimuthal velocity profiles v_{nh}(zeta in rotor_idx, station) per unit h3d
        v_modes = Dict{Int,Matrix{ComplexF64}}()
        for nh in nh_list
            amp_nh = h3d * (c3d / (sqrt(2π) * DS_CENTER)) * exp(-0.5 * ((nh / DS_CENTER) * c3d)^2)
            h_nh = ComplexF64.(amp_nh .* r_env)
            op_h, hF = ie_factored_operator(Zg, R, nh, 0.0, sig)
            qh, _ = ie_solve(hF, op_h, ds_rough_rhs(Zg, R, h_nh), "stat Re=$re nh=$nh")
            vh = velocity_field(qh, Zg, R).v
            v_modes[nh] = vh[rotor_idx, j_st] ./ h3d
            op_h = nothing; hF = nothing; qh = nothing; vh = nothing; free_c_heap!()
        end

        # Scattered travelling (16, 8) gain per unit (h_3D * Us_long) for nf=-8
        G_trav_348_nf8 = A_scat_mod[re] * (eta_flat_352 / proj_3d) / (DS_ROUGH_HEIGHT * se_map[(re, -8)].Us_inc)
        # Wide-ring nf=-11 gain per unit (h_3D * Us_long)
        A_mod11 = re == 1000 ? 1.4048543281887358e-3 : 7.094711044699513e-4
        Us11 = re == 1000 ? 0.02692 : 0.02717
        G_trav_348_nf11 = A_mod11 * (eta_flat_352 / proj_3d) / (DS_ROUGH_HEIGHT * Us11)

        for (si, rst) in enumerate(stations)
            # Single harmonic max
            best_nh = -1
            G_single = -1.0
            for nh in nh_list
                pk = maximum(abs, view(v_modes[nh], :, si))
                if pk > G_single
                    G_single = pk; best_nh = nh
                end
            end
            # Coherent physical wave wedge across simulated nh_list (exact for full spectrum at Re=1000)
            G_wedge = 0.0
            for th in thetas
                acc = zeros(ComplexF64, length(rotor_idx))
                for nh in nh_list
                    acc .+= view(v_modes[nh], :, si) .* cis(nh * th)
                end
                pk_th = maximum(abs.(real.(acc)))
                if pk_th > G_wedge
                    G_wedge = pk_th
                end
            end
            G_trav8 = G_trav_348_nf8 * exp_dN_st[rst]
            G_trav11 = G_trav_348_nf11 * exp_dN_st[rst]
            Us_crit8_single = G_single / G_trav8
            Us_crit8_wedge = G_wedge / G_trav8
            Us_crit11_wedge = G_wedge / G_trav11
            push!(rows, (
                re=re, Nz=Nz, n_harmonics=length(nh_list), r=rst,
                exp_dN_348=exp_dN_st[rst], nh_peak=best_nh,
                G_stat_single=G_single, G_stat_wedge=G_wedge,
                G_trav_nf8=G_trav8, G_trav_nf11=G_trav11,
                Us_crit_nf8_single=Us_crit8_single,
                Us_crit_nf8_wedge=Us_crit8_wedge,
                Us_crit_nf8_wedge_over_Ur=Us_crit8_wedge / rst,
                Us_crit_nf11_wedge=Us_crit11_wedge,
                Us_crit_nf11_wedge_over_Ur=Us_crit11_wedge / rst,
            ))
            @printf("  Re=%d r=%.0f: nh_pk=%d | G_stat(1)=%.3f, G_wedge=%.3f | G_trav8=%.2f, G_trav11=%.2f | Us_crit(nf8,wedge)=%.4f (%.2e*Or), Us_crit(nf11,wedge)=%.4f\n",
                    re, rst, best_nh, G_single, G_wedge, G_trav8, G_trav11,
                    Us_crit8_wedge, Us_crit8_wedge / rst, Us_crit11_wedge)
        end
    end
    _write_csv(joinpath(out_dir, "stationary_vs_travelling_3dbump.csv"),
               ["re", "Nz", "n_harmonics", "r", "exp_dN_348", "nh_peak",
                "G_stat_single", "G_stat_wedge", "G_trav_nf8", "G_trav_nf11",
                "Us_crit_nf8_single", "Us_crit_nf8_wedge", "Us_crit_nf8_wedge_over_Ur",
                "Us_crit_nf11_wedge", "Us_crit_nf11_wedge_over_Ur"], rows)
    return rows
end

# ------------------------------------------------------------------------------
# Task 4A: 2D turbulent HLNS envelope (SA R0=304, SA R0=400, ML R0=304)
# ------------------------------------------------------------------------------
function run_task4a_turb_2d(out_dir)
    println("\n=== Task 4A: 2D global HLNS across SA(304, 400) & ML(304) ===")
    lam_ref = Dict(1000 => (dir=1.0319909587448027e-6, scat=2.2071184532850965e-4, hstar=4.67573889026562e-5),
                   2000 => (dir=2.207931681998005e-9,  scat=7.789390116190232e-5,  hstar=2.8345372988943297e-7))
    Rdir = rops(230.0, 0.5; outer=430.0)
    sig_dir = sponge_profile(Rdir; inner_width=30.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
    Rsc = rops(180.0, 0.5; outer=550.0)
    sig_sc = sponge_profile(Rsc; inner_width=40.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
    radii_dir = 348.0:1.0:390.0
    rgrid_dir = collect(radii_dir)
    rgrid_sc = collect(DS_RADII)
    i400 = findfirst(==(400.0), rgrid_sc)

    rows = NamedTuple[]
    # First read existing SA R0=304 rows from sa_turbulent_2d_check.csv so we reuse without double solving,
    # Wait: run SA_R0400 and ML_R0304 directly and copy/append SA_R0304 from sa_turbulent_2d_check.csv!
    sa304_path = joinpath(out_dir, "sa_turbulent_2d_check.csv")
    if isfile(sa304_path)
        lines = readlines(sa304_path)
        hdr = split(strip(lines[1]), ",")
        col = Dict(h => i for (i, h) in enumerate(hdr))
        for ln in lines[2:end]
            isempty(strip(ln)) && continue
            f = split(strip(ln), ",")
            re = parse(Int, f[col["re"]])
            lr = lam_ref[re]
            A_dir = parse(Float64, f[col["A_dir"]])
            A_sc  = parse(Float64, f[col["A_scat"]])
            h_NL  = DS_ROUGH_HEIGHT * A_dir / A_sc
            push!(rows, (
                model="SA", R0_base=304.0, re=re,
                Nz_dir=parse(Int, f[col["Nz_dir"]]), Nz_scat=parse(Int, f[col["Nz_scat"]]),
                K=parse(Float64, f[col["K_SA"]]),
                zeta_r_delta=parse(Float64, f[col["zeta_r_delta"]]),
                zeta_s99_delta=parse(Float64, f[col["zeta_s99_delta"]]),
                resid_dir=parse(Float64, f[col["resid_dir"]]),
                resid_scat=parse(Float64, f[col["resid_scat"]]),
                A_dir=A_dir, A_dir_fit=parse(Float64, f[col["A_dir_fit"]]), mm_dir=parse(Float64, f[col["mm_dir"]]),
                A_scat=A_sc, A_scat_fit=parse(Float64, f[col["A_scat_fit"]]), mm_scat=parse(Float64, f[col["mm_scat"]]),
                vol_over_wall=parse(Float64, f[col["vol_over_wall"]]),
                Us_dir_99=parse(Float64, f[col["Us_dir_99"]]),
                Us_inc_99=parse(Float64, f[col["Us_inc_99"]]),
                Us_ratio=parse(Float64, f[col["Us_ratio"]]),
                hstar_NL=h_NL, hstar_U=parse(Float64, f[col["hstar_U"]]),
                A_dir_vs_lam=A_dir / lr.dir, A_scat_vs_lam=A_sc / lr.scat, hstar_NL_vs_lam=h_NL / lr.hstar,
            ))
        end
    end

    for (m_sym, m_str, R0_b) in ((:sa, "SA", 400.0), (:mixing_length, "ML", 304.0))
        for re in (1000, 2000)
            tb = if m_sym == :sa && R0_b > 310.0
                tb1 = cavity_baseflow_turb(Float64(re), 304.0; N=300, model=:sa)
                tb2 = cavity_baseflow_turb(Float64(re), 340.0; N=300, model=:sa, chi0=tb1.chi)
                cavity_baseflow_turb(Float64(re), R0_b; N=300, model=:sa, chi0=tb2.chi)
            else
                cavity_baseflow_turb(Float64(re), R0_b; N=300, model=m_sym)
            end
            b = tb.base
            e99 = stator_eddy_viscosity(b, R0_b; edge=:first99)
            zeta_s99 = sqrt(Float64(re)) * (1.0 - e99.delta_s)
            r_edge_frac, _ = ie_layer_edges(b)
            zeta_r = sqrt(Float64(re)) * r_edge_frac

            # Direct
            Nz_dir = re == 1000 ? 72 : 112
            Zgd = zgrid(b, Nz_dir)
            seed0 = _find_type1_seed(b, DS_CENTER, DS_NT, OMEGA_LAB)
            secd = _base_sections(b, Zgd, Rdir; radii=radii_dir, guess=seed0)
            foldd = ds_fold_factor(secd)
            at304_d, _ = v2_state(local_pencil(Zgd, DS_CENTER, DS_NT, OMEGA_LAB), Zgd, seed0)
            op_td, tFd = ie_factored_operator(Zgd, Rdir, DS_NT, DS_OM, sig_dir)
            qdir, res_dir = ie_solve(tFd, op_td, ds_direct_rhs(Zgd, Rdir, real(at304_d)), "$m_str R0=$R0_b dir Re=$re")
            vdir = velocity_field(qdir, Zgd, Rdir)
            Us_dir_99 = _stator_edge_vel(vdir, Zgd, Rdir, zeta_s99, DS_CENTER)
            ext_d = ds_extract_all(qdir, Zgd, Rdir, secd, foldd)
            A_dir = abs(ds_window_mean(rgrid_dir, ext_d.adj, 360.0, 384.0))
            A_dir_fit = abs(ds_window_mean(rgrid_dir, ext_d.fit, 360.0, 384.0))
            i372 = findfirst(==(372.0), rgrid_dir)
            mm_dir = ext_d.mismatch[i372]
            op_td = nothing; tFd = nothing; qdir = nothing; vdir = nothing; free_c_heap!()

            # Scattering (nf=-8, nh=24) Nz=72
            Nz_sc = 72
            Zgs = zgrid(b, Nz_sc)
            secs = _base_sections(b, Zgs, Rsc; radii=DS_RADII, guess=seed0)
            folds = ds_fold_factor(secs)
            at304_s, _ = v2_state(local_pencil(Zgs, DS_CENTER, DS_NT, OMEGA_LAB), Zgs, seed0)
            kap = real(at304_s) - DS_CARRIER
            h_mod = ds_rough_height(Rsc, kap)

            op_in, iF = ie_factored_operator(Zgs, Rsc, -8, DS_OM, sig_sc)
            qi, _ = ie_solve(iF, op_in, v2_source_rhs(Zgs, Rsc, :radial, DS_D1; n_em=-8, alpha_em=DS_CARRIER), "$m_str inc Re=$re")
            inc = velocity_field(qi, Zgs, Rsc)
            inc_c = (u=copy(inc.u), v=copy(inc.v), w=copy(inc.w))
            Us_inc_99 = _stator_edge_vel(inc_c, Zgs, Rsc, zeta_s99, DS_CENTER)
            op_in = nothing; iF = nothing; qi = nothing; inc = nothing; free_c_heap!()

            op_h, hF = ie_factored_operator(Zgs, Rsc, 24, 0.0, sig_sc)
            qh, _ = ie_solve(hF, op_h, ds_rough_rhs(Zgs, Rsc, h_mod), "$m_str rough Re=$re")
            rough = velocity_field(qh, Zgs, Rsc)
            tot_rhs, wall_rhs, vol_rhs = ds_scatter_rhs(Zgs, Rsc, inc_c, rough, h_mod, -8, 24)
            op_h = nothing; hF = nothing; qh = nothing; rough = nothing; inc_c = nothing; free_c_heap!()

            op_ts, tFs = ie_factored_operator(Zgs, Rsc, DS_NT, DS_OM, sig_sc)
            qt, res_sc = ie_solve(tFs, op_ts, tot_rhs, "$m_str scat tot Re=$re")
            qw, _ = ie_solve(tFs, op_ts, wall_rhs, "$m_str scat wall Re=$re")
            qv, _ = ie_solve(tFs, op_ts, vol_rhs, "$m_str scat vol Re=$re")
            ext_t = ds_extract_all(qt, Zgs, Rsc, secs, folds)
            ext_w = ds_extract_all(qw, Zgs, Rsc, secs, folds)
            ext_v = ds_extract_all(qv, Zgs, Rsc, secs, folds)
            op_ts = nothing; tFs = nothing; qt = nothing; qw = nothing; qv = nothing; free_c_heap!()

            A_sc  = abs(ds_window_mean(rgrid_sc, ext_t.adj, 396.0, 420.0))
            A_sf  = abs(ds_window_mean(rgrid_sc, ext_t.fit, 396.0, 420.0))
            A_w   = abs(ds_window_mean(rgrid_sc, ext_w.adj, 396.0, 420.0))
            A_v   = abs(ds_window_mean(rgrid_sc, ext_v.adj, 396.0, 420.0))
            mm_sc = ext_t.mismatch[i400]

            h_NL = DS_ROUGH_HEIGHT * A_dir / A_sc
            Us_rat = Us_inc_99 / Us_dir_99
            h_U = h_NL * Us_rat
            lr = lam_ref[re]
            push!(rows, (
                model=m_str, R0_base=R0_b, re=re,
                Nz_dir=Nz_dir, Nz_scat=Nz_sc, K=tb.K,
                zeta_r_delta=zeta_r, zeta_s99_delta=zeta_s99,
                resid_dir=res_dir, resid_scat=res_sc,
                A_dir=A_dir, A_dir_fit=A_dir_fit, mm_dir=mm_dir,
                A_scat=A_sc, A_scat_fit=A_sf, mm_scat=mm_sc,
                vol_over_wall=A_v / A_w,
                Us_dir_99=Us_dir_99, Us_inc_99=Us_inc_99, Us_ratio=Us_rat,
                hstar_NL=h_NL, hstar_U=h_U,
                A_dir_vs_lam=A_dir / lr.dir, A_scat_vs_lam=A_sc / lr.scat, hstar_NL_vs_lam=h_NL / lr.hstar,
            ))
            @printf("  %-2s R0=%.0f Re=%d (K=%.4f): A_dir=%.3e (%.2fx lam) | A_scat=%.3e (%.2fx lam) v/w=%.2f | h*_NL=%.3e (%.2fx lam) | h*_U=%.3e\n",
                    m_str, R0_b, re, tb.K, A_dir, A_dir / lr.dir, A_sc, A_sc / lr.scat, A_v / A_w, h_NL, h_NL / lr.hstar, h_U)
        end
    end
    _write_csv(joinpath(out_dir, "turbulent_2d_envelope_check.csv"),
               ["model", "R0_base", "re", "Nz_dir", "Nz_scat", "K", "zeta_r_delta", "zeta_s99_delta",
                "resid_dir", "resid_scat", "A_dir", "A_dir_fit", "mm_dir",
                "A_scat", "A_scat_fit", "mm_scat", "vol_over_wall",
                "Us_dir_99", "Us_inc_99", "Us_ratio", "hstar_NL", "hstar_U",
                "A_dir_vs_lam", "A_scat_vs_lam", "hstar_NL_vs_lam"], rows)
    return rows
end

# ------------------------------------------------------------------------------
# Task 4B: 1D stator-BL operator Green's function gain |U_s(zeta_s99)| / ||f||
# ------------------------------------------------------------------------------
function run_task4b_stator_operator(out_dir)
    println("\n=== Task 4B: 1D stator-BL operator transfer gain (SA / ML) ===")
    R0 = 304.0
    N1d = 149
    rows = NamedTuple[]
    for re in (1000, 2000)
        s = sqrt(Float64(re))
        for (m_sym, m_str) in ((:sa, "SA"), (:mixing_length, "ML"))
            tb = cavity_baseflow_turb(Float64(re), R0; N=300, model=m_sym)
            b = tb.base
            e99 = stator_eddy_viscosity(b, R0; edge=:first99)
            zeta_s99 = s * (1.0 - e99.delta_s)
            z99_frac = 1.0 - e99.delta_s
            nut_prof = [bary_interp(b.z, tb.nut, z) for z in range(0, 1; length=2)] # placeholder replaced below
            # Evaluate on LST grid
            op_ref = cavity_pencil(b, R0, DS_NT / R0, DS_OM / R0; N=N1d, pressure=:PN2)
            j_s99 = argmin(abs.(op_ref.z .- z99_frac))
            nut_lst = [bary_interp(b.z, tb.nut, z) for z in op_ref.z]
            nut_w = max.(nut_lst, 0.0) .* (op_ref.z .> 0.5)
            nut_w ./= max(maximum(nut_w), eps())
            nut_w[1] = 0.0; nut_w[end] = 0.0

            # Measure Us at zeta_s99 per unit |f|_L2 for (16, alpha=0.494) and long waves (nf, alpha=0.10)
            function eval_gain(n_em, alpha_em)
                op = cavity_pencil(b, R0, n_em / R0, (DS_OM - n_em) / R0; N=N1d, pressure=:PN2)
                P = op.raw[1] + alpha_em * op.raw[2] + alpha_em^2 * op.raw[3]
                n = op.n
                # Force profile weighted by nut(z) in (r, theta) directions equally normalized
                rhs_r = zeros(ComplexF64, 4n); rhs_r[1:n] .= nut_w
                rhs_t = zeros(ComplexF64, 4n); rhs_t[n+1:2n] .= nut_w
                qr = zeros(ComplexF64, 4n); qt = zeros(ComplexF64, 4n)
                qr[op.keep] .= P[op.keep, op.keep] \ rhs_r[op.keep]
                qt[op.keep] .= P[op.keep, op.keep] \ rhs_t[op.keep]
                Ur = R0 * hypot(abs(qr[j_s99]), abs(qr[n + j_s99]))
                Ut = R0 * hypot(abs(qt[j_s99]), abs(qt[n + j_s99]))
                U_iso = hypot(Ur, Ut) / sqrt(2.0)
                return (; Ur, Ut, U_iso)
            end

            g_dir = eval_gain(DS_NT, 0.4942)
            for nf in (-11, -10, -9, -8)
                g_long = eval_gain(nf, 0.10)
                ratio_iso = g_long.U_iso / g_dir.U_iso
                ratio_r   = g_long.Ur / g_dir.Ur
                push!(rows, (
                    re=re, R0=R0, model=m_str, nf=nf,
                    alpha_short=0.4942, alpha_long=0.10, zeta_s99=zeta_s99,
                    G_op_short_iso=g_dir.U_iso, G_op_long_iso=g_long.U_iso,
                    op_ratio_iso=ratio_iso, op_ratio_r=ratio_r,
                ))
                @printf("  %s Re=%d nf=%3d: G_op(long)/G_op(short) iso=%.3f, r=%.3f\n",
                        m_str, re, nf, ratio_iso, ratio_r)
            end
        end
    end
    _write_csv(joinpath(out_dir, "stator_1d_operator_gain.csv"),
               ["re", "R0", "model", "nf", "alpha_short", "alpha_long", "zeta_s99",
                "G_op_short_iso", "G_op_long_iso", "op_ratio_iso", "op_ratio_r"], rows)
    return rows
end

function main()
    BLAS.set_num_threads(2)
    out_dir = joinpath(@__DIR__, "results", "jfm_audit_supplements")
    mkpath(out_dir)
    run_task1_direct_extended(out_dir)
    run_task2_abs_budget(out_dir)
    run_task3_stationary_vs_travelling(out_dir)
    run_task4a_turb_2d(out_dir)
    run_task4b_stator_operator(out_dir)
    println("\nAll rigorous supplementary HLNS/LST checks completed.")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
