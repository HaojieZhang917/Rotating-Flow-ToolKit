# Export high-resolution spectrally interpolated 2D (r, zeta) fields for the
# inertial-wave waveguide scattering channel (nf = -11, nh = 27, omega = 8) at
# Re_h = 1000 (Nz = 64) and Re_h = 2000 (Nz = 72) across three stator source configs:
#   1) collocated narrow spot (rs = 304, Wf = 12)
#   2) St. Andrew's cross ray-aligned narrow spot (rs = 344 / 336, Wf = 12)
#   3) spatially distributed stator turbulent ring (rs = 304, Wf = 45)

include(joinpath(@__DIR__, "export_jfm_modal_fields.jl"))

const INERTIAL_2D_OUT = MODAL_AUDIT_OUT

function export_inertial_case(re::Int, N::Int, rs_aln::Float64; dr::Float64=0.5)
    nf = -11
    nh = DS_NT - nf  # 27
    mkpath(INERTIAL_2D_OUT)
    println("=== Exporting 2D Inertial-Wave Fields: Re_h=$re, Nz=$N, nf=$nf, nh=$nh, rs_aln=$rs_aln ===")
    flush(stdout)

    base = cavity_baseflow(Float64(re); N=300)
    Zg = zgrid(base, N)
    R = rops(180.0, dr; outer=550.0)
    sig = sponge_profile(R; inner_width=40.0, inner_strength=4.0,
                         outer_width=30.0, outer_strength=4.0)

    # Track Type-I mode along the full physical region [220, 500]
    sections, r_neutral = track_full_cavity_sections(Zg, R; r_lo=220.0, r_hi=500.0, step_r=1.0)
    adj_prof = continuous_adjoint_profile(Zg, DS_CENTER)
    zr, zs = ie_layer_edges(base)
    K = bary_interp(base.z, base.G, 0.5)
    at304 = adj_prof.α
    kappa = real(at304) - DS_CARRIER

    # Factor ONE 2D global HLNS operator at a time to keep peak RAM < 4 GB!
    # Step 2: steady roughness wake (nh = 27, omega = 0)
    height = ds_rough_height(R, kappa)
    rhs_h = ds_rough_rhs(Zg, R, height)
    A_h, F_h = factored_clean(Zg, R, nh, 0.0, sig)
    qh, _ = ie_solve(F_h, A_h, rhs_h, "inertial2d wake Re=$re")
    vh = velocity_field(qh, Zg, R)
    wake = (u=copy(vh.u), v=copy(vh.v), w=copy(vh.w))
    A_h = nothing; F_h = nothing; qh = nothing; vh = nothing; GC.gc(true)

    # Step 1: solve all three incident inertial-wave fields under ONE factorization of (nf=-11, omega=8)
    configs = [
        ("collocated", 304.0, 12.0),
        ("ray_aligned", rs_aln, 12.0),
        ("ring_Wf45", 304.0, 45.0),
    ]
    A_inc, F_inc = factored_clean(Zg, R, nf, DS_OM, sig)
    inc_results = NamedTuple[]
    i304 = searchsortedfirst(R.r, DS_CENTER)
    η = Zg.ζ ./ Zg.Z
    for (label, rs, wf) in configs
        rhs_i, src_nl = nl_stator_rhs_2d(Zg, R; r0=rs, W_f=wf, n_em=nf,
                                         alpha_em=DS_CARRIER, tilt_deg=STATOR_TILT_DEG)
        snl_mag = sqrt.(abs2.(src_nl[1]) .+ abs2.(src_nl[2]) .+ abs2.(src_nl[3]))
        qi, _ = ie_solve(F_inc, A_inc, rhs_i, "inertial2d inc $label Re=$re")
        vi = velocity_field(qi, Zg, R)
        inc = (u=copy(vi.u), v=copy(vi.v), w=copy(vi.w))
        ur304 = bary_interp(η, view(inc.u, :, i304), zr)
        vr304 = bary_interp(η, view(inc.v, :, i304), zr)
        edge_304 = hypot(abs(ur304), abs(vr304))
        rhs_s, _, _ = ds_scatter_rhs(Zg, R, inc, wake, height, nf, nh)
        push!(inc_results, (; label, rs, wf, inc_v=copy(inc.v), snl=snl_mag, edge_304, rhs_s))
    end
    A_inc = nothing; F_inc = nothing; wake = nothing; GC.gc(true)

    # Step 3: solve all three scattered fields under ONE factorization of (DS_NT=16, omega=8)
    A_out, F_out = factored_clean(Zg, R, DS_NT, DS_OM, sig)
    ns = length(sections)
    ref_idx = findfirst(s -> isapprox(s.r, first(DS_RADII); atol=1e-9), sections)
    fold_fac = ones(ComplexF64, ns)
    for k in (ref_idx+1):ns
        dr_s = sections[k].r - sections[k-1].r
        fold_fac[k] = fold_fac[k-1] * exp(-im * 0.5 * (sections[k-1].α + sections[k].α) * dr_s)
    end

    full_results = NamedTuple[]
    for item in inc_results
        qs, _ = ie_solve(F_out, A_out, item.rhs_s, "inertial2d scat $(item.label) Re=$re")
        vs = velocity_field(qs, Zg, R)
        fcol = collocated_state(qs, Zg, R)
        v_t1 = zeros(ComplexF64, Zg.n, ns)
        mm_444 = NaN
        win_vals = Float64[]
        for (k, sec) in enumerate(sections)
            i = sec.i
            c = ie_project(fcol, sec)
            v_t1[:, k] .= c .* sec.vel_mode[:, 2]
            if 432.0 <= sec.r <= 456.0
                push!(win_vals, abs(c * fold_fac[k]))
            end
            if isapprox(sec.r, 444.0; atol=1e-9)
                obs = hcat(vs.u[sec.rotor, i], vs.v[sec.rotor, i], vs.w[sec.rotor, i])
                _, mm_444 = fit_rotor_shape(sec.shape, obs, sec.weights)
            end
        end
        A_432_456 = mean(win_vals)
        @printf("  %-12s (rs=%.1f, Wf=%.1f): edge(304)=%.3e | A[432..456]=%.4e | mm(444)=%.3f\n",
                item.label, item.rs, item.wf, item.edge_304, A_432_456, mm_444)
        flush(stdout)
        push!(full_results, (; inc_v=item.inc_v, tot_v=copy(vs.v), t1_v=v_t1, snl=item.snl,
                             edge_304=item.edge_304, A_432_456, mm_444))
    end
    res_col, res_aln, res_rng = full_results[1], full_results[2], full_results[3]
    A_out = nothing; F_out = nothing; inc_results = nothing; GC.gc(true)

    # Exact Chebyshev barycentric interpolation onto uniform (r, zeta) output grid
    nz_out = 241
    z_out = collect(range(0.0, 1.0; length=nz_out))
    B = cheb_interp_matrix(Zg.ζ ./ Zg.Z, z_out)
    sec_i = [s.i for s in sections]
    sec_r = [s.r for s in sections]

    interp_col(M) = B * M[:, sec_i]
    v_inc_col = interp_col(res_col.inc_v)
    v_inc_aln = interp_col(res_aln.inc_v)
    v_inc_rng = interp_col(res_rng.inc_v)
    v_tot_col = interp_col(res_col.tot_v)
    v_tot_aln = interp_col(res_aln.tot_v)
    v_tot_rng = interp_col(res_rng.tot_v)
    v_t1_col  = B * res_col.t1_v
    v_t1_aln  = B * res_aln.t1_v
    v_t1_rng  = B * res_rng.t1_v
    snl_col   = abs.(interp_col(res_col.snl))
    snl_aln   = abs.(interp_col(res_aln.snl))

    # Core dispersion theoretical St. Andrew's cross slope (pure Batchelor core U_r = 0)
    f_cor = 2.0 * K
    sigma_c = (DS_OM + nf) - nf * K
    kh = hypot(DS_CARRIER, nf / DS_CENTER)
    s_ratio = abs(sigma_c) / f_cor
    mu_core = kh * s_ratio / sqrt(max(1.0 - s_ratio^2, 1e-12))
    ray_dr_dzeta = (DS_CARRIER / kh) * s_ratio / sqrt(max(1.0 - s_ratio^2, 1e-12))

    tag = joinpath(INERTIAL_2D_OUT, "re$(re)_n$(N)_nf-11")
    open(tag * "_2d_fields.csv", "w") do io
        println(io, "r,zeta,v_inc_col_abs,v_inc_col_re,v_inc_aln_abs,v_inc_aln_re," *
                    "v_inc_rng_abs,v_inc_rng_re,v_tot_col_abs,v_t1_col_abs," *
                    "v_tot_aln_abs,v_t1_aln_abs,v_tot_rng_abs,v_t1_rng_abs,snl_col_abs,snl_aln_abs," *
                    "v_tot_rng_re,v_t1_rng_re")
        for (k, rv) in enumerate(sec_r), j in 1:nz_out
            @printf(io, "%.2f,%.5f,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n",
                    rv, z_out[j] * Zg.Z,
                    abs(v_inc_col[j, k]), real(v_inc_col[j, k]),
                    abs(v_inc_aln[j, k]), real(v_inc_aln[j, k]),
                    abs(v_inc_rng[j, k]), real(v_inc_rng[j, k]),
                    abs(v_tot_col[j, k]), abs(v_t1_col[j, k]),
                    abs(v_tot_aln[j, k]), abs(v_t1_aln[j, k]),
                    abs(v_tot_rng[j, k]), abs(v_t1_rng[j, k]),
                    snl_col[j, k], snl_aln[j, k],
                    real(v_tot_rng[j, k]), real(v_t1_rng[j, k]))
        end
    end

    open(tag * "_meta.csv", "w") do io
        println(io, "re,Nz,Z,K,zr_delta,zs_delta,r_neutral,kappa,rs_aligned,sigma_c_over_f," *
                    "mu_core,ray_dr_dzeta,edge_col,edge_aln,edge_rng,A_col,A_aln,A_rng,mm_col,mm_aln,mm_rng")
        println(io, join((re, N, Zg.Z, K, zr * Zg.Z, zs * Zg.Z, r_neutral, kappa, rs_aln, s_ratio,
                          mu_core, ray_dr_dzeta, res_col.edge_304, res_aln.edge_304, res_rng.edge_304,
                          res_col.A_432_456, res_aln.A_432_456, res_rng.A_432_456,
                          res_col.mm_444, res_aln.mm_444, res_rng.mm_444), ','))
    end
    println("  Wrote $(tag)_2d_fields.csv and $(tag)_meta.csv")
    flush(stdout)
end

function main()
    BLAS.set_num_threads(2)
    f1000 = joinpath(INERTIAL_2D_OUT, "re1000_n64_nf-11_2d_fields.csv")
    if !isfile(f1000) || "--force" in ARGS
        export_inertial_case(1000, 64, 344.0)
    else
        println("Skipping Re_h=1000 (already exists: $f1000)")
    end
    export_inertial_case(2000, 72, 336.0)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
