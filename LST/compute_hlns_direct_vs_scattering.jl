# Direct smooth-wall versus roughness-scattering competition.
include(joinpath(@__DIR__, "HLNSHelpers.jl"))
using LinearAlgebra, Printf, Statistics

const DS_OUT = joinpath(@__DIR__, "results", "hlns_direct_vs_scattering")
const DS_RNAMES = (1000, 2000)
const DS_NFS = (-11, -10, -8)
const DS_RADII = 348.0:1.0:420.0
const DS_CENTER = 304.0
const DS_CARRIER = 0.10
const DS_D1 = 0.045 * sqrt(1000.0)
const DS_ZWIDTH = 0.02 * sqrt(1000.0)
const DS_ROUGH_WIDTH = 10.0
const DS_ROUGH_HEIGHT = 0.01
const DS_NT = 16
const DS_OM = 8.0
const DS_ROTOR_FIT_ZMAX = 6.0
const DS_WINDOW_WIDTH = 8.0

function ds_direct_rhs(Zg, R, carrier)
    return first(nl_stator_rhs_2d(Zg, R; r0=DS_CENTER, W_f=12.0, n_em=DS_NT, alpha_em=carrier))
end

function ds_rough_height(R, κ)
    DS_ROUGH_HEIGHT .* exp.(-0.5 .* ((R.r .- DS_CENTER) ./ DS_ROUGH_WIDTH).^2) .* cis.(κ .* (R.r .- DS_CENTER))
end

function ds_rough_rhs(Zg, R, height)
    rotor(r) = begin
        j = searchsortedfirst(R.r, r)
        (-r * Zg.Fz[1] * height[j], -r * Zg.Gz[1] * height[j], 0)
    end
    hlns_rhs(Zg, R; rotor)
end

function ds_scatter_rhs(Zg, R, incident, rough, height, nf, nh)
    di = ie_velocity_gradient(incident, Zg, R)
    dr = ie_velocity_gradient(rough, Zg, R)
    src = map((a, b) -> -(a .+ b),
              ie_cylindrical_advection(rough, incident, di, nf, R),
              ie_cylindrical_advection(incident, rough, dr, nh, R))
    wall = map(f -> -height .* f[1, :], di.axial)
    body(r, ζ) = ntuple(c -> src[c][searchsortedfirst(Zg.ζ, ζ), searchsortedfirst(R.r, r)], 3)
    rotor(r) = begin
        j = searchsortedfirst(R.r, r)
        (wall[1][j], wall[2][j], wall[3][j])
    end
    total = hlns_rhs(Zg, R; body, rotor)
    wall_rhs = hlns_rhs(Zg, R; rotor)
    return total, wall_rhs, total - wall_rhs
end

function ds_sections(Zg, R; radii=DS_RADII)
    # Use a fixed physical rotor-layer fit height (0 < ζ/δ <= 6.0) independent of gap width Re_h.
    rotor = findall(z -> 0 < z <= DS_ROTOR_FIT_ZMAX, Zg.ζ)
    weights = (Zg.ζ[rotor .+ 1] .- Zg.ζ[rotor .- 1]) ./ 2
    guess = ALPHA_SEED
    map(radii) do r
        i = round(Int, (r - first(R.r)) / R.dr) + 1
        @assert isapprox(R.r[i], r)
        op = local_pencil(Zg, r, DS_NT, OMEGA_LAB)
        α, mode = v2_state(op, Zg, guess)
        guess = α
        project = adjoint_projection(op, α, mode[op.keep])
        shape = reshape(mode[1:3Zg.n], Zg.n, 3)[rotor, :]
        (; r, i, α, keep=op.keep, project, shape, rotor, weights)
    end
end

function ds_fold_factor(sections)
    radii = getproperty.(sections, :r)
    αj = getproperty.(sections, :α)
    phase = vcat(0.0im, cumsum(diff(radii) .* (αj[1:end-1] .+ αj[2:end]) ./ 2))
    return exp.(-im .* phase)
end

function ds_extract_all(q, Zg, R, sections, fold)
    f = collocated_state(q, Zg, R)
    nz = Zg.n
    adj_raw = [ie_project(f, s) for s in sections]
    fits = [fit_rotor_shape(s.shape, reshape(view(f.state, 1:3nz, s.i), nz, 3)[s.rotor, :], s.weights)
            for s in sections]
    fit_raw = first.(fits)
    mismatch = last.(fits)
    return (; adj = adj_raw .* fold, fit = fit_raw .* fold, mismatch)
end

function ds_window_mean(radii, values, lo, hi)
    return window_average(radii, values, lo, hi)
end

function ds_weight_rhs(rhs, weight, Zg)
    q = copy(rhs)
    factors = repeat(repeat(weight; inner=Zg.n), 3)
    q[1:length(factors)] .*= factors
    return q
end

function ds_source_rows(rhs, Zg, R, label)
    f = velocity_field(rhs, Zg, R)
    [(label=label, r=R.r[i],
      norm=sqrt(sum(abs2, view(f.u, 2:size(f.u, 1)-1, i)) +
                sum(abs2, view(f.v, 2:size(f.v, 1)-1, i)) +
                sum(abs2, view(f.w, 2:size(f.w, 1)-1, i)))) for i in eachindex(R.r)]
end

function ds_edge(v, Zg, R, base, r=DS_CENTER)
    j = searchsortedfirst(R.r, r)
    zeta = ie_layer_edges(base)[1] * Zg.Z
    ntuple(c -> bary_interp(Zg.ζ, view(c == 1 ? v.u : c == 2 ? v.v : v.w, :, j), zeta), 3)
end

function ds_local_hstar_pair(re, nf; r=DS_CENTER)
    base = cavity_baseflow(Float64(re); N=300)
    N = 149
    ω = DS_OM / r
    target = cavity_pencil(base, r, DS_NT / r, ω; N, pressure=:PN2)
    guess = ALPHA_SEED
    for rr in 330.0:-2.0:r
        opt_r = cavity_pencil(base, rr, DS_NT / rr, DS_OM / rr; N, pressure=:PN2)
        mr = refine_mode(opt_r.L0, opt_r.L1, opt_r.L2, guess)
        mr.converged || error("local target tracking failed at r=$rr for Re=$re")
        guess = mr.alpha
    end
    m = refine_mode(target.L0, target.L1, target.L2, guess)
    m.converged || error("local target mode failed for Re=$re")
    αt = m.alpha
    y = refine_mode(transpose(target.L0), transpose(target.L1), transpose(target.L2), αt).vector
    x = m.vector

    f_dir = nl_stator_rhs_1d_lst(target; r0=r, n_em=DS_NT, alpha_em=real(αt))
    Ldir = residue_coefficient(target, αt, x, y, f_dir[target.keep])
    nh = DS_NT - nf
    opf = cavity_pencil(base, r, nf / r, ω; N, pressure=:PN2)
    oph = cavity_pencil(base, r, nh / r, 0.0; N, pressure=:PN2)
    qf = zeros(ComplexF64, 4opf.n)
    P = opf.raw[1] + DS_CARRIER * opf.raw[2] + DS_CARRIER^2 * opf.raw[3]
    f_inc = nl_stator_rhs_1d_lst(opf; r0=r, n_em=nf, alpha_em=DS_CARRIER)
    qf[opf.keep] .= P[opf.keep, opf.keep] \ f_inc[opf.keep]
    κ = real(αt) - DS_CARRIER
    qh = roughness_response(oph, κ)
    src = scattering_rhs(target, αt, qh, κ, nh / r, qf, DS_CARRIER, nf / r)
    Lhf = residue_coefficient(target, αt, x, y, src.total)
    h_pw = abs(Ldir) / abs(Lhf) * sqrt(Float64(re))
    gauss_factor = hypot(12.0, DS_ROUGH_WIDTH) / DS_ROUGH_WIDTH
    return (; h_pw, h_gauss = h_pw * gauss_factor)
end

ds_local_hstar(re, nf; r=DS_CENTER) = ds_local_hstar_pair(re, nf; r=r).h_gauss

function ds_run_direct_case(re, N, dr; inner=220.0, outer=460.0, inner_width=40.0, outer_width=30.0, radii=348.0:1.0:400.0)
    println("Direct check: Re=$re N=$N dr=$dr r in [$inner, $outer]")
    base = cavity_baseflow(Float64(re); N=300)
    Zg = zgrid(base, N)
    R = rops(inner, dr; outer)
    sig = sponge_profile(R; inner_width, inner_strength=4.0,
                         outer_width, outer_strength=4.0)
    sections = ds_sections(Zg, R; radii)
    rgrid = getproperty.(sections, :r)
    fold = ds_fold_factor(sections)
    at304, _ = v2_state(local_pencil(Zg, DS_CENTER, DS_NT, OMEGA_LAB), Zg, ALPHA_SEED)
    op_t, tF = ie_factored_operator(Zg, R, DS_NT, DS_OM, sig)
    qdir, erd = ie_solve(tF, op_t, ds_direct_rhs(Zg, R, real(at304)), "direct Re=$re N=$N dr=$dr")
    d = ds_extract_all(qdir, Zg, R, sections, fold)

    adj348 = abs(d.adj[1])
    fit348 = abs(d.fit[1])
    adj_win = abs(ds_window_mean(rgrid, d.adj, 360.0, 384.0))
    fit_win = abs(ds_window_mean(rgrid, d.fit, 360.0, 384.0))
    i348 = 1
    i360 = searchsortedfirst(rgrid, 360.0)
    i384 = searchsortedfirst(rgrid, 384.0)
    mmax = maximum(d.mismatch[i360:i384])

    @printf("  residual=%.2e | adj(348)=%.4e fit(348)=%.4e | adj[360..384]=%.4e fit[360..384]=%.4e | mismatch(348/360/384/max)=%.3f/%.3f/%.3f/%.3f\n",
            erd, adj348, fit348, adj_win, fit_win, d.mismatch[i348], d.mismatch[i360], d.mismatch[i384], mmax)
    row = (re, N, dr, size(op_t, 1), erd, adj348, fit348, adj_win, fit_win,
           d.mismatch[i348], d.mismatch[i360], d.mismatch[i384], mmax)
    op_t = nothing; tF = nothing; qdir = nothing
    GC.gc()
    return row, rgrid, d
end

function ds_run_direct_check(; only_re2000_high=false)
    BLAS.set_num_threads(2)
    mkpath(DS_OUT)
    outpath = joinpath(DS_OUT, "direct_convergence.csv")
    specs = if only_re2000_high
        [(2000, 112, 0.5, 230.0, 430.0, 30.0, 30.0, 348.0:1.0:390.0),
         (2000, 128, 0.5, 230.0, 430.0, 30.0, 30.0, 348.0:1.0:390.0)]
    else
        [(1000, 64, 0.5, 220.0, 460.0, 40.0, 30.0, 348.0:1.0:400.0),
         (1000, 72, 0.25, 220.0, 460.0, 40.0, 30.0, 348.0:1.0:400.0),
         (2000, 64, 0.5, 220.0, 460.0, 40.0, 30.0, 348.0:1.0:400.0),
         (2000, 72, 0.25, 220.0, 460.0, 40.0, 30.0, 348.0:1.0:400.0),
         (2000, 80, 0.5, 230.0, 430.0, 30.0, 30.0, 348.0:1.0:390.0),
         (2000, 96, 0.5, 230.0, 430.0, 30.0, 30.0, 348.0:1.0:390.0),
         (2000, 112, 0.5, 230.0, 430.0, 30.0, 30.0, 348.0:1.0:390.0),
         (2000, 128, 0.5, 230.0, 430.0, 30.0, 30.0, 348.0:1.0:390.0)]
    end
    mode = (only_re2000_high && isfile(outpath)) ? "a" : "w"
    open(outpath, mode) do io
        if mode == "w"
            println(io, "re,N,dr,unknowns,residual,adj_at_348,fit_at_348,adj_win360_384,fit_win360_384,mismatch_348,mismatch_360,mismatch_384,mismatch_max_360_384")
        end
        for (re, N, dr, inner, outer, inner_width, outer_width, radii) in specs
            row, rgrid, d = ds_run_direct_case(re, N, dr; inner, outer, inner_width, outer_width, radii)
            println(io, join(row, ','))
            flush(io)
            flush(stdout)
            if re == 2000 && N == 128
                open(joinpath(DS_OUT, "direct_re2000_n128.csv"), "w") do pio
                    println(pio, "r,dir_adj_abs,dir_fit_abs,dir_fit_mismatch,dir_adj_re,dir_adj_im,dir_fit_re,dir_fit_im")
                    for k in eachindex(rgrid)
                        println(pio, join((rgrid[k], abs(d.adj[k]), abs(d.fit[k]), d.mismatch[k],
                                           real(d.adj[k]), imag(d.adj[k]), real(d.fit[k]), imag(d.fit[k])), ','))
                    end
                end
            end
        end
    end
    println("Direct-path convergence check written to $outpath")
end

function ds_run_for_re(out, re; N, dr, save_nf_fields=-8, nfs=DS_NFS)
    println("=== Running Re_h=$re (N=$N, dr=$dr, r in [180, 550]) ===")
    base = cavity_baseflow(Float64(re); N=300)
    Zg = zgrid(base, N)
    R = rops(180.0, dr; outer=550.0)
    sig = sponge_profile(R; inner_width=40.0, inner_strength=4.0,
                         outer_width=30.0, outer_strength=4.0)
    sections = ds_sections(Zg, R; radii=DS_RADII)
    radii = getproperty.(sections, :r)
    fold = ds_fold_factor(sections)

    # Factor target operator (n=16, ω_R=8) ONCE per Re_h and solve direct path.
    at304, _ = v2_state(local_pencil(Zg, DS_CENTER, DS_NT, OMEGA_LAB), Zg, ALPHA_SEED)
    op_t, tF = ie_factored_operator(Zg, R, DS_NT, DS_OM, sig)
    qdir, erd = ie_solve(tF, op_t, ds_direct_rhs(Zg, R, real(at304)), "direct Re=$re")
    dir_ext = ds_extract_all(qdir, Zg, R, sections, fold)
    @printf("  direct Re=%d: residual=%.2e | adj[360..384]=%.4e fit[360..384]=%.4e mismatch(360)=%.3f\n",
            re, erd, abs(ds_window_mean(radii, dir_ext.adj, 360.0, 384.0)),
            abs(ds_window_mean(radii, dir_ext.fit, 360.0, 384.0)),
            dir_ext.mismatch[searchsortedfirst(radii, 360.0)])

    results = NamedTuple[]
    for nf in nfs
        nh = DS_NT - nf
        op_in, iF = ie_factored_operator(Zg, R, nf, DS_OM, sig)
        rhs_i = v2_source_rhs(Zg, R, :radial, DS_D1; n_em=nf, alpha_em=DS_CARRIER)
        qi, eri = ie_solve(iF, op_in, rhs_i, "incident Re=$re nf=$nf")
        incident = velocity_field(qi, Zg, R)
        op_in = nothing; iF = nothing; GC.gc()

        op_h, hF = ie_factored_operator(Zg, R, nh, 0.0, sig)
        qhκ = real(at304) - DS_CARRIER
        height = ds_rough_height(R, qhκ)
        qh, erh = ie_solve(hF, op_h, ds_rough_rhs(Zg, R, height), "roughness Re=$re nh=$nh")
        rough = velocity_field(qh, Zg, R)
        op_h = nothing; hF = nothing; GC.gc()

        total_rhs, wall_rhs, vol_rhs = ds_scatter_rhs(Zg, R, incident, rough, height, nf, nh)
        qtot, ert = ie_solve(tF, op_t, total_rhs, "scatter Re=$re nf=$nf")
        qwall, erw = ie_solve(tF, op_t, wall_rhs, "wall Re=$re nf=$nf")
        qvol, erv = ie_solve(tF, op_t, vol_rhs, "volume Re=$re nf=$nf")

        nearw(r) = 0.5 * (1 + cospi(clamp((abs(r - DS_CENTER) - 20) / 18, 0, 1)))
        near = [nearw(r) for r in R.r]
        qnear, ern = ie_solve(tF, op_t, ds_weight_rhs(total_rhs, near, Zg), "near Re=$re nf=$nf")

        scat_ext = ds_extract_all(qtot, Zg, R, sections, fold)
        wall_ext = ds_extract_all(qwall, Zg, R, sections, fold)
        vol_ext = ds_extract_all(qvol, Zg, R, sections, fold)
        near_ext = ds_extract_all(qnear, Zg, R, sections, fold)
        sources = ds_source_rows(vol_rhs, Zg, R, "volume_full")

        if re == 1000 && nf == save_nf_fields
            open(joinpath(out, "fields_re1000_nf$(nf).csv"), "w") do io
                println(io, "field,r,zeta_over_delta,value")
                for (label, q) in (("direct", qdir), ("incident", qi), ("scattered", qtot))
                    v = velocity_field(q, Zg, R)
                    for i in eachindex(R.r), j in eachindex(Zg.ζ)
                        println(io, join((label, R.r[i], Zg.ζ[j], abs(v.v[j, i])), ','))
                    end
                end
            end
            open(joinpath(out, "source_fields_re1000_nf$(nf).csv"), "w") do io
                println(io, "field,r,zeta_over_delta,value")
                v = velocity_field(vol_rhs, Zg, R)
                vh = velocity_field(qh, Zg, R)
                for i in eachindex(R.r), j in eachindex(Zg.ζ)
                    cross = sqrt(abs2(v.u[j, i]) + abs2(v.v[j, i]) + abs2(v.w[j, i]))
                    tail = sqrt(abs2(vh.u[j, i]) + abs2(vh.v[j, i]) + abs2(vh.w[j, i]))
                    println(io, join(("cross_source", R.r[i], Zg.ζ[j], cross), ','))
                    println(io, join(("roughness_wake", R.r[i], Zg.ζ[j], tail), ','))
                end
            end
        end

        einc = ds_edge(incident, Zg, R, base, DS_CENTER)
        edge_norm = sqrt(abs2(einc[1]) + abs2(einc[2]))
        h_loc_pair = ds_local_hstar_pair(re, nf)
        push!(results, (; re, nf, nh, radii, dir_ext, scat_ext, wall_ext, vol_ext, near_ext,
                        erd, eri, erh, ert, erw, erv, ern, source_rows=sources,
                        edge_norm, αtarget=real(at304), κ=qhκ,
                        h_local=h_loc_pair.h_gauss, h_local_pw=h_loc_pair.h_pw))
        flush(stdout)
    end
    op_t = nothing; tF = nothing; qdir = nothing
    GC.gc()
    return results
end

function ds_load_converged_direct(path=joinpath(DS_OUT, "direct_convergence.csv"))
    targets = Dict(1000 => (72, 0.25), 2000 => (128, 0.5))
    out = Dict{Int,NamedTuple{(:adj_win, :fit_win),Tuple{Float64,Float64}}}()
    isfile(path) || return out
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
            out[re] = (
                adj_win = parse(Float64, f[col["adj_win360_384"]]),
                fit_win = parse(Float64, f[col["fit_win360_384"]]),
            )
        end
    end
    return out
end

function ds_reprocess_refined()
    out = joinpath(DS_OUT, "refined")
    amp_path = joinpath(out, "amplitudes.csv")
    sum_path = joinpath(out, "case_summary.csv")
    conv_direct = ds_load_converged_direct()
    @assert haskey(conv_direct, 1000) && haskey(conv_direct, 2000) "Missing converged direct runs"

    # Preserve alpha_target, kappa, edge_norm from existing summary
    meta = Dict{Tuple{Int,Int},NamedTuple{(:alpha_target, :kappa, :edge_norm),Tuple{Float64,Float64,Float64}}}()
    sum_lines = readlines(sum_path)
    shdr = split(strip(sum_lines[1]), ',')
    scol = Dict(h => i for (i, h) in enumerate(shdr))
    for line in sum_lines[2:end]
        isempty(strip(line)) && continue
        f = split(strip(line), ',')
        re = parse(Int, f[scol["re"]]); nf = parse(Int, f[scol["nf"]])
        meta[(re, nf)] = (
            alpha_target = parse(Float64, f[scol["alpha_target"]]),
            kappa = parse(Float64, f[scol["kappa"]]),
            edge_norm = parse(Float64, f[scol["edge_norm"]]),
        )
    end

    # Parse complex radial profiles from refined/amplitudes.csv
    amp_lines = readlines(amp_path)
    ahdr = split(strip(amp_lines[1]), ',')
    acol = Dict(h => i for (i, h) in enumerate(ahdr))
    grouped = Dict{Tuple{Int,Int},Vector{NamedTuple}}()
    for line in amp_lines[2:end]
        isempty(strip(line)) && continue
        f = split(strip(line), ',')
        key = (parse(Int, f[acol["re"]]), parse(Int, f[acol["nf"]]))
        push!(get!(grouped, key, NamedTuple[]), (
            r = parse(Float64, f[acol["r"]]),
            dir_adj_abs = parse(Float64, f[acol["dir_adj_abs"]]),
            scat_adj = complex(parse(Float64, f[acol["scat_adj_re"]]), parse(Float64, f[acol["scat_adj_im"]])),
            scat_fit = complex(parse(Float64, f[acol["scat_fit_re"]]), parse(Float64, f[acol["scat_fit_im"]])),
            scat_mismatch = parse(Float64, f[acol["scat_fit_mismatch"]]),
            near_abs = parse(Float64, f[acol["near_adj_abs"]]),
            wall_abs = parse(Float64, f[acol["wall_adj_abs"]]),
            vol_abs = parse(Float64, f[acol["vol_adj_abs"]]),
        ))
    end

    open(sum_path, "w") do io
        println(io, "re,nf,alpha_target,kappa,edge_norm,dir_adj_win,dir_fit_win,dir_adj_n64_raw,scat_adj_348,scat_adj_win,scat_fit_win,scat_mismatch_400,scat_adj_win360,scat_mismatch_360,wall_adj_win,vol_adj_win,near_adj_win,hstar_adj,hstar_local,hstar_local_pw,sens_adj_win")
        for re in DS_RNAMES, nf in DS_NFS
            rows = sort(grouped[(re, nf)]; by=x -> x.r)
            r = [x.r for x in rows]
            dir_n64_raw = ds_window_mean(r, [x.dir_adj_abs for x in rows], 360.0, 384.0)
            da_w = conv_direct[re].adj_win
            df_w = conv_direct[re].fit_win
            sa348 = abs(rows[1].scat_adj)
            sa_w = abs(ds_window_mean(r, [x.scat_adj for x in rows], 396.0, 420.0))
            sf_w = abs(ds_window_mean(r, [x.scat_fit for x in rows], 396.0, 420.0))
            sa_360 = abs(ds_window_mean(r, [x.scat_adj for x in rows], 360.0, 384.0))
            wa_w = ds_window_mean(r, [x.wall_abs for x in rows], 396.0, 420.0)
            va_w = ds_window_mean(r, [x.vol_abs for x in rows], 396.0, 420.0)
            na_w = ds_window_mean(r, [x.near_abs for x in rows], 396.0, 420.0)
            i360 = searchsortedfirst(r, 360.0)
            i400 = searchsortedfirst(r, 400.0)
            h_adj = DS_ROUGH_HEIGHT * da_w / sa_w
            h_loc = ds_local_hstar_pair(re, nf)
            m = meta[(re, nf)]
            sens = sa_w / m.edge_norm
            @printf("Re=%d nf=%3d: dir=%.4e | scat[396..420]=%.4e (fit=%.4e, mm400=%.3f) vs [360..384]=%.4e | h*_glob=%.3e h*_loc_g=%.3e (pw=%.3e) sens=%.4f\n",
                    re, nf, da_w, sa_w, sf_w, rows[i400].scat_mismatch, sa_360,
                    h_adj, h_loc.h_gauss, h_loc.h_pw, sens)
            println(io, join((re, nf, m.alpha_target, m.kappa, m.edge_norm,
                              da_w, df_w, dir_n64_raw, sa348, sa_w, sf_w,
                              rows[i400].scat_mismatch, sa_360, rows[i360].scat_mismatch,
                              wa_w, va_w, na_w, h_adj, h_loc.h_gauss, h_loc.h_pw, sens), ','))
        end
    end
    println("Reprocessed $sum_path with clean [396, 420] plateau, converged direct values, and finite-width 1D factor")
end

function ds_main()
    BLAS.set_num_threads(2)
    if "--direct-check" in ARGS
        ds_run_direct_check(; only_re2000_high=false)
        return
    elseif "--direct-re2000" in ARGS
        ds_run_direct_check(; only_re2000_high=true)
        return
    elseif "--reprocess" in ARGS
        ds_reprocess_refined()
        return
    elseif "--append-nf-11" in ARGS
        out = joinpath(DS_OUT, "refined")
        results = NamedTuple[]
        for re in DS_RNAMES
            append!(results, ds_run_for_re(out, re; N=64, dr=0.5, save_nf_fields=0, nfs=(-11,)))
        end
        amp_path = joinpath(out, "amplitudes.csv")
        old_amp = filter(l -> !isempty(strip(l)) && !startswith(l, "1000,-11,") && !startswith(l, "2000,-11,"), readlines(amp_path))
        open(amp_path, "w") do io
            for l in old_amp
                println(io, l)
            end
            for x in results, k in eachindex(x.radii)
                da = x.dir_ext.adj[k]; df = x.dir_ext.fit[k]; dm = x.dir_ext.mismatch[k]
                sa = x.scat_ext.adj[k]; sf = x.scat_ext.fit[k]; sm = x.scat_ext.mismatch[k]
                na = x.near_ext.adj[k]; wa = x.wall_ext.adj[k]; va = x.vol_ext.adj[k]
                println(io, join((x.re, x.nf, x.radii[k],
                                  abs(da), abs(df), dm, abs(sa), abs(sf), sm, abs(na), abs(wa), abs(va),
                                  real(da), imag(da), real(sa), imag(sa), real(df), imag(df), real(sf), imag(sf)), ','))
            end
        end
        sum_path = joinpath(out, "case_summary.csv")
        conv_direct = ds_load_converged_direct()
        old_sum = filter(l -> !isempty(strip(l)) && !startswith(l, "1000,-11,") && !startswith(l, "2000,-11,"), readlines(sum_path))
        open(sum_path, "w") do io
            for l in old_sum
                println(io, l)
            end
            for x in results
                r = x.radii
                dir_raw = abs(ds_window_mean(r, x.dir_ext.adj, 360.0, 384.0))
                da_w = haskey(conv_direct, x.re) ? conv_direct[x.re].adj_win : dir_raw
                df_w = haskey(conv_direct, x.re) ? conv_direct[x.re].fit_win : abs(ds_window_mean(r, x.dir_ext.fit, 360.0, 384.0))
                sa348 = abs(x.scat_ext.adj[1])
                sa_w = abs(ds_window_mean(r, x.scat_ext.adj, 396.0, 420.0))
                sf_w = abs(ds_window_mean(r, x.scat_ext.fit, 396.0, 420.0))
                sa_360 = abs(ds_window_mean(r, x.scat_ext.adj, 360.0, 384.0))
                wa_w = abs(ds_window_mean(r, x.wall_ext.adj, 396.0, 420.0))
                va_w = abs(ds_window_mean(r, x.vol_ext.adj, 396.0, 420.0))
                na_w = abs(ds_window_mean(r, x.near_ext.adj, 396.0, 420.0))
                i360 = searchsortedfirst(r, 360.0)
                i400 = searchsortedfirst(r, 400.0)
                h_adj = DS_ROUGH_HEIGHT * da_w / sa_w
                sens = sa_w / x.edge_norm
                println(io, join((x.re, x.nf, x.αtarget, x.κ, x.edge_norm,
                                  da_w, df_w, dir_raw, sa348, sa_w, sf_w, x.scat_ext.mismatch[i400],
                                  sa_360, x.scat_ext.mismatch[i360],
                                  wa_w, va_w, na_w, h_adj, x.h_local, x.h_local_pw, sens), ','))
            end
        end
        ds_reprocess_refined()
        return
    end
    refined = "--refined" in ARGS
    out = joinpath(DS_OUT, refined ? "refined" : "coarse")
    mkpath(out)
    N, dr = refined ? (64, 0.5) : (52, 1.0)
    results = NamedTuple[]
    for re in DS_RNAMES
        append!(results, ds_run_for_re(out, re; N, dr, save_nf_fields=-8))
    end

    open(joinpath(out, "amplitudes.csv"), "w") do io
        println(io, "re,nf,r,dir_adj_abs,dir_fit_abs,dir_fit_mismatch,scat_adj_abs,scat_fit_abs,scat_fit_mismatch,near_adj_abs,wall_adj_abs,vol_adj_abs,dir_adj_re,dir_adj_im,scat_adj_re,scat_adj_im,dir_fit_re,dir_fit_im,scat_fit_re,scat_fit_im")
        for x in results, k in eachindex(x.radii)
            da = x.dir_ext.adj[k]; df = x.dir_ext.fit[k]; dm = x.dir_ext.mismatch[k]
            sa = x.scat_ext.adj[k]; sf = x.scat_ext.fit[k]; sm = x.scat_ext.mismatch[k]
            na = x.near_ext.adj[k]; wa = x.wall_ext.adj[k]; va = x.vol_ext.adj[k]
            println(io, join((x.re, x.nf, x.radii[k],
                              abs(da), abs(df), dm, abs(sa), abs(sf), sm, abs(na), abs(wa), abs(va),
                              real(da), imag(da), real(sa), imag(sa), real(df), imag(df), real(sf), imag(sf)), ','))
        end
    end

    conv_direct = ds_load_converged_direct()
    open(joinpath(out, "case_summary.csv"), "w") do io
        println(io, "re,nf,alpha_target,kappa,edge_norm,dir_adj_win,dir_fit_win,dir_adj_n64_raw,scat_adj_348,scat_adj_win,scat_fit_win,scat_mismatch_400,scat_adj_win360,scat_mismatch_360,wall_adj_win,vol_adj_win,near_adj_win,hstar_adj,hstar_local,hstar_local_pw,sens_adj_win")
        for x in results
            r = x.radii
            dir_raw = abs(ds_window_mean(r, x.dir_ext.adj, 360.0, 384.0))
            da_w = haskey(conv_direct, x.re) ? conv_direct[x.re].adj_win : dir_raw
            df_w = haskey(conv_direct, x.re) ? conv_direct[x.re].fit_win : abs(ds_window_mean(r, x.dir_ext.fit, 360.0, 384.0))
            sa348 = abs(x.scat_ext.adj[1])
            sa_w = abs(ds_window_mean(r, x.scat_ext.adj, 396.0, 420.0))
            sf_w = abs(ds_window_mean(r, x.scat_ext.fit, 396.0, 420.0))
            sa_360 = abs(ds_window_mean(r, x.scat_ext.adj, 360.0, 384.0))
            wa_w = abs(ds_window_mean(r, x.wall_ext.adj, 396.0, 420.0))
            va_w = abs(ds_window_mean(r, x.vol_ext.adj, 396.0, 420.0))
            na_w = abs(ds_window_mean(r, x.near_ext.adj, 396.0, 420.0))
            i360 = searchsortedfirst(r, 360.0)
            i400 = searchsortedfirst(r, 400.0)
            h_adj = DS_ROUGH_HEIGHT * da_w / sa_w
            sens = sa_w / x.edge_norm
            println(io, join((x.re, x.nf, x.αtarget, x.κ, x.edge_norm,
                              da_w, df_w, dir_raw, sa348, sa_w, sf_w, x.scat_ext.mismatch[i400],
                              sa_360, x.scat_ext.mismatch[i360],
                              wa_w, va_w, na_w, h_adj, x.h_local, x.h_local_pw, sens), ','))
        end
    end
    println("direct vs scattering completed ($out)")
end

if abspath(PROGRAM_FILE) == @__FILE__
    ds_main()
end
