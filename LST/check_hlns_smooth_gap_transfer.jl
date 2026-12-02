# Smooth-cavity transfer for two stator harmonics and two gap sizes.
include(joinpath(@__DIR__, "HLNSHelpers.jl"))

const GAP_OUTPUT = joinpath(@__DIR__, "results", "hlns_smooth_gap")
const GAP_RE = (1000, 2000)
const GAP_HARMONICS = (-9, -11)
const GAP_STATION = 330.0
const GAP_WIDTH = 32.0
const FORCE_DEPTH = 0.045sqrt(RE_H)
const FORCE_Z_WIDTH = 0.02sqrt(RE_H)
const EDGE_R_MIN = 220.0
const EDGE_R_MAX = 520.0
const SPECTRUM_T = range(-6.0, 6.0; length=481)

function trap_weights(x)
    w = diff(x) ./ 2
    return [first(w); w[1:end-1] .+ w[2:end]; last(w)]
end

function cosine_taper(r; left_zero=EDGE_R_MIN, flat_lo=270.0, flat_hi=420.0, right_zero=465.0)
    if r <= left_zero || r >= right_zero
        return 0.0
    elseif flat_lo <= r <= flat_hi
        return 1.0
    elseif r < flat_lo
        return 0.5 * (1 - cos(π * (r - left_zero) / (flat_lo - left_zero)))
    else
        return 0.5 * (1 + cos(π * (r - flat_hi) / (right_zero - flat_hi)))
    end
end

function layer_edges(base)
    # Same azimuthal-velocity extrema as in compute_coupling_collapse.jl.
    z = range(0, 0.5; length=5001)
    rotor = [bary_interp(base.z, base.G, t) for t in z]
    stator = [bary_interp(base.z, base.G, 1-t) for t in z]
    j = findfirst(i -> rotor[i] <= rotor[i-1] && rotor[i] <= rotor[i+1], 2:length(z)-1)
    j === nothing && error("Rotor-layer edge not found")
    return z[j+1], 1-z[argmax(stator)]
end

function gap_prediction(base, n, edges)
    K = bary_interp(base.z, base.G, 0.5)
    zq = collect(range(edges[1], edges[2]; length=1001))
    fq = [bary_interp(base.z, base.F, t) for t in zq]
    U = GAP_STATION * sum(trap_weights(zq) .* fq) / (edges[2] - edges[1])
    omega_lab = TARGET_OMEGA_ROT + n
    f = 2K
    sigma = omega_lab - n*K
    doppler(a) = (sigma - a*U)/f
    a = LONG_CARRIER
    s = doppler(a)
    bounds = extrema(doppler.((a-2/GAP_WIDTH, a+2/GAP_WIDTH)))
    m = sqrt(complex((a^2 + (n/GAP_STATION)^2)*s^2/(s^2-1)))
    hc = sqrt(base.Re_h) * (edges[2]-edges[1])
    single_pass = abs(s) > 1 ? exp(-real(m)*hc) : NaN
    return (K, U, edges..., hc, sigma/f, s, bounds..., real(m), imag(m),
            single_pass, inv(abs(cosh(m*hc))))
end

function gap_force(r, z, Z)
    envelope = exp(-0.5*((r-GAP_STATION)/GAP_WIDTH)^2 -
                   0.5*((Z-z-FORCE_DEPTH)/FORCE_Z_WIDTH)^2)
    return (envelope*cis(LONG_CARRIER*(r-GAP_STATION)), 0, 0)
end

complex_columns(values) = Tuple(Iterators.flatten((real(v), imag(v)) for v in values))
csvrow(io, values...) = println(io, join(values, ','))

function write_gap_fields(output, re, n, Zg, R, q, edges, residual)
    velocity = velocity_field(q, Zg, R)
    η = Zg.ζ ./ Zg.Z
    i = searchsortedfirst(R.r, GAP_STATION)
    @assert R.r[i] == GAP_STATION
    rz, sz = edges
    at_height(height, column) = map(field -> bary_interp(η, view(field, :, column), height), velocity)
    rotor = at_height(rz, i)
    stator = at_height(sz, i)
    transfer = map(/, rotor, stator)
    Th = hypot(abs(rotor.u), abs(rotor.v)) / hypot(abs(stator.u), abs(stator.v))

    tag = joinpath(output, "Re$(re)_n$(n)")
    indices = findall(r -> EDGE_R_MIN <= r <= EDGE_R_MAX, R.r)
    radii = R.r[indices]
    rotor_samples = [at_height(rz, j) for j in indices]
    stator_samples = [at_height(sz, j) for j in indices]
    open(tag*"_edges.csv", "w") do io
        csvrow(io, "r,ur_re,ur_im,vr_re,vr_im,wr_re,wr_im,us_re,us_im,vs_re,vs_im,ws_re,ws_im",
               "tu_re,tu_im,tv_re,tv_im,tw_re,tw_im,Th,residual")
        for (r, vr, vs) in zip(radii, rotor_samples, stator_samples)
            th = hypot(abs(vr.u), abs(vr.v)) / hypot(abs(vs.u), abs(vs.v))
            csvrow(io, r, complex_columns(vr)..., complex_columns(vs)...,
                   complex_columns(map(/, vr, vs))..., th, residual)
        end
    end
    weights = trap_weights(radii)
    taper_weights = weights .* cosine_taper.(radii)
    open(tag*"_spectrum.csv", "w") do io
        csvrow(io, "alpha,source_spectrum,ur_re,ur_im,vr_re,vr_im,wr_re,wr_im,us_re,us_im,vs_re,vs_im,ws_re,ws_im",
               "tu_re,tu_im,tv_re,tv_im,tw_re,tw_im,Th,tu_raw_re,tu_raw_im,Th_raw")
        for x in SPECTRUM_T
            a = LONG_CARRIER + x/GAP_WIDTH
            phase = cis.(-a .* (radii .- GAP_STATION))
            w_raw = weights .* phase
            w_tap = taper_weights .* phase
            transform(samples, w) = (
                u = sum(w[k] * samples[k].u for k in eachindex(samples)),
                v = sum(w[k] * samples[k].v for k in eachindex(samples)),
                w = sum(w[k] * samples[k].w for k in eachindex(samples)),
            )
            vr_raw = transform(rotor_samples, w_raw)
            vs_raw = transform(stator_samples, w_raw)
            th_raw = hypot(abs(vr_raw.u), abs(vr_raw.v)) / hypot(abs(vs_raw.u), abs(vs_raw.v))
            tu_raw = vr_raw.u / vs_raw.u
            vr = transform(rotor_samples, w_tap)
            vs = transform(stator_samples, w_tap)
            th = hypot(abs(vr.u), abs(vr.v)) / hypot(abs(vs.u), abs(vs.v))
            source_spec = sqrt(2π) * GAP_WIDTH * exp(-0.5 * x^2)
            csvrow(io, a, source_spec, complex_columns(vr)..., complex_columns(vs)...,
                   complex_columns(map(/, vr, vs))..., th, real(tu_raw), imag(tu_raw), th_raw)
        end
    end
    open(tag*"_velocity.csv", "w") do io
        csvrow(io, "z_over_gap,z_over_delta,u_re,u_im,v_re,v_im,w_re,w_im")
        for height in sort!(unique!([collect(range(0, 1; length=401)); rz; sz]))
            csvrow(io, height, height*Zg.Z, complex_columns(at_height(height, i))...)
        end
    end
    ix = gindex(R, Zg)
    # Interpolate staggered pressure in r. Both fields already use the same interior z nodes.
    pressure = reshape(view(q, 3ix.Nv+1:ix.Ntot), Zg.n-2, R.Nh) * R.Iph[i, :]
    open(tag*"_flux.csv", "w") do io
        csvrow(io, "z_over_gap,p_re,p_im,w_re,w_im,axial_pressure_work")
        for (j, p) in enumerate(pressure)
            w = velocity.w[j+1, i]
            csvrow(io, η[j+1], real(p), imag(p), real(w), imag(w), real(p*conj(w))/2)
        end
    end
    @printf("  Re=%d n=%d T_h=%.5e T_u=%.5e ∠T_u=%+.2f° |U_h,r|=%.5e residual=%.2e\n",
            re, n, Th, abs(transfer.u), rad2deg(angle(transfer.u)),
            hypot(abs(rotor.u), abs(rotor.v)), residual)
end

function write_local_transfer(output, bases, edges, N)
    open(joinpath(output, "local_transfer.csv"), "w") do io
        open(joinpath(output, "local_spectrum.csv"), "w") do spec_io
            csvrow(io, "Re,n,source,ur_re,ur_im,vr_re,vr_im,wr_re,wr_im,us_re,us_im,vs_re,vs_im,ws_re,ws_im",
                   "tu_re,tu_im,tv_re,tv_im,tw_re,tw_im,Th")
            csvrow(spec_io, "Re,n,alpha,source_spectrum,ur_re,ur_im,vr_re,vr_im,wr_re,wr_im,us_re,us_im,vs_re,vs_im,ws_re,ws_im",
                   "tu_re,tu_im,tv_re,tv_im,tw_re,tw_im,Th")
            for (re, base, (zr, zs)) in zip(GAP_RE, bases, edges)
                Zg = zgrid(base, N)
                η = Zg.ζ ./ Zg.Z
                for n in GAP_HARMONICS
                    op = local_pencil(Zg, GAP_STATION, n, TARGET_OMEGA_ROT+n)
                    function local_field(a)
                        rhs = nl_stator_rhs_1d_global(Zg, GAP_STATION, n, a; alpha_carrier=LONG_CARRIER)
                        q = zero(rhs)
                        q[op.keep] .= (op.L0 + a*op.L1 + a^2*op.L2) \ rhs[op.keep]
                        return q
                    end
                    at_height(q, z) = ntuple(c -> bary_interp(η, view(q, (c-1)*Zg.n+1:c*Zg.n), z), 3)
                    function save_local(label, q)
                        rotor, stator = at_height(q, zr), at_height(q, zs)
                        Th = hypot(abs(rotor[1]), abs(rotor[2])) / hypot(abs(stator[1]), abs(stator[2]))
                        csvrow(io, re, n, label, complex_columns(rotor)..., complex_columns(stator)...,
                               complex_columns(map(/, rotor, stator))..., Th)
                    end
                    carrier = local_field(LONG_CARRIER)
                    save_local("carrier", carrier)

                    # Fourier superposition at the packet center with r frozen at the measurement station.
                    # Use two nested trapezoidal quadratures over six spectral standard deviations.
                    t = SPECTRUM_T
                    fine, coarse = zero(carrier), zero(carrier)
                    for (j, x) in enumerate(t)
                        a = LONG_CARRIER + x/GAP_WIDTH
                        q = iszero(x) ? carrier : local_field(a)
                        source_spec = sqrt(2π) * GAP_WIDTH * exp(-0.5 * x^2)
                        rotor = source_spec .* at_height(q, zr)
                        stator = source_spec .* at_height(q, zs)
                        Th = hypot(abs(rotor[1]), abs(rotor[2])) / hypot(abs(stator[1]), abs(stator[2]))
                        csvrow(spec_io, re, n, a, source_spec, complex_columns(rotor)..., complex_columns(stator)...,
                               complex_columns(map(/, rotor, stator))..., Th)
                        weight = exp(-x^2/2) * step(t) / sqrt(2π)
                        weighted = (j in (1, length(t)) ? weight/2 : weight) .* q
                        fine .+= weighted
                        isodd(j) && (coarse .+= 2 .* weighted)
                    end
                    save_local("packet_coarse", coarse)
                    save_local("packet_fine", fine)
                end
            end
        end
    end
end



function check_smooth_gap_transfer()
    refined = "--refined" in ARGS
    predict_only = "--predict-only" in ARGS
    args = filter(arg -> arg ∉ ("--refined", "--predict-only"), ARGS)
    level = refined ? "fine" : "baseline"
    default_output = predict_only ? joinpath(GAP_OUTPUT, "local") : joinpath(GAP_OUTPUT, level)
    output = isempty(args) ? default_output : only(args)
    mkpath(output)
    BLAS.set_num_threads(2)
    N, dr = refined ? (72, 0.5) : (52, 1.0)
    R = rops(180.0, dr)
    sigma = sponge_profile(R; inner_width=40.0, inner_strength=4.0,
                          outer_width=30.0, outer_strength=4.0)
    bases = [cavity_baseflow(Float64(re); N=400) for re in GAP_RE]
    edges = layer_edges.(bases)
    println("Smooth gaps: N=$N, dr=$dr, outer=$(last(R.r)), r*=$GAP_STATION, width=$GAP_WIDTH")
    open(joinpath(output, "prediction.csv"), "w") do io
        csvrow(io, "Re,n,omega_rot,K,Ur_core,zr_over_gap,zs_over_gap,Hc_over_delta,sigma_over_f",
               "sigma_eff_over_f,s_lo,s_hi,m_re,m_im,single_pass,rigid_lid_amplitude")
        for (re, base, edge) in zip(GAP_RE, bases, edges), n in GAP_HARMONICS
            prediction = gap_prediction(base, n, edge)
            csvrow(io, re, n, TARGET_OMEGA_ROT, prediction...)
            @printf("  Re=%d n=%d σ_eff/f=%+.3f [%+.3f,%+.3f], Hc/δ=%.2f\n",
                    re, n, prediction[7:9]..., prediction[5])
        end
    end
    flush(stdout)
    if predict_only
        write_local_transfer(output, bases, edges, N)
        return
    end
    for (re, base, edge) in zip(GAP_RE, bases, edges)
        Zg = zgrid(base, N)
        for n in GAP_HARMONICS
            rhs, _ = nl_stator_rhs_2d(Zg, R; r0=GAP_STATION, W_f=GAP_WIDTH, n_em=n, alpha_em=LONG_CARRIER)
            A, F = factored_operator(Zg, R, n, TARGET_OMEGA_ROT, sigma)
            q, residual = solved(F, A, rhs, "smooth gap Re=$re n=$n")
            write_gap_fields(output, re, n, Zg, R, q, edge, residual)
            flush(stdout)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    check_smooth_gap_transfer()
end

