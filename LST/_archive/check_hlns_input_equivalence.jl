
# Input equivalence and local receptivity check for Type-I scattering.
include(joinpath(@__DIR__, "check_hlns_modal_windows.jl"))
using LinearAlgebra, Printf, Statistics, SparseArrays

const IE_OUTPUT = joinpath(@__DIR__, "results", "hlns_input_equivalence")
const IE_OUTLET = 550.0
const IE_CENTER = 304.0
const IE_ROUGH_WIDTH = 10.0
const IE_ROUGH_HEIGHT = 0.01
const IE_TARGET_N = 16
const IE_TARGET_OMEGA_ROT = 8.0
const IE_INPUT_OMEGAS = (8.0, 8.0)
const IE_INPUT_NS = (-10, -8)
const IE_SOURCE_CARRIER = 0.10
const IE_SOURCE_WIDTH = 12.0
const IE_ROTOR_ZMAX = 0.18
const IE_BAND = (284.0, 324.0)
const IE_SCATTER_R = 348.0:1.0:390.0
const IE_WINDOW_WIDTH = 8.0
const IE_BASE_RE = 1000.0
const IE_GAP_RE = 2000.0

ie_pmat(op, α) = op.raw[1] + α*op.raw[2] + α^2*op.raw[3]

function ie_layer_edges(base)
    z = range(0, 0.5; length=5001)
    rotor = [bary_interp(base.z, base.G, t) for t in z]
    stator = [bary_interp(base.z, base.G, 1-t) for t in z]
    k = findfirst(i -> rotor[i] <= rotor[i-1] && rotor[i] <= rotor[i+1], 2:length(z)-1)
    k === nothing && error("rotor edge not found")
    return z[k+1], 1-z[argmax(stator)]
end

function ie_source_force(r, ζ, Z, kind; carrier=IE_SOURCE_CARRIER,
                         width=IE_SOURCE_WIDTH, depth_factor=0.045,
                         axial_factor=0.02)
    depth = depth_factor * Z
    axial_width = axial_factor * Z
    envelope = exp(-0.5*((r-IE_CENTER)/width)^2 -
                   0.5*((Z-ζ-depth)/axial_width)^2)
    carrier_phase = cis(carrier*(r-IE_CENTER))
    if kind == :radial
        return (envelope*carrier_phase, 0, 0)
    elseif kind == :azimuthal
        return (0, envelope*carrier_phase, 0)
    else
        error("unknown source direction")
    end
end

function ie_velocity_gradient(velocity, Zg, R)
    return (radial=map(field -> field*transpose(R.D1), velocity),
            axial=map(field -> Zg.Dz*field, velocity))
end

function ie_cylindrical_advection(a, b, db, n_b, R)
    inverse_radius = transpose(1 ./ R.r)
    azimuthal = im*n_b .* a.v .* inverse_radius
    advect(c) = a.u .* db.radial[c] .+ azimuthal .* b[c] .+ a.w .* db.axial[c]
    return (advect(1) .- a.v .* b.v .* inverse_radius,
            advect(2) .+ a.v .* b.u .* inverse_radius, advect(3))
end

function ie_factored_operator(Zg, R, n, omega_rot, sigma)
    A, _, _ = global_operator(Zg, R, n, omega_rot+n; sigma)
    elapsed = @elapsed F = lu(A)
    @printf("  factor n=%d omega_R=%.1f: %d unknowns, LU %.2f s\n",
            n, omega_rot, size(A, 1), elapsed)
    return A, F
end

function ie_solve(F, A, rhs, label)
    q = F \ rhs
    rel = norm(rhs-A*q)/max(norm(rhs), eps())
    if rel >= 1e-8
        q += F \ (rhs-A*q)
        rel = norm(rhs-A*q)/max(norm(rhs), eps())
    end
    rel < 1e-8 || error("$label residual = $rel")
    return q, rel
end

function ie_incident_rhs(Zg, R, kind; re_h)
    h = hlns_rhs(Zg, R; body=(r, ζ) -> ie_source_force(r, ζ, Zg.Z, kind))
    return h
end

function ie_roughness_height(R, κ)
    envelope = exp.(-0.5 .* ((R.r .- IE_CENTER)./IE_ROUGH_WIDTH).^2)
    return IE_ROUGH_HEIGHT .* envelope .* cis.(κ .* (R.r .- IE_CENTER))
end

function ie_roughness_rhs(Zg, R, height)
    rotor(r) = begin
        j = searchsortedfirst(R.r, r)
        (-r*Zg.Fz[1]*height[j], -r*Zg.Gz[1]*height[j], 0)
    end
    return hlns_rhs(Zg, R; rotor)
end

function ie_scattering_rhs(Zg, R, incident, dincident, rough, height;
                           incident_n, roughness_n)
    drough = ie_velocity_gradient(rough, Zg, R)
    rough_on_incident = ie_cylindrical_advection(rough, incident, dincident,
                                                  incident_n, R)
    incident_on_rough = ie_cylindrical_advection(incident, rough, drough,
                                                  roughness_n, R)
    source = map((a,b) -> -(a .+ b), rough_on_incident, incident_on_rough)
    wall = map(field -> -height .* field[1, :], dincident.axial)
    body(r, ζ) = ntuple(c -> source[c][searchsortedfirst(Zg.ζ, ζ),
                                         searchsortedfirst(R.r, r)], 3)
    rotor(r) = begin
        j = searchsortedfirst(R.r, r)
        (wall[1][j], wall[2][j], wall[3][j])
    end
    total = hlns_rhs(Zg, R; body, rotor)
    wall_rhs = hlns_rhs(Zg, R; rotor)
    return total, wall_rhs, total-wall_rhs
end

function ie_sections(Zg, R, base; radii=IE_SCATTER_R)
    rotor = findall(z -> 0 < z <= IE_ROTOR_ZMAX*Zg.Z, Zg.ζ)
    weights = (Zg.ζ[rotor .+ 1] .- Zg.ζ[rotor .- 1]) ./ 2
    guess = ALPHA_SEED
    map(radii) do r
        i = round(Int, (r-first(R.r))/R.dr)+1
        @assert isapprox(R.r[i], r)
        op = local_pencil(Zg, r, IE_TARGET_N, OMEGA_LAB)
        α, mode = type_i_state(op, Zg, r, guess)
        guess = α
        project = adjoint_projection(op, α, mode[op.keep])
        shape = reshape(mode[1:3Zg.n], Zg.n, 3)[rotor, :]
        (; r, i, α, keep=op.keep, project, shape, rotor, weights)
    end
end

function ie_project(fields, section)
    section.project(fields.state[section.keep, section.i],
                    fields.radial_derivative[section.keep, section.i])
end

function ie_source_components(q, Zg, R)
    fields = collocated_state(q, Zg, R)
    (; u, v, w) = velocity_field(q, Zg, R)
    return fields, (; u, v, w)
end

function ie_case_edge(velocity, Zg, R, edge, r)
    j = searchsortedfirst(R.r, r)
    η = edge
    ntuple(c -> bary_interp(Zg.ζ ./ Zg.Z,
                            view((c == 1 ? velocity.u :
                                  c == 2 ? velocity.v : velocity.w), :, j), η), 3)
end

function ie_center_profiles(velocity, Zg, r, edge)
    j = searchsortedfirst(r, IE_CENTER)
    η = Zg.ζ ./ Zg.Z
    heights = collect(range(0.0, edge; length=161))
    values = Matrix{ComplexF64}(undef, length(heights), 3)
    for (k,h) in enumerate(heights)
        for c in 1:3
            field = c == 1 ? velocity.u : c == 2 ? velocity.v : velocity.w
            values[k,c] = bary_interp(η, view(field,:,j), h)
        end
    end
    values, heights
end

function ie_scale_vector(reference, candidate)
    ref = ComplexF64[reference...]
    cand = ComplexF64[candidate...]
    den = sum(abs2, cand)
    den == 0 && error("candidate edge vector is zero")
    c = sum(conj.(cand) .* ref) / den
    residual = norm(c*cand-ref)/max(norm(ref), eps())
    return c, residual
end

function ie_scale_norm(reference, candidate)
    ref = ComplexF64[reference...]
    cand = ComplexF64[candidate...]
    nr, nc = norm(ref), norm(cand)
    nc == 0 && error("candidate edge vector is zero")
    return nr/nc
end

function ie_logfit(r, a)
    x = collect(r)
    y = log.(abs.(a) .+ eps())
    A = hcat(ones(length(x)), x)
    β = A \ y
    return β[2]
end

function ie_window_values(radii, values)
    rows = NamedTuple[]
    for lo in first(radii):2:last(radii)-IE_WINDOW_WIDTH
        hi = lo + IE_WINDOW_WIDTH
        a = window_average(radii, values, lo, hi)
        push!(rows, (left=lo, center=(lo+hi)/2, right=hi,
                     amplitude=abs(a), phase=rad2deg(angle(a)),
                     re=real(a), im=imag(a)))
    end
    rows
end

function ie_local_screen(output)
    base = cavity_baseflow(IE_BASE_RE; N=300)
    r = IE_CENTER
    αs = collect(0.05:0.0025:0.15)
    op = cavity_pencil(base, r, -8/r, 8/r; N=149, pressure=:PN2)
    spectrum = cavity_spectrum(op; shift=0.10+0im, maxabs=3.0)
    open(joinpath(output, "local_nf8_screen.csv"), "w") do io
        println(io, "alpha_probe,nearest_eigenvalue_re,nearest_eigenvalue_im,distance,near_real_axis")
        for α in αs
            j = argmin(abs.(getproperty.(spectrum,:alpha) .- α))
            λ = spectrum[j].alpha
            println(io, join((α, real(λ), imag(λ), abs(λ-α), abs(imag(λ)) < 0.01), ','))
        end
    end
    window = [m for m in spectrum if 0.05 <= real(m.alpha) <= 0.15]
    isempty(window) && error("n_f=-8 screen returned no eigenvalues in alpha interval")
    nearest = window[argmin(abs.(imag.(getproperty.(window,:alpha))))]
    growth = minimum(imag.(getproperty.(window,:alpha)))
    open(joinpath(output, "local_nf8_screen.md"), "w") do io
        println(io, "# n_f=-8 局部极点筛查")
        println(io, "")
        println(io, "Re_h=1000, r/δ=304, ω_R/Ω=8, αδ∈[0.05,0.15].")
        println(io, "")
        println(io, @sprintf("区间内最近实轴的极点为 α=%.8f%+.8fi，最小 |Im α|=%.4e，区间内最小 Im α=%.4e。",
                             real(nearest.alpha), imag(nearest.alpha),
                             abs(imag(nearest.alpha)), growth))
        println(io, "")
        println(io, "判据：Im α<0 表示空间增长，|Im α|<0.01 作为贴近实轴的筛查标记。")
    end
    @printf("n_f=-8 local screen: nearest α=%.6f%+.6fi, min Im=%.4e\n",
            real(nearest.alpha), imag(nearest.alpha), growth)
    return nearest, growth
end

function ie_write_incident_profiles(io, case, Zg, R, velocity, edge)
    lo, hi = IE_BAND
    for r in lo:1.0:hi
        e = ie_case_edge(velocity, Zg, R, edge, r)
        hnorm = hypot(abs(e[1]), abs(e[2]))
        ratio = e[1] == 0 ? ComplexF64(NaN) : e[2]/e[1]
        # finite-difference phase slope is computed from the sampled field later
        println(io, join((case, r, real(e[1]), imag(e[1]), real(e[2]), imag(e[2]),
                          real(e[3]), imag(e[3]), hnorm, real(ratio), imag(ratio),
                          abs(ratio), rad2deg(angle(ratio))), ','))
    end
end

function ie_write_profile(io, case, Zg, R, velocity, edge)
    profile, heights = ie_center_profiles(velocity, Zg, R.r, edge)
    for k in eachindex(heights)
        println(io, join((case, heights[k], real(profile[k,1]), imag(profile[k,1]),
                          real(profile[k,2]), imag(profile[k,2]),
                          real(profile[k,3]), imag(profile[k,3])), ','))
    end
end

function ie_scatter_case(output, case, group, Zg, R, base, velocity, incident,
                          dincident, rough_op, rough_factor, target_factor,
                          sections, evolution, κ)
    height = ie_roughness_height(R, κ)
    qh, rough_res = ie_solve(rough_factor, rough_op, ie_roughness_rhs(Zg,R,height),
                              "roughness $case")
    rough = velocity_field(qh, Zg, R)
    total_rhs, wall_rhs, vol_rhs = ie_scattering_rhs(
        Zg, R, incident, dincident, rough, height;
        incident_n=group.nf, roughness_n=group.nh)
    qt, total_res = ie_solve(target_factor.F, target_factor.A, total_rhs,
                             "scatter $case")
    qw, wall_res = ie_solve(target_factor.F, target_factor.A, wall_rhs,
                             "wall $case")
    qv, vol_res = ie_solve(target_factor.F, target_factor.A, vol_rhs,
                            "volume $case")
    fields_total = collocated_state(qt, Zg, R)
    fields_wall = collocated_state(qw, Zg, R)
    fields_vol = collocated_state(qv, Zg, R)
    amplitudes = NamedTuple[]
    for section in sections
        push!(amplitudes, (r=section.r, alpha=section.α,
                           total=ie_project(fields_total, section),
                           wall=ie_project(fields_wall, section),
                           volume=ie_project(fields_vol, section)))
    end
    return (; case, κ, qh_res=rough_res, total_res, wall_res, vol_res,
            amplitudes)
end

function ie_main()
    refined = "--refined" in ARGS
    output_args = filter(arg -> arg ∉ ("--refined", "--deep-only"), ARGS)
    default_output = refined ? joinpath(IE_OUTPUT, "refined") : IE_OUTPUT
    output = isempty(output_args) ? default_output : only(output_args)
    mkpath(output)
    mkpath(joinpath(output, "fields"))
    BLAS.set_num_threads(2)
    N, dr = refined ? (64, 0.5) : (52, 1.0)
    println("Input equivalence: N=$N, dr=$dr, outlet=$IE_OUTLET")
    ie_local_screen(output)

    groups_all = ((name="baseline", nf=-10, nh=26, omega_rot=8.0),
                  (name="deep_evanscent", nf=-8, nh=24, omega_rot=8.0))
    groups = "--deep-only" in ARGS ? (groups_all[2],) : groups_all
    for group in groups
        base_re = IE_BASE_RE
        base = cavity_baseflow(base_re; N=300)
        Zg = zgrid(base, N)
        R = rops(180.0, dr; outer=IE_OUTLET)
        sigma = sponge_profile(R; inner_width=40.0, inner_strength=4.0,
                               outer_width=30.0, outer_strength=4.0)
        edge = ie_layer_edges(base)
        incident_A, incident_B = nothing, nothing
        A, F = ie_factored_operator(Zg, R, group.nf, group.omega_rot, sigma)
        rhsA = ie_incident_rhs(Zg, R, :radial; re_h=base_re)
        rhsB = ie_incident_rhs(Zg, R, :azimuthal; re_h=base_re)
        qA0, resA = ie_solve(F, A, rhsA, "incident A $(group.name)")
        qB0, resB = ie_solve(F, A, rhsB, "incident B $(group.name)")
        vA0 = velocity_field(qA0, Zg, R)
        vB0 = velocity_field(qB0, Zg, R)
        ea = ie_case_edge(vA0, Zg, R, edge[1], IE_CENTER)
        eb = ie_case_edge(vB0, Zg, R, edge[1], IE_CENTER)
        cB, bmatch = ie_scale_vector(ea[1:2], eb[1:2])
        qB = cB*qB0
        vB = velocity_field(qB, Zg, R)
        ebm = ie_case_edge(vB, Zg, R, edge[1], IE_CENTER)
        cD = ie_scale_norm(ea[1:2], eb[1:2])
        qD = cD*qB0
        vD = velocity_field(qD, Zg, R)
        # Case C is the same radial source at Re_h=2000, scaled at the rotor edge.
        baseC = cavity_baseflow(IE_GAP_RE; N=300)
        ZgC = zgrid(baseC, N)
        RC = rops(180.0, dr; outer=IE_OUTLET)
        sigmaC = sponge_profile(RC; inner_width=40.0, inner_strength=4.0,
                                outer_width=30.0, outer_strength=4.0)
        AC, FC = ie_factored_operator(ZgC, RC, group.nf, group.omega_rot, sigmaC)
        qC0, resC = ie_solve(FC, AC, ie_incident_rhs(ZgC,RC,:radial;re_h=IE_GAP_RE),
                              "incident C $(group.name)")
        vC0 = velocity_field(qC0, ZgC, RC)
        ec = ie_case_edge(vC0, ZgC, RC, ie_layer_edges(baseC)[1], IE_CENTER)
        cC, cmatch = ie_scale_vector(ea[1:2], ec[1:2])
        qC = cC*qC0
        vC = velocity_field(qC, ZgC, RC)
        cases = ((name="A", re=base_re, Zg=Zg, R=R, q=qA0, v=vA0, res=resA,
                  match=0.0, source=:radial, edge=edge[1], scale=1+0im),
                 (name="B", re=base_re, Zg=Zg, R=R, q=qB, v=vB, res=resB,
                  match=bmatch, source=:azimuthal, edge=edge[1], scale=cB),
                 (name="D", re=base_re, Zg=Zg, R=R, q=qD, v=vD, res=resB,
                  match=abs(norm(ie_case_edge(vD,Zg,R,edge[1],IE_CENTER)[1:2])-norm(ea[1:2]))/norm(ea[1:2]),
                  source=:azimuthal_norm, edge=edge[1], scale=cD),
                 (name="C", re=IE_GAP_RE, Zg=ZgC, R=RC, q=qC, v=vC, res=resC,
                  match=cmatch, source=:radial_gap, edge=ie_layer_edges(baseC)[1], scale=cC))
        # Each group has its own target and roughness operators, and target sections.
        rough_op, rough_factor = ie_factored_operator(Zg, R, group.nh, 0.0, sigma)
        target_op, target_factor0 = ie_factored_operator(Zg, R, IE_TARGET_N,
                                                          IE_TARGET_OMEGA_ROT, sigma)
        target_factor = (A=target_op, F=target_factor0)
        sections = ie_sections(Zg, R, base)
        radii = getproperty.(sections, :r)
        αtarget = getproperty.(sections, :α)
        evolution = exp.(im .* vcat(0.0im,
            cumsum(diff(radii) .* (αtarget[1:end-1] .+ αtarget[2:end]) ./ 2)))
        rough_opC, rough_factorC = ie_factored_operator(ZgC, RC, group.nh, 0.0, sigmaC)
        target_opC, target_factorC0 = ie_factored_operator(ZgC, RC, IE_TARGET_N,
                                                            IE_TARGET_OMEGA_ROT, sigmaC)
        sectionsC = ie_sections(ZgC, RC, baseC)
        radiiC = getproperty.(sectionsC, :r)
        αtargetC = getproperty.(sectionsC, :α)
        evolutionC = exp.(im .* vcat(0.0im,
            cumsum(diff(radiiC) .* (αtargetC[1:end-1] .+ αtargetC[2:end]) ./ 2)))
        target_factorC = (A=target_opC,F=target_factorC0)
        κ = real(αtarget[1]) - IE_SOURCE_CARRIER
        κC = real(αtargetC[1]) - IE_SOURCE_CARRIER
        open(joinpath(output, "incident_edge_$(group.name).csv"), "w") do io
            println(io, "case,r,ur_re,ur_im,vr_re,vr_im,wr_re,wr_im,horizontal_norm,ratio_re,ratio_im,ratio_abs,ratio_phase_deg")
            for case in cases
                ie_write_incident_profiles(io, "$(group.name)_$(case.name)", case.Zg, case.R, case.v,
                                           ie_layer_edges(cavity_baseflow(case.re;N=300))[1])
            end
        end
        open(joinpath(output, "incident_profiles_$(group.name).csv"), "w") do io
            println(io, "case,z_over_gap,u_re,u_im,v_re,v_im,w_re,w_im")
            for case in cases
                ie_write_profile(io, "$(group.name)_$(case.name)", case.Zg, case.R, case.v,
                                 ie_layer_edges(cavity_baseflow(case.re;N=300))[1])
            end
        end
        group_results = NamedTuple[]
        for case in cases
            if case.name == "C"
                rough_opx, rough_factorx, sectionsx, evolutionx, Zgx, Rx, basex =
                    rough_opC, rough_factorC, sectionsC, evolutionC, ZgC, RC, baseC
                target_factorx = target_factorC
            else
                rough_opx, rough_factorx, sectionsx, evolutionx, Zgx, Rx, basex =
                    rough_op, rough_factor, sections, evolution, Zg, R, base
                target_factorx = target_factor
            end
            dincident = ie_velocity_gradient(case.v, Zgx, Rx)
            κx = case.name == "C" ? κC : κ
            result = ie_scatter_case(output, case.name, group, Zgx, Rx, basex,
                                     case.v, case.v, dincident, rough_opx,
                                     rough_factorx, target_factorx,
                                     sectionsx, evolutionx, κx)
            push!(group_results, merge(result, (group=group.name, re=case.re,
                                                 incident_res=case.res, scale=case.scale, match=case.match,
                                                 source=string(case.source),
                                                 n_f=group.nf, n_h=group.nh)))
        end
        open(joinpath(output, "scattered_amplitudes.csv"), group.name == "baseline" ? "w" : "a") do io
            if group.name == "baseline"
                println(io, "group,case,re,nf,nh,kappa,r,alpha_real,alpha_imag,total_re,total_im,total_abs,total_phase_deg,wall_re,wall_im,wall_abs,wall_phase_deg,volume_re,volume_im,volume_abs,volume_phase_deg")
            end
            for result in group_results, (section, a) in zip(sections, result.amplitudes)
                for (label, value) in (("total",a.total),("wall",a.wall),("volume",a.volume))
                    nothing
                end
                println(io, join((result.group,result.case,result.re,result.n_f,result.n_h,result.κ,
                                  section.r,real(section.α),imag(section.α),
                                  real(a.total),imag(a.total),abs(a.total),rad2deg(angle(a.total)),
                                  real(a.wall),imag(a.wall),abs(a.wall),rad2deg(angle(a.wall)),
                                  real(a.volume),imag(a.volume),abs(a.volume),rad2deg(angle(a.volume))), ','))
            end
        end
        open(joinpath(output, "window_amplitudes.csv"), group.name == "baseline" ? "w" : "a") do io
            if group.name == "baseline"
                println(io, "group,case,re,component,window_left,window_center,window_right,amplitude,phase_deg,re_value,im_value")
            end
            for result in group_results
                vals = getproperty.(result.amplitudes, :total)
                for component in (:total, :wall, :volume)
                    v = getproperty.(result.amplitudes, component)
                    for row in ie_window_values(radii, v)
                        println(io, join((result.group,result.case,result.re,string(component),
                                          row.left,row.center,row.right,row.amplitude,row.phase,
                                          row.re,row.im), ','))
                    end
                end
            end
        end
        open(joinpath(output, "case_summary.csv"), group.name == "baseline" ? "w" : "a") do io
            if group.name == "baseline"
                println(io, "group,case,re,nf,nh,source,scale_re,scale_im,match_residual,incident_residual,roughness_residual,total_residual,wall_residual,volume_residual,edge_norm,edge_ratio_abs,edge_ratio_phase_deg,kappa,target_alpha_re,target_alpha_im")
            end
            for result in group_results
                case0 = cases[findfirst(x->x.name==result.case, cases)]
                edgev = ie_case_edge(case0.v, case0.Zg, case0.R, case0.edge, IE_CENTER)
                println(io, join((result.group,result.case,result.re,result.n_f,result.n_h,result.source,
                                  real(result.scale),imag(result.scale),result.match,
                                  result.incident_res,result.qh_res,result.total_res,result.wall_res,result.vol_res,
                                  hypot(abs(edgev[1]),abs(edgev[2])),abs(edgev[2]/edgev[1]),
                                  rad2deg(angle(edgev[2]/edgev[1])),result.κ,
                                  real(result.amplitudes[1].alpha),imag(result.amplitudes[1].alpha)), ','))
            end
        end
        # Save current group fields for plotting, including incident v and normalized profiles.
        for case in cases
            path = joinpath(output, "fields", "$(group.name)_$(case.name)_profile.csv")
            open(path, "w") do io
                println(io, "z_over_gap,u_re,u_im,v_re,v_im,w_re,w_im")
                profile, heights = ie_center_profiles(case.v, case.Zg, case.R.r,
                                                      case.name == "C" ? ie_layer_edges(baseC)[1] : edge[1])
                for k in eachindex(heights)
                    println(io, join((heights[k], real(profile[k,1]),imag(profile[k,1]),
                                      real(profile[k,2]),imag(profile[k,2]),
                                      real(profile[k,3]),imag(profile[k,3])), ','))
                end
            end
        end
    end
    println("Wrote input-equivalence results to $output")
end

if abspath(PROGRAM_FILE) == @__FILE__
    ie_main()
end

