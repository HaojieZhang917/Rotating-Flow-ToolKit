# Preliminary full-gap Type-II scattering case at the neutral point of the local scan.
include(joinpath(@__DIR__, "HLNSHelpers.jl"))

const TYPE_II_N = -7
const TYPE_II_OMEGA_ROT = 8.0
const TYPE_II_INCIDENT_N = -10
const TYPE_II_ROUGHNESS_N = TYPE_II_N - TYPE_II_INCIDENT_N
const TYPE_II_CENTER = 100.0
const TYPE_II_SOURCE_WIDTH = 9.0
const TYPE_II_ROUGHNESS_WIDTH = 8.0
const TYPE_II_INCIDENT_CARRIER = -0.30
const TYPE_II_SEED = 0.279541 + 0.000615im
const TYPE_II_REFERENCE_HEIGHT = 0.0474
const TYPE_II_OBSERVATION = 134.0:2.0:180.0
const TYPE_II_OUTPUT = joinpath(@__DIR__, "results", "hlns_type_ii_scattering")

function type_ii_sections(Zg, R)
    rotor = findall(z -> 0 < z <= 0.18Zg.Z, Zg.ζ)
    weights = (Zg.ζ[rotor .+ 1] .- Zg.ζ[rotor .- 1]) ./ 2
    ω_lab = TYPE_II_OMEGA_ROT + TYPE_II_N
    function track(radii)
        guess = TYPE_II_SEED
        return map(radii) do r
            op = local_pencil(Zg, r, TYPE_II_N, ω_lab)
            α, mode = normalized_local_mode(op, Zg, r, guess, TYPE_II_REFERENCE_HEIGHT, "Type-II")
            guess = α
            project = adjoint_projection(op, α, mode[op.keep])
            shape = reshape(mode[1:3Zg.n], Zg.n, 3)
            i = round(Int, (r-first(R.r))/R.dr)+1
            @assert R.r[i] == r
            (; r, i, α, keep=op.keep, project, shape, rotor, weights)
        end
    end
    return vcat(reverse(track(TYPE_II_CENTER:-2.0:62.0))[1:end-1],
                track(TYPE_II_CENTER:2.0:last(TYPE_II_OBSERVATION)))
end

function solve_type_ii_target(F, A, rhs, Zg, R, label)
    q = F \ rhs
    defect = rhs - A*q
    relative_residual = norm(defect)/norm(rhs)
    if relative_residual >= 1e-8
        correction = F \ defect
        q += correction
        defect = rhs - A*q
        relative_residual = norm(defect)/norm(rhs)

        # When downstream waves become large, cancellation in A*q sets a higher
        # absolute residual floor. Check the published subdomain separately.
        ix = gindex(R, Zg)
        radial = findall(<=(last(TYPE_II_OBSERVATION)), R.r)
        half = findall(<=(last(TYPE_II_OBSERVATION)), R.rh)
        velocity_rows = vec([ix.vel(c, i, j) for j in 1:Zg.n, i in radial, c in 1:3])
        pressure_rows = vec([ix.pre(k, j) for j in 2:Zg.n-1, k in half])
        rows = vcat(velocity_rows, pressure_rows)
        probe_residual = norm(defect[rows])/norm(rhs[rows])
        probe_correction = norm(correction[velocity_rows])/norm(q[velocity_rows])
        row_scale = abs.(A)*abs.(q) + abs.(rhs)
        backward_error = maximum(abs.(defect) ./ max.(row_scale, floatmin(Float64)))
        @printf("  %s probe residual %.3e, probe solution correction %.3e, rowwise backward error %.3e\n",
                label, probe_residual, probe_correction, backward_error)
        # Use a componentwise backward error instead of scaling all cancellations
        # by the compact source. The correction tests forward sensitivity in the plot window.
        probe_correction < 1e-6 && backward_error < 1000eps(Float64) ||
            error("$label failed the probe correction or backward-error check")
    end
    isfinite(relative_residual) || error("$label nonfinite residual")
    return q, relative_residual
end

function write_type_ii_field(io, field, Zg, R, label)
    for i in eachindex(R.r), j in eachindex(Zg.ζ)
        values = (f[j,i] for f in field)
        println(io, join((label, R.r[i], Zg.ζ[j]/Zg.Z,
                          Iterators.flatten((real(v), imag(v)) for v in values)...), ','))
    end
end

function type_ii_results(output, Zg, R, sections, incident, full_q, near_q, wall_q)
    full = collocated_state(full_q, Zg, R)
    near = collocated_state(near_q, Zg, R)
    wall = collocated_state(wall_q, Zg, R)
    near_velocity = velocity_field(near_q, Zg, R)
    a_full = project_amplitude.(Ref(full), sections)
    a_near = project_amplitude.(Ref(near), sections)
    a_wall = project_amplitude.(Ref(wall), sections)
    radii = getproperty.(sections, :r)
    α = getproperty.(sections, :α)
    phase = vcat(0.0im, cumsum(diff(radii) .* (α[1:end-1] .+ α[2:end]) ./ 2))
    first_probe = findfirst(==(first(TYPE_II_OBSERVATION)), radii)
    propagation = exp.(im .* (phase .- phase[first_probe]))
    a_lst = a_near[first_probe] .* propagation
    region = first_probe:length(sections)
    fits = map(sections) do s
        observed = hcat([f[s.rotor, s.i] for f in near_velocity]...)
        fit_rotor_shape(s.shape[s.rotor, :], observed, s.weights)
    end
    a_fit = first.(fits)
    errors = last.(fits)
    @printf("  Type-II LST spatial α over probe: %+.6f%+.6fi\n",
            real(logfit(radii[region], a_lst[region])), imag(logfit(radii[region], a_lst[region])))
    @printf("  Near-source projection spatial α: %+.6f%+.6fi\n",
            real(logfit(radii[region], a_near[region])), imag(logfit(radii[region], a_near[region])))
    @printf("  Near-source rotor-profile fit spatial α: %+.6f%+.6fi\n",
            real(logfit(radii[region], a_fit[region])), imag(logfit(radii[region], a_fit[region])))
    @printf("  Near-source rotor fit mismatch range in probe: %.3g to %.3g\n", extrema(errors[region])...)

    open(joinpath(output, "profiles.csv"), "w") do io
        println(io, "r,alpha_re,alpha_im,full_re,full_im,near_re,near_im,fit_re,fit_im,fit_error,lst_re,lst_im,wall_re,wall_im")
        for j in eachindex(radii)
            reference = j >= first_probe ? a_lst[j] : complex(NaN, NaN)
            println(io, join((radii[j], real(α[j]), imag(α[j]), real(a_full[j]), imag(a_full[j]),
                              real(a_near[j]), imag(a_near[j]), real(a_fit[j]), imag(a_fit[j]),
                              errors[j], real(reference), imag(reference), real(a_wall[j]), imag(a_wall[j])), ','))
        end
    end

    open(joinpath(output, "fields.csv"), "w") do io
        println(io, "field,r,eta,u_re,u_im,v_re,v_im,w_re,w_im")
        write_type_ii_field(io, incident, Zg, R, "incident")
        write_type_ii_field(io, velocity_field(full_q, Zg, R), Zg, R, "scattered")
        write_type_ii_field(io, near_velocity, Zg, R, "near")
        for (k, s) in enumerate(sections), j in eachindex(Zg.ζ)
            values = a_near[k] .* s.shape[j, :]
            println(io, join(("mode", s.r, Zg.ζ[j]/Zg.Z,
                              Iterators.flatten((real(v), imag(v)) for v in values)...), ','))
        end
    end
end

function compute_type_ii_scattering()
    refined = "--refined" in ARGS
    early_buffer = "--early-buffer" in ARGS
    output_args = filter(arg -> arg ∉ ("--refined", "--early-buffer"), ARGS)
    default_output = early_buffer ? joinpath(TYPE_II_OUTPUT, "early_buffer") : TYPE_II_OUTPUT
    output = isempty(output_args) ? default_output : only(output_args)
    mkpath(output)
    BLAS.set_num_threads(2)
    N, dr = refined ? (64, 0.5) : (52, 1.0)
    Zg = zgrid(cavity_baseflow(RE_H; N=300), N)
    R = rops(20.0, dr)
    sigma = sponge_profile(R; inner_width=30.0, inner_strength=8.0,
                           outer_width=30.0, outer_strength=4.0)
    @printf("Type-II scattering: n_f=%d, n_h=%d, n_t=%d, omega_rot/Omega=%.1f, N=%d, dr=%.2f, outlet=%.0f\n",
            TYPE_II_INCIDENT_N, TYPE_II_ROUGHNESS_N, TYPE_II_N, TYPE_II_OMEGA_ROT, N, dr, last(R.r))
    incident = let (A, F) = factored_operator(Zg, R, TYPE_II_INCIDENT_N, TYPE_II_OMEGA_ROT, sigma)
        force(r, ζ) = stator_force(r, ζ/Zg.Z; center=TYPE_II_CENTER,
                                   width=TYPE_II_SOURCE_WIDTH, carrier=TYPE_II_INCIDENT_CARRIER)
        q, residual = solved(F, A, hlns_rhs(Zg, R; body=force), "Type-II incident")
        @printf("  incident residual %.3e\n", residual)
        velocity_field(q, Zg, R)
    end
    dincident = velocity_gradient(incident, Zg, R)
    distance = R.r .- TYPE_II_CENTER
    envelope = exp.(-0.5 .* (distance ./ TYPE_II_ROUGHNESS_WIDTH).^2)
    measured_slope, _ = incident_phase_slope(dincident, R, envelope)
    sections = type_ii_sections(Zg, R)
    center_mode = only(filter(s -> s.r == TYPE_II_CENTER, sections))
    κ = round(real(center_mode.α) - measured_slope; digits=2)
    height = ROUGHNESS_HEIGHT .* envelope .* cis.(κ .* distance)
    @printf("  kappa*delta=%.3f, forcing carrier=%.3f, rotor incident shear slope=%+.5f\n",
            κ, TYPE_II_INCIDENT_CARRIER, measured_slope)
    GC.gc()
    rough = let (A, F) = factored_operator(Zg, R, TYPE_II_ROUGHNESS_N, 0.0, sigma)
        q, residual = solved(F, A, roughness_rhs(Zg, R, height), "Type-II roughness")
        @printf("  roughness residual %.3e\n", residual)
        velocity_field(q, Zg, R)
    end
    GC.gc()
    rhs, wall = make_scattering_rhs(Zg, R, incident, dincident, rough, height;
                                   incident_n=TYPE_II_INCIDENT_N, roughness_n=TYPE_II_ROUGHNESS_N)
    window = 0.5 .* (1 .+ cospi.(clamp.((abs.(distance) .- 18) ./ 14, 0, 1)))
    rhs_near = weight_momentum_rhs(rhs, window, Zg)
    target_sigma = if early_buffer
        # Isolate the source and measurement region from the remote continuation.
        # The incident and roughness responses retain the production sponge.
        println("  Type-II target only: additional downstream damping begins at r/δ=195")
        ramp = clamp.((R.r .- 195.0) ./ 50.0, 0, 1)
        sigma .+ 6 .* (1 .- cospi.(ramp))
    else
        sigma
    end
    At, Ft = factored_operator(Zg, R, TYPE_II_N, TYPE_II_OMEGA_ROT, target_sigma)
    full_q, full_residual = solve_type_ii_target(Ft, At, rhs, Zg, R, "Type-II full source")
    near_q, near_residual = solve_type_ii_target(Ft, At, rhs_near, Zg, R, "Type-II near source")
    wall_q, wall_residual = solve_type_ii_target(Ft, At, wall, Zg, R, "Type-II wall source")
    @printf("  scattered relative residuals full / near / wall: %.3e / %.3e / %.3e\n",
            full_residual, near_residual, wall_residual)
    type_ii_results(output, Zg, R, sections, incident, full_q, near_q, wall_q)
    println("Wrote Type-II fields and profiles to $output")
end

if abspath(PROGRAM_FILE) == @__FILE__
    compute_type_ii_scattering()
end
