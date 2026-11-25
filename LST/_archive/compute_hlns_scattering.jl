# Global response at the sum harmonic of an incident disturbance and rotor roughness.
include(joinpath(@__DIR__, "check_hlns_modal_windows.jl"))

const INCIDENT_N = -10
const ROUGHNESS_N = N_MODE - INCIDENT_N
const TARGET_OMEGA_ROT = OMEGA_LAB - N_MODE
const SCATTER_CENTER = 304.0
const ROUGHNESS_WIDTH = 10.0
# The height is a complex Fourier coefficient in δ units (the real wall includes its conjugate).
const ROUGHNESS_HEIGHT = 0.01
const INCIDENT_CARRIER = 0.10
const SCATTER_OUTPUT = joinpath(@__DIR__, "results", "hlns_scattering")

incident_force(r, height) =
    stator_force(r, height; center=SCATTER_CENTER, width=12.0, carrier=INCIDENT_CARRIER)

roughness_envelope(R, width=ROUGHNESS_WIDTH) =
    exp.(-0.5 .* ((R.r .- SCATTER_CENTER)./width).^2)

function roughness_height(R, envelope, κ)
    return ROUGHNESS_HEIGHT .* envelope .* cis.(κ .* (R.r .- SCATTER_CENTER))
end

function roughness_rhs(Zg, R, height)
    rotor(r) = (-r*Zg.Fz[1]*height[searchsortedfirst(R.r,r)],
                -r*Zg.Gz[1]*height[searchsortedfirst(R.r,r)], 0)
    return hlns_rhs(Zg, R; rotor)
end

function velocity_gradient(velocity, Zg, R)
    return (radial=map(field -> field*transpose(R.D1), velocity),
            axial=map(field -> Zg.Dz*field, velocity))
end

function cylindrical_advection(a, b, db, n_b, R)
    inverse_radius = transpose(1 ./ R.r)
    azimuthal = im*n_b .* a.v .* inverse_radius
    advect(c) = a.u .* db.radial[c] .+ azimuthal .* b[c] .+ a.w .* db.axial[c]
    return (advect(1) .- a.v .* b.v .* inverse_radius,
            advect(2) .+ a.v .* b.u .* inverse_radius, advect(3))
end

function factored_operator(Zg, R, n, omega_rot, sigma)
    A, _, _ = global_operator(Zg, R, n, omega_rot+n; sigma)
    elapsed = @elapsed F = lu(A)
    @printf("  n=%d, ω_rot=%g: %d unknowns, LU %.2f s\n", n, omega_rot, size(A, 1), elapsed)
    flush(stdout)
    return A, F
end

function solve_incident(Zg, R, sigma)
    A, F = factored_operator(Zg, R, INCIDENT_N, TARGET_OMEGA_ROT, sigma)
    rhs = hlns_rhs(Zg, R; body=(r, ζ) -> incident_force(r, ζ/Zg.Z))
    q, residual = solved(F, A, rhs, "incident")
    @printf("  incident residual %.2e\n", residual)
    return velocity_field(q, Zg, R)
end

function incident_phase_slope(dincident, R, envelope)
    # Estimate the phase slope seen by the mixed wall condition, using both wall-shear components.
    shear = vcat(transpose(dincident.axial.u[1, :]), transpose(dincident.axial.v[1, :]))
    radial = shear*transpose(R.D1)
    weights = transpose(envelope.^2)
    power = abs2.(shear)
    derivative = real.(conj.(shear) .* (-im .* radial))
    reference = sum(weights .* power)
    slope = sum(weights .* derivative)/reference
    spread = sqrt(sum(weights .* abs2.(derivative .- slope .* power) ./
                      max.(power, eps(Float64)*maximum(power)))/reference)
    return slope, spread
end

function type_i_at_roughness(Zg)
    α = ALPHA_SEED
    for r in 330.0:-2.0:SCATTER_CENTER
        α, _ = type_i(Zg, r, α)
    end
    return α
end

function make_scattering_rhs(Zg, R, incident, dincident, rough, height;
                             incident_n=INCIDENT_N, roughness_n=ROUGHNESS_N)
    drough = velocity_gradient(rough, Zg, R)
    rough_on_incident = cylindrical_advection(rough, incident, dincident, incident_n, R)
    incident_on_rough = cylindrical_advection(incident, rough, drough, roughness_n, R)
    source = map((a,b) -> -(a .+ b), rough_on_incident, incident_on_rough)
    wall = map(field -> -height .* field[1, :], dincident.axial)
    body(r, ζ) = ntuple(c -> source[c][searchsortedfirst(Zg.ζ, ζ), searchsortedfirst(R.r, r)], 3)
    rotor(r) = ntuple(c -> wall[c][searchsortedfirst(R.r, r)], 3)
    return hlns_rhs(Zg, R; body, rotor), hlns_rhs(Zg, R; rotor)
end

function source_norms(rhs, wall, R, Zg, start)
    body = velocity_field(rhs-wall, Zg, R)
    first_observation = searchsortedfirst(R.r, start)
    bulk_norm = sqrt(sum(field -> sum(abs2, field), body))
    tail = sqrt(sum(field -> sum(abs2, view(field, :, first_observation:R.Nr)), body))
    return bulk_norm, norm(wall), tail/bulk_norm
end

function scattering_sections(Zg, R, radii=348.0:1.5:390.0)
    rotor = findall(z -> 0 < z <= 0.18Zg.Z, Zg.ζ)
    weights = (Zg.ζ[rotor .+ 1] .- Zg.ζ[rotor .- 1]) ./ 2
    guess = ALPHA_SEED
    return map(radii) do r
        i = round(Int, (r-first(R.r))/R.dr)+1
        @assert R.r[i] == r
        op = local_pencil(Zg, r, N_MODE, OMEGA_LAB)
        α, mode = type_i_state(op, Zg, r, guess)
        guess = α
        project = adjoint_projection(op, α, mode[op.keep])
        shape = reshape(mode[1:3Zg.n], Zg.n, 3)[rotor, :]
        (; r, i, α, keep=op.keep, project, shape, rotor, weights)
    end
end

function project_amplitude(fields, section)
    (; i, keep, project) = section
    return project(fields.state[keep,i], fields.radial_derivative[keep,i])
end

function weight_momentum_rhs(rhs, weight, Zg)
    weighted = copy(rhs)
    factors = repeat(repeat(weight; inner=Zg.n), 3)
    weighted[1:length(factors)] .*= factors
    return weighted
end

function scattering_source_weights(R)
    taper(x) = 0.5 * (1 + cospi(clamp(x, 0, 1)))
    near = taper.((abs.(R.r .- SCATTER_CENTER) .- 20) ./ 18)
    # The three linear operators retain both sponges.
    guard = taper.((235 .- R.r) ./ 15) .* taper.((R.r .- 405) ./ 15)
    return near, guard
end

function save_scattering_amplitudes(io, label, κ, q, qw, qnear, qguard, sections, Zg, R)
    total = collocated_state(q, Zg, R)
    wall = collocated_state(qw, Zg, R)
    near = collocated_state(qnear, Zg, R)
    guarded = collocated_state(qguard, Zg, R)
    (; u, v, w) = velocity_field(q, Zg, R)
    amplitudes = map(sections) do section
        (; r, i, α, shape, rotor, weights) = section
        a = project_amplitude(total, section)
        aw = project_amplitude(wall, section)
        an = project_amplitude(near, section)
        ag = project_amplitude(guarded, section)
        observed = hcat(u[rotor,i], v[rotor,i], w[rotor,i])
        fit, error = fit_rotor_shape(shape, observed, weights)
        println(io, join((label, κ, r, real(α), imag(α), real(a), imag(a), real(fit), imag(fit),
                          error, real(aw), imag(aw), real(an), imag(an), real(ag), imag(ag)), ','))
        (; full=a, near=an, guarded=ag)
    end
    return amplitudes
end

function check_source_phase(output, rhs, At, Ft, Zg, R, sections, evolution, original)
    radii = getproperty.(sections, :r)
    open(joinpath(output, "phase_control.csv"), "w") do io
        println(io, "phase_shift,abs_at_348,abs_at_375,abs_reference")
        for shift in (-0.18, -0.09, 0.0, 0.09, 0.18)
            # Hold the magnitude and component balance of both source terms fixed.
            if iszero(shift)
                a = original
            else
                shifted = weight_momentum_rhs(rhs, cis.(shift .* (R.r .- SCATTER_CENTER)), Zg)
                q, _ = solved(Ft, At, shifted, "source phase $shift")
                fields = collocated_state(q, Zg, R)
                a = project_amplitude.(Ref(fields), sections)
            end
            aref = window_average(radii, a ./ evolution, first(radii), last(radii))
            println(io, join((shift, abs(a[1]), abs(a[findfirst(==(375.0), radii)]), abs(aref)), ','))
        end
    end
end

function save_scattering_field(io, label, Zg, R, v; incident=false)
    radial = findall(r -> 260 <= r <= 405, R.r)
    axial = incident ? eachindex(Zg.ζ) : findall(z -> z <= 0.20Zg.Z, Zg.ζ)
    for i in radial, j in axial
        println(io, join((label, R.r[i], Zg.ζ[j]/Zg.Z, real(v[j,i]), imag(v[j,i])), ','))
    end
end

function compute_hlns_scattering()
    refined = "--refined" in ARGS
    output_args = filter(!=("--refined"), ARGS)
    output = isempty(output_args) ? SCATTER_OUTPUT : only(output_args)
    mkpath(output)
    BLAS.set_num_threads(2)
    N, dr = refined ? (64, 0.5) : (52, 1.0)
    Zg = zgrid(cavity_baseflow(RE_H; N=300), N)
    R = rops(180.0, dr)
    sigma = sponge_profile(R; inner_width=40.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
    println("Global scattering, N=$N, Δr/δ=$dr, outlet r/δ=$(last(R.r))")
    incident = solve_incident(Zg, R, sigma)
    GC.gc()
    dincident = velocity_gradient(incident, Zg, R)
    envelope = roughness_envelope(R)
    α_f, slope_spread = incident_phase_slope(dincident, R, envelope)
    α_i = type_i_at_roughness(Zg)
    κ0 = round(real(α_i)-α_f; digits=2)
    @printf("  Incident wall-shear phase slope %.5f (weighted RMS spread %.5f), local Type-I α = %.5f%+.5fi, nominal κ %.2f\n",
            α_f, slope_spread, real(α_i), imag(α_i), κ0)
    flush(stdout)

    Ah, Fh = factored_operator(Zg, R, ROUGHNESS_N, 0.0, sigma)
    At, Ft = factored_operator(Zg, R, N_MODE, TARGET_OMEGA_ROT, sigma)
    section_step = refined ? 1.5 : 1.0
    sections = scattering_sections(Zg, R, 348.0:section_step:390.0)
    radii = getproperty.(sections, :r)
    α = getproperty.(sections, :α)
    evolution = exp.(im .* vcat(0.0im, cumsum(diff(radii) .* (α[1:end-1] .+ α[2:end]) ./ 2)))
    near, guard = scattering_source_weights(R)
    station = findfirst(==(375.0), radii)
    @printf("  Zero-roughness target norm %.1e\n", norm(Ft \ zeros(ComplexF64, size(At, 1)), Inf))

    open(joinpath(output, "amplitudes.csv"), "w") do amplitudes
        println(amplitudes, "case,kappa,r,alpha_real,alpha_imag,adj_re,adj_im,fit_re,fit_im,shape_error,wall_re,wall_im,near_re,near_im,guard_re,guard_im")
        open(joinpath(output, "fields.csv"), "w") do fields
            println(fields, "case,r,z_over_gap,v_re,v_im")
            save_scattering_field(fields, "incident", Zg, R, incident.v; incident=true)
            for (label, κ) in (("lower", κ0-0.18), ("matched", κ0), ("upper", κ0+0.18))
                height = roughness_height(R, envelope, κ)
                qh, eh = solved(Fh, Ah, roughness_rhs(Zg, R, height), "roughness $label")
                rough = velocity_field(qh, Zg, R)
                rhs, wall = make_scattering_rhs(Zg, R, incident, dincident, rough, height)
                q, e = solved(Ft, At, rhs, "scattered $label")
                qw = Ft \ wall
                near_rhs = weight_momentum_rhs(rhs, near, Zg)
                qnear, _ = solved(Ft, At, near_rhs, "near-source $label")
                qguard, _ = solved(Ft, At, weight_momentum_rhs(rhs, guard, Zg), "sponge exclusion $label")
                a = save_scattering_amplitudes(amplitudes, label, κ, q, qw, qnear, qguard, sections, Zg, R)
                save_scattering_field(fields, label, Zg, R, velocity_field(q, Zg, R).v)
                an, ag, a = getproperty.(a, :near), getproperty.(a, :guarded), getproperty.(a, :full)
                equivalent = a ./ evolution
                aref = window_average(radii, equivalent, first(radii), last(radii))
                α_eff = logfit(radii, a)
                α_near = logfit(radii, an)
                bulk_norm, wall_norm, bulk_tail = source_norms(rhs, wall, R, Zg, first(radii))
                @printf("  %s κ=%.2f |A(348)|=%.4e |A(375)|=%.4e |Aref|=%.4e, residuals %.1e / %.1e\n",
                        label, κ, abs(a[1]), abs(a[station]), abs(aref), eh, e)
                @printf("    α_eff %.5f%+.5fi, source l2 norms bulk %.3e wall %.3e, bulk tail fraction %.3e\n",
                        real(α_eff), imag(α_eff), bulk_norm, wall_norm, bulk_tail)
                @printf("    |A_near(375)| %.4e, |A_guard(375)| %.4e, α_near %.5f%+.5fi\n",
                        abs(an[station]), abs(ag[station]), real(α_near), imag(α_near))
                flush(stdout)
                if label == "matched"
                    check_source_phase(output, near_rhs, At, Ft, Zg, R, sections, evolution, an)
                end
            end
        end
    end
    println("Wrote scattering amplitudes and fields to $output")
end

if abspath(PROGRAM_FILE) == @__FILE__
    compute_hlns_scattering()
end
