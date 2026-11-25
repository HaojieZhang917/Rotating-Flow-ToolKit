# Compare the incident and scattered fields after moving the outer sponge.
include(joinpath(@__DIR__, "compute_hlns_scattering.jl"))

const OUTLET_CASES = (
    baseline = (outer=450.0, width=30.0, strength=4.0),
    extended = (outer=550.0, width=30.0, strength=4.0),
    extended_strong = (outer=550.0, width=20.0, strength=8.0),
)

function write_outlet_field(io, label, name, field, Zg, R)
    # Keep the complete axial grid and thin the radial output outside the solve.
    for i in findfirst(==(240.0), R.r):2:R.Nr, j in eachindex(Zg.ζ)
        u, v, w = field.u[j,i], field.v[j,i], field.w[j,i]
        println(io, join((label, name, R.r[i], Zg.ζ[j]/Zg.Z,
                          real(v), imag(v), real(u), imag(u), real(w), imag(w)), ','))
    end
end

function write_outlet_profile(io, label, name, v, Zg, R, amplitudes)
    η = Zg.ζ ./ Zg.Z
    core = 0.55 .<= η .<= 0.75
    rotor = 0 .< η .<= 0.18
    for i in findfirst(==(240.0), R.r):R.Nr
        a = get(amplitudes, R.r[i], complex(NaN, NaN))
        println(io, join((label, name, R.r[i], maximum(abs, view(v, core, i)),
                          maximum(abs, view(v, rotor, i)), real(a), imag(a)), ','))
    end
end

function solve_outlet_scattering(F, A, rhs, label)
    q = F \ rhs
    defect = rhs - A*q
    scale = norm(rhs)
    residual = norm(defect)/scale
    if residual >= 1e-8
        # A long downstream growth region can make A*q much larger term by term
        # than the compact forcing. Check the effect of one defect correction.
        correction = F \ defect
        refined = q + correction
        refined_defect = rhs - A*refined
        refined_residual = norm(refined_defect)/scale
        if refined_residual < residual
            q, defect, residual = refined, refined_defect, refined_residual
        end
        relative_correction = norm(correction)/norm(q)
        row_scale = abs.(A)*abs.(q) + abs.(rhs)
        backward_error = maximum(abs.(defect) ./ max.(row_scale, floatmin(Float64)))
        @printf("  %s: relative correction %.3e, row-scaled backward error %.3e\n",
                label, relative_correction, backward_error)
    end
    residual < 1e-8 || error("$label failed residual and refinement checks: $residual")
    return q, residual
end

function check_outlet(label, output)
    (; outer, width, strength) = getproperty(OUTLET_CASES, Symbol(label))
    mkpath(output)
    BLAS.set_num_threads(2)
    N, dr = 64, 0.5
    inner = 90.0
    κ = 0.352
    Zg = zgrid(cavity_baseflow(RE_H; N=300), N)
    R = rops(inner, dr, round(Int, (outer-inner)/dr)+1)
    sigma = sponge_profile(R; inner_width=130.0, inner_strength=8.0,
                           outer_width=width, outer_strength=strength)
    println("$label: r/δ in [$inner, $outer], outer sponge begins at $(outer-width), strength $strength, κδ=$κ")
    incident = solve_incident(Zg, R, sigma)
    dincident = velocity_gradient(incident, Zg, R)
    envelope = roughness_envelope(R)
    height = roughness_height(R, envelope, κ)
    α_f, _ = incident_phase_slope(dincident, R, envelope)
    @printf("  roughness-weighted incident wall-shear phase slope %.8f\n", α_f)
    rough = let (A, F) = factored_operator(Zg, R, ROUGHNESS_N, 0.0, sigma)
        q, residual = solved(F, A, roughness_rhs(Zg, R, height), "roughness $label")
        @printf("  steady roughness residual %.3e\n", residual)
        velocity_field(q, Zg, R)
    end
    GC.gc()
    rhs, _ = make_scattering_rhs(Zg, R, incident, dincident, rough, height)
    near, guard = scattering_source_weights(R)
    # Project every 1.5 δ in the unsponge region using the same local eigenbasis.
    sections = scattering_sections(Zg, R, 348.0:1.5:(outer-width-1.5))
    At, Ft = factored_operator(Zg, R, N_MODE, TARGET_OMEGA_ROT, sigma)
    open(joinpath(output, "profiles.csv"), "w") do profiles
        println(profiles, "case,field,r,core_v,rotor_v,type_i_re,type_i_im")
        open(joinpath(output, "fields.csv"), "w") do fields
            println(fields, "case,field,r,eta,v_re,v_im,u_re,u_im,w_re,w_im")
            write_outlet_field(fields, label, "incident", incident, Zg, R)
            write_outlet_profile(profiles, label, "incident", incident.v, Zg, R, Dict{Float64,ComplexF64}())
            for (name, forcing) in (("full", rhs), ("near", weight_momentum_rhs(rhs, near, Zg)),
                                    ("guard", weight_momentum_rhs(rhs, guard, Zg)))
                q, residual = solve_outlet_scattering(Ft, At, forcing, "$label $name")
                @printf("  %s scattering residual %.3e\n", name, residual)
                field = velocity_field(q, Zg, R)
                state = collocated_state(q, Zg, R)
                amplitudes = Dict(s.r => project_amplitude(state, s) for s in sections)
                write_outlet_profile(profiles, label, name, field.v, Zg, R, amplitudes)
                if name != "guard"
                    write_outlet_field(fields, label, name, field, Zg, R)
                end
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || error("Usage: julia check_hlns_outlet_sensitivity.jl CASE OUTPUT_DIR")
    check_outlet(ARGS...)
end
