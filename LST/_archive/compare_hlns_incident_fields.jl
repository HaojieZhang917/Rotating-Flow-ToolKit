# Compare the two stator harmonics with identical source and display conventions.
include(joinpath(@__DIR__, "compute_hlns_scattering.jl"))

const INCIDENT_COMPARISON = joinpath(@__DIR__, "results", "hlns_incident_comparison")
const SHORT_CARRIER = real(ALPHA_SEED)
const LONG_CARRIER = INCIDENT_CARRIER

function save_comparison_field(io, n, carrier, width, v, Zg, R)
    radial = findall(r -> 220 <= r <= 420, R.r)
    for i in radial, j in eachindex(Zg.ζ)
        println(io, join((n, TARGET_OMEGA_ROT, carrier, width, R.r[i], Zg.ζ[j]/Zg.Z,
                          real(v[j,i]), imag(v[j,i])), ','))
    end
end

function compare_hlns_incident_fields()
    output = isempty(ARGS) ? INCIDENT_COMPARISON : only(ARGS)
    mkpath(output)
    BLAS.set_num_threads(2)
    Zg = zgrid(cavity_baseflow(RE_H; N=300), 52)
    R = rops(180.0, 0.5)
    sigma = sponge_profile(R; inner_width=40.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
    η = Zg.ζ ./ Zg.Z
    core = findall(z -> 0.55 <= z <= 0.75, η)
    stator = findall(z -> 0.85 <= z, η)
    rotor = findall(z -> z <= 0.18, η)
    source_index = searchsortedfirst(R.r, SCATTER_CENTER)
    downstream_index = searchsortedfirst(R.r, 375.0)

    open(joinpath(output, "fields.csv"), "w") do fields
        println(fields, "n,omega_rot,kappa_f,width,r,z_over_gap,v_re,v_im")
        open(joinpath(output, "comparison.csv"), "w") do report
            println(report, "n,omega_rot,kappa_f,width,stator_304,core_375,stator_375,rotor_375,residual")
            for n in (N_MODE, INCIDENT_N)
                A, F = factored_operator(Zg, R, n, TARGET_OMEGA_ROT, sigma)
                for (carrier, width) in Iterators.product((SHORT_CARRIER, LONG_CARRIER), (4.0,12.0))
                    body(r, ζ) = stator_force(r, ζ/Zg.Z; center=SCATTER_CENTER, width, carrier)
                    q, error = solved(F, A, hlns_rhs(Zg, R; body), "incident comparison")
                    (; v) = velocity_field(q, Zg, R)
                    V_s = maximum(abs, v[stator, source_index])
                    downstream = v[:, downstream_index]
                    V_c = maximum(abs, downstream[core])
                    V_sd = maximum(abs, downstream[stator])
                    V_r = maximum(abs, downstream[rotor])
                    println(report, join((n, TARGET_OMEGA_ROT, carrier, width, V_s, V_c, V_sd, V_r, error), ','))
                    @printf("  n=%3d, carrier %.4f, width %.0f | stator at 304 %.4e, core at 375 %.4e, rotor at 375 %.4e\n",
                            n, carrier, width, V_s, V_c, V_r)
                    if (carrier, width) in ((SHORT_CARRIER, 4.0), (LONG_CARRIER, 12.0))
                        save_comparison_field(fields, n, carrier, width, v, Zg, R)
                    end
                end
                flush(report)
                flush(fields)
                flush(stdout)
            end
        end
    end
    println("Wrote comparison results to $output")
end

if abspath(PROGRAM_FILE) == @__FILE__
    compare_hlns_incident_fields()
end
