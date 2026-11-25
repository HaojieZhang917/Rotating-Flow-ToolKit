# Continue the real radial roughness wavenumber at fixed height, envelope and incident field.
include(joinpath(@__DIR__, "compute_hlns_scattering.jl"))

const SCAN_OUTPUT = joinpath(@__DIR__, "results", "hlns_scattering_scan")
const WIDTH_OUTPUT = joinpath(@__DIR__, "results", "hlns_scattering_widths")
const WIDE_BUFFER_OUTPUT = joinpath(SCAN_OUTPUT, "wide_buffer")
const SCAN_RADII = (348.0, 375.0, 390.0)
const KAPPA_DISCOVERY = 100:10:720  # Integer thousandths of κδ.

function scan_source_phase(path, setup, base_kappa, near_rhs)
    (; Zg, R, At, Ft, sections) = setup
    results = Dict{Int,NTuple{3,Float64}}()
    function sample(io, k)
        shift = k/1000
        phase = cis.(shift .* (R.r .- SCATTER_CENTER))
        q, _ = solved(Ft, At, weight_momentum_rhs(near_rhs, phase, Zg), "phase shift $shift")
        fields = collocated_state(q, Zg, R)
        amplitudes = abs.(project_amplitude.(Ref(fields), sections))
        results[k] = amplitudes
        println(io, join((shift, base_kappa+shift, amplitudes...), ','))
    end
    open(path * ".partial", "w") do io
        println(io, "phase_shift,effective_kappa,near_348,near_375,near_390")
        for k in -200:10:200
            sample(io, k)
        end
        center = argmax(k -> results[k][1], sort!(collect(keys(results))))
        for k in max(-200, center-18):2:min(200, center+18)
            haskey(results,k) || sample(io, k)
        end
    end
    mv(path * ".partial", path; force=true)
    k = argmax(k -> results[k][1], sort!(collect(keys(results))))
    @printf("  Fixed-strength near source: peak at phase shift %.3f, effective κδ %.3f, |a(348)| %.7g\n",
            k/1000, base_kappa+k/1000, results[k][1])
end

function scan_width(setup, width, path; phase_check=false)
    (; Zg, R, incident, dincident, α_i, Ah, Fh, At, Ft, sections, near_weight, rotor) = setup
    envelope = roughness_envelope(R, width)
    α_f, α_spread = incident_phase_slope(dincident, R, envelope)
    nominal = α_i-α_f
    @printf("  Width σ_h/δ = %.1f: nominal κδ = %.6f, α_I = %.6f and α_f = %.6f (RMS %.6f)\n",
            width, nominal, α_i, α_f, α_spread)
    flush(stdout)

    function assemble(κ)
        height = roughness_height(R, envelope, κ)
        qh, _ = solved(Fh, Ah, roughness_rhs(Zg, R, height), "κδ=$κ roughness")
        rough = velocity_field(qh, Zg, R)
        rhs, wall = make_scattering_rhs(Zg, R, incident, dincident, rough, height)
        return rhs, wall, rough
    end

    function evaluate(κ)
        rhs, wall, rough = assemble(κ)
        rhs_near = weight_momentum_rhs(rhs, near_weight, Zg)
        wall_near = weight_momentum_rhs(wall, near_weight, Zg)
        q, _ = solved(Ft, At, rhs, "κδ=$κ full source")
        qnear, _ = solved(Ft, At, rhs_near, "κδ=$κ near source")
        fields = collocated_state(q, Zg, R)
        near_fields = collocated_state(qnear, Zg, R)
        a = project_amplitude.(Ref(fields), sections)
        an = project_amplitude.(Ref(near_fields), sections)
        rough_norm = sqrt(sum(u -> sum(abs2, u[rotor,:] .* transpose(near_weight)), rough))
        return (; full=a, near=an, bulk_norm=norm(rhs_near-wall_near),
                wall_norm=norm(wall_near), rough_norm)
    end

    results = Dict{Int,NamedTuple}()
    function sample(io, k, stage)
        κ = k/1000
        row = evaluate(κ)
        results[k] = row
        (; full, near, bulk_norm, wall_norm, rough_norm) = row
        println(io, join((κ, stage, α_f, α_i, nominal, abs.(full)..., abs.(near)...,
                          bulk_norm, wall_norm, rough_norm, real(full[2]), imag(full[2]),
                          real(near[2]), imag(near[2]), width, α_spread), ','))
        return row
    end

    function peak(keys, field, i)
        return argmax(k -> abs(getproperty(results[k], field)[i]), sort!(collect(keys)))
    end

    open(path * ".partial", "w") do io
        println(io, "kappa,stage,alpha_incident,alpha_type_i,nominal_kappa,full_348,full_375,full_390,near_348,near_375,near_390,bulk_band_norm,wall_norm,rough_band_norm,full_375_re,full_375_im,near_375_re,near_375_im,roughness_width,alpha_spread")
        for k in KAPPA_DISCOVERY
            sample(io, k, "discovery")
            if k % 100 == 0
                @printf("  discovery through κδ=%.2f\n", k/1000)
                flush(io)
                flush(stdout)
            end
        end
        centers = [peak(KAPPA_DISCOVERY, field, i) for field in (:full, :near) for i in eachindex(SCAN_RADII)]
        push!(centers, round(Int, 1000nominal))
        println("  Refining around κδ = ", sort!(unique(centers)) ./ 1000)
        flush(stdout)
        fine = Set(centers)
        for k in centers
            union!(fine, max(first(KAPPA_DISCOVERY), k-22):2:min(last(KAPPA_DISCOVERY), k+22))
        end
        for k in sort!(collect(setdiff(fine, keys(results))))
            sample(io, k, "refinement")
        end
    end
    mv(path * ".partial", path; force=true)
    for field in (:full, :near), (i, radius) in enumerate(SCAN_RADII)
        k = peak(keys(results), field, i)
        @printf("  %s peak at r/δ=%.0f: κδ=%.3f, amplitude %.7g\n",
                String(field), radius, k/1000, abs(getproperty(results[k], field)[i]))
    end
    println("Wrote $(length(results)) samples to $path")
    flush(stdout)
    if phase_check
        base_kappa = round(nominal; digits=3)
        rhs, _, _ = assemble(base_kappa)
        near_rhs = weight_momentum_rhs(rhs, near_weight, Zg)
        scan_source_phase(joinpath(dirname(path), "phase_scan.csv"), setup, base_kappa, near_rhs)
    end
end

function run_scattering_scan()
    coarse = "--coarse" in ARGS
    width_study = "--width-study" in ARGS
    wide_buffer = "--wide-buffer" in ARGS
    output_args = filter(arg -> arg ∉ ("--coarse", "--width-study", "--wide-buffer"), ARGS)
    default_output = width_study ? WIDTH_OUTPUT : (wide_buffer ? WIDE_BUFFER_OUTPUT : SCAN_OUTPUT)
    output = isempty(output_args) ? default_output : only(output_args)
    mkpath(output)
    BLAS.set_num_threads(2)
    N, dr = coarse ? (52, 1.0) : (64, 0.5)
    Zg = zgrid(cavity_baseflow(RE_H; N=300), N)
    inner, inner_width, inner_strength = wide_buffer ? (90.0, 130.0, 8.0) : (180.0, 40.0, 4.0)
    R = rops(inner, dr)
    sigma = sponge_profile(R; inner_width, inner_strength,
                           outer_width=30.0, outer_strength=4.0)
    println("Wavenumber scan, N=$N, Δr/δ=$dr, r/δ in [$inner, $(last(R.r))], inner sponge width $inner_width")
    incident = solve_incident(Zg, R, sigma)
    GC.gc()
    dincident = velocity_gradient(incident, Zg, R)
    α_i = real(type_i_at_roughness(Zg))
    Ah, Fh = factored_operator(Zg, R, ROUGHNESS_N, 0.0, sigma)
    At, Ft = factored_operator(Zg, R, N_MODE, TARGET_OMEGA_ROT, sigma)
    sections = scattering_sections(Zg, R, SCAN_RADII)
    # Compare all widths using the same source mask, inner/outer cutoffs and observation radii.
    near_weight, _ = scattering_source_weights(R)
    rotor = findall(z -> z <= 0.18Zg.Z, Zg.ζ)
    setup = (; Zg, R, incident, dincident, α_i, Ah, Fh, At, Ft, sections, near_weight, rotor)
    if width_study
        for width in (5.0, 10.0, 15.0)
            scan_width(setup, width, joinpath(output, "width_$(Int(width)).csv"))
        end
    else
        scan_width(setup, ROUGHNESS_WIDTH, joinpath(output, "scan.csv"); phase_check=wide_buffer)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_scattering_scan()
end
