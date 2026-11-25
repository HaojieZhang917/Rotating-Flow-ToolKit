#=
First HLNS response checks for the laminar Batchelor cavity (Julia standard libraries only).

At fixed (n, ω_lab), reuse a sparse LU for two right-hand sides: a prescribed Type-I
velocity profile at the inner radius, and a localized radial body force at the stator.
Pass --high-resolution to add the N=88, Δr=0.125 case. An optional positional
argument specifies the output directory.
=#
include(joinpath(@__DIR__, "CavityLST.jl")); using .CavityLST
include(joinpath(@__DIR__, "CavityGlobal.jl")); using .CavityGlobal
include(joinpath(@__DIR__, "local_mode_tracking.jl"))
using LinearAlgebra, SparseArrays, Printf

const RE_H = 1000.0
const N_MODE = 16
const OMEGA_LAB = 24.0
const ALPHA_SEED = 0.448834 - 0.014588im
const MEASURE = collect(330.0:2.0:356.0)
const GLOBAL_CHECK_DIR = joinpath(@__DIR__, "results", "global_check")

function normalized_local_mode(op, Zg, r, guess, reference_height, label)
    m = refine_mode(op.L0, op.L1, op.L2, guess)
    m.converged && abs(m.alpha - guess) < 0.05 || error("lost $label branch at r=$r")
    q = zeros(ComplexF64, size(op.raw[1], 1))
    q[op.keep] .= m.vector
    nz = Zg.n
    v = view(q, nz+1:2nz)
    q ./= bary_interp(Zg.ζ ./ Zg.Z, v, reference_height)
    return m.alpha, q
end

type_i_state(op, Zg, r, guess) = normalized_local_mode(op, Zg, r, guess, 0.0478, "Type-I")

function type_i(Zg, r, guess)
    op = local_pencil(Zg, r, N_MODE, OMEGA_LAB)
    alpha, q = type_i_state(op, Zg, r, guess)
    return alpha, reshape(q[1:3*Zg.n], Zg.n, 3)
end

function fit_rotor_shape(shape, observed, weights)
    amplitude = sum(conj.(shape) .* observed .* weights) / sum(abs2.(shape) .* weights)
    mismatch = sqrt(sum(abs2.(observed .- amplitude .* shape) .* weights) /
                    sum(abs2.(observed) .* weights))
    return amplitude, mismatch
end

function logfit(r, amplitudes)
    phase = angle.(amplitudes)
    increments = diff(phase)
    unwrapped = vcat(phase[1], phase[1] .+ cumsum(increments .- 2π .* round.(increments ./ (2π))))
    design = hcat(ones(length(r)), r .- sum(r)/length(r))
    slope = (design \ complex.(log.(abs.(amplitudes)), unwrapped))[2]
    return -im*slope
end

function measure_modes(q, Zg, R)
    fields = velocity_field(q, Zg, R)
    # Fit all three velocity components in the rotor layer using axial quadrature weights.
    # The local profile is normalized to unit azimuthal velocity at ζ/Z = 0.0478.
    j = findall(z -> 0 < z <= 0.18Zg.Z, Zg.ζ)
    weights = (Zg.ζ[j .+ 1] .- Zg.ζ[j .- 1]) ./ 2
    guess = ALPHA_SEED
    return map(MEASURE) do r
        i = round(Int, (r - R.r[1])/R.dr) + 1
        @assert isapprox(R.r[i], r)
        alpha, mode = type_i(Zg, r, guess)
        guess = alpha
        shape = mode[j, :]
        observed = hcat(fields.u[j, i], fields.v[j, i], fields.w[j, i])
        amplitude, mismatch = fit_rotor_shape(shape, observed, weights)
        (; r, alpha, amplitude, mismatch)
    end
end

function fit_reference(samples)
    r = getproperty.(samples, :r)
    a = getproperty.(samples, :alpha)
    phase = vcat(0.0im, cumsum(diff(r) .* (a[1:end-1] .+ a[2:end]) ./ 2))
    return logfit(r, exp.(im .* phase))
end

function save_azimuthal_fields(path, Zg, R, q_inlet, q_force)
    inlet = velocity_field(q_inlet, Zg, R).v
    force = velocity_field(q_force, Zg, R).v
    open(path, "w") do io
        println(io, "r,z_over_gap,inlet_v_re,inlet_v_im,force_v_re,force_v_im")
        for i in eachindex(R.r), j in eachindex(Zg.ζ)
            row = (R.r[i], Zg.ζ[j]/Zg.Z, real(inlet[j, i]), imag(inlet[j, i]),
                   real(force[j, i]), imag(force[j, i]))
            println(io, join(row, ','))
        end
    end
end

function stator_force(r, z_over_gap; center=304.0, width=4.0, carrier=real(ALPHA_SEED))
    envelope = exp(-0.5*((r - center)/width)^2 - 0.5*((z_over_gap - 0.955)/0.02)^2)
    return (envelope * cis(carrier*(r - center)), 0, 0)
end

function solved(F, A, rhs, label)
    q = F \ rhs
    defect = rhs - A*q
    scale = norm(rhs)
    residual = norm(defect)/scale
    if residual >= 1e-8
        # The longer downstream growth region can amplify roundoff relative to the source norm.
        q += F \ defect
        residual = norm(rhs - A*q)/scale
    end
    residual < 1e-8 || error("$label residual = $residual")
    return q, residual
end

function solve_type_i_responses(base; N, dr, outer=HLNS_OUTLET, sponge_start=outer-30.0)
    inner = 280.0
    R = rops(inner, dr; outer)
    Zg = zgrid(base, N)
    sigma = sponge_profile(R; outer_width=outer-sponge_start, outer_strength=4.0)
    assembly_seconds = @elapsed A, _, ix = global_operator(Zg, R, N_MODE, OMEGA_LAB; sigma)
    guess = ALPHA_SEED
    for r in 330.0:-5.0:(inner + 5.0)
        guess, _ = type_i(Zg, r, guess)
    end
    _, mode = type_i(Zg, inner, guess)
    z = Zg.ζ ./ Zg.Z
    inlet(ζ) = ntuple(c -> bary_interp(z, view(mode, :, c), ζ/Zg.Z), 3)
    rhs_inlet = hlns_rhs(Zg, R; inner=inlet)
    rhs_force = hlns_rhs(Zg, R; body=(r, ζ) -> stator_force(r, ζ/Zg.Z))
    factor_seconds = @elapsed factor = lu(A)
    solve_seconds = @elapsed begin
        q_zero = factor \ hlns_rhs(Zg, R)
        q_inlet, inlet_residual = solved(factor, A, rhs_inlet, "Type-I inlet")
        q_force, force_residual = solved(factor, A, rhs_force, "Type-I body force")
    end
    zero_error = norm(q_zero, Inf)
    return (; R, Zg, q_inlet, q_force, zero_error, inlet_residual, force_residual,
            unknowns=ix.Ntot, nonzeros=nnz(A), assembly_seconds, factor_seconds, solve_seconds)
end

function run_case(base, name; N, dr, outer, sponge_start, field_output=nothing)
    println("Running $name (N=$N, Δr=$dr, outer radius=$outer)")
    solution = solve_type_i_responses(base; N, dr, outer, sponge_start)
    (; R, Zg, q_inlet, q_force, zero_error, inlet_residual, force_residual,
       unknowns, nonzeros, assembly_seconds, factor_seconds, solve_seconds) = solution
    # Downstream spectra are compared against a radially varying local reference.
    inlet_samples = measure_modes(q_inlet, Zg, R)
    force_samples = measure_modes(q_force, Zg, R)
    a_ref = fit_reference(inlet_samples)
    a_inlet = logfit(MEASURE, getproperty.(inlet_samples, :amplitude))
    a_force = logfit(MEASURE, getproperty.(force_samples, :amplitude))
    if field_output !== nothing
        save_azimuthal_fields(field_output, Zg, R, q_inlet, q_force)
    end
    @printf("  %d unknowns, LU %.2f s, residuals %.2e / %.2e\n", unknowns, factor_seconds,
            inlet_residual, force_residual)
    @printf("  alpha: reference %.6f%+.6fi, inlet %.6f%+.6fi, force %.6f%+.6fi\n",
            real(a_ref), imag(a_ref), real(a_inlet), imag(a_inlet), real(a_force), imag(a_force))
    return (; name, N, dr, outer, sponge_start, unknowns, nonzeros, assembly_seconds,
            factor_seconds, solve_seconds, zero_error, inlet_residual, force_residual, a_ref,
            a_inlet, a_force, inlet_samples, force_samples)
end

function amplitude_change(a, b)
    x, y = getproperty.(a, :amplitude), getproperty.(b, :amplitude)
    return norm(x - y)/norm(y)
end

format_alpha(a) = @sprintf("%.6f %+.6fi", real(a), imag(a))

function main()
    high_resolution = "--high-resolution" in ARGS
    output_args = filter(!=("--high-resolution"), ARGS)
    output = isempty(output_args) ? GLOBAL_CHECK_DIR : only(output_args)
    BLAS.set_num_threads(2)
    mkpath(output)
    base = cavity_baseflow(RE_H; N=300)
    coarse = run_case(base, "coarse"; N=44, dr=1.0, outer=390.0, sponge_start=360.0)
    fine = run_case(base, "refined"; N=52, dr=0.5, outer=390.0, sponge_start=360.0)
    extended = run_case(base, "extended"; N=52, dr=0.5, outer=402.0, sponge_start=370.0)
    field_path = joinpath(output, "step2_hlns_azimuthal_fields.csv")
    finest = run_case(base, "finest"; N=64, dr=0.25, outer=390.0, sponge_start=360.0,
                      field_output=high_resolution ? nothing : field_path)
    cases = [coarse, fine, extended, finest]
    comparisons = [("Coarse to refined", coarse, fine), ("Refined to finest", fine, finest)]
    if high_resolution
        GC.gc()
        high = run_case(base, "high_resolution"; N=88, dr=0.125, outer=390.0, sponge_start=360.0,
                        field_output=field_path)
        push!(cases, high)
        push!(comparisons, ("N=64 to N=88", finest, high))
    end
    push!(comparisons, ("Outlet and sponge shift", fine, extended))
    open(joinpath(output, "step2_hlns_profiles.csv"), "w") do io
        println(io, "case,response,r,local_alpha_re,local_alpha_im,amplitude_re,amplitude_im,shape_residual")
        for c in cases, (label, samples) in (("inlet", c.inlet_samples), ("force", c.force_samples)), s in samples
            println(io, join((c.name, label, s.r, real(s.alpha), imag(s.alpha), real(s.amplitude),
                              imag(s.amplitude), s.mismatch), ','))
        end
    end
    open(joinpath(output, "step2_hlns_response.md"), "w") do io
        print(io, """
        # HLNS preliminary Type-I response check

        Laminar Batchelor base, Re_h = 1000, n = 16, ω_lab = 24. The inner radius is 280δ.
        The outlet sponge is quadratic with peak damping 4Ω. The body force is centered at
        r = 304δ and ζ/Z = 0.955, with Gaussian widths 4δ and 0.02Z and carrier α = 0.448834.
        Both responses use homogeneous conditions on the disks and at the outlet.

        | Case | Axial order | Δr/δ | Outlet/δ | Sponge starts at r/δ | Unknowns | nnz(A) | Assembly / LU / 3 solves (s) |
        |---|---|---|---|---|---|---|---|
        """)
        for c in cases
            @printf(io, "| %s | %d | %.2f | %.0f | %.0f | %d | %d | %.2f / %.2f / %.2f |\n",
                    c.name, c.N, c.dr, c.outer, c.sponge_start, c.unknowns, c.nonzeros,
                    c.assembly_seconds, c.factor_seconds, c.solve_seconds)
        end
        print(io, """

        From r/δ = 330 to 356, the complex amplitude is estimated by fitting the three velocity
        components to the local Type-I shape in the rotor layer. A log-amplitude and unwrapped-phase
        regression gives α. The LST reference uses the same fit on exp(i∫α_local dr).
        Shape mismatch is the maximum relative weighted fit residual over the measurement stations.

        | Case | Zero response (∞-norm) | Relative residual, inlet / force | α, LST | α, inlet | α, force | Shape mismatch, inlet / force |
        |---|---|---|---|---|---|---|
        """)
        for c in cases
            @printf(io, "| %s | %.1e | %.2e / %.2e | %s | %s | %s | %.2e / %.2e |\n",
                    c.name, c.zero_error, c.inlet_residual, c.force_residual, format_alpha(c.a_ref),
                    format_alpha(c.a_inlet), format_alpha(c.a_force),
                    maximum(s.mismatch for s in c.inlet_samples), maximum(s.mismatch for s in c.force_samples))
        end
        for (label, a, b) in comparisons
            @printf(io, "\n- %s: relative change of the complex amplitude across the measurement stations is %.3e (inlet) and %.3e (force).\n",
                    label, amplitude_change(a.inlet_samples, b.inlet_samples), amplitude_change(a.force_samples, b.force_samples))
        end
        println(io, "\nThe LST comparison is a propagation check for the inlet mode. The body-force fit also measures how much of the downstream field is left after fitting that local mode.")
    end
    all(c -> c.zero_error == 0 && max(c.inlet_residual, c.force_residual) < 1e-8, cases) ||
        error("HLNS linear solve check failed")
    reference = last(cases)
    phase_error = abs(real(reference.a_inlet - reference.a_ref)/real(reference.a_ref))
    growth_error = abs(imag(reference.a_inlet - reference.a_ref)/imag(reference.a_ref))
    phase_error < 0.01 && growth_error < 0.05 || error("Type-I propagation check failed")
    amplitude_change(fine.inlet_samples, extended.inlet_samples) < 0.01 &&
        amplitude_change(fine.force_samples, extended.force_samples) < 0.01 ||
        error("Type-I measurement region is sensitive to the outlet and sponge shift")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
