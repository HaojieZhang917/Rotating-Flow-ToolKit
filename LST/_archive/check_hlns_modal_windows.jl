# Type-I amplitude at a common radius from sliding downstream measurement windows.
include(joinpath(@__DIR__, "validate_hlns.jl"))

const RADII = collect(330.0:0.5:356.0)
const WINDOW_WIDTH = 8.0

function collocated_state(q, Zg, R)
    ix = gindex(R, Zg)
    u = reshape(view(q, 1:3ix.Nv), Zg.n, R.Nr, 3)
    vel = reshape(permutedims(u, (1, 3, 2)), 3Zg.n, R.Nr)
    p = reshape(view(q, 3ix.Nv+1:ix.Ntot), Zg.n - 2, R.Nh)
    state = vcat(vel, p * transpose(R.Iph))
    radial_derivative = vcat(vel * transpose(R.D1), p * transpose(R.Gph))
    return (; state, radial_derivative)
end

function adjoint_projection(op, α, x)
    m = refine_mode(transpose(op.L0), transpose(op.L1), transpose(op.L2), α + 1e-5)
    m.converged && abs(m.alpha - α) < 1e-9 || error("Type-I left mode failed to converge")
    y = m.vector
    first = transpose(op.L1 + α*op.L2) * y
    second = transpose(op.L2) * y
    normalization = transpose(first + α*second) * x
    return (q, qr) -> (transpose(first)*q - im*(transpose(second)*qr)) / normalization
end

function collect_amplitudes(solution)
    (; R, Zg, q_inlet, q_force) = solution
    responses = (collocated_state(q_inlet, Zg, R), collocated_state(q_force, Zg, R))
    nz = Zg.n
    rotor = findall(z -> 0 < z <= 0.18Zg.Z, Zg.ζ)
    weights = (Zg.ζ[rotor .+ 1] .- Zg.ζ[rotor .- 1]) ./ 2
    guess = ALPHA_SEED
    frozen_error = NaN
    sections = map(RADII) do r
        i = round(Int, (r - R.r[1])/R.dr) + 1
        @assert isapprox(R.r[i], r)
        op = local_pencil(Zg, r, N_MODE, OMEGA_LAB)
        α, mode = type_i_state(op, Zg, r, guess)
        guess = α
        project = adjoint_projection(op, α, mode[op.keep])
        if r == first(RADII)
            # Prescribe a frozen eigenmode with known complex amplitude on the staggered mesh.
            expected = 0.3 + 0.4im
            velocity = mode[1:3nz] * transpose(expected .* exp.(im*α .* (R.r .- r)))
            pressure = mode[3nz+1:end] * transpose(expected .* exp.(im*α .* (R.rh .- r)))
            q = vcat(vec(permutedims(reshape(velocity, nz, 3, R.Nr), (1, 3, 2))), vec(pressure))
            frozen = collocated_state(q, Zg, R)
            actual = project(frozen.state[op.keep, i], frozen.radial_derivative[op.keep, i])
            frozen_error = abs(actual / expected - 1)
        end
        shape = reshape(mode[1:3nz], nz, 3)[rotor, :]
        amplitudes = map(responses) do response
            q = view(response.state, :, i)
            qr = view(response.radial_derivative, :, i)
            fit, _ = fit_rotor_shape(shape, reshape(view(q, 1:3nz), nz, 3)[rotor, :], weights)
            return (adjoint=project(q[op.keep], qr[op.keep]), fit=fit)
        end
        return (; α, amplitudes)
    end
    return sections, frozen_error
end

function window_average(r, a, lo, hi)
    first_index = searchsortedfirst(r, lo)
    last_index = searchsortedlast(r, hi)
    i = first_index:last_index-1
    return sum((r[i .+ 1] .- r[i]) .* (a[i .+ 1] .+ a[i]) ./ 2) / (hi - lo)
end

function run_modal_windows()
    high_resolution = "--high-resolution" in ARGS
    output_args = filter(!=("--high-resolution"), ARGS)
    output = isempty(output_args) ? GLOBAL_CHECK_DIR : only(output_args)
    BLAS.set_num_threads(2)
    base = cavity_baseflow(RE_H; N=300)
    N, dr = high_resolution ? (88, 0.125) : (64, 0.25)
    println("Solving the Type-I cases for modal extraction (N=$N, Δr=$dr)")
    solution = solve_type_i_responses(base; N, dr)
    max(solution.inlet_residual, solution.force_residual) < 1e-8 || error("HLNS residual check failed")
    println("Extracting the local Type-I amplitudes")
    sections, frozen_error = collect_amplitudes(solution)
    frozen_error < 1e-4 || error("frozen Type-I amplitude check failed: $frozen_error")
    α = getproperty.(sections, :α)
    integral = vcat(0.0im, cumsum(diff(RADII) .* (α[1:end-1] .+ α[2:end]) ./ 2))
    mkpath(output)
    open(joinpath(output, "step3_type_i_modal_windows.csv"), "w") do io
        println(io, "response,method,window_left,window_center,window_right,reference_radius,axial_order,radial_step,amplitude_re,amplitude_im")
        for (k, label) in enumerate(("inlet", "force")), method in (:adjoint, :fit)
            equivalent = [getproperty(section.amplitudes[k], method) for section in sections] .* exp.(-im .* integral)
            windows = ComplexF64[]
            for lo in first(RADII):2:last(RADII)-WINDOW_WIDTH
                hi = lo + WINDOW_WIDTH
                a = window_average(RADII, equivalent, lo, hi)
                push!(windows, a)
                println(io, join((label, method, lo, (lo+hi)/2, hi, first(RADII), N, dr, real(a), imag(a)), ','))
            end
            @printf("  %-5s %-7s |A| = %.5e to %.5e; phase span %.3f°\n", label, method,
                    extrema(abs.(windows))..., rad2deg(maximum(angle.(windows ./ windows[1])) -
                                                       minimum(angle.(windows ./ windows[1]))))
        end
    end
    @printf("Frozen-mode relative complex-amplitude error %.2e\n", frozen_error)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_modal_windows()
end
