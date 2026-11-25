# Direct excitation on an extended domain. Reuse the Step 2 source and Step 3 projection.
include(joinpath(@__DIR__, "check_hlns_modal_windows.jl"))

function reconstruct_type_i(q, Zg, R)
    fields = collocated_state(q, Zg, R)
    indices = [round(Int, (r-R.r[1])/R.dr) + 1 for r in RADII]
    @assert R.r[indices] == RADII
    guess = ALPHA_SEED
    modes = map(zip(RADII, indices)) do (r, i)
        op = local_pencil(Zg, r, N_MODE, OMEGA_LAB)
        α, mode = type_i_state(op, Zg, r, guess)
        guess = α
        project = adjoint_projection(op, α, mode[op.keep])
        a = project(fields.state[op.keep, i], fields.radial_derivative[op.keep, i])
        return (; α, a, v=mode[Zg.n+1:2Zg.n])
    end
    α = getproperty.(modes, :α)
    phase = vcat(0.0im, cumsum(diff(RADII) .* (α[1:end-1] .+ α[2:end]) ./ 2))
    propagation = exp.(im .* phase)
    at_reference = getproperty.(modes, :a) ./ propagation
    starts = first(RADII):2:last(RADII)-WINDOW_WIDTH
    windows = [window_average(RADII, at_reference, lo, lo+WINDOW_WIDTH) for lo in starts]
    a0 = sum(windows) / length(windows)
    v = fill(ComplexF64(NaN, NaN), Zg.n, R.Nr)
    for (k, i) in enumerate(indices)
        v[:, i] .= a0 .* propagation[k] .* modes[k].v
    end
    window_spread = maximum(abs.(windows .- a0)) / abs(a0)
    return v, indices, a0, window_spread
end

function compute_direct_fields()
    output = isempty(ARGS) ? GLOBAL_CHECK_DIR : only(ARGS)
    mkpath(output)
    BLAS.set_num_threads(2)
    base = cavity_baseflow(RE_H; N=300)
    Zg = zgrid(base, 88)
    R = rops(180.0, 0.5)
    σ = sponge_profile(R; inner_width=40.0, inner_strength=4.0, outer_width=30.0, outer_strength=4.0)
    println("Solving the direct response on $(first(R.r)) ≤ r/δ ≤ $(last(R.r))")
    A, _, _ = global_operator(Zg, R, N_MODE, OMEGA_LAB; sigma=σ)
    rhs = hlns_rhs(Zg, R; body=(r, ζ) -> stator_force(r, ζ/Zg.Z))
    seconds = @elapsed q, residual = solved(lu(A), A, rhs, "HLNS direct field")
    @printf("Sparse solve %.2f s, relative residual %.2e\n", seconds, residual)
    v_mode, indices, a0, window_spread = reconstruct_type_i(q, Zg, R)
    (; u, v, w) = velocity_field(q, Zg, R)
    layer = findall(z -> 0 < z <= 0.18Zg.Z, Zg.ζ)
    weights = (Zg.ζ[layer .+ 1] .- Zg.ζ[layer .- 1]) ./ 2
    raw = v[layer, indices]
    projected = v_mode[layer, indices]
    relative_shape_error = sqrt(sum(abs2.(raw - projected) .* weights) / sum(abs2.(raw) .* weights))
    @printf("Type-I at r/δ=330: |A|=%.6e, phase=%+.2f deg, window deviation %.2f%%\n",
            abs(a0), rad2deg(angle(a0)), 100window_spread)
    @printf("Rotor-layer azimuthal velocity: max raw %.6e, max Type-I %.6e, relative reconstruction mismatch %.3f\n",
            maximum(abs, raw), maximum(abs, projected), relative_shape_error)
    nz = Zg.n
    path = joinpath(output, "step2_hlns_direct_fields.csv")
    open(path, "w") do io
        println(io, "r,z_over_gap,force_abs,u_re,u_im,v_re,v_im,w_re,w_im,type_i_v_re,type_i_v_im")
        for i in eachindex(R.r), j in eachindex(Zg.ζ)
            z = Zg.ζ[j]/Zg.Z
            f = (1 < i < R.Nr && 1 < j < nz) ? abs(first(stator_force(R.r[i], z))) : 0.0
            row = (R.r[i], z, f, real(u[j,i]), imag(u[j,i]), real(v[j,i]), imag(v[j,i]),
                   real(w[j,i]), imag(w[j,i]), real(v_mode[j,i]), imag(v_mode[j,i]))
            println(io, join(row, ','))
        end
    end
    println("Wrote $path")
end

if abspath(PROGRAM_FILE) == @__FILE__
    compute_direct_fields()
end
