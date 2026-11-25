# Check whether a prescribed Type-I wave retains the local LST velocity shape.
include(joinpath(@__DIR__, "validate_hlns.jl"))

const SHAPE_HEIGHT = range(0.0, 0.18; length=181)
const SHAPE_REFERENCE_HEIGHT = 0.0478

function type_i_shape_samples(base; N, dr, outer, sponge_start)
    solution = solve_type_i_responses(base; N, dr, outer, sponge_start)
    (; R, Zg, q_inlet, inlet_residual, factor_seconds) = solution
    inlet_residual < 1e-8 || error("HLNS inlet solve residual is $inlet_residual")
    @printf("  LU %.2f s, relative inlet solve residual %.2e\n", factor_seconds, inlet_residual)

    (; u, v, w) = velocity_field(q_inlet, Zg, R)
    z = Zg.ζ ./ Zg.Z
    guess = ALPHA_SEED
    samples = map(MEASURE) do r
        i = round(Int, (r - first(R.r))/R.dr) + 1
        @assert isapprox(R.r[i], r)
        guess, mode = type_i(Zg, r, guess)
        observed = hcat(u[:, i], v[:, i], w[:, i])
        # One complex reference for all three components, preserving their relative phase.
        reference = bary_interp(z, view(observed, :, 2), SHAPE_REFERENCE_HEIGHT)
        iszero(reference) && error("Cannot normalize at r=$r")
        hlns = [bary_interp(z, view(observed, :, c), height)/reference
                for height in SHAPE_HEIGHT, c in 1:3]
        # type_i already normalizes LST using the same v reference height.
        lst = [bary_interp(z, view(mode, :, c), height)
               for height in SHAPE_HEIGHT, c in 1:3]
        (; r, hlns, lst)
    end
    return (; samples, inlet_residual)
end

function relative_shape_error(observed, reference, weights)
    return sqrt(sum(weights .* abs2.(observed .- reference)) /
                sum(weights .* abs2.(observed)))
end

function save_type_i_shape(output, cases, high)
    weights = ones(length(SHAPE_HEIGHT))
    weights[[1, end]] .= 0.5  # Trapezoid rule on the common uniformly spaced height grid.
    open(joinpath(output, "step2_hlns_type_i_shape_errors.csv"), "w") do io
        println(io, "case,r,anchored_error,best_fit_error,u_error,v_error,w_error,shape_vs_high,linear_residual")
        for (name, result) in cases
            for (sample, high_sample) in zip(result.samples, high.samples)
                (; r, hlns, lst) = sample
                @assert r == high_sample.r
                anchored = relative_shape_error(hlns, lst, weights)
                _, best_fit = fit_rotor_shape(lst, hlns, weights)
                components = [relative_shape_error(view(hlns, :, c), view(lst, :, c), weights)
                              for c in 1:3]
                grid_change = relative_shape_error(high_sample.hlns, hlns, weights)
                println(io, join((name, r, anchored, best_fit, components..., grid_change,
                                  result.inlet_residual), ','))
            end
        end
    end
    open(joinpath(output, "step2_hlns_type_i_shape_profiles.csv"), "w") do io
        println(io, "r,z_over_gap,hlns_u_re,hlns_u_im,lst_u_re,lst_u_im,hlns_v_re,hlns_v_im,lst_v_re,lst_v_im,hlns_w_re,hlns_w_im,lst_w_re,lst_w_im")
        for (; r, hlns, lst) in high.samples, (j, height) in enumerate(SHAPE_HEIGHT)
            values = [(real(hlns[j, c]), imag(hlns[j, c]), real(lst[j, c]), imag(lst[j, c]))
                      for c in 1:3]
            println(io, join((r, height, Iterators.flatten(values)...), ','))
        end
    end
end

function check_type_i_shape()
    output = isempty(ARGS) ? GLOBAL_CHECK_DIR : only(ARGS)
    mkpath(output)
    BLAS.set_num_threads(2)
    base = cavity_baseflow(RE_H; N=300)
    setups = [
        "finest" => (; N=64, dr=0.25, outer=390.0, sponge_start=360.0),
        "extended" => (; N=64, dr=0.25, outer=402.0, sponge_start=370.0),
        "high_resolution" => (; N=88, dr=0.125, outer=390.0, sponge_start=360.0),
    ]
    cases = map(setups) do (name, setup)
        println("Running $name")
        result = type_i_shape_samples(base; setup...)
        GC.gc()
        return name => result
    end
    save_type_i_shape(output, cases, last(cases).second)
    println("Wrote Type-I shape profiles and errors to $output")
end

if abspath(PROGRAM_FILE) == @__FILE__
    check_type_i_shape()
end
