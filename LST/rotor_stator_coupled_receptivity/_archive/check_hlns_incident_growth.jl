# Check spatial growth of the n=-10 incident response against boundary and energy diagnostics.
include(joinpath(@__DIR__, "compute_hlns_scattering.jl"))

const GROWTH_OUTPUT = joinpath(@__DIR__, "results", "hlns_incident_growth")
const PROFILE_RADII = collect(260.25:0.75:414.75)
const BUDGET_INNER = 350.25
const BUDGET_OUTER = 399.75
const CORE_HEIGHT = 0.6684

function trap_weights(x)
    w = diff(x) ./ 2
    return [first(w); w[1:end-1] .+ w[2:end]; last(w)]
end

function incident_profile(Zg, R, v)
    η = Zg.ζ ./ Zg.Z
    core = (0.55 .<= η) .& (η .<= 0.75)
    stator = η .>= 0.85
    rotor = η .<= 0.18
    return map(PROFILE_RADII) do r
        i = searchsortedfirst(R.r, r)
        @assert R.r[i] == r
        section = view(v, :, i)
        (; r, core=maximum(abs, section[core]), stator=maximum(abs, section[stator]),
         rotor=maximum(abs, section[rotor]), complex_v=bary_interp(η, section, CORE_HEIGHT))
    end
end

function local_core_growth(Zg, r, initial_amplitude)
    α = map(r) do ri
        op = local_pencil(Zg, ri, INCIDENT_N, TARGET_OMEGA_ROT + INCIDENT_N)
        guess = 0.115 - 0.013im
        mode = refine_mode(op.L0, op.L1, op.L2, guess)
        mode.converged && abs(mode.alpha-guess) < 0.04 || error("Lost the core mode at r=$ri")
        mode.alpha
    end
    integrated = vcat(0.0im, cumsum(diff(r) .* (α[1:end-1] .+ α[2:end]) ./ 2))
    return α, initial_amplitude .* exp.(-imag.(integrated))
end

function energy_budget(q, Zg, R)
    sel = searchsortedfirst(R.r, BUDGET_INNER):searchsortedlast(R.r, BUDGET_OUTER)
    a, b = first(sel), last(sel)
    r = transpose(R.r)
    wz = trap_weights(Zg.ζ)
    weights = wz .* transpose(R.r[sel] .* trap_weights(R.r[sel]))
    sum_shell(f) = sum(f[:, sel] .* weights)
    (; u, v, w) = velocity_field(q, Zg, R)
    d = velocity_gradient((;u,v,w), Zg, R)
    velocity_sq = abs2.(u) .+ abs2.(v) .+ abs2.(w)
    pressure = zeros(ComplexF64, size(u))
    state = collocated_state(q, Zg, R).state
    pressure[2:end-1, :] .= view(state, 3Zg.n+1:size(state, 1), :)

    # Time average for a real single harmonic; units use viscosity = 1 and omit 2π.
    prod_radial = -real.(conj.(u) .* w) .* (Zg.Fz .* r) ./ 2
    prod_azimuthal = -real.(conj.(v) .* w) .* (Zg.Gz .* r) ./ 2
    prod_other = -(Zg.F .* (abs2.(u) .+ abs2.(v)) .+ Zg.Hz .* abs2.(w)) ./ 2
    gradθ = (im*INCIDENT_N .* u .- v, im*INCIDENT_N .* v .+ u, im*INCIDENT_N .* w)
    diss = (abs2.(gradθ[1]) .+ abs2.(gradθ[2]) .+ abs2.(gradθ[3])) ./ (2 .* r.^2)
    for c in 1:3
        diss .+= (abs2.(d.radial[c]) .+ abs2.(d.axial[c])) ./ 2
    end
    force = [first(incident_force(ri, ζ/Zg.Z)) for ζ in Zg.ζ, ri in R.r]
    work = real.(conj.(u) .* force) ./ 2

    advection = (Zg.F .* r) .* velocity_sq ./ 4
    pressure_transport = real.(pressure .* conj.(u)) ./ 2
    diffusion = -(real.(conj.(u).*d.radial.u .+ conj.(v).*d.radial.v .+ conj.(w).*d.radial.w)) ./ 2
    radial_flux(i) = R.r[i] * sum(wz .* (advection[:,i] + pressure_transport[:,i] + diffusion[:,i]))
    P_r, P_θ, P_other = sum_shell(prod_radial), sum_shell(prod_azimuthal), sum_shell(prod_other)
    D, W = sum_shell(diss), sum_shell(work)
    flux_left, flux_right = radial_flux(a), radial_flux(b)
    gain = P_r + P_θ + P_other - D + W
    closure = (flux_right - flux_left - gain)/max(abs(gain), eps())
    return (; P_r, P_θ, P_other, D, W, flux_left, flux_right, gain, closure)
end

function check_incident_growth()
    inner_sweep = "--inner-sweep" in ARGS
    sponge_split = "--sponge-split" in ARGS
    inner_sweep && sponge_split && error("Choose one boundary comparison")
    output_args = filter(arg -> arg ∉ ("--inner-sweep", "--sponge-split"), ARGS)
    default = if inner_sweep
        joinpath(GROWTH_OUTPUT, "inner_buffer")
    elseif sponge_split
        joinpath(GROWTH_OUTPUT, "sponge_split")
    else
        GROWTH_OUTPUT
    end
    output = isempty(output_args) ? default : only(output_args)
    mkpath(output)
    BLAS.set_num_threads(2)
    N, dr = 52, 0.75
    Zg = zgrid(cavity_baseflow(RE_H; N=300), N)
    cases = if inner_sweep
        # Hold the upstream sponge onset at r/δ=220 while changing its width and strength.
        (
            ("inner_150_width_70", 150.0, 450.0, 70.0, 4.0, 4.0),
            ("inner_120_width_100", 120.0, 450.0, 100.0, 4.0, 4.0),
            ("inner_90_width_130", 90.0, 450.0, 130.0, 4.0, 4.0),
            ("inner_90_width_130_strong", 90.0, 450.0, 130.0, 8.0, 4.0),
        )
    elseif sponge_split
        (
            ("inner_strong", 180.0, 450.0, 40.0, 8.0, 4.0),
            ("outer_strong", 180.0, 450.0, 40.0, 4.0, 8.0),
        )
    else
        (
            ("baseline", 180.0, 450.0, 40.0, 4.0, 4.0),
            ("inner_shift", 150.0, 450.0, 40.0, 4.0, 4.0),
            ("outer_shift", 180.0, 510.0, 40.0, 4.0, 4.0),
            ("strong_sponge", 180.0, 450.0, 40.0, 8.0, 8.0),
        )
    end
    names = ("case", "radial_shear_production", "azimuthal_shear_production", "other_production",
             "dissipation", "force_work", "flux_inner", "flux_outer", "net_production", "closure_relative", "wall_phase_slope")
    r = PROFILE_RADII
    growth_range = findall(x -> BUDGET_INNER <= x <= BUDGET_OUTER, r)
    baseline = ComplexF64[]
    lst_amplitude = fill(NaN, length(r))
    open(joinpath(output, "profiles.csv"), "w") do io
        println(io, "case,r,core_peak,stator_peak,rotor_peak,force_envelope,phase_re,phase_im,lst_amplitude")
        open(joinpath(output, "budget.csv"), "w") do budget_file
            println(budget_file, join(names, ','))
            for (label, inner, outer, width, inner_strength, outer_strength) in cases
                println("Running $label, r/δ = $inner to $outer")
                R = rops(inner, dr, round(Int, (outer-inner)/dr)+1)
                sigma = sponge_profile(R; inner_width=width, outer_width=30.0,
                                       inner_strength, outer_strength)
                A, F = factored_operator(Zg, R, INCIDENT_N, TARGET_OMEGA_ROT, sigma)
                rhs = hlns_rhs(Zg, R; body=(ri, ζ) -> incident_force(ri, ζ/Zg.Z))
                q, residual = solved(F, A, rhs, label)
                profile = incident_profile(Zg, R, velocity_field(q, Zg, R).v)
                complex_v = getproperty.(profile, :complex_v)
                if isempty(baseline)
                    baseline = complex_v[growth_range]
                    growth_start = first(growth_range)
                    _, amp = local_core_growth(Zg, r[growth_start:end], profile[growth_start].core)
                    lst_amplitude[growth_start:end] .= amp
                end
                check = maximum(abs.((complex_v[growth_range] .- baseline) ./ baseline))
                α = logfit(r[growth_range], complex_v[growth_range])
                @printf("  α_eff=%.6f%+.6fi, growth-window max relative complex change %.3e, residual %.2e\n",
                        real(α), imag(α), check, residual)
                for (j, row) in enumerate(profile)
                    println(io, join((label, row.r, row.core, row.stator, row.rotor,
                                     abs(first(incident_force(row.r, 0.955))),
                                     real(row.complex_v), imag(row.complex_v), lst_amplitude[j]), ','))
                end
                budget = energy_budget(q, Zg, R)
                dincident = velocity_gradient(velocity_field(q, Zg, R), Zg, R)
                slope, _ = incident_phase_slope(dincident, R, roughness_envelope(R))
                println(budget_file, join((label, values(budget)..., slope), ','))
                println("  energy budget $budget, wall phase slope $slope")
                flush(io)
                flush(budget_file)
                flush(stdout)
            end
        end
    end
    println("Wrote incident growth checks to $output")
end

if abspath(PROGRAM_FILE) == @__FILE__
    check_incident_growth()
end
