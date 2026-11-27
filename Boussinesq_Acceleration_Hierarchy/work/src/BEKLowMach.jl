module BEKLowMach

using LinearAlgebra
using DelimitedFiles
using ..BEKIsothermal

export LowMachConfig, LowMachSolution,
       lowmach_constprop_config, lowmach_chapman_config,
       lowmach_powerlaw_config, lowmach_sutherland_config,
       solenoidal_idealgas_config, consistent_boussinesq_config,
       solve_lowmach_isothermal, solve_lowmach_fixed_tw,
       solve_lowmach_fixed_m, solve_lowmach_pseudoarclength,
       lowmach_fixed_tw_condition, lowmach_primitive_h,
       lowmach_tail_tw, lowmach_tail_length, write_lowmach_solution

const DEFAULT_PR = 0.72

struct LowMachConfig
    eos::Symbol           # :ideal_gas (chi = 1/T) or :linear (chi = 1 - gamma*(T-1))
    mass_continuity::Bool # true: div(rho*u)=0 with M=chi*H; false: div(u)=0 diagnostic with M=H
    transport::Symbol     # :powerlaw or :sutherland
    sigma::Float64        # used when transport == :powerlaw: mu(T) = kappa(T) = T^sigma
    S_mu::Float64         # used when transport == :sutherland: S_mu* / T_inf*
    S_k::Float64          # used when transport == :sutherland: S_k* / T_inf*
    gamma::Float64        # used only when eos == :linear
    Pr::Float64
    label::String
end

LowMachConfig(eos::Symbol, mass_continuity::Bool, sigma::Float64,
              gamma::Float64, Pr::Float64, label::String) =
    LowMachConfig(eos, mass_continuity, :powerlaw, sigma, 0.0, 0.0, gamma, Pr, label)

lowmach_constprop_config(; Pr=DEFAULT_PR) =
    LowMachConfig(:ideal_gas, true, :powerlaw, 0.0, 0.0, 0.0, 1.0, Float64(Pr), "lowmach_constprop")

lowmach_chapman_config(; Pr=DEFAULT_PR) =
    LowMachConfig(:ideal_gas, true, :powerlaw, 1.0, 0.0, 0.0, 1.0, Float64(Pr), "lowmach_chapman")

lowmach_powerlaw_config(sigma::Real; Pr=DEFAULT_PR) =
    LowMachConfig(:ideal_gas, true, :powerlaw, Float64(sigma), 0.0, 0.0, 1.0, Float64(Pr),
                  "lowmach_sigma_$(sigma)")

lowmach_sutherland_config(; S_mu::Real=110.4/300.0, S_k::Real=194.0/300.0, Pr=DEFAULT_PR) =
    LowMachConfig(:ideal_gas, true, :sutherland, 0.0, Float64(S_mu), Float64(S_k), 1.0,
                  Float64(Pr), "lowmach_sutherland_air")

solenoidal_idealgas_config(; Pr=DEFAULT_PR) =
    LowMachConfig(:ideal_gas, false, :powerlaw, 0.0, 0.0, 0.0, 1.0, Float64(Pr), "solenoidal_idealgas_diag")

consistent_boussinesq_config(; gamma=1.0, Pr=DEFAULT_PR) =
    LowMachConfig(:linear, false, :powerlaw, 0.0, 0.0, 0.0, Float64(gamma), Float64(Pr), "consistent_boussinesq")

struct LowMachSolution
    Ro::Float64
    Co::Float64
    config::LowMachConfig
    operators::BEKOperators
    fields::Matrix{Float64} # rows: M (chi*H or H), F, G, T
    Tw::Float64
    Minf::Float64           # equals Hinf since T(infinity) = 1 => chi(infinity) = 1
    residual::Float64
    iterations::Int
end

pack(fields) = vec(permutedims(fields))
unpack(state, n) = permutedims(reshape(state, n, 4))

@inline function _eos(T::AbstractVector{Float64}, cfg::LowMachConfig)
    if cfg.eos === :ideal_gas
        any(t -> t <= 0.0, T) && error("non-positive temperature encountered in ideal-gas EOS")
        chi = 1.0 ./ T
        chi_T = -1.0 ./ (T .^ 2)
        return chi, chi_T
    elseif cfg.eos === :linear
        chi = 1.0 .- cfg.gamma .* (T .- 1.0)
        chi_T = fill(-cfg.gamma, length(T))
        return chi, chi_T
    else
        error("unsupported eos=$(cfg.eos)")
    end
end

@inline function _sutherland_law(T::AbstractVector{Float64}, S::Float64)
    any(t -> t <= 0.0, T) && error("non-positive temperature encountered in Sutherland law")
    f = (T .^ 1.5) .* ((1.0 + S) ./ (T .+ S))
    gp = (1.5 ./ T) .- (1.0 ./ (T .+ S))
    gpp = (-1.5 ./ (T .^ 2)) .+ (1.0 ./ ((T .+ S) .^ 2))
    fp = f .* gp
    fpp = f .* (gp .^ 2 .+ gpp)
    return f, fp, fpp
end

@inline function _transport_pair(T::AbstractVector{Float64}, cfg::LowMachConfig)
    if cfg.transport === :powerlaw
        sigma = cfg.sigma
        if sigma == 0.0
            n = length(T)
            o, z = ones(n), zeros(n)
            return (o, z, z), (o, z, z)
        elseif sigma == 1.0
            n = length(T)
            t, o, z = collect(T), ones(n), zeros(n)
            return (t, o, z), (t, o, z)
        else
            any(t -> t <= 0.0, T) && error("non-positive temperature encountered in power-law viscosity")
            mu = T .^ sigma
            mu_T = sigma .* (T .^ (sigma - 1.0))
            mu_TT = (sigma * (sigma - 1.0)) .* (T .^ (sigma - 2.0))
            return (mu, mu_T, mu_TT), (mu, mu_T, mu_TT)
        end
    elseif cfg.transport === :sutherland
        return _sutherland_law(T, cfg.S_mu), _sutherland_law(T, cfg.S_k)
    else
        error("unsupported transport=$(cfg.transport)")
    end
end

function lowmach_primitive_h(sol::LowMachSolution)
    M = view(sol.fields, 1, :)
    T = view(sol.fields, 4, :)
    sol.config.mass_continuity || return collect(M)
    chi, _ = _eos(T, sol.config)
    M ./ chi
end

function lowmach_tail_tw(Ro::Real, cfg::LowMachConfig)
    r = Float64(Ro)
    s = (2.0 - r - r^2) / 2.0
    omega = s + r
    if cfg.eos === :ideal_gas
        abs(omega) <= 1e-15 && return Inf
        return (s / omega)^2
    else
        return 1.0 + (1.0 - (omega / s)^2) / cfg.gamma
    end
end

function lowmach_tail_length(sol::LowMachSolution)
    val = sol.config.Pr * sol.Ro * sol.Minf
    val > 0 ? 1.0 / val : Inf
end

function _residual_jacobian(state, Ro::Float64, tw::Float64,
                            cfg::LowMachConfig, op::BEKOperators)
    abs(Ro) > 1e-12 || error("differential-rotation BEK form is non-uniform at Ro=0")
    n = length(op.x)
    M = view(state, 1:n)
    F = view(state, n+1:2n)
    G = view(state, 2n+1:3n)
    T = view(state, 3n+1:4n)

    chi, chi_T = _eos(T, cfg)
    (mu, mu_T, mu_TT), (kappa, kappa_T, kappa_TT) = _transport_pair(T, cfg)

    D, D2 = op.deta, op.deta2
    Fp, Fpp = D * F, D2 * F
    Gp, Gpp = D * G, D2 * G
    Tp, Tpp = D * T, D2 * T

    Co = 2.0 - Ro - Ro^2
    s = Co / 2.0
    omega = s + Ro
    q = s .+ Ro .* G
    Pr = cfg.Pr
    I_n = Matrix{Float64}(I, n, n)

    J = zeros(4n, 4n)
    rM, rF, rG, rT = 1:n, n+1:2n, 2n+1:3n, 3n+1:4n

    if cfg.mass_continuity
        res_M = D * M .+ 2.0 .* chi .* F
        res_F = mu .* Fpp .+ mu_T .* Tp .* Fp .+
                Ro .* (chi .* F.^2 .+ M .* Fp) .- chi .* (q.^2 ./ Ro) .+ (omega^2 / Ro)
        res_G = mu .* Gpp .+ mu_T .* Tp .* Gp .+
                Ro .* (2.0 .* chi .* F .* G .+ M .* Gp) .+ chi .* Co .* F
        res_T = kappa .* Tpp .+ kappa_T .* (Tp .^ 2) .+ Pr .* Ro .* M .* Tp

        J[rM, rM] .= D
        J[rM, rF] .= Diagonal(2.0 .* chi)
        J[rM, rT] .= Diagonal(2.0 .* chi_T .* F)

        J[rF, rM] .= Diagonal(Ro .* Fp)
        J[rF, rF] .= Diagonal(mu) * D2 +
                     Diagonal(mu_T .* Tp .+ Ro .* M) * D +
                     Diagonal(2.0 * Ro .* chi .* F)
        J[rF, rG] .= Diagonal(-2.0 .* chi .* q)
        J[rF, rT] .= Diagonal(mu_T .* Fpp .+ mu_TT .* Tp .* Fp .+
                              chi_T .* (Ro .* F.^2 .- q.^2 ./ Ro)) +
                     Diagonal(mu_T .* Fp) * D

        J[rG, rM] .= Diagonal(Ro .* Gp)
        J[rG, rF] .= Diagonal(chi .* (2.0 * Ro .* G .+ Co))
        J[rG, rG] .= Diagonal(mu) * D2 +
                     Diagonal(mu_T .* Tp .+ Ro .* M) * D +
                     Diagonal(2.0 * Ro .* chi .* F)
        J[rG, rT] .= Diagonal(mu_T .* Gpp .+ mu_TT .* Tp .* Gp .+
                              chi_T .* F .* (2.0 * Ro .* G .+ Co)) +
                     Diagonal(mu_T .* Gp) * D

        J[rT, rM] .= Diagonal(Pr * Ro .* Tp)
        J[rT, rT] .= Diagonal(kappa) * D2 +
                     Diagonal(2.0 .* kappa_T .* Tp .+ Pr * Ro .* M) * D +
                     Diagonal(kappa_T .* Tpp .+ kappa_TT .* (Tp .^ 2))
    else
        # Solenoidal velocity diagnostic (M == H, div(u) = 0)
        Ar = Ro .* (F.^2 .+ M .* Fp) .- q.^2 ./ Ro
        Atheta = Ro .* (2.0 .* F .* G .+ M .* Gp) .+ Co .* F
        res_M = D * M .+ 2.0 .* F
        res_F = mu .* Fpp .+ mu_T .* Tp .* Fp .+ chi .* Ar .+ (omega^2 / Ro)
        res_G = mu .* Gpp .+ mu_T .* Tp .* Gp .+ chi .* Atheta
        res_T = kappa .* Tpp .+ kappa_T .* (Tp .^ 2) .+ Pr .* Ro .* M .* Tp

        J[rM, rM] .= D
        J[rM, rF] .= 2.0 .* I_n

        J[rF, rM] .= Diagonal(chi .* Ro .* Fp)
        J[rF, rF] .= Diagonal(mu) * D2 +
                     Diagonal(mu_T .* Tp .+ chi .* Ro .* M) * D +
                     Diagonal(2.0 * Ro .* chi .* F)
        J[rF, rG] .= Diagonal(-2.0 .* chi .* q)
        J[rF, rT] .= Diagonal(mu_T .* Fpp .+ mu_TT .* Tp .* Fp .+ chi_T .* Ar) +
                     Diagonal(mu_T .* Fp) * D

        J[rG, rM] .= Diagonal(chi .* Ro .* Gp)
        J[rG, rF] .= Diagonal(chi .* (2.0 * Ro .* G .+ Co))
        J[rG, rG] .= Diagonal(mu) * D2 +
                     Diagonal(mu_T .* Tp .+ chi .* Ro .* M) * D +
                     Diagonal(2.0 * Ro .* chi .* F)
        J[rG, rT] .= Diagonal(mu_T .* Gpp .+ mu_TT .* Tp .* Gp .+ chi_T .* Atheta) +
                     Diagonal(mu_T .* Gp) * D

        J[rT, rM] .= Diagonal(Pr * Ro .* Tp)
        J[rT, rT] .= Diagonal(kappa) * D2 +
                     Diagonal(2.0 .* kappa_T .* Tp .+ Pr * Ro .* M) * D +
                     Diagonal(kappa_T .* Tpp .+ kappa_TT .* (Tp .^ 2))
    end

    residual = vcat(res_M, res_F, res_G, res_T)
    for (row, col, val) in (
        (first(rM), first(rM), M[1]),
        (first(rF), first(rF), F[1]),
        (first(rG), first(rG), G[1]),
        (last(rF),  last(rF),  F[end]),
        (last(rG),  last(rG),  G[end] - 1.0),
        (first(rT), first(rT), T[1] - tw),
        (last(rT),  last(rT),  T[end] - 1.0),
    )
        residual[row] = val
        J[row, :] .= 0.0
        J[row, col] = 1.0
    end
    row = last(rM)
    residual[row] = dot(op.dx[end, :], M)
    J[row, :] .= 0.0
    J[row, 1:n] .= op.dx[end, :]
    residual, J
end

function _tw_derivative(op::BEKOperators)
    n = length(op.x)
    d = zeros(4n)
    d[3n + 1] = -1.0
    d
end

function _residual_ro_derivative(state, Ro::Float64, tw::Float64,
                                 cfg::LowMachConfig, op::BEKOperators)
    n = length(op.x)
    M = view(state, 1:n)
    F = view(state, n+1:2n)
    G = view(state, 2n+1:3n)
    T = view(state, 3n+1:4n)
    chi, _ = _eos(T, cfg)
    D = op.deta
    Fp, Gp, Tp = D * F, D * G, D * T

    Co = 2.0 - Ro - Ro^2
    dCo = -1.0 - 2.0 * Ro
    s, ds = Co / 2.0, dCo / 2.0
    omega, domega = s + Ro, ds + 1.0
    q = s .+ Ro .* G
    dq = ds .+ G

    dq2_over_ro = (2.0 .* q .* dq .* Ro .- q.^2) ./ (Ro^2)
    dom2_over_ro = (2.0 * omega * domega * Ro - omega^2) / (Ro^2)

    if cfg.mass_continuity
        dF = (chi .* F.^2 .+ M .* Fp) .- chi .* dq2_over_ro .+ dom2_over_ro
        dG = (2.0 .* chi .* F .* G .+ M .* Gp) .+ chi .* dCo .* F
    else
        dF = chi .* ((F.^2 .+ M .* Fp) .- dq2_over_ro) .+ dom2_over_ro
        dG = chi .* ((2.0 .* F .* G .+ M .* Gp) .+ dCo .* F)
    end
    dT = cfg.Pr .* M .* Tp
    out = vcat(zeros(n), dF, dG, dT)
    rM, rF, rG, rT = 1:n, n+1:2n, 2n+1:3n, 3n+1:4n
    for row in (first(rM), last(rM), first(rF), last(rF),
                first(rG), last(rG), first(rT), last(rT))
        out[row] = 0.0
    end
    out
end

function _valid_temperature(state, n::Int, cfg::LowMachConfig)
    cfg.eos === :ideal_gas || return true
    T = view(state, 3n+1:4n)
    all(t -> isfinite(t) && t > 0.02, T)
end

function _newton(system, initial, n::Int, cfg::LowMachConfig;
                 tolerance=1e-9, max_iterations=40)
    state = Float64.(initial)
    for iteration in 1:max_iterations
        residual, jacobian = system(state)
        norm0 = norm(residual, Inf)
        norm0 < tolerance && return state, norm0, iteration
        scales = 1.0 ./ max.([norm(view(jacobian, row, :))
                              for row in axes(jacobian, 1)], 1e-14)
        scaled_norm = norm(scales .* residual, Inf)
        step = -((scales .* jacobian) \ (scales .* residual))
        rel_step = norm(step, Inf) / (1.0 + norm(state, Inf))
        if rel_step <= 1e-13 && (norm0 <= max(5tolerance, 1e-8) || scaled_norm <= 1e-13)
            return state, norm0, iteration
        end
        damping = 1.0
        accepted = false
        while damping >= 2.0^-22
            trial = state .+ damping .* step
            if _valid_temperature(trial, n, cfg)
                trial_norm = norm(first(system(trial)), Inf)
                if isfinite(trial_norm) && trial_norm < norm0
                    state = trial
                    accepted = true
                    break
                end
            end
            damping *= 0.5
        end
        if !accepted
            if norm0 <= 5tolerance || (rel_step <= 1e-11 && scaled_norm <= 1e-12)
                return state, norm0, iteration
            end
            error("LowMach Newton line search failed ($(cfg.label)) at residual=$norm0 (scaled=$scaled_norm, rel_step=$rel_step)")
        end
    end
    r_final = norm(first(system(state)), Inf)
    r_final <= 5tolerance && return state, r_final, max_iterations
    error("LowMach Newton did not converge ($(cfg.label)): residual=$r_final")
end

function solve_lowmach_isothermal(Ro::Real=-1.0;
                                  config::LowMachConfig=lowmach_constprop_config(),
                                  degree=120, a=2.0, b=0.6, c=0.5,
                                  tolerance=1e-10)
    iso = BEKIsothermal.solve_isothermal(Ro; degree=degree, a=a, b=b, c=c, tolerance=tolerance)
    n = degree + 1
    fields0 = vcat(iso.fields, ones(1, n))
    state, res, it = _newton(
        u -> _residual_jacobian(u, Float64(Ro), 1.0, config, iso.operators),
        pack(fields0), n, config; tolerance=tolerance)
    out = unpack(state, n)
    LowMachSolution(Float64(Ro), 2.0 - Float64(Ro) - Float64(Ro)^2,
        config, iso.operators, out, 1.0, out[1, end], res, it)
end

function solve_lowmach_fixed_tw(tw::Real, seed::LowMachSolution; tolerance=1e-9)
    val = Float64(tw)
    op = seed.operators
    n = length(op.x)
    state, res, it = _newton(
        u -> _residual_jacobian(u, seed.Ro, val, seed.config, op),
        pack(seed.fields), n, seed.config; tolerance=tolerance)
    out = unpack(state, n)
    LowMachSolution(seed.Ro, seed.Co, seed.config, op, out, val, out[1, end], res, it)
end

function solve_lowmach_fixed_m(minf::Real, seed::LowMachSolution; tolerance=1e-9)
    op = seed.operators
    n = length(op.x)
    target = Float64(minf)
    initial = vcat(pack(seed.fields), seed.Tw)
    rtw = _tw_derivative(op)
    function system(u)
        fields = view(u, 1:4n)
        tw = u[end]
        r, J = _residual_jacobian(fields, seed.Ro, tw, seed.config, op)
        out = vcat(r, fields[n] - target)
        JJ = zeros(4n + 1, 4n + 1)
        JJ[1:4n, 1:4n] .= J
        JJ[1:4n, end] .= rtw
        JJ[end, n] = 1.0
        out, JJ
    end
    # Extend temperature validity check to 4n+1 vector (T is still at 3n+1:4n)
    state, res, it = _newton(system, initial, n, seed.config; tolerance=tolerance)
    out = unpack(view(state, 1:4n), n)
    LowMachSolution(seed.Ro, seed.Co, seed.config, op, out, state[end], target, res, it)
end

function solve_lowmach_pseudoarclength(previous::LowMachSolution,
                                       current::LowMachSolution;
                                       step=0.02, tolerance=1e-9)
    previous.Ro == current.Ro || error("Ro mismatch in pseudoarclength")
    op = current.operators
    n = length(op.x)
    q0 = vcat(pack(previous.fields), previous.Tw)
    q1 = vcat(pack(current.fields), current.Tw)
    tangent = normalize(q1 .- q0)
    prediction = q1 .+ Float64(step) .* tangent
    rtw = _tw_derivative(op)
    function system(u)
        fields = view(u, 1:4n)
        tw = u[end]
        r, J = _residual_jacobian(fields, current.Ro, tw, current.config, op)
        out = vcat(r, dot(tangent, u .- prediction))
        JJ = zeros(4n + 1, 4n + 1)
        JJ[1:4n, 1:4n] .= J
        JJ[1:4n, end] .= rtw
        JJ[end, :] .= tangent
        out, JJ
    end
    state, res, it = _newton(system, prediction, n, current.config; tolerance=tolerance)
    out = unpack(view(state, 1:4n), n)
    LowMachSolution(current.Ro, current.Co, current.config, op, out,
        state[end], out[1, end], res, it)
end

function lowmach_fixed_tw_condition(sol::LowMachSolution)
    _, J = _residual_jacobian(pack(sol.fields), sol.Ro, sol.Tw, sol.config, sol.operators)
    rownorm = max.([norm(view(J, row, :)) for row in axes(J, 1)], 1e-14)
    sv = svdvals(J ./ rownorm)
    (sigma_min=sv[end], sigma_second=sv[end-1], sigma_max=sv[1],
     ratio=sv[end] / sv[1], second_ratio=sv[end-1] / sv[1])
end

function write_lowmach_solution(path::AbstractString, sol::LowMachSolution)
    mkpath(dirname(path))
    H = lowmach_primitive_h(sol)
    data = hcat(sol.operators.eta, sol.fields[1, :], H,
                sol.fields[2, :], sol.fields[3, :], sol.fields[4, :])
    open(path, "w") do io
        println(io, "eta,M,H,F,G,T")
        writedlm(io, data, ',')
    end
    path
end

end
