module BEKUnifiedPhysics

using LinearAlgebra
using DelimitedFiles
using ..BEKIsothermal

export UnifiedModel, UnifiedSolution,
       unified_traditional_model, unified_consistent_model,
       unified_lowmach_model, unified_sutherland_model,
       bek_rotation_rates, bek_neutralization_tw,
       solve_unified_isothermal, solve_unified_fixed_tw,
       solve_unified_fixed_w, solve_unified_pseudoarclength,
       outer_entrance_state, critical_rot_boussinesq,
       similarity_temporal_spectrum

const DEFAULT_PR = 0.72

"""
Physical velocity-flux similarity formulation valid uniformly across ALL `Ro in [-1, 1]`
(including exact `Ro = 0` Ekman co-rotation):
    u_r* = r * Omega* * U(eta),
    u_phi* = r * Omega* * V(eta),
    rho* u_z* = rho_inf* * ell * Omega* * W(eta)   (or u_z* = ell * Omega* * W for div(u)=0),
    T* = T_inf* * T(eta).

Note: Axial suction toward the disk corresponds to `W_inf = W(infinity) < 0` for EVERY `Ro`!
For `Ro != 0`, `(W, U, V, T) = (-Ro*M, -Ro*F, s(Ro) + Ro*G, T)`.
"""
struct UnifiedModel
    closure::Symbol       # :traditional, :consistent, :lowmach
    transport::Symbol     # :powerlaw or :sutherland (used when closure == :lowmach)
    sigma::Float64
    S_mu::Float64
    S_k::Float64
    gamma::Float64
    Pr::Float64
    label::String
end

unified_traditional_model(; gamma=1.0, Pr=DEFAULT_PR) =
    UnifiedModel(:traditional, :powerlaw, 0.0, 0.0, 0.0, Float64(gamma), Float64(Pr), "traditional_boussinesq")

unified_consistent_model(; gamma=1.0, Pr=DEFAULT_PR) =
    UnifiedModel(:consistent, :powerlaw, 0.0, 0.0, 0.0, Float64(gamma), Float64(Pr), "consistent_boussinesq")

unified_lowmach_model(; sigma=0.0, Pr=DEFAULT_PR, label=sigma == 0.0 ? "lowmach_constprop" : "lowmach_sigma_$(sigma)") =
    UnifiedModel(:lowmach, :powerlaw, Float64(sigma), 0.0, 0.0, 1.0, Float64(Pr), label)

unified_sutherland_model(; S_mu=110.4/300.0, S_k=194.0/300.0, Pr=DEFAULT_PR) =
    UnifiedModel(:lowmach, :sutherland, 0.0, Float64(S_mu), Float64(S_k), 1.0, Float64(Pr), "lowmach_sutherland_air")

struct UnifiedSolution
    Ro::Float64
    s::Float64
    omega::Float64
    model::UnifiedModel
    operators::BEKOperators
    fields::Matrix{Float64} # rows: W, U, V, T
    Tw::Float64
    Winf::Float64           # W(infinity) < 0 means downward suction toward disk
    residual::Float64
    iterations::Int
end

pack(fields) = vec(permutedims(fields))
unpack(state, n) = permutedims(reshape(state, n, 4))

@inline function bek_rotation_rates(Ro::Real)
    r = Float64(Ro)
    Co = 2.0 - r - r^2
    s = Co / 2.0
    omega = s + r
    return (Ro=r, Co=Co, s=s, omega=omega)
end

function bek_neutralization_tw(Ro::Real, model::UnifiedModel)
    rates = bek_rotation_rates(Ro)
    s, omega = rates.s, rates.omega
    if model.closure === :lowmach
        abs(omega) <= 1e-15 && return Inf
        return (s / omega)^2
    else
        abs(s) <= 1e-15 && return -Inf
        return 1.0 + (1.0 - (omega / s)^2) / model.gamma
    end
end

@inline function _sutherland(T::AbstractVector{Float64}, S::Float64)
    any(t -> t <= 0.0, T) && error("non-positive T in Sutherland law")
    f = (T .^ 1.5) .* ((1.0 + S) ./ (T .+ S))
    gp = (1.5 ./ T) .- (1.0 ./ (T .+ S))
    gpp = (-1.5 ./ (T .^ 2)) .+ (1.0 ./ ((T .+ S) .^ 2))
    return f, f .* gp, f .* (gp .^ 2 .+ gpp)
end

@inline function _transport_pair(T::AbstractVector{Float64}, model::UnifiedModel)
    n = length(T)
    if model.closure !== :lowmach || (model.transport === :powerlaw && model.sigma == 0.0)
        o, z = ones(n), zeros(n)
        return (o, z, z), (o, z, z)
    elseif model.transport === :powerlaw
        sig = model.sigma
        if sig == 1.0
            t, o, z = collect(T), ones(n), zeros(n)
            return (t, o, z), (t, o, z)
        else
            any(t -> t <= 0.0, T) && error("non-positive T in power-law transport")
            mu = T .^ sig
            return (mu, sig .* (T .^ (sig - 1.0)), (sig * (sig - 1.0)) .* (T .^ (sig - 2.0))),
                   (mu, sig .* (T .^ (sig - 1.0)), (sig * (sig - 1.0)) .* (T .^ (sig - 2.0)))
        end
    elseif model.transport === :sutherland
        return _sutherland(T, model.S_mu), _sutherland(T, model.S_k)
    else
        error("unsupported transport=$(model.transport)")
    end
end

function _residual_jacobian(state, Ro::Float64, tw::Float64,
                            model::UnifiedModel, op::BEKOperators)
    n = length(op.x)
    W = view(state, 1:n)
    U = view(state, n+1:2n)
    V = view(state, 2n+1:3n)
    T = view(state, 3n+1:4n)

    D, D2 = op.deta, op.deta2
    Up, Upp = D * U, D2 * U
    Vp, Vpp = D * V, D2 * V
    Tp, Tpp = D * T, D2 * T

    rates = bek_rotation_rates(Ro)
    s, omega = rates.s, rates.omega
    Pr = model.Pr
    I_n = Matrix{Float64}(I, n, n)
    J = zeros(4n, 4n)
    rW, rU, rV, rT = 1:n, n+1:2n, 2n+1:3n, 3n+1:4n

    if model.closure === :traditional
        gam = model.gamma
        res_W = D * W .+ 2.0 .* U
        res_U = Upp .- (U .^ 2 .+ W .* Up) .+ (V .^ 2 .- omega^2) .- (gam * s^2) .* (T .- 1.0)
        res_V = Vpp .- (2.0 .* U .* V .+ W .* Vp)
        res_T = Tpp .- Pr .* W .* Tp

        J[rW, rW] .= D
        J[rW, rU] .= 2.0 .* I_n

        J[rU, rW] .= Diagonal(-Up)
        J[rU, rU] .= D2 - Diagonal(W) * D - Diagonal(2.0 .* U)
        J[rU, rV] .= Diagonal(2.0 .* V)
        J[rU, rT] .= Diagonal(fill(-gam * s^2, n))

        J[rV, rW] .= Diagonal(-Vp)
        J[rV, rU] .= Diagonal(-2.0 .* V)
        J[rV, rV] .= D2 - Diagonal(W) * D - Diagonal(2.0 .* U)

        J[rT, rW] .= Diagonal(-Pr .* Tp)
        J[rT, rT] .= D2 - Diagonal(Pr .* W) * D
    elseif model.closure === :consistent
        gam = model.gamma
        chi = 1.0 .- gam .* (T .- 1.0)
        Ar_phys = -(U .^ 2 .+ W .* Up) .+ V .^ 2
        Ath_phys = -(2.0 .* U .* V .+ W .* Vp)

        res_W = D * W .+ 2.0 .* U
        res_U = Upp .+ chi .* Ar_phys .- omega^2
        res_V = Vpp .+ chi .* Ath_phys
        res_T = Tpp .- Pr .* W .* Tp

        J[rW, rW] .= D
        J[rW, rU] .= 2.0 .* I_n

        J[rU, rW] .= Diagonal(-chi .* Up)
        J[rU, rU] .= D2 - Diagonal(chi .* W) * D - Diagonal(2.0 .* chi .* U)
        J[rU, rV] .= Diagonal(2.0 .* chi .* V)
        J[rU, rT] .= Diagonal(-gam .* Ar_phys)

        J[rV, rW] .= Diagonal(-chi .* Vp)
        J[rV, rU] .= Diagonal(-2.0 .* chi .* V)
        J[rV, rV] .= D2 - Diagonal(chi .* W) * D - Diagonal(2.0 .* chi .* U)
        J[rV, rT] .= Diagonal(-gam .* Ath_phys)

        J[rT, rW] .= Diagonal(-Pr .* Tp)
        J[rT, rT] .= D2 - Diagonal(Pr .* W) * D
    elseif model.closure === :lowmach
        any(t -> t <= 0.0, T) && error("non-positive T in lowmach closure")
        chi = 1.0 ./ T
        chi_T = -1.0 ./ (T .^ 2)
        (mu, mu_T, mu_TT), (kap, kap_T, kap_TT) = _transport_pair(T, model)

        res_W = D * W .+ 2.0 .* chi .* U
        res_U = mu .* Upp .+ mu_T .* Tp .* Up .- (chi .* U .^ 2 .+ W .* Up) .+ chi .* V .^ 2 .- omega^2
        res_V = mu .* Vpp .+ mu_T .* Tp .* Vp .- (2.0 .* chi .* U .* V .+ W .* Vp)
        res_T = kap .* Tpp .+ kap_T .* (Tp .^ 2) .- Pr .* W .* Tp

        J[rW, rW] .= D
        J[rW, rU] .= Diagonal(2.0 .* chi)
        J[rW, rT] .= Diagonal(2.0 .* chi_T .* U)

        J[rU, rW] .= Diagonal(-Up)
        J[rU, rU] .= Diagonal(mu) * D2 + Diagonal(mu_T .* Tp .- W) * D - Diagonal(2.0 .* chi .* U)
        J[rU, rV] .= Diagonal(2.0 .* chi .* V)
        J[rU, rT] .= Diagonal(mu_T .* Upp .+ mu_TT .* Tp .* Up .+ chi_T .* (V .^ 2 .- U .^ 2)) +
                     Diagonal(mu_T .* Up) * D

        J[rV, rW] .= Diagonal(-Vp)
        J[rV, rU] .= Diagonal(-2.0 .* chi .* V)
        J[rV, rV] .= Diagonal(mu) * D2 + Diagonal(mu_T .* Tp .- W) * D - Diagonal(2.0 .* chi .* U)
        J[rV, rT] .= Diagonal(mu_T .* Vpp .+ mu_TT .* Tp .* Vp .- 2.0 .* chi_T .* U .* V) +
                     Diagonal(mu_T .* Vp) * D

        J[rT, rW] .= Diagonal(-Pr .* Tp)
        J[rT, rT] .= Diagonal(kap) * D2 + Diagonal(2.0 .* kap_T .* Tp .- Pr .* W) * D +
                     Diagonal(kap_T .* Tpp .+ kap_TT .* (Tp .^ 2))
    else
        error("unsupported closure=$(model.closure)")
    end

    residual = vcat(res_W, res_U, res_V, res_T)
    for (row, col, val) in (
        (first(rW), first(rW), W[1]),
        (first(rU), first(rU), U[1]),
        (first(rV), first(rV), V[1] - s),
        (last(rU),  last(rU),  U[end]),
        (last(rV),  last(rV),  V[end] - omega),
        (first(rT), first(rT), T[1] - tw),
        (last(rT),  last(rT),  T[end] - 1.0),
    )
        residual[row] = val
        J[row, :] .= 0.0
        J[row, col] = 1.0
    end
    row = last(rW)
    residual[row] = dot(op.dx[end, :], W)
    J[row, :] .= 0.0
    J[row, 1:n] .= op.dx[end, :]
    return residual, J
end

function _valid_temp(state, n::Int, model::UnifiedModel)
    model.closure === :lowmach || return true
    T = view(state, 3n+1:4n)
    all(t -> isfinite(t) && t > 0.01, T)
end

function _newton(system, initial, n::Int, model::UnifiedModel;
                 tolerance=1e-9, max_iterations=45)
    state = Float64.(initial)
    for it in 1:max_iterations
        r, J = system(state)
        nr = norm(r, Inf)
        nr < tolerance && return state, nr, it
        scales = 1.0 ./ max.([norm(view(J, row, :)) for row in axes(J, 1)], 1e-14)
        sn = norm(scales .* r, Inf)
        step = -((scales .* J) \ (scales .* r))
        rel = norm(step, Inf) / (1.0 + norm(state, Inf))
        if rel <= 1e-13 && (nr <= max(5tolerance, 1e-8) || sn <= 1e-13)
            return state, nr, it
        end
        damping = 1.0
        accepted = false
        while damping >= 2.0^-22
            trial = state .+ damping .* step
            if _valid_temp(trial, n, model)
                tn = norm(first(system(trial)), Inf)
                if isfinite(tn) && tn < nr
                    state = trial
                    accepted = true
                    break
                end
            end
            damping *= 0.5
        end
        if !accepted
            if nr <= 5tolerance || (rel <= 1e-11 && sn <= 1e-12)
                return state, nr, it
            end
            error("Unified Newton line search failed ($(model.label)) at nr=$nr (sn=$sn, rel=$rel)")
        end
    end
    rf = norm(first(system(state)), Inf)
    rf <= 5tolerance && return state, rf, max_iterations
    error("Unified Newton did not converge ($(model.label)): nr=$rf")
end

function solve_unified_isothermal(Ro::Real; model::UnifiedModel=unified_lowmach_model(),
                                  degree=160, a=2.0, b=0.6, c=0.5, tolerance=1e-10)
    r = Float64(Ro)
    rates = bek_rotation_rates(r)
    n = degree + 1
    if abs(r) <= 1e-12
        op = BEKIsothermal._operators(degree, Float64(a), Float64(b), Float64(c))
        fields = zeros(4, n)
        fields[3, :] .= rates.s
        fields[4, :] .= 1.0
        return UnifiedSolution(r, rates.s, rates.omega, model, op, fields, 1.0, 0.0, 0.0, 0)
    else
        iso = BEKIsothermal.solve_isothermal(r; degree=degree, a=a, b=b, c=c, tolerance=tolerance)
        fields0 = zeros(4, n)
        fields0[1, :] .= -r .* iso.fields[1, :]
        fields0[2, :] .= -r .* iso.fields[2, :]
        fields0[3, :] .= rates.s .+ r .* iso.fields[3, :]
        fields0[4, :] .= 1.0
        state, res, it = _newton(
            u -> _residual_jacobian(u, r, 1.0, model, iso.operators),
            pack(fields0), n, model; tolerance=tolerance)
        out = unpack(state, n)
        return UnifiedSolution(r, rates.s, rates.omega, model, iso.operators,
            out, 1.0, out[1, end], res, it)
    end
end

function solve_unified_fixed_tw(tw::Real, seed::UnifiedSolution;
                                initial_fields=nothing, tolerance=1e-9)
    val = Float64(tw)
    op = seed.operators
    n = length(op.x)
    u0 = initial_fields === nothing ? pack(seed.fields) : pack(initial_fields)
    state, res, it = _newton(
        u -> _residual_jacobian(u, seed.Ro, val, seed.model, op),
        u0, n, seed.model; tolerance=tolerance)
    out = unpack(state, n)
    UnifiedSolution(seed.Ro, seed.s, seed.omega, seed.model, op,
        out, val, out[1, end], res, it)
end

function solve_unified_fixed_w(winf::Real, seed::UnifiedSolution; tolerance=1e-9)
    op = seed.operators
    n = length(op.x)
    target = Float64(winf)
    initial = vcat(pack(seed.fields), seed.Tw)
    rtw = zeros(4n); rtw[3n + 1] = -1.0
    function system(u)
        fields = view(u, 1:4n)
        tw = u[end]
        r, J = _residual_jacobian(fields, seed.Ro, tw, seed.model, op)
        out = vcat(r, fields[n] - target)
        JJ = zeros(4n + 1, 4n + 1)
        JJ[1:4n, 1:4n] .= J
        JJ[1:4n, end] .= rtw
        JJ[end, n] = 1.0
        out, JJ
    end
    state, res, it = _newton(system, initial, n, seed.model; tolerance=tolerance)
    out = unpack(view(state, 1:4n), n)
    UnifiedSolution(seed.Ro, seed.s, seed.omega, seed.model, op,
        out, state[end], target, res, it)
end

function solve_unified_pseudoarclength(prev::UnifiedSolution, curr::UnifiedSolution;
                                       step=0.02, tolerance=1e-9)
    prev.Ro == curr.Ro || error("Ro mismatch")
    op = curr.operators
    n = length(op.x)
    q0 = vcat(pack(prev.fields), prev.Tw)
    q1 = vcat(pack(curr.fields), curr.Tw)
    tang = normalize(q1 .- q0)
    pred = q1 .+ Float64(step) .* tang
    rtw = zeros(4n); rtw[3n + 1] = -1.0
    function system(u)
        fields = view(u, 1:4n)
        tw = u[end]
        r, J = _residual_jacobian(fields, curr.Ro, tw, curr.model, op)
        out = vcat(r, dot(tang, u .- pred))
        JJ = zeros(4n + 1, 4n + 1)
        JJ[1:4n, 1:4n] .= J
        JJ[1:4n, end] .= rtw
        JJ[end, :] .= tang
        out, JJ
    end
    state, res, it = _newton(system, pred, n, curr.model; tolerance=tolerance)
    out = unpack(view(state, 1:4n), n)
    UnifiedSolution(curr.Ro, curr.s, curr.omega, curr.model, op,
        out, state[end], out[1, end], res, it)
end

# ---------------------------------------------------------------------------
# Outer slow-manifold DAE phase-space integrator for arbitrary Pr in (0, inf)
# ---------------------------------------------------------------------------
function outer_entrance_state(Ro::Real, Pr::Real; model::Symbol=:lowmach, nsteps::Int=8000)
    r = Float64(Ro)
    pr = Float64(Pr)
    (-1.0 < r < 0.0) || error("outer slow-manifold suction-shutdown DAE requires -1 < Ro < 0 (got $r)")
    rates = bek_rotation_rates(r)
    s, omega = rates.s, rates.omega
    u = [0.0, -1.0] # [p(1), h(1)]
    dg = -1.0 / nsteps

    function rhs(g, state)
        p, h = state
        q = s + r * g
        if model === :lowmach
            return [-r * p / q - pr * r * h,
                    (-r * p / q + (1.0 - pr) * r * h) / q]
        elseif model === :consistent
            chi = omega^2 / (q^2)
            return [3.0 * r * p / q - pr * r * h,
                    (3.0 * r * p / q + r * (chi - pr) * h) / (chi * q)]
        elseif model === :solenoidal_idealgas
            chi = omega^2 / (q^2)
            return [-r * p / q - pr * r * h,
                    (-r * p / q + r * (chi - pr) * h) / (chi * q)]
        else
            error("unknown outer model=$model")
        end
    end

    h_max = -1.0
    for k in 1:nsteps
        g = 1.0 + (k - 1) * dg
        k1 = rhs(g, u)
        k2 = rhs(g + 0.5 * dg, u .+ 0.5 .* dg .* k1)
        k3 = rhs(g + 0.5 * dg, u .+ 0.5 .* dg .* k2)
        k4 = rhs(g + dg, u .+ dg .* k3)
        u .+= (dg / 6.0) .* (k1 .+ 2.0 .* k2 .+ 2.0 .* k3 .+ k4)
        h_max = max(h_max, u[2])
    end
    tw_tail = model === :consistent ? (2.0 - (omega / s)^2) : (s / omega)^2
    return (Ro=r, Pr=pr, p0=u[1], h0=u[2], h_max_along_trajectory=h_max, Tw_tail=tw_tail)
end

function critical_rot_boussinesq(Pr::Real; lo=-0.995, hi=-0.005, nsteps::Int=8000)
    flo = outer_entrance_state(lo, Pr; model=:consistent, nsteps=nsteps).h0
    fhi = outer_entrance_state(hi, Pr; model=:consistent, nsteps=nsteps).h0
    flo * fhi < 0.0 || error("Boussinesq h0 root not bracketed at Pr=$Pr: h0($lo)=$flo, h0($hi)=$fhi")
    a, b = Float64(lo), Float64(hi)
    fa = flo
    for _ in 1:54
        mid = 0.5 * (a + b)
        fm = outer_entrance_state(mid, Pr; model=:consistent, nsteps=nsteps).h0
        if fa * fm > 0.0
            a, fa = mid, fm
        else
            b = mid
        end
    end
    rmid = 0.5 * (a + b)
    st = outer_entrance_state(rmid, Pr; model=:consistent, nsteps=nsteps)
    return (Pr=Float64(Pr), Ro_t=rmid, Tw_t=st.Tw_tail, p0=st.p0, h0=st.h0)
end

# ---------------------------------------------------------------------------
# Similarity-subspace unsteady spectrum: J * q_hat = lambda * B * q_hat
# Re(lambda) < 0 is temporally stable inside the axisymmetric similarity subspace.
# ---------------------------------------------------------------------------
function similarity_temporal_spectrum(sol::UnifiedSolution; mass_model::Symbol=:lopez)
    op = sol.operators
    n = length(op.x)
    state = pack(sol.fields)
    _, J = _residual_jacobian(state, sol.Ro, sol.Tw, sol.model, op)

    T = view(sol.fields, 4, :)
    B = zeros(4n, 4n)
    rW, rU, rV, rT = 1:n, n+1:2n, 2n+1:3n, 3n+1:4n
    Pr = sol.model.Pr

    if sol.model.closure === :traditional
        B[rU, rU] .= Matrix{Float64}(I, n, n)
        B[rV, rV] .= Matrix{Float64}(I, n, n)
        B[rT, rT] .= Pr .* Matrix{Float64}(I, n, n)
    elseif sol.model.closure === :consistent
        if mass_model === :lopez
            B[rU, rU] .= Matrix{Float64}(I, n, n)
            B[rV, rV] .= Matrix{Float64}(I, n, n)
            B[rT, rT] .= Pr .* Matrix{Float64}(I, n, n)
        elseif mass_model === :blackburn
            chi = 1.0 .- sol.model.gamma .* (T .- 1.0)
            B[rU, rU] .= Diagonal(chi)
            B[rV, rV] .= Diagonal(chi)
            B[rT, rT] .= Pr .* Matrix{Float64}(I, n, n)
        else
            error("mass_model must be :lopez or :blackburn for consistent Boussinesq")
        end
    else
        error("similarity_temporal_spectrum currently scoped to incompressible/Boussinesq closures (:traditional, :consistent)")
    end

    for row in (first(rW), last(rW), first(rU), last(rU),
                first(rV), last(rV), first(rT), last(rT))
        B[row, :] .= 0.0
    end

    spec = eigen(J, B)
    keep = isfinite.(real.(spec.values)) .& isfinite.(imag.(spec.values)) .&
           (abs.(spec.values) .< 1e4)
    vals = ComplexF64.(spec.values[keep])
    vecs = ComplexF64.(spec.vectors[:, keep])
    order = sortperm(eachindex(vals); by=i -> (-real(vals[i]), abs(imag(vals[i]))))
    vals_sorted = vals[order]
    vecs_sorted = vecs[:, order]
    n_unstable = count(v -> real(v) > 1e-8, vals_sorted)
    return (values=vals_sorted, vectors=vecs_sorted,
            leading=vals_sorted[1], second=vals_sorted[min(2, length(vals_sorted))],
            unstable_count=n_unstable)
end

end
