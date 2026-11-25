module BEKHomotopy

using LinearAlgebra
using ..BEKIsothermal

export HomotopyWeights, HomotopySolution, HomotopyFold,
       CHANNEL_NAMES, weights_vector, affine_weights, perturb_weight,
       traditional_weights, lab_centrifugal_weights, consistent_weights,
       uniform_homotopy_weights, rotational_homotopy_weights,
       solve_homotopy_isothermal, solve_homotopy_fixed_tw, solve_homotopy_fixed_h,
       solve_homotopy_pseudoarclength,
       solve_homotopy_fold, solve_homotopy_fold_at_h, solve_homotopy_fold_at_h_s,
       homotopy_fold_sensitivities

const DEFAULT_PR = 0.72
const CHANNEL_NAMES = (
    :eta_cf,
    :eta_cor_r,
    :eta_curv_r,
    :eta_adv_r,
    :eta_cor_t,
    :eta_adv_t,
)

struct HomotopyWeights
    eta_cf::Float64
    eta_cor_r::Float64
    eta_curv_r::Float64
    eta_adv_r::Float64
    eta_cor_t::Float64
    eta_adv_t::Float64
end

traditional_weights() = HomotopyWeights(1.0, 0.0, 0.0, 0.0, 0.0, 0.0)
lab_centrifugal_weights() = HomotopyWeights(1.0, 1.0, 1.0, 0.0, 0.0, 0.0)
consistent_weights() = HomotopyWeights(1.0, 1.0, 1.0, 1.0, 1.0, 1.0)
uniform_homotopy_weights(s::Real) = HomotopyWeights(1.0, Float64(s), Float64(s), Float64(s), Float64(s), Float64(s))
rotational_homotopy_weights(s::Real) = HomotopyWeights(1.0, Float64(s), Float64(s), 0.0, 0.0, 0.0)

weights_vector(w::HomotopyWeights) = [w.eta_cf, w.eta_cor_r, w.eta_curv_r, w.eta_adv_r, w.eta_cor_t, w.eta_adv_t]

function affine_weights(w0::HomotopyWeights, w1::HomotopyWeights, s::Real)
    v0 = weights_vector(w0)
    v1 = weights_vector(w1)
    HomotopyWeights((v0 .+ Float64(s) .* (v1 .- v0))...)
end

function perturb_weight(w::HomotopyWeights, idx::Int, delta::Real)
    vals = weights_vector(w)
    vals[idx] += Float64(delta)
    HomotopyWeights(vals...)
end

struct HomotopySolution
    Ro::Float64
    Co::Float64
    gamma::Float64
    Pr::Float64
    weights::HomotopyWeights
    operators::BEKOperators
    fields::Matrix{Float64} # rows: H, F, G, T
    Tw::Float64
    Hinf::Float64
    residual::Float64
    iterations::Int
end

struct HomotopyFold
    solution::HomotopySolution
    nullvector::Vector{Float64}
    fold_residual::Float64
    iterations::Int
end

pack(fields) = vec(permutedims(fields))
unpack(state, n) = permutedims(reshape(state, n, 4))

function _residual_jacobian(state, Ro::Float64, tw::Float64, gamma::Float64,
                            Pr::Float64, w::HomotopyWeights, op::BEKOperators)
    abs(Ro) > 1e-12 || error("differential-rotation BEK form is non-uniform at Ro=0")
    n = length(op.x)
    H = view(state, 1:n)
    F = view(state, n+1:2n)
    G = view(state, 2n+1:3n)
    T = view(state, 3n+1:4n)
    D, D2 = op.deta, op.deta2
    Fp, Gp, Tp = D * F, D * G, D * T

    Co = 2.0 - Ro - Ro^2
    s = 0.5 * Co
    dchi = -gamma .* (T .- 1.0)

    # Isothermal acceleration blocks
    Ar_iso = Ro .* (F.^2 .+ H .* Fp .- (G.^2 .- 1.0)) .- Co .* (G .- 1.0)
    At_iso = Ro .* (2.0 .* F .* G .+ H .* Gp) .+ Co .* F

    # Six disk-frame acceleration channels
    Ar_cf   = fill(-s^2 / Ro, n)
    Ar_cor  = -Co .* G
    Ar_curv = -Ro .* (G .^ 2)
    Ar_adv  = Ro .* (F .^ 2 .+ H .* Fp)
    At_cor  = Co .* F
    At_adv  = Ro .* (2.0 .* F .* G .+ H .* Gp)

    Ar_mod = w.eta_cf .* Ar_cf .+ w.eta_cor_r .* Ar_cor .+
             w.eta_curv_r .* Ar_curv .+ w.eta_adv_r .* Ar_adv
    At_mod = w.eta_cor_t .* At_cor .+ w.eta_adv_t .* At_adv

    res = vcat(
        D * H .+ 2.0 .* F,
        D2 * F .+ Ar_iso .+ dchi .* Ar_mod,
        D2 * G .+ At_iso .+ dchi .* At_mod,
        D2 * T .+ (Pr * Ro) .* (H .* Tp),
    )

    J = zeros(4n, 4n)
    rH, rF, rG, rT = 1:n, n+1:2n, 2n+1:3n, 3n+1:4n
    I_n = Matrix{Float64}(I, n, n)

    c_adv_r  = 1.0 .+ w.eta_adv_r .* dchi
    c_cor_r  = 1.0 .+ w.eta_cor_r .* dchi
    c_curv_r = 1.0 .+ w.eta_curv_r .* dchi
    c_cor_t  = 1.0 .+ w.eta_cor_t .* dchi
    c_adv_t  = 1.0 .+ w.eta_adv_t .* dchi

    J[rH, rH] .= D
    J[rH, rF] .= 2.0 .* I_n

    J[rF, rH] .= Diagonal(c_adv_r .* Ro .* Fp)
    J[rF, rF] .= D2 + Diagonal(c_adv_r .* (2.0 * Ro) .* F) +
                 Diagonal(c_adv_r .* Ro .* H) * D
    J[rF, rG] .= Diagonal(-Co .* c_cor_r .- (2.0 * Ro) .* c_curv_r .* G)
    J[rF, rT] .= Diagonal(-gamma .* Ar_mod)

    J[rG, rH] .= Diagonal(c_adv_t .* Ro .* Gp)
    J[rG, rF] .= Diagonal(Co .* c_cor_t .+ (2.0 * Ro) .* c_adv_t .* G)
    J[rG, rG] .= D2 + Diagonal(c_adv_t .* (2.0 * Ro) .* F) +
                 Diagonal(c_adv_t .* Ro .* H) * D
    J[rG, rT] .= Diagonal(-gamma .* At_mod)

    J[rT, rH] .= Diagonal((Pr * Ro) .* Tp)
    J[rT, rT] .= D2 + Diagonal((Pr * Ro) .* H) * D

    for (row, col, val) in (
        (first(rH), first(rH), H[1]),
        (first(rF), first(rF), F[1]),
        (first(rG), first(rG), G[1]),
        (last(rF),  last(rF),  F[end]),
        (last(rG),  last(rG),  G[end] - 1.0),
        (first(rT), first(rT), T[1] - tw),
        (last(rT),  last(rT),  T[end] - 1.0),
    )
        res[row] = val
        J[row, :] .= 0.0
        J[row, col] = 1.0
    end
    row = last(rH)
    res[row] = dot(op.dx[end, :], H)
    J[row, :] .= 0.0
    J[row, 1:n] .= op.dx[end, :]
    res, J
end

"""Exact matrix `d_u(J(u) * v)` at fixed `(Ro, tw, w)`."""
function _jacobian_directional_derivative(state, Ro::Float64, tw::Float64,
                                          gamma::Float64, Pr::Float64,
                                          w::HomotopyWeights, op::BEKOperators, v)
    n = length(op.x)
    H = view(state, 1:n); F = view(state, n+1:2n); G = view(state, 2n+1:3n); T = view(state, 3n+1:4n)
    vH = view(v, 1:n);    vF = view(v, n+1:2n);    vG = view(v, 2n+1:3n);    vT = view(v, 3n+1:4n)
    D = op.deta
    Fp, Gp, Tp = D * F, D * G, D * T
    vFp = D * vF
    vGp = D * vG
    vTp = D * vT

    Co = 2.0 - Ro - Ro^2
    dchi = -gamma .* (T .- 1.0)
    c_adv_r  = 1.0 .+ w.eta_adv_r .* dchi
    c_curv_r = 1.0 .+ w.eta_curv_r .* dchi
    c_adv_t  = 1.0 .+ w.eta_adv_t .* dchi

    K = zeros(4n, 4n)
    rH, rF, rG, rT = 1:n, n+1:2n, 2n+1:3n, 3n+1:4n

    # rF derivatives of (J * v)[rF]
    K[rF, rH] .= Diagonal(c_adv_r .* Ro .* vFp .- (gamma * w.eta_adv_r * Ro) .* Fp .* vT)
    K[rF, rF] .= Diagonal(c_adv_r .* (2.0 * Ro) .* vF .- (gamma * w.eta_adv_r * 2.0 * Ro) .* F .* vT) +
                 Diagonal(c_adv_r .* Ro .* vH .- (gamma * w.eta_adv_r * Ro) .* H .* vT) * D
    K[rF, rG] .= Diagonal(-(2.0 * Ro) .* c_curv_r .* vG .+
                          gamma .* (w.eta_cor_r * Co .+ (2.0 * Ro * w.eta_curv_r) .* G) .* vT)
    dAr_mod_v = w.eta_cor_r .* (-Co .* vG) .+
                w.eta_curv_r .* (-(2.0 * Ro) .* G .* vG) .+
                w.eta_adv_r .* (Ro .* (2.0 .* F .* vF .+ vH .* Fp .+ H .* vFp))
    K[rF, rT] .= Diagonal(-gamma .* dAr_mod_v)

    # rG derivatives of (J * v)[rG]
    K[rG, rH] .= Diagonal(c_adv_t .* Ro .* vGp .- (gamma * w.eta_adv_t * Ro) .* Gp .* vT)
    K[rG, rF] .= Diagonal((2.0 * Ro) .* c_adv_t .* vG .-
                          gamma .* (w.eta_cor_t * Co .+ (2.0 * Ro * w.eta_adv_t) .* G) .* vT)
    K[rG, rG] .= Diagonal((2.0 * Ro) .* c_adv_t .* vF .- (gamma * w.eta_adv_t * 2.0 * Ro) .* F .* vT) +
                 Diagonal(c_adv_t .* Ro .* vH .- (gamma * w.eta_adv_t * Ro) .* H .* vT) * D
    dAt_mod_v = w.eta_cor_t .* (Co .* vF) .+
                w.eta_adv_t .* (Ro .* (2.0 .* vF .* G .+ 2.0 .* F .* vG .+ vH .* Gp .+ H .* vGp))
    K[rG, rT] .= Diagonal(-gamma .* dAt_mod_v)

    # rT derivatives of (J * v)[rT]
    K[rT, rH] .= Diagonal((Pr * Ro) .* vTp)
    K[rT, rT] .= Diagonal((Pr * Ro) .* vH) * D

    for row in (first(rH), last(rH), first(rF), last(rF),
                first(rG), last(rG), first(rT), last(rT))
        K[row, :] .= 0.0
    end
    K
end

function _tw_derivative(op::BEKOperators)
    n = length(op.x)
    d = zeros(4n)
    d[3n + 1] = -1.0
    d
end

function _residual_ro_derivative(state, Ro::Float64, tw::Float64, gamma::Float64,
                                 Pr::Float64, w::HomotopyWeights, op::BEKOperators)
    n = length(op.x)
    H = view(state, 1:n); F = view(state, n+1:2n); G = view(state, 2n+1:3n); T = view(state, 3n+1:4n)
    D = op.deta
    Fp, Gp, Tp = D * F, D * G, D * T

    Co = 2.0 - Ro - Ro^2
    dCo = -1.0 - 2.0 * Ro
    s = 0.5 * Co
    ds = 0.5 * dCo
    dchi = -gamma .* (T .- 1.0)

    dAr_iso = (F.^2 .+ H .* Fp .- (G.^2 .- 1.0)) .- dCo .* (G .- 1.0)
    dAt_iso = (2.0 .* F .* G .+ H .* Gp) .+ dCo .* F

    dAr_cf = -((2.0 * s * ds * Ro - s^2) / (Ro^2))
    dAr_mod = fill(w.eta_cf * dAr_cf, n) .+
              w.eta_cor_r .* (-dCo .* G) .+
              w.eta_curv_r .* (-(G .^ 2)) .+
              w.eta_adv_r .* (F .^ 2 .+ H .* Fp)
    dAt_mod = w.eta_cor_t .* (dCo .* F) .+
              w.eta_adv_t .* (2.0 .* F .* G .+ H .* Gp)

    out = vcat(
        zeros(n),
        dAr_iso .+ dchi .* dAr_mod,
        dAt_iso .+ dchi .* dAt_mod,
        Pr .* H .* Tp,
    )
    rH, rF, rG, rT = 1:n, n+1:2n, 2n+1:3n, 3n+1:4n
    for row in (first(rH), last(rH), first(rF), last(rF),
                first(rG), last(rG), first(rT), last(rT))
        out[row] = 0.0
    end
    out
end

function _jacobian_ro_derivative_times_v(state, Ro::Float64, tw::Float64, gamma::Float64,
                                         Pr::Float64, w::HomotopyWeights, op::BEKOperators, v)
    n = length(op.x)
    H = view(state, 1:n); F = view(state, n+1:2n); G = view(state, 2n+1:3n); T = view(state, 3n+1:4n)
    vH = view(v, 1:n);    vF = view(v, n+1:2n);    vG = view(v, 2n+1:3n);    vT = view(v, 3n+1:4n)
    D = op.deta
    Fp, Gp, Tp = D * F, D * G, D * T
    vFp, vGp, vTp = D * vF, D * vG, D * vT

    Co = 2.0 - Ro - Ro^2
    dCo = -1.0 - 2.0 * Ro
    s = 0.5 * Co
    ds = 0.5 * dCo
    dchi = -gamma .* (T .- 1.0)
    c_adv_r  = 1.0 .+ w.eta_adv_r .* dchi
    c_cor_r  = 1.0 .+ w.eta_cor_r .* dchi
    c_curv_r = 1.0 .+ w.eta_curv_r .* dchi
    c_cor_t  = 1.0 .+ w.eta_cor_t .* dchi
    c_adv_t  = 1.0 .+ w.eta_adv_t .* dchi

    dAr_cf = -((2.0 * s * ds * Ro - s^2) / (Ro^2))
    dAr_mod = fill(w.eta_cf * dAr_cf, n) .+
              w.eta_cor_r .* (-dCo .* G) .+
              w.eta_curv_r .* (-(G .^ 2)) .+
              w.eta_adv_r .* (F .^ 2 .+ H .* Fp)
    dAt_mod = w.eta_cor_t .* (dCo .* F) .+
              w.eta_adv_t .* (2.0 .* F .* G .+ H .* Gp)

    outF = c_adv_r .* (Fp .* vH .+ 2.0 .* F .* vF .+ H .* vFp) .+
           (-dCo .* c_cor_r .- 2.0 .* c_curv_r .* G) .* vG .-
           gamma .* dAr_mod .* vT
    outG = c_adv_t .* (Gp .* vH .+ 2.0 .* G .* vF .+ 2.0 .* F .* vG .+ H .* vGp) .+
           (dCo .* c_cor_t .* vF) .-
           gamma .* dAt_mod .* vT
    outT = Pr .* (Tp .* vH .+ H .* vTp)

    out = vcat(zeros(n), outF, outG, outT)
    rH, rF, rG, rT = 1:n, n+1:2n, 2n+1:3n, 3n+1:4n
    for row in (first(rH), last(rH), first(rF), last(rF),
                first(rG), last(rG), first(rT), last(rT))
        out[row] = 0.0
    end
    out
end

"""Return the `4n x 6` matrix whose columns are `dR / deta_j` (`j = 1..6`)."""
function _residual_eta_derivatives(state, Ro::Float64, gamma::Float64, op::BEKOperators)
    n = length(op.x)
    H = view(state, 1:n); F = view(state, n+1:2n); G = view(state, 2n+1:3n); T = view(state, 3n+1:4n)
    D = op.deta
    Fp, Gp = D * F, D * G
    Co = 2.0 - Ro - Ro^2
    s = 0.5 * Co
    dchi = -gamma .* (T .- 1.0)

    M = zeros(4n, 6)
    rF, rG = n+1:2n, 2n+1:3n
    M[rF, 1] .= dchi .* (-s^2 / Ro)
    M[rF, 2] .= dchi .* (-Co .* G)
    M[rF, 3] .= dchi .* (-Ro .* (G .^ 2))
    M[rF, 4] .= dchi .* (Ro .* (F .^ 2 .+ H .* Fp))
    M[rG, 5] .= dchi .* (Co .* F)
    M[rG, 6] .= dchi .* (Ro .* (2.0 .* F .* G .+ H .* Gp))

    for row in (first(rF), last(rF), first(rG), last(rG))
        M[row, :] .= 0.0
    end
    M
end

"""Return the `4n x 6` matrix whose columns are `(dJ / deta_j) * v` (`j = 1..6`)."""
function _jacobian_eta_derivatives_times_v(state, Ro::Float64, gamma::Float64,
                                           op::BEKOperators, v)
    n = length(op.x)
    H = view(state, 1:n); F = view(state, n+1:2n); G = view(state, 2n+1:3n); T = view(state, 3n+1:4n)
    vH = view(v, 1:n);    vF = view(v, n+1:2n);    vG = view(v, 2n+1:3n);    vT = view(v, 3n+1:4n)
    D = op.deta
    Fp, Gp = D * F, D * G
    vFp, vGp = D * vF, D * vG
    Co = 2.0 - Ro - Ro^2
    s = 0.5 * Co
    dchi = -gamma .* (T .- 1.0)
    dvchi = -gamma .* vT

    Nmat = zeros(4n, 6)
    rF, rG = n+1:2n, 2n+1:3n
    Nmat[rF, 1] .= dvchi .* (-s^2 / Ro)
    Nmat[rF, 2] .= dvchi .* (-Co .* G) .+ dchi .* (-Co .* vG)
    Nmat[rF, 3] .= dvchi .* (-Ro .* (G .^ 2)) .+ dchi .* (-(2.0 * Ro) .* G .* vG)
    Nmat[rF, 4] .= dvchi .* (Ro .* (F .^ 2 .+ H .* Fp)) .+
                   dchi .* (Ro .* (2.0 .* F .* vF .+ vH .* Fp .+ H .* vFp))
    Nmat[rG, 5] .= dvchi .* (Co .* F) .+ dchi .* (Co .* vF)
    Nmat[rG, 6] .= dvchi .* (Ro .* (2.0 .* F .* G .+ H .* Gp)) .+
                   dchi .* (Ro .* (2.0 .* vF .* G .+ 2.0 .* F .* vG .+ vH .* Gp .+ H .* vGp))

    for row in (first(rF), last(rF), first(rG), last(rG))
        Nmat[row, :] .= 0.0
    end
    Nmat
end

function _newton(system, initial; tolerance=1e-10, max_iterations=40)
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
            trial_norm = norm(first(system(trial)), Inf)
            if isfinite(trial_norm) && trial_norm < norm0
                state = trial
                accepted = true
                break
            end
            damping *= 0.5
        end
        if !accepted
            if norm0 <= 5tolerance || (rel_step <= 1e-11 && scaled_norm <= 1e-12)
                return state, norm0, iteration
            end
            error("Homotopy Newton line search failed at residual=$norm0")
        end
    end
    r_final = norm(first(system(state)), Inf)
    r_final <= 5tolerance && return state, r_final, max_iterations
    error("Homotopy Newton did not converge: residual=$r_final")
end

function solve_homotopy_isothermal(Ro::Real=-1.0;
                                   weights::HomotopyWeights=consistent_weights(),
                                   gamma=1.0, Pr=DEFAULT_PR,
                                   degree=120, a=2.0, b=0.6, c=0.5,
                                   tolerance=1e-10)
    iso = BEKIsothermal.solve_isothermal(Ro; degree=degree, a=a, b=b, c=c, tolerance=tolerance)
    n = degree + 1
    fields0 = vcat(iso.fields, ones(1, n))
    rval = Float64(Ro); gval = Float64(gamma); pval = Float64(Pr)
    state, res, it = _newton(
        u -> _residual_jacobian(u, rval, 1.0, gval, pval, weights, iso.operators),
        pack(fields0); tolerance=tolerance)
    out = unpack(state, n)
    HomotopySolution(rval, 2.0 - rval - rval^2, gval, pval, weights,
        iso.operators, out, 1.0, out[1, end], res, it)
end

function solve_homotopy_fixed_tw(tw::Real, seed::HomotopySolution;
                                 weights::HomotopyWeights=seed.weights,
                                 tolerance=1e-10)
    tval = Float64(tw)
    n = length(seed.operators.x)
    state, res, it = _newton(
        u -> _residual_jacobian(u, seed.Ro, tval, seed.gamma, seed.Pr, weights, seed.operators),
        pack(seed.fields); tolerance=tolerance)
    out = unpack(state, n)
    HomotopySolution(seed.Ro, seed.Co, seed.gamma, seed.Pr, weights,
        seed.operators, out, tval, out[1, end], res, it)
end

function solve_homotopy_fixed_h(hinf::Real, seed::HomotopySolution;
                                Ro::Real=seed.Ro,
                                weights::HomotopyWeights=seed.weights,
                                tolerance=1e-10)
    op = seed.operators; n = length(op.x)
    hval = Float64(hinf); rval = Float64(Ro)
    u0 = vcat(pack(seed.fields), seed.Tw)
    function system(u)
        fields = view(u, 1:4n); tw = u[end]
        r, J = _residual_jacobian(fields, rval, tw, seed.gamma, seed.Pr, weights, op)
        out = vcat(r, fields[n] - hval)
        JJ = zeros(4n + 1, 4n + 1)
        JJ[1:4n, 1:4n] .= J
        JJ[3n + 1, end] = -1.0
        JJ[end, n] = 1.0
        out, JJ
    end
    u, res, it = _newton(system, u0; tolerance=tolerance)
    out = unpack(view(u, 1:4n), n)
    HomotopySolution(rval, 2.0 - rval - rval^2, seed.gamma, seed.Pr, weights,
        op, out, u[end], hval, res, it)
end

function solve_homotopy_pseudoarclength(prev::HomotopySolution, curr::HomotopySolution;
                                        step::Real=0.02, tolerance=1e-10)
    op = curr.operators; n = length(op.x); w = curr.weights
    dH = curr.Hinf - prev.Hinf; dT = curr.Tw - prev.Tw
    ds = hypot(dH, dT); ds > 1e-13 || error("indistinguishable seeds")
    tH, tT = dH / ds, dT / ds
    fac = Float64(step) / ds
    hpred = curr.Hinf + fac * dH; tpred = curr.Tw + fac * dT
    pred = vcat(pack(curr.fields), curr.Tw) .+
           fac .* (vcat(pack(curr.fields), curr.Tw) .- vcat(pack(prev.fields), prev.Tw))
    function system(u)
        fields = view(u, 1:4n); tw = u[end]
        r, J = _residual_jacobian(fields, curr.Ro, tw, curr.gamma, curr.Pr, w, op)
        out = vcat(r, tH * (fields[n] - hpred) + tT * (tw - tpred))
        JJ = zeros(4n + 1, 4n + 1)
        JJ[1:4n, 1:4n] .= J
        JJ[3n + 1, end] = -1.0
        JJ[end, n] = tH
        JJ[end, end] = tT
        out, JJ
    end
    u, res, it = _newton(system, pred; tolerance=tolerance)
    out = unpack(view(u, 1:4n), n)
    HomotopySolution(curr.Ro, curr.Co, curr.gamma, curr.Pr, w,
        op, out, u[end], out[1, end], res, it)
end

function _initial_nullvector(sol::HomotopySolution, w::HomotopyWeights)
    state = pack(sol.fields)
    _, J = _residual_jacobian(state, sol.Ro, sol.Tw, sol.gamma, sol.Pr, w, sol.operators)
    n = length(sol.operators.x)
    rownorm = max.([norm(view(J, row, :)) for row in axes(J, 1)], 1e-14)
    fac = svd(J ./ rownorm)
    chosen = size(fac.V, 2)
    for k in size(fac.V, 2):-1:1
        vk = view(fac.V, :, k)
        interior = max(norm(view(vk, 1:n-2)), norm(view(vk, n+1:2n-2)),
                       norm(view(vk, 2n+1:3n-2)), norm(view(vk, 3n+1:4n-2)))
        if interior > 0.05 * norm(vk)
            chosen = k
            break
        end
    end
    v = collect(fac.V[:, chosen])
    v[n] < 0 && (v .*= -1.0)
    v ./ norm(v)
end

function _fold_system(extended, Ro::Float64, gamma::Float64, Pr::Float64,
                      w::HomotopyWeights, op::BEKOperators, reference_v, row_weights)
    m = 4 * length(op.x)
    state = view(extended, 1:m)
    tw = extended[m + 1]
    v = view(extended, m+2:2m+1)
    r, J = _residual_jacobian(state, Ro, tw, gamma, Pr, w, op)
    K = _jacobian_directional_derivative(state, Ro, tw, gamma, Pr, w, op, v)
    out = vcat(r, row_weights .* (J * v), dot(reference_v, v) - 1.0)

    JJ = zeros(2m + 1, 2m + 1)
    JJ[1:m, 1:m] .= J
    JJ[1:m, m + 1] .= _tw_derivative(op)
    JJ[m+1:2m, 1:m] .= row_weights .* K
    JJ[m+1:2m, m+2:2m+1] .= row_weights .* J
    JJ[2m + 1, m+2:2m+1] .= reference_v
    out, JJ
end

function solve_homotopy_fold(seed::HomotopySolution;
                             Ro::Real=seed.Ro,
                             weights::HomotopyWeights=seed.weights,
                             nullvector=nothing,
                             tolerance=1e-9, max_iterations=40)
    op = seed.operators
    n = length(op.x); m = 4n
    rval = Float64(Ro)
    v0 = isnothing(nullvector) ? _initial_nullvector(seed, weights) :
         collect(Float64, nullvector) ./ norm(nullvector)
    _, J0 = _residual_jacobian(pack(seed.fields), rval, seed.Tw, seed.gamma, seed.Pr, weights, op)
    w_null = 1.0 ./ max.([norm(view(J0, row, :)) for row in axes(J0, 1)], 1e-14)
    initial = vcat(pack(seed.fields), seed.Tw, v0)
    ext, res, it = _newton(
        u -> _fold_system(u, rval, seed.gamma, seed.Pr, weights, op, v0, w_null),
        initial; tolerance=tolerance, max_iterations=max_iterations)
    fields = unpack(view(ext, 1:m), n)
    sol = HomotopySolution(rval, 2.0 - rval - rval^2, seed.gamma, seed.Pr, weights,
        op, fields, ext[m + 1], fields[1, end],
        norm(first(_residual_jacobian(view(ext, 1:m), rval, ext[m + 1], seed.gamma, seed.Pr, weights, op)), Inf),
        it)
    HomotopyFold(sol, collect(view(ext, m+2:2m+1)), res, it)
end

function solve_homotopy_fold_at_h(hinf::Real, seed::HomotopyFold;
                                  weights::HomotopyWeights=seed.solution.weights,
                                  ro_guess::Real=seed.solution.Ro,
                                  tw_guess::Real=seed.solution.Tw,
                                  tolerance=1e-9, max_iterations=40)
    base = seed.solution; op = base.operators
    n = length(op.x); m = 4n; hval = Float64(hinf)
    vref = seed.nullvector ./ norm(seed.nullvector)
    _, J0 = _residual_jacobian(pack(base.fields), Float64(ro_guess), Float64(tw_guess),
        base.gamma, base.Pr, weights, op)
    w_null = 1.0 ./ max.([norm(view(J0, row, :)) for row in axes(J0, 1)], 1e-14)
    initial = vcat(pack(base.fields), Float64(tw_guess), vref, Float64(ro_guess))
    function system(ext)
        state = view(ext, 1:m); tw = ext[m + 1]; v = view(ext, m+2:2m+1); ro = ext[2m + 2]
        r, J = _residual_jacobian(state, ro, tw, base.gamma, base.Pr, weights, op)
        K = _jacobian_directional_derivative(state, ro, tw, base.gamma, base.Pr, weights, op, v)
        dro = _residual_ro_derivative(state, ro, tw, base.gamma, base.Pr, weights, op)
        jrov = _jacobian_ro_derivative_times_v(state, ro, tw, base.gamma, base.Pr, weights, op, v)
        out = vcat(r, row_w_mul(w_null, J * v), dot(vref, v) - 1.0, state[n] - hval)
        JJ = zeros(2m + 2, 2m + 2)
        JJ[1:m, 1:m] .= J
        JJ[1:m, m + 1] .= _tw_derivative(op)
        JJ[1:m, 2m + 2] .= dro
        JJ[m+1:2m, 1:m] .= w_null .* K
        JJ[m+1:2m, m+2:2m+1] .= w_null .* J
        JJ[m+1:2m, 2m + 2] .= w_null .* jrov
        JJ[2m + 1, m+2:2m+1] .= vref
        JJ[2m + 2, n] = 1.0
        out, JJ
    end
    ext, res, it = _newton(system, initial; tolerance=tolerance, max_iterations=max_iterations)
    fields = unpack(view(ext, 1:m), n)
    ro = ext[2m + 2]; tw = ext[m + 1]
    sol = HomotopySolution(ro, 2.0 - ro - ro^2, base.gamma, base.Pr, weights,
        op, fields, tw, fields[1, end],
        norm(first(_residual_jacobian(view(ext, 1:m), ro, tw, base.gamma, base.Pr, weights, op)), Inf),
        it)
    HomotopyFold(sol, collect(view(ext, m+2:2m+1)), res, it)
end

row_w_mul(w, x) = w .* x

"""Solve for a fold `(u, Tw, v, s)` at fixed `(Ro, Hinf)` along the affine
homotopy path `w(s) = w0 + s * (w1 - w0)`. Returns `(fold, s)`."""
function solve_homotopy_fold_at_h_s(hinf::Real, seed::HomotopyFold,
                                    w0::HomotopyWeights, w1::HomotopyWeights;
                                    s_guess::Real=0.0,
                                    tw_guess::Real=seed.solution.Tw,
                                    Ro::Real=seed.solution.Ro,
                                    tolerance=1e-9, max_iterations=40)
    base = seed.solution; op = base.operators
    n = length(op.x); m = 4n
    hval = Float64(hinf); rval = Float64(Ro)
    dw = weights_vector(w1) .- weights_vector(w0)
    vref = seed.nullvector ./ norm(seed.nullvector)
    w_init = affine_weights(w0, w1, s_guess)
    _, J0 = _residual_jacobian(pack(base.fields), rval, Float64(tw_guess),
        base.gamma, base.Pr, w_init, op)
    w_null = 1.0 ./ max.([norm(view(J0, row, :)) for row in axes(J0, 1)], 1e-14)
    initial = vcat(pack(base.fields), Float64(tw_guess), vref, Float64(s_guess))
    function system(ext)
        state = view(ext, 1:m); tw = ext[m + 1]; v = view(ext, m+2:2m+1); s = ext[2m + 2]
        ws = affine_weights(w0, w1, s)
        r, J = _residual_jacobian(state, rval, tw, base.gamma, base.Pr, ws, op)
        K = _jacobian_directional_derivative(state, rval, tw, base.gamma, base.Pr, ws, op, v)
        M_eta = _residual_eta_derivatives(state, rval, base.gamma, op)
        N_eta = _jacobian_eta_derivatives_times_v(state, rval, base.gamma, op, v)
        ds_r = M_eta * dw
        ds_jv = N_eta * dw
        out = vcat(r, w_null .* (J * v), dot(vref, v) - 1.0, state[n] - hval)
        JJ = zeros(2m + 2, 2m + 2)
        JJ[1:m, 1:m] .= J
        JJ[1:m, m + 1] .= _tw_derivative(op)
        JJ[1:m, 2m + 2] .= ds_r
        JJ[m+1:2m, 1:m] .= w_null .* K
        JJ[m+1:2m, m+2:2m+1] .= w_null .* J
        JJ[m+1:2m, 2m + 2] .= w_null .* ds_jv
        JJ[2m + 1, m+2:2m+1] .= vref
        JJ[2m + 2, n] = 1.0
        out, JJ
    end
    ext, res, it = _newton(system, initial; tolerance=tolerance, max_iterations=max_iterations)
    fields = unpack(view(ext, 1:m), n)
    s_sol = ext[2m + 2]; tw = ext[m + 1]
    ws_sol = affine_weights(w0, w1, s_sol)
    sol = HomotopySolution(rval, 2.0 - rval - rval^2, base.gamma, base.Pr, ws_sol,
        op, fields, tw, fields[1, end],
        norm(first(_residual_jacobian(view(ext, 1:m), rval, tw, base.gamma, base.Pr, ws_sol, op)), Inf),
        it)
    HomotopyFold(sol, collect(view(ext, m+2:2m+1)), res, it), s_sol
end

"""Compute left/right nullvectors, quadratic fold normal-form coefficient, and
exact 6-channel adjoint structural sensitivities `dTw_c / deta_j` at fixed `Ro`."""
function homotopy_fold_sensitivities(fold::HomotopyFold)
    sol = fold.solution
    op = sol.operators; n = length(op.x)
    state = pack(sol.fields)
    r, J = _residual_jacobian(state, sol.Ro, sol.Tw, sol.gamma, sol.Pr, sol.weights, op)
    rownorm = max.([norm(view(J, row, :)) for row in axes(J, 1)], 1e-14)
    fac = svd(J ./ rownorm)

    v_aug = fold.nullvector ./ norm(fold.nullvector)
    k = argmax([abs(dot(view(fac.V, :, idx), v_aug)) for idx in axes(fac.V, 2)])
    v = collect(fac.V[:, k])
    # Mesh-independent physical normalization: max |v_G| = 1, v_H(inf) > 0 if non-tiny
    gview = view(v, 2n+1:3n)
    if abs(v[n]) > 1e-10
        v[n] < 0 && (v .*= -1.0)
    else
        v[2n + argmax(abs.(gview))] < 0 && (v .*= -1.0)
    end
    v_unit = v ./ norm(v)
    v_g = v ./ maximum(abs, gview)

    psi = fac.U[:, k] ./ rownorm
    psi ./= norm(psi)
    rtw = _tw_derivative(op)
    denom_tw = dot(psi, rtw)
    abs(denom_tw) > 1e-14 || error("Tw fold transversality <psi, dR/dTw> vanished: $denom_tw")

    K_unit = _jacobian_directional_derivative(state, sol.Ro, sol.Tw, sol.gamma, sol.Pr, sol.weights, op, v_unit)
    K_g = _jacobian_directional_derivative(state, sol.Ro, sol.Tw, sol.gamma, sol.Pr, sol.weights, op, v_g)
    # Normal-form curvature normalized by Tw transversality: 0 = c_tw * dTw + c2 * A^2 => dTw ~ -(c2/c_tw) A^2
    c2_over_ctw_unit = 0.5 * dot(psi, K_unit * v_unit) / denom_tw
    c2_over_ctw_g = 0.5 * dot(psi, K_g * v_g) / denom_tw

    M_eta = _residual_eta_derivatives(state, sol.Ro, sol.gamma, op)
    dTw_deta = [-dot(psi, view(M_eta, :, j)) / denom_tw for j in 1:6]

    rro = _residual_ro_derivative(state, sol.Ro, sol.Tw, sol.gamma, sol.Pr, sol.weights, op)
    dTw_dRo = -dot(psi, rro) / denom_tw

    others = [fac.S[idx] for idx in eachindex(fac.S) if idx != k]
    (;
        Ro=sol.Ro,
        Tw=sol.Tw,
        Hinf=sol.Hinf,
        residual=norm(r, Inf),
        sigma_ratio=fac.S[k] / fac.S[1],
        second_sigma_ratio=minimum(others) / fac.S[1],
        right_res=norm(J * v_unit, Inf),
        left_res=norm(transpose(J) * psi, Inf),
        c2_over_ctw_unit=c2_over_ctw_unit,
        c2_over_ctw_g=c2_over_ctw_g,
        dTw_dRo=dTw_dRo,
        dTw_deta=Tuple(dTw_deta),
        dTw_d_omitted_sum=sum(dTw_deta[2:6]),
        dTw_d_rotational_r=dTw_deta[2] + dTw_deta[3],
        dTw_d_coriolis_all=dTw_deta[2] + dTw_deta[5],
        dTw_d_advection_all=dTw_deta[4] + dTw_deta[6],
    )
end

end
