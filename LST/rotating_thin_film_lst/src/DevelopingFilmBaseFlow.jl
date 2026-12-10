"""
DevelopingFilmBaseFlow.jl
=========================

Exact steady axisymmetric radially-developing free-surface boundary-layer solver
for continuous-feed liquid films on a rotating disk (`Q = const`), formulated in
Ekman dimensionless units (`delta = sqrt(nu / Omega)`, velocity `Omega * delta`):

  U dU/dR + W dU/dzeta - V_lab^2 / R = -Gamma_g * dH/dR + d^2 U / dzeta^2,
  U dV_lab/dR + W dV_lab/dzeta + U * V_lab / R = d^2 V_lab / dzeta^2,
  (1/R) d(R U)/dR + dW/dzeta = 0,

with exact volume-flux conservation `R * int_0^{H(R)} U(R, zeta) dzeta = q0 = Q / (2*pi*nu*delta)`,
which identically enforces zero free-surface mass penetration `W(R, H) = U(R, H) * dH/dR`!

Resolves the `W(H) != 0` limitation of similarity `vonkarman_film(H)` for central-nozzle
continuous-feed experiments while smoothly bridging the inner developing boundary-layer
jet zone (`H ~ 3..15`) and the outer asymptotic Charwat-Sisoev Ekman film (`H << 1`).
"""
module DevelopingFilmBaseFlow

using LinearAlgebra
using ..RotatingFilmLST: FilmBaseFlow, cheb01, cc_weights_01, cum_integ_01,
                         bary_interp, baseflow_ekman_film

export LiquidFilmOperatingPoint, DevelopingFilmSolution,
       physical_film_params, ekman_equilibrium_H,
       solve_developing_film, station_to_baseflow

struct LiquidFilmOperatingPoint
    name::String
    Q_m3s::Float64
    Omega_rads::Float64
    nu::Float64
    rho::Float64
    sigma::Float64
    g::Float64
    delta_m::Float64
    q0::Float64          # Q / (2 * pi * nu * delta)
    Q_star::Float64      # Q / (nu * delta) = 2 * pi * q0
    gamma_s::Float64     # sigma / (rho * nu^(3/2) * Omega^(1/2))
    Gamma_g::Float64     # g / (Omega^2 * delta)
    Ka::Float64          # sigma / (rho * nu^(4/3) * g^(1/3))
end

"""
    physical_film_params(; name="water_20C", Q_m3s, Omega_rads,
                         nu=1.004e-6, rho=998.2, sigma=0.0728, g=9.80665)

Convert physical spinning-disk experimental parameters `(Q, Omega)` and fluid properties
into exact Ekman dimensionless numbers `(delta_m, q0, gamma_s, Gamma_g, Ka)`.
"""
function physical_film_params(; name::String="water_20C",
                              Q_m3s::Real,
                              Omega_rads::Real,
                              nu::Real=1.004e-6,
                              rho::Real=998.2,
                              sigma::Real=0.0728,
                              g::Real=9.80665)
    Qf = Float64(Q_m3s); Om = Float64(Omega_rads)
    nuf = Float64(nu); rhof = Float64(rho); sigf = Float64(sigma); gf = Float64(g)
    delta = sqrt(nuf / Om)
    Q_star = Qf / (nuf * delta)
    q0 = Q_star / (2.0 * π)
    gamma_s = sigf / (rhof * (nuf^1.5) * sqrt(Om))
    Gamma_g = gf / (Om^2 * delta)
    Ka = gf > 0 ? sigf / (rhof * (nuf^(4.0 / 3.0)) * (gf^(1.0 / 3.0))) : Inf
    return LiquidFilmOperatingPoint(name, Qf, Om, nuf, rhof, sigf, gf,
                                    delta, q0, Q_star, gamma_s, Gamma_g, Ka)
end

"""
    ekman_equilibrium_H(q0::Real, R::Real) -> Float64

Exact dimensionless film thickness `H_ek` of the parallel Charwat-Sisoev Ekman film
carrying volume flux `q0` at radius `R`, solving `R^2 * int_0^H F_ek(zeta; H) dzeta = q0`.
Note: total radial Ekman flux saturates at `R^2 / 4` as `H -> pi`, so for `q0 / R^2 >= 0.245`
no purely viscous-Coriolis parallel solution exists (convective jet inertia is required!).
"""
function ekman_equilibrium_H(q0::Real, R::Real; N::Int=48)
    target = Float64(q0) / (Float64(R)^2)
    target <= 0 && error("q0 must be > 0")
    wcc = cc_weights_01(N)
    flux_ek(H) = begin
        bf = baseflow_ekman_film(H; N=N)
        H * dot(wcc, bf.F)
    end
    # Asymptotic small-H Nusselt guess: (1/3) H^3 = target => H0 = (3*target)^(1/3)
    H_nuss = (3.0 * target)^(1.0 / 3.0)
    if H_nuss < 0.08
        return H_nuss
    end
    # Check maximum attainable monotonic Ekman flux before Ekman reversal (~ H = 2.28, flux ~ 0.285)
    H_lo = 1e-4
    H_hi = 2.25
    if flux_ek(H_hi) < target
        return NaN
    end
    for _ in 1:45
        Hm = 0.5 * (H_lo + H_hi)
        if flux_ek(Hm) < target
            H_lo = Hm
        else
            H_hi = Hm
        end
        (H_hi - H_lo) < 1e-12 && break
    end
    return 0.5 * (H_lo + H_hi)
end

struct DevelopingFilmSolution
    q0::Float64
    Gamma_g::Float64
    gamma_s::Float64
    inlet::Symbol
    N::Int
    xi::Vector{Float64}
    D_xi::Matrix{Float64}
    D2_xi::Matrix{Float64}
    wcc::Vector{Float64}
    I_xi::Matrix{Float64}
    R::Vector{Float64}
    H::Vector{Float64}
    Hp::Vector{Float64}
    Hpp::Vector{Float64}
    Fr::Vector{Float64}
    U::Matrix{Float64}       # (N+1) x Nr
    V_lab::Matrix{Float64}   # (N+1) x Nr
    V_rot::Matrix{Float64}   # (N+1) x Nr
    W::Matrix{Float64}       # (N+1) x Nr
    dU_dR::Matrix{Float64}   # (N+1) x Nr at constant zeta
    dV_dR::Matrix{Float64}   # (N+1) x Nr at constant zeta (of V_rot)
    jump_detected::Bool
    R_jump::Float64
end

"""
Construct smooth physically consistent inlet profiles `(U0, V_lab0, H0)` at `R_in`
satisfying `U(0)=0, U'(1)=0`, `V_lab(0)=R_in, V_lab'(1)=0`, and `R_in * H0 * dot(wcc, U0) = q0`.
"""
function _build_inlet_state(R_in::Float64, q0::Float64, xi::Vector{Float64}, wcc::Vector{Float64};
                            inlet::Symbol=:developing_jet,
                            H_in::Union{Nothing,Real}=nothing,
                            bl_frac::Real=0.25,
                            swirl_in::Real=0.0)
    N = length(xi) - 1
    if inlet == :ekman_equilibrium
        H_eq = ekman_equilibrium_H(q0, R_in; N=N)
        if isfinite(H_eq)
            bf = baseflow_ekman_film(H_eq; N=N)
            U0 = R_in .* bf.F
            # Rescale microscopically to hit machine-precision q0
            U0 .*= q0 / (R_in * H_eq * dot(wcc, U0))
            V0 = R_in .* bf.G_lab
            return U0, V0, H_eq
        end
    end

    # Default H_in if not supplied: either user-specified or nozzle gap giving U_mean ~ O(R_in * 0.35)
    H0 = if H_in !== nothing
        Float64(H_in)
    else
        H_try = ekman_equilibrium_H(q0, R_in; N=N)
        isfinite(H_try) ? H_try : clamp(q0 / (0.28 * R_in^2), 0.8, 15.0)
    end

    if inlet == :pre_spun_collar
        shape_u = xi .* (2.0 .- xi)
        U0 = shape_u .* (q0 / (R_in * H0 * dot(wcc, shape_u)))
        V0 = fill(R_in, N + 1)
        return U0, V0, H0
    elseif inlet == :annular_slot_poiseuille
        # Internal annular-slot channel exit (stationary upper wall at xi=1 inside slot -> rapid
        # stick-slip shear relaxation over eps_top ~ 0.15 at r = r_i^+ so U'(1) = 0, V_lab'(1) = 0,
        # while bulk radial velocity retains mid-gap Poiseuille peak and upper layer has zero swirl):
        eps_top = 0.15
        shape_u = [x * (1.0 - x) + 0.5 * eps_top * (1.0 - exp(-x / eps_top)) * exp(-(1.0 - x) / eps_top) for x in xi]
        # Enforce exact zero top slope shape_u'(1) = 0 via quadratic correction:
        # At x = 1: d/dx[x*(1-x)] = -1; add +0.5*x^2 * ... -> simplest exact C^inf slot-exit profile:
        # Poiseuille core sin(pi*x * 0.75) peaking at x = 2/3 with zero derivative at x = 1? Wait:
        # f(x) = x - (3/4)*x^2 + (1/6)*x^3? Check: f(0)=0, f'(x) = 1 - 1.5*x + 0.5*x^2 => f'(1) = 0,
        # f''(1) = -0.5, peak at x=1, whereas g(x) = x*(1 - x + (1/3)*x^2) monotonic.
        # To peak inside the slot (x ~ 0.60) AND have exact f(0)=0, f'(1)=0:
        # f(x) = x * (1.0 - 1.15 * x + 0.43333333333333335 * x^2) -> f'(x) = 1 - 2.30*x + 1.30*x^2 => f'(1) = 0!
        # Check minimum/positivity on [0,1]: at x=1, f(1) = 0.2833 > 0; peak at 1 - 2.3x + 1.3x^2 = 0 => x = 10/13 = 0.769 or
        # f(x) = x * (1.0 - 1.35 * x + 0.5666666666666667 * x^2) -> f'(1) = 1 - 2.70 + 1.70 = 0, root of f' at x = 1/1.7 = 0.588, f(1) = 0.2167 > 0!
        shape_u = [x * (1.0 - 1.35 * x + (1.70 / 3.0) * (x^2)) for x in xi]
        U0 = shape_u .* (q0 / (R_in * H0 * dot(wcc, shape_u)))
        # Couette-like slot azimuthal profile: V_lab(0) = R_in (rotating disk), V_lab -> swirl_in*R_in near stationary upper slot wall, V_lab'(1) = 0
        sw = Float64(swirl_in)
        g_couette = [(1.0 - x)^2 for x in xi]  # g(0)=1, g(1)=0, g'(1)=0!
        V0 = R_in .* (sw .+ (1.0 - sw) .* g_couette)
        return U0, V0, H0
    elseif inlet == :annular_slot
        # Plug-like slot discharge u_r = Q/(2*pi*r_i*h_i) with thin wall boundary layer (bl_frac ~ 0.12) and zero core swirl
        eps_bl = clamp(Float64(bl_frac), 0.05, 0.40)
        sech2_top = 1.0 / cosh(1.0 / eps_bl)^2
        c_top = 0.5 * (1.0 / eps_bl) * sech2_top
        shape_u = [tanh(x / eps_bl) - c_top * x^2 for x in xi]
        U0 = shape_u .* (q0 / (R_in * H0 * dot(wcc, shape_u)))
        sw = Float64(swirl_in)
        denom_v = cosh(1.0 / eps_bl)
        g_wall = [cosh((1.0 - x) / eps_bl) / denom_v for x in xi]
        V0 = R_in .* (sw .+ (1.0 - sw) .* g_wall)
        return U0, V0, H0
    end

    # `:developing_jet`: overhead non-rotating (or partially swirling `swirl_in`) nozzle jet
    # Smooth C^inf boundary-layer profile: erf-like / tanh radial profile with wall no-slip and top zero-slope
    eps_bl = clamp(Float64(bl_frac), 0.05, 0.8)
    # Profile f(xi) = tanh(xi / eps_bl) - c_top * xi^2 so f(0)=0 and f'(1)=0!
    sech2_top = 1.0 / cosh(1.0 / eps_bl)^2
    c_top = 0.5 * (1.0 / eps_bl) * sech2_top
    shape_u = [tanh(x / eps_bl) - c_top * x^2 for x in xi]
    U0 = shape_u .* (q0 / (R_in * H0 * dot(wcc, shape_u)))

    # Wall spin-up layer for V_lab: V_lab(0) = R_in, V_lab'(1) = 0, bulk -> swirl_in * R_in
    sw = Float64(swirl_in)
    # Decay function g(xi) = exp(-(xi/eps_bl)^2 * ...) -> use cosh((1-xi)/eps_bl)/cosh(1/eps_bl) which has g(0)=1 and g'(1)=0 EXACTLY!
    denom_v = cosh(1.0 / eps_bl)
    g_wall = [cosh((1.0 - x) / eps_bl) / denom_v for x in xi]
    V0 = R_in .* (sw .+ (1.0 - sw) .* g_wall)
    return U0, V0, H0
end

"""
Single implicit BDF radial step solving for `(U_k, V_lab_k, H_k)` at `R_k` given
BDF weights:
  `d(f)/dR|_xi = c0 * f_k - rhs_f`,
  `d(Psi)/dR|_xi = c0 * Psi_k - rhs_Psi`,
  `dH/dR = c0 * H_k - rhs_H`.
"""
function _solve_radial_step(R_k::Float64, q0::Float64, Gamma_g::Float64,
                            c0::Float64, rhs_U::Vector{Float64}, rhs_V::Vector{Float64},
                            rhs_Psi::Vector{Float64}, rhs_H::Float64,
                            U_guess::Vector{Float64}, V_guess::Vector{Float64}, H_guess::Float64,
                            D::Matrix{Float64}, D2::Matrix{Float64},
                            wcc::Vector{Float64}, I_xi::Matrix{Float64};
                            dp_cap_dR::Float64=0.0,
                            tol::Float64=1e-11, maxit::Int=35)
    n = length(U_guess)
    M = 2 * n + 1
    iU = 1:n
    iV = (n + 1):(2 * n)
    iH = 2 * n + 1

    U = copy(U_guess)
    V = copy(V_guess)
    H = H_guess

    r = zeros(Float64, M)
    J = zeros(Float64, M, M)
    res = Inf

    for _ in 1:maxit
        fill!(r, 0.0)
        fill!(J, 0.0)

        DU = D * U
        D2U = D2 * U
        DV = D * V
        D2V = D2 * V
        IU = I_xi * U
        Psi = (R_k * H) .* IU

        dU_xi = c0 .* U .- rhs_U
        dV_xi = c0 .* V .- rhs_V
        dPsi_xi = c0 .* Psi .- rhs_Psi
        Hp = c0 * H - rhs_H

        # 1. U wall BC (i = 1)
        r[1] = U[1]
        J[1, iU[1]] = 1.0

        # 2. U interior momentum (i = 2 .. n-1)
        for i in 2:(n - 1)
            bulk_u = U[i] * dU_xi[i] - (V[i]^2) / R_k + Gamma_g * Hp + dp_cap_dR
            cross_coeff = (H / R_k) * dPsi_xi[i]
            r[i] = (H^2) * bulk_u - cross_coeff * DU[i] - D2U[i]

            # Derivatives wrt U
            J[i, iU] .+= -cross_coeff .* D[i, :] .- D2[i, :]
            # From dPsi_xi[i] = c0 * R_k * H * dot(I_xi[i,:], U) - rhs_Psi[i]:
            # d(cross_coeff)/dU = (H / R_k) * (c0 * R_k * H) * I_xi[i, :] = c0 * H^2 * I_xi[i, :]
            J[i, iU] .+= -(c0 * (H^2) * DU[i]) .* I_xi[i, :]
            J[i, iU[i]] += (H^2) * (dU_xi[i] + c0 * U[i])

            # Derivative wrt V
            J[i, iV[i]] += -(H^2) * (2.0 * V[i] / R_k)

            # Derivative wrt H
            # d(cross_coeff)/dH = (1 / R_k) * dPsi_xi[i] + (H / R_k) * (c0 * R_k * IU[i])
            dcross_dH = dPsi_xi[i] / R_k + c0 * H * IU[i]
            J[i, iH] = 2.0 * H * bulk_u + (H^2) * Gamma_g * c0 - dcross_dH * DU[i]
        end

        # 3. U top stress-free BC (i = n)
        r[n] = DU[n]
        J[n, iU] .= D[n, :]

        # 4. V_lab wall BC (i = 1 -> row n+1)
        r[n + 1] = V[1] - R_k
        J[n + 1, iV[1]] = 1.0

        # 5. V_lab interior momentum (i = 2 .. n-1 -> rows n+2 .. 2n-1)
        for i in 2:(n - 1)
            row = n + i
            bulk_v = U[i] * dV_xi[i] + (U[i] * V[i]) / R_k
            cross_coeff = (H / R_k) * dPsi_xi[i]
            r[row] = (H^2) * bulk_v - cross_coeff * DV[i] - D2V[i]

            # Derivatives wrt V
            J[row, iV] .+= -cross_coeff .* D[i, :] .- D2[i, :]
            J[row, iV[i]] += (H^2) * (c0 * U[i] + U[i] / R_k)

            # Derivatives wrt U
            J[row, iU] .+= -(c0 * (H^2) * DV[i]) .* I_xi[i, :]
            J[row, iU[i]] += (H^2) * (dV_xi[i] + V[i] / R_k)

            # Derivative wrt H
            dcross_dH = dPsi_xi[i] / R_k + c0 * H * IU[i]
            J[row, iH] = 2.0 * H * bulk_v - dcross_dH * DV[i]
        end

        # 6. V_lab top stress-free BC (i = n -> row 2n)
        r[2 * n] = DV[n]
        J[2 * n, iV] .= D[n, :]

        # 7. Integral volume-flux conservation: R_k * H * dot(wcc, U) - q0 = 0
        flux_u = dot(wcc, U)
        r[iH] = R_k * H * flux_u - q0
        J[iH, iU] .= (R_k * H) .* wcc
        J[iH, iH] = R_k * flux_u

        res = norm(r, Inf)
        res < tol && return (ok=true, U=U, V=V, H=H, res=res)

        dx = J \ (-r)
        any(!isfinite, dx) && return (ok=false, U=U, V=V, H=H, res=res)

        # Damped update preventing negative H
        alpha_ls = 1.0
        while H + alpha_ls * dx[iH] <= 0.05 * H && alpha_ls > 1e-3
            alpha_ls *= 0.5
        end
        U .+= alpha_ls .* dx[iU]
        V .+= alpha_ls .* dx[iV]
        H += alpha_ls * dx[iH]
        (res < 1e-8 && norm(dx, Inf) < 1e-12) && return (ok=true, U=U, V=V, H=H, res=res)
    end
    return (ok=(res < 1e-6), U=U, V=V, H=H, res=res)
end

"""
Compute smooth radial capillary pressure gradient `dp_cap/dR = -gamma_s * d/dR[H'' + H'/R]`
on uniform radial grid `Rs`, tapering smoothly over the first/last 5 grid cells so inlet
Dirichlet clamping does not introduce artificial boundary third-derivative spikes.
"""
function _compute_capillary_pressure_grad(Rs::Vector{Float64}, H::Vector{Float64}, gamma_s::Float64)
    Nr = length(Rs)
    dp = zeros(Float64, Nr)
    (Nr < 9 || gamma_s == 0.0) && return dp
    dR = Rs[2] - Rs[1]
    curv = zeros(Float64, Nr)
    for k in 3:(Nr - 2)
        Hp = (-H[k + 2] + 8.0 * H[k + 1] - 8.0 * H[k - 1] + H[k - 2]) / (12.0 * dR)
        Hpp = (-H[k + 2] + 16.0 * H[k + 1] - 30.0 * H[k] + 16.0 * H[k - 1] - H[k - 2]) / (12.0 * dR^2)
        curv[k] = Hpp + Hp / Rs[k]
    end
    curv[2] = (H[3] - 2.0 * H[2] + H[1]) / (dR^2) + (H[3] - H[1]) / (2.0 * dR * Rs[2])
    curv[1] = curv[2]
    curv[Nr - 1] = (H[Nr] - 2.0 * H[Nr - 1] + H[Nr - 2]) / (dR^2) + (H[Nr] - H[Nr - 2]) / (2.0 * dR * Rs[Nr - 1])
    curv[Nr] = curv[Nr - 1]

    n_tap = min(10, div(Nr, 8))
    for k in 3:(Nr - 2)
        dcurv = (-curv[k + 2] + 8.0 * curv[k + 1] - 8.0 * curv[k - 1] + curv[k - 2]) / (12.0 * dR)
        w_in = k <= n_tap + 2 ? sin(0.5 * π * clamp((k - 2) / n_tap, 0.0, 1.0))^2 : 1.0
        w_out = k >= Nr - n_tap - 1 ? sin(0.5 * π * clamp((Nr - 1 - k) / n_tap, 0.0, 1.0))^2 : 1.0
        dp[k] = -gamma_s * w_in * w_out * dcurv
    end
    return dp
end

"""
    solve_developing_film(; q0, R_in, R_out, Nr=250, N=44, Gamma_g=0.0, gamma_s=7200.0,
                          inlet=:developing_jet, H_in=nothing, bl_frac=0.25, swirl_in=0.0,
                          include_capillary=false, n_cap_iter=3)

March the steady axisymmetric free-surface rotating-disk boundary-layer equations
radially from `R_in` to `R_out` using implicit BDF2 Chebyshev collocation, with optional
iterative base-flow capillary pressure feedback `dp_cap/dR = -gamma_s * d/dR[H'' + H'/R]`.
"""
function solve_developing_film(; q0::Real,
                               R_in::Real,
                               R_out::Real,
                               Nr::Int=250,
                               N::Int=44,
                               Gamma_g::Real=0.0,
                               gamma_s::Real=7200.0,
                               inlet::Symbol=:developing_jet,
                               H_in::Union{Nothing,Real}=nothing,
                               bl_frac::Real=0.25,
                               swirl_in::Real=0.0,
                               include_capillary::Bool=false,
                               n_cap_iter::Int=3,
                               _dp_cap_vec::Union{Nothing,Vector{Float64}}=nothing)
    q0f = Float64(q0); Rin = Float64(R_in); Rout = Float64(R_out)
    Ggf = Float64(Gamma_g); gsf = Float64(gamma_s)
    Rout > Rin > 0 || error("Require R_out > R_in > 0")

    xi, D_xi, D2_xi = cheb01(N)
    wcc = cc_weights_01(N)
    I_xi = cum_integ_01(N)
    n = N + 1

    Rs_full = collect(range(Rin, Rout; length=Nr))
    U0, V0, H0 = _build_inlet_state(Rin, q0f, xi, wcc; inlet=inlet, H_in=H_in,
                                    bl_frac=bl_frac, swirl_in=swirl_in)

    U_mat = zeros(Float64, n, Nr)
    V_mat = zeros(Float64, n, Nr)
    H_vec = zeros(Float64, Nr)
    Hp_vec = zeros(Float64, Nr)
    Fr_vec = zeros(Float64, Nr)
    W_mat = zeros(Float64, n, Nr)
    dUdR_mat = zeros(Float64, n, Nr)
    dVdR_mat = zeros(Float64, n, Nr)

    calc_Fr(U_col, H_val) = Ggf > 0 ? sqrt(max(0.0, dot(wcc, U_col .^ 2)) / (Ggf * H_val)) : Inf

    U_mat[:, 1] .= U0
    V_mat[:, 1] .= V0
    H_vec[1] = H0
    Fr_vec[1] = calc_Fr(U0, H0)

    jump_detected = false
    R_jump = NaN
    k_last = 1

    dp_cap = _dp_cap_vec === nothing ? zeros(Float64, Nr) : _dp_cap_vec

    # Sub-stepped startup across [R_1, R_2] (6 sub-steps of BDF1/BDF2) for smooth initial transient
    let n_sub = 6
        r_sub = collect(range(Rs_full[1], Rs_full[2]; length=n_sub + 1))
        Us_prev2 = copy(U0); Vs_prev2 = copy(V0); Hs_prev2 = H0
        Psis_prev2 = (r_sub[1] * H0) .* (I_xi * U0)

        dr_s = r_sub[2] - r_sub[1]
        st1 = _solve_radial_step(r_sub[2], q0f, Ggf, 1.0 / dr_s,
                                 Us_prev2 ./ dr_s, Vs_prev2 ./ dr_s,
                                 Psis_prev2 ./ dr_s, Hs_prev2 / dr_s,
                                 Us_prev2, Vs_prev2, Hs_prev2, D_xi, D2_xi, wcc, I_xi;
                                 dp_cap_dR=(1.0 / n_sub) * dp_cap[2])
        if !st1.ok
            jump_detected = true; R_jump = r_sub[2]
        else
            Us_prev1 = st1.U; Vs_prev1 = st1.V; Hs_prev1 = st1.H
            Psis_prev1 = (r_sub[2] * Hs_prev1) .* (I_xi * Us_prev1)
            for js in 3:(n_sub + 1)
                c0 = 1.5 / dr_s
                c1 = 2.0 / dr_s
                c2 = -0.5 / dr_s
                rhs_U = c1 .* Us_prev1 .+ c2 .* Us_prev2
                rhs_V = c1 .* Vs_prev1 .+ c2 .* Vs_prev2
                rhs_P = c1 .* Psis_prev1 .+ c2 .* Psis_prev2
                rhs_H = c1 * Hs_prev1 + c2 * Hs_prev2
                ug = 2.0 .* Us_prev1 .- Us_prev2
                vg = 2.0 .* Vs_prev1 .- Vs_prev2
                hg = max(0.2 * Hs_prev1, 2.0 * Hs_prev1 - Hs_prev2)
                st = _solve_radial_step(r_sub[js], q0f, Ggf, c0, rhs_U, rhs_V, rhs_P, rhs_H,
                                        ug, vg, hg, D_xi, D2_xi, wcc, I_xi;
                                        dp_cap_dR=((js - 1) / n_sub) * dp_cap[2])
                if !st.ok
                    jump_detected = true; R_jump = r_sub[js]; break
                end
                Us_prev2, Vs_prev2, Hs_prev2, Psis_prev2 = Us_prev1, Vs_prev1, Hs_prev1, Psis_prev1
                Us_prev1, Vs_prev1, Hs_prev1 = st.U, st.V, st.H
                Psis_prev1 = (r_sub[js] * Hs_prev1) .* (I_xi * Us_prev1)
            end
            if !jump_detected
                U_mat[:, 2] .= Us_prev1
                V_mat[:, 2] .= Vs_prev1
                H_vec[2] = Hs_prev1
                Fr_vec[2] = calc_Fr(Us_prev1, Hs_prev1)
                k_last = 2
            end
        end
    end

    # Main BDF2 radial march from k = 3 .. Nr
    if !jump_detected
        for k in 3:Nr
            dR1 = Rs_full[k] - Rs_full[k - 1]
            dR2 = Rs_full[k - 1] - Rs_full[k - 2]
            # General variable-step BDF2 coefficients
            r_rat = dR1 / dR2
            c0 = (1.0 + 2.0 * r_rat) / (dR1 * (1.0 + r_rat))
            c1 = (1.0 + r_rat) / dR1
            c2 = -(r_rat^2) / (dR1 * (1.0 + r_rat))

            Psi1 = (Rs_full[k - 1] * H_vec[k - 1]) .* (I_xi * U_mat[:, k - 1])
            Psi2 = (Rs_full[k - 2] * H_vec[k - 2]) .* (I_xi * U_mat[:, k - 2])

            rhs_U = c1 .* U_mat[:, k - 1] .+ c2 .* U_mat[:, k - 2]
            rhs_V = c1 .* V_mat[:, k - 1] .+ c2 .* V_mat[:, k - 2]
            rhs_P = c1 .* Psi1 .+ c2 .* Psi2
            rhs_H = c1 * H_vec[k - 1] + c2 * H_vec[k - 2]

            ug = U_mat[:, k - 1] .+ r_rat .* (U_mat[:, k - 1] .- U_mat[:, k - 2])
            vg = V_mat[:, k - 1] .+ r_rat .* (V_mat[:, k - 1] .- V_mat[:, k - 2])
            hg = max(0.25 * H_vec[k - 1], H_vec[k - 1] + r_rat * (H_vec[k - 1] - H_vec[k - 2]))

            st = _solve_radial_step(Rs_full[k], q0f, Ggf, c0, rhs_U, rhs_V, rhs_P, rhs_H,
                                    ug, vg, hg, D_xi, D2_xi, wcc, I_xi;
                                    dp_cap_dR=dp_cap[k])
            if !st.ok || (Ggf > 0 && calc_Fr(st.U, st.H) < 1.02 && (c0 * st.H - rhs_H) > 0.25)
                jump_detected = true
                R_jump = Rs_full[k]
                break
            end
            U_mat[:, k] .= st.U
            V_mat[:, k] .= st.V
            H_vec[k] = st.H
            Fr_vec[k] = calc_Fr(st.U, st.H)
            k_last = k
        end
    end

    # Trim to valid marched range 1:k_last and reconstruct exact W, Hp, dU/dR|_zeta, dV_rot/dR|_zeta
    Rs = Rs_full[1:k_last]
    U_m = U_mat[:, 1:k_last]
    Vl_m = V_mat[:, 1:k_last]
    Vr_m = Vl_m .- transpose(Rs)
    H_v = H_vec[1:k_last]
    Fr_v = Fr_vec[1:k_last]
    W_m = zeros(Float64, n, k_last)
    Hp_v = zeros(Float64, k_last)
    dU_z = zeros(Float64, n, k_last)
    dV_z = zeros(Float64, n, k_last)

    Psi_m = zeros(Float64, n, k_last)
    for k in 1:k_last
        Psi_m[:, k] .= (Rs[k] * H_v[k]) .* (I_xi * U_m[:, k])
    end

    for k in 1:k_last
        # 2nd-order finite difference wrt R at fixed xi
        local dU_xi_k, dVr_xi_k, dPsi_xi_k, Hp_k
        if k_last == 1
            dU_xi_k = zeros(n); dVr_xi_k = zeros(n); dPsi_xi_k = zeros(n); Hp_k = 0.0
        elseif k == 1
            dr = Rs[2] - Rs[1]
            dU_xi_k = (U_m[:, 2] .- U_m[:, 1]) ./ dr
            dVr_xi_k = (Vr_m[:, 2] .- Vr_m[:, 1]) ./ dr
            dPsi_xi_k = (Psi_m[:, 2] .- Psi_m[:, 1]) ./ dr
            Hp_k = (H_v[2] - H_v[1]) / dr
        elseif k == k_last
            dr = Rs[k] - Rs[k - 1]
            if k >= 3
                dU_xi_k = (1.5 .* U_m[:, k] .- 2.0 .* U_m[:, k - 1] .+ 0.5 .* U_m[:, k - 2]) ./ dr
                dVr_xi_k = (1.5 .* Vr_m[:, k] .- 2.0 .* Vr_m[:, k - 1] .+ 0.5 .* Vr_m[:, k - 2]) ./ dr
                dPsi_xi_k = (1.5 .* Psi_m[:, k] .- 2.0 .* Psi_m[:, k - 1] .+ 0.5 .* Psi_m[:, k - 2]) ./ dr
                Hp_k = (1.5 * H_v[k] - 2.0 * H_v[k - 1] + 0.5 * H_v[k - 2]) / dr
            else
                dU_xi_k = (U_m[:, 2] .- U_m[:, 1]) ./ dr
                dVr_xi_k = (Vr_m[:, 2] .- Vr_m[:, 1]) ./ dr
                dPsi_xi_k = (Psi_m[:, 2] .- Psi_m[:, 1]) ./ dr
                Hp_k = (H_v[2] - H_v[1]) / dr
            end
        else
            dr = Rs[k + 1] - Rs[k - 1]
            dU_xi_k = (U_m[:, k + 1] .- U_m[:, k - 1]) ./ dr
            dVr_xi_k = (Vr_m[:, k + 1] .- Vr_m[:, k - 1]) ./ dr
            dPsi_xi_k = (Psi_m[:, k + 1] .- Psi_m[:, k - 1]) ./ dr
            Hp_k = (H_v[k + 1] - H_v[k - 1]) / dr
        end
        Hp_v[k] = Hp_k
        # Exact vertical velocity W = -(1/R) dPsi/dR|_xi + xi * H'(R) * U
        W_m[:, k] .= -(dPsi_xi_k ./ Rs[k]) .+ (xi .* Hp_k) .* U_m[:, k]
        W_m[1, k] = 0.0
        # Exact constant-zeta radial derivatives: df/dR|_zeta = df/dR|_xi - (xi * H'/H) * df/dxi
        DU_k = D_xi * U_m[:, k]
        DVr_k = D_xi * Vr_m[:, k]
        dU_z[:, k] .= dU_xi_k .- ((xi .* Hp_k ./ H_v[k]) .* DU_k)
        dV_z[:, k] .= dVr_xi_k .- ((xi .* Hp_k ./ H_v[k]) .* DVr_k)
    end

    Hpp_v = zeros(Float64, k_last)
    for k in 1:k_last
        if k_last == 1
            Hpp_v[k] = 0.0
        elseif k == 1
            Hpp_v[k] = (Hp_v[min(2, k_last)] - Hp_v[1]) / max(Rs[min(2, k_last)] - Rs[1], 1e-30)
        elseif k == k_last
            Hpp_v[k] = (Hp_v[k] - Hp_v[k - 1]) / max(Rs[k] - Rs[k - 1], 1e-30)
        else
            Hpp_v[k] = (Hp_v[k + 1] - Hp_v[k - 1]) / max(Rs[k + 1] - Rs[k - 1], 1e-30)
        end
    end

    sol0 = DevelopingFilmSolution(q0f, Ggf, gsf, inlet, N, xi, D_xi, D2_xi, wcc, I_xi,
                                  Rs, H_v, Hp_v, Hpp_v, Fr_v, U_m, Vl_m, Vr_m, W_m,
                                  dU_z, dV_z, jump_detected, R_jump)
    if include_capillary && _dp_cap_vec === nothing && !jump_detected && gsf > 0.0
        sol_cur = sol0
        dp_prev = zeros(Float64, Nr)
        for _ in 1:max(1, n_cap_iter)
            dp_new = _compute_capillary_pressure_grad(sol_cur.R, sol_cur.H, gsf)
            dp_relaxed = 0.6 .* dp_new .+ 0.4 .* dp_prev
            sol_next = solve_developing_film(q0=q0f, R_in=Rin, R_out=Rout, Nr=Nr, N=N,
                                             Gamma_g=Ggf, gamma_s=gsf, inlet=inlet, H_in=H_in,
                                             bl_frac=bl_frac, swirl_in=swirl_in,
                                             include_capillary=false, _dp_cap_vec=dp_relaxed)
            sol_next.jump_detected && break
            diff_H = norm(sol_next.H .- sol_cur.H, Inf)
            sol_cur = sol_next
            dp_prev = dp_relaxed
            diff_H < 1e-8 && break
        end
        return sol_cur
    end
    return sol0
end

"""
    station_to_baseflow(sol::DevelopingFilmSolution, R_query::Real) -> FilmBaseFlow

Extract an interpolated `FilmBaseFlow` at any radial station `R_query` inside `[sol.R[1], sol.R[end]]`,
ready for direct use in `RotatingFilmLST` (both parallel frozen-coefficient LST and slope-consistent
non-parallel LST).
"""
function station_to_baseflow(sol::DevelopingFilmSolution, R_query::Real)
    Rq = Float64(R_query)
    (Rq < sol.R[1] - 1e-8 || Rq > sol.R[end] + 1e-8) &&
        error("R_query=$Rq outside solved domain [$(sol.R[1]), $(sol.R[end])]")
    Rq = clamp(Rq, sol.R[1], sol.R[end])

    # Cubic / linear local interpolation in R
    Nr = length(sol.R)
    idx = clamp(searchsortedlast(sol.R, Rq), 1, max(1, Nr - 1))
    # Use 4-point Lagrange interpolation in R when Nr >= 4
    i0 = clamp(idx - 1, 1, max(1, Nr - 3))
    inds = i0:min(Nr, i0 + 3)
    r_nodes = sol.R[inds]
    w_lag = zeros(Float64, length(inds))
    for a in eachindex(inds)
        num = 1.0; den = 1.0
        for b in eachindex(inds)
            a == b && continue
            num *= (Rq - r_nodes[b])
            den *= (r_nodes[a] - r_nodes[b])
        end
        w_lag[a] = num / den
    end

    Hq = sum(w_lag[a] * sol.H[inds[a]] for a in eachindex(inds))
    Hpq = sum(w_lag[a] * sol.Hp[inds[a]] for a in eachindex(inds))
    Hppq = sum(w_lag[a] * sol.Hpp[inds[a]] for a in eachindex(inds))
    Uq = zeros(Float64, sol.N + 1)
    Vlq = zeros(Float64, sol.N + 1)
    Wq = zeros(Float64, sol.N + 1)
    dUdRq = zeros(Float64, sol.N + 1)
    dVdRq = zeros(Float64, sol.N + 1)
    for a in eachindex(inds)
        k = inds[a]; wa = w_lag[a]
        Uq .+= wa .* sol.U[:, k]
        Vlq .+= wa .* sol.V_lab[:, k]
        Wq .+= wa .* sol.W[:, k]
        dUdRq .+= wa .* sol.dU_dR[:, k]
        dVdRq .+= wa .* sol.dV_dR[:, k]
    end

    F = Uq ./ Rq
    G_lab = Vlq ./ Rq
    G_rot = G_lab .- 1.0
    Dz = sol.D_xi ./ Hq
    Dzz = sol.D2_xi ./ (Hq^2)
    dF = Dz * F
    dG = Dz * G_lab
    dW = Dz * Wq
    d2F_top = (Dzz * F)[end]
    d2G_top = (Dzz * G_lab)[end]
    return FilmBaseFlow(Hq, 1.0 / Hq^2, copy(sol.xi), copy(sol.D_xi),
                        F, G_lab, G_rot, Wq, dF, dG, dW,
                        d2F_top, d2G_top, :developing_film,
                        Hpq, Hppq, dUdRq, dVdRq)
end

end # module
