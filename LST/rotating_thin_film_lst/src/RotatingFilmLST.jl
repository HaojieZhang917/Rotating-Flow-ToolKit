"""
RotatingFilmLST.jl
==================

Full 3D cylindrical linear stability solver for thin liquid films on a rotating disk,
bridging the large-Ekman lubrication/Kapitza limit (`H = h_0/delta << 1`) and the
small-Ekman classical von Karman boundary-layer limit (`H = h_0/delta >> 1`).

Nondimensionalization (Ekman units):
  - Length:      delta = sqrt(nu / Omega)
  - Time:        1 / Omega
  - Velocity:    Omega * delta
  - Pressure:    rho * Omega^2 * delta^2 = rho * nu * Omega
  - Film depth:  H = h_0 / delta = E^(-1/2),  where E = nu / (Omega * h_0^2)
  - Radius:      R = r* / delta
  - Surface ten: gamma_s = sigma / (rho * nu^(3/2) * Omega^(1/2))
  - Gravity:     Gamma_g = g / (Omega^2 * delta)

Discretization:
  P_N - P_{N-2} Chebyshev-Gauss-Lobatto collocation on xi = zeta / H in [0, 1]
  (xi[1] = 0 disk wall, xi[N+1] = 1 mean free surface), augmented with free-surface
  displacement eta_hat: total state dimension M = 4N + 3.

Perturbation ansatz (co-rotating disk frame):
  q'(r, theta, zeta, t) = q_hat(zeta) * exp(i * (alpha * r + n_theta * theta - omega * t))
  with beta = n_theta / R, lab-frame frequency omega_lab = omega + n_theta.
"""
module RotatingFilmLST

using LinearAlgebra

export FilmBaseFlow,
       cheb01, interior_diff_01, p_top_weights, bary_interp,
       cc_weights_01, cum_integ_01,
       baseflow_ekman_film, baseflow_nusselt_parabolic, baseflow_vonkarman_film,
       sample_film_base,
       assemble_temporal_pencil, solve_temporal_raw, solve_temporal_clean,
       solve_temporal_flat_lid, temporal_group_velocity,
       assemble_spatial_pencil, solve_spatial_spectrum, refine_spatial_mode,
       classify_eigenmode, modal_energy_budget

# ---------------------------------------------------------------------------
# 1. Chebyshev grids & P_N - P_{N-2} differential / extrapolation operators
# ---------------------------------------------------------------------------

"""
    cheb01(N::Int) -> (xi, D, D2)

Chebyshev-Gauss-Lobatto grid on [0, 1] with `xi[1] = 0` (wall) and `xi[N+1] = 1`
(free surface), together with first and second differentiation matrices wrt `xi`.
"""
function cheb01(N::Int)
    N >= 4 || error("N must be >= 4")
    x = -cos.(range(0, π; length=N + 1))
    c = [2.0; ones(N - 1); 2.0] .* (-1.0) .^ (0:N)
    X = repeat(x, 1, N + 1)
    dX = X - X'
    Dx = (c * (1.0 ./ c)') ./ (dX + I)
    Dx .-= Diagonal(vec(sum(Dx, dims=2)))
    xi = (x .+ 1.0) ./ 2.0
    D = 2.0 .* Dx
    return xi, Matrix(D), Matrix(D * D)
end

"""
    interior_diff_01(N::Int) -> Matrix{Float64}

(N-1) x (N-1) differentiation matrix `d/dxi` on the interior CGL nodes `2:N`
for a degree `N-2` polynomial (P_N - P_{N-2} pressure space).
"""
function interior_diff_01(N::Int)
    x = -cos.((1:N-1) .* (π / N))
    w = [(-1.0)^j * sin(j * π / N)^2 for j in 1:N-1]
    m = N - 1
    Dx = zeros(Float64, m, m)
    for i in 1:m, j in 1:m
        i == j && continue
        Dx[i, j] = (w[j] / w[i]) / (x[i] - x[j])
    end
    for i in 1:m
        Dx[i, i] = -sum(Dx[i, :])
    end
    return 2.0 .* Dx
end

"""
    p_top_weights(N::Int) -> Vector{Float64}

Exact barycentric extrapolation weights `e_top` of length `N-1` evaluating
`p(xi = 1) = dot(e_top, p[2:N])` for any polynomial `p` of degree <= N-2.
"""
function p_top_weights(N::Int)
    x = -cos.((1:N-1) .* (π / N))
    w = [(-1.0)^j * sin(j * π / N)^2 for j in 1:N-1]
    raw = w ./ (1.0 .- x)
    return raw ./ sum(raw)
end

"""Barycentric interpolation from CGL grid `xi` on [0, 1]."""
function bary_interp(xi::AbstractVector, f::AbstractVector, xq::Real)
    N = length(xi) - 1
    num = zero(eltype(f))
    den = 0.0
    @inbounds for j in 0:N
        d = xq - xi[j + 1]
        abs(d) < 1e-14 && return f[j + 1]
        w = (-1.0)^j * (j == 0 || j == N ? 0.5 : 1.0) / d
        num += w * f[j + 1]
        den += w
    end
    return num / den
end

"""
    cc_weights_01(N::Int) -> Vector{Float64}

Exact Clenshaw-Curtis quadrature weights on `[0, 1]` for the `N+1` CGL nodes of `cheb01(N)`.
"""
function cc_weights_01(N::Int)
    w = zeros(Float64, N + 1)
    for j in 0:N
        cj = (j == 0 || j == N) ? 0.5 : 1.0
        acc = 0.0
        for k in 0:div(N, 2)
            bk = (k == 0 || 2 * k == N) ? 1.0 : 2.0
            acc += bk / (1.0 - 4.0 * k^2) * cos(2.0 * k * j * π / N)
        end
        w[j + 1] = (cj / N) * acc
    end
    return w
end

"""
    cum_integ_01(N::Int) -> Matrix{Float64}

Exact spectral cumulative integration matrix `I_xi` of size `(N+1) x (N+1)` on `cheb01(N)`
such that `(I_xi * f)[i] = int_0^{xi[i]} f(t) dt` to machine precision for all polynomials
of degree `<= N`, and `I_xi[end, :] == cc_weights_01(N)`.
"""
function cum_integ_01(N::Int)
    xi, _, _ = cheb01(N)
    wcc = cc_weights_01(N)
    Imat = zeros(Float64, N + 1, N + 1)
    bw = [(-1.0)^j * (j == 0 || j == N ? 0.5 : 1.0) for j in 0:N]
    for i in 2:(N + 1)
        x_end = xi[i]
        if i == N + 1
            Imat[i, :] .= wcc
            continue
        end
        for k in 1:(N + 1)
            xq = x_end * xi[k]
            wk = x_end * wcc[k]
            hit = 0
            for j in 1:(N + 1)
                if abs(xq - xi[j]) < 1e-14
                    hit = j
                    break
                end
            end
            if hit > 0
                Imat[i, hit] += wk
            else
                invs = [bw[j] / (xq - xi[j]) for j in 1:(N + 1)]
                s = sum(invs)
                for j in 1:(N + 1)
                    Imat[i, j] += wk * (invs[j] / s)
                end
            end
        end
    end
    return Imat
end

# ---------------------------------------------------------------------------
# 2. Base-flow models (Ekman dimensionless units)
# ---------------------------------------------------------------------------

struct FilmBaseFlow
    H::Float64
    E::Float64
    z_xi::Vector{Float64}
    D_xi::Matrix{Float64}
    F::Vector{Float64}
    G_lab::Vector{Float64}
    G_rot::Vector{Float64}
    W::Vector{Float64}
    dF::Vector{Float64}
    dG::Vector{Float64}
    dW::Vector{Float64}
    d2F_top::Float64
    d2G_top::Float64
    model::Symbol
    Hp::Float64
    Hpp::Float64
    dU_dR::Vector{Float64}
    dV_dR::Vector{Float64}
end

function FilmBaseFlow(H::Float64, E::Float64, z_xi::Vector{Float64}, D_xi::Matrix{Float64},
                      F::Vector{Float64}, G_lab::Vector{Float64}, G_rot::Vector{Float64},
                      W::Vector{Float64}, dF::Vector{Float64}, dG::Vector{Float64},
                      dW::Vector{Float64}, d2F_top::Float64, d2G_top::Float64, model::Symbol,
                      Hp::Float64, dU_dR::Vector{Float64}, dV_dR::Vector{Float64})
    return FilmBaseFlow(H, E, z_xi, D_xi, F, G_lab, G_rot, W, dF, dG, dW,
                        d2F_top, d2G_top, model, Hp, 0.0, dU_dR, dV_dR)
end

function FilmBaseFlow(H::Float64, E::Float64, z_xi::Vector{Float64}, D_xi::Matrix{Float64},
                      F::Vector{Float64}, G_lab::Vector{Float64}, G_rot::Vector{Float64},
                      W::Vector{Float64}, dF::Vector{Float64}, dG::Vector{Float64},
                      dW::Vector{Float64}, d2F_top::Float64, d2G_top::Float64, model::Symbol)
    return FilmBaseFlow(H, E, z_xi, D_xi, F, G_lab, G_rot, W, dF, dG, dW,
                        d2F_top, d2G_top, model, 0.0, 0.0, copy(F), copy(G_rot))
end

"""
    baseflow_ekman_film(H; N=100) -> FilmBaseFlow

Exact analytical parallel Ekman rotating-film base flow (Charwat et al. 1972;
Sisoev & Shkadov 1987, 1990) valid for all H = E^(-1/2) > 0:
  F(zeta) + i G_rot(zeta) = -(i/2) * (1 - cosh((1+i)(H - zeta)) / cosh((1+i)H)),  W = 0.
"""
function baseflow_ekman_film(H::Real; N::Int=100)
    Hf = Float64(H)
    Hf > 0 || error("H must be > 0")
    xi, D_xi, _ = cheb01(N)
    zeta = Hf .* xi
    lam = 1.0 + 1.0im
    denom = cosh(lam * Hf)
    Phi = (-0.5im) .* (1.0 .- cosh.(lam .* (Hf .- zeta)) ./ denom)
    # dPhi/dzeta = (-i/2) * (1+i) * sinh((1+i)(H-zeta)) / cosh((1+i)H)
    # (chain-rule minus sign from d(H - zeta)/dzeta = -1; at zeta=0, dF/dzeta -> +H > 0)
    dPhi = (-0.5im * lam) .* sinh.(lam .* (Hf .- zeta)) ./ denom
    d2Phi_top = -1.0 / denom
    F = real.(Phi)
    G_rot = imag.(Phi)
    G_lab = 1.0 .+ G_rot
    W = zeros(Float64, N + 1)
    dF = real.(dPhi)
    dG = imag.(dPhi)
    dW = zeros(Float64, N + 1)
    return FilmBaseFlow(Hf, 1.0 / Hf^2, xi, D_xi, F, G_lab, G_rot, W,
                        dF, dG, dW, real(d2Phi_top), imag(d2Phi_top), :ekman_film)
end

"""
    baseflow_nusselt_parabolic(H; N=100, include_quartic_coriolis=false) -> FilmBaseFlow

Classical lubrication / Shkadov semi-parabolic radial velocity profile:
  F(zeta) = 0.5 * zeta * (2H - zeta),  W = 0,
and optionally the leading O(H^4) Coriolis azimuthal slip G_rot(zeta).
"""
function baseflow_nusselt_parabolic(H::Real; N::Int=100, include_quartic_coriolis::Bool=false)
    Hf = Float64(H)
    Hf > 0 || error("H must be > 0")
    xi, D_xi, _ = cheb01(N)
    zeta = Hf .* xi
    F = 0.5 .* zeta .* (2.0 * Hf .- zeta)
    dF = Hf .- zeta
    d2F_top = -1.0
    if include_quartic_coriolis
        G_rot = -(Hf^4 / 12.0) .* xi .* (8.0 .- 4.0 .* xi .^ 2 .+ xi .^ 3)
        dG = -(Hf^3 / 12.0) .* (8.0 .- 12.0 .* xi .^ 2 .+ 4.0 .* xi .^ 3)
        # d2G/dzeta2|_{xi=1} = -(H^2/12)*(-24 + 12) = +H^2
        d2G_top = Hf^2
    else
        G_rot = zeros(Float64, N + 1)
        dG = zeros(Float64, N + 1)
        d2G_top = 0.0
    end
    G_lab = 1.0 .+ G_rot
    W = zeros(Float64, N + 1)
    dW = zeros(Float64, N + 1)
    return FilmBaseFlow(Hf, 1.0 / Hf^2, xi, D_xi, F, G_lab, G_rot, W,
                        dF, dG, dW, d2F_top, d2G_top, :nusselt_parabolic)
end

function _solve_vk_film_newton(H::Float64, xi::Vector{Float64}, D::Matrix{Float64}, D2::Matrix{Float64},
                               F0::Vector{Float64}, Gl0::Vector{Float64}, W0::Vector{Float64};
                               tol::Float64=1e-12, maxit::Int=60)
    n = length(xi)
    F = copy(F0)
    Gl = copy(Gl0)
    W = copy(W0)
    Dz = D ./ H
    Dzz = D2 ./ (H^2)
    iF = 1:n
    iG = n+1:2n
    iW = 2n+1:3n

    res = Inf
    scale_ode = min(1.0, H^2)
    for _ in 1:maxit
        DF = Dz * F; DG = Dz * Gl; DW = Dz * W
        D2F = Dzz * F; D2G = Dzz * Gl
        r = zeros(Float64, 3n)
        J = zeros(Float64, 3n, 3n)

        # F: wall Dirichlet (row 1), interior ODE (2:n-1), top stress-free DF(H)=0 (row n)
        r[1] = F[1]
        J[1, iF[1]] = 1.0
        for i in 2:n-1
            r[i] = scale_ode * (D2F[i] - W[i] * DF[i] + Gl[i]^2 - F[i]^2)
            J[i, iF] .= scale_ode .* (Dzz[i, :] .- W[i] .* Dz[i, :])
            J[i, iF[i]] -= scale_ode * 2.0 * F[i]
            J[i, iG[i]] = scale_ode * 2.0 * Gl[i]
            J[i, iW[i]] = -scale_ode * DF[i]
        end
        r[n] = DF[n]
        J[n, iF] .= Dz[n, :]

        # G_lab: wall Dirichlet G(0)=1 (row n+1), interior ODE (2:n-1), top stress-free DG(H)=0 (row 2n)
        r[n + 1] = Gl[1] - 1.0
        J[n + 1, iG[1]] = 1.0
        for i in 2:n-1
            row = n + i
            r[row] = scale_ode * (D2G[i] - W[i] * DG[i] - 2.0 * F[i] * Gl[i])
            J[row, iG] .= scale_ode .* (Dzz[i, :] .- W[i] .* Dz[i, :])
            J[row, iG[i]] -= scale_ode * 2.0 * F[i]
            J[row, iF[i]] = -scale_ode * 2.0 * Gl[i]
            J[row, iW[i]] = -scale_ode * DG[i]
        end
        r[2n] = DG[n]
        J[2n, iG] .= Dz[n, :]

        # Continuity: W(0)=0 (row 2n+1), DW + 2F = 0 on 2:n
        r[2n + 1] = W[1]
        J[2n + 1, iW[1]] = 1.0
        for i in 2:n
            row = 2n + i
            r[row] = DW[i] + 2.0 * F[i]
            J[row, iW] .= Dz[i, :]
            J[row, iF[i]] = 2.0
        end

        res = norm(r, Inf)
        res < tol && break
        dx = J \ (-r)
        F .+= dx[iF]
        Gl .+= dx[iG]
        W .+= dx[iW]
        (res < 1e-6 && norm(dx, Inf) < 1e-12) && break
    end
    res < 1e-5 || error("baseflow_vonkarman_film Newton did not converge at H=$H (res=$res)")
    return F, Gl, W
end

"""
    baseflow_vonkarman_film(H; N=120, tol=1e-12) -> FilmBaseFlow

Exact nonlinear 3D Navier-Stokes finite-depth free-surface similarity base flow
bridging the Nusselt-Ekman thin film (`H << 1`) and the classical von Karman
boundary layer (`H >> 1`):
  F'' - W F' + G_lab^2 - F^2 = 0,
  G_lab'' - W G_lab' - 2 F G_lab = 0,
  W' + 2 F = 0,
with F(0)=0, G_lab(0)=1, W(0)=0, F'(H)=0, G_lab'(H)=0.
Uses automatic geometric continuation in `H` for `H > 2.5`.
"""
function baseflow_vonkarman_film(H::Real; N::Int=120, tol::Float64=1e-12)
    Hf = Float64(H)
    Hf > 0 || error("H must be > 0")
    xi, D_xi, D2_xi = cheb01(N)

    if Hf <= 2.5
        ek = baseflow_ekman_film(Hf; N=N)
        F, Gl, W = _solve_vk_film_newton(Hf, xi, D_xi, D2_xi, ek.F, ek.G_lab, ek.W; tol=tol)
    else
        # Continuation from H_cur = 2.0 up to Hf
        ek = baseflow_ekman_film(2.0; N=N)
        F, Gl, W = _solve_vk_film_newton(2.0, xi, D_xi, D2_xi, ek.F, ek.G_lab, ek.W; tol=tol)
        H_cur = 2.0
        while H_cur < Hf
            H_next = min(Hf, H_cur * 1.4)
            # Rescale W gently as H grows; F and G_lab keep their shape on [0,1]
            F, Gl, W = _solve_vk_film_newton(H_next, xi, D_xi, D2_xi, F, Gl, W; tol=tol)
            H_cur = H_next
        end
    end

    Dz = D_xi ./ Hf
    dF = Dz * F
    dG = Dz * Gl
    dW = Dz * W
    G_rot = Gl .- 1.0
    # From ODE at xi = 1 (F'(H) = G'(H) = 0):
    d2F_top = F[end]^2 - Gl[end]^2
    d2G_top = 2.0 * F[end] * Gl[end]
    return FilmBaseFlow(Hf, 1.0 / Hf^2, xi, D_xi, F, Gl, G_rot, W,
                        dF, dG, dW, d2F_top, d2G_top, :vonkarman_film)
end

"""
    sample_film_base(bf::FilmBaseFlow, N::Int) -> FilmBaseFlow

Resample `bf` onto a CGL grid of order `N` (analytic if `:ekman_film` or
`:nusselt_parabolic`; barycentric spectral interpolation if `:vonkarman_film`).
"""
function sample_film_base(bf::FilmBaseFlow, N::Int)
    N == length(bf.z_xi) - 1 && return bf
    if bf.model == :ekman_film
        return baseflow_ekman_film(bf.H; N=N)
    elseif bf.model == :nusselt_parabolic
        has_cor = maximum(abs, bf.G_rot) > 0
        return baseflow_nusselt_parabolic(bf.H; N=N, include_quartic_coriolis=has_cor)
    end
    xi, D_xi, _ = cheb01(N)
    F = [bary_interp(bf.z_xi, bf.F, x) for x in xi]
    Gl = [bary_interp(bf.z_xi, bf.G_lab, x) for x in xi]
    W = [bary_interp(bf.z_xi, bf.W, x) for x in xi]
    dU_dR = [bary_interp(bf.z_xi, bf.dU_dR, x) for x in xi]
    dV_dR = [bary_interp(bf.z_xi, bf.dV_dR, x) for x in xi]
    Dz = D_xi ./ bf.H
    dF = Dz * F
    dG = Dz * Gl
    dW = Dz * W
    G_rot = Gl .- 1.0
    if bf.model == :vonkarman_film
        d2F_top = F[end]^2 - Gl[end]^2
        d2G_top = 2.0 * F[end] * Gl[end]
    else
        Dzz = Dz * Dz
        d2F_top = (Dzz * F)[end]
        d2G_top = (Dzz * Gl)[end]
    end
    return FilmBaseFlow(bf.H, bf.E, xi, D_xi, F, Gl, G_rot, W,
                        dF, dG, dW, d2F_top, d2G_top, bf.model,
                        bf.Hp, bf.Hpp, dU_dR, dV_dR)
end

# ---------------------------------------------------------------------------
# 3. Full 3D Cylindrical Free-Surface Linearized Operator (M = 4N + 3)
# ---------------------------------------------------------------------------

"""
    assemble_spatial_pencil(bf_in::FilmBaseFlow; R, omega, n_theta=0, beta=nothing,
                            gamma_s=0.0, Gamma_g=0.0, N=60, sigma=0.0,
                            include_W_base=nothing, nonparallel_strain=false,
                            convective_curvature=true, viscous_curvature=false,
                            coriolis=true)

Assemble the quadratic spatial eigenvalue pencil `(L0 + alpha L1 + alpha^2 L2) q = 0`
in the co-rotating disk frame with `M = 4N + 3` unknowns `[u; v; w; p_int; eta]`.
"""
function assemble_spatial_pencil(bf_in::FilmBaseFlow;
                                 R::Real,
                                 omega::Number=0.0,
                                 n_theta::Real=0.0,
                                 beta::Union{Nothing,Real}=nothing,
                                 gamma_s::Real=0.0,
                                 Gamma_g::Real=0.0,
                                 N::Int=60,
                                 sigma::Real=0.0,
                                 include_W_base::Union{Nothing,Bool}=nothing,
                                 nonparallel_strain::Bool=false,
                                 convective_curvature::Bool=true,
                                 viscous_curvature::Bool=false,
                                 coriolis::Bool=true,
                                 flat_lid::Bool=false,
                                 yih_curvature::Bool=true,
                                 condensation_bc::Bool=false,
                                 vapor_recoil::Real=0.0)
    bf = sample_film_base(bf_in, N)
    H = bf.H
    Rf = Float64(R)
    betaf = beta === nothing ? Float64(n_theta) / Rf : Float64(beta)
    gs = Float64(gamma_s)
    Gg = Float64(Gamma_g)
    om = ComplexF64(omega) + im * Float64(sigma)

    chi_W = (include_W_base === nothing ? (bf.model == :vonkarman_film) : include_W_base) ? 1.0 : 0.0
    chi_np = nonparallel_strain ? 1.0 : 0.0
    chi_c = convective_curvature ? 1.0 : 0.0
    chi_v = viscous_curvature ? 1.0 : 0.0
    chi_cor = coriolis ? 1.0 : 0.0
    chi_yih = yih_curvature ? 1.0 : 0.0
    chi_cond = condensation_bc ? 1.0 : 0.0
    Rv_rec = Float64(vapor_recoil)

    n = N + 1
    np = N - 1
    M = 4 * N + 3
    Dz = bf.D_xi ./ H
    Dzz = Dz * Dz
    Dpz = interior_diff_01(N) ./ H
    etop = p_top_weights(N)

    iu = 1:n
    iv = n+1:2n
    iw = 2n+1:3n
    ip = 3n+1:4n-2
    ieta = 4n - 1  # == 4N + 3

    L0 = zeros(ComplexF64, M, M)
    L1 = zeros(ComplexF64, M, M)
    L2 = zeros(ComplexF64, M, M)
    B_time = zeros(ComplexF64, M, M)  # coefficient of (-i*omega) in the raw operator

    row = 0
    F = bf.F; Gl = bf.G_lab; Gr = bf.G_rot
    dF = bf.dF; dG = bf.dG
    W_eff = if bf.model == :developing_film
        (chi_W > 0.0 && nonparallel_strain) ? (bf.W .- (bf.z_xi .* bf.Hp .* Rf) .* F) : zeros(Float64, n)
    else
        chi_W .* bf.W
    end
    dW_z = if bf.model == :developing_film
        (chi_W > 0.0 && nonparallel_strain) ? bf.dW : zeros(Float64, n)
    else
        chi_W .* bf.dW
    end

    # 1) Interior r-momentum (rows 1 .. N-1)
    for i in 2:N
        row += 1
        adv_0 = -im * om + im * betaf * Rf * Gr[i]
        dUr_term = if bf.model == :developing_film
            nonparallel_strain ? bf.dU_dR[i] : 0.0
        else
            chi_c * F[i]
        end
        L0[row, iu[i]] += adv_0 + dUr_term + betaf^2 + chi_v / Rf^2
        L0[row, iu] .+= W_eff[i] .* Dz[i, :] .- Dzz[i, :]
        L0[row, iv[i]] += -2.0 * chi_cor * Gl[i] + chi_v * (2.0im * betaf / Rf)
        L0[row, iw[i]] += Rf * dF[i]

        L1[row, iu[i]] += im * Rf * F[i] - chi_v * (im / Rf)
        L1[row, ip[i - 1]] += im

        L2[row, iu[i]] += 1.0
        B_time[row, iu[i]] = 1.0
    end

    # 2) Interior theta-momentum
    for i in 2:N
        row += 1
        adv_0 = -im * om + im * betaf * Rf * Gr[i]
        L0[row, iv[i]] += adv_0 + chi_c * F[i] + betaf^2 + chi_v / Rf^2
        L0[row, iv] .+= W_eff[i] .* Dz[i, :] .- Dzz[i, :]
        cor_v_term = (bf.model == :developing_film && nonparallel_strain) ?
                     (bf.dV_dR[i] + Gr[i] + 2.0 * chi_cor) : (2.0 * chi_cor * Gl[i])
        L0[row, iu[i]] += cor_v_term - chi_v * (2.0im * betaf / Rf)
        L0[row, iw[i]] += Rf * dG[i]
        L0[row, ip[i - 1]] += im * betaf

        L1[row, iv[i]] += im * Rf * F[i] - chi_v * (im / Rf)

        L2[row, iv[i]] += 1.0
        B_time[row, iv[i]] = 1.0
    end

    # 3) Interior zeta-momentum
    for i in 2:N
        row += 1
        adv_0 = -im * om + im * betaf * Rf * Gr[i]
        L0[row, iw[i]] += adv_0 + dW_z[i] + betaf^2
        L0[row, iw] .+= W_eff[i] .* Dz[i, :] .- Dzz[i, :]
        L0[row, ip] .+= Dpz[i - 1, :]

        L1[row, iw[i]] += im * Rf * F[i] - chi_v * (im / Rf)

        L2[row, iw[i]] += 1.0
        B_time[row, iw[i]] = 1.0
    end

    # 4) Interior continuity
    for i in 2:N
        row += 1
        L0[row, iu[i]] += chi_c / Rf
        L0[row, iv[i]] += im * betaf
        L0[row, iw] .+= Dz[i, :]

        L1[row, iu[i]] += im
    end

    # 5) Disk wall no-slip (xi = 0, i = 1)
    row += 1; L0[row, iu[1]] = 1.0
    row += 1; L0[row, iv[1]] = 1.0
    row += 1; L0[row, iw[1]] = 1.0

    if flat_lid
        # Non-deformable stress-free lid control limit (gamma_s -> inf, eta == 0)
        # 6) Impermeability w(H) = 0 (xi = 1, i = n)
        row += 1
        L0[row, iw[n]] = -1.0

        # 7) Stress-free radial shear du/dzeta(H) = 0
        row += 1
        L0[row, iu] .= Dz[n, :]

        # 8) Stress-free azimuthal shear dv/dzeta(H) = 0
        row += 1
        L0[row, iv] .= Dz[n, :]

        # 9) Zero surface displacement algebraic constraint eta = 0
        row += 1
        L0[row, ieta] = 1.0
    else
        # 6) Free-surface kinematic BC (xi = 1, i = n), with optional conduction-limited condensation feedback |W(H)|/H
        row += 1
        L0[row, ieta] = -im * om + im * betaf * Rf * Gr[n] - chi_np * bf.dW[n] + chi_cond * (abs(bf.W[n]) / H)
        L0[row, iu[n]] = chi_np * bf.Hp
        L0[row, iw[n]] = -1.0
        L1[row, ieta] = im * Rf * F[n]
        B_time[row, ieta] = 1.0

        # 7) Free-surface radial tangential stress BC (xi = 1, i = n)
        row += 1
        L0[row, iu] .= Dz[n, :]
        if chi_np > 0.0 && bf.Hp != 0.0
            L0[row, iw] .+= (bf.Hp) .* Dz[n, :]
        end
        dUr_top = (bf.model == :developing_film) ? bf.dU_dR[n] : F[n]
        dVr_top = (bf.model == :developing_film) ? bf.dV_dR[n] : Gr[n]
        L0[row, ieta] = chi_yih * Rf * bf.d2F_top - im * betaf * chi_np * (dVr_top - Gr[n])
        L1[row, iu[n]] = -2.0im * chi_np * bf.Hp
        L1[row, iw[n]] = im
        L1[row, ieta] = -im * chi_np * (4.0 * dUr_top + 2.0 * F[n])

        # 8) Free-surface azimuthal tangential stress BC (xi = 1, i = n)
        row += 1
        L0[row, iv] .= Dz[n, :]
        L0[row, iu[n]] = -im * betaf * chi_np * bf.Hp
        L0[row, iv[n]] += chi_np * bf.Hp / Rf
        L0[row, iw[n]] = im * betaf
        L0[row, ieta] = chi_yih * Rf * bf.d2G_top - 2.0im * betaf * chi_np * (F[n] - bf.dW[n])
        L1[row, iv[n]] = -im * chi_np * bf.Hp
        L1[row, ieta] = -im * chi_np * (dVr_top - Gr[n])

        # 9) Free-surface normal stress jump BC (xi = 1, i = n), with optional phase-change vapor recoil Rv_rec
        row += 1
        L0[row, ip] .= etop
        L0[row, iw] .= -2.0 .* Dz[n, :]
        L0[row, ieta] = -(Gg - Rv_rec + gs * betaf^2)
        L2[row, ieta] = -gs
    end

    @assert row == M
    return (L0=L0, L1=L1, L2=L2, B_time=B_time,
            bf=bf, H=H, E=bf.E, R=Rf, beta=betaf, n_theta=betaf * Rf,
            omega=omega, gamma_s=gs, Gamma_g=Gg, N=N, n=n, M=M,
            iu=iu, iv=iv, iw=iw, ip=ip, ieta=ieta, Dz=Dz, etop=etop,
            flat_lid=flat_lid, yih_curvature=yih_curvature,
            convective_curvature=convective_curvature,
            include_W_base=(chi_W > 0.0), nonparallel_strain=nonparallel_strain,
            coriolis=coriolis)
end

"""
    assemble_temporal_pencil(bf_in::FilmBaseFlow; R, alpha, n_theta=0, beta=nothing,
                             gamma_s=0.0, Gamma_g=0.0, N=60, kwargs...)

Assemble generalized eigenvalue problem `A * q = omega * B * q` at given complex/real `alpha`.
"""
function assemble_temporal_pencil(bf_in::FilmBaseFlow;
                                  R::Real,
                                  alpha::Number,
                                  n_theta::Real=0.0,
                                  beta::Union{Nothing,Real}=nothing,
                                  gamma_s::Real=0.0,
                                  Gamma_g::Real=0.0,
                                  N::Int=60,
                                  kwargs...)
    op = assemble_spatial_pencil(bf_in; R=R, omega=0.0, n_theta=n_theta, beta=beta,
                                 gamma_s=gamma_s, Gamma_g=Gamma_g, N=N, kwargs...)
    al = ComplexF64(alpha)
    A = op.L0 .+ al .* op.L1 .+ (al^2) .* op.L2
    # Since raw equation is (-i*omega*B_time + A) * q = 0  <=>  A * q = omega * (i * B_time) * q
    B = im .* op.B_time
    return (A=A, B=B, op=op, alpha=al)
end

"""Solve `A * q = omega * B * q` and keep finite eigenvalues inside `max_abs_omega`."""
function solve_temporal_raw(tp; max_abs_omega::Real=1e5)
    E = eigen(tp.A, tp.B)
    vals = ComplexF64.(E.values)
    vecs = ComplexF64.(E.vectors)
    ids = findall(i -> isfinite(real(vals[i])) && isfinite(imag(vals[i])) &&
                       abs(vals[i]) <= max_abs_omega, eachindex(vals))
    sort!(ids, by=i -> -imag(vals[i]))
    return [(omega=vals[i], vector=vecs[:, i]) for i in ids]
end

"""
    solve_temporal_clean(bf; R, alpha, n_theta=0, beta=nothing, gamma_s=0.0, Gamma_g=0.0,
                         N1=44, N2=60, tol_match=1e-4, max_abs_omega=1e4, kwargs...)

Two-grid spectral filter for temporal eigenvalues: solves at `N1` and `N2`, matches
eigenvalues across resolutions, and returns only physically converged modes sorted by
decreasing temporal growth rate `imag(omega)`.
"""
function solve_temporal_clean(bf::FilmBaseFlow;
                              R::Real,
                              alpha::Number,
                              n_theta::Real=0.0,
                              beta::Union{Nothing,Real}=nothing,
                              gamma_s::Real=0.0,
                              Gamma_g::Real=0.0,
                              N1::Int=44,
                              N2::Int=60,
                              tol_match::Real=1e-4,
                              max_abs_omega::Real=1e4,
                              kwargs...)
    tp1 = assemble_temporal_pencil(bf; R=R, alpha=alpha, n_theta=n_theta, beta=beta,
                                   gamma_s=gamma_s, Gamma_g=Gamma_g, N=N1, kwargs...)
    tp2 = assemble_temporal_pencil(bf; R=R, alpha=alpha, n_theta=n_theta, beta=beta,
                                   gamma_s=gamma_s, Gamma_g=Gamma_g, N=N2, kwargs...)
    m1 = solve_temporal_raw(tp1; max_abs_omega=max_abs_omega)
    m2 = solve_temporal_raw(tp2; max_abs_omega=max_abs_omega)
    w1 = [m.omega for m in m1]
    clean = NamedTuple[]
    used = falses(length(w1))
    for m in m2
        isempty(w1) && break
        best_j = 0
        best_d = Inf
        for j in eachindex(w1)
            used[j] && continue
            d = abs(m.omega - w1[j]) / max(1.0, abs(m.omega))
            if d < best_d
                best_d = d
                best_j = j
            end
        end
        if best_j > 0 && best_d < tol_match
            used[best_j] = true
            cls = classify_eigenmode(tp2.op, m.vector)
            push!(clean, (omega=m.omega, vector=m.vector, drift=best_d,
                          kind=cls.kind, eta_ratio=cls.eta_ratio, rw_top=cls.rw_top,
                          z_peak_xi=cls.z_peak_xi, op=tp2.op))
        end
    end
    sort!(clean, by=m -> -imag(m.omega))
    return clean
end

"""
    solve_temporal_flat_lid(bf::FilmBaseFlow; kwargs...)

Convenience wrapper solving the non-deformable stress-free lid control problem (`eta == 0`).
"""
solve_temporal_flat_lid(bf::FilmBaseFlow; kwargs...) = solve_temporal_clean(bf; flat_lid=true, kwargs...)

"""
    temporal_group_velocity(bf::FilmBaseFlow; R, alpha, n_theta=0.0, beta=nothing,
                            gamma_s=0.0, Gamma_g=0.0, N=52, target_omega=nothing, kwargs...)

Compute `(omega, cg, vec, op)` where `cg = d(omega)/d(alpha)` via exact adjoint
first-order eigenvalue sensitivity for the mode closest to `target_omega` (or the
most unstable clean mode if `target_omega === nothing`).
"""
function temporal_group_velocity(bf::FilmBaseFlow;
                                 R::Real,
                                 alpha::Number,
                                 n_theta::Real=0.0,
                                 beta::Union{Nothing,Real}=nothing,
                                 gamma_s::Real=0.0,
                                 Gamma_g::Real=0.0,
                                 N::Int=52,
                                 target_omega::Union{Nothing,Number}=nothing,
                                 kwargs...)
    tp = assemble_temporal_pencil(bf; R=R, alpha=alpha, n_theta=n_theta, beta=beta,
                                  gamma_s=gamma_s, Gamma_g=Gamma_g, N=N, kwargs...)
    if target_omega === nothing
        clean = solve_temporal_clean(bf; R=R, alpha=alpha, n_theta=n_theta, beta=beta,
                                     gamma_s=gamma_s, Gamma_g=Gamma_g, N1=max(32, N - 12), N2=N,
                                     kwargs...)
        om = clean[1].omega
    else
        ms = solve_temporal_raw(tp; max_abs_omega=1e4)
        tgt = ComplexF64(target_omega)
        om = ms[argmin([abs(m.omega - tgt) for m in ms])].omega
    end
    al = ComplexF64(alpha)
    Mmat = tp.A .- om .* tp.B
    F = svd(Mmat)
    v = Vector{ComplexF64}(F.V[:, end])
    u = Vector{ComplexF64}(F.U[:, end])
    denom = dot(u, tp.B * v)
    dA_dal = tp.op.L1 .+ (2.0 * al) .* tp.op.L2
    cg = dot(u, dA_dal * v) / denom
    return (omega=om, cg=cg, vec=v, op=tp.op)
end

"""
    solve_spatial_spectrum(op; shift=0.3+0im, maxabs=15.0)

Solve the quadratic spatial pencil `(L0 + alpha L1 + alpha^2 L2) q = 0` via
companion linearization. Returns modes sorted by distance to `shift`.
"""
function solve_spatial_spectrum(op; shift::Number=0.3+0im, maxabs::Real=15.0)
    m = op.M
    Id = Matrix{ComplexF64}(I, m, m)
    Z = zeros(ComplexF64, m, m)
    E = eigen([-op.L1 -op.L0; Id Z], [op.L2 Z; Z Id])
    vals = ComplexF64.(E.values)
    vecs = ComplexF64.(E.vectors)
    sh = ComplexF64(shift)
    ids = [i for i in eachindex(vals) if isfinite(real(vals[i])) && isfinite(imag(vals[i])) && abs(vals[i]) < maxabs]
    sort!(ids, by=i -> abs(vals[i] - sh))
    return [(alpha=vals[i], vector=vecs[m+1:2m, i]) for i in ids]
end

"""
    refine_spatial_mode(op, alpha0; tol=1e-12, maxit=15) -> (alpha, vector)

Newton / inverse-iteration refinement of a spatial eigenvalue `alpha` on `op`.
"""
function refine_spatial_mode(op, alpha0::Number; tol::Real=1e-12, maxit::Int=15)
    a = ComplexF64(alpha0)
    L0, L1, L2 = op.L0, op.L1, op.L2
    M = op.M
    # Initialize right and left eigenvectors from SVD at alpha0
    P0 = L0 .+ a .* L1 .+ (a^2) .* L2
    F0 = svd(P0)
    v = Vector{ComplexF64}(F0.V[:, end])
    u = Vector{ComplexF64}(conj.(F0.U[:, end]))
    for _ in 1:maxit
        P = L0 .+ a .* L1 .+ (a^2) .* L2
        Pp = L1 .+ (2.0 * a) .* L2
        # Solve [P  Pp*v; c^H  0] [dv; da] = [-P*v; 0] using bordered system
        c = v
        Bmat = [P Pp * v; c' 0.0 + 0.0im]
        rhs = vcat(-P * v, 0.0 + 0.0im)
        sol = Bmat \ rhs
        dv = sol[1:M]
        da = sol[M + 1]
        v .+= dv
        v ./= norm(v)
        a += da
        abs(da) < tol && break
    end
    return a, v
end

"""
    classify_eigenmode(op, vec) -> NamedTuple

Distinguish surface/Kapitza modes (`:surface`) from internal boundary-layer
shear modes (`:shear`) using the ratio of interfacial displacement `|eta|` to
velocity peak `max |u|` and the top-surface vertical velocity ratio
`rw_top = |w(H)| / max |w|`.
"""
function classify_eigenmode(op, vec::AbstractVector)
    u = vec[op.iu]
    v = vec[op.iv]
    w = vec[op.iw]
    eta = vec[op.ieta]
    vel_mag = sqrt.(abs2.(u) .+ abs2.(v) .+ abs2.(w))
    umax_safe = max(maximum(vel_mag), 1e-300)
    eta_ratio = abs(eta) / umax_safe
    wmax_safe = max(maximum(abs, w), 1e-300)
    rw_top = abs(w[end]) / wmax_safe
    idx_peak = argmax(vel_mag)
    z_peak_xi = op.bf.z_xi[idx_peak]
    kind = if op.flat_lid || abs(eta) < 1e-13 * umax_safe
        :shear
    elseif eta_ratio > 0.05 || rw_top > 0.65
        :surface
    else
        :shear
    end
    return (kind=kind, eta_ratio=eta_ratio, rw_top=rw_top, z_peak_xi=z_peak_xi)
end

"""
    modal_energy_budget(op, omega::Number, alpha::Number, vec::AbstractVector) -> NamedTuple

Exact Reynolds-Orr-Yih kinetic + interfacial potential energy budget decomposition for a
temporal eigenmode `(omega, vec)` at real wavenumber `alpha`:
  `omega_i = (P_r_shear + P_theta_shear + W_tan_r + W_tan_theta + P_cor_metric + P_visc_bulk_surf) / (2 * E_tot)`
Separates bulk Reynolds-stress shear production (`P_r_shear`, `P_theta_shear`), Yih-Kapitza
interfacial curvature tangential-stress work (`W_tan_r`, `W_tan_theta`), metric/base-strain
terms (`P_metric`), and total viscous strain dissipation (`D_visc > 0`).
"""
function modal_energy_budget(op, omega::Number, alpha::Number, vec::AbstractVector)
    H = op.H
    R = op.R
    beta = op.beta
    al = Float64(real(alpha))
    k2 = al^2 + beta^2
    w_z = H .* cc_weights_01(op.N)
    Dz = op.Dz
    bf = op.bf

    u = Vector{ComplexF64}(vec[op.iu])
    v = Vector{ComplexF64}(vec[op.iv])
    w = Vector{ComplexF64}(vec[op.iw])
    p_int = Vector{ComplexF64}(vec[op.ip])
    eta = ComplexF64(vec[op.ieta])

    du = Dz * u
    dv = Dz * v
    dw = Dz * w

    # Reconstruct pressure on full CGL grid (interior 2:N, top via etop, bottom via quadratic extrapolation)
    x_int = -cos.((1:op.N-1) .* (π / op.N))
    w_bary = [(-1.0)^j * sin(j * π / op.N)^2 for j in 1:op.N-1]
    ebot_raw = w_bary ./ (-1.0 .- x_int)
    ebot = ebot_raw ./ sum(ebot_raw)
    p_full = vcat(dot(ebot, p_int), p_int, dot(op.etop, p_int))

    E2_kin = sum(w_z .* (abs2.(u) .+ abs2.(v) .+ abs2.(w)))
    E2_pot = op.flat_lid ? 0.0 : (op.Gamma_g + op.gamma_s * k2) * abs2(eta)
    E2_tot = E2_kin + E2_pot

    # 1. Bulk Reynolds-stress shear production
    P_r_shear = -sum(w_z .* (R .* bf.dF .* real.(conj.(u) .* w)))
    P_t_shear = -sum(w_z .* (R .* bf.dG .* real.(conj.(v) .* w)))

    # 2. Yih-Kapitza interfacial tangential-stress curvature work at xi = 1
    has_yih = (!op.flat_lid) && get(op, :yih_curvature, true)
    W_tan_r = has_yih ? real(-R * bf.d2F_top * conj(u[end]) * eta) : 0.0
    W_tan_t = has_yih ? real(-R * bf.d2G_top * conj(v[end]) * eta) : 0.0
    W_norm_surf = op.flat_lid ? 0.0 : real(conj(w[end]) * (-p_full[end] + 2.0 * dw[end]))

    # 3. Metric / Coriolis / base-W non-parallel bulk production
    chi_c = op.convective_curvature ? 1.0 : 0.0
    dUr_vec = if bf.model == :developing_film
        op.nonparallel_strain ? bf.dU_dR : zeros(Float64, op.n)
    else
        chi_c .* bf.F
    end
    cor_asym_vec = (bf.model == :developing_film && op.nonparallel_strain) ?
                   (bf.dV_dR .+ bf.G_rot .+ (op.coriolis ? 2.0 : 0.0) .- (2.0 * (op.coriolis ? 1.0 : 0.0)) .* bf.G_lab) :
                   zeros(Float64, op.n)
    P_metric = -sum(w_z .* (dUr_vec .* abs2.(u) .+ (chi_c .* bf.F) .* abs2.(v) .+
                            cor_asym_vec .* real.(conj.(v) .* u)))
    P_p_cyl = -sum(w_z .* real.((chi_c / R) .* conj.(u) .* p_full))
    W_eff_vec = if bf.model == :developing_film
        (op.include_W_base && op.nonparallel_strain) ? (bf.W .- (bf.z_xi .* bf.Hp .* R) .* bf.F) : zeros(Float64, op.n)
    else
        op.include_W_base ? bf.W : zeros(Float64, op.n)
    end
    dWz_vec = if bf.model == :developing_film
        (op.include_W_base && op.nonparallel_strain) ? bf.dW : zeros(Float64, op.n)
    else
        op.include_W_base ? bf.dW : zeros(Float64, op.n)
    end
    P_W = -sum(w_z .* real.(W_eff_vec .* (conj.(u) .* du .+ conj.(v) .* dv .+ conj.(w) .* dw) .+
                            dWz_vec .* abs2.(w)))
    W_kin_np = (!op.flat_lid && op.nonparallel_strain) ?
               ((op.Gamma_g + op.gamma_s * k2) * (bf.dW[end] * abs2(eta) - bf.Hp * real(conj(eta) * u[end]))) : 0.0

    # 4. Exact viscous dissipation D_visc (bulk gradient norm + surface strain-rate boundary terms)
    D_visc = sum(w_z .* (abs2.(du) .+ abs2.(dv) .+ abs2.(dw) .+
                         k2 .* (abs2.(u) .+ abs2.(v) .+ abs2.(w)))) +
             (op.flat_lid ? 0.0 : (real(conj(w[end]) * dw[end]) +
                                   real(conj(u[end]) * (im * al * w[end])) +
                                   real(conj(v[end]) * (im * beta * w[end]))))

    num_sum = P_r_shear + P_t_shear + W_tan_r + W_tan_t + P_metric + P_p_cyl + P_W + W_kin_np - D_visc
    wi_budget = num_sum / max(E2_tot, 1e-300)
    wi_true = imag(omega)
    return (wi_true=wi_true, wi_budget=wi_budget, closure_err=abs(wi_true - wi_budget),
            E2_kin=E2_kin, E2_pot=E2_pot, E2_tot=E2_tot,
            rw_top=abs(w[end]) / max(maximum(abs, w), 1e-300),
            rate_Pr=P_r_shear / E2_tot,
            rate_Pt=P_t_shear / E2_tot,
            rate_Wtan_r=W_tan_r / E2_tot,
            rate_Wtan_t=W_tan_t / E2_tot,
            rate_Wtan=(W_tan_r + W_tan_t) / E2_tot,
            rate_Wnorm=W_norm_surf / E2_tot,
            rate_metric=(P_metric + P_p_cyl + P_W) / E2_tot,
            rate_Dvisc=-D_visc / E2_tot)
end

end # module
