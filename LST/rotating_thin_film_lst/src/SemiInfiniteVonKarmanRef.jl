"""
SemiInfiniteVonKarmanRef.jl
===========================

Self-contained classical semi-infinite (`zeta in [0, inf)`) von Karman rotating-disk
boundary-layer linear stability reference solver (Malik 1986; Lingwood 1995), packaged
locally inside `rotating_thin_film_lst/src/` so benchmark `01_validate_dual_limits.jl`
runs standalone with zero cross-project coupling.

Provides:
  - `solve_vk_semi_infinite_base()` : RK4 + Newton shooting solution of the classical
    semi-infinite von Karman ODE system on `[0, eta_max]`.
  - `solve_vk_temporal_os(base; R, alpha, beta, N, zmax)` : Orr-Sommerfeld-Squire
    temporal spectrum in rotating-disk units (`omega_ekman = R * omega_os`).
  - `solve_vk_spatial_primitive(base; R, beta, omega, N, shift)` : Primitive-variable
    `(u, v, w, p)` quadratic spatial pencil on an algebraic semi-infinite Chebyshev grid.
"""
module SemiInfiniteVonKarmanRef

using LinearAlgebra

export solve_vk_semi_infinite_base, solve_vk_temporal_os,
       solve_vk_temporal_primitive, solve_vk_spatial_primitive

struct VKRefBase
    z::Vector{Float64}
    w::Vector{Float64}
    u::Vector{Float64}
    v::Vector{Float64}
    du::Vector{Float64}
    dv::Vector{Float64}
    dw::Vector{Float64}
end

_vk_rhs(y) = [y[2], y[1]^2 - y[3]^2 + y[5] * y[2], y[4], 2 * y[1] * y[3] + y[5] * y[4], -2 * y[1]]

function _integrate_vk(fp0::Float64, gp0::Float64; eta_max::Float64=30.0, n_pts::Int=6001, store::Bool=false)
    eta = collect(range(0.0, eta_max; length=n_pts))
    h = eta[2] - eta[1]
    y = [0.0, fp0, 1.0, gp0, 0.0]
    st = store ? Matrix{Float64}(undef, 5, n_pts) : Matrix{Float64}(undef, 0, 0)
    store && (st[:, 1] .= y)
    for j in 1:(n_pts - 1)
        k1 = _vk_rhs(y)
        k2 = _vk_rhs(y .+ 0.5 .* h .* k1)
        k3 = _vk_rhs(y .+ 0.5 .* h .* k2)
        k4 = _vk_rhs(y .+ h .* k3)
        y .+= (h / 6.0) .* (k1 .+ 2.0 .* k2 .+ 2.0 .* k3 .+ k4)
        store && (st[:, j + 1] .= y)
    end
    return store ? (eta, st) : y
end

function solve_vk_semi_infinite_base(; eta_max::Float64=30.0, n_pts::Int=6001)
    a, b = 0.51023262, -0.61592201
    for _ in 1:15
        y = _integrate_vk(a, b; eta_max=eta_max, n_pts=n_pts)
        res = [y[1], y[3]]
        norm(res, Inf) < 1e-12 && break
        da, db = 1e-6, 1e-6
        ya = _integrate_vk(a + da, b; eta_max=eta_max, n_pts=n_pts)
        yb = _integrate_vk(a, b + db; eta_max=eta_max, n_pts=n_pts)
        J = [(ya[1] - y[1]) / da  (yb[1] - y[1]) / db;
             (ya[3] - y[3]) / da  (yb[3] - y[3]) / db]
        d = J \ (-res)
        a += d[1]; b += d[2]
    end
    eta, st = _integrate_vk(a, b; eta_max=eta_max, n_pts=n_pts, store=true)
    f, fp, g, gp, h = st[1, :], st[2, :], st[3, :], st[4, :], st[5, :]
    return VKRefBase(eta, h, f, g .- 1.0, fp, gp, -2.0 .* f)
end

function _hermite_pair(x, y, dy, q)
    if !isfinite(q) || q >= x[end]
        return (y[end], 0.0)
    elseif q <= x[1]
        return (y[1], dy[1])
    end
    i = clamp(searchsortedlast(x, q), 1, length(x) - 1)
    h = x[i + 1] - x[i]
    t = (q - x[i]) / h; t2 = t * t; t3 = t2 * t
    val = (2t3 - 3t2 + 1) * y[i] + (t3 - 2t2 + t) * h * dy[i] + (-2t3 + 3t2) * y[i + 1] + (t3 - t2) * h * dy[i + 1]
    der = ((6t2 - 6t) / h) * y[i] + (3t2 - 4t + 1) * dy[i] + ((-6t2 + 6t) / h) * y[i + 1] + (3t2 - 2t) * dy[i + 1]
    return val, der
end

function _sample_vk(base::VKRefBase, z::Vector{Float64})
    n = length(z)
    U = zeros(n); V = zeros(n); W = zeros(n); dU = zeros(n); dV = zeros(n); dW = zeros(n)
    for j in 1:n
        U[j], dU[j] = _hermite_pair(base.z, base.u, base.du, z[j])
        V[j], dV[j] = _hermite_pair(base.z, base.v, base.dv, z[j])
        W[j], _     = _hermite_pair(base.z, base.w, base.dw, z[j])
        dW[j] = -2.0 * U[j]
    end
    return U, V, W, dU, dV, dW
end

function _cheb_m11(N::Int)
    x = -cos.(range(0.0, π; length=N + 1))
    c = [2.0; ones(N - 1); 2.0] .* (-1.0) .^ (0:N)
    X = repeat(reshape(x, :, 1), 1, N + 1)
    D = (c * (1.0 ./ c)') ./ ((X - X') + Matrix{Float64}(I, N + 1, N + 1))
    D -= Diagonal(vec(sum(D, dims=2)))
    return x, D
end

function _mapped_grid(N::Int; zmax::Union{Nothing,Float64}=nothing)
    x, Dx = _cheb_m11(N)
    z = fill(zmax === nothing ? Inf : zmax, N + 1)
    sc = zeros(N + 1)
    for j in eachindex(x)
        xi = x[j]
        if zmax !== nothing || xi < 1.0 - 10 * eps(Float64)
            den = -2xi^3 + xi^2 - 3xi + 4
            zv = max((4xi^3 - 2xi^2 + 6xi + 12) / den, 0.0)
            z[j] = zmax === nothing ? zv : min(zv, zmax)
            sc[j] = (2xi^3 - xi^2 + 3xi - 4)^2 / (20 * (6xi^2 - 2xi + 3))
        end
    end
    return z, Diagonal(sc) * Dx
end

function solve_vk_temporal_os(base::VKRefBase; R::Real, alpha::Real, beta::Real,
                              N::Int=99, zmax::Float64=40.0, max_abs_omega::Real=0.5)
    n = N + 1
    z, D = _mapped_grid(N; zmax=zmax)
    D2 = D * D
    U, V, W, dU, dV, dW = _sample_vk(base, z)
    ddU = D * dU; ddV = D * dV
    Id = Matrix{Float64}(I, n, n)
    Rf = Float64(R); al = Float64(alpha); be = Float64(beta)
    alb = al - im / Rf
    lam2 = al^2 + be^2; lamb2 = al * alb + be^2
    L = D2 - lam2 * Id; Lb = D2 - lamb2 * Id
    A11 = im .* (L * Lb) .+ Rf .* Diagonal(al .* U .+ be .* V) * Lb .-
          Rf .* Diagonal(alb .* ddU .+ be .* ddV) .- im .* Diagonal(W) * D * Lb .-
          im .* Diagonal(dW) * Lb .- im .* Diagonal(U) * D2
    A12 = Diagonal(2.0 .* V .+ 2.0) * D .+ 2.0 .* Diagonal(dV)
    A21 = Diagonal(2.0 .* V .+ 2.0) * D .- im .* Rf .* Diagonal(al .* dV .- be .* dU)
    A22 = im .* L .+ Rf .* Diagonal(al .* U .+ be .* V) .- im .* Diagonal(W) * D .- im .* Diagonal(U)
    A = ComplexF64.([A11 A12; A21 A22])
    B = ComplexF64.([Rf .* Lb zeros(ComplexF64, n, n); zeros(ComplexF64, n, n) Rf .* Matrix{ComplexF64}(I, n, n)])
    for r in (1, 2, n - 1, n, n + 1, 2n)
        A[r, :] .= 0.0; B[r, :] .= 0.0
    end
    A[1, 1] = 1.0; A[2, 1:n] .= D[1, :]; A[n - 1, n] = 1.0; A[n, 1:n] .= D[n, :]
    A[n + 1, n + 1] = 1.0; A[2n, 2n] = 1.0
    E = eigen(A, B)
    vals = ComplexF64.(E.values)
    return [vals[i] for i in eachindex(vals) if isfinite(real(vals[i])) && isfinite(imag(vals[i])) && abs(vals[i]) <= max_abs_omega]
end

function solve_vk_spatial_primitive(base::VKRefBase; R::Real, beta::Real, omega::Real=0.0,
                                    N::Int=99, shift::Number=0.38482+0im)
    n = N + 1
    z, D0 = _mapped_grid(N; zmax=nothing)
    D = Matrix{ComplexF64}(D0); D2 = D * D
    F, G, H, _, _, _ = _sample_vk(base, z)
    Rf = Float64(R); be = Float64(beta); om = Float64(omega)
    Id = Matrix{ComplexF64}(I, n, n); Z = zeros(ComplexF64, n, n)
    Fd = Diagonal(ComplexF64.(F)); Gd = Diagonal(ComplexF64.(G)); Hd = Diagonal(ComplexF64.(H))
    Dfd = Diagonal(ComplexF64.(D * F)); Dgd = Diagonal(ComplexF64.(D * G))
    Dhd = (1.0 / Rf) .* Diagonal(ComplexF64.(D * H))
    Cor = Diagonal(ComplexF64.(2.0 .* G .+ 2.0))

    Ta = [Id Z Z Z; Z Id Z Z; Z Z Id Z; Z Z Z Z]
    A  = [Fd Z Z Id; Z Fd Z Z; Z Z Fd Z; Id Z Z Z]
    B  = [(1/Rf).*Gd Z Z Z; Z (1/Rf).*Gd Z (1/Rf).*Id; Z Z (1/Rf).*Gd Z; Z (1/Rf).*Id Z Z]
    C  = [(1/Rf).*Hd Z Z Z; Z (1/Rf).*Hd Z Z; Z Z (1/Rf).*Hd Id; Z Z Id Z]
    D1 = [(1/Rf).*Fd -(1/Rf).*Cor Dfd Z; (1/Rf).*Cor (1/Rf).*Fd Dgd Z; Z Z Dhd Z; (1/Rf).*Id Z Z Z]
    Vxx = [-(1/Rf).*Id Z Z Z; Z -(1/Rf).*Id Z Z; Z Z -(1/Rf).*Id Z; Z Z Z Z]
    Vyy = [-(1/Rf^3).*Id Z Z Z; Z -(1/Rf^3).*Id Z Z; Z Z -(1/Rf^3).*Id Z; Z Z Z Z]
    Kd = kron(Matrix{ComplexF64}(I, 4, 4), D); Kd2 = kron(Matrix{ComplexF64}(I, 4, 4), D2)

    L0_f = D1 .+ (im * be * Rf) .* B .- (im * om) .* Ta .- (be^2 * Rf^2) .* Vyy .+ C * Kd .+ Vxx * Kd2
    L1_f = im .* A
    L2_f = -Vxx
    keep = setdiff(1:4n, [1, n, n + 1, 2n, 2n + 1, 3n, 4n])
    L0 = L0_f[keep, keep]; L1 = L1_f[keep, keep]; L2 = L2_f[keep, keep]
    m = length(keep)
    Im = Matrix{ComplexF64}(I, m, m); Zm = zeros(ComplexF64, m, m)
    Ev = eigen([-L1 -L0; Im Zm], [L2 Zm; Zm Im])
    vals = ComplexF64.(Ev.values)
    sh = ComplexF64(shift)
    valid = [v for v in vals if isfinite(real(v)) && isfinite(imag(v)) && abs(v) < 10.0]
    return valid[argmin([abs(v - sh) for v in valid])]
end

function solve_vk_temporal_primitive(base::VKRefBase; R::Real, alpha::Real, beta::Real,
                                     N::Int=99, target_omega::Number=0.0+0im)
    n = N + 1
    z, D0 = _mapped_grid(N; zmax=nothing)
    D = Matrix{ComplexF64}(D0); D2 = D * D
    F, G, H, _, _, _ = _sample_vk(base, z)
    Rf = Float64(R); al = Float64(alpha); be = Float64(beta)
    Id = Matrix{ComplexF64}(I, n, n); Z = zeros(ComplexF64, n, n)
    Fd = Diagonal(ComplexF64.(F)); Gd = Diagonal(ComplexF64.(G)); Hd = Diagonal(ComplexF64.(H))
    Dfd = Diagonal(ComplexF64.(D * F)); Dgd = Diagonal(ComplexF64.(D * G))
    Dhd = (1.0 / Rf) .* Diagonal(ComplexF64.(D * H))
    Cor = Diagonal(ComplexF64.(2.0 .* G .+ 2.0))

    Ta = [Id Z Z Z; Z Id Z Z; Z Z Id Z; Z Z Z Z]
    A  = [Fd Z Z Id; Z Fd Z Z; Z Z Fd Z; Id Z Z Z]
    B  = [(1/Rf).*Gd Z Z Z; Z (1/Rf).*Gd Z (1/Rf).*Id; Z Z (1/Rf).*Gd Z; Z (1/Rf).*Id Z Z]
    C  = [(1/Rf).*Hd Z Z Z; Z (1/Rf).*Hd Z Z; Z Z (1/Rf).*Hd Id; Z Z Id Z]
    D1 = [(1/Rf).*Fd -(1/Rf).*Cor Dfd Z; (1/Rf).*Cor (1/Rf).*Fd Dgd Z; Z Z Dhd Z; (1/Rf).*Id Z Z Z]
    Vxx = [-(1/Rf).*Id Z Z Z; Z -(1/Rf).*Id Z Z; Z Z -(1/Rf).*Id Z; Z Z Z Z]
    Vyy = [-(1/Rf^3).*Id Z Z Z; Z -(1/Rf^3).*Id Z Z; Z Z -(1/Rf^3).*Id Z; Z Z Z Z]
    Kd = kron(Matrix{ComplexF64}(I, 4, 4), D); Kd2 = kron(Matrix{ComplexF64}(I, 4, 4), D2)

    M_lhs = D1 .+ (im * be * Rf) .* B .- (be^2 * Rf^2) .* Vyy .+ C * Kd .+ Vxx * Kd2 .+
            (im * al) .* A .- (al^2) .* Vxx
    M_rhs = im .* Ta
    keep = setdiff(1:4n, [1, n, n + 1, 2n, 2n + 1, 3n, 4n])
    Ev = eigen(M_lhs[keep, keep], M_rhs[keep, keep])
    vals = ComplexF64.(Ev.values)
    tgt = ComplexF64(target_omega)
    valid = [Rf * v for v in vals if isfinite(real(v)) && isfinite(imag(v)) && abs(v) < 1.0]
    return valid[argmin([abs(v - tgt) for v in valid])]
end

end # module
