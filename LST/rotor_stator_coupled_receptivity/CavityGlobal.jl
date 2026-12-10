"""
CavityGlobal.jl
===============

Two-dimensional (r, zeta) linearised Navier–Stokes operator of the rotor–stator cavity for the global
(non-parallel) receptivity check. LAB frame, lengths in delta = sqrt(nu/Omega), velocities in Omega*delta,
time in 1/Omega (dimensionless viscosity = 1). Laminar Batchelor base flow, exact at every r:
    U_r = r F(zeta),  U_theta = r G(zeta),  U_z = H(zeta),   zeta in [0, Z], Z = sqrt(Re_h), rotor at 0,
with F, G, H, Pi from CavityLST (G is the LAB-frame azimuthal function, G(0) = 1).
Perturbation (u, v, w, p)(r, zeta) exp(i(n theta - omega t)); omega_lab = omega_rot + n.

    u:  D u + F u + r F' w - 2 G v + dp/dr - [L u - u/r^2 - 2in v/r^2]           = f_u
    v:  D v + 2G u + r G' w + F v + (in/r) p - [L v - v/r^2 + 2in u/r^2]          = f_v
    w:  D w + H' w + dp/dzeta - L w                                               = f_w
    c:  du/dr + u/r + (in/r) v + dw/dzeta                                         = 0
    D = -i omega + i n G + r F d/dr + H d/dzeta (+ sponge sigma(r)),  L = d2/dr2 + (1/r) d/dr - n^2/r^2 + d2/dzeta2
`full = false` drops the viscous curvature terms ((1/r)d/dr, 1/r^2, 2in/r^2) that the local operator of
CavityLST (`cavity_pencil`, Lingwood form) also drops; used for the consistency check.

Discretisation: zeta Chebyshev (P_N - P_{N-2}: velocities on all nodes, pressure and continuity on the
interior nodes), r uniform grid, 4th-order central differences, staggered pressure (pressure and continuity
on the half points r_{k+1/2}); 2nd order next to the r ends. Dirichlet rows for the velocities on all four
boundaries (values from the right-hand side).
"""
module CavityGlobal

using LinearAlgebra, SparseArrays
using ..CavityLST: cheb01, bary_interp, interior_diff, CavityBase

export zgrid, rops, global_operator, local_symbol_operator, local_pencil, gindex
export sponge_profile, hlns_rhs, velocity_field
export HLNS_OUTLET

const HLNS_OUTLET = 550.0  # r/δ, default for production runs

# ---------------------------------------------------------------- zeta direction
"""Chebyshev grid on [0, Z] and base-flow samples (delta units). Optional `nut` adds Boussinesq `mu = 1 + nut`."""
function zgrid(b::CavityBase, N::Int; nut=nothing)
    zg, Dg, D2g = cheb01(N); s = sqrt(b.Re_h); Z = s
    ζ = Z .* zg; Dz = Dg ./ Z; Dzz = D2g ./ Z^2; Dp = interior_diff(N) ./ Z
    F = [bary_interp(b.z, b.F, t) for t in zg]; G = [bary_interp(b.z, b.G, t) for t in zg]
    H = [bary_interp(b.z, b.H, t) for t in zg]
    mu = nut === nothing ? ones(Float64, N + 1) : [1.0 + bary_interp(b.z, nut, t) for t in zg]
    muz = nut === nothing ? zeros(Float64, N + 1) : Dz * mu
    return (N=N, n=N + 1, ζ=ζ, Z=Z, Dz=Dz, Dzz=Dzz, Dp=Dp, F=F, G=G, H=H, Fz=Dz*F, Gz=Dz*G, Hz=Dz*H, mu=mu, muz=muz)
end

# ---------------------------------------------------------------- r direction (uniform, staggered pressure)
"""
1-D operators on r_i = r0 + (i-1) dr, i = 1..Nr (velocities) and r_{k+1/2}, k = 1..Nr-1 (pressure):
D1, D2 (int->int), Gph (half->int derivative), Iph (half->int interpolation),
Dhp (int->half derivative), Iip (int->half interpolation). Rows 1 and Nr of the int->int operators are zero.
"""
function rops(r0, dr, Nr)
    r = r0 .+ dr .* (0:Nr-1); rh = r[1:end-1] .+ dr/2; Nh = Nr - 1
    D1 = spzeros(Nr, Nr); D2 = spzeros(Nr, Nr); Gph = spzeros(Nr, Nh); Iph = spzeros(Nr, Nh)
    for i in 2:Nr-1
        if 3 <= i <= Nr - 2
            D1[i, i-2:i+2] = [1, -8, 0, 8, -1] ./ (12dr)
            D2[i, i-2:i+2] = [-1, 16, -30, 16, -1] ./ (12dr^2)
        else
            D1[i, i-1:i+1] = [-1, 0, 1] ./ (2dr)
            D2[i, i-1:i+1] = [1, -2, 1] ./ dr^2
        end
        # half points around r_i: k = i-1 (r_{i-1/2}) and k = i (r_{i+1/2})
        if i - 2 >= 1 && i + 1 <= Nh
            Gph[i, i-2:i+1] = [1, -27, 27, -1] ./ (24dr)
            Iph[i, i-2:i+1] = [-1, 9, 9, -1] ./ 16
        else
            Gph[i, i-1:i] = [-1, 1] ./ dr
            Iph[i, i-1:i] = [0.5, 0.5]
        end
    end
    Dhp = spzeros(Nh, Nr); Iip = spzeros(Nh, Nr)
    for k in 1:Nh
        if k - 1 >= 1 && k + 2 <= Nr
            Dhp[k, k-1:k+2] = [1, -27, 27, -1] ./ (24dr)
            Iip[k, k-1:k+2] = [-1, 9, 9, -1] ./ 16
        else
            Dhp[k, k:k+1] = [-1, 1] ./ dr
            Iip[k, k:k+1] = [0.5, 0.5]
        end
    end
    return (r=collect(r), rh=collect(rh), dr=dr, Nr=Nr, Nh=Nh, D1=D1, D2=D2, Gph=Gph, Iph=Iph, Dhp=Dhp, Iip=Iip)
end

"""Uniform radial grid ending at `outer`, with both walls on grid points."""
function rops(r0, dr; outer=HLNS_OUTLET)
    intervals = round(Int, (outer-r0)/dr)
    isapprox(r0 + intervals*dr, outer; rtol=0, atol=4eps(float(outer))) ||
        throw(ArgumentError("radial step $dr does not place the outlet at $outer from $r0"))
    return rops(r0, dr, intervals + 1)
end

"""Index helpers: unknown vector [u; v; w; p], u/v/w on (i = 1..Nr, j = 1..nz), p on (k = 1..Nh, j = 2..nz-1)."""
function gindex(R, Zg)
    nz = Zg.n; Nv = R.Nr*nz; Np = R.Nh*(nz - 2)
    vel(c, i, j) = (c - 1)*Nv + (i - 1)*nz + j
    pre(k, j) = 3Nv + (k - 1)*(nz - 2) + (j - 1)
    return (Nv=Nv, Np=Np, Ntot=3Nv + Np, vel=vel, pre=pre)
end

"""Quadratic damping ramps at the radial ends, in units of the rotor angular velocity."""
function sponge_profile(R; inner_width=0.0, outer_width=0.0, inner_strength=0.0, outer_strength=0.0)
    all(x -> isfinite(x) && x >= 0, (inner_width, outer_width, inner_strength, outer_strength)) ||
        throw(ArgumentError("sponge widths and strengths must be finite and nonnegative"))
    inner_width + outer_width <= R.r[end] - R.r[1] || throw(ArgumentError("sponge layers overlap"))
    sigma = zeros(R.Nr)
    if inner_width > 0
        sigma .+= inner_strength .* max.(1 .- (R.r .- R.r[1]) ./ inner_width, 0).^2
    end
    if outer_width > 0
        sigma .+= outer_strength .* max.(1 .- (R.r[end] .- R.r) ./ outer_width, 0).^2
    end
    return sigma
end

"""
Right-hand side for `global_operator`. `body(r, ζ)` returns three momentum forces. Optional
boundary callbacks prescribe three velocity components: `rotor(r)`, `stator(r)`, `inner(ζ)`,
and `outer(ζ)`. The disk callbacks prescribe the corners. Omitted callbacks give zero data.
Continuity rows are homogeneous. Length, velocity and force units are δ, Ωδ and Ω²δ.
"""
function hlns_rhs(Zg, R; body=nothing, rotor=nothing, stator=nothing, inner=nothing, outer=nothing)
    ix = gindex(R, Zg)
    rhs = zeros(ComplexF64, ix.Ntot)
    for i in 1:R.Nr, j in 1:Zg.n
        r, ζ = R.r[i], Zg.ζ[j]
        values = if j == 1
            rotor === nothing ? nothing : rotor(r)
        elseif j == Zg.n
            stator === nothing ? nothing : stator(r)
        elseif i == 1
            inner === nothing ? nothing : inner(ζ)
        elseif i == R.Nr
            outer === nothing ? nothing : outer(ζ)
        else
            body === nothing ? nothing : body(r, ζ)
        end
        values === nothing && continue
        for c in 1:3
            rhs[ix.vel(c, i, j)] = values[c]
        end
    end
    return rhs
end

"""Views of the complex velocity amplitudes, with axial rows and radial columns."""
function velocity_field(q, Zg, R)
    Nv = R.Nr * Zg.n
    u = reshape(view(q, 1:Nv), Zg.n, R.Nr)
    v = reshape(view(q, Nv+1:2Nv), Zg.n, R.Nr)
    w = reshape(view(q, 2Nv+1:3Nv), Zg.n, R.Nr)
    return (; u, v, w)
end

# ---------------------------------------------------------------- 2-D operator
"""
Sparse 2-D operator A(n, omega) of size (3 Nv + Np)^2 and the list of Dirichlet (boundary) rows.
`sigma`: sponge damping per integer r point (added to the three momentum equations).
`eddy_visc = true`: includes linearized Boussinesq perturbation eddy viscosity `-div(2 mu_e(zeta) S(u))`.
"""
function global_operator(Zg, R, n::Integer, ω; full=true, sigma=nothing, eddy_visc::Bool=false)
    nz = Zg.n; Nr = R.Nr; Nh = R.Nh; ix = gindex(R, Zg)
    Ir = sparse(1.0I, Nr, Nr); Iz = sparse(1.0I, nz, nz)
    dg(x) = spdiagm(0 => x)
    rr = R.r; rin = 1 ./ rr; rin2 = rin.^2; rhin = 1 ./ R.rh
    Ez = sparse(1.0I, nz, nz)[:, 2:nz-1]                    # interior pressure -> all z rows
    Sz = sparse(1.0I, nz, nz)[2:nz-1, :]                    # all z -> interior rows
    Dz = sparse(Zg.Dz); Dzz = sparse(Zg.Dzz); Dpz = sparse(Zg.Dp[:, 2:nz-1])
    G = Zg.G; F = Zg.F; H = Zg.H
    sg = sigma === nothing ? zeros(Nr) : sigma
    # common momentum operator acting on one velocity component
    Dcom = kron(dg(-im*ω .+ sg), Iz) + im*n*kron(Ir, dg(G)) + kron(dg(rr)*R.D1, dg(F)) + kron(Ir, dg(H)*Dz)
    c2 = full ? 1.0 : 0.0
    if eddy_visc
        mu = Zg.mu; muz = Zg.muz
        Lvis = kron(R.D2, dg(mu)) - n^2*kron(dg(rin2), dg(mu)) + kron(Ir, dg(mu)*Dzz + dg(muz)*Dz)
        full && (Lvis += kron(dg(rin)*R.D1, dg(mu)))
        Auu = Dcom + kron(Ir, dg(F)) - Lvis + c2*kron(dg(rin2), dg(mu))
        Auv = -2kron(Ir, dg(G)) + c2*2im*n*kron(dg(rin2), dg(mu))
        Auw = kron(dg(rr), dg(Zg.Fz)) - kron(R.D1, dg(muz))
        Avu = 2kron(Ir, dg(G)) - c2*2im*n*kron(dg(rin2), dg(mu))
        Avv = Dcom + kron(Ir, dg(F)) - Lvis + c2*kron(dg(rin2), dg(mu))
        Avw = kron(dg(rr), dg(Zg.Gz)) - im*n*kron(dg(rin), dg(muz))
        Aww = Dcom + kron(Ir, dg(Zg.Hz)) - Lvis - kron(Ir, dg(muz)*Dz)
    else
        Lvis = kron(R.D2, Iz) - n^2*kron(dg(rin2), Iz) + kron(Ir, Dzz)
        full && (Lvis += kron(dg(rin)*R.D1, Iz))
        Auu = Dcom + kron(Ir, dg(F)) - Lvis + c2*kron(dg(rin2), Iz)
        Auv = -2kron(Ir, dg(G)) + c2*2im*n*kron(dg(rin2), Iz)
        Auw = kron(dg(rr), dg(Zg.Fz))
        Avu = 2kron(Ir, dg(G)) - c2*2im*n*kron(dg(rin2), Iz)
        Avv = Dcom + kron(Ir, dg(F)) - Lvis + c2*kron(dg(rin2), Iz)
        Avw = kron(dg(rr), dg(Zg.Gz))
        Aww = Dcom + kron(Ir, dg(Zg.Hz)) - Lvis
    end
    Aup = kron(R.Gph, Ez)
    Avp = im*n*kron(dg(rin)*R.Iph, Ez)
    Awp = kron(R.Iph, Dpz)
    Acu = kron(R.Dhp, Sz) + kron(dg(rhin)*R.Iip, Sz)
    Acv = im*n*kron(dg(rhin)*R.Iip, Sz)
    Acw = kron(R.Iip, Sz*Dz)
    Z0v = spzeros(ComplexF64, ix.Nv, ix.Nv); Zcp = spzeros(ComplexF64, ix.Np, ix.Np)
    A = [Auu Auv Auw Aup; Avu Avv Avw Avp; Z0v Z0v Aww Awp; Acu Acv Acw Zcp]
    A = SparseMatrixCSC{ComplexF64,Int}(A)
    # Dirichlet rows: velocities on r = r_1, r_Nr and zeta = 0, Z
    bc = Int[]
    for c in 1:3, i in 1:Nr, j in 1:nz
        (i == 1 || i == Nr || j == 1 || j == nz) && push!(bc, ix.vel(c, i, j))
    end
    At = sparse(transpose(A))                                # row replacement via the transpose (column access)
    for k in bc
        rng = At.colptr[k]:At.colptr[k+1]-1
        At.nzval[rng] .= 0
    end
    A = sparse(transpose(At)); dropzeros!(A)
    A = A + sparse(bc, bc, ones(ComplexF64, length(bc)), size(A)...)
    return A, bc, ix
end

# ---------------------------------------------------------------- local (symbol) operator at one radius
"""
Local operator acting on the z-vector [u; v; w; p_int] (sizes nz, nz, nz, nz-2): momentum rows at radius r,
continuity rows at radius rc, with the r-derivative operators replaced by symbols:
s.d1, s.d2 (int), s.gph, s.iph (half->int), s.dhp, s.iip (int->half). No boundary rows replaced.
"""
function local_symbol_operator(Zg, r, rc, n::Integer, ω, s; full=true, eddy_visc::Bool=false)
    nz = Zg.n; Iz = Matrix(1.0I, nz, nz); dg(x) = Diagonal(x)
    Ez = Iz[:, 2:nz-1]; Sz = Iz[2:nz-1, :]; Dpz = Zg.Dp[:, 2:nz-1]
    G = Zg.G; F = Zg.F; H = Zg.H; c2 = full ? 1.0 : 0.0
    Dcom = (-im*ω)*Iz + im*n*dg(G) + r*s.d1*dg(F) + dg(H)*Zg.Dz
    if eddy_visc
        mu = Zg.mu; muz = Zg.muz
        Lvis = s.d2*dg(mu) - (n^2/r^2)*dg(mu) + dg(mu)*Zg.Dzz + dg(muz)*Zg.Dz + (full ? (s.d1/r)*dg(mu) : 0Iz)
        Auu = Dcom + dg(F) - Lvis + (c2/r^2)*dg(mu);  Auv = -2dg(G) + (c2*2im*n/r^2)*dg(mu); Auw = r*dg(Zg.Fz) - s.d1*dg(muz)
        Avu = 2dg(G) - (c2*2im*n/r^2)*dg(mu);         Avv = Dcom + dg(F) - Lvis + (c2/r^2)*dg(mu); Avw = r*dg(Zg.Gz) - (im*n/r)*dg(muz)
        Aww = Dcom + dg(Zg.Hz) - Lvis - dg(muz)*Zg.Dz
    else
        Lvis = s.d2*Iz - (n^2/r^2)*Iz + Zg.Dzz + (full ? (s.d1/r)*Iz : 0Iz)
        Auu = Dcom + dg(F) - Lvis + c2/r^2*Iz;  Auv = -2dg(G) + c2*2im*n/r^2*Iz; Auw = r*dg(Zg.Fz)
        Avu = 2dg(G) - c2*2im*n/r^2*Iz;         Avv = Dcom + dg(F) - Lvis + c2/r^2*Iz; Avw = r*dg(Zg.Gz)
        Aww = Dcom + dg(Zg.Hz) - Lvis
    end
    Aup = s.gph*Ez; Avp = im*n/r*s.iph*Ez; Awp = s.iph*Dpz
    Acu = s.dhp*Sz + s.iip/rc*Sz;           Acv = im*n/rc*s.iip*Sz; Acw = s.iip*Sz*Zg.Dz
    Z = zeros(ComplexF64, nz, nz); Zp = zeros(ComplexF64, nz - 2, nz - 2)
    return ComplexF64[Auu Auv Auw Aup; Avu Avv Avw Avp; Z Z Aww Awp; Acu Acv Acw Zp]
end

"""
Continuous local pencil L0 + alpha L1 + alpha^2 L2 at radius R (d/dr -> i alpha, d2/dr2 -> -alpha^2,
interpolations -> 1), with the velocity wall rows/columns removed (kept index set `keep`).
"""
function local_pencil(Zg, R, n::Integer, ω; full=true, eddy_visc::Bool=false)
    s0 = (d1=0.0, d2=0.0, gph=0.0, iph=1.0, dhp=0.0, iip=1.0)
    A0 = local_symbol_operator(Zg, R, R, n, ω, s0; full=full, eddy_visc=eddy_visc)
    # the operator is affine in the symbols; separate the alpha^1 and alpha^2 parts
    Az = local_symbol_operator(Zg, R, R, n, 0.0, (d1=0.0, d2=0.0, gph=0.0, iph=0.0, dhp=0.0, iip=0.0); full=full, eddy_visc=eddy_visc)
    A1 = local_symbol_operator(Zg, R, R, n, 0.0, (d1=im, d2=0.0, gph=im, iph=0.0, dhp=im, iip=0.0); full=full, eddy_visc=eddy_visc) - Az
    A2 = local_symbol_operator(Zg, R, R, n, 0.0, (d1=0.0, d2=-1.0, gph=0.0, iph=0.0, dhp=0.0, iip=0.0); full=full, eddy_visc=eddy_visc) - Az
    nz = Zg.n
    walls = [1, nz, nz + 1, 2nz, 2nz + 1, 3nz]
    keep = setdiff(1:size(A0, 1), walls)
    return (L0=A0[keep, keep], L1=A1[keep, keep], L2=A2[keep, keep], keep=keep, raw=(A0, A1, A2))
end

end # module
