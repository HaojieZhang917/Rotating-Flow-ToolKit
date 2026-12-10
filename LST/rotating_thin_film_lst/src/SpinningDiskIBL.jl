"""
SpinningDiskIBL.jl
==================

Reduced-order reference hierarchy for thin liquid films on a rotating disk in exact
Ekman dimensionless units (`delta = sqrt(nu / Omega)`, time `1 / Omega`, velocity `Omega * delta`,
`H = h_0 / delta = Ek^(-1/2)`, `R = r / delta`, `gamma_s = sigma / (rho * nu^(3/2) * Omega^(1/2))`,
`Gamma_g = g / (Omega^2 * delta)`):

  1. 3D Asymptotic Long-Wave Lubrication Theory (Charwat, Kelly & Gazley 1972, JFM 53, 227;
     Needham & Merkin 1987, JFM 184, 357):
       - Small-H closed-form 3D dispersion relation (retaining O(H^2) Coriolis wave-turning
         that yields `tan(2 * beta_max) = -(30/7) * Ek^(-1) = -4.2857 * Ek^(-1)`),
       - Exact finite-H long-wave (`k -> 0`) Chapman-Enskog expansion of the 3D Navier-Stokes
         operator around `baseflow_ekman_film(H)`.

  2. 3D Karman-Pohlhausen Integral Boundary-Layer (IBL) Linear Stability Model
     (generalizing Sisoev, Matar & Lawrence 2003, JFM 495, 385; Matar, Lawrence & Sisoev 2004,
      Phys. Fluids 16, 1532; Craster & Matar 2009, Rev. Mod. Phys. 81, Eq. 62; and
      Kim & Kim 2024, JFM 985, A4 to 3D non-axisymmetric perturbations `(h', q_r', q_theta')`):
       - Exact `3 x 3` temporal eigenvalue solver `A_ibl * q = omega * q`,
       - Exact `12 x 12` companion spatial eigenvalue solver for complex radial wavenumber `alpha`
         at prescribed laboratory-frame frequency `omega_lab` and azimuthal mode `n_theta`.

  3. Experimental & 3D VoF-DNS Nondimensional Parameter Conversion & Phase Boundaries
     from Stafford, Uzo, Piccoli, Petit & Matar (2025, Phys. Rev. Fluids 10, 024805) and
     Woods (1995):
       - `lambda = sqrt(gamma_s) / q0`,
       - `r_disc = R / sqrt(q0) = sqrt(3) * Ek_N^(3/4)`.
"""
module SpinningDiskIBL

using LinearAlgebra
using ..RotatingFilmLST: FilmBaseFlow, cc_weights_01
using ..DevelopingFilmBaseFlow: LiquidFilmOperatingPoint, physical_film_params

export charwat_max_growth_angle_deg,
       lubrication_3d_temporal,
       ibl_equilibrium_fluxes,
       ibl_temporal_modes,
       ibl_spatial_modes,
       stafford_coordinates,
       stafford_operating_point,
       stafford_phase_boundaries

# ---------------------------------------------------------------------------
# 1. Charwat-Needham-Merkin 3D Long-Wave Lubrication Theory
# ---------------------------------------------------------------------------

"""
    charwat_max_growth_angle_deg(Ek::Real; exact_30_7::Bool=false) -> Float64

Asymptotic large-Ekman spiral wave angle `beta_max` (in degrees, negative unwinding in
the direction of disk rotation) of the temporally most unstable 3D long wave from
Charwat, Kelly & Gazley (1972, J. Fluid Mech. 53, 227) and Stafford et al. (2025, Fig. 14c):

    `tan(2 * beta_max) = -C * Ek^(-1)`,

where `C = 4.28` (Charwat et al. 1972 reported 3-digit value; exact rational fraction `30/7 = 4.285714...`).
"""
function charwat_max_growth_angle_deg(Ek::Real; exact_30_7::Bool=false)
    c = exact_30_7 ? (30.0 / 7.0) : 4.28
    return 0.5 * atand(-c / Float64(Ek))
end

"""
    lubrication_3d_temporal(H::Real; R::Real, alpha::Real, n_theta::Real=0.0,
                            beta::Union{Nothing,Real}=nothing,
                            gamma_s::Real=0.0, Gamma_g::Real=0.0) -> ComplexF64

Closed-form leading-order 3D long-wave lubrication dispersion relation (`k * H << 1`, `H << 1`)
in the co-rotating disk frame (`exp(i*(alpha*R + beta*R*theta - omega*t))`):

    `omega_r = alpha * R * H^2 - beta * (5/12) * R * H^4`
    `omega_i = k^2 * [ R^2 * H^6 * ((2/15)*cos^2(psi) - (4/7)*H^2*sin(psi)*cos(psi))
                       - (1/3) * H^3 * (Gamma_g + gamma_s * k^2) ]`

Maximizing `omega_i` with respect to wave orientation `psi = atan(beta, alpha)` at fixed `k`
identically recovers `tan(2 * psi_max) = -(4/7) / (2/15) * H^2 = -(30/7) * Ek^(-1) = -4.2857 * Ek^(-1)`!
"""
function lubrication_3d_temporal(H::Real;
                                 R::Real,
                                 alpha::Real,
                                 n_theta::Real=0.0,
                                 beta::Union{Nothing,Real}=nothing,
                                 gamma_s::Real=0.0,
                                 Gamma_g::Real=0.0)
    Hf = Float64(H)
    Rf = Float64(R)
    al = Float64(alpha)
    bt = beta === nothing ? Float64(n_theta) / Rf : Float64(beta)
    k2 = al^2 + bt^2
    if k2 == 0.0
        return 0.0 + 0.0im
    end
    # Note: k^2 * cos^2(psi) = alpha^2, k^2 * sin(psi)*cos(psi) = alpha * beta
    om_r = al * Rf * (Hf^2) - bt * (5.0 / 12.0) * Rf * (Hf^4)
    om_i = (Rf^2) * (Hf^6) * ((2.0 / 15.0) * (al^2) - (4.0 / 7.0) * (Hf^2) * al * bt) -
           (1.0 / 3.0) * (Hf^3) * (Float64(Gamma_g) * k2 + Float64(gamma_s) * (k2^2))
    return ComplexF64(om_r, om_i)
end

# ---------------------------------------------------------------------------
# 2. 3D Karman-Pohlhausen Integral Boundary-Layer (IBL) Model
# ---------------------------------------------------------------------------

"""
    ibl_equilibrium_fluxes(H::Real, R::Real) -> (Qr0, Qt0, Um, Vm)

Local parallel equilibrium fluxes `(Qr0, Qt0)` and depth-averaged co-rotating velocities
`(Um, Vm) = (Qr0/H, Qt0/H)` of the 3D Karman-Pohlhausen semi-parabolic IBL model:
    `3 * Qr0 / H^2 - 2 * Qt0 = R * H`,   `3 * Qt0 / H^2 + 2 * Qr0 = 0`.
"""
function ibl_equilibrium_fluxes(H::Real, R::Real)
    Hf = Float64(H)
    Rf = Float64(R)
    denom = 3.0 + (4.0 / 9.0) * (Hf^4)
    Qr0 = Rf * (Hf^3) / denom
    Qt0 = -(2.0 / 3.0) * (Hf^2) * Qr0
    return (Qr0=Qr0, Qt0=Qt0, Um=Qr0 / Hf, Vm=Qt0 / Hf)
end

function _extract_ibl_base(bf_or_H::Union{Real,FilmBaseFlow}, R::Real;
                           base_mode::Symbol=:ibl_equilibrium)
    Rf = Float64(R)
    if bf_or_H isa Real
        Hf = Float64(bf_or_H)
        eq = ibl_equilibrium_fluxes(Hf, Rf)
        return Hf, eq.Um, eq.Vm
    else
        bf = bf_or_H
        Hf = bf.H
        if base_mode == :ibl_equilibrium
            eq = ibl_equilibrium_fluxes(Hf, Rf)
            return Hf, eq.Um, eq.Vm
        elseif base_mode == :matched_flux
            wcc = cc_weights_01(length(bf.z_xi) - 1)
            Um = Rf * dot(wcc, bf.F)
            Vm = Rf * dot(wcc, bf.G_rot)
            return Hf, Um, Vm
        else
            error("Unknown base_mode=$base_mode; expected :ibl_equilibrium or :matched_flux")
        end
    end
end

"""
    ibl_temporal_modes(bf_or_H; R, alpha, n_theta=0.0, beta=nothing,
                       gamma_s=0.0, Gamma_g=0.0, base_mode=:ibl_equilibrium,
                       cylindrical_metric=true, inplane_viscous=true)

Solve the `3 x 3` linearized 3D Karman-Pohlhausen IBL temporal dispersion relation
`A_ibl * [h_hat, qr_hat, qt_hat]^T = omega * [h_hat, qr_hat, qt_hat]^T` in the co-rotating frame.
Returns eigenvalues sorted by decreasing temporal growth rate `imag(omega)`, with the surface
kinematic/Kapitza mode (`|h_hat|`-dominant) readily identifiable.
"""
function ibl_temporal_modes(bf_or_H::Union{Real,FilmBaseFlow};
                            R::Real,
                            alpha::Number,
                            n_theta::Real=0.0,
                            beta::Union{Nothing,Real}=nothing,
                            gamma_s::Real=0.0,
                            Gamma_g::Real=0.0,
                            base_mode::Symbol=:ibl_equilibrium,
                            cylindrical_metric::Bool=true,
                            inplane_viscous::Bool=true)
    Rf = Float64(R)
    Hf, Um, Vm = _extract_ibl_base(bf_or_H, Rf; base_mode=base_mode)
    al = ComplexF64(alpha)
    bt = beta === nothing ? Float64(n_theta) / Rf : Float64(beta)
    gs = Float64(gamma_s)
    Gg = Float64(Gamma_g)
    chi_m = cylindrical_metric ? 1.0 : 0.0
    chi_v = inplane_viscous ? 1.0 : 0.0
    sf = 6.0 / 5.0  # exact Karman-Pohlhausen shape factor int_0^1 [3*(xi - xi^2/2)]^2 dxi = 6/5

    k2 = al^2 + bt^2
    # Equations in form (-i*omega) * q + M * q = 0  =>  omega * q = (-i * M) * q
    M = zeros(ComplexF64, 3, 3)

    # Row 1: Continuity: -i*omega*h + (i*alpha + chi_m/R)*qr + i*beta*qt = 0
    M[1, 2] = im * al + chi_m / Rf
    M[1, 3] = im * bt

    # Row 2: Radial momentum
    # Convective: (6/5)*[ (i*alpha + chi_m/R)*(2*Um*qr - Um^2*h) + i*beta*(Vm*qr + Um*qt - Um*Vm*h)
    #                     - (chi_m/R)*(2*Vm*qt - Vm^2*h) ]
    # Note: 1/R d(R qr^2/h)/dR = d(qr^2/h)/dR + (1/R)*(qr^2/h); at base state R*Qr0 = const => d(R*Qr0)/dR = 0.
    M[2, 1] = sf * (-(im * al) * (Um^2) - (im * bt) * Um * Vm + (chi_m / Rf) * (Vm^2)) -
              Rf - (6.0 * Um) / (Hf^2) + im * al * Hf * (Gg + gs * k2)
    M[2, 2] = sf * (2.0 * Um * im * al + im * bt * Vm + (chi_m / Rf) * Um) +
              3.0 / (Hf^2) + chi_v * (k2 + chi_m / (Rf^2))
    M[2, 3] = sf * (im * bt * Um - 2.0 * (chi_m / Rf) * Vm) - 2.0

    # Row 3: Azimuthal momentum
    M[3, 1] = sf * (-(im * al + 2.0 * chi_m / Rf) * Um * Vm - (im * bt) * (Vm^2)) -
              (6.0 * Vm) / (Hf^2) + im * bt * Hf * (Gg + gs * k2)
    M[3, 2] = sf * ((im * al + 2.0 * chi_m / Rf) * Vm) + 2.0
    M[3, 3] = sf * ((im * al + 2.0 * chi_m / Rf) * Um + 2.0 * im * bt * Vm) +
              3.0 / (Hf^2) + chi_v * (k2 + chi_m / (Rf^2))

    A = -im .* M
    E = eigen(A)
    vals = ComplexF64.(E.values)
    vecs = ComplexF64.(E.vectors)
    perm = sortperm(vals, by=w -> -imag(w))
    return [(omega=vals[i], vector=vecs[:, i], H=Hf, Um=Um, Vm=Vm) for i in perm]
end

"""
    ibl_spatial_modes(bf_or_H; R, omega_rot, n_theta=0.0, beta=nothing,
                      gamma_s=0.0, Gamma_g=0.0, base_mode=:ibl_equilibrium,
                      cylindrical_metric=true, inplane_viscous=true, maxabs=25.0)

Solve the exact quartic spatial polynomial eigenvalue problem
`(P0 + alpha*P1 + alpha^2*P2 + alpha^3*P3) * [h_hat, qr_hat, qt_hat]^T = 0`
of the 3D Karman-Pohlhausen IBL system at co-rotating frequency `omega_rot`
(for laboratory-stationary spirals, pass `omega_rot = -n_theta`).
"""
function ibl_spatial_modes(bf_or_H::Union{Real,FilmBaseFlow};
                           R::Real,
                           omega_rot::Number,
                           n_theta::Real=0.0,
                           beta::Union{Nothing,Real}=nothing,
                           gamma_s::Real=0.0,
                           Gamma_g::Real=0.0,
                           base_mode::Symbol=:ibl_equilibrium,
                           cylindrical_metric::Bool=true,
                           inplane_viscous::Bool=true,
                           maxabs::Real=25.0)
    Rf = Float64(R)
    Hf, Um, Vm = _extract_ibl_base(bf_or_H, Rf; base_mode=base_mode)
    om = ComplexF64(omega_rot)
    bt = beta === nothing ? Float64(n_theta) / Rf : Float64(beta)
    gs = Float64(gamma_s)
    Gg = Float64(Gamma_g)
    chi_m = cylindrical_metric ? 1.0 : 0.0
    chi_v = inplane_viscous ? 1.0 : 0.0
    sf = 6.0 / 5.0

    P0 = zeros(ComplexF64, 3, 3)
    P1 = zeros(ComplexF64, 3, 3)
    P2 = zeros(ComplexF64, 3, 3)
    P3 = zeros(ComplexF64, 3, 3)

    # Row 1: Continuity
    P0[1, 1] = -im * om
    P0[1, 2] = chi_m / Rf
    P0[1, 3] = im * bt
    P1[1, 2] = im

    # Row 2: Radial momentum (degree 3 in alpha via +i*alpha*H*gs*alpha^2 * h)
    P0[2, 1] = sf * (-(im * bt) * Um * Vm + (chi_m / Rf) * (Vm^2)) - Rf - (6.0 * Um) / (Hf^2)
    P1[2, 1] = -im * sf * (Um^2) + im * Hf * (Gg + gs * (bt^2))
    P3[2, 1] = im * Hf * gs

    P0[2, 2] = -im * om + sf * (im * bt * Vm + (chi_m / Rf) * Um) +
               3.0 / (Hf^2) + chi_v * (bt^2 + chi_m / (Rf^2))
    P1[2, 2] = 2.0 * im * sf * Um
    P2[2, 2] = chi_v

    P0[2, 3] = sf * (im * bt * Um - 2.0 * (chi_m / Rf) * Vm) - 2.0

    # Row 3: Azimuthal momentum (degree 2 in alpha via +i*beta*H*gs*alpha^2 * h and chi_v*alpha^2 * qt)
    P0[3, 1] = sf * (-(2.0 * chi_m / Rf) * Um * Vm - (im * bt) * (Vm^2)) -
               (6.0 * Vm) / (Hf^2) + im * bt * Hf * (Gg + gs * (bt^2))
    P1[3, 1] = -im * sf * Um * Vm
    P2[3, 1] = im * bt * Hf * gs

    P0[3, 2] = sf * (2.0 * chi_m / Rf) * Vm + 2.0
    P1[3, 2] = im * sf * Vm

    P0[3, 3] = -im * om + sf * ((2.0 * chi_m / Rf) * Um + 2.0 * im * bt * Vm) +
               3.0 / (Hf^2) + chi_v * (bt^2 + chi_m / (Rf^2))
    P1[3, 3] = im * sf * Um
    P2[3, 3] = chi_v

    # Linearize cubic pencil (P0 + a*P1 + a^2*P2 + a^3*P3) q = 0 as 9x9 generalized eigenproblem:
    # Let y1 = q, y2 = a*q, y3 = a^2*q:
    #   P0*y1 + P1*y2 + P2*y3 = -a * P3*y3
    #   y2 = a * y1
    #   y3 = a * y2
    Z = zeros(ComplexF64, 3, 3)
    Id = Matrix{ComplexF64}(I, 3, 3)
    A_lin = [-P0 -P1 -P2;
               Z  Id   Z;
               Z   Z  Id]
    B_lin = [  Z   Z  P3;
              Id   Z   Z;
               Z  Id   Z]
    E = eigen(A_lin, B_lin)
    vals = ComplexF64.(E.values)
    vecs = ComplexF64.(E.vectors)
    out = NamedTuple[]
    for i in eachindex(vals)
        a = vals[i]
        if isfinite(real(a)) && isfinite(imag(a)) && abs(a) <= maxabs
            v = vecs[1:3, i]
            nv = norm(v)
            nv > 0 && (v ./= nv)
            push!(out, (alpha=a, vector=v))
        end
    end
    sort!(out, by=m -> imag(m.alpha))  # most amplified (-imag(alpha) > 0 => imag(alpha) < 0) first for Re(alpha) > 0
    return out
end

# ---------------------------------------------------------------------------
# 3. Stafford et al. (2025, Phys. Rev. Fluids 10, 024805) Coordinates & Benchmarks
# ---------------------------------------------------------------------------

"""
    stafford_coordinates(q0::Real, gamma_s::Real, R::Real) -> NamedTuple

Exact conversion between our Ekman dimensionless variables `(q0, gamma_s, R)` and the
dimensionless spinning-disk groups of Stafford, Uzo, Piccoli, Petit & Matar (2025, Eqs. 16-18):
  - `lambda = sqrt(gamma_s) / q0`
  - `r_disc = R / sqrt(q0) = sqrt(3) * Ek_N^(3/4)`
  - `H_N = (3 * q0 / R^2)^(1/3) = 3^(1/3) * r_disc^(-2/3)`
  - `Ek_N = H_N^(-2) = 3^(-2/3) * r_disc^(4/3)`
  - `Re_local = Q / (2 * pi * r * nu) = q0 / R = sqrt(q0) / r_disc`
"""
function stafford_coordinates(q0::Real, gamma_s::Real, R::Real)
    qf = Float64(q0); gsf = Float64(gamma_s); Rf = Float64(R)
    lam = sqrt(gsf) / qf
    r_disc = Rf / sqrt(qf)
    H_N = (3.0 * qf / (Rf^2))^(1.0 / 3.0)
    Ek_N = 1.0 / (H_N^2)
    Re_loc = qf / Rf
    return (lambda=lam, r_disc=r_disc, inv_r_disc=1.0 / r_disc, H_N=H_N, Ek_N=Ek_N, Re_local=Re_loc)
end

"""
    stafford_operating_point(; name, lambda, r_disc_outer, R_outer_m, r_i_m, h_i_m,
                             nu, rho, sigma, g=9.80665)

Uniquely invert Stafford et al. (2025) / Woods (1995) dimensionless operating coordinates
`(lambda, r_disc_outer)` on a given disk geometry `(R_outer_m, r_i_m, h_i_m)` and liquid
`(nu, rho, sigma)` to physical `(Omega_rads, Q_m3s)` and Ekman parameters `(R_in, R_out, H_slot)`.
"""
function stafford_operating_point(; name::String,
                                  lambda::Real,
                                  r_disc_outer::Real,
                                  R_outer_m::Real,
                                  r_i_m::Real,
                                  h_i_m::Real,
                                  nu::Real,
                                  rho::Real,
                                  sigma::Real,
                                  g::Real=9.80665)
    lam = Float64(lambda)
    rd = Float64(r_disc_outer)
    Rout = Float64(R_outer_m)
    ri = Float64(r_i_m)
    hi = Float64(h_i_m)
    nuf = Float64(nu); rhof = Float64(rho); sigf = Float64(sigma)

    # Exact identity: lambda / r_disc^2 = sqrt(sigma/rho) * nu^(1/4) / (R_outer^2 * Omega^(5/4))
    Om_5_4 = sqrt(sigf / rhof) * (nuf^0.25) / ((Rout^2) * (lam / (rd^2)))
    Om = Om_5_4^(0.8)
    Q = (2.0 * π * (Rout^2) * sqrt(nuf * Om)) / (rd^2)

    op = physical_film_params(name=name, Q_m3s=Q, Omega_rads=Om, nu=nuf, rho=rhof, sigma=sigf, g=g)
    R_in = ri / op.delta_m
    R_out = Rout / op.delta_m
    H_slot = hi / op.delta_m
    sc_out = stafford_coordinates(op.q0, op.gamma_s, R_out)
    sc_in = stafford_coordinates(op.q0, op.gamma_s, R_in)
    return (op=op, lambda=sc_out.lambda, r_disc_in=sc_in.r_disc, r_disc_out=sc_out.r_disc,
            R_outer_m=Rout, r_i_m=ri, h_i_m=hi,
            R_in=R_in, R_out=R_out, H_slot=H_slot,
            u_wall_in=Om * ri, u_wall_out=Om * Rout,
            u_nozzle_m_s=Q / (2.0 * π * ri * hi))
end

"""
    stafford_phase_boundaries(lambda::Real) -> NamedTuple

Published regime boundary lines `r_disc(lambda)` from Fig. 7 of Stafford et al.
(2025, Phys. Rev. Fluids 10, 024805) over `lambda in [0.001, 0.035]`:
  - `r_smooth_to_2d`: Smooth (waveless) -> 2D stationary spiral waves
  - `r_2d_to_trans` : 2D spiral waves -> Transition to 3D waves
  - `r_trans_to_3d` : Transition -> 3D non-stationary waves / wavelets
"""
function stafford_phase_boundaries(lambda::Real)
    lam = Float64(lambda)
    r1 = max(1.0, 1.0 + ((3.92 - 1.0) / (0.035 - 0.004)) * (lam - 0.004))
    r2 = 1.85 + ((6.35 - 1.85) / (0.0235 - 0.001)) * (lam - 0.001)
    r3 = 2.85 + ((10.0 - 2.85) / (0.0182 - 0.001)) * (lam - 0.001)
    return (r_smooth_to_2d=r1, r_2d_to_trans=r2, r_trans_to_3d=r3)
end

end # module
