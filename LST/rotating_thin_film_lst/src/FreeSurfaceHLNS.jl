"""
FreeSurfaceHLNS.jl
==================

Global 2D cylindrical `(R, zeta)` non-parallel Harmonic Linearized Navier-Stokes (HLNS),
physically calibrated boundary receptivity (distributor geometric runout vs disk-wall
micro-roughness), 1st-order multi-scale spatial WKB solver, and exact mechanical-energy-norm
input-output harmonic resolvent solver for radially thinning free-surface liquid films
on a rotating disk.

Discretization:
  - Radial grid: `Nr` uniform stations `R in [R_a, R_b]` using 4th-order central finite
    differences on `k = 3 .. Nr-2` (2nd-order central at sponge boundary stations `k = 2, Nr-1`),
    weak 5th-order hyper-upwind convective filter (`O(dR^4)`), and 4th-difference
    Brezzi-Pitkaranta collocated pressure checkerboard stabilization (`O(dR^5)`), with
    smooth `C^2` sponge layers at `[R_a, R_a + W_in]` and `[R_b - W_out, R_b]`.
  - Vertical grid: mapped coordinate `xi = zeta / H(R) in [0, 1]` using `P_{Nz} - P_{Nz-2}`
    Chebyshev-Gauss-Lobatto collocation (`mz = 4*Nz + 3` unknowns per radial station:
    `[u(1:nz); v(1:nz); w(1:nz); p_int(1:nz-2); eta]`), including exact 1st- and 2nd-order
    domain-slope chain-rule transforms (`H'(R)` and `H''(R)`), sloping free-surface stress
    projections, and full cylindrical capillary curvature `(d^2/dR^2 + (1/R) d/dR - beta^2) eta`.
"""
module FreeSurfaceHLNS

using LinearAlgebra, SparseArrays, Random
using ..RotatingFilmLST: FilmBaseFlow, cheb01, interior_diff_01, p_top_weights,
                         cc_weights_01, sample_film_base,
                         assemble_spatial_pencil, refine_spatial_mode
using ..DevelopingFilmBaseFlow: DevelopingFilmSolution, station_to_baseflow

export HLNSGrid, build_hlns_grid, assemble_hlns_operator, solve_hlns_forcing,
       nozzle_imperfection_rhs, distributor_geometric_rhs, wall_roughness_rhs,
       boundary_displacement_l2_norm, solve_multiscale_wkb,
       compute_hlns_resolvent, extract_hlns_fields

struct HLNSGrid
    Nr::Int
    Nz::Int
    nz::Int
    np::Int
    mz::Int
    M_tot::Int
    R::Vector{Float64}
    dR::Float64
    xi::Vector{Float64}
    D_xi::Matrix{Float64}
    D2_xi::Matrix{Float64}
    Dp_xi::Matrix{Float64}
    etop::Vector{Float64}
    wcc::Vector{Float64}
    sponge::Vector{Float64}
    bfs::Vector{FilmBaseFlow}
    iu::UnitRange{Int}
    iv::UnitRange{Int}
    iw::UnitRange{Int}
    ip::UnitRange{Int}
    ieta::Int
end

function _sponge_profile(R::Vector{Float64}, W_in::Float64, W_out::Float64, strength::Float64)
    Ra, Rb = first(R), last(R)
    sp = zeros(Float64, length(R))
    for (k, r) in enumerate(R)
        if W_in > 0 && r < Ra + W_in
            s = (Ra + W_in - r) / W_in
            sp[k] = strength * s^3
        elseif W_out > 0 && r > Rb - W_out
            s = (r - (Rb - W_out)) / W_out
            sp[k] = strength * s^3
        end
    end
    return sp
end

"""
    build_hlns_grid(bf_source; R_a, R_b, Nr=301, Nz=24,
                    sponge_in=25.0, sponge_out=30.0, sponge_str=6.0) -> HLNSGrid
"""
function build_hlns_grid(bf_source::Union{DevelopingFilmSolution, AbstractVector{FilmBaseFlow}, FilmBaseFlow};
                         R_a::Real, R_b::Real,
                         Nr::Int=301, Nz::Int=24,
                         sponge_in::Real=25.0, sponge_out::Real=30.0,
                         sponge_str::Real=6.0)
    Ra = Float64(R_a); Rb = Float64(R_b)
    R = collect(range(Ra, Rb; length=Nr))
    dR = R[2] - R[1]
    xi, D_xi, D2_xi = cheb01(Nz)
    Dp_xi = interior_diff_01(Nz)
    etop = p_top_weights(Nz)
    wcc = cc_weights_01(Nz)
    nz = Nz + 1
    np = Nz - 1
    mz = 4 * Nz + 3
    iu = 1:nz
    iv = (nz + 1):(2 * nz)
    iw = (2 * nz + 1):(3 * nz)
    ip = (3 * nz + 1):(4 * nz - 2)
    ieta = 4 * nz - 1

    bfs = Vector{FilmBaseFlow}(undef, Nr)
    if bf_source isa DevelopingFilmSolution
        for (k, rk) in enumerate(R)
            bfs[k] = sample_film_base(station_to_baseflow(bf_source, rk), Nz)
        end
    elseif bf_source isa AbstractVector{FilmBaseFlow}
        length(bf_source) == Nr || error("bf_source vector length must match Nr=$Nr")
        for k in 1:Nr
            bfs[k] = sample_film_base(bf_source[k], Nz)
        end
    else
        bf_u = sample_film_base(bf_source, Nz)
        for k in 1:Nr
            bfs[k] = bf_u
        end
    end
    sp = _sponge_profile(R, Float64(sponge_in), Float64(sponge_out), Float64(sponge_str))
    return HLNSGrid(Nr, Nz, nz, np, mz, Nr * mz, R, dR, xi, D_xi, D2_xi, Dp_xi,
                    etop, wcc, sp, bfs, iu, iv, iw, ip, ieta)
end

"""
    assemble_hlns_operator(grid::HLNSGrid; omega_lab, n_theta, gamma_s, Gamma_g=0.0,
                           flat_lid=false, nonparallel=true, viscous_radial=true,
                           upwind_gamma=0.25, eps_p_coeff=2e-4) -> SparseMatrixCSC

Assemble the global 4th-order radial / spectral-vertical sparse complex linear operator
`L_hlns * q = f` at laboratory-frame frequency `omega_lab` (`omega_rot = omega_lab - n_theta`)
and azimuthal wavenumber `n_theta`.
"""
function assemble_hlns_operator(grid::HLNSGrid;
                                omega_lab::Number,
                                n_theta::Integer,
                                gamma_s::Real,
                                Gamma_g::Real=0.0,
                                flat_lid::Bool=false,
                                nonparallel::Bool=true,
                                viscous_radial::Bool=true,
                                upwind_gamma::Real=0.25,
                                eps_p_coeff::Real=2e-4)
    Nr = grid.Nr; Nz = grid.Nz; nz = grid.nz; mz = grid.mz
    dR = grid.dR
    inv_dR = 1.0 / dR
    inv_dR2 = 1.0 / (dR^2)

    nt = Float64(n_theta)
    om_rot = ComplexF64(omega_lab) - nt
    gs = Float64(gamma_s)
    Gg = Float64(Gamma_g)
    chi_np = nonparallel ? 1.0 : 0.0
    chi_vr = viscous_radial ? 1.0 : 0.0
    gam_u = Float64(upwind_gamma)
    eps_p_c = Float64(eps_p_coeff)

    iu, iv, iw, ip, ieta = grid.iu, grid.iv, grid.iw, grid.ip, grid.ieta

    est_nnz = Nr * mz * 65
    I_idx = Int[]; sizehint!(I_idx, est_nnz)
    J_idx = Int[]; sizehint!(J_idx, est_nnz)
    V_val = ComplexF64[]; sizehint!(V_val, est_nnz)

    @inline function add_entry!(r::Int, c::Int, v::Number)
        cv = ComplexF64(v)
        cv == 0.0 + 0.0im && return
        push!(I_idx, r); push!(J_idx, c); push!(V_val, cv)
    end

    @inline function add_block!(k_row::Int, k_col::Int, B::Matrix{ComplexF64})
        r_off = (k_row - 1) * mz
        c_off = (k_col - 1) * mz
        @inbounds for j in 1:mz, i in 1:mz
            v = B[i, j]
            if v != 0.0 + 0.0im
                push!(I_idx, r_off + i)
                push!(J_idx, c_off + j)
                push!(V_val, v)
            end
        end
    end

    B_m2  = zeros(ComplexF64, mz, mz)
    B_m1  = zeros(ComplexF64, mz, mz)
    B_mid = zeros(ComplexF64, mz, mz)
    B_p1  = zeros(ComplexF64, mz, mz)
    B_p2  = zeros(ComplexF64, mz, mz)

    # Outer boundary stations k = 1 and k = Nr: Dirichlet on (u,v,w,eta) and homogeneous Neumann on p_int
    for k_end in (1, Nr)
        r_off = (k_end - 1) * mz
        k_nb = k_end == 1 ? 2 : (Nr - 1)
        nb_off = (k_nb - 1) * mz
        for idx in iu; add_entry!(r_off + idx, r_off + idx, 1.0); end
        for idx in iv; add_entry!(r_off + idx, r_off + idx, 1.0); end
        for idx in iw; add_entry!(r_off + idx, r_off + idx, 1.0); end
        for idx in ip
            add_entry!(r_off + idx, r_off + idx, 1.0)
            add_entry!(r_off + idx, nb_off + idx, -1.0)
        end
        add_entry!(r_off + ieta, r_off + ieta, 1.0)
    end

    for k in 2:(Nr - 1)
        fill!(B_m2,  0.0 + 0.0im)
        fill!(B_m1,  0.0 + 0.0im)
        fill!(B_mid, 0.0 + 0.0im)
        fill!(B_p1,  0.0 + 0.0im)
        fill!(B_p2,  0.0 + 0.0im)

        use_fd4 = (3 <= k <= Nr - 2)
        # Central 1st derivative stencil weights (m2, m1, 0, p1, p2)
        d1_m2 = use_fd4 ? ( 1.0 / 12.0) * inv_dR :  0.0
        d1_m1 = use_fd4 ? (-8.0 / 12.0) * inv_dR : -0.5 * inv_dR
        d1_0  = 0.0
        d1_p1 = use_fd4 ? ( 8.0 / 12.0) * inv_dR :  0.5 * inv_dR
        d1_p2 = use_fd4 ? (-1.0 / 12.0) * inv_dR :  0.0

        # Central 2nd derivative stencil weights (m2, m1, 0, p1, p2)
        d2_m2 = use_fd4 ? ( -1.0 / 12.0) * inv_dR2 :  0.0
        d2_m1 = use_fd4 ? ( 16.0 / 12.0) * inv_dR2 :  1.0 * inv_dR2
        d2_0  = use_fd4 ? (-30.0 / 12.0) * inv_dR2 : -2.0 * inv_dR2
        d2_p1 = use_fd4 ? ( 16.0 / 12.0) * inv_dR2 :  1.0 * inv_dR2
        d2_p2 = use_fd4 ? ( -1.0 / 12.0) * inv_dR2 :  0.0

        # 5th-order hyper-upwind filter weights (+1, -4, +6, -4, +1) / (60 dR)
        f4_m2 = use_fd4 ? ( 1.0 / 60.0) * gam_u * inv_dR : 0.0
        f4_m1 = use_fd4 ? (-4.0 / 60.0) * gam_u * inv_dR : 0.0
        f4_0  = use_fd4 ? ( 6.0 / 60.0) * gam_u * inv_dR : 0.0
        f4_p1 = use_fd4 ? (-4.0 / 60.0) * gam_u * inv_dR : 0.0
        f4_p2 = use_fd4 ? ( 1.0 / 60.0) * gam_u * inv_dR : 0.0

        Rk = grid.R[k]
        bf = grid.bfs[k]
        H = bf.H
        Hp = chi_np * bf.Hp
        Hpp = chi_np * bf.Hpp
        betak = nt / Rk
        sig_k = grid.sponge[k]
        eps_p = eps_p_c * dR

        Dz = grid.D_xi ./ H
        Dzz = grid.D2_xi ./ (H^2)
        Dpz = grid.Dp_xi ./ H

        U = Rk .* bf.F
        Gr = bf.G_rot
        Gl = bf.G_lab
        W = chi_np .* bf.W
        dUz = Rk .* bf.dF
        dVz = Rk .* bf.dG
        dWz = (bf.model == :developing_film) ? (chi_np .* bf.dW) : bf.dW
        dUdR = if bf.model == :developing_film
            nonparallel ? bf.dU_dR : zeros(Float64, nz)
        else
            bf.F
        end
        cor_v = (bf.model == :developing_film && nonparallel) ? (bf.dV_dR .+ Gr .+ 2.0) : (2.0 .* Gl)

        @inline function add_d1_xi!(r_loc::Int, c_loc::Int, scale::Number)
            sc = ComplexF64(scale)
            sc == 0.0 + 0.0im && return
            B_m1[r_loc, c_loc]  += sc * d1_m1
            B_p1[r_loc, c_loc]  += sc * d1_p1
            if use_fd4
                B_m2[r_loc, c_loc] += sc * d1_m2
                B_p2[r_loc, c_loc] += sc * d1_p2
            end
        end

        @inline function add_conv_d1_xi!(r_loc::Int, c_loc::Int, Uval::Float64)
            Uval == 0.0 && return
            au = abs(Uval)
            B_mid[r_loc, c_loc] += Uval * d1_0 + au * f4_0
            B_m1[r_loc, c_loc]  += Uval * d1_m1 + au * f4_m1
            B_p1[r_loc, c_loc]  += Uval * d1_p1 + au * f4_p1
            if use_fd4
                B_m2[r_loc, c_loc] += Uval * d1_m2 + au * f4_m2
                B_p2[r_loc, c_loc] += Uval * d1_p2 + au * f4_p2
            end
        end

        @inline function add_d2_xi!(r_loc::Int, c_loc::Int, scale::Number)
            sc = ComplexF64(scale)
            sc == 0.0 + 0.0im && return
            B_mid[r_loc, c_loc] += sc * d2_0
            B_m1[r_loc, c_loc]  += sc * d2_m1
            B_p1[r_loc, c_loc]  += sc * d2_p1
            if use_fd4
                B_m2[r_loc, c_loc] += sc * d2_m2
                B_p2[r_loc, c_loc] += sc * d2_p2
            end
        end

        row = 0

        # 1) Interior r-momentum (i = 2 .. Nz)
        for i in 2:Nz
            row += 1
            si = -grid.xi[i] * Hp
            s2i = -grid.xi[i] * Hpp + 2.0 * grid.xi[i] * (Hp^2) / H
            adv0 = -im * om_rot + sig_k + im * nt * Gr[i] + dUdR[i] + betak^2 + chi_vr / (Rk^2)

            B_mid[row, iu[i]] += adv0
            add_conv_d1_xi!(row, iu[i], U[i])
            if chi_vr > 0.0
                add_d2_xi!(row, iu[i], -chi_vr)
                add_d1_xi!(row, iu[i], -chi_vr / Rk)
            end

            c_dz = (W[i] + U[i] * si) - chi_vr * (s2i + si / Rk)
            c_dzz = 1.0 + chi_vr * (si^2)
            @inbounds for j in 1:nz
                B_mid[row, iu[j]] += c_dz * Dz[i, j] - c_dzz * Dzz[i, j]
                if chi_vr > 0.0 && si != 0.0
                    add_d1_xi!(row, iu[j], -2.0 * chi_vr * si * Dz[i, j])
                end
            end
            B_mid[row, iv[i]] += -2.0 * Gl[i] + chi_vr * (2.0im * betak / Rk)
            B_mid[row, iw[i]] += dUz[i]

            add_d1_xi!(row, ip[i - 1], 1.0)
            if si != 0.0
                @inbounds for j in 1:grid.np
                    B_mid[row, ip[j]] += si * Dpz[i - 1, j]
                end
            end
        end

        # 2) Interior theta-momentum (i = 2 .. Nz)
        for i in 2:Nz
            row += 1
            si = -grid.xi[i] * Hp
            s2i = -grid.xi[i] * Hpp + 2.0 * grid.xi[i] * (Hp^2) / H
            adv0 = -im * om_rot + sig_k + im * nt * Gr[i] + bf.F[i] + betak^2 + chi_vr / (Rk^2)

            B_mid[row, iv[i]] += adv0
            add_conv_d1_xi!(row, iv[i], U[i])
            if chi_vr > 0.0
                add_d2_xi!(row, iv[i], -chi_vr)
                add_d1_xi!(row, iv[i], -chi_vr / Rk)
            end

            c_dz = (W[i] + U[i] * si) - chi_vr * (s2i + si / Rk)
            c_dzz = 1.0 + chi_vr * (si^2)
            @inbounds for j in 1:nz
                B_mid[row, iv[j]] += c_dz * Dz[i, j] - c_dzz * Dzz[i, j]
                if chi_vr > 0.0 && si != 0.0
                    add_d1_xi!(row, iv[j], -2.0 * chi_vr * si * Dz[i, j])
                end
            end
            B_mid[row, iu[i]] += cor_v[i] - chi_vr * (2.0im * betak / Rk)
            B_mid[row, iw[i]] += dVz[i]
            B_mid[row, ip[i - 1]] += im * betak
        end

        # 3) Interior zeta-momentum (i = 2 .. Nz)
        for i in 2:Nz
            row += 1
            si = -grid.xi[i] * Hp
            s2i = -grid.xi[i] * Hpp + 2.0 * grid.xi[i] * (Hp^2) / H
            adv0 = -im * om_rot + sig_k + im * nt * Gr[i] + dWz[i] + betak^2

            B_mid[row, iw[i]] += adv0
            add_conv_d1_xi!(row, iw[i], U[i])
            if chi_vr > 0.0
                add_d2_xi!(row, iw[i], -chi_vr)
                add_d1_xi!(row, iw[i], -chi_vr / Rk)
            end

            c_dz = (W[i] + U[i] * si) - chi_vr * (s2i + si / Rk)
            c_dzz = 1.0 + chi_vr * (si^2)
            @inbounds for j in 1:nz
                B_mid[row, iw[j]] += c_dz * Dz[i, j] - c_dzz * Dzz[i, j]
                if chi_vr > 0.0 && si != 0.0
                    add_d1_xi!(row, iw[j], -2.0 * chi_vr * si * Dz[i, j])
                end
            end
            @inbounds for j in 1:grid.np
                B_mid[row, ip[j]] += Dpz[i - 1, j]
            end
        end

        # 4) Interior continuity (i = 2 .. Nz) + O(dR^5) 4th-difference Brezzi-Pitkaranta filter
        for i in 2:Nz
            row += 1
            si = -grid.xi[i] * Hp
            B_mid[row, iu[i]] += 1.0 / Rk
            add_d1_xi!(row, iu[i], 1.0)
            if si != 0.0
                @inbounds for j in 1:nz
                    B_mid[row, iu[j]] += si * Dz[i, j]
                end
            end
            B_mid[row, iv[i]] += im * betak
            @inbounds for j in 1:nz
                B_mid[row, iw[j]] += Dz[i, j]
            end
            if eps_p != 0.0
                if use_fd4
                    B_m2[row, ip[i - 1]]  += 1.0 * eps_p
                    B_m1[row, ip[i - 1]]  -= 4.0 * eps_p
                    B_mid[row, ip[i - 1]] += 6.0 * eps_p
                    B_p1[row, ip[i - 1]]  -= 4.0 * eps_p
                    B_p2[row, ip[i - 1]]  += 1.0 * eps_p
                else
                    B_m1[row, ip[i - 1]]  -= eps_p
                    B_mid[row, ip[i - 1]] += 2.0 * eps_p
                    B_p1[row, ip[i - 1]]  -= eps_p
                end
            end
        end

        # 5) Disk wall no-slip (xi = 0, i = 1)
        row += 1; B_mid[row, iu[1]] = 1.0
        row += 1; B_mid[row, iv[1]] = 1.0
        row += 1; B_mid[row, iw[1]] = 1.0

        if flat_lid
            row += 1; B_mid[row, iw[nz]] = -1.0
            row += 1; B_mid[row, iu] .= Dz[nz, :]
            row += 1; B_mid[row, iv] .= Dz[nz, :]
            row += 1; B_mid[row, ieta] = 1.0
        else
            dUr_top = (bf.model == :developing_film) ? (chi_np * bf.dU_dR[nz]) : (chi_np * bf.F[nz])
            dVr_top = (bf.model == :developing_film) ? (chi_np * bf.dV_dR[nz]) : (chi_np * Gr[nz])

            # 6) Free-surface kinematic BC (xi = 1, i = nz)
            row += 1
            B_mid[row, ieta] += -im * om_rot + sig_k + im * nt * Gr[nz] - dWz[nz] + Hp * dUz[nz]
            add_conv_d1_xi!(row, ieta, U[nz])
            B_mid[row, iu[nz]] += Hp
            B_mid[row, iw[nz]] += -1.0

            # 7) Free-surface radial tangential stress BC (xi = 1, i = nz)
            # (1 + 2*Hp^2) du/dzeta + dw/dR|_xi + Hp * dw/dzeta - 2*Hp * du/dR|_xi
            # - (4*dU_dR_top + 2*chi_np*F_top) * deta/dR + (R*d2F_top - i*beta*(dV_dR_top - chi_np*Gr_top))*eta = 0
            row += 1
            @inbounds for j in 1:nz
                B_mid[row, iu[j]] += (1.0 + 2.0 * Hp^2) * Dz[nz, j]
                if Hp != 0.0
                    B_mid[row, iw[j]] += Hp * Dz[nz, j]
                end
            end
            add_d1_xi!(row, iw[nz], 1.0)
            if Hp != 0.0
                add_d1_xi!(row, iu[nz], -2.0 * Hp)
            end
            B_mid[row, ieta] += Rk * bf.d2F_top - im * betak * (dVr_top - chi_np * Gr[nz])
            if chi_np > 0.0
                add_d1_xi!(row, ieta, -(4.0 * dUr_top + 2.0 * chi_np * bf.F[nz]))
            end

            # 8) Free-surface azimuthal tangential stress BC (xi = 1, i = nz)
            # (1 + Hp^2) dv/dzeta + i*beta*w - Hp*(dv/dR|_xi - v/R + i*beta*u)
            # - (dV_dR_top - chi_np*Gr_top)*deta/dR + (R*d2G_top - 2*i*beta*(chi_np*F_top - dWz_top))*eta = 0
            row += 1
            @inbounds for j in 1:nz
                B_mid[row, iv[j]] += (1.0 + Hp^2) * Dz[nz, j]
            end
            B_mid[row, iw[nz]] += im * betak
            if Hp != 0.0
                add_d1_xi!(row, iv[nz], -Hp)
                B_mid[row, iv[nz]] += Hp / Rk
                B_mid[row, iu[nz]] += -im * betak * Hp
            end
            B_mid[row, ieta] += Rk * bf.d2G_top - 2.0im * betak * (chi_np * bf.F[nz] - dWz[nz])
            if chi_np > 0.0
                add_d1_xi!(row, ieta, -(dVr_top - chi_np * Gr[nz]))
            end

            # 9) Free-surface normal stress jump BC (xi = 1, i = nz)
            # p_top - 2*dw/dzeta + 2*Hp*(du/dzeta + dw/dR|_xi - Hp*dw/dzeta)
            # - (Gg + gs*beta^2)*eta + gs*(d^2 eta/dR^2 + (1/R) deta/dR) = 0
            row += 1
            B_mid[row, ip] .= grid.etop
            @inbounds for j in 1:nz
                B_mid[row, iw[j]] += (-2.0 - 2.0 * Hp^2) * Dz[nz, j]
                if Hp != 0.0
                    B_mid[row, iu[j]] += 2.0 * Hp * Dz[nz, j]
                end
            end
            if Hp != 0.0
                add_d1_xi!(row, iw[nz], 2.0 * Hp)
            end
            B_mid[row, ieta] += -(Gg + gs * betak^2)
            if gs != 0.0
                add_d2_xi!(row, ieta, gs)
                add_d1_xi!(row, ieta, gs / Rk)
            end
        end

        @assert row == mz
        add_block!(k, k, B_mid)
        add_block!(k, k - 1, B_m1)
        add_block!(k, k + 1, B_p1)
        if use_fd4
            add_block!(k, k - 2, B_m2)
            add_block!(k, k + 2, B_p2)
        end
    end

    return sparse(I_idx, J_idx, V_val, grid.M_tot, grid.M_tot)
end

"""
    boundary_displacement_l2_norm(grid::HLNSGrid; R_center::Real, width::Real, amp::Real) -> Float64

Cylindrical area-weighted L2 norm `(int |delta_h(R)|^2 R dR)^(1/2)` of a Gaussian
boundary geometric perturbation `delta_h(R) = amp * exp(-0.5 * ((R - R_center)/width)^2)`.
"""
function boundary_displacement_l2_norm(grid::HLNSGrid; R_center::Real, width::Real, amp::Real)
    Rc = Float64(R_center); Wd = Float64(width); af = Float64(amp)
    acc = 0.0
    for k in 2:(grid.Nr - 1)
        dh = af * exp(-0.5 * ((grid.R[k] - Rc) / Wd)^2)
        acc += grid.R[k] * grid.dR * abs2(dh)
    end
    return sqrt(max(acc, 1e-300))
end

"""
    distributor_geometric_rhs(grid::HLNSGrid; R_center, width=7.0, delta_h=0.01, n_theta=0) -> Vector{ComplexF64}

Physically calibrated linearized kinematic mass-flux modulation induced by a stationary
inlet distributor / weir lip geometric runout of dimensionless displacement height
`delta_h = a_tilde / delta` (same length units `delta` as `wall_roughness_rhs`!):
  `f_kin(R) = (1/R) d/dR [ R * U_s(R) * dh(R) ] + i * (n_theta / R) * V_lab,s(R) * dh(R)`.
"""
function distributor_geometric_rhs(grid::HLNSGrid; R_center::Real, width::Real=7.0,
                                   delta_h::Real=0.01, n_theta::Integer=0)
    rhs = zeros(ComplexF64, grid.M_tot)
    Rc = Float64(R_center); Wd = Float64(width); dh0 = Float64(delta_h); nt = Float64(n_theta)
    row_kin = 4 * grid.Nz
    Nr = grid.Nr
    dh_vec = [dh0 * exp(-0.5 * ((grid.R[k] - Rc) / Wd)^2) for k in 1:Nr]
    flux_r = [grid.R[k] * (grid.R[k] * grid.bfs[k].F[end]) * dh_vec[k] for k in 1:Nr]

    for k in 2:(Nr - 1)
        abs(dh_vec[k]) < 1e-15 && continue
        Rk = grid.R[k]
        dflux_dR = if 3 <= k <= Nr - 2
            (-flux_r[k + 2] + 8.0 * flux_r[k + 1] - 8.0 * flux_r[k - 1] + flux_r[k - 2]) / (12.0 * grid.dR)
        else
            (flux_r[k + 1] - flux_r[k - 1]) / (2.0 * grid.dR)
        end
        Vl_top = Rk * grid.bfs[k].G_lab[end]
        off = (k - 1) * grid.mz
        rhs[off + row_kin] = (dflux_dR / Rk) + im * (nt / Rk) * Vl_top * dh_vec[k]
    end
    return rhs
end

"""
    nozzle_imperfection_rhs(grid::HLNSGrid; R_center, width=8.0, amp=1.0) -> Vector{ComplexF64}

Direct Gaussian kinematic surface velocity source `w_src(R) = amp * exp(-0.5*((R-R_center)/width)^2)`
retained for uncoupled uniform-film benchmark validation (`H1`). For commensurate physical
comparison against disk-wall roughness, use `distributor_geometric_rhs`.
"""
function nozzle_imperfection_rhs(grid::HLNSGrid; R_center::Real, width::Real=8.0, amp::Real=1.0)
    rhs = zeros(ComplexF64, grid.M_tot)
    Rc = Float64(R_center); Wd = Float64(width)
    row_kin = 4 * grid.Nz
    for k in 2:(grid.Nr - 1)
        env = amp * exp(-0.5 * ((grid.R[k] - Rc) / Wd)^2)
        abs(env) < 1e-14 && continue
        off = (k - 1) * grid.mz
        rhs[off + row_kin] = env
    end
    return rhs
end

"""
    wall_roughness_rhs(grid::HLNSGrid; R_center, width=7.0, h_rough=0.01) -> Vector{ComplexF64}

Exact linearized wall-transpiration Taylor BC (`u(0) = -h_r * dU/dzeta(0)`,
`v(0) = -h_r * dV_rot/dzeta(0)`) for a disk-fixed micro-roughness patch of height
`h_rough = h_tilde / delta` (`omega_rot = 0` => `omega_lab = +n_theta`).
"""
function wall_roughness_rhs(grid::HLNSGrid; R_center::Real, width::Real=7.0, h_rough::Real=0.01)
    rhs = zeros(ComplexF64, grid.M_tot)
    Rc = Float64(R_center); Wd = Float64(width); hr = Float64(h_rough)
    row_u0 = 4 * (grid.Nz - 1) + 1
    row_v0 = 4 * (grid.Nz - 1) + 2
    for k in 2:(grid.Nr - 1)
        hr_k = hr * exp(-0.5 * ((grid.R[k] - Rc) / Wd)^2)
        abs(hr_k) < 1e-14 && continue
        bf = grid.bfs[k]; Rk = grid.R[k]
        off = (k - 1) * grid.mz
        rhs[off + row_u0] = -hr_k * (Rk * bf.dF[1])
        rhs[off + row_v0] = -hr_k * (Rk * bf.dG[1])
    end
    return rhs
end

solve_hlns_forcing(L::SparseMatrixCSC, rhs::AbstractVector) = L \ Vector{ComplexF64}(rhs)

"""
    extract_hlns_fields(grid::HLNSGrid, q::AbstractVector)

Unpack global state vector `q` into `(R, eta, u_surf, v_surf, w_surf, E_kin_r)`.
"""
function extract_hlns_fields(grid::HLNSGrid, q::AbstractVector)
    Nr = grid.Nr; mz = grid.mz; nz = grid.nz
    eta = zeros(ComplexF64, Nr)
    u_surf = zeros(ComplexF64, Nr)
    v_surf = zeros(ComplexF64, Nr)
    w_surf = zeros(ComplexF64, Nr)
    E_kin_r = zeros(Float64, Nr)
    for k in 1:Nr
        off = (k - 1) * mz
        uk = view(q, (off .+ grid.iu))
        vk = view(q, (off .+ grid.iv))
        wk = view(q, (off .+ grid.iw))
        eta[k] = q[off + grid.ieta]
        u_surf[k] = uk[nz]
        v_surf[k] = vk[nz]
        w_surf[k] = wk[nz]
        Hk = grid.bfs[k].H
        E_kin_r[k] = Hk * sum(grid.wcc .* (abs2.(uk) .+ abs2.(vk) .+ abs2.(wk)))
    end
    return (R=grid.R, eta=eta, u_surf=u_surf, v_surf=v_surf, w_surf=w_surf, E_kin_r=E_kin_r)
end

"""
    solve_multiscale_wkb(grid::HLNSGrid; k_start::Int, k_stop::Int, alpha_seed::ComplexF64,
                         omega_lab::Number, n_theta::Integer, gamma_s::Real, Gamma_g::Real=0.0,
                         nonparallel::Bool=true, viscous_radial::Bool=true)

Compute both 0th-order local parallel WKB (`exp(i int alpha_0(R) dR)`) and 1st-order
multi-scale adjoint WKB (`A'(R)/A(R) = - <q_adj, L_1 d(q_0)/dR|_xi + L_np q_0> / <q_adj, L_1 q_0>`)
along stations `k_start : k_stop` on `grid` (Gaster 1974; Saric & Nayfeh 1975; Lingwood 1997).
Normalizes the local spatial eigenfunction `q_0(xi; R)` unambiguously by `eta_0 == 1`, so `|A(R)|`
directly predicts `|eta(R)| / |eta(R_start)|` including eigenfunction shape distortion and
radial film thinning!
"""
function solve_multiscale_wkb(grid::HLNSGrid;
                              k_start::Int, k_stop::Int,
                              alpha_seed::ComplexF64,
                              omega_lab::Number,
                              n_theta::Integer,
                              gamma_s::Real,
                              Gamma_g::Real=0.0,
                              nonparallel::Bool=true,
                              viscous_radial::Bool=true)
    nt = Float64(n_theta)
    om_rot = ComplexF64(omega_lab) - nt
    gs = Float64(gamma_s)
    Gg = Float64(Gamma_g)
    Nz = grid.Nz; nz = grid.nz; mz = grid.mz
    iu, iv, iw, ip, ieta = grid.iu, grid.iv, grid.iw, grid.ip, grid.ieta

    n_st = k_stop - k_start + 1
    Rs = grid.R[k_start:k_stop]
    alphas_0 = Vector{ComplexF64}(undef, n_st)
    q0_mat   = Matrix{ComplexF64}(undef, mz, n_st)
    qadj_mat = Matrix{ComplexF64}(undef, mz, n_st)
    ops_0    = Vector{Any}(undef, n_st)

    a_cur = alpha_seed
    for (idx, k) in enumerate(k_start:k_stop)
        Rk = grid.R[k]
        bfk = grid.bfs[k]
        # 0th-order local frozen-parallel spatial pencil (no H' or dU/dR non-parallel terms)
        op0 = assemble_spatial_pencil(bfk; R=Rk, omega=om_rot, n_theta=nt,
                                      gamma_s=gs, Gamma_g=Gg,
                                      nonparallel_strain=false, include_W_base=false,
                                      viscous_curvature=viscous_radial, N=Nz)
        ak, vk = refine_spatial_mode(op0, a_cur; tol=1e-12, maxit=18)
        P0 = op0.L0 .+ ak .* op0.L1 .+ (ak^2) .* op0.L2
        res = norm(P0 * vk)
        if res > 1e-6
            # Fallback to nearby shift search so branch tracking never freezes on a stale station!
            Fsv_try = svd(P0)
            vk = Vector{ComplexF64}(Fsv_try.V[:, end])
            ak, vk = refine_spatial_mode(op0, ak; tol=1e-12, maxit=25)
            P0 = op0.L0 .+ ak .* op0.L1 .+ (ak^2) .* op0.L2
        end
        # Normalize right eigenvector so q_0[ieta] == 1.0 + 0.0im!
        vk ./= vk[ieta]
        # Left eigenvector u_adj such that u_adj^H * P0 = 0
        Fsv = svd(P0)
        uk = Vector{ComplexF64}(Fsv.U[:, end])

        alphas_0[idx] = ak
        q0_mat[:, idx] .= vk
        qadj_mat[:, idx] .= uk
        ops_0[idx] = op0
        a_cur = ak
    end

    # Compute 1st-order multi-scale WKB correction alpha_1(R) = i * A'(R)/A(R)
    # In HLNS: (P_0(alpha_0) + (-i * P_0'(alpha_0)) d/dR|_xi - L2 d^2/dR^2|_xi + delta_L_np) (A(R) q_0(xi; R) e^{i int alpha_0}) = 0
    # Note: for q(R) = f(R) e^{i int alpha_0 dR},
    #   d/dR (f e^{i int alpha_0}) = (i alpha_0 f + f') e^{i int alpha_0}
    #   d^2/dR^2 (f e^{i int alpha_0}) = (-alpha_0^2 f + 2 i alpha_0 f' + i alpha_0' f + f'') e^{i int alpha_0}
    # Since L1_pencil = i * M_R1 and L2_pencil = -M_R2 (so P(alpha) = M_0 + (i alpha) M_R1 + (-alpha^2) M_R2 = L0 + alpha L1 + alpha^2 L2):
    #   M_R1 = -i * L1,   M_R2 = -L2,   P'(alpha_0) = L1 + 2 alpha_0 L2 = i * (M_R1 + 2 i alpha_0 M_R2)!
    # Therefore the O(1/R) solvability equation for A'(R)/A(R) is EXACTLY:
    #   (-i * P'(alpha_0)) (A' q_0 + A q_0') + (-i * alpha_0' * L2) (A q_0) + A * (delta_L_np * q_0) = 0
    #   => A'/A = - <u_adj, (-i P'(alpha_0)) q_0' + (-i alpha_0' L2 + delta_L_np) q_0> / <u_adj, (-i P'(alpha_0)) q_0> !
    alpha_1 = zeros(ComplexF64, n_st)
    dR = grid.dR

    for idx in 1:n_st
        k = k_start + idx - 1
        Rk = grid.R[k]
        bf = grid.bfs[k]
        op0 = ops_0[idx]
        ak = alphas_0[idx]
        q0 = view(q0_mat, :, idx)
        u_adj = view(qadj_mat, :, idx)

        # Radial derivative dq_0/dR|_xi and d(alpha_0)/dR
        dq0_dR = if idx == 1
            (q0_mat[:, 2] .- q0_mat[:, 1]) ./ dR
        elseif idx == n_st
            (q0_mat[:, n_st] .- q0_mat[:, n_st - 1]) ./ dR
        else
            (q0_mat[:, idx + 1] .- q0_mat[:, idx - 1]) ./ (2.0 * dR)
        end
        da0_dR = if idx == 1
            (alphas_0[2] - alphas_0[1]) / dR
        elseif idx == n_st
            (alphas_0[n_st] - alphas_0[n_st - 1]) / dR
        else
            (alphas_0[idx + 1] - alphas_0[idx - 1]) / (2.0 * dR)
        end

        Pp = op0.L1 .+ (2.0 * ak) .* op0.L2
        M_eff = (-im) .* Pp

        # Evaluate delta_L_np * q_0 (difference between HLNS local+slope terms at alpha=ak and frozen op0)
        dnp_q = zeros(ComplexF64, mz)
        if nonparallel
            H = bf.H; Hp = bf.Hp; Hpp = bf.Hpp
            betak = nt / Rk
            Dz = grid.D_xi ./ H; Dzz = grid.D2_xi ./ (H^2); Dpz = grid.Dp_xi ./ H
            U = Rk .* bf.F; Gr = bf.G_rot; Gl = bf.G_lab; W = bf.W
            dUz = Rk .* bf.dF; dWz = bf.dW
            dUdR = (bf.model == :developing_film) ? bf.dU_dR : bf.F
            dUdR_0 = (bf.model == :developing_film) ? zeros(Float64, nz) : bf.F
            cor_diff = (bf.model == :developing_film) ? (bf.dV_dR .+ Gr .+ 2.0 .- 2.0 .* Gl) : zeros(Float64, nz)
            chi_vr = viscous_radial ? 1.0 : 0.0

            u_v = view(q0, iu); v_v = view(q0, iv); w_v = view(q0, iw); p_v = view(q0, ip); eta_v = q0[ieta]
            du_z = Dz * u_v; dv_z = Dz * v_v; dw_z = Dz * w_v
            d2u_z = Dzz * u_v; d2v_z = Dzz * v_v; d2w_z = Dzz * w_v
            dp_z = Dpz * p_v

            r_id = 0
            for i in 2:Nz
                r_id += 1
                si = -grid.xi[i] * Hp
                s2i = -grid.xi[i] * Hpp + 2.0 * grid.xi[i] * (Hp^2) / H
                c_dz_np = (W[i] + U[i] * si) - chi_vr * (s2i + si / Rk + 2.0im * ak * si)
                dnp_q[r_id] = (dUdR[i] - dUdR_0[i]) * u_v[i] + c_dz_np * du_z[i] - (chi_vr * si^2) * d2u_z[i] + si * dp_z[i - 1]
            end
            for i in 2:Nz
                r_id += 1
                si = -grid.xi[i] * Hp
                s2i = -grid.xi[i] * Hpp + 2.0 * grid.xi[i] * (Hp^2) / H
                c_dz_np = (W[i] + U[i] * si) - chi_vr * (s2i + si / Rk + 2.0im * ak * si)
                dnp_q[r_id] = cor_diff[i] * u_v[i] + c_dz_np * dv_z[i] - (chi_vr * si^2) * d2v_z[i]
            end
            for i in 2:Nz
                r_id += 1
                si = -grid.xi[i] * Hp
                s2i = -grid.xi[i] * Hpp + 2.0 * grid.xi[i] * (Hp^2) / H
                c_dz_np = (W[i] + U[i] * si) - chi_vr * (s2i + si / Rk + 2.0im * ak * si)
                dnp_q[r_id] = dWz[i] * w_v[i] + c_dz_np * dw_z[i] - (chi_vr * si^2) * d2w_z[i]
            end
            for i in 2:Nz
                r_id += 1
                si = -grid.xi[i] * Hp
                dnp_q[r_id] = si * du_z[i]
            end
            r_id += 3 # wall BCs
            # Kinematic BC
            r_id += 1
            dnp_q[r_id] = (-dWz[nz] + Hp * dUz[nz]) * eta_v + Hp * u_v[nz]
            # Radial tangential stress BC
            r_id += 1
            dUr_top = (bf.model == :developing_film) ? bf.dU_dR[nz] : bf.F[nz]
            dVr_top = (bf.model == :developing_film) ? bf.dV_dR[nz] : Gr[nz]
            dnp_q[r_id] = 2.0 * Hp^2 * du_z[nz] + Hp * dw_z[nz] - 2.0im * ak * Hp * u_v[nz] -
                          im * ak * (4.0 * dUr_top + 2.0 * bf.F[nz]) * eta_v -
                          im * betak * (dVr_top - Gr[nz]) * eta_v
            # Azimuthal tangential stress BC
            r_id += 1
            dnp_q[r_id] = Hp^2 * dv_z[nz] - Hp * (im * ak * v_v[nz] - v_v[nz] / Rk + im * betak * u_v[nz]) -
                          im * ak * (dVr_top - Gr[nz]) * eta_v - 2.0im * betak * (bf.F[nz] - dWz[nz]) * eta_v
            # Normal stress BC (also include capillary 1/R * i*ak*gs*eta if not in L0/L2)
            r_id += 1
            dnp_q[r_id] = 2.0 * Hp * (du_z[nz] + im * ak * w_v[nz] - Hp * dw_z[nz]) + gs * (im * ak / Rk) * eta_v
        else
            # Even in parallel mode, HLNS normal stress includes cylindrical capillary (1/R) d(eta)/dR!
            dnp_q[mz] = gs * (im * ak / Rk) * q0[ieta]
        end

        num = dot(u_adj, M_eff * dq0_dR .+ ((-im * da0_dR) .* (op0.L2 * q0)) .+ dnp_q)
        den = dot(u_adj, M_eff * q0)
        dA_over_A = -num / den
        # Effective complex wavenumber alpha_eff = alpha_0 - i * (A'/A), so d(ln eta)/dR = i * alpha_eff!
        alpha_1[idx] = -im * dA_over_A
    end

    # Integrate WKB0 and WKB1 envelopes from Rs[1]
    amp_wkb0 = ones(Float64, n_st)
    amp_wkb1 = ones(ComplexF64, n_st)
    int0 = 0.0 + 0.0im
    int1 = 0.0 + 0.0im
    for idx in 2:n_st
        int0 += 0.5 * (alphas_0[idx - 1] + alphas_0[idx]) * dR
        int1 += 0.5 * ((alphas_0[idx - 1] + alpha_1[idx - 1]) + (alphas_0[idx] + alpha_1[idx])) * dR
        amp_wkb0[idx] = abs(exp(im * int0))
        amp_wkb1[idx] = exp(im * int1)
    end

    return (R=Rs, alpha_0=alphas_0, alpha_1=alpha_1, alpha_wkb1=alphas_0 .+ alpha_1,
            amp_wkb0=amp_wkb0, amp_wkb1=abs.(amp_wkb1), field_wkb1=amp_wkb1)
end

"""
    compute_hlns_resolvent(grid::HLNSGrid, L::SparseMatrixCSC;
                           R_in_window, R_out_window, gamma_s, Gamma_g=0.0, n_theta=0,
                           n_subspace=8, n_iter=16, tol_subspace=1e-7, seed=42)

Compute the global energy-norm input-output harmonic resolvent singular values
`sigma_1 >= sigma_2 >= ...` of `C_out * L^(-1) * B_in` using exact discrete mechanical
energy output norm:
  `||q||_E^2 = int [ int_0^H (|u|^2 + |v|^2 + |w|^2) dzeta + (Gamma_g + gamma_s*beta^2)|eta|^2 + gamma_s |d(eta)/dR|^2 ] R dR`
and randomized block power/subspace iteration with explicit `sigma_2` convergence tracking.
"""
function compute_hlns_resolvent(grid::HLNSGrid, L::SparseMatrixCSC;
                                R_in_window::Tuple{Real,Real},
                                R_out_window::Tuple{Real,Real},
                                gamma_s::Real,
                                Gamma_g::Real=0.0,
                                n_theta::Integer=0,
                                n_subspace::Int=8,
                                n_iter::Int=16,
                                tol_subspace::Real=1e-7,
                                seed::Int=42)
    Nr = grid.Nr; Nz = grid.Nz; nz = grid.nz; mz = grid.mz
    dR = grid.dR
    gs = Float64(gamma_s); Gg = Float64(Gamma_g); nt = Float64(n_theta)

    # Assemble exact sparse output energy factor C_out (n_out x M_tot) so ||C_out * q||_2^2 == 2 * E_mech
    I_c = Int[]; J_c = Int[]; V_c = Float64[]
    out_row = 0

    in_rows = Int[]
    w_f = Float64[]
    n_mom_per_comp = Nz - 1

    for k in 2:(Nr - 1)
        rk = grid.R[k]
        Hk = grid.bfs[k].H
        off = (k - 1) * mz
        if R_out_window[1] <= rk <= R_out_window[2]
            for j in 1:nz
                wt = rk * dR * Hk * grid.wcc[j]
                if wt > 0.0
                    sw = sqrt(wt)
                    for idx_v in (grid.iu[j], grid.iv[j], grid.iw[j])
                        out_row += 1
                        push!(I_c, out_row); push!(J_c, off + idx_v); push!(V_c, sw)
                    end
                end
            end
            betak = nt / rk
            wt_pot0 = rk * dR * max(0.0, Gg + gs * betak^2)
            if wt_pot0 > 0.0
                out_row += 1
                push!(I_c, out_row); push!(J_c, off + grid.ieta); push!(V_c, sqrt(wt_pot0))
            end
            # Radial capillary surface-gradient potential energy: rk * dR * gs * |d(eta)/dR|^2
            if gs > 0.0
                sw_cap = sqrt(rk * dR * gs) / (2.0 * dR)
                out_row += 1
                push!(I_c, out_row); push!(J_c, k * mz + grid.ieta);       push!(V_c,  sw_cap)
                push!(I_c, out_row); push!(J_c, (k - 2) * mz + grid.ieta); push!(V_c, -sw_cap)
            end
        end

        if R_in_window[1] <= rk <= R_in_window[2]
            for i in 2:Nz
                wt = rk * dR * Hk * grid.wcc[i]
                r_rmom = off + (i - 1)
                r_tmom = off + n_mom_per_comp + (i - 1)
                r_zmom = off + 2 * n_mom_per_comp + (i - 1)
                push!(in_rows, r_rmom); push!(w_f, wt)
                push!(in_rows, r_tmom); push!(w_f, wt)
                push!(in_rows, r_zmom); push!(w_f, wt)
            end
        end
    end

    C_out = sparse(I_c, J_c, V_c, out_row, grid.M_tot)
    C_out_T = sparse(transpose(C_out))
    inv_sqrt_w_f = 1.0 ./ sqrt.(w_f)
    n_in = length(in_rows)

    F_lu = lu(L)
    F_adj = adjoint(F_lu)

    rhs_buf = zeros(ComplexF64, grid.M_tot)
    adj_buf = zeros(ComplexF64, grid.M_tot)

    function apply_Hw(u_tilde::AbstractVector{ComplexF64})
        fill!(rhs_buf, 0.0 + 0.0im)
        @inbounds for m in 1:n_in
            rhs_buf[in_rows[m]] = inv_sqrt_w_f[m] * u_tilde[m]
        end
        q = F_lu \ rhs_buf
        return C_out * q
    end

    function apply_Hw_adj(y_tilde::AbstractVector{ComplexF64})
        mul!(adj_buf, C_out_T, y_tilde)
        lam = F_adj \ adj_buf
        u_out = Vector{ComplexF64}(undef, n_in)
        @inbounds for m in 1:n_in
            u_out[m] = inv_sqrt_w_f[m] * lam[in_rows[m]]
        end
        return u_out
    end

    rng = MersenneTwister(seed)
    p = min(n_subspace, n_in)
    U = Matrix(qr(randn(rng, ComplexF64, n_in, p)).Q)
    Y = zeros(ComplexF64, out_row, p)

    s1_prev = 0.0; s2_prev = 0.0; rel_drift_s2 = Inf
    iters_used = 0
    for it in 1:n_iter
        iters_used = it
        for j in 1:p
            Y[:, j] .= apply_Hw(view(U, :, j))
        end
        sv_it = svd(Y)
        s1_cur = sv_it.S[1]
        s2_cur = length(sv_it.S) >= 2 ? sv_it.S[2] : 0.0
        if it >= 3
            d1 = abs(s1_cur - s1_prev) / max(s1_cur, 1e-30)
            d2 = abs(s2_cur - s2_prev) / max(s2_cur, 1e-30)
            rel_drift_s2 = max(d1, d2)
            if rel_drift_s2 < tol_subspace
                break
            end
        end
        s1_prev, s2_prev = s1_cur, s2_cur
        Q_y = Matrix(qr(Y).Q)
        for j in 1:p
            U[:, j] .= apply_Hw_adj(view(Q_y, :, j))
        end
        U = Matrix(qr(U).Q)
    end

    for j in 1:p
        Y[:, j] .= apply_Hw(view(U, :, j))
    end
    sv = svd(Y)
    sigmas = sv.S
    u1_tilde = U * sv.Vt[1, :]
    fill!(rhs_buf, 0.0 + 0.0im)
    for m in 1:n_in
        rhs_buf[in_rows[m]] = inv_sqrt_w_f[m] * u1_tilde[m]
    end
    f_opt = copy(rhs_buf)
    q_opt = F_lu \ f_opt
    return (sigmas=sigmas, sigma1=sigmas[1],
            sigma2=(length(sigmas) >= 2 ? sigmas[2] : 0.0),
            sigma3=(length(sigmas) >= 3 ? sigmas[3] : 0.0),
            rel_drift_s2=rel_drift_s2, iters_used=iters_used,
            f_opt=f_opt, q_opt=q_opt)
end

end # module
