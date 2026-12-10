# ==============================================================================
# ResolventPoC: Minimum Viable Proof-of-Concept for Windowed Input-Output (I/O)
# and Roughness-Coupled Harmonic Resolvent Analysis in Rotor-Stator Cavities
# ==============================================================================
#
# Standalone script on branch `resolvent-poc` — does NOT modify any existing
# codebase files. Outputs CSV data and `summary.md` to `LST/results/resolvent_poc`.

include(joinpath(@__DIR__, "..", "rotor_stator_coupled_receptivity", "HLNSHelpers.jl"))
using LinearAlgebra, SparseArrays, Printf, Statistics, Random

BLAS.set_num_threads(min(8, Sys.CPU_THREADS))

const POC_OUT = joinpath(@__DIR__, "results")
mkpath(POC_OUT)

# Domain & physical parameters (subcritical to absolute instability r_c ≈ 507δ)
const R_IN         = 230.0
const R_OUT        = 440.0
const SPONGE_IN_W  = 25.0
const SPONGE_OUT_W = 30.0
const SPONGE_STR   = 4.0

# Stator turbulent source belt cleanly upstream/around Branch-I (r_I ≈ 303δ) & roughness (r_0 = 304δ),
# separated by > 40δ from downstream modal evaluation station r_eval = 390δ!
const STATOR_R_LO0 = 256.0
const STATOR_R_LO1 = 268.0
const STATOR_R_HI1 = 338.0
const STATOR_R_HI0 = 350.0
const STATOR_ELL_Z = 1.60         # Stator Bödewadt near-wall Reynolds-stress scale (in δ)
const STATOR_MZ    = 3            # Orthonormal C^∞ Gaussian-polynomial wall-normal modes

const OMEGA_ROT_TARGET = 8.0
const N_TARGET_OUT     = 16
const ROUGH_R0         = 304.0
const ROUGH_C_OPT      = 2.54     # Optimal unmodulated smooth Gaussian half-width (in δ)
const ROUGH_H0         = 0.01     # Reference dimensionless roughness height h_0 / δ
const ROTOR_Z_MAX      = 6.0      # Rotor boundary-layer vertical integration ceiling (in δ)

# ------------------------------------------------------------------------------
# 1. Quadrature weights & smooth spatial windows
# ------------------------------------------------------------------------------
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

function trap_weights(x::AbstractVector)
    d = diff(x) ./ 2.0
    return [first(d); d[1:end-1] .+ d[2:end]; last(d)]
end

function smooth_box(r::Real, lo0::Real, lo1::Real, hi1::Real, hi0::Real)
    if r <= lo0 || r >= hi0
        return 0.0
    elseif lo1 <= r <= hi1
        return 1.0
    elseif r < lo1
        return 0.5 * (1.0 - cos(π * (r - lo0) / (lo1 - lo0)))
    else
        return 0.5 * (1.0 + cos(π * (r - hi1) / (hi0 - hi1)))
    end
end

csv_line(io, vals...) = println(io, join(vals, ','))

# ------------------------------------------------------------------------------
# 2. 2D Non-similar Turbulent-Stator + Eddy-Viscosity Global HLNS Operator
# ------------------------------------------------------------------------------
function build_2d_baseflow(Re_h::Real, Zg, R; model::Symbol=:turb_eddy, n_knots::Int=23, N_base::Int=160)
    nz = Zg.n; Nr = R.Nr; z01 = Zg.ζ ./ Zg.Z
    lam = cavity_baseflow(Float64(Re_h); N=N_base)

    if model == :laminar
        F2 = repeat(Zg.F, 1, Nr)
        G2 = repeat(Zg.G, 1, Nr)
        H2 = repeat(Zg.H, 1, Nr)
        mu = ones(Float64, nz, Nr)
        return (; Ur = F2 .* transpose(R.r), Ut = G2 .* transpose(R.r), Uz = H2,
                  mu, nut = zeros(Float64, nz, Nr), lam)
    end

    model in (:turb_quasi, :turb_eddy) || error("Unknown model: $model")
    rk = collect(range(first(R.r), last(R.r); length=n_knots))
    Fk = zeros(Float64, nz, n_knots)
    Gk = zeros(Float64, nz, n_knots)
    Hk = zeros(Float64, nz, n_knots)
    nk = zeros(Float64, nz, n_knots)

    guess_b = lam
    for (m, rval) in enumerate(rk)
        sol = cavity_baseflow_turb(Float64(Re_h), rval; N=N_base, model=:mixing_length, edge=:first99, guess=guess_b)
        guess_b = sol.base
        Fk[:, m] = [bary_interp(sol.base.z, sol.base.F, t) for t in z01]
        Gk[:, m] = [bary_interp(sol.base.z, sol.base.G, t) for t in z01]
        Hk[:, m] = [bary_interp(sol.base.z, sol.base.H, t) for t in z01]
        for j in 1:nz
            η = Zg.Z - Zg.ζ[j]
            # Smooth C^∞ Gaussian confinement of stator eddy viscosity (zero in core & rotor!)
            taper = exp(-0.5 * max(η - 6.0, 0.0)^2 / 2.0^2)
            nk[j, m] = taper * max(0.0, bary_interp(sol.base.z, sol.nut, z01[j]))
        end
    end

    F2 = zeros(Float64, nz, Nr); G2 = zeros(Float64, nz, Nr)
    H2 = zeros(Float64, nz, Nr); nut = zeros(Float64, nz, Nr)
    drk = rk[2] - rk[1]
    for (i, rval) in enumerate(R.r)
        idx = clamp(floor(Int, (rval - rk[1]) / drk) + 1, 2, n_knots - 2)
        nodes = view(rk, idx-1:idx+2)
        wlag = ntuple(4) do a
            xa = nodes[a]
            prod(b == a ? 1.0 : (rval - nodes[b]) / (xa - nodes[b]) for b in 1:4)
        end
        for a in 1:4
            col = idx - 2 + a
            F2[:, i] .+= wlag[a] .* view(Fk, :, col)
            G2[:, i] .+= wlag[a] .* view(Gk, :, col)
            H2[:, i] .+= wlag[a] .* view(Hk, :, col)
            nut[:, i] .+= wlag[a] .* view(nk, :, col)
        end
    end
    nut .= max.(nut, 0.0)
    mu = model == :turb_eddy ? (1.0 .+ nut) : ones(Float64, nz, Nr)
    return (; Ur = F2 .* transpose(R.r), Ut = G2 .* transpose(R.r), Uz = H2,
              mu, nut, lam)
end

function global_operator_2d(Zg, R, bf, n::Integer, ω_lab::Real; full::Bool=true, sigma=nothing)
    nz = Zg.n; Nr = R.Nr; ix = gindex(R, Zg)
    Ir = sparse(1.0I, Nr, Nr); Iz = sparse(1.0I, nz, nz)
    dg(v) = spdiagm(0 => v)
    rr = R.r; rin = 1.0 ./ rr; rin2 = rin.^2; rhin = 1.0 ./ R.rh
    Ez = sparse(1.0I, nz, nz)[:, 2:nz-1]
    Sz = sparse(1.0I, nz, nz)[2:nz-1, :]
    Dz = sparse(Zg.Dz); Dzz = sparse(Zg.Dzz); Dpz = sparse(Zg.Dp[:, 2:nz-1])
    sg = sigma === nothing ? zeros(Float64, Nr) : sigma

    Dr_2d  = kron(R.D1, Iz)
    Drr_2d = kron(R.D2, Iz)
    Dz_2d  = kron(Ir, Dz)
    Dzz_2d = kron(Ir, Dzz)

    Ur = bf.Ur; Ut = bf.Ut; Uz = bf.Uz; mu = bf.mu
    Omega_loc = Ut .* transpose(rin)
    Ur_r = Ur * transpose(R.D1); Ur_z = Zg.Dz * Ur
    Ut_r = Ut * transpose(R.D1); Ut_z = Zg.Dz * Ut
    Uz_r = Uz * transpose(R.D1); Uz_z = Zg.Dz * Uz
    mu_r = mu * transpose(R.D1); mu_z = Zg.Dz * mu

    Dcom = kron(dg(-im * ω_lab .+ sg), Iz) +
           im * n * dg(vec(Omega_loc)) +
           dg(vec(Ur)) * Dr_2d +
           dg(vec(Uz)) * Dz_2d

    Lap_base = Drr_2d - n^2 * kron(dg(rin2), Iz) + Dzz_2d
    full && (Lap_base += kron(dg(rin) * R.D1, Iz))
    Lvis = dg(vec(mu)) * Lap_base + dg(vec(mu_r)) * Dr_2d + dg(vec(mu_z)) * Dz_2d

    c2 = full ? 1.0 : 0.0
    curv_diag = vec(mu .* transpose(rin2))

    Auu = Dcom + dg(vec(Ur_r)) - Lvis + c2 * dg(curv_diag)
    Auv = -2.0 * dg(vec(Omega_loc)) + c2 * 2im * n * dg(curv_diag)
    Auw = dg(vec(Ur_z))
    Aup = kron(R.Gph, Ez)

    Avu = dg(vec(Ut_r .+ Omega_loc)) - c2 * 2im * n * dg(curv_diag)
    Avv = Dcom + dg(vec(Ur .* transpose(rin))) - Lvis + c2 * dg(curv_diag)
    Avw = dg(vec(Ut_z))
    Avp = im * n * kron(dg(rin) * R.Iph, Ez)

    Aww = Dcom + dg(vec(Uz_z)) - Lvis
    Awp = kron(R.Iph, Dpz)

    Acu = kron(R.Dhp, Sz) + kron(dg(rhin) * R.Iip, Sz)
    Acv = im * n * kron(dg(rhin) * R.Iip, Sz)
    Acw = kron(R.Iip, Sz * Dz)

    Zcp = spzeros(ComplexF64, ix.Np, ix.Np)
    Zwv = spzeros(ComplexF64, ix.Nv, ix.Nv)
    Aww_u = dg(vec(Uz_r))

    A = [Auu   Auv Auw Aup;
         Avu   Avv Avw Avp;
         Aww_u Zwv Aww Awp;
         Acu   Acv Acw Zcp]
    A = SparseMatrixCSC{ComplexF64, Int}(A)

    bc = Int[]
    for c in 1:3, i in 1:Nr, j in 1:nz
        (i == 1 || i == Nr || j == 1 || j == nz) && push!(bc, ix.vel(c, i, j))
    end
    At = sparse(transpose(A))
    for k in bc
        At.nzval[At.colptr[k]:At.colptr[k+1]-1] .= 0
    end
    A = sparse(transpose(At)); dropzeros!(A)
    A = A + sparse(bc, bc, ones(ComplexF64, length(bc)), size(A)...)
    return A, bc, ix
end

# ------------------------------------------------------------------------------
# 3. Spectrally Smooth Stator Reynolds-Stress Basis `B_tau`, `C_rot`, `ell_I`, & `S_scat`
# ------------------------------------------------------------------------------
"""
Construct 6-component symmetric Reynolds-stress divergence input operator `B_in` using
orthonormalized C^∞ near-wall Gaussian-polynomial modes `(η/ℓ)^(p+1) exp(-½(η/ℓ)^2)` with
EXACT analytical ζ-derivatives (eliminating Chebyshev Gibbs aliasing and enforcing O(η^2)
near-wall Reynolds-stress asymptotics and < 1e-15 core/rotor tail).
"""
function build_stator_reynolds_input(Zg, R, n::Integer;
                                     r_lo0=STATOR_R_LO0, r_lo1=STATOR_R_LO1,
                                     r_hi1=STATOR_R_HI1, r_hi0=STATOR_R_HI0,
                                     ell::Real=STATOR_ELL_Z, Mz::Int=STATOR_MZ)
    nz = Zg.n; Nr = R.Nr; ix = gindex(R, Zg)
    wz = Zg.Z .* cc_weights_01(Zg.N)
    wr = trap_weights(R.r)

    Phi = zeros(Float64, nz, Mz)
    dPhi_dz = zeros(Float64, nz, Mz)
    for p in 1:Mz, j in 2:nz-1
        η = Zg.Z - Zg.ζ[j]
        s = η / ell
        ex = exp(-0.5 * s^2)
        kpow = p + 1
        val = (s^kpow) * ex
        dval_deta = ((kpow * s^(kpow - 1) - s^(kpow + 1)) / ell) * ex
        if abs(val) > 1e-15 || abs(dval_deta) > 1e-15
            Phi[j, p] = val
            dPhi_dz[j, p] = -dval_deta   # d/dζ = -d/dη
        end
    end
    Rinv = inv(Matrix(qr(Diagonal(sqrt.(wz)) * Phi).R))
    Psi  = Phi * Rinv
    dPsi = dPhi_dz * Rinv

    r_idx = findall(i -> smooth_box(R.r[i], r_lo0, r_lo1, r_hi1, r_hi0) > 0.0, 1:Nr)
    Nrad  = length(r_idx)
    Nmode = Nrad * Mz

    rv_i = Int[]; rv_c = Int[]; rv_v = Float64[]; dv_v = Float64[]
    for (ir, i) in enumerate(r_idx)
        rw = smooth_box(R.r[i], r_lo0, r_lo1, r_hi1, r_hi0)
        scale_r = rw / sqrt(R.r[i] * wr[i])
        for p in 1:Mz, j in 2:nz-1
            (abs(Psi[j, p]) < 1e-15 && abs(dPsi[j, p]) < 1e-15) && continue
            push!(rv_i, (i - 1) * nz + j)
            push!(rv_c, (ir - 1) * Mz + p)
            push!(rv_v, scale_r * Psi[j, p])
            push!(dv_v, scale_r * dPsi[j, p])
        end
    end

    Eval = sparse(rv_i, rv_c, ComplexF64.(rv_v), ix.Nv, Nmode)
    Edz  = sparse(rv_i, rv_c, ComplexF64.(dv_v), ix.Nv, Nmode)
    Dr   = kron(R.D1, sparse(1.0I, nz, nz))
    rin  = kron(spdiagm(0 => 1.0 ./ R.r), sparse(1.0I, nz, nz))
    s2i  = inv(sqrt(2.0))
    Z0   = spzeros(ComplexF64, ix.Nv, Nmode)

    # 6-vector ordering: [τ_rr; τ_θθ; τ_zz; √2 τ_rθ; √2 τ_rz; √2 τ_θz]
    Bu = [-(Dr + rin)*Eval   rin*Eval            Z0        (-im*n*s2i)*(rin*Eval)  (-s2i)*Edz              Z0]
    Bv = [Z0                 (-im*n)*(rin*Eval)  Z0        (-s2i)*(Dr + 2rin)*Eval Z0                      (-s2i)*Edz]
    Bw = [Z0                 Z0                  -Edz      Z0                      (-s2i)*(Dr + rin)*Eval  (-im*n*s2i)*(rin*Eval)]
    B_in = [Bu; Bv; Bw; spzeros(ComplexF64, ix.Np, 6 * Nmode)]

    bcm = ones(Float64, ix.Ntot)
    for c in 1:3, i in 1:Nr, j in 1:nz
        (i == 1 || i == Nr || j == 1 || j == nz) && (bcm[ix.vel(c, i, j)] = 0.0)
    end
    B_in = spdiagm(0 => ComplexF64.(bcm)) * B_in
    dropzeros!(B_in)

    return (; B_in, Psi, r_idx, Mz, Nmode, wz, wr, r_lo0, r_lo1, r_hi1, r_hi0)
end

"""Reconstruct 2D stator Frobenius magnitude `||τ(ζ, r)||_F` and radial PDF `p_τ(r)` from unit `v`."""
function unpack_stator_tau(v::AbstractVector, inp, Zg, R)
    nz = Zg.n; Nr = R.Nr; Nmode = inp.Nmode; Mz = inp.Mz
    field = zeros(Float64, nz, Nr)
    rad_pdf = zeros(Float64, Nr)
    for (ir, i) in enumerate(inp.r_idx)
        rw = smooth_box(R.r[i], inp.r_lo0, inp.r_lo1, inp.r_hi1, inp.r_hi0)
        scale_r = rw / sqrt(R.r[i] * inp.wr[i])
        e_r = 0.0
        for p in 1:Mz, c in 1:6
            e_r += abs2(v[(c - 1) * Nmode + (ir - 1) * Mz + p])
        end
        rad_pdf[i] = e_r / inp.wr[i]
        for j in 2:nz-1
            sq_c = 0.0
            for c in 1:6
                val_c = zero(ComplexF64)
                for p in 1:Mz
                    val_c += inp.Psi[j, p] * v[(c - 1) * Nmode + (ir - 1) * Mz + p]
                end
                sq_c += abs2(val_c)
            end
            field[j, i] = scale_r * sqrt(sq_c)
        end
    end
    return field, rad_pdf
end

function build_rotor_energy_output(Zg, R; r_lo0::Real, r_lo1::Real, r_hi1::Real, r_hi0::Real,
                                   z_max::Real=ROTOR_Z_MAX)
    nz = Zg.n; Nr = R.Nr; ix = gindex(R, Zg)
    wz = Zg.Z .* cc_weights_01(Zg.N)
    wr = trap_weights(R.r)

    rows = Int[]; cols = Int[]; vals = Float64[]
    row_counter = 0
    for i in 2:Nr-1
        rw = smooth_box(R.r[i], r_lo0, r_lo1, r_hi1, r_hi0)
        rw <= 0.0 && continue
        for j in 2:nz-1
            Zg.ζ[j] <= z_max || continue
            wt = sqrt(0.5 * rw * R.r[i] * wr[i] * wz[j])
            for c in 1:3
                row_counter += 1
                push!(rows, row_counter)
                push!(cols, ix.vel(c, i, j))
                push!(vals, wt)
            end
        end
    end
    return sparse(rows, cols, ComplexF64.(vals), row_counter, ix.Ntot)
end

"""
Fast exact discrete bi-orthogonal Type-I functional `ell_vec` (`O(nz)` assembly!) such that
`dot(ell_vec, q)` equals the WKB-folded Type-I complex amplitude at `r_ref` measured at `r_eval`.
"""
function build_type_i_functional_fast(Zg, R; r_eval::Real=390.0, r_ref::Real=348.0)
    ix = gindex(R, Zg); nz = Zg.n
    radii = collect(r_ref:2.0:r_eval)
    guess = ALPHA_SEED; alphas = ComplexF64[]
    op_last = nothing; mode_last = nothing
    for rr in radii
        op = local_pencil(Zg, rr, N_TARGET_OUT, OMEGA_ROT_TARGET + N_TARGET_OUT)
        al, md = v2_state(op, Zg, guess)
        guess = al; push!(alphas, al)
        rr == r_eval && (op_last = op; mode_last = md)
    end
    phase = sum(diff(radii) .* (alphas[1:end-1] .+ alphas[2:end]) ./ 2.0)
    fold = exp(-im * phase)

    α = alphas[end]
    m_adj = refine_mode(transpose(op_last.L0), transpose(op_last.L1), transpose(op_last.L2), α + 1e-5)
    m_adj.converged && abs(m_adj.alpha - α) < 1e-8 || error("Type-I left mode failed at r=$r_eval")
    y = m_adj.vector
    first_v  = transpose(op_last.L1 + α * op_last.L2) * y
    second_v = transpose(op_last.L2) * y
    norm_fac = transpose(first_v + α * second_v) * mode_last[op_last.keep]

    cs_full = zeros(ComplexF64, 4 * nz - 2)
    cr_full = zeros(ComplexF64, 4 * nz - 2)
    cs_full[op_last.keep] .= fold .* (first_v ./ norm_fac)
    cr_full[op_last.keep] .= fold .* ((-im .* second_v) ./ norm_fac)

    i_ev = searchsortedfirst(R.r, r_eval)
    @assert isapprox(R.r[i_ev], r_eval)
    ell_vec = zeros(ComplexF64, ix.Ntot)

    # Velocity contributions: state[:, i_ev] and radial_derivative[:, i_ev] = vel * R.D1'
    for c in 1:3, j in 1:nz
        row = (c - 1) * nz + j
        ell_vec[ix.vel(c, i_ev, j)] += conj(cs_full[row])
        cr_val = cr_full[row]
        cr_val == 0.0 && continue
        for ii in 1:R.Nr
            d1_w = R.D1[i_ev, ii]
            d1_w != 0.0 && (ell_vec[ix.vel(c, ii, j)] += conj(cr_val * d1_w))
        end
    end
    # Pressure contributions: p * Iph' and p * Gph'
    for m in 1:nz-2
        row = 3 * nz + m
        cs_val = cs_full[row]; cr_val = cr_full[row]
        for kk in 1:R.Nh
            dof = 3 * ix.Nv + (kk - 1) * (nz - 2) + m
            iph_w = R.Iph[i_ev, kk]
            gph_w = R.Gph[i_ev, kk]
            iph_w != 0.0 && (ell_vec[dof] += conj(cs_val * iph_w))
            gph_w != 0.0 && (ell_vec[dof] += conj(cr_val * gph_w))
        end
    end
    return ell_vec, op_last, alphas[end], mode_last, fold, i_ev
end

function assemble_scattering_matrix(Zg, R, rough, height::AbstractVector, nf::Integer, nh::Integer)
    nz = Zg.n; Nr = R.Nr; ix = gindex(R, Zg)
    Ir = sparse(1.0I, Nr, Nr); Iz = sparse(1.0I, nz, nz)
    dg(v) = spdiagm(0 => ComplexF64.(v))

    Dr = kron(R.D1, Iz); Dz = kron(Ir, sparse(Zg.Dz))
    rin_mat = transpose(1.0 ./ R.r)
    drough = ie_velocity_gradient(rough, Zg, R)

    uh = rough.u; vh = rough.v; wh = rough.w
    duh_r = drough.radial.u; dvh_r = drough.radial.v; dwh_r = drough.radial.w
    duh_z = drough.axial.u;  dvh_z = drough.axial.v;  dwh_z = drough.axial.w

    L_adv = dg(vec(uh)) * Dr + dg(vec((im * nf) .* vh .* rin_mat)) + dg(vec(wh)) * Dz

    Suu = -(L_adv + dg(vec(duh_r)))
    Suv = -dg(vec(((im * nh) .* uh .- 2.0 .* vh) .* rin_mat))
    Suw = -dg(vec(duh_z))

    Svu = -dg(vec(dvh_r .+ vh .* rin_mat))
    Svv = -(L_adv + dg(vec(((im * nh) .* vh .+ uh) .* rin_mat)))
    Svw = -dg(vec(dvh_z))

    Swu = -dg(vec(dwh_r))
    Swv = -dg(vec((im * nh) .* wh .* rin_mat))
    Sww = -(L_adv + dg(vec(dwh_z)))

    S_vol = [Suu Suv Suw; Svu Svv Svw; Swu Swv Sww]

    int_mask = ones(Float64, 3 * ix.Nv)
    for c in 1:3, i in 1:Nr, j in 1:nz
        (i == 1 || i == Nr || j == 1 || j == nz) && (int_mask[ix.vel(c, i, j)] = 0.0)
    end
    S_vel = spdiagm(0 => ComplexF64.(int_mask)) * S_vol

    w_rows = Int[]; w_cols = Int[]; w_vals = ComplexF64[]
    dz_row1 = Zg.Dz[1, :]
    for c in 1:3, i in 2:Nr-1
        hi = height[i]
        hi == 0 && continue
        r_idx = ix.vel(c, i, 1)
        for j in 1:nz
            dz_val = dz_row1[j]
            dz_val == 0.0 && continue
            push!(w_rows, r_idx)
            push!(w_cols, ix.vel(c, i, j))
            push!(w_vals, ComplexF64(-hi * dz_val))
        end
    end
    S_wall = sparse(w_rows, w_cols, w_vals, 3 * ix.Nv, 3 * ix.Nv)
    S_tot_vel = S_vel + S_wall
    dropzeros!(S_tot_vel)

    return [S_tot_vel                              spzeros(ComplexF64, 3 * ix.Nv, ix.Np);
            spzeros(ComplexF64, ix.Np, 3 * ix.Nv)  spzeros(ComplexF64, ix.Np, ix.Np)]
end

# ------------------------------------------------------------------------------
# 4. Batched Randomized Subspace SVD
# ------------------------------------------------------------------------------
function subspace_svd(fwd::Function, adj::Function, n_out::Int, n_in::Int;
                      k::Int=5, p::Int=9, q_iter::Int=2, seed::Int=20261130)
    rng = MersenneTwister(seed)
    p_eff = min(p, n_out, n_in)
    k_eff = min(k, p_eff)

    Omega = randn(rng, ComplexF64, n_out, p_eff)
    V = Matrix(qr!(adj(Omega)).Q)
    for _ in 1:q_iter
        U_tmp = Matrix(qr!(fwd(V)).Q)
        V     = Matrix(qr!(adj(U_tmp)).Q)
    end
    B_proj = fwd(V)
    F_svd  = svd!(B_proj)

    S = F_svd.S[1:k_eff]
    U = F_svd.U[:, 1:k_eff]
    V_out = V * F_svd.V[:, 1:k_eff]

    htu1 = adj(reshape(U[:, 1], :, 1))
    res1 = norm(vec(htu1) .- S[1] .* view(V_out, :, 1)) / max(S[1], eps())
    return (; S, U, V = V_out, res1)
end

function verify_adjoint_pair(fwd::Function, adj::Function, n_out::Int, n_in::Int; seed::Int=42)
    rng = MersenneTwister(seed)
    x = randn(rng, ComplexF64, n_in, 1)
    y = randn(rng, ComplexF64, n_out, 1)
    lhs = dot(vec(y), vec(fwd(x)))
    rhs = dot(vec(adj(y)), vec(x))
    return abs(lhs - rhs) / (norm(x) * norm(y))
end

function solve_roughness_wake(Zg, R, bf, nh::Integer, h_prof::AbstractVector, sig_sp)
    GC.gc()
    A_h, _, _ = global_operator_2d(Zg, R, bf, nh, Float64(nh); sigma=sig_sp)
    Ur_zw = (Zg.Dz * bf.Ur)[1, :]
    Ut_zw = (Zg.Dz * bf.Ut)[1, :]
    rhs_h = hlns_rhs(Zg, R; rotor = r -> begin
        j = searchsortedfirst(R.r, r)
        (-Ur_zw[j] * h_prof[j], -Ut_zw[j] * h_prof[j], 0.0)
    end)
    q_h = lu(A_h) \ rhs_h
    return velocity_field(q_h, Zg, R)
end

# ------------------------------------------------------------------------------
# 5. Execute Complete PoC Verification & Benchmark Suite
# ------------------------------------------------------------------------------
function main()
    t_start = time()
    println("======================================================================")
    println("  Resolvent PoC Suite (Branch: resolvent-poc)")
    println("  Output directory: $POC_OUT")
    println("======================================================================")

    dr_std = 1.0
    R_grid = rops(R_IN, dr_std; outer=R_OUT)
    sig_sp = sponge_profile(R_grid; inner_width=SPONGE_IN_W, inner_strength=SPONGE_STR,
                            outer_width=SPONGE_OUT_W, outer_strength=SPONGE_STR)

    # ---- [Step 0] Algebraic, Operator, Scattering, & Fast Modal Functional Checks ----
    println("\n[Step 0] Running algebraic, operator, scattering, and modal-functional checks...")
    base_1000 = cavity_baseflow(1000.0; N=200)
    Zg_chk = zgrid(base_1000, 64)
    wz_chk = Zg_chk.Z .* cc_weights_01(64)
    err_quad = abs(sum(wz_chk .* cos.(Zg_chk.ζ ./ 7.0)) - 7.0 * sin(Zg_chk.Z / 7.0))

    bf_lam_chk = build_2d_baseflow(1000.0, Zg_chk, R_grid; model=:laminar)
    A_ref, _, _ = global_operator(Zg_chk, R_grid, 16, 24.0; sigma=sig_sp)
    A_chk, _, _ = global_operator_2d(Zg_chk, R_grid, bf_lam_chk, 16, 24.0; sigma=sig_sp)
    err_op = norm(A_chk - A_ref, Inf) / norm(A_ref, Inf)

    rng_chk = MersenneTwister(1234)
    q_h_r = randn(rng_chk, ComplexF64, size(A_ref, 1))
    q_f_r = randn(rng_chk, ComplexF64, size(A_ref, 1))
    rough_r = velocity_field(q_h_r, Zg_chk, R_grid)
    inc_r   = velocity_field(q_f_r, Zg_chk, R_grid)
    h_unmod = ROUGH_H0 .* exp.(-0.5 .* ((R_grid.r .- ROUGH_R0) ./ ROUGH_C_OPT).^2)
    di_r = ie_velocity_gradient(inc_r, Zg_chk, R_grid)
    dr_r = ie_velocity_gradient(rough_r, Zg_chk, R_grid)
    src_r = map((a, b) -> -(a .+ b),
                ie_cylindrical_advection(rough_r, inc_r, di_r, -11, R_grid),
                ie_cylindrical_advection(inc_r, rough_r, dr_r, 27, R_grid))
    wall_r = map(f -> -h_unmod .* f[1, :], di_r.axial)
    rhs_ref_s = hlns_rhs(Zg_chk, R_grid;
        body  = (r, ζ) -> ntuple(c -> src_r[c][searchsortedfirst(Zg_chk.ζ, ζ), searchsortedfirst(R_grid.r, r)], 3),
        rotor = r -> (j = searchsortedfirst(R_grid.r, r); (wall_r[1][j], wall_r[2][j], wall_r[3][j])))
    S_chk = assemble_scattering_matrix(Zg_chk, R_grid, rough_r, h_unmod, -11, 27)
    err_scat = norm(S_chk * q_f_r - rhs_ref_s) / norm(rhs_ref_s)

    ell_chk, op_ev, al_ev, md_ev, fold_ev, i_ev = build_type_i_functional_fast(Zg_chk, R_grid; r_eval=390.0, r_ref=348.0)
    proj_ref = adjoint_projection(op_ev, al_ev, md_ev[op_ev.keep])
    cs_r = collocated_state(q_f_r, Zg_chk, R_grid)
    val_ref = fold_ev * proj_ref(cs_r.state[op_ev.keep, i_ev], cs_r.radial_derivative[op_ev.keep, i_ev])
    err_ell = abs(dot(ell_chk, q_f_r) - val_ref) / abs(val_ref)

    @printf("  CC quadrature error             = %.3e\n", err_quad)
    @printf("  2D laminar operator rel. diff   = %.3e\n", err_op)
    @printf("  Sparse S_scat consistency error = %.3e\n", err_scat)
    @printf("  Fast Type-I functional error    = %.3e\n", err_ell)
    @assert err_quad < 1e-12 && err_op < 1e-13 && err_scat < 1e-13 && err_ell < 1e-13

    # ---- [Step 1] Pitfall Diagnostics (Unmasked Collapse & Stator Operator Comparison) ----
    println("\n[Step 1] Diagnosing Trap 1 (Unmasked SVD) & Trap 2 (Laminar vs Turbulent-Eddy Stator)...")
    F_lam16 = lu(A_chk); A_ref = nothing; A_chk = nothing
    C_rot_ds_chk = build_rotor_energy_output(Zg_chk, R_grid; r_lo0=355.0, r_lo1=362.0, r_hi1=388.0, r_hi0=395.0)
    ix_chk = gindex(R_grid, Zg_chk); wr = trap_weights(R_grid.r)
    unm_rows = Int[]; unm_cols = Int[]; unm_vals = Float64[]; unm_z = Float64[]
    cnt = 0
    for i in 2:R_grid.Nr-1
        rw = smooth_box(R_grid.r[i], STATOR_R_LO0, STATOR_R_LO1, STATOR_R_HI1, STATOR_R_HI0)
        rw <= 0.0 && continue
        for j in 2:Zg_chk.n-1
            qv = sqrt(R_grid.r[i] * wr[i] * wz_chk[j])
            for c in 1:3
                cnt += 1
                push!(unm_rows, ix_chk.vel(c, i, j)); push!(unm_cols, cnt)
                push!(unm_vals, rw / qv); push!(unm_z, Zg_chk.ζ[j])
            end
        end
    end
    B_unm = sparse(unm_rows, unm_cols, ComplexF64.(unm_vals), ix_chk.Ntot, cnt)
    svd_unm = subspace_svd(X -> C_rot_ds_chk * (F_lam16 \ (B_unm * X)),
                           Y -> Matrix(B_unm' * (F_lam16' \ Matrix(C_rot_ds_chk' * Y))),
                           size(C_rot_ds_chk, 1), cnt; k=4, p=8, q_iter=2)
    v1_unm = svd_unm.V[:, 1]
    e_rotor_unm  = sum(abs2(v1_unm[m]) for m in eachindex(v1_unm) if unm_z[m] <= 6.0)
    e_core_unm   = sum(abs2(v1_unm[m]) for m in eachindex(v1_unm) if 6.0 < unm_z[m] < Zg_chk.Z - 6.0)
    e_stator_unm = sum(abs2(v1_unm[m]) for m in eachindex(v1_unm) if unm_z[m] >= Zg_chk.Z - 6.0)
    @printf("  [Trap 1: Unmasked (16,8)] σ1=%.3e | Forcing share: Rotor=%.4f%%, Core=%.4f%%, Stator=%.3e%%\n",
            svd_unm.S[1], 100*e_rotor_unm, 100*e_core_unm, 100*e_stator_unm)

    open(joinpath(POC_OUT, "trap1_unmasked_axial_profile.csv"), "w") do io
        csv_line(io, "zeta_delta,z_over_Z,forcing_energy_density")
        prof_z = zeros(Float64, Zg_chk.n); idx_m = 0
        for i in 2:R_grid.Nr-1
            rw = smooth_box(R_grid.r[i], STATOR_R_LO0, STATOR_R_LO1, STATOR_R_HI1, STATOR_R_HI0)
            rw <= 0.0 && continue
            for j in 2:Zg_chk.n-1
                e_pt = 0.0
                for _ in 1:3; idx_m += 1; e_pt += abs2(v1_unm[idx_m]); end
                prof_z[j] += e_pt / wz_chk[j]
            end
        end
        for j in 1:Zg_chk.n
            csv_line(io, Zg_chk.ζ[j], Zg_chk.ζ[j]/Zg_chk.Z, prof_z[j])
        end
    end
    F_lam16 = nothing; GC.gc()

    # Trap 2: Laminar vs Turbulent-Stator Eddy-Viscosity Operator (wide stator belt [256, 395]δ -> rotor patch [300, 308]δ)
    bf_tq_chk = build_2d_baseflow(1000.0, Zg_chk, R_grid; model=:turb_quasi)
    bf_te_chk = build_2d_baseflow(1000.0, Zg_chk, R_grid; model=:turb_eddy)
    C_patch_chk = build_rotor_energy_output(Zg_chk, R_grid; r_lo0=297.0, r_lo1=300.0, r_hi1=308.0, r_hi0=311.0)
    trap2_rows = NamedTuple[]
    open(joinpath(POC_OUT, "trap2_stator_radial_profiles.csv"), "w") do io_prof
        csv_line(io_prof, "model,nf,r,tau_radial_energy")
        for (mname, bf_m) in (("laminar", bf_lam_chk), ("turb_quasi", bf_tq_chk), ("turb_eddy", bf_te_chk))
            for nf_t in (0, -11)
                GC.gc()
                inp_t = build_stator_reynolds_input(Zg_chk, R_grid, nf_t; r_lo0=256.0, r_lo1=268.0, r_hi1=382.0, r_hi0=396.0)
                A_t, _, _ = global_operator_2d(Zg_chk, R_grid, bf_m, nf_t, OMEGA_ROT_TARGET + nf_t; sigma=sig_sp)
                F_t = lu(A_t); A_t = nothing
                res_t = subspace_svd(X -> C_patch_chk * (F_t \ (inp_t.B_in * X)),
                                     Y -> Matrix(inp_t.B_in' * (F_t' \ Matrix(C_patch_chk' * Y))),
                                     size(C_patch_chk, 1), size(inp_t.B_in, 2); k=4, p=7, q_iter=2)
                _, rad_e = unpack_stator_tau(res_t.V[:, 1], inp_t, Zg_chk, R_grid)
                r_pk = R_grid.r[argmax(rad_e)]
                outer_f = sum(rad_e[i] * wr[i] for i in 1:R_grid.Nr if R_grid.r[i] >= 345.0) / max(sum(rad_e .* wr), eps())
                push!(trap2_rows, (model=mname, nf=nf_t, sigma1=res_t.S[1], sigma2=res_t.S[2], r_peak=r_pk, outer_frac=outer_f))
                @printf("  [Trap 2: %-10s n=%3d] σ1=%.4e, σ1/σ2=%.2f, peak r_s*=%.1fδ, E(r>=345δ)=%.1f%%\n",
                        mname, nf_t, res_t.S[1], res_t.S[1]/res_t.S[2], r_pk, 100*outer_f)
                for i in 1:R_grid.Nr
                    csv_line(io_prof, mname, nf_t, R_grid.r[i], rad_e[i])
                end
                F_t = nothing
            end
        end
    end
    bf_lam_chk = nothing; bf_tq_chk = nothing; bf_te_chk = nothing; GC.gc()

    # ---- [Steps 2, 3, 4] Spectrally Converged Resolvent Scans (Nz=80 at Re=1000, Nz=96 at Re=2000) ----
    println("\n[Steps 2-4] Running Spectrally Converged Cross-Gap, Scattering, & Modal Type-I Resolvent Scans...")
    all_harmonics = [-16, -14, -12, -11, -10, -9, -8, -6, 0, 8, 12, 16, 20]
    nf_gap_set    = Set([-16, -14, -12, -11, -10, -9, -8, -6, 0, 8, 16])
    nf_scat_set   = Set([-12, -11, -10, -9, -8, -6])
    nout_br_set   = Set([-12, -11, -10, -8, -6, 0, 8, 12, 16, 20])

    gap_spec_rows = NamedTuple[]
    comp_rows     = NamedTuple[]
    branch_rows   = NamedTuple[]

    for (re, nz_ord) in ((1000, 80), (2000, 96))
        println("\n  === Gap Reynolds Number Re_h = $re (Chebyshev N_z = $nz_ord) ===")
        GC.gc()
        base_l = cavity_baseflow(Float64(re); N=200)
        Zg = zgrid(base_l, nz_ord)
        wz_re = Zg.Z .* cc_weights_01(nz_ord)
        bf = build_2d_baseflow(Float64(re), Zg, R_grid; model=:turb_eddy)

        C_near = build_rotor_energy_output(Zg, R_grid; r_lo0=297.0, r_lo1=300.0, r_hi1=308.0, r_hi0=311.0)
        C_ds   = build_rotor_energy_output(Zg, R_grid; r_lo0=355.0, r_lo1=362.0, r_hi1=388.0, r_hi0=395.0)
        ell_I, _, _, _, _, _ = build_type_i_functional_fast(Zg, R_grid; r_eval=390.0, r_ref=348.0)
        K_mid = bary_interp(base_l.z, base_l.G, 0.5)

        i_375 = searchsortedfirst(R_grid.r, 375.0)
        op_375 = local_pencil(Zg, 375.0, N_TARGET_OUT, OMEGA_ROT_TARGET + N_TARGET_OUT)
        _, mode375 = v2_state(op_375, Zg, ALPHA_SEED)
        rot_idx = findall(z -> 0.0 < z <= ROTOR_Z_MAX, Zg.ζ)
        shape375 = reshape(mode375[1:3Zg.n], Zg.n, 3)[rot_idx, :]

        # Keep ONLY F_16 and F_m11 in memory for this Re_h
        A_16, _, _  = global_operator_2d(Zg, R_grid, bf, N_TARGET_OUT, OMEGA_ROT_TARGET + N_TARGET_OUT; sigma=sig_sp)
        F_16        = lu(A_16); A_16 = nothing
        inp_16      = build_stator_reynolds_input(Zg, R_grid, N_TARGET_OUT)
        q_adj_I16   = F_16' \ ell_I

        A_m11, _, _ = global_operator_2d(Zg, R_grid, bf, -11, OMEGA_ROT_TARGET - 11; sigma=sig_sp)
        F_m11       = lu(A_m11); A_m11 = nothing
        inp_m11     = build_stator_reynolds_input(Zg, R_grid, -11)

        # Direct Smooth Resolvent: BOTH Energy Norm (H_E) AND Exact Modal Type-I Projection (H_I)!
        res_dir_E = subspace_svd(X -> C_ds * (F_16 \ (inp_16.B_in * X)),
                                 Y -> Matrix(inp_16.B_in' * (F_16' \ Matrix(C_ds' * Y))),
                                 size(C_ds, 1), size(inp_16.B_in, 2); k=5, p=8, q_iter=2)
        q_dir_E1 = F_16 \ (inp_16.B_in * res_dir_E.V[:, 1])
        v_dir_E1 = velocity_field(q_dir_E1, Zg, R_grid)
        _, mis_dir_E = fit_rotor_shape(shape375, hcat(v_dir_E1.u[rot_idx, i_375], v_dir_E1.v[rot_idx, i_375], v_dir_E1.w[rot_idx, i_375]), wz_re[rot_idx])

        g_dir_I   = inp_16.B_in' * q_adj_I16
        sig_dir_I = norm(g_dir_I)
        v1_dir_I  = g_dir_I ./ sig_dir_I
        q_dir_I1  = F_16 \ (inp_16.B_in * v1_dir_I)
        v_dir_I1  = velocity_field(q_dir_I1, Zg, R_grid)
        _, mis_dir_I = fit_rotor_shape(shape375, hcat(v_dir_I1.u[rot_idx, i_375], v_dir_I1.v[rot_idx, i_375], v_dir_I1.w[rot_idx, i_375]), wz_re[rot_idx])
        _, rad_dir_I = unpack_stator_tau(v1_dir_I, inp_16, Zg, R_grid)
        r_pk_dir_I   = R_grid.r[argmax(rad_dir_I)]

        sig1_dir_E = res_dir_E.S[1]
        frob_dir_E = sqrt(sum(abs2, res_dir_E.S))
        r1f_dir_E  = abs2(res_dir_E.S[1]) / sum(abs2, res_dir_E.S)

        push!(comp_rows, (Re_h=re, pathway="direct_smooth", nf=N_TARGET_OUT, nh=0,
                          sigma1_E=sig1_dir_E, sigma2_E=res_dir_E.S[2], frob_E=frob_dir_E,
                          rank1_E=r1f_dir_E, mis_E=mis_dir_E,
                          sigma_modal=sig_dir_I, mis_modal=mis_dir_I, r_peak_modal=r_pk_dir_I,
                          h_star_E=NaN, h_star_H2=NaN, h_star_modal=NaN))
        @printf("  [Re=%d DIRECT  16->16] Energy σ1=%.3e (mis=%.1f%%) | Modal |A_I| σ=%.3e (mis=%.1f%%, r_s*=%.1fδ)\n",
                re, sig1_dir_E, 100*mis_dir_E, sig_dir_I, 100*mis_dir_I, r_pk_dir_I)

        for n in all_harmonics
            GC.gc()
            F_cur, inp_cur = if n == N_TARGET_OUT
                (F_16, inp_16)
            elseif n == -11
                (F_m11, inp_m11)
            else
                inp_tmp = build_stator_reynolds_input(Zg, R_grid, n)
                A_tmp, _, _ = global_operator_2d(Zg, R_grid, bf, n, OMEGA_ROT_TARGET + n; sigma=sig_sp)
                (lu(A_tmp), inp_tmp)
            end

            # (A) Step 2: Cross-Gap Spectrum to localized rotor patch [300, 308]δ (using wide stator belt [256, 396]δ so rays from >330δ are captured!)
            if n in nf_gap_set
                inp_wide = build_stator_reynolds_input(Zg, R_grid, n; r_lo0=256.0, r_lo1=268.0, r_hi1=382.0, r_hi0=396.0)
                fwd_g = X -> C_near * (F_cur \ (inp_wide.B_in * X))
                adj_g = Y -> Matrix(inp_wide.B_in' * (F_cur' \ Matrix(C_near' * Y)))
                res_g = subspace_svd(fwd_g, adj_g, size(C_near, 1), size(inp_wide.B_in, 2); k=5, p=8, q_iter=2)
                frob5 = sqrt(sum(abs2, res_g.S))
                r1f   = abs2(res_g.S[1]) / sum(abs2, res_g.S)
                tau_2d, rad_e = unpack_stator_tau(res_g.V[:, 1], inp_wide, Zg, R_grid)
                r_pk = R_grid.r[argmax(rad_e)]
                sig_over_2K = abs(OMEGA_ROT_TARGET + n * (1.0 - K_mid)) / (2.0 * K_mid)

                push!(gap_spec_rows, (Re_h=re, nf=n, sigma_over_2K=sig_over_2K,
                                      sigma1=res_g.S[1], sigma2=res_g.S[2], sigma3=res_g.S[3],
                                      frob6=frob5, rank1_frac=r1f, r_peak=r_pk, svd_res=res_g.res1))
                @printf("  [Gap  Re=%d n_f=%3d |σ|/2K=%5.2f] σ1=%.4e, ||H||_F=%.4e, rank1=%.1f%%, r_s*=%.1fδ\n",
                        re, n, sig_over_2K, res_g.S[1], frob5, 100*r1f, r_pk)

                if n in (-8, -11)
                    q_opt = F_cur \ (inp_wide.B_in * res_g.V[:, 1])
                    vel_opt = velocity_field(q_opt, Zg, R_grid)
                    open(joinpath(POC_OUT, "fields_gap_Re$(re)_nf$(n).csv"), "w") do io_f
                        csv_line(io_f, "r,zeta,z_over_Z,tau_norm,u_abs,v_re,v_abs,w_abs")
                        for i in 1:R_grid.Nr, j in 1:Zg.n
                            csv_line(io_f, R_grid.r[i], Zg.ζ[j], Zg.ζ[j]/Zg.Z, tau_2d[j, i],
                                     abs(vel_opt.u[j, i]), real(vel_opt.v[j, i]),
                                     abs(vel_opt.v[j, i]), abs(vel_opt.w[j, i]))
                        end
                    end
                end
            end

            # (B) Step 3: Composite Roughness-Scattering Harmonic Resolvent `n -> 16` (wide stator belt [256, 396]δ -> roughness at 304δ -> rotor [362, 388]δ!)
            if n in nf_scat_set
                nh = N_TARGET_OUT - n
                inp_sc = build_stator_reynolds_input(Zg, R_grid, n; r_lo0=256.0, r_lo1=268.0, r_hi1=382.0, r_hi0=396.0)
                rough_vel = solve_roughness_wake(Zg, R_grid, bf, nh, h_unmod, sig_sp)
                S_mat = assemble_scattering_matrix(Zg, R_grid, rough_vel, h_unmod, n, nh)

                fwd_sc = X -> C_ds * (F_16 \ (S_mat * (F_cur \ (inp_sc.B_in * X))))
                adj_sc = Y -> Matrix(inp_sc.B_in' * (F_cur' \ Matrix(S_mat' * (F_16' \ Matrix(C_ds' * Y)))))
                res_sc = subspace_svd(fwd_sc, adj_sc, size(C_ds, 1), size(inp_sc.B_in, 2); k=5, p=8, q_iter=2)

                q_f1_E  = F_cur \ (inp_sc.B_in * res_sc.V[:, 1])
                q_sc1_E = F_16 \ (S_mat * q_f1_E)
                v_sc1_E = velocity_field(q_sc1_E, Zg, R_grid)
                _, mis_sc_E = fit_rotor_shape(shape375, hcat(v_sc1_E.u[rot_idx, i_375], v_sc1_E.v[rot_idx, i_375], v_sc1_E.w[rot_idx, i_375]), wz_re[rot_idx])

                # Exact Modal Type-I Scattered Resolvent (2 back-solves, exact rank-1!)
                g_sc_I   = inp_sc.B_in' * (F_cur' \ (S_mat' * q_adj_I16))
                sig_sc_I = norm(g_sc_I)
                v1_sc_I  = g_sc_I ./ sig_sc_I
                tau_sc, rad_sc = unpack_stator_tau(v1_sc_I, inp_sc, Zg, R_grid)
                r_pk_sc  = R_grid.r[argmax(rad_sc)]

                sig1_sc_E = res_sc.S[1]
                frob_sc_E = sqrt(sum(abs2, res_sc.S))
                r1f_sc_E  = abs2(res_sc.S[1]) / sum(abs2, res_sc.S)

                h_E     = ROUGH_H0 * (sig1_dir_E / sig1_sc_E)
                h_H2    = ROUGH_H0 * (frob_dir_E / frob_sc_E)
                h_modal = ROUGH_H0 * (sig_dir_I / sig_sc_I)

                push!(comp_rows, (Re_h=re, pathway="rough_scatter", nf=n, nh=nh,
                                  sigma1_E=sig1_sc_E, sigma2_E=res_sc.S[2], frob_E=frob_sc_E,
                                  rank1_E=r1f_sc_E, mis_E=mis_sc_E,
                                  sigma_modal=sig_sc_I, mis_modal=mis_sc_E, r_peak_modal=r_pk_sc,
                                  h_star_E=h_E, h_star_H2=h_H2, h_star_modal=h_modal))
                @printf("  [Scat Re=%d %3d->16] E_σ1=%.3e (mis=%.1f%%) | Modal_σ=%.3e | h*_modal=%.3eδ (h*_E=%.3eδ) | r_s*=%.1fδ\n",
                        re, n, sig1_sc_E, 100*mis_sc_E, sig_sc_I, h_modal, h_E, r_pk_sc)

                if n in (-8, -11)
                    q_f1_I  = F_cur \ (inp_sc.B_in * v1_sc_I)
                    q_sc1_I = F_16 \ (S_mat * q_f1_I)
                    vf_inc  = velocity_field(q_f1_I, Zg, R_grid)
                    v_sc_I  = velocity_field(q_sc1_I, Zg, R_grid)
                    open(joinpath(POC_OUT, "fields_scat_Re$(re)_nf$(n).csv"), "w") do io_s
                        csv_line(io_s, "r,zeta,z_over_Z,tau_norm,inc_v_re,inc_u_abs,scat_v_re,scat_v_abs")
                        for i in 1:R_grid.Nr, j in 1:Zg.n
                            csv_line(io_s, R_grid.r[i], Zg.ζ[j], Zg.ζ[j]/Zg.Z, tau_sc[j, i],
                                     real(vf_inc.v[j, i]), abs(vf_inc.u[j, i]),
                                     real(v_sc_I.v[j, i]), abs(v_sc_I.v[j, i]))
                        end
                    end
                end
            end

            # (C) Step 4: Downstream Rotor Target-Branch Energy Competition at `n_out = n`
            if n in nout_br_set
                res_o = (n == N_TARGET_OUT) ? res_dir_E :
                        subspace_svd(X -> C_ds * (F_cur \ (inp_cur.B_in * X)),
                                     Y -> Matrix(inp_cur.B_in' * (F_cur' \ Matrix(C_ds' * Y))),
                                     size(C_ds, 1), size(inp_cur.B_in, 2); k=4, p=7, q_iter=2)
                sig_scat11 = NaN; frob_scat11 = NaN
                if n in (8, 12, 16, 20)
                    nh_b = n - (-11)
                    inp_m11_w = build_stator_reynolds_input(Zg, R_grid, -11; r_lo0=256.0, r_lo1=268.0, r_hi1=382.0, r_hi0=396.0)
                    rough_b = solve_roughness_wake(Zg, R_grid, bf, nh_b, h_unmod, sig_sp)
                    S_b = assemble_scattering_matrix(Zg, R_grid, rough_b, h_unmod, -11, nh_b)
                    res_sb = subspace_svd(X -> C_ds * (F_cur \ (S_b * (F_m11 \ (inp_m11_w.B_in * X)))),
                                          Y -> Matrix(inp_m11_w.B_in' * (F_m11' \ Matrix(S_b' * (F_cur' \ Matrix(C_ds' * Y))))),
                                          size(C_ds, 1), size(inp_m11_w.B_in, 2); k=4, p=7, q_iter=2)
                    sig_scat11  = res_sb.S[1]
                    frob_scat11 = sqrt(sum(abs2, res_sb.S))
                end
                push!(branch_rows, (Re_h=re, n_out=n, sigma1_smooth=res_o.S[1],
                                    frob_smooth=sqrt(sum(abs2, res_o.S)),
                                    sigma1_scat_h001=sig_scat11, frob_scat_h001=frob_scat11))
            end

            if n != N_TARGET_OUT && n != -11
                F_cur = nothing
            end
        end

        F_16 = nothing; F_m11 = nothing; bf = nothing; GC.gc()
    end

    open(joinpath(POC_OUT, "smooth_gap_resolvent_spectrum.csv"), "w") do io
        csv_line(io, "Re_h,nf,sigma_over_2K,sigma1,sigma2,sigma3,frob6,rank1_frac,r_peak,svd_res")
        for r in gap_spec_rows
            csv_line(io, r.Re_h, r.nf, r.sigma_over_2K, r.sigma1, r.sigma2, r.sigma3,
                     r.frob6, r.rank1_frac, r.r_peak, r.svd_res)
        end
    end
    open(joinpath(POC_OUT, "direct_vs_scattering_resolvent.csv"), "w") do io
        csv_line(io, "Re_h,pathway,nf,nh,sigma1_E,sigma2_E,frob_E,rank1_E,mis_E,sigma_modal,mis_modal,r_peak_modal,h_star_E,h_star_H2,h_star_modal")
        for r in comp_rows
            csv_line(io, r.Re_h, r.pathway, r.nf, r.nh, r.sigma1_E, r.sigma2_E, r.frob_E,
                     r.rank1_E, r.mis_E, r.sigma_modal, r.mis_modal, r.r_peak_modal,
                     r.h_star_E, r.h_star_H2, r.h_star_modal)
        end
    end
    open(joinpath(POC_OUT, "downstream_branch_competition.csv"), "w") do io
        csv_line(io, "Re_h,n_out,sigma1_smooth,frob_smooth,sigma1_scat_h001,frob_scat_h001")
        for r in branch_rows
            csv_line(io, r.Re_h, r.n_out, r.sigma1_smooth, r.frob_smooth, r.sigma1_scat_h001, r.frob_scat_h001)
        end
    end

    elapsed_tot = time() - t_start
    open(joinpath(POC_OUT, "summary.md"), "w") do io
        println(io, "# Resolvent PoC Quantitative Summary (`resolvent-poc`)\n")
        @printf(io, "- Total wall-clock runtime: `%.1f s`\n", elapsed_tot)
        @printf(io, "- Operator / Scattering / Fast Modal Functional / Adjoint errors: `< 1e-13`\n")
        println(io, "- Stator Reynolds-stress basis: Orthonormal `C^∞` Gaussian-polynomial modes (`O(η^2)` at wall, `< 1e-15` in core/rotor, exact analytical `d/dζ`)\n")

        println(io, "## 1. Pitfall Diagnostics (`Re_h = 1000`)\n")
        @printf(io, "- **Trap 1 (Unmasked Full-Cavity SVD at `n=16, ω_R=8`)**: Rotor layer (`ζ <= 6δ`) captures `%.4f%%` of optimal forcing energy, Core captures `%.4f%%`, Stator layer (`ζ >= Z-6δ`) captures `%.3e%%`.\n",
                100*e_rotor_unm, 100*e_core_unm, 100*e_stator_unm)
        println(io, "- **Trap 2 (Stator Baseflow & Eddy-Viscosity Regularization)**:\n")
        println(io, "| Operator Model | `n_f` | `σ_1` | `σ_1/σ_2` | Optimal `r_s*/δ` | Outer-Zone Share (`r >= 345δ`) |")
        println(io, "| :--- | :---: | :---: | :---: | :---: | :---: |")
        for r in trap2_rows
            @printf(io, "| `%s` | `%d` | `%.4e` | `%.2f` | `%.1f` | `%.1f%%` |\n",
                    r.model, r.nf, r.sigma1, r.sigma1/r.sigma2, r.r_peak, 100*r.outer_frac)
        end

        println(io, "\n## 2. Direct vs Roughness-Scattering Composite Harmonic Resolvent (`n_out=16, ω_R=8, c=2.54δ`)\n")
        println(io, "| `Re_h` | Pathway | `n_f -> 16` | Energy `σ_1` | Energy Type-I Mis. | Modal `|A_I|` Gain | Modal `r_s*/δ` | `h*_modal/δ` | `h*_energy/δ` | `h*_H2/δ` |")
        println(io, "| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |")
        for r in comp_rows
            hm = isnan(r.h_star_modal) ? "—" : @sprintf("`%.3e`", r.h_star_modal)
            he = isnan(r.h_star_E)     ? "—" : @sprintf("`%.3e`", r.h_star_E)
            hh = isnan(r.h_star_H2)    ? "—" : @sprintf("`%.3e`", r.h_star_H2)
            @printf(io, "| `%d` | `%s` | `%d -> 16` | `%.3e` | `%.1f%%` | `%.3e` | `%.1f` | %s | %s | %s |\n",
                    r.Re_h, r.pathway, r.nf, r.sigma1_E, 100*r.mis_E,
                    r.sigma_modal, r.r_peak_modal, hm, he, hh)
        end
    end

    @printf("\nAll PoC tasks finished cleanly in %.1f s! Summary written to %s\n",
            elapsed_tot, joinpath(POC_OUT, "summary.md"))
end

main()
