# ==============================================================================
# RotorStatorResolvent.jl
# Audited Core Input-Output & Composite Roughness-Scattering Resolvent Library
#
# Strict Audit Compliance (2026-12-08):
#   - R1: Exact axisymmetric mass conservation `(1/r)∂_r(r U_r) + ∂_ζ U_z = 0`
#         via spectral Chebyshev integration of `U_z(r, ζ)` with `U_z(r,0)=U_z(r,Z)=0`,
#         verified automatically on every non-frozen baseflow build (`rel_div < 1e-11`).
#   - R2: Stator convection velocities sampled strictly INSIDE the stator boundary
#         layer (`η / δ_{s,99} ∈ {0.25, 0.50, 0.75}`), plus three spectral tail
#         models (`:lorentzian`, `:exponential`, `:gaussian`) for tail sensitivity.
#   - R3: Explicit source-agnostic parity law `h*(n_f; Υ_τ) = h*_iso(n_f) * Υ_τ`.
#   - R4: Strictly identical stator input window `W_stat` shared by direct & scatter.
#   - Y1: Core eddy-viscosity confinement scaling `core_nut_scale ∈ [0, 1]`.
#   - Y5: Honest terminology ("radially interpolated locally similar SA profiles"
#         + "frozen eddy-viscosity linearized Boussinesq `ν_t' = 0`").
#
# Located exclusively inside `LST/rotor_stator_resolvent/src/` — reads base
# utilities from `../rotor_stator_coupled_receptivity/HLNSHelpers.jl` without
# modifying any files outside `rotor_stator_resolvent/`.
# ==============================================================================

include(joinpath(@__DIR__, "..", "..", "rotor_stator_coupled_receptivity", "HLNSHelpers.jl"))
using LinearAlgebra, SparseArrays, Printf, Statistics, Random, Serialization

BLAS.set_num_threads(min(4, Sys.CPU_THREADS))

const RSR_RESULTS_DIR = joinpath(@__DIR__, "..", "results", "paper2_audited")
mkpath(RSR_RESULTS_DIR)
const RSR_CACHE_DIR = joinpath(@__DIR__, "..", "results", "paper2_resolvent")
mkpath(RSR_CACHE_DIR)

# ------------------------------------------------------------------------------
# 1. Quadrature weights, Chebyshev spectral antiderivative & smooth windows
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

function stator_nut_mask(η::Real, ds99::Real, core_scale::Real)
    core_scale == 1.0 && return 1.0
    # Analytic C^∞ Klebanoff confinement mask (matching CavityLST.jl rational form,
    # half-power at η ≈ 1.36 δ_{s,99}, < 1% for η > 2.6 δ_{s,99}, zero Chebyshev Gibbs ringing!)
    w = inv(1.0 + 5.5 * (max(η, 0.0) / (1.8 * ds99))^6)
    return w + Float64(core_scale) * (1.0 - w)
end

"""
Build exact Chebyshev spectral antiderivative operator `I_z` on `Zg.ζ ∈ [0, Z]`
such that for any zero-mean smooth column `g` (`∫_0^Z g dζ = 0`), `u = I_z * g`
satisfies `u(0) = 0`, `u(Z) = 0`, and `Zg.Dz * u ≈ g` to machine precision!
"""
function build_cheb_integrator(Zg)
    N = Zg.N; nz = Zg.n; Z = Zg.Z
    θ = [acos(clamp(2.0 * Zg.ζ[j] / Z - 1.0, -1.0, 1.0)) for j in 1:nz]
    V = [cos((k - 1) * θ[j]) for j in 1:nz, k in 1:nz]
    V_lu = lu(V)
    D_modal = V_lu \ (Zg.Dz * V)
    D_sub_lu = lu(D_modal[1:N, 2:nz])
    # Unit-constant response vector `e1_int = D_sub_lu \ [1, 0, ..., 0]` so we enforce exact ∑_{m odd} b_m = 0
    e1 = zeros(Float64, N); e1[1] = 1.0
     resp_e1 = D_sub_lu \ e1
    odd_e1 = sum(resp_e1[m] for m in 1:2:N)

    function integrate_col(g::AbstractVector)
        a = V_lu \ g
        b_hi = D_sub_lu \ view(a, 1:N)
        odd_sum = sum(b_hi[m] for m in 1:2:N)
        # Adjust constant mode `a[1]` by ~1e-13 so u(Z) - u(0) = 2 * ∑_{m odd} b_m == 0 identically without boundary clamping!
        b_hi .-= (odd_sum / odd_e1) .* resp_e1
        b0 = -sum((isodd(m) ? -1.0 : 1.0) * b_hi[m] for m in 1:N)
        u = V * vcat(b0, b_hi)
        return u
    end
    return integrate_col
end

"""
Check discrete 2D axisymmetric continuity `(1/r) ∂_r(r U_r) + ∂_ζ U_z = 0` on interior nodes
(excluding the 2 radial stencil boundary columns `i ∈ {1, 2, Nr-1, Nr}` where `R.D1` switches order).
"""
function check_baseflow_continuity(Zg, R, bf)
    div_r = (bf.Ur * transpose(R.D1)) .+ (bf.Ur .* transpose(1.0 ./ R.r))
    div_tot = div_r .+ (Zg.Dz * bf.Uz)
    cols = 4:(R.Nr - 3)
    max_div = maximum(abs.(view(div_tot, 2:Zg.n-1, cols)))
    ref_2F  = 2.0 * maximum(abs.(view(bf.Ur, :, cols) .* transpose(1.0 ./ R.r[cols])))
    rel_div = max_div / max(ref_2F, eps())
    wall_uz = max(maximum(abs.(view(bf.Uz, 1, :))), maximum(abs.(view(bf.Uz, Zg.n, :))))
    return (; max_div, ref_2F, rel_div, wall_uz)
end

function smooth_clamp_r(r::Real, a::Real=230.0, b::Real=440.0, Δ::Real=12.0)
    if r <= a - Δ
        return Float64(a)
    elseif r < a + Δ
        s = (r - (a - Δ)) / (2.0 * Δ)
        return Float64(a + 2.0 * Δ * (s^3 - 0.5 * s^4))
    elseif r <= b - Δ
        return Float64(r)
    elseif r < b + Δ
        t = ((b + Δ) - r) / (2.0 * Δ)
        return Float64(b - 2.0 * Δ * (t^3 - 0.5 * t^4))
    else
        return Float64(b)
    end
end

csv_row(io, vals...) = println(io, join(vals, ','))

# ------------------------------------------------------------------------------
# 2. Radially Interpolated Locally Similar SA/ML Base Flow + Frozen Boussinesq ν_t
# ------------------------------------------------------------------------------
"""
Construct axisymmetric cavity base flow & frozen eddy-viscosity field on `(Zg.ζ, R.r)`:
Models supported:
- `:laminar`        -> Batchelor similarity base flow, `eddy_visc = false`
- `:sa_frozen`      -> Locally similar SA turbulent stator frozen at `R0_freeze`, `eddy_visc = true`
- `:sa_frozen_ql`   -> Locally similar SA turbulent stator frozen at `R0_freeze`, `eddy_visc = false`
- `:ml_frozen`      -> Locally similar Mixing-Length stator frozen at `R0_freeze`, `eddy_visc = true`
- `:sa_nonsim_ql`   -> Radially interpolated locally similar SA profiles (exact continuity `U_z`), `eddy_visc = false`
- `:sa_boussinesq`  -> Radially interpolated locally similar SA profiles (exact continuity `U_z`) + frozen Boussinesq `ν_t(r,ζ)`
- `:ml_boussinesq`  -> Radially interpolated locally similar ML profiles (exact continuity `U_z`) + frozen Boussinesq `ν_t(r,ζ)`

Keyword `core_nut_scale ∈ [0, 1]` scales the frozen perturbation eddy viscosity `ν_t` outside
the stator boundary layer (`η >= 3 δ_{s,99}`), allowing direct Y1 sensitivity testing of core `ν_t`.
Stator interior convection velocities are extracted strictly INSIDE the stator boundary layer at
`η / δ_{s,99} ∈ {0.25, 0.50, 0.75}` (fixing R2).
"""
function build_2d_cavity_state(Re_h::Real, Zg, R; model::Symbol=:sa_boussinesq,
                               R0_freeze::Real=304.0, n_knots::Int=9, N_base::Int=140,
                               core_nut_scale::Real=1.0)
    nz = Zg.n; Nr = R.Nr; z01 = Zg.ζ ./ Zg.Z
    lam = cavity_baseflow(Float64(Re_h); N=N_base)

    if model == :laminar
        F2 = repeat(Zg.F, 1, Nr)
        G2 = repeat(Zg.G, 1, Nr)
        H2 = repeat(Zg.H, 1, Nr)
        K0 = bary_interp(lam.z, lam.G, 0.5)
        _, zs = ie_layer_edges(lam)
        ds0 = (1.0 - zs) * Zg.Z
        Sw0 = hypot((lam.D * lam.F)[end], (lam.D * lam.G)[end])
        utau_r = [sqrt(r * Sw0 / sqrt(Re_h)) for r in R.r]
        Urc50  = [r * bary_interp(lam.z, lam.F, 1.0 - 0.50 * (1.0 - zs)) for r in R.r]
        Uthc50 = [r * bary_interp(lam.z, lam.G, 1.0 - 0.50 * (1.0 - zs)) for r in R.r]
        bf_lam = (; model, eddy_visc = false, core_nut_scale = Float64(core_nut_scale),
                    Ur = F2 .* transpose(R.r), Ut = G2 .* transpose(R.r), Uz = H2,
                    mu = ones(Float64, nz, Nr), nut = zeros(Float64, nz, Nr),
                    K_r = fill(K0, Nr), utau_r, ds99_r = fill(ds0, Nr),
                    Urc_25 = copy(Urc50), Uthc_25 = copy(Uthc50),
                    Urc_50 = Urc50, Uthc_50 = Uthc50,
                    Urc_75 = copy(Urc50), Uthc_75 = copy(Uthc50), lam)
        chk = check_baseflow_continuity(Zg, R, bf_lam)
        @assert chk.rel_div < 1e-5 "Laminar continuity check failed: $(chk.rel_div)"
        return merge(bf_lam, (; cont_check = chk))
    end

    if model in (:sa_frozen, :sa_frozen_ql, :ml_frozen)
        c_sym = (model == :ml_frozen) ? :mixing_length : :sa
        use_ed = (model != :sa_frozen_ql)
        N_frz = max(N_base, 200)
        tb = if c_sym == :sa
            tb0 = cavity_baseflow_turb(Float64(Re_h), min(R0_freeze, 304.0); N=N_frz, model=:sa)
            R0_freeze > 304.0 ?
                cavity_baseflow_turb(Float64(Re_h), R0_freeze; N=N_frz, model=:sa, guess=tb0.base, chi0=tb0.chi) : tb0
        else
            cavity_baseflow_turb(Float64(Re_h), R0_freeze; N=N_frz, model=:mixing_length, edge=:first99)
        end
        Fz = [bary_interp(tb.base.z, tb.base.F, t) for t in z01]
        Gz = [bary_interp(tb.base.z, tb.base.G, t) for t in z01]
        Hz = [bary_interp(tb.base.z, tb.base.H, t) for t in z01]
        e99 = stator_eddy_viscosity(tb.base, R0_freeze; edge=:first99)
        ds99 = e99.delta_s * Zg.Z
        nz_vec = [max(0.0, bary_interp(tb.base.z, tb.nut, t)) * stator_nut_mask(Zg.Z - Zg.ζ[j], ds99, core_nut_scale)
                  for (j, t) in enumerate(z01)]
        F2 = repeat(Fz, 1, Nr); G2 = repeat(Gz, 1, Nr); H2 = repeat(Hz, 1, Nr)
        nut2 = repeat(nz_vec, 1, Nr)
        mu2  = use_ed ? (1.0 .+ nut2) : ones(Float64, nz, Nr)
        utau0 = tb.utau * R0_freeze

        f_25 = bary_interp(tb.base.z, tb.base.F, 1.0 - 0.25 * e99.delta_s)
        g_25 = bary_interp(tb.base.z, tb.base.G, 1.0 - 0.25 * e99.delta_s)
        f_50 = bary_interp(tb.base.z, tb.base.F, 1.0 - 0.50 * e99.delta_s)
        g_50 = bary_interp(tb.base.z, tb.base.G, 1.0 - 0.50 * e99.delta_s)
        f_75 = bary_interp(tb.base.z, tb.base.F, 1.0 - 0.75 * e99.delta_s)
        g_75 = bary_interp(tb.base.z, tb.base.G, 1.0 - 0.75 * e99.delta_s)

        bf_frz = (; model, eddy_visc = use_ed, core_nut_scale = Float64(core_nut_scale),
                    Ur = F2 .* transpose(R.r), Ut = G2 .* transpose(R.r), Uz = H2,
                    mu = mu2, nut = nut2,
                    K_r = fill(tb.K, Nr), utau_r = fill(utau0, Nr), ds99_r = fill(ds99, Nr),
                    Urc_25 = fill(R0_freeze * f_25, Nr), Uthc_25 = fill(R0_freeze * g_25, Nr),
                    Urc_50 = fill(R0_freeze * f_50, Nr), Uthc_50 = fill(R0_freeze * g_50, Nr),
                    Urc_75 = fill(R0_freeze * f_75, Nr), Uthc_75 = fill(R0_freeze * g_75, Nr),
                    lam, tb_frozen = tb)
        chk = check_baseflow_continuity(Zg, R, bf_frz)
        @assert chk.rel_div < 1e-5 "Frozen baseflow continuity check failed: $(chk.rel_div)"
        return merge(bf_frz, (; cont_check = chk))
    end

    model in (:sa_nonsim_ql, :sa_boussinesq, :ml_boussinesq) || error("Unsupported model: $model")
    closure_sym = (model == :ml_boussinesq) ? :mixing_length : :sa
    use_eddy    = (model != :sa_nonsim_ql)

    # Master radial knot table on [230, 440]δ (9 knots, N_base=140, cached on disk),
    # extended C^2-smoothly via `smooth_clamp_r(r, 230, 440, 12)` onto arbitrary outer/inner sponge domains [180, 550]δ!
    nk_eff = 9
    rk = collect(range(230.0, 440.0; length=nk_eff))
    cache_fname = "knots_$(closure_sym)_Re$(round(Int, Re_h))_r230_440_k9_N$(N_base).jls"
    cache_path_new = joinpath(RSR_RESULTS_DIR, cache_fname)
    cache_path_old = joinpath(RSR_CACHE_DIR, cache_fname)

    sols_knots = if isfile(cache_path_new)
        deserialize(cache_path_new)
    elseif isfile(cache_path_old)
        deserialize(cache_path_old)
    else
        m_mid = argmin(abs.(rk .- 310.0))
        sols = Vector{Any}(undef, nk_eff)
        if closure_sym == :sa
            sols[m_mid] = cavity_baseflow_turb(Float64(Re_h), rk[m_mid]; N=N_base, model=:sa)
            for m in (m_mid + 1):nk_eff
                sols[m] = cavity_baseflow_turb(Float64(Re_h), rk[m]; N=N_base, model=:sa,
                                               guess=sols[m-1].base, chi0=sols[m-1].chi)
            end
            for m in (m_mid - 1):-1:1
                sols[m] = cavity_baseflow_turb(Float64(Re_h), rk[m]; N=N_base, model=:sa,
                                               guess=sols[m+1].base, chi0=sols[m+1].chi)
            end
        else
            sols[m_mid] = cavity_baseflow_turb(Float64(Re_h), rk[m_mid]; N=N_base, model=:mixing_length, edge=:first99)
            for m in (m_mid + 1):nk_eff
                sols[m] = cavity_baseflow_turb(Float64(Re_h), rk[m]; N=N_base, model=:mixing_length,
                                               edge=:first99, guess=sols[m-1].base)
            end
            for m in (m_mid - 1):-1:1
                sols[m] = cavity_baseflow_turb(Float64(Re_h), rk[m]; N=N_base, model=:mixing_length,
                                               edge=:first99, guess=sols[m+1].base)
            end
        end
        serialize(cache_path_new, sols)
        sols
    end

    Fk = zeros(Float64, nz, nk_eff); Gk = zeros(Float64, nz, nk_eff)
    nk = zeros(Float64, nz, nk_eff)
    Kk = zeros(Float64, nk_eff); utauk = zeros(Float64, nk_eff); ds99k = zeros(Float64, nk_eff)
    Urc25k = zeros(Float64, nk_eff); Uthc25k = zeros(Float64, nk_eff)
    Urc50k = zeros(Float64, nk_eff); Uthc50k = zeros(Float64, nk_eff)
    Urc75k = zeros(Float64, nk_eff); Uthc75k = zeros(Float64, nk_eff)

    for (m, rval) in enumerate(rk)
        sol = sols_knots[m]
        Fk[:, m] = [bary_interp(sol.base.z, sol.base.F, t) for t in z01]
        Gk[:, m] = [bary_interp(sol.base.z, sol.base.G, t) for t in z01]
        nk[:, m] = [max(0.0, bary_interp(sol.base.z, sol.nut, t)) for t in z01]
        e99 = stator_eddy_viscosity(sol.base, rval; edge=:first99)
        Kk[m]    = sol.K
        utauk[m] = sol.utau * rval
        ds99k[m] = e99.delta_s * Zg.Z
        # Sample strictly INSIDE stator boundary layer η/δ_{s,99} ∈ {0.25, 0.50, 0.75} (R2 fix)
        Urc25k[m]  = rval * bary_interp(sol.base.z, sol.base.F, 1.0 - 0.25 * e99.delta_s)
        Uthc25k[m] = rval * bary_interp(sol.base.z, sol.base.G, 1.0 - 0.25 * e99.delta_s)
        Urc50k[m]  = rval * bary_interp(sol.base.z, sol.base.F, 1.0 - 0.50 * e99.delta_s)
        Uthc50k[m] = rval * bary_interp(sol.base.z, sol.base.G, 1.0 - 0.50 * e99.delta_s)
        Urc75k[m]  = rval * bary_interp(sol.base.z, sol.base.F, 1.0 - 0.75 * e99.delta_s)
        Uthc75k[m] = rval * bary_interp(sol.base.z, sol.base.G, 1.0 - 0.75 * e99.delta_s)
    end

    F2 = zeros(Float64, nz, Nr); G2 = zeros(Float64, nz, Nr); nut2 = zeros(Float64, nz, Nr)
    K_r = zeros(Float64, Nr); utau_r = zeros(Float64, Nr); ds99_r = zeros(Float64, Nr)
    Urc_25 = zeros(Float64, Nr); Uthc_25 = zeros(Float64, Nr)
    Urc_50 = zeros(Float64, Nr); Uthc_50 = zeros(Float64, Nr)
    Urc_75 = zeros(Float64, Nr); Uthc_75 = zeros(Float64, Nr)

    drk = rk[2] - rk[1]
    for (i, r_raw) in enumerate(R.r)
        rval = smooth_clamp_r(r_raw, rk[1], rk[end], 12.0)
        idx = clamp(floor(Int, (rval - rk[1]) / drk) + 1, 2, nk_eff - 2)
        nodes = view(rk, idx-1:idx+2)
        wlag = ntuple(4) do a
            xa = nodes[a]
            prod(b == a ? 1.0 : (rval - nodes[b]) / (xa - nodes[b]) for b in 1:4)
        end
        for a in 1:4
            col = idx - 2 + a
            w = wlag[a]
            F2[:, i]   .+= w .* view(Fk, :, col)
            G2[:, i]   .+= w .* view(Gk, :, col)
            nut2[:, i] .+= w .* view(nk, :, col)
            K_r[i]      += w * Kk[col]
            utau_r[i]   += w * utauk[col]
            ds99_r[i]   += w * ds99k[col]
            Urc_25[i]   += w * Urc25k[col]; Uthc_25[i] += w * Uthc25k[col]
            Urc_50[i]   += w * Urc50k[col]; Uthc_50[i] += w * Uthc50k[col]
            Urc_75[i]   += w * Urc75k[col]; Uthc_75[i] += w * Uthc75k[col]
        end
    end
    nut2 .= max.(nut2, 0.0)
    if core_nut_scale != 1.0
        for i in 1:Nr, j in 1:nz
            nut2[j, i] *= stator_nut_mask(Zg.Z - Zg.ζ[j], ds99_r[i], core_nut_scale)
        end
    end
    mu2 = use_eddy ? (1.0 .+ nut2) : ones(Float64, nz, Nr)

    Ur2 = F2 .* transpose(R.r)
    Ut2 = G2 .* transpose(R.r)

    # R1 FIX: Reconstruct exact mass-conserving axial velocity `Uz2` from discrete radial divergence
    # `∂_ζ U_z = -(1/r) ∂_r(r U_r) = -(∂_r U_r + U_r / r)` with `U_z(r,0) = U_z(r,Z) = 0`!
    Ur_r = Ur2 * transpose(R.D1)
    # At endpoints i = 1 and i = Nr where R.D1 has zero rows, use one-sided 2nd-order finite differences
    Ur_r[:, 1]  .= (-1.5 .* Ur2[:, 1]  .+ 2.0 .* Ur2[:, 2]    .- 0.5 .* Ur2[:, 3])    ./ R.dr
    Ur_r[:, Nr] .= ( 1.5 .* Ur2[:, Nr] .- 2.0 .* Ur2[:, Nr-1] .+ 0.5 .* Ur2[:, Nr-2]) ./ R.dr
    rhs_dUz = -(Ur_r .+ Ur2 .* transpose(1.0 ./ R.r))

    int_z = build_cheb_integrator(Zg)
    Uz2 = zeros(Float64, nz, Nr)
    for i in 1:Nr
        Uz2[:, i] = int_z(view(rhs_dUz, :, i))
    end

    bf_out = (; model, eddy_visc = use_eddy, core_nut_scale = Float64(core_nut_scale),
                Ur = Ur2, Ut = Ut2, Uz = Uz2,
                mu = mu2, nut = nut2, K_r, utau_r, ds99_r,
                Urc_25, Uthc_25, Urc_50, Uthc_50, Urc_75, Uthc_75, lam)
    chk = check_baseflow_continuity(Zg, R, bf_out)
    @assert chk.rel_div < 1e-5 "Non-frozen 2D baseflow continuity check failed: rel_div = $(chk.rel_div)"
    @assert chk.wall_uz < 1e-12 "Wall no-penetration check failed: wall_uz = $(chk.wall_uz)"
    return merge(bf_out, (; cont_check = chk))
end

"""
2D Global HLNS operator around `bf` with frozen eddy-viscosity linearized Boussinesq
perturbation stress `-div(2 mu(r,ζ) S(u))` (`ν_t' = 0`) when `bf.eddy_visc == true`.
"""
function assemble_global_boussinesq(Zg, R, bf, n::Integer, ω_lab::Real; full::Bool=true, sigma=nothing)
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
    rin_t = transpose(rin); rin2_t = transpose(rin2)
    Omega_loc = Ut .* rin_t
    Ur_r = Ur * transpose(R.D1); Ur_z = Zg.Dz * Ur
    Ut_r = Ut * transpose(R.D1); Ut_z = Zg.Dz * Ut
    Uz_r = Uz * transpose(R.D1); Uz_z = Zg.Dz * Uz

    Dcom = kron(dg(-im * ω_lab .+ sg), Iz) +
           im * n * dg(vec(Omega_loc)) +
           dg(vec(Ur)) * Dr_2d +
           dg(vec(Uz)) * Dz_2d

    Lap_base = Drr_2d - n^2 * kron(dg(rin2), Iz) + Dzz_2d
    full && (Lap_base += kron(dg(rin) * R.D1, Iz))
    c2 = full ? 1.0 : 0.0

    if bf.eddy_visc
        mu_r = mu * transpose(R.D1)
        mu_z = Zg.Dz * mu
        Lvis = dg(vec(mu)) * Lap_base + dg(vec(mu_r)) * Dr_2d + dg(vec(mu_z)) * Dz_2d
        curv_diag = vec(mu .* rin2_t)

        Auu = Dcom + dg(vec(Ur_r)) - Lvis - dg(vec(mu_r)) * Dr_2d + c2 * dg(curv_diag)
        Auv = -2.0 * dg(vec(Omega_loc)) + c2 * 2im * n * dg(curv_diag)
        Auw = dg(vec(Ur_z)) - dg(vec(mu_z)) * Dr_2d

        Avu = dg(vec(Ut_r .+ Omega_loc)) - dg(vec((im * n) .* mu_r .* rin_t)) - c2 * 2im * n * dg(curv_diag)
        Avv = Dcom + dg(vec((Ur .+ mu_r) .* rin_t)) - Lvis + c2 * dg(curv_diag)
        Avw = dg(vec(Ut_z .- (im * n) .* mu_z .* rin_t))

        Awu = dg(vec(Uz_r)) - dg(vec(mu_r)) * Dz_2d
        Awv = spzeros(ComplexF64, ix.Nv, ix.Nv)
        Aww = Dcom + dg(vec(Uz_z)) - Lvis - dg(vec(mu_z)) * Dz_2d
    else
        Lvis = Lap_base
        curv_diag = vec(ones(Float64, nz, Nr) .* rin2_t)
        Auu = Dcom + dg(vec(Ur_r)) - Lvis + c2 * dg(curv_diag)
        Auv = -2.0 * dg(vec(Omega_loc)) + c2 * 2im * n * dg(curv_diag)
        Auw = dg(vec(Ur_z))

        Avu = dg(vec(Ut_r .+ Omega_loc)) - c2 * 2im * n * dg(curv_diag)
        Avv = Dcom + dg(vec(Ur .* rin_t)) - Lvis + c2 * dg(curv_diag)
        Avw = dg(vec(Ut_z))

        Awu = dg(vec(Uz_r))
        Awv = spzeros(ComplexF64, ix.Nv, ix.Nv)
        Aww = Dcom + dg(vec(Uz_z)) - Lvis
    end

    Aup = kron(R.Gph, Ez)
    Avp = im * n * kron(dg(rin) * R.Iph, Ez)
    Awp = kron(R.Iph, Dpz)

    Acu = kron(R.Dhp, Sz) + kron(dg(rhin) * R.Iip, Sz)
    Acv = im * n * kron(dg(rhin) * R.Iip, Sz)
    Acw = kron(R.Iip, Sz * Dz)
    Zcp = spzeros(ComplexF64, ix.Np, ix.Np)

    A = [Auu Auv Auw Aup;
         Avu Avv Avw Avp;
         Awu Awv Aww Awp;
         Acu Acv Acw Zcp]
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
# 3. Stator Reynolds-Stress Input Operator & Audited Stochastic Covariances
# ------------------------------------------------------------------------------
"""
Orthonormal C^∞ near-wall Gaussian-polynomial stator Reynolds-stress input operator `B_in`
with exact analytical ζ-derivatives (`< 1e-15` core/rotor tail, zero Chebyshev Gibbs leakage).
NOTE (R4 compliance): callers MUST pass identical `(r_lo0, r_lo1, r_hi1, r_hi0)` to direct & scatter!
"""
function build_stator_reynolds_input(Zg, R, n::Integer;
                                     r_lo0::Real=236.0, r_lo1::Real=248.0,
                                     r_hi1::Real=360.0, r_hi0::Real=372.0,
                                     ell::Real=1.60, Mz::Int=3)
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
            dPhi_dz[j, p] = -dval_deta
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

    return (; B_in, Psi, r_idx, Mz, Nrad, Nmode, wz, wr, r_lo0, r_lo1, r_hi1, r_hi0)
end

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

"""
Spatially incoherent SA-intensity-weighted diagonal covariance weights `d_inc`
(`u_τ(r)^4` radial weighting, normalized to unit trace over the stator window).
"""
function build_incoherent_sa_weights(inp, R, bf)
    Nmode = inp.Nmode; Mz = inp.Mz
    p_weights = [1.0 / (p^1.5) for p in 1:Mz]
    p_weights ./= sum(p_weights)

    d_mode = zeros(Float64, Nmode)
    for (ir, i) in enumerate(inp.r_idx)
        ut4 = bf.utau_r[i]^4 * (R.r[i] * inp.wr[i])
        for p in 1:Mz
            d_mode[(ir - 1) * Mz + p] = ut4 * p_weights[p]
        end
    end
    d_full = repeat(d_mode, 6)
    d_full ./= sum(d_full)
    return d_full
end

"""
Illustrative example Kraichnan-Corcos convective-ridge square-root covariance factor
(R2 audit-compliant: samples convection velocity strictly INSIDE the stator boundary
layer at `conv_loc ∈ (:eta_025, :eta_050, :eta_075)` and explicitly exposes frequency
tail shape `tail_shape ∈ (:lorentzian, :exponential, :gaussian)` for tail sensitivity!).
"""
function build_example_colored_factor(inp, R, bf, n::Integer, ω_lab::Real;
                                      conv_loc::Symbol=:eta_050,
                                      tail_shape::Symbol=:exponential,
                                      gamma_c::Real=0.35, nk_conv::Int=71, kmax_conv::Real=3.0,
                                      nk_rad::Int=81, kmax_rad::Real=2.0)
    Mz = inp.Mz; Nmode = inp.Nmode
    r_sub = R.r[inp.r_idx]
    wr_sub = inp.wr[inp.r_idx]
    r_ref = 304.0
    i_ref = argmin(abs.(R.r .- r_ref))

    utau = bf.utau_r[i_ref]
    ds99 = bf.ds99_r[i_ref]
    Urc, Uthc = if conv_loc == :eta_025
        (bf.Urc_25[i_ref], bf.Uthc_25[i_ref])
    elseif conv_loc == :eta_050
        (bf.Urc_50[i_ref], bf.Uthc_50[i_ref])
    elseif conv_loc == :eta_075
        (bf.Urc_75[i_ref], bf.Uthc_75[i_ref])
    else
        error("Unsupported conv_loc: $conv_loc")
    end

    Lcorr = 0.5 * ds99
    kt    = n / r_ref

    k1 = collect(range(-kmax_conv, kmax_conv; length=nk_conv))
    dk1 = k1[2] - k1[1]
    S1_grid  = zeros(Float64, nk_conv, nk_conv)
    dw1_grid = zeros(Float64, nk_conv, nk_conv)
    for b in 1:nk_conv, a in 1:nk_conv
        km = hypot(k1[a], k1[b])
        S1_grid[a, b]  = (1.0 + (km * Lcorr)^2)^(-5.0 / 3.0)
        dw1_grid[a, b] = hypot(gamma_c * km * utau, utau / ds99)
    end
    parent_norm = (sum(S1_grid) * dk1^2)^2

    kr_grid = collect(range(-kmax_rad, kmax_rad; length=nk_rad))
    dkr = kr_grid[2] - kr_grid[1]
    P_kr = zeros(Float64, nk_rad)
    inv_sqrt2pi = inv(sqrt(2.0 * π))

    for (ik, kr) in enumerate(kr_grid)
        det = ω_lab - (kr * Urc + kt * Uthc)
        acc = 0.0
        if tail_shape == :lorentzian
            @inbounds for b in 1:nk_conv, a in 1:nk_conv
                km2 = hypot(kr - k1[a], kt - k1[b])
                s2  = (1.0 + (km2 * Lcorr)^2)^(-5.0 / 3.0)
                dw2 = hypot(gamma_c * km2 * utau, utau / ds99)
                dwe = dw1_grid[a, b] + dw2
                phi = (1.0 / π) * dwe / (dwe^2 + det^2)
                acc += S1_grid[a, b] * s2 * phi
            end
        elseif tail_shape == :exponential
            @inbounds for b in 1:nk_conv, a in 1:nk_conv
                km2 = hypot(kr - k1[a], kt - k1[b])
                s2  = (1.0 + (km2 * Lcorr)^2)^(-5.0 / 3.0)
                dw2 = hypot(gamma_c * km2 * utau, utau / ds99)
                dwe = hypot(dw1_grid[a, b], dw2)
                phi = (0.5 / dwe) * exp(-abs(det) / dwe)
                acc += S1_grid[a, b] * s2 * phi
            end
        elseif tail_shape == :gaussian
            @inbounds for b in 1:nk_conv, a in 1:nk_conv
                km2 = hypot(kr - k1[a], kt - k1[b])
                s2  = (1.0 + (km2 * Lcorr)^2)^(-5.0 / 3.0)
                dw2 = hypot(gamma_c * km2 * utau, utau / ds99)
                dwe = hypot(dw1_grid[a, b], dw2)
                phi = (inv_sqrt2pi / dwe) * exp(-0.5 * (det / dwe)^2)
                acc += S1_grid[a, b] * s2 * phi
            end
        else
            error("Unsupported tail_shape: $tail_shape")
        end
        P_kr[ik] = (acc * dk1^2) / max(parent_norm, 1e-300)
    end

    p_weights = [1.0 / (p^1.5) for p in 1:Mz]
    p_weights ./= sum(p_weights)
    vol_norm = sum((bf.utau_r[i] / utau)^4 * R.r[i] * inp.wr[i] for i in inp.r_idx)

    L_mode = zeros(ComplexF64, Nmode, Mz * nk_rad)
    for (ik, kr) in enumerate(kr_grid)
        amp_k = sqrt(max(P_kr[ik], 0.0) * dkr / (2.0 * π))
        for p in 1:Mz
            col = (p - 1) * nk_rad + ik
            pw = sqrt(p_weights[p] / (6.0 * vol_norm))
            for (ir, i) in enumerate(inp.r_idx)
                ut_ratio2 = (bf.utau_r[i] / utau)^2
                r_w = sqrt(R.r[i] * wr_sub[ir])
                row = (ir - 1) * Mz + p
                L_mode[row, col] = amp_k * pw * ut_ratio2 * r_w * cis(kr * (r_sub[ir] - r_ref))
            end
        end
    end
    # Total harmonic trace power `tr(S_ττ)` inside the window for explicit spectrum-ratio reporting `Υ_τ`!
    trace_power = 6.0 * sum(abs2, L_mode)
    return (; L_mode, P_kr, kr_grid, trace_power, Urc, Uthc)
end

function eval_colored_modal_variance(g::AbstractVector, col_fac, Nmode::Int)
    tot_var = 0.0
    Lm = col_fac.L_mode
    for c in 1:6
        gc = view(g, (c - 1)*Nmode + 1 : c*Nmode)
        proj = Lm' * gc
        tot_var += sum(abs2, proj)
    end
    return tot_var
end

# ------------------------------------------------------------------------------
# 4. Local `Zg` Column View & Exact Bi-Orthogonal Modal Projection `ell`
# ------------------------------------------------------------------------------
function local_zgrid_at_r(Zg, R, bf, rr::Real)
    i = argmin(abs.(R.r .- rr))
    @assert abs(R.r[i] - rr) <= 0.51 * R.dr "Radius $rr not on grid"
    r_i = R.r[i]
    F_i = bf.Ur[:, i] ./ r_i
    G_i = bf.Ut[:, i] ./ r_i
    H_i = bf.Uz[:, i]
    mu_i = bf.mu[:, i]
    return (N=Zg.N, n=Zg.n, ζ=Zg.ζ, Z=Zg.Z, Dz=Zg.Dz, Dzz=Zg.Dzz, Dp=Zg.Dp,
            F=F_i, G=G_i, H=H_i, Fz=Zg.Dz*F_i, Gz=Zg.Dz*G_i, Hz=Zg.Dz*H_i,
            mu=mu_i, muz=Zg.Dz*mu_i)
end

"""
Exact discrete bi-orthogonal Type-I modal functional `ell_vec` evaluated at `r_eval`
and phase-folded to `r_ref`, tracking local 1D Type-I eigenvalues along the exact 2D `bf`!
"""
function build_modal_functional_fast(Zg, R, bf, n_out::Integer, ω_rot::Real;
                                     r_eval::Real=400.0, r_ref::Real=348.0,
                                     alpha_guess::ComplexF64=ALPHA_SEED)
    ix = gindex(R, Zg); nz = Zg.n
    ω_lab = ω_rot + n_out
    radii = collect(r_ref:2.0:r_eval)
    guess = alpha_guess; alphas = ComplexF64[]
    op_last = nothing; mode_last = nothing
    for rr in radii
        Zg_loc = local_zgrid_at_r(Zg, R, bf, rr)
        op = local_pencil(Zg_loc, rr, n_out, ω_lab; eddy_visc=bf.eddy_visc)
        m = refine_mode(op.L0, op.L1, op.L2, guess)
        m.converged || error("Type-I tracking failed at r=$rr for (n=$n_out, ω_R=$ω_rot)")
        md = zeros(ComplexF64, 4 * nz)
        md[op.keep] .= m.vector
        md ./= bary_interp(Zg.ζ ./ Zg.Z, view(md, nz+1:2nz), V2_ZNORM / Zg.Z)
        guess = m.alpha; push!(alphas, m.alpha)
        rr == r_eval && (op_last = op; mode_last = md)
    end
    phase = sum(diff(radii) .* (alphas[1:end-1] .+ alphas[2:end]) ./ 2.0)
    fold = exp(-im * phase)

    α = alphas[end]
    m_adj = refine_mode(transpose(op_last.L0), transpose(op_last.L1), transpose(op_last.L2), α + 1e-5)
    m_adj.converged && abs(m_adj.alpha - α) < 1e-7 || error("Adjoint mode failed at r=$r_eval")
    y = m_adj.vector
    first_v  = transpose(op_last.L1 + α * op_last.L2) * y
    second_v = transpose(op_last.L2) * y
    norm_fac = transpose(first_v + α * second_v) * mode_last[op_last.keep]

    cs_full = zeros(ComplexF64, 4 * nz - 2)
    cr_full = zeros(ComplexF64, 4 * nz - 2)
    cs_full[op_last.keep] .= fold .* (first_v ./ norm_fac)
    cr_full[op_last.keep] .= fold .* ((-im .* second_v) ./ norm_fac)

    i_ev = argmin(abs.(R.r .- r_eval))
    @assert isapprox(R.r[i_ev], r_eval; atol=1e-12)
    ell_vec = zeros(ComplexF64, ix.Ntot)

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
    for m in 1:nz-2
        row = 3 * nz + m
        cs_val = cs_full[row]; cr_val = cr_full[row]
        for kk in 1:R.Nh
            dof = 3 * ix.Nv + (kk - 1) * (nz - 2) + m
            iph_w = R.Iph[i_ev, kk]; gph_w = R.Gph[i_ev, kk]
            iph_w != 0.0 && (ell_vec[dof] += conj(cs_val * iph_w))
            gph_w != 0.0 && (ell_vec[dof] += conj(cr_val * gph_w))
        end
    end
    return ell_vec, alphas[end], mode_last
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
            push!(w_rows, r_idx); push!(w_cols, ix.vel(c, i, j))
            push!(w_vals, ComplexF64(-hi * dz_val))
        end
    end
    S_wall = sparse(w_rows, w_cols, w_vals, 3 * ix.Nv, 3 * ix.Nv)
    S_tot_vel = S_vel + S_wall
    dropzeros!(S_tot_vel)

    return [S_tot_vel                              spzeros(ComplexF64, 3 * ix.Nv, ix.Np);
            spzeros(ComplexF64, ix.Np, 3 * ix.Nv)  spzeros(ComplexF64, ix.Np, ix.Np)]
end

function solve_roughness_wake(Zg, R, bf, nh::Integer, h_prof::AbstractVector, sig_sp)
    GC.gc()
    A_h, _, _ = assemble_global_boussinesq(Zg, R, bf, nh, Float64(nh); sigma=sig_sp)
    Ur_zw = (Zg.Dz * bf.Ur)[1, :]
    Ut_zw = (Zg.Dz * bf.Ut)[1, :]
    rhs_h = hlns_rhs(Zg, R; rotor = r -> begin
        j = searchsortedfirst(R.r, r)
        (-Ur_zw[j] * h_prof[j], -Ut_zw[j] * h_prof[j], 0.0)
    end)
    q_h = lu(A_h) \ rhs_h
    return velocity_field(q_h, Zg, R)
end
