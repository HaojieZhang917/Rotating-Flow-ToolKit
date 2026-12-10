# Shared HLNS modal-projection, scattering-RHS, and solver utilities.
include(joinpath(@__DIR__, "CavityLST.jl")); using .CavityLST
include(joinpath(@__DIR__, "CavityGlobal.jl")); using .CavityGlobal
include(joinpath(@__DIR__, "local_mode_tracking.jl"))
using LinearAlgebra, SparseArrays, Printf, Statistics

const RE_H = 1000.0
const N_MODE = 16
const OMEGA_LAB = 24.0
const ALPHA_SEED = 0.448834 - 0.014588im

const INCIDENT_N = -10
const ROUGHNESS_N = N_MODE - INCIDENT_N
const TARGET_OMEGA_ROT = OMEGA_LAB - N_MODE
const SCATTER_CENTER = 304.0
const ROUGHNESS_WIDTH = 10.0
const ROUGHNESS_HEIGHT = 0.01
const INCIDENT_CARRIER = 0.10
const LONG_CARRIER = INCIDENT_CARRIER

const V2_CENTER = 304.0
const V2_ZNORM = 0.0478 * sqrt(1000.0)
const V2_ZWIDTH = 0.02 * sqrt(1000.0)
const V2_CARRIER = 0.10

# Canonical solenoidal stator Bödewadt spiral-roll triad parameters for nonlinear RHS forcing
# f_NL = -div(u_a ⊗ u_b + u_b ⊗ u_a) = -[(u_a·∇)u_b + (u_b·∇)u_a]
const STATOR_ELL_S = 1.60      # Stator vortex roll wall-normal scale (in δ; |f_NL| peaks at Z - ζ ≈ 1.52δ)
const STATOR_TILT_DEG = 16.0   # Bödewadt spiral roll tilt angle ±16° (Schouveiler et al. 2001, JFM)
const STATOR_DN_EDDY = 16      # Parent eddy azimuthal wavenumber offset Δn
const STATOR_DA_EDDY = 0.35    # Parent eddy radial wavenumber offset Δα (in 1/δ)

function stator_eddy_triad_params(n_em::Integer, alpha_em::Real;
                                  dn::Int=STATOR_DN_EDDY, da::Real=STATOR_DA_EDDY)
    na = fld(Int(n_em), 2) + dn
    nb = Int(n_em) - na
    aa = 0.5 * Float64(alpha_em) + Float64(da)
    ab = Float64(alpha_em) - aa
    return na, aa, nb, ab
end

"""
Exact divergence-free 3D cylindrical stator boundary-layer eddy wavepacket u_m = curl(Psi_m)
localized in the stator Bödewadt layer (eta = Z - zeta >= 0), normalized at r0 so max_zeta ||u_m(r0,zeta)||_2 = amp.
"""
function solenoidal_stator_eddy_2d(Zg, R; r0::Real=V2_CENTER, W_pkt::Real=12.0*sqrt(2.0),
                                   n_m::Int, alpha_m::Real, ell_s::Real=STATOR_ELL_S,
                                   tilt_deg::Real=STATOR_TILT_DEG, amp::Real=1.0)
    nz = Zg.n; Nr = R.Nr; Z = Zg.Z
    ct = cosd(tilt_deg); cr = sind(tilt_deg)
    chi = zeros(Float64, nz); dchi = zeros(Float64, nz)
    for j in 2:nz-1
        eta = Z - Zg.ζ[j]
        s = eta / ell_s
        ex = exp(-0.5 * s^2)
        chi[j] = 0.5 * ell_s * s^2 * ex
        dchi[j] = s * (1.0 - 0.5 * s^2) * ex
    end
    dPhi0 = im * alpha_m + 1.0 / r0
    u0 = ct .* dchi; v0 = -cr .* dchi
    w0 = (ct * dPhi0 - cr * (im * n_m / r0)) .* chi
    sc = amp / maximum(sqrt.(abs2.(u0) .+ abs2.(v0) .+ abs2.(w0)))

    u = zeros(ComplexF64, nz, Nr); v = zeros(ComplexF64, nz, Nr); w = zeros(ComplexF64, nz, Nr)
    for (i, r) in enumerate(R.r)
        dr = r - r0
        Phi = sc * exp(-0.5 * (dr / W_pkt)^2) * cis(alpha_m * dr)
        dPhi = (-dr / W_pkt^2 + im * alpha_m) * Phi
        wf = ct * (dPhi + Phi / r) - cr * (im * n_m / r) * Phi
        @inbounds for j in 1:nz
            u[j, i] = ct * Phi * dchi[j]
            v[j, i] = -cr * Phi * dchi[j]
            w[j, i] = wf * chi[j]
        end
    end
    return (; u, v, w)
end

"""
2D global HLNS quadratic Reynolds-stress RHS f_NL = -[(u_a·∇)u_b + (u_b·∇)u_a] for emitted wave (n_em, alpha_em).
"""
function nl_stator_rhs_2d(Zg, R; r0::Real=V2_CENTER, W_f::Real=12.0, n_em::Integer, alpha_em::Real,
                          ell_s::Real=STATOR_ELL_S, tilt_deg::Real=STATOR_TILT_DEG, amp::Real=1.0)
    na, aa, nb, ab = stator_eddy_triad_params(n_em, alpha_em)
    Wp = sqrt(2.0) * W_f
    ua = solenoidal_stator_eddy_2d(Zg, R; r0, W_pkt=Wp, n_m=na, alpha_m=aa, ell_s, tilt_deg=+tilt_deg, amp)
    ub = solenoidal_stator_eddy_2d(Zg, R; r0, W_pkt=Wp, n_m=nb, alpha_m=ab, ell_s, tilt_deg=-tilt_deg, amp)
    dua = ie_velocity_gradient(ua, Zg, R); dub = ie_velocity_gradient(ub, Zg, R)
    src = map((x, y) -> -(x .+ y),
              ie_cylindrical_advection(ua, ub, dub, nb, R),
              ie_cylindrical_advection(ub, ua, dua, na, R))
    body(r, ζ) = ntuple(c -> src[c][searchsortedfirst(Zg.ζ, ζ), searchsortedfirst(R.r, r)], 3)
    return hlns_rhs(Zg, R; body), src
end

"""
1D Fourier-transformed stator Reynolds-stress divergence at radial wavenumber `alpha_eval` on `CavityGlobal` Zg
(in Ω²δ units, matching `local_pencil(Zg, r0, n_em, ω)`).
"""
function nl_stator_rhs_1d_global(Zg, r0::Real, n_em::Integer, alpha_eval::Real;
                                 alpha_carrier::Real=LONG_CARRIER, ell_s::Real=STATOR_ELL_S,
                                 tilt_deg::Real=STATOR_TILT_DEG, amp::Real=1.0)
    na, aa, nb, ab = stator_eddy_triad_params(n_em, alpha_carrier)
    nz = Zg.n; Z = Zg.Z
    function eddy1d(nm, am, td)
        ct = cosd(td); cr = sind(td)
        chi = zeros(Float64, nz); dchi = zeros(Float64, nz)
        for j in 2:nz-1
            s = (Z - Zg.ζ[j]) / ell_s
            ex = exp(-0.5 * s^2)
            chi[j] = 0.5 * ell_s * s^2 * ex
            dchi[j] = s * (1.0 - 0.5 * s^2) * ex
        end
        u0 = ct .* dchi; v0 = -cr .* dchi
        w0 = (ct * (im * am + 1.0 / r0) - cr * (im * nm / r0)) .* chi
        sc = amp / maximum(sqrt.(abs2.(u0) .+ abs2.(v0) .+ abs2.(w0)))
        return ComplexF64.(sc .* u0), ComplexF64.(sc .* v0), ComplexF64.(sc .* w0)
    end
    ua, va, wa = eddy1d(na, aa, +tilt_deg)
    ub, vb, wb = eddy1d(nb, ab, -tilt_deg)
    Trr = 2.0 .* ua .* ub
    Trt = ua .* vb .+ ub .* va
    Trz = ua .* wb .+ ub .* wa
    Ttt = 2.0 .* va .* vb
    Ttz = va .* wb .+ vb .* wa
    Tzz = 2.0 .* wa .* wb
    fr = -(im * alpha_eval + 1.0 / r0) .* Trr .- (im * n_em / r0) .* Trt .- (Zg.Dz * Trz) .+ Ttt ./ r0
    ft = -(im * alpha_eval + 2.0 / r0) .* Trt .- (im * n_em / r0) .* Ttt .- (Zg.Dz * Ttz)
    fz = -(im * alpha_eval + 1.0 / r0) .* Trz .- (im * n_em / r0) .* Ttz .- (Zg.Dz * Tzz)
    fr[1] = fr[nz] = ft[1] = ft[nz] = fz[1] = fz[nz] = 0.0
    return vcat(fr, ft, fz, zeros(ComplexF64, nz - 2))
end

"""
1D local stator Reynolds-stress RHS on `CavityLST.cavity_pencil` `op` (in CavityLST R*Ω*δ units via `cross_source`).
"""
function nl_stator_rhs_1d_lst(op; r0::Real=op.R, n_em::Integer=round(Int, op.beta * op.R),
                              alpha_em::Real, ell_s::Real=STATOR_ELL_S,
                              tilt_deg::Real=STATOR_TILT_DEG, amp::Real=1.0)
    na, aa, nb, ab = stator_eddy_triad_params(n_em, alpha_em)
    nz = op.n; Z = sqrt(op.Re_h); zv = Z .* op.z
    function eddy_lst(nm, am, td)
        ct = cosd(td); cr = sind(td)
        chi = zeros(Float64, nz); dchi = zeros(Float64, nz)
        for j in 2:nz-1
            s = (Z - zv[j]) / ell_s
            ex = exp(-0.5 * s^2)
            chi[j] = 0.5 * ell_s * s^2 * ex
            dchi[j] = s * (1.0 - 0.5 * s^2) * ex
        end
        u0 = ct .* dchi; v0 = -cr .* dchi
        w0 = (ct * (im * am + 1.0 / r0) - cr * (im * nm / r0)) .* chi
        sc = (amp / maximum(sqrt.(abs2.(u0) .+ abs2.(v0) .+ abs2.(w0)))) / r0
        return vcat(ComplexF64.(sc .* u0), ComplexF64.(sc .* v0), ComplexF64.(sc .* w0), zeros(ComplexF64, nz))
    end
    qa = eddy_lst(na, aa, +tilt_deg)
    qb = eddy_lst(nb, ab, -tilt_deg)
    return cross_source(op, qa, aa, na / r0, qb, ab, nb / r0)
end

function normalized_local_mode(op, Zg, r, guess, reference_height, label)
    m = refine_mode(op.L0, op.L1, op.L2, guess)
    m.converged && abs(m.alpha - guess) < 0.05 || error("lost $label branch at r=$r")
    q = zeros(ComplexF64, size(op.raw[1], 1))
    q[op.keep] .= m.vector
    nz = Zg.n
    v = view(q, nz+1:2nz)
    q ./= bary_interp(Zg.ζ ./ Zg.Z, v, reference_height)
    return m.alpha, q
end

type_i_state(op, Zg, r, guess) = normalized_local_mode(op, Zg, r, guess, 0.0478, "Type-I")

function type_i(Zg, r, guess)
    op = local_pencil(Zg, r, N_MODE, OMEGA_LAB)
    alpha, q = type_i_state(op, Zg, r, guess)
    return alpha, reshape(q[1:3*Zg.n], Zg.n, 3)
end

function fit_rotor_shape(shape, observed, weights)
    amplitude = sum(conj.(shape) .* observed .* weights) / sum(abs2.(shape) .* weights)
    mismatch = sqrt(sum(abs2.(observed .- amplitude .* shape) .* weights) /
                    sum(abs2.(observed) .* weights))
    return amplitude, mismatch
end

function logfit(r, amplitudes)
    phase = angle.(amplitudes)
    increments = diff(phase)
    unwrapped = vcat(phase[1], phase[1] .+ cumsum(increments .- 2π .* round.(increments ./ (2π))))
    design = hcat(ones(length(r)), r .- sum(r)/length(r))
    slope = (design \ complex.(log.(abs.(amplitudes)), unwrapped))[2]
    return -im * slope
end

function stator_force(r, z_over_gap; center=304.0, width=4.0, carrier=real(ALPHA_SEED))
    envelope = exp(-0.5*((r - center)/width)^2 - 0.5*((z_over_gap - 0.955)/0.02)^2)
    return (envelope * cis(carrier*(r - center)), 0, 0)
end

function solved(F, A, rhs, label)
    q = F \ rhs
    defect = rhs - A*q
    scale = norm(rhs)
    residual = norm(defect)/scale
    if residual >= 1e-8
        q += F \ defect
        residual = norm(rhs - A*q)/scale
    end
    residual < 1e-8 || error("$label residual = $residual")
    return q, residual
end

function collocated_state(q, Zg, R)
    ix = gindex(R, Zg)
    u = reshape(view(q, 1:3ix.Nv), Zg.n, R.Nr, 3)
    vel = reshape(permutedims(u, (1, 3, 2)), 3Zg.n, R.Nr)
    p = reshape(view(q, 3ix.Nv+1:ix.Ntot), Zg.n - 2, R.Nh)
    state = vcat(vel, p * transpose(R.Iph))
    radial_derivative = vcat(vel * transpose(R.D1), p * transpose(R.Gph))
    return (; state, radial_derivative)
end

function adjoint_projection(op, α, x)
    m = refine_mode(transpose(op.L0), transpose(op.L1), transpose(op.L2), α + 1e-5)
    m.converged && abs(m.alpha - α) < 1e-9 || error("Type-I left mode failed to converge")
    y = m.vector
    first = transpose(op.L1 + α*op.L2) * y
    second = transpose(op.L2) * y
    normalization = transpose(first + α*second) * x
    return (q, qr) -> (transpose(first)*q - im*(transpose(second)*qr)) / normalization
end

function window_average(r, a, lo, hi)
    first_index = searchsortedfirst(r, lo)
    last_index = searchsortedlast(r, hi)
    i = first_index:last_index-1
    return sum((r[i .+ 1] .- r[i]) .* (a[i .+ 1] .+ a[i]) ./ 2) / (hi - lo)
end

function roughness_rhs(Zg, R, height)
    rotor(r) = (-r*Zg.Fz[1]*height[searchsortedfirst(R.r, r)],
                -r*Zg.Gz[1]*height[searchsortedfirst(R.r, r)], 0)
    return hlns_rhs(Zg, R; rotor)
end

function velocity_gradient(velocity, Zg, R)
    return (radial=map(field -> field*transpose(R.D1), velocity),
            axial=map(field -> Zg.Dz*field, velocity))
end

function cylindrical_advection(a, b, db, n_b, R)
    inverse_radius = transpose(1 ./ R.r)
    azimuthal = im*n_b .* a.v .* inverse_radius
    advect(c) = a.u .* db.radial[c] .+ azimuthal .* b[c] .+ a.w .* db.axial[c]
    return (advect(1) .- a.v .* b.v .* inverse_radius,
            advect(2) .+ a.v .* b.u .* inverse_radius, advect(3))
end

function factored_operator(Zg, R, n, omega_rot, sigma; eddy_visc::Bool=false)
    A, _, _ = global_operator(Zg, R, n, omega_rot+n; sigma, eddy_visc)
    elapsed = @elapsed F = lu(A)
    @printf("  n=%d, ω_rot=%g: %d unknowns, LU %.2f s\n", n, omega_rot, size(A, 1), elapsed)
    flush(stdout)
    return A, F
end

function incident_phase_slope(dincident, R, envelope)
    shear = vcat(transpose(dincident.axial.u[1, :]), transpose(dincident.axial.v[1, :]))
    radial = shear*transpose(R.D1)
    weights = transpose(envelope.^2)
    power = abs2.(shear)
    derivative = real.(conj.(shear) .* (-im .* radial))
    reference = sum(weights .* power)
    slope = sum(weights .* derivative)/reference
    spread = sqrt(sum(weights .* abs2.(derivative .- slope .* power) ./
                      max.(power, eps(Float64)*maximum(power)))/reference)
    return slope, spread
end

function make_scattering_rhs(Zg, R, incident, dincident, rough, height;
                             incident_n=INCIDENT_N, roughness_n=ROUGHNESS_N)
    drough = velocity_gradient(rough, Zg, R)
    rough_on_incident = cylindrical_advection(rough, incident, dincident, incident_n, R)
    incident_on_rough = cylindrical_advection(incident, rough, drough, roughness_n, R)
    source = map((a, b) -> -(a .+ b), rough_on_incident, incident_on_rough)
    wall = map(field -> -height .* field[1, :], dincident.axial)
    body(r, ζ) = ntuple(c -> source[c][searchsortedfirst(Zg.ζ, ζ), searchsortedfirst(R.r, r)], 3)
    rotor(r) = ntuple(c -> wall[c][searchsortedfirst(R.r, r)], 3)
    return hlns_rhs(Zg, R; body, rotor), hlns_rhs(Zg, R; rotor)
end

function project_amplitude(fields, section)
    (; i, keep, project) = section
    return project(fields.state[keep, i], fields.radial_derivative[keep, i])
end

function weight_momentum_rhs(rhs, weight, Zg)
    weighted = copy(rhs)
    factors = repeat(repeat(weight; inner=Zg.n), 3)
    weighted[1:length(factors)] .*= factors
    return weighted
end

function ie_layer_edges(base)
    z = range(0, 0.5; length=5001)
    rotor = [bary_interp(base.z, base.G, t) for t in z]
    stator = [bary_interp(base.z, base.G, 1-t) for t in z]
    k = findfirst(i -> rotor[i] <= rotor[i-1] && rotor[i] <= rotor[i+1], 2:length(z)-1)
    k === nothing && error("rotor edge not found")
    return z[k+1], 1-z[argmax(stator)]
end

function ie_velocity_gradient(velocity, Zg, R)
    return (radial=map(field -> field*transpose(R.D1), velocity),
            axial=map(field -> Zg.Dz*field, velocity))
end

function ie_cylindrical_advection(a, b, db, n_b, R)
    inverse_radius = transpose(1 ./ R.r)
    azimuthal = im*n_b .* a.v .* inverse_radius
    advect(c) = a.u .* db.radial[c] .+ azimuthal .* b[c] .+ a.w .* db.axial[c]
    return (advect(1) .- a.v .* b.v .* inverse_radius,
            advect(2) .+ a.v .* b.u .* inverse_radius, advect(3))
end

function ie_factored_operator(Zg, R, n, omega_rot, sigma; eddy_visc::Bool=false)
    A, _, _ = global_operator(Zg, R, n, omega_rot+n; sigma, eddy_visc)
    GC.gc()
    elapsed = @elapsed F = lu(A)
    @printf("  factor n=%d omega_R=%.1f: %d unknowns, LU %.2f s\n",
            n, omega_rot, size(A, 1), elapsed)
    flush(stdout)
    return A, F
end

function ie_solve(F, A, rhs, label)
    q = F \ rhs
    rel = norm(rhs-A*q)/max(norm(rhs), eps())
    if rel >= 1e-8
        q += F \ (rhs-A*q)
        rel = norm(rhs-A*q)/max(norm(rhs), eps())
    end
    rel < 1e-8 || error("$label residual = $rel")
    return q, rel
end

function ie_project(fields, section)
    section.project(fields.state[section.keep, section.i],
                    fields.radial_derivative[section.keep, section.i])
end

function v2_source(r, ζ, Z, kind, depth)
    envelope = exp(-0.5*((r - V2_CENTER)/12.0)^2 -
                   0.5*((Z - ζ - depth)/V2_ZWIDTH)^2)
    c = envelope * cis(V2_CARRIER*(r - V2_CENTER))
    kind == :radial && return (c, 0, 0)
    kind == :azimuthal && return (0, c, 0)
    error("unknown source kind")
end

function v2_state(op, Zg, guess)
    m = refine_mode(op.L0, op.L1, op.L2, guess)
    m.converged && abs(m.alpha - guess) < 0.08 || error("Type-I mode lost")
    q = zeros(ComplexF64, 4Zg.n)
    q[op.keep] .= m.vector
    q ./= bary_interp(Zg.ζ ./ Zg.Z, view(q, Zg.n+1:2Zg.n), V2_ZNORM / Zg.Z)
    return m.alpha, q
end

function v2_source_rhs(Zg, R, kind, depth; n_em::Integer=-8, alpha_em::Real=V2_CARRIER, W_f::Real=12.0, r0::Real=V2_CENTER)
    td = if kind == :radial
        STATOR_TILT_DEG
    elseif kind == :azimuthal
        90.0 - STATOR_TILT_DEG
    else
        error("unknown source kind: $kind")
    end
    return first(nl_stator_rhs_2d(Zg, R; r0, W_f, n_em, alpha_em, tilt_deg=td))
end
