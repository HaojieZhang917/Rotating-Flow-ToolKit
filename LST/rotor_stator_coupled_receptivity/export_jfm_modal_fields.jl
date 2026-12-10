# Export baseflow R=330 comparison profiles and spectrally interpolated high-resolution
# full-cavity HLNS + adjoint Type-I modal reconstruction fields
# (Re_h = 1000, Nz = 80 and Re_h = 2000, Nz = 112, dr = 0.5) for JFM figures in
# notes/technical_mastery_guide.md (Fig. 1, Fig. 3, Fig. 6, Fig. 6b, Fig. 7a).

include(joinpath(@__DIR__, "compute_hlns_direct_vs_scattering.jl"))
using Mmap

const MODAL_AUDIT_OUT = joinpath(DS_OUT, "modal_audit")

"""
Exact partial-pivoted panel banded LU solver backed by `/tmp` Mmap for the upper factor U.
Solves `A * X = B_mat` on large 2D strip grids (e.g. Nz=112, Nr=741, 333k unknowns) in < 600 MB RAM.
"""
function banded_mmap_solve(A::SparseMatrixCSC{ComplexF64,Int}, B_mat::AbstractMatrix{ComplexF64},
                           R, Zg, label::AbstractString)
    t0 = time()
    ix = gindex(R, Zg)
    Ntot = ix.Ntot
    nrhs = size(B_mat, 2)

    perm = Vector{Int}(undef, Ntot)
    pos = 0
    @inbounds for i in 1:R.Nr
        for c in 1:3, j in 1:Zg.n
            pos += 1; perm[pos] = ix.vel(c, i, j)
        end
        if i <= R.Nh
            for j in 2:Zg.n-1
                pos += 1; perm[pos] = ix.pre(i, j)
            end
        end
    end
    @assert pos == Ntot

    Ab = A[perm, perm]
    Bb = Matrix{ComplexF64}(B_mat[perm, :])

    kl = 0; ku = 0
    @inbounds for j in 1:Ntot
        for ptr in nzrange(Ab, j)
            d = Ab.rowval[ptr] - j
            d > kl && (kl = d)
            -d > ku && (ku = -d)
        end
    end

    P = 64
    H_buf = kl + P
    W_buf = kl + ku + P
    u_width = kl + ku + 1

    W = zeros(ComplexF64, H_buf, W_buf)
    W_next = zeros(ComplexF64, H_buf, W_buf)

    u_path = tempname("/tmp")
    u_io = open(u_path, "w+")
    U_mmap = Mmap.mmap(u_io, Matrix{ComplexF64}, (u_width, Ntot))

    function load_ab_region!(buf, k0, r_end, c_end, i_min_load, j_min_load)
        @inbounds for j in k0:c_end
            c_loc = j - k0 + 1
            full_col = j >= j_min_load
            for ptr in nzrange(Ab, j)
                i = Ab.rowval[ptr]
                if i >= k0 && i <= r_end && (full_col || i >= i_min_load)
                    buf[i - k0 + 1, c_loc] = Ab.nzval[ptr]
                end
            end
        end
    end

    k0 = 1
    r_end = min(Ntot, H_buf)
    c_end = min(Ntot, W_buf)
    load_ab_region!(W, 1, r_end, c_end, 1, 1)

    while k0 <= Ntot
        plen = min(P, Ntot - k0 + 1)
        cur_h = r_end - k0 + 1
        cur_w = c_end - k0 + 1

        @inbounds for s in 1:plen
            k = k0 + s - 1
            rem_r = min(kl, Ntot - k)
            rem_c = min(kl + ku, Ntot - k)

            p_loc = s
            max_v = abs(W[s, s])
            for r in (s + 1):(s + rem_r)
                av = abs(W[r, s])
                if av > max_v
                    max_v = av; p_loc = r
                end
            end
            max_v > 0 || error("Zero pivot in banded_mmap_solve ($label) at k=$k")

            if p_loc != s
                for col in 1:cur_w
                    W[s, col], W[p_loc, col] = W[p_loc, col], W[s, col]
                end
                kp = k0 + p_loc - 1
                for rc in 1:nrhs
                    Bb[k, rc], Bb[kp, rc] = Bb[kp, rc], Bb[k, rc]
                end
            end

            if s > 1 && cur_w > plen
                for col in (plen + 1):cur_w
                    acc = zero(ComplexF64)
                    @simd for t in 1:(s - 1)
                        acc += W[s, t] * W[t, col]
                    end
                    W[s, col] -= acc
                end
            end

            for t in 0:rem_c
                U_mmap[t + 1, k] = W[s, s + t]
            end
            for t in (rem_c + 2):u_width
                U_mmap[t, k] = zero(ComplexF64)
            end

            if rem_r > 0
                inv_piv = inv(W[s, s])
                @simd for r in (s + 1):(s + rem_r)
                    W[r, s] *= inv_piv
                end
                for rc in 1:nrhs
                    bk = Bb[k, rc]
                    @simd for r in (s + 1):(s + rem_r)
                        Bb[k0 + r - 1, rc] -= W[r, s] * bk
                    end
                end
                for col in (s + 1):plen
                    usc = W[s, col]
                    @simd for r in (s + 1):(s + rem_r)
                        W[r, col] -= W[r, s] * usc
                    end
                end
            end
        end

        if cur_h > plen && cur_w > plen
            mul!(view(W, (plen + 1):cur_h, (plen + 1):cur_w),
                 view(W, (plen + 1):cur_h, 1:plen),
                 view(W, 1:plen, (plen + 1):cur_w),
                 -1.0 + 0.0im, 1.0 + 0.0im)
        end

        k0_next = k0 + plen
        k0_next > Ntot && break
        if (k0 - 1) % (256 * P) == 0 && k0 > 1
            Mmap.sync!(U_mmap)
            ccall(:posix_fadvise, Cint, (Cint, Clong, Clong, Cint), fd(u_io), 0, Clong(k0 - 1) * Clong(u_width) * 16, 4)
        end

        rem_h = cur_h - plen
        rem_w = cur_w - plen
        fill!(W_next, zero(ComplexF64))
        if rem_h > 0 && rem_w > 0
            @views W_next[1:rem_h, 1:rem_w] .= W[(plen + 1):cur_h, (plen + 1):cur_w]
        end
        W, W_next = W_next, W

        r_end_new = min(Ntot, k0_next + H_buf - 1)
        c_end_new = min(Ntot, k0_next + W_buf - 1)
        load_ab_region!(W, k0_next, r_end_new, c_end_new, r_end + 1, c_end + 1)
        k0 = k0_next; r_end = r_end_new; c_end = c_end_new
    end

    @inbounds for k in Ntot:-1:1
        rem_c = min(kl + ku, Ntot - k)
        inv_d = inv(U_mmap[1, k])
        for rc in 1:nrhs
            acc = Bb[k, rc]
            @simd for t in 1:rem_c
                acc -= U_mmap[t + 1, k] * Bb[k + t, rc]
            end
            Bb[k, rc] = acc * inv_d
        end
    end

    finalize(U_mmap)
    ccall(:posix_fadvise, Cint, (Cint, Clong, Clong, Cint), fd(u_io), 0, 0, 4)
    close(u_io)
    rm(u_path; force=true)
    ccall(:malloc_trim, Cint, (Csize_t,), 0)

    X = Matrix{ComplexF64}(undef, Ntot, nrhs)
    X[perm, :] .= Bb

    rels = [norm(B_mat[:, rc] - A * X[:, rc]) / max(norm(B_mat[:, rc]), eps()) for rc in 1:nrhs]
    @printf("  banded_mmap_solve (%s): N=%d, kl=%d, ku=%d, %.2f s, rel_res=%s\n",
            label, Ntot, kl, ku, time() - t0, join([@sprintf("%.2e", r) for r in rels], "/"))
    flush(stdout)
    maximum(rels) < 1e-8 || error("Residual too large in $label: $rels")
    return X, rels
end

"""
Construct exact Chebyshev-Gauss-Lobatto barycentric interpolation matrix `B` (`length(zq) × (N+1)`)
mapping nodal values on `z_cgl in [0, 1]` to arbitrary target points `zq in [0, 1]`.
"""
function cheb_interp_matrix(z_cgl::AbstractVector{Float64}, zq::AbstractVector{Float64})
    N = length(z_cgl) - 1
    M = length(zq)
    B = zeros(Float64, M, N + 1)
    w = [(-1.0)^j * ((j == 0 || j == N) ? 0.5 : 1.0) for j in 0:N]
    for m in 1:M
        x = zq[m]
        exact_j = 0
        for j in 1:(N + 1)
            if abs(x - z_cgl[j]) < 1e-14
                exact_j = j
                break
            end
        end
        if exact_j > 0
            B[m, exact_j] = 1.0
        else
            den = 0.0
            for j in 1:(N + 1)
                val = w[j] / (x - z_cgl[j])
                B[m, j] = val
                den += val
            end
            B[m, :] ./= den
        end
    end
    return B
end

function export_baseflow_r330()
    out_tb = joinpath(@__DIR__, "results", "turbulent_baseflow")
    mkpath(out_tb)

    lam1000 = cavity_baseflow(1000.0; N=300)
    lam2000 = cavity_baseflow(2000.0; N=300)
    lam3000 = cavity_baseflow(3000.0; N=300)
    ml1000  = cavity_baseflow_turb(1000.0, 330.0; N=300, model=:mixing_length)
    sa1000  = cavity_baseflow_turb(1000.0, 330.0; N=300, model=:sa)

    Z1000 = sqrt(1000.0)
    open(joinpath(out_tb, "profiles_R330.csv"), "w") do io
        println(io, "model,z,zeta_over_delta,F,G,GR,H,nut")
        for (label, b, nut) in (
            ("laminar", lam1000, zeros(length(lam1000.z))),
            ("mixing_length", ml1000.base, ml1000.nut),
            ("SA", sa1000.base, sa1000.nut),
        )
            for j in eachindex(b.z)
                z = b.z[j]
                println(io, join((label, z, z * Z1000, b.F[j], b.G[j], b.G[j] - 1.0, b.H[j], nut[j]), ','))
            end
        end
    end

    open(joinpath(out_tb, "table1_summary.csv"), "w") do io
        println(io, "case,Re_h,Z,K,zeta_r,stator_dist,Hc,max_nut")
        for (label, b, nut) in (
            ("laminar_Re1000", lam1000, zeros(length(lam1000.z))),
            ("laminar_Re2000", lam2000, zeros(length(lam2000.z))),
            ("laminar_Re3000", lam3000, zeros(length(lam3000.z))),
            ("mixing_length_Re1000_R330", ml1000.base, ml1000.nut),
            ("SA_Re1000_R330", sa1000.base, sa1000.nut),
        )
            Z = sqrt(b.Re_h)
            K = bary_interp(b.z, b.G, 0.5)
            zr, zs = ie_layer_edges(b)
            zeta_r = zr * Z
            stator_dist = (1.0 - zs) * Z
            Hc = (zs - zr) * Z
            mnut = maximum(nut)
            @printf("Table 1 %-26s: Z=%.2f K=%.4f zr=%.2f Z-zs=%.2f Hc=%.2f max_nut=%.2f\n",
                    label, Z, K, zeta_r, stator_dist, Hc, mnut)
            println(io, join((label, b.Re_h, Z, K, zeta_r, stator_dist, Hc, mnut), ','))
        end
    end
end

function track_full_cavity_sections(Zg, R; r_lo=220.0, r_hi=520.0, step_r=0.5)
    radii_up = collect(330.0:step_r:r_hi)
    radii_dn = collect((330.0 - step_r):-step_r:r_lo)

    rotor = findall(z -> 0 < z <= DS_ROTOR_FIT_ZMAX, Zg.ζ)
    weights = (Zg.ζ[rotor .+ 1] .- Zg.ζ[rotor .- 1]) ./ 2

    function build_sec(r, guess)
        i = round(Int, (r - first(R.r)) / R.dr) + 1
        @assert isapprox(R.r[i], r; atol=1e-9)
        op = local_pencil(Zg, r, DS_NT, OMEGA_LAB)
        α, mode = v2_state(op, Zg, guess)
        project = adjoint_projection(op, α, mode[op.keep])
        vel_mode = reshape(mode[1:3Zg.n], Zg.n, 3)
        shape = vel_mode[rotor, :]
        return (; r, i, α, keep=op.keep, project, vel_mode, shape, rotor, weights)
    end

    secs_up = NamedTuple[]
    guess = ALPHA_SEED
    for r in radii_up
        s = build_sec(r, guess)
        push!(secs_up, s)
        guess = s.α
    end

    secs_dn = NamedTuple[]
    guess = secs_up[1].α
    for r in radii_dn
        s = build_sec(r, guess)
        push!(secs_dn, s)
        guess = s.α
    end

    sections = vcat(reverse(secs_dn), secs_up)

    r_neutral = NaN
    for k in 1:length(sections)-1
        im1 = imag(sections[k].α)
        im2 = imag(sections[k+1].α)
        if im1 >= 0 && im2 <= 0
            t = im1 / (im1 - im2)
            r_neutral = sections[k].r + t * (sections[k+1].r - sections[k].r)
            break
        end
    end
    return sections, r_neutral
end

function continuous_adjoint_profile(Zg, r0=DS_CENTER)
    op = local_pencil(Zg, r0, DS_NT, OMEGA_LAB)
    α, mode = v2_state(op, Zg, ALPHA_SEED)
    m_left = refine_mode(transpose(op.L0), transpose(op.L1), transpose(op.L2), α + 1e-5)
    @assert m_left.converged && abs(m_left.alpha - α) < 1e-9
    nz = Zg.n
    y_full = zeros(ComplexF64, 4nz - 2)
    y_full[op.keep] .= m_left.vector

    u_adj = zeros(ComplexF64, nz)
    v_adj = zeros(ComplexF64, nz)
    w_adj = zeros(ComplexF64, nz)
    for j in 2:nz-1
        wj = 0.5 * (Zg.ζ[j+1] - Zg.ζ[j-1])
        u_adj[j] = conj(y_full[j]) / wj
        v_adj[j] = conj(y_full[nz + j]) / wj
        w_adj[j] = conj(y_full[2nz + j]) / wj
    end
    η = Zg.ζ ./ Zg.Z
    zf = collect(range(0.1, 6.0; length=1201))
    mf = [sqrt(abs2(bary_interp(η, u_adj, z / Zg.Z)) +
               abs2(bary_interp(η, v_adj, z / Zg.Z)) +
               abs2(bary_interp(η, w_adj, z / Zg.Z))) for z in zf]
    zeta_dag_fine = zf[argmax(mf)]
    scale = maximum(mf)
    u_adj ./= scale; v_adj ./= scale; w_adj ./= scale
    fwd_vel = reshape(mode[1:3nz], nz, 3)
    return (; α, zeta_dag=zeta_dag_fine, u_adj, v_adj, w_adj, fwd_vel)
end

function factored_clean(Zg, R, n, omega_rot, sigma)
    A, _, _ = global_operator(Zg, R, n, omega_rot + n; sigma)
    GC.gc(true)
    elapsed = @elapsed F = lu(A)
    @printf("  factor n=%d omega_R=%.1f: %d unknowns, LU %.2f s\n",
            n, omega_rot, size(A, 1), elapsed)
    flush(stdout)
    return A, F
end

function run_modal_audit_case(re::Int, N::Int, dr::Float64=0.5; nf::Int=-8, file_tag_N::Int=N)
    nh = DS_NT - nf
    mkpath(MODAL_AUDIT_OUT)
    println("=== Modal Audit Export: Re_h=$re, Nz=$N, dr=$dr, nf=$nf, nh=$nh ===")
    base = cavity_baseflow(Float64(re); N=300)
    Zg = zgrid(base, N)
    R = rops(180.0, dr; outer=550.0)
    sig = sponge_profile(R; inner_width=40.0, inner_strength=4.0,
                         outer_width=30.0, outer_strength=4.0)

    sections, r_neutral = track_full_cavity_sections(Zg, R; r_lo=220.0, r_hi=520.0, step_r=dr)
    adj_prof = continuous_adjoint_profile(Zg, DS_CENTER)
    zr, zs = ie_layer_edges(base)
    @printf("  Re=%d: r_I=%.3f, zeta_dag=%.3f, zr=%.3f, zs=%.3f\n",
            re, r_neutral, adj_prof.zeta_dag, zr * Zg.Z, zs * Zg.Z)
    flush(stdout)

    # 1) Solve Step 1 incident long wave (nf = -8, omega = 8)
    rhs_i, src_nl = nl_stator_rhs_2d(Zg, R; r0=DS_CENTER, W_f=12.0, n_em=nf, alpha_em=DS_CARRIER, tilt_deg=STATOR_TILT_DEG)
    stator_src_mag = sqrt.(abs2.(src_nl[1]) .+ abs2.(src_nl[2]) .+ abs2.(src_nl[3]))
    src_nl = nothing
    qi, eri = if N >= 96
        A_in, _, _ = global_operator(Zg, R, nf, DS_OM + nf; sigma=sig)
        GC.gc(true)
        X_i, rel_i = banded_mmap_solve(A_in, reshape(rhs_i, :, 1), R, Zg, "incident Re=$re")
        A_in = nothing; GC.gc(true); ccall(:malloc_trim, Cint, (Csize_t,), 0)
        vec(X_i), rel_i[1]
    else
        op_in, iF = factored_clean(Zg, R, nf, DS_OM, sig)
        q_tmp, r_tmp = ie_solve(iF, op_in, rhs_i, "modal_audit incident Re=$re")
        op_in = nothing; iF = nothing; GC.gc(true)
        q_tmp, r_tmp
    end
    rhs_i = nothing
    v_inc = velocity_field(qi, Zg, R)
    incident = (u=copy(v_inc.u), v=copy(v_inc.v), w=copy(v_inc.w))
    qi = nothing

    # 2) Solve Step 2 steady roughness wake (nh = 24, omega = 0) and build Step 3 RHS
    at304 = adj_prof.α
    qhκ = real(at304) - DS_CARRIER
    height = ds_rough_height(R, qhκ)
    rhs_h = ds_rough_rhs(Zg, R, height)
    qh, erh = if N >= 96
        A_h, _, _ = global_operator(Zg, R, nh, nh; sigma=sig)
        GC.gc(true)
        X_h, rel_h = banded_mmap_solve(A_h, reshape(rhs_h, :, 1), R, Zg, "rough Re=$re")
        A_h = nothing; GC.gc(true); ccall(:malloc_trim, Cint, (Csize_t,), 0)
        vec(X_h), rel_h[1]
    else
        op_h, hF = factored_clean(Zg, R, nh, 0.0, sig)
        q_tmp, r_tmp = ie_solve(hF, op_h, rhs_h, "modal_audit rough Re=$re")
        op_h = nothing; hF = nothing; GC.gc(true)
        q_tmp, r_tmp
    end
    rhs_h = nothing
    v_rgh = velocity_field(qh, Zg, R)
    rough = (u=copy(v_rgh.u), v=copy(v_rgh.v), w=copy(v_rgh.w))
    qh = nothing
    total_rhs, _, vol_rhs = ds_scatter_rhs(Zg, R, incident, rough, height, nf, nh)
    v_vs = velocity_field(vol_rhs, Zg, R)
    vol_src = (u=copy(v_vs.u), v=copy(v_vs.v), w=copy(v_vs.w))
    vol_rhs = nothing; GC.gc(true)

    # 3) Solve target operator (n=16, omega=8) ONCE for both direct and scattered RHS
    rhs_d = ds_direct_rhs(Zg, R, real(at304))
    qdir, erd, qtot, ert = if N >= 96
        A_t, _, _ = global_operator(Zg, R, DS_NT, DS_OM + DS_NT; sigma=sig)
        GC.gc(true)
        X_t, rel_t = banded_mmap_solve(A_t, hcat(rhs_d, total_rhs), R, Zg, "target direct+scat Re=$re")
        A_t = nothing; rhs_d = nothing; total_rhs = nothing; GC.gc(true); ccall(:malloc_trim, Cint, (Csize_t,), 0)
        X_t[:, 1], rel_t[1], X_t[:, 2], rel_t[2]
    else
        op_t, tF = factored_clean(Zg, R, DS_NT, DS_OM, sig)
        qd_tmp, rd_tmp = ie_solve(tF, op_t, rhs_d, "modal_audit direct Re=$re")
        qt_tmp, rt_tmp = ie_solve(tF, op_t, total_rhs, "modal_audit scatter Re=$re")
        op_t = nothing; tF = nothing; rhs_d = nothing; total_rhs = nothing; GC.gc(true)
        qd_tmp, rd_tmp, qt_tmp, rt_tmp
    end
    v_dir = velocity_field(qdir, Zg, R)
    v_tot = velocity_field(qtot, Zg, R)
    f_dir = collocated_state(qdir, Zg, R)
    f_tot = collocated_state(qtot, Zg, R)

    # Project station-by-station across [220, 520] at dr = 0.5
    nz = Zg.n
    c_adj_scat = [ie_project(f_tot, s) for s in sections]
    c_adj_dir  = [ie_project(f_dir, s) for s in sections]
    fits_scat  = [fit_rotor_shape(s.shape, reshape(view(f_tot.state, 1:3nz, s.i), nz, 3)[s.rotor, :], s.weights)
                  for s in sections]
    fits_dir   = [fit_rotor_shape(s.shape, reshape(view(f_dir.state, 1:3nz, s.i), nz, 3)[s.rotor, :], s.weights)
                  for s in sections]

    adj_rel_err = map(eachindex(sections)) do k
        s = sections[k]
        obs = reshape(view(f_tot.state, 1:3nz, s.i), nz, 3)[s.rotor, :]
        rec = c_adj_scat[k] .* s.shape
        sqrt(sum(abs2.(obs .- rec) .* s.weights) / sum(abs2.(obs) .* s.weights))
    end

    radii_s = getproperty.(sections, :r)
    α_s = getproperty.(sections, :α)
    i348 = findfirst(r -> isapprox(r, 348.0; atol=1e-9), radii_s)
    @assert i348 !== nothing
    int_alpha = zeros(ComplexF64, length(sections))
    for k in (i348 + 1):length(sections)
        int_alpha[k] = int_alpha[k-1] + 0.5 * (radii_s[k] - radii_s[k-1]) * (α_s[k] + α_s[k-1])
    end
    for k in (i348 - 1):-1:1
        int_alpha[k] = int_alpha[k+1] - 0.5 * (radii_s[k+1] - radii_s[k]) * (α_s[k+1] + α_s[k])
    end
    fold_s = exp.(-im .* int_alpha)

    tag = joinpath(MODAL_AUDIT_OUT, "re$(re)_n$(file_tag_N)_nf$(nf)")

    open(tag * "_meta.csv", "w") do io
        println(io, "re,N,dr,Z,zr_delta,zs_delta,r_neutral,zeta_dag,alpha_304_re,alpha_304_im,kappa,erd,eri,erh,ert")
        println(io, join((re, N, dr, Zg.Z, zr * Zg.Z, zs * Zg.Z, r_neutral, adj_prof.zeta_dag,
                          real(at304), imag(at304), qhκ, erd, eri, erh, ert), ','))
    end

    η = collect(Zg.ζ ./ Zg.Z)
    znorm_frac = V2_ZNORM / Zg.Z
    open(tag * "_radial_modes.csv", "w") do io
        println(io, "r,alpha_re,alpha_im,c_adj_scat_abs,c_fit_scat_abs,v_tot_znorm_abs,scat_fold_adj_abs,scat_fold_fit_abs,scat_mismatch,scat_adj_rel_err,c_adj_dir_abs,dir_fold_adj_abs,dir_fold_fit_abs,dir_mismatch,h_real,h_env")
        for (k, s) in enumerate(sections)
            v_znorm = abs(bary_interp(η, view(v_tot.v, :, s.i), znorm_frac))
            hv = height[s.i]
            @printf(io, "%.2f,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    s.r, real(s.α), imag(s.α),
                    abs(c_adj_scat[k]), abs(first(fits_scat[k])), v_znorm,
                    abs(c_adj_scat[k] * fold_s[k]), abs(first(fits_scat[k]) * fold_s[k]),
                    last(fits_scat[k]), adj_rel_err[k],
                    abs(c_adj_dir[k]),
                    abs(c_adj_dir[k] * fold_s[k]), abs(first(fits_dir[k]) * fold_s[k]),
                    last(fits_dir[k]), real(hv), abs(hv))
        end
    end

    # EXACT COMPLEX CHEBYSHEV INTERPOLATION onto fine uniform axial grids BEFORE taking abs!
    # 1) Full-cavity uniform grid: Nz_uni = 321 points across [0, Z], all 601 radial points (dr=0.5)
    Nz_uni = 321
    zq_full = collect(range(0.0, 1.0; length=Nz_uni))
    zeta_full = zq_full .* Zg.Z
    B_full = cheb_interp_matrix(η, zq_full)

    sec_idx = [s.i for s in sections]
    V_dir_u = B_full * v_dir.v[:, sec_idx]
    V_inc_u = B_full * incident.v[:, sec_idx]
    V_tot_u = B_full * v_tot.v[:, sec_idx]
    S_nl_u  = B_full * stator_src_mag[:, sec_idx]

    v_t1_nodal = Matrix{ComplexF64}(undef, nz, length(sections))
    for (k, s) in enumerate(sections)
        v_t1_nodal[:, k] .= c_adj_scat[k] .* view(s.vel_mode, :, 2)
    end
    V_t1_u = B_full * v_t1_nodal

    open(tag * "_2d_fields.csv", "w") do io
        println(io, "r,zeta_over_delta,v_dir_abs,v_inc_abs,v_tot_abs,v_type1_abs,stator_src_mag,v_dir_re,v_inc_re,v_tot_re,v_type1_re")
        @inbounds for k in eachindex(sections)
            rk = sections[k].r
            for m in 1:Nz_uni
                @printf(io, "%.2f,%.5f,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n",
                        rk, zeta_full[m],
                        abs(V_dir_u[m, k]), abs(V_inc_u[m, k]),
                        abs(V_tot_u[m, k]), abs(V_t1_u[m, k]), max(S_nl_u[m, k], 0.0),
                        real(V_dir_u[m, k]), real(V_inc_u[m, k]),
                        real(V_tot_u[m, k]), real(V_t1_u[m, k]))
            end
        end
    end

    # 2) Near-wall roughness & scattering core zoom: r in [268, 352] (dr=0.5), uniform ζ in [0, 6.2] (249 points)
    r_zoom = findall(r -> 268.0 <= r <= 352.0, R.r)
    Nz_zoom = 249
    zeta_zoom = collect(range(0.0, 6.2; length=Nz_zoom))
    B_zoom = cheb_interp_matrix(η, zeta_zoom ./ Zg.Z)

    Cu_z = B_zoom * vol_src.u[:, r_zoom]
    Cv_z = B_zoom * vol_src.v[:, r_zoom]
    Cw_z = B_zoom * vol_src.w[:, r_zoom]
    Wu_z = B_zoom * rough.u[:, r_zoom]
    Wv_z = B_zoom * rough.v[:, r_zoom]
    Ww_z = B_zoom * rough.w[:, r_zoom]
    Vi_z = B_zoom * incident.v[:, r_zoom]

    open(tag * "_zoom_source.csv", "w") do io
        println(io, "r,zeta_over_delta,cross_source_mag,rough_wake_mag,v_inc_abs")
        @inbounds for (col_k, i) in enumerate(r_zoom)
            ri = R.r[i]
            for m in 1:Nz_zoom
                cmag = sqrt(abs2(Cu_z[m, col_k]) + abs2(Cv_z[m, col_k]) + abs2(Cw_z[m, col_k]))
                wmag = sqrt(abs2(Wu_z[m, col_k]) + abs2(Wv_z[m, col_k]) + abs2(Ww_z[m, col_k]))
                @printf(io, "%.2f,%.5f,%.6e,%.6e,%.6e\n", ri, zeta_zoom[m], cmag, wmag, abs(Vi_z[m, col_k]))
            end
        end
    end

    # 3) Smooth 401-point axial profiles at r = 304 (overlap + continuous adjoint) & r = 316, 360, 408
    j304 = searchsortedfirst(R.r, DS_CENTER)
    Nz_prof = 401
    zeta_ov = collect(range(0.0, 6.2; length=Nz_prof))
    B_ov = cheb_interp_matrix(η, zeta_ov ./ Zg.Z)

    wu_304 = B_ov * rough.u[:, j304]; wv_304 = B_ov * rough.v[:, j304]; ww_304 = B_ov * rough.w[:, j304]
    cu_304 = B_ov * vol_src.u[:, j304]; cv_304 = B_ov * vol_src.v[:, j304]; cw_304 = B_ov * vol_src.w[:, j304]
    iu_304 = B_ov * incident.u[:, j304]; iv_304 = B_ov * incident.v[:, j304]
    au_304 = B_ov * adj_prof.u_adj; av_304 = B_ov * adj_prof.v_adj; aw_304 = B_ov * adj_prof.w_adj
    fv_304 = B_ov * adj_prof.fwd_vel[:, 2]

    open(tag * "_r304_overlap.csv", "w") do io
        println(io, "zeta_over_delta,rough_wake_mag,v_inc_abs,u_inc_h_abs,cross_source_mag,adj_vel_norm,fwd_v_abs")
        for m in 1:Nz_prof
            wmag = sqrt(abs2(wu_304[m]) + abs2(wv_304[m]) + abs2(ww_304[m]))
            cmag = sqrt(abs2(cu_304[m]) + abs2(cv_304[m]) + abs2(cw_304[m]))
            uh_inc = hypot(abs(iu_304[m]), abs(iv_304[m]))
            amag = sqrt(abs2(au_304[m]) + abs2(av_304[m]) + abs2(aw_304[m]))
            @printf(io, "%.5f,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n",
                    zeta_ov[m], wmag, abs(iv_304[m]), uh_inc, cmag, amag, abs(fv_304[m]))
        end
    end

    zq_st = collect(range(0.0, 1.0; length=401))
    zeta_st = zq_st .* Zg.Z
    B_st = cheb_interp_matrix(η, zq_st)
    open(tag * "_station_profiles.csv", "w") do io
        println(io, "r,zeta_over_delta,v_tot_abs,v_type1_abs,u_tot_abs,u_type1_abs,w_tot_abs,w_type1_abs,mismatch,adj_rel_err")
        for r_st in (316.0, 360.0, 408.0)
            k = findfirst(r -> isapprox(r, r_st; atol=1e-9), radii_s)
            @assert k !== nothing
            s = sections[k]
            ca = c_adj_scat[k]
            mm = last(fits_scat[k])
            ae = adj_rel_err[k]
            @printf("  Station r=%.0f: |c_adj|=%.4e, fit_mismatch=%.4f, complex_adj_err=%.4f\n",
                    r_st, abs(ca), mm, ae)

            ut = B_st * v_tot.u[:, s.i]; vt = B_st * v_tot.v[:, s.i]; wt = B_st * v_tot.w[:, s.i]
            um = B_st * (ca .* s.vel_mode[:, 1])
            vm = B_st * (ca .* s.vel_mode[:, 2])
            wm = B_st * (ca .* s.vel_mode[:, 3])
            for m in eachindex(zeta_st)
                @printf(io, "%.1f,%.5f,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n",
                        r_st, zeta_st[m],
                        abs(vt[m]), abs(vm[m]), abs(ut[m]), abs(um[m]), abs(wt[m]), abs(wm[m]),
                        mm, ae)
            end
        end
    end
    flush(stdout)
end

function main_export()
    BLAS.set_num_threads(2)
    if "--re2000-only" in ARGS
        run_modal_audit_case(2000, 112, 0.5; nf=-8, file_tag_N=112)
    elseif "--re2000-n96" in ARGS
        run_modal_audit_case(2000, 96, 0.5; nf=-8, file_tag_N=96)
    elseif "--re1000-only" in ARGS
        run_modal_audit_case(1000, 80, 0.5; nf=-8, file_tag_N=64)
    else
        export_baseflow_r330()
        # Use Nz=80 for Re_h=1000 smooth high-order spectral reconstruction (saved under re1000_n64_nf-8_* for compatibility)
        run_modal_audit_case(1000, 80, 0.5; nf=-8, file_tag_N=64)
        run_modal_audit_case(2000, 112, 0.5; nf=-8, file_tag_N=112)
    end
    println("All JFM high-resolution spectrally interpolated modal fields exported successfully.")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_export()
end
