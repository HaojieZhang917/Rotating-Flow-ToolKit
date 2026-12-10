#=
compute_turbulent_baseflow_rz.jl
================================
(R, z) maps of the cavity base flow under local similarity, Re_h = 1000:
laminar Batchelor (R-independent), mixing length (ML, cavity_baseflow_turb default) and SA
(confined, continued in R). Each R is an independent similarity solution with nu_t frozen at
that R, so the R-dependence shown here is entirely the similarity breaking by nu_t ∝ r.
Output: results/turbulent_baseflow/rz_maps.csv (model,R,z,F,G,H,nut), rz_scalars.csv
=#
include(joinpath(@__DIR__, "CavityLST.jl")); using .CavityLST
using LinearAlgebra, Printf
BLAS.set_num_threads(min(8, Sys.CPU_THREADS))
const OUT = joinpath(@__DIR__, "results", "turbulent_baseflow"); mkpath(OUT)
const Re_h, N = 1000.0, 200
Rs = collect(100.0:20.0:600.0)
lam = cavity_baseflow(Re_h; N=N)
io = open(joinpath(OUT, "rz_maps.csv"), "w"); println(io, "model,R,z,F,G,H,nut")
sc = open(joinpath(OUT, "rz_scalars.csv"), "w"); println(sc, "model,R,K,Pi,utau,max_nut")
dump(name, R, b, nut) = for j in eachindex(b.z)
    println(io, "$name,$R,$(b.z[j]),$(b.F[j]),$(b.G[j]),$(b.H[j]),$(nut[j])")
end
chi = nothing; t0 = time()
for R in Rs
    global chi
    dump("laminar", R, lam, zeros(N + 1)); println(sc, "laminar,$R,$(bary_interp(lam.z, lam.G, 0.5)),$(lam.Pi),NaN,0")
    ml = cavity_baseflow_turb(Re_h, R; N=N)
    sa = cavity_baseflow_turb(Re_h, R; N=N, model=:sa, chi0=chi); chi = sa.chi
    for (name, r) in (("ML", ml), ("SA", sa))
        dump(name, R, r.base, r.nut); println(sc, "$name,$R,$(r.K),$(r.base.Pi),$(r.utau),$(maximum(r.nut))")
    end
    flush(io); flush(sc)
    @printf("R=%.0f  K: ML %.4f SA %.4f  max nu_t: ML %.2f SA %.2f  (%.0f s)\n", R, ml.K, sa.K, maximum(ml.nut), maximum(sa.nut), time() - t0)
end
close(io); close(sc); println("wrote ", OUT)
