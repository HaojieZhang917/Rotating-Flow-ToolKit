
include(joinpath(@__DIR__, "check_hlns_input_equivalence.jl"))
using LinearAlgebra, Printf
const V2_R=304.0
const V2_PHYSICAL_Z=0.0478*sqrt(1000.0)
const V2_NFS=(-7,-6,-5,-4,-3,-2)
const V2_ALPHA_RANGE=0.02:0.005:0.18
function v2_state(op,Zg,r,guess)
    m=refine_mode(op.L0,op.L1,op.L2,guess)
    m.converged && abs(m.alpha-guess)<0.06 || error("mode loss")
    q=zeros(ComplexF64,4Zg.n); q[op.keep].=m.vector
    v=view(q,Zg.n+1:2Zg.n)
    η=V2_PHYSICAL_Z/Zg.Z
    q ./= bary_interp(Zg.ζ./Zg.Z,v,η)
    return m.alpha,q
end
function screen_v2()
    base=cavity_baseflow(1000.0;N=300); Zg=zgrid(base,52); R=V2_R
    target, _=v2_state(local_pencil(Zg,R,16,24.0),Zg,R,ALPHA_SEED)
    out=joinpath(@__DIR__,"results","hlns_input_equivalence_v2"); mkpath(out)
    open(joinpath(out,"harmonic_screening.csv"),"w") do io
        println(io,"nf,nh,sigma_over_2Omega_c,alpha_probe,incident_near_re,incident_near_im,incident_near_abs_im,incident_min_im,rough_kappa_target,rough_near_re,rough_near_im,rough_damped_count,rough_growth_count")
        for nf in V2_NFS
            nh=16-nf; beta=nf/R; omega=8/R
            opf=cavity_pencil(base,R,beta,omega;N=149,pressure=:PN2)
            spf=cavity_spectrum(opf;shift=0.10+0im,maxabs=3.0)
            window=[m for m in spf if 0.02<=real(m.alpha)<=0.18]
            near=window[argmin(abs.(imag.(getproperty.(window,:alpha))))]
            minim=minimum(imag.(getproperty.(window,:alpha)))
            K=bary_interp(base.z,base.G,0.5)
            sigma=(8.0+nf*(1-K)-0.10*R*bary_interp(base.z,base.F,0.5))
            ratio=sigma/(2K)
            oph=cavity_pencil(base,R,nh/R,0.0;N=149,pressure=:PN2)
            sph=cavity_spectrum(oph;shift=real(target)-0.10+0im,maxabs=3.0)
            positive=[m for m in sph if imag(m.alpha)>0]
            damped=[m for m in sph if imag(m.alpha)>0]
            nearh=isempty(positive) ? sph[argmin(abs.(getproperty.(sph,:alpha).-(real(target)-0.10)))] :
                positive[argmin(abs.(getproperty.(positive,:alpha).-(real(target)-0.10)))]
            println(io,join((nf,nh,ratio,0.10,real(near.alpha),imag(near.alpha),abs(imag(near.alpha)),minim,
                              real(target)-0.10,real(nearh.alpha),imag(nearh.alpha),
                              count(m->imag(m.alpha)>0,sph),count(m->imag(m.alpha)<0,sph)),','))
        end
    end
    println("target alpha=",target)
end
screen_v2()

