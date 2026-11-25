
include(joinpath(@__DIR__,"CavityLST.jl"));using .CavityLST
include(joinpath(@__DIR__,"local_mode_tracking.jl"))
using LinearAlgebra,Printf
const R=330.0; const ALPHA=0.10; const NF=(-10,-8); const N=149
function forcing(op)
    f=zeros(ComplexF64,4op.n)
    center=1-1.423/sqrt(op.Re_h); width=0.632/sqrt(op.Re_h)
    f[1:op.n].=exp.(-0.5.*((op.z.-center)./width).^2)
    f
end
for Re in (1000.0,2000.0), nf in NF
    b=cavity_baseflow(Re;N=300); target=cavity_pencil(b,R,16/R,8/R;N,pressure=:PN2)
    m=refine_mode(target.L0,target.L1,target.L2,0.45-0.01im); αt=m.alpha
    y=refine_mode(transpose(target.L0),transpose(target.L1),transpose(target.L2),αt).vector
    x=m.vector ./ bary_interp(target.z,m.vector[target.n+1:2target.n],0.0478*sqrt(1000/Re)/sqrt(Re))
    Q=transpose(y)*(target.L1+2αt*target.L2)*x
    Ldir=residue_coefficient(target,αt,x,y,forcing(target)[target.keep])
    nh=16-nf; opf=cavity_pencil(b,R,nf/R,8/R;N,pressure=:PN2); oph=cavity_pencil(b,R,nh/R,0;N,pressure=:PN2)
    qf=zeros(ComplexF64,4opf.n);qf[opf.keep].=(opf.raw[1]+ALPHA*opf.raw[2]+ALPHA^2*opf.raw[3])[opf.keep,opf.keep]\forcing(opf)[opf.keep]
    κ=real(αt)-ALPHA; qh=roughness_response(oph,κ)
    src=scattering_rhs(target,αt,qh,κ,nh/R,qf,ALPHA,nf/R)
    Lhf=residue_coefficient(target,αt,x,y,src.total)
    println(join((Re,nf,real(αt),imag(αt),abs(Ldir),abs(Lhf),abs(Ldir)/abs(Lhf)*sqrt(Re),norm(src.volume),norm(src.wall)),','))
end

