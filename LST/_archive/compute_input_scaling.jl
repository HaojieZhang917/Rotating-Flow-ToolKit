
include(joinpath(@__DIR__, "check_hlns_input_equivalence.jl"))
BLAS.set_num_threads(2)
out=joinpath(@__DIR__,"results","hlns_input_equivalence","incident_scaling.csv")
open(out,"w") do io
    println(io,"group,source,scale_re,scale_im,match_residual")
    for group in ((name="baseline",nf=-10,nh=26,omega_rot=8.0),
                  (name="deep_evanscent",nf=-8,nh=24,omega_rot=8.0))
        base=cavity_baseflow(1000.0;N=300); Zg=zgrid(base,52); R=rops(180.0,1.0;outer=550.0)
        sigma=sponge_profile(R;inner_width=40.0,inner_strength=4.0,outer_width=30.0,outer_strength=4.0)
        A,F=ie_factored_operator(Zg,R,group.nf,group.omega_rot,sigma)
        qA,_=ie_solve(F,A,ie_incident_rhs(Zg,R,:radial;re_h=1000.0),"A")
        qB,_=ie_solve(F,A,ie_incident_rhs(Zg,R,:azimuthal;re_h=1000.0),"B")
        vA=velocity_field(qA,Zg,R); vB=velocity_field(qB,Zg,R); edge=ie_layer_edges(base)[1]
        a=ie_case_edge(vA,Zg,R,edge,304.0); b=ie_case_edge(vB,Zg,R,edge,304.0)
        cB,resB=ie_scale_vector(a[1:2],b[1:2]); cD=ie_scale_norm(a[1:2],b[1:2])
        println(io,join((group.name,"B",real(cB),imag(cB),resB),','))
        println(io,join((group.name,"D",real(cD),imag(cD),abs(norm(ComplexF64[cD*b[1],cD*b[2]])-norm(ComplexF64[a[1],a[2]]))/norm(ComplexF64[a[1],a[2]])),','))
        baseC=cavity_baseflow(2000.0;N=300); Zc=zgrid(baseC,52); Rc=rops(180.0,1.0;outer=550.0)
        sigc=sponge_profile(Rc;inner_width=40.0,inner_strength=4.0,outer_width=30.0,outer_strength=4.0)
        Ac,Fc=ie_factored_operator(Zc,Rc,group.nf,group.omega_rot,sigc)
        qC,_=ie_solve(Fc,Ac,ie_incident_rhs(Zc,Rc,:radial;re_h=2000.0),"C")
        vC=velocity_field(qC,Zc,Rc); ec=ie_case_edge(vC,Zc,Rc,ie_layer_edges(baseC)[1],304.0)
        cC,resC=ie_scale_vector(a[1:2],ec[1:2])
        println(io,join((group.name,"C",real(cC),imag(cC),resC),','))
    end
end
println(out)

