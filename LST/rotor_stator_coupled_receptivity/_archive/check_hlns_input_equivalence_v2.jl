
# Strict input-equivalence v2: physical normalization, 2x2 edge matching, platform windows.
include(joinpath(@__DIR__, "check_hlns_input_equivalence.jl"))
using LinearAlgebra, Printf, Statistics

const V2_OUT=joinpath(@__DIR__,"results","hlns_input_equivalence_v2")
const V2_REFS=(1000.0,2000.0)
const V2_NF=-4
const V2_NH=20
const V2_OMEGA=8.0
const V2_CENTER=304.0
const V2_ZNORM=0.0478*sqrt(1000.0)
const V2_D1=0.045*sqrt(1000.0)
const V2_D2=3.5
const V2_ZWIDTH=0.02*sqrt(1000.0)
const V2_RBAND=(284.0,324.0)
const V2_RADII=348.0:1.0:440.0
const V2_WINDOW=8.0
const V2_CARRIER=0.10
const V2_MODE_N=16
const V2_MODE_OMEGA=8.0

function v2_source(r,ζ,Z,kind,depth)
    envelope=exp(-0.5*((r-V2_CENTER)/12.0)^2-
                0.5*((Z-ζ-depth)/V2_ZWIDTH)^2)
    c=envelope*cis(V2_CARRIER*(r-V2_CENTER))
    kind==:radial && return (c,0,0)
    kind==:azimuthal && return (0,c,0)
    error("unknown source kind")
end

function v2_state(op,Zg,guess)
    m=refine_mode(op.L0,op.L1,op.L2,guess)
    m.converged && abs(m.alpha-guess)<0.08 || error("Type-I mode lost")
    q=zeros(ComplexF64,4Zg.n); q[op.keep].=m.vector
    q ./= bary_interp(Zg.ζ./Zg.Z,view(q,Zg.n+1:2Zg.n),V2_ZNORM/Zg.Z)
    return m.alpha,q
end

function v2_sections(Zg,R; radii=V2_RADII)
    rotor=findall(z->0<z<=0.18Zg.Z,Zg.ζ)
    weights=(Zg.ζ[rotor .+ 1].-Zg.ζ[rotor .- 1])./2
    guess=ALPHA_SEED
    map(radii) do r
        i=round(Int,(r-first(R.r))/R.dr)+1
        op=local_pencil(Zg,r,V2_MODE_N,OMEGA_LAB)
        α,mode=v2_state(op,Zg,guess); guess=α
        project=adjoint_projection(op,α,mode[op.keep])
        shape=reshape(mode[1:3Zg.n],Zg.n,3)[rotor,:]
        (;r,i,α,keep=op.keep,project,shape,rotor,weights)
    end
end

function v2_source_rhs(Zg,R,kind,depth)
    hlns_rhs(Zg,R;body=(r,ζ)->v2_source(r,ζ,Zg.Z,kind,depth))
end

function v2_edge(v,Zg,R,edge,r=V2_CENTER)
    j=searchsortedfirst(R.r,r)
    ntuple(c->bary_interp(Zg.ζ./Zg.Z,
                          view(c==1 ? v.u : c==2 ? v.v : v.w,:,j),edge),3)
end

function v2_match2(a,b,c)
    # c1*b + c2*c = a, with complex u,v equations.
    M=ComplexF64[b[1] c[1]; b[2] c[2]]
    coeff=M\ComplexF64[a[1],a[2]]
    residual=norm(M*coeff-ComplexF64[a[1],a[2]])/max(norm(ComplexF64[a[1],a[2]]),eps())
    return coeff,residual,cond(M)
end

function v2_profile(v,Zg,R,edge)
    j=searchsortedfirst(R.r,V2_CENTER)
    η=collect(range(0,edge,length=201))
    p=Matrix{ComplexF64}(undef,length(η),3)
    for (k,h) in enumerate(η), c in 1:3
        f=c==1 ? v.u : c==2 ? v.v : v.w
        p[k,c]=bary_interp(Zg.ζ./Zg.Z,view(f,:,j),h)
    end
    return η .* Zg.Z,p
end

function v2_scatter(Zg,R,group,v,incident,rough_op,rough_F,target_F,sections,κ)
    height=ie_roughness_height(R,κ)
    qh,erh=ie_solve(rough_F,rough_op,ie_roughness_rhs(Zg,R,height),"roughness")
    rough=velocity_field(qh,Zg,R)
    dincident=ie_velocity_gradient(v,Zg,R)
    total_rhs,wall_rhs,vol_rhs=ie_scattering_rhs(Zg,R,incident,dincident,rough,height;
                                                 incident_n=group.nf,roughness_n=group.nh)
    qt,ert=ie_solve(target_F.F,target_F.A,total_rhs,"total")
    qw,erw=ie_solve(target_F.F,target_F.A,wall_rhs,"wall")
    qv,erv=ie_solve(target_F.F,target_F.A,vol_rhs,"volume")
    ft=collocated_state(qt,Zg,R); fw=collocated_state(qw,Zg,R); fv=collocated_state(qv,Zg,R)
    amps=[(r=s.r,alpha=s.α,total=ie_project(ft,s),wall=ie_project(fw,s),volume=ie_project(fv,s)) for s in sections]
    # Radial envelope of the volume cross-source.
    vf=velocity_field(vol_rhs,Zg,R)
    source_rows=[(r=R.r[i],norm=sqrt(sum(abs2,view(vf.u,2:size(vf.u,1)-1,i))+
                                      sum(abs2,view(vf.v,2:size(vf.v,1)-1,i))+
                                      sum(abs2,view(vf.w,2:size(vf.w,1)-1,i)))) for i in eachindex(R.r)]
    return (;amps,source_rows,erh,ert,erw,erv)
end

function v2_windows(r,a)
    rows=NamedTuple[]
    for lo in first(r):2:last(r)-V2_WINDOW
        hi=lo+V2_WINDOW; av=window_average(r,a,lo,hi)
        push!(rows,(left=lo,center=(lo+hi)/2,right=hi,re=real(av),im=imag(av),
                    abs=abs(av),phase=rad2deg(angle(av))))
    end
    rows
end

function v2_run()
    refined="--refined" in ARGS
    output=joinpath(V2_OUT,refined ? "refined" : "coarse"); mkpath(output)
    N,dr=refined ? (64,0.5) : (52,1.0)
    println("v2 strict matching N=$N dr=$dr output=$output")
    # Copy the screening table into the versioned output.
    srcscreen=joinpath(@__DIR__,"results","hlns_input_equivalence_v2","harmonic_screening.csv")
    isfile(srcscreen) && cp(srcscreen,joinpath(output,"harmonic_screening.csv");force=true)
    group=(name="nf_minus4",nf=V2_NF,nh=V2_NH,omega=V2_OMEGA)
    base1=cavity_baseflow(1000.0;N=300); Z1=zgrid(base1,N); R1=rops(180.0,dr;outer=550.0)
    sig1=sponge_profile(R1;inner_width=40.0,inner_strength=4.0,outer_width=30.0,outer_strength=4.0)
    A1,F1=ie_factored_operator(Z1,R1,V2_NF,V2_OMEGA,sig1)
    qA0,eA=ie_solve(F1,A1,v2_source_rhs(Z1,R1,:radial,V2_D1),"A")
    qR2,eR2=ie_solve(F1,A1,v2_source_rhs(Z1,R1,:radial,V2_D2),"R2")
    qT2,eT2=ie_solve(F1,A1,v2_source_rhs(Z1,R1,:azimuthal,V2_D2),"T2")
    va=velocity_field(qA0,Z1,R1); vr2=velocity_field(qR2,Z1,R1); vt2=velocity_field(qT2,Z1,R1)
    edge1=ie_layer_edges(base1)[1]
    ea=v2_edge(va,Z1,R1,edge1); er=v2_edge(vr2,Z1,R1,edge1); et=v2_edge(vt2,Z1,R1,edge1)
    coeffB,resB,condB=v2_match2(ea,er,et)
    qB2=coeffB[1]*qR2+coeffB[2]*qT2; vB2=velocity_field(qB2,Z1,R1)
    cD=norm(ComplexF64[ea[1],ea[2]])/norm(ComplexF64[et[1],et[2]])
    qD=cD*qT2; vD=velocity_field(qD,Z1,R1)
    # Re_h=2000 C2, same physical source distance d1 and width.
    base2=cavity_baseflow(2000.0;N=300); Z2=zgrid(base2,N); R2=rops(180.0,dr;outer=550.0)
    sig2=sponge_profile(R2;inner_width=40.0,inner_strength=4.0,outer_width=30.0,outer_strength=4.0)
    A2,F2=ie_factored_operator(Z2,R2,V2_NF,V2_OMEGA,sig2)
    qR2c,_=ie_solve(F2,A2,v2_source_rhs(Z2,R2,:radial,V2_D1),"C_radial")
    qT2c,_=ie_solve(F2,A2,v2_source_rhs(Z2,R2,:azimuthal,V2_D1),"C_theta")
    vR2c=velocity_field(qR2c,Z2,R2); vT2c=velocity_field(qT2c,Z2,R2)
    edge2=ie_layer_edges(base2)[1]; ecR=v2_edge(vR2c,Z2,R2,edge2); ecT=v2_edge(vT2c,Z2,R2,edge2)
    coeffC,resC,condC=v2_match2(ea,ecR,ecT)
    qC2=coeffC[1]*qR2c+coeffC[2]*qT2c; vC2=velocity_field(qC2,Z2,R2)
    cases=((name="A",re=1000.0,Zg=Z1,R=R1,base=base1,q=qA0,v=va,edge=edge1,scale="1"),
           (name="B2",re=1000.0,Zg=Z1,R=R1,base=base1,q=qB2,v=vB2,edge=edge1,scale="c1=$(coeffB[1]),c2=$(coeffB[2])"),
           (name="D",re=1000.0,Zg=Z1,R=R1,base=base1,q=qD,v=vD,edge=edge1,scale="c=$(cD)"),
           (name="C2",re=2000.0,Zg=Z2,R=R2,base=base2,q=qC2,v=vC2,edge=edge2,scale="c1=$(coeffC[1]),c2=$(coeffC[2])"))
    # Group-specific target and roughness operators.
    rop1,rF1=ie_factored_operator(Z1,R1,V2_NH,0.0,sig1)
    top1,tF1=ie_factored_operator(Z1,R1,V2_MODE_N,V2_MODE_OMEGA,sig1)
    sec1=v2_sections(Z1,R1); rad1=getproperty.(sec1,:r); at1=getproperty.(sec1,:α)
    κ1=real(at1[1])-V2_CARRIER
    rop2,rF2=ie_factored_operator(Z2,R2,V2_NH,0.0,sig2)
    top2,tF2=ie_factored_operator(Z2,R2,V2_MODE_N,V2_MODE_OMEGA,sig2)
    sec2=v2_sections(Z2,R2); rad2=getproperty.(sec2,:r); at2=getproperty.(sec2,:α)
    κ2=real(at2[1])-V2_CARRIER
    open(joinpath(output,"incident_profiles.csv"),"w") do io
        println(io,"case,zeta_over_delta,u_re,u_im,v_re,v_im,w_re,w_im")
        for c in cases
            η,p=v2_profile(c.v,c.Zg,c.R,c.edge)
            for k in eachindex(η)
                println(io,join((c.name,η[k],real(p[k,1]),imag(p[k,1]),real(p[k,2]),imag(p[k,2]),real(p[k,3]),imag(p[k,3])),','))
            end
        end
    end
    open(joinpath(output,"incident_edges.csv"),"w") do io
        println(io,"case,r,ur_re,ur_im,vr_re,vr_im,wr_re,wr_im,horizontal_norm,ratio_re,ratio_im,ratio_abs,ratio_phase_deg")
        for c in cases
            for r in V2_RBAND[1]:1.0:V2_RBAND[2]
                e=v2_edge(c.v,c.Zg,c.R,c.edge,r); rat=e[1]==0 ? ComplexF64(NaN) : e[2]/e[1]
                println(io,join((c.name,r,real(e[1]),imag(e[1]),real(e[2]),imag(e[2]),real(e[3]),imag(e[3]),
                                 hypot(abs(e[1]),abs(e[2])),real(rat),imag(rat),abs(rat),rad2deg(angle(rat))),','))
            end
        end
    end
    open(joinpath(output,"scattered_amplitudes.csv"),"w") do io
        println(io,"case,re,r,alpha_real,alpha_imag,total_re,total_im,total_abs,total_phase_deg,wall_re,wall_im,wall_abs,wall_phase_deg,volume_re,volume_im,volume_abs,volume_phase_deg")
        for c in cases
            if c.name=="C2"
                rop,rF,top,tF,sec,κ,Zg,R=rop2,rF2,top2,tF2,sec2,κ2,Z2,R2
            else
                rop,rF,top,tF,sec,κ,Zg,R=rop1,rF1,top1,tF1,sec1,κ1,Z1,R1
            end
            result=v2_scatter(Zg,R,group,c.v,c.v,rop,rF,(A=top,F=tF),sec,κ)
            for (s,a) in zip(sec,result.amps)
                println(io,join((c.name,c.re,s.r,real(s.α),imag(s.α),
                                  real(a.total),imag(a.total),abs(a.total),rad2deg(angle(a.total)),
                                  real(a.wall),imag(a.wall),abs(a.wall),rad2deg(angle(a.wall)),
                                  real(a.volume),imag(a.volume),abs(a.volume),rad2deg(angle(a.volume))),','))
            end
            open(joinpath(output,"source_envelope.csv"),c.name=="A" ? "w" : "a") do so
                c.name=="A" && println(so,"case,r,volume_source_norm")
                for x in result.source_rows
                    println(so,join((c.name,x.r,x.norm),','))
                end
            end
        end
    end
    open(joinpath(output,"case_summary.csv"),"w") do io
        println(io,"case,re,edge_norm,match_residual,ratio_abs,ratio_phase_deg,scale,condition_number")
        for c in cases
            e=v2_edge(c.v,c.Zg,c.R,c.edge)
            if c.name=="A"; res=0; cond=NaN
            elseif c.name=="B2"; res=resB; cond=condB
            elseif c.name=="C2"; res=resC; cond=condC
            else; res=abs(norm(ComplexF64[e[1],e[2]])-norm(ComplexF64[ea[1],ea[2]]))/norm(ComplexF64[ea[1],ea[2]]); cond=NaN
            end
            rat=e[2]/e[1]
            println(io,join((c.name,c.re,hypot(abs(e[1]),abs(e[2])),res,abs(rat),rad2deg(angle(rat)),c.scale,cond),','))
        end
    end
    open(joinpath(output,"matching_coefficients.csv"),"w") do io
        println(io,"case,c1,c2,residual,condition_number")
        println(io,join(("B2",coeffB[1],coeffB[2],resB,condB),','))
        println(io,join(("C2",coeffC[1],coeffC[2],resC,condC),','))
        println(io,join(("D",cD,0.0,0.0,NaN),','))
    end
    println("v2 completed")
end
if abspath(PROGRAM_FILE)==@__FILE__
    v2_run()
end

