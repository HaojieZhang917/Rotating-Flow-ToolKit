module BEKThermal

using LinearAlgebra
using ..BEKIsothermal

export ThermalSolution, ThermalFold, solve_thermal_isothermal, solve_thermal_fixed_h,
       solve_thermal_fixed_h_at_ro, solve_thermal_fixed_tw,
       solve_thermal_pseudoarclength, solve_thermal_pseudoarclength_ro,
       solve_thermal_pseudoarclength_ro_full,
       solve_thermal_fold, solve_thermal_fold_at_h, continue_thermal_fold,
       thermal_fold_diagnostics,
       thermal_fixed_tw_condition, thermal_tail_length,
       farfield_decay_rates

const PR = 0.72

struct ThermalSolution
    Ro::Float64
    Co::Float64
    operators::BEKOperators
    fields::Matrix{Float64} # rows: H, F, G, T
    Tw::Float64
    Hinf::Float64
    residual::Float64
    iterations::Int
end

struct ThermalFold
    solution::ThermalSolution
    nullvector::Vector{Float64}
    residual::Float64
    iterations::Int
end

pack(fields) = vec(permutedims(fields))
unpack(state,n) = permutedims(reshape(state,n,4))

function _initial_state(op::BEKOperators; tw=1.0)
    n=length(op.x); z=op.eta; finite=isfinite.(z); zz=z[finite]
    H=zeros(n); F=zeros(n); G=zeros(n); T=ones(n)
    H[finite].=-0.8845 .* (1 .- exp.(-0.8 .* zz)); F[finite].=0.5102 .* zz .* exp.(-0.8 .* zz); G[finite].=1 .- exp.(-0.8 .* zz)
    H[end]=-0.8845; G[end]=1.0; T[1]=tw
    pack(vcat(H',F',G',T'))
end

function _residual_jacobian(state, Ro, tw, op::BEKOperators)
    n=length(op.x); H=view(state,1:n); F=view(state,n+1:2n); G=view(state,2n+1:3n); T=view(state,3n+1:4n)
    D,D2=op.deta,op.deta2; Fp,Gp,Tp=D*F,D*G,D*T; Co=2-Ro-Ro^2
    abs(Ro) > 1e-12 || error("traditional centrifugal thermal closure is singular at Ro=0; use a separately scaled Ekman-limit model")
    thermal_coeff = Co^2/(4Ro)
    I_n=Matrix{Float64}(I,n,n)
    r=vcat(D*H+2F,
           D2*F + Ro.*(F.^2 + H.*Fp - (G.^2 .- 1)) - Co.*(G .- 1) + thermal_coeff .* (T .- 1),
           D2*G + Ro.*(2 .* F .* G + H .* Gp) + Co .* F,
           D2*T + PR .* Ro .* H .* Tp)
    J=zeros(4n,4n); rH=1:n; rF=n+1:2n; rG=2n+1:3n; rT=3n+1:4n
    J[rH,rH].=D; J[rH,rF].=2I_n
    J[rF,rH].=Ro.*Diagonal(Fp); J[rF,rF].=D2+Ro.*Diagonal(2 .* F)+Ro.*Diagonal(H)*D; J[rF,rG].=-Ro.*Diagonal(2 .* G)-Co.*I_n; J[rF,rT].=thermal_coeff .* I_n
    J[rG,rF].=Ro.*Diagonal(2 .* G)+Co.*I_n; J[rG,rH].=Ro.*Diagonal(Gp); J[rG,rG].=D2+Ro.*Diagonal(2 .* F)+Ro.*Diagonal(H)*D
    J[rT,rH].=PR.*Ro.*Diagonal(Tp); J[rT,rT].=D2+PR.*Ro.*Diagonal(H)*D
    for (row,col,val) in ((first(rH),first(rH),H[1]),(first(rF),first(rF),F[1]),(first(rG),first(rG),G[1]),(last(rF),last(rF),F[end]),(last(rG),last(rG),G[end]-1),(first(rT),first(rT),T[1]-tw),(last(rT),last(rT),T[end]-1))
        r[row]=val; J[row,:].=0; J[row,col]=1
    end
    row=last(rH); r[row]=dot(op.dx[end,:],H); J[row,:].=0; J[row,1:n].=op.dx[end,:]
    r,J
end

function _newton(system, state; tolerance=2e-10, max_iterations=40)
    u=Float64.(state)
    for it in 1:max_iterations
        r,J=system(u); nr=norm(r,Inf); nr<tolerance && return u,nr,it
        scales=1 ./ max.([norm(view(J,i,:)) for i in axes(J,1)],1e-14)
        du=-((scales .* J)\(scales .* r))
        damp=1.0; accepted=false
        while damp >= 2.0^-22
            trial=u.+damp.*du
            nt=norm(first(system(trial)),Inf)
            if isfinite(nt) && nt < nr
                u=trial; accepted=true; break
            end
            damp*=0.5
        end
        if !accepted
            nr <= 5tolerance && return u, nr, it
            error("thermal BEK Newton line search failed: residual=$nr")
        end
    end
    r_final = norm(first(system(u)), Inf)
    r_final <= 5tolerance && return u, r_final, max_iterations
    error("thermal BEK Newton did not converge: residual=$r_final")
end

function solve_thermal_isothermal(Ro::Real=-1.0; degree=120, a=2.0,b=0.6,c=0.5,tolerance=1e-9)
    iso=BEKIsothermal.solve_isothermal(Ro; degree=degree, a=a, b=b, c=c, tolerance=tolerance)
    n=degree+1
    u0=pack(vcat(iso.fields, ones(1,n)))
    u,r,it=_newton(s->_residual_jacobian(s,Float64(Ro),1.0,iso.operators),u0;tolerance)
    f=unpack(u,n); ThermalSolution(Float64(Ro),2-Float64(Ro)-Float64(Ro)^2,iso.operators,f,1.0,f[1,end],r,it)
end

function solve_thermal_fixed_h(hinf::Real, seed::ThermalSolution; tolerance=1e-9)
    op=seed.operators; n=length(op.x); u0=vcat(pack(seed.fields),seed.Tw); Ro=seed.Ro
    function system(u)
        fields= view(u,1:4n); tw=u[end]; r,J=_residual_jacobian(fields,Ro,tw,op); out=vcat(r,fields[n]-Float64(hinf)); JJ=zeros(4n+1,4n+1); JJ[1:4n,1:4n].=J; JJ[3n+1,end]=-1; JJ[end,n]=1; out,JJ
    end
    u,r,it=_newton(system,u0;tolerance); f=unpack(view(u,1:4n),n)
    ThermalSolution(Ro,2-Ro-Ro^2,op,f,u[end],Float64(hinf),r,it)
end

"""Solve at prescribed `Ro` and `Hinf`, using a neighbouring solution as seed."""
function solve_thermal_fixed_h_at_ro(hinf::Real, Ro::Real,
                                     seed::ThermalSolution; tolerance=1e-9)
    op=seed.operators; n=length(op.x); rnew=Float64(Ro)
    u0=vcat(pack(seed.fields),seed.Tw)
    function system(u)
        fields=view(u,1:4n); tw=u[end]
        r,J=_residual_jacobian(fields,rnew,tw,op)
        out=vcat(r,fields[n]-Float64(hinf))
        JJ=zeros(4n+1,4n+1)
        JJ[1:4n,1:4n].=J; JJ[3n+1,end]=-1; JJ[end,n]=1
        out,JJ
    end
    u,r,it=_newton(system,u0;tolerance)
    f=unpack(view(u,1:4n),n)
    ThermalSolution(rnew,2-rnew-rnew^2,op,f,u[end],Float64(hinf),r,it)
end

function _tw_derivative(state, op::BEKOperators)
    n = length(op.x)
    d = zeros(4n)
    d[3n + 1] = -1.0
    d
end

function _residual_ro_derivative(state, Ro, tw, op::BEKOperators)
    n=length(op.x); H=view(state,1:n); F=view(state,n+1:2n); G=view(state,2n+1:3n); T=view(state,3n+1:4n)
    D=op.deta; Co=2-Ro-Ro^2; dCo=-1-2Ro
    abs(Ro)>1e-12 || error("traditional centrifugal thermal closure is singular at Ro=0")
    lam=Co^2/(4Ro); dlam=Co*dCo/(2Ro)-Co^2/(4Ro^2)
    d=vcat(zeros(n), F.^2 + H.*(D*F) .- (G.^2 .- 1) .- dCo.*(G .- 1) .+ dlam.*(T .- 1),
            2 .* F .* G + H .* (D*G) .+ dCo .* F, PR .* H .* (D*T))
    rH, rF, rG, rT = 1:n, n+1:2n, 2n+1:3n, 3n+1:4n
    for row in (first(rH), last(rH), first(rF), last(rF),
                first(rG), last(rG), first(rT), last(rT))
        d[row] = 0.0
    end
    d
end

"""Directional Hessian `d(J*v)/du` for the traditional centrifugal-Boussinesq residual."""
function _jacobian_directional_derivative(state, Ro, tw, op::BEKOperators, vector)
    n = length(op.x)
    vH = view(vector, 1:n); vF = view(vector, n+1:2n)
    vG = view(vector, 2n+1:3n); vT = view(vector, 3n+1:4n)
    D = op.deta
    DvF, DvG, DvT = D * vF, D * vG, D * vT
    K = zeros(4n, 4n)
    rH, rF, rG, rT = 1:n, n+1:2n, 2n+1:3n, 3n+1:4n

    K[rF, rH] .= Ro .* Diagonal(DvF)
    K[rF, rF] .= Ro .* (2 .* Diagonal(vF) + Diagonal(vH) * D)
    K[rF, rG] .= -2Ro .* Diagonal(vG)

    K[rG, rH] .= Ro .* Diagonal(DvG)
    K[rG, rF] .= 2Ro .* Diagonal(vG)
    K[rG, rG] .= Ro .* (2 .* Diagonal(vF) + Diagonal(vH) * D)

    K[rT, rH] .= PR .* Ro .* Diagonal(DvT)
    K[rT, rT] .= PR .* Ro .* Diagonal(vH) * D

    for row in (first(rH), last(rH), first(rF), last(rF),
                first(rG), last(rG), first(rT), last(rT))
        K[row, :] .= 0.0
    end
    K
end

function _jacobian_ro_derivative_times_v(fields, vector, Ro, op::BEKOperators)
    n = length(op.x)
    H = view(fields, 1:n); F = view(fields, n+1:2n); G = view(fields, 2n+1:3n); T = view(fields, 3n+1:4n)
    vH = view(vector, 1:n); vF = view(vector, n+1:2n); vG = view(vector, 2n+1:3n); vT = view(vector, 3n+1:4n)
    D = op.deta
    Fp, Gp, Tp = D * F, D * G, D * T
    DvF, DvG, DvT = D * vF, D * vG, D * vT
    Co = 2 - Ro - Ro^2
    dCo = -1 - 2Ro
    dlam = Co * dCo / (2Ro) - Co^2 / (4Ro^2)
    out = vcat(
        zeros(n),
        2 .* F .* vF .+ vH .* Fp .+ H .* DvF .- 2 .* G .* vG .- dCo .* vG .+ dlam .* vT,
        2 .* vF .* G .+ 2 .* F .* vG .+ vH .* Gp .+ H .* DvG .+ dCo .* vF,
        PR .* (vH .* Tp .+ H .* DvT),
    )
    rH, rF, rG, rT = 1:n, n+1:2n, 2n+1:3n, 3n+1:4n
    for row in (first(rH), last(rH), first(rF), last(rF),
                first(rG), last(rG), first(rT), last(rT))
        out[row] = 0.0
    end
    out
end

"""Pseudo-arclength continuation with fixed `Hinf` and varying `Ro`.

This is used to cross a turning point of the long-tail branch in the
`(Ro,Tw)` projection; it is not a replacement for a bordered cusp solve.
"""
function solve_thermal_pseudoarclength_ro(previous::ThermalSolution,
                                           current::ThermalSolution;
                                           step::Real=0.002, tolerance=1e-9)
    previous.operators.degree == current.operators.degree || error("grid mismatch")
    abs(previous.Hinf-current.Hinf)<1e-8 || error("Hinf must be fixed")
    op=current.operators; n=length(op.x); hfix=current.Hinf
    dRo=current.Ro-previous.Ro; dT=current.Tw-previous.Tw
    ds=hypot(dRo,dT); ds>1e-13 || error("continuation seeds are indistinguishable")
    tRo,tT=dRo/ds,dT/ds; fac=Float64(step)/ds
    ropred=current.Ro+fac*dRo; tpred=current.Tw+fac*dT
    prediction=vcat(pack(current.fields),current.Tw,current.Ro) .+
               fac .* (vcat(pack(current.fields),current.Tw,current.Ro)-
                       vcat(pack(previous.fields),previous.Tw,previous.Ro))
    function system(u)
        fields=view(u,1:4n); tw=u[4n+1]; ro=u[4n+2]
        r,J=_residual_jacobian(fields,ro,tw,op); dro=_residual_ro_derivative(fields,ro,tw,op)
        out=vcat(r,fields[n]-hfix,tRo*(ro-ropred)+tT*(tw-tpred))
        JJ=zeros(4n+2,4n+2); JJ[1:4n,1:4n].=J; JJ[1:4n,4n+2].=dro
        JJ[3n+1,4n+1]=-1; JJ[4n+1,n]=1
        JJ[4n+2,4n+1]=tT; JJ[4n+2,4n+2]=tRo
        out,JJ
    end
    u,r,it=_newton(system,prediction;tolerance)
    f=unpack(view(u,1:4n),n); ro=u[4n+2]
    ThermalSolution(ro,2-ro-ro^2,op,f,u[4n+1],hfix,r,it)
end

"""Full-state weighted pseudo-arclength step at fixed `Hinf`.

The continuation tangent contains every collocation field as well as `Tw`
and `Ro`.  Field components are averaged in the tangent norm so that the
large collocation block does not overwhelm the two scalar parameters.  This
is useful when the `(Ro,Tw)` projection develops a turning point; it remains
a continuation diagnostic rather than a bordered fold/cusp solve.
"""
function solve_thermal_pseudoarclength_ro_full(previous::ThermalSolution,
                                                current::ThermalSolution;
                                                step::Real=0.002,
                                                tolerance::Real=1e-9)
    previous.operators.degree == current.operators.degree || error("grid mismatch")
    abs(previous.Hinf-current.Hinf)<1e-8 || error("Hinf must be fixed")
    op=current.operators; n=length(op.x); hfix=current.Hinf
    qprev=vcat(pack(previous.fields),previous.Tw,previous.Ro)
    qcur=vcat(pack(current.fields),current.Tw,current.Ro)
    dq=qcur-qprev
    # Average the field block in the metric, while retaining unit weights for
    # the scalar continuation coordinates.
    metric=vcat(fill(1.0/(4n),4n),1.0,1.0)
    ds=sqrt(sum(metric .* dq.^2)); ds>1e-13 || error("continuation seeds are indistinguishable")
    tangent=metric .* dq ./ ds
    prediction=qcur + Float64(step) .* dq ./ ds

    function system(u)
        fields=view(u,1:4n); tw=u[4n+1]; ro=u[4n+2]
        r,J=_residual_jacobian(fields,ro,tw,op)
        dro=_residual_ro_derivative(fields,ro,tw,op)
        out=vcat(r,fields[n]-hfix,sum(tangent .* (u-prediction)))
        JJ=zeros(4n+2,4n+2)
        JJ[1:4n,1:4n].=J; JJ[1:4n,4n+2].=dro
        JJ[3n+1,4n+1]=-1; JJ[4n+1,n]=1; JJ[4n+2,:].=tangent
        out,JJ
    end
    u,r,it=_newton(system,prediction;tolerance)
    f=unpack(view(u,1:4n),n); ro=u[4n+2]
    ThermalSolution(ro,2-ro-ro^2,op,f,u[4n+1],hfix,r,it)
end

"""Solve the steady BEK equations at a prescribed wall temperature."""
function solve_thermal_fixed_tw(tw::Real, seed::ThermalSolution; tolerance=1e-9)
    op=seed.operators; n=length(op.x); Ro=seed.Ro
    u,r,it=_newton(s->_residual_jacobian(s,Ro,Float64(tw),op),pack(seed.fields); tolerance)
    f=unpack(u,n)
    ThermalSolution(Ro,2-Ro-Ro^2,op,f,Float64(tw),f[1,end],r,it)
end

"""
Take one pseudo-arclength step from `previous` through `current`.

The arclength constraint is imposed in the physically transparent
`(Hinf,Tw)` projection. This crosses ordinary `Tw` folds while retaining the
full collocation residual as the primary system.
"""
function solve_thermal_pseudoarclength(previous::ThermalSolution,
                                       current::ThermalSolution;
                                       step::Real=0.002, tolerance=1e-9)
    previous.Ro == current.Ro || error("pseudo-arclength seeds must have equal Ro")
    previous.operators.degree == current.operators.degree || error("pseudo-arclength grid mismatch")
    op=current.operators; n=length(op.x); Ro=current.Ro
    dH=current.Hinf-previous.Hinf; dT=current.Tw-previous.Tw
    ds=hypot(dH,dT); ds > 1e-13 || error("pseudo-arclength seeds are indistinguishable")
    tH,tT=dH/ds,dT/ds; scale=Float64(step)/ds
    prediction=vcat(pack(current.fields),current.Tw) .+
               scale .* (vcat(pack(current.fields),current.Tw) .-
                         vcat(pack(previous.fields),previous.Tw))
    hpred=current.Hinf+scale*dH; tpred=current.Tw+scale*dT
    function system(u)
        fields=view(u,1:4n); tw=u[end]
        r,J=_residual_jacobian(fields,Ro,tw,op)
        out=vcat(r,tH*(fields[n]-hpred)+tT*(tw-tpred))
        JJ=zeros(4n+1,4n+1)
        JJ[1:4n,1:4n].=J
        JJ[3n+1,end]=-1
        JJ[end,n]=tH; JJ[end,end]=tT
        out,JJ
    end
    u,r,it=_newton(system,prediction;tolerance)
    f=unpack(view(u,1:4n),n)
    ThermalSolution(Ro,2-Ro-Ro^2,op,f,u[end],f[1,end],r,it)
end

"""Smallest singular value of the row-scaled fixed-`Tw` Jacobian."""
function thermal_fixed_tw_condition(solution::ThermalSolution)
    r,J=_residual_jacobian(pack(solution.fields),solution.Ro,solution.Tw,solution.operators)
    rownorm=max.([norm(view(J,i,:)) for i in axes(J,1)],1e-14)
    singular=svdvals(J ./ rownorm)
    (sigma_min=singular[end], sigma_second=singular[end-1], sigma_max=singular[1],
     ratio=singular[end]/singular[1], second_ratio=singular[end-1]/singular[1])
end

function _fold_row_weights(solution::ThermalSolution)
    state = pack(solution.fields)
    _, J0 = _residual_jacobian(state, solution.Ro, solution.Tw, solution.operators)
    [1.0 / max(norm(view(J0, row, :)), 1.0) for row in axes(J0, 1)]
end

function _fold_system(state, Ro, op::BEKOperators, w_null::Vector{Float64})
    n = length(op.x)
    m = 4n
    fields = view(state, 1:m)
    tw = state[m+1]
    vector = view(state, m+2:2m+1)
    residual, jacobian = _residual_jacobian(fields, Ro, tw, op)
    K = _jacobian_directional_derivative(fields, Ro, tw, op, vector)
    output = vcat(residual, w_null .* (jacobian * vector), dot(vector, vector) - 1.0)
    full = zeros(2m+1, 2m+1)
    full[1:m, 1:m] .= jacobian
    full[1:m, m+1] .= _tw_derivative(fields, op)
    full[m+1:2m, 1:m] .= w_null .* K
    full[m+1:2m, m+2:2m+1] .= w_null .* jacobian
    full[end, m+2:2m+1] .= 2.0 .* vector
    output, full
end

function _initial_nullvector(solution::ThermalSolution)
    state = pack(solution.fields)
    n = length(solution.operators.x)
    _, jacobian = _residual_jacobian(state, solution.Ro, solution.Tw, solution.operators)
    rownorm = max.([norm(view(jacobian, row, :)) for row in axes(jacobian, 1)], 1e-14)
    decomposition = svd(jacobian ./ rownorm)
    # At exact Ro=-1 (2*Ro+Co=0), the penultimate node eta_{N-1} can carry a
    # localized O(N^-4) far-field mode; skip modes concentrated solely at n-1:n.
    chosen = size(decomposition.V, 2)
    for k in size(decomposition.V, 2):-1:max(1, size(decomposition.V, 2) - 5)
        cand = decomposition.V[:, k]
        far_energy = sum(abs2, cand[[n-1, n, 2n-1, 2n, 3n-1, 3n, 4n-1, 4n]])
        if far_energy < 0.75 * sum(abs2, cand)
            chosen = k
            break
        end
    end
    vector = decomposition.V[:, chosen]
    vector ./ norm(vector)
end

function _fold_ro_column(fields, tw, vector, Ro, op::BEKOperators, w_null::Vector{Float64})
    residual_ro = _residual_ro_derivative(fields, Ro, tw, op)
    vpart = w_null .* _jacobian_ro_derivative_times_v(fields, vector, Ro, op)
    vcat(residual_ro, vpart, 0.0)
end

"""Correct a nearby state to a simple fixed-`Tw` fold of the traditional model."""
function solve_thermal_fold(seed::ThermalSolution; null_seed=nothing, tolerance=1e-9)
    op = seed.operators
    n = length(op.x)
    w_null = _fold_row_weights(seed)
    vector = null_seed === nothing ? _initial_nullvector(seed) : Float64.(null_seed)
    vector ./= norm(vector)
    initial = vcat(pack(seed.fields), seed.Tw, vector)
    state, residual, iterations = _newton(
        z -> _fold_system(z, seed.Ro, op, w_null), initial;
        tolerance=tolerance, max_iterations=35)
    fields = unpack(view(state, 1:4n), n)
    tw = state[4n+1]
    output = ThermalSolution(seed.Ro, seed.Co, op, fields, tw, fields[1, end], residual, iterations)
    ThermalFold(output, collect(view(state, 4n+2:8n+1)), residual, iterations)
end

"""Correct a traditional fold at prescribed `Hinf`, releasing `Ro` as an unknown."""
function solve_thermal_fold_at_h(hinf::Real, seed::ThermalFold; tolerance=1e-9)
    solution = seed.solution
    op = solution.operators
    n = length(op.x)
    m = 4n
    w_null = _fold_row_weights(solution)
    vector = copy(seed.nullvector)
    vector ./= norm(vector)
    initial = vcat(pack(solution.fields), solution.Tw, vector, solution.Ro)
    target = Float64(hinf)

    function system(state)
        fields = view(state, 1:m)
        tw = state[m+1]
        nullvector = view(state, m+2:2m+1)
        ro = state[end]
        base, jacobian = _fold_system(view(state, 1:2m+1), ro, op, w_null)
        rocolumn = _fold_ro_column(fields, tw, nullvector, ro, op, w_null)
        output = vcat(base, fields[n] - target)
        full = zeros(2m+2, 2m+2)
        full[1:2m+1, 1:2m+1] .= jacobian
        full[1:2m+1, end] .= rocolumn
        full[end, n] = 1.0
        output, full
    end

    state, residual, iterations = _newton(system, initial; tolerance=tolerance, max_iterations=35)
    ro = state[end]
    fields = unpack(view(state, 1:m), n)
    corrected = ThermalSolution(ro, 2 - ro - ro^2, op, fields, state[m+1], target, residual, iterations)
    nullvector = collect(view(state, m+2:2m+1))
    dot(nullvector, seed.nullvector) < 0 && (nullvector .*= -1)
    ThermalFold(corrected, nullvector, residual, iterations)
end

"""One full-state pseudo-arclength step along the two-parameter traditional fold locus."""
function continue_thermal_fold(previous::ThermalFold, current::ThermalFold;
                               step=0.01, tolerance=1e-9)
    previous.solution.operators.degree == current.solution.operators.degree ||
        error("fold grid mismatch")
    op = current.solution.operators
    n = length(op.x)
    m = 4n
    w_null = _fold_row_weights(current.solution)
    prevv = previous.nullvector
    curv = copy(current.nullvector)
    dot(prevv, curv) < 0 && (curv .*= -1)
    qprev = vcat(pack(previous.solution.fields), previous.solution.Tw, prevv, previous.solution.Ro)
    qcur = vcat(pack(current.solution.fields), current.solution.Tw, curv, current.solution.Ro)
    difference = qcur - qprev
    metric = vcat(fill(1.0 / m, m), 1.0, fill(1.0 / m, m), 1.0)
    distance = sqrt(sum(metric .* difference.^2))
    distance > 1e-13 || error("fold continuation seeds coincide")
    direction = difference ./ distance
    tangent = metric .* direction
    prediction = qcur .+ Float64(step) .* direction

    function system(state)
        fields = view(state, 1:m)
        tw = state[m+1]
        vector = view(state, m+2:2m+1)
        ro = state[end]
        base, jacobian = _fold_system(view(state, 1:2m+1), ro, op, w_null)
        rocolumn = _fold_ro_column(fields, tw, vector, ro, op, w_null)
        output = vcat(base, dot(tangent, state - prediction))
        full = zeros(2m+2, 2m+2)
        full[1:2m+1, 1:2m+1] .= jacobian
        full[1:2m+1, end] .= rocolumn
        full[end, :] .= tangent
        output, full
    end

    state, residual, iterations = _newton(system, prediction; tolerance=tolerance, max_iterations=30)
    ro = state[end]
    fields = unpack(view(state, 1:m), n)
    solution = ThermalSolution(ro, 2 - ro - ro^2, op, fields, state[m+1], fields[1, end], residual, iterations)
    nullvector = collect(view(state, m+2:2m+1))
    dot(nullvector, curv) < 0 && (nullvector .*= -1)
    ThermalFold(solution, nullvector, residual, iterations)
end

"""Non-degeneracy and 1D-kernel diagnostics for an augmented traditional fold."""
function thermal_fold_diagnostics(fold::ThermalFold)
    sol = fold.solution
    op = sol.operators
    n = length(op.x)
    state = pack(sol.fields)
    _, J = _residual_jacobian(state, sol.Ro, sol.Tw, op)
    rownorm = max.([norm(view(J, row, :)) for row in axes(J, 1)], 1e-14)
    decomp = svd(J ./ rownorm)
    v = fold.nullvector ./ norm(fold.nullvector)
    k = argmax([abs(dot(view(decomp.V, :, j), v)) for j in axes(decomp.V, 2)])
    left = (1.0 ./ rownorm) .* decomp.U[:, k]
    left ./= norm(left)
    other_sigmas = [decomp.S[j] for j in eachindex(decomp.S) if j != k]
    K = _jacobian_directional_derivative(state, sol.Ro, sol.Tw, op, v)
    rtw = _tw_derivative(state, op)
    quad = dot(left, K * v)
    trans = dot(left, rtw)
    vG_max = maximum(abs, view(v, 2n+1:3n))
    c2_unit = quad / (2.0 * trans)
    c2_maxG = c2_unit / max(vG_max^2, 1e-28)
    (sigma_min=decomp.S[k],
     sigma_ratio=decomp.S[k] / decomp.S[1],
     second_sigma_ratio=minimum(other_sigmas) / decomp.S[1],
     tw_transversality=trans,
     fold_quadratic=quad,
     c2_unit=c2_unit,
     c2_maxG=c2_maxG,
     null_hinf=v[n])
end

"""Far-field thermal e-folding length from `T''+Pr*Ro*Hinf*T'=0`."""
thermal_tail_length(solution::ThermalSolution) =
    solution.Ro * solution.Hinf > 0 ?
        1/(PR*solution.Ro*solution.Hinf) : Inf

"""Linear far-field decay rates for the thermal and coupled velocity modes."""
function farfield_decay_rates(Ro::Real, Hinf::Real)
    r=Float64(Ro); h=Float64(Hinf); Co=2-r-r^2
    coupling=2r+Co # = (2-r)(1+r)
    q=r*h
    roots=ComplexF64[]
    for sign in (-1.0,1.0)
        disc=complex(q^2,4sign*coupling)
        root=sqrt(disc)
        push!(roots,(q+root)/2,(q-root)/2)
    end
    decaying=sort([real(z) for z in roots if real(z)>1e-12])
    thermal = PR*r*h > 0 ? PR*r*h : 0.0
    (thermal=thermal, velocity=decaying, coupling=coupling, roots=roots)
end

farfield_decay_rates(solution::ThermalSolution) =
    farfield_decay_rates(solution.Ro,solution.Hinf)

end
