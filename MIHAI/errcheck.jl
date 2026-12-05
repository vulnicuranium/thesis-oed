using JuMP, SCS, LinearAlgebra, Printf
const X_REF=0.5; const XMIN,XMAX=0.05,1.0
function run(C,kappa;eps=nothing)
    xs=exp.(range(log(XMIN),log(XMAX);length=C)); ss=log.(xs./X_REF); sL,sH=ss[1],ss[end]
    g2(s)=[1.0,s]; g3(s)=[1.0,s,s^2]
    M2c=[g2(s)*g2(s)' for s in ss]; M3c=[g3(s)*g3(s)' for s in ss]
    W=[1.0 (sL+sH)/2; (sL+sH)/2 (sH^3-sL^3)/(3*(sH-sL))]
    L=Matrix(cholesky(Symmetric(W)).L); Eg=zeros(3,3); Eg[3,3]=1.0
    m=Model(SCS.Optimizer); set_silent(m)
    if eps !== nothing
        set_optimizer_attribute(m,"eps_abs",eps); set_optimizer_attribute(m,"eps_rel",eps)
        set_optimizer_attribute(m,"max_iters",200000)
    end
    @variable(m,w[1:C]>=0); @constraint(m,sum(w)==1)
    M2=sum(w[c]*M2c[c] for c in 1:C); M3=sum(w[c]*M3c[c] for c in 1:C)
    @variable(m,u[1:2])
    for k in 1:2; @constraint(m,[M2 L[:,k]; L[:,k]' u[k]] in PSDCone()); end
    kappa>0 && @constraint(m, M3 .- kappa.*Eg in PSDCone())
    @objective(m,Min,sum(u)); optimize!(m)
    wv=value.(w)
    sup=join([@sprintf("%.4f:%.3f",xs[i],wv[i]) for i in 1:C if wv[i]>5e-3],", ")
    return objective_value(m), sup
end
mid=sqrt(XMIN*XMAX)
REF=Dict(0.0=>1.3333333333, 0.4=>1.3651125119)
println("Is the log-midpoint ", mid, " a grid node?  only when C is odd.\n")
for kappa in (0.0,0.4)
    @printf("--- kappa=%.1f   grid-free reference Psi = %.10f ---\n", kappa, REF[kappa])
    @printf("%6s %5s %14s %12s   support\n","C","odd?","Psi","Psi-ref")
    for C in (20,21,80,81,320,321)
        v,sup=run(C,kappa)
        @printf("%6d %5s %14.9f %12.2e   %s\n",C,isodd(C) ? "yes" : "NO",v,v-REF[kappa],sup)
    end
    println()
end
println("--- same problem, SCS tolerance tightened to 1e-12 (C = 81) ---")
for kappa in (0.0,0.4)
    v,sup=run(81,kappa;eps=1e-12)
    @printf("  kappa=%.1f  Psi=%.11f   Psi-ref=%.2e   %s\n",kappa,v,v-REF[kappa],sup)
end
