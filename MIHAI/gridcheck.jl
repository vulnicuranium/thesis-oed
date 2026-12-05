using JuMP, SCS, LinearAlgebra, Printf
const X_REF = 0.5; const XMIN, XMAX = 0.05, 1.0

function run(C, kappa)
    xs = exp.(range(log(XMIN), log(XMAX); length = C)); ss = log.(xs ./ X_REF)
    sL, sH = ss[1], ss[end]
    g2(s)=[1.0,s]; g3(s)=[1.0,s,s^2]
    M2c=[g2(s)*g2(s)' for s in ss]; M3c=[g3(s)*g3(s)' for s in ss]
    W = [1.0 (sL+sH)/2; (sL+sH)/2 (sH^3-sL^3)/(3*(sH-sL))]
    L = Matrix(cholesky(Symmetric(W)).L); Eg = zeros(3,3); Eg[3,3]=1.0
    m = Model(SCS.Optimizer); set_silent(m)
    @variable(m, w[1:C] >= 0); @constraint(m, sum(w)==1)
    M2 = sum(w[c]*M2c[c] for c in 1:C); M3 = sum(w[c]*M3c[c] for c in 1:C)
    @variable(m, u[1:2])
    for k in 1:2; @constraint(m, [M2 L[:,k]; L[:,k]' u[k]] in PSDCone()); end
    kappa > 0 && @constraint(m, M3 .- kappa .* Eg in PSDCone())
    @objective(m, Min, sum(u)); optimize!(m)
    wv = value.(w)
    sup = join([@sprintf("%.4f:%.3f", xs[i], wv[i]) for i in 1:C if wv[i] > 5e-3], ", ")
    return objective_value(m), sup, length([i for i in 1:C if wv[i] > 5e-3])
end

println("Does the answer depend on the candidate grid?  (log-spaced, C points)")
for kappa in (0.0, 0.40)
    @printf("\n--- kappa = %.2f ---\n%6s %12s %7s   support\n", kappa, "C", "Psi_pred", "#pts")
    for C in (21, 41, 81, 161, 321)
        v, sup, n = run(C, kappa)
        @printf("%6d %12.7f %7d   %s\n", C, v, n, sup)
    end
end
println("\ngeometric mean of the range = ", sqrt(XMIN*XMAX),
        "   (a grid node iff C is odd)")
