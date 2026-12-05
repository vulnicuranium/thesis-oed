# ---------------------------------------------------------------------------
#  The parameter-choice instance of MIHAI/oed_formulation.tex, Section 7, as an SDP.
#
#  Model (one stress factor, two parameters):   y = a + e*s + noise,  s = log(x / X_REF)
#     theta = (a, e)        UNKNOWN model parameters -- what the campaign will estimate
#     gamma                 discrepancy: curvature in s, which the power law cannot produce
#
#  NOTATION, kept the same as the note:
#     DECISION VARIABLES      w   design weights on the candidate conditions (a distribution)
#                             u   epigraph variables, one per column of the factor of W
#     PILOT ESTIMATES (bar)   ebar  rate exponent, from NLS on stage-1 data
#                             sigbar^2, N  enter only as the scale sigbar^2/N and cancel from
#                                          every optimal design, so they are set to 1 here
#     FIXED CONSTANTS         X_REF reference condition (a modelling choice, = CCH_REF)
#                             XMIN, XMAX  equipment range of the factor
#                             pi    use distribution (a stated question)
#                             kappa detectability floor (the sweep parameter)
#
#  NOTE: because the model is linear in theta, the information matrix does NOT depend on
#  theta.  ebar therefore enters ONLY through the criterion matrix W, never through M, so
#  nothing below is an artifact of linearizing at the wrong point.
# ---------------------------------------------------------------------------
using JuMP, SCS, LinearAlgebra, Printf

const X_REF = 0.5                     # modelling choice: CCH_REF in julia/src/StroeblModels.jl
const XMIN, XMAX = 0.05, 1.0          # equipment range of the charge rate, C

xs = exp.(range(log(XMIN), log(XMAX); length = 81))   # candidate conditions
ss = log.(xs ./ X_REF)                                # design coordinate s
sL, sH = ss[1], ss[end]

g2(s) = [1.0, s]                      # gradient of the mean w.r.t. theta = (a, e)
g3(s) = [1.0, s, s^2]                 # augmented with the discrepancy gamma
M2c = [g2(s) * g2(s)' for s in ss]    # per-cell information, sigbar^2 = 1
M3c = [g3(s) * g3(s)' for s in ss]

# use distribution pi = log-uniform on [XMIN, XMAX];   W = E_pi[ g2 g2' ]
W = [1.0            (sL + sH) / 2
     (sL + sH) / 2  (sH^3 - sL^3) / (3 * (sH - sL))]
L = Matrix(cholesky(Symmetric(W)).L)  # tr(M^-1 W) = sum_k L[:,k]' M^-1 L[:,k]

Eg = zeros(3, 3); Eg[3, 3] = 1.0      # selects the discrepancy block

"""Minimize the predictive variance subject to a floor `kappa` on curvature information."""
function design(kappa)
    m = Model(SCS.Optimizer); set_silent(m)
    @variable(m, w[1:length(ss)] >= 0)                 # DECISION: the design
    @constraint(m, sum(w) == 1)
    M2 = sum(w[c] * M2c[c] for c in eachindex(ss))
    M3 = sum(w[c] * M3c[c] for c in eachindex(ss))
    @variable(m, u[1:2])                               # DECISION: epigraph variables
    for k in 1:2
        @constraint(m, [M2 L[:, k]; L[:, k]' u[k]] in PSDCone())   # u[k] >= L[:,k]' M2^-1 L[:,k]
    end
    kappa > 0 && @constraint(m, M3 .- kappa .* Eg in PSDCone())    # lambda_min(S(w)) >= kappa
    @objective(m, Min, sum(u))                         # = tr(M2^-1 W), the predictive variance
    optimize!(m)
    return value.(w), objective_value(m)
end

"""Information about the discrepancy after profiling out theta (the Schur complement)."""
schur(w) = (M = sum(w[c] * M3c[c] for c in eachindex(ss));
            M[3,3] - M[3,1:2]' * (M[1:2,1:2] \ M[1:2,3]))

w0, v0 = design(0.0)
@printf("%7s %10s %7s %8s   support (charge rate : fraction of cells)\n",
        "kappa", "Psi_pred", "price", "S(w)")
for kappa in (0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7)
    w, v = design(kappa)
    sup = join([@sprintf("%.3f:%.3f", xs[i], w[i]) for i in eachindex(w) if w[i] > 5e-3], ", ")
    @printf("%7.2f %10.5f %7.3f %8.4f   %s\n", kappa, v, v / v0, schur(w), sup)
end
