# The design optimization problem, written out

For Mihai Anitescu, following the Dec 4 meeting. Nathan Hu. Code: `julia/src/Designs.jl`,
`julia/scripts/design_optimizer.jl`.

**Summary.** Choosing how many battery cells to test at each candidate condition is an integer program with a
convex objective and one linear constraint. Integer variables: 36 to 576. The objective costs microseconds to
evaluate and has a closed-form gradient. So it is a small mixed-integer convex problem, and the
relax / linearize / MILP recipe from the meeting should give a provably optimal design.

## 1. Setting

- A fitted regression model `y = f(x, t; theta) + noise` with `p` parameters (`p` = 4 for storage aging,
  7 for cycling aging). `x` is the test condition, `t` the measurement time.
- Round 1 is done. It gives an estimate `theta_hat`, a noise variance `sigma^2`, and an information matrix
  `M0` (p x p, positive definite).
- Round 2 has `N` new cells to place. There is a finite list of `C` candidate conditions `x_1, ..., x_C`
  (a grid over temperature, charge level, and for cycling also charge rate, discharge rate, depth of
  discharge).
- One cell tested at condition `c`, measured at the fixed check-up times `t_1..t_m`, contributes the
  information matrix

      M_c = (1/sigma^2) * sum_j  g_cj g_cj',     g_cj = d f(x_c, t_j; theta) / d theta  at theta_hat.

  `M_c` is p x p, positive semidefinite, and is computed once (automatic differentiation). It is data for
  the optimization, not a variable.

## 2. The problem

**Variables.** `n_c` = number of new cells placed at candidate `c`, for `c = 1..C`. Nonnegative integers.

**Constraints.**

    sum_c n_c = N                      (all cells are used)
    n_c >= r_c                         (optional: cells reserved for validation, "compromise design")
    n_c <= u_c                         (optional: channel limits; not used so far)

**Information of a design.** Cells are independent, so information adds up, and it is linear in `n`:

    M(n) = M0 + sum_c n_c M_c.

**Objective (minimize).** Four versions, all functions of `M(n)` only:

| Name | Objective | Meaning |
| --- | --- | --- |
| Parameter-individual (the paper's) | `sum_{i in T} [M(n)^-1]_ii` | variance of the target parameters `T` |
| D-optimal | `-log det M(n)` | volume of the confidence ellipsoid |
| Bayesian | average of the above over draws of `theta` | hedge against a wrong `theta_hat` |
| Maximin over models | `max_k  phi_k(n) / phi_k*` | hedge against a wrong model form; `k` runs over 2-3 candidate models, `phi_k*` is model k's own optimum |

**Sizes.**

| Sub-study | p | C (candidates) | N (new cells) |
| --- | --- | --- | --- |
| Storage aging | 4 | 36 | 16 |
| Cycling aging | 7 | 576 | 36 |

## 3. Nature of the objective

- **Convex in `n`** (with integrality relaxed). `M(n)` is linear in `n`; `M -> [M^-1]_ii`, `M -> trace(M^-1)`
  and `M -> -log det M` are convex on positive definite matrices. An average of convex functions is convex
  (Bayesian), and a max of convex functions with positive scalings is convex (maximin).
- **Finite everywhere on the feasible set**, because `M0` is positive definite, so `M(n)` is never singular.
- **Smooth**, with closed-form gradient:

      d/dn_c  [M^-1]_ii   = - [M^-1 M_c M^-1]_ii
      d/dn_c  -log det M  = - trace(M^-1 M_c)

  The maximin objective is a max of smooth functions (nonsmooth, but handled with one epigraph variable).
- **Cheap.** One evaluation is a p x p inverse with p <= 8, plus C small matrix products for the gradient.
- **Not convex in `theta`.** Everything is evaluated at fixed `theta_hat` ("locally optimal design"). The
  Bayesian version averages over `theta`; it does not optimize over it.

So the only hard part is integrality. The continuous relaxation is a convex program.

## 4. What I do now

1. Relax `n` to real numbers. Write `n = N * softmax(a)` and minimize over `a` with L-BFGS
   (ForwardDiff gradients, a few restarts).
2. Round to integers with Pukelsheim's efficient rounding.
3. Improve by moving one cell at a time between candidates while the objective decreases.

Weak points: the softmax reparameterization destroys convexity in the optimization variable; there is no
bound on how far the rounded design is from the true integer optimum; with N = 16 or 36 and an optimal
relaxed design that concentrates on a few points, rounding is not a small perturbation.

## 5. The recipe from the meeting, applied to this problem

**Step 1. Relaxation in JuMP.** Minimize `phi(w)` over `w >= 0`, `sum w = N` directly (Ipopt, with the
gradient above supplied or by JuMP's automatic differentiation). Gives `w*` and a lower bound `phi(w*)` on
the integer optimum.

**Step 2. Piecewise-linear approximation.** Because `phi` is convex, every tangent plane lies below it:

    phi(n) >= phi(n_k) + grad phi(n_k)' (n - n_k)      for all n.

**Step 3. Mixed-integer linear program.**

    minimize    eta
    subject to  eta >= phi(n_k) + grad phi(n_k)' (n - n_k),   k = 1..K
                sum_c n_c = N,   n_c integer,   r_c <= n_c <= u_c

Solve with HiGHS through JuMP. Start with the tangent at `w*` (K = 1).

**Why this can be made exact here.** The tangent planes are global under-estimators, so the MILP optimum
`eta*` is a lower bound on the true integer optimum, and `phi` evaluated at the MILP solution is an upper
bound. Add the tangent at the new solution and re-solve. The gap closes in finitely many rounds (this is
Kelley's cutting-plane method / outer approximation). So the output is a design with a certificate, not a
heuristic. Convexity is what makes this work; that is the reason for section 3.

**Step 4. Starting point.** The relaxed optimum `w*`, or the asymptotic design from the Yu-Anitescu paper,
supplies the first tangent planes and a good first integer candidate (my rounded design gives the initial
upper bound).

Sketch (untested):

```julia
using JuMP, HiGHS, LinearAlgebra

info(n) = M0 + sum(n[c] * Ms[c] for c in eachindex(Ms))
phi(n)  = (Mi = inv(info(n)); sum(Mi[i, i] for i in target))
function grad(n)
    Mi = inv(info(n))
    [-sum((Mi * Ms[c] * Mi)[i, i] for i in target) for c in eachindex(Ms)]
end

function exact_design(n0, N; tol=1e-6, maxit=200)
    model = Model(HiGHS.Optimizer); set_silent(model)
    @variable(model, n[1:length(Ms)] >= 0, Int)
    @variable(model, eta >= 0)
    @constraint(model, sum(n) == N)
    @objective(model, Min, eta)
    best_n, best_val = n0, phi(n0)
    nk = float.(n0)
    for _ in 1:maxit
        g = grad(nk)
        @constraint(model, eta >= phi(nk) + sum(g[c] * (n[c] - nk[c]) for c in eachindex(Ms)))
        optimize!(model)
        nk = round.(value.(n))
        val = phi(nk)
        val < best_val && ((best_n, best_val) = (nk, val))
        best_val - objective_value(model) <= tol * best_val && break
    end
    return best_n, best_val, objective_value(model)      # design, upper bound, lower bound
end
```

## 6. Questions

1. Is plain outer approximation (section 5) the right tool at this size, or would you go straight to a
   mixed-integer conic formulation (the variance objective is second-order-cone representable) with an
   off-the-shelf solver such as Pajarito?
2. The cycling problem has 576 integer variables but only N = 36 cells and p = 7 parameters, so an optimal
   design uses few conditions. Is there a standard way to exploit that sparsity (column generation, or
   restricting the MILP to candidates near the support of `w*`)?
3. Your point that the design is computed from Fisher information, which my simulations show is the wrong
   variance here. If each cell has its own random effect, cells are still independent, so information is
   still additive: `M_c` becomes `J_c' V_c^-1 J_c` with `V_c = sigma^2 I + tau^2 f_c f_c'` (linearized).
   The problem keeps exactly the structure above, with different `M_c`. Is that the natural way to make the
   design "honest", or would you design against the sandwich variance directly (which is not linear in `n`)?
4. Real test plans have constraints I have not modeled, the main one being that a climate chamber holds one
   temperature, so the number of distinct temperatures is limited. That adds binary variables and linking
   constraints, which the MILP form handles naturally. Worth including in the thesis, or out of scope?
5. How does the asymptotic construction in your paper with Jing Yu map onto a problem with a finite
   candidate list and N this small?
