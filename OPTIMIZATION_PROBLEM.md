# The design optimization problem

Nathan Hu. Rewritten 2026-12-17 to follow `MIHAI/oed_formulation.tex`; the Dec 4 version of this file posed an
integer program with tangent-plane cuts, which the advisor's note shows is unnecessary.
Code: `julia/scripts/design_sdp.jl` (solver), `julia/src/CalendarModel.jl` (`cell_information`, `fim_cluster`).

**Summary.** Choosing where to put N new cells is a semidefinite program in the design weights: linear
objective, linear matrix inequalities, a few hundred variables, matrices of size at most 9. It solves to global
optimality in seconds with an off-the-shelf solver, and the weights are then rounded to whole cells.

## 1. Ingredients

- Candidate conditions `x_1..x_C` (36 for storage, 576 for cycling), `N` new cells (12 and 36), design weights
  `w_c >= 0` with `sum_c w_c = 1`; `N w_c` is the number of cells at candidate `c`.
- **Per-cell information with a cell random effect.** A cell's fade is `mu * exp(b)`, `b ~ N(0, tau^2)`, plus
  noise of variance `sigma^2`. With `F` the Jacobian of the cell's fade and `mu` its fade vector,

      M_c = (1/sigma^2) [ F'F - tau^2 / (sigma^2 + tau^2 |mu|^2) (F'mu)(F'mu)' ].

  For `tau = 0` this is the usual `F'F / sigma^2`. For large `tau` a single cell carries no information about
  its own rate level, however many check-ups it gets; rate parameters are then learned only from differences
  between cells. `tau` and `sigma` come from the mixed fit of the saturated mean structure.
- **Information of a design:** `M(w) = M0 + N sum_c w_c M_c`, linear in `w`. `M0` is the pilot information.
- **Criterion:** `Psi(w) = tr(M(w)^-1 W)` with `W = L L'` chosen on purpose:
  - the paper's parameter-individual target: `L` has one unit column per targeted parameter;
  - a predictive target: `W` is the average over a use distribution of `c c'`, with `c` the gradient of log
    predicted fade at a use condition and horizon.
- **Detectability:** the maintained model is augmented by one discrepancy parameter `gamma` (an extra term it
  lacks). `M_aug(w)` is the information of the augmented model, and the design must keep at least `kappa` of
  information about `gamma`.

## 2. The program

    minimize    sum_k u_k
    subject to  [ M(w)   L_k ]
                [ L_k'   u_k ]  >= 0        for each column L_k of L     (so u_k >= L_k' M(w)^-1 L_k)
                M_aug(w) - kappa E_gamma >= 0                              (detectability)
                sum_c w_c = 1,  w >= 0

`>= 0` means positive semidefinite; `E_gamma` selects the discrepancy parameter. Everything is linear in
`(w, u)`, so this is a semidefinite program. Averaging over prior draws of theta (Bayesian) or taking the worst
case over a finite set (maximin) keeps it one.

## 3. What is solved, in order

1. `kappa = 0`: the optimal design for the chosen target. (The cross-check against the softmax optimizer has
   not been run yet.)
2. The largest achievable `kappa`, by maximizing it subject to the same constraints.
3. A sweep `kappa = rho * kappa_max`, `rho` from 0 to 0.9. The price of insurance is `Psi(rho) / Psi(0)`.
4. Rounding to `N` whole cells (Pukelsheim), scored with the same criterion.
5. The designs actually run in stage 2 (grid and pi-OED), scored with the same criterion.

Numerical note: parameters differ in scale by orders of magnitude, so every matrix is rescaled to unit diagonal
before it reaches the solver, and the objective is normalized by its value at the uniform design.

## 4. Results (Julia, 2026-12-17; `results/c3/`, logs in `results/logs/step3..4`)

sigma and tau from the mixed fit of the saturated mean structure: storage 0.0023 and 0.035, cycling 0.0033 and
0.089. Every solve returned OPTIMAL. The Dec 17 version of this section quoted a Python check at tau = 0.05; it
is superseded.

**Storage, 12 new cells, target theta0.** Criterion: variance of theta0, pilot information included.

| Design | SD(theta0) | Variance relative to optimum |
| --- | --- | --- |
| Optimum under cluster-level information: 89% at 10 degC / 80%, 11% at 45 degC / 80% | 81.4 | 1.00 |
| Optimum under naive information (94% at 17.5 degC / 80%, 6% at 45 degC / 80%), scored with cluster-level information | 86.4 | 1.13 |
| Realized stage-2 pi-OED (12 cells at 23 degC / 80%) | 104.0 | 1.63 |
| Realized stage-2 grid (9 cells) | 117.1 | 2.07 |

Rounded to whole cells (11 + 1) the optimum costs 0.14%. Predicted SD ratio pi-OED / grid: 0.89.

**Cycling, 36 new cells, target = charge- and discharge-rate exponents.** Criterion: sum of the two variances.

| Design | Variance relative to optimum |
| --- | --- |
| Optimum under cluster-level information (8 conditions) | 1.00 |
| Optimum under naive information, scored with cluster-level information | 1.17 |
| Realized stage-2 pi-OED | 4.03 |
| Realized stage-2 cLH | 6.12 |

**Price of insurance, `Psi(rho) / Psi(0)`.**

| Target | Arm | rho <= 0.3 | 0.5 | 0.7 | 0.9 |
| --- | --- | --- | --- | --- | --- |
| Paper's target | Storage | 1.000 | 1.003 | 1.236 | 1.906 |
| Paper's target | Cycling | 1.000 | 1.000 | 1.001 | 1.005 |
| Predictive | Storage | 1.000 | 1.000 | 1.036 | 1.195 |
| Predictive | Cycling | 1.000 | 1.000 | 1.000 | 1.023 |

The detectability floor is nearly free until it is tight. For storage at rho = 0.9 it costs a factor 1.9 in
variance and spreads the design over four conditions; for cycling it never costs more than 0.5% for the paper's
target.

Not done yet: averaging over prior draws or a worst case over the pilot confidence region (the program is
solved at the pilot estimate); the certificate of `MIHAI/oed_formulation.tex` Eq. (cert).

## 5. Open choices

- The use distribution for the predictive target (code default: uniform over the candidate grid, horizon at
  the end of the check-up schedule, relative fade).
- The discrepancy term (code default: quadratic SoC for storage; charge-rate x temperature for cycling).
- Whether the check-up schedule should be a design variable, given that extra check-ups on a cell add little
  information about rate parameters.
