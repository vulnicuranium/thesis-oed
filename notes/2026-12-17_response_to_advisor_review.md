# Response to the advisor review in `MIHAI/` (2026-12-17)

Point-by-point status against `MIHAI/NATHAN-WORK-AND-SOUNDNESS.md` §5 and the five steps at the end of
`MIHAI/oed_formulation.tex`. Updated 2026-12-18: every number is now from the Julia runs of 2026-12-17
(`results/` and `results/logs/step1..4`), unless marked (Python), which means a cross-check script in
`src/checks/`. An earlier version of this file quoted Python numbers at tau = 0.05; they are superseded.

## Summary

1. The reproduction gap on the storage (calendar) arm was a data-convention error on my side, not a cell-count
   problem and not a parameter-labelling problem. It is fixed.
2. Whether the storage arm's optimal design "worked" depends on the uncertainty method. The ratio of the
   theta0 error bars (pi-OED arm over grid arm; published 0.72) is 0.79 under Fisher, 0.73 under residual
   resampling, 0.53 and 0.52 under the cluster-robust sandwich and the wild cluster bootstrap, 0.42 under
   pooled cell resampling, and 1.14 (no gain) under within-condition cell resampling. With the cell random
   effect carried into the information matrix the predicted ratio is 0.89.
3. The cycling table is still not reproduced. On the exponent scale the pi-OED arm reduced the SD of both
   targeted rate exponents under all six methods (Case 3 / Case 2 between 0.51 and 0.82); the published
   blow-up is in the reciprocals.
4. The design code is re-posed as the semidefinite program of `oed_formulation.tex` Eq. (main), with
   cluster-level per-cell information and a detectability sweep.

## §5.1 The reproduction does not reproduce: resolved for the storage arm

**Cause.** The paper measures capacity loss from the entry test at t = 0 (its virtual schedule is
t = 0, 35, 63, ... days, which is the entry test followed by the check-up schedule). My loader measured loss
from the first regular check-up (day 35 to 89) and dropped that row. The entry test reads 0.8% above the first
check-up on average, which is comparable to the total loss at the mild conditions.

**Cell counts are not the cause.** The review suggests the paper used 66, 84 and 90 cells. The paper states
33 channels in stage 1 (11 test points x 3). The dataset holds 66 stage-1 storage cells, of which 33 have
regular check-ups and 33 have only an entry and a final test at the same 11 conditions. With the SoC <= 0.8
restriction the paper applies, that leaves 24 cells (8 conditions) in Case 1, 33 in Case 2 and 36 in Case 3,
which is what my fits use. The four pi-OED test points are four replicates of one condition (23 degC, 80%),
12 cells with check-ups.

**Point estimates, entry-test reference, free amplitude, no outlier removal (`reproduce_tables.jl`).**

| Case | theta0 published | theta0 mine | theta1 published | theta1 mine | theta2 published | theta2 mine |
| --- | --- | --- | --- | --- | --- | --- |
| 1 (S1) | 4894 | 4460 | 0.840 | 0.832 | 0.580 | 0.595 |
| 2 (S1+S2a) | 3701 | 3097 | 0.800 | 0.773 | 0.610 | 0.606 |
| 3 (S1+S2b) | 3941 | 3727 | 0.820 | 0.796 | 0.580 | 0.582 |

theta1 and theta2 match; theta0 is 5-16% low with the same ordering across cases. Fisher relative SD of
theta0 on S1: 4.66% (paper 4.46%). The remaining gap is plausibly the fixed amplitude (Palm et al. 2022 fix it
as (1 - EOL_C) / t_end^z; the 2026 paper does not give its constants) and the outlier removal.

The SoC exponent is reciprocal, as printed in Eq. (18): my 1/p1 = 0.832 against the published 0.840. The
review's reading that theta1 is a direct exponent came from the cycle fit under the old reference.

**The size of the gain depends on the uncertainty method (`reproduce_tables.jl`, `results/repro/`).**
SD of theta0, B = 1000:

| Method | Case 1 | Case 2 | Case 3 | Case 3 / Case 2 |
| --- | --- | --- | --- | --- |
| Published "blockwise bootstrap" | 103.6 | 89.0 | 63.8 | 0.717 |
| Fisher | 207.8 | 86.1 | 68.3 | 0.793 |
| Residual bootstrap (rows iid) | 213.2 | 88.3 | 64.3 | 0.728 |
| Cluster-robust sandwich (cells) | 170.7 | 218.5 | 115.1 | 0.527 |
| Wild cluster bootstrap (cells) | 167.2 | 213.7 | 111.4 | 0.521 |
| Cell bootstrap, pooled | 4333.4 | 325.1 | 136.4 | 0.419 |
| Cell bootstrap, within condition | 74.2 | 85.1 | 97.4 | 1.144 |

The published Case 2 and Case 3 values sit on the Fisher and residual-bootstrap rows, i.e. on methods that
treat rows as independent. The earlier figure of 1.46 was the within-condition cell bootstrap under the wrong
reference. The pooled cell bootstrap is unstable in Case 1 (24 cells): some draws lose a temperature level.
The Python cross-check (B = 600) gives the same ratios to within 0.11 (Fisher 0.793, residual 0.778, sandwich
0.527, pooled 0.460, within-condition 1.036). Two readings, to discuss:

- Methods that let condition-level misfit enter the variance (sandwich, wild, pooled cells) give error bars
  about twice the published ones and a larger gain.
- The within-condition cell bootstrap, which holds the conditions fixed, gives no gain. It measures only
  cell-to-cell variability, and twelve more cells at one condition do not reduce the between-condition
  uncertainty that drives theta0.

## Step 2 of the formulation: carry the random effect into the design: done, and it matters

`CalendarModel.cell_information` implements Eq. (Mcell); `fim_cluster` sums it over cells; `design_sdp.jl`
uses it for every candidate. D4 is computed in `diagnostics_s1.jl`. sigma and tau come from the mixed fit of
the saturated mean structure, as the formulation note asks.

**D4 for the targeted parameters (`results/c1/d4_cluster_ratio.csv`).**

| Arm | sigma | tau (saturated mean) | D4 of the target | tau (own model) | D4 of the target |
| --- | --- | --- | --- | --- | --- |
| Storage, theta0 | 0.0023 | 0.035 | 0.89 | 0.036 | 0.90 |
| Cycling, charge-rate exponent | 0.0033 | 0.089 | 0.061 | 0.212 | 0.013 |
| Cycling, discharge-rate exponent | 0.0033 | 0.089 | 0.050 | 0.212 | 0.010 |

The naive information overstates what is known about the storage target by about 12% and about the cycling
targets by a factor of 16 to 20 (80 to 100 at the larger tau).

**Storage arm, 12 new cells, target theta0 (`design_sdp.jl calendar`, `results/c3/calendar_sdp_sweep.csv`).**
Criterion is the variance of theta0 under cluster-level information, pilot (S1) information included.

| Design | Var(theta0) | SD(theta0) | Relative to optimum |
| --- | --- | --- | --- |
| Optimum: 89% at 10 degC / 80%, 11% at 45 degC / 80% | 6632 | 81.4 | 1.00 |
| Optimum under naive information (94% at 17.5 degC / 80%, 6% at 45 degC / 80%) | 7473 | 86.4 | 1.13 |
| Realized S2b pi-OED (12 cells at 23 degC / 80%) | 10809 | 104.0 | 1.63 |
| Realized S2a grid (9 cells) | 13724 | 117.1 | 2.07 |

- Predicted SD ratio of the pi-OED arm over the grid is 0.89 (published: 0.72). Part of it is 12 cells
  against 9.
- The design that is optimal under naive information costs 13% in the cluster-level criterion (22% for the
  predictive target); the cluster-level optimum moves the cold point from 17.5 degC to 10 degC and puts more
  weight at 45 degC, i.e. toward between-cell contrasts.
- Rounding the optimum to whole cells (11 + 1) costs 0.14%.
- Under naive information the realized designs are predicted at SD 94.1 (grid) and 63.9 (pi-OED), against
  the published 89.0 and 63.8 (Python, `src/checks/sdp_check.py`). The published numbers are, to within a few
  percent, what the row-independent Fisher matrix predicts.

**Cycling arm, 36 new cells, target = both rate exponents (`design_sdp.jl cycle`).** Criterion is the sum of
the two variances.

| Design | Criterion | Relative to optimum |
| --- | --- | --- |
| Optimum (8 conditions) | 1.00e-4 | 1.00 |
| Optimum under naive information | 1.18e-4 | 1.17 |
| Realized S2b pi-OED (36 cells) | 4.04e-4 | 4.03 |
| Realized S2a cLH (36 cells) | 6.13e-4 | 6.12 |

The model predicts that the pi-OED arm beats the control on the exponent scale (SD ratio about 0.81), which
is what the refits show (see the cycle section below).

This is the mechanism proposed in the formulation note ("may by itself explain the calendar/cycle split").
What it gives so far: D4 separates the two arms by more than an order of magnitude, the predicted storage gain
is smaller than published (0.89 against 0.72), and both realized designs are far from the cluster-level
optimum.

## §5.2-5.3 Cycle parameterization: partly clarified, not reproduced

Entry-test reference, total loss, free amplitude (`reproduce_tables.jl`):

| Case | theta0 pub / mine | SoC: 1/theta1 pub / mine | Cch: 1/theta2 pub / e mine | Cdch: 1/theta3 pub / e mine | DoD: theta4 pub / e mine | theta5 pub / mine |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 1318 / 2896 | 1.064 / 1.044 | 0.052 / -0.024 | -0.078 / -0.089 | 2.07 / 0.096 | 0.60 / 0.600 |
| 2 | 1537 / 2822 | 0.813 / 1.012 | 0.105 / -0.064 | -0.046 / -0.081 | 2.50 / 0.091 | 0.52 / 0.592 |
| 3 | 1115 / 3266 | 1.149 / 1.141 | 0.071 / 0.090 | -0.0035 / -0.033 | 1.50 / 0.170 | 0.51 / 0.568 |

- theta5 and the SoC exponent (reciprocal, as printed) match in Cases 1 and 3.
- The discharge-rate exponent is consistent with the reciprocal reading in Case 1. The charge-rate exponent is
  near zero with a relative SD near 80%, so its sign is not determined.
- theta0 is off by a factor of two and the DoD exponent by more, under either reading. Subtracting a calendar
  component (Eq. 17) moves theta0 toward the published value (1800-2500) but breaks the other exponents;
  trimming residuals beyond 3 robust SDs brings RMSE from 0.0100 to 0.0058 (paper 0.0042) without fixing
  theta0. Neither is a reproduction.
- What is robust across every variant tried: the charge- and discharge-rate exponents are within 0.1 of zero
  when total loss is fitted. A reciprocal parameter 1/e is then unbounded, so the published SD blow-up for
  theta3 (2.7 -> 399.6) is at least partly a parameterization effect, as the review suspects.
- SD of the fitted exponents, Case 2 -> Case 3 (`results/repro/sd_by_method_cycle.csv`): charge rate
  0.0258 -> 0.0147 (within-condition cell bootstrap), 0.0456 -> 0.0325 (sandwich); discharge rate
  0.0292 -> 0.0150 and 0.0446 -> 0.0249. The ratio is between 0.51 and 0.82 across the six methods, so on the
  exponent scale the pi-OED arm reduced both target SDs. The SD of the reciprocal has no stable value: in a
  400-draw within-condition bootstrap (Python) it is 866 -> 88 for the discharge rate and 28 -> 2 for the
  charge rate, set by the few draws near zero.

Next step is to ask the authors (draft below).

## §5.4 Profile likelihood: addressed in code

`profile_ci` takes `n_eff`; `interval_table` reports the row-count profile and a cell-count profile
(`profilecell`), so the coverage grid shows both. The Expected Results sentence in the proposal predicting that
profile likelihood holds should be removed until the grid is run.

## §5.5 D1 scaling: addressed in code

`diagnostics_s1.jl` now reports, beside the |theta|-scaled spectrum, the correlation-coordinate spectrum
(columns scaled by the Fisher SD) and the variance inflation factor C_jj M_jj per parameter. Both are invariant
to rescaling and, to first order, to theta -> 1/theta.

Run on 2026-12-17 (`results/c1/d1_parameters.csv`). The Dec 4 contrast (0.98% against 99.81% of the target's
variance along the sloppiest direction) did not survive: under the entry-test convention the |theta|-scaled
shares are 99.2% (storage theta0) against 99.99% and 5.4% (cycling charge and discharge rate), and the scale-free
inflation factor is 21.8 for the storage target against 2.2 and 1.9 for the cycling targets. Sloppiness
log10(lmax/lmin): 2.60 (storage) and 5.35 (cycling) in |theta| coordinates, 1.96 and 1.69 in correlation
coordinates. D1 is therefore restated as the cluster-level relative SD of the target (Fisher relative SD
divided by sqrt(D4)): 4.9% for storage against 318% and 68% for cycling. See `prereg/thresholds_2026-12-17.md`.

## §5.6-5.7 Prose numbers: fixed in `PROJECT_BRIEF.md`

"About 50%" is replaced by the actual range (0.47-0.75 for five of the six rate parameters, 0.93 for the
sixth, 1.00 for the time exponent, mean 0.71). The misspecified-scenario coverage is no longer quoted in the brief. Proposal Table 7 (95 replicates)
still needs replacing with the 500-replicate CSV.

## §5.8 Pre-registration: file committed (a593b24), not yet tagged

`prereg/thresholds_2026-12-17.md`. The cut-offs were set after seeing this study, so on the Stroebl data they
describe; the tag has to exist before Severson/MATR or Sandia is opened.

## §5.9 and question 7: C3 as one convex program

`julia/scripts/design_sdp.jl` solves Eq. (main) with JuMP + SCS: cluster-level information, criterion
tr(M^-1 W) for the paper's target and for a predictive target, detectability floor swept as a fraction of its
maximum, Pukelsheim rounding. Both arms were run on 2026-12-17; every solve returned OPTIMAL. No integer program.

Price of insurance, Psi(rho) / Psi(0), for the paper's target:

| rho (share of the largest detectability level) | 0 to 0.3 | 0.5 | 0.7 | 0.9 |
| --- | --- | --- | --- | --- |
| Storage | 1.000 | 1.003 | 1.236 | 1.906 |
| Cycling | 1.000 | 1.000 | 1.001 | 1.005 |

For the predictive target the price is 1.036 at 0.7 and 1.195 at 0.9 (storage), 1.023 at 0.9 (cycling).

Not done yet: the cross-check against the softmax optimizer at kappa = 0 (`design_optimizer.jl` has not been
run); the program is solved at the pilot estimate only, without the average over prior draws or the worst case
over the pilot confidence region; the certificate, Eq. (cert), has not been evaluated.

## Still open from the review

- Coverage grid with the sandwich, the wild cluster bootstrap-t and the cell-count profile interval
  (`coverage_grid.jl`; code ready, not run).
- Coverage of predictions, beside coverage of the pseudo-true parameter, for at least one misspecified scenario.
- D1 and D2 as two factors of one product (Eq. (drift)), and D2 as a feasible set for the design rather than a
  go/no-go test on the model.
- One knee-type model form in the discrepancy family.
- Proposal Table 7 (95 replicates) replaced by the 500-replicate CSV.

## Proposal edits that follow

- §7.5-7.6: state the entry-test convention; replace Table 7 with the 500-replicate results.
- §6.3 hypothesis (i): the 4-sigma shift and the gain are both sensitive to the resampling scheme; say which
  scheme reproduces the published numbers.
- §6.4: replace the three separate robust-design formulations with the single program and the kappa sweep.
- §8 Expected results: remove the profile-likelihood prediction; restate C1 as "consistent on one study".
- Add D4 to the diagnostics list.

## Open choices that are mine to make (from the formulation note)

- Use distribution for the predictive criterion. Current default in code: uniform over the candidate grid,
  horizon at the end of the check-up schedule, relative fade.
- Discrepancy class. Current default: one extra term per arm (quadratic SoC for storage; charge-rate x
  temperature for cycling).
- Whether the check-up schedule becomes a design variable. Not implemented.

## Draft email to the authors

Subject: Question on parameterization and bootstrap in your J. Energy Storage 2026 OED paper

Dear Dr. Stroebl, dear Prof. Palm,

I am an undergraduate at the University of Chicago writing a statistics honors thesis, advised by Mihai
Anitescu, that builds on your multi-stage aging dataset and your 2026 paper. Thank you for publishing both. I
am trying to reproduce Tables D.2 and D.3 and have four questions.

1. Constants in Eqs. (18) and (21): which values of EOL_C, T_ref, SoC_ref, t_ref, C_ch,ref, C_dch,ref,
   DoD_ref and FEC_ref did you use, and is the amplitude fixed at (1 - EOL_C) as in Palm et al. (2022)?
2. Exponents in Eq. (21): are theta_2, theta_3 and theta_4 applied directly as printed, or as reciprocals like
   theta_1? My fitted C-rate exponents are near zero, close to the reciprocals of your values.
3. Blockwise bootstrap: what is one block (a cell, a test point, or one check-up across cells), and is the
   resampling stratified by test point?
4. Cycle model: is a calendar-aging contribution subtracted before fitting Eq. (21), and could you share the
   list of the 48 excluded data points?

With the entry test as the capacity reference I recover theta_1 and theta_2 of Table D.2 closely and theta_0
within about 10%. I would be glad to share my code.

Best regards,
Nathan Hu
