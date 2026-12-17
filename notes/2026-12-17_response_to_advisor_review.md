# Response to the advisor review in `MIHAI/` (2026-12-17)

Point-by-point status against `MIHAI/NATHAN-WORK-AND-SOUNDNESS.md` §5 and the five steps at the end of
`MIHAI/oed_formulation.tex`. Numbers marked (Python) come from the cross-check scripts in `src/checks/`, run
on `data/processed/capacity_rpt.parquet`; the Julia scripts named beside them compute the same quantities and
should be run to confirm.

## Summary

1. The reproduction gap on the storage (calendar) arm was a data-convention error on my side, not a cell-count
   problem and not a parameter-labelling problem. It is fixed.
2. Whether the storage arm's optimal design "worked" depends on the uncertainty method. It works under Fisher,
   residual resampling and the cluster-robust sandwich; it shows no gain under within-condition cell
   resampling, and none is predicted once the cell random effect is carried into the information matrix.
3. The cycling table is still not reproduced.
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

**Point estimates, entry-test reference, free amplitude, no outlier removal (Python; Julia: `reproduce_tables.jl`).**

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

**The size of the gain depends on the uncertainty method (Python; Julia: `reproduce_tables.jl`).**
SD of theta0, B = 600:

| Method | Case 1 | Case 2 | Case 3 | Case 3 / Case 2 |
| --- | --- | --- | --- | --- |
| Published "blockwise bootstrap" | 103.6 | 89.0 | 63.8 | 0.717 |
| Fisher | 207.8 | 86.1 | 68.3 | 0.793 |
| Residual bootstrap (rows iid) | 173.9 | 83.2 | 64.8 | 0.778 |
| Row bootstrap | 161.7 | 109.9 | 67.2 | 0.612 |
| Cluster-robust sandwich (cells) | 168.9 | 216.9 | 114.3 | 0.527 |
| Cell bootstrap, pooled | 206.9 | 319.6 | 147.0 | 0.460 |
| Cell bootstrap, within condition | 75.9 | 84.7 | 87.8 | 1.036 |

The published Case 2 and Case 3 values sit on the Fisher and residual-bootstrap rows, i.e. on methods that
treat rows as independent. The earlier figure of 1.46 was the within-condition cell bootstrap under the wrong
reference. Two readings, to discuss:

- Methods that let condition-level misfit enter the variance (sandwich, pooled cells) give error bars about
  twice the published ones and a larger gain.
- The within-condition cell bootstrap, which holds the conditions fixed, gives no gain. It measures only
  cell-to-cell variability, and twelve more cells at one condition do not reduce the between-condition
  uncertainty that drives theta0.

## Step 2 of the formulation: carry the random effect into the design: done, and it matters

`CalendarModel.cell_information` implements Eq. (Mcell); `fim_cluster` sums it over cells; `design_sdp.jl`
uses it for every candidate. D4 is computed in `diagnostics_s1.jl`.

Storage arm, tau = 0.05 (moment estimate from the saturated mean structure; the Julia script uses the mixed
fit), 12 new cells (Python):

| Design | SD(theta0), naive information | SD(theta0), cluster-level information |
| --- | --- | --- |
| S1 alone | 160 | 183 |
| S1 + realized S2a grid | 94.1 | 120.2 |
| S1 + realized S2b pi-OED | 63.9 | 121.6 |
| S1 + optimum for that information | 56.4 (94% at 17.5 degC / 80%) | 87.6 (81% at 10 degC / 80%, 19% at 45 degC / 80%) |

- Under naive information the realized designs are predicted at 94.1 and 63.9, against the published 89.0 and
  63.8. The published numbers are, to within a few percent, what the row-independent Fisher matrix predicts.
- Under cluster-level information the predicted gain of the pi-OED arm over the grid disappears (121.6 vs
  120.2), in line with the within-condition cell bootstrap above.
- The design that is optimal under naive information costs 31% in the cluster-level criterion; the cluster-level
  optimum moves cells to the temperature extremes, i.e. toward between-cell contrasts.
- D4 for theta0 on S1 is 0.77 at tau = 0.05; it will be smaller at the larger tau of the non-saturated fit.

This is the mechanism proposed in the formulation note ("may by itself explain the calendar/cycle split"),
with one difference in direction: it does not explain why the cycle arm failed so much as question whether the
storage arm succeeded.

## §5.2-5.3 Cycle parameterization: partly clarified, not reproduced

Entry-test reference, total loss, free amplitude (Python; Julia: `reproduce_tables.jl`):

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

Next step is to ask the authors (draft below).

## §5.4 Profile likelihood: addressed in code

`profile_ci` takes `n_eff`; `interval_table` reports the row-count profile and a cell-count profile
(`profilecell`), so the coverage grid shows both. The Expected Results sentence in the proposal predicting that
profile likelihood holds should be removed until the grid is run.

## §5.5 D1 scaling: addressed in code

`diagnostics_s1.jl` now reports, beside the |theta|-scaled spectrum, the correlation-coordinate spectrum
(columns scaled by the Fisher SD) and the variance inflation factor C_jj M_jj per parameter. Both are invariant
to rescaling and, to first order, to theta -> 1/theta. To be run.

## §5.6-5.7 Prose numbers: fixed in `PROJECT_BRIEF.md`

"About 50%" is replaced by the actual range (0.47-0.75 for five of the six rate parameters, 0.93 for the
sixth, 1.00 for the time exponent, mean 0.71). The misspecified-scenario coverage is no longer quoted in the brief. Proposal Table 7 (95 replicates)
still needs replacing with the 500-replicate CSV.

## §5.8 Pre-registration: file written, not yet committed as a tag

`prereg/thresholds_2026-12-17.md`.

## §5.9 and question 7: C3 as one convex program

`julia/scripts/design_sdp.jl` solves Eq. (main) with JuMP + SCS: cluster-level information, criterion
tr(M^-1 W) for the paper's target and for a predictive target, detectability floor swept as a fraction of its
maximum, Pukelsheim rounding. The softmax optimizer in `Designs.jl` is kept only as a cross-check. A Python
(cvxpy) version of the storage arm solves and gives the designs in the table above. No integer program.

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
