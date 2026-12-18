# The five decisions in `thesis_update_261218.pptx` (slide 27): alternatives and a recommendation

Written 2026-12-18 against commit `d447717`. Numbers are from `results/` and from
`notes/2026-12-17_response_to_advisor_review.md`. Where a number was recomputed here rather than copied, it says so.

Each decision gives the question, the alternatives, the recommendation, and the reason for it.

**In brief:**

| # | Decision | Recommendation | Same as Nathan's lean? |
|---|---|---|---|
| 1 | Reference uncertainty method | CR2 sandwich for the SE, wild cluster bootstrap-t for the interval; mixed model as secondary | Yes, with the small-sample corrections named |
| 2 | Framing of RQ1 | Keep the prediction question, but measure the outcome with the per-cell, invariant yardstick | Partly. Reframe the outcome, not the question |
| 3 | Model-error class for the certificate | Finite family, with each member's size calibrated from pilot lack-of-fit | Yes, plus calibration |
| 4 | Use distribution for the predictive criterion | One stated application as primary, with sensitivity to the horizon and to a worst-case criterion | Yes, plus the horizon |
| 5 | Cycling reproduction | Send the email now, time-box further digging, keep the reciprocal claim as a lead | Yes, with a caveat on what the published table can show |

---

## 1. Which uncertainty method is the reference?

**Question.** There are about 30 cells (clusters), 3 per condition (stratum), and a model known to be somewhat wrong.
The methods disagree by a factor of two on the storage gain: the sandwich and the wild bootstrap give 0.52, the
within-condition cell bootstrap gives 1.14, and the paper gives 0.72.

**What the reference has to estimate.** When the model is wrong, the estimate converges to a pseudo-true parameter,
the best fit within the model (White 1982). The reference must give the sampling variance of the estimate around
that pseudo-true value. It also has to work with a small number of clusters.

**Alternatives.**

| Method | What it gets right | Why it fails as the reference |
|---|---|---|
| (a) Fisher, or residual bootstrap (rows independent) | Cheap; what the paper effectively reports | Ignores within-cell correlation. D4 says it overstates information by 12% (storage) and by 16–20× (cycling). Coverage 47–75% for five of six rate parameters |
| (b) Mixed model, one random effect per cell, model-based SE | Efficient; 89–94% coverage when the model is right | Its variance assumes the mean model is correct, which is exactly what is in doubt. Coverage falls to 70–100% when the model is wrong |
| (c) Cell bootstrap within condition | Respects the design: conditions are fixed by the experimenter | With 3 cells per stratum there are only 10 distinct resamples per stratum, and the bootstrap variance is biased down by (n−1)/n = 2/3. Holding conditions fixed also removes the condition-level misfit, which is a real source of error under a wrong model. This is why it shows no gain (1.14) |
| (d) Cell bootstrap, pooled | No model assumption | Unstable at this size: draws lose a whole temperature level. SD of θ₀ in Case 1 is 4333 against 75–213 for every other method |
| (e) Cluster-robust sandwich (CR1) + wild cluster bootstrap | Consistent for the variance around the pseudo-true parameter without a correct mean model; built for clustering | CR1 is biased down with few clusters. The wild bootstrap needs the bootstrap-t form, not the SD of refits, to gain accuracy |
| (f) Same as (e), with small-sample corrections | CR2 (Bell–McCaffrey 2002) removes most of the few-cluster bias. Wild cluster bootstrap-t (Cameron, Gelbach and Miller 2008), with Webb six-point weights since G ≈ 30, gives intervals with close to nominal coverage at 20–50 clusters | Needs the coverage grid to confirm on this design; more refits |

**Recommendation: (f), with (b) reported beside it.**
- **The reference:** CR2 sandwich for the standard error, and wild cluster bootstrap-t with Webb weights for the interval.
- **Beside it:** the mixed-model SE as the efficient answer if the model were right. The gap between (f) and (b) is itself a diagnostic of misspecification.
- **Kept as sensitivity only:** (c) and (d).

**Why.** Only sandwich-type methods target the right quantity, the variance around the pseudo-true parameter,
without assuming the model. The CR2 correction and the bootstrap-t are the standard fixes for having only about 30
clusters. The coverage grid that Nathan already has ready (`coverage_grid.jl`) is the right test, and it should be
run before the choice is written into the thesis.

**One thing to explain before adopting it.** The sandwich SD of θ₀ *rises* from 171 to 219 when the 9 grid cells
are added (Case 1 → Case 2), and the within-condition bootstrap SD rises at each step: 74 → 85 → 97. A variance that
grows with more data is what a sandwich does when the new conditions add misfit, so it is probably correct. But the
thesis has to show that this is the cause.

**Whatever is chosen, keep the full six-method table in the thesis.** The paper did not specify its method, and the
table is itself a finding.

---

## 2. Keep the prediction framing of RQ1, or make the yardstick the result?

**Question.** RQ1 asks whether pilot data can predict the storage success and the cycling failure. The re-analysis
weakens both labels:
- the storage "success" ranges from 0.42 to 1.14 depending on the method;
- the cycling "failure" is on a reciprocal scale.

**Alternatives.**

- **(a) Keep RQ1 as written.** Predict the published labels.
  - Against: the thesis would validate diagnostics on two labels that the thesis itself shows are not robust. With
    only two cases, that is not a test.
- **(b) Reframe fully (Nathan's lean).** "The verdict depends on the uncertainty method, the parameterization and the
  clustering; the contribution is an invariant per-cell yardstick and its certificate."
  - For: true, and well supported.
  - Against: the headline becomes a negative result about someone else's paper. The question is no longer one that
    the thesis answers yes or no.
- **(c) Keep the question, change how the outcome is measured.** "With the outcome measured per cell on a target
  that does not depend on the parameterization, can pilot data predict whether the optimal design beats the control?"
  - The yardstick becomes the means to answer the question, not the answer itself.
  - It is already partly answered. The per-cell SDP, run on pilot data only, predicts an SD ratio of 0.89 (storage)
    and 0.81 (cycling) for the OED arm over the control. The realized ratios on the exponent scale are 0.52–0.79
    (storage, excluding the within-condition bootstrap) and 0.51–0.82 (cycling).

**Recommendation: (c).**

**Why.**
- It keeps a question with an answer, which is what a committee will look for.
- It makes the yardstick finding necessary rather than the whole story.
- It is falsifiable on the Severson/MATR and Sandia data, using the tagged thresholds.
- Nathan's reframing in (b) becomes the explanation of *why* the published labels mislead, which belongs in Section 3.

**Caveat to state in the thesis:** the cycling half rests on his own fit, which does not reproduce Table D.3.

**Related point to put to him.** Twelve cells against nine alone gives an SD ratio of √(9/12) = 0.866, and the
predicted storage ratio is 0.89 (√(10809/13724) = 0.887, recomputed). So at equal budget, the OED placement may add
nothing over the grid for storage. This is indicative only, because the pilot information enters both designs.
The equal-budget comparison, which his slide 26 lists as missing, is what settles it, and it should be done before
the storage result is described as a gain from the design.

---

## 3. Certificate over model error: a finite family, or a function ball?

**Question.** The certificate has to hold for every model in some class of alternatives. Which class?

**Alternatives.**

- **(a) Finite family of named alternative forms.** For example quadratic SoC, a knee term, and charge-rate × temperature.
  - The worst case is the maximum of a few evaluations, so it stays an SDP.
  - Each member can be interpreted.
  - Against: it certifies only against the alternatives that are named.
- **(b) Function ball.** The discrepancy δ(x) lies in a reproducing-kernel space with ‖δ‖ ≤ ρ (Kennedy–O'Hagan style).
  - Under linearization the bias of the estimand is linear in δ, so the worst case over the ball has a closed form:
    ρ times a norm involving the kernel. The certificate therefore stays tractable.
  - Against: it needs a kernel and a radius ρ. Neither is determined by 33 cells, and the certificate's verdict will
    mostly reflect those two choices.
- **(c) Ball on condition-level means only.** Bound the discrepancy at each tested condition by what the saturated
  fit allows.
  - For: calibrated directly from data Nathan already has.
  - Against: says nothing about the new, untested conditions, which is where the design puts its cells.

**Recommendation: (a), with each member's size calibrated from the pilot.**
- Add the knee form.
- Set each alternative's coefficient to the value that explains the pilot lack-of-fit, meaning the residual sum of
  squares of the maintained model minus that of the saturated model.
- Mention (b) as an extension in one remark, with the closed form.

**Why.**
- An honors thesis needs a certificate it can compute and explain.
- The calibration turns "a finite family" from an arbitrary list into "the misfit actually seen, extrapolated by
  each named mechanism".
- The function ball moves the hard choices into the kernel and the radius, which this data cannot settle.

---

## 4. Use distribution for the predictive criterion

**Question.** The predictive target averages prediction error over the conditions and the horizon of intended use.
There is no stated application. Which distribution?

**Alternatives.**

- **(a) Uniform over the candidate grid (current default).**
  - Against: it weights the design space, not the use space. The 45 °C corner counts as much as room temperature.
- **(b) One stated application.**
  - Examples: stationary storage at about 25 °C, SoC 50–90%, horizon at a stated service life; or an EV-type
    calendar profile. Cite a source for it.
  - For: defensible, and it is the reason anyone would want a predictive criterion.
  - Against: the horizon extrapolates in time beyond the check-up data.
- **(c) Worst case over a use region instead of an average** (G-optimal-type).
  - For: no weights to choose.
  - Against: driven by the most extreme condition, and slower to solve.
- **(d) Several distributions, with none primary.**
  - Against: a sensitivity table with no reference point invites "which one should I believe?"

**Recommendation: (b) as primary, reported with (a) and (c) as sensitivities, and with a horizon sweep:**
end of the check-up schedule, twice that, and end of life.

**Why.**
- This criterion is the invariant yardstick of decision 2, so its choice has to be argued, and a cited application
  can be argued.
- The horizon matters most. The prediction gradient grows with the horizon through the time exponent, so the horizon
  will move the optimal design more than the condition weights will. That should be shown, not assumed.

**On making the check-up schedule a design variable: do not.** His per-cell information shows that extra check-ups
on one cell add little about the rate parameters, so it would add work for little.

---

## 5. Cycling table: stop and document, or keep digging?

**Question.** Table D.3 cannot be reproduced without constants the paper omits. θ₀ is off by 1.8–2.9×, and the rate
exponents are near zero under every variant he tried.

**Alternatives.**

- **(a) Send the email now, document, move on.**
- **(b) Keep digging:** search over the reference constants, the outlier list and calendar-subtraction variants.
- **(c) Drop the cycling reproduction and use only his own fit.**

**Recommendation: (a), with a time box.**
- Send the email now. With the holidays, a reply is unlikely before January.
- Allow at most one more working day of variants, and only those the email's four questions would not settle.
- Then write Section 3.13 as "not reproduced, these are the differences, this is what was asked".

**Why.** Every further variant is a guess at the authors' constants, and the email gets them directly.

**Caveat on the reciprocal claim.** The claim that the cycling failure is in the reciprocals cannot be shown from the
published table alone. Mapping the published SDs to the exponent scale with the delta method (SD(e) ≈ SD(θ)/θ²,
recomputed here) is valid only where SD(θ) is well below |θ|. That fails in 4 of the 6 cases: SD/|θ| is 3.02, 2.70,
1.50 and 1.40. In the two cases where the delta method is valid, the implied exponent SDs are 0.023 (charge, Case 2)
and 0.017 (discharge, Case 1), and there is no valid pair to compare across cases.

So the claim rests on his own fit, and it stays a lead, as his draft already says in §1.4, until the authors confirm
the parameterization (question 2 of the email).

**Before sending:** the email names Mihai as advisor, so Mihai should read it first. It is at the end of
`notes/2026-12-17_response_to_advisor_review.md`.

---

## Two further points for Nathan (not on his slide)

Both are mentioned above in passing. They are collected here because each needs a run or an explanation before
the storage result is written up.

### A. Is the storage gain mostly cell count?

**Observation.** The OED arm had 12 cells and the grid arm had 9. If the design did nothing except add cells, the
SD ratio would be √(9/12) = 0.866. The per-cell SDP predicts 0.89 (√(10809/13724) = 0.887, recomputed from his
Table 11). So per cell, the OED placement is predicted to do no better than the grid, and possibly slightly worse.

**Why it is only indicative.** The pilot information M₀ enters both designs, so the SD does not scale exactly as
1/√N. The figure that would settle it is the equal-budget comparison, which his slide 26 lists as missing.

**What to run.** Score in `design_sdp.jl`, with the same per-cell criterion:
- the grid design scaled to 12 cells;
- the OED design scaled to 9 cells.

Compare each pair at equal N, both against each other and against the optimum.

**What it changes.** If the placement adds little, then "OED worked for storage" becomes "more cells worked for
storage". The thesis's storage result then rests on the gap between the realized designs and the optimum
(1.63× and 2.07×), not on the published comparison. The same check should be run for cycling, although there
both arms had 36 cells, so the published comparison is already at equal budget.

### B. Standard deviations that rise when data is added

**Observation** (`results/repro/sd_by_method_calendar.csv`, SD of θ₀):

| Method | Case 1 (pilot, 24 cells) | Case 2 (+ 9 grid cells) | Case 3 (+ 12 OED cells) |
|---|---|---|---|
| Cluster-robust sandwich | 170.7 | 218.5 | 115.1 |
| Wild cluster bootstrap | 167.2 | 213.7 | 111.4 |
| Cell bootstrap, within condition | 74.2 | 85.1 | 97.4 |
| Fisher (for contrast) | 207.8 | 86.1 | 68.3 |

Under a correct model with independent cells, adding cells cannot raise the SD by much. Here:
- the sandwich and wild SDs rise by 28% when the grid cells are added;
- the within-condition bootstrap SD rises at every step.

**Likely explanations, to be checked rather than assumed.**
1. **The grid conditions add misfit.** The sandwich counts condition-level lack of fit as variance, so new conditions
   that the model fits badly raise it. Check: per-condition residual means at the 3 grid conditions against the
   pilot conditions.
2. **The pseudo-true parameter moves.** Adding conditions changes the best-fitting θ₀ (4460 → 3097 → 3727 in his
   Table 2), and with it the curvature the sandwich is computed at. Check: evaluate the Case 2 sandwich at the
   Case 1 estimate.
3. **For the within-condition bootstrap:** each added condition contributes a 3-cell stratum with a biased-down,
   high-variance bootstrap variance, so the trend may be noise. Check: rerun with B = 5000 and a different seed.

**What it changes.** The storage gain ratios of 0.52–0.53 for the sandwich and wild methods are computed against
the inflated Case 2 value. If explanation 1 holds, part of the "gain" is the OED arm being placed where the model
fits well, not an information gain. That is a different finding, and it needs to be stated as such.
