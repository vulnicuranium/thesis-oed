# Project brief: can we tell in advance when optimal experimental design (OED) will fail?

## 1. The setting

**The physical problem.** A lithium-ion battery slowly loses capacity. How fast depends on how it is
treated: how hot it is, how full it is kept, how fast it is charged and discharged. Companies need a formula that predicts this loss, so they can promise a 10-year warranty without waiting 10 years.

**The experiment.** To get the formula we run an aging test:

- take a few hundred identical cells;
- put each one under a fixed condition (for example 45 °C and 80% charged) and leave it there for months;
- every few weeks, measure how much capacity each cell has left.

So the data are: one curve of "capacity vs time" per cell, and a few numbers describing the condition that cell was kept at.

**The model.** A small nonlinear regression. For storage aging it has 3 parameters:

    capacity lost = A * exp(-a * (1/T - 1/T_ref)) * (charge level)^b * (time)^c

`a` says how much temperature matters, `b` how much charge level matters, `c` how the loss grows in time.
Fit by least squares. The cycling version has the same shape with 6 parameters.

**The design question.** Each cell occupies an expensive test channel for a year. With, say, 30 cells,
*which conditions should we test?* Two ways to choose:

- **Grid:** spread the cells evenly over temperature and charge level. No model needed.
- **Optimal design:** take a first guess of the parameters, compute the Fisher information of each candidate
  condition, and put the cells where they shrink the variance of the parameter you care about the most.
  This is standard optimal experimental design (minimize an entry of the inverse Fisher information matrix).

Optimal design sounds strictly better. The catch: it trusts the model. It often sends all the cells to a
few extreme conditions, and if the formula is wrong there, the experiment is wasted.

## 2. The study my thesis is built on

A battery group in Munich tested this on real cells and published the data (279 cells, 2024-2026).

- **Round 1:** test cells on a grid. Fit the model. Get first parameter estimates.
- **Round 2:** split the new cells in two halves. One half goes on a grid again. The other half goes
  where the optimal-design calculation says.
- **Compare:** which half gave the smaller error bar on the targeted parameter?

They did this twice, for two kinds of aging:

| Kind of aging | What the cells do | Result of using optimal design |
| --- | --- | --- |
| Storage | sit on a shelf | Worked. Error bar on the target parameter 28% smaller than the grid. |
| Cycling | charged and discharged repeatedly | Failed. Error bar about 18 times larger than the grid. |

The authors say the cycling model was probably not good enough, but they give no way to know this
*before* spending a year of testing. They explicitly leave "a checklist of when optimal design is safe"
as future work.

## 3. What my thesis does

One question: **using only Round 1 data, could we have predicted that optimal design would work for
storage and fail for cycling?**

Three pieces:

1. **Warning signs.** Checks computed from Round 1 only (a fourth, added after the advisor's review, compares
   the information counted per measurement with the information counted per cell):
   - Is the target parameter actually identifiable? (eigenvalues of the Fisher information)
   - Does the model fit, and are the proposed new test conditions far from anything tested so far?
   - Is the noise roughly normal with constant variance, as the theory assumes?
2. **Error bars.** The whole comparison rests on error bars computed from about 3 cells per condition.
   I simulate data where I know the truth and check how often each method's 95% interval really
   contains it.
3. **Safer designs.** Designs that keep some cells on a grid as insurance, or that are good under
   several plausible models instead of one. How much efficiency does the insurance cost?

**The logic in one paragraph.** The criteria are computed from Round 1 data only, before any Round 2
cell is tested. They produce a forecast: "optimal design is safe here" or "it is not". Round 2 is then the
answer key. The claim I want to support is: on Round 1 data the cycling study fails the criteria (forecast:
do not use optimal design) and the storage study passes them (forecast: go ahead), and both forecasts agree
with what actually happened in Round 2.

**What this does and does not prove.** Two cases, one success and one failure, cannot prove a criterion.
Any rule can be tuned to separate two points, and I already know the outcomes. So the Munich data show the
criteria are *consistent* with what happened; the real test is to fix the criteria and thresholds first and
then apply them to other public aging datasets I have not looked at (Severson/MATR and Sandia), treating an
early part of each as "Round 1".

**Why it matters beyond this one paper.**

- *For battery testing:* an aging campaign costs hundreds of test channels for a year or more. A check that
  takes minutes on pilot data and says "optimal design is safe" or "stay with a grid" prevents a wasted
  campaign. The Munich authors ask for exactly this checklist and leave it as future work.
- *For optimal design in general:* the theory assumes the model is right. In practice the model is always
  somewhat wrong, and the optimal design is the one that is hurt most, because it concentrates the data
  where the model is trusted most. The thesis turns "check your assumptions" into numbers that can be
  computed before the experiment, and shows what insurance (keeping some cells on a grid) costs.
- *For reporting uncertainty:* many applied papers compare designs or methods using error bars from a
  handful of replicates. If those error bars cover the truth 50-80% of the time instead of 95%, some
  published "significant" differences are not. The simulation study says which methods can be trusted at
  these sample sizes.

## 4. Where it stands today

Updated 2026-12-18 after the advisor's written review (`MIHAI/`) and the Julia re-runs of 2026-12-17; details in
`notes/2026-12-17_response_to_advisor_review.md`.

- **Warning signs:** re-run under the paper's data convention, four checks on Round 1 data separate the two
  studies. Error bar of the target once cells are counted properly: 5% (storage) against 318% and 68%
  (cycling). Fit: adjusted R-squared 0.98 against 0.91 (a lack-of-fit test rejects both). Proposed points
  relative to tested ones: leverage 1.2 against 2.0. Noise: excess kurtosis -0.6 against 19. Information per
  measurement over information per cell: 0.89 against 0.05. The Dec 4 identifiability headline (1% against
  99.8%) did not survive the corrected convention and is withdrawn. The cut-offs were chosen after seeing this
  study (`prereg/thresholds_2026-12-17.md`).
- **Error bars:** with 3 cells per condition and a correct model, the usual Fisher intervals contain the truth
  47% to 75% of the time for five of the six rate parameters (93% for the sixth) and over-cover the time
  exponent (100%); average 71%. The
  cell bootstrap: 80% to 87%. A random-effects model: 89% to 94%, but only if the model is correct.
- **Reproducing the published storage table:** the earlier mismatch was mine. The paper measures capacity
  loss from the entry test; I had measured it from the first check-up five weeks later. With the paper's
  convention two of three parameters match (0.83 vs 0.84, 0.60 vs 0.58) and the third is 5-16% low.
- **The 28% gain depends on how the error bar is computed.** Ratio of the optimal-design error bar to the grid
  error bar for the target parameter (published: 0.72): Fisher 0.79; resampling residuals 0.73; cluster-robust
  sandwich 0.53; wild cluster bootstrap 0.52; resampling cells, pooled 0.42; resampling cells within each
  condition 1.14. So "optimal design worked for storage" holds under most methods but not all, and the method
  the paper used is not specified.
- **Cycling table:** not reproduced. Throughput exponent and charge-level exponent match; the temperature
  parameter and depth-of-discharge exponent do not. The published charge-rate values look like reciprocals
  of exponents. Needs the authors' constants and outlier list. On the exponent scale the optimal-design arm
  made the error bars of both rate exponents 18-49% smaller; the published blow-up is in the reciprocals,
  whose error bar has no stable value when the exponent is near zero.
- **Safer designs:** rewritten as one convex program following the advisor's formulation
  (`julia/scripts/design_sdp.jl`), run for both studies. Counting information per cell, the designs that were
  run have 1.6 to 2.1 times (storage) and 4 to 6 times (cycling) the variance of the best design; insurance
  against a wrong model is nearly free until it is demanded at 70% or more of its maximum.

## 5. Where help is needed

Each item is a general question first, then my situation. These are the questions as asked on 2026-12-04; the
advisor's answers are in `MIHAI/NATHAN-WORK-AND-SOUNDNESS.md` §6.

1. **Which error bars to trust when the data are grouped and the groups are few.**

   *The data structure.* 33 cells. Each cell is measured about 5 times over a year, so 165 numbers in
   total. But the 5 measurements on one cell are not independent: a cell that ages a bit faster than its
   neighbours is faster at every measurement. So the real sample size is closer to 33 than to 165. And the
   33 cells are spread over 11 conditions, so only 3 cells per condition.

   *The problem.* I fit a nonlinear regression (7 parameters) and want a 95% confidence interval for each
   parameter. I checked by simulation, with the truth known, how often each method's interval contains it:

   | Method | What it assumes | Actual coverage (should be 95%) |
   | --- | --- | --- |
   | Standard least-squares formula (Fisher information) | all 165 numbers independent | 47-75% for five of six rate parameters, 93% and 100% for the other two |
   | Bootstrap, resampling whole cells | nothing, but only 3 cells per condition to resample | 80-87% |
   | Random-effects model (one random effect per cell) | the regression formula is correct | 89-94%, but unreliable (70-100%) when the formula is wrong |

   *The question.* With this few groups, and a regression formula that I know is somewhat wrong, is there
   a method you would recommend? In particular:
   - Is a cluster-robust ("sandwich") variance, or a wild bootstrap that flips residual signs per cell,
     the right tool here, or do they also break down with about 30 clusters?
   - Or is the honest answer that no method reaches 95% at this sample size, and the thesis should say
     so and report how far off each one is?

2. **What "coverage" means under a wrong model.**
   *If the model is misspecified, should an interval be judged against the best-fitting parameter of the
   wrong model, or against predictions?*
   Mine: I use the best-fitting parameter now. Switching is easy.

3. **Improve the model, or study it as it is.**
   *A standard model from the literature fails a goodness-of-fit test. The project is about how design
   methods behave with such models. Fix the model first, or keep it?*
   Mine: I lean toward keeping it. Fixing could take weeks.

4. **Choosing cut-offs honestly.**
   *I propose diagnostics with thresholds and test them on a case whose outcome I already know. How do I
   keep that honest?*
   Mine: I plan to fix the thresholds in the repository before looking at Round 2 again, and then test on
   two other public datasets I have not opened.

5. **A published table I cannot fully reproduce.**
   *Some of my numbers match the paper to three digits, others are far off, and the paper omits details.
   How much time is exact reproduction worth?*
   Mine: options are keep digging, email the authors, or document and move on.

6. **Scope.**
   *Is a thorough study of one dataset enough for a good thesis draft, with more datasets added later?*
   Mine: draft due March 9. One dataset by then, two more in March-April.

7. **(Optional) Optimization.**
   *Assigning N units to a few hundred candidate conditions: is continuous relaxation plus rounding
   acceptable, or should it be a mixed-integer program?*
   Mine (Dec 4): I use gradient descent on allocation weights, then round. Since replaced by the convex
   program above, with rounding.

## Glossary

- **Cell:** one battery.
- **Condition / test point:** one combination of temperature, charge level, and (for cycling) charge rate,
  discharge rate and depth of discharge.
- **Check-up:** a capacity measurement on a cell, every few weeks.
- **Storage ("calendar") aging:** loss while the cell just sits.
- **Cycling aging:** loss from repeated charge and discharge.
- **Round 1 / Round 2:** the paper's "stage 1" and "stage 2".
- **Optimal design here:** the paper's "pi-OED": minimize one diagonal entry of the inverse Fisher
  information matrix, given Round 1 estimates.
