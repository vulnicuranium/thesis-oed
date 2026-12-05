# Nathan Hu — what the work is, and whether it holds

Advisor notes, 2026-12-04, against commit `84c8c6a`. All 19 commits are Nathan's
(`nathanaelhu2002@gmail.com`); nothing in the repository is anyone else's code.

Numbers below are read or recomputed from his result files, not from his prose. Where his
prose and his result files disagree, that is flagged as its own item.

> **Attribution, ruled by Mihai 2026-12-04 and recorded so it cannot drift.**
> The choice of a **cluster-robust sandwich variance with a wild bootstrap** as the interval
> method for this problem is **Nathan's own idea, not Claude's and not the advisor's.** He
> proposed it in his own words in [PROJECT_BRIEF.md](../PROJECT_BRIEF.md) §5, question 1:
> *"I lean toward a cluster-robust sandwich variance with a wild bootstrap."* Checkable
> provenance: that sentence is in `PROJECT_BRIEF.md` at commit `84c8c6a`, authored by Nathan
> Chenwei Hu, and the implementation — `sandwich_cov` and `wild_cluster_boot` in
> [Inference.jl](../julia/src/Inference.jl) — landed one commit earlier in `803df6a`, also
> his, so the code predates the write-up and both are his. Where §4.2 and §6.1 below call
> that choice correct, they are endorsing his judgement, not reporting a recommendation made
> to him. Claude's contribution on this point was limited to checking the implementation
> (the CR1 correction and the fade/capacity sign algebra) and to the separate observation in
> §5.4 that profile likelihood will not help.

---

## 1. The question

Stroebl et al. ran the only public battery-aging campaign with a genuine optimal-design arm
and a matched control arm. Two sub-studies, same method, opposite outcomes:

| Sub-study | Target parameter | Outcome of the OED arm |
| --- | --- | --- |
| Calendar (storage) | θ₀, the Arrhenius temperature parameter | bootstrap SD fell 89.0 → 63.8, a **28% reduction** |
| Cycle | θ₂, θ₃, the charge/discharge-rate parameters | SD rose 2.10 → 38.0 and 32.5 → 399.6, and θ₃ drifted −12.8 → −284.6 |

The authors attribute the cycle failure to model inadequacy and explicitly leave "a
checklist of when optimal design is safe" as future work.

Nathan's thesis is that checklist. One question: **from stage-1 (pilot) data alone, could
you have predicted that OED would work for calendar aging and fail for cycle aging?** Three
contributions:

- **C1** — three pre-hoc diagnostics computable from stage-1 only: D1 identifiability (the
  Fisher spectrum), D2 adequacy (lack of fit, and whether the proposed stage-2 points are
  supported by stage-1), D3 noise (normality, heteroskedasticity).
- **C2** — a coverage study. The whole published comparison rests on error bars built from
  ~3 cells per condition; do those intervals actually cover at 95%?
- **C3** — robust and compromise designs: hedged allocations that stay informative under
  several candidate models, and what the hedge costs.

The question is well posed and the framing is right. It answers a stated open problem in the
source paper, it is doable on public data, and it sits in statistics rather than in
electrochemistry — which is what an honors thesis in statistics needs.

---

## 2. What is actually built

### Python, data pipeline (Oct–Nov 2026)

Six numbered notebooks, run in order, each writing parquet the next one reads
([CLAUDE.md](../CLAUDE.md) documents the chain). Download is scripted and checksum-verified:
280 figshare files, 279 matching MD5, the one mismatch investigated and accepted on size +
`unzip -t`. The output is 2,766 RPT records over all 279 cells.

**This part is the strongest thing in the repository.** Three real data traps were found and
fixed, not worked around:

- the authors' `serial_internal` is reused across cells (261 distinct values for 279 cells),
  so cell identity is `file_name + "_s" + stage` with stage inferred from the first test date;
- merging on serial silently produced duplicate rows — caught and fixed in `820d02b`, with a
  standing `cap.duplicated(subset=["zip","cu","kind"])` check written into the conventions;
- dates are `dd.mm.yyyy` or `dd.mm.yy` with typos, parsed defensively to NaT and logged.

Most students get one of these wrong and never find out. He found all three and wrote them
into the repo conventions so they cannot be re-broken.

### Julia, analysis pipeline (Dec 2026)

Five modules and five scripts, ~2,800 lines, written in the last two commits.

| File | Contents | Run? |
| --- | --- | --- |
| [CalendarModel.jl](../julia/src/CalendarModel.jl) | per-SoC calendar model, NLS by Levenberg–Marquardt, mixed model by adaptive Gauss–Hermite, cluster bootstrap, simulation with normal / heteroskedastic / t₃ noise | yes |
| [Inference.jl](../julia/src/Inference.jl) | profile likelihood, CR1 cluster-robust sandwich, wild cluster bootstrap, bootstrap-t | partly |
| [StroeblModels.jl](../julia/src/StroeblModels.jl) | the published calendar and cycle forms, alternatives for the maximin family, cycle loader | yes |
| [Designs.jl](../julia/src/Designs.jl) | candidate grids, per-cell FIM, D / A / π criteria, softmax-weight L-BFGS optimizer, Bayesian and maximin variants, Pukelsheim rounding + exchange | **no** |
| [diagnostics_s1.jl](../julia/scripts/diagnostics_s1.jl) | C1 | yes → `results/c1/` |
| [coverage_grid.jl](../julia/scripts/coverage_grid.jl) | C2 | yes → `results/c2/` |
| [reproduce_tables.jl](../julia/scripts/reproduce_tables.jl) | Tables D.2 / D.3 | yes → `results/repro/` |
| [design_optimizer.jl](../julia/scripts/design_optimizer.jl) | C3 | **no — `results/c3/` does not exist** |

---

## 3. What the results say

### C1 — two of three diagnostics separate the two arms, cleanly

**D1 works, and it works for the right reason.** The diagnostic is not "is the model
sloppy" but "does the *targeted* parameter lie along a sloppy direction". From
[d1_parameters.csv](../results/c1/d1_parameters.csv), the share of each parameter's variance
carried by the single smallest-eigenvalue direction:

| Model | Parameter targeted by OED | Share along sloppiest direction |
| --- | --- | --- |
| calendar, published form | θ₀ (temperature) | **0.98%** |
| cycle, published form | θ₂ (charge rate) | **99.81%** |

Two orders of magnitude apart, computable from stage-1 alone, and pointing the right way.
The nuance that makes it a *design* diagnostic rather than a *model* diagnostic: the calendar
model is sloppy too — its time exponent θ₂ sits 99.995% in the sloppiest direction. The
calendar arm succeeded because the paper happened to target a stiff parameter, not because
the calendar model is well conditioned. That distinction is the actual content of C1 and it
is worth making explicit in the thesis; it is currently implicit.

**D3 works.** From [d3_noise.csv](../results/c1/d3_noise.csv):

| | calendar | cycle |
| --- | --- | --- |
| Shapiro–Wilk p | 0.087 (not rejected) | 1.0 × 10⁻³³ |
| skewness | 0.19 | 3.28 |
| excess kurtosis | −0.65 | 23.9 |
| residuals beyond 3σ | 0.0% | 2.1% |
| t on \|resid\| regressed on fade | 1.21 | 13.1 |

Again a clean separation, again from stage-1 only.

**D2 does not separate, and he says so.** Lack of fit is rejected in both arms:
p = 3.7 × 10⁻¹⁷ (calendar) and 1.0 × 10⁻¹³⁹ (cycle),
[d2_fit_stats.csv](../results/c1/d2_fit_stats.csv). Reporting the diagnostic that fails,
rather than quietly dropping it, is the right instinct and should be kept in the thesis as a
result: *goodness of fit alone is not a usable admissibility criterion for OED.*

### C2 — a real negative result about the paper's own proposed diagnostic

Stroebl et al. observed systematic gaps between bootstrap and Fisher variances and proposed,
tentatively, that such a gap diagnoses model invalidity. Nathan's simulation says it does
not. Under a **correctly specified** truth, 500 replicates,
[bsfim_ratio_summary.csv](../results/c2/bsfim_ratio_summary.csv), the bootstrap/Fisher SD
ratio has median 0.46 to 2.50 depending on the parameter, with the 5–95% band running from
0.31 to 3.45. Cell clustering alone produces the gap. That kills the proposed diagnostic in
its simple form, which is a genuine, publishable contribution.

Coverage of nominal 95% intervals, well-specified case, 500 replicates, from
[coverage_s1_wellspec_vs_misspec.csv](../results/c2/coverage_s1_wellspec_vs_misspec.csv):

| Method | min | mean | max |
| --- | --- | --- | --- |
| Fisher Wald | 0.466 | **0.706** | 1.000 |
| cluster bootstrap, Wald | 0.802 | 0.838 | 0.876 |
| cluster bootstrap, percentile | 0.800 | 0.831 | 0.868 |
| mixed model | 0.886 | 0.919 | 0.944 |

The diagnosis he gives is correct: a pooled residual variance treats repeated check-ups on
one cell as independent, which understates uncertainty in cell-level rate parameters and
overstates it in the within-cell time shape (hence Fisher *over*-covering z at 1.000).

### Reproduction — does not reproduce

[table_D2_D3_comparison.md](../results/repro/table_D2_D3_comparison.md). This is where the
trouble is; see §5.

---

## 4. Soundness — what is right

1. **The data layer is trustworthy.** Checksums, a unique-key bug found and fixed, invariants
   written down. Downstream conclusions rest on something solid.
2. **The statistical tooling matches the problem, and he picked it himself** (see the
   attribution note at the top). With G ≈ 24–36 clusters, the right tools
   are cluster-robust sandwich with a small-G correction, a wild cluster bootstrap with
   Rademacher weights (defined even at one cell per condition, where the pairs bootstrap
   degenerates), and profile likelihood. All three are in [Inference.jl](../julia/src/Inference.jl),
   implemented correctly, with the CR1 factor G/(G−1)·(n−1)/(n−p) applied and non-identifiable
   profile directions returned as ±∞ in the Raue convention.
3. **The sign conventions in the bootstrap are right.** The fade/capacity flip in
   `wild_cluster_boot` ([Inference.jl:133](../julia/src/Inference.jl#L133)) is algebraically
   correct — easy to get wrong and I checked it.
4. **He reports what did not work.** D2 fails to separate; the reproduction fails; the mixed
   model's τ̂ is biased low. All stated plainly in [PROJECT_BRIEF.md](../PROJECT_BRIEF.md).
5. **He understands the identification problem he is in.** The observation in proposal
   §7.1 that the twelve cycle OED points occupy a single untested corner of the factor
   space — maximum temperature, maximum SoC, maximum DoD, varying only the two targeted
   C-rates — is the key physical insight of the project and he found it from the metadata
   before fitting anything.

---

## 5. Soundness — what is wrong, ranked

### 5.1 The reproduction does not reproduce the result the whole thesis is built on

Published calendar gain, SD(θ₀) for case 3 over case 2: **0.717** (the 28% reduction).
Nathan's reproduction: **1.462** — the OED arm made the standard error 46% *worse*.

If that stands, there is no calendar success to predict, and C1's stated hypothesis —
"D₁–D₃ computed from S1 predict the calendar success and the cycle failure" — has no
contrast left to predict. Both arms failed in his pipeline. **This is the single largest
threat to the thesis and [PROJECT_BRIEF.md](../PROJECT_BRIEF.md) §4 understates it** as
"partly matches, partly does not. Still investigating."

The most likely cause is not subtle. His calendar fits use 24, 33 and 36 cells for cases 1,
2, 3 ([table_D2_reproduced.csv](../results/repro/table_D2_reproduced.csv)); the paper's cases
use 66, 84 and 90. He loses half the stage-1 cells because only 33 of 66 have regular
check-ups, and more to the SoC ≤ 0.8 filter. A bootstrap SD ratio computed on 33 against 36
cells is a noisy statistic, and its sign is not a finding.

One detail that deserves suspicion rather than comfort: his case-1 bootstrap SD(θ₀) is
**103.4** against the published **103.6** — a 0.2% match from a 24-cell fit where the paper
used 66, while the point estimate θ₀ is 29% off (3496 against 4894). That is more likely a
coincidence than a validation, and it should not be cited as partial success.

### 5.2 The cycle parameterization is wrong, and the evidence says which way

Direct comparison of the cycle exponents is off by two to three orders of magnitude:

| | published | his fit | direct ratio | 1/published | ratio to 1/published |
| --- | --- | --- | --- | --- | --- |
| θ₁ (SoC) | 0.940 | 0.880 | **0.94** | 1.064 | 0.83 |
| θ₂ (C_ch) | 19.05 | 0.0291 | 0.0015 | 0.0525 | **0.55** |
| θ₃ (C_dch) | −12.81 | −0.0626 | 0.0049 | −0.0781 | **0.80** |
| θ₄ (DoD) | 2.07 | 0.1444 | 0.070 | 0.483 | 0.30 |
| θ₅ (EFC) | 0.600 | 0.574 | **0.96** | 1.667 | 0.34 |

Read the bold entries. θ₁ and θ₅ match the paper as **direct** exponents. θ₂ and θ₃ match it
as **reciprocal** exponents. [StroeblModels.jl:14](../julia/src/StroeblModels.jl#L14) applies
the reciprocal convention to θ₁ and to nothing else — exactly backwards for θ₁, and missing
for θ₂ and θ₃. θ₄ fits neither reading and is a separate question.

This also reframes the paper's headline cycle failure. A reciprocal parameter 1/e explodes
when the underlying exponent e approaches zero: the published drift θ₃ = −12.8 → −284.6 with
SD 399.6 corresponds, in exponent coordinates, to e going from −0.078 to roughly −0.0035 —
a small movement in a near-zero exponent, not a catastrophe. **Part of the "18× worse error
bar" may be a parameterization artifact rather than a design failure.** That is a thesis
result in its own right if it holds, and it is checkable in an afternoon against Eq. (21) of
the paper. It needs the PDF, which is not on this machine (`papers/` is git-ignored and
absent) — so I could not confirm it from the source, only infer it from the numbers.

### 5.3 A second discrepancy that reparameterization cannot explain

Relative standard deviation is invariant under θ → 1/θ to first order, so it is the clean
instrument for separating a labelling problem from a fitting problem. Fisher relative SDs on
stage 1:

| | published | his fit | ratio |
| --- | --- | --- | --- |
| calendar θ₀ | 4.46% | 4.74% | **1.06** |
| cycle θ₂ | 23.8% | 79.7% | 3.35 |
| cycle θ₃ | 9.5% | 26.4% | 2.78 |

The calendar fit is the paper's fit. The cycle fit is not, by a roughly uniform factor of
~3 across parameters — which points at σ, at the ~48 outlier points the paper removed and he
does not, or at the row subset, and not at parameter labels. **Two separable bugs, and this
ratio is the instrument that tells them apart.** Fix 5.2 first, then re-read this table: if
the ratios stay near 3 the problem is σ or the data subset.

A consequence worth noting: in his calendar fit, θ₂ has the largest Fisher relative SD
(12.7%), not θ₀ (4.7%). The paper's own rule is to target the parameter with the largest
relative SD, so under his fit the paper would have targeted θ₂ — which sits 99.995% in the
sloppiest direction, and D1 would have predicted the calendar arm to fail too. The internal
consistency of C1 depends on fixing the reproduction first.

### 5.4 Profile likelihood will not rescue the coverage, for the reason he already identified

[Expected Results](../proposals/hu_thesis_proposal_v4.tex#L446) predicts that
profile-likelihood intervals will hold where bootstrap intervals under-cover. I do not
believe that, and his own code shows why.
[profile_ci](../julia/src/Inference.jl#L73) uses the criterion n·log(RSS(θⱼ)/RSŜ) > χ²₁(0.95)
with `n = length(D.y)` — 120 rows for the calendar fit, not 24 cells. That treats repeated
check-ups on one cell as independent observations, which is precisely the error he diagnosed
as the cause of Fisher's 0.47 coverage. The profile interval inherits it. The likely outcome
is that profile and Fisher under-cover together, and that the thing that fixes coverage is
the cell random effect (0.919 mean coverage) or a cluster-robust studentization — not a
better treatment of the Wald approximation. Worth running before the prediction goes in the
draft, because a confidently stated wrong prediction is expensive at a defense.

### 5.5 The D1 scaling is not scale-free in the way it claims

[relative_fim](../julia/scripts/diagnostics_s1.jl#L33) builds the "relative coordinates"
Fisher matrix by scaling column j of the Jacobian by |θⱼ|. For a parameter already on a log
scale — `logA` ≈ −3.49 — scaling by |θ| is not a relative perturbation; it is arbitrary, and
it would diverge if the estimate crossed zero. Since the sloppiness spectrum and the
"share along the sloppiest direction" are exactly the quantities D1 reports, and both depend
on this scaling, the headline 0.98% / 99.81% contrast inherits it. Two cleaner choices:
define the relative coordinates on the physical parameters (A, not log A), or scale by the
Fisher standard deviation, which makes the spectrum a correlation-matrix spectrum and is
invariant to any diagonal reparameterization. I expect the contrast to survive either — it
is two orders of magnitude — but it should be shown to, not assumed.

### 5.6 The misspecified coverage numbers are in the wrong frame to be quoted

Under misspecification his Fisher coverage *rises* to a 0.961 mean (range 0.892–0.996) and
the mixed model falls to 0.698 for two parameters. That is not "Fisher is fine when the model
is wrong". The target is the pseudo-true parameter — the best-fitting value of the wrong
model — which moves with the design, so a wider-than-needed interval around a drifting target
covers by accident. The number describes the simulation, not anything a practitioner would
experience. This is his own open question 2, and he is right that it is open; the point here
is that the misspec row must not be quoted in a summary without the target definition
attached in the same sentence.

### 5.7 Prose numbers have drifted from the result files

[PROJECT_BRIEF.md](../PROJECT_BRIEF.md) §4: "the usual Fisher-information intervals contain
the truth about 50% of the time instead of 95%." The actual well-specified table is
0.466–1.000 with mean 0.706. Fifty percent is the two worst parameters (δ₀.₈₀ at 0.466,
E_a at 0.516); Fisher *over*-covers z at 1.000. The honest sentence is "0.47 to 0.71 for the
rate parameters, over-covering the time exponent".

Same class of problem: proposal §7.6 [Table 7](../proposals/hu_thesis_proposal_v4.tex#L407)
reports a 95-replicate run which the 500-replicate CSV now supersedes, with different values
(E_a Fisher 0.55 → 0.516, log k_ref 0.67 → 0.74). Every number in the write-up should be
generated from the CSV rather than typed from it.

### 5.8 Pre-registration is promised but not executed

Both the proposal and [diagnostics_s1.jl:14](../julia/scripts/diagnostics_s1.jl#L14) state
that D1–D3 thresholds will be fixed on stage-1 data before stage-2 outcomes are compared. The
predictions currently live as a code comment, undated and uncommitted as a threshold. He has
already seen the stage-2 outcomes — he says so in Limitations — so the Stroebl validation is
retrospective whatever he does; the honesty mechanism that remains is a committed, dated
threshold file before Severson and Sandia are opened. This is his own open question 4 and the
fix costs an hour.

To be fair to the code: the D2 support statistic does read the stage-2 pi-OED arm
([diagnostics_s1.jl:184](../julia/scripts/diagnostics_s1.jl#L184)), but only its *factor
values and condition labels* — the proposed design, which is legitimately known before the
data arrive. No stage-2 capacities enter. That part is clean.

### 5.9 C3 is unevidenced

[design_optimizer.jl](../julia/scripts/design_optimizer.jl) is 220 lines and `results/c3/`
does not exist. With a good draft due 2027-03-09, one of three contributions has no output
at all. The code reads plausibly — Pukelsheim efficient rounding with exchange polish,
log-sum-exp-smoothed maximin over a model family, Bayesian averaging over S1 bootstrap draws
as the prior — but none of it has been exercised.

On his open question 7 (continuous relaxation plus rounding, or a mixed-integer program):
relaxation plus Pukelsheim rounding plus exchange is the right answer for N ≈ 30 cells on a
few hundred candidates. The design criteria are concave in the weights, the relaxation is a
smooth problem on the simplex, and Pukelsheim's efficiency loss is O(1/N). A MINLP buys
nothing he can defend and will cost weeks. He should not spend time on it.

---

## 6. Answers to the questions he raised

He lists seven in [PROJECT_BRIEF.md](../PROJECT_BRIEF.md) §5. Short positions:

1. **Which interval with few clusters?** His lean toward a cluster-robust sandwich with a
   wild bootstrap is right — and it is **his** call, arrived at independently (attribution
   note at the top); this answer confirms it rather than supplying it. It is already
   implemented. Add the bootstrap-t: with G ≈ 25
   clusters the wild cluster bootstrap-t is the method with the best small-G record. Do not
   expect profile likelihood to help — see §5.4.
2. **Coverage of what, under misspecification?** Pseudo-true parameter is the defensible
   default and he should keep it, but he must report the predictive version alongside for at
   least one scenario, because the pseudo-true target moves with the design and that is
   exactly the confound in his misspec table (§5.6).
3. **Fix the model or study it as it is?** Keep it. The thesis is about how design methods
   behave under an imperfect model; replacing the model dissolves the subject. One exception:
   the knee behaviour he found in the cycle OED arm is worth one alternative model form
   inside the C3 maximin family, which is cheap because the family machinery already exists.
4. **Keeping thresholds honest?** His plan is right; execute it now (§5.8).
5. **How much is exact reproduction worth?** Much more than he thinks — it is not a side
   quest, it is the load-bearing wall under C1 (§5.1–5.3). Spend the time, and email the
   authors: they released the data under CC-BY and left the checklist as future work, so they
   are a friendly audience.
6. **Is one dataset enough for a draft?** Yes, if the reproduction closes. If it does not,
   one dataset is a study of his own pipeline.
7. **Relaxation or MINLP?** Relaxation. See §5.9.

---

## 7. Overall

The craft is good and the judgement is mostly good. The data engineering is better than
typical for an honors thesis, the statistical tooling is appropriate rather than
decorative, and he volunteers his negative results. C2 already contains a real finding: the
bootstrap-versus-Fisher gap that the source paper proposed as a misspecification diagnostic
is produced by cell clustering alone, under a correct model.

The exposure is concentrated in one place. **C1's entire validation design presumes a
calendar success and a cycle failure, and his own reproduction currently shows two failures.**
Until the reproduction closes, C1 has no contrast to predict and its two working diagnostics
(D1 at 0.98% against 99.81%, D3 at Shapiro 0.087 against 10⁻³³) are describing a
success/failure split he has not been able to recreate. Everything in §5.1–5.3 is one
investigation, it is well defined, and the relative-SD table in §5.3 is the instrument that
splits it into its two parts.

Priority order for him: close the reproduction; re-run C1 on the corrected fits; commit the
thresholds; then run C3. C2 can be written up largely as it stands, with the prose numbers
regenerated from the CSVs.
