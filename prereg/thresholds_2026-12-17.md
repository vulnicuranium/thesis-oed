# Admissibility diagnostics: thresholds fixed in advance

Written 2026-12-17, revised the same day after the first Julia run of `julia/scripts/diagnostics_s1.jl` under
the entry-test convention (see "Revision" below). To be committed and tagged (`git tag prereg-v1`) before any
dataset other than Stroebl et al. is opened.

**What this file can and cannot support.** The Stroebl stage-2 outcomes were known when these cut-offs were
set, and the cut-offs were adjusted once after seeing the stage-1 diagnostics for both sub-studies. On the
Stroebl study they are therefore descriptive, not a test. The file exists so that any later application
(Severson/MATR, Sandia, or a new campaign) uses rules that were not tuned to it.

All quantities are computed from pilot (stage-1) data and the proposed second-stage conditions only.

## Rules

| Diagnostic | Quantity | Flag if |
| --- | --- | --- |
| D1 target worth targeting | cluster-level relative SD of each targeted parameter: Fisher relative SD / sqrt(D4) | greater than 50% for any target (the target is within 2 SE of zero) |
| D2 adequacy | adjusted R^2 of the maintained model on pilot data | less than 0.95 |
| D2 support | prediction leverage at a proposed condition / largest pilot leverage | greater than 1.5 for any proposed condition |
| D3 noise | excess kurtosis of pilot residuals | greater than 3 |
| D3 noise | t statistic of abs(residual) regressed on fitted fade | greater than 4 |
| D4 clustering | naive variance / cluster-level variance of a target, tau from the saturated mixed fit | less than 0.5 for any target |

Decision rule: optimal design is not recommended if D1 is flagged, or if two or more of the D2-D4 rows are
flagged.

Reported but not used as rules:

- the lack-of-fit F test against the saturated model (rejected in both Stroebl sub-studies; it separates them
  only in degree);
- the share of a target's variance along the smallest-eigenvalue direction, and the variance inflation
  factor (see Revision);
- the bootstrap / Fisher SD ratio (driven by clustering under a correct model).

## Values on the Stroebl pilot (descriptive)

From `results/c1/` as of 2026-12-17.

| Quantity | Storage (target theta0) | Cycling (targets theta2, theta3) |
| --- | --- | --- |
| Fisher relative SD of target | 4.7% | 79%, 15% |
| D4 (saturated tau) | 0.89 | 0.061, 0.050 |
| D1: cluster-level relative SD | 4.9% | 318%, 68% |
| D2: adjusted R^2 | 0.979 | 0.911 |
| D2: largest leverage ratio | 1.17 | 2.01 |
| D3: excess kurtosis | -0.62 | 19.4 |
| D3: heteroskedasticity t | 0.47 | 12.9 |
| Rows flagged | none | all six |

## Revision (2026-12-17)

The first version of this file had three rules that are removed:

- **Variance inflation factor of the target greater than 10.** On the corrected fits this is 21.8 for the
  storage target and 2.2 / 1.9 for the cycling targets, i.e. it flags the arm where optimal design is reported
  to have worked. A large inflation factor says the target is correlated with other parameters, not that it is
  poorly determined in absolute terms.
- **Fisher relative SD greater than 50%.** Replaced by the cluster-level version, because the row-level Fisher
  SD understates uncertainty by the factor D4 measures (the discharge-rate target is 15% at row level and 68%
  at cell level).
- **Fewer distinct proposed conditions than parameters plus one.** Flags both arms (1 and 4 distinct
  conditions), and information about model error also comes from the pilot.

The Dec 4 statement that the storage target has 1% of its variance in the worst-determined direction against
99.8% for cycling did not survive the corrected data convention (now 99% against 99.99% under the same
scaling) and is not used.

The certificate of `MIHAI/oed_formulation.tex` Eq. (cert) supersedes these cut-offs where it can be evaluated;
the cut-offs are the cheap screen.
