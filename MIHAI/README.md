# MIHAI/

Advisor-side notes on Nathan Hu's thesis work. Nothing here is part of the thesis; it is
Mihai's working record of what the repository contains and where it is fragile.

| File | What it is |
| --- | --- |
| [NATHAN-WORK-AND-SOUNDNESS.md](NATHAN-WORK-AND-SOUNDNESS.md) | What Nathan does, what is actually built and run, and an assessment of soundness with the numbers recomputed from his own result files |
| [oed_formulation.tex](oed_formulation.tex) → `oed_formulation.pdf` | The optimal experimental design problem his three contributions actually define, written as one convex program, plus §7, a fully worked two-parameter instance showing what the choice of parameters costs. Compile with `pdflatex` twice; 12 pages. Meant to be lifted into the thesis. |
| [toy_design.jl](toy_design.jl) | The §7 instance as a JuMP/SCS semidefinite program; produces the price-of-insurance table. Runs against the JuMP and SCS already in the Julia depot on mbp24: `julia --project=<a scratch project> MIHAI/toy_design.jl`. |
| [gridcheck.jl](gridcheck.jl) | Re-solves the same program at 21, 41, 81, 161 and 321 candidate points, to show the answer does not depend on the discretization (§7.1). |

§7 is now derived in closed form — p\* = √q_H/(√q_L+√q_H), Ψ\* = (√q_L+√q_H)²/Δ² — so the two
Julia scripts are a *check* on the algebra, not the source of the numbers.

LaTeX byproducts (`*.aux`, `*.log`, `*.out`, `*.toc`) are excluded via `.git/info/exclude`,
not `.gitignore`, so nothing of ours reaches the shared remote.

Written 2026-12-04 against commit `84c8c6a`. Every number in the assessment is read or
recomputed from files in `results/` and `proposals/`, not from `PROJECT_BRIEF.md`; where the
brief and the result files disagree, that disagreement is itself recorded.
