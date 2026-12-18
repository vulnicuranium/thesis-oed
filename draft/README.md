# draft/

Working draft of the thesis, started 2026-12-18. `thesis.pdf` is the compiled version (40 pages).

## Build

    python draft/scripts/make_numbers.py     # from the repo root: tables and number macros -> draft/generated/
    python draft/scripts/make_figures.py     # plain matplotlib figures -> draft/figs/
    python draft/scripts/crop_figure_titles.py   # notebook figures without their own "Fig N." title -> draft/figs/
    cd draft && pdflatex thesis && pdflatex thesis

The first two scripts need pandas, numpy and matplotlib and read only `results/` and `draft/generated/cycle_recip_boot.json`. `crop_figure_titles.py` needs Pillow and reads `figs/`.

## Layout

| Path | Contents |
| --- | --- |
| `thesis.tex` | preamble (same as proposal v4), title, abstract, status box; inputs the sections |
| `sections/01`-`03`, first half of `05` | text reused from `proposals/hu_thesis_proposal_v4.tex`, updated where the December re-analysis changed a fact |
| `sections/03` (3.10-3.14), `04`, second half of `05`, `06`-`08`, `A`, `B` | new: data convention and reproduction, methods, coverage, checks, designs, discussion, extra tables, commands |
| `references.tex` | the proposal's reference list minus uncited entries, plus nine new ones |
| `generated/numbers.tex` | one `\newcommand` per in-text number, written by `make_numbers.py` |
| `generated/tab_*.tex` | table bodies, written by `make_numbers.py` |
| `generated/cycle_recip_boot.json` | bootstrap draws behind the reciprocal figure, written by `scripts/cycle_recip_boot.py` |
| `figs/` | figures made by `make_figures.py`, and copies of the five notebook figures (`fig1`, `fig2`, `fig2b`, `fig3`, `fig4`) with the notebook's own "Fig N." title line cropped, so that it cannot disagree with the figure number in the thesis |

Other figures are read from `../figs` and `../results/c1..c3` through `\graphicspath`; a file in `draft/figs/` takes precedence over one of the same name in `../figs`.

## Conventions

- Numbers in the new sections are macros from `generated/numbers.tex`; tables marked "generated" come from `generated/tab_*.tex`. To change a number, rerun the Julia script that produces it and then `make_numbers.py`.
- Typed by hand, each with its source beside it in the text: the published values (Tables D.2 and D.3 of Stroebl et al. 2026, also in `make_numbers.py`), the November per-SoC fit tables carried over from proposal v4, and three numbers from the Python cross-checks in `src/checks` (entry test 0.8% above the first check-up; trimmed RMSE 0.0058; naive-information ratio 0.68).
- `\ph{...}` prints a red "TO DO" marker. There are twelve.

## Before this goes to anyone

- The prose of the new sections was drafted from the result files and the notes in this repository in one pass. Read it against your own understanding and rewrite it in your own words.
- Section 4 follows the formulation in `MIHAI/oed_formulation.tex`. The draft says so in Section 1.5; keep that attribution, and do not copy his wording.
- The framing of the first research question is marked as open (Section 1.4).
