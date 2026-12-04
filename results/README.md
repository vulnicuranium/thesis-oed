# results/

Outputs of the Julia analyses (`bash julia/run_all.sh` from the repo root, or the individual scripts in
`julia/scripts/`). Everything here is regenerated from `data/processed/capacity_rpt.parquet`; nothing is
hand-edited. Subfolders:

| Folder | Script | Contents |
| --- | --- | --- |
| `c1/` | `diagnostics_s1.jl` | D1 spectra and parameter table, D2 fit statistics / LOCO / S2b support, D3 noise table; `fig_c1_spectra.png`, `fig_c1_support.png` |
| `c2/` | `coverage_grid.jl`, `summarize_coverage.jl` | coverage grid parquet (one row per scenario x replicate x parameter), summary CSVs, `fig_c2_bsfim_ratio.png`, `fig_c2_coverage_by_cells_<arm>.png`, `fig_c2_method_heatmap_<arm>.png` |
| `c3/` | `design_optimizer.jl` | design score tables, allocations over the candidate grid, frontier CSV + `<arm>_frontier.png`, counterfactual simulation CSV |
| `repro/` | `reproduce_tables.jl` | Tables D.2 / D.3 reproduced (CSV) and a markdown side-by-side with the published values |

Figures are PNG at 2x pixel density; move the ones used in the thesis to `figs/` and reference them from LaTeX.
