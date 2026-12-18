# results/

Outputs of the Julia analyses (`bash julia/run_all.sh` from the repo root, or the individual scripts in
`julia/scripts/`). Everything here is regenerated from `data/processed/capacity_rpt.parquet`; nothing is
hand-edited. Subfolders:

| Folder | Script | Contents |
| --- | --- | --- |
| `c1/` | `diagnostics_s1.jl` | D1 spectra and parameter table (relative and correlation coordinates, VIF), D2 fit statistics / LOCO / S2b support, D3 noise table, D4 naive-to-cluster variance ratio (`d4_cluster_ratio.csv`); `fig_c1_spectra.png`, `fig_c1_support.png` |
| `c2/` | `coverage_grid.jl`, `summarize_coverage.jl` | coverage grid parquet (one row per scenario x replicate x parameter), summary CSVs, `fig_c2_bsfim_ratio.png`, `fig_c2_coverage_by_cells_<arm>.png`, `fig_c2_method_heatmap_<arm>.png`. Present files are from the 2026-12-04 run (500 replicates, S1 storage design); the full grid with the sandwich, wild bootstrap-t and cell-count profile intervals has not been run |
| `c3/` | `design_sdp.jl` | per arm: `<arm>_sdp_sweep.csv` (criterion, price of insurance and discrepancy information for each detectability level, the naive-information design and the realized stage-2 designs), `<arm>_sdp_designs.csv` (weights and rounded cell counts over the candidate grid), `<arm>_sdp_frontier.png`. `design_optimizer.jl` (softmax cross-check) has not been run |
| `repro/` | `reproduce_tables.jl` | Tables D.2 / D.3 reproduced (CSV), SD of every parameter under six uncertainty methods (`sd_by_method_calendar.csv`, `sd_by_method_cycle.csv`), and a markdown side-by-side with the published values |
| `logs/` | all of the above | console output of the 2026-12-17 runs (`step1_reproduce.txt` to `step4_design_cycle.txt`) |

Figures are PNG at 2x pixel density; move the ones used in the thesis to `figs/` and reference them from LaTeX.
