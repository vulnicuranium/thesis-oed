#!/usr/bin/env bash
# Runs every Julia analysis and writes results under results/. Run from the repo root.
# First run: julia --project=julia -e 'using Pkg; Pkg.instantiate()'  (new deps: CSV, CairoMakie, Distributions,
# HypothesisTests, StatsBase). The Manifest must be regenerated after the Project.toml change:
#   julia --project=julia -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'
set -euo pipefail
cd "$(dirname "$0")/.."
J="julia -t auto --project=julia"

echo "== quick smoke test (reduced grids) =="
$J julia/scripts/coverage_grid.jl calendar 8 20 1
$J julia/scripts/summarize_coverage.jl

echo "== C1 diagnostics =="
$J julia/scripts/diagnostics_s1.jl

echo "== Table D.2 / D.3 reproduction =="
$J julia/scripts/reproduce_tables.jl 2000

echo "== C3 designs =="
$J julia/scripts/design_optimizer.jl both 200 200

echo "== C2 coverage grid (long: hours with 8 threads) =="
$J julia/scripts/coverage_grid.jl calendar 300 300
$J julia/scripts/coverage_grid.jl cycle 200 200
$J julia/scripts/summarize_coverage.jl
echo "done; see results/"
