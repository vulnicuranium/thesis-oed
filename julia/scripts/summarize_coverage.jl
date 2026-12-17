# C2: tables and figures from the coverage simulations.
#
# Reads
#   data/processed/sim_coverage_soc.parquet, sim_coverage_soc_misspec.parquet   (simulate_coverage.jl, S1 design)
#   results/c2/coverage_grid_calendar.parquet, coverage_grid_cycle.parquet       (coverage_grid.jl), if present
# Writes to results/c2/
#   coverage_s1_wellspec_vs_misspec.csv   coverage and mean SE per method and parameter, both scenarios
#   bsfim_ratio_summary.csv               quantiles of the bootstrap/Fisher SE ratio, both scenarios
#   coverage_grid_summary_<arm>.csv       coverage and mean width per scenario, method and parameter
#   fig_c2_bsfim_ratio.png                the BS-FIM diagnostic: ratio distribution, well-specified vs misspecified
#   fig_c2_coverage_by_cells_<arm>.png    coverage vs cells per condition, one panel per method
#   fig_c2_method_heatmap_<arm>.png       mean coverage over parameters, method x scenario
#
# Usage (repo root): julia --project=julia julia/scripts/summarize_coverage.jl

include(joinpath(@__DIR__, "..", "src", "ThesisOED.jl"))
using .ThesisOED
using DataFrames, Parquet2, CSV, Statistics, Printf, CairoMakie

OUT = ThesisOED.results_dir("c2")
PROC = joinpath(ThesisOED.ROOT, "data", "processed")
readpq(path) = DataFrame(Parquet2.Dataset(path); copycols=true)

covered(lo, hi, truth) = (lo .<= truth) .& (truth .<= hi)
z95 = 1.959964

# ---------------------------------------------------------------- S1-design simulations (existing parquets)

s1 = DataFrame()
for (scen, file) in (("wellspec", "sim_coverage_soc.parquet"), ("misspec", "sim_coverage_soc_misspec.parquet"))
    p = joinpath(PROC, file)
    isfile(p) || continue
    d = readpq(p)
    d.scenario = fill(scen, nrow(d))
    append!(s1, d; cols=:union)
end

if nrow(s1) > 0
    s1.cov_fisher = covered(s1.est_nls .- z95 .* s1.se_fisher, s1.est_nls .+ z95 .* s1.se_fisher, s1.truth)
    s1.cov_bootwald = covered(s1.est_nls .- z95 .* s1.se_boot, s1.est_nls .+ z95 .* s1.se_boot, s1.truth)
    s1.cov_bootpct = covered(s1.pct_lo, s1.pct_hi, s1.truth)
    s1.cov_mixed = covered(s1.est_mixed .- z95 .* s1.se_mixed, s1.est_mixed .+ z95 .* s1.se_mixed, s1.truth)
    s1.ratio = s1.se_boot ./ s1.se_fisher
    g = combine(groupby(s1, [:scenario, :param]),
                :cov_fisher => mean => :cov_fisher, :cov_bootwald => mean => :cov_bootwald,
                :cov_bootpct => mean => :cov_bootpct, :cov_mixed => mean => :cov_mixed,
                :est_nls => std => :sd_nls, :se_fisher => mean => :se_fisher, :se_boot => mean => :se_boot,
                :se_mixed => mean => :se_mixed, :rep => length => :n_reps)
    CSV.write(joinpath(OUT, "coverage_s1_wellspec_vs_misspec.csv"), g)
    q = combine(groupby(s1, [:scenario, :param]),
                :ratio => (r -> quantile(r, 0.05)) => :q05, :ratio => median => :q50, :ratio => (r -> quantile(r, 0.95)) => :q95,
                :ratio => (r -> mean(r .> 1.5)) => :frac_above_1p5)
    CSV.write(joinpath(OUT, "bsfim_ratio_summary.csv"), q)

    # BS-FIM ratio figure: one box per parameter, colored by scenario
    params = unique(s1.param)
    fig = Figure(size=(900, 440))
    ax = Axis(fig[1, 1], xticks=(1:length(params), params), xticklabelrotation=pi / 6,
              ylabel="bootstrap SE / Fisher SE", title="BS-FIM ratio on the S1 calendar design, 500 replicates each")
    for (k, scen) in enumerate(("wellspec", "misspec"))
        sub = s1[s1.scenario .== scen, :]
        xs = [findfirst(==(p), params) + (k == 1 ? -0.18 : 0.18) for p in sub.param]
        boxplot!(ax, xs, sub.ratio; width=0.3, label=scen == "wellspec" ? "model correct" : "model misspecified",
                 show_outliers=false)
    end
    hlines!(ax, [1.0]; color=:black, linestyle=:dash)
    axislegend(ax; position=:rt)
    save(joinpath(OUT, "fig_c2_bsfim_ratio.png"), fig; px_per_unit=2)
    println("wrote S1 coverage tables and BS-FIM figure")
end

# ---------------------------------------------------------------- coverage grid

methods = ["fisher", "sandwich", "profile", "profilecell", "bootwald", "bootpct", "wild", "wildt", "mixed"]

for arm in ("calendar", "cycle")
    p = joinpath(OUT, "coverage_grid_" * arm * ".parquet")
    isfile(p) || continue
    d = readpq(p)
    for m in methods
        lo, hi = Symbol(m * "_lo"), Symbol(m * "_hi")
        d[!, Symbol("cov_" * m)] = [isfinite(l) && isfinite(h) ? Float64((l <= t) && (t <= h)) : NaN
                                     for (l, h, t) in zip(d[!, lo], d[!, hi], d.truth)]
        d[!, Symbol("width_" * m)] = d[!, hi] .- d[!, lo]
    end
    nanmean(x) = (v = filter(!isnan, x); isempty(v) ? NaN : mean(v))
    keys_ = [:design, :cells, :noise, :tau, :param]
    agg = combine(groupby(d, keys_),
                  [Symbol("cov_" * m) => nanmean => Symbol("cov_" * m) for m in methods]...,
                  [Symbol("width_" * m) => nanmean => Symbol("width_" * m) for m in methods]...,
                  :est => std => :sd_est, :rep => length => :n_reps)
    CSV.write(joinpath(OUT, "coverage_grid_summary_" * arm * ".csv"), agg)

    # Coverage vs cells per condition, baseline design, Gaussian noise, with cell effect: one panel per method
    base = arm == "calendar" ? "ff_s1" : "clh_s1"
    sub = agg[(agg.design .== base) .& (agg.noise .== "normal") .& (agg.tau .> 0), :]
    if nrow(sub) > 0
        local params = unique(sub.param)
        local fig = Figure(size=(1400, 650))
        for (k, m) in enumerate(methods)
            ax = Axis(fig[(k - 1) ÷ 5 + 1, (k - 1) % 5 + 1], title=m, xlabel="cells per condition",
                      ylabel="coverage", limits=(nothing, (0.3, 1.02)))
            for pr in params
                s = sort(sub[sub.param .== pr, :], :cells)
                lines!(ax, s.cells, s[!, Symbol("cov_" * m)], label=pr)
                scatter!(ax, s.cells, s[!, Symbol("cov_" * m)])
            end
            hlines!(ax, [0.95]; color=:black, linestyle=:dash)
            k == 1 && axislegend(ax; position=:rb, labelsize=9)
        end
        Label(fig[0, :], "$(arm): coverage of nominal 95% intervals vs cells per condition ($(base), Gaussian noise, cell effect on)",
              fontsize=14)
        save(joinpath(OUT, "fig_c2_coverage_by_cells_" * arm * ".png"), fig; px_per_unit=2)
    end

    # Heatmap: mean coverage across parameters, method x scenario
    scen = combine(groupby(agg, [:design, :cells, :noise, :tau]),
                   [Symbol("cov_" * m) => nanmean => Symbol("cov_" * m) for m in methods]...)
    scen.label = [@sprintf("%s|c%d|%s|tau%.2f", r.design, r.cells, r.noise, r.tau) for r in eachrow(scen)]
    Mc = [scen[i, Symbol("cov_" * m)] for i in 1:nrow(scen), m in methods]
    fig = Figure(size=(900, 300 + 14 * nrow(scen)))
    ax = Axis(fig[1, 1], xticks=(1:length(methods), methods), yticks=(1:nrow(scen), scen.label),
              title="$(arm): mean coverage over parameters (nominal 0.95)")
    hm = heatmap!(ax, 1:length(methods), 1:nrow(scen), Mc'; colormap=:RdYlGn, colorrange=(0.5, 1.0))
    Colorbar(fig[1, 2], hm)
    save(joinpath(OUT, "fig_c2_method_heatmap_" * arm * ".png"), fig; px_per_unit=2)
    println("wrote coverage grid summary and figures for ", arm)
end
